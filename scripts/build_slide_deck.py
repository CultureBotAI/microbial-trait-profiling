#!/usr/bin/env python3
"""Build the selected-figure slide deck (v6) from the figures and tables of a checkout.

Reads the slide figures, the earlier deck manifests (``slide_manifest_v1.tsv``,
``slide_manifest_v2.tsv``) under ``data/derived/figure_review_2026-09-21/slides/``, and
the rerun tables the slide text quotes. A slide shows the SVG its generator drew beside
the figure's PNG, or else the PNG (#661). Writes the HTML deck, the slide manifest, the copied
slide assets and ``deck_validation_v6.json`` to the output directory, and updates the figure
provenance YAML in place. Many inputs are gitignored outputs, so a fresh clone cannot build (#573).

The methods and Tufte plates, the cellulose_decr figures and the oxygen-group Sankeys are
read from this checkout, where ``just figure-review-plates``, ``just cellulose-decr-figures``
and ``just guild-sankeys`` draw them (#2502); everything else comes from the input root.
Before writing, the build checks every committed file a
slide links or quotes against the revision it cites, and refuses when one differs (#637).

``just figure-review-deck`` runs this script, validates the provenance YAML against its LinkML
schema and prints the PDF with headless Chrome or Chromium.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import html
import importlib.util
import itertools
import json
import math
import os
import re
import shlex
import shutil
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from statistics import median
from typing import Any

import yaml
from git import Repo
from git.exc import GitError

from mtp.condition_harmonization import GROUPS_HIV_VS_CONTROL_ONLY, HIV_SHORT_NOTE
from mtp.figure_provenance import (
    DECK_SECTIONS,
    FIGURE_LINKS,
    RESULT_LINKS,
    commit_time,
    dump,
    verify_provenance,
)
from mtp.figure_specificity import guild_specificity
from mtp.guild_maps import OTHER_LABEL
from mtp.provenance_paths import PortablePaths
from mtp.quoted_results import (
    CALIBRATION_CRITERIA,
    COVERAGE_ANNOTATION_BASIS,
    COVERAGE_TOTAL_OCC_COL,
    COVERAGE_TOTAL_TAXA_COL,
    COVERAGE_TRAIT_BEARING_OCC_PCT_COL,
    COVERAGE_TRAIT_BEARING_PCT_COL,
    COVERAGE_ZERO_TRAIT_OCC_COL,
    COVERAGE_ZERO_TRAIT_OCC_PCT_COL,
    COVERAGE_ZERO_TRAIT_PCT_COL,
    COVERAGE_ZERO_TRAIT_TAXA_COL,
    GUILD_CORRELATION,
    ORA_DEPLETION,
    ORA_ENRICHMENT,
    McNemar,
    OraCalls,
    format_coverage_population,
    read_coverage_run_info,
    read_matrix_counts,
    screened_rejection_rate,
)
from mtp.table1_directions import (
    ALL_STUDIES,
    CELLULOSE,
    COMPARISON,
    CONTRAST_PROVENANCE,
    ORIENTED,
    SignTest,
    populations,
)
from mtp.table1_map_slides import CAVEAT_PX as TABLE1_MAP_CAVEAT_PX
from mtp.table1_map_slides import INPUT_FILES as TABLE1_MAP_INPUTS
from mtp.table1_map_slides import LAYOUTS as TABLE1_MAP_LAYOUTS
from mtp.table1_map_slides import PROVENANCE_NAME as TABLE1_MAP_PROVENANCE_NAME
from mtp.table1_map_slides import SLIDES_DIR as TABLE1_MAP_SLIDES
from mtp.table1_map_slides import figure_name as table1_map_figure_name
from mtp.table1_map_slides import text_width as table1_map_text_width
from mtp.table1_trait_maps import FOCUS_PANELS, TRAIT_ORDER, heatmap_axis_label
from mtp.taxon_contributions import MIN_LARGE_DIRECTION_SHARE_DIFFERENCE
from mtp.trait_key_policy import display_trait_label, read_recorded_member_ids

REPO_ROOT = Path(__file__).resolve().parents[1]
DECK_DIR = Path("data/derived/figure_review_2026-09-21")
CELLULOSE_DIR = Path("data/analysis/cellulose_decr")
# The folders `just cellulose-decr-figures` draws from the committed cellulose_decr tables.
CELLULOSE_FIGURES = (f"{CELLULOSE_DIR}/figures/", f"{CELLULOSE_DIR}/figures_graphical/")
# Regenerated or untracked figure folders: their slides carry no GitHub figure link.
UNLINKED_FIGURES = ("data/derived/", *CELLULOSE_FIGURES, f"{CELLULOSE_DIR}/figures_tufte/")
REPO_URL = "https://github.com/CultureBotAI/microbial-trait-profiling"
PLATES_DIR = "data/derived/tufte_plates/"  # drawn by `just figure-review-plates`
# The oxygen-group ORA Sankeys, drawn in this checkout by `just guild-sankeys` from the rerun's
# ranked ORA table (#2464). They replace PR #315's September guild Sankeys, which pooled the
# facultative column with the aerobe guild.
GUILD_SANKEYS_DIR = "data/derived/guild_sankeys/"
# Redrawn Ilyas figures keep the owner "Ilyas / Marcin" and credit the design in the slide's
# source note rather than repeating the name in the header (#2512)
DESIGN_CREDIT_PR315 = "Ilyas, PR #315"
GUILD_SANKEYS_PROVENANCE = f"{GUILD_SANKEYS_DIR}guild_sankeys_provenance.json"
# The #2506 co-enrichment test that the oxygen-group slide's caveat quotes (#2542)
COENRICHMENT_DIR = "data/derived/oxygen_coenrichment/"
COENRICHMENT_PROVENANCE = f"{COENRICHMENT_DIR}oxygen_coenrichment_provenance.json"
COENRICHMENT_NULL = f"{COENRICHMENT_DIR}null_comparison.tsv"
COENRICHMENT_ALL = "aerobe+facultative+anaerobe"
COENRICHMENT_RECORD_KEYS = ("code_commit", "inputs", "null", "observed", "correlations", "outputs")
GUILD_SANKEY_COMBINED = f"{GUILD_SANKEYS_DIR}oxygen_guild_sankey_combined.png"
GUILD_SANKEY_INPUT = "data/derived/trait_enrichment_trait_study_pairs_ranked.tsv"
# The six-trait ORA Sankeys, PR #315's design redrawn in this checkout by `just six-trait-sankeys`
# from the same ORA table, with the merged facultative label (#2471)
SIX_SANKEYS_DIR = "data/derived/six_trait_sankeys/"
SIX_SANKEYS_PROVENANCE = f"{SIX_SANKEYS_DIR}six_trait_sankeys_provenance.json"
SIX_SANKEYS = {
    "inc": f"{SIX_SANKEYS_DIR}six_trait_sankey_increased.png",
    "dec": f"{SIX_SANKEYS_DIR}six_trait_sankey_decreased.png",
}
# PR #315's ORA summary infographic and enrichment histograms (manuscript Figures 2B, 4A and
# 4B), Ilyas's design redrawn into the input root by `just ora-summary-figures` from the same
# ORA table, by figure stem (#2599)
ORA_SUMMARY_DIR = "data/derived/ora_summary_figures/"
ORA_SUMMARY_PROVENANCE = f"{ORA_SUMMARY_DIR}ora_summary_figures_provenance.json"
ORA_SUMMARY = {
    stem: f"{ORA_SUMMARY_DIR}{stem}.png"
    for stem in (
        "enrichment_infographic",
        "trait_enrichment_x_histogram",
        "profile_enrichment_y_histogram",
    )
}
ORA_SUMMARY_INFOGRAPHIC = ORA_SUMMARY["enrichment_infographic"]
# The September figures PR #315's code drew, which the redrawn ones replace (#2599)
SEPTEMBER_ORA_SUMMARY = {f"data/derived/{stem}.png": rel for stem, rel in ORA_SUMMARY.items()}
SEPTEMBER_INFOGRAPHIC = "data/derived/enrichment_infographic.png"
PROVENANCE_NAME = "figure_provenance_and_results.yaml"
# The rerun revision on main the deck cites (#2595): the slide text quotes main's tracked
# tables at this commit, the stamps name it, the code and figure links point at it, and the
# committed tables a slide quotes must be the files at it (#637). It is not the run's date:
# the cover dates the run by RERUN_RECORD (#2603). Advance it, with RERUN_COMMIT in
# scripts/generate_tufte_plates.py, when main's tables change, then redraw the plates
# (`just figure-review-plates`) and rebuild the deck.
COMMIT = "397147b37b080f8b283c30892aa792cfb54f37fd"
SHORT_COMMIT = COMMIT[:12]
# The final rerun's own record. The cover dates the run by the last commit, at COMMIT, that
# changed it, so advancing COMMIT for later code or table fixes does not move the date
# (#2603). Point it at the next record when a new final run replaces this one.
RERUN_RECORD = "docs/reviews/2026-11-27-final-rerun-record.md"
BRANCH = "main"
GITHUB_BLOB = f"{REPO_URL}/blob/{COMMIT}"
# The cover's figure and code links, at COMMIT
COVER_FIGURE = (
    "trait-visualization/trait-profile-investigation/six-shared-traits/"
    "six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_"
    "heatmap_page_01.png"
)
COVER_CODE = "scripts/create_six_shared_trait_cytoscape_heatmaps.py"
# Figures drawn by code that was never merged into main (#614). Their slides stay, say they
# are not rerun on main, and link the code at the pull request's head commit, which GitHub
# keeps as refs/pull/<n>/head after the branch goes.
TRAIT_MATRIX = Path("data/derived/taxa_trait_matrix.tsv")
TRAIT_COLUMNS = Path("data/derived/taxa_trait_matrix_columns.tsv")
# None is left: PR #315's last two, the ORA summary scripts, were ported to
# mtp.ora_summary_figures (#2599, #2634)
UNMERGED_CODE: dict[str, tuple[str, str]] = {}
# Figures from open PR #148 and closed PR #315 that the paper does not cite: they leave the
# deck (#2596). The generated provenance links results only to figures in the deck (#2594).
UNCITED_FIGURES = frozenset(
    {
        "data/derived/depletion_infographic.png",
        "data/derived/trait_enrichment_clustered_heatmap.png",
        *(
            f"data/derived/noel_analysis_rerun_2026-09-25/pr148/gram_sankey/{name}_sankey.png"
            for name in (
                "gram_positive_inc",
                "gram_positive_dec",
                "gram_negative_inc",
                "gram_negative_dec",
            )
        ),
        "data/derived/Cytoscape_Diagrams/cytoscape_six_traits_increased.png",
        "data/derived/Cytoscape_Diagrams/cytoscape_six_traits_decreased.png",
        "data/derived/trait_enrichment_category_direction_distance_heatmap.png",
        *(
            f"data/derived/trait_enrichment_x_condition_{side}_counts.png"
            for side in ("all", "dec", "inc")
        ),
    }
)
# What draws the figures the September decks credited to scripts/create_trait_Heatmaps.py
# and scripts/create_oral_six_trait_heatmap.py, which were never committed (#614): the
# scripts of `just trait-heatmaps` and `just oral-six-trait-heatmap`.
TRAIT_HEATMAP_CODE = {
    "trait-visualization/condition_trait_module_clustered_heatmap.png": (
        "scripts/create_condition_trait_module_heatmap.py"
    ),
    "trait-visualization/study_trait_profile_clustered_heatmap.png": (
        "scripts/create_study_trait_profile_heatmap.py"
    ),
    "trait-visualization/study_trait_profile_paired_enrichment_heatmap.png": (
        "scripts/create_study_trait_profile_heatmap.py"
    ),
    "trait-visualization/taxa_guild_discovery_clustered_heatmap.png": (
        "scripts/create_taxa_guild_heatmap.py"
    ),
    "trait-visualization/bsdb-taxa-only/clustered_heatmap_genus_top100.png": (
        "scripts/create_clustered_heatmap.py"
    ),
    "trait-visualization/bsdb-taxa-only/condition_taxon_clustered_heatmap_top40x100.png": (
        "scripts/create_condition_taxon_heatmap.py"
    ),
}
ORAL_HEATMAP_CODE = "scripts/create_six_shared_trait_cytoscape_heatmaps.py"
ORAL_HEATMAP_EVIDENCE = (
    "trait-visualization/trait-profile-investigation/six-shared-traits/oral/"
    "oral_six_trait_cells.tsv"
)
# The September decks showed the Table 1 maps that only PR #173's branch committed, in
# methods/figures/. The slides now show the same views as `just table1-trait-maps` draws
# them on main, without PR #173's ORA outlines and screen triangles, and their text is
# rebuilt from the tables drawn with them (#614, #2596).
# Code a September slide credited to a compatibility shim of the bsdbng package, replaced
# by the script its recipe runs, as `just guild-maps` runs create_guild_maps.py (#681).
SHIM_CODE = {"src/bsdbng/guild_maps.py": "scripts/create_guild_maps.py"}
TABLE1_MAPS = "data/derived/table1_traits/"
TABLE1_MAPS_METHODS = "methods/table1_trait_condition_body_site_maps.md"
# The combined condition x body-site map and its focus panels, by the name the recipe gives
# each figure (#2596). The slides show the versions `just table1-map-slides` draws for the
# slide's shape; the publication maps table1_traits_<name>.png stay out of the deck (#2637).
TABLE1_MAP_PANELS = {f"focus_{panel.slug}": panel for panel in FOCUS_PANELS}
TABLE1_MAP_FIGURES = {
    f"{TABLE1_MAP_SLIDES}{table1_map_figure_name(name)}": name for name in TABLE1_MAP_LAYOUTS
}
TABLE1_MAP_PROVENANCE = f"{TABLE1_MAP_SLIDES}{TABLE1_MAP_PROVENANCE_NAME}"
TABLE1_MAP_CODE = "src/mtp/table1_map_slides.py"
FECES_OTHER_FIGURE = f"{TABLE1_MAP_SLIDES}{table1_map_figure_name('focus_feces_other')}"
TABLE1_SHIFT_FIGURE = f"{TABLE1_MAPS}table1_traits_direction_shift.png"
# The tables drawn with the maps, which their slides quote
TABLE1_MAP_TABLES = {
    kind: f"{TABLE1_MAPS}table1_traits_condition_body_site_{kind}.tsv"
    for kind in ("matrix", "study_counts")
}
MOVED_FIGURES = {
    f"methods/figures/{Path(TABLE1_SHIFT_FIGURE).name}": TABLE1_SHIFT_FIGURE,
    **{
        f"methods/figures/table1_traits_{name}.png": figure
        for figure, name in TABLE1_MAP_FIGURES.items()
    },
}
# Plates II's and VII's slides, under the names generate_tufte_plates.py draws them (#2459)
PLATE2_FIGURE = f"{PLATES_DIR}tufte_plate2_trait_guild_dichotomy.png"
PLATE7_FIGURE = f"{PLATES_DIR}tufte_plate7_three_arm_trait_concordance.png"
# Figures the deck now shows from another path (#614); the plates' former names here
# stop a plate record that still lists them (#2459).
RENAMED_FIGURES = {
    **MOVED_FIGURES,
    # Plates II and VII lost the 317 of the 317-trait run from their names (#2459)
    f"{PLATES_DIR}tufte_plate2_317_trait_guild_dichotomy.png": PLATE2_FIGURE,
    f"{PLATES_DIR}tufte_plate7_three_arm_317_trait_concordance.png": PLATE7_FIGURE,
}
# What `just guild-sankeys` reads, by its provenance's input name: by default beside the
# ORA table (#2464, #2476)
GUILD_SANKEY_INPUT_FILES = {
    "enrichment": GUILD_SANKEY_INPUT,
    "experiments": "data/derived/experiments.tsv",
    "column_metadata": "data/derived/taxa_trait_matrix_columns.tsv",
}
GUILD_SANKEY_INPUTS = list(GUILD_SANKEY_INPUT_FILES.values())
# How the oxygen-group Sankeys are drawn: the ORA table, then the figures (#2475)
# --overwrite: the recipe refuses an output folder that already holds figures (#2494)
GUILD_SANKEY_COMMANDS = [
    "just analyze",
    f"just guild-sankeys {GUILD_SANKEY_INPUT} --overwrite",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# The tables the slide text quotes; build_deck checks the committed ones against COMMIT (#637).
TABLES_READ: set[Path] = set()


def read_tsv(path: Path, quoted: bool = True) -> list[dict[str, str]]:
    """A table the slides read. A missing one stops the build rather than leaving the text
    that quotes it empty or zero (#639). A ``quoted`` table is checked against COMMIT;
    one read only for slides that link it as evidence is checked with those slides."""
    if not path.exists():
        raise FileNotFoundError(f"missing {path}")
    if quoted:
        TABLES_READ.add(path)
    with path.open(newline="", encoding="utf-8") as f:
        lines = [line for line in f if not line.startswith("#")]
        return list(csv.DictReader(lines, delimiter="\t"))


def read_json(path: Path) -> Any:
    """A JSON record the slides quote, checked like a quoted table (#637)."""
    if not path.exists():
        raise FileNotFoundError(f"missing {path}")
    TABLES_READ.add(path)
    return json.loads(path.read_text(encoding="utf-8"))


def listing(names: list[str]) -> str:
    """'A', 'A and B' or 'A, B and C'."""
    if len(names) < 2:
        return "".join(names)
    return f"{', '.join(names[:-1])} and {names[-1]}"


def arrow(delta: float) -> str:
    return "↑" if delta > 0 else "↓" if delta < 0 else "="


def fragile_sentence(metrics: dict[str, Any]) -> str:
    """' In the cellulose deep-dive, the HIV result depends on ...' or '' (#590)."""
    fragile = metrics["cellulose_statements"]["fragile"]
    return f" In the cellulose deep-dive, {fragile}." if fragile else ""


def taxon_family_text(metrics: dict[str, Any]) -> str:
    survivors = metrics["pd_taxon_survivors"]
    family = metrics["pd_taxon_family"]
    if survivors == 0:
        return f"no taxon survives the separate {family}-test family"
    return f"{survivors} of the separate {family}-test taxon family survive BH"


def cited_refs(repo: Path = REPO_ROOT) -> list[str]:
    """The revisions whose committed files the slides link or quote (#637): the rerun,
    the commit that drew the cellulose_decr figures, the ones that drew the plates and the
    oxygen-group Sankeys (#2464), the one that drew the ORA summary figures in the input root
    ``repo`` (#2599), and the
    pull requests whose unmerged code drew the slides that are not rerun (#614)."""
    refs = [COMMIT]
    unmerged = [ref for _, ref in UNMERGED_CODE.values()]
    drawn = (
        cellulose_revision(REPO_ROOT),
        plate_revision(REPO_ROOT),
        guild_sankey_revision(REPO_ROOT),
        six_sankey_revision(REPO_ROOT),
        ora_summary_revision(repo),
        table1_map_revision(repo),
        table1_tables_revision(repo),
    )
    for ref in (*drawn, *unmerged):
        if ref and ref not in refs:
            refs.append(ref)
    return refs


def _has_finite(row: Mapping[str, str], column: str) -> bool:
    try:
        return math.isfinite(float(row.get(column) or "nan"))
    except ValueError:
        return False


def _has_p(row: Mapping[str, str]) -> bool:
    return row.get("p_value_type") != "not_tested" and _has_finite(row, "p_value")


def load_rerun_metrics(repo: Path) -> dict[str, Any]:
    """Read fresh rerun TSVs to ensure slide titles, takeaways, and cover table match rerun data."""
    metrics: dict[str, Any] = {}

    # 1. Six-shared-traits direction contrasts
    contrasts_path = (
        repo / "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_trait_condition_body_site_direction_contrasts.tsv"
    )
    contrasts = read_tsv(contrasts_path)
    metrics["contrasts"] = contrasts

    # Index by (analysis_level, condition_label, body_site_group, trait_label)
    by_key = {}
    for row in contrasts:
        key: tuple[str, str, str, str] | str = (
            row.get("view_key", ""),
            row.get("condition", ""),
            row.get("body_site_group", ""),
            row.get("trait_label", ""),
        )
        by_key[key] = row
    metrics["contrasts_by_key"] = by_key

    # Count individual and grouped FDR survivors
    ind_rows = [
        r for r in contrasts if r.get("view_key") == "individual_conditions_direction_contrast"
    ]
    grp_rows = [r for r in contrasts if r.get("view_key") == "grouped_direction_contrast"]
    ind_sig = [r for r in ind_rows if r.get("selected_after_bh") == "True"]
    grp_sig = [r for r in grp_rows if r.get("selected_after_bh") == "True"]
    metrics["ind_total_tests"] = len(ind_rows)
    metrics["grp_total_tests"] = len(grp_rows)
    # Untested cells stay in each BH family at p = 1; the slides say how many were tested (#2572)
    metrics["ind_tested"] = sum(_has_finite(r, "fisher_p_value") for r in ind_rows)
    metrics["grp_tested"] = sum(_has_finite(r, "fisher_p_value") for r in grp_rows)
    metrics["ind_sig_count"] = len(ind_sig)
    metrics["grouped_hiv"] = read_tsv(repo / GROUP_HIV_TABLE)
    metrics["grp_sig_count"] = len(grp_sig)
    metrics["ind_sig_rows"] = sorted(ind_sig, key=lambda r: float(r.get("fisher_q_value", "1")))

    # 2. PD condition-taxon-trait network tests
    pd_net_path = (
        repo / "trait-visualization/trait-profile-investigation/PD-cellulose/"
        "pd_condition_taxon_trait_network_condition_trait_tests.tsv"
    )
    pd_net_rows = read_tsv(pd_net_path)
    pd_net_family = [
        r for r in pd_net_rows if (r.get("passes_min_paired_studies") or "True") == "True"
    ]
    pd_net_tested = [r for r in pd_net_rows if _has_p(r)]
    metrics["pd_net_total"] = len(pd_net_family)
    metrics["pd_net_family_rows"] = pd_net_family
    metrics["pd_net_tested"] = sum(_has_p(r) for r in pd_net_family)
    metrics["pd_net_untested"] = sum(not _has_p(r) for r in pd_net_family)
    for r in pd_net_rows:
        if (
            r.get("condition") == "Parkinson's disease"
            and r.get("trait") == "moderately halophilic"
        ):
            metrics["pd_halo_wilcoxon"] = r
            break

    for r in pd_net_rows:
        if (
            r.get("condition") == "Parkinson's disease"
            and r.get("trait") == "cellulose catabolic process"
        ):
            metrics["pd_cellulose_wilcoxon"] = r
            break
    pd_net_with_q = [r for r in pd_net_tested if _has_finite(r, "q_value")]
    if pd_net_with_q:
        metrics["pd_net_lead"], metrics["pd_net_lead_shared"] = lowest_q_lead(pd_net_with_q)
    pd_dir = repo / "trait-visualization/trait-profile-investigation/PD-cellulose"
    family = [
        r
        for r in read_tsv(pd_dir / "pd_condition_taxon_trait_network_condition_taxon_tests.tsv")
        if r.get("passes_min_taxon_studies") == "True"
    ]
    metrics["pd_taxon_family"] = len(family)
    metrics["pd_taxon_survivors"] = sum(r.get("selected_after_bh") == "True" for r in family)
    drivers = sorted(
        (
            r
            for r in read_tsv(pd_dir / "pd_cellulose_taxon_drivers.tsv")
            if r.get("cellulose_catabolic_process_present") == "True"
            and float(r["net_decreased_minus_increased_profiles"]) > 0
        ),
        key=lambda r: (-float(r["net_decreased_minus_increased_profiles"]), r["taxon_name"]),
    )
    metrics["pd_cellulose_drivers"] = [r["taxon_name"] for r in drivers[:3]]
    metrics["pd_six_trait_summary"] = read_tsv(pd_dir / "pd_six_trait_direction_summary.tsv")
    # The exploratory taxa heatmap's counts, which its slide quotes (#579, #584)
    heatmap = "pd_exploratory_taxa_six_traits_influence_heatmap"
    metrics["pd_exploratory"] = {
        "manifest": read_json(pd_dir / f"{heatmap}_manifest.json"),
        "taxa": {r["taxon_name"]: r for r in read_tsv(pd_dir / f"{heatmap}_taxa.tsv")},
    }
    model_rows = read_tsv(pd_dir / "pd_cellulose_interaction_model.tsv")
    model_tested = sum(_has_p(r) for r in model_rows)
    for outcome, key in (
        ("cellulose_z", "pd_interaction"),
        ("cellulose_positive_z", "pd_interaction_positive"),
    ):
        interaction = [
            r for r in model_rows if r["outcome"] == outcome and r["term"] == "pd_x_decreased"
        ]
        if len(interaction) != 1:
            raise ValueError(
                f"pd_cellulose_interaction_model.tsv needs one {outcome} pd_x_decreased row"
            )
        metrics[key] = {**interaction[0], "n_tests": str(model_tested)}

    # 3. PD ecological reporter combined
    pd_eco_path = (
        repo / "trait-visualization/trait-profile-investigation/PD-cellulose/"
        "pd_ecological_reporter_combined_condition_trait_summary.tsv"
    )
    pd_eco_rows = read_tsv(pd_eco_path)
    for r in pd_eco_rows:
        if r.get("condition") == "Parkinson's disease":
            if r.get("trait") == "cellulose catabolic process":
                metrics["pd_eco_cellulose"] = r
            elif r.get("trait") == "ecological-reporter composite":
                metrics["pd_eco_composite"] = r

    # 4. Sankey display edges stats
    sankey_stats = {}
    sankey_dir = repo / "trait-visualization/trait-profile-investigation/six-shared-traits"
    for edges_file in sorted(sankey_dir.glob("*_display_edges.tsv")):
        # Only the slides that link a display-edges table as evidence quote it (#637).
        rows = read_tsv(edges_file, quoted=False)
        if not rows:
            continue
        total_support = sum(
            int(float(r.get("focus_enriched_profile_count") or r.get("profile_count") or "0"))
            for r in rows
        )
        feces_support = sum(
            int(float(r.get("focus_enriched_profile_count") or r.get("profile_count") or "0"))
            for r in rows
            if r.get("body_site_group") == "Feces"
        )
        conds = {r.get("condition", "") for r in rows if r.get("condition")}
        sites = {r.get("body_site_group", "") for r in rows if r.get("body_site_group")}
        pct = round(100.0 * feces_support / total_support) if total_support else 0
        sankey_stats[edges_file.name] = {
            "links": len(rows),
            "total_support": total_support,
            "feces_support": feces_support,
            "feces_pct": pct,
            "n_conds": len(conds),
            "n_sites": len(sites),
        }
    metrics["sankey_stats"] = sankey_stats

    # 5. Study-level paired contrasts by stratum, quoted by Tufte Plate II's slide
    paired_dir = repo / "trait-visualization/trait-profile-investigation"
    metrics["paired_contrasts"] = {
        stratum: read_tsv(paired_dir / f"trait_profile_paired_contrast_trait_stats_{stratum}.tsv")
        for stratum in ("pooled", "feces", "feces_excluded", "saliva")
    }
    # 6. Oxygen-switch scores, quoted by Tufte Plate V's slide
    metrics["oxygen_switch"] = read_tsv(
        paired_dir / "taxa-oxygen-switches" / "condition_oxygen_switch_scores.tsv"
    )
    # 7. Tufte Plate I's scales and Plate VI's zero-trait audit, quoted by their slides (#636,
    # #640)
    paired = metrics["paired_contrasts"]
    metrics["pooled_pairs"] = max(int(r["pair_count"]) for r in paired["pooled"])
    metrics["pooled_studies"] = max(int(float(r["study_count"])) for r in paired["pooled"])
    metrics["feces_studies"] = max(int(float(r["study_count"])) for r in paired["feces"])
    study_meta = read_tsv(repo / "trait-visualization/study_trait_profile_study_metadata.tsv")
    cov_dir = paired_dir / "taxa-coverage"
    prof_summary_path = cov_dir / "profile_trait_mapping_summary.tsv"
    prof_summary_rows = read_tsv(prof_summary_path) if prof_summary_path.exists() else None
    cov_info = read_coverage_run_info(
        cov_dir,
        profile_summary_rows=prof_summary_rows,
        study_meta_rows=study_meta,
        require_counts=True,
    )
    if cov_info.retained_studies is None or cov_info.retained_studies <= 0:
        raise ValueError("missing retained_studies count in coverage run info")
    if cov_info.retained_profiles is None or cov_info.retained_profiles <= 0:
        raise ValueError("missing retained_profiles count in coverage run info")
    metrics["retained_profiles"] = cov_info.retained_profiles
    metrics["retained_studies"] = cov_info.retained_studies
    metrics["coverage_strain_rollup"] = cov_info.strain_rollup
    metrics["coverage_population"] = cov_info.population
    matrix_path = repo / TRAIT_MATRIX
    columns_path = repo / TRAIT_COLUMNS
    m_counts = read_matrix_counts(matrix_path, columns_path)
    TABLES_READ.update({matrix_path, columns_path})
    # Recorded members decide each trait's display label, as on the plates (#2525)
    metrics["trait_member_ids"] = read_recorded_member_ids(columns_path)
    metrics["matrix_taxa"] = m_counts.matrix_taxa
    metrics["trait_bearing_taxa"] = m_counts.trait_bearing_taxa
    metrics["raw_trait_count"] = m_counts.raw_trait_count
    metrics["mediadive_trait_count"] = m_counts.mediadive_trait_count
    metrics["trait_count"] = m_counts.trait_count
    pooled_retained_traits = {
        int(r["retained_trait_count"])
        for r in paired["pooled"]
        if (r.get("retained_trait_count") or "").strip()
    }
    if pooled_retained_traits and pooled_retained_traits != {m_counts.trait_count}:
        raise ValueError(
            "trait_profile_paired_contrast_trait_stats_pooled.tsv retained_trait_count "
            f"{sorted(pooled_retained_traits)} disagrees with taxa_trait_matrix_columns.tsv "
            f"retained trait count ({m_counts.trait_count})"
        )
    hm_meta_rows = read_tsv(repo / "trait-visualization/condition_trait_module_trait_metadata.tsv")
    if not hm_meta_rows:
        raise ValueError("condition_trait_module_trait_metadata.tsv has 0 displayed trait rows")
    metrics["heatmap_displayed_traits"] = len(hm_meta_rows)
    metrics["ind_conditions"] = len({r["condition"] for r in ind_rows})
    metrics["ind_sites"] = len({r["body_site_group"] for r in ind_rows})
    metrics["ind_median_studies"] = median(int(r["study_count"]) for r in ind_rows)
    coverage_ranks = read_tsv(cov_dir / "taxa_coverage_by_rank.tsv")
    metrics["taxa_coverage_by_rank"] = {r["taxonomic_rank"]: r for r in coverage_ranks}
    metrics["coverage_total_occurrences"] = sum(
        int(r[COVERAGE_TOTAL_OCC_COL]) for r in coverage_ranks
    )
    metrics["coverage_total_taxa"] = sum(int(r[COVERAGE_TOTAL_TAXA_COL]) for r in coverage_ranks)
    zero_trait = read_tsv(cov_dir / "top_zero_trait_bugsigdb_taxa.tsv")
    metrics["zero_trait_rows"] = zero_trait
    metrics["zero_trait_taxa"] = len(zero_trait)
    metrics["zero_trait_occurrences"] = sum(int(r["signature_occurrences"]) for r in zero_trait)
    # 8. Corpus studies, to say when a slide's prior-result link is one of them (#641)
    metrics["studies"] = {
        r["pmid"]: r for r in read_tsv(repo / "data/derived/studies.tsv") if r.get("pmid")
    }
    # 9. The Table 1 sign tests in all studies and in the disease-vs-healthy oriented subset,
    # quoted by the cover and the Table 1, Methods II, Plate III and Plate VII slides (#579)
    metrics["table1"] = populations(read_tsv(repo / COMPARISON))
    metrics["contrast_classifier"] = json.loads(
        (repo / CONTRAST_PROVENANCE).read_text(encoding="utf-8")
    )["classifier_version"]
    # The table behind the Table 1 direction-shift map, whose slide quotes it (#606)
    metrics["table1_shift"] = {
        r["trait"]: r for r in read_tsv(repo / TABLE1_MAPS / "table1_traits_direction_shift.tsv")
    }
    # 10. Arm 2's tests and calls, the oxygen-guild McNemar test and the screen's
    # post-selection rejection rate, quoted by the cover and Methods Plate II's slide (#579)
    metrics["ora_enrichment"] = ora_calls(repo / ORA_ENRICHMENT)
    metrics["ora_depletion"] = ora_calls(repo / ORA_DEPLETION)
    enrichment_rows = read_tsv(repo / ORA_ENRICHMENT)
    metrics["ora_enrichment_sides"] = (
        sum(r["inc_dec"] == "inc" for r in enrichment_rows),
        sum(r["inc_dec"] == "dec" for r in enrichment_rows),
    )
    metrics["mcnemar"] = McNemar.from_rows(read_tsv(repo / GUILD_CORRELATION))
    metrics["screening_bias"] = screened_rejection_rate(read_tsv(repo / CALIBRATION_CRITERIA))
    # 11. The tables behind the Main slides carried over from the September decks, which their
    # text now quotes instead of the earlier manifests' numbers (#2544)
    metrics.update(load_inherited_tables(repo))

    return metrics


def ora_calls(path: Path) -> OraCalls:
    """An ORA table's tests and calls, from the lines heading it (#579)."""
    if not path.exists():
        raise FileNotFoundError(f"missing {path}")
    TABLES_READ.add(path)
    with path.open(encoding="utf-8") as f:
        return OraCalls.from_header(f)


def p_text(value: float) -> str:
    """A p-value to two significant digits, or more where fewer would round across 0.05."""
    for digits in range(2, 8):
        text = f"{value:#.{digits}g}"
        if (float(text) < 0.05) == (value < 0.05):
            return text
    return repr(value)


def signed(value: float, digits: int = 1) -> str:
    """A signed number that never prints as "-0.0"."""
    text = f"{value:+.{digits}f}"
    return f"{0:.{digits}f}" if float(text) == 0 else text


def plural(count: int, noun: str) -> str:
    return f"{count} {noun}" if count == 1 else f"{count} {noun}s"


SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(value: float) -> str:
    """A p- or q-value for running text: p_text's digits, with any power of ten written out."""
    text = p_text(value)
    if "e" not in text:
        return text
    mantissa, exponent = text.split("e")
    return f"{mantissa} \N{MULTIPLICATION SIGN} 10{str(int(exponent)).translate(SUPERSCRIPT)}"


def down_text(test: SignTest) -> str:
    """'larger in the decreased signature in 288 of 475 scored studies (60.6%; 101 tied)',
    as the interpretation guide words a sign test (#685)."""
    return (
        f"larger in the decreased signature in {test.studies_down} of {test.studies_scored} "
        f"scored studies ({test.share_down:.1%}; {test.studies_tied} tied)"
    )


def ratio_survivors_text(metrics: dict[str, Any]) -> str:
    """The log-ratios passing BY in all studies and in the oriented subset (#579)."""
    every, oriented = metrics["table1"][ALL_STUDIES], metrics["table1"][ORIENTED]
    passing = [test.label for test in every.ratio_survivors()]
    oriented_passing = oriented.ratio_survivors()
    added = [test for test in oriented_passing if test.label not in passing]
    lost = [label for label in passing if label not in {t.label for t in oriented_passing}]
    found = f" ({listing(passing)})" if passing else ""
    text = (
        f"{plural(len(passing), 'pair')} {'passes' if len(passing) == 1 else 'pass'} 15-test BY "
        f"q ≤ 0.05 across all {every.studies:,} studies{found} and {len(oriented_passing)} in "
        f"the {oriented.studies:,} oriented studies"
    )
    if added:
        text += ", adding " + listing(
            [
                f"{t.label} ({t.studies_up}↑:{t.studies_down}↓ [{t.share_up:.1%}], BY q = "
                f"{p_text(t.q_value)})"
                for t in added
            ]
        )
    if lost:
        text += f"; {listing(lost)} {'does' if len(lost) == 1 else 'do'} not pass there"
    return text


def oriented_ratio_count(metrics: dict[str, Any]) -> str:
    """'3 BY-significant log-ratios' in the oriented subset (#579)."""
    survivors = metrics["table1"][ORIENTED].ratio_survivors()
    return plural(len(survivors), "BY-significant log-ratio")


def increased_side_caveat(metrics: dict[str, Any]) -> str:
    """Tufte Plate III's caveat on the pairs among the traits shifted toward the increased
    signature in all studies (#579)."""
    every, oriented = metrics["table1"][ALL_STUDIES], metrics["table1"][ORIENTED]
    increased = [trait for trait, test in every.fractions.items() if test.share_up > 0.5]
    pairs = list(itertools.combinations(increased, 2))
    passing = sorted(
        {
            population.ratio(a, b).label
            for population in (every, oriented)
            for a, b in pairs
            if population.ratio(a, b).passes()
        }
    )
    if not pairs:
        return (
            f"{plural(len(increased), 'Table 1 trait')} {'is' if len(increased) == 1 else 'are'} "
            "on the increased side, so no pair among them is tested."
        )
    if not passing:
        among = (
            "The one pair of increased-side traits does not pass"
            if len(pairs) == 1
            else f"None of the {len(pairs)} pairs among the {len(increased)} increased-side "
            "traits passes"
        )
        return (
            f"{among} BY q ≤ 0.05 in either cohort. That is a failure to detect a difference "
            "among them, not evidence that they co-move."
        )
    return (
        f"Among the {len(increased)} increased-side traits, {listing(passing)} "
        f"{'passes' if len(passing) == 1 else 'pass'} BY q ≤ 0.05 in at least one cohort. For "
        "the other pairs this is a failure to detect a difference, not evidence that they "
        "co-move."
    )


def _pd_untested_note(metrics: Mapping[str, Any], *, prefix: str = " (", suffix: str = ")") -> str:
    untested = int(metrics.get("pd_net_untested") or 0)
    return f"{prefix}{untested} not tested{suffix}" if untested > 0 else ""


def _table1_sign_test_count(population: Any) -> int:
    return sum(math.isfinite(t.p_value) for t in population.fractions.values())


def oriented_cellulose_text(metrics: dict[str, Any]) -> str:
    """Cellulose in all studies and in the oriented subset (#579, #606), as the share of
    scored studies whose decreased signature has the larger annotation share (#685, #1558)."""
    every = metrics["table1"][ALL_STUDIES].fractions[CELLULOSE]
    oriented_population = metrics["table1"][ORIENTED]
    oriented = oriented_population.fractions[CELLULOSE]
    n_tests = _table1_sign_test_count(oriented_population)
    return (
        "the cellulose catabolism annotation share is larger in the decreased signature in "
        f"{every.share_down:.1%} of scored studies (BH q = {p_text(every.q_value)}) and in "
        f"{oriented.share_down:.1%} of the oriented ones (nominal p = "
        f"{p_text(oriented.p_value)}, one of the {n_tests} Table 1 sign tests; BH q = "
        f"{p_text(oriented.q_value)}), BH over the six Table 1 traits"
    )


def arm_two_text(metrics: dict[str, Any]) -> str:
    """The cover's Arm 2 sentence, from the ORA tables' headers (#579)."""
    enriched, depleted = metrics["ora_enrichment"], metrics["ora_depletion"]
    return (
        f"Arm 2 taxon-level ORA: {enriched.calls:,} enrichments (fold ≥ {enriched.fold}, BH q ≤ "
        f"{enriched.p_threshold}) and {depleted.calls:,} depletions (fold ≤ {depleted.fold}, "
        f"BH q ≤ {depleted.p_threshold}) across {enriched.tests:,} tests."
    )


def mcnemar_text(metrics: dict[str, Any]) -> str:
    """The oxygen-guild McNemar test, from the guild table (#579, #1558)."""
    test = metrics["mcnemar"]
    return (
        f"oxygen-guild McNemar OR = {test.odds_ratio:.3f} ({test.aerobe_up_anaerobe_down} vs "
        f"{test.anaerobe_up_aerobe_down} discordant studies, nominal p = {sci(test.p_value)}, "
        "1 test)"
    )


def cover_table1_text(metrics: dict[str, Any]) -> str:
    """The cover's Arm 3 sentence, from disease_control_comparison.tsv (#579, #1558)."""
    every, oriented = metrics["table1"][ALL_STUDIES], metrics["table1"][ORIENTED]
    passing = sum(test.q_value < 0.01 for test in every.fractions.values())
    traits = (
        "all 6 traits pass"
        if passing == 6
        else f"{passing} of the 6 traits {'passes' if passing == 1 else 'pass'}"
    )
    cellulose = oriented.fractions[CELLULOSE]
    n_tests = _table1_sign_test_count(oriented)
    survivors = oriented.ratio_survivors()
    named = f": {listing([test.label for test in survivors])}" if survivors else ""
    return (
        f"Arm 3 study-level Table 1: {traits} BH q &lt; 0.01 across the {every.tested_studies:,} "
        f"studies with a nonzero annotation total (in the {oriented.tested_studies:,} such "
        "disease-vs-healthy oriented studies, the cellulose annotation share is "
        f"{down_text(cellulose)}, nominal p = {sci(cellulose.p_value)} (one of the {n_tests} "
        f"Table 1 sign tests), and {plural(len(survivors), 'log-ratio')} "
        f"{'passes' if len(survivors) == 1 else 'pass'} BY q ≤ 0.05{named})"
    )


def lowest_q_lead(rows: Sequence[dict[str, str]]) -> tuple[dict[str, str], int]:
    """The row with the lowest q, ties broken by the lower nominal p, and how many rows share
    that q (#2550): BH gives several tests the same q, and the first in table order is not
    the lead."""
    lead = min(
        rows, key=lambda r: (float(r["q_value"]), float(r["p_value"]) if _has_p(r) else math.inf)
    )
    lowest = float(lead["q_value"])
    return lead, sum(float(r["q_value"]) == lowest for r in rows)


def pd_net_lead_tie(metrics: Mapping[str, Any], row: Mapping[str, str] | None) -> tuple[str, str]:
    """How a lead PD network row leads, and the note that names a shared lowest q (#2550).

    BH gives several tests the same q, so a row that leads only on nominal p says so.
    """
    shared = int(metrics.get("pd_net_lead_shared") or 1)
    if row is None or metrics.get("pd_net_lead") is not row or shared < 2:
        return "", ""
    return " on nominal p", f", lowest q shared by {shared} tests"


def cover_wilcoxon_text(metrics: Mapping[str, Any]) -> str:
    """The cover's fecal study Wilcoxon sentence, from the PD network table (#1430, #1559)."""
    pd_w = metrics["pd_halo_wilcoxon"]
    pd_w_p = float(pd_w["p_value"])
    pd_w_q = float(pd_w["q_value"])
    verb = "leads" if metrics.get("pd_net_lead") is pd_w else "has"
    on_p, shared = pd_net_lead_tie(metrics, pd_w)
    return (
        f"In the {metrics['pd_net_total']}-test fecal study Wilcoxon "
        f"screen{_pd_untested_note(metrics)}, PD moderately "
        f"halophilic {verb}{on_p} ({float(pd_w['mean_contrast']):+.3f} mean contrast across "
        f"{pd_w['paired_study_count']} studies, {pd_w['positive_study_count']}↑:"
        f"{pd_w['negative_study_count']}↓, nominal p = {pd_w_p:.2e}, BH q = {pd_w_q:.4f}"
        f"{shared})."
    )


def exploratory_heatmap_text(metrics: dict[str, Any]) -> tuple[str, str, str]:
    """The PD exploratory taxa heatmap's slide, from its manifest and taxa table (#579)."""
    manifest = metrics["pd_exploratory"]["manifest"]
    taxa = metrics["pd_exploratory"]["taxa"]
    rows = int(manifest["displayed_rows"])
    agreement = manifest["literature_bug_sig_direction_agreement_counts"]
    status = manifest["status_counts"]
    supported = int(status.get("inc", 0)) + int(status.get("dec", 0))
    recurrence = [
        f"{short} {taxa[name]['increased_profiles']} increased / "
        f"{taxa[name]['decreased_profiles']} decreased"
        for name, short in (("Escherichia coli", "E. coli"), ("Escherichia", "Escherichia"))
        if name in taxa
    ]
    title = f"{rows} PD taxa compared on literature direction and six-trait influence"
    takeaway = (
        f"{rows} taxa across {len(manifest['taxonomic_ranks'])} ranks; "
        f"{manifest['displayed_rows_with_literature_reference']} have a PD literature "
        f"direction, which agrees with the BugSigDB direction for {agreement.get('agrees', 0)} "
        f"and differs for {agreement.get('differs', 0)}."
        + (f" Recurrence: {'; '.join(recurrence)}." if recurrence else "")
    )
    caveat = (
        "Influence is exploratory, non-additive and non-causal: "
        f"{supported} of {manifest['cells']} cells have supported directions; "
        f"{status.get('mixed', 0)} are mixed and {status.get('low support', 0)} low support. "
        "The literature reference includes studies that are also in the analysed corpus, such "
        "as Wallen 2020 and 2022."
    )
    return title, takeaway, caveat


def direction_shift_text(metrics: dict[str, Any]) -> tuple[str, str, str]:
    """The Table 1 direction-shift map's slide, from the table behind the map and, for the
    oriented subset it does not draw, from disease_control_comparison.tsv (#579, #606)."""
    rows = metrics["table1_shift"]
    passing = sum(float(row["bh_q"]) <= 0.05 for row in rows.values())
    aerobic, cellulose = rows["facultatively_aerobic"], rows[CELLULOSE]
    up, down = int(cellulose["studies_up"]), int(cellulose["studies_down"])
    scored = int(cellulose["studies_scored"])
    oriented_population = metrics["table1"][ORIENTED]
    oriented = oriented_population.fractions[CELLULOSE]
    n_tests = _table1_sign_test_count(oriented_population)
    # METPO:1000608's name as the table labels it, without its "(METPO:1000608)" suffix:
    # "facultative (aerobe or anaerobe)" when the column is merged (#2439)
    facultative = re.sub(r"\s*\([A-Z]+:[^()]*\)$", "", aerobic["trait_label"])
    title = (
        f"{passing} of the 6 Table 1 traits shift in one direction across paired studies "
        "(study sign test, BH q ≤ 0.05)"
    )
    takeaway = (
        f"The {facultative} share is larger in the increased signature in "
        f"{aerobic['studies_up']}/{aerobic['studies_scored']} scored studies "
        f"({float(aerobic['share_up']):.1%}, BH q = {p_text(float(aerobic['bh_q']))}) and the "
        f"cellulose catabolic process share in the decreased signature in {down}/{scored} "
        f"({up / scored:.1%}↑ / {down / scored:.1%}↓, BH q = {p_text(float(cellulose['bh_q']))}). "
        f"In the {oriented_population.tested_studies:,} disease-vs-healthy oriented studies with "
        "a nonzero annotation total, not drawn here, the cellulose share is "
        f"{down_text(oriented)}, nominal p = {p_text(oriented.p_value)} (one of the {n_tests} "
        f"Table 1 sign tests), BH q = {p_text(oriented.q_value)}."
    )
    caveat = (
        "Study-level binomial sign tests, BH over the 6 Table 1 traits; experiments with a zero "
        "annotation total on either side are left out (drop_zero_total_pairs). The oriented "
        f"subset is contrast_class disease_vs_healthy under {metrics['contrast_classifier']}. The "
        "six traits were pre-screened, so these tests are conditional on that selection."
    )
    return title, takeaway, caveat


def table1_map_quoted_tables() -> list[str]:
    """What a Table 1 map slide's text reads: the map's own tables, the trait labels and the
    provenance of the image (#2637)."""
    return [*TABLE1_MAP_TABLES.values(), TRAIT_COLUMNS.as_posix(), TABLE1_MAP_PROVENANCE]


def table1_map_cut(
    figure: str, tables: Mapping[str, Sequence[Mapping[str, str]]]
) -> tuple[list[str], list[str], list[tuple[str, str]]]:
    """The conditions, body sites and condition x site cells a Table 1 map draws, read from
    the matrix drawn with it (#2596).

    The combined map draws every row and site block of the matrix. A focus panel fixes one
    axis, as FOCUS_PANELS defines it, and keeps what it draws on the other, as
    mtp.guild_maps.subset_matrix cuts it. A cell is drawn when any of its trait columns
    holds a value.
    """
    rows = tables["matrix"]
    if not rows:
        raise ValueError(f"{TABLE1_MAP_TABLES['matrix']} has no rows")
    columns = [column for column in rows[0] if column != "condition"]
    sites = list(dict.fromkeys(column.split("|")[0] for column in columns))
    values = {row["condition"]: row for row in rows}

    def drawn(condition: str, site: str) -> bool:
        return any(
            values[condition].get(f"{site}|{trait}_{side}")
            for trait in TRAIT_ORDER
            for side in ("inc", "dec")
        )

    panel = TABLE1_MAP_PANELS.get(TABLE1_MAP_FIGURES[figure])
    if panel is not None and panel.sites:
        absent = [site for site in panel.sites if site not in sites]
        if absent:
            raise ValueError(f"{figure}: {TABLE1_MAP_TABLES['matrix']} has no {absent} block")
        shown_sites = list(panel.sites)
        conditions = [c for c in values if any(drawn(c, site) for site in shown_sites)]
    else:
        wanted = set(panel.conditions or ()) if panel is not None else set(values)
        conditions = [c for c in values if c in wanted and any(drawn(c, s) for s in sites)]
        shown_sites = [site for site in sites if any(drawn(c, site) for c in conditions)]
    cells = [(c, site) for c in conditions for site in shown_sites if drawn(c, site)]
    if not cells:
        raise ValueError(f"{figure}: its tables draw no cell")
    return conditions, shown_sites, cells


CELL_NOUN = "drawn condition\N{EN DASH}site cell"


def table1_map_text(figure: str, metrics: Mapping[str, Any]) -> tuple[str, str, str]:
    """A Table 1 map slide's title, takeaway and caveat, from the mean shares and study
    counts drawn with the map (#2596). The maps describe; nothing in them is tested, so the
    text counts the drawn cells whose increased-signature mean share is the larger one."""
    tables = metrics["table1_maps"]
    # Without the images' provenance the text says so, and the build stops (#2637)
    record = metrics.get("table1_map_record")
    drawn = record["figures"][TABLE1_MAP_FIGURES[figure]] if record else {}
    conditions, sites, cells = table1_map_cut(figure, tables)
    values = {row["condition"]: row for row in tables["matrix"]}
    counts = {row["condition"]: row for row in tables["study_counts"]}
    members = metrics.get("trait_member_ids") or {}
    studies = [int(counts[condition][f"{site}|{TRAIT_ORDER[0]}_inc"]) for condition, site in cells]
    # Per trait: cells with the larger mean share in increased signatures, in decreased ones,
    # and cells holding both shares; a side without trait signal is blank, not zero (#2617)
    tallies: dict[str, tuple[int, int, int]] = {}
    for trait in TRAIT_ORDER:
        up = down = compared = 0
        for condition, site in cells:
            inc = values[condition].get(f"{site}|{trait}_inc")
            dec = values[condition].get(f"{site}|{trait}_dec")
            if inc and dec:
                compared += 1
                up += float(inc) > float(dec)
                down += float(inc) < float(dec)
        tallies[trait] = (up, down, compared)

    def label(trait: str) -> str:
        # The name the map itself draws, so slide and figure agree (#2618)
        return heatmap_axis_label(trait, members)

    panel = TABLE1_MAP_PANELS.get(TABLE1_MAP_FIGURES[figure])
    where = (
        f"{panel.subtitle[:1].upper()}{panel.subtitle[1:]}"
        if panel is not None
        else "Condition \N{MULTIPLICATION SIGN} body site"
    )
    # A neutral title: the view and what it draws; no trait is picked out after looking at
    # the cells (#2635)
    title = (
        f"{where}: Table 1 trait shares in increased and decreased signatures, "
        f"{plural(len(cells), CELL_NOUN)}"
    )

    def tally(trait: str) -> str:
        # Each trait's own denominator: the cells holding both of its shares (#2632)
        up, down, compared = tallies[trait]
        equal = compared - up - down
        return f"{label(trait)} {up} vs {down} of {compared}" + (
            f" ({equal} equal)" if equal else ""
        )

    absent = [c for c in (panel.conditions or ()) if c not in conditions] if panel else []
    takeaway = (
        f"{plural(len(conditions), 'condition')} \N{MULTIPLICATION SIGN} "
        f"{plural(len(sites), 'body-site block')} ({listing(sites)}); "
        f"{plural(len(cells), CELL_NOUN)}, each from "
        + (
            f"{min(studies)}\N{EN DASH}{max(studies)}"
            if min(studies) != max(studies)
            else str(min(studies))
        )
        + " studies. Of the cells holding both shares of a "
        "trait, those with the larger mean share in increased vs decreased signatures: "
        + "; ".join(tally(trait) for trait in TRAIT_ORDER)
        + "."
        + (f" {drawn.get('missing_note') or f'Not drawn: {listing(absent)}.'}" if absent else "")
    )
    if record is None:
        return title, takeaway, "Not drawn: run `just table1-map-slides` (#2637)."
    grouped = not TABLE1_MAP_LAYOUTS[TABLE1_MAP_FIGURES[figure]].listed
    return title, takeaway, table1_map_caveat(record, drawn, grouped=grouped)


def table1_map_caveat(record: Mapping[str, Any], drawn: Mapping[str, Any], *, grouped: bool) -> str:
    """What the publication maps state in their headers, for a slide whose image has none
    (#2637). ``grouped`` maps separate the row clusters by gaps. The full sentences and the
    BugSigDB vintage are in the image's provenance. table1_label_problem limits the length."""
    conditions, sites = drawn["left_out"]["condition"], drawn["left_out"]["body_site"]
    rare_sites = f"{sites['labels']} rarer sites ({sites['profile_percent']}%)"
    named_sites = sum(site != OTHER_LABEL for site in drawn["body_sites"])
    return (
        "Descriptive map, not a test: each cell is a study-level mean share of trait assertions "
        "(rollups can count one taxon many times), not abundance or a patient trait. "
        "Blank: not sampled, too few studies or no trait signal. Each trait has its own colour "
        f"scale, cut at its {record['range_quantile']:.0%} quantile "
        f"({plural(drawn['saturated'], 'share')} above it). "
        + ("Gaps split row clusters. " if grouped else "")
        + f"Excluded: {record['excluded_pairs']} experiment pairs without retained annotations on "
        "a side. "
        f"Drawn: {drawn['conditions']} of {conditions['total']} conditions and {named_sites} of "
        f"{sites['total']} body sites in the data. {conditions['labels']} rarer conditions "
        f"({conditions['profile_percent']}% of profiles) are on no map; "
        + (
            f"{OTHER_LABEL} pools {rare_sites}."
            if drawn["other_drawn"]
            else f"{rare_sites} are not drawn."
        )
    )


def wrapped_lines(text: str, size: float, width: float, weight: str = "normal") -> int:
    """How many lines a text takes on a slide, breaking at spaces."""
    count, line = 1, ""
    for word in text.split():
        longer = f"{line} {word}".strip()
        if line and table1_map_text_width(longer, size, weight) > width:
            count, line = count + 1, word
        else:
            line = longer
    return count


def figure_box_height(title: str, takeaway: str, caveat: str) -> float:
    """The height a slide's CSS leaves its figure, in px: the page less its padding, gaps and
    footer, the header (tag and title) and the note (takeaway and caveat)."""
    header = 2 + 15 + 7 + 32 * 1.13 * wrapped_lines(title, 32, 1520, "bold")
    notes = wrapped_lines(takeaway, 17, 1486) + wrapped_lines(caveat, 17, 1486)
    note = 2 * 9 + 3 + 17 * 1.35 * notes
    return 1000 - 2 * 28 - 3 * 10 - 86 - max(70.0, header) - max(70.0, note)


def table1_label_problem(entry: Mapping[str, Any], drawn: Mapping[str, Any]) -> str | None:
    """Why a Table 1 map's labels are smaller on its slide than the caveat, or None: longer
    text leaves the image less room (#2643)."""
    layout = drawn["layout"]
    box = figure_box_height(entry["title"], entry["takeaway"], entry["caveat"])
    label = layout["label_px"] * min(1.0, box / layout["height_px"])
    if label >= TABLE1_MAP_CAVEAT_PX:
        return None
    return (
        f"its labels are {label:.1f} px on the slide, under the caveat's "
        f"{TABLE1_MAP_CAVEAT_PX:g} px: shorten the slide's text or split the map"
    )


def table1_map_record(repo: Path) -> dict[str, Any]:
    """The provenance of the Table 1 map slides in the input root; their text quotes it."""
    path = repo / TABLE1_MAP_PROVENANCE
    if not path.exists():
        raise FileNotFoundError(
            f"missing {path}: draw the slides' maps with `just table1-map-slides` (#2637)"
        )
    # Read without TABLES_READ: only these slides quote it
    record: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    missing = sorted(set(TABLE1_MAP_FIGURES.values()) - set(record.get("figures", {})))
    if missing:
        raise ValueError(f"{path} lacks {missing}: run `just table1-map-slides` again (#2637)")
    return record


def table1_map_revision(repo: Path) -> str | None:
    """The commit that drew the Table 1 map slides, where their code is linked (#2637)."""
    return recorded_commit(repo / TABLE1_MAP_PROVENANCE)


def table1_tables_revision(repo: Path) -> str | None:
    """The commit that ran `just table1-trait-maps` in the input root (#2619)."""
    return recorded_commit(repo / TABLE1_MAPS / "corpus_identity.json")


def table1_map_problems(repo: Path, record: Mapping[str, Any], figures: Sequence[str]) -> list[str]:
    """Why the Table 1 map slides are not the images drawn from the input root's tables
    (#2637)."""
    found = []
    for name, rel in TABLE1_MAP_INPUTS.items():
        table = repo / rel
        if not table.exists():
            found.append(f"{rel}: missing")
        elif sha256_file(table) != record.get("inputs", {}).get(name, {}).get("sha256"):
            found.append(f"{rel}: not the file the maps were drawn from")
    outputs = record.get("outputs", {})
    for rel in figures:
        for shown in (rel, rel.removesuffix(".png") + ".svg"):
            name = shown.removeprefix(TABLE1_MAP_SLIDES)
            path = repo / shown
            if name not in outputs or not path.exists() or sha256_file(path) != outputs[name]:
                found.append(f"{shown}: not the file that was drawn")
    return found


def table1_map_unverified(
    repo: Path, entries: Sequence[Mapping[str, Any]], trees: Mapping[str, Mapping[str, str]]
) -> dict[str, list[tuple[str, str]]]:
    """Why the Table 1 slides shown do not show current maps, by figure: the slide images
    (#2637), and the tables and direction-shift figure `just table1-trait-maps` draws
    (#2619)."""
    found: dict[str, list[tuple[str, str]]] = {}
    shown = {entry["figure_file_path"]: entry for entry in entries}
    maps = [rel for rel in TABLE1_MAP_FIGURES if rel in shown]
    if maps:
        record = table1_map_record(repo)
        reasons = table1_map_problems(repo, record, maps)
        stale = table1_code_problem(
            table1_map_revision(repo), "mtp.table1_map_slides", "just table1-map-slides", trees
        )
        for figure in maps:
            small = table1_label_problem(
                shown[figure], record["figures"][TABLE1_MAP_FIGURES[figure]]
            )
            found[figure] = [
                ("Table 1 map slides", reason) for reason in (*reasons, stale, small) if reason
            ]
    stale = table1_code_problem(
        table1_tables_revision(repo), "mtp.table1_trait_maps", "just table1-trait-maps", trees
    )
    if stale:
        for figure in (*maps, *({TABLE1_SHIFT_FIGURE} & shown.keys())):
            found.setdefault(figure, []).append(("Table 1 trait maps", stale))
    return {figure: reasons for figure, reasons in found.items() if reasons}


def table1_map_slide_text(figure: str, metrics: Mapping[str, Any]) -> dict[str, str]:
    """table1_map_text as a slide's fields."""
    title, takeaway, caveat = table1_map_text(figure, metrics)
    return {
        "title": merged_facultative_text(title, metrics),
        "takeaway": merged_facultative_text(takeaway, metrics),
        "caveat": merged_facultative_text(caveat, metrics),
    }


# The rerun tables behind the Main slides carried over from the September decks, so that no
# number on them is inherited from the earlier manifests (#2544). Paths are relative to the
# input root; each slide lists the ones its text reads as its quoted tables.
INVESTIGATION_DIR = "trait-visualization/trait-profile-investigation/"
SIX_DIR = f"{INVESTIGATION_DIR}six-shared-traits/"
PD_DIR = f"{INVESTIGATION_DIR}PD-cellulose/"
PAIRED_POOLED = f"{INVESTIGATION_DIR}trait_profile_paired_contrast_trait_stats_pooled.tsv"
DIRECTION_CONTRASTS = f"{SIX_DIR}six_shared_trait_condition_body_site_direction_contrasts.tsv"
TRAIT_PATTERN_MATRIX = f"{SIX_DIR}six_shared_trait_condition_body_site_trait_pattern_matrix.tsv"
GROUP_HIV_TABLE = f"{SIX_DIR}six_shared_trait_grouped_hiv_sensitivity.tsv"
# Figures that draw HIV infection beside other conditions, by folder and name; their slides say
# HIV_SHORT_NOTE (#2605). The tests read most of them from the committed tables of drawn rows.
HIV_FIGURES = frozenset(
    f"{folder}/{name}.png"
    for folder, names in {
        "tufte_plates": (
            "tufte_plate4_diverging_condition_trait_triangulation",
            "tufte_plate5_anatomical_oxygen_polarity_and_switchers",
        ),
        "guild_maps": ("guild_condition_body_site_heatmap",),
        "guild_sankeys": ("oxygen_guild_sankey_combined",),
        "six_trait_sankeys": ("six_trait_sankey_increased", "six_trait_sankey_decreased"),
        "table1_map_slides": (
            "table1_map_condition_body_site_heatmap",
            "table1_map_focus_feces",
            "table1_map_focus_feces_other",
        ),
        "trait-visualization": ("condition_trait_module_clustered_heatmap",),
        "bsdb-taxa-only": ("condition_taxon_clustered_heatmap_top40x100",),
        "PD-cellulose": ("pd_condition_taxon_trait_network",),
        "oral": ("oral_six_trait_heatmap",),
        "six-shared-traits": (
            "six_shared_traits_increased_individual_conditions_profile_sankey",
            "six_shared_traits_decreased_individual_conditions_profile_sankey",
            "six_shared_traits_increased_individual_conditions_cytoscape_hub_graph",
            "six_shared_traits_decreased_individual_conditions_cytoscape_hub_graph",
            "six_shared_traits_decreased_individual_conditions_condition_body_site_trait_pattern_heatmap",
            *(
                "six_shared_traits_individual_conditions_condition_body_site_signed_direction_"
                f"contrast_{page}"
                for page in (
                    "heatmap",
                    "clustered_heatmap",
                    "heatmap_page_01",
                    "heatmap_page_04",
                    "heatmap_page_06",
                )
            ),
        ),
        "aerobe-enrichment-v2": (
            "condition_body_site_guild_map_v2",
            "condition_target_taxa_stacked_bar",
            "target_taxa_condition_breakdown_bar",
        ),
        "anaerobe-depletion-v2": (
            "condition_body_site_guild_map",
            "condition_body_site_guild_map_v2",
            "target_taxa_condition_breakdown_bar",
        ),
        "all-bugsigdb-condition-body-site-maps": (
            "all_bugsigdb_increased_profile_condition_body_site_map_v2",
            "all_bugsigdb_decreased_profile_condition_body_site_map_v2",
        ),
        "profile-condition-bars": (
            "condition_depleted_profile_signal_diagram",
            "condition_depleted_signal_vs_coverage_scatter",
            "condition_depleted_trait_signal_heatmap",
        ),
    }.items()
    for name in names
)
ECO_SUMMARY = f"{PD_DIR}pd_ecological_reporter_combined_condition_trait_summary.tsv"
ECO_SELECTION = f"{PD_DIR}pd_ecological_reporter_combined_condition_selection.tsv"
PD_TRAIT_TESTS = f"{PD_DIR}pd_condition_taxon_trait_network_condition_trait_tests.tsv"
PD_TAXON_TESTS = f"{PD_DIR}pd_condition_taxon_trait_network_condition_taxon_tests.tsv"
SPECIES_HEATMAP = f"{PD_DIR}pd_species_six_traits_influence_heatmap"
SPECIES_MANIFEST = f"{SPECIES_HEATMAP}_manifest.json"
SPECIES_CELLS = f"{SPECIES_HEATMAP}_cells.tsv"
CONTRIBUTOR_TAXA = f"{PD_DIR}pd_trait_contributors_heatmap_taxa.tsv"
CONTRIBUTOR_CANDIDATES = f"{PD_DIR}pd_trait_contributors_selected_taxa.tsv"
SIGNED_HEATMAP_PAGE = (
    f"{SIX_DIR}six_shared_traits_individual_conditions_condition_body_site_signed_direction_"
    "contrast_heatmap_page_{page:02d}.png"
)
# The September oral-contrast slide showed page 4, which does not hold its cell; the slide
# now shows the page the contrasts table places the cell on (#2544).
SEPTEMBER_ORAL_PAGE = SIGNED_HEATMAP_PAGE.format(page=4)
INDIVIDUAL_CONTRAST = "individual_conditions_direction_contrast"
FACULTATIVE_ID = "METPO:1000608"
COCCUS_ID = "METPO:1000668"
CELLULOSE_ID = "METPO:2000103|GO:0030245"


def shared_sankey_table(direction: str, kind: str) -> str:
    """A shared high-support six-trait Sankey's table: its selected pairs or display edges."""
    return f"{SIX_DIR}six_shared_traits_{direction}_shared_high_support_profile_sankey_{kind}.tsv"


def load_inherited_tables(repo: Path) -> dict[str, Any]:
    """The tables the carried-over Main slides' text reads, beyond the contrasts and test
    tables load_rerun_metrics reads for other slides (#2544)."""
    return {
        "trait_pattern_matrix": read_tsv(repo / TRAIT_PATTERN_MATRIX),
        "shared_sankeys": {
            direction: {
                kind: read_tsv(repo / shared_sankey_table(direction, kind))
                for kind in ("selected_pairs", "display_edges")
            }
            for direction in ("increased", "decreased")
        },
        "eco_summary": read_tsv(repo / ECO_SUMMARY),
        "eco_selection": read_tsv(repo / ECO_SELECTION),
        "species_heatmap": {
            "manifest": read_json(repo / SPECIES_MANIFEST),
            "cells": read_tsv(repo / SPECIES_CELLS),
        },
        "contributors": {
            "heatmap_taxa": read_tsv(repo / CONTRIBUTOR_TAXA),
            "selected_taxa": read_tsv(repo / CONTRIBUTOR_CANDIDATES),
        },
        # The Table 1 maps' tables, which replace PR #173's numbers on their slides (#2596)
        "table1_maps": {kind: read_tsv(repo / rel) for kind, rel in TABLE1_MAP_TABLES.items()},
    }


def family_cells(total: int, tested: int) -> str:
    """A BH family's cells and, when not all were tested, how many were: the rest enter the
    family at p = 1 (#2572)."""
    untested = "" if tested == total else f", {tested:,} of them tested and the rest held at p = 1"
    return f"{total:,} cells{untested}"


def screen_family(metrics: Mapping[str, Any]) -> str:
    """The full two-sided individual-condition screen's BH family (#2572)."""
    return family_cells(metrics["ind_total_tests"], metrics["ind_tested"])


# Each carried-over Main slide's figure, by file name, and the tables its text reads (#2544)
INHERITED_SLIDE_TABLES: dict[str, list[str]] = {
    "trait_profile_paired_contrast_infographic.png": [PAIRED_POOLED, TRAIT_COLUMNS.as_posix()],
    **{
        f"six_shared_traits_{direction}_shared_high_support_profile_sankey.png": [
            DIRECTION_CONTRASTS,
            *([GROUP_HIV_TABLE] if direction == "increased" else []),
            shared_sankey_table(direction, "selected_pairs"),
            shared_sankey_table(direction, "display_edges"),
        ]
        for direction in ("increased", "decreased")
    },
    "pd_ecological_reporter_combined.png": [ECO_SUMMARY, ECO_SELECTION],
    "pd_condition_taxon_trait_network.png": [PD_TRAIT_TESTS, PD_TAXON_TESTS],
    **{
        f"six_shared_traits_{direction}_individual_conditions_condition_body_site_trait_"
        "pattern_heatmap.png": [TRAIT_PATTERN_MATRIX, DIRECTION_CONTRASTS, TRAIT_COLUMNS.as_posix()]
        for direction in ("increased", "decreased")
    },
    Path(SEPTEMBER_ORAL_PAGE).name: [DIRECTION_CONTRASTS],
    "pd_species_six_traits_influence_heatmap.png": [SPECIES_MANIFEST, SPECIES_CELLS],
    "pd_trait_contributors_species_family_dot_heatmap.png": [
        CONTRIBUTOR_TAXA,
        CONTRIBUTOR_CANDIDATES,
    ],
}
NUMBER_WORDS = (
    "zero",
    "one",
    "two",
    "three",
    "four",
    "five",
    "six",
    "seven",
    "eight",
    "nine",
    "ten",
    "eleven",
    "twelve",
    "thirteen",
    "fourteen",
    "fifteen",
)
RANK_PLURALS = {"species": "species", "genus": "genera", "family": "families"}


def count_word(count: int) -> str:
    """'Four' for 4, as a sentence starts; digits past fifteen."""
    return NUMBER_WORDS[count].capitalize() if 0 <= count < len(NUMBER_WORDS) else str(count)


def one_row(rows: Iterable[Mapping[str, str]], what: str, **match: str) -> Mapping[str, str]:
    """The single row matching every given column; a slide that quotes it stops the build
    when there is none or several (#639)."""
    found = [r for r in rows if all(r.get(column) == value for column, value in match.items())]
    if len(found) != 1:
        raise ValueError(f"{what}: {len(found)} rows match {match}, expected one")
    return found[0]


def only_value(rows: Iterable[Mapping[str, str]], column: str, what: str) -> str:
    """The value a column holds in every row; rows that disagree stop the build."""
    values = {r[column] for r in rows}
    if len(values) != 1:
        raise ValueError(f"{what}: {column} holds {sorted(values)}, expected one value")
    return values.pop()


def rank_noun(rank: str, count: int) -> str:
    """'family' or 'families'."""
    return rank if count == 1 else RANK_PLURALS.get(rank, f"{rank}s")


def rank_counts(rows: Iterable[Mapping[str, str]]) -> dict[str, int]:
    """Taxa by rank, species first."""
    counts: dict[str, int] = {}
    for row in rows:
        counts[row["rank"]] = counts.get(row["rank"], 0) + 1
    return {rank: counts[rank] for rank in sorted(counts, key=lambda r: (r != "species", r))}


def shown_trait(row: Mapping[str, str], metrics: Mapping[str, Any]) -> str:
    """A trait as the slides name it: METPO:1000608 by its recorded members (#2471), cellulose
    and halophily short."""
    trait_id = row.get("trait_id") or row.get("trait", "")
    label = row["trait_label"]
    if trait_id:
        label = re.sub(rf"\s*\(?{re.escape(trait_id)}\)?$", "", label) or label
    label = display_trait_label(
        trait_id, label, (metrics.get("trait_member_ids") or {}).get(trait_id)
    )
    return TRAIT_SHORT.get(label, label)


def paired_infographic_text(metrics: dict[str, Any]) -> tuple[str, str, str]:
    """The paired-contrast infographic's slide, from the pooled table it draws (#2544): its
    pairs, studies and correction family, and which q level each Table 1 trait reaches."""
    by_id = {r["trait"]: r for r in metrics["paired_contrasts"]["pooled"]}
    missing = [trait for trait in TABLE1_TRAIT_IDS if trait not in by_id]
    if missing:
        raise ValueError(f"{PAIRED_POOLED} has no row for {missing}")
    rows = [by_id[trait] for trait in TABLE1_TRAIT_IDS]
    what = PAIRED_POOLED
    pairs = int(only_value(rows, "pair_count", what))
    nonzero = int(only_value(rows, "n_nonzero_experiments", what))
    studies = int(float(only_value(rows, "study_count", what)))
    family = int(only_value(rows, "correction_family_size", what))
    member_ids = metrics.get("trait_member_ids")
    n = len(rows)

    def at_level(column: str) -> tuple[str, list[dict[str, str]]]:
        passing = [r for r in rows if float(r[column]) <= 0.001]
        count = f"all {count_word(n).lower()}" if len(passing) == n else f"{len(passing)} of {n}"
        return count, [r for r in rows if r not in passing]

    experiment, experiment_rest = at_level("q_value")
    study, study_rest = at_level("study_q_value")

    def rest(others: list[dict[str, str]], column: str) -> str:
        named = [f"{trait_names([r], member_ids)} q = {p_text(float(r[column]))}" for r in others]
        return f" ({'; '.join(named)})" if named else ""

    # The title's verb follows the experiment-level calls, and it counts pairs (#2567)
    differing = sum(float(r["q_value"]) <= 0.05 for r in rows)
    if differing == n:
        subject = f"{count_word(n)} traits\N{RIGHT SINGLE QUOTATION MARK} annotation shares differ"
    elif differing:
        subject = (
            f"{differing} of {n} traits\N{RIGHT SINGLE QUOTATION MARK} annotation shares differ"
        )
    else:
        subject = "No trait\N{RIGHT SINGLE QUOTATION MARK}s annotation share differs"
    title = f"{subject} across {pairs:,} increased/decreased signature pairs"
    takeaway = (
        f"Experiment level: {experiment} traits have BH q ≤ 0.001"
        f"{rest(experiment_rest, 'q_value')} across {pairs:,} increased/decreased experiment "
        f"pairs ({nonzero:,} with a nonzero annotation total) from {studies:,} studies, BH over "
        f"{family:,} traits. Study level: {study} have q ≤ 0.001"
        f"{rest(study_rest, 'study_q_value')}."
    )
    caveat = (
        "Pooled across conditions and body sites, so these comparisons do not isolate "
        "individual conditions; pairs from one study are not independent, which the "
        "study-level test addresses by averaging each study's pairs first."
    )
    return title, takeaway, caveat


def group_hiv_dependent(metrics: Mapping[str, Any]) -> list[dict[str, str]]:
    """The grouped results that pass BH only with every HIV comparison, or only without those that
    are not HIV versus control (#2605)."""
    rows = [r for r in metrics["grouped_hiv"] if r["view_key"] == "grouped_direction_contrast"]
    dependent = [
        r
        for r in rows
        if r["selected_after_bh_all_contrasts"] != r["selected_after_bh_hiv_vs_control"]
    ]
    if len({r["condition"] for r in dependent}) != 1:
        raise ValueError(
            f"{GROUP_HIV_TABLE}: the HIV experiments do not decide one group's results"
        )
    return dependent


def group_hiv_text(metrics: Mapping[str, Any]) -> str:
    """Which grouped findings depend on the owner's inclusion rule, and how the other choice
    changes them (#2605)."""
    dependent = group_hiv_dependent(metrics)
    used, other = "all_contrasts", "hiv_vs_control"
    change, verb = "without the HIV comparisons other than HIV versus control", "rises"
    if GROUPS_HIV_VS_CONTROL_ONLY:
        used, other = other, used
        change, verb = "with the other HIV comparisons too", "falls"
    before, after = (
        sum(
            r[f"selected_after_bh_{choice}"] == "True"
            for r in metrics["grouped_hiv"]
            if r["view_key"] == "grouped_direction_contrast"
        )
        for choice in (used, other)
    )
    group = dependent[0]["condition"].lower().replace(" ", "-")
    traits = [r["trait_label"].split()[0] for r in dependent]
    changes = listing(
        [
            f"from {float(r[f'fisher_q_value_{used}']):.3f} to "
            f"{float(r[f'fisher_q_value_{other}']):.3f} for {trait}"
            for r, trait in zip(dependent, traits, strict=True)
        ]
    )
    return (
        f"The {group} {listing(traits)} findings depend on the inclusion rule: {change}, "
        f"{before} significant associations become {after}; BH q {verb} {changes}."
    )


def shared_sankey_caveat(metrics: dict[str, Any], direction: str) -> str:
    """A shared high-support six-trait Sankey's caveat, from its selected pairs and display
    edges and the grouped BH family of the contrasts table (#2544)."""
    tables = metrics["shared_sankeys"][direction]
    pairs, edges = len(tables["selected_pairs"]), tables["display_edges"]
    if not pairs or not edges:
        raise ValueError(f"the {direction} shared high-support Sankey has no pairs or links")
    traits = len({edge["trait_id"] for edge in edges})
    links = (
        f"{count_word(traits)} colored trait links per selected condition\N{EN DASH}site pair"
        if len(edges) == traits * pairs
        else f"Colored links for {traits} traits"
    )
    family = family_cells(metrics["grp_total_tests"], metrics["grp_tested"])
    return (
        f"{links}: {pairs} pairs, {len(edges)} links. Width is positive-z profile support; "
        f"grouped BH family = {family}."
    )


def eco_selection_caveat(metrics: dict[str, Any]) -> str:
    """The PD ecological-reporter slide's caveat, from the condition-selection table (#2544)."""
    selected = metrics["eco_selection"]
    if not selected:
        raise ValueError(f"{ECO_SELECTION} selects no condition")
    rules: dict[str, int] = {}
    for row in selected:
        rules[row["selection_rule"]] = rules.get(row["selection_rule"], 0) + 1
    if len(rules) == 1:
        reason = f"selected because {next(iter(rules))}"
    else:
        # Each rule with the conditions it selects, so none reads as met by all (#2573)
        reason = "selected by one of these rules: " + "; ".join(
            f"{rule} ({plural(count, 'condition')})" for rule, count in sorted(rules.items())
        )
    return (
        f"Shown: {len(selected)} conditions, {reason}. The intervals "
        "are unadjusted, and the data-derived composite is exploratory."
    )


ECO_CELLULOSE = "cellulose catabolic process"
ECO_COMPOSITE = "ecological-reporter composite"


def eco_reporter_text(metrics: dict[str, Any]) -> tuple[str, str]:
    """The PD ecological-reporter slide's title and takeaway: PD's cellulose and composite
    contrasts, and how many other shown conditions have the same signs, from the condition
    summary and selection tables (#2569)."""
    selected = metrics["eco_selection"]
    pd_rows = [r for r in selected if r["is_parkinsons_disease"] == "True"]
    if len(pd_rows) != 1:
        raise ValueError(f"{ECO_SELECTION}: {len(pd_rows)} Parkinson's disease rows, expected one")
    others = [r["condition"] for r in selected if r["is_parkinsons_disease"] != "True"]

    def pair(condition: str) -> tuple[Mapping[str, str], Mapping[str, str]]:
        def cell(trait: str) -> Mapping[str, str]:
            return one_row(metrics["eco_summary"], ECO_SUMMARY, condition=condition, trait=trait)

        return cell(ECO_CELLULOSE), cell(ECO_COMPOSITE)

    def sign(row: Mapping[str, str]) -> int:
        value = float(row["study_weighted_mean_contrast"])
        return int(value > 0) - int(value < 0)

    def signs(rows: tuple[Mapping[str, str], Mapping[str, str]]) -> tuple[int, int]:
        return sign(rows[0]), sign(rows[1])

    pd_cellulose, pd_composite = pair(pd_rows[0]["condition"])
    pd_signs = signs((pd_cellulose, pd_composite))
    flipped = (-pd_signs[0], -pd_signs[1])
    same, opposite, both_exclude = 0, 0, 0
    for condition in others:
        rows = pair(condition)
        if signs(rows) == pd_signs:
            same += 1
            both_exclude += all(r["ci_excludes_zero"] == "True" for r in rows)
        elif signs(rows) == flipped:
            opposite += 1
    mixed = len(others) - same - opposite
    rest = [f"{opposite} the opposite signs"] if opposite else []
    rest += [f"{mixed} one sign each or a zero contrast"] if mixed else []
    title = (
        f"PD\N{RIGHT SINGLE QUOTATION MARK}s cellulose and reporter-composite signs recur in "
        f"{same} of {len(others)} other shown fecal conditions"
    )
    takeaway = (
        "PD's increased-minus-decreased paired contrast is "
        f"{float(pd_cellulose['study_weighted_mean_contrast']):+.3f} for cellulose and "
        f"{float(pd_composite['study_weighted_mean_contrast']):+.3f} for the reporter composite "
        f"across {pd_cellulose['paired_study_count']} paired studies. Of the {len(others)} other "
        f"conditions shown, {same} have the same signs{', ' if rest else ''}{listing(rest)}; "
        f"{both_exclude} of those {same} have both descriptive 95% intervals excluding zero."
    )
    return title, takeaway


def pd_network_caveat(metrics: dict[str, Any]) -> str:
    """The PD network slide's caveat, from the condition-trait test family (#2544)."""
    family = metrics["pd_net_family_rows"]
    if not family:
        raise ValueError(f"{PD_TRAIT_TESTS} has no test family")
    conditions = len({r["condition"] for r in family})
    traits = len({r.get("trait_id") or r["trait"] for r in family})
    test = only_value(family, "test", PD_TRAIT_TESTS)
    grid = (
        f"{plural(traits, 'trait')} \N{MULTIPLICATION SIGN} {plural(conditions, 'condition')}"
        if traits * conditions == len(family)
        else "condition\N{EN DASH}trait pairs"
    )
    return (
        f"Across {plural(conditions, 'fecal condition')}: one study-level {test} per tested "
        "condition and trait, "
        f"BH over all {len(family)} ({grid}; {metrics['pd_net_tested']} tested, "
        f"{metrics['pd_net_untested']} not tested). These are annotation scores."
    )


def narrow_family_text(
    metrics: dict[str, Any], direction: str, condition: str, trait_id: str
) -> tuple[str, str, str]:
    """A one-sided individual-condition trait-pattern view's slide, from its family in the
    pattern matrix and the full two-sided screen in the contrasts table (#2544)."""
    view = f"{direction}_individual_conditions"
    family = [r for r in metrics["trait_pattern_matrix"] if r["view_key"] == view]
    if not family:
        raise ValueError(f"{TRAIT_PATTERN_MATRIX} has no {view} rows")
    where = {"condition": condition, "body_site_group": "Feces", "trait_id": trait_id}
    cell = one_row(family, f"{TRAIT_PATTERN_MATRIX} {view}", **where)
    full = one_row(metrics["contrasts"], DIRECTION_CONTRASTS, view_key=INDIVIDUAL_CONTRAST, **where)

    def name(row: Mapping[str, str]) -> str:
        site = "" if row["body_site_group"] == "Feces" else f" ({row['body_site_group']})"
        short = CONDITION_SHORT.get(row["condition"], row["condition"])
        return f"{short} {shown_trait(row, metrics)}{site}"

    def selected(row: Mapping[str, str]) -> bool:
        return row["selected_after_bh"] == "True"

    def q_of(row: Mapping[str, str]) -> float:
        return float(row["fisher_q_value"])

    label = name(cell)
    narrow, wide = selected(cell), selected(full)
    if narrow and wide:
        title = f"{label} passes both testing families"
    elif narrow:
        title = f"{label} passes only the narrower trait screen"
    elif wide:
        title = f"{label} passes only the full two-sided screen"
    else:
        title = f"{label} passes neither testing family"
    survivors = sorted((r for r in family if selected(r)), key=q_of)
    if not survivors:
        passing = "no cell passes BH"
    elif len(survivors) == 1:
        only = survivors[0]
        passing = f"the only cell passing BH is {name(only)} (q = {sci(q_of(only))})"
    else:
        passing = f"{len(survivors)} cells pass BH: " + listing(
            [f"{name(r)} (q = {sci(q_of(r))})" for r in survivors]
        )
    takeaway = (
        f"This one-sided view ({direction} signatures, individual conditions) is a "
        f"{len(family)}-test BH family: {label} has nominal p = "
        f"{sci(float(cell['fisher_p_value']))}, q = {p_text(q_of(cell))}"
        f"{', selected' if narrow else ', not selected'}; {passing}."
    )
    caveat = (
        f"In the full two-sided screen (BH over {screen_family(metrics)}), {label} "
        f"has nominal p = {sci(float(full['fisher_p_value']))}, q = {p_text(q_of(full))}"
        f"{', selected' if wide else ', not selected'}. These are overlapping analyses; do not "
        "substitute "
        "the narrower-family call for the main analysis."
    )
    return title, takeaway, caveat


def oral_contrast_text(metrics: dict[str, Any]) -> tuple[str, str, str, str]:
    """The oral coccus contrast's slide and the heatmap page that draws its cell, from the
    contrasts table (#2544)."""
    row = one_row(
        metrics["contrasts"],
        DIRECTION_CONTRASTS,
        view_key=INDIVIDUAL_CONTRAST,
        condition="Squamous cell carcinoma",
        body_site_group="Oral cavity / dental",
        trait_id=COCCUS_ID,
    )
    page = row.get("heatmap_page", "")
    if not page.isdigit():
        raise ValueError(f"{DIRECTION_CONTRASTS}: the oral coccus cell is on no heatmap page")
    effect = float(row["increased_minus_decreased_positive_fraction"]) * 100
    sign = "\N{MINUS SIGN}" if effect < 0 else "+"
    passes = row["selected_after_bh"] == "True"
    if passes:
        title = "The oral coccus contrast passes FDR"
    elif abs(effect) >= 50:
        title = "The oral coccus contrast is large but misses FDR significance"
    else:
        title = "The oral coccus contrast misses FDR significance"
    takeaway = (
        f"Squamous cell carcinoma \N{MULTIPLICATION SIGN} oral/dental: coccus effect "
        f"{sign}{abs(effect):.1f} percentage points (increased minus decreased positive-profile "
        f"share), {row['study_count']} studies; nominal p = "
        f"{p_text(float(row['fisher_p_value']))}, "
        f"BH q = {p_text(float(row['fisher_q_value']))} over {screen_family(metrics)}."
    )
    caveat = (
        "This raw condition label is distinct from \N{LEFT DOUBLE QUOTATION MARK}Oral squamous "
        "cell carcinoma.\N{RIGHT DOUBLE QUOTATION MARK}"
        + ("" if passes else " No adjusted oral association is established.")
    )
    return title, takeaway, caveat, SIGNED_HEATMAP_PAGE.format(page=int(page))


def species_heatmap_text(metrics: dict[str, Any]) -> tuple[str, str, str]:
    """The PD species influence heatmap's slide, from its manifest and cells (#2544)."""
    manifest = metrics["species_heatmap"]["manifest"]
    cells = metrics["species_heatmap"]["cells"]
    n_cells = int(manifest["cells"])
    if len(cells) != n_cells:
        raise ValueError(f"{SPECIES_CELLS} has {len(cells)} cells; its manifest says {n_cells}")
    species = int(manifest["species"])
    covering = sum(
        _has_finite(c, "ci95_low")
        and _has_finite(c, "ci95_high")
        and float(c["ci95_low"]) <= 0 <= float(c["ci95_high"])
        for c in cells
    )
    intervals = (
        f"All {n_cells} descriptive 95% intervals include zero."
        if covering == n_cells
        else f"{covering} of {n_cells} descriptive 95% intervals include zero."
    )
    # A leave-one-species-out influence check, not an intervention (#2568)
    title = f"Leaving out any of {count_word(species).lower()} PD species: " + (
        f"all {n_cells} influence intervals include zero"
        if covering == n_cells
        else f"{covering} of {n_cells} influence intervals include zero"
    )
    takeaway = (
        f"{count_word(species)} retained species span {n_cells} trait cells; "
        f"{manifest['displayed_cells']} exceed the display threshold (|mean influence| > "
        f"{manifest['absolute_influence_display_threshold_z']} z). {intervals}"
    )
    caveat = (
        "Outlines mark direct annotation. Full-vector taxon removal changes numerator and "
        "denominator; contributions are not additive."
    )
    return title, takeaway, caveat


def contributors_heatmap_text(metrics: dict[str, Any]) -> tuple[str, str, str]:
    """The PD trait-contributor dot heatmap's slide, from its retained and candidate taxa
    (#2544)."""
    shown = metrics["contributors"]["heatmap_taxa"]
    candidates = metrics["contributors"]["selected_taxa"]
    if not shown or not candidates:
        raise ValueError(f"{CONTRIBUTOR_TAXA} or {CONTRIBUTOR_CANDIDATES} is empty")
    points = [100 * float(r["max_absolute_direction_share_difference"]) for r in shown]
    # The generator's cut, stated so that "large" has a definition (#2566)
    cut = 100 * MIN_LARGE_DIRECTION_SHARE_DIFFERENCE
    if min(points) < cut:
        raise ValueError(f"{CONTRIBUTOR_TAXA} shows a taxon below the {cut:g}-point cut")
    shown_by_rank = rank_counts(shown)
    candidates_by_rank = rank_counts(candidates)
    ranks = listing(
        [
            f"{shown_by_rank.get(rank, 0)} of {count} {rank_noun(rank, count)}"
            for rank, count in candidates_by_rank.items()
        ]
    )
    title = (
        f"{count_word(len(shown))} taxa differ by ≥ {cut:g} percentage points in PD contributor "
        "share"
    )
    takeaway = (
        f"{count_word(len(shown))} of {len(candidates)} candidate taxa ({ranks}) are shown: "
        "those whose largest increased\N{EN DASH}decreased contributor-share difference across "
        f"the traits is ≥ {cut:g} percentage points (range {min(points):.1f}\N{EN DASH}"
        f"{max(points):.1f})."
    )
    caveat = (
        "Grey retains unresolved mass. The specificity strip is PD minus other-feces prevalence "
        "in percentage points; counts remain descriptive."
    )
    return title, takeaway, caveat


# The counts the plates record for the slides that quote them (#579, #640). A record from
# older plates lacks some, so the build is a review build that prints "?" (#682).
PLATE_COUNT_KEYS = (
    "matrix_taxa",
    "trait_count",
    "table1_concordant",
    "screened_traits",
    "three_arm_additional",
    "three_arm_concordant",
    "three_arm_strict_by",
    "ora_inverted",
    "not_concordant",
    "forest_traits",
    "plate4_conditions",
    "plate4_traits",
    "plate4_leads",
    "plate2_bh_rows",
    "plate2_comparators",
)


# What a plate record drawn before the current generator needs (#2563)
REDRAW_PLATES = "redraw them with `just figure-review-plates`"


def plate_count(metrics: dict[str, Any], key: str) -> str:
    return str(metrics["plate_counts"].get(key, "?"))


def record_problems(
    counts: Mapping[str, Any],
    cellulose_classifier: str | None,
    contrast_classifier: str,
    *,
    matrix_taxa: int | None = None,
    trait_count: int | None = None,
    study_bh_traits: int | None = None,
    plate_files: Sequence[str] = (),
) -> list[str]:
    """Why the records the slides quote disagree: a plate count the plates did not record
    (#682), plates drawn under file names the slides no longer show (#2459), plate
    matrix/trait counts that disagree with the deck's (#988), or cellulose_decr tables built
    on another contrast classifier than the Table 1 text (#679). Each is a review reason of
    its own (#704). Plates drawn by an older generator name the recipe that redraws them
    (#2563)."""
    found = [
        f'the plates record no {key} count, so its slides would print "?" (#682); {REDRAW_PLATES}'
        for key in PLATE_COUNT_KEYS
        if key not in counts
    ]
    retired = sorted(name for name in plate_files if f"{PLATES_DIR}{name}" in RENAMED_FIGURES)
    if retired:
        found.append(
            f"the plates carry the retired file names {', '.join(retired)}, which the slides "
            f"no longer show (#2459); {REDRAW_PLATES}"
        )
    if matrix_taxa is not None and "matrix_taxa" in counts and counts["matrix_taxa"] != matrix_taxa:
        found.append(
            f"the plates record matrix_taxa={counts['matrix_taxa']} and the deck "
            f"reads {matrix_taxa} (#988)"
        )
    if trait_count is not None and "trait_count" in counts and counts["trait_count"] != trait_count:
        found.append(
            f"the plates record trait_count={counts['trait_count']} and the deck "
            f"reads {trait_count} (#988)"
        )
    drawn = counts.get("plate2_bh_rows")
    if study_bh_traits is not None and drawn is not None and drawn != study_bh_traits:
        found.append(
            f"Plate II draws {drawn} study-BH rows and the pooled table has {study_bh_traits} "
            "study-BH traits (#2548)"
        )
    if cellulose_classifier != contrast_classifier:
        found.append(
            f"the cellulose_decr tables use {cellulose_classifier} and the Table 1 text "
            f"{contrast_classifier} (#679)"
        )
    return found


def three_arm_text(metrics: dict[str, Any]) -> str:
    """Tufte Plate VII's takeaway, from the counts the plates record (#579, #640, #685)."""
    counts = metrics["plate_counts"]

    def count(key: str) -> str:
        return plate_count(metrics, key)

    def traits(key: str, what: str) -> str:
        n = counts.get(key)
        return f"{'?' if n is None else n} trait{'' if n == 1 else 's'} {what}"

    other = counts.get("not_concordant")
    return (
        f"{count('table1_concordant')} of the 6 original Table 1 traits (★) pass all 3 arms "
        f"with concordant direction; screening all {count('screened_traits')} traits finds "
        f"{count('three_arm_additional')} more 3-arm-concordant traits "
        f"({count('three_arm_concordant')} in all at study BH q ≤ 0.05; "
        f"{count('three_arm_strict_by')} at strict BY q ≤ 0.05) plus "
        + traits(
            "ora_inverted",
            "whose paired and sign-test directions agree while ORA points the other way",
        )
        + (f" and {traits('not_concordant', 'whose arms disagree otherwise')}" if other else "")
        + "."
    )


def tested_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Traits with a study-level q-value: the family the stratum's BH ran over.

    The producer fills a missing study p with 1 before BH, so a trait whose test was not run
    stays in this family (#1568); ``untested_family_rows`` counts those members.
    """
    return [r for r in rows if _has_finite(r, "study_q_value")]


def untested_family_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Members of the stratum's BH family whose study test was not run (#1568)."""
    return [
        r
        for r in tested_rows(rows)
        if r.get("study_test_status", "tested") != "tested"
        or ("study_p_value" in r and not _has_finite(r, "study_p_value"))
    ]


def study_bh_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Traits passing study-level BH q ≤ 0.05, by mean Δz (increased minus decreased)."""
    passing = [r for r in tested_rows(rows) if float(r["study_q_value"]) <= 0.05]
    return sorted(passing, key=mean_dz)


def mean_dz(row: dict[str, str]) -> float:
    return float(row["study_mean_increased_minus_decreased"])


def credited_note(entry: Mapping[str, Any], note: str) -> str:
    """A slide's note led by its design credit, when it has one (#2512)."""
    credit = entry.get("design_credit")
    return f"Design: {credit}. {note}" if credit else note


def credit_caveats(slides: Sequence[dict[str, Any]]) -> None:
    """End each credited slide's caveat with its design credit: the caveat is printed on the
    slide and kept in the manifest and the figure provenance, which the source note is not
    (#2537, #2538)."""
    for slide in slides:
        credit = slide.get("design_credit")
        if credit and not slide["caveat"].endswith(f"Design: {credit}."):
            slide["caveat"] = f"{slide['caveat']} Design: {credit}."


def merged_facultative_text(text: str, metrics: Mapping[str, Any]) -> str:
    """``text`` with METPO:1000608's raw name replaced by its display name from the recorded
    members, as the plates and tables name it (#2530)."""
    raw = "facultatively aerobic"
    shown = display_trait_label(
        "METPO:1000608", raw, (metrics.get("trait_member_ids") or {}).get("METPO:1000608")
    )
    return text.replace(raw, shown)


def trait_names(
    rows: list[dict[str, str]], member_ids: Mapping[str, Sequence[str]] | None = None
) -> str:
    """Trait names as Plate II shows them, e.g. "raffinose (carbon source)" (#607, #617), with
    METPO:1000608 named from its recorded members, as the plates name it (#2525)."""

    def name(row: dict[str, str]) -> str:
        # trait_label ends with the trait's ID, e.g. "xylan catabolic process GO:0045493"
        label = row["trait_label"].rsplit(" ", 1)[0]
        # The merged METPO:1000608 column reads as the plates and tables label it (#2525)
        trait = row.get("trait", "")
        label = display_trait_label(trait, label, (member_ids or {}).get(trait))
        carbon_source = row.get("trait", "").startswith("METPO:2000006|")
        return f"{label} (carbon source)" if carbon_source else label

    return listing([name(r) for r in rows])


def pooled_study_bh_count(metrics: Mapping[str, Any]) -> int | None:
    """The pooled table's study-BH traits, which Plate II must draw (#2548); None when the
    metrics hold no paired-contrast tables to check against."""
    pooled = (metrics.get("paired_contrasts") or {}).get("pooled")
    return None if pooled is None else len(study_bh_rows(pooled))


def plate_two_selection_reason(metrics: dict[str, Any]) -> str:
    """What Plate II draws: every pooled study-BH trait and the comparators the plates
    record (#2548). A comparator is selected on the pooled test and may pass study BH in a
    stratum, so the text names the pooled test (#2561)."""
    passing = len(study_bh_rows(metrics["paired_contrasts"]["pooled"]))
    comparators = metrics["plate_counts"].get("plate2_comparators")
    return (
        "Tufte small-multiples forest plot of all "
        f"{plural(passing, 'pooled study-BH trait')} (study q ≤ 0.05) plus "
        f"{'?' if comparators is None else plural(comparators, 'comparator')} not significant "
        "in the pooled study test (study q > 0.05), drawn in a separate block, across 4 "
        "anatomical strata."
    )


def paired_contrast_title(metrics: dict[str, Any]) -> str:
    """Tufte Plate II's slide title, read from the pooled table (#607)."""
    passing = study_bh_rows(metrics["paired_contrasts"]["pooled"])
    verb = "passes" if len(passing) == 1 else "pass"
    return (
        f"Tufte Plate II: {plural(len(passing), 'trait')} {verb} study-level BH pooled, by "
        "direction and body site"
    )


def paired_contrast_text(metrics: dict[str, Any]) -> str:
    """Tufte Plate II's takeaway, read from the stratum tables (#556, #608)."""
    contrasts = metrics["paired_contrasts"]
    passing = study_bh_rows(contrasts["pooled"])
    lower = [r for r in passing if mean_dz(r) < 0]
    higher = [r for r in passing if mean_dz(r) > 0][::-1]
    level = [r for r in passing if mean_dz(r) == 0]
    subject = "the annotation z-score"
    sides = []
    if lower:
        sides.append(
            f"in {len(lower)} {subject} is higher in decreased signatures "
            f"(mean Δz < 0: {trait_names(lower, metrics.get('trait_member_ids'))})"
        )
    if higher:
        sides.append(
            f"in {len(higher)} {'it' if lower else subject} is higher in increased signatures "
            f"(Δz > 0), led by {trait_names(higher[:3], metrics.get('trait_member_ids'))}"
        )
    if level:
        sides.append(f"in {len(level)} the mean Δz is 0")
    pooled = contrasts["pooled"]
    tested = len(tested_rows(pooled))
    untested = len(untested_family_rows(pooled))
    feces = len(study_bh_rows(contrasts["feces"]))
    scope = (
        f"Of {plural(tested, 'trait')} in the pooled study BH family ({untested} not tested)"
        if untested
        else f"Of {plural(tested, 'trait')} tested pooled"
    )
    head = (
        f"{scope}, {len(passing)} "
        f"{'passes' if len(passing) == 1 else 'pass'} study-level BH q ≤ 0.05 ({feces} in Feces)"
    )
    return f"{head}: {'; '.join(sides)}." if sides else f"{head}."


def paired_contrast_caveat(metrics: dict[str, Any]) -> str:
    """Tufte Plate II's caveat: the strata without Feces, and saliva's nominal nitrate sign."""
    contrasts = metrics["paired_contrasts"]

    def studies(stratum: str) -> int:
        return max(int(float(r["study_count"])) for r in contrasts[stratum])

    def nitrate(stratum: str) -> dict[str, str]:
        trait = "METPO:2000103|pathways:nitrate_reduction"
        rows: list[dict[str, str]] = [r for r in contrasts[stratum] if r["trait"] == trait]
        if len(rows) != 1:
            raise ValueError(f"the {stratum} paired-contrast table needs one {trait} row")
        return rows[0]

    saliva, feces = nitrate("saliva"), nitrate("feces")
    t_saliva, t_feces = float(saliva["study_t_statistic"]), float(feces["study_t_statistic"])
    sign = "the opposite sign to" if (t_saliva > 0) != (t_feces > 0) else "the same sign as"
    if float(saliva["study_q_value"]) <= 0.05:
        support = "at BH q ≤ 0.05"
    elif float(saliva["study_p_value"]) <= 0.05:
        support = "at a nominal p only"
    else:
        support = "without reaching nominal p ≤ 0.05"
    excluded = contrasts["feces_excluded"]
    excluded_family = len(tested_rows(excluded))
    saliva_family = len(tested_rows(contrasts["saliva"]))
    feces_family = len(tested_rows(contrasts["feces"]))

    def untested_note(stratum: str, *, paren: bool = False) -> str:
        untested = len(untested_family_rows(contrasts[stratum]))
        if not untested:
            return ""
        return f" ({untested} not tested)" if paren else f", {untested} not tested"

    return (
        f"Without Feces ({studies('feces_excluded')} studies), {len(study_bh_rows(excluded))} "
        f"of {plural(excluded_family, 'trait')}{untested_note('feces_excluded', paren=True)} "
        f"pass study BH q ≤ 0.05; in "
        f"Saliva ({studies('saliva')} studies), {len(study_bh_rows(contrasts['saliva']))} of "
        f"{saliva_family}{untested_note('saliva', paren=True)}. Saliva's nitrate reduction has "
        f"{sign} "
        f"Feces' {support} (t = {t_saliva:+.2f}, nominal p = "
        f"{p_text(float(saliva['study_p_value']))}, q = "
        f"{p_text(float(saliva['study_q_value']))} over {plural(saliva_family, 'saliva test')}"
        f"{untested_note('saliva')}; Feces t = {t_feces:+.2f}, q = "
        f"{p_text(float(feces['study_q_value']))} over {plural(feces_family, 'feces test')}"
        f"{untested_note('feces')}), and no test compares the two sites."
    )


def oxygen_switch_strata(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Plate V's strata, as build_plate5 selects them: the 10 highest-ranked scoring above
    0.20 (rank_score weighs in study support) and the 10 lowest-scoring below -0.15."""

    def score(row: dict[str, str]) -> float:
        return float(row["aerobe_up_anaerobe_down_score"])

    ranked = sorted(rows, key=lambda r: -float(r["rank_score"]))
    up = [r for r in ranked if score(r) > 0.20][:10]
    down = sorted((r for r in rows if score(r) < -0.15), key=score)[:10]
    return up + down


def oxygen_switch_text(metrics: dict[str, Any]) -> str:
    """Tufte Plate V's takeaway: how the strata it shows split by site (#610)."""
    strata = oxygen_switch_strata(metrics["oxygen_switch"])

    def score(row: dict[str, str]) -> float:
        return float(row["aerobe_up_anaerobe_down_score"])

    fecal = [r for r in strata if r["body_site_display"] == "Feces"]
    other = [r for r in strata if r["body_site_display"] != "Feces"]
    exceptions = [r for r in fecal if score(r) < 0] + [r for r in other if score(r) > 0]

    def group(count: int, total: int, kind: str) -> str:
        noun, verb = ("stratum", "scores") if total == 1 else ("strata", "score")
        return f"{count} of {total} {kind} {noun} {verb}"

    counts = []
    if fecal:
        counts.append(
            f"{group(sum(score(r) > 0 for r in fecal), len(fecal), 'fecal')} aerobe-up / "
            "anaerobe-down"
        )
    if other:
        counts.append(
            f"{group(sum(score(r) < 0 for r in other), len(other), 'other')} anaerobe-up / "
            "aerobe-down"
        )
    shown = f"{len(strata)} {'stratum' if len(strata) == 1 else 'strata'}"
    text = f"Of the {shown} shown, {' and '.join(counts)}."
    if exceptions:
        listed = listing(
            [f"{r['condition']} · {r['body_site_display']} {score(r):+.2f}" for r in exceptions]
        )
        text += f" The exceptions: {listed}."
    return text


def plate_one_text(metrics: dict[str, Any]) -> tuple[str, str]:
    """Tufte Plate I's takeaway and caveat, read from the tables the plate draws (#636, #1557,
    #1559)."""
    pooled = metrics["paired_contrasts"]["pooled"]
    study_level = sum(
        float(r["study_q_value"]) <= 0.05
        for r in pooled
        if r["trait"] in TABLE1_TRAIT_IDS and r.get("study_q_value")
    )
    every = "All 6" if study_level == 6 else f"{study_level} of 6"
    halophily = metrics["pd_halo_wilcoxon"]
    cells = metrics["ind_sig_count"]
    untested = int(metrics.get("pd_net_untested") or 0)
    tested = int(metrics.get("pd_net_tested", int(metrics["pd_net_total"]) - untested))
    takeaway = (
        "Traces the 6 Table 1 traits across 6 analytical scales "
        f"({metrics['pooled_pairs']:,} paired experiments → {metrics['pooled_studies']:,} "
        f"studies → {metrics['feces_studies']:,} fecal studies → study sign tests → "
        f"{metrics['ind_total_tests']:,} individual condition\N{MULTIPLICATION SIGN}site profile "
        f"tests → {tested} fecal study Wilcoxon tests run)."
    )
    caveat = (
        f"{every} traits {'passes' if study_level == 1 else 'pass'} study-level BH q ≤ 0.05 "
        f"across {metrics['pooled_studies']:,} "
        f"studies; across {metrics['ind_conditions']} conditions \N{MULTIPLICATION SIGN} "
        f"{metrics['ind_sites']} sites (median {metrics['ind_median_studies']:g} "
        f"{'study' if metrics['ind_median_studies'] == 1 else 'studies'} per cell), "
        f"{plural(cells, 'individual profile cell')} {'is' if cells == 1 else 'are'} selected "
        "after BH (q ≤ 0.05 and the study-support rule), and PD fecal halophily reaches "
        f"nominal Wilcoxon p = {p_text(float(halophily['p_value']))} "
        f"(in the {metrics['pd_net_total']}-test "
        f"screen{_pd_untested_note(metrics, prefix=', ', suffix='')}; "
        f"BH q = {p_text(float(halophily['q_value']))})."
    )
    return takeaway, caveat


def _present_coverage_ranks(metrics: Mapping[str, Any]) -> dict[str, Mapping[str, str]]:
    """Return only rank rows present in taxa_coverage_by_rank.tsv with >0 taxa (#924)."""
    raw = metrics.get("taxa_coverage_by_rank") or {}
    return {
        rank: row for rank, row in raw.items() if int(row.get(COVERAGE_TOTAL_TAXA_COL, "0")) > 0
    }


def _oxford_listing(items: list[str]) -> str:
    """Format items as 'A', 'A and B', or 'A, B, and C'."""
    if not items:
        return ""
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return f"{items[0]} and {items[1]}"
    return f"{', '.join(items[:-1])}, and {items[-1]}"


def _extract_alias_target(row: Mapping[str, str]) -> str | None:
    """Extract canonical NCBITaxon target from a remediation string if present (#924)."""
    rem = row.get("suggested_remediation", "")
    if "NCBITaxon:" not in rem:
        return None
    target = rem.split("traits:")[-1].split("(")[0].strip()
    return target or None


def _coverage_totals(metrics: Mapping[str, Any]) -> tuple[int, int]:
    """Total taxon occurrences and unique TaxIDs from taxa_coverage_by_rank.tsv (#864, #930)."""
    ranks = _present_coverage_ranks(metrics)
    total_occ = int(
        metrics.get(
            "coverage_total_occurrences",
            sum(int(r.get(COVERAGE_TOTAL_OCC_COL, "0")) for r in ranks.values()),
        )
    )
    total_taxa = int(
        metrics.get(
            "coverage_total_taxa",
            sum(int(r.get(COVERAGE_TOTAL_TAXA_COL, "0")) for r in ranks.values()),
        )
    )
    return total_occ, total_taxa


def methods_plate_one_takeaway(metrics: Mapping[str, Any]) -> str:
    """Methods Plate I's takeaway, read from corpus and coverage tables (#755, #864, #988)."""
    total_occ, total_taxa = _coverage_totals(metrics)
    if metrics.get("retained_studies") is None or int(metrics["retained_studies"]) <= 0:
        raise ValueError("missing retained_studies count in metrics")
    if metrics.get("retained_profiles") is None or int(metrics["retained_profiles"]) <= 0:
        raise ValueError("missing retained_profiles count in metrics")
    if metrics.get("trait_bearing_taxa") is None or int(metrics["trait_bearing_taxa"]) <= 0:
        raise ValueError("missing trait_bearing_taxa count in metrics")
    retained = int(metrics["retained_studies"])
    retained_profiles = int(metrics["retained_profiles"])
    pooled = int(metrics["pooled_pairs"])
    matrix_taxa = int(metrics["matrix_taxa"])
    trait_bearing_taxa = int(metrics["trait_bearing_taxa"])
    trait_count = int(metrics["trait_count"])
    return (
        "High-level visual overview of the data ingestion funnel: "
        f"{retained:,} BugSigDB "
        f"v1.3.1 human studies ({retained_profiles:,} retained profiles, {total_occ:,} all-profile "
        f"taxon occurrences across {total_taxa:,} unique NCBI TaxIDs; "
        f"{pooled:,} paired experiments / {2 * pooled:,} paired profiles) joined to "
        f"{matrix_taxa:,} BugSigDB taxa "
        f"({trait_bearing_taxa:,} with any KG-Microbe annotation, incl. MediaDive) "
        f"\N{MULTIPLICATION SIGN} {trait_count:,} normalized traits via NCBI Taxonomy subtree "
        "rollup."
    )


def methods_plate_one_caveat(metrics: Mapping[str, Any]) -> str:
    """Methods Plate I's caveat, read from taxa_coverage_by_rank.tsv (#864, #924, #956, #982)."""
    ranks = _present_coverage_ranks(metrics)
    scope = str(metrics.get("coverage_strain_rollup") or "unrecorded")
    pop_label = format_coverage_population(metrics.get("coverage_population"))
    basis_tag = f"{COVERAGE_ANNOTATION_BASIS}, strain_rollup={scope}, {pop_label}"
    sp = ranks.get("species")
    gen = ranks.get("genus")
    fam = ranks.get("family")

    higher_part: str | None = None
    if gen is not None and fam is not None:
        gen_occ = float(gen[COVERAGE_TRAIT_BEARING_OCC_PCT_COL])
        fam_occ = float(fam[COVERAGE_TRAIT_BEARING_OCC_PCT_COL])
        gen_fam = (
            f"{gen_occ:.1f}%"
            if f"{gen_occ:.1f}" == f"{fam_occ:.1f}"
            else f"{gen_occ:.1f}%/{fam_occ:.1f}%"
        )
        higher_part = f"Genus/Family {gen_fam}"
    elif gen is not None:
        higher_part = f"Genus {float(gen[COVERAGE_TRAIT_BEARING_OCC_PCT_COL]):.1f}%"
    elif fam is not None:
        higher_part = f"Family {float(fam[COVERAGE_TRAIT_BEARING_OCC_PCT_COL]):.1f}%"

    sp_part: str | None = None
    if sp is not None:
        sp_occ = float(sp[COVERAGE_TRAIT_BEARING_OCC_PCT_COL])
        sp_unique = float(sp[COVERAGE_TRAIT_BEARING_PCT_COL])
        sp_part = f"Species {sp_occ:.1f}% occurrences / {sp_unique:.1f}% unique species"

    if higher_part is not None and sp_part is not None:
        summary = f"the rank-stratified coverage cliff ({higher_part} vs {sp_part}; {basis_tag})"
    elif sp_part is not None:
        summary = (
            f"rank-stratified coverage ({sp_part}; Genus/Family absent from rank table; "
            f"{basis_tag})"
        )
    elif higher_part is not None:
        summary = (
            f"rank-stratified coverage ({higher_part}; Species absent from rank table; {basis_tag})"
        )
    elif ranks:
        other_parts = [
            f"{r.get('display_rank', rk.capitalize())} "
            f"{float(r[COVERAGE_TRAIT_BEARING_OCC_PCT_COL]):.1f}% occurrences"
            for rk, r in ranks.items()
        ]
        summary = (
            f"rank-stratified coverage ({', '.join(other_parts)}; "
            f"Species/Genus/Family absent from rank table; {basis_tag})"
        )
    else:
        summary = "rank-stratified coverage (no non-empty rank rows in taxa_coverage_by_rank.tsv)"

    return (
        f"Highlights {summary} and defines the "
        "OR-rule oxygen/Gram guilds and 6 Table 1 focal traits."
    )


def plate_six_text(metrics: Mapping[str, Any]) -> tuple[str, str]:
    """Tufte Plate VI takeaway and caveat, read from the coverage TSVs (#864, #924, #930, #982)."""
    ranks = _present_coverage_ranks(metrics)
    scope = str(metrics.get("coverage_strain_rollup") or "unrecorded")
    pop_label = format_coverage_population(metrics.get("coverage_population"))
    basis_tag = f"{COVERAGE_ANNOTATION_BASIS}, strain_rollup={scope}, {pop_label}"
    higher_clauses = [
        f"{label} ({float(ranks[rk][COVERAGE_TRAIT_BEARING_OCC_PCT_COL]):.1f}%)"
        for rk, label in (("genus", "Genus"), ("family", "Family"))
        if rk in ranks
    ]
    sp = ranks.get("species")
    sp_clause: str | None = None
    if sp is not None:
        sp_zero_pct = float(sp[COVERAGE_ZERO_TRAIT_PCT_COL])
        sp_zero_taxa = int(sp[COVERAGE_ZERO_TRAIT_TAXA_COL])
        sp_total_taxa = int(sp[COVERAGE_TOTAL_TAXA_COL])
        sp_zero_occ_pct = float(sp[COVERAGE_ZERO_TRAIT_OCC_PCT_COL])
        sp_zero_occ = int(sp[COVERAGE_ZERO_TRAIT_OCC_COL])
        sp_total_occ = int(sp[COVERAGE_TOTAL_OCC_COL])
        sp_clause = (
            f"{sp_zero_pct:.1f}% of distinct species ({sp_zero_taxa:,}/{sp_total_taxa:,}) and "
            f"{sp_zero_occ_pct:.1f}% of species occurrences ({sp_zero_occ:,}/{sp_total_occ:,}) "
            f"have zero traits ({basis_tag})"
        )

    if higher_clauses and sp_clause is not None:
        takeaway = (
            f"{listing(higher_clauses)} occurrences in BugSigDB have high "
            f"KG-Microbe coverage, whereas {sp_clause}."
        )
    elif sp_clause is not None:
        takeaway = (
            f"In BugSigDB species-level signatures, {sp_clause} "
            "(Genus and Family ranks absent from rank table)."
        )
    elif higher_clauses:
        takeaway = (
            f"{listing(higher_clauses)} occurrences in BugSigDB have high KG-Microbe coverage "
            f"({basis_tag}; Species rank absent from rank table)."
        )
    elif ranks:
        other_clauses = [
            f"{r.get('display_rank', rk.capitalize())} "
            f"({float(r[COVERAGE_TRAIT_BEARING_OCC_PCT_COL]):.1f}%)"
            for rk, r in ranks.items()
        ]
        takeaway = (
            f"{listing(other_clauses)} occurrences in BugSigDB have recorded KG-Microbe coverage "
            f"({basis_tag}; Species, Genus, and Family ranks absent from rank table)."
        )
    else:
        takeaway = "No non-empty rank rows are present in taxa_coverage_by_rank.tsv."

    zero_rows = [
        r
        for r in (metrics.get("zero_trait_rows") or [])
        if int(r.get("signature_occurrences", "0")) > 0
    ]
    by_taxon = {r["taxon_id"]: r for r in zero_rows}
    alias_items: list[str] = []
    for row in zero_rows:
        if row.get("diagnosis_category") != "NCBI TaxID Desynchronization":
            continue
        target = _extract_alias_target(row)
        if not target:
            continue
        taxon_id = row["taxon_id"]
        name = row.get("taxon_name") or taxon_id
        occ = int(row["signature_occurrences"])
        st = int(row["study_count"])
        alias_items.append(f"{name} ({taxon_id} → {target}, {occ} occs across {st} studies)")

    esh_row = by_taxon.get("NCBITaxon:1940338")
    esh_item = (
        f"Escherichia/Shigella slash bins ({int(esh_row['signature_occurrences'])} occs)"
        if esh_row is not None
        else None
    )

    if "zero_trait_rows" in metrics:
        zero_taxa_count = len(zero_rows)
        zero_occ_count = sum(int(r["signature_occurrences"]) for r in zero_rows)
    else:
        zero_taxa_count = int(metrics.get("zero_trait_taxa", 0))
        zero_occ_count = int(metrics.get("zero_trait_occurrences", 0))

    if zero_taxa_count == 1:
        occ_noun = "occurrence" if zero_occ_count == 1 else "occurrences"
        audit_prefix = f"Auditing the 1 zero-trait taxon ({zero_occ_count:,} {occ_noun})"
    elif zero_taxa_count == 0:
        audit_prefix = "Auditing the zero-trait table (0 zero-trait taxa, 0 occurrences)"
    else:
        audit_prefix = (
            f"Auditing the top {zero_taxa_count} zero-trait taxa ({zero_occ_count:,} occurrences)"
        )

    cand_phrase = (
        "a TaxID alias candidate for review"
        if len(alias_items) == 1
        else "TaxID alias candidates for review"
    )
    if alias_items and esh_item is not None:
        caveat = (
            f"{audit_prefix} identifies {cand_phrase} "
            f"({_oxford_listing(alias_items)}) alongside {esh_item}."
        )
    elif alias_items:
        caveat = f"{audit_prefix} identifies {cand_phrase}: {_oxford_listing(alias_items)}."
    elif esh_item is not None:
        caveat = (
            f"{audit_prefix} identifies {esh_item} "
            "(no TaxID alias candidates present in top zero-trait table)."
        )
    else:
        caveat = (
            f"{audit_prefix} finds no TaxID alias or "
            "Escherichia/Shigella slash-bin candidates in top_zero_trait_bugsigdb_taxa.tsv."
        )
    return takeaway, caveat


def crc_oxygen_text(rows: list[dict[str, str]]) -> str:
    """'Colorectal cancer splits ... (Feces +0.66 vs Lower GI tract -0.94). ', from the
    oxygen-switch table, or '' when either stratum is missing (#641) or the two scores do
    not have opposite signs, which is no split (#2467)."""
    scores = {
        r["body_site_display"]: float(r["aerobe_up_anaerobe_down_score"])
        for r in rows
        if r["condition"] == "Colorectal cancer"
    }
    if "Feces" not in scores or "Lower GI tract" not in scores:
        return ""
    if scores["Feces"] * scores["Lower GI tract"] >= 0:
        return ""
    return (
        "Colorectal cancer splits by sampling compartment in O₂ switch score (Feces "
        f"{scores['Feces']:+.2f} vs Lower GI tract {scores['Lower GI tract']:+.2f}). "
    )


CRC_NON_FECAL_GI_STRATA = ("Lower GI tract", "Intestinal / GI mucosa")


def plate_five_caveat(metrics: dict[str, Any]) -> str:
    """Plate V's caveat. It says the oxygen-switch table splits the non-fecal CRC GI samples
    only when the table holds both strata (#2463)."""
    rows = metrics["oxygen_switch"]
    sites = {r["body_site_display"] for r in rows if r["condition"] == "Colorectal cancer"}
    if set(CRC_NON_FECAL_GI_STRATA) <= sites:
        pooling = (
            "pooling the colon and intestinal mucosa sites that the oxygen-switch table splits "
            f"into Lower GI tract and Intestinal / GI mucosa ({crc_mucosa_shown(metrics)})"
        )
    else:
        pooling = (
            "which the oxygen-switch table does not score as both Lower GI tract and "
            "Intestinal / GI mucosa strata on this run"
        )
    return (
        crc_oxygen_text(rows)
        + f"The cellulose deep-dive slides compare CRC stool with non-fecal GI samples, {pooling}; "
        "most of those mucosal contrasts are not patients against controls."
    )


def plate_five_selection_reason(rows: list[dict[str, str]]) -> str:
    """Why Plate V is in the deck; it names the CRC polarity inversion only when the table
    shows one, Feces and Lower GI tract scores of opposite sign (#2463, #2467)."""
    if crc_oxygen_text(rows):
        return (
            "Tufte synthesis plate of the lumenal-vs-mucosal/oral oxygen polarity inversion "
            "and genus switchers."
        )
    return "Tufte synthesis plate of oxygen-switch scores by body site and genus switchers."


def crc_mucosa_shown(metrics: dict[str, Any]) -> str:
    """Whether Plate V shows the CRC Intestinal / GI mucosa stratum (#641)."""
    shown = any(
        r["condition"] == "Colorectal cancer" and r["body_site_display"] == "Intestinal / GI mucosa"
        for r in oxygen_switch_strata(metrics["oxygen_switch"])
    )
    return f"the second is {'' if shown else 'not '}among the strata shown"


def prior_label(url: str, studies: Mapping[str, dict[str, str]]) -> str:
    """A prior-result link's label, saying when the study is in the analysed corpus (#641)."""
    match = re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", url)
    if match is None:
        return url
    pmid = match.group(1)
    study = studies.get(pmid)
    if study is None:
        return f"PubMed {pmid}"
    doi = f" · DOI {study['doi']}" if study.get("doi") else ""
    return (
        f"PubMed {pmid} ({study.get('publication_year', '')}){doi} · a study in the analysed "
        f"corpus (bsdb:{pmid})"
    )


def moved_figure(row: dict[str, str]) -> None:
    """Point a September Table 1 map slide at the map `just table1-trait-maps` draws on
    main, with that recipe's script and the table its text is rebuilt from (#614, #2596)."""
    figure = MOVED_FIGURES[row["figure_file_path"]]
    row["figure_file_path"] = figure
    row["code_path"] = (
        TABLE1_MAP_CODE if figure in TABLE1_MAP_FIGURES else "scripts/create_table1_trait_maps.py"
    )
    row["methods_path"] = TABLE1_MAPS_METHODS
    row["evidence_path"] = (
        TABLE1_MAP_TABLES["matrix"]
        if figure in TABLE1_MAP_FIGURES
        else f"{TABLE1_MAPS}table1_traits_direction_shift.tsv"
    )
    row["source_note"] = (
        "The September decks showed PR #173's copy of this map from methods/figures/; this "
        "slide shows the one `just table1-trait-maps` draws on main (#614, #2596)."
    )
    if figure in TABLE1_MAP_FIGURES:
        # The September tags named PR #173's profile-enrichment outlines (#2596)
        row["tag"] = table1_map_tag(figure)


def table1_map_tag(figure: str) -> str:
    """A Table 1 map slide's tag: the view main's recipe draws."""
    panel = TABLE1_MAP_PANELS.get(TABLE1_MAP_FIGURES[figure])
    view = panel.subtitle if panel is not None else "condition \N{MULTIPLICATION SIGN} body site"
    return f"Noel · Table 1 trait map · {view}"


def redirect_figure(entry: Mapping[str, str], september: str, repo: Path) -> None:
    """Stop when a carried-over slide shows another figure than its September one and that
    figure is not in the input root (#2544). Its provenance record is built from the figure
    shown, like every other (#2594)."""
    shown = entry["figure_file_path"]
    if shown == september:
        return
    if not (figure_root(repo, shown) / shown).exists():
        raise FileNotFoundError(f"missing {shown}, which the slide of {september} now shows")


def update_previous_slide_text(
    row: dict[str, str], metrics: dict[str, Any]
) -> tuple[str, str, str]:
    """Update title, takeaway, and caveat for previous slides where rerun metrics changed."""
    fig_path = row["figure_file_path"]
    title = row["title"]
    takeaway = row["takeaway"]
    caveat = row["caveat"]
    by_key = metrics["contrasts_by_key"]

    # Check if this is one of the 18 appendix Sankeys with a display_edges.tsv
    ev_path = row.get("evidence_path", "")
    if ev_path.endswith("_display_edges.tsv"):
        st = metrics["sankey_stats"].get(Path(ev_path).name)
        if st:
            # Update numbers if needed
            if "six_shared_traits_increased_profile_sankey.png" in fig_path:
                title = (
                    f"Feces accounts for {st['feces_pct']}% of displayed increased-profile support"
                )
                takeaway = (
                    f"{st['feces_support']:,} of {st['total_support']:,} displayed positive-z "
                    "memberships "
                    f"connect to Feces ({st['feces_pct']}%); {st['links']} links span "
                    f"{st['n_conds']} condition groups and {st['n_sites']} sites."
                )
            elif "six_shared_traits_decreased_profile_sankey.png" in fig_path:
                title = (
                    f"Feces accounts for {st['feces_pct']}% of displayed decreased-profile support"
                )
                takeaway = (
                    f"{st['feces_support']:,} of {st['total_support']:,} displayed positive-z "
                    "memberships "
                    f"connect to Feces ({st['feces_pct']}%); {st['links']} links span "
                    f"{st['n_conds']} condition groups and {st['n_sites']} sites."
                )
            elif "six_shared_traits_increased_trait_lanes_profile_sankey.png" in fig_path:
                title = f"Six trait lanes retain {st['links']} increased-profile links"
                takeaway = (
                    f"{st['feces_support']:,} of {st['total_support']:,} displayed positive-z "
                    "memberships "
                    f"connect to Feces ({st['feces_pct']}%); {st['links']} links span "
                    f"{st['n_conds']} condition groups and {st['n_sites']} sites."
                )
            elif "six_shared_traits_decreased_trait_lanes_profile_sankey.png" in fig_path:
                title = f"Six trait lanes retain {st['links']} decreased-profile links"
                takeaway = (
                    f"{st['feces_support']:,} of {st['total_support']:,} displayed positive-z "
                    "memberships "
                    f"connect to Feces ({st['feces_pct']}%); {st['links']} links span "
                    f"{st['n_conds']} condition groups and {st['n_sites']} sites."
                )
            elif (
                "six_shared_traits_increased_individual_conditions_profile_sankey.png" in fig_path
                or "six_shared_traits_decreased_individual_conditions_profile_sankey.png"
                in fig_path
            ):
                title = (
                    f"{st['n_conds']} conditions connect to {st['n_sites']} body-site groups "
                    "across six traits"
                )
                takeaway = (
                    f"{st['links']} selected trait links connect {st['n_conds']} individual "
                    "conditions to "
                    f"{st['n_sites']} body-site groups; {st['feces_pct']}% of displayed positive-z "
                    "memberships are fecal."
                )
            else:
                # Single-trait sankeys
                trait_short_map = {
                    # The merged METPO:1000608 label, as elsewhere in the deck (#2471)
                    "facultatively_aerobic": display_trait_label(
                        "METPO:1000608",
                        "facultatively aerobic",
                        metrics.get("trait_member_ids", {}).get("METPO:1000608"),
                    ),
                    "cellulose_catabolic_process": "cellulose",
                    "coccus_shaped": "coccus",
                    "sphere_shaped": "sphere-shaped",
                    "arsenate_reduction": "arsenate-reduction",
                    "moderately_halophilic": "halophily",
                }
                for prefix, t_short in trait_short_map.items():
                    if Path(fig_path).name.startswith(prefix):
                        title = (
                            f"Feces accounts for {st['feces_pct']}% of displayed {t_short} support"
                        )
                        takeaway = (
                            f"{st['feces_support']:,} of {st['total_support']:,} displayed "
                            "positive-z memberships "
                            f"connect to Feces ({st['feces_pct']}%); {st['links']} links span "
                            f"{st['n_conds']} condition groups and {st['n_sites']} sites."
                        )
                        break

    # Specific Main slides with rerun numbers
    if fig_path.endswith(
        "six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_heatmap_page_01.png"
    ):
        pd_cell = by_key.get(
            (
                "individual_conditions_direction_contrast",
                "Parkinson's disease",
                "Feces",
                "cellulose catabolic process",
            )
        )
        hiv_cell = by_key.get(
            (
                "individual_conditions_direction_contrast",
                "HIV infection",
                "Feces",
                "cellulose catabolic process",
            )
        )
        crc_cell = by_key.get(
            (
                "individual_conditions_direction_contrast",
                "Colorectal cancer",
                "Feces",
                "cellulose catabolic process",
            )
        )
        cells = [("PD", pd_cell), ("HIV", hiv_cell), ("colorectal cancer", crc_cell)]
        if pd_cell and hiv_cell and crc_cell:
            favored = [
                name
                for name, cell in cells
                if cell["selected_after_bh"] == "True"
                and float(cell["increased_minus_decreased_positive_fraction"]) < 0
            ]
            other_way = [
                name
                for name, cell in cells
                if cell["selected_after_bh"] == "True"
                and float(cell["increased_minus_decreased_positive_fraction"]) >= 0
            ]
            if favored:
                title = (
                    "More cellulose-positive profiles among decreased fecal signatures in "
                    f"{listing(favored)}"
                )
            elif other_way:
                title = (
                    "No cellulose fecal profile contrast passes BH toward decreased signatures; "
                    f"{listing(other_way)} {'passes' if len(other_way) == 1 else 'pass'} the "
                    "other way"
                )
            else:
                title = (
                    "No cellulose fecal profile contrast in PD, HIV or colorectal cancer passes BH"
                )
            takeaway = "Profile-level Fisher BH q for cellulose-positive profiles: " + ", ".join(
                f"{name} {float(cell['fisher_q_value']):.5f} "
                f"({arrow(float(cell['increased_minus_decreased_positive_fraction']))})"
                for name, cell in cells
            )
            caveat = (
                "PD = Parkinson\N{RIGHT SINGLE QUOTATION MARK}s disease. Positive z-scores "
                "describe trait annotations; "
                f"profile-level Fisher tests use a {metrics['ind_total_tests']:,}-row BH family."
                f"{fragile_sentence(metrics)}"
            )

    elif fig_path.endswith(
        "six_shared_traits_grouped_condition_body_site_signed_direction_contrast_heatmap.png"
    ):
        n_grp_sig = metrics["grp_sig_count"]
        n_grp_tot = metrics["grp_total_tests"]
        num_words = {
            1: "One",
            2: "Two",
            3: "Three",
            4: "Four",
            5: "Five",
            6: "Six",
            7: "Seven",
            8: "Eight",
            9: "Nine",
            10: "Ten",
            11: "Eleven",
            12: "Twelve",
            13: "Thirteen",
            14: "Fourteen",
            15: "Fifteen",
        }
        w = num_words.get(n_grp_sig, str(n_grp_sig))
        dependent = count_word(len(group_hiv_dependent(metrics))).lower()
        title = (
            f"{w} grouped trait associations pass FDR; {dependent} "
            f"{'more ' if GROUPS_HIV_VS_CONTROL_ONLY else ''}depend on which HIV comparisons count"
        )
        takeaway = (
            f"{w} cells pass the {n_grp_tot:,}-row Benjamini\N{EN DASH}Hochberg false "
            "discovery rate (FDR) correction; grouped labels summarize related conditions."
        )
        caveat = f"{caveat} {group_hiv_text(metrics)}"

    elif fig_path.endswith("six_shared_traits_combined_shared_high_support_profile_sankey.png"):
        r = by_key.get(
            (
                "grouped_direction_contrast",
                "Neurologic / cognitive disease",
                "Feces",
                "moderately halophilic",
            )
        )
        if r:
            inc_p = round(float(r["increased_positive_fraction"]) * 100)
            dec_p = round(float(r["decreased_positive_fraction"]) * 100)
            qv = float(r["fisher_q_value"])
            takeaway = (
                f"Neurologic/cognitive group: halophily z > 0 in {inc_p}% of increased and "
                f"{dec_p}% of decreased fecal profiles (grouped-screen q = {qv:.4f})."
            )

    elif fig_path.endswith("six_shared_traits_increased_shared_high_support_profile_sankey.png"):
        r = by_key.get(
            ("grouped_direction_contrast", "Infectious disease", "Feces", "coccus shaped")
        )
        if r:
            inc_p = round(float(r["increased_positive_fraction"]) * 100)
            dec_p = round(float(r["decreased_positive_fraction"]) * 100)
            qv = float(r["fisher_q_value"])
            takeaway = (
                f"Infectious-disease group: coccus z > 0 in {inc_p}% of increased and "
                f"{dec_p}% of decreased fecal profiles (grouped-screen q = {qv:.4f})."
            )
        else:
            raise ValueError(f"{DIRECTION_CONTRASTS} has no infectious-disease fecal coccus row")
        title = "Infectious-disease coccus finding depends on which HIV comparisons count"
        caveat = f"{shared_sankey_caveat(metrics, 'increased')} {group_hiv_text(metrics)}"

    elif fig_path.endswith("six_shared_traits_decreased_shared_high_support_profile_sankey.png"):
        r = by_key.get(
            (
                "grouped_direction_contrast",
                "Neurologic / cognitive disease",
                "Feces",
                "cellulose catabolic process",
            )
        )
        if r:
            inc_p = round(float(r["increased_positive_fraction"]) * 100)
            dec_p = round(float(r["decreased_positive_fraction"]) * 100)
            qv = float(r["fisher_q_value"])
            takeaway = (
                f"Neurologic/cognitive group: cellulose z > 0 in {dec_p}% of decreased and "
                f"{inc_p}% of increased fecal profiles (grouped-screen q = {qv:.5f})."
            )
        else:
            raise ValueError(f"{DIRECTION_CONTRASTS} has no neurologic fecal cellulose row")
        caveat = shared_sankey_caveat(metrics, "decreased")

    elif fig_path.endswith("pd_ecological_reporter_combined.png"):
        title, takeaway = eco_reporter_text(metrics)
        caveat = eco_selection_caveat(metrics)

    elif fig_path.endswith("pd_condition_taxon_trait_network.png"):
        w_row = metrics.get("pd_halo_wilcoxon")
        if w_row:
            mean_c = float(w_row["mean_contrast"])
            q_val = float(w_row["q_value"])
            p_val = float(w_row["p_value"])
            n_st = w_row["paired_study_count"]
            if q_val <= 0.05:
                title = "Study-level testing links PD fecal signatures to halophily"
                takeaway = (
                    f"PD moderately halophilic scores rise by {mean_c:.3f} across {n_st} paired "
                    f"studies (BH q = {q_val:.5f}); {taxon_family_text(metrics)}."
                )
            else:
                leads = "leads" if metrics.get("pd_net_lead") is w_row else "in"
                on_p, shared = pd_net_lead_tie(metrics, w_row)
                title = (
                    f"PD halophily {leads} the {metrics['pd_net_total']}-test study-level fecal "
                    f"screen{on_p} ({_pd_untested_note(metrics, prefix='', suffix='; ')}"
                    f"BH q = {q_val:.3g}{shared})"
                )
                takeaway = (
                    f"PD moderately halophilic scores change by {mean_c:+.3f} across {n_st} "
                    f"paired studies ({w_row['positive_study_count']} up vs "
                    f"{w_row['negative_study_count']} down, nominal p = {p_val:.2e}, BH q = "
                    f"{q_val:.4f}); {taxon_family_text(metrics)}."
                )
        else:
            raise ValueError(f"{PD_TRAIT_TESTS} has no PD moderately halophilic row")
        caveat = pd_network_caveat(metrics)

    elif fig_path.endswith("pd_exploratory_taxa_six_traits_influence_heatmap.png"):
        title, takeaway, caveat = exploratory_heatmap_text(metrics)

    elif fig_path.endswith("trait_profile_paired_contrast_infographic.png"):
        title, takeaway, caveat = paired_infographic_text(metrics)

    elif fig_path.endswith(
        "six_shared_traits_increased_individual_conditions_condition_body_site_trait_pattern_"
        "heatmap.png"
    ):
        title, takeaway, caveat = narrow_family_text(
            metrics, "increased", "Parkinson's disease", FACULTATIVE_ID
        )

    elif fig_path.endswith(
        "six_shared_traits_decreased_individual_conditions_condition_body_site_trait_pattern_"
        "heatmap.png"
    ):
        title, takeaway, caveat = narrow_family_text(metrics, "decreased", "COVID-19", CELLULOSE_ID)

    elif fig_path == SEPTEMBER_ORAL_PAGE:
        # The slide shows the page that draws its cell (#2544)
        title, takeaway, caveat, row["figure_file_path"] = oral_contrast_text(metrics)

    elif fig_path.endswith("pd_species_six_traits_influence_heatmap.png"):
        title, takeaway, caveat = species_heatmap_text(metrics)

    elif fig_path.endswith("pd_trait_contributors_species_family_dot_heatmap.png"):
        title, takeaway, caveat = contributors_heatmap_text(metrics)

    elif fig_path == SEPTEMBER_INFOGRAPHIC:
        # The slide shows the infographic redrawn from the rerun's ORA table, its text from
        # that figure's provenance; a deck without it stops here (#2599)
        record = metrics.get("ora_summary_record")
        if record is None:
            raise FileNotFoundError(
                f"missing {ORA_SUMMARY_PROVENANCE} in the input root: the slide of {fig_path} "
                "shows the figure `just ora-summary-figures` draws (#2599)"
            )
        title, takeaway, caveat = ora_summary_text(record, ORA_SUMMARY_INFOGRAPHIC)
        row.update(ora_summary_fields(record, ORA_SUMMARY_INFOGRAPHIC))

    elif fig_path.endswith("table1_traits_direction_shift.png"):
        title, takeaway, caveat = direction_shift_text(metrics)

    elif fig_path in TABLE1_MAP_FIGURES:
        # Main's map of the September slide's view, worded from its tables (#2596)
        title, takeaway, caveat = table1_map_text(fig_path, metrics)

    elif fig_path == "data/derived/guild_maps/guild_condition_body_site_heatmap.png":
        test = metrics.get("mcnemar")
        if test:
            # An exact McNemar test with equal discordant counts has p = 1, so the
            # nominal threshold alone decides; the title names it (R3, #1701).
            title = (
                "Oxygen-guild discordance is asymmetric across studies at nominal p < 0.05"
                if test.p_value < 0.05
                else "Oxygen-guild discordance across studies"
            )
            takeaway = (
                f"Discordant study counts are {test.aerobe_up_anaerobe_down} versus "
                f"{test.anaerobe_up_aerobe_down}: paired odds ratio {test.odds_ratio:.3f}; "
                f"exact McNemar nominal p = {sci(test.p_value)}, 1 test."
            )

    # A carried-over Main slide quotes only the tables its text is rebuilt from (#2544)
    quoted = (
        table1_map_quoted_tables()
        if fig_path in TABLE1_MAP_FIGURES
        else INHERITED_SLIDE_TABLES.get(Path(fig_path).name)
    )
    if quoted:
        row["quoted_tables"] = json.dumps(quoted)
    # The earlier manifests name METPO:1000608 the old way (#2530)
    return (
        merged_facultative_text(title, metrics),
        merged_facultative_text(takeaway, metrics),
        merged_facultative_text(caveat, metrics),
    )


# The six Table 1 traits, as the paired-contrast tables name them.
TABLE1_TRAIT_IDS = (
    "METPO:1000608",
    "METPO:2000103|GO:0030245",
    "METPO:1000668",
    "METPO:2000103|pathways:arsenate_reduction",
    "METPO:1000683",
    "METPO:1000623",
)
CONDITION_SHORT = {
    "Parkinson's disease": "PD",
    "HIV infection": "HIV",
    "Colorectal cancer": "CRC",
}
TRAIT_SHORT = {"cellulose catabolic process": "cellulose", "moderately halophilic": "halophily"}


def _nominal_p_clause(row: Mapping[str, str]) -> str:
    return f"nominal p = {p_text(float(row['p_value']))}" if _has_p(row) else "not tested"


def _estimable_effect(row: Mapping[str, str]) -> bool:
    return (
        _has_p(row)
        and _has_finite(row, "coefficient")
        and _has_finite(row, "ci_low")
        and _has_finite(row, "ci_high")
    )


def pd_direction_caveat(
    model: dict[str, str],
    positive: dict[str, str],
    model_rows: Sequence[Mapping[str, str]] | None = None,
) -> str:
    """The study-clustered test of a PD-specific cellulose direction, from its model rows.

    ``model`` is the cellulose z-score outcome; ``positive`` the share of profiles with a
    positive z-score, which the figure's right panel plots (#590, #608, #1430, #1560, #1561,
    #1563, #1566, #1587, #1589).
    """
    rows = (model, positive)
    tested = [r for r in rows if _has_p(r)]
    if model_rows is not None:
        total: int | None = sum(_has_p(r) for r in model_rows)
    elif _has_finite(model, "n_tests"):
        total = int(model["n_tests"])
    else:
        total = None
    count = (
        f"{len(tested)} of its {plural(total, 'nominal test')} shown"
        if total
        else f"{plural(len(tested), 'nominal test')} shown"
    )
    shown = [
        _has_p(r)
        and _has_finite(r, "coefficient")
        and float(r["p_value"]) < 0.05
        and float(r["coefficient"]) > 0
        for r in rows
    ]
    against = [
        _has_p(r)
        and _has_finite(r, "coefficient")
        and float(r["p_value"]) < 0.05
        and float(r["coefficient"]) < 0
        for r in rows
    ]
    if not tested:
        verdict = "neither measure was tested"
    elif len(tested) == 1:
        verdict = "only one measure was tested"
    elif any(against):
        verdict = "at least one measure points the other way"
    elif all(shown):
        verdict = "a PD-specific direction is shown at nominal p < 0.05"
    elif any(shown):
        verdict = "a PD-specific direction is shown at nominal p < 0.05 for one measure only"
    else:
        verdict = "a PD-specific direction is not shown at nominal p < 0.05"
    z_clause = (
        f"{signed(float(model['coefficient']), 2)} cellulose z (95% CI "
        f"{signed(float(model['ci_low']), 2)} to {signed(float(model['ci_high']), 2)}, "
        f"{_nominal_p_clause(model)})"
        if _estimable_effect(model)
        else f"{signed(float(model['coefficient']), 2)} cellulose z (CI not estimable, "
        f"{_nominal_p_clause(model)})"
        if _has_finite(model, "coefficient") and _has_p(model)
        else f"{signed(float(model['coefficient']), 2)} cellulose z (CI and test not estimable)"
        if _has_finite(model, "coefficient")
        else f"not estimable for cellulose z ({_nominal_p_clause(model)})"
    )
    pos_clause = (
        f"{signed(100 * float(positive['coefficient']))} percentage points (95% CI "
        f"{signed(100 * float(positive['ci_low']))} to {signed(100 * float(positive['ci_high']))}"
        f", {_nominal_p_clause(positive)})"
        if _estimable_effect(positive)
        else f"{signed(100 * float(positive['coefficient']))} percentage points "
        f"(CI not estimable, {_nominal_p_clause(positive)})"
        if _has_finite(positive, "coefficient") and _has_p(positive)
        else f"{signed(100 * float(positive['coefficient']))} percentage points "
        "(CI and test not estimable)"
        if _has_finite(positive, "coefficient")
        else f"not estimable ({_nominal_p_clause(positive)})"
    )
    return (
        "Exploratory PD diagnostic. Its profile-level Fisher test treats the profiles of one "
        "study as independent. In the study-clustered model "
        f"(pd_cellulose_interaction_model.tsv, {count}), "
        f"the extra PD effect in decreased feces is {z_clause}, and {pos_clause} in the share of "
        f"profiles with cellulose z > 0 that the right panel plots, so {verdict}."
    )


def pd_profiles_text(metrics: dict[str, Any]) -> str:
    """'130 increased vs 123 decreased fecal profiles', the lollipop's population (#641)."""
    summary = metrics["pd_six_trait_summary"]

    def counts(column: str) -> str:
        values = sorted({int(r[column]) for r in summary})
        return str(values[0]) if len(values) == 1 else f"{values[0]}\N{EN DASH}{values[-1]}"

    return (
        f"{counts('increased_profiles')} increased vs {counts('decreased_profiles')} decreased "
        "fecal profiles"
    )


def survivor_text(metrics: dict[str, Any]) -> str:
    """The profile-level Fisher FDR survivors with their direction, read from the table."""
    rows = metrics["ind_sig_rows"]
    listed = ", ".join(
        f"{CONDITION_SHORT.get(r['condition'], r['condition'])}"
        f"{'' if r['body_site_group'] == 'Feces' else ' ' + r['body_site_group']} "
        f"{TRAIT_SHORT.get(r['trait_label'], r['trait_label'])} "
        f"{arrow(float(r['increased_minus_decreased_positive_fraction']))}"
        for r in rows
    )
    noun = "survivor" if len(rows) == 1 else "survivors"
    return f"the {len(rows)} profile Fisher FDR {noun} (★ q ≤ 0.05: {listed})"


def get_new_slides_metadata(metrics: dict[str, Any]) -> list[dict[str, Any]]:
    """Metadata for the Methods plates, the Tufte plates and the newly generated figures."""
    new_slides: list[dict[str, Any]] = [
        # --- Section 0A: Two High-Level Visual Methods Architecture Plates ---
        {
            "owner": "Marcin / Noel / Ilyas / Jed",
            "title": "Methods Plate I: BugSigDB \N{MULTIPLICATION SIGN} KG-Microbe data "
            "architecture & taxonomic coverage funnel",
            "tag": "Methods architecture · Plate I",
            "figure_file_path": "data/derived/tufte_plates/"
            "methods_plate1_data_architecture_funnel.png",
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": methods_plate_one_takeaway(metrics),
            "caveat": methods_plate_one_caveat(metrics),
            "methods_path": "methods/README.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/taxa-coverage/"
            "taxa_coverage_by_rank.tsv",
            "deck_section": "Main",
            "analysis": "methods_plate_1",
            "selection_reason": "High-level visual Methods diagram replacing dense text-heavy "
            "methodological tables.",
        },
        {
            "owner": "Marcin / Noel / Ilyas / Jed",
            "title": "Methods Plate II: Three-arm statistical architecture & multi-scale "
            "convergence funnel",
            "tag": "Methods architecture · Plate II",
            "figure_file_path": "data/derived/tufte_plates/"
            "methods_plate2_three_arm_architecture.png",
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": "Compares the statistical unit, test formulation, and multiplicity control "
            "across Arm 1 (continuous Δz paired contrasts & positive-z Fisher screen), "
            "Arm 2 (taxon-calibrated hypergeometric ORA: "
            f"{metrics['ora_enrichment'].calls:,} enrichments vs "
            f"{metrics['ora_depletion'].calls:,} depletions), and Arm 3 (study binomial sign "
            "tests, McNemar O₂-guild test, "
            "and 15-pair compositional log-ratios across all "
            f"{metrics['table1'][ALL_STUDIES].studies:,} studies and "
            f"{metrics['table1'][ORIENTED].studies:,} disease-vs-healthy oriented studies; the "
            f"sign tests keep {metrics['table1'][ALL_STUDIES].tested_studies:,} and "
            f"{metrics['table1'][ORIENTED].tested_studies:,} after the zero-total exclusion).",
            "caveat": f"Bottom convergence bar shows how {int(metrics['trait_count']):,} "
            "KG-Microbe traits narrow to "
            f"{plate_count(metrics, 'three_arm_concordant')} three-arm concordant "
            f"study-BH traits ({plate_count(metrics, 'three_arm_strict_by')} at "
            "strict BY q ≤ 0.05), explains "
            f"why screened_fraction_sign_test = {metrics['screening_bias']:.3f} is a "
            "post-selection artifact, and "
            f"highlights {oriented_ratio_count(metrics)} "
            f"in the {metrics['table1'][ORIENTED].studies:,} oriented disease-vs-healthy "
            "studies.",
            "methods_path": "methods/three_arm_statistics.md",
            "evidence_path": "data/derived/trait_screen/trait_direction_screen.tsv",
            "deck_section": "Main",
            "analysis": "methods_plate_2",
            "selection_reason": "High-level visual Methods architecture diagram explaining how the "
            "three arms complement and validate one another.",
        },
        # --- Section 0B: Seven Simplified High-Density Tufte Analytical Plates ---
        {
            "owner": "Marcin / Noel / Ilyas",
            "title": "Tufte Plate I: Sample partitioning funnel & multi-scale FDR slopegraph",
            "tag": "Tufte synthesis · Plate I",
            "figure_file_path": "data/derived/tufte_plates/"
            "tufte_plate1_scale_attenuation_slopegraph.png",
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": plate_one_text(metrics)[0],
            "caveat": plate_one_text(metrics)[1],
            "methods_path": "methods/table1_trait_condition_body_site_maps.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/"
            "trait_profile_paired_contrast_trait_stats_pooled.tsv",
            "deck_section": "Main",
            "analysis": "tufte_plate_1",
            "selection_reason": "Simplified visual Tufte slopegraph resolving why global vs "
            "stratified tests differ in statistical power.",
        },
        {
            "owner": "Marcin / Noel",
            "title": paired_contrast_title(metrics),
            "tag": "Tufte synthesis · Plate II",
            "figure_file_path": PLATE2_FIGURE,
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": paired_contrast_text(metrics),
            "caveat": paired_contrast_caveat(metrics),
            "methods_path": "trait-visualization/trait-profile-investigation/"
            "paired_contrast_interpretation_notes.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/"
            "trait_profile_paired_contrast_trait_stats_feces.tsv",
            "deck_section": "Main",
            "analysis": "tufte_plate_2",
            "selection_reason": plate_two_selection_reason(metrics),
        },
        {
            "owner": "Noel / Marcin",
            "title": "Tufte Plate III: Compositional closure & reference-explicit paired "
            "log-ratios",
            "tag": "Tufte synthesis · Plate III",
            "figure_file_path": "data/derived/tufte_plates/"
            "tufte_plate3_compositional_log_ratio_matrix.png",
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": "Visualizes all 15 pairwise within-study trait log-ratios across all "
            f"{metrics['table1'][ALL_STUDIES].studies:,} studies (●) and "
            f"{metrics['table1'][ORIENTED].studies:,} disease-vs-healthy oriented studies (◆): "
            f"{ratio_survivors_text(metrics)}.",
            "caveat": f"{increased_side_caveat(metrics)} Oriented: contrast_class "
            f"disease_vs_healthy under {metrics['contrast_classifier']}.",
            "methods_path": "methods/table1_paired_log_ratios.md",
            "evidence_path": "data/derived/table1_composition/trait_log_ratio_stats.tsv",
            "deck_section": "Main",
            "analysis": "tufte_plate_3",
            "selection_reason": "Clean 2-panel visual representation of the reference-explicit "
            "compositional log-ratio matrix and forest plot (PR #181) with the "
            "disease-vs-healthy oriented sensitivity overlay.",
        },
        {
            "owner": "Noel / Marcin / Ilyas",
            "title": "Tufte Plate IV: Fecal cohort \N{MULTIPLICATION SIGN} trait paired-shift "
            "heatmap & lead disease forest plot",
            "tag": "Tufte synthesis · Plate IV",
            "figure_file_path": "data/derived/tufte_plates/"
            "tufte_plate4_diverging_condition_trait_triangulation.png",
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": "Pairs a clean "
            f"{plate_count(metrics, 'plate4_conditions')}-condition \N{MULTIPLICATION SIGN} "
            f"{plate_count(metrics, 'plate4_traits')}-trait study-weighted Δz heatmap (left) "
            f"with a focused forest plot of the {plate_count(metrics, 'plate4_leads')} lead Fecal "
            "Disease "
            "\N{MULTIPLICATION SIGN} Trait contrasts in PD, CRC, HIV, and COVID-19 "
            "(right).",
            "caveat": f"Highlights {survivor_text(metrics)}.{fragile_sentence(metrics)} The "
            "cellulose deep-dive slides test the CRC stool-versus-mucosa difference and the "
            "overlap of decreased taxa across PD, HIV and CRC.",
            "methods_path": "methods/table1_trait_condition_body_site_maps.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_condition_taxon_trait_network_condition_trait_tests.tsv",
            "deck_section": "Main",
            "analysis": "tufte_plate_4",
            "selection_reason": "Simplified visual triangulation across 14 major fecal cohorts.",
        },
        {
            "owner": "Marcin / Noel",
            "title": "Tufte Plate V: Oxygen-switch scores by body site & cross-disease genus "
            "switchers",
            "tag": "Tufte synthesis · Plate V",
            "figure_file_path": "data/derived/tufte_plates/"
            "tufte_plate5_anatomical_oxygen_polarity_and_switchers.png",
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": oxygen_switch_text(metrics),
            "caveat": plate_five_caveat(metrics),
            "methods_path": "trait-visualization/trait-profile-investigation/taxa-oxygen-switches/"
            "README.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/taxa-oxygen-switches/"
            "condition_oxygen_switch_scores.tsv",
            "deck_section": "Main",
            "analysis": "tufte_plate_5",
            "selection_reason": plate_five_selection_reason(metrics["oxygen_switch"]),
        },
        {
            "owner": "Marcin / Ilyas / Noel",
            "title": "Tufte Plate VI: Taxonomic resolution cliff & zero-trait root-cause audit",
            "tag": "Tufte synthesis · Plate VI",
            "figure_file_path": "data/derived/tufte_plates/"
            "tufte_plate6_taxonomic_coverage_blindspots.png",
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": plate_six_text(metrics)[0],
            "caveat": plate_six_text(metrics)[1],
            "methods_path": "trait-visualization/trait-profile-investigation/taxa-coverage/"
            "README.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/taxa-coverage/"
            "top_zero_trait_bugsigdb_taxa.tsv",
            "deck_section": "Main",
            "analysis": "tufte_plate_6",
            "selection_reason": "Tufte data-quality plate quantifying the species coverage cliff "
            "and high-leverage TaxID synonym fixes.",
        },
        {
            "owner": "Marcin / Noel / Ilyas",
            "title": "Tufte Plate VII: Three-arm concordance scatter & "
            f"{plate_count(metrics, 'forest_traits')}-trait study-FDR forest plot",
            "tag": "Tufte synthesis · Plate VII",
            "figure_file_path": PLATE7_FIGURE,
            "code_path": "scripts/generate_tufte_plates.py",
            "takeaway": three_arm_text(metrics),
            "caveat": "Panel B overlays the "
            f"{metrics['table1'][ORIENTED].tested_studies:,} disease-vs-healthy oriented studies "
            f"(○) on the {metrics['table1'][ALL_STUDIES].tested_studies:,}-study sign test (●) of "
            "the studies with a nonzero annotation total: "
            f"{oriented_cellulose_text(metrics)}.",
            "methods_path": "methods/three_arm_statistics.md",
            "evidence_path": "data/derived/trait_screen/trait_direction_screen.tsv",
            "deck_section": "Main",
            "analysis": "tufte_plate_7",
            "selection_reason": "Visual forest-and-scatter comparison of the 6 Table 1 traits and "
            f"all {int(metrics['trait_count']):,} traits across all three analytical arms "
            "and oriented disease-vs-healthy subset.",
        },
        # --- Section A: Unique Publication Deck Figure (PC1 Annotation Density Confounding) ---
        {
            "owner": "Marcin / Ilyas",
            "title": "Annotation density confounds PC1 of raw profile trait scores",
            "tag": "Deck synthesis · PC1 annotation-density diagnostic",
            "figure_file_path": "data/derived/deck_figures/"
            "figure4_annotation_density_pc1_landscape.png",
            "code_path": "scripts/generate_deck_visualizations.py",
            "takeaway": "Demonstrates how per-taxon annotation density in KG-Microbe drives "
            "primary variance across uncalibrated trait profiles.",
            "caveat": "Motivates paired within-study contrasts (Arm 1/3) and background-calibrated "
            "taxon ORA (Arm 2).",
            "methods_path": "methods/README.md",
            "evidence_path": "data/derived/study_trait_profiles_wide.tsv",
            "deck_section": "Main",
            "analysis": "deck_figure_4",
            "selection_reason": "Uniquely visualizes PC1 annotation-density confounding (other "
            "deck_figures pruned as redundant with core plates).",
        },
        # --- Section B: Distinct Noel Figure (Table 1 Feces vs Other) ---
        {
            "owner": "Noel",
            "tag": table1_map_tag(FECES_OTHER_FIGURE),
            "figure_file_path": FECES_OTHER_FIGURE,
            "code_path": TABLE1_MAP_CODE,
            # Worded from the tables drawn with the map (#2596)
            **table1_map_slide_text(FECES_OTHER_FIGURE, metrics),
            "methods_path": TABLE1_MAPS_METHODS,
            "evidence_path": TABLE1_MAP_TABLES["matrix"],
            "deck_section": "Main",
            "analysis": "table1_traits_focus_feces_other",
            "selection_reason": "Retained concise Feces-vs-Other comparison alongside the full "
            "Table 1 condition \N{MULTIPLICATION SIGN} body-site heatmap.",
            "quoted_tables": table1_map_quoted_tables(),
        },
        # --- Section C: Distinct Ilyas Figures (Combined Guild Sankey, Six-Trait ORA Sankeys) ---
        {
            # A redrawn Ilyas figure credits both: his design, main's redraw (#2495)
            "owner": "Ilyas / Marcin",
            "title": "Oxygen-group ORA Sankey: aerobe, facultative and anaerobe panels",
            "tag": "Oxygen-group ORA Sankey, redrawn from the final rerun",
            # The design is credited in the caveat and source note, not the header (#2512)
            "design_credit": DESIGN_CREDIT_PR315,
            "figure_file_path": GUILD_SANKEY_COMBINED,
            "code_path": "src/mtp/guild_sankeys.py",
            **guild_sankey_slide_text(
                metrics.get("guild_sankey_record"), metrics.get("coenrichment_record")
            ),
            "methods_path": "",
            "evidence_path": GUILD_SANKEY_INPUT,
            "deck_section": "Main",
            "analysis": "oxygen_guild_sankey_combined",
            "selection_reason": "Redrawn from the rerun's ORA table with separate aerobe, "
            "facultative and anaerobe panels (#2464); replaces the September combined guild "
            "Sankey, which pooled the facultative column with the aerobe guild.",
            "code_ref": guild_sankey_commit(metrics.get("guild_sankey_record")),
            # The slide text quotes only the figure's provenance, which guild_sankey_problems
            # checks; the shared default would list every table the deck reads (#2492)
            "quoted_tables": [GUILD_SANKEYS_PROVENANCE, COENRICHMENT_PROVENANCE, COENRICHMENT_NULL],
        },
        *(
            {
                # A redrawn Ilyas figure credits both: his design, main's redraw (#2495, #2471)
                "owner": "Ilyas / Marcin",
                "title": f"Six-trait ORA Sankey across {word} microbial signatures",
                "tag": f"Six-trait ORA Sankey · {word}, redrawn from the final rerun",
                # Credited in the caveat and source note, not the header (#2512)
                "design_credit": DESIGN_CREDIT_PR315,
                "figure_file_path": SIX_SANKEYS[direction],
                "code_path": "src/mtp/six_trait_sankeys.py",
                **six_sankey_text(metrics.get("six_sankey_record"), direction),
                "methods_path": "",
                "evidence_path": GUILD_SANKEY_INPUT,
                "deck_section": "Main",
                "analysis": f"six_trait_sankey_{word}",
                "selection_reason": "Redrawn from the rerun's ORA table with the merged "
                "facultative label (#2471); replaces PR #315's September six-trait Sankey.",
                "code_ref": guild_sankey_commit(metrics.get("six_sankey_record")),
                # The slide text quotes only the figures' provenance (#2492)
                "quoted_tables": [SIX_SANKEYS_PROVENANCE],
            }
            for direction, word in (("inc", "increased"), ("dec", "decreased"))
        ),
        # --- Section D: Distinct Jed Main Figures (Global Heatmaps, PD Cellulose, Oral Atlas) ---
        {
            "owner": "Jed",
            "title": "Global condition \N{MULTIPLICATION SIGN} trait module clustered heatmap "
            f"(top {int(metrics['heatmap_displayed_traits']):,} of "
            f"{int(metrics['trait_count']):,} traits)",
            "tag": "Jed · Global trait-module atlas",
            "figure_file_path": "trait-visualization/condition_trait_module_clustered_heatmap.png",
            "code_path": "scripts/create_condition_trait_module_heatmap.py",
            "takeaway": "Clusters human conditions against co-varying microbial trait modules "
            f"across the {metrics['retained_profiles']:,}-profile wide matrix.",
            "caveat": "Exploratory hierarchical clustering of condition-level trait profiles; "
            "module labels are data-derived.",
            "methods_path": "trait-visualization/trait-profile-investigation/README.md",
            "evidence_path": "trait-visualization/"
            "condition_trait_module_clustered_heatmap_matrix.tsv",
            "deck_section": "Main",
            "analysis": "condition_trait_module_clustered_heatmap",
            "selection_reason": "Core global heatmap from just trait-heatmaps.",
        },
        {
            "owner": "Jed",
            "title": "Study-level paired trait-profile clustered heatmap",
            "tag": "Jed · Study-level trait atlas",
            "figure_file_path": "trait-visualization/study_trait_profile_clustered_heatmap.png",
            "code_path": "scripts/create_study_trait_profile_heatmap.py",
            "takeaway": "Displays study-level trait profile structure across BugSigDB experiments "
            "joined to KG-Microbe traits.",
            "caveat": "Unadjusted z-score visualization across studies; use paired sign/Wilcoxon "
            "screens for formal inference.",
            "methods_path": "trait-visualization/trait-profile-investigation/README.md",
            "evidence_path": "trait-visualization/study_trait_profile_clustered_heatmap_matrix.tsv",
            "deck_section": "Main",
            "analysis": "study_trait_profile_clustered_heatmap",
            "selection_reason": "Core study-level heatmap from just trait-heatmaps.",
        },
        {
            "owner": "Jed",
            "title": "Study-level paired trait enrichment contrast heatmap",
            "tag": "Jed · Paired enrichment contrast atlas",
            "figure_file_path": "trait-visualization/"
            "study_trait_profile_paired_enrichment_heatmap.png",
            "code_path": "scripts/create_study_trait_profile_heatmap.py",
            "takeaway": "Summarizes paired increased-minus-decreased trait shifts across studies "
            "and trait modules.",
            "caveat": "Exploratory clustering view; see Table 1 and condition "
            "\N{MULTIPLICATION SIGN} site screens for multiplicity-adjusted tests.",
            "methods_path": "trait-visualization/trait-profile-investigation/README.md",
            "evidence_path": "trait-visualization/study_trait_profile_paired_enrichment_matrix.tsv",
            "deck_section": "Main",
            "analysis": "study_trait_profile_paired_enrichment_heatmap",
            "selection_reason": "Core paired-enrichment heatmap from just trait-heatmaps.",
        },
        {
            "owner": "Jed",
            "title": "Data-driven taxa \N{MULTIPLICATION SIGN} guild discovery clustered heatmap",
            "tag": "Jed · Taxa-guild discovery",
            "figure_file_path": "trait-visualization/taxa_guild_discovery_clustered_heatmap.png",
            "code_path": "scripts/create_taxa_guild_heatmap.py",
            "takeaway": "Clusters recurring BugSigDB taxa by their shared KG-Microbe trait "
            "annotations to define empirical functional guilds.",
            "caveat": "Guild assignments reflect database annotation co-occurrence rather than in "
            "situ transcriptomic activity.",
            "methods_path": "trait-visualization/trait-profile-investigation/README.md",
            "evidence_path": "trait-visualization/"
            "taxa_guild_discovery_clustered_heatmap_matrix.tsv",
            "deck_section": "Main",
            "analysis": "taxa_guild_discovery_clustered_heatmap",
            "selection_reason": "Core taxa-guild discovery figure from just trait-heatmaps.",
        },
        {
            "owner": "Jed",
            "title": f"PD six-trait direction lollipop: {pd_profiles_text(metrics)}",
            "tag": "Jed · PD six-trait direction summary",
            "figure_file_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_six_trait_direction_lollipop.png",
            "code_path": "scripts/create_pd_cellulose_analysis.py",
            "takeaway": "Mean annotation z-score, increased minus decreased PD fecal profiles: "
            + ", ".join(
                f"{r['trait']} {float(r['increased_minus_decreased_mean_z']):+.2f}"
                for r in metrics["pd_six_trait_summary"]
            )
            + ".",
            "caveat": "Profile-level summary. In the "
            f"{metrics['pd_net_total']}-test study-level Wilcoxon "
            f"screen{_pd_untested_note(metrics)}, PD halophily has BH "
            f"q = {float(metrics['pd_halo_wilcoxon']['q_value']):.3g} and cellulose q = "
            f"{float(metrics['pd_cellulose_wilcoxon']['q_value']):.3g}.",
            "methods_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "README.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_condition_taxon_trait_network_condition_trait_tests.tsv",
            "deck_section": "Main",
            "analysis": "pd_six_trait_direction_lollipop",
            "selection_reason": "Key PD six-trait summary figure from "
            "create_pd_cellulose_analysis.py.",
        },
        {
            "owner": "Jed",
            "title": "Cellulose-annotated taxa in PD fecal profiles (decreased vs increased)",
            "tag": "Jed · PD cellulose-annotated taxa",
            "figure_file_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_cellulose_taxon_driver_bar.png",
            "code_path": "scripts/create_pd_cellulose_analysis.py",
            "takeaway": "The cellulose-annotated taxa with the most net-decreased PD fecal "
            f"profiles are {listing(metrics['pd_cellulose_drivers'])}.",
            "caveat": "Descriptive contributor breakdown across PD fecal signatures; "
            f"{taxon_family_text(metrics)}. A taxon counts as cellulose-annotated when it or a "
            "taxon below it carries the annotation.",
            "methods_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "README.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_cellulose_taxon_drivers.tsv",
            "deck_section": "Main",
            "analysis": "pd_cellulose_taxon_driver_bar",
            "selection_reason": "Key PD cellulose driver figure from "
            "create_pd_cellulose_analysis.py.",
        },
        {
            "owner": "Jed",
            "title": "PD trait co-carriage network across contributor taxa",
            "tag": "Jed · PD trait co-carriage",
            "figure_file_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_trait_contributors_trait_cocarriage_network.png",
            "code_path": "scripts/create_pd_trait_contributors.py",
            "takeaway": "Quantifies how often the six shared traits are co-annotated on the same "
            "PD contributor taxa in KG-Microbe.",
            "caveat": "Traits annotated on the same contributor taxa shift together whenever "
            "those taxa are reported; the edges count shared annotated taxa, not linked "
            "biology (#584).",
            "methods_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "README.md",
            "evidence_path": "trait-visualization/trait-profile-investigation/PD-cellulose/"
            "pd_trait_contributors_trait_cocarriage_edges.tsv",
            "deck_section": "Main",
            "analysis": "pd_trait_contributors_trait_cocarriage_network",
            "selection_reason": "Companion co-carriage network to "
            "pd_trait_contributors_species_family_dot_heatmap.png.",
        },
        {
            "owner": "Jed",
            "title": "Oral & dental six-trait signed direction contrast heatmap",
            "tag": "Jed · Oral six-trait atlas",
            "figure_file_path": "trait-visualization/trait-profile-investigation/six-shared-traits/"
            "oral/oral_six_trait_heatmap.png",
            "code_path": ORAL_HEATMAP_CODE,
            "takeaway": "Full overview of signed positive-z direction contrasts across oral and "
            "dental condition \N{MULTIPLICATION SIGN} site strata for the six shared "
            "traits.",
            "caveat": "No oral condition \N{MULTIPLICATION SIGN} site cell passes global FDR "
            "correction; single full figure replaces the paginated oral slices.",
            "methods_path": "trait-visualization/trait-profile-investigation/six-shared-traits/"
            "oral/README.md",
            "evidence_path": ORAL_HEATMAP_EVIDENCE,
            "deck_section": "Main",
            "analysis": "oral_six_trait_heatmap",
            "selection_reason": "Dedicated oral six-trait heatmap generated by just "
            "oral-six-trait-heatmap.",
        },
    ]
    check_coverage_table_sync(metrics, new_slides)
    credit_caveats(new_slides)
    return new_slides


def check_coverage_table_sync(
    metrics: Mapping[str, Any],
    slides: Sequence[Mapping[str, str]],
    *,
    require_enrichment_infographic: bool = False,
) -> None:
    """Assert deck slide text matches corpus, matrix, and coverage tables (#755, #864, #988)."""
    by_analysis = {s["analysis"]: s for s in slides if "analysis" in s}
    mp1 = by_analysis.get("methods_plate_1")
    if mp1 is None:
        raise ValueError("Missing methods_plate_1 slide in metadata")
    expected_mp1_takeaway = methods_plate_one_takeaway(metrics)
    expected_mp1_caveat = methods_plate_one_caveat(metrics)
    if mp1.get("takeaway") != expected_mp1_takeaway:
        raise ValueError(
            f"methods_plate_1 takeaway out of sync with coverage tables: "
            f"got {mp1.get('takeaway')!r}, expected {expected_mp1_takeaway!r}"
        )
    if mp1.get("caveat") != expected_mp1_caveat:
        raise ValueError(
            f"methods_plate_1 caveat out of sync with coverage tables: "
            f"got {mp1.get('caveat')!r}, expected {expected_mp1_caveat!r}"
        )
    ranks = _present_coverage_ranks(metrics)
    if ranks:
        table_occ = sum(int(r[COVERAGE_TOTAL_OCC_COL]) for r in ranks.values())
        table_taxa = sum(int(r[COVERAGE_TOTAL_TAXA_COL]) for r in ranks.values())
        if f"{table_occ:,}" not in mp1.get("takeaway", "") or f"{table_taxa:,}" not in mp1.get(
            "takeaway", ""
        ):
            raise ValueError(
                f"methods_plate_1 takeaway out of sync with coverage tables: "
                f"expected {table_occ:,} occurrences and {table_taxa:,} taxa in "
                f"{mp1.get('takeaway')!r}"
            )
    retained_profiles = metrics.get("retained_profiles")
    if retained_profiles is not None and f"{int(retained_profiles):,} retained profiles" not in (
        mp1.get("takeaway", "")
    ):
        raise ValueError(
            f"methods_plate_1 takeaway out of sync with coverage tables: "
            f"expected {int(retained_profiles):,} retained profiles in {mp1.get('takeaway')!r}"
        )

    trait_count = int(metrics["trait_count"])
    retained_profiles = int(metrics["retained_profiles"])
    pooled_pairs = int(metrics["pooled_pairs"])
    pooled_studies = int(metrics["pooled_studies"])
    feces_studies = int(metrics["feces_studies"])

    mp2 = by_analysis.get("methods_plate_2")
    if mp2 is None:
        raise ValueError("Missing methods_plate_2 slide in metadata")
    all_t1 = metrics["table1"][ALL_STUDIES]
    ori_t1 = metrics["table1"][ORIENTED]
    expected_mp2_studies = (
        f"all {all_t1.studies:,} studies and {ori_t1.studies:,} disease-vs-healthy oriented "
        f"studies; the sign tests keep {all_t1.tested_studies:,} and {ori_t1.tested_studies:,}"
    )
    if expected_mp2_studies not in mp2.get("takeaway", ""):
        raise ValueError(
            f"methods_plate_2 takeaway out of sync with Table 1 study counts: "
            f"expected {expected_mp2_studies!r} in {mp2.get('takeaway')!r}"
        )
    expected_mp2_traits = f"how {trait_count:,} KG-Microbe traits narrow to"
    if expected_mp2_traits not in mp2.get("caveat", ""):
        raise ValueError(
            f"methods_plate_2 caveat out of sync with trait matrix columns: "
            f"expected {expected_mp2_traits!r} in {mp2.get('caveat')!r}"
        )

    tp1 = by_analysis.get("tufte_plate_1")
    if tp1 is None:
        raise ValueError("Missing tufte_plate_1 slide in metadata")
    expected_tp1_funnel = (
        f"({pooled_pairs:,} paired experiments → {pooled_studies:,} studies → "
        f"{feces_studies:,} fecal studies"
    )
    if expected_tp1_funnel not in tp1.get("takeaway", ""):
        raise ValueError(
            f"tufte_plate_1 takeaway out of sync with paired-contrast tables: "
            f"expected {expected_tp1_funnel!r} in {tp1.get('takeaway')!r}"
        )

    tp6 = by_analysis.get("tufte_plate_6")
    if tp6 is None:
        raise ValueError("Missing tufte_plate_6 slide in metadata")
    expected_tp6_takeaway, expected_tp6_caveat = plate_six_text(metrics)
    if tp6.get("takeaway") != expected_tp6_takeaway:
        raise ValueError(
            f"tufte_plate_6 takeaway out of sync with coverage tables: "
            f"got {tp6.get('takeaway')!r}, expected {expected_tp6_takeaway!r}"
        )
    if tp6.get("caveat") != expected_tp6_caveat:
        raise ValueError(
            f"tufte_plate_6 caveat out of sync with coverage tables: "
            f"got {tp6.get('caveat')!r}, expected {expected_tp6_caveat!r}"
        )
    if ranks:
        scope = str(metrics.get("coverage_strain_rollup") or "unrecorded")
        pop_label = format_coverage_population(metrics.get("coverage_population"))
        for slide_name, text in (
            ("methods_plate_1 caveat", mp1.get("caveat", "")),
            ("tufte_plate_6 takeaway", tp6.get("takeaway", "")),
        ):
            if f"strain_rollup={scope}" not in text or pop_label not in text:
                raise ValueError(
                    f"{slide_name} out of sync with coverage provenance: "
                    f"expected strain_rollup={scope} and {pop_label!r} in {text!r}"
                )

    tp7 = by_analysis.get("tufte_plate_7")
    if tp7 is None:
        raise ValueError("Missing tufte_plate_7 slide in metadata")
    expected_tp7_reason = f"all {trait_count:,} traits across all three analytical arms"
    if expected_tp7_reason not in tp7.get("selection_reason", ""):
        raise ValueError(
            f"tufte_plate_7 selection_reason out of sync with trait matrix columns: "
            f"expected {expected_tp7_reason!r} in {tp7.get('selection_reason')!r}"
        )

    hm = by_analysis.get("condition_trait_module_clustered_heatmap")
    if hm is None:
        raise ValueError("Missing condition_trait_module_clustered_heatmap slide in metadata")
    displayed_traits = int(metrics["heatmap_displayed_traits"])
    expected_hm_traits = f"(top {displayed_traits:,} of {trait_count:,} traits)"
    if expected_hm_traits not in hm.get("title", ""):
        raise ValueError(
            "condition_trait_module_clustered_heatmap title out of sync with trait matrix "
            f"columns: expected {expected_hm_traits!r} in {hm.get('title')!r}"
        )
    if f"across the {retained_profiles:,}-profile wide matrix" not in hm.get("takeaway", ""):
        raise ValueError(
            "condition_trait_module_clustered_heatmap takeaway out of sync with "
            f"retained_profiles: expected 'across the {retained_profiles:,}-profile wide matrix' "
            f"in {hm.get('takeaway')!r}"
        )

    enriched = metrics.get("ora_enrichment")
    ora_profiles = (
        enriched.input_profiles
        if enriched is not None and getattr(enriched, "input_profiles", None)
        else 2 * pooled_pairs
    )
    enr_slides = [s for s in slides if s.get("figure_file_path") == ORA_SUMMARY_INFOGRAPHIC]
    if require_enrichment_infographic and not enr_slides:
        raise ValueError(f"Missing {ORA_SUMMARY_INFOGRAPHIC} slide in deck")
    for slide in enr_slides:
        expected_enr = (
            f"({ora_profiles:,} human profiles \N{MULTIPLICATION SIGN} {trait_count:,} traits;"
        )
        if expected_enr not in slide.get("takeaway", ""):
            raise ValueError(
                f"enrichment_infographic takeaway out of sync with corpus/trait counts: "
                f"expected {expected_enr!r} in {slide.get('takeaway')!r}"
            )


# Coverage-histogram folders under trait-profile-investigation/, with the title suffix
# that tells their appendix slides apart (#2419)
TAXA_COVERAGE_FOLDERS = {
    "taxa-coverage": "",
    "taxa-coverage-tier1-2-subject-controls": " (tier 1-2 subject controls)",
}


AEROBE_V2_SELECTION = f"{INVESTIGATION_DIR}aerobe-enrichment-v2/guild_trait_selection.tsv"


def guild_members(repo: Path, table: str) -> str:
    """A guild's traits as its selection table records them, by name and ID (#2565)."""
    rows = read_tsv(repo / table)
    guilds = {r["guild"] for r in rows}
    if len(guilds) != 1:
        raise ValueError(f"{table} records the guilds {sorted(guilds)}, expected one")
    return listing([f"{r['trait_name']} {r['trait_id']}" for r in rows])


def aerobe_v2_text(rel: str, repo: Path) -> tuple[str, str, str]:
    """An aerobe v2 appendix slide's title, takeaway and caveat: a guild-specific figure names
    the guild's traits, as its selection table records them, and the others say they count
    taxa rather than score the guild (#2565)."""
    figure = Path(rel)
    stem = figure.stem.replace("_", " ").replace("-", " ")
    specific, shows = guild_specificity(figure.relative_to(INVESTIGATION_DIR))
    shows = shows.rstrip(".")
    members = guild_members(repo, AEROBE_V2_SELECTION)
    if specific:
        return (
            f"Aerobe guild investigation: {stem}",
            f"Aerobe v2 guild ({members}): {shows} ({figure.name}, rerun corpus).",
            "Exploratory guild-level visualization; compare with "
            "Noel\N{RIGHT SINGLE QUOTATION MARK}s study-level McNemar oxygen-guild test.",
        )
    return (
        f"Aerobe v2 investigation, not a guild view: {stem}",
        f"Not guild-specific: {shows} ({figure.name}, rerun corpus). The aerobe v2 guild is "
        f"{members}.",
        "Descriptive taxon counts; they do not test the guild.",
    )


def get_remaining_appendix_slides(
    already_included: set[str], repo: Path, metrics: dict[str, Any]
) -> list[dict[str, str]]:
    """Collect all remaining distinct regenerated PNGs after pruning redundant/superseded views."""
    # Exclude exact duplicate audit/mirror directories and low-res preview
    excluded_prefixes = (
        "data/derived/noel_analysis_rerun_2026-09-25/pr173/",
        "data/derived/noel_analysis_rerun_2026-09-25/pr148/audit/",
        "data/derived/figure_review_2026-09-21/",
        "methods/figures/",  # identical copies of data/derived/table1_traits/
        PLATES_DIR,  # the plates come from this checkout (#639)
        # The single-group panels; the deck shows the combined figure, as it showed only
        # the September combined guild Sankey (#2464)
        GUILD_SANKEYS_DIR,
        SIX_SANKEYS_DIR,  # shown as Main slides (#2471)
        TABLE1_MAP_SLIDES,  # shown as Main slides (#2637)
    )
    excluded_exact = {
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_grouped_condition_body_site_signed_direction_contrast_heatmap_preview.png",
        "trait-visualization/trait-profile-investigation/enrichment-infographic-followup/"
        "my_top3_conditions_relevant_traits_traits_vs_organisms_heatmap.png",
        # PR #315's September guild Sankeys, which pooled the facultative column with the
        # aerobe guild; GUILD_SANKEY_COMBINED replaces them (#2464)
        "data/derived/Sankey_Diagrams/anaerobe_sankey_dec_with_unenriched.png",
        "data/derived/Sankey_Diagrams/facultative-aerobe_sankey_inc_with_unenriched.png",
        "data/derived/Sankey_Diagrams/facultative-aerobe_sankey_inc.png",
        "data/derived/Sankey_Diagrams/anaerobe_sankey_dec.png",
        "data/derived/Sankey_Diagrams/combined_aerobe_anaerobe_sankey.png",
        # PR #315's six-trait Sankeys; SIX_SANKEYS replaces them (#2471)
        "data/derived/Sankey_Diagrams/six_trait_sankey_increased.png",
        "data/derived/Sankey_Diagrams/six_trait_sankey_decreased.png",
        # PR #315's September copies, which may still sit in the input root: ORA_SUMMARY
        # replaces them, and no slide shows them (#2599, #2627)
        *SEPTEMBER_ORA_SUMMARY,
        # The publication maps the Main slides show in slide shape (#2637)
        *(f"{TABLE1_MAPS}table1_traits_{name}.png" for name in TABLE1_MAP_FIGURES.values()),
        # Pruned redundant Main figures (consolidated into composite figures or Tufte plates)
        "data/derived/deck_figures/figure1_condition_anatomy_ora_heatmap.png",
        "data/derived/deck_figures/figure2_taxon_calibrated_ora_infographic.png",
        "data/derived/deck_figures/figure3_lead_findings_ora_evidence.png",
        "data/derived/deck_figures/figure5_pd_crc_taxon_attribution_bubble.png",
        "data/derived/table1_traits/table1_traits_condition_heatmap.png",
        "data/derived/table1_traits/table1_traits_focus_top_conditions.png",
        "data/derived/table1_traits/table1_traits_body_site_facets.png",
        "data/derived/table1_traits/table1_traits_first_last_body_site_panels.png",
        "trait-visualization/trait-profile-investigation/taxa-oxygen-switches/"
        "condition_oxygen_switch_scores.png",
        "trait-visualization/trait-profile-investigation/taxa-coverage/"
        "taxa_coverage_histogram_rank_stratified.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "individual_conditions_x_body_sites_positive_z_direction_contrasts_page_04.png",
        # Superseded v1/v2 drafts (v3 is retained)
        "trait-visualization/aerobe-enrichment-v2/condition_body_site_guild_map.png",
        "trait-visualization/aerobe-enrichment-v2/condition_body_site_guild_map_v2.png",
        "trait-visualization/all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_decreased_profile_condition_body_site_map.png",
        "trait-visualization/all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_decreased_profile_condition_body_site_map_v2.png",
        "trait-visualization/all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_increased_profile_condition_body_site_map.png",
        "trait-visualization/all-bugsigdb-condition-body-site-maps/"
        "all_bugsigdb_increased_profile_condition_body_site_map_v2.png",
        "trait-visualization/anaerobe-depletion-v2/condition_body_site_guild_map.png",
        "trait-visualization/anaerobe-depletion-v2/condition_body_site_guild_map_v2.png",
        "trait-visualization/trait-profile-investigation/enrichment-infographic-followup/"
        "trait-enrichment-exploration/traits_vs_organisms_heatmap.png",
        # Stretched aspect-ratio duplicates of standard ORA condition heatmaps
        "data/derived/trait_enrichment_x_condition_all_stretched.png",
        "data/derived/trait_enrichment_x_condition_dec_stretched.png",
        "data/derived/trait_enrichment_x_condition_inc_stretched.png",
        # Redundant paginated slices where the full unpaginated heatmap is already in the deck
        "trait-visualization/trait-profile-investigation/six-shared-traits/oral/"
        "oral_six_trait_heatmap_page_01.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/oral/"
        "oral_six_trait_heatmap_page_02.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/oral/"
        "oral_six_trait_heatmap_page_03.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/oral/"
        "oral_six_trait_heatmap_page_04.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_grouped_condition_body_site_signed_direction_contrast_heatmap_page_01.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_grouped_condition_body_site_signed_direction_contrast_heatmap_page_02.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_grouped_condition_body_site_signed_direction_contrast_heatmap_page_03.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_grouped_condition_body_site_signed_direction_contrast_heatmap_page_04.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_heatmap_page_02.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_heatmap_page_03.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_heatmap_page_05.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "six_shared_traits_individual_conditions_condition_body_site_signed_direction_contrast_heatmap_page_06.png",
        # Pure text-table PNGs now represented visually in Methods Plate 1
        "trait-visualization/condition_trait_module_guild_definition_table.png",
        "trait-visualization/anaerobe-depletion-v2/anaerobe_v2_guild_definition_table.png",
        "trait-visualization/trait-profile-investigation/profile-condition-bars/"
        "profile_enrichment_guild_assignment_summary.png",
    }

    all_pngs: list[Path] = []
    for root_sub in ("data/derived", "trait-visualization"):
        root_path = repo / root_sub
        if root_path.exists():
            all_pngs.extend(sorted(root_path.rglob("*.png")))

    # A figure byte-identical to one already shown is a copy, whatever its name (#586)
    shown = {
        sha256_file(figure_root(repo, rel) / rel): rel
        for rel in sorted(already_included)
        if (figure_root(repo, rel) / rel).exists()
    }
    appendix_slides: list[dict[str, str]] = []
    for png_path in all_pngs:
        rel = png_path.relative_to(repo).as_posix()
        # A hidden folder holds no figure: a crashed run's staging, for one (#2496)
        if any(part.startswith(".") for part in Path(rel).parts):
            continue
        if rel in already_included or rel in excluded_exact or rel in UNCITED_FIGURES:
            continue
        if any(rel.startswith(p) for p in excluded_prefixes):
            continue
        digest = sha256_file(png_path)
        if digest in shown:
            continue
        # The full oral heatmap is a Main slide, so any number of its pages is redundant (#641)
        if re.search(r"/oral_six_trait_heatmap_page_\d+\.png$", rel):
            continue

        # Determine owner, code_path, tag, title, takeaway, caveat based on path
        stem = png_path.stem.replace("_", " ").replace("-", " ")
        parent_name = png_path.parent.name

        extra: dict[str, Any] = {}
        if rel.startswith(ORA_SUMMARY_DIR):
            # PR #315's histograms, redrawn from the rerun's ORA table (#2599)
            record = metrics.get("ora_summary_record")
            if record is None or rel not in ORA_SUMMARY.values():
                raise ValueError(f"{rel}: not a figure {ORA_SUMMARY_PROVENANCE} records (#2599)")
            extra = ora_summary_fields(record, rel)
            owner, tag, code_path = extra["owner"], extra["tag"], extra["code_path"]
            title, takeaway, caveat = ora_summary_text(record, rel)
            evidence_path = extra["evidence_path"]
        elif "/PD-cellulose/" in rel:
            owner = "Jed"
            code_path = "scripts/create_pd_cellulose_analysis.py"
            tag = "Jed · Appendix · PD cellulose investigation"
            title = f"PD cellulose investigation: {stem}"
            takeaway = (
                "Focused Parkinson\N{RIGHT SINGLE QUOTATION MARK}s disease cellulose and "
                f"six-trait diagnostic ({png_path.name}) regenerated on the current wide "
                "matrix."
            )
            caveat = (
                "Exploratory PD diagnostic; evaluate alongside the "
                f"{metrics['pd_net_total']}-test study-level fecal Wilcoxon "
                f"screen{_pd_untested_note(metrics)}."
            )
            if png_path.name == "pd_cellulose_direction_specificity.png":
                # The study-clustered model of the interaction the figure plots (#590, #599)
                caveat = pd_direction_caveat(
                    metrics["pd_interaction"], metrics["pd_interaction_positive"]
                )
            elif png_path.name == "pd_cellulose_taxon_six_trait_heatmap.png":
                caveat = (
                    "Exploratory PD diagnostic. A cellulose-annotated taxon is one whose "
                    "KG-Microbe "
                    "annotations, its own or its descendants\N{RIGHT SINGLE QUOTATION MARK}, "
                    "include cellulose catabolic process; cell numbers count the annotated taxa "
                    "at or below each row. It is an annotation, not measured cellulose "
                    "degradation."
                )
            evidence_path = (
                "trait-visualization/trait-profile-investigation/PD-cellulose/"
                "pd_condition_taxon_trait_network_condition_trait_tests.tsv"
            )
        elif "/parkinsons-disease/" in rel:
            owner = "Jed"
            code_path = "scripts/regenerate_trait_profile_investigation.py"
            tag = "Jed · Appendix · Parkinson\N{RIGHT SINGLE QUOTATION MARK}s disease"
            title = f"Parkinson\N{RIGHT SINGLE QUOTATION MARK}s disease trait & taxa view: {stem}"
            takeaway = (
                "Paired fecal trait and target-taxa contrast in "
                f"Parkinson\N{RIGHT SINGLE QUOTATION MARK}s disease ({png_path.name}) from "
                "the rerun corpus."
            )
            caveat = (
                "Descriptive within-condition summary of annotation scores and taxon recurrence."
            )
            evidence_path = "data/derived/study_trait_profiles_wide.tsv"
        elif "/aerobe-enrichment-v2/" in rel:
            owner = "Jed"
            code_path = "scripts/regenerate_trait_profile_investigation.py"
            tag = "Jed · Appendix · Aerobe enrichment v2"
            title, takeaway, caveat = aerobe_v2_text(rel, repo)
            evidence_path = "data/derived/study_trait_profiles_wide.tsv"
        elif "/anaerobe-depletion-v2/" in rel:
            owner = "Jed"
            code_path = "scripts/regenerate_trait_profile_investigation.py"
            tag = "Jed · Appendix · Anaerobe depletion v2"
            title = f"Anaerobe guild investigation: {stem}"
            takeaway = (
                "Anaerobe guild decreased-signature distribution and taxon breakdown "
                f"({png_path.name}) on the rerun corpus."
            )
            caveat = (
                "Exploratory guild-level visualization; reflects annotation shares within "
                "decreased signatures."
            )
            evidence_path = "data/derived/study_trait_profiles_wide.tsv"
        elif "/all-bugsigdb-condition-body-site-maps/" in rel:
            owner = "Jed"
            code_path = "scripts/regenerate_trait_profile_investigation.py"
            tag = "Jed · Appendix · All-BugSigDB condition \N{MULTIPLICATION SIGN} site map"
            title = f"Corpus-wide condition \N{MULTIPLICATION SIGN} body-site map: {stem}"
            takeaway = (
                "Corpus-wide condition \N{MULTIPLICATION SIGN} anatomy signature map "
                f"({png_path.name}) across the regenerated BugSigDB human corpus."
            )
            caveat = "Descriptive coverage and guild-signal overview across all human studies."
            evidence_path = "data/derived/study_trait_profiles_wide.tsv"
        elif "/profile-condition-bars/" in rel:
            owner = "Jed"
            code_path = "scripts/create_profile_condition_enrichment_bars.py"
            tag = "Jed · Appendix · Condition profile signal"
            title = f"Condition profile trait signal: {stem}"
            takeaway = (
                "Condition-stratified profile trait signal and coverage diagnostic "
                f"({png_path.name}) on the rerun corpus."
            )
            caveat = (
                "Profile-level summary; coverage differences across conditions can influence "
                "raw signal totals."
            )
            evidence_path = "data/derived/study_trait_profiles_wide.tsv"
        elif "/enrichment-infographic-followup/" in rel:
            owner = "Jed / Ilyas"
            code_path = "scripts/analyze_enrichment_infographic_followup.py"
            tag = "Jed · Appendix · ORA organism-trait followup"
            title = f"Traits vs organisms heatmap ({parent_name})"
            takeaway = (
                "Organisms annotated with the follow-up's selected traits in the profiles of "
                f"its target conditions ({png_path.name}); the folder README says how the "
                "traits were chosen."
            )
            caveat = (
                "KG-Microbe annotations of reported taxa. The trait columns are fixed by the "
                "follow-up, not a fresh ORA ranking (#586)."
            )
            evidence_path = rel.replace("_heatmap.png", "_heatmap_matrix.tsv")
        elif "/six-shared-traits/oral/" in rel:
            owner = "Jed"
            code_path = ORAL_HEATMAP_CODE
            tag = "Jed · Appendix · Oral six-trait paginated view"
            title = f"Oral six-trait signed direction contrast ({png_path.stem})"
            takeaway = (
                f"Paginated slice ({png_path.name}) of the oral/dental six-shared-trait "
                "signed direction contrast heatmap."
            )
            caveat = (
                "No oral condition \N{MULTIPLICATION SIGN} site cell passes global FDR; shown "
                "for complete inspection of oral strata."
            )
            evidence_path = ORAL_HEATMAP_EVIDENCE
        elif "/six-shared-traits/" in rel:
            owner = "Jed"
            code_path = (
                "scripts/create_six_shared_trait_static_graphs.py"
                if "cytoscape_hub_graph" in rel
                else "scripts/create_six_shared_trait_cytoscape_heatmaps.py"
            )
            tag = "Jed · Appendix · Six-shared-traits view"
            title = f"Six-shared-traits view: {stem}"
            takeaway = (
                f"Complete/paginated or hub-network view ({png_path.name}) of the six "
                "shared traits on the rerun corpus."
            )
            caveat = "Companion view to the main-sequence six-shared-traits heatmaps and Sankeys."
            evidence_path = (
                "trait-visualization/trait-profile-investigation/six-shared-traits/"
                "six_shared_trait_condition_body_site_direction_contrasts.tsv"
            )
        elif coverage_folder := next(
            (folder for folder in TAXA_COVERAGE_FOLDERS if f"/{folder}/" in rel), None
        ):
            # `just taxa-coverage-548` writes the tier 1-2 subject-control copy (#2386, #2419)
            owner = "Jed"
            code_path = "scripts/create_taxa_coverage_histogram.py"
            tag = "Jed · Appendix · Taxa coverage"
            title = (
                f"Taxa trait coverage diagnostic{TAXA_COVERAGE_FOLDERS[coverage_folder]}: {stem}"
            )
            takeaway = (
                "Evaluates KG-Microbe trait count distribution and unique vs occurrence "
                f"coverage ({png_path.name})."
            )
            caveat = "Diagnostic of database annotation completeness across BugSigDB taxa."
            evidence_path = (
                f"trait-visualization/trait-profile-investigation/{coverage_folder}/README.md"
            )
        elif "/bsdb-taxa-only/" in rel:
            owner = "Jed"
            # `just trait-heatmaps` draws each with its own script and writes its matrix (#614)
            if rel not in TRAIT_HEATMAP_CODE:
                raise ValueError(
                    f"no generator is recorded for {rel}: add it to TRAIT_HEATMAP_CODE (#686)"
                )
            code_path = TRAIT_HEATMAP_CODE[rel]
            tag = "Jed · Appendix · Taxa-only clustering"
            title = f"BugSigDB taxa-only clustered heatmap: {stem}"
            takeaway = (
                "Clusters top recurring genera/taxa across BugSigDB profiles "
                f"({png_path.name}) prior to trait projection."
            )
            caveat = "Taxon-occurrence clustering without KG-Microbe trait weighting."
            evidence_path = rel.removesuffix(".png") + "_matrix.tsv"
        elif rel.startswith("data/derived/"):
            raise ValueError(
                f"no generator is known for {rel}: name its code in "
                "get_remaining_appendix_slides or exclude it (#686)"
            )
        else:
            owner = "Jed"
            code_path = "scripts/regenerate_trait_profile_investigation.py"
            tag = "Jed · Appendix · Guild assignment"
            title = f"Guild definition & assignment summary: {stem}"
            takeaway = (
                "Reference table/summary of empirical guild definitions and profile "
                f"assignments ({png_path.name})."
            )
            caveat = "Documentation visual for guild membership rules used across Arm 1 analyses."
            evidence_path = "data/derived/study_trait_profiles_wide.tsv"

        shown[digest] = rel
        appendix_slides.append(
            {
                "owner": owner,
                "title": title,
                "tag": tag,
                "figure_file_path": rel,
                "code_path": code_path,
                "takeaway": takeaway.strip(),
                "caveat": caveat.strip(),
                "methods_path": "",
                "evidence_path": evidence_path,
                "deck_section": "Appendix",
                "analysis": png_path.stem,
                "selection_reason": "Included in v3 Appendix after deduplication of "
                "redundant/superseded views.",
                **{k: v for k, v in extra.items() if k not in {"figure_file_path", "tag"}},
            }
        )

    return appendix_slides


# The shared pipeline steps every regenerated figure depends on.
UPSTREAM_COMMANDS = (
    "just download  # mtp.download.download_exports()",
    "just ingest  # mtp.ingest.ingest()",
    "just study-tsvs  # uv run python -m mtp.study_tsv",
    "just download-kg  # uv run --extra kg python scripts/download_kg_microbe.py",
    "just taxa-trait-matrix  # uv run python scripts/create_taxa_trait_matrix.py",
    "just study-trait-profiles  # uv run python scripts/create_study_trait_profiles.py "
    '--host-species "Homo sapiens" --sequencing-types 16S WMS --drop-empty-traits',
)
# KG-Microbe files `just taxa-trait-matrix` reads (src/mtp/taxa_trait_matrix.py).
KG_INPUTS = ("data/kg-microbe/merged-kg_nodes.tsv", "data/kg-microbe/merged-kg_edges.tsv")
UPSTREAM_STEPS = (
    "step_01_download",
    "step_02_ingest",
    "step_03_study_tsvs",
    "step_04_taxa_trait_matrix",
    "step_05_study_trait_profiles",
)
PAIRED = "trait-visualization/trait-profile-investigation/"
# The provenance YAML's pipeline steps, written from the Justfile. The source YAML's named
# an mtp.cli module, src/mtp/trait_matrix.py and scripts that were never committed (#615).
# The ids stay, because the figure records and data artifacts refer to them.
PIPELINE_STEPS: tuple[dict[str, Any], ...] = (
    {
        "step_id": "step_01_download",
        "analytical_arm": "upstream_shared",
        "recipes": ("download",),
        "script_or_module": "src/mtp/download.py",
        "prerequisite_step_ids": [],
        "input_files": [],
        "output_files": ["data/raw/full_dump.csv"],
        "description": "Download the BugSigDB export.",
    },
    {
        "step_id": "step_02_ingest",
        "analytical_arm": "upstream_shared",
        "recipes": ("ingest",),
        "script_or_module": "src/mtp/ingest.py",
        "prerequisite_step_ids": ["step_01_download"],
        "input_files": ["data/raw/full_dump.csv"],
        "output_files": ["data/studies/", "data/derived/ingest_log.json"],
        "description": "Parse the export into one validated YAML file per study.",
    },
    {
        "step_id": "step_03_study_tsvs",
        "analytical_arm": "upstream_shared",
        "recipes": ("study-tsvs",),
        "script_or_module": "src/mtp/study_tsv.py",
        "prerequisite_step_ids": ["step_02_ingest"],
        "input_files": ["data/studies/"],
        "output_files": [
            "data/derived/studies.tsv",
            "data/derived/experiments.tsv",
            "data/derived/signatures.tsv",
            "data/derived/bugsigdb_taxa.tsv",
        ],
        "description": "Flatten the study files into study, experiment, signature and taxon "
        "tables.",
    },
    {
        "step_id": "step_04_taxa_trait_matrix",
        "analytical_arm": "upstream_shared",
        "recipes": ("download-kg", "taxa-trait-matrix"),
        "script_or_module": "scripts/create_taxa_trait_matrix.py",
        "prerequisite_step_ids": ["step_03_study_tsvs"],
        "input_files": [*KG_INPUTS, "data/derived/bugsigdb_taxa.tsv"],
        "output_files": [
            "data/derived/taxa_trait_matrix.tsv",
            "data/derived/taxa_trait_matrix_columns.tsv",
        ],
        "description": "Fetch KG-Microbe and roll its trait annotations up the NCBI Taxonomy "
        "onto the BugSigDB taxa.",
    },
    {
        "step_id": "step_05_study_trait_profiles",
        "analytical_arm": "upstream_shared",
        "recipes": ("study-trait-profiles",),
        "script_or_module": "scripts/create_study_trait_profiles.py",
        "prerequisite_step_ids": ["step_04_taxa_trait_matrix"],
        "input_files": ["data/studies/", "data/derived/taxa_trait_matrix.tsv"],
        "output_files": ["data/derived/study_trait_profiles_wide.tsv"],
        "description": "Sum the trait annotations of each signature's taxa into one profile per "
        "study, experiment and direction, for human-host 16S and shotgun experiments (#742), "
        "dropping traits that are empty in every profile (#656).",
    },
    {
        "step_id": "step_06_study_trait_profiles_ora",
        "analytical_arm": "upstream_shared",
        "recipes": ("study-trait-profiles-ora",),
        "script_or_module": "scripts/create_study_trait_profiles.py",
        "prerequisite_step_ids": ["step_04_taxa_trait_matrix"],
        "input_files": ["data/studies/", "data/derived/taxa_trait_matrix.tsv"],
        "output_files": ["data/derived/study_trait_profiles_ora_wide.tsv"],
        "description": "Binary trait counts with taxon totals, for human-host 16S and shotgun "
        "experiments (#742), for the over-representation analysis.",
    },
    {
        "step_id": "step_07_trait_heatmaps",
        "analytical_arm": "arm1_composition",
        "recipes": ("trait-heatmaps",),
        "script_or_module": "scripts/create_study_trait_profile_heatmap.py",
        "prerequisite_step_ids": ["step_05_study_trait_profiles"],
        "input_files": [
            "data/derived/study_trait_profiles_wide.tsv",
            "data/derived/bugsigdb_taxa.tsv",
        ],
        "output_files": [
            "trait-visualization/study_trait_profile_study_metadata.tsv",
            "trait-visualization/condition_trait_module_clustered_heatmap_matrix.tsv",
            "trait-visualization/taxa_guild_discovery_clustered_heatmap_matrix.tsv",
        ],
        "description": "Clustered heatmaps of taxa, conditions, studies, guilds and trait "
        "modules, drawn by the five scripts the recipe runs.",
    },
    {
        "step_id": "step_08_trait_profile_investigation",
        "analytical_arm": "arm1_composition",
        "recipes": ("trait-profile-investigation",),
        "script_or_module": "scripts/regenerate_trait_profile_investigation.py",
        "prerequisite_step_ids": ["step_07_trait_heatmaps"],
        "input_files": [
            "data/derived/study_trait_profiles_wide.tsv",
            "trait-visualization/study_trait_profile_study_metadata.tsv",
        ],
        "output_files": [
            f"{PAIRED}trait_profile_paired_contrast_trait_stats_pooled.tsv",
            f"{PAIRED}trait_profile_paired_contrast_trait_stats_feces.tsv",
            f"{PAIRED}trait_profile_paired_contrast_trait_stats_feces_excluded.tsv",
            f"{PAIRED}trait_profile_paired_contrast_trait_stats_saliva.tsv",
            f"{PAIRED}taxa-coverage/taxa_coverage_by_rank.tsv",
            f"{PAIRED}taxa-oxygen-switches/condition_oxygen_switch_scores.tsv",
        ],
        "description": "Paired increased-versus-decreased trait contrasts by stratum, taxon "
        "coverage and oxygen-switch scores.",
    },
    {
        "step_id": "step_09_six_shared_traits",
        "analytical_arm": "arm1_composition",
        "recipes": (
            "six-shared-trait-heatmaps",
            "oral-six-trait-heatmap",
            "six-shared-trait-sankeys",
            "six-shared-trait-combined-sankey",
            "six-shared-trait-high-support-sankeys",
        ),
        "script_or_module": "scripts/create_six_shared_trait_cytoscape_heatmaps.py",
        "prerequisite_step_ids": ["step_08_trait_profile_investigation"],
        "input_files": [
            "data/derived/study_trait_profiles_wide.tsv",
            f"{PAIRED}trait_profile_paired_contrast_trait_stats_pooled.tsv",
        ],
        "output_files": [
            f"{PAIRED}six-shared-traits/six_shared_trait_selection.tsv",
            f"{PAIRED}six-shared-traits/six_shared_trait_condition_body_site_direction_contrasts.tsv",
            f"{PAIRED}six-shared-traits/six_shared_trait_summary.tsv",
            ORAL_HEATMAP_EVIDENCE,
        ],
        "description": "Condition by body-site direction contrasts, heatmaps and Sankeys of the "
        "six shared traits.",
    },
    {
        "step_id": "step_10_pd_cellulose_and_switches",
        "analytical_arm": "arm1_composition",
        "recipes": (
            "pd-cellulose-analysis",
            "pd-trait-taxa",
            "pd-trait-taxa-heatmap",
            "pd-trait-contributors",
            "pd-significant-ecological-network",
            "pd-ecological-reporter-combined",
        ),
        "script_or_module": "scripts/create_pd_significant_condition_taxon_trait_network.py",
        "prerequisite_step_ids": ["step_09_six_shared_traits"],
        "input_files": [
            "data/derived/study_trait_profiles_wide.tsv",
            "trait-visualization/study_trait_profile_study_metadata.tsv",
            f"{PAIRED}six-shared-traits/six_shared_trait_summary.tsv",
        ],
        "output_files": [
            f"{PAIRED}PD-cellulose/pd_six_trait_direction_summary.tsv",
            f"{PAIRED}PD-cellulose/pd_condition_taxon_trait_network_condition_trait_tests.tsv",
            f"{PAIRED}PD-cellulose/pd_ecological_reporter_combined_condition_trait_summary.tsv",
            f"{PAIRED}PD-cellulose/pd_trait_contributors_trait_cocarriage_edges.tsv",
        ],
        "description": "Parkinson's disease taxon and trait analyses.",
    },
    {
        "step_id": "step_11_arm2_ora_analysis",
        "analytical_arm": "arm2_ora_enrichment",
        "recipes": ("analyze", "analyze-depletion", "analyze-strata", "deck-figures"),
        "script_or_module": "scripts/trait_enrichment.py",
        "prerequisite_step_ids": ["step_06_study_trait_profiles_ora"],
        "input_files": [
            "data/derived/study_trait_profiles_ora_wide.tsv",
            "data/derived/taxa_trait_matrix.tsv",
        ],
        "output_files": [
            "data/derived/trait_enrichment_results.tsv",
            "data/derived/trait_enrichment_traits_overall_ranked.tsv",
            "data/derived/trait_depletion_results.tsv",
            "data/derived/trait_depletion_traits_overall_ranked.tsv",
        ],
        "description": "Taxon-level hypergeometric enrichment and depletion of every profile.",
    },
    {
        "step_id": "step_12_arm3_sign_and_logratios",
        "analytical_arm": "arm3_sign_and_logratio",
        "recipes": (
            "guild-maps",
            "calibration-report",
            "table1-trait-maps",
            "table1-map-slides",
            "table1-compositional-stats",
            "trait-direction-screen",
            "contrast-orientation",
            "integrated-evidence",
        ),
        "script_or_module": "scripts/create_table1_trait_maps.py",
        "prerequisite_step_ids": ["step_05_study_trait_profiles", "step_11_arm2_ora_analysis"],
        "input_files": [
            "data/derived/study_trait_profiles_wide.tsv",
            "data/derived/experiments.tsv",
            "data/raw/full_dump.csv",
        ],
        "output_files": [
            f"{TABLE1_MAPS}table1_traits_direction_shift.tsv",
            f"{TABLE1_MAPS}table1_traits_condition_body_site_matrix.tsv",
            "data/derived/table1_composition/trait_log_ratio_stats.tsv",
            "data/derived/trait_screen/trait_direction_screen.tsv",
            COMPARISON.as_posix(),
            "data/derived/integrated_evidence/integrated_evidence.tsv",
            "data/derived/guild_maps/guild_aerobe_anaerobe_correlation.tsv",
            "data/derived/calibration/calibration_criteria.tsv",
        ],
        "description": "Study sign tests, log-ratios, the trait screen and its calibration, "
        "the guild maps, the contrast orientation and the integrated evidence table.",
    },
    {
        "step_id": "step_13_tufte_plates_and_slide_deck_v3",
        "analytical_arm": "cross_arm_synthesis",
        "recipes": (
            "cellulose-decr",
            "cellulose-decr-figures",
            "figure-review-plates",
            "figure-review-deck",
        ),
        "script_or_module": "scripts/build_slide_deck.py",
        "prerequisite_step_ids": [
            "step_08_trait_profile_investigation",
            "step_09_six_shared_traits",
            "step_10_pd_cellulose_and_switches",
            "step_11_arm2_ora_analysis",
            "step_12_arm3_sign_and_logratios",
        ],
        "input_files": [COMPARISON.as_posix()],
        "output_files": [
            f"{PLATES_DIR}plates_provenance.json",
            f"{DECK_DIR}/slides/slide_manifest_v6.tsv",
            f"{DECK_DIR}/slides/selected_figures_v6.html",
            f"{DECK_DIR}/provenance/{PROVENANCE_NAME}",
        ],
        "description": "Draw the cellulose_decr figures and the plates, then build this deck.",
    },
)


def pipeline_steps() -> list[dict[str, Any]]:
    """The provenance YAML's pipeline_steps, one per PIPELINE_STEPS entry (#615)."""
    steps = []
    for order, step in enumerate(PIPELINE_STEPS, start=1):
        command = " && ".join(f"just {recipe}" for recipe in step["recipes"])
        record = {key: value for key, value in step.items() if key != "recipes"}
        steps.append(
            {**record, "step_order": order, "just_recipe": command, "command_line": command}
        )
    return steps


def current_commands(series: Sequence[str]) -> list[str]:
    """A record's command series with each upstream recipe described as it runs today.

    The source YAML annotated them with a nonexistent `mtp.cli` and left out
    `just download-kg` (#615, #621).
    """
    current = {command.split("  #")[0]: command for command in UPSTREAM_COMMANDS}

    def described(command: str) -> str:
        recipe = command.split("  #")[0]
        if recipe in current:
            return current[recipe]
        # The recipe name is the instruction; a hint naming mtp.cli is wrong.
        return recipe if "mtp.cli" in command else command

    commands = [described(command) for command in series]
    recipes = [command.split("  #")[0] for command in commands]
    if "just taxa-trait-matrix" in recipes and "just download-kg" not in recipes:
        commands.insert(recipes.index("just taxa-trait-matrix"), current["just download-kg"])
    return commands


# A recipe header: an optional @, the name, its parameters, and a colon that is not an
# assignment's :=. Parameters may carry defaults, such as spec="workflows/x.yaml".
RECIPE_HEADER = re.compile(r"^@?([A-Za-z0-9][\w-]*)((?:\s+[^:]*)?):(?!=)")
RUNS = re.compile(r"(scripts/[\w./-]+\.py)|-m\s+(mtp(?:\.\w+)+)")


def justfile_recipes(text: str) -> dict[str, str]:
    """The body of each Justfile recipe that runs without arguments, by recipe name.

    A recipe with a required parameter, such as `core-screen run output`, cannot be a step
    of a figure's command series as written, so it is left out (#622).
    """
    recipes: dict[str, list[str]] = {}
    body: list[str] | None = None
    for line in text.splitlines():
        header = RECIPE_HEADER.match(line)
        if header:
            parameters = shlex.split(header.group(2))
            runnable = all("=" in name or name.startswith("*") for name in parameters)
            body = recipes.setdefault(header.group(1), []) if runnable else None
        elif body is not None and line[:1] in ("\t", " "):
            body.append(line.strip())
        elif line.strip() and not line.startswith("#"):
            body = None
    return {name: "\n".join(lines) for name, lines in recipes.items()}


def recipes_by_code(recipes: Mapping[str, str]) -> dict[str, list[str]]:
    """The recipes that run each script or mtp module, by its path in the repository."""
    found: dict[str, list[str]] = {}
    for name, body in recipes.items():
        for script, module in RUNS.findall(body):
            path = script or f"src/{module.replace('.', '/')}.py"
            if name not in found.setdefault(path, []):
                found[path].append(name)
    return found


def unmerged_source(code: str) -> tuple[str, str] | None:
    """The pull request whose unmerged code drew a figure, or None when main draws it
    (#614)."""
    return UNMERGED_CODE.get(code)


def drawing_command(code: str, by_code: Mapping[str, Sequence[str]]) -> str:
    """What draws a figure: the recipes that run its code, or why nothing here does (#622)."""
    unmerged = unmerged_source(code)
    if unmerged:
        name, ref = unmerged
        if (REPO_ROOT / code).exists():
            return f"# not rerun on main: drawn by {code} as {name} has it, at {ref}"
        return f"# not rerun on main: {code} is only in {name}, at {ref}"
    if code in by_code:
        return " && ".join(f"just {recipe}" for recipe in by_code[code])
    if (REPO_ROOT / code).exists():
        return f"uv run python {code}"
    return f"# not reproducible from this repository: {code} is not in it"


def valid_command(command: str, recipes: Mapping[str, str]) -> str | None:
    """A carried-over command without its note, or None when it runs a recipe, script or
    module that does not exist (#622). The note is not read: the September records wrote
    real recipes with notes naming scripts that were never committed, such as `just
    trait-heatmaps  # uv run python scripts/create_trait_Heatmaps.py` (#704)."""
    parts = [part.strip() for part in command.split("  #")[0].split("&&")]
    for part in parts:
        words = part.split()
        if words[:1] == ["just"] and len(words) > 1 and words[1] in recipes:
            continue
        if words[:3] == ["uv", "run", "python"] and len(words) > 3:
            module = words[3] == "-m" and len(words) > 4
            path = f"src/{words[4].replace('.', '/')}.py" if module else words[3]
            if (REPO_ROOT / path).exists():
                continue
        return None
    return " && ".join(parts)


# Scripts that read trait-visualization/trait-profile-investigation/six-shared-traits/
# six_shared_trait_summary.tsv, which `just six-shared-trait-sankeys` writes (#716).
SIX_SHARED_SUMMARY = f"{PAIRED}six-shared-traits/six_shared_trait_summary.tsv"
SIX_SHARED_SUMMARY_READERS = frozenset(
    {
        "scripts/create_pd_cellulose_analysis.py",
        "scripts/create_pd_significant_condition_taxon_trait_network.py",
    }
)


def figure_commands(
    series: Sequence[str],
    code: str,
    recipes: Mapping[str, str],
    by_code: Mapping[str, Sequence[str]],
) -> list[str]:
    """A figure's command series: the upstream recipes, the carried-over steps that still
    exist in pipeline order, and what draws the figure (#615, #622, #681). A step later in
    the pipeline than the drawing one cannot feed the figure, so a carried-over stand-in
    such as `just trait-profile-investigation` before a heatmap `just trait-heatmaps`
    draws is dropped (#704). A figure that nothing here draws gets only the reason."""
    drawn = drawing_command(code, by_code)
    if drawn.startswith("#"):
        return [drawn]
    upstream = [command.split("  #")[0] for command in UPSTREAM_COMMANDS]
    drawing = set(drawn.split(" && "))
    last = max(step_order(part) for part in drawing)
    kept: list[str] = []
    for command in series:
        valid = valid_command(command, recipes)
        if not valid or valid in (*upstream, *kept):
            continue
        # A step the drawing command runs anyway is not repeated before it
        if all(runs_in(part, drawing, by_code) for part in valid.split(" && ")):
            continue
        # A recipe later in the pipeline than the drawing one cannot feed the figure; a
        # script that no drawing recipe runs is kept, at the end (#716)
        if valid.startswith("just ") and step_order(valid) > last:
            continue
        kept.append(valid)
    if (
        code in SIX_SHARED_SUMMARY_READERS
        and "six-shared-trait-sankeys" in recipes
        and "just six-shared-trait-sankeys" not in kept
    ):
        kept.append("just six-shared-trait-sankeys")
    return [*UPSTREAM_COMMANDS, *sorted(kept, key=step_order), drawn]


def runs_in(command: str, drawing: set[str], by_code: Mapping[str, Sequence[str]]) -> bool:
    """Whether the drawing recipes run ``command``: it is one of them, or the script or
    module one of them runs."""
    if command in drawing:
        return True
    words = command.split()
    if words[:3] != ["uv", "run", "python"] or len(words) < 4:
        return False
    module = words[3] == "-m" and len(words) > 4
    path = f"src/{words[4].replace('.', '/')}.py" if module else words[3]
    return any(f"just {recipe}" in drawing for recipe in by_code.get(path, []))


def step_order(command: str) -> int:
    """Where a command's first recipe runs in PIPELINE_STEPS, or after them all (#681)."""
    words = command.split()
    recipe = words[1] if words[:1] == ["just"] and len(words) > 1 else ""
    return next(
        (order for order, step in enumerate(PIPELINE_STEPS) if recipe in step["recipes"]),
        len(PIPELINE_STEPS),
    )


# The plates read the depletion table, the guild table, the calibration criteria,
# disease_control_comparison.tsv and the cellulose_decr tables and captions, so the recipes
# that write those run first (#681, #704).
PLATE_COMMANDS = (
    "just analyze-depletion",
    "just guild-maps",
    "just calibration-report",
    "just contrast-orientation",
    "just cellulose-decr",
    "just cellulose-decr-figures",
    "just figure-review-plates",
)


def plate_provenance(rec: dict[str, Any], methods_path: str, inputs: Mapping[str, str]) -> None:
    """Point a plate's provenance record at the plate script and the inputs it read.

    The source YAML named data/derived/figure_review_2026-09-21/slides/generate_tufte_plates.py,
    which is not in the repository (#613, #621). Plates IV and V read the captions file that
    `just cellulose-decr-figures` writes, so that recipe runs first. A rebuild reads the
    previous build's record, so the two recipes are appended only once (#639), and the
    inputs are the ones `just figure-review-plates` recorded for this plate (#637).
    """
    rec["generator_script_path"] = "scripts/generate_tufte_plates.py"
    rec["just_recipe"] = "just figure-review-plates"
    # The slide's methods link, which #613 pointed at committed documents (#623)
    rec["methods_doc_path"] = methods_path
    series = [
        c
        for c in rec.get("command_series", [])
        if "generate_tufte_plates.py" not in c and c not in PLATE_COMMANDS
    ]
    # trait-profile-investigation reads the metadata `just trait-heatmaps` writes (#681)
    if "just trait-profile-investigation" in series and "just trait-heatmaps" not in series:
        series.insert(series.index("just trait-profile-investigation"), "just trait-heatmaps")
    rec["command_series"] = [*series, *PLATE_COMMANDS]
    rec["input_data_files"] = list(inputs)
    rec["input_data_sha256s"] = list(inputs.values())


STEP_IDS = frozenset(step["step_id"] for step in PIPELINE_STEPS)
# The ORA Sankeys (slides 44-46) read the ORA table, which the binary profiles feed: their
# records named only the shared steps 01-05, the two ORA recipes and no methods (#2594)
SANKEY_STEPS = (*UPSTREAM_STEPS, "step_06_study_trait_profiles_ora", "step_11_arm2_ora_analysis")
SANKEY_UPSTREAM_COMMANDS = (*UPSTREAM_COMMANDS, "just study-trait-profiles-ora")
ORA_METHODS = "methods/ora_enrichment.md"


def drawn_provenance(
    rec: dict[str, Any],
    row: Mapping[str, str],
    recipes: Mapping[str, str],
    by_code: Mapping[str, Sequence[str]],
) -> None:
    """Point a figure's record at the code its slide links and the commands that draw it.

    Carried-over records named scripts that are not in the repository, or ended their
    command series with one (#614, #622); a moved Table 1 map reads the table behind it.
    """
    code = row["code_path"]
    rec["generator_script_path"] = code
    rec["command_series"] = figure_commands(rec.get("command_series", []), code, recipes, by_code)
    rec["just_recipe"] = rec["command_series"][-1]
    # A figure drawn by unmerged code comes from no step of main's pipeline
    unmerged = unmerged_source(code)
    rec["pipeline_step_ids"] = [
        step for step in rec.get("pipeline_step_ids", []) if step in STEP_IDS and not unmerged
    ]
    if row["figure_file_path"] in TABLE1_MAP_FIGURES:
        # The maps' tables come first (#2637)
        tables = "just table1-trait-maps"
        if tables not in rec["command_series"]:
            rec["command_series"].insert(-1, tables)
        # Every table the slide text reads (#2615)
        rec["input_data_files"] = table1_map_quoted_tables()
        rec["input_data_sha256s"] = []
        rec["methods_doc_path"] = row["methods_path"]
    elif row["figure_file_path"] in MOVED_FIGURES.values():
        rec["input_data_files"] = [row["evidence_path"]]
        rec["input_data_sha256s"] = []
        rec["methods_doc_path"] = row["methods_path"]
    elif row["figure_file_path"].startswith(GUILD_SANKEYS_DIR):
        # Profile ORA calls: Arm 2, not the default for a new record (#2529)
        rec["analytical_arm"] = "arm2_ora_enrichment"
        # The recipe takes the ORA table's path, so it is not one the Justfile maps (#2475);
        # the inputs carry the hashes the figures were drawn from, so a changed one is
        # reported (#2476)
        rec["command_series"] = [*SANKEY_UPSTREAM_COMMANDS, *GUILD_SANKEY_COMMANDS]
        rec["just_recipe"] = GUILD_SANKEY_COMMANDS[-1]
        rec["pipeline_step_ids"] = list(SANKEY_STEPS)
        rec["methods_doc_path"] = ORA_METHODS
        drawn_from = guild_sankey_record().get("inputs", {})
        rec["input_data_files"] = list(GUILD_SANKEY_INPUTS)
        rec["input_data_sha256s"] = [
            f"{rel}:{drawn_from.get(name, {}).get('sha256', '')}"
            for name, rel in GUILD_SANKEY_INPUT_FILES.items()
        ]
    elif row["figure_file_path"].startswith(ORA_SUMMARY_DIR):
        rec["analytical_arm"] = "arm2_ora_enrichment"
        rec["command_series"] = list(ORA_SUMMARY_COMMANDS)
        rec["just_recipe"] = ORA_SUMMARY_COMMANDS[-1]
        drawn_from = loaded_ora_summary(row).get("inputs", {})
        rec["input_data_files"] = list(GUILD_SANKEY_INPUTS)
        rec["input_data_sha256s"] = [
            f"{rel}:{drawn_from.get(name, {}).get('sha256', '')}"
            for name, rel in GUILD_SANKEY_INPUT_FILES.items()
        ]
    elif row["figure_file_path"].startswith(SIX_SANKEYS_DIR):
        rec["analytical_arm"] = "arm2_ora_enrichment"
        rec["command_series"] = [*SANKEY_UPSTREAM_COMMANDS, *SIX_SANKEY_COMMANDS]
        rec["just_recipe"] = SIX_SANKEY_COMMANDS[-1]
        rec["pipeline_step_ids"] = list(SANKEY_STEPS)
        rec["methods_doc_path"] = ORA_METHODS
        drawn_from = six_sankey_record().get("inputs", {})
        rec["input_data_files"] = list(GUILD_SANKEY_INPUTS)
        rec["input_data_sha256s"] = [
            f"{rel}:{drawn_from.get(name, {}).get('sha256', '')}"
            for name, rel in GUILD_SANKEY_INPUT_FILES.items()
        ]
    elif code in SIX_SHARED_SUMMARY_READERS:
        inputs = list(rec.get("input_data_files", []))
        if SIX_SHARED_SUMMARY not in inputs:
            inputs.append(SIX_SHARED_SUMMARY)
            rec["input_data_files"] = inputs


def cellulose_figure_provenance(rec: dict[str, Any], tables: dict[str, str]) -> None:
    """Point a cellulose_decr figure's provenance record at what draws it (#556).

    `just cellulose-decr-figures` draws the figures from the committed tables and records
    the tables it read with their hashes. A record carried over from the source YAML still
    names the generator of AGY's deck, so every field that says how the figure was made is
    replaced, whichever branch built the record.
    """
    rec["generator_script_path"] = "src/mtp/cellulose_decr/figures.py"
    rec["just_recipe"] = "just cellulose-decr-figures"
    rec["command_series"] = [
        *UPSTREAM_COMMANDS,
        "just contrast-orientation",
        "just cellulose-decr",
        "just cellulose-decr-figures",
    ]
    rec["pipeline_step_ids"] = [
        *UPSTREAM_STEPS,
        "step_12_arm3_sign_and_logratios",
        "step_13_tufte_plates_and_slide_deck_v3",
    ]
    rec["upstream_raw_inputs"] = ["data/raw/full_dump.csv", *KG_INPUTS]
    rec["input_data_files"] = [f"{CELLULOSE_DIR}/{name}" for name in tables]
    rec["input_data_sha256s"] = list(tables.values())
    rec["methods_doc_path"] = "methods/cellulose_decr.md"


def load_cellulose_captions(repo: Path) -> dict[str, dict[str, Any]]:
    """Slide text for the cellulose_decr figures, worded from its committed tables (#556).

    ``just cellulose-decr-figures`` writes it beside the figures, so the slides change with
    the tables instead of carrying hand-copied numbers.
    """
    path = repo / CELLULOSE_DIR / "figures" / "figure_captions.json"
    if not path.exists():
        raise FileNotFoundError(f"missing {path}; run `just cellulose-decr-figures` first")
    captions: dict[str, dict[str, Any]] = json.loads(path.read_text(encoding="utf-8"))
    return captions


def recorded_commit(path: Path) -> str | None:
    """A provenance file's code_commit when it is a clean commit, else None."""
    if not path.exists():
        return None
    commit = json.loads(path.read_text(encoding="utf-8")).get("code_commit") or ""
    return commit if re.fullmatch(r"[0-9a-f]{40}", commit) else None


def cellulose_revision(repo: Path) -> str | None:
    """The commit that drew the cellulose_decr figures, or None if it was modified or unknown.

    The cellulose slides link their code, methods and tables at that commit: those files
    are newer than the rerun revision the other slides cite, and a branch name moves (#556).
    """
    return recorded_commit(repo / CELLULOSE_DIR / "figures" / "figures_provenance.json")


def plate_revision(repo: Path) -> str | None:
    """The commit that drew the methods and Tufte plates, where their code is linked (#613).

    scripts/generate_tufte_plates.py is not in the rerun revision the plate slides' tables
    come from, so their CODE link needs the commit `just figure-review-plates` records.
    """
    return recorded_commit(repo / PLATES_DIR / "plates_provenance.json")


def guild_sankey_revision(repo: Path) -> str | None:
    """The commit that drew the oxygen-group Sankeys, where their code is linked (#2464)."""
    return recorded_commit(repo / GUILD_SANKEYS_PROVENANCE)


# What the slide text and the checks read from the provenance (#2499)
GUILD_SANKEY_RECORD_KEYS = (
    "code_commit",
    "inputs",
    "ora_thresholds",
    "support",
    "groups",
    "counts",
    "outputs",
)


def guild_sankey_record(repo: Path | None = None) -> dict[str, Any]:
    """The oxygen-group Sankeys' provenance in ``repo`` (default: this checkout); their slide
    quotes its counts (#2464)."""
    path = (REPO_ROOT if repo is None else repo) / GUILD_SANKEYS_PROVENANCE
    if not path.exists():
        raise FileNotFoundError(
            f"missing {path}: draw the figures with `just guild-sankeys <ORA table>` (#2464)"
        )
    record: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    counts = record.get("counts", {})
    figure = counts.get("figures", {}).get("oxygen_guild_sankey_combined", {})
    missing = [
        key
        for key, present in (
            *((key, key in record) for key in GUILD_SANKEY_RECORD_KEYS),
            *((f"counts.{key}", key in counts) for key in ("enriched_profiles", "overlap")),
            ("counts.figures.oxygen_guild_sankey_combined.groups", "groups" in figure),
        )
        if not present
    ]
    if missing:
        raise ValueError(
            f"{path} lacks {missing}: it was written by an earlier mtp.guild_sankeys; redraw "
            "with `just guild-sankeys <ORA table> --overwrite` (#2499)"
        )
    return record


def guild_sankey_slide_text(
    record: Mapping[str, Any] | None, coenrichment: Mapping[str, Any] | None = None
) -> dict[str, str]:
    """The oxygen-group Sankey slide's text, or, before `just guild-sankeys` has drawn the
    figure, a note saying so. A build without the figures stops when guild_sankey_record
    finds no provenance, with a message saying how to draw them (#638, #2499); one without
    the co-enrichment test stops at coenrichment_problems (#2542)."""
    if record is None:
        missing = "Not drawn: run `just guild-sankeys` (#2464)."
        return {"takeaway": missing, "caveat": missing}
    return guild_sankey_text(record, coenrichment)


def coenrichment_record(repo: Path | None = None) -> dict[str, Any]:
    """The #2506 co-enrichment test's provenance in ``repo`` (default: this checkout), with
    its null comparison by group under ``null_rows``; slide 44's caveat quotes both (#2542)."""
    root = REPO_ROOT if repo is None else repo
    path = root / COENRICHMENT_PROVENANCE
    if not path.exists():
        raise FileNotFoundError(
            f"missing {path}: run `just oxygen-coenrichment <ORA table>` (#2506, #2542)"
        )
    record: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    missing = [key for key in COENRICHMENT_RECORD_KEYS if key not in record]
    if missing:
        raise ValueError(f"{path} lacks {missing}: rerun `just oxygen-coenrichment` (#2542)")
    table = root / COENRICHMENT_NULL
    if not table.exists():
        raise FileNotFoundError(
            f"missing {table}: rerun `just oxygen-coenrichment <ORA table>` (#2506, #2560)"
        )
    with table.open(encoding="utf-8", newline="") as handle:
        record["null_rows"] = {row["groups"]: row for row in csv.DictReader(handle, delimiter="\t")}
    return record


COENRICHMENT_PAIR = "aerobe+facultative"


def null_phrase(row: Mapping[str, str], name: str, draws: int) -> str:
    """One group combination's count against the #2506 null: fewer, more or within its 95%
    range, with the one-sided p, written as a bound at the least p the draws can give
    (#2542, #2554, #2556)."""
    observed = int(row["observed"])
    low, high = float(row["null_low"]), float(row["null_high"])
    expected = f"{float(row['null_mean']):.0f} (95% {low:.0f}\N{EN DASH}{high:.0f}) expected"

    def p_text(value: float) -> str:
        floor = 1 / (draws + 1)
        return f"p ≤ {1 / draws:.3g}" if value <= floor * (1 + 1e-9) else f"p = {value:.3f}"

    head = f"the {observed:,} {name} profiles are"
    if observed < low:
        return f"{head} fewer than the {expected} (one-sided {p_text(float(row['p_less']))})"
    if observed > high:
        return f"{head} more than the {expected} (one-sided {p_text(float(row['p_greater']))})"
    return f"{head} within the {expected}"


def coenrichment_text(record: Mapping[str, Any]) -> str:
    """Slide 44's sentence on the all-three overlap and the aerobe+facultative overlap it
    quotes, each against the #2506 null; it states the test's result, not a cause (#2542,
    #2554)."""
    draws = int(record["null"]["draws"])
    rows = record["null_rows"]
    return (
        "Under a null that keeps every profile's and every trait's number of significant "
        f"calls ({draws:,} curveball draws, #2506), "
        f"{null_phrase(rows[COENRICHMENT_ALL], 'all-three', draws)}, and "
        f"{null_phrase(rows[COENRICHMENT_PAIR], 'aerobe+facultative', draws)}."
    )


def coenrichment_problems(
    repo: Path, record: Mapping[str, Any], guild: Mapping[str, Any]
) -> list[str]:
    """Why the co-enrichment test slide 44 quotes is not one committed code ran on the ORA
    table the oxygen-group Sankeys were drawn from, or its table is not the one it wrote
    (#2542)."""
    found = []
    commit = str(record.get("code_commit") or "")
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        found.append(f"run from uncommitted code ({commit or 'no commit recorded'})")
    enrichment = record.get("inputs", {}).get("enrichment", {}).get("sha256")
    if enrichment != guild.get("inputs", {}).get("enrichment", {}).get("sha256"):
        found.append("not run on the ORA table the oxygen-group Sankeys were drawn from")
    overlap = guild.get("counts", {}).get("overlap", {})
    for key, sankey_key, name in (
        (COENRICHMENT_ALL, "all", "all-three"),
        (COENRICHMENT_PAIR, COENRICHMENT_PAIR, COENRICHMENT_PAIR),
    ):
        observed = record.get("observed", {}).get(key)
        if observed != overlap.get(sankey_key):
            found.append(
                f"its {name} count ({observed}) is not the Sankeys' ({overlap.get(sankey_key)})"
            )
    table = repo / COENRICHMENT_NULL
    name = COENRICHMENT_NULL.removeprefix(COENRICHMENT_DIR)
    if not table.exists() or sha256_file(table) != record.get("outputs", {}).get(name):
        found.append(f"{COENRICHMENT_NULL}: not the file that was written")
    return found


def guild_sankey_source_note(drawn: str) -> str:
    """A verified oxygen-group Sankey slide's source note (#2464, #2476)."""
    return drawn_source_note(drawn, "just guild-sankeys", GUILD_SANKEYS_PROVENANCE, "#2464, #2476")


# What the six-trait slides' text and checks read from their provenance (#2471)
SIX_SANKEY_RECORD_KEYS = (
    "code_commit",
    "inputs",
    "ora_thresholds",
    "support",
    "traits",
    "counts",
    "outputs",
)
SIX_SANKEY_COMMANDS = ["just analyze", f"just six-trait-sankeys {GUILD_SANKEY_INPUT} --overwrite"]


def six_sankey_record(repo: Path | None = None) -> dict[str, Any]:
    """The six-trait Sankeys' provenance in ``repo`` (default: this checkout) (#2471)."""
    path = (REPO_ROOT if repo is None else repo) / SIX_SANKEYS_PROVENANCE
    if not path.exists():
        raise FileNotFoundError(
            f"missing {path}: draw the figures with `just six-trait-sankeys <ORA table>` (#2471)"
        )
    record: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    figures = record.get("counts", {}).get("figures", {})
    missing = [key for key in SIX_SANKEY_RECORD_KEYS if key not in record] + [
        f"counts.figures.{Path(rel).stem}"
        for rel in SIX_SANKEYS.values()
        if Path(rel).stem not in figures
    ]
    if missing:
        raise ValueError(
            f"{path} lacks {missing}: redraw with `just six-trait-sankeys <ORA table> "
            "--overwrite` (#2471)"
        )
    return record


def six_sankey_text(record: Mapping[str, Any] | None, direction: str) -> dict[str, str]:
    """A six-trait slide's takeaway and caveat from its provenance, or a note that the figure
    is not drawn; a build without the figures stops at the missing provenance (#2471)."""
    if record is None:
        missing = "Not drawn: run `just six-trait-sankeys` (#2471)."
        return {"takeaway": missing, "caveat": missing}
    word = {"inc": "increased", "dec": "decreased"}[direction]
    figure = record["counts"]["figures"][Path(SIX_SANKEYS[direction]).stem]
    thresholds = record["ora_thresholds"]
    support = record["support"]
    facultative = next(t["label"] for t in record["traits"] if t["column"] == "METPO:1000608")
    fecal = share_text(figure["fecal_memberships"], figure["memberships"])
    takeaway = (
        f"ORA enrichments of the six Table 1 traits among {word} signatures: "
        f"{figure['links']} of {figure['links_passing']} supported condition → body-site links "
        f"drawn ({figure['conditions']} of {figure['conditions_passing']} conditions), "
        f"{figure['memberships']:,} enriched-profile memberships, {fecal} fecal."
    )
    caveat = (
        f"Profile-level ORA calls (BH q ≤ {thresholds['q']}, fold ≥ {thresholds['fold']}) on "
        "reported taxon signatures, not a paired condition test; links need "
        f"≥ {support['min_profiles']} enriched profiles. Each node's links, traits and "
        f"profile-trait memberships are in {Path(SIX_SANKEYS_PROVENANCE).name}. Redrawn with "
        f"METPO:1000608 labelled '{facultative}'."
    )
    return {"takeaway": takeaway, "caveat": caveat}


def six_sankey_revision(repo: Path) -> str | None:
    """The commit that drew the six-trait Sankeys, where their code is linked (#2471)."""
    return recorded_commit(repo / SIX_SANKEYS_PROVENANCE)


# What the ORA summary slides' text and checks read from their provenance (#2599)
ORA_SUMMARY_RECORD_KEYS = (
    "code_commit",
    "inputs",
    "ora_thresholds",
    "selection",
    "counts",
    "top_traits",
    "outputs",
)
ORA_SUMMARY_CODE = "src/mtp/ora_summary_figures.py"
ORA_SUMMARY_COMMANDS = [
    "just analyze",
    f"just ora-summary-figures {GUILD_SANKEY_INPUT} --overwrite",
]
ORA_SUMMARY_TAGS = {
    "enrichment_infographic": "ORA summary infographic",
    "trait_enrichment_x_histogram": "Trait enrichment frequency",
    "profile_enrichment_y_histogram": "Taxon-list enrichment depth",
}
# The provenance this build read from the input root, for the figure records (#2599)
ORA_SUMMARY_LOADED: dict[str, Any] = {}


def ora_summary_record(repo: Path) -> dict[str, Any]:
    """The ORA summary figures' provenance in the input root ``repo`` (#2599)."""
    path = repo / ORA_SUMMARY_PROVENANCE
    if not path.exists():
        raise FileNotFoundError(
            f"missing {path}: draw the figures with `just ora-summary-figures <ORA table> "
            f"--output-dir <input root>/{ORA_SUMMARY_DIR}` (#2599)"
        )
    record: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    figures = record.get("counts", {}).get("figures", {})
    missing = [key for key in ORA_SUMMARY_RECORD_KEYS if key not in record] + [
        f"counts.figures.{stem}" for stem in ORA_SUMMARY if stem not in figures
    ]
    if missing:
        raise ValueError(
            f"{path} lacks {missing}: redraw with `just ora-summary-figures <ORA table> "
            "--overwrite` (#2599)"
        )
    ORA_SUMMARY_LOADED.clear()
    ORA_SUMMARY_LOADED.update(record)
    return record


def loaded_ora_summary(row: Mapping[str, str]) -> Mapping[str, Any]:
    """The provenance this build read, for the figure record of the slide ``row`` (#2599)."""
    if not ORA_SUMMARY_LOADED:
        raise ValueError(f"{row['figure_file_path']}: no {ORA_SUMMARY_PROVENANCE} was read")
    return ORA_SUMMARY_LOADED


def ora_summary_revision(repo: Path) -> str | None:
    """The commit that drew the ORA summary figures, where their code is linked (#2599)."""
    return recorded_commit(repo / ORA_SUMMARY_PROVENANCE)


def ora_summary_fields(record: Mapping[str, Any], rel: str) -> dict[str, Any]:
    """What an ORA summary slide shows and links besides its text (#2599): a redrawn Ilyas
    figure credits both, the design in the caveat and source note (#2495, #2512)."""
    stem = Path(rel).stem
    return {
        "owner": "Ilyas / Marcin",
        "tag": f"{ORA_SUMMARY_TAGS[stem]}, redrawn from the final rerun",
        "design_credit": DESIGN_CREDIT_PR315,
        "figure_file_path": rel,
        "code_path": ORA_SUMMARY_CODE,
        "evidence_path": GUILD_SANKEY_INPUT,
        "code_ref": guild_sankey_commit(record),
        # The slide text quotes only the figures' provenance (#2492)
        "quoted_tables": [ORA_SUMMARY_PROVENANCE],
    }


def ora_summary_text(record: Mapping[str, Any], rel: str) -> tuple[str, str, str]:
    """An ORA summary slide's title, takeaway and caveat, every number from the figure's
    provenance (#2599). The figures call a profile (one direction of one experiment) a list,
    as the manuscript does."""
    c = record["counts"]
    q, fold = record["ora_thresholds"]["q"], record["ora_thresholds"]["fold"]
    times = "\N{MULTIPLICATION SIGN}"
    tested = (
        f"BH q ≤ {q} and fold ≥ {fold} across {c['tests']:,} testable pairs "
        f"({c['lists']:,} human profiles {times} {c['traits_tested']:,} traits;"
    )
    stem = Path(rel).stem
    figure = c["figures"][stem]
    lists_note = "The figure calls a profile, one direction of one experiment, a list."
    credit = f"Design: {DESIGN_CREDIT_PR315}."
    plain = "Counts of profile-level ORA calls on reported taxon signatures, not a paired test."
    if stem == "enrichment_infographic":
        selection = record["selection"]
        title = (
            f"{c['significant_calls']:,} ORA enrichment calls describe individual microbial "
            "profiles"
        )
        takeaway = (
            f"{c['significant_calls']:,} profile {times} trait enrichment calls pass {tested} "
            f"{c['calls_inc']:,} inc vs {c['calls_dec']:,} dec); {c['active_lists']:,} profiles "
            "carry at least one enriched trait."
        )
        caveat = (
            f"Panels: the top {figure['top_traits_drawn']} traits by enriched profiles; the "
            f"mean enriched traits per profile for the top {figure['conditions_drawn']} of "
            f"{figure['conditions_qualifying']} BugSigDB conditions with ≥ "
            f"{selection['min_condition_lists']} profiles "
            f"({single_study_text(figure['conditions_single_study_drawn'])}) and the top "
            f"{figure['body_sites_drawn']} of {figure['body_sites_qualifying']} body sites with "
            f"≥ {selection['min_body_site_lists']}. Profile ORA is not a paired condition test. "
            f"{lists_note} {credit}"
        )
    elif stem == "trait_enrichment_x_histogram":
        title = (
            f"{c['active_traits']} of {c['traits_tested']} traits are ORA-enriched in at least "
            "one profile"
        )
        takeaway = (
            f"{c['significant_calls']:,} profile {times} trait enrichments pass {tested} "
            f"{c['calls_inc']:,} inc vs {c['calls_dec']:,} dec), binned by each trait's "
            f"enriched-profile count ({figure['bin_width']} per bin, log scale); the most "
            f"frequent trait is enriched in {c['max_lists_per_trait']:,} profiles."
        )
        caveat = f"{plain} {lists_note} {credit}"
    else:
        title = (
            f"{c['active_lists']:,} of {c['lists']:,} profiles carry at least one ORA-enriched "
            "trait"
        )
        takeaway = (
            f"Profiles with an enriched trait ({c['active_lists_inc']:,} increased, "
            f"{c['active_lists_dec']:,} decreased), binned by enriched traits per profile "
            f"({figure['bin_width']} per bin, log scale); the deepest carries "
            f"{c['max_traits_per_list']:,} enriched traits. Calls pass {tested} "
            f"{c['significant_calls']:,} calls)."
        )
        caveat = f"{plain} {lists_note} {credit}"
    return title, takeaway, caveat


def single_study_text(count: int) -> str:
    """How many drawn conditions rest on one study, which the panel notes per row (#2629)."""
    if count == 0:
        return "each from at least two studies"
    return f"{count_word(count).lower()} of them from a single study"


def ora_summary_problems(
    repo: Path, record: Mapping[str, Any], figures: Sequence[str], metrics: Mapping[str, Any]
) -> list[str]:
    """Why the ORA summary figures shown are not drawn by committed code from the input
    root's tables, are not the files that were drawn, or count other tests, calls, profiles
    or traits than the tables the rest of the deck reads (#2599)."""
    found = []
    commit = str(record.get("code_commit") or "")
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        found.append(f"drawn from uncommitted code ({commit or 'no commit recorded'})")
    inputs = record.get("inputs", {})
    for name, rel in GUILD_SANKEY_INPUT_FILES.items():
        table = repo / rel
        if not table.exists():
            found.append(f"{rel}: missing")
        elif sha256_file(table) != inputs.get(name, {}).get("sha256"):
            found.append(f"{rel}: not the table the ORA summary figures were drawn from")
    outputs = record.get("outputs", {})
    for rel in figures:
        for shown in (rel, rel.removesuffix(".png") + ".svg"):
            path = repo / shown
            name = shown.removeprefix(ORA_SUMMARY_DIR)
            if name not in outputs or not path.exists() or sha256_file(path) != outputs[name]:
                found.append(f"{shown}: not the file that was drawn")
    counts = record.get("counts", {})
    enriched = metrics.get("ora_enrichment")
    if enriched is None:
        found.append("no ORA results header to compare its counts with")
        return found
    # A reference that is missing is a problem, not a match with the record itself (#2630)
    expected = {
        "tests": enriched.tests,
        "significant_calls": enriched.calls,
        "lists": enriched.input_profiles,
        "traits_tested": metrics.get("trait_count"),
    }
    for key, value in expected.items():
        if value is None:
            found.append(f"the rerun records no {key} to compare with")
        elif counts.get(key) != value:
            found.append(f"its {key} count ({counts.get(key)}) is not the rerun's ({value})")
    thresholds = record.get("ora_thresholds", {})
    for key, value in (("q", enriched.p_threshold), ("fold", enriched.fold)):
        try:
            same = float(thresholds.get(key, "nan")) == float(value)
        except (TypeError, ValueError):
            same = False
        if not same:
            found.append(
                f"its {key} threshold ({thresholds.get(key)}) is not the rerun's ({value})"
            )
    return found


def drawn_source_note(drawn: str, recipe: str, provenance: str, issues: str) -> str:
    """A verified checkout-drawn Sankey slide's source note: what drew it and what the build
    checked, citing the figure's own issues (#2464, #2471, #2531)."""
    return (
        f"Drawn {'at ' + drawn[:12] if drawn else 'without a clean commit'} by "
        f"`{recipe}` from the rerun's {GUILD_SANKEY_INPUT} and the tables beside it; the "
        f"figure and those tables match the SHA-256s in {provenance} ({issues})."
    )


def guild_sankey_commit(record: Mapping[str, Any] | None) -> str | None:
    """The clean commit that drew the oxygen-group Sankeys, where their code is linked."""
    commit = str((record or {}).get("code_commit") or "")
    return commit if re.fullmatch(r"[0-9a-f]{40}", commit) else None


def share_text(part: int, whole: int) -> str:
    """A percentage that never rounds a partial share to 0% or 100%, nor divides by zero
    (#2511)."""
    if whole <= 0:
        return "no profiles to compare"
    percent = round(100 * part / whole)
    if part < whole and percent == 100:
        return "over 99%"
    if part > 0 and percent == 0:
        return "under 1%"
    return f"{percent}%"


def guild_sankey_text(
    record: Mapping[str, Any], coenrichment: Mapping[str, Any] | None = None
) -> dict[str, str]:
    """The oxygen-group Sankey slide's takeaway and caveat, from the counts its provenance
    records: what is drawn, what passes support, and the panels' overlap (#2464, #2477,
    #2478)."""
    groups = [group["key"] for group in record["groups"]]
    labels = {group["key"]: group["label"] for group in record["groups"]}
    counts = record["counts"]
    figure = counts["figures"]["oxygen_guild_sankey_combined"]
    thresholds = record["ora_thresholds"]
    support = record["support"]

    def per_group(values: Mapping[str, Any], key: str) -> str:
        return " / ".join(f"{values[group][key]:,}" for group in groups)

    takeaway = (
        f"Profiles with ORA enrichment (BH q ≤ {thresholds['q']}, fold ≥ {thresholds['fold']}) "
        f"for the {' / '.join(labels[group] for group in groups)} panels: "
        f"{per_group(counts['enriched_profiles'], 'inc')} increased and "
        f"{per_group(counts['enriched_profiles'], 'dec')} decreased in all; "
        f"{per_group(figure['groups'], 'enriched_inc_profiles')} and "
        f"{per_group(figure['groups'], 'enriched_dec_profiles')} fall in the "
        f"{figure['pairs']} condition → body-site pairs drawn (top {figure['conditions']} of "
        f"{figure['conditions_passing']} conditions; {figure['pairs_passing']} pairs pass "
        "support)."
    )
    overlap = counts["overlap"]
    # Proportions of the overlap, from the provenance rather than typed in (#2478)
    facultative = sum(counts["enriched_profiles"]["facultative"].values())
    shared = overlap["aerobe+facultative"]
    share = share_text(shared, facultative)
    caveat = (
        "Profile-level ORA on reported taxon signatures, not a paired condition test. Every "
        f"panel draws the same pairs (≥ {support['min_profiles']} enriched profiles from "
        f"≥ {support['min_studies']} studies in any panel and direction). Panels overlap: "
        f"{shared:,} of the {facultative:,} facultative-enriched profiles "
        f"({share}) are also aerobe-enriched, and {overlap['all']:,} "
        "profiles are enriched for all three groups. "
        + (f"{coenrichment_text(coenrichment)} " if coenrichment is not None else "")
        + "The facultative panel is the merged METPO:1000608 column alone; the September "
        "figure pooled it with the aerobe guild."
    )
    return {"takeaway": takeaway, "caveat": caveat}


def guild_sankey_problems(
    repo: Path,
    record: Mapping[str, Any],
    figures: Sequence[str],
    directory: str = GUILD_SANKEYS_DIR,
) -> list[str]:
    """Why the Sankeys shown from ``directory`` (the oxygen-group ones by default, or the
    six-trait ones, #2471) are not drawn by committed code from the input root's tables, or
    are not the files that were drawn (#2464, #2476, #2481)."""
    found = []
    commit = str(record.get("code_commit") or "")
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        found.append(f"drawn from uncommitted code ({commit or 'no commit recorded'}) (#2481)")
    inputs = record.get("inputs", {})
    for name, rel in GUILD_SANKEY_INPUT_FILES.items():
        table = repo / rel
        drawn_from = inputs.get(name, {}).get("sha256")
        if not table.exists():
            found.append(f"{rel}: missing")
        elif sha256_file(table) != drawn_from:
            found.append(f"{rel}: not the table the Sankeys were drawn from")
    outputs = record.get("outputs", {})
    for rel in figures:
        path = REPO_ROOT / rel
        name = rel.removeprefix(directory)
        if name not in outputs or not path.exists() or sha256_file(path) != outputs[name]:
            found.append(f"{rel}: not the file that was drawn")
    return found


def figure_root(repo: Path, rel: str) -> Path:
    """Where a slide file is read: this checkout for the plates, the cellulose_decr files and
    the oxygen-group Sankeys, which its own recipes draw, and the input root for everything
    else (#639)."""
    return (
        REPO_ROOT
        if rel.startswith((PLATES_DIR, f"{CELLULOSE_DIR}/", GUILD_SANKEYS_DIR, SIX_SANKEYS_DIR))
        else repo
    )


def rerun_record_date(ref: str, record: str = RERUN_RECORD, root: Path = REPO_ROOT) -> str | None:
    """The committer date, as the cover prints it ("27 November 2026"), of the last commit
    at or before ``ref`` that changed the final rerun's record, or None when this clone
    lacks that history (a shallow CI checkout) or the record (#2458, #2603)."""
    try:
        with Repo(str(root), search_parent_directories=False, expand_vars=False) as repository:
            repository.git.cat_file("-e", f"{ref}^{{commit}}")
            recorded = next(repository.iter_commits(ref, paths=record, max_count=1), None)
    except GitError:
        return None
    if recorded is None:
        return None
    committed = recorded.committed_datetime
    return f"{committed.day} {committed:%B %Y}"


def cover_date_text(ref: str, record: str = RERUN_RECORD, root: Path = REPO_ROOT) -> str:
    """The cover's date: the day the final rerun was recorded, from its own record, not the
    later commit the deck cites for code and tables (#2458, #2603)."""
    date = rerun_record_date(ref, record, root)
    return f"final rerun recorded {date}" if date else f"final rerun, {Path(record).name}"


def git_blob_id(path: Path) -> str:
    """The object id git gives a file's content, to compare it with a committed blob."""
    data = path.read_bytes()
    return hashlib.sha1(b"blob %d\0" % len(data) + data, usedforsecurity=False).hexdigest()


def load_git_trees(folder: Path) -> dict[str, dict[str, str]]:
    """The blob ids of every committed file at each ref, from the `git ls-tree -r -z
    --full-tree <ref>` listings `just figure-review-deck` writes as ``<ref>.tree`` (#637)."""
    trees = {}
    for listing in sorted(folder.glob("*.tree")):
        tree = {}
        for entry in listing.read_text(encoding="utf-8").split("\0"):
            if entry:
                meta, name = entry.split("\t", 1)
                tree[name] = meta.split()[2]
        trees[listing.stem] = tree
    return trees


def revision_problem(
    trees: Mapping[str, Mapping[str, str]], ref: str | None, rel: str, path: Path
) -> str | None:
    """Why ``path`` is not the committed file ``rel`` at ``ref``, or None when it is (#637)."""
    if not ref:
        return "drawn without a clean commit"
    if ref not in trees:
        return f"no listing of {ref[:12]}"
    blob = trees[ref].get(rel)
    if blob is None:
        return f"not committed at {ref[:12]}"
    if not path.exists():
        return "missing"
    if git_blob_id(path) != blob:
        return f"differs from {ref[:12]}"
    return None


# Folders of gitignored outputs, which only their recorded hashes identify.
GITIGNORED = ("data/derived/", *CELLULOSE_FIGURES)


def link_problem(trees: Mapping[str, Mapping[str, str]], ref: str | None, rel: str) -> str | None:
    """Why a link to ``rel`` at ``ref`` would not open, or None when the file is there."""
    if not ref:
        return "no clean revision recorded"
    if ref not in trees:
        return f"no listing of {ref[:12]}"
    return None if rel in trees[ref] else f"not committed at {ref[:12]}"


def committed(rel: str, tree: Mapping[str, str] | None = None) -> bool:
    """Whether a slide file is checked against a revision: it is in the revision's tree, or
    it lies outside the gitignored folders, where a file missing from the tree is a dead
    link rather than an untracked output (#637)."""
    return (tree is not None and rel in tree) or not rel.startswith(GITIGNORED)


PLATE_SCRIPT = "scripts/generate_tufte_plates.py"
# The dependency pins the plates are drawn with: a matplotlib or numpy upgrade redraws them
# too, as the plates recipe's +dirty check already assumes (#2604).
PLATE_ENVIRONMENT = ("pyproject.toml", "uv.lock")


def _import_time_nodes(tree: ast.AST) -> Iterable[ast.AST]:
    """The nodes of a module outside its function bodies."""
    todo = [tree]
    while todo:
        node = todo.pop()
        yield node
        if not isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
            todo.extend(ast.iter_child_nodes(node))


def _imported_modules(path: Path, module: str | None, *, lazy: bool = True) -> set[str]:
    """The dotted names a Python file may import as modules: ``import a.b``, the module of
    ``from a import b`` and ``a.b`` itself (b may be a submodule), with relative imports
    resolved against ``module``, the file's own dotted name (None for a script) (#2602).
    Without ``lazy``, imports inside functions are left out."""
    is_package = path.name == "__init__.py"
    names: set[str] = set()
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree) if lazy else _import_time_nodes(tree):
        if isinstance(node, ast.Import):
            names.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                if module is None:
                    continue
                package = module if is_package else module.rpartition(".")[0]
                base = importlib.util.resolve_name("." * node.level + (node.module or ""), package)
            else:
                base = node.module or ""
            names.add(base)
            names.update(f"{base}.{alias.name}" for alias in node.names if alias.name != "*")
    return {name for name in names if name == "mtp" or name.startswith("mtp.")}


def _module_file(root: Path, module: str) -> str | None:
    """The file under src/ that defines ``module``, or None when it is not a module (an
    attribute imported with ``from``)."""
    stem = Path("src", *module.split("."))
    for rel in (stem.with_suffix(".py"), stem / "__init__.py"):
        if (root / rel).is_file():
            return rel.as_posix()
    return None


def plate_code_files(root: Path = REPO_ROOT) -> list[str]:
    """The files whose content draws the plates (#2595): PLATE_SCRIPT, the src/mtp modules
    it imports directly or through each other, in any import form, with the package
    __init__.py files that importing them runs (#2602), and PLATE_ENVIRONMENT (#2604)."""
    return sorted(
        {PLATE_SCRIPT, *PLATE_ENVIRONMENT}
        | _module_closure(root, _imported_modules(root / PLATE_SCRIPT, None))
    )


def _module_closure(root: Path, modules: Iterable[str], *, lazy: bool = True) -> set[str]:
    """The src/mtp files of ``modules`` and of everything they import."""
    files: set[str] = set()
    todo = sorted(modules)
    seen: set[str] = set()
    while todo:
        module = todo.pop()
        if module in seen:
            continue
        seen.add(module)
        rel = _module_file(root, module)
        if rel is None:
            continue
        files.add(rel)
        parents = [module.rsplit(".", depth)[0] for depth in range(1, module.count(".") + 1)]
        imported = _imported_modules(root / rel, module, lazy=lazy)
        todo.extend(sorted((imported | set(parents)) - seen))
    return files


def changed_code(tree: Mapping[str, str], files: Iterable[str], root: Path) -> list[str]:
    """The files that are not the same here as in a revision's listing."""
    return [
        rel
        for rel in files
        if tree.get(rel) != (git_blob_id(root / rel) if (root / rel).exists() else None)
    ]


def table1_code_problem(
    drawn: str | None,
    module: str,
    recipe: str,
    trees: Mapping[str, Mapping[str, str]],
    root: Path = REPO_ROOT,
) -> str | None:
    """Why Table 1 map outputs were not written by this checkout's code, or None when they
    were (#2619, #2637): the plates' rule, over ``module`` and what it imports on loading.
    The workflow modules table1_trait_maps imports inside main() only record a run."""
    if drawn is None:
        return f"drawn without a clean commit; run `{recipe}`"
    tree = trees.get(drawn)
    if tree is None:
        return f"no listing of {drawn[:12]}, the commit that drew it; run `{recipe}`"
    files = sorted({*PLATE_ENVIRONMENT, *_module_closure(root, [module], lazy=False)})
    changed = changed_code(tree, files, root)
    if changed:
        return (
            f"drawn at {drawn[:12]}, before the last change to {', '.join(changed)}; run `{recipe}`"
        )
    return None


def plate_code_problem(
    record: Mapping[str, Any], trees: Mapping[str, Mapping[str, str]], root: Path = REPO_ROOT
) -> str | None:
    """Why the plates were not drawn by this checkout's plate code, or None when they were
    (#2595).

    The plates record the commit that drew them. Each file plate_code_files names must be
    the same at that commit as here; one that differs means the plates predate a change to
    their code (or were drawn by code this checkout does not have). The blobs are compared,
    not the history, so plates drawn on a branch stay valid after it is squash-merged.
    """
    redraw = "run `just figure-review-plates`"
    drawn = str(record.get("code_commit") or "")
    if not re.fullmatch(r"[0-9a-f]{40}", drawn):
        recorded = drawn or "an unrecorded commit"
        return f"plates drawn by code at {recorded}, not a clean commit; {redraw}"
    tree = trees.get(drawn)
    if tree is None:
        return f"no listing of {drawn[:12]}, the commit that drew the plates; {redraw}"
    changed = changed_code(tree, plate_code_files(root), root)
    if changed:
        return (
            f"plates drawn at {drawn[:12]}, before the last change to {', '.join(changed)}; "
            f"{redraw}"
        )
    return None


def plate_problems(
    repo: Path,
    record: Mapping[str, Any],
    trees: Mapping[str, Mapping[str, str]],
    cellulose: str | None,
    plates_dir: Path = REPO_ROOT / PLATES_DIR,
    code_root: Path = REPO_ROOT,
) -> dict[str, list[str]]:
    """Why each plate does not show the rerun its slide stamps, by plate file (#637).

    A plate must be drawn for COMMIT, by this checkout's plate code (#2595), from inputs
    that have not changed since, and its committed inputs must be the files at COMMIT, or
    at the commit that drew the cellulose_decr figures for the cellulose_decr tables.
    """
    problems: dict[str, list[str]] = {}
    if record.get("rerun_commit") != COMMIT:
        reason: Any = (
            f"plates drawn for rerun {str(record.get('rerun_commit'))[:12]}, not {SHORT_COMMIT}"
        )
        return {plate: [reason] for plate in record.get("plates", [])}
    stale = plate_code_problem(record, trees, code_root)
    if stale:
        return {plate: [stale] for plate in record.get("plates", [])}
    outputs = record.get("outputs", {})
    for plate in record.get("plates", []):
        found = []
        inputs = record.get("inputs", {}).get(plate)
        if inputs is None:
            found.append("no inputs recorded")
        for rel, sha in (inputs or {}).items():
            path = figure_root(repo, rel) / rel
            ref = cellulose if rel.startswith(f"{CELLULOSE_DIR}/") else COMMIT
            if not path.exists():
                found.append(f"{rel}: missing")
            elif sha256_file(path) != sha:
                found.append(f"{rel}: changed since the plate was drawn")
            elif committed(rel, trees.get(ref or "")):
                reason = revision_problem(trees, ref, rel, path)
                if reason:
                    found.append(f"{rel}: {reason}")
        # The plate the deck places must be the one drawn, not a later overwrite.
        for drawn in (plate, str(Path(plate).with_suffix(".svg"))):
            path = plates_dir / drawn
            kind = Path(drawn).suffix.removeprefix(".").upper()
            if drawn not in outputs:
                found.append(f"{kind}: no hash recorded")
            elif not path.exists() or sha256_file(path) != outputs[drawn]:
                found.append(f"{kind}: not the plate that was drawn")
        if found:
            problems[plate] = found
    return problems


def cellulose_problems(
    record: Mapping[str, Any],
    figures: Sequence[str],
    trees: Mapping[str, Mapping[str, str]],
    revision: str | None,
    root: Path = REPO_ROOT,
) -> list[str]:
    """Why the cellulose_decr figures are not the committed tables drawn at ``revision``:
    a table changed since, differs from the revision, or a figure is not the one drawn
    (#637)."""
    found = []
    for name, sha in record.get("inputs", {}).items():
        rel = f"{CELLULOSE_DIR}/{name}"
        path = root / rel
        reason = (
            "changed since the figures were drawn"
            if sha256_file(path) != sha
            else revision_problem(trees, revision, rel, path)
        )
        if reason:
            found.append(f"{rel}: {reason}")
    outputs = record.get("outputs")
    if not isinstance(outputs, dict):
        return [*found, "the figures' provenance records no output hashes"]
    # The figures shown and the captions their slides print must be what the run wrote.
    for rel in [*figures, f"{CELLULOSE_DIR}/figures/figure_captions.json"]:
        name = rel.removeprefix(f"{CELLULOSE_DIR}/")
        path = root / rel
        if name not in outputs or not path.exists() or sha256_file(path) != outputs[name]:
            found.append(f"{rel}: not the file that was drawn")
    return found


def normalize_quoted_tables(value: Any, default: Sequence[str] = ()) -> list[str]:
    """Normalize an entry's ``quoted_tables`` value to a list of path strings (#2248)."""
    if value is None or (isinstance(value, str) and not value.strip()):
        return list(default)
    if isinstance(value, str):
        parsed = json.loads(value)
        if not isinstance(parsed, list):
            raise TypeError(
                f"quoted_tables JSON must decode to a list, got {type(parsed).__name__}"
            )
        return [str(item) for item in parsed]
    if isinstance(value, Sequence) and not isinstance(value, (bytes, bytearray)):
        return [str(item) for item in value]
    raise TypeError(
        f"quoted_tables must be a JSON string or sequence of strings, got {type(value).__name__}"
    )


def check_slides(
    repo: Path,
    entries: Sequence[dict[str, Any]],
    trees: Mapping[str, Mapping[str, str]],
    tables: Iterable[Path],
) -> tuple[dict[str, list[tuple[str, str]]], list[str]]:
    """Each slide's linked files that are not what the slide claims, by slide figure; and
    the quoted tables that differ from COMMIT (#637).

    The figure and evidence table a slide shows and quotes must be the committed files at
    its revision. Its code and methods documents are only linked, so they must exist there.
    A slide not rerun on main quotes its pull request's files, which this checkout holds
    only in main's version, so its evidence is only linked too (#614).
    """
    unverified: dict[str, list[tuple[str, str]]] = {}
    for entry in entries:
        fig_rel = entry["figure_file_path"]
        links = slide_links(entry, fig_rel)
        quoted_here = not entry.get("not_rerun")
        linked = (
            (fig_rel, links["figure_url"] != "NA", links["commit"], True),
            (
                entry.get("evidence_path", ""),
                links["evidence_url"] != "NA",
                links["commit"],
                quoted_here,
            ),
            (entry.get("code_path", ""), bool(links["code_url"]), links["code_commit"], False),
            (entry.get("methods_path", ""), bool(links["methods_url"]), links["commit"], False),
        )
        found: list[tuple[str, str]] = []
        for rel, is_linked, ref, shown in linked:
            if rel and is_linked and rel not in {seen for seen, _ in found}:
                reason = (
                    revision_problem(trees, ref or None, rel, figure_root(repo, rel) / rel)
                    if shown
                    else link_problem(trees, ref or None, rel)
                )
                if reason:
                    found.append((rel, reason))
        # A linked figure's slide shows the SVG beside it, which must be the committed
        # file too, as the PNG is (#661, #684)
        svg_rel = fig_rel.removesuffix(".png") + ".svg"
        svg = figure_root(repo, fig_rel) / svg_rel
        if links["figure_url"] != "NA" and svg_rel != fig_rel and svg.exists():
            reason = revision_problem(trees, links["commit"] or None, svg_rel, svg)
            if reason:
                found.append((svg_rel, reason))
        if found:
            unverified[fig_rel] = found
    quoted = []
    for path in sorted(tables):
        rel = path.relative_to(repo).as_posix() if path.is_relative_to(repo) else str(path)
        if committed(rel, trees.get(COMMIT)):
            reason = revision_problem(trees, COMMIT, rel, path)
            if reason:
                quoted.append(f"{rel}: {reason}")
                for entry in entries:
                    if rel in normalize_quoted_tables(entry.get("quoted_tables")):
                        found = unverified.setdefault(entry["figure_file_path"], [])
                        if (rel, reason) not in found:
                            found.append((rel, reason))
    return unverified, quoted


def refuse_or_review(problems: Sequence[str], allow_unverified: bool) -> list[str]:
    """Stop the build when files differ from the revisions their slides cite, unless a
    review build is allowed; then return the reason it is one (#637)."""
    if not problems:
        return []
    if not allow_unverified:
        shown = "\n  ".join(problems[:25])
        more = f"\n  ... and {len(problems) - 25} more" if len(problems) > 25 else ""
        raise SystemExit(
            f"{len(problems)} files differ from the revision their slides cite (#637):\n  "
            f"{shown}{more}\nCommit or restore them, redraw the plates and figures, or pass "
            "--allow-unverified for a review build."
        )
    return [f"{len(problems)} files differ from the revision their slides cite"]


def verified_links(
    links: Mapping[str, str], found: Sequence[tuple[str, str]], entry: Mapping[str, Any]
) -> dict[str, str]:
    """A slide's links without the files that differ from their revision (#637)."""
    failed = {rel for rel, _ in found}
    checked = dict(links)
    for key, rel, empty in (
        ("figure_url", entry["figure_file_path"], "NA"),
        ("evidence_url", entry.get("evidence_path", ""), "NA"),
        ("code_url", entry.get("code_path", ""), ""),
        ("methods_url", entry.get("methods_path", ""), ""),
    ):
        if rel in failed:
            checked[key] = empty
    return checked


def refuse_stale_provenance(doc: Mapping[str, Any], record: Path, repo: Path) -> None:
    """Stop the build when the figure provenance disagrees with the input root's tables:
    another commit, a date before it, a changed hash, row count, corpus count or statistic
    (#2594)."""
    problems = verify_provenance(doc, record, repo, COMMIT, commit_time(REPO_ROOT, COMMIT))
    if problems:
        raise SystemExit(
            f"{record.name} disagrees with the tables under the input root:\n  "
            + "\n  ".join(problems[:30])
            + (f"\n  ... and {len(problems) - 30} more" if len(problems) > 30 else "")
            + "\nWrite it again with `just figure-provenance <input root>` (#2594)."
        )


def generated_provenance(source: Path, repo: Path) -> dict[str, Any]:
    """The figure provenance `just figure-provenance` wrote from the input root's tables.

    The 17 October file this replaced was carried over and edited in place, so its commit,
    corpus counts, hashes and statistics described an earlier run (#2594); a file that
    disagrees with the tables now stops the build. The figure records and pipeline steps
    are the deck's, so an earlier build's are dropped, with the results' figure links.
    """
    if not source.exists():
        raise FileNotFoundError(
            f"missing figure provenance {source}; write it with `just figure-provenance` (#2594)"
        )
    doc = yaml.safe_load(source.read_text(encoding="utf-8"))
    if not isinstance(doc, dict):
        raise SystemExit(f"{source} is not a YAML mapping")
    refuse_stale_provenance(doc, source, repo)
    for section in DECK_SECTIONS:
        doc.pop(section, None)
    for result in doc.get("statistical_results", []):
        result[FIGURE_LINKS] = []
    return doc


def link_figures(prov_doc: dict[str, Any]) -> None:
    """Link each statistical result to the figures that read its source table, whichever of
    the table's rows they show (#2620), and give a figure drawn from one arm's tables that
    arm (#2594)."""
    figures = prov_doc.get("figures", [])
    results = prov_doc.get("statistical_results", [])
    arms = {
        artifact["file_path"]: artifact["analytical_arm"]
        for artifact in prov_doc.get("data_artifacts", [])
    }
    for result in results:
        result[FIGURE_LINKS] = [
            figure["figure_id"]
            for figure in figures
            if result["source_data_file"] in figure.get("input_data_files", [])
        ]
    for figure in figures:
        figure[RESULT_LINKS] = [
            result["result_id"] for result in results if figure["figure_id"] in result[FIGURE_LINKS]
        ]
        drawn_from = {arms[rel] for rel in figure.get("input_data_files", []) if rel in arms}
        if figure["analytical_arm"] == "cross_arm_synthesis" and len(drawn_from) == 1:
            figure["analytical_arm"] = drawn_from.pop()


def write_figure_provenance(prov_doc: dict[str, Any], path: Path, repo: Path) -> None:
    """Write the deck's figure provenance, its paths rooted at the input root, after
    checking it against the input root's tables again (#2594)."""
    prov_doc["path_basis"] = PortablePaths.create(path, [], root=repo).declaration
    refuse_stale_provenance(prov_doc, path, repo)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(dump(prov_doc), encoding="utf-8")


def refreshed_hashes(
    repo: Path, files: Sequence[str], recorded: Sequence[str]
) -> tuple[list[str], list[str]]:
    """Each input file's current SHA-256, and the files whose recorded hash differs (#637).

    Carried-over records hold "path:sha256" entries or bare hashes in the order of their
    files; both are replaced by bare hashes. A missing file keeps its recorded hash.
    """
    old: dict[str, str] = {}
    path: str | Path
    for index, value in enumerate(recorded):
        path, sep, sha = value.rpartition(":")
        if sep and re.fullmatch(r"[0-9a-f]{64}", sha):
            old[path] = sha
        elif index < len(files):
            old[files[index]] = value
    current, changed = [], []
    for rel in files:
        path = figure_root(repo, rel) / rel
        sha = sha256_file(path) if path.exists() else old.get(rel, "")
        current.append(sha)
        if (rel in old and old[rel] != sha) or not path.exists():
            changed.append(rel)
    return current, changed


def slide_links(entry: dict[str, Any], fig_rel: str) -> dict[str, str]:
    """A slide's commit and its figure, code, methods and evidence links (#593, #613).

    ``link_ref`` is the revision of the slide's figure and tables: the rerun's, or the commit
    that drew a cellulose_decr figure. ``code_ref``, where set, is its code's. A ref of None
    links nothing.
    """
    ref = entry.get("link_ref", COMMIT)
    code_ref = entry.get("code_ref", ref)
    blob = f"{REPO_URL}/blob/{ref}" if ref else ""
    code_blob = f"{REPO_URL}/blob/{code_ref}" if code_ref else ""
    code_rel = entry.get("code_path", "")
    methods_rel = entry.get("methods_path", "")
    evidence_rel = entry.get("evidence_path", "")
    linked_figure = blob and not fig_rel.startswith(UNLINKED_FIGURES)
    linked_evidence = blob and evidence_rel and not evidence_rel.startswith("data/derived/")
    return {
        "commit": ref or "",
        "code_commit": code_ref or "",
        "figure_url": f"{blob}/{fig_rel}" if linked_figure else "NA",
        "code_url": f"{code_blob}/{code_rel}" if code_blob and code_rel else "",
        "methods_url": f"{blob}/{methods_rel}" if blob and methods_rel else "",
        "evidence_url": f"{blob}/{evidence_rel}" if linked_evidence else "NA",
    }


def copy_asset(png: Path, slides_dir: Path, slide: int) -> str:
    """Copy a slide's figure into the deck and return the asset the slide shows: the SVG its
    generator drew beside the PNG, or else the PNG. The September decks' svg_sources/ copies
    are never redrawn, so a slide showing one would show an older image than the figure it
    records (#661)."""
    asset = f"assets/v6_slide_{slide:03d}_{png.name}"
    shutil.copy2(png, slides_dir / asset)
    svg = png.with_suffix(".svg")
    if svg.exists():
        asset = f"assets_svg/v6_slide_{slide:03d}_{png.stem}.svg"
        shutil.copy2(svg, slides_dir / asset)
    return asset


def mark_unmerged(entry: dict[str, Any]) -> None:
    """A slide whose code was never merged links it at its pull request's head commit and
    says it is not rerun on main (#614)."""
    figure = entry.get("figure_file_path", "")
    unmerged = unmerged_source(entry.get("code_path", ""))
    if unmerged:
        name, ref = unmerged
        entry["code_ref"] = ref
        entry["not_rerun"] = f"{name} at {ref[:12]}"
        if not figure.startswith(UNLINKED_FIGURES):
            entry["link_ref"] = ref


def revision_stamp(row: dict[str, str]) -> str:
    """A slide's revision: the rerun's, plus the plates' drawing commit, or the commit that
    drew a cellulose_decr figure (#623). A slide whose files differ from it says so (#637)."""
    stamp = base_revision_stamp(row)
    return f"{stamp} · NOT VERIFIED" if row.get("unverified") else stamp


def base_revision_stamp(row: dict[str, str]) -> str:
    if row["figure_file_path"].startswith(PLATES_DIR):
        drawn = row.get("code_commit", "")
        plates = f"plates drawn at {drawn[:12]}" if drawn else "plates drawn without a clean commit"
        return f"Rerun revision {row['commit'][:12]} · {plates}"
    if row.get("not_rerun"):
        return f"Not rerun on main · code in {row['not_rerun']}"
    if row["figure_file_path"].startswith(
        (GUILD_SANKEYS_DIR, SIX_SANKEYS_DIR, ORA_SUMMARY_DIR, TABLE1_MAP_SLIDES)
    ):
        drawn = row.get("code_commit", "")
        sankeys = f"drawn at {drawn[:12]}" if drawn else "drawn without a clean commit"
        return f"Rerun revision {row['commit'][:12]} · {sankeys}"
    if not row["figure_file_path"].startswith(CELLULOSE_FIGURES):
        return f"Rerun revision {row['commit'][:12]}"
    if row["commit"]:
        return f"Figures drawn at {row['commit'][:12]}"
    return "Figures drawn without a clean commit"


def cellulose_decr_slides(
    captions: dict[str, dict[str, Any]],
    folder: str,
    section: str,
    owner: str,
    revision: str | None,
) -> list[dict[str, Any]]:
    """One slide per cellulose_decr figure in ``folder``, in the order the figures are drawn.

    The presentation figures (figures_graphical/) replace the v5 Tufte plates, which had no
    generator and quoted superseded numbers; the statistical reference figures (figures/) go
    to the Appendix (#556, #570).
    """
    kind = "Figure" if section == "Main" else "Reference figure"
    slides = []
    for figure, caption in captions["figures"].items():
        if not figure.startswith(f"{folder}/"):
            continue
        stem = Path(figure).stem
        number = stem.split("_", 1)[0].removeprefix("fig")
        slides.append(
            {
                "owner": owner,
                "title": caption["title"],
                "tag": f"Cellulose deep-dive · {kind} {number}",
                "figure_file_path": f"{CELLULOSE_DIR}/{figure}",
                "code_path": "src/mtp/cellulose_decr/figures.py",
                "takeaway": caption["takeaway"],
                "caveat": caption["caveat"],
                "methods_path": "methods/cellulose_decr.md",
                "evidence_path": f"{CELLULOSE_DIR}/{caption['evidence']}",
                "deck_section": section,
                "analysis": stem,
                "selection_reason": "cellulose_decr figure drawn by `just "
                "cellulose-decr-figures` from the committed tables (#556).",
                # None when the figures were drawn from modified files: nothing to link.
                "link_ref": revision,
                "source_note": (
                    f"Drawn by `just cellulose-decr-figures` at {revision[:12]} from the "
                    "committed data/analysis/cellulose_decr tables."
                    if revision
                    else "Drawn without a clean recorded commit (modified code or tables, or "
                    "no commit recorded), so no revision is linked."
                ),
            }
        )
    if not slides:
        raise ValueError(f"figure_captions.json lists no figures under {folder}/")
    return slides


def placed_slides(
    items: Sequence[dict[str, Any]], root: Path, included: set[str], what: str
) -> list[dict[str, Any]]:
    """Curated slides in order. A missing figure stops the build, rather than dropping its
    slide and re-attaching its statistical results to another figure (#638)."""
    placed = []
    for item in items:
        fp = item["figure_file_path"]
        source = figure_root(root, fp) / fp
        if not source.exists():
            raise FileNotFoundError(f"missing {what}: {source} (#638)")
        if fp not in included:
            item["v1_slide"] = "NA"
            item["v2_slide"] = "NA"
            item["prior_result_url"] = ""
            placed.append(item)
            included.add(fp)
    return placed


# These 23 exact, case-sensitive relative names define the historical outputs (#1572).
# The inherited-manifest filter resolves them under the input and checkout roots.
# Current CELLULOSE figures and data/derived/tufte_plates/ remain eligible.
RETIRED_CELLULOSE_OUTPUTS = frozenset(
    f"{CELLULOSE_DIR}/figures_tufte/{stem}.{extension}"
    for stem in (
        "fig1_tufte_convergence_slope_and_overlap",
        "fig2_tufte_core_guild_dot_table",
        "fig3_tufte_why_only_stool",
        "fig4_tufte_trait_landscape_and_four_pairs",
        "fig5_tufte_three_statistical_arms",
        "fig6_tufte_combining_results_integrated_evidence",
    )
    for extension in ("svg", "png", "pdf")
) | frozenset(
    (
        f"{CELLULOSE_DIR}/figures_tufte/fig7_tufte_convergence_network_and_venn.svg",
        f"{CELLULOSE_DIR}/figures_tufte/fig8_literature_support_four_pairs.svg",
        f"{CELLULOSE_DIR}/figures_tufte/fig9_set_theory_17_core_vs_pairwise.svg",
        f"{CELLULOSE_DIR}/figures_tufte/cellulose_decr_tufte_figures.pdf",
        f"{CELLULOSE_DIR}/cellulose_decr_slide_deck.html",
    )
)


def build_deck(
    repo: Path,
    slides_dir: Path,
    provenance_dir: Path,
    trees: Mapping[str, Mapping[str, str]] | None = None,
    allow_unverified: bool = False,
    review: Sequence[str] = (),
) -> None:
    """Build the deck from ``repo``, checking its committed files against ``trees`` (#637).

    ``trees`` holds the blob ids of the revisions the slides cite. A file that differs from
    its revision stops the build unless ``allow_unverified``; the deck is then a review
    build, like one with a ``review`` reason, and the files that differ are not linked.

    Inherited v1/v2 Main and Appendix entries are excluded when their resolved paths
    match one of the 23 exact, case-sensitive historical names under the input root
    ``repo`` or the checkout root ``REPO_ROOT``. This includes symlink aliases.
    """
    if trees is None and not allow_unverified:
        raise SystemExit("no git listings to check the slides against; pass --allow-unverified")
    TABLES_READ.clear()
    metrics = load_rerun_metrics(repo)
    cellulose = load_cellulose_captions(REPO_ROOT)
    metrics["cellulose_statements"] = cellulose["statements"]
    revision = cellulose_revision(REPO_ROOT)
    plate_record = json.loads(
        (REPO_ROOT / PLATES_DIR / "plates_provenance.json").read_text(encoding="utf-8")
    )
    cellulose_record = json.loads(
        (REPO_ROOT / CELLULOSE_DIR / "figures" / "figures_provenance.json").read_text(
            encoding="utf-8"
        )
    )
    # Counts Methods Plate II draws, which its slide quotes (#640)
    metrics["plate_counts"] = plate_record.get("counts", {})
    # What the oxygen-group Sankey slide quotes and where its code is linked (#2464)
    metrics["guild_sankey_record"] = (
        guild_sankey_record() if (REPO_ROOT / GUILD_SANKEYS_PROVENANCE).exists() else None
    )
    # What the six-trait Sankey slides quote and where their code is linked (#2471)
    # The co-enrichment test slide 44's caveat quotes (#2542)
    metrics["coenrichment_record"] = (
        coenrichment_record() if (REPO_ROOT / COENRICHMENT_PROVENANCE).exists() else None
    )
    metrics["six_sankey_record"] = (
        six_sankey_record() if (REPO_ROOT / SIX_SANKEYS_PROVENANCE).exists() else None
    )
    # What the ORA summary slides quote, from the input root, which their recipe draws into;
    # the infographic's slide stops the build without it (#2599)
    ORA_SUMMARY_LOADED.clear()
    metrics["ora_summary_record"] = (
        ora_summary_record(repo) if (repo / ORA_SUMMARY_PROVENANCE).exists() else None
    )
    # What the Table 1 map slides quote, from the input root, which their recipe draws into (#2637)
    metrics["table1_map_record"] = (
        table1_map_record(repo) if (repo / TABLE1_MAP_PROVENANCE).exists() else None
    )
    cellulose_classifier = json.loads(
        (REPO_ROOT / CELLULOSE_DIR / "cellulose_decr_provenance.json").read_text(encoding="utf-8")
    ).get("contrast_classifier_version")
    gates = record_problems(
        metrics["plate_counts"],
        cellulose_classifier,
        metrics["contrast_classifier"],
        matrix_taxa=metrics["matrix_taxa"],
        trait_count=metrics["trait_count"],
        study_bh_traits=pooled_study_bh_count(metrics),
        plate_files=plate_record.get("plates", []),
    )
    if gates and not allow_unverified:
        raise SystemExit(
            "the deck would quote inconsistent records:\n  "
            + "\n  ".join(gates)
            + "\nRedraw the plates (just figure-review-plates), rerun just contrast-orientation or "
            "re-pin cellulose_decr (just cellulose-decr), or pass --allow-unverified for a review "
            "build."
        )
    # The September decks' manifests are inputs; slide_manifest.tsv itself is now this
    # script's output, so it must not stand in for a missing v1 manifest.
    previous = repo / DECK_DIR / "slides"
    v1_manifest_path = previous / "slide_manifest_v1.tsv"
    v2_manifest_path = previous / "slide_manifest_v2.tsv"
    for manifest_path in (v1_manifest_path, v2_manifest_path):
        if not manifest_path.exists():
            raise FileNotFoundError(f"missing earlier deck manifest {manifest_path}")
    # Compare resolved paths for the 23 exact, case-sensitive names under the input and
    # checkout roots, including absolute paths, dot segments and symlink aliases.
    # Filter both inputs before either Main or Appendix can inherit an old entry.
    retired_paths = {
        (root / relative).resolve()
        for root in (repo, REPO_ROOT)
        for relative in RETIRED_CELLULOSE_OUTPUTS
    }
    v1_rows = [
        row
        for row in read_tsv(v1_manifest_path)
        if (figure_root(repo, row["figure_file_path"]) / row["figure_file_path"]).resolve()
        not in retired_paths
    ]
    v2_rows = [
        row
        for row in read_tsv(v2_manifest_path)
        if (figure_root(repo, row["figure_file_path"]) / row["figure_file_path"]).resolve()
        not in retired_paths
    ]

    v1_by_fig = {r["figure_file_path"]: r for r in v1_rows}
    v2_by_fig = {r["figure_file_path"]: r for r in v2_rows}

    pruned_prev_main = {
        "data/derived/Sankey_Diagrams/facultative-aerobe_sankey_inc.png",
        "data/derived/Sankey_Diagrams/anaerobe_sankey_dec.png",
        "methods/figures/table1_traits_condition_heatmap.png",
        "methods/figures/table1_traits_focus_top_conditions.png",
        "methods/figures/table1_traits_body_site_facets.png",
        "trait-visualization/trait-profile-investigation/six-shared-traits/"
        "individual_conditions_x_body_sites_positive_z_direction_contrasts_page_04.png",
    }
    demoted_to_appendix_prev_main = {
        "trait-visualization/trait-profile-investigation/parkinsons-disease/"
        "pd_contributor_taxa_fecal.png",
        "trait-visualization/trait-profile-investigation/parkinsons-disease/"
        "pd_leave_one_taxon_out_fecal.png",
        "trait-visualization/trait-profile-investigation/PD-cellulose/"
        "pd_trait_contributors_species_family_heatmap.png",
        "trait-visualization/trait-profile-investigation/PD-cellulose/"
        "pd_trait_contributors_trait_cocarriage.png",
    }

    prev_main_figs: list[str] = []
    demoted_main_figs: list[str] = []
    for r in v2_rows:
        fp = r["figure_file_path"]
        if r.get("deck_section") == "Main":
            if fp in pruned_prev_main or fp in UNCITED_FIGURES:
                continue
            elif fp in demoted_to_appendix_prev_main:
                demoted_main_figs.append(fp)
            else:
                prev_main_figs.append(fp)
    for r in v1_rows:
        fp = r["figure_file_path"]
        if (
            r.get("deck_section") == "Main"
            and fp not in prev_main_figs
            and fp not in demoted_main_figs
        ):
            if fp in pruned_prev_main or fp in UNCITED_FIGURES:
                continue
            elif fp in demoted_to_appendix_prev_main:
                demoted_main_figs.append(fp)
            else:
                prev_main_figs.append(fp)

    prev_appendix_figs: list[str] = []
    for r in v2_rows:
        if r.get("deck_section") == "Appendix" and r["figure_file_path"] not in UNCITED_FIGURES:
            prev_appendix_figs.append(r["figure_file_path"])
    for r in v1_rows:
        if (
            r.get("deck_section") == "Appendix"
            and r["figure_file_path"] not in prev_appendix_figs
            and r["figure_file_path"] not in UNCITED_FIGURES
        ):
            prev_appendix_figs.append(r["figure_file_path"])

    def make_prev_entry(fig_path: str, section_override: str) -> dict[str, str]:
        base = dict(v2_by_fig.get(fig_path) or v1_by_fig[fig_path])
        v1_num = v1_by_fig[fig_path]["slide"] if fig_path in v1_by_fig else "NA"
        v2_num = v2_by_fig[fig_path]["slide"] if fig_path in v2_by_fig else "NA"
        if fig_path in MOVED_FIGURES:
            moved_figure(base)
        base["code_path"] = SHIM_CODE.get(base["code_path"], base["code_path"])
        title, takeaway, caveat = update_previous_slide_text(base, metrics)
        redirect_figure(base, fig_path, repo)
        # The earlier manifests' tags name METPO:1000608 the old way (#2530)
        base["tag"] = merged_facultative_text(base.get("tag", ""), metrics)
        base["title"] = title
        base["takeaway"] = takeaway
        base["caveat"] = caveat
        base["deck_section"] = section_override
        base["v1_slide"] = v1_num
        base["v2_slide"] = v2_num
        # A slide whose code was never merged keeps its September figure (#614, #682)
        updated = (
            "not rerun on main"
            if unmerged_source(base["code_path"])
            else "updated with fresh rerun data"
        )
        if v1_num != "NA" and v2_num != "NA":
            base["selection_reason"] = (
                f"Retained from v1 (slide {v1_num}) and v2 (slide {v2_num}); {updated}."
            )
        elif v1_num != "NA":
            base["selection_reason"] = (
                f"Restored from v1 (slide {v1_num}, omitted in v2); {updated}."
            )
        else:
            base["selection_reason"] = f"Retained from v2 (slide {v2_num}); {updated}."
        return base

    ordered_entries: list[dict[str, str]] = []
    already_included: set[str] = set()

    new_slides_all = get_new_slides_metadata(metrics)
    tufte_and_methods_slides = [
        item
        for item in new_slides_all
        if item["figure_file_path"].startswith("data/derived/tufte_plates/")
    ]
    other_new_main_slides = [
        item
        for item in new_slides_all
        if not item["figure_file_path"].startswith("data/derived/tufte_plates/")
    ]

    # 1. Opening Methods & Tufte Synthesis Plates (9 slides: 2 Methods + 7 Tufte plates)
    plates_commit = plate_revision(REPO_ROOT)
    for item in tufte_and_methods_slides:
        item["code_ref"] = plates_commit
    ordered_entries += placed_slides(
        tufte_and_methods_slides,
        REPO_ROOT,
        already_included,
        "plate (run `just figure-review-plates`)",
    )

    # 1b. Cellulose deep-dive presentation figures (4 slides from `just cellulose-decr-figures`;
    # a missing figure stops the build below rather than dropping the slide)
    cellulose_main = cellulose_decr_slides(
        cellulose, "figures_graphical", "Main", "Marcin / Noel / Ilyas / Jed", revision
    )
    for item in cellulose_main:
        item["v1_slide"] = "NA"
        item["v2_slide"] = "NA"
        item["prior_result_url"] = ""
        ordered_entries.append(item)
        already_included.add(item["figure_file_path"])

    # 2. Deduplicated Previous Main slides from v1/v2
    for fp in prev_main_figs:
        entry = make_prev_entry(fp, "Main")
        ordered_entries.append(entry)
        # A redirected slide marks both figures as shown, so the September figure leaves the
        # deck: the oral-contrast slide's heatmap page 4, which does not draw its cell, is in
        # no appendix either (#2544, #2573)
        already_included.update({fp, entry["figure_file_path"]})

    # 3. Remaining Curated New Main slides (Publication Deck, Noel, Ilyas, Jed)
    ordered_entries += placed_slides(
        other_new_main_slides, repo, already_included, "curated Main figure"
    )

    # 4. Previous Appendix Sankey slides (18 slides) + 4 exploratory single-metric PD variants moved
    # to Appendix
    for fp in prev_appendix_figs + demoted_main_figs:
        entry = make_prev_entry(fp, "Appendix")
        ordered_entries.append(entry)
        already_included.update({fp, entry["figure_file_path"]})

    # 5. All remaining distinct non-redundant figures across the rerun (Appendix)
    for item in get_remaining_appendix_slides(already_included, repo, metrics):
        fp = item["figure_file_path"]
        if fp not in already_included and (repo / fp).exists():
            item["v1_slide"] = "NA"
            item["v2_slide"] = "NA"
            item["prior_result_url"] = ""
            ordered_entries.append(item)
            already_included.add(fp)

    # 6. Cellulose deep-dive statistical reference figures (3 slides)
    for item in cellulose_decr_slides(cellulose, "figures", "Appendix", "Marcin", revision):
        item["v1_slide"] = "NA"
        item["v2_slide"] = "NA"
        item["prior_result_url"] = ""
        ordered_entries.append(item)
        already_included.add(item["figure_file_path"])

    for entry in ordered_entries:
        mark_unmerged(entry)
        if "/".join(Path(entry["figure_file_path"]).parts[-2:]) in HIV_FIGURES:
            entry["caveat"] = f"{entry['caveat']} {HIV_SHORT_NOTE}".strip()
        if entry["figure_file_path"] in TABLE1_MAP_FIGURES:
            entry["code_ref"] = table1_map_revision(repo) or ""

    check_coverage_table_sync(metrics, ordered_entries, require_enrichment_infographic=True)

    # Check every committed file the slides link or quote against the revision it cites,
    # before anything is written (#637).
    # Every statistical result must stay with the figure it describes (#638).
    prov_source = repo / DECK_DIR / "provenance" / PROVENANCE_NAME
    prov_doc = generated_provenance(prov_source, repo)

    checks = trees or {}
    # Shared metrics feed slide text through several formatters. Unless a slide
    # declares a narrower dependency list, conservatively record the entire shared
    # input set: a stale table must never leave a potentially affected slide verified.
    # This is an upper bound on dependencies, not a claim that every value is quoted.
    shared_tables = sorted(
        path.relative_to(repo).as_posix() for path in TABLES_READ if path.is_relative_to(repo)
    )
    for entry in ordered_entries:
        entry["quoted_tables"] = json.dumps(
            normalize_quoted_tables(entry.get("quoted_tables"), shared_tables)
        )
    unverified, quoted = check_slides(repo, ordered_entries, checks, TABLES_READ)
    found: list[str] | list[tuple[str, str]]
    for plate, found in plate_problems(repo, plate_record, checks, revision).items():
        unverified.setdefault(f"{PLATES_DIR}{plate}", []).extend(
            (f"{PLATES_DIR}{plate}", reason) for reason in found
        )
    cellulose_figures_shown = [
        entry["figure_file_path"]
        for entry in ordered_entries
        if entry["figure_file_path"].startswith(CELLULOSE_FIGURES)
    ]
    for reason in cellulose_problems(cellulose_record, cellulose_figures_shown, checks, revision):
        for figure in cellulose_figures_shown:
            unverified.setdefault(figure, []).append(("cellulose_decr figures", reason))
    guild_sankeys_shown = [
        entry["figure_file_path"]
        for entry in ordered_entries
        if entry["figure_file_path"].startswith(GUILD_SANKEYS_DIR)
    ]
    if guild_sankeys_shown:
        for reason in guild_sankey_problems(repo, guild_sankey_record(), guild_sankeys_shown):
            for figure in guild_sankeys_shown:
                unverified.setdefault(figure, []).append(("oxygen-group Sankeys", reason))
        # Slide 44's caveat quotes the #2506 test, run on the same ORA table (#2542)
        if not (REPO_ROOT / COENRICHMENT_PROVENANCE).exists():
            coenrichment_found = [
                f"{COENRICHMENT_PROVENANCE}: missing; run `just oxygen-coenrichment <ORA table>`"
            ]
        else:
            coenrichment_found = coenrichment_problems(
                REPO_ROOT, coenrichment_record(), guild_sankey_record()
            )
        for reason in coenrichment_found:
            for figure in guild_sankeys_shown:
                unverified.setdefault(figure, []).append(("oxygen co-enrichment test", reason))
    six_shown = [
        entry["figure_file_path"]
        for entry in ordered_entries
        if entry["figure_file_path"].startswith(SIX_SANKEYS_DIR)
    ]
    if six_shown:
        for reason in guild_sankey_problems(repo, six_sankey_record(), six_shown, SIX_SANKEYS_DIR):
            for figure in six_shown:
                unverified.setdefault(figure, []).append(("six-trait Sankeys", reason))
    ora_shown = [
        entry["figure_file_path"]
        for entry in ordered_entries
        if entry["figure_file_path"].startswith(ORA_SUMMARY_DIR)
    ]
    if ora_shown:
        for reason in ora_summary_problems(repo, ora_summary_record(repo), ora_shown, metrics):
            for figure in ora_shown:
                unverified.setdefault(figure, []).append(("ORA summary figures", reason))
    for figure, reasons in table1_map_unverified(repo, ordered_entries, checks).items():
        unverified.setdefault(figure, []).extend(reasons)
    cover_found = [
        (rel, reason)
        for rel, reason in (
            (COVER_FIGURE, revision_problem(checks, COMMIT, COVER_FIGURE, repo / COVER_FIGURE)),
            (COVER_CODE, link_problem(checks, COMMIT, COVER_CODE)),
        )
        if reason
    ]
    problems = [
        f"{rel}: {reason}" + ("" if rel == fig else f" (slide of {fig})")
        for fig, found in unverified.items()
        for rel, reason in found
    ]
    problems += [f"cover link {rel}: {reason}" for rel, reason in cover_found]
    problems += [f"quoted table {item}" for item in quoted]
    review = [*gates, *review]
    if trees is None:
        review.append("nothing was checked against its revision")
    review += refuse_or_review(problems, allow_unverified)

    # Finalize manifest rows, copy fresh PNGs to assets/ and vector SVGs to assets_svg/, and compute
    # SHA-256
    (slides_dir / "assets").mkdir(parents=True, exist_ok=True)
    (slides_dir / "assets_svg").mkdir(parents=True, exist_ok=True)
    manifest_rows: list[dict[str, str]] = []
    used_asset_names: set[str] = set()
    figure_states: list[str] = []

    for idx, entry in enumerate(ordered_entries, start=2):
        fig_rel = entry["figure_file_path"]
        src_png = figure_root(repo, fig_rel) / fig_rel
        if not src_png.exists():
            raise FileNotFoundError(f"Missing rerun figure on disk: {src_png}")

        asset_rel = copy_asset(src_png, slides_dir, idx)
        used_asset_names.add(asset_rel)

        src_sha = sha256_file(src_png)

        code_rel = entry.get("code_path", "")
        methods_rel = entry.get("methods_path", "")
        evidence_rel = entry.get("evidence_path", "")

        links = slide_links(entry, fig_rel)
        ref = links["commit"]
        fig_url = links["figure_url"]
        code_url = links["code_url"]
        methods_url = links["methods_url"]
        evidence_url = links["evidence_url"]
        found = unverified.get(fig_rel, [])
        checked = verified_links(links, found, entry)
        fig_url = checked["figure_url"]
        evidence_url = checked["evidence_url"]
        code_url = checked["code_url"]
        methods_url = checked["methods_url"]
        figure_state = (
            "verified"
            if fig_url != "NA"
            else "differs"
            if any(rel == fig_rel for rel, _ in found)
            else "untracked"
        )
        figure_states.append(figure_state)
        # The cellulose slides' own note says how they were drawn; the September
        # manifests' notes are kept only as history (#637).
        legacy = entry.get("source_note", "")
        if found:
            listed = "; ".join(f"{rel}: {reason}" for rel, reason in found)
            source_note = (
                f"Not verified against {ref[:12] if ref else 'a revision'}: {listed}. Files "
                "that differ are not linked (review build)."
            )
        elif fig_rel.startswith(CELLULOSE_FIGURES):
            source_note = legacy
        elif fig_rel.startswith(GUILD_SANKEYS_DIR):
            source_note = guild_sankey_source_note(entry.get("code_ref") or "")
        elif fig_rel.startswith(SIX_SANKEYS_DIR):
            source_note = drawn_source_note(
                entry.get("code_ref") or "",
                "just six-trait-sankeys",
                SIX_SANKEYS_PROVENANCE,
                "#2471",
            )
        elif fig_rel.startswith(ORA_SUMMARY_DIR):
            source_note = drawn_source_note(
                entry.get("code_ref") or "",
                "just ora-summary-figures",
                ORA_SUMMARY_PROVENANCE,
                "#2599",
            )
        elif fig_rel in TABLE1_MAP_FIGURES:
            vintage = metrics["table1_map_record"].get("bugsigdb_vintage")
            source_note = (
                f"Drawn at {links['code_commit'][:12]} by `just table1-map-slides` from the tables "
                f"`just table1-trait-maps` wrote (BugSigDB {vintage}); the image, its inputs and "
                f"its code match {TABLE1_MAP_PROVENANCE}, which holds the publication map's "
                "statements (#2637)."
            )
        elif entry.get("not_rerun"):
            pull = entry["not_rerun"].split(" at ")[0]
            # Main may hold different code at the same path
            what = f"{pull}'s {code_rel}" if (REPO_ROOT / code_rel).exists() else code_rel
            shown = (
                "the figure committed there"
                if entry.get("link_ref") == entry["code_ref"]
                else "the September figure, identified by its SHA-256 in the provenance"
            )
            source_note = (
                f"Not rerun on main: {what} was never merged, so the slide links it in "
                f"{entry['not_rerun']} and shows {shown} (#614)."
            )
        elif figure_state == "verified":
            source_note = f"The figure matches the committed file at {ref[:12]}." + (
                f" Earlier note: {legacy}" if legacy else ""
            )
        else:
            source_note = (
                f"From the rerun at {SHORT_COMMIT}; a gitignored output, so it cannot be "
                "checked against that revision. Its SHA-256 is recorded in the provenance."
                + (f" Earlier note: {legacy}" if legacy else "")
            )

        source_note = credited_note(entry, source_note)
        manifest_rows.append(
            {
                "slide": str(idx),
                "owner": entry["owner"],
                "title": entry["title"],
                "tag": entry["tag"],
                "figure_file_path": fig_rel,
                "code_path": code_rel,
                "commit": ref,
                "code_commit": links["code_commit"],
                "branch": BRANCH,
                "figure_url": fig_url,
                "code_url": code_url,
                "asset": asset_rel,
                "takeaway": entry["takeaway"],
                "caveat": entry["caveat"],
                "methods_path": methods_rel,
                "methods_url": methods_url,
                "source_note": source_note,
                "unverified": "; ".join(f"{rel}: {reason}" for rel, reason in found),
                "quoted_tables": entry["quoted_tables"],
                "not_rerun": entry.get("not_rerun", ""),
                "figure_sha256": src_sha,
                # What the slide shows, which is the SVG when there is one (#684)
                "asset_sha256": sha256_file(slides_dir / asset_rel),
                "deck_section": entry.get("deck_section", "Main"),
                "analysis": entry.get("analysis", ""),
                "evidence_path": evidence_rel,
                "evidence_url": evidence_url,
                "v1_slide": entry.get("v1_slide", "NA"),
                "v2_slide": entry.get("v2_slide", "NA"),
                "prior_result_url": entry.get("prior_result_url", ""),
                "selection_reason": entry.get("selection_reason", ""),
            }
        )

    # Write slide_manifest_v3.tsv and update slide_manifest.tsv
    fieldnames = [
        "slide",
        "owner",
        "title",
        "tag",
        "figure_file_path",
        "code_path",
        "commit",
        "code_commit",
        "branch",
        "figure_url",
        "code_url",
        "asset",
        "takeaway",
        "caveat",
        "methods_path",
        "methods_url",
        "source_note",
        "unverified",
        "quoted_tables",
        "not_rerun",
        "figure_sha256",
        "asset_sha256",
        "deck_section",
        "analysis",
        "evidence_path",
        "evidence_url",
        "v1_slide",
        "v2_slide",
        "prior_result_url",
        "selection_reason",
    ]
    for manifest_name in ("slide_manifest_v6.tsv", "slide_manifest.tsv"):
        out_tsv = slides_dir / manifest_name
        with out_tsv.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(manifest_rows)

    # Build HTML (selected_figures_v6.html and selected_figures.html)
    total_slides = len(manifest_rows) + 1
    n_prev = sum(1 for r in manifest_rows if r["v1_slide"] != "NA" or r["v2_slide"] != "NA")
    n_methods = sum(1 for r in manifest_rows if r["analysis"].startswith("methods_plate"))
    n_tufte = sum(1 for r in manifest_rows if r["analysis"].startswith("tufte_plate"))
    n_new = len(manifest_rows) - n_prev
    n_cellulose = sum(
        1 for r in manifest_rows if r["figure_file_path"].startswith(CELLULOSE_FIGURES)
    )
    n_reference = n_cellulose - len(cellulose_main)
    n_checked = figure_states.count("verified")
    n_differs = figure_states.count("differs")
    n_untracked = figure_states.count("untracked")
    n_not_rerun = sum(bool(r["not_rerun"]) for r in manifest_rows)
    # One line, so the cover header keeps its height; deck_validation_v6.json lists them all.
    review_html = (
        '<div class="tag" style="color:#b8332a;max-width:1520px;white-space:nowrap;'
        'overflow:hidden;text-overflow:ellipsis">Review build, not for distribution: '
        f"{html.escape('; '.join(review))}</div>"
        if review
        else ""
    )
    failed_cover = {rel for rel, _ in cover_found}
    cover_href = "#" if COVER_FIGURE in failed_cover else f"{GITHUB_BLOB}/{COVER_FIGURE}"
    cover_code_href = "#" if COVER_CODE in failed_cover else f"{GITHUB_BLOB}/{COVER_CODE}"

    # Extract cover table rows from rerun contrasts
    by_key = metrics["contrasts_by_key"]
    cover_leads = [
        (
            "Parkinson\N{RIGHT SINGLE QUOTATION MARK}s disease \N{MULTIPLICATION SIGN} Feces",
            "Cellulose catabolism",
            by_key.get(
                (
                    "individual_conditions_direction_contrast",
                    "Parkinson's disease",
                    "Feces",
                    "cellulose catabolic process",
                )
            ),
        ),
        (
            "HIV infection \N{MULTIPLICATION SIGN} Feces",
            "Cellulose catabolism",
            by_key.get(
                (
                    "individual_conditions_direction_contrast",
                    "HIV infection",
                    "Feces",
                    "cellulose catabolic process",
                )
            ),
        ),
        (
            "Colorectal cancer \N{MULTIPLICATION SIGN} Feces",
            "Cellulose catabolism",
            by_key.get(
                (
                    "individual_conditions_direction_contrast",
                    "Colorectal cancer",
                    "Feces",
                    "cellulose catabolic process",
                )
            ),
        ),
        (
            "Parkinson\N{RIGHT SINGLE QUOTATION MARK}s disease \N{MULTIPLICATION SIGN} Feces",
            "Moderately halophilic",
            by_key.get(
                (
                    "individual_conditions_direction_contrast",
                    "Parkinson's disease",
                    "Feces",
                    "moderately halophilic",
                )
            ),
        ),
    ]
    cover_tr_html = []
    for label, trait_disp, r in cover_leads:
        if r:
            delta_pp = float(r["increased_minus_decreased_positive_fraction"]) * 100.0
            sign_str = "\N{MINUS SIGN}" if delta_pp < 0 else "+"
            delta_str = f"{sign_str}{abs(delta_pp):.2f} pp"
            studies_str = r["study_count"]
            q_str = f"{float(r['fisher_q_value']):.5f}"
        else:
            delta_str, studies_str, q_str = "NA", "NA", "NA"
        cover_tr_html.append(
            f"<tr><td>{html.escape(label)}</td><td>{html.escape(trait_disp)}</td>"
            f"<td>{delta_str}</td><td>{studies_str}</td><td>{q_str}</td></tr>"
        )

    statements = cellulose["statements"]
    cellulose_note = statements["overlap"] + (
        f"; {statements['fragile']}" if statements["fragile"] else ""
    )
    html_lines = [
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        "<title>Microbial trait patterns — v6 deduplicated rerun figure deck</title><style>",
        "*{box-sizing:border-box}html,body{margin:0;padding:0;background:#edf1f5;color:#142335;font-family:Arial,Helvetica,sans-serif}",
        "@page{size:1600px 1000px;margin:0}",
        ".slide{width:1600px;height:1000px;padding:28px "
        "40px;background:white;display:grid;grid-template-rows:minmax(70px,auto) minmax(0,1fr) "
        "minmax(70px,auto) "
        "86px;gap:10px;break-after:page;page-break-after:always;overflow:hidden}",
        ".slide:last-child{break-after:auto;page-break-after:auto}",
        "header{display:flex;flex-direction:column;justify-content:center;border-bottom:2px solid "
        "#dde5ec}",
        ".tag{font-size:13px;font-weight:700;letter-spacing:1.4px;text-transform:uppercase;color:#17617d;margin-bottom:7px}",
        "h1{font-size:32px;line-height:1.13;margin:0;font-weight:700;color:#12263b}",
        ".visual{min-height:0;min-width:0;display:flex;justify-content:center;align-items:center;overflow:hidden}",
        ".visual "
        "img{display:block;max-height:100%;max-width:100%;width:100%;height:100%;object-fit:contain}",
        ".note{font-size:17px;line-height:1.35;border-left:4px solid #16798e;padding:9px "
        "15px;background:#f2f7fa;display:flex;flex-direction:column;justify-content:center}",
        ".note p{margin:0}.note p+p{margin-top:3px;color:#4c5d6c}",
        'footer{border-top:1px solid #c9d4df;padding-top:9px;font:12px/1.3 "Courier '
        'New",monospace;color:#405466;display:flex;flex-direction:column;justify-content:flex-start;gap:3px}',
        ".path{display:grid;grid-template-columns:63px 1fr;column-gap:8px;align-items:start}",
        ".path b{color:#1e6178;font-size:11px;padding-top:1px}",
        "a{color:inherit;text-decoration:none;overflow-wrap:anywhere;word-break:break-word}",
        ".stamp{margin-top:auto;display:flex;justify-content:space-between;gap:20px;font:12px "
        "Arial,sans-serif;color:#617589;padding-top:4px}",
        ".cover{grid-template-rows:minmax(125px,auto) minmax(0,1fr) minmax(86px,auto) 86px}",
        # One line for the title, so a review build's extra tag line still fits (#637)
        ".cover h1{font-size:40px;line-height:1.08}.cover .tag{font-size:15px}",
        ".cover-body{display:flex;flex-direction:column;justify-content:center}",
        ".deck-subtitle{font-size:22px;line-height:1.45;color:#405568;max-width:1420px;margin:0 0 "
        "22px}",
        "table{border-collapse:collapse;width:100%;font-size:23px;line-height:1.38}",
        "th{font-size:16px;text-transform:uppercase;letter-spacing:.8px;text-align:left;"
        "color:#436477;border-bottom:2px "
        "solid #abc2d0;padding:12px 15px}",
        "td{padding:16px 15px;border-bottom:1px solid "
        "#dce6eb}td:last-child,th:last-child{text-align:right}",
        "tbody "
        "tr:nth-child(odd){background:#f3f7fa}.lead{font-size:19px;line-height:1.45;color:#32536b;margin-top:20px}",
        "@media screen{.slide{margin:20px auto;box-shadow:0 3px 20px #0002}}@media "
        "print{html,body{background:white;-webkit-print-color-adjust:exact;print-color-adjust:exact}.slide{margin:0}}",
        "</style></head><body>",
        f'<section class="slide cover"><header>{review_html}<div class="tag">Version 6 · '
        "Deduplicated Rerun Deck · Marcin / Jed / Noel / Ilyas · "
        f"{html.escape(cover_date_text(COMMIT))}</div>"
        f"<h1>Three-arm microbial trait profiling deck ({len(manifest_rows)} figures across "
        f"{total_slides} slides)</h1></header>"
        '<main class="cover-body"><p class="deck-subtitle">Opens with '
        f"{n_methods} high-level visual Methods "
        f"architectures, {n_tufte} simplified Tufte analytical plates, and "
        f"{len(cellulose_main)} cellulose deep-dive figures, followed by {n_prev} deduplicated "
        f"v1/v2 slides and {n_new - n_methods - n_tufte - n_cellulose} distinct new rerun "
        "figures across all three arms on <code>main</code> "
        f"(<code>{SHORT_COMMIT}</code>, BugSigDB vintage <code>2026-04-24_00:41_UTC</code> "
        f"\N{MULTIPLICATION SIGN} KG-Microbe <code>20260120</code>, "
        f"{2 * metrics['pooled_pairs']:,} human profiles across "
        f"{metrics['pooled_pairs']:,} paired experiments and {metrics['pooled_studies']:,} "
        f"studies), and {n_reference} cellulose reference "
        "figures drawn from the committed cellulose_decr tables.</p>"
        "<table><thead><tr><th>Leading condition \N{MULTIPLICATION SIGN} "
        "anatomy</th><th>Trait</th><th>Δ positive-z profiles</th><th>Studies</th><th>BH "
        "q</th></tr></thead>"
        f"<tbody>{''.join(cover_tr_html)}</tbody></table>"
        '<p class="lead">Δ = increased minus decreased proportion of profiles with a positive '
        f"trait z-score ({metrics['ind_total_tests']:,}-row profile-level Fisher family). "
        f"{HIV_SHORT_NOTE}<br>"
        f"{arm_two_text(metrics)} {cover_table1_text(metrics)}; {mcnemar_text(metrics)}."
        "</p></main>"
        '<aside class="note"><p><strong>Evidence across scales:</strong> '
        f"{cover_wilcoxon_text(metrics)} In the cellulose deep-dive, "
        f"{html.escape(cellulose_note)}.</p>"
        f"<p>{n_checked} linked figures match the committed files at the revisions their "
        f"slides cite; {n_untracked} are gitignored outputs, identified by SHA-256 in the "
        "provenance"
        + (f"; {n_differs} differ from their revision and are not linked" if n_differs else "")
        + "."
        + (
            f" {n_not_rerun} of these slides come from code never merged into main and are "
            "not rerun."
            if n_not_rerun
            else ""
        )
        + " Trait annotations describe organism potential, not measured in vivo metabolic "
        "flux.</p></aside>"
        '<footer><div class="path"><b>FIGURE</b><a '
        f'href="{cover_href}">{COVER_FIGURE}</a></div>'
        f'<div class="path"><b>CODE</b><a href="{cover_code_href}">{COVER_CODE}</a></div>'
        '<div class="stamp"><span>CultureBotAI/microbial-trait-profiling · Jed / Noel / Ilyas · '
        f"Rerun revision {SHORT_COMMIT}{' · REVIEW BUILD' if review else ''} · v6"
        "</span><span>01 / "
        f"{total_slides:02d}</span></div></footer></section>",
    ]

    for row in manifest_rows:
        s_num = int(row["slide"])
        owner = row["owner"]
        tag_full = f"{owner} · {row['tag']}" if not row["tag"].startswith(owner) else row["tag"]
        fig_href = row["figure_url"] if row["figure_url"] != "NA" else "#"
        code_href = row["code_url"] if row["code_url"] else "#"

        prior_div = ""
        if row.get("prior_result_url"):
            prior_div = (
                f'<div class="path"><b>PRIOR</b><a href="{html.escape(row["prior_result_url"])}">'
                f"{html.escape(prior_label(row['prior_result_url'], metrics['studies']))}</a></div>"
            )

        lineage_tag = []
        if row["v1_slide"] != "NA":
            lineage_tag.append(f"v1:{row['v1_slide']}")
        if row["v2_slide"] != "NA":
            lineage_tag.append(f"v2:{row['v2_slide']}")
        lineage_str = f" ({', '.join(lineage_tag)})" if lineage_tag else " (new in v3\N{EN DASH}v6)"

        html_lines.append(
            f'<section class="slide"><header><div class="tag">{html.escape(tag_full)}</div>'
            f"<h1>{html.escape(row['title'])}</h1></header>"
            f'<main class="visual"><img src="{html.escape(row["asset"])}" '
            f'alt="{html.escape(row["title"])}"></main>'
            "<aside "
            f'class="note"><p>{html.escape(row["takeaway"])}</p><p>{html.escape(row["caveat"])}</'
            "p></aside>"
            '<footer><div class="path"><b>FIGURE</b><a '
            f'href="{html.escape(fig_href)}">{html.escape(row["figure_file_path"])}</a></div>'
            '<div class="path"><b>CODE</b><a '
            f'href="{html.escape(code_href)}">{html.escape(row["code_path"])}</a></div>'
            f"{prior_div}"
            '<div class="stamp"><span>CultureBotAI/microbial-trait-profiling · '
            f"{html.escape(owner)} · {revision_stamp(row)}"
            f"{' · REVIEW BUILD' if review else ''} · v6"
            f"{lineage_str}</span>"
            f"<span>{s_num:02d} / {total_slides:02d}</span></div></footer></section>"
        )

    html_lines.append("</body></html>")
    html_content = "\n".join(html_lines) + "\n"

    for html_name in ("selected_figures_v6.html", "selected_figures.html"):
        (slides_dir / html_name).write_text(html_content, encoding="utf-8")
    if review:
        (slides_dir / "selected_figures_v6_review.html").write_text(html_content, encoding="utf-8")

    # The figure records, one per manifest row, added to the YAML `just figure-provenance`
    # wrote; `just figure-review-deck` then validates it against its LinkML schema (#2594).
    prov_yaml_path = provenance_dir / PROVENANCE_NAME
    cellulose_figures = cellulose_record
    recipes = justfile_recipes((REPO_ROOT / "Justfile").read_text(encoding="utf-8"))
    by_code = recipes_by_code(recipes)
    changed_inputs: list[dict[str, str]] = []
    new_figures_list = []

    for r in manifest_rows:
        s_num = int(r["slide"])
        fp = r["figure_file_path"]
        ev_rel = r.get("evidence_path", "")
        ev_path = figure_root(repo, ev_rel) / ev_rel
        ev_sha = sha256_file(ev_path) if ev_rel and ev_path.exists() else ""
        rec: dict[str, Any] = {
            "figure_id": f"fig_slide_{s_num:03d}",
            "slide_number": s_num,
            "deck_section": r["deck_section"],
            "analytical_arm": "cross_arm_synthesis",
            "owner": r["owner"],
            "tag": r["tag"],
            "title": r["title"],
            "figure_file_path": fp,
            "figure_sha256": r["figure_sha256"],
            "slide_asset_path": f"{DECK_DIR.as_posix()}/slides/{r['asset']}",
            "generator_script_path": r["code_path"],
            "just_recipe": f"uv run python {r['code_path']}",
            "command_series": [*UPSTREAM_COMMANDS, f"uv run python {r['code_path']}"],
            "pipeline_step_ids": list(UPSTREAM_STEPS),
            "upstream_raw_inputs": ["data/raw/full_dump.csv", *KG_INPUTS],
            "input_data_files": [ev_rel] if ev_rel else [],
            "input_data_sha256s": [ev_sha] if ev_sha else [],
            "methods_doc_path": r.get("methods_path", ""),
            "takeaway": r["takeaway"],
            "caveat": r["caveat"],
            "v1_slide_number": r.get("v1_slide", "NA"),
            "v2_slide_number": r.get("v2_slide", "NA"),
            RESULT_LINKS: [],
        }
        rec["command_series"] = current_commands(rec["command_series"])
        if fp.startswith(PLATES_DIR):
            plate_provenance(
                rec,
                r.get("methods_path", ""),
                plate_record.get("inputs", {}).get(fp.removeprefix(PLATES_DIR), {}),
            )
        if fp.startswith(CELLULOSE_FIGURES):
            cellulose_figure_provenance(rec, cellulose_figures["inputs"])
        if not fp.startswith((PLATES_DIR, *CELLULOSE_FIGURES)):
            drawn_provenance(rec, r, recipes, by_code)
            if r["not_rerun"]:
                # Its code read September's files, which today's do not identify (#682);
                # its methods are the ones the slide links (#704)
                rec["input_data_sha256s"] = []
                rec["methods_doc_path"] = r["methods_path"]
            else:
                # Today's hashes, in one format, and the inputs that changed since they were
                # recorded (#637)
                rec["input_data_sha256s"], changed = refreshed_hashes(
                    repo, rec.get("input_data_files", []), rec.get("input_data_sha256s", [])
                )
                changed_inputs.extend({"figure": fp, "input": rel} for rel in changed)
        new_figures_list.append(rec)

    prov_doc["figures"] = new_figures_list
    prov_doc["pipeline_steps"] = pipeline_steps()
    link_figures(prov_doc)
    write_figure_provenance(prov_doc, prov_yaml_path, repo)

    validation: dict[str, Any] = {
        "version": "v6",
        "commit": COMMIT,
        "branch": BRANCH,
        "total_slides_including_cover": total_slides,
        "figure_slides": len(manifest_rows),
        "previous_unique_slides_retained": n_prev,
        "new_or_missed_slides_added": n_new,
        "main_section_slides": sum(1 for r in manifest_rows if r["deck_section"] == "Main"),
        "appendix_section_slides": sum(1 for r in manifest_rows if r["deck_section"] == "Appendix"),
        # What was checked, rather than claims set to True (#637)
        "review_build": bool(review),
        "review_reasons": review,
        "checked_against_revisions": trees is not None,
        "linked_figures_matching_their_revision": n_checked,
        "files_differing_from_their_revision": problems,
        "inputs_changed_since_recorded": changed_inputs,
        # Slides shown as the SVG their generator drew; the others show their PNG (#661)
        "vector_slides": sum(r["asset"].startswith("assets_svg/") for r in manifest_rows),
        "provenance_yaml_written": prov_yaml_path.exists(),
        # Its commit, date, hashes, counts and statistics agree with the input root (#2594)
        "provenance_content_verified": True,
        "outputs": {
            # Relative to this file's folder: no absolute local path (#2543)
            "manifest_v6": "slide_manifest_v6.tsv",
            "manifest_default": "slide_manifest.tsv",
            "html_v6": "selected_figures_v6.html",
            "html_default": "selected_figures.html",
            "provenance_yaml": Path(os.path.relpath(prov_yaml_path, slides_dir)).as_posix(),
        },
    }
    if review:
        validation["outputs"]["review_html_v6"] = "selected_figures_v6_review.html"
    (slides_dir / "deck_validation_v6.json").write_text(
        json.dumps(validation, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(validation, indent=2))


def main(argv: Sequence[str] | None = None) -> int:
    # Whole option names only, so the recipe's guards see every option (#617).
    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None, allow_abbrev=False
    )
    parser.add_argument(
        "--input-root",
        type=Path,
        default=REPO_ROOT,
        help="Checkout holding the figures, tables and earlier deck manifests (default: this one).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=REPO_ROOT / DECK_DIR / "slides",
        help="Where the deck, manifest and assets go (default: this checkout's "
        f"{DECK_DIR}/slides, whatever --input-root is).",
    )
    parser.add_argument(
        "--provenance-dir",
        type=Path,
        default=REPO_ROOT / DECK_DIR / "provenance",
        help=f"Where the updated {PROVENANCE_NAME} goes; it is read from the input root "
        f"(default: this checkout's {DECK_DIR}/provenance).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace an existing deck. The deck is a gitignored output with no other copy, so "
        "back up the slides folder first.",
    )
    parser.add_argument(
        "--git-trees",
        type=Path,
        help="Folder of `git ls-tree -r -z --full-tree <ref>` listings named <ref>.tree, one per "
        "revision --print-refs names; `just figure-review-deck` writes it (#637).",
    )
    parser.add_argument(
        "--allow-unverified",
        action="store_true",
        help="Build even when a committed file a slide links or quotes differs from the "
        "revision it cites, or without --git-trees; such files are not linked and the deck is "
        "marked as a review build (#637).",
    )
    parser.add_argument(
        "--print-refs",
        action="store_true",
        help="Print the revisions whose files the slides link or quote, one per line, and exit.",
    )
    parser.add_argument(
        "--print-commit",
        action="store_true",
        help="Print the deck's pinned commit, which the slides cite and `just "
        "figure-provenance` records as git_commit (#2594, #2621), and exit.",
    )
    args = parser.parse_args(argv)
    if args.print_refs:
        print("\n".join(cited_refs(args.input_root.resolve())))
        return 0
    if args.print_commit:
        print(COMMIT)
        return 0
    repo = args.input_root.resolve()
    existing = [
        path
        for path in (
            args.output_dir / "selected_figures_v6.html",
            args.provenance_dir / PROVENANCE_NAME,
        )
        if path.exists()
    ]
    if existing and not args.overwrite:
        raise SystemExit(
            f"{existing[0]} exists; back it up and pass --overwrite to replace the deck"
        )
    build_deck(
        repo,
        args.output_dir,
        args.provenance_dir,
        load_git_trees(args.git_trees) if args.git_trees else None,
        args.allow_unverified,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
