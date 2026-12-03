"""Write the deck's figure provenance YAML fresh from an input root's final-run outputs (#2594).

``figure_provenance_and_results.yaml`` used to be a gitignored file from 17 October that the
deck build loaded and edited in place, so its commit, date, corpus counts, artifact hashes,
three-arm rows and statistical results described an earlier run. This module writes every
section the deck does not own (everything but ``figures`` and ``pipeline_steps``) from the
tables on disk, and :func:`verify_provenance` checks a file against the same tables: hashes,
row counts, corpus counts, statistics, git_commit and dates must agree with disk.

Selection rules (declared here, not inherited from an older file):

- Arm 1 study paired t-tests (pooled, feces): traits with study-level q <= 0.05.
- Arm 1 condition by body-site Fisher contrasts: rows the table marks selected_after_bh.
- Arm 1 fecal condition Wilcoxon tests: every Parkinson's disease row, plus rows the table
  marks selected_after_bh.
- Arm 2 ORA enrichment and depletion: every ranked trait.
- Arm 3: the six Table 1 sign tests, screen traits with BH q <= 0.05, the 15 log-ratios.

Family sizes are read from the tables' family-size columns (checked against the rows where
there is one) or counted from the tables; the ORA families from the tables' test totals.
Every result is named by the screen's label for its trait id, one label per trait; the
source table's own label is kept as source_trait_label (#2622).

git_commit is the deck's pinned COMMIT (``build_slide_deck.py --print-commit``), the commit
the deck cites, which may postdate the run that wrote the tables; regenerate the YAML
whenever the pin moves (#2621).
Paths are relative to the input root (``path_basis``, mtp.provenance_paths).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml
from git import Repo
from git.exc import GitError
from linkml.validator import validate

from mtp.paths import REPO_ROOT, file_sha256
from mtp.provenance_paths import PortablePaths, assert_portable_text
from mtp.quoted_results import read_matrix_counts

PROVENANCE_RELPATH = Path(
    "data/derived/figure_review_2026-09-21/provenance/figure_provenance_and_results.yaml"
)
SCHEMA_PATH = REPO_ROOT / "schema" / "figure_provenance_schema.yaml"
TITLE = "Microbial Trait Profiling Three-Arm Figure Provenance and Standardized Statistical Results"
# The sections the deck build adds; everything else comes from this module
DECK_SECTIONS = ("figures", "pipeline_steps")

PAIRED = "trait-visualization/trait-profile-investigation/"
WIDE = "data/derived/study_trait_profiles_wide.tsv"
ORA_WIDE = "data/derived/study_trait_profiles_ora_wide.tsv"
METADATA = "trait-visualization/study_trait_profile_study_metadata.tsv"
POOLED = f"{PAIRED}trait_profile_paired_contrast_trait_stats_pooled.tsv"
FECES = f"{PAIRED}trait_profile_paired_contrast_trait_stats_feces.tsv"
CONTRASTS = (
    f"{PAIRED}six-shared-traits/six_shared_trait_condition_body_site_direction_contrasts.tsv"
)
PD_TESTS = f"{PAIRED}PD-cellulose/pd_condition_taxon_trait_network_condition_trait_tests.tsv"
ORA_RANKED = "data/derived/trait_enrichment_traits_overall_ranked.tsv"
ORA_RESULTS = "data/derived/trait_enrichment_results.tsv"
DEPLETION_RANKED = "data/derived/trait_depletion_traits_overall_ranked.tsv"
DEPLETION_RESULTS = "data/derived/trait_depletion_results.tsv"
TABLE1_SHIFT = "data/derived/table1_traits/table1_traits_direction_shift.tsv"
LOG_RATIOS = "data/derived/table1_composition/trait_log_ratio_stats.tsv"
SCREEN = "data/derived/trait_screen/trait_direction_screen.tsv"
TRAIT_MATRIX = "data/derived/taxa_trait_matrix.tsv"
TRAIT_COLUMNS = "data/derived/taxa_trait_matrix_columns.tsv"
DOWNLOAD_PROVENANCE = "data/raw/download_provenance.json"
KG_PROVENANCE = "data/kg-microbe/provenance.json"
HUMAN = "Homo sapiens"
PARKINSON = "Parkinson's disease"
ALPHA = 0.05
STRICT_ALPHA = 0.001


@dataclass(frozen=True)
class Artifact:
    """A data file the YAML records, with the pipeline step that writes it."""

    path: str
    role: str
    arm: str
    step: str


# The data files the deck's figures and statistics come from (#2594)
ARTIFACTS: tuple[Artifact, ...] = (
    Artifact(WIDE, "shared_derived_matrix", "upstream_shared", "step_05_study_trait_profiles"),
    Artifact(
        ORA_WIDE, "shared_derived_matrix", "upstream_shared", "step_06_study_trait_profiles_ora"
    ),
    Artifact(TRAIT_MATRIX, "shared_derived_matrix", "upstream_shared", "step_04_taxa_trait_matrix"),
    Artifact(
        TRAIT_COLUMNS, "shared_derived_matrix", "upstream_shared", "step_04_taxa_trait_matrix"
    ),
    Artifact(METADATA, "arm_statistical_table", "arm1_composition", "step_07_trait_heatmaps"),
    *(
        Artifact(
            f"{PAIRED}trait_profile_paired_contrast_trait_stats_{stratum}.tsv",
            "arm_statistical_table",
            "arm1_composition",
            "step_08_trait_profile_investigation",
        )
        for stratum in ("pooled", "feces", "feces_excluded")
    ),
    Artifact(
        f"{PAIRED}taxa-oxygen-switches/condition_oxygen_switch_scores.tsv",
        "arm_statistical_table",
        "arm1_composition",
        "step_08_trait_profile_investigation",
    ),
    Artifact(
        f"{PAIRED}six-shared-traits/six_shared_trait_selection.tsv",
        "arm_statistical_table",
        "arm1_composition",
        "step_09_six_shared_traits",
    ),
    Artifact(CONTRASTS, "arm_statistical_table", "arm1_composition", "step_09_six_shared_traits"),
    Artifact(
        PD_TESTS, "arm_statistical_table", "arm1_composition", "step_10_pd_cellulose_and_switches"
    ),
    Artifact(
        f"{PAIRED}PD-cellulose/pd_ecological_reporter_combined_condition_trait_summary.tsv",
        "arm_statistical_table",
        "arm1_composition",
        "step_10_pd_cellulose_and_switches",
    ),
    *(
        Artifact(path, "arm_statistical_table", "arm2_ora_enrichment", "step_11_arm2_ora_analysis")
        for path in (
            ORA_RESULTS,
            ORA_RANKED,
            "data/derived/trait_enrichment_trait_study_pairs_ranked.tsv",
            DEPLETION_RESULTS,
            DEPLETION_RANKED,
        )
    ),
    *(
        Artifact(
            path,
            "arm_statistical_table",
            "arm3_sign_and_logratio",
            "step_12_arm3_sign_and_logratios",
        )
        for path in (
            TABLE1_SHIFT,
            "data/derived/table1_traits/table1_traits_condition_body_site_matrix.tsv",
            LOG_RATIOS,
            SCREEN,
        )
    ),
    Artifact(
        "data/derived/integrated_evidence/integrated_evidence.tsv",
        "arm_statistical_table",
        "cross_arm_synthesis",
        "step_12_arm3_sign_and_logratios",
    ),
)


def read_table(root: Path, rel: str) -> list[dict[str, str]]:
    """A TSV's rows, skipping ``#`` comment lines; a missing table stops the run."""
    path = root / rel
    if not path.is_file():
        raise FileNotFoundError(f"missing {rel} under the input root; run its recipe first")
    with path.open(newline="", encoding="utf-8") as handle:
        lines = [line for line in handle if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def table_header(root: Path, rel: str) -> dict[str, str]:
    """A table's ``# Key: value`` comment header."""
    found = {}
    with (root / rel).open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            key, sep, value = line[1:].partition(":")
            if sep:
                found[key.strip()] = value.strip()
    return found


def table_shape(path: Path) -> tuple[int, int]:
    """Data rows (no header, comment or blank line) and columns of a TSV."""
    rows, columns = 0, 0
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            if not columns:
                columns = len(line.rstrip("\n").split("\t"))
                continue
            rows += 1
    return rows, columns


def number(value: str | None) -> float | None:
    """A float, or None for an empty, NA or non-finite cell."""
    if value in (None, "", "NA", "nan", "NaN"):
        return None
    result = float(value)
    return result if math.isfinite(result) else None


def integer(value: str | None) -> int | None:
    parsed = number(value)
    return None if parsed is None else int(parsed)


def sign_direction(value: float | None) -> str:
    if value is None:
        return "not_applicable"
    return "increased" if value > 0 else "decreased" if value < 0 else "tied"


def share_direction(share: float | None) -> str:
    return sign_direction(None if share is None else share - 0.5)


ORA_DIRECTIONS = {"inc": "increased", "dec": "decreased", "mixed": "bidirectional"}


def passes(q: float | None) -> dict[str, bool]:
    return {
        "passes_fdr_q05": q is not None and q <= ALPHA,
        "passes_fdr_q001": q is not None and q <= STRICT_ALPHA,
    }


def compact(record: Mapping[str, Any]) -> dict[str, Any]:
    """Drop empty optional fields, as LinkML writes them."""
    return {key: value for key, value in record.items() if value is not None}


# ---------------------------------------------------------------------------
# corpus_provenance and data_artifacts
# ---------------------------------------------------------------------------
def corpus_provenance(root: Path) -> dict[str, Any]:
    """Pinned inputs and the corpus cascade, counted from the run's tables."""
    download = json.loads((root / DOWNLOAD_PROVENANCE).read_text(encoding="utf-8"))
    release = download["bugsigdb_release"]
    kg = json.loads((root / KG_PROVENANCE).read_text(encoding="utf-8"))
    metadata = read_table(root, METADATA)
    hosts = {row["host_species"] for row in metadata}
    if hosts != {HUMAN}:
        raise ValueError(f"{METADATA} holds hosts other than {HUMAN}: {sorted(hosts - {HUMAN})}")
    sides: dict[str, set[str]] = {}
    for row in metadata:
        sides.setdefault(row["experiment_id"], set()).add(row["inc_dec"])
    paired = {experiment for experiment, seen in sides.items() if {"inc", "dec"} <= seen}
    paired_rows = [row for row in metadata if row["experiment_id"] in paired]
    counts = read_matrix_counts(root / TRAIT_MATRIX, root / TRAIT_COLUMNS)
    wide_rows, _ = table_shape(root / WIDE)
    return {
        "bugsigdb_release_tag": release["version"],
        "bugsigdb_zenodo_doi": release["doi"],
        "bugsigdb_dump_timestamp": release["bugsigdb_snapshot"],
        "kg_microbe_version": kg["release"],
        "kg_nodes_md5": kg["files"]["merged-kg_nodes.tsv"]["md5"],
        "kg_edges_md5": kg["files"]["merged-kg_edges.tsv"]["md5"],
        "wide_matrix_path": WIDE,
        "wide_matrix_sha256": file_sha256(root / WIDE),
        "ora_matrix_path": ORA_WIDE,
        "ora_matrix_sha256": file_sha256(root / ORA_WIDE),
        # The profile matrix holds human-host 16S and shotgun profiles only (#742)
        "raw_profile_rows": wide_rows,
        "human_profile_rows_all": len(metadata),
        "human_paired_studies": len({row["study_id"] for row in paired_rows}),
        "human_paired_experiments": len(paired),
        "human_paired_profiles": len(paired_rows),
        "total_trait_columns_raw": counts.raw_trait_count,
        "mediadive_columns_excluded": counts.mediadive_trait_count,
        "retained_biological_traits": counts.trait_count,
    }


def data_artifacts(root: Path, paths: PortablePaths) -> list[dict[str, Any]]:
    """Each declared file with its SHA-256, size, rows and columns, as on disk."""
    records = []
    for index, artifact in enumerate(ARTIFACTS, start=1):
        path = root / artifact.path
        if not path.is_file():
            raise FileNotFoundError(f"missing {artifact.path} under the input root")
        rows, columns = table_shape(path)
        stem = Path(artifact.path).name.removesuffix(".tsv")
        records.append(
            {
                "artifact_id": f"artifact_{index:03d}_{stem}",
                "file_path": paths.encode(path),
                "artifact_role": artifact.role,
                "analytical_arm": artifact.arm,
                "sha256": file_sha256(path),
                "size_bytes": path.stat().st_size,
                "row_count": rows,
                "column_count": columns,
                "produced_by_step_id": artifact.step,
            }
        )
    return records


# ---------------------------------------------------------------------------
# three_arm_trait_comparisons
# ---------------------------------------------------------------------------
def three_arm_trait_comparisons(root: Path) -> list[dict[str, Any]]:
    """One row per screened trait, joining the three arms' tables.

    The directions, concordance and groups follow Plate VII's reader
    (scripts/generate_tufte_plates.py three_arm_traits): Arm 1 by the study-level mean
    difference, Arm 2 by increased versus decreased ORA hits, Arm 3 by the share of
    studies up; a trait is concordant when the three agree and ORA has a hit.
    """
    arm1 = {row["trait"]: row for row in read_table(root, POOLED)}
    arm2 = {row["trait"]: row for row in read_table(root, ORA_RANKED)}
    table1 = {row["trait"]: row for row in read_table(root, TABLE1_SHIFT)}
    records = []
    for row in read_table(root, SCREEN):
        trait = row["trait"]
        a1 = arm1.get(trait, {})
        a2 = arm2.get(trait) or arm2.get(row.get("term_id", ""), {})
        in_t1 = row.get("in_table1") == "true"
        a1_tested = a1.get("study_test_status") == "tested"
        a1_mean = number(a1.get("study_mean_increased_minus_decreased"))
        a1_q = number(a1.get("study_q_value"))
        inc, dec = integer(a2.get("inc_hits")) or 0, integer(a2.get("dec_hits")) or 0
        hits = integer(a2.get("hit_rows")) or 0
        share = number(row.get("share_up"))
        bh_q, by_q = number(row.get("bh_q_nominal")), number(row.get("by_q_nominal"))
        a1_dir = sign_direction(a1_mean)
        a2_dir = sign_direction(inc - dec) if hits else "not_applicable"
        a3_dir = share_direction(share)
        concordant = (
            hits > 0 and a1_dir == a2_dir == a3_dir and a1_dir in ("increased", "decreased")
        )
        a1_sig = a1_q is not None and a1_q <= ALPHA
        selected = in_t1 or (a1_sig and bh_q is not None and bh_q <= ALPHA)
        if not selected:
            group = "not_selected"
        elif in_t1:
            group = "table1"
        elif concordant:
            group = "concordant"
        elif a1_dir == a3_dir and a2_dir not in (a1_dir, "tied", "not_applicable"):
            group = "ora_inverted"
        else:
            group = "not_concordant"
        t1 = table1.get(row.get("table1_slug", ""), {})
        records.append(
            compact(
                {
                    "trait_curie": trait,
                    "trait_label": row["trait_label"],
                    "in_original_table1": in_t1,
                    "concordant_across_all_three_arms": concordant,
                    "significant_all_three_arms_study_bh_q05": concordant
                    and a1_sig
                    and bh_q is not None
                    and bh_q <= ALPHA,
                    "significant_all_three_arms_strict_by_q05": concordant
                    and a1_sig
                    and by_q is not None
                    and by_q <= ALPHA,
                    "arm1_tested": a1_tested,
                    "arm1_direction": a1_dir if a1 else None,
                    "arm1_exp_n_pairs": integer(a1.get("pair_count")),
                    "arm1_exp_mean_diff_z": number(a1.get("mean_increased_minus_decreased")),
                    "arm1_exp_t_stat": number(a1.get("t_statistic")),
                    "arm1_exp_p_value": number(a1.get("p_value")),
                    "arm1_exp_bh_q_value": number(a1.get("q_value")),
                    "arm1_study_n_studies": integer(a1.get("study_count")),
                    "arm1_study_mean_diff_z": a1_mean,
                    "arm1_study_t_stat": number(a1.get("study_t_statistic")),
                    "arm1_study_p_value": number(a1.get("study_p_value")),
                    "arm1_study_bh_q_value": a1_q,
                    "arm2_inc_enriched_profiles": inc,
                    "arm2_dec_enriched_profiles": dec,
                    "arm2_total_enriched_profiles": hits,
                    "arm2_net_ora_direction": a2_dir,
                    "arm2_best_q_value": number(a2.get("best_qvalue")),
                    "arm2_mean_fold_enrichment": number(a2.get("mean_fold")),
                    "arm3_direction": a3_dir,
                    "arm3_studies_up": int(row["studies_up"]),
                    "arm3_studies_down": int(row["studies_down"]),
                    "arm3_studies_tied": int(row["studies_tied"]),
                    "arm3_share_up": share,
                    "arm3_binomial_p_value": number(row.get("binomial_p")),
                    "arm3_table1_family_bh_q": number(t1.get("bh_q")),
                    "arm3_screen_bh_q": bh_q,
                    "arm3_screen_by_q_effective": number(row.get("by_q_effective")),
                    "arm3_screen_by_q_nominal": by_q,
                    "arm3_screen_family_size_nominal": integer(row.get("family_size_nominal")),
                    "arm3_screen_family_size_effective": integer(row.get("family_size_effective")),
                    "three_arm_status_summary": group,
                }
            )
        )
    return records


# ---------------------------------------------------------------------------
# statistical_results
# ---------------------------------------------------------------------------
def arm1_study_tests(root: Path, rel: str, stratum: str) -> list[dict[str, Any]]:
    """Study-level paired t-tests passing study q <= 0.05 in one stratum table."""
    rows = read_table(root, rel)
    tested = [row for row in rows if number(row.get("study_q_value")) is not None]
    sizes = {row["correction_family_size"] for row in rows}
    if sizes != {str(len(tested))}:
        raise ValueError(
            f"{rel} records correction_family_size {sorted(sizes)}, but {len(tested)} traits "
            "have a study q-value"
        )
    pooled = stratum == "pooled"
    chosen = sorted(
        (row for row in tested if (number(row["study_q_value"]) or 1.0) <= ALPHA),
        key=lambda row: (number(row["study_p_value"]) or 1.0, row["trait"]),
    )
    results = []
    for index, row in enumerate(chosen, start=1):
        q = number(row["study_q_value"])
        mean = number(row["study_mean_increased_minus_decreased"])
        results.append(
            compact(
                {
                    "result_id": f"res_arm1_{stratum.lower()}_study_ttest_{index:03d}",
                    "analytical_arm": "arm1_composition",
                    "method_name": "study_paired_t_test",
                    "inference_unit": "study",
                    "stratum_kind": "pooled_human" if pooled else "body_site",
                    "stratum_label": "All human body sites (pooled)" if pooled else row["stratum"],
                    "condition_label": "All human conditions",
                    "body_site_label": "All body sites" if pooled else row["stratum"],
                    "feature_type": "trait",
                    "trait_curie": row["trait"],
                    "trait_label": row["trait_label"],
                    "direction": sign_direction(mean),
                    "n_studies": integer(row["study_count"]),
                    "n_experiments_or_pairs": integer(row["pair_count"]),
                    "n_profiles": integer(row["profile_count"]),
                    "effect_measure": "study_mean_increased_minus_decreased",
                    "effect_value": mean,
                    "ci_low": number(row.get("study_ci95_lower")),
                    "ci_high": number(row.get("study_ci95_upper")),
                    "test_statistic_name": "t_stat",
                    "test_statistic_value": number(row["study_t_statistic"]),
                    "p_value": number(row["study_p_value"]),
                    "q_value": q,
                    "correction_method": row["correction_method"],
                    "family_id": f"arm1_{stratum.lower()}_study_ttest",
                    "family_size": len(tested),
                    **passes(q),
                    "source_data_file": rel,
                    "figures_reading_source_table": [],
                }
            )
        )
    return results


CONTRAST_VIEWS = {
    "grouped_direction_contrast": "grouped_condition_x_body_site",
    "individual_conditions_direction_contrast": "condition_x_body_site",
}


def arm1_direction_contrasts(root: Path) -> list[dict[str, Any]]:
    """Profile Fisher contrasts the table selects after BH, per view."""
    rows = read_table(root, CONTRASTS)
    results = []
    for view, stratum_kind in CONTRAST_VIEWS.items():
        in_view = [row for row in rows if row["view_key"] == view]
        family = [row for row in in_view if number(row.get("fisher_q_value")) is not None]
        chosen = sorted(
            (row for row in family if row.get("selected_after_bh") == "True"),
            key=lambda row: (number(row["fisher_p_value"]) or 1.0, row["condition_body_site_pair"]),
        )
        for index, row in enumerate(chosen, start=1):
            q = number(row["fisher_q_value"])
            effect = number(row["increased_minus_decreased_positive_fraction"])
            results.append(
                compact(
                    {
                        "result_id": f"res_arm1_{view}_{index:03d}",
                        "analytical_arm": "arm1_composition",
                        "method_name": "profile_fisher_exact",
                        "inference_unit": "profile",
                        "stratum_kind": stratum_kind,
                        "stratum_label": f"{row['condition']} x {row['body_site_group']}",
                        "condition_label": row["condition"],
                        "body_site_label": row["body_site_group"],
                        "feature_type": "trait",
                        "trait_curie": row["trait_id"],
                        "trait_label": row["trait_label"],
                        "direction": sign_direction(effect),
                        "n_studies": integer(row["study_count"]),
                        "n_profiles": (integer(row["increased_profile_count"]) or 0)
                        + (integer(row["decreased_profile_count"]) or 0),
                        "effect_measure": "increased_minus_decreased_positive_fraction",
                        "effect_value": effect,
                        "p_value": number(row["fisher_p_value"]),
                        "q_value": q,
                        "correction_method": "BH",
                        "family_id": f"arm1_{view}",
                        "family_size": len(family),
                        **passes(q),
                        "source_data_file": CONTRASTS,
                        "figures_reading_source_table": [],
                    }
                )
            )
    return results


def arm1_fecal_condition_tests(root: Path) -> list[dict[str, Any]]:
    """Fecal condition Wilcoxon tests: Parkinson's disease rows and BH-selected rows."""
    rows = read_table(root, PD_TESTS)
    sizes = {row["bh_family_size"] for row in rows}
    if len(sizes) != 1:
        raise ValueError(f"{PD_TESTS} records several BH family sizes: {sorted(sizes)}")
    chosen = sorted(
        (
            row
            for row in rows
            if row["condition"] == PARKINSON or row.get("selected_after_bh") == "True"
        ),
        key=lambda row: (row["condition"], number(row["p_value"]) or 1.0, row["trait_id"]),
    )
    results = []
    for index, row in enumerate(chosen, start=1):
        q = number(row["q_value"])
        results.append(
            compact(
                {
                    "result_id": f"res_arm1_fecal_condition_wilcoxon_{index:03d}",
                    "analytical_arm": "arm1_composition",
                    "method_name": "study_wilcoxon_signed_rank",
                    "inference_unit": "study",
                    "stratum_kind": "condition_x_body_site",
                    "stratum_label": f"{row['condition']} x Feces",
                    "condition_label": row["condition"],
                    "body_site_label": "Feces",
                    "feature_type": "trait",
                    "trait_curie": row["trait_id"],
                    "trait_label": row["trait"],
                    "direction": row["direction"]
                    if row["direction"] in ("increased", "decreased", "tied")
                    else "not_applicable",
                    "n_studies": integer(row["paired_study_count"]),
                    "n_up": integer(row["positive_study_count"]),
                    "n_down": integer(row["negative_study_count"]),
                    "n_ties": integer(row["zero_study_count"]),
                    "effect_measure": "study_mean_contrast",
                    "effect_value": number(row["mean_contrast"]),
                    "p_value": number(row["p_value"]),
                    "q_value": q,
                    "correction_method": "BH",
                    "family_id": "arm1_fecal_condition_x_trait_wilcoxon",
                    "family_size": int(row["bh_family_size"]),
                    **passes(q),
                    "source_data_file": PD_TESTS,
                    "figures_reading_source_table": [],
                }
            )
        )
    return results


def ora_ranked(root: Path, rel: str, kind: str) -> list[dict[str, Any]]:
    """Every ranked ORA trait; the family is every test the run performed."""
    header = table_header(root, rel)
    family_size = int(header["Total-Tests-Performed"])
    testable = int(header["Total-Testable-Profiles"])
    rows = read_table(root, rel)
    results = []
    for row in sorted(rows, key=lambda row: int(row["rank"])):
        q = number(row["best_qvalue"])
        results.append(
            compact(
                {
                    "result_id": f"res_arm2_ora_{kind}_{int(row['rank']):03d}",
                    "analytical_arm": "arm2_ora_enrichment",
                    "method_name": "taxon_hypergeometric_ora"
                    if kind == "enrichment"
                    else "taxon_hypergeometric_ora_depletion",
                    "inference_unit": "profile",
                    "stratum_kind": "pooled_human",
                    "stratum_label": f"All {testable:,} testable human profiles",
                    "feature_type": "trait",
                    "trait_curie": row["trait"],
                    # The ranked table names no label; statistical_results adds the screen's
                    "trait_label": None,
                    "direction": ORA_DIRECTIONS.get(row["net_direction"], "not_applicable"),
                    "n_profiles": integer(row["n_profiles_tested"]),
                    "n_testable_or_non_tied": integer(row["hit_rows"]),
                    "n_up": integer(row["inc_hits"]),
                    "n_down": integer(row["dec_hits"]),
                    "effect_measure": f"ora_{'enriched' if kind == 'enrichment' else 'depleted'}"
                    "_profile_count",
                    "effect_value": number(row["hit_rows"]),
                    "test_statistic_name": "mean_fold",
                    "test_statistic_value": number(row["mean_fold"]),
                    "p_value": number(row["best_pvalue"]),
                    "q_value": q,
                    "correction_method": "BH",
                    "family_id": f"arm2_global_profile_x_trait_{kind}",
                    "family_size": family_size,
                    **passes(q),
                    "source_data_file": rel,
                    "figures_reading_source_table": [],
                }
            )
        )
    return results


def screen_terms(root: Path) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    """The screen's rows by trait, and each Table 1 slug's trait id."""
    rows = read_table(root, SCREEN)
    slugs = {row["table1_slug"]: row["trait"] for row in rows if row.get("table1_slug")}
    return {row["trait"]: row for row in rows}, slugs


def sign_test_record(
    row: Mapping[str, str],
    *,
    result_id: str,
    trait: str,
    label: str,
    q: float | None,
    correction: str,
    family_id: str,
    family_size: int,
    source: str,
) -> dict[str, Any]:
    up, down, tied = int(row["studies_up"]), int(row["studies_down"]), int(row["studies_tied"])
    share = number(row["share_up"])
    return compact(
        {
            "result_id": result_id,
            "analytical_arm": "arm3_sign_and_logratio",
            "method_name": "study_binomial_sign_test",
            "inference_unit": "study",
            "stratum_kind": "pooled_human",
            "stratum_label": "Human paired studies with a defined contrast",
            "feature_type": "trait",
            "trait_curie": trait,
            "trait_label": label,
            "direction": share_direction(share),
            "n_studies": up + down + tied,
            "n_testable_or_non_tied": int(row["studies_scored"]),
            "n_up": up,
            "n_down": down,
            "n_ties": tied,
            "effect_measure": "share_studies_up",
            "effect_value": share,
            "ci_low": number(row.get("ci_low")),
            "ci_high": number(row.get("ci_high")),
            "test_statistic_name": "studies_up_k",
            "test_statistic_value": float(up),
            "p_value": number(row["binomial_p"]),
            "q_value": q,
            "correction_method": correction,
            "family_id": family_id,
            "family_size": family_size,
            **passes(q),
            "source_data_file": source,
            "figures_reading_source_table": [],
        }
    )


def arm3_table1_sign_tests(root: Path) -> list[dict[str, Any]]:
    _, slugs = screen_terms(root)
    results = []
    for index, row in enumerate(read_table(root, TABLE1_SHIFT), start=1):
        results.append(
            sign_test_record(
                row,
                result_id=f"res_arm3_table1_sign_{index:02d}",
                trait=slugs.get(row["trait"], row["trait"]),
                label=row["trait_label"],
                q=number(row["bh_q"]),
                correction=row["correction_method"],
                family_id=row["family_id"],
                family_size=int(row["family_size"]),
                source=TABLE1_SHIFT,
            )
        )
    return results


def arm3_screen_sign_tests(root: Path) -> list[dict[str, Any]]:
    """Screen traits passing BH q <= 0.05 over the nominal family."""
    rows = read_table(root, SCREEN)
    tested = [row for row in rows if row.get("test_status") == "tested"]
    chosen = sorted(
        (row for row in tested if (number(row.get("bh_q_nominal")) or 1.0) <= ALPHA),
        key=lambda row: (number(row["binomial_p"]) or 1.0, row["trait"]),
    )
    return [
        sign_test_record(
            row,
            result_id=f"res_arm3_screen_sign_{index:03d}",
            trait=row["trait"],
            label=row["trait_label"],
            q=number(row["bh_q_nominal"]),
            correction="BH",
            family_id=row["family_id"],
            family_size=len(tested),
            source=SCREEN,
        )
        for index, row in enumerate(chosen, start=1)
    ]


def arm3_log_ratios(root: Path) -> list[dict[str, Any]]:
    """Every paired Table 1 log-ratio."""
    _, slugs = screen_terms(root)
    results = []
    for index, row in enumerate(read_table(root, LOG_RATIOS), start=1):
        q = number(row["by_q"])
        mean = number(row["mean_log2_ratio_change"])
        results.append(
            compact(
                {
                    "result_id": f"res_arm3_log_ratio_{index:02d}",
                    "analytical_arm": "arm3_sign_and_logratio",
                    "method_name": "study_paired_log_ratio_binomial",
                    "inference_unit": "study",
                    "stratum_kind": "pooled_human",
                    "stratum_label": "Human paired studies with both traits observed",
                    "feature_type": "trait_pair_log_ratio",
                    "trait_curie": slugs.get(row["numerator"], row["numerator"]),
                    "trait_label": row["numerator"],
                    "reference_trait_curie": slugs.get(row["reference"], row["reference"]),
                    "reference_trait_label": row["reference"],
                    "direction": sign_direction(mean),
                    "n_studies": integer(row["studies_eligible"]),
                    "n_experiments_or_pairs": integer(row["eligible_experiments"]),
                    "n_testable_or_non_tied": integer(row["studies_scored"]),
                    "n_up": integer(row["studies_up"]),
                    "n_down": integer(row["studies_down"]),
                    "n_ties": integer(row["studies_tied"]),
                    # The sign test's quantity and its interval; the mean log2 change
                    # gives the direction
                    "effect_measure": "share_studies_ratio_up",
                    "effect_value": number(row["share_ratio_up"]),
                    "ci_low": number(row.get("share_ci_low")),
                    "ci_high": number(row.get("share_ci_high")),
                    "test_statistic_name": "studies_up_k",
                    "test_statistic_value": number(row["studies_up"]),
                    "p_value": number(row["sign_p"]),
                    "q_value": q,
                    "correction_method": row["correction_method"],
                    "family_id": "arm3_table1_pairwise_log_ratios",
                    "family_size": int(row["family_size"]),
                    **passes(q),
                    "source_data_file": LOG_RATIOS,
                    "figures_reading_source_table": [],
                }
            )
        )
    return results


def with_labels(result: Mapping[str, Any], labels: Mapping[str, str]) -> dict[str, Any]:
    """A result named by one label per trait id, the screen's (#2622); the source table's own
    label, where it has one, is kept as source_trait_label (#1250, #2300)."""
    named: dict[str, Any] = {}
    for key, value in result.items():
        if key in ("trait_label", "reference_trait_label"):
            curie = result.get("trait_curie" if key == "trait_label" else "reference_trait_curie")
            named[key] = labels.get(str(curie), value if value is not None else curie)
            if value is not None:
                named[f"source_{key}"] = value
        else:
            named[key] = value
        if key == "trait_curie" and "trait_label" not in result:
            named["trait_label"] = labels.get(str(value), value)
    return named


def statistical_results(root: Path) -> list[dict[str, Any]]:
    """Every statistical result the YAML records, re-read from its source table."""
    labels = {trait: row["trait_label"] for trait, row in screen_terms(root)[0].items()}
    return [with_labels(result, labels) for result in _results(root)]


def _results(root: Path) -> list[dict[str, Any]]:
    return [
        *arm1_study_tests(root, POOLED, "pooled"),
        *arm1_study_tests(root, FECES, "Feces"),
        *arm1_direction_contrasts(root),
        *arm1_fecal_condition_tests(root),
        *ora_ranked(root, ORA_RANKED, "enrichment"),
        *ora_ranked(root, DEPLETION_RANKED, "depletion"),
        *arm3_table1_sign_tests(root),
        *arm3_screen_sign_tests(root),
        *arm3_log_ratios(root),
    ]


# ---------------------------------------------------------------------------
# The document, its writer and its verifier
# ---------------------------------------------------------------------------
def dataset_id(commit: str) -> str:
    return f"mtp_figure_provenance_{commit[:12]}"


def branch_of(root: Path, commit: str) -> str:
    """The branch the run's commit is on, from git: the input root's checked-out branch;
    else "main" when main or a remote's main holds the commit, else the first local or
    remote branch that does; "detached" when none does."""
    repo = Repo(root, search_parent_directories=True)
    if not repo.head.is_detached:
        return repo.active_branch.name
    listed = repo.git.branch("-a", "--contains", commit, "--format=%(refname:short)").splitlines()
    # A detached HEAD lists itself as "(HEAD detached at ...)", which is no branch
    holding = [name.strip() for name in listed if name.strip() and not name.startswith("(")]
    if any(name == "main" or name.endswith("/main") for name in holding):
        return "main"
    return holding[0] if holding else "detached"


def build_provenance(
    root: Path, record: Path, commit: str, generated_at: datetime
) -> dict[str, Any]:
    """The YAML's content for the run under ``root``, to be written at ``record``."""
    root = root.resolve()
    paths = PortablePaths.create(
        record, [root / artifact.path for artifact in ARTIFACTS], root=root
    )
    return {
        "dataset_id": dataset_id(commit),
        "title": TITLE,
        "git_commit": commit,
        "git_branch": branch_of(root, commit),
        "generated_at": generated_at.isoformat(timespec="seconds"),
        "path_basis": paths.declaration,
        "corpus_provenance": corpus_provenance(root),
        "data_artifacts": data_artifacts(root, paths),
        "three_arm_trait_comparisons": three_arm_trait_comparisons(root),
        "statistical_results": statistical_results(root),
    }


def dump(document: Mapping[str, Any]) -> str:
    text = yaml.safe_dump(dict(document), sort_keys=False, allow_unicode=True, width=120)
    assert_portable_text(text)
    return text


def commit_time(repo: Path, commit: str) -> datetime:
    """When ``commit`` was committed, from the repository holding ``repo``."""
    return Repo(repo, search_parent_directories=True).commit(commit).committed_datetime


# The deck fills these links; a result and a figure are linked when the figure reads the
# result's source table, whichever of the table's rows it shows (#2620)
FIGURE_LINKS = "figures_reading_source_table"
RESULT_LINKS = "input_table_result_ids"


def link_problems(document: Mapping[str, Any]) -> list[str]:
    """Where the figure records and the results' figure links disagree, both ways."""
    figures = document.get("figures") or []
    results = document.get("statistical_results") or []
    problems = []
    for result in results:
        expected = [
            figure["figure_id"]
            for figure in figures
            if result.get("source_data_file") in (figure.get("input_data_files") or [])
        ]
        if (result.get(FIGURE_LINKS) or []) != expected:
            problems.append(f"statistical_results {result.get('result_id')}: {FIGURE_LINKS}")
    for figure in figures:
        expected = [
            result["result_id"]
            for result in results
            if figure.get("figure_id") in (result.get(FIGURE_LINKS) or [])
        ]
        if (figure.get(RESULT_LINKS) or []) != expected:
            problems.append(f"figures {figure.get('figure_id')}: {RESULT_LINKS}")
    return problems


def _differences(section: str, recorded: Any, current: Any, key: str) -> list[str]:
    """Records of a list section that differ from disk, by their identifier."""
    if not isinstance(recorded, list):
        return [f"{section}: missing"]
    ids = [item.get(key) for item in recorded if isinstance(item, Mapping)]
    by_id = {item.get(key): item for item in recorded if isinstance(item, Mapping)}
    expected = {item[key]: item for item in current}
    problems = []
    repeated = sorted({str(name) for name in ids if ids.count(name) > 1})
    if repeated:
        problems.append(f"{section}: {key} repeated, e.g. {repeated[:3]}")
    missing = sorted(set(expected) - set(by_id))
    extra = sorted(str(name) for name in set(by_id) - set(expected))
    if missing:
        problems.append(f"{section}: {len(missing)} missing, e.g. {missing[:3]}")
    if extra:
        problems.append(f"{section}: {len(extra)} not produced from disk, e.g. {extra[:3]}")
    for name in sorted(set(expected) & set(by_id)):
        have = {k: v for k, v in by_id[name].items() if k != FIGURE_LINKS}
        want = {k: v for k, v in expected[name].items() if k != FIGURE_LINKS}
        if have != want:
            fields = sorted(k for k in set(have) | set(want) if have.get(k) != want.get(k))
            problems.append(f"{section} {name}: {', '.join(fields)} differ from disk")
    return problems


def verify_provenance(
    document: Mapping[str, Any],
    record: Path,
    root: Path,
    commit: str,
    committed_at: datetime,
    now: datetime | None = None,
) -> list[str]:
    """Where ``document`` (read from or bound for ``record``) disagrees with disk.

    Beyond the LinkML schema's shape: git_commit is ``commit`` (the deck's pinned COMMIT)
    and dataset_id its id; title is TITLE; git_branch is the branch git finds for the
    commit; generated_at is a real time between the commit and now; corpus counts, every
    data artifact's hash, size, rows and columns, every three-arm row and every statistical
    result equal what this module reads from the tables under ``root`` today, with no
    identifier repeated; and the figures' and results' links agree.

    What this cannot catch: the content checks rerun the same readers that wrote the file,
    so they find tables that changed after writing, not a mistake in a reader; at write
    time only the commit, date, branch and path checks can fail. No table carries a commit
    stamp, so git_commit is checked against the commit passed in, and generated_at only
    against that commit's date.
    """
    root = root.resolve()
    problems = []
    if document.get("title") != TITLE:
        problems.append(f"title is {document.get('title')!r}, not {TITLE!r}")
    try:
        branch = branch_of(root, commit)
    except (GitError, ValueError) as exc:
        problems.append(f"git_branch: cannot find {commit[:8]} in git: {exc}")
    else:
        if document.get("git_branch") != branch:
            problems.append(f"git_branch is {document.get('git_branch')!r}, git says {branch!r}")
    if document.get("git_commit") != commit:
        problems.append(f"git_commit is {document.get('git_commit')!r}, not {commit}")
    if document.get("dataset_id") != dataset_id(commit):
        problems.append(f"dataset_id is {document.get('dataset_id')!r}, not {dataset_id(commit)}")
    stamp = document.get("generated_at")
    try:
        generated = datetime.fromisoformat(str(stamp))
        if generated.tzinfo is None:
            raise ValueError("no time zone")
    except ValueError:
        problems.append(f"generated_at {stamp!r} is not an ISO-8601 time with a zone")
    else:
        if generated < committed_at:
            problems.append(f"generated_at {stamp} predates commit {commit[:8]} ({committed_at})")
        if generated > (now or datetime.now(UTC)):
            problems.append(f"generated_at {stamp} is in the future")
    try:
        expected_basis = PortablePaths.create(record, [], root=root).declaration
    except ValueError as exc:
        return [*problems, f"path_basis: {exc}"]
    if document.get("path_basis") != expected_basis:
        recorded = document.get("path_basis")
        problems.append(f"path_basis is {recorded!r}, not {expected_basis!r} for {record.name}")
    try:
        corpus = corpus_provenance(root)
        artifacts = data_artifacts(
            root, PortablePaths.create(record, [root / a.path for a in ARTIFACTS], root=root)
        )
        three_arm = three_arm_trait_comparisons(root)
        results = statistical_results(root)
    except (FileNotFoundError, KeyError, ValueError) as exc:
        return [*problems, f"cannot read the run's tables: {exc}"]
    recorded_corpus = document.get("corpus_provenance") or {}
    problems.extend(
        f"corpus_provenance {key} is {recorded_corpus.get(key)!r}, disk says {value!r}"
        for key, value in corpus.items()
        if recorded_corpus.get(key) != value
    )
    problems.extend(
        _differences("data_artifacts", document.get("data_artifacts"), artifacts, "artifact_id")
    )
    problems.extend(
        _differences(
            "three_arm_trait_comparisons",
            document.get("three_arm_trait_comparisons"),
            three_arm,
            "trait_curie",
        )
    )
    problems.extend(
        _differences(
            "statistical_results", document.get("statistical_results"), results, "result_id"
        )
    )
    problems.extend(link_problems(document))
    return problems


def write_provenance(
    root: Path, output: Path, commit: str, *, overwrite: bool = False, now: datetime | None = None
) -> list[str]:
    """Write the YAML for the run under ``root`` and return what its checks found: the
    LinkML schema and :func:`verify_provenance`. Nothing is written when one fails.
    """
    if output.exists() and not overwrite:
        raise FileExistsError(f"{output} exists; pass --overwrite to replace it")
    generated = (now or datetime.now(UTC)).astimezone()
    document = build_provenance(root, output, commit, generated)
    report = validate(document, str(SCHEMA_PATH), "FigureProvenanceDataset")
    problems = [f"schema: {result.message}" for result in report.results]
    problems += verify_provenance(
        document, output, root, commit, commit_time(root, commit), now=generated
    )
    if problems:
        return problems
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(dump(document), encoding="utf-8")
    return []


def load(path: Path) -> dict[str, Any]:
    document = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"{path} is not a YAML mapping")
    return document


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, purpose in (
        ("write", "write the YAML fresh from the input root's tables"),
        ("verify", "check a YAML against the input root's tables"),
    ):
        command = commands.add_parser(name, help=purpose)
        command.add_argument(
            "--input-root",
            type=Path,
            required=True,
            help="Checkout holding the final run's tables",
        )
        command.add_argument(
            "--commit",
            required=True,
            help="The deck's pinned commit (scripts/build_slide_deck.py --print-commit), "
            "which the YAML records as git_commit",
        )
        command.add_argument(
            "--output",
            type=Path,
            help=f"The YAML (default: <input root>/{PROVENANCE_RELPATH})",
        )
    commands.choices["write"].add_argument(
        "--overwrite", action="store_true", help="Replace an existing YAML"
    )
    args = parser.parse_args(argv)
    root = args.input_root.resolve()
    output = (args.output or root / PROVENANCE_RELPATH).resolve()
    if args.command == "write":
        problems = write_provenance(root, output, args.commit, overwrite=args.overwrite)
    else:
        problems = verify_provenance(
            load(output), output, root, args.commit, commit_time(root, args.commit)
        )
    if problems:
        print(f"{output.name} disagrees with disk:", file=sys.stderr)
        for problem in problems[:50]:
            print(f"  {problem}", file=sys.stderr)
        if len(problems) > 50:
            print(f"  ... and {len(problems) - 50} more", file=sys.stderr)
        return 1
    print(f"{args.command}: {output.name} agrees with the tables under the input root")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
