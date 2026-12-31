"""Generate manuscript Figures 3, 5, and S4 and backing TSV tables (#1046).

Produces the m5 / P2 refresh panels on the 548-study Tier 1+2 case-control
corpus (M = 342 facultative_union_v1 / Policy v1 catalog, pinned 9-trait
headline list, equal-weight study_mean_delta_z primary in Fig. 3 and Fig. 5A/5B,
and comparison-weighted delta_z sensitivity in Fig. S4A/B/C).

Panel A of Figure 5 takes the conditions with at least 17 stool comparisons by
default. ``--panel-a-rule min-studies:10`` selects by unique stool study count
instead. Every rule other than the default applies the condition strata of
methods/condition_harmonization.md, unless ``--panel-a-labels recorded`` asks
for the recorded names. Both options change panel A and its comparison-weighted
counterpart in Fig. S4B only.

All values come directly from verified BugSigDB + KG-Microbe repository tables.
Wording follows methods/biological_interpretation.md (#179).
"""

from __future__ import annotations

import argparse
import importlib
import io
import re
import shutil
import sys
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from issue1047_cohort_enrichment_ledger import verified_bytes
from matplotlib.axes import Axes
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.typing import RcKeyType

from mtp.composition_calibration.adapters.jed_composition import compute_composition_contrasts
from mtp.condition_harmonization import condition_strata
from mtp.delta_z_derived.tables import _wilcoxon, is_stool_body_site
from mtp.trait_guilds import MEDIADIVE_MARKER

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_ARCHIVE_DIR = REPO_ROOT / "trait-visualization" / "archive" / "manuscript-figs-3-5-s5"

# Palette harmonized between NCASM Slides 40/43/44 and publication_figures/plots.py
RED_MAIN = "#B24D3C"
RED_DARK = "#8C3D2E"
BLUE_MAIN = "#375E88"
BLUE_DARK = "#244363"
INK = "#212529"
SUBINK = "#495057"
MUTED = "#6C757D"
DOT_GREY = "#AEB6BF"
GRID_GREY = "#E9ECEF"

STYLE: dict[RcKeyType, Any] = {
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.labelsize": 9.0,
    "axes.titlesize": 10.0,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "axes.linewidth": 0.7,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
}

DIV_CMAP = LinearSegmentedColormap.from_list(
    "ncasm_div",
    ["#2B5078", "#6C92B8", "#C4D4E4", "#F8F9FA", "#EBC7BF", "#CD7667", "#9E3B2B"],
    N=256,
)

# Pinned 9-trait list in exact declared order (methods/trait_lists/headline_ten_phenotype.txt)
PINNED_9_TRAITS = [
    "METPO:1000608",
    "METPO:2000103|pathways:arsenate_reduction",
    "METPO:2000103|GO:0046274",
    "METPO:2000103|pathways:thiosulfate_oxidation",
    "METPO:1000447",
    "METPO:1000845",
    "METPO:1000603",
    "METPO:2000103|GO:0030245",
    "METPO:2000103|GO:0045493",
]
EXPECTED_SIGNS_9 = [1, 1, 1, 1, -1, -1, -1, -1, -1]

# Traits with study-mean BY q <= 0.05 in the archived table, four higher and then
# five lower in disease. The journal scatters mark these nine (#2999).
POOLED_9_TRAITS = [
    "METPO:1000608",
    "METPO:2000103|pathways:arsenate_reduction",
    "METPO:2000103|GO:0046274",
    "METPO:1000602",
    "METPO:1000447",
    "METPO:1000845",
    "METPO:1000474",
    "METPO:2000103|GO:0030245",
    "METPO:2000103|GO:0045493",
]

SHORT_TRAIT_NAMES = {
    "METPO:1000608": "Facultative\n(aerobe/anaer.)",
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate\nreduction",
    "METPO:2000103|GO:0046274": "Lignin\nbreakdown",
    "METPO:2000103|pathways:thiosulfate_oxidation": "Thiosulfate\noxidation",
    "METPO:1000447": "High temp.\noptimum",
    "METPO:1000845": "Acetogenesis",
    "METPO:1000603": "Anaerobic",
    "METPO:2000103|GO:0030245": "Cellulose\nbreakdown",
    "METPO:2000103|GO:0045493": "Xylan\nbreakdown",
}

FOREST_TRAIT_NAMES = {
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate reduction",
    "METPO:1000608": "Facultative (aerobe or anaerobe)",
    "METPO:2000103|GO:0046274": "Lignin breakdown (6 taxa)*",
    "METPO:2000103|pathways:thiosulfate_oxidation": "Thiosulfate oxidation (9 taxa)*",
    "METPO:1000603": "Anaerobic (METPO:1000603)",
    "METPO:1000447": "High temperature optimum",
    "METPO:1000845": "Acetogenesis",
    "METPO:2000103|GO:0045493": "Xylan breakdown",
    "METPO:2000103|GO:0030245": "Cellulose breakdown",
}


@dataclass(frozen=True)
class PanelASelection:
    """Which stool conditions panel A of Figure 5 shows, and how they are named.

    A condition is kept when its count of ``unit`` is at least ``minimum``, so
    conditions tied at the minimum are all kept. Rows are ordered by that count,
    largest first, then by name. ``labels`` is ``recorded`` for the BugSigDB
    condition as recorded, or ``harmonized`` for the paired condition strata of
    methods/condition_harmonization.md.
    """

    unit: str = "comparisons"
    minimum: int = 17
    labels: str = "recorded"

    @property
    def is_archived(self) -> bool:
        """Whether this is the selection behind the archived Figure 5."""
        return self == PanelASelection()

    @property
    def phrase(self) -> str:
        return f"\u2265{self.minimum} {self.unit}"

    @property
    def table_name(self) -> str:
        if self.is_archived:
            return "stool_7diseases_9traits_548.tsv"
        return f"stool_diseases{self.suffix}_9traits_548.tsv"

    @property
    def suffix(self) -> str:
        """Name tag of every output that depends on a selection other than the archived one."""
        if self.is_archived:
            return ""
        harmonized = "_harmonized" if self.labels == "harmonized" else ""
        return f"_min{self.minimum}{self.unit}{harmonized}"

    def note(self, conditions: Sequence[str]) -> str:
        """What the panel says about the comparisons of its HIV row, if it has one."""
        if HIV_STRATUM not in conditions:
            return ""
        if self.labels == "harmonized":
            return f"\n{HIV_STRATUM}: HIV-versus-control comparisons only"
        return f"\n{HIV_STRATUM}: every comparison under this label, not only HIV versus control"

    def panel_title(self, conditions: Sequence[str]) -> str:
        depth = "high-depth " if self.is_archived else ""
        return (
            f"A  Individual {depth}stool diseases ({len(conditions)} conditions with "
            f"{self.phrase}; equal-weight study means){self.note(conditions)}"
        )

    def standalone_title(self, conditions: Sequence[str]) -> str:
        if self.is_archived:
            return (
                "High-Depth Stool Diseases Share the Nine-Trait Shift Pattern "
                "(Equal-Weight Study Means, 548-Study Corpus)"
            )
        return (
            f"Nine-trait shifts in {len(conditions)} stool diseases with {self.phrase} "
            f"(equal-weight study means, 548-study corpus){self.note(conditions)}"
        )

    def sensitivity_title(self, conditions: Sequence[str]) -> str:
        diseases = (
            f"{len(conditions)} high-depth stool diseases"
            if self.is_archived
            else f"{len(conditions)} stool diseases with {self.phrase}"
        )
        return (
            f"B  Comparison-weighted sensitivity for the {diseases} "
            f"(1 vote per comparison){self.note(conditions)}"
        )


ARCHIVED_PANEL_A = PanelASelection()
HIV_STRATUM = "HIV infection"
PANEL_A_RULE = re.compile(r"min-(comparisons|studies):([1-9][0-9]*)")


def parse_panel_a_rule(text: str) -> PanelASelection:
    """Read ``min-comparisons:N`` or ``min-studies:N``."""
    match = PANEL_A_RULE.fullmatch(text)
    if match is None:
        raise argparse.ArgumentTypeError(
            f"{text!r} is not min-comparisons:N or min-studies:N with N of at least 1"
        )
    return PanelASelection(unit=match[1], minimum=int(match[2]))


def panel_a_selection(rule: PanelASelection, labels: str | None) -> PanelASelection:
    """The rule with the labels asked for.

    Without a choice the archived rule keeps the recorded names, and every other
    rule uses the harmonized strata, so that an HIV row it brings in follows
    methods/condition_harmonization.md.
    """
    if labels is None:
        labels = "recorded" if rule.is_archived else "harmonized"
    return replace(rule, labels=labels)


def panel_a_groups(
    stool: pd.DataFrame, selection: PanelASelection
) -> list[tuple[str, pd.DataFrame]]:
    """The stool comparisons of each condition that meets the panel A rule, in panel order.

    ``stool`` holds one row per comparison, indexed by study and experiment.
    """
    if selection.labels == "harmonized":
        stool = condition_strata(stool.reset_index(), unit="paired").set_index(
            ["study_id", "experiment_id"]
        )
    elif selection.labels != "recorded":
        raise ValueError(f"Unknown condition labels: {selection.labels!r}")
    groups = {str(name): group for name, group in stool.groupby("condition", sort=True)}
    counts = {
        name: len(group)
        if selection.unit == "comparisons"
        else int(group.index.get_level_values("study_id").nunique())
        for name, group in groups.items()
    }
    kept = sorted(
        (name for name in groups if counts[name] >= selection.minimum),
        key=lambda name: (-counts[name], name),
    )
    if not kept:
        raise ValueError(f"No stool condition has {selection.phrase}")
    return [(name, groups[name]) for name in kept]


def save_all_formats(fig: Figure, out_stem: Path) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_stem.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)


def compute_stool_tables(
    core_run: Path, tables_out: Path, selection: PanelASelection = ARCHIVED_PANEL_A
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute M=342 exact-stool disease and 6-broad-group tables across the 9 pinned traits."""
    # The older phenotype core also has 548 studies. Pin the accepted union
    # manifest and parse the exact snapshots produced by its three steps.
    verified_bytes(
        core_run / "run.json",
        # pragma: allowlist nextline secret
        "5a445c05f6614e7b4042e8aee407d10c2a7dee3b68f2a4752150c41aad921c98",
    )
    scripts_dir = str(REPO_ROOT / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    guild = importlib.import_module("create_condition_body_site_guild_maps")

    cnt = pd.read_csv(
        io.BytesIO(
            verified_bytes(
                core_run / "steps/count_profiles/derived/study_trait_profiles_wide.tsv",
                # pragma: allowlist nextline secret
                "35cf3754bad880cd25d72fa5ffa4b50376050781e0bb92de93a553804dc09e24",
            )
        ),
        sep="\t",
        low_memory=False,
    )
    cols = pd.read_csv(
        io.BytesIO(
            verified_bytes(
                core_run / "steps/taxa_matrix/derived/taxa_trait_matrix_columns.tsv",
                # pragma: allowlist nextline secret
                "db8cdc96a95a758d4685807a7eedc9967c468299d83c85c02e5102eb81774cae",
            )
        ),
        sep="\t",
    )
    label_map = dict(zip(cols["column_id"], cols["object_name"], strict=True))
    trait_cols = [
        c for c in cols["column_id"] if c in cnt.columns and MEDIADIVE_MARKER not in c.lower()
    ]

    if len(trait_cols) != 342:
        raise ValueError("Expected the 342-trait facultative_union_v1 catalog")
    pairs = compute_composition_contrasts(cnt, trait_cols).pair_contrasts
    if len(pairs) != 935 or pairs.index.get_level_values("study_id").nunique() != 548:
        raise ValueError("Expected 935 paired comparisons in 548 studies")
    experiments = verified_bytes(
        core_run / "steps/export_tables/derived/experiments.tsv",
        # pragma: allowlist nextline secret
        "7ecd33b39eb1f7239ecb3213d395a170e25d92ebc68176d153d5a761a08eb9d6",
    )
    exps = (
        pd.read_csv(io.BytesIO(experiments), sep="\t", dtype=str)
        .fillna("")
        .set_index(["study_id", "experiment_id"])
        .loc[pairs.index]
    )
    stool = exps[exps["body_site"].map(is_stool_body_site)].copy()
    stool["condition_group"] = [
        guild.v3_fully_grouped_condition_display_label(c)[0] for c in stool["condition"]
    ]

    # 1. Individual exact-stool diseases that meet the panel A rule, in panel order
    rows_d = []
    for rank, (cond, g) in enumerate(panel_a_groups(stool, selection), start=1):
        nc = len(g)
        ns = int(g.index.get_level_values("study_id").nunique())
        for tid in PINNED_9_TRAITS:
            comp_vals = pairs.loc[g.index, tid]
            stud_vals = comp_vals.groupby(level="study_id", sort=True).mean()
            w_comp = _wilcoxon(comp_vals.to_numpy(dtype=float), unit="comparison")
            w_stud = _wilcoxon(stud_vals.to_numpy(dtype=float), unit="study")
            rows_d.append(
                {
                    "disease_rank": rank,
                    "condition": cond,
                    "n_comparisons": nc,
                    "n_studies": ns,
                    "trait": tid,
                    "trait_label": label_map.get(tid, tid),
                    "study_mean_delta_z": float(stud_vals.mean()),
                    "study_wilcoxon_p": float(str(w_stud["wilcoxon_p"])),
                    "comparison_mean_delta_z": float(comp_vals.mean()),
                    "comparison_wilcoxon_p": float(str(w_comp["wilcoxon_p"])),
                }
            )
    df_d = pd.DataFrame(rows_d)
    tables_out.mkdir(parents=True, exist_ok=True)
    df_d.to_csv(tables_out / selection.table_name, sep="\t", index=False)

    # 2. Top 6 broad clinical stool condition_groups ranked by unique stool-study count desc
    cg_groups = {str(cg): g for cg, g in stool.groupby("condition_group", sort=True)}
    top6_groups = sorted(
        cg_groups,
        key=lambda cg: (-int(cg_groups[cg].index.get_level_values("study_id").nunique()), cg),
    )[:6]
    rows_g = []
    for rank, cg in enumerate(top6_groups, start=1):
        g = cg_groups[cg]
        nc = len(g)
        ns = int(g.index.get_level_values("study_id").nunique())
        for tid in PINNED_9_TRAITS:
            comp_vals = pairs.loc[g.index, tid]
            stud_vals = comp_vals.groupby(level="study_id", sort=True).mean()
            w_comp = _wilcoxon(comp_vals.to_numpy(dtype=float), unit="comparison")
            w_stud = _wilcoxon(stud_vals.to_numpy(dtype=float), unit="study")
            rows_g.append(
                {
                    "group_rank": rank,
                    "condition_group": cg,
                    "n_comparisons": nc,
                    "n_studies": ns,
                    "trait": tid,
                    "trait_label": label_map.get(tid, tid),
                    "study_mean_delta_z": float(stud_vals.mean()),
                    "study_wilcoxon_p": float(str(w_stud["wilcoxon_p"])),
                    "comparison_mean_delta_z": float(comp_vals.mean()),
                    "comparison_wilcoxon_p": float(str(w_comp["wilcoxon_p"])),
                }
            )
    df_g = pd.DataFrame(rows_g)
    df_g.to_csv(tables_out / "stool_6groups_9traits_548.tsv", sep="\t", index=False)
    return df_d, df_g


def check_pooled_traits(s342: pd.DataFrame) -> None:
    """Refuse a table whose BY q <= 0.05 traits or shift signs differ from the declared nine."""
    passing = s342[s342["study_t_q_by"] <= 0.05].set_index("trait")
    if len(passing) != 9 or set(passing.index) != set(POOLED_9_TRAITS):
        raise ValueError("Traits with study-mean BY q <= 0.05 differ from POOLED_9_TRAITS")
    signs = np.sign(passing.loc[POOLED_9_TRAITS, "study_mean_delta_z"]).tolist()
    if signs != [1] * 4 + [-1] * 5:
        raise ValueError("Shift directions differ from the order of POOLED_9_TRAITS")


def draw_slide40_scatter(
    ax: Axes,
    s342: pd.DataFrame,
    *,
    x_col: str = "study_mean_delta_z",
    journal: bool = False,
) -> None:
    """Draw the trait scatter. Journal copies mark the pooled nine, others the pinned nine."""
    vote = "noel" if x_col == "experiment_mean_delta_z" else "sdz"
    y_col = f"{vote}_pct_up"
    active = s342[s342[f"{vote}_active"] >= 50].copy()
    r_val = float(np.corrcoef(active[x_col], active[y_col])[0, 1])

    if journal:
        check_pooled_traits(s342)
    marked = POOLED_9_TRAITS if journal else PINNED_9_TRAITS
    inc_ids = marked[:4]
    dec_ids = marked[4:]
    notable_ids = [
        "METPO:1000602",
        "METPO:1000474",
        "METPO:1000623",
        "METPO:1000668",
        "METPO:1002005",
    ]
    if journal:
        notable_ids = [t for t in notable_ids + PINNED_9_TRAITS if t not in marked]

    highlight_set = set(inc_ids) | set(dec_ids) | set(notable_ids)
    bg = active[~active["trait"].isin(highlight_set)]
    bg_dense = bg[bg["n_reported_taxa_548"] > 10]
    bg_sparse = bg[bg["n_reported_taxa_548"] <= 10]

    ax.axhline(50.0, color="#CED4DA", linestyle="--", linewidth=0.8, zorder=1)
    ax.axvline(0.0, color="#CED4DA", linestyle="--", linewidth=0.8, zorder=1)
    ax.grid(True, color=GRID_GREY, linewidth=0.5, zorder=0)

    ax.scatter(
        bg_dense[x_col],
        bg_dense[y_col],
        s=22,
        color=DOT_GREY,
        alpha=0.65,
        edgecolors="none",
        zorder=2,
    )
    ax.scatter(
        bg_sparse[x_col],
        bg_sparse[y_col],
        s=24,
        facecolors="white",
        edgecolors=DOT_GREY,
        linewidths=0.9,
        alpha=0.85,
        zorder=2,
    )

    notable_df = active[active["trait"].isin(notable_ids)]
    for _, row in notable_df.iterrows():
        sparse = row["n_reported_taxa_548"] <= 10
        ax.scatter(
            [row[x_col]],
            [row[y_col]],
            s=34,
            facecolors="white" if sparse else "#6C757D",
            edgecolors="#495057",
            linewidths=1.0,
            zorder=4,
        )

    decrease_color = BLUE_DARK if journal else BLUE_MAIN
    for ids, col, edge in ((inc_ids, RED_MAIN, RED_DARK), (dec_ids, decrease_color, BLUE_DARK)):
        sub = active[active["trait"].isin(ids)]
        for _, row in sub.iterrows():
            sparse = row["n_reported_taxa_548"] <= 10
            ax.scatter(
                [row[x_col]],
                [row[y_col]],
                s=54,
                marker=("^" if ids == inc_ids else "v") if journal else "o",
                facecolors="white" if sparse else col,
                edgecolors=col if sparse else edge,
                linewidths=1.6 if sparse else 0.9,
                zorder=5,
            )

    # Collision-free annotations across both study_mean_delta_z and experiment_mean_delta_z
    label_specs = {
        "METPO:2000103|GO:0046274": (
            "Lignin breakdown (6 taxa)",
            (0.045, 70.5, "left"),
            RED_DARK,
            "bold",
        ),
        "METPO:2000103|pathways:thiosulfate_oxidation": (
            "Thiosulfate oxidation (9 taxa)",
            (-0.030, 65.0, "right"),
            RED_DARK,
            "bold",
        ),
        "METPO:2000103|pathways:arsenate_reduction": (
            "Arsenate reduction",
            (0.285, 62.6, "left"),
            RED_DARK,
            "bold",
        ),
        "METPO:1000608": (
            "Facultative (aerobe/anaer.)",
            (0.278, 56.2, "left"),
            RED_DARK,
            "bold",
        ),
        "METPO:1000623": ("Moderately halophilic", (-0.045, 60.8, "right"), SUBINK, "normal"),
        "METPO:1000668": ("Coccus shaped", (0.222, 52.2, "left"), SUBINK, "normal"),
        "METPO:1000602": ("Aerobic", (0.222, 49.0, "left"), SUBINK, "normal"),
        "METPO:1002005": ("Fermentation", (-0.405, 52.0, "left"), SUBINK, "normal"),
        "METPO:1000447": ("High temp. optimum", (-0.405, 48.6, "left"), BLUE_DARK, "bold"),
        "METPO:1000845": ("Acetogenesis", (-0.405, 45.2, "left"), BLUE_DARK, "bold"),
        "METPO:2000103|GO:0045493": (
            "Xylan breakdown",
            (-0.405, 41.9, "left"),
            BLUE_DARK,
            "bold",
        ),
        "METPO:2000103|GO:0030245": (
            "Cellulose breakdown",
            (-0.405, 36.2, "left"),
            BLUE_DARK,
            "bold",
        ),
        "METPO:1000474": ("Low pH delta", (-0.080, 38.6, "left"), SUBINK, "normal"),
        "METPO:1000603": ("Anaerobic", (-0.080, 35.6, "left"), BLUE_DARK, "bold"),
    }

    indexed = active.set_index("trait")
    for tid, (txt, (tx, ty, ha), col, weight) in label_specs.items():
        if tid not in indexed.index:
            continue
        if journal and txt == "Fermentation":
            tx, ty = -0.255, 53.0
        if journal and txt == "Coccus shaped":
            ty = 49.0
        if journal and txt == "Aerobic":
            tx, ty = 0.279, 52.2
        if journal and txt in ("Thiosulfate oxidation (9 taxa)", "Moderately halophilic"):
            tx -= 0.017
        if journal:
            col = RED_DARK if tid in inc_ids else BLUE_DARK if tid in dec_ids else SUBINK
            weight = "bold" if tid in marked else "normal"
        x0 = float(str(indexed.at[tid, x_col]))
        y0 = float(str(indexed.at[tid, y_col]))
        ax.annotate(
            txt,
            xy=(x0, y0),
            xytext=(tx, ty),
            ha=ha,
            va="center",
            fontsize=7.4,
            fontweight=weight,
            color=col,
            bbox={"fc": "white", "ec": "none", "pad": 0.4} if journal else None,
            arrowprops={
                "arrowstyle": "-",
                "color": col,
                "lw": 0.65,
                "alpha": 0.75,
                "shrinkA": 2,
                "shrinkB": 3,
            },
            zorder=6,
        )

    ax.set_xlim(-0.420, 0.455)
    ax.set_ylim(34.0, 73.5)
    ax.set_xticks([-0.30, -0.15, 0.0, 0.15, 0.30, 0.45])
    ax.set_xticklabels(["\u22120.30", "\u22120.15", "0", "+0.15", "+0.30", "+0.45"])
    ax.set_yticks([40, 50, 60, 70])
    ax.set_yticklabels(["40%", "50%", "60%", "70%"])
    ax.spines[["top", "right"]].set_visible(False)
    if x_col == "study_mean_delta_z":
        ax.set_xlabel(
            "Equal-weight study-mean paired trait shift across 548 studies, "
            "\u0394z (inc \u2212 dec)",
            color=INK,
        )
    else:
        ax.set_xlabel(
            "Comparison-weighted mean paired trait shift across 935 comparisons, "
            "\u0394z (inc \u2212 dec)",
            color=INK,
        )
    ax.set_ylabel("Non-tied studies shifting toward increased signatures (%)", color=INK)

    n_act_traits = len(active)
    n_tot_traits = len(s342)
    ax.text(
        0.03,
        0.95,
        (
            f"Pearson r = {r_val:.2f}\n"
            f"({n_act_traits} of {n_tot_traits} traits shifting in \u226550 studies;\n"
            "548 case\u2013control studies, 935 comparisons)"
        ),
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=7.8,
        color=INK,
        bbox={
            "boxstyle": "round,pad=0.35",
            "facecolor": "#F8F9FA",
            "edgecolor": "#DEE2E6",
            "lw": 0.6,
        },
    )

    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="^" if journal else "o",
            linestyle="none",
            markersize=6.5,
            markerfacecolor=RED_MAIN,
            markeredgecolor=RED_DARK,
            label="Passes Analysis A, higher in disease (4)"
            if journal
            else "Headline increases (4 pinned traits)",
        ),
        Line2D(
            [0],
            [0],
            marker="v" if journal else "o",
            linestyle="none",
            markersize=6.5,
            markerfacecolor=decrease_color,
            markeredgecolor=BLUE_DARK,
            label="Passes Analysis A, lower in disease (5)"
            if journal
            else "Headline decreases (5 pinned traits)",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markersize=5.5,
            markerfacecolor="#6C757D",
            markeredgecolor="#495057",
            label="Other labeled traits" if journal else "Selected reference traits",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markersize=6.0,
            markerfacecolor="white",
            markeredgecolor=INK,
            markeredgewidth=1.1,
            label="\u226410 reported carrier taxa",
        ),
    ]
    ax.legend(
        handles=legend_handles,
        loc="lower right",
        frameon=True,
        facecolor="white",
        edgecolor="#DEE2E6",
        fontsize=7.2,
    )


def draw_slide39_forest(ax: Axes, s342: pd.DataFrame) -> None:
    indexed = s342.set_index("trait")
    inc4 = indexed.loc[PINNED_9_TRAITS[:4]].sort_values("study_mean_delta_z", ascending=False)
    dec5 = indexed.loc[PINNED_9_TRAITS[4:]].sort_values("study_mean_delta_z", ascending=False)
    sub = pd.concat([inc4, dec5]).reset_index()

    y_pos = np.arange(len(sub))
    ax.axvline(0.0, color="#ADB5BD", linestyle="--", linewidth=0.8, zorder=1)
    ax.axhline(3.5, color="#DEE2E6", linestyle="-", linewidth=0.7, zorder=1)
    ax.grid(True, axis="x", color=GRID_GREY, linewidth=0.5, zorder=0)

    for idx, (_row_idx, row) in enumerate(sub.iterrows()):
        col = RED_MAIN if row["study_mean_delta_z"] > 0 else BLUE_MAIN
        dark = RED_DARK if row["study_mean_delta_z"] > 0 else BLUE_DARK
        ax.plot(
            [row["study_ci95_low"], row["study_ci95_high"]],
            [idx, idx],
            color=col,
            linewidth=1.8,
            zorder=3,
        )
        ax.scatter([row["study_mean_delta_z"]], [idx], color=col, edgecolors=dark, s=38, zorder=4)
        ax.scatter(
            [row["experiment_mean_delta_z"]],
            [idx],
            marker="D",
            facecolors="white",
            edgecolors=dark,
            linewidths=1.0,
            s=26,
            zorder=5,
        )
        n_tests = int(row["study_t_q_by"] <= 0.05) + int(row["noel_q_by"] <= 0.05)
        badge = f"{row['study_mean_delta_z']:+.2f} ({n_tests}/2 BY)"
        anchor = (
            row["study_ci95_high"] + 0.012
            if row["study_mean_delta_z"] > 0
            else row["study_ci95_low"] - 0.012
        )
        ax.text(
            anchor,
            idx,
            badge,
            va="center",
            ha="left" if row["study_mean_delta_z"] > 0 else "right",
            fontsize=7.2,
            color=dark,
            fontweight="bold" if n_tests >= 1 else "normal",
        )

    labels = [
        FOREST_TRAIT_NAMES.get(t, lbl)
        for t, lbl in zip(sub["trait"], sub["trait_label"], strict=True)
    ]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.8, color=INK)
    ax.invert_yaxis()
    ax.set_xlim(-0.72, 0.68)
    ax.set_xticks([-0.6, -0.3, 0.0, 0.3, 0.6])
    ax.set_xticklabels(["\u22120.6", "\u22120.3", "0", "+0.3", "+0.6"])
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel(
        "Trait composition shift, \u0394z\n(circle + 95% CI: study mean; diamond: comparison mean)",
        color=INK,
    )

    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color=INK,
            lw=1.4,
            markersize=5,
            label="Study-mean \u0394z (95% CI)",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            linestyle="none",
            markerfacecolor="white",
            markeredgecolor=INK,
            markersize=5,
            label="Comparison-mean \u0394z",
        ),
    ]
    ax.legend(
        handles=handles,
        loc="lower right",
        frameon=True,
        facecolor="white",
        edgecolor="#DEE2E6",
        fontsize=7.1,
    )


def draw_heatmap_panel(
    ax: Axes,
    matrix: np.ndarray,
    pvals: np.ndarray,
    row_labels: list[str],
    col_labels: list[str],
    *,
    vmin: float,
    vmax: float,
    fmt: str,
    cbar_label: str,
    right_badges: list[str] | None = None,
    right_header: str = "",
    split_col: int = 4,
) -> None:
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)
    im = ax.imshow(matrix, cmap=DIV_CMAP, norm=norm, aspect="auto")

    nrows, ncols = matrix.shape
    ax.set_xticks(np.arange(ncols + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(nrows + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.8)
    ax.tick_params(which="minor", bottom=False, top=False, left=False, right=False)

    if 0 < split_col < ncols:
        ax.axvline(split_col - 0.5, color=INK, linewidth=1.3, zorder=4)

    for i in range(nrows):
        for j in range(ncols):
            val = matrix[i, j]
            pv = pvals[i, j]
            if np.isnan(val):
                txt = "\u2014"
            else:
                star = "*" if (not np.isnan(pv) and pv <= 0.05) else ""
                sign_txt = f"{val:{fmt}}".replace("-", "\u2212")
                txt = f"{sign_txt}{star}"
            frac = abs(val) / max(abs(vmin), abs(vmax)) if not np.isnan(val) else 0.0
            txt_col = "white" if frac > 0.62 else INK
            weight = "bold" if (not np.isnan(pv) and pv <= 0.05) else "normal"
            ax.text(
                j,
                i,
                txt,
                ha="center",
                va="center",
                fontsize=7.9,
                color=txt_col,
                fontweight=weight,
            )

    ax.set_xticks(np.arange(ncols))
    ax.set_xticklabels(col_labels, fontsize=7.8, color=INK)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=5)
    ax.set_yticks(np.arange(nrows))
    ax.set_yticklabels(row_labels, fontsize=8.0, color=INK)
    ax.tick_params(axis="y", length=0, pad=6)
    for spine in ax.spines.values():
        spine.set_visible(False)

    if right_badges is not None:
        for i, btxt in enumerate(right_badges):
            ax.text(
                ncols - 0.30,
                i,
                btxt,
                ha="left",
                va="center",
                fontsize=7.7,
                color=SUBINK,
                fontweight="bold" if btxt.startswith(("9/", "8/", "7/")) else "normal",
                clip_on=False,
            )
        if right_header:
            ax.text(
                ncols - 0.30,
                -0.72,
                right_header,
                ha="left",
                va="bottom",
                fontsize=7.5,
                fontweight="bold",
                color=INK,
                clip_on=False,
            )

    cbar = plt.colorbar(im, ax=ax, orientation="horizontal", fraction=0.055, pad=0.08, aspect=34)
    cbar.set_label(cbar_label, fontsize=8.0, color=INK)
    cbar.outline.set_linewidth(0.5)
    cbar.ax.tick_params(labelsize=7.5)


def extract_heatmap_arrays(
    df: pd.DataFrame,
    row_col: str,
    val_col: str,
    p_col: str,
) -> tuple[np.ndarray, np.ndarray, list[str], list[str]]:
    row_keys = list(df[row_col].drop_duplicates())
    mat = np.zeros((len(row_keys), len(PINNED_9_TRAITS)))
    pv = np.zeros_like(mat)
    rlabels = []
    rbadges = []
    for i, rk in enumerate(row_keys):
        sub = df[df[row_col] == rk].set_index("trait")
        nc = int(sub["n_comparisons"].iloc[0])
        ns = int(sub["n_studies"].iloc[0])
        disp = (
            rk.replace(" disease", "").replace(" health", "")
            if row_col == "condition_group"
            else rk
        )
        rlabels.append(f"{disp} ({ns} studies, {nc} comp.)")
        for j, tid in enumerate(PINNED_9_TRAITS):
            mat[i, j] = float(sub.at[tid, val_col])
            pv[i, j] = float(sub.at[tid, p_col])
        m_cnt = sum(mat[i, j] * EXPECTED_SIGNS_9[j] > 0 for j in range(len(PINNED_9_TRAITS)))
        rbadges.append(f"{m_cnt}/9")
    return mat, pv, rlabels, rbadges


def _panel_a_layout(
    rows: int, height: float, ratios: list[float], gap: float, panel: int
) -> tuple[float, list[float], float]:
    """Give additional conditions room without enlarging the other panels (#2968).

    GridSpec measures hspace in average panel heights. Convert that fraction
    to inches before growing the one panel, then restore the physical gaps.
    """
    if rows <= 7:
        return height, ratios, gap
    count = len(ratios)
    usable = float(plt.rcParams["figure.subplot.top"]) - float(
        plt.rcParams["figure.subplot.bottom"]
    )
    average = height * usable / (count + (count - 1) * gap)
    inches = [weight * average * count / sum(ratios) for weight in ratios]
    extra = (rows - 7) * 0.25  # 18 pt per row before the horizontal color bar
    inches[panel] += extra
    return height + extra / usable, inches, gap * average / (average + extra / count)


def build_all_figures(
    core_run: Path,
    landscape_summary: Path,
    out_root: Path,
    selection: PanelASelection = ARCHIVED_PANEL_A,
) -> list[Path]:
    plt.switch_backend("Agg")
    tables_out = out_root / "tables"
    figs_out = out_root / "figures"
    summary = verified_bytes(
        landscape_summary,
        # pragma: allowlist nextline secret
        "79c5ce5ebe40c533f219d77deff850fe78c13d9ff1f3b9414ad553ffda11f525",
    )
    s342 = pd.read_csv(io.BytesIO(summary), sep="\t")
    df_d, df_g = compute_stool_tables(core_run, tables_out, selection)
    figs_out.mkdir(parents=True, exist_ok=True)
    dst_summary = tables_out / "slide40_342_union_traits_summary.tsv"
    if landscape_summary.resolve() != dst_summary.resolve():
        dst_summary.write_bytes(summary)
    col_labels_9 = [SHORT_TRAIT_NAMES[t] for t in PINNED_9_TRAITS]

    mat_d_stud, pv_d_stud, rlabels_d, badges_d_stud = extract_heatmap_arrays(
        df_d, "condition", "study_mean_delta_z", "study_wilcoxon_p"
    )
    mat_d_comp, pv_d_comp, _, badges_d_comp = extract_heatmap_arrays(
        df_d, "condition", "comparison_mean_delta_z", "comparison_wilcoxon_p"
    )
    mat_g_stud, pv_g_stud, rlabels_g, badges_g_stud = extract_heatmap_arrays(
        df_g, "condition_group", "study_mean_delta_z", "study_wilcoxon_p"
    )
    mat_g_comp, pv_g_comp, _, badges_g_comp = extract_heatmap_arrays(
        df_g, "condition_group", "comparison_mean_delta_z", "comparison_wilcoxon_p"
    )

    diseases, n_cells = list(df_d["condition"].unique()), mat_d_stud.size
    written: list[Path] = []

    with matplotlib.rc_context(STYLE):
        # 1. Standalone Figure 3 (Equal-weight study-mean Delta-z scatter across 314 of 342 traits)
        fig, ax = plt.subplots(figsize=(7.8, 5.4))
        draw_slide40_scatter(ax, s342, x_col="study_mean_delta_z")
        ax.set_title(
            "Cellulose Breakdown Is the Largest Decrease Across 314 Active Microbial Traits",
            fontsize=10.4,
            fontweight="bold",
            color=INK,
            loc="left",
            pad=10,
        )
        stem1 = figs_out / "fig_slide40_trait_shift_landscape"
        save_all_formats(fig, stem1)
        for ext in (".png", ".pdf", ".svg"):
            shutil.copy2(
                stem1.with_suffix(ext),
                (figs_out / "fig3_slide40_trait_shift_landscape").with_suffix(ext),
            )
        written.append((figs_out / "fig3_slide40_trait_shift_landscape").with_suffix(".png"))

        # 2. Companion Two-Panel Slide 39 + Slide 40 figure on M=342
        fig = plt.figure(figsize=(12.4, 5.5))
        gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.40], wspace=0.35)
        ax_a = fig.add_subplot(gs[0, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        draw_slide39_forest(ax_a, s342)
        draw_slide40_scatter(ax_b, s342, x_col="study_mean_delta_z")
        ax_a.set_title(
            "A  Pinned 9 headline traits (study vs. comparison \u0394z)",
            loc="left",
            fontweight="bold",
            fontsize=9.8,
            color=INK,
            pad=10,
        )
        ax_b.set_title(
            "B  Study-mean shift vs. study-vote share (314 of 342 traits)",
            loc="left",
            fontweight="bold",
            fontsize=9.8,
            color=INK,
            pad=10,
        )
        stem2 = figs_out / "fig_slides39_40_top_shifts_and_landscape"
        save_all_formats(fig, stem2)
        written.append(stem2.with_suffix(".png"))

        # 3. Standalone Fig. 5A (individual diseases, study-mean primary)
        height, _, _ = _panel_a_layout(len(diseases), 4.3, [1.0], 0, 0)
        fig, ax = plt.subplots(figsize=(9.2, height))
        fig.subplots_adjust(right=0.88)
        draw_heatmap_panel(
            ax,
            mat_d_stud,
            pv_d_stud,
            rlabels_d,
            col_labels_9,
            vmin=-1.1,
            vmax=1.1,
            fmt="+.2f",
            cbar_label=(
                "Equal-weight study-mean paired shift in stool, \u0394z "
                f"(inc \u2212 dec; * nominal study Wilcoxon p \u2264 0.05 across {n_cells} cells)"
            ),
            right_badges=badges_d_stud,
            right_header="Pattern\nmatch",
            split_col=4,
        )
        ax.set_title(
            selection.standalone_title(diseases),
            loc="left",
            fontweight="bold",
            fontsize=9.6,
            color=INK,
            pad=28 if selection.is_archived else 34,
        )
        stem3 = figs_out / (
            "fig_slide43_stool_7diseases_heatmap"
            if selection.is_archived
            else f"fig_slide43_stool_diseases_heatmap{selection.suffix}"
        )
        save_all_formats(fig, stem3)
        written.append(stem3.with_suffix(".png"))

        # 4. Standalone Fig. 5B (6 broad categories, study-mean primary)
        fig, ax = plt.subplots(figsize=(9.2, 4.0))
        fig.subplots_adjust(right=0.88)
        draw_heatmap_panel(
            ax,
            mat_g_stud,
            pv_g_stud,
            rlabels_g,
            col_labels_9,
            vmin=-1.1,
            vmax=1.1,
            fmt="+.2f",
            cbar_label=(
                "Equal-weight study-mean paired shift in stool, \u0394z "
                "(inc \u2212 dec; * nominal study Wilcoxon p \u2264 0.05 across 54 cells)"
            ),
            right_badges=badges_g_stud,
            right_header="Pattern\nmatch",
            split_col=4,
        )
        ax.set_title(
            "Broad Clinical Stool Categories Share the Nine-Trait Shift Pattern "
            "(Equal-Weight Study Means, 548-Study Corpus)",
            loc="left",
            fontweight="bold",
            fontsize=9.6,
            color=INK,
            pad=28,
        )
        stem4 = figs_out / "fig_slide44_stool_6groups_heatmap"
        save_all_formats(fig, stem4)
        written.append(stem4.with_suffix(".png"))

        # 5. Primary Figure 5: Combined Multi-Scale Stool Figure (5A + 5B)
        # The archived layout leaves no gap between a color bar caption and the title below it.
        height, gap = (8.2, 0.46) if selection.is_archived else (9.0, 0.60)
        height, ratios, gap = _panel_a_layout(len(diseases), height, [1.12, 1.0], gap, 0)
        fig = plt.figure(figsize=(9.8, height))
        gs = fig.add_gridspec(2, 1, height_ratios=ratios, hspace=gap)
        ax_top = fig.add_subplot(gs[0, 0])
        ax_bot = fig.add_subplot(gs[1, 0])
        fig.subplots_adjust(right=0.88)

        draw_heatmap_panel(
            ax_top,
            mat_d_stud,
            pv_d_stud,
            rlabels_d,
            col_labels_9,
            vmin=-1.1,
            vmax=1.1,
            fmt="+.2f",
            cbar_label=(
                "Equal-weight study-mean paired shift in stool, \u0394z "
                f"(inc \u2212 dec; * nominal study Wilcoxon p \u2264 0.05, {n_cells} cells)"
            ),
            right_badges=badges_d_stud,
            right_header="Pattern\nmatch",
            split_col=4,
        )
        ax_top.set_title(
            selection.panel_title(diseases),
            loc="left",
            fontweight="bold",
            fontsize=9.6,
            color=INK,
            pad=26,
        )

        draw_heatmap_panel(
            ax_bot,
            mat_g_stud,
            pv_g_stud,
            rlabels_g,
            col_labels_9,
            vmin=-1.1,
            vmax=1.1,
            fmt="+.2f",
            cbar_label=(
                "Equal-weight study-mean paired shift in stool, \u0394z "
                "(inc \u2212 dec; * nominal study Wilcoxon p \u2264 0.05, 54 cells)"
            ),
            right_badges=badges_g_stud,
            right_header="Pattern\nmatch",
            split_col=4,
        )
        ax_bot.set_title(
            "B  Broad clinical stool categories "
            "(6 largest condition groups in 548-study corpus; equal-weight study means)",
            loc="left",
            fontweight="bold",
            fontsize=9.6,
            color=INK,
            pad=26,
        )
        stem5 = figs_out / f"fig_slides43_44_stool_multiscale_heatmaps{selection.suffix}"
        save_all_formats(fig, stem5)
        fig5_stem = figs_out / f"fig5_slides43_44_stool_multiscale_heatmaps{selection.suffix}"
        for ext in (".png", ".pdf", ".svg"):
            shutil.copy2(stem5.with_suffix(ext), fig5_stem.with_suffix(ext))
        written.append(fig5_stem.with_suffix(".png"))

        # 6. Figure S4: Comparison-Weighted Sensitivity Supplement (3-panel stacked layout)
        height, gap = (13.8, 0.50) if selection.is_archived else (15.0, 0.62)
        height, ratios, gap = _panel_a_layout(len(diseases), height, [1.32, 1.08, 0.98], gap, 1)
        fig = plt.figure(figsize=(9.8, height))
        gs = fig.add_gridspec(3, 1, height_ratios=ratios, hspace=gap)
        ax_s1 = fig.add_subplot(gs[0, 0])
        ax_s2 = fig.add_subplot(gs[1, 0])
        ax_s3 = fig.add_subplot(gs[2, 0])
        fig.subplots_adjust(right=0.88)

        draw_slide40_scatter(ax_s1, s342, x_col="experiment_mean_delta_z")
        ax_s1.set_title(
            "A  Comparison-weighted trait shift landscape across 935 comparisons "
            "(314 of 342 traits; r = 0.77)",
            loc="left",
            fontweight="bold",
            fontsize=9.6,
            color=INK,
            pad=10,
        )

        draw_heatmap_panel(
            ax_s2,
            mat_d_comp,
            pv_d_comp,
            rlabels_d,
            col_labels_9,
            vmin=-1.1,
            vmax=1.1,
            fmt="+.2f",
            cbar_label=(
                "Comparison-weighted mean paired shift in stool, \u0394z "
                f"(* nominal comparison Wilcoxon p \u2264 0.05, {n_cells} cells)"
            ),
            right_badges=badges_d_comp,
            right_header="Pattern\nmatch",
            split_col=4,
        )
        ax_s2.set_title(
            selection.sensitivity_title(diseases),
            loc="left",
            fontweight="bold",
            fontsize=9.6,
            color=INK,
            pad=26,
        )

        draw_heatmap_panel(
            ax_s3,
            mat_g_comp,
            pv_g_comp,
            rlabels_g,
            col_labels_9,
            vmin=-1.1,
            vmax=1.1,
            fmt="+.2f",
            cbar_label=(
                "Comparison-weighted mean paired shift in stool, \u0394z "
                "(* nominal comparison Wilcoxon p \u2264 0.05, 54 cells)"
            ),
            right_badges=badges_g_comp,
            right_header="Pattern\nmatch",
            split_col=4,
        )
        ax_s3.set_title(
            "C  Comparison-weighted sensitivity for the 6 broad clinical stool categories "
            "(1 vote per comparison)",
            loc="left",
            fontweight="bold",
            fontsize=9.6,
            color=INK,
            pad=26,
        )
        stem6 = figs_out / f"fig_slides40_43_44_methodological_sensitivity{selection.suffix}"
        save_all_formats(fig, stem6)
        for ext in (".png", ".pdf", ".svg"):
            shutil.copy2(
                stem6.with_suffix(ext),
                (figs_out / f"figS4_methodological_sensitivity{selection.suffix}").with_suffix(ext),
            )
        written.append(
            (figs_out / f"figS4_methodological_sensitivity{selection.suffix}").with_suffix(".png")
        )

    return written


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--core-run",
        type=Path,
        required=True,
        help="Verified 548-study Tier 1+2 phenotype core run directory.",
    )
    parser.add_argument(
        "--landscape-summary",
        type=Path,
        default=DEFAULT_ARCHIVE_DIR / "slide40_342_union_traits_summary.tsv",
        help="342-trait facultative_union_v1 summary TSV for Figure 3 and Figure S4A.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Output root directory (writes figures/ and tables/ subdirectories).",
    )
    parser.add_argument(
        "--panel-a-rule",
        type=parse_panel_a_rule,
        default="min-comparisons:17",
        metavar="RULE",
        help=(
            "Conditions shown in Figure 5A and S4B: min-comparisons:N or min-studies:N stool "
            "comparisons or unique stool studies (default: min-comparisons:17)."
        ),
    )
    parser.add_argument(
        "--panel-a-labels",
        choices=("recorded", "harmonized"),
        help=(
            "Condition names in Figure 5A and S4B: as recorded by BugSigDB, or the paired strata "
            "of methods/condition_harmonization.md (default: recorded for min-comparisons:17, "
            "harmonized for every other rule)."
        ),
    )
    args = parser.parse_args()
    paths = build_all_figures(
        args.core_run,
        args.landscape_summary,
        args.output_dir,
        panel_a_selection(args.panel_a_rule, args.panel_a_labels),
    )
    print("Generated P2 (M=342, study-mean primary, 9-trait) figures:")
    for p in paths:
        print(" ", p)


if __name__ == "__main__":
    main()
