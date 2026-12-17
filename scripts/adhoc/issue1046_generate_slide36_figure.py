"""Generate manuscript Figure S5 and backing TSV tables (#1046).

Produces the supplementary rank-stratified study-recurrence strip plot
corresponding to NCASM Fall 2026 Slide 36 ("Taxa Without Trait Labels Are
Reported in Only a Few Studies") from the 548-study Tier 1+2 case-control
taxa-coverage tables under phenotype strain rollup (3,221 unique reported
BugSigDB taxa; deterministic jitter seed 20261116, all 3,221 taxa drawn
without thinning). Wording follows methods/biological_interpretation.md (#179).
"""

from __future__ import annotations

import argparse
import io
from pathlib import Path
from typing import Any

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from issue1047_cohort_enrichment_ledger import verified_bytes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.typing import RcKeyType

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_COVERAGE_DIR = (
    REPO_ROOT
    / "trait-visualization"
    / "trait-profile-investigation"
    / "taxa-coverage-tier1-2-subject-controls"
)

# Harmonized palette matching issue1046_generate_manuscript_ncasm_figures.py & NCASM Slide 36
RED_MAIN = "#B24D3C"
RED_DARK = "#8C3D2E"
GRAY_DOT = "#7B766D"
GRAY_DARK = "#4E4B45"
INK = "#212529"
SUBINK = "#495057"
MUTED = "#6C757D"
GRID_GREY = "#E9ECEF"
ROW_RULE = "#EDF0F2"

STYLE: dict[RcKeyType, Any] = {
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.labelsize": 9.0,
    "axes.titlesize": 10.5,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.75,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
}

RANKS_TOP_TO_BOTTOM = ["phylum", "class", "order", "family", "genus", "species"]
RANK_LABELS = {
    "phylum": "Phylum",
    "class": "Class",
    "order": "Order",
    "family": "Family",
    "genus": "Genus",
    "species": "Species",
}


def save_all_formats(fig: Figure, out_stem: Path) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_stem.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(out_stem.with_suffix(".svg"), bbox_inches="tight", facecolor="white")


def compute_jittered_coordinates(
    df: pd.DataFrame,
    seed: int = 20261116,
) -> pd.DataFrame:
    """Assign deterministic log10 x-coordinates (jittered only within tied integer
    bins so adjacent study counts never touch) and stratified y-coordinates for the
    labeled (upper) and unlabeled (lower) horizontal strips of each rank.
    """
    rng = np.random.default_rng(seed)
    out = df.copy()
    x_plot = np.zeros(len(out), dtype=float)
    y_plot = np.zeros(len(out), dtype=float)

    strip_gap = 0.055
    strip_height = 0.285

    for r_idx, rank in enumerate(RANKS_TOP_TO_BOTTOM):
        for has_tr in (True, False):
            mask = (out["taxonomic_rank"] == rank) & (out["has_traits"] == has_tr)
            sub_indices = np.flatnonzero(mask.to_numpy())
            if len(sub_indices) == 0:
                continue

            # Sort deterministically by taxon_id before drawing jitter
            sub_df = out.iloc[sub_indices].sort_values("taxon_id")
            sorted_idx = sub_df.index.to_numpy()
            counts = sub_df["study_count"].to_numpy(dtype=int)

            # Vertical strip: labeled sits above rank center (smaller y when y-axis inverted),
            # unlabeled sits below rank center (larger y when y-axis inverted).
            y_low, y_high = (
                (r_idx - strip_gap - strip_height, r_idx - strip_gap)
                if has_tr
                else (r_idx + strip_gap, r_idx + strip_gap + strip_height)
            )

            # Group by exact integer study_count so singletons in high-count bins stay exact
            for k_val in np.unique(counts):
                bin_pos = sorted_idx[counts == k_val]
                n_bin = len(bin_pos)
                base_x = np.log10(float(k_val))
                if n_bin == 1:
                    x_plot[bin_pos] = base_x
                    y_plot[bin_pos] = 0.5 * (y_low + y_high)
                else:
                    # Cap horizontal half-width so integer bins remain visually distinct
                    step_right = np.log10(float(k_val + 1)) - base_x
                    half_w = min(0.038, 0.28 * step_right)
                    x_plot[bin_pos] = base_x + rng.uniform(-half_w, half_w, size=n_bin)
                    y_plot[bin_pos] = rng.uniform(y_low, y_high, size=n_bin)

    out["x_log10"] = x_plot
    out["y_strip"] = y_plot
    return out


def build_summary_tables(
    details_df: pd.DataFrame,
    top_zero_df: pd.DataFrame,
    tables_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    tables_dir.mkdir(parents=True, exist_ok=True)

    # 1. Enriched 3,221-taxon backing table
    diag_cols = [
        "taxon_id",
        "taxonomy_group",
        "taxonomy_status",
        "diagnosis_category",
        "suggested_remediation",
    ]
    merged_taxa = details_df.merge(top_zero_df[diag_cols], on="taxon_id", how="left")
    merged_taxa.to_csv(tables_dir / "slide36_3221_taxa_study_recurrence.tsv", sep="\t", index=False)

    # 2. Rank-by-rank summary matching Slide 36 + extended distribution stats
    summary_rows = []
    for rank in [*RANKS_TOP_TO_BOTTOM, "all_ranks"]:
        sub_r = (
            details_df if rank == "all_ranks" else details_df[details_df["taxonomic_rank"] == rank]
        )
        for has_tr, status_label in ((True, "has_trait_labels"), (False, "no_trait_labels")):
            sub = sub_r[sub_r["has_traits"] == has_tr]
            n_taxa = len(sub)
            n_in_1 = int((sub["study_count"] == 1).sum())
            n_in_le2 = int((sub["study_count"] <= 2).sum())
            pct_in_1 = 100.0 * n_in_1 / n_taxa if n_taxa else 0.0
            pct_in_le2 = 100.0 * n_in_le2 / n_taxa if n_taxa else 0.0
            top_row = sub.sort_values(["study_count", "profile_count"], ascending=False).iloc[0]
            summary_rows.append(
                {
                    "taxonomic_rank": "All ranks" if rank == "all_ranks" else RANK_LABELS[rank],
                    "trait_label_status": status_label,
                    "n_unique_taxa": n_taxa,
                    "n_in_1_study": n_in_1,
                    "pct_in_1_study": round(pct_in_1, 2),
                    "slide36_rounded_pct_in_1_study": round(pct_in_1),
                    "n_in_le_2_studies": n_in_le2,
                    "pct_in_le_2_studies": round(pct_in_le2, 2),
                    "median_studies": float(sub["study_count"].median()),
                    "q1_studies": float(sub["study_count"].quantile(0.25)),
                    "q3_studies": float(sub["study_count"].quantile(0.75)),
                    "max_studies": int(top_row["study_count"]),
                    "most_reported_taxon_id": str(top_row["taxon_id"]),
                    "most_reported_taxon_name": str(top_row["taxon_name"]),
                    "total_signature_occurrences": int(sub["signature_occurrences"].sum()),
                }
            )
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(tables_dir / "slide36_rank_singleton_summary.tsv", sep="\t", index=False)
    return merged_taxa, summary_df


def generate_slide36_figure(
    cov_dir: Path,
    out_root: Path,
    *,
    trait_count_label: int = 344,
) -> list[Path]:
    plt.switch_backend("Agg")
    if trait_count_label not in {342, 344}:
        raise ValueError("Expected 344 historical or 342 union traits")
    # The fixed annotations and axes belong to the published 3,221 taxa.
    details = verified_bytes(
        cov_dir / "taxa_kgmicrobe_coverage_details.tsv",
        # pragma: allowlist nextline secret
        "77d3353417ed23ba4dddbe39f30f827541f6a68a57a497ff7c88a5f3c7871171",
    )
    diagnostics = verified_bytes(
        cov_dir / "top_zero_trait_bugsigdb_taxa.tsv",
        # pragma: allowlist nextline secret
        "78605da65ad7df5b2fb59e9697a51af5015b10092e08a088255a3a4771f7aceb",
    )
    details_df = pd.read_csv(io.BytesIO(details), sep="\t")
    top_zero_df = pd.read_csv(io.BytesIO(diagnostics), sep="\t")

    tables_dir = out_root / "tables"
    figs_dir = out_root / "figures"
    merged_taxa, summary_df = build_summary_tables(details_df, top_zero_df, tables_dir)
    with matplotlib.rc_context(STYLE):
        fig = recurrence_figure(merged_taxa, summary_df, trait_count_label)
        stem_ncasm = figs_dir / "fig_slide36_unlabeled_taxa_study_recurrence"
        stem_supp = figs_dir / "figS5_slide36_unlabeled_taxa_study_recurrence"
        save_all_formats(fig, stem_ncasm)
        save_all_formats(fig, stem_supp)
        plt.close(fig)
    return [
        stem.with_suffix(ext)
        for stem in (stem_ncasm, stem_supp)
        for ext in (".png", ".pdf", ".svg")
    ]


def recurrence_figure(
    merged_taxa: pd.DataFrame, summary_df: pd.DataFrame, trait_count_label: int
) -> Figure:
    """Render the recurrence data using the same jitter in both print editions."""
    details_df = merged_taxa
    plot_df = compute_jittered_coordinates(merged_taxa)

    # Overall headline stats verified directly from table
    lab_all = details_df[details_df["has_traits"]]
    unlab_all = details_df[~details_df["has_traits"]]
    pct_unlab_1 = 100.0 * (unlab_all["study_count"] == 1).mean()
    pct_unlab_2 = 100.0 * (unlab_all["study_count"] <= 2).mean()
    pct_lab_1 = 100.0 * (lab_all["study_count"] == 1).mean()
    pct_lab_2 = 100.0 * (lab_all["study_count"] <= 2).mean()
    tot_occ = int(details_df["signature_occurrences"].sum())
    lab_occ = int(lab_all["signature_occurrences"].sum())
    pct_occ_lab = 100.0 * lab_occ / tot_occ

    with matplotlib.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(9.5, 6.0))
        fig.subplots_adjust(left=0.22, right=0.87, top=0.77, bottom=0.14)

        # Log10 ticks matching Slide 36: 1, 2, 5, 10, 20, 50, 100
        tick_vals = [1, 2, 5, 10, 20, 50, 100]
        tick_logs = [np.log10(v) for v in tick_vals]

        for tl in tick_logs:
            ax.axvline(tl, color=GRID_GREY, linewidth=0.65, zorder=0)

        for r_idx in range(len(RANKS_TOP_TO_BOTTOM) - 1):
            ax.axhline(r_idx + 0.5, color=ROW_RULE, linewidth=0.85, zorder=0)

        # Plot labeled taxa (filled warm-gray dots)
        sub_lab = plot_df[plot_df["has_traits"]]
        ax.scatter(
            sub_lab["x_log10"],
            sub_lab["y_strip"],
            s=14,
            facecolors=GRAY_DOT,
            edgecolors=GRAY_DARK,
            linewidths=0.35,
            alpha=0.82,
            zorder=3,
        )

        # Plot unlabeled taxa (open brick-red circles)
        sub_unlab = plot_df[~plot_df["has_traits"]]
        ax.scatter(
            sub_unlab["x_log10"],
            sub_unlab["y_strip"],
            s=19,
            facecolors="none",
            edgecolors=RED_MAIN,
            linewidths=0.85,
            alpha=0.88,
            zorder=4,
        )

        # Axes limits and formatting (Phylum at top y=0, Species at bottom y=5)
        x_min, x_max = -0.10, np.log10(175.0)
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(len(RANKS_TOP_TO_BOTTOM) - 0.48, -0.52)
        ax.set_xticks(tick_logs)
        ax.set_xticklabels([str(v) for v in tick_vals], fontsize=8.5, color=INK)
        ax.set_yticks([])
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#ADB5BD")
        ax.set_xlabel(
            "Number of case\u2013control studies reporting the taxon "
            "(log\u2081\u2080 scale; 548 studies total)",
            color=INK,
            labelpad=7,
        )

        # Column headers for left ('Rank', 'Taxa') and right ('In 1 study') tabular margins
        y_hdr = -0.58
        ax.text(
            -0.265,
            y_hdr,
            "Rank",
            transform=ax.get_yaxis_transform(),
            ha="left",
            va="bottom",
            fontsize=8.4,
            fontweight="bold",
            color=INK,
            clip_on=False,
        )
        ax.text(
            -0.035,
            y_hdr,
            "Taxa",
            transform=ax.get_yaxis_transform(),
            ha="right",
            va="bottom",
            fontsize=8.4,
            fontweight="bold",
            color=INK,
            clip_on=False,
        )
        ax.text(
            1.115,
            y_hdr,
            "In 1 study",
            transform=ax.get_yaxis_transform(),
            ha="right",
            va="bottom",
            fontsize=8.4,
            fontweight="bold",
            color=INK,
            clip_on=False,
        )

        # Per-rank margin labels (exact Slide 36 values)
        y_off_lab = -0.185
        y_off_unlab = +0.195
        for r_idx, rank in enumerate(RANKS_TOP_TO_BOTTOM):
            r_name = RANK_LABELS[rank]
            row_lab = summary_df[
                (summary_df["taxonomic_rank"] == r_name)
                & (summary_df["trait_label_status"] == "has_trait_labels")
            ].iloc[0]
            row_unlab = summary_df[
                (summary_df["taxonomic_rank"] == r_name)
                & (summary_df["trait_label_status"] == "no_trait_labels")
            ].iloc[0]

            # Rank title
            ax.text(
                -0.265,
                r_idx,
                r_name,
                transform=ax.get_yaxis_transform(),
                ha="left",
                va="center",
                fontsize=8.8,
                fontweight="bold",
                color=INK,
                clip_on=False,
            )

            # Left 'Taxa' counts (gray above, red below)
            ax.text(
                -0.035,
                r_idx + y_off_lab,
                f"{int(row_lab['n_unique_taxa']):,}",
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="center",
                fontsize=8.3,
                color=GRAY_DARK,
                fontweight="bold",
                clip_on=False,
            )
            ax.text(
                -0.035,
                r_idx + y_off_unlab,
                f"{int(row_unlab['n_unique_taxa']):,}",
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="center",
                fontsize=8.3,
                color=RED_MAIN,
                fontweight="bold",
                clip_on=False,
            )

            # Right 'In 1 study' percentages (gray above, red below)
            ax.text(
                1.115,
                r_idx + y_off_lab,
                f"{int(row_lab['slide36_rounded_pct_in_1_study'])}%",
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="center",
                fontsize=8.3,
                color=GRAY_DARK,
                clip_on=False,
            )
            ax.text(
                1.115,
                r_idx + y_off_unlab,
                f"{int(row_unlab['slide36_rounded_pct_in_1_study'])}%",
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="center",
                fontsize=8.3,
                color=RED_MAIN,
                fontweight="bold",
                clip_on=False,
            )

        # Callouts placed strictly inside empty horizontal lanes so zero dots are crossed
        idx_taxa = plot_df.set_index("taxon_id")
        callouts = [
            (
                "Oscillospiraceae\n(23 studies; unlinked TaxID 541000)",
                (np.log10(23), idx_taxa.at["NCBITaxon:541000", "y_strip"]),
                (np.log10(31), 3.22),
                "left",
                RED_DARK,
            ),
            (
                "Prevotella (141 studies;\nmost-reported taxon)",
                (np.log10(141), idx_taxa.at["NCBITaxon:838", "y_strip"]),
                (np.log10(126), 4.24),
                "right",
                GRAY_DARK,
            ),
            (
                "Escherichia/Shigella sp.\n(38 studies; 16S slash bin)",
                (np.log10(38), idx_taxa.at["NCBITaxon:1940338", "y_strip"]),
                (np.log10(52), 5.20),
                "left",
                RED_DARK,
            ),
        ]
        for label_txt, xy_pt, txt_pt, ha_align, col in callouts:
            ax.annotate(
                label_txt,
                xy=xy_pt,
                xytext=txt_pt,
                ha=ha_align,
                va="center",
                fontsize=7.3,
                color=col,
                arrowprops={
                    "arrowstyle": "-",
                    "color": col,
                    "lw": 0.75,
                    "alpha": 0.85,
                    "shrinkA": 2,
                    "shrinkB": 3,
                },
                zorder=6,
            )

        # Title & subtitle with vertical breathing room above plot & legend bar
        fig.text(
            0.055,
            0.955,
            "Taxa Without Trait Labels Are Reported in Only a Few Studies",
            fontsize=11.5,
            fontweight="bold",
            color=INK,
            ha="left",
            va="top",
        )
        fig.text(
            0.055,
            0.913,
            (
                "Across 3,221 unique taxa in 548 curated case\u2013control studies "
                f"(phenotype rollup, {trait_count_label} biological traits), "
                f"{pct_unlab_1:.0f}% of unlabeled taxa appear in 1 study "
                f"({pct_unlab_2:.0f}% in \u22642)\n"
                f"versus {pct_lab_1:.0f}% of trait-labeled taxa ({pct_lab_2:.0f}% in \u22642); "
                f"{pct_occ_lab:.1f}% ({lab_occ:,}/{tot_occ:,}) of all reported taxon mentions "
                "carry trait labels."
            ),
            fontsize=8.1,
            color=SUBINK,
            ha="left",
            va="top",
        )

        # Horizontal legend strip above the plot
        legend_handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="none",
                markersize=6.0,
                markerfacecolor=GRAY_DOT,
                markeredgecolor=GRAY_DARK,
                markeredgewidth=0.5,
                label=(
                    f"Has \u22651 trait label (2,363 taxa; {pct_lab_1:.0f}% in 1 study, median 2)"
                ),
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="none",
                markersize=6.3,
                markerfacecolor="none",
                markeredgecolor=RED_MAIN,
                markeredgewidth=1.1,
                label=f"No trait labels (858 taxa; {pct_unlab_1:.0f}% in 1 study, median 1)",
            ),
        ]
        fig.legend(
            handles=legend_handles,
            loc="upper left",
            bbox_to_anchor=(0.055, 0.848),
            ncol=2,
            frameon=True,
            facecolor="#F8F9FA",
            edgecolor="#DEE2E6",
            fontsize=7.6,
            columnspacing=1.6,
            handletextpad=0.5,
        )

        return fig


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--coverage-dir",
        type=Path,
        default=DEFAULT_COVERAGE_DIR,
        help=(
            "Directory containing taxa_kgmicrobe_coverage_details.tsv "
            "and top_zero_trait_bugsigdb_taxa.tsv."
        ),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Output root directory (writes figures/ and tables/ subdirectories).",
    )
    parser.add_argument(
        "--trait-count-label",
        type=int,
        default=344,
        help="Biological trait count printed in the subtitle (344 pre-union original; 342 union).",
    )
    args = parser.parse_args()
    written = generate_slide36_figure(
        args.coverage_dir,
        args.output_dir,
        trait_count_label=args.trait_count_label,
    )
    print("Generated Slide 36 supplementary figure files:")
    for p in written:
        print(" ", p)


if __name__ == "__main__":
    main()
