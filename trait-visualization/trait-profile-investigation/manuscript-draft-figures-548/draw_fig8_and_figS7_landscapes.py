#!/usr/bin/env python3
"""Draw Manuscript Figures 8A, 8B, and S7 from the committed 342-trait table (#2976, #3003).

Reads ``tables/fig8_trait_shift_vs_ora_342_traits.tsv`` (verified by SHA-256 and built by
``build_fig8_ora_table.py``, #3006) and renders all three panels at 7.0 in width so that at
6.5 in placed width every text element is >= 6.0 pt and every stroke is >= 0.50 pt, with no
in-artwork suptitle or bottom footnote and unified pooled-set + other-labeled-traits
highlighting (#3003, #3007, #3008):

* ``figures/fig8a_paired_trait_shift_landscape.{png,pdf,svg}`` — Main Figure 8A:
  equal-weight study-mean paired shift (Delta-z) vs. non-tied studies shifting up (%).
* ``figures/fig8b_paired_shift_vs_ora_direction.{png,pdf,svg}`` — Main Figure 8B:
  equal-weight study-mean paired shift (Delta-z) vs. ORA-enriched lists increased in
  disease (%).
* ``figures/figS7_ora_direction_landscape.{png,pdf,svg}`` — Supplementary Figure S7
  (single-panel): equal-weight study-mean binary ORA call difference (Delta-ORA) vs.
  non-tied studies favoring increased signatures (%).
"""

from __future__ import annotations

import argparse
import hashlib
import io
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np
import pandas as pd
from _figure_utils import (
    FIG_W_IN,
    PLACED_WIDTH_IN,
    PNG_DPI,
    PlacedLegibilityReport,
    save_figure,
    verify_placed_legibility,
)
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.typing import RcKeyType
from scipy.stats import pearsonr

HERE = Path(__file__).resolve().parent
DEFAULT_TABLES_DIR = HERE / "tables"
DEFAULT_OUTPUT_DIR = HERE / "figures"

TRAIT_TSV_NAME = "fig8_trait_shift_vs_ora_342_traits.tsv"
# pragma: allowlist nextline secret
TRAIT_TSV_SHA256 = "e93272d3efc1c1956ab7218e6b3152aad9f66c43ce7a634ae5f280014514a30c"

FIG8A_STEM = "fig8a_paired_trait_shift_landscape"
FIG8B_STEM = "fig8b_paired_shift_vs_ora_direction"
FIGS7_STEM = "figS7_ora_direction_landscape"

RED_MAIN = "#B24D3C"
RED_DARK = "#8C3D2E"
BLUE_MAIN = "#244D75"
BLUE_DARK = "#183654"
REF_FILL = "#6C757D"
REF_EDGE = "#343A40"
BH_GOLD = "#B45309"
INK = "#212529"
SUBINK = "#495057"
DOT_GREY = "#AEB6BF"
GRID_GREY = "#E2E8F0"

# Pooled set: the nine traits with study-mean BY q <= 0.05 in Analysis A (#3003).
POOLED_INC_IDS: tuple[str, ...] = (
    "METPO:1000608",
    "METPO:2000103|pathways:arsenate_reduction",
    "METPO:2000103|GO:0046274",
    "METPO:1000602",
)
POOLED_DEC_IDS: tuple[str, ...] = (
    "METPO:1000447",
    "METPO:1000845",
    "METPO:1000474",
    "METPO:2000103|GO:0030245",
    "METPO:2000103|GO:0045493",
)
OTHER_LABELED_IDS: tuple[str, ...] = (
    "METPO:1000603",
    "METPO:2000103|pathways:thiosulfate_oxidation",
    "METPO:1000623",
    "METPO:1000668",
    "METPO:1002005",
)
ORA_BH_EXTRA_ID = "METPO:1000883"


def check_pooled_traits(df: pd.DataFrame) -> None:
    """Refuse a table whose BY q <= 0.05 traits or shift signs differ from the pooled nine."""
    passing = df.loc[df["study_t_q_by"] <= 0.05].set_index("trait")
    expected_inc = set(POOLED_INC_IDS)
    expected_dec = set(POOLED_DEC_IDS)
    if len(passing) != len(POOLED_INC_IDS) + len(POOLED_DEC_IDS) or set(passing.index) != (
        expected_inc | expected_dec
    ):
        raise ValueError(
            "Traits with study-mean BY q <= 0.05 differ from POOLED_INC_IDS + POOLED_DEC_IDS"
        )
    inc_signs = np.sign(passing.loc[list(POOLED_INC_IDS), "study_mean_delta_z"]).tolist()
    dec_signs = np.sign(passing.loc[list(POOLED_DEC_IDS), "study_mean_delta_z"]).tolist()
    if inc_signs != [1.0] * len(POOLED_INC_IDS) or dec_signs != [-1.0] * len(POOLED_DEC_IDS):
        raise ValueError(
            "Shift directions in study_mean_delta_z differ from POOLED_INC_IDS / POOLED_DEC_IDS"
        )


def load_verified_table(tables_dir: Path) -> pd.DataFrame:
    path = tables_dir / TRAIT_TSV_NAME
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != TRAIT_TSV_SHA256:
        raise ValueError(f"SHA-256 mismatch for {path}: expected {TRAIT_TSV_SHA256}, got {digest}")
    df = pd.read_csv(io.BytesIO(raw), sep="\t")
    if len(df) != 342:
        raise ValueError(f"Expected 342 traits in {TRAIT_TSV_NAME}, got {len(df)}")
    check_pooled_traits(df)
    return df


def _base_style(salt: str) -> dict[RcKeyType, Any]:
    return {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.linewidth": 0.70,
        "xtick.major.width": 0.70,
        "ytick.major.width": 0.70,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": salt,
    }


def _trait_style(tid: str) -> tuple[str, str]:
    """Return ``(color, fontweight)`` matching the trait's highlight group (#3003)."""
    if tid in POOLED_INC_IDS:
        return RED_DARK, "bold"
    if tid in POOLED_DEC_IDS:
        return BLUE_DARK, "bold"
    if tid == ORA_BH_EXTRA_ID:
        return BH_GOLD, "bold"
    return SUBINK, "normal"


def _scatter_points(
    ax: Any,
    sub: pd.DataFrame,
    x_col: str,
    y_col: str,
    *,
    mark_ora_bh_extra: bool = False,
) -> None:
    highlight_set = set(POOLED_INC_IDS) | set(POOLED_DEC_IDS) | set(OTHER_LABELED_IDS)
    if mark_ora_bh_extra:
        highlight_set.add(ORA_BH_EXTRA_ID)

    bg = sub.loc[~sub["trait"].isin(highlight_set)]
    bg_dense = bg.loc[bg["n_reported_taxa_548"] > 10]
    bg_sparse = bg.loc[bg["n_reported_taxa_548"] <= 10]

    ax.axhline(50.0, color="#94A3B8", linestyle="--", linewidth=0.80, zorder=1)
    ax.axvline(0.0, color="#94A3B8", linestyle="--", linewidth=0.80, zorder=1)
    ax.grid(True, color=GRID_GREY, linewidth=0.62, zorder=0)

    ax.scatter(
        bg_dense[x_col],
        bg_dense[y_col],
        s=20,
        color=DOT_GREY,
        alpha=0.62,
        edgecolors="none",
        zorder=2,
    )
    ax.scatter(
        bg_sparse[x_col],
        bg_sparse[y_col],
        s=22,
        facecolors="white",
        edgecolors=DOT_GREY,
        linewidths=0.85,
        alpha=0.88,
        zorder=2,
    )

    if mark_ora_bh_extra and ORA_BH_EXTRA_ID in set(sub["trait"]):
        row_bh = sub.loc[sub["trait"] == ORA_BH_EXTRA_ID].to_dict("records")[0]
        ax.scatter(
            [float(row_bh[x_col])],
            [float(row_bh[y_col])],
            marker="D",
            s=40,
            facecolors="#F59E0B",
            edgecolors="#92400E",
            linewidths=0.95,
            zorder=5,
        )

    pooled_coords: list[tuple[float, float]] = []
    for ids, marker, col, edge in (
        (POOLED_INC_IDS, "^", RED_MAIN, RED_DARK),
        (POOLED_DEC_IDS, "v", BLUE_MAIN, BLUE_DARK),
    ):
        h_sub = sub.loc[sub["trait"].isin(ids)]
        for row in h_sub.to_dict("records"):
            sparse = int(row["n_reported_taxa_548"]) <= 10
            xv = float(row[x_col])
            yv = float(row[y_col])
            pooled_coords.append((xv, yv))
            ax.scatter(
                [xv],
                [yv],
                marker=marker,
                s=58,
                facecolors="white" if sparse else col,
                edgecolors=col if sparse else edge,
                linewidths=1.5 if sparse else 0.90,
                zorder=6,
            )

    # Draw other labeled circles; when a labeled circle sits within 3.5 pt of a pooled
    # triangle (Fermentation vs. Arsenate reduction in S7, #3007), draw it at higher z-order
    # with a thin white separating halo so both markers remain clearly visible.
    dpi = float(ax.figure.dpi)
    pooled_px = [tuple(ax.transData.transform(pt)) for pt in pooled_coords]
    other_df = sub.loc[sub["trait"].isin(OTHER_LABELED_IDS)]
    for row in other_df.to_dict("records"):
        sparse = int(row["n_reported_taxa_548"]) <= 10
        xv = float(row[x_col])
        yv = float(row[y_col])
        px_cur = ax.transData.transform((xv, yv))
        near_triangle = any(
            math.hypot(float(px_cur[0]) - float(tp[0]), float(px_cur[1]) - float(tp[1]))
            * 72.0
            / dpi
            < 3.5
            for tp in pooled_px
        )
        if near_triangle:
            ax.scatter(
                [xv],
                [yv],
                marker="o",
                s=34,
                facecolors="white",
                edgecolors="none",
                zorder=6.4,
            )
            ax.scatter(
                [xv],
                [yv],
                marker="o",
                s=22,
                facecolors="white" if sparse else REF_FILL,
                edgecolors=REF_EDGE,
                linewidths=0.95,
                zorder=6.6,
            )
        else:
            ax.scatter(
                [xv],
                [yv],
                marker="o",
                s=36,
                facecolors="white" if sparse else REF_FILL,
                edgecolors=REF_EDGE,
                linewidths=1.0,
                zorder=4,
            )


def _legend_handles(*, include_ora_bh: bool) -> list[Line2D]:
    n_inc = len(POOLED_INC_IDS)
    n_dec = len(POOLED_DEC_IDS)
    handles = [
        Line2D(
            [0],
            [0],
            marker="^",
            linestyle="none",
            markersize=7.0,
            markerfacecolor=RED_MAIN,
            markeredgecolor=RED_DARK,
            markeredgewidth=0.90,
            label=f"Passes Analysis A, higher in disease ({n_inc})",
        ),
        Line2D(
            [0],
            [0],
            marker="v",
            linestyle="none",
            markersize=7.0,
            markerfacecolor=BLUE_MAIN,
            markeredgecolor=BLUE_DARK,
            markeredgewidth=0.90,
            label=f"Passes Analysis A, lower in disease ({n_dec})",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markersize=5.8,
            markerfacecolor=REF_FILL,
            markeredgecolor=REF_EDGE,
            markeredgewidth=0.95,
            label="Other labeled traits",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markersize=6.0,
            markerfacecolor="white",
            markeredgecolor=INK,
            markeredgewidth=1.05,
            label="\u226410 reported carrier taxa",
        ),
    ]
    if include_ora_bh:
        handles.append(
            Line2D(
                [0],
                [0],
                marker="D",
                linestyle="none",
                markersize=6.0,
                markerfacecolor="#F59E0B",
                markeredgecolor="#92400E",
                markeredgewidth=0.95,
                label="Additional ORA BH q \u2264 0.05 trait",
            )
        )
    return handles


def _annotate_traits(
    ax: Any,
    indexed: pd.DataFrame,
    x_col: str,
    y_col: str,
    label_specs: dict[str, tuple[str, tuple[float, float, str]]],
) -> None:
    coords_by_trait: dict[str, dict[Any, Any]] = {
        str(rec["trait"]): rec for rec in indexed.reset_index().to_dict("records")
    }
    for tid, (txt, (tx, ty, ha)) in label_specs.items():
        col, weight = _trait_style(tid)
        x0 = float(coords_by_trait[tid][x_col])
        y0 = float(coords_by_trait[tid][y_col])
        ax.annotate(
            txt,
            xy=(x0, y0),
            xytext=(tx, ty),
            ha=ha,
            va="center",
            fontsize=6.85,
            fontweight=weight,
            color=col,
            arrowprops={
                "arrowstyle": "-",
                "color": col,
                "lw": 0.65,
                "alpha": 0.80,
                "shrinkA": 2,
                "shrinkB": 3,
            },
            zorder=7,
        )


def build_figure_8a(df: pd.DataFrame) -> tuple[Figure, PlacedLegibilityReport]:
    check_pooled_traits(df)
    sub = df.loc[df["sdz_active"] >= 50].copy()
    r_a = float(pearsonr(sub["study_mean_delta_z"], sub["sdz_pct_up"]).statistic)
    n_by = int((df["study_t_q_by"] <= 0.05).sum())
    n_bh = int((df["study_t_q_bh"] <= 0.05).sum())

    with mpl.rc_context(_base_style("mtp-fig8a-landscape-v4")):
        fig = Figure(figsize=(FIG_W_IN, 4.30), dpi=PNG_DPI)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.105, 0.235, 0.870, 0.675))
        ax.set_xlim(-0.495, 0.505)
        ax.set_ylim(33.5, 74.8)
        _scatter_points(ax, sub, "study_mean_delta_z", "sdz_pct_up", mark_ora_bh_extra=False)

        label_specs: dict[str, tuple[str, tuple[float, float, str]]] = {
            "METPO:2000103|GO:0046274": ("Lignin breakdown (6 taxa)", (0.035, 71.2, "left")),
            "METPO:2000103|pathways:thiosulfate_oxidation": (
                "Thiosulfate oxidation (9 taxa)",
                (-0.065, 65.8, "right"),
            ),
            "METPO:2000103|pathways:arsenate_reduction": (
                "Arsenate reduction",
                (0.285, 63.4, "left"),
            ),
            "METPO:1000608": ("Facultative (aerobe/anaer.)", (0.280, 56.2, "left")),
            "METPO:1000623": ("Moderately halophilic", (-0.070, 61.2, "right")),
            "METPO:1000602": ("Aerobic", (0.245, 52.4, "left")),
            "METPO:1000668": ("Coccus shaped", (0.215, 47.6, "left")),
            "METPO:1002005": ("Fermentation", (-0.165, 53.0, "right")),
            "METPO:1000447": ("High temp. optimum", (-0.255, 48.8, "right")),
            "METPO:1000845": ("Acetogenesis", (-0.270, 45.0, "right")),
            "METPO:2000103|GO:0045493": ("Xylan breakdown", (-0.285, 41.2, "right")),
            "METPO:2000103|GO:0030245": ("Cellulose breakdown", (-0.305, 36.2, "right")),
            "METPO:1000474": ("Low pH delta", (-0.085, 38.6, "left")),
            "METPO:1000603": ("Anaerobic", (-0.085, 35.1, "left")),
        }
        _annotate_traits(
            ax, sub.set_index("trait"), "study_mean_delta_z", "sdz_pct_up", label_specs
        )

        ax.set_xticks([-0.30, -0.15, 0.0, 0.15, 0.30, 0.45])
        ax.set_xticklabels(["\u22120.30", "\u22120.15", "0", "+0.15", "+0.30", "+0.45"])
        ax.set_yticks([40, 50, 60, 70])
        ax.set_yticklabels(["40%", "50%", "60%", "70%"])
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel(
            "Equal-weight study-mean paired trait shift across 548 studies, "
            "\u0394z (inc \u2212 dec)",
            fontsize=7.8,
            color=INK,
            labelpad=5,
        )
        ax.set_ylabel(
            "Non-tied studies shifting up (%)",
            fontsize=7.8,
            color=INK,
        )
        ax.set_title(
            "A   Paired shift against study votes (Analysis A: continuous \u0394z)",
            loc="left",
            fontsize=9.0,
            fontweight="bold",
            color="#000000",
            pad=8,
        )

        ax.text(
            0.022,
            0.962,
            (
                f"Pearson r = {r_a:.2f}\n"
                f"{len(sub)} of {len(df)} traits shifting in \u226550 studies\n"
                f"Calls: {n_by} at BY q \u2264 0.05 ({n_bh} at BH q \u2264 0.05)"
            ),
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=6.9,
            color=INK,
            linespacing=1.28,
            bbox={
                "boxstyle": "round,pad=0.34",
                "facecolor": "#F8F9FA",
                "edgecolor": "#CBD5E1",
                "lw": 0.65,
            },
            zorder=8,
        )

        leg = fig.legend(
            handles=_legend_handles(include_ora_bh=False),
            loc="lower center",
            bbox_to_anchor=(0.53, 0.016),
            ncol=2,
            frameon=True,
            facecolor="#F8F9FA",
            edgecolor="#CBD5E1",
            fontsize=7.0,
            handletextpad=0.45,
            columnspacing=1.6,
        )
        leg.get_frame().set_linewidth(0.65)

        report = verify_placed_legibility(fig, placed_width_in=PLACED_WIDTH_IN)
        return fig, report


def build_figure_8b(df: pd.DataFrame) -> tuple[Figure, PlacedLegibilityReport]:
    check_pooled_traits(df)
    sub = df.loc[df["ora_total_lists"] >= 10].copy()
    n_sub = len(sub)
    n_total = len(df)
    r_c = float(pearsonr(sub["study_mean_delta_z"], sub["ora_pct_inc_lists"]).statistic)
    same_sign = int(
        (
            np.sign(sub["study_mean_delta_z"])
            == np.sign(sub["ora_inc_lists"] - sub["ora_dec_lists"])
        ).sum()
    )
    by_df = df.loc[df["study_t_q_by"] <= 0.05]
    by_in_sub = sub.loc[sub["study_t_q_by"] <= 0.05]
    if len(by_in_sub) != len(by_df):
        raise ValueError("Expected all BY q <= 0.05 pooled traits to have >=10 ORA-enriched lists")
    n_by = len(by_df)
    same_sign_by = int(
        (
            np.sign(by_in_sub["study_mean_delta_z"])
            == np.sign(by_in_sub["ora_inc_lists"] - by_in_sub["ora_dec_lists"])
        ).sum()
    )

    with mpl.rc_context(_base_style("mtp-fig8b-bridge-v4")):
        fig = Figure(figsize=(FIG_W_IN, 3.75), dpi=PNG_DPI)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.105, 0.145, 0.870, 0.750))
        ax.set_xlim(-0.525, 0.520)
        ax.set_ylim(16.0, 104.5)
        _scatter_points(ax, sub, "study_mean_delta_z", "ora_pct_inc_lists", mark_ora_bh_extra=False)

        label_specs: dict[str, tuple[str, tuple[float, float, str]]] = {
            "METPO:2000103|GO:0046274": ("Lignin breakdown (6 taxa)", (0.050, 90.0, "left")),
            "METPO:2000103|pathways:thiosulfate_oxidation": (
                "Thiosulfate oxidation (9 taxa)",
                (-0.025, 79.8, "right"),
            ),
            "METPO:1000602": ("Aerobic", (0.275, 71.5, "left")),
            "METPO:2000103|pathways:arsenate_reduction": (
                "Arsenate reduction",
                (0.305, 65.2, "left"),
            ),
            "METPO:1000668": ("Coccus shaped", (0.305, 58.6, "left")),
            "METPO:1000608": ("Facultative (aerobe/anaer.)", (0.285, 52.0, "left")),
            "METPO:1000623": ("Moderately halophilic", (0.205, 44.2, "left")),
            "METPO:1002005": ("Fermentation", (-0.180, 65.8, "right")),
            "METPO:1000603": ("Anaerobic", (-0.235, 59.2, "right")),
            "METPO:1000447": ("High temp. optimum", (-0.265, 52.6, "right")),
            "METPO:2000103|GO:0045493": ("Xylan breakdown", (-0.300, 46.0, "right")),
            "METPO:2000103|GO:0030245": ("Cellulose breakdown", (-0.315, 39.2, "right")),
            "METPO:1000474": ("Low pH delta", (-0.270, 32.2, "right")),
            "METPO:1000845": ("Acetogenesis", (-0.260, 24.8, "right")),
        }
        _annotate_traits(
            ax, sub.set_index("trait"), "study_mean_delta_z", "ora_pct_inc_lists", label_specs
        )

        ax.set_xticks([-0.30, -0.15, 0.0, 0.15, 0.30, 0.45])
        ax.set_xticklabels(["\u22120.30", "\u22120.15", "0", "+0.15", "+0.30", "+0.45"])
        ax.set_yticks([20, 40, 50, 60, 80, 100])
        ax.set_yticklabels(["20%", "40%", "50%", "60%", "80%", "100%"])
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel(
            "Equal-weight study-mean paired trait shift across 548 studies, "
            "\u0394z (inc \u2212 dec)",
            fontsize=7.8,
            color=INK,
            labelpad=5,
        )
        ax.set_ylabel(
            "ORA-enriched lists increased in disease (%)",
            fontsize=7.8,
            color=INK,
        )
        ax.set_title(
            f"B   Paired shift against ORA direction ({n_sub} traits with \u226510 enriched lists)",
            loc="left",
            fontsize=9.0,
            fontweight="bold",
            color="#000000",
            pad=8,
        )

        ax.text(
            0.022,
            0.962,
            (
                f"Pearson r = {r_c:.2f}\n"
                f"{n_sub} of {n_total} traits with \u226510 enriched lists\n"
                f"{same_sign} of {n_sub} point the same way ({same_sign_by} of {n_by} BY)"
            ),
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=6.9,
            color=INK,
            linespacing=1.28,
            bbox={
                "boxstyle": "round,pad=0.34",
                "facecolor": "#F8F9FA",
                "edgecolor": "#CBD5E1",
                "lw": 0.65,
            },
            zorder=8,
        )

        report = verify_placed_legibility(fig, placed_width_in=PLACED_WIDTH_IN)
        return fig, report


def build_figure_s7(df: pd.DataFrame) -> tuple[Figure, PlacedLegibilityReport]:
    check_pooled_traits(df)
    sub = df.loc[df["ora_total_lists"] >= 10].copy()
    r_b = float(pearsonr(sub["ora_study_mean_delta"], sub["ora_study_pct_up"]).statistic)
    n_by = int((df["ora_direction_by_q"] <= 0.05).sum())
    n_bh = int((df["ora_direction_bh_q"] <= 0.05).sum())

    indexed = sub.set_index("trait")
    q_lignin = float(str(indexed.at["METPO:2000103|GO:0046274", "ora_direction_bh_q"]))
    q_cell_small = float(str(indexed.at[ORA_BH_EXTRA_ID, "ora_direction_bh_q"]))
    n_lignin_taxa = int(str(indexed.at["METPO:2000103|GO:0046274", "n_reported_taxa_548"]))

    with mpl.rc_context(_base_style("mtp-figs7-ora-direction-v4")):
        fig = Figure(figsize=(FIG_W_IN, 4.65), dpi=PNG_DPI)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.105, 0.275, 0.870, 0.640))
        ax.set_xlim(-0.102, 0.136)
        ax.set_ylim(16.0, 104.5)
        _scatter_points(ax, sub, "ora_study_mean_delta", "ora_study_pct_up", mark_ora_bh_extra=True)

        label_specs: dict[str, tuple[str, tuple[float, float, str]]] = {
            "METPO:2000103|GO:0046274": (
                f"Lignin breakdown ({n_lignin_taxa} taxa; BH q = {q_lignin:.3f})",
                (0.022, 92.5, "left"),
            ),
            ORA_BH_EXTRA_ID: (
                f"Cell length very small (BH q = {q_cell_small:.3f})",
                (0.052, 81.2, "left"),
            ),
            "METPO:2000103|pathways:thiosulfate_oxidation": (
                "Thiosulfate oxidation (9 taxa)",
                (-0.015, 76.5, "right"),
            ),
            "METPO:1000602": ("Aerobic", (0.046, 73.2, "left")),
            "METPO:2000103|pathways:arsenate_reduction": (
                "Arsenate reduction",
                (0.076, 63.4, "left"),
            ),
            "METPO:1000668": ("Coccus shaped", (0.072, 57.8, "left")),
            "METPO:1002005": ("Fermentation (\u2191 in ORA)", (0.072, 52.2, "left")),
            "METPO:1000603": ("Anaerobic (\u2191 in ORA)", (0.070, 46.6, "left")),
            "METPO:1000623": ("Moderately halophilic", (0.056, 41.0, "left")),
            "METPO:1000608": ("Facultative (aerobe/anaer.)", (-0.020, 68.5, "right")),
            "METPO:1000447": ("High temp. optimum (\u2191 in ORA)", (-0.022, 60.8, "right")),
            "METPO:2000103|GO:0045493": ("Xylan breakdown", (-0.026, 53.0, "right")),
            "METPO:1000474": ("Low pH delta", (-0.032, 44.5, "right")),
            "METPO:2000103|GO:0030245": ("Cellulose breakdown", (-0.036, 36.5, "right")),
            "METPO:1000845": ("Acetogenesis", (-0.048, 23.0, "right")),
        }
        _annotate_traits(ax, indexed, "ora_study_mean_delta", "ora_study_pct_up", label_specs)

        ax.set_xticks([-0.08, -0.04, 0.0, 0.04, 0.08, 0.12])
        ax.set_xticklabels(["\u22120.08", "\u22120.04", "0", "+0.04", "+0.08", "+0.12"])
        ax.set_yticks([20, 40, 50, 60, 80, 100])
        ax.set_yticklabels(["20%", "40%", "50%", "60%", "80%", "100%"])
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel(
            "Equal-weight study-mean ORA call difference across 548 studies, "
            "\u0394ORA (inc \u2212 dec)",
            fontsize=7.8,
            color=INK,
            labelpad=5,
        )
        ax.set_ylabel(
            "Non-tied studies favoring increased signatures (%)",
            fontsize=7.8,
            color=INK,
        )
        ax.set_title(
            "Taxon-level ORA directional landscape "
            "(Analysis B: BH q \u2264 0.001, fold \u2265 1.5)",
            loc="left",
            fontsize=9.0,
            fontweight="bold",
            color="#000000",
            pad=8,
        )

        ax.text(
            0.022,
            0.962,
            (
                f"Pearson r = {r_b:.2f}\n"
                f"{len(sub)} of {len(df)} traits with \u226510 enriched lists\n"
                f"Calls: {n_by} at BY q \u2264 0.05 ({n_bh} at BH q \u2264 0.05)"
            ),
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=6.9,
            color=INK,
            linespacing=1.28,
            bbox={
                "boxstyle": "round,pad=0.34",
                "facecolor": "#F8F9FA",
                "edgecolor": "#CBD5E1",
                "lw": 0.65,
            },
            zorder=8,
        )

        leg = fig.legend(
            handles=_legend_handles(include_ora_bh=True),
            loc="lower center",
            bbox_to_anchor=(0.53, 0.014),
            ncol=2,
            frameon=True,
            facecolor="#F8F9FA",
            edgecolor="#CBD5E1",
            fontsize=7.0,
            handletextpad=0.45,
            columnspacing=1.5,
        )
        leg.get_frame().set_linewidth(0.65)

        report = verify_placed_legibility(fig, placed_width_in=PLACED_WIDTH_IN)
        return fig, report


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=DEFAULT_TABLES_DIR,
        help=f"Directory containing {TRAIT_TSV_NAME}.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Output directory for PNG, PDF, and SVG figures.",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    df = load_verified_table(Path(args.tables_dir))
    out_dir = Path(args.output_dir)

    specs = (
        ("8A", FIG8A_STEM, build_figure_8a, "mtp-fig8a-landscape-v4"),
        ("8B", FIG8B_STEM, build_figure_8b, "mtp-fig8b-bridge-v4"),
        ("S7", FIGS7_STEM, build_figure_s7, "mtp-figs7-ora-direction-v4"),
    )
    for label, stem, builder, salt in specs:
        fig, report = builder(df)
        saved = save_figure(fig, out_dir, stem, svg_salt=salt)
        print(f"Figure {label} ({stem}) legibility at {report.placed_width_in} in: {report}")
        for ext, path in saved.items():
            print(f"  {ext}: {path} ({path.stat().st_size / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
