#!/usr/bin/env python3
"""Draw Manuscript Figures 8A, 8B, and S7 from the committed 342-trait table (#2976).

Reads ``tables/fig6_trait_shift_vs_ora_342_traits.tsv`` (verified by SHA-256) and
renders all three panels at 7.0 in width so that at 6.5 in placed width every text
element is >= 6.0 pt and every stroke is >= 0.50 pt, with no in-artwork suptitle or
bottom footnote and unified fixed-panel + other-labeled-traits highlighting:

* ``figures/fig6_paired_trait_shift_landscape.{png,pdf,svg}`` — Main Figure 8A:
  equal-weight study-mean paired shift (Delta-z) vs. non-tied studies shifting up (%).
* ``figures/fig8b_paired_shift_vs_ora_direction.{png,pdf,svg}`` — Main Figure 8B:
  equal-weight study-mean paired shift (Delta-z) vs. ORA-enriched lists in increased
  signatures (%).
* ``figures/figS_fig6_ora_and_cross_method_comparison.{png,pdf,svg}`` — Supplementary
  Figure S7 (single-panel): equal-weight study-mean binary ORA call difference
  (Delta-ORA) vs. non-tied studies favoring increased signatures (%).
"""

from __future__ import annotations

import argparse
import hashlib
import io
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import PathCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Annotation, Text
from matplotlib.typing import RcKeyType
from PIL import Image
from scipy.stats import pearsonr

HERE = Path(__file__).resolve().parent
DEFAULT_TABLES_DIR = HERE / "tables"
DEFAULT_OUTPUT_DIR = HERE / "figures"

TRAIT_TSV_NAME = "fig6_trait_shift_vs_ora_342_traits.tsv"
# pragma: allowlist nextline secret
TRAIT_TSV_SHA256 = "e93272d3efc1c1956ab7218e6b3152aad9f66c43ce7a634ae5f280014514a30c"

FIG_W_IN = 7.0
PLACED_WIDTH_IN = 6.5
PNG_DPI = 300
MAX_PNG_BYTES = 480 * 1024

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

FIXED_PANEL_INC_IDS: tuple[str, ...] = (
    "METPO:1000608",
    "METPO:2000103|pathways:arsenate_reduction",
    "METPO:2000103|GO:0046274",
    "METPO:2000103|pathways:thiosulfate_oxidation",
)
FIXED_PANEL_DEC_IDS: tuple[str, ...] = (
    "METPO:1000447",
    "METPO:1000845",
    "METPO:1000603",
    "METPO:2000103|GO:0030245",
    "METPO:2000103|GO:0045493",
)
OTHER_LABELED_IDS: tuple[str, ...] = (
    "METPO:1000602",
    "METPO:1000474",
    "METPO:1000623",
    "METPO:1000668",
    "METPO:1002005",
)
ORA_BH_EXTRA_ID = "METPO:1000883"


@dataclass(frozen=True)
class PlacedLegibilityReport:
    drawn_width_in: float
    drawn_height_in: float
    placed_width_in: float
    min_font_drawn_pt: float
    min_font_placed_pt: float
    min_stroke_drawn_pt: float
    min_stroke_placed_pt: float
    text_count: int
    text_overlap_count: int
    out_of_bounds_count: int


def load_verified_table(tables_dir: Path) -> pd.DataFrame:
    path = tables_dir / TRAIT_TSV_NAME
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != TRAIT_TSV_SHA256:
        raise ValueError(f"SHA-256 mismatch for {path}: expected {TRAIT_TSV_SHA256}, got {digest}")
    df = pd.read_csv(io.BytesIO(raw), sep="\t")
    if len(df) != 342:
        raise ValueError(f"Expected 342 traits in {TRAIT_TSV_NAME}, got {len(df)}")
    return df


def _segments_intersect(
    p1: tuple[float, float],
    p2: tuple[float, float],
    q1: tuple[float, float],
    q2: tuple[float, float],
) -> bool:
    def orient(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    o1, o2 = orient(p1, p2, q1), orient(p1, p2, q2)
    o3, o4 = orient(q1, q2, p1), orient(q1, q2, p2)
    return (o1 * o2 < -1e-6) and (o3 * o4 < -1e-6)


def _segment_hits_box(
    p1: tuple[float, float],
    p2: tuple[float, float],
    box: tuple[float, float, float, float],
) -> bool:
    x0, y0, x1, y1 = box
    corners = ((x0, y0), (x1, y0), (x1, y1), (x0, y1))
    edges = (
        (corners[0], corners[1]),
        (corners[1], corners[2]),
        (corners[2], corners[3]),
        (corners[3], corners[0]),
    )
    if x0 < p1[0] < x1 and y0 < p1[1] < y1:
        return True
    if x0 < p2[0] < x1 and y0 < p2[1] < y1:
        return True
    return any(_segments_intersect(p1, p2, ea, eb) for ea, eb in edges)


def verify_placed_legibility(
    fig: Figure, *, placed_width_in: float = PLACED_WIDTH_IN
) -> PlacedLegibilityReport:
    canvas: Any = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    w_in, h_in = (float(v) for v in fig.get_size_inches())
    scale = placed_width_in / w_in
    dpi = float(fig.dpi)
    max_x_px = w_in * dpi
    max_y_px = h_in * dpi

    texts: list[tuple[str, float, tuple[float, float, float, float]]] = []
    leader_px: list[tuple[str, tuple[float, float], tuple[float, float]]] = []
    strokes: list[float] = []
    out_of_bounds = 0
    for artist in fig.findobj(Text):
        if not artist.get_visible():
            continue
        txt = artist.get_text().strip()
        if not txt:
            continue
        fs = float(artist.get_fontsize())
        bb = Text.get_window_extent(artist, renderer=renderer)
        if bb.x0 < 2.0 or bb.y0 < 2.0 or bb.x1 > max_x_px - 2.0 or bb.y1 > max_y_px - 2.0:
            out_of_bounds += 1
        texts.append((txt, fs, (bb.x0 + 0.75, bb.y0 + 0.75, bb.x1 - 0.75, bb.y1 - 0.75)))
        if isinstance(artist, Annotation) and artist.arrow_patch is not None:
            strokes.append(float(artist.arrow_patch.get_linewidth()))
            verts = np.asarray(artist.arrow_patch.get_path().vertices, dtype=float)
            if verts.shape[0] >= 2:
                pts = artist.arrow_patch.get_patch_transform().transform(verts)
                leader_px.append(
                    (
                        txt,
                        (float(pts[0][0]), float(pts[0][1])),
                        (float(pts[-1][0]), float(pts[-1][1])),
                    )
                )
    for line in fig.findobj(Line2D):
        if not line.get_visible():
            continue
        lw = float(line.get_linewidth())
        if lw > 0.0 and line.get_linestyle() not in ("None", "none", ""):
            strokes.append(lw)
        mew = float(line.get_markeredgewidth())
        if line.get_marker() not in ("None", "none", "", None) and mew > 0.0:
            strokes.append(mew)

    for patch in fig.findobj(Patch):
        if not patch.get_visible():
            continue
        lw = float(patch.get_linewidth())
        ec = patch.get_edgecolor()
        has_edge = lw > 0.0 and (
            (isinstance(ec, tuple) and len(ec) == 4 and ec[3] > 0.0)
            or (isinstance(ec, str) and ec.lower() != "none")
        )
        if has_edge:
            strokes.append(lw)

    for coll in fig.findobj(PathCollection):
        if not coll.get_visible():
            continue
        coll_any: Any = coll
        ecs = coll_any.get_edgecolors()
        lws = coll_any.get_linewidths()
        if len(ecs) > 0 and len(lws) > 0:
            has_visible_edge = any(float(ec[3]) > 0.0 for ec in ecs)
            if has_visible_edge:
                for lw_val in lws:
                    if float(lw_val) > 0.0:
                        strokes.append(float(lw_val))

    for i in range(len(texts)):
        t_i, _, (ax0, ay0, ax1, ay1) = texts[i]
        for j in range(i + 1, len(texts)):
            t_j, _, (bx0, by0, bx1, by1) = texts[j]
            if ax0 < bx1 and ax1 > bx0 and ay0 < by1 and ay1 > by0:
                raise ValueError(f"Overlapping text boxes: {t_i!r} and {t_j!r}")

    for i in range(len(leader_px)):
        l_i, p1, p2 = leader_px[i]
        for j in range(i + 1, len(leader_px)):
            l_j, q1, q2 = leader_px[j]
            if _segments_intersect(p1, p2, q1, q2):
                raise ValueError(f"Crossing leader lines: {l_i!r} and {l_j!r}")
        for t_txt, _, box in texts:
            if t_txt == l_i:
                continue
            if _segment_hits_box(p1, p2, box):
                raise ValueError(f"Leader line for {l_i!r} crosses text box {t_txt!r}")

    min_f_drawn = min(fs for _, fs, _ in texts)
    min_s_drawn = min(strokes)
    report = PlacedLegibilityReport(
        drawn_width_in=round(w_in, 4),
        drawn_height_in=round(h_in, 4),
        placed_width_in=placed_width_in,
        min_font_drawn_pt=round(min_f_drawn, 3),
        min_font_placed_pt=round(min_f_drawn * scale, 3),
        min_stroke_drawn_pt=round(min_s_drawn, 3),
        min_stroke_placed_pt=round(min_s_drawn * scale, 3),
        text_count=len(texts),
        text_overlap_count=0,
        out_of_bounds_count=out_of_bounds,
    )
    if report.min_font_placed_pt < 6.0:
        raise ValueError(
            f"Text below 6.0 pt at {placed_width_in} in: {report.min_font_placed_pt} pt"
        )
    if report.min_stroke_placed_pt < 0.50:
        raise ValueError(
            f"Stroke below 0.50 pt at {placed_width_in} in: {report.min_stroke_placed_pt} pt"
        )
    if report.out_of_bounds_count > 0:
        raise ValueError(f"Figure has {report.out_of_bounds_count} out-of-bounds text elements")
    return report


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


def _scatter_points(
    ax: Any,
    sub: pd.DataFrame,
    x_col: str,
    y_col: str,
    *,
    mark_ora_bh_extra: bool = False,
) -> None:
    highlight_set = set(FIXED_PANEL_INC_IDS) | set(FIXED_PANEL_DEC_IDS) | set(OTHER_LABELED_IDS)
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

    other_df = sub.loc[sub["trait"].isin(OTHER_LABELED_IDS)]
    for row in other_df.to_dict("records"):
        sparse = int(row["n_reported_taxa_548"]) <= 10
        ax.scatter(
            [float(row[x_col])],
            [float(row[y_col])],
            marker="o",
            s=36,
            facecolors="white" if sparse else REF_FILL,
            edgecolors=REF_EDGE,
            linewidths=1.0,
            zorder=4,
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

    for ids, marker, col, edge in (
        (FIXED_PANEL_INC_IDS, "^", RED_MAIN, RED_DARK),
        (FIXED_PANEL_DEC_IDS, "v", BLUE_MAIN, BLUE_DARK),
    ):
        h_sub = sub.loc[sub["trait"].isin(ids)]
        for row in h_sub.to_dict("records"):
            sparse = int(row["n_reported_taxa_548"]) <= 10
            ax.scatter(
                [float(row[x_col])],
                [float(row[y_col])],
                marker=marker,
                s=58,
                facecolors="white" if sparse else col,
                edgecolors=col if sparse else edge,
                linewidths=1.5 if sparse else 0.90,
                zorder=6,
            )


def _legend_handles(*, include_ora_bh: bool) -> list[Line2D]:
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
            label="Fixed-panel increases (4 traits)",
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
            label="Fixed-panel decreases (5 traits)",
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
    label_specs: dict[str, tuple[str, tuple[float, float, str], str, str]],
) -> None:
    coords_by_trait: dict[str, dict[Any, Any]] = {
        str(rec["trait"]): rec for rec in indexed.reset_index().to_dict("records")
    }
    for tid, (txt, (tx, ty, ha), col, weight) in label_specs.items():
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
    sub = df.loc[df["sdz_active"] >= 50].copy()
    r_a = float(pearsonr(sub["study_mean_delta_z"], sub["sdz_pct_up"]).statistic)
    n_by = int((df["study_t_q_by"] <= 0.05).sum())
    n_bh = int((df["study_t_q_bh"] <= 0.05).sum())

    with mpl.rc_context(_base_style("mtp-fig8a-landscape-v3")):
        fig = Figure(figsize=(FIG_W_IN, 4.30), dpi=PNG_DPI)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.105, 0.235, 0.870, 0.675))
        _scatter_points(ax, sub, "study_mean_delta_z", "sdz_pct_up", mark_ora_bh_extra=False)

        label_specs: dict[str, tuple[str, tuple[float, float, str], str, str]] = {
            "METPO:2000103|GO:0046274": (
                "Lignin breakdown (6 taxa)",
                (0.035, 71.2, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:2000103|pathways:thiosulfate_oxidation": (
                "Thiosulfate oxidation (9 taxa)",
                (-0.025, 65.5, "right"),
                RED_DARK,
                "bold",
            ),
            "METPO:2000103|pathways:arsenate_reduction": (
                "Arsenate reduction",
                (0.285, 63.4, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000608": (
                "Facultative (aerobe/anaer.)",
                (0.275, 56.6, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000623": ("Moderately halophilic", (-0.040, 61.0, "right"), SUBINK, "normal"),
            "METPO:1000602": ("Aerobic", (0.235, 52.2, "left"), SUBINK, "normal"),
            "METPO:1000668": ("Coccus shaped", (0.205, 47.8, "left"), SUBINK, "normal"),
            "METPO:1002005": ("Fermentation", (-0.155, 52.8, "right"), SUBINK, "normal"),
            "METPO:1000447": ("High temp. optimum", (-0.250, 48.8, "right"), BLUE_DARK, "bold"),
            "METPO:1000845": ("Acetogenesis", (-0.265, 45.0, "right"), BLUE_DARK, "bold"),
            "METPO:2000103|GO:0045493": (
                "Xylan breakdown",
                (-0.275, 41.2, "right"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:2000103|GO:0030245": (
                "Cellulose breakdown",
                (-0.295, 36.2, "right"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:1000474": ("Low pH delta", (-0.085, 39.2, "left"), SUBINK, "normal"),
            "METPO:1000603": ("Anaerobic", (-0.085, 35.4, "left"), BLUE_DARK, "bold"),
        }
        _annotate_traits(
            ax, sub.set_index("trait"), "study_mean_delta_z", "sdz_pct_up", label_specs
        )

        ax.set_xlim(-0.485, 0.490)
        ax.set_ylim(33.5, 74.8)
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
                f"{len(sub)} of 342 traits shifting in \u226550 studies\n"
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
    sub = df.loc[df["ora_total_lists"] >= 10].copy()
    r_c = float(pearsonr(sub["study_mean_delta_z"], sub["ora_pct_inc_lists"]).statistic)
    same_sign = int(
        (
            np.sign(sub["study_mean_delta_z"])
            == np.sign(sub["ora_inc_lists"] - sub["ora_dec_lists"])
        ).sum()
    )

    with mpl.rc_context(_base_style("mtp-fig8b-bridge-v3")):
        fig = Figure(figsize=(FIG_W_IN, 3.75), dpi=PNG_DPI)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.105, 0.145, 0.870, 0.750))
        _scatter_points(ax, sub, "study_mean_delta_z", "ora_pct_inc_lists", mark_ora_bh_extra=False)

        label_specs: dict[str, tuple[str, tuple[float, float, str], str, str]] = {
            "METPO:2000103|GO:0046274": (
                "Lignin breakdown (6 taxa)",
                (0.050, 90.0, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:2000103|pathways:thiosulfate_oxidation": (
                "Thiosulfate oxidation (9 taxa)",
                (-0.020, 79.5, "right"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000602": ("Aerobic", (0.215, 68.2, "right"), SUBINK, "normal"),
            "METPO:2000103|pathways:arsenate_reduction": (
                "Arsenate reduction",
                (0.298, 65.8, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000668": ("Coccus shaped", (0.290, 59.2, "left"), SUBINK, "normal"),
            "METPO:1000608": (
                "Facultative (aerobe/anaer.)",
                (0.280, 52.4, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000623": ("Moderately halophilic", (0.195, 44.5, "left"), SUBINK, "normal"),
            "METPO:1002005": ("Fermentation", (-0.175, 65.5, "right"), SUBINK, "normal"),
            "METPO:1000603": ("Anaerobic", (-0.235, 59.0, "right"), BLUE_DARK, "bold"),
            "METPO:1000447": ("High temp. optimum", (-0.265, 52.4, "right"), BLUE_DARK, "bold"),
            "METPO:2000103|GO:0045493": (
                "Xylan breakdown",
                (-0.300, 45.8, "right"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:2000103|GO:0030245": (
                "Cellulose breakdown",
                (-0.315, 38.2, "right"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:1000474": ("Low pH delta", (-0.135, 36.2, "left"), SUBINK, "normal"),
            "METPO:1000845": ("Acetogenesis", (-0.260, 25.0, "right"), BLUE_DARK, "bold"),
        }
        _annotate_traits(
            ax, sub.set_index("trait"), "study_mean_delta_z", "ora_pct_inc_lists", label_specs
        )

        ax.set_xlim(-0.525, 0.505)
        ax.set_ylim(16.0, 104.5)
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
            "B   Paired shift against ORA direction (294 traits with \u226510 enriched lists)",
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
                f"294 of 342 traits with \u226510 enriched lists\n"
                f"{same_sign} of 294 point the same way (8 of 9 BY)"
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
    sub = df.loc[df["ora_total_lists"] >= 10].copy()
    r_b = float(pearsonr(sub["ora_study_mean_delta"], sub["ora_study_pct_up"]).statistic)
    n_by = int((df["ora_direction_by_q"] <= 0.05).sum())
    n_bh = int((df["ora_direction_bh_q"] <= 0.05).sum())

    with mpl.rc_context(_base_style("mtp-figs7-ora-direction-v3")):
        fig = Figure(figsize=(FIG_W_IN, 4.65), dpi=PNG_DPI)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.105, 0.275, 0.870, 0.640))
        _scatter_points(ax, sub, "ora_study_mean_delta", "ora_study_pct_up", mark_ora_bh_extra=True)

        label_specs: dict[str, tuple[str, tuple[float, float, str], str, str]] = {
            "METPO:2000103|GO:0046274": (
                "Lignin breakdown (6 taxa; BH q = 0.009)",
                (0.022, 92.5, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000883": (
                "Cell length very small (BH q = 0.012)",
                (0.052, 81.0, "left"),
                BH_GOLD,
                "bold",
            ),
            "METPO:2000103|pathways:thiosulfate_oxidation": (
                "Thiosulfate oxidation (9 taxa)",
                (-0.015, 76.5, "right"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000602": ("Aerobic", (0.044, 72.5, "left"), SUBINK, "normal"),
            "METPO:2000103|pathways:arsenate_reduction": (
                "Arsenate reduction",
                (0.066, 65.0, "left"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000668": ("Coccus shaped", (0.068, 60.2, "left"), SUBINK, "normal"),
            "METPO:1002005": (
                "Fermentation (\u2191 in ORA)",
                (0.068, 54.4, "left"),
                SUBINK,
                "normal",
            ),
            "METPO:1000603": (
                "Anaerobic (\u2191 in ORA)",
                (0.068, 48.6, "left"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:1000623": ("Moderately halophilic", (0.056, 42.4, "left"), SUBINK, "normal"),
            "METPO:1000608": (
                "Facultative (aerobe/anaer.)",
                (-0.020, 68.5, "right"),
                RED_DARK,
                "bold",
            ),
            "METPO:1000447": (
                "High temp. optimum (\u2191 in ORA)",
                (-0.022, 60.8, "right"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:2000103|GO:0045493": (
                "Xylan breakdown",
                (-0.026, 53.0, "right"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:1000474": ("Low pH delta", (-0.032, 44.5, "right"), SUBINK, "normal"),
            "METPO:2000103|GO:0030245": (
                "Cellulose breakdown",
                (-0.036, 36.5, "right"),
                BLUE_DARK,
                "bold",
            ),
            "METPO:1000845": ("Acetogenesis", (-0.048, 23.0, "right"), BLUE_DARK, "bold"),
        }
        _annotate_traits(
            ax, sub.set_index("trait"), "ora_study_mean_delta", "ora_study_pct_up", label_specs
        )

        ax.set_xlim(-0.102, 0.136)
        ax.set_ylim(16.0, 104.5)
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
                f"{len(sub)} of 342 traits with \u226510 enriched lists\n"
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


def save_figure(fig: Figure, output_dir: Path, stem: str) -> dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    saved: dict[str, Path] = {}

    with mpl.rc_context(_base_style(f"mtp-{stem}-v3")):
        png_path = output_dir / f"{stem}.png"
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=PNG_DPI, facecolor="white")
        raw_png = buf.getvalue()
        if len(raw_png) > MAX_PNG_BYTES:
            with Image.open(io.BytesIO(raw_png)) as im:
                quant = im.convert("RGB").quantize(
                    colors=256,
                    method=Image.Quantize.FASTOCTREE,
                    dither=Image.Dither.NONE,
                )
                qbuf = io.BytesIO()
                quant.save(qbuf, format="PNG", optimize=True, dpi=(PNG_DPI, PNG_DPI))
                raw_png = qbuf.getvalue()
        png_path.write_bytes(raw_png)
        saved["png"] = png_path

        pdf_path = output_dir / f"{stem}.pdf"
        fig.savefig(
            pdf_path,
            facecolor="white",
            metadata={"Creator": "MTP manuscript figures", "CreationDate": None, "ModDate": None},
        )
        saved["pdf"] = pdf_path

        svg_path = output_dir / f"{stem}.svg"
        fig.savefig(svg_path, facecolor="white", metadata={"Date": None})
        svg_path.write_bytes(svg_path.read_bytes().replace(b"\r\n", b"\n"))
        saved["svg"] = svg_path

    return saved


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=DEFAULT_TABLES_DIR,
        help="Directory containing fig6_trait_shift_vs_ora_342_traits.tsv.",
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
        ("8A", "fig6_paired_trait_shift_landscape", build_figure_8a),
        ("8B", "fig8b_paired_shift_vs_ora_direction", build_figure_8b),
        ("S7", "figS_fig6_ora_and_cross_method_comparison", build_figure_s7),
    )
    for label, stem, builder in specs:
        fig, report = builder(df)
        saved = save_figure(fig, out_dir, stem)
        print(f"Figure {label} ({stem}) legibility at {report.placed_width_in} in: {report}")
        for ext, path in saved.items():
            print(f"  {ext}: {path} ({path.stat().st_size / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
