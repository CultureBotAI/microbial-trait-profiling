#!/usr/bin/env python3
"""Draw Manuscript Figure 1: 15-site anatomical trait-annotation Sankey diagram (#2976).

Reads the two committed 15-site summary tables in ``tables/`` (verified by SHA-256)
and writes ``fig_anatomy_15site_fig1_sankey.{png,pdf,svg}`` at 7.0 in width so that
when placed at 6.5 in page width in print, every text element is >= 6.0 pt and every
stroke is >= 0.50 pt, with no in-artwork title or bottom footnote.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import (
    Circle,
    Ellipse,
    FancyBboxPatch,
    Patch,
    PathPatch,
    Polygon,
    Rectangle,
    Wedge,
)
from matplotlib.path import Path as MplPath
from matplotlib.text import Text
from matplotlib.typing import RcKeyType
from PIL import Image

HERE = Path(__file__).resolve().parent
DEFAULT_TABLES_DIR = HERE / "tables"
DEFAULT_OUTPUT_DIR = HERE / "figures"

SUMMARY_TSV_NAME = "anatomy_15site_three_arm_summary.tsv"
DETAIL_TSV_NAME = "anatomy_15site_all_traits_detail.tsv"

TABLE_SHA256: dict[str, str] = {
    SUMMARY_TSV_NAME: (
        # pragma: allowlist nextline secret
        "a79e461635f7c92ac771924ac751fed54c9fe7b7b2026016e01eaf6233deca74"
    ),
    DETAIL_TSV_NAME: (
        # pragma: allowlist nextline secret
        "57d25d363f6a73e407552364d312a98178734acd51edb6477ab6e8f871a56bad"
    ),
}

FIG_W_IN = 7.0
FIG_H_IN = 8.15
PLACED_WIDTH_IN = 6.5
PNG_DPI = 300
MAX_PNG_BYTES = 480 * 1024
MIN_SCORED_STUDIES_PRIMARY = 2

CANDIDATE_14_IDS: tuple[str, ...] = (
    "METPO:1000608",
    "METPO:2000103|pathways:arsenate_reduction",
    "METPO:2000103|GO:0046274",
    "METPO:2000103|pathways:thiosulfate_oxidation",
    "METPO:1000447",
    "METPO:1000845",
    "METPO:1000603",
    "METPO:2000103|GO:0030245",
    "METPO:2000103|GO:0045493",
    "METPO:1000668",
    "METPO:1000683",
    "METPO:1000623",
    "METPO:1000607",
    "METPO:1000602",
)

DISPLAY_LABELS: dict[str, str] = {
    "METPO:1000608": "Facultative (aerobe/anaerobe)",
    "METPO:1000602": "Aerobic",
    "METPO:1000603": "Anaerobic",
    "METPO:1000607": "Obligately anaerobic",
    "METPO:2000103|GO:0030245": "Cellulose breakdown",
    "METPO:2000103|GO:0045493": "Xylan breakdown",
    "METPO:1000845": "Acetogenesis",
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate reduction\u2020",
    "METPO:2000103|GO:0046274": "Lignin breakdown\u2020",
    "METPO:2000103|pathways:thiosulfate_oxidation": "Thiosulfate oxidation\u2020",
    "METPO:1000447": "High temp. optimum",
    "METPO:1000623": "Moderately halophilic",
    "METPO:1000668": "Coccus shaped\u2021",
    "METPO:1000683": "Sphere shaped\u2021",
}

RED_INC = "#dc2626"
RED_TEXT = "#991b1b"
BLUE_DEC = "#2563eb"
BLUE_TEXT = "#1e40af"

DISTINCT_SYSTEM_PALETTE: dict[str, tuple[str, str]] = {
    "Gastrointestinal": ("#6b3e16", "#ffffff"),
    "Oral & dental": ("#d97706", "#0f172a"),
    "Airway & respiratory": ("#15803d", "#ffffff"),
    "Urogenital & reproductive": ("#7e22ce", "#ffffff"),
    "Ocular & cutaneous": ("#fde047", "#0f172a"),
    "Systemic & multi-site": ("#52525b", "#ffffff"),
}

SLIDE48_OUTER_SHAPES: tuple[tuple[str, int, int, int, int], ...] = (
    ("ellipse", 4339590, 770890, 464700, 540900),
    ("roundRect", 4466590, 1215390, 210900, 261600),
    ("pill", 3983990, 1393190, 1176012, 337824),
    ("roundRect", 4174490, 1418590, 795000, 972900),
    ("roundRect", 4212590, 2205990, 718800, 1049100),
    ("pill", 3958590, 1443990, 223506, 1658610),
    ("pill", 4961890, 1443990, 223506, 1658610),
    ("pill", 4250690, 3069590, 299700, 1125198),
    ("pill", 4593590, 3069590, 299700, 1125198),
)

SLIDE48_INNER_SHAPES: tuple[tuple[str, int, int, int, int], ...] = (
    ("ellipse", 4356100, 787400, 431700, 507900),
    ("roundRect", 4483100, 1231900, 177900, 228600),
    ("pill", 4000500, 1409700, 1143018, 304776),
    ("roundRect", 4191000, 1435100, 762000, 939900),
    ("roundRect", 4229100, 2222500, 685800, 1016100),
    ("pill", 3975100, 1460500, 190512, 1625616),
    ("pill", 4978400, 1460500, 190512, 1625616),
    ("pill", 4267200, 3086100, 266706, 1092204),
    ("pill", 4610100, 3086100, 266706, 1092204),
)

# Silhouette coordinates in normalized [0, 1.30] space, mapped into inch space via SX, SY
ORIG_HEAD_TO_TOE: tuple[
    tuple[str, str, tuple[float, float], tuple[tuple[float, float], ...]], ...
] = (
    ("Ocular surface & conjunctiva", "Ocular & cutaneous", (0.127, 0.863), ()),
    ("Upper airway, nasal & pharynx", "Airway & respiratory", (0.146, 0.842), ()),
    ("Saliva", "Oral & dental", (0.164, 0.821), ()),
    ("Oral mucosa & tongue", "Oral & dental", (0.126, 0.816), ((0.166, 0.803),)),
    ("Dental plaque & gingiva", "Oral & dental", (0.144, 0.795), ()),
    ("Lower airway, bronchus & lung", "Airway & respiratory", (0.168, 0.680), ()),
    ("Breast & human milk", "Urogenital & reproductive", (0.114, 0.646), ()),
    ("Stomach & esophagus", "Gastrointestinal", (0.165, 0.580), ()),
    ("Skin", "Ocular & cutaneous", (0.245, 0.508), ()),
    ("Intestinal & colorectal mucosa", "Gastrointestinal", (0.123, 0.526), ()),
    ("Feces (stool)", "Gastrointestinal", (0.148, 0.474), ()),
    ("Uterine cervix & uterus", "Urogenital & reproductive", (0.145, 0.424), ()),
    ("Urinary tract", "Urogenital & reproductive", (0.131, 0.398), ((0.167, 0.394),)),
    ("Vagina & reproductive tract", "Urogenital & reproductive", (0.145, 0.372), ()),
    ("Blood, neonatal & multi-site", "Systemic & multi-site", (0.060, 0.184), ()),
)


@dataclass(frozen=True)
class TraitRow:
    trait_id: str
    study_dz: float
    comp_dz: float
    noel_up: int
    noel_active: int


@dataclass(frozen=True)
class RegionData:
    region: str
    organ_system: str
    profiles: int
    pairs: int
    studies: int
    diseases: int
    oxygen_symbol: str
    top_inc: tuple[TraitRow, ...]
    top_dec: tuple[TraitRow, ...]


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


def read_verified_tsv(tables_dir: Path, filename: str) -> pd.DataFrame:
    path = tables_dir / filename
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    expected = TABLE_SHA256[filename]
    if digest != expected:
        raise ValueError(f"SHA-256 mismatch for {path}: expected {expected}, got {digest}")
    return pd.read_csv(io.BytesIO(raw), sep="\t")


def classify_oxygen_symbol(fac_comp_dz: float, ana_comp_dz: float, obl_comp_dz: float) -> str:
    ana_mean = 0.5 * (ana_comp_dz + obl_comp_dz)
    if fac_comp_dz >= 0.10 and ana_mean <= -0.10:
        return "white"
    if ana_mean >= 0.10 and fac_comp_dz < 0.0:
        return "black"
    return "half"


def select_directional(t_map: dict[str, TraitRow], *, direction: str) -> tuple[TraitRow, ...]:
    sign = 1 if direction == "inc" else -1
    eligible = [
        t_map[tid]
        for tid in CANDIDATE_14_IDS
        if sign * t_map[tid].study_dz > 0.0
        and t_map[tid].noel_active > 0
        and sign * (2 * t_map[tid].noel_up - t_map[tid].noel_active) >= 0
    ]
    eligible.sort(
        key=lambda item: (
            item.noel_active >= MIN_SCORED_STUDIES_PRIMARY,
            abs(item.study_dz),
        ),
        reverse=True,
    )
    return tuple(eligible[:2])


def load_region_data(tables_dir: Path) -> list[RegionData]:
    summary_df = read_verified_tsv(tables_dir, SUMMARY_TSV_NAME)
    detail_df = read_verified_tsv(tables_dir, DETAIL_TSV_NAME)

    if len(summary_df) != 15:
        raise ValueError(f"Expected 15 regions in {SUMMARY_TSV_NAME}, got {len(summary_df)}")
    if len(detail_df) != 210:
        raise ValueError(f"Expected 210 rows in {DETAIL_TSV_NAME}, got {len(detail_df)}")

    summary_records: dict[str, dict[Any, Any]] = {
        str(rec["anatomical_region"]): rec for rec in summary_df.to_dict("records")
    }
    regions_out: list[RegionData] = []

    for reg, org_sys, _, _ in ORIG_HEAD_TO_TOE:
        srow = summary_records[reg]
        if str(srow["organ_system"]) != org_sys:
            msg = f"Organ system mismatch for {reg}: {srow['organ_system']} != {org_sys}"
            raise ValueError(msg)
        sub = detail_df.loc[detail_df["anatomical_region"] == reg]
        t_map: dict[str, TraitRow] = {}
        for row in sub.to_dict("records"):
            tid = str(row["trait_id"])
            t_map[tid] = TraitRow(
                trait_id=tid,
                study_dz=float(row["study_dz"]),
                comp_dz=float(row["comp_dz"]),
                noel_up=int(row["noel_up"]),
                noel_active=int(row["noel_active"]),
            )
        oxy_sym = classify_oxygen_symbol(
            t_map["METPO:1000608"].comp_dz,
            t_map["METPO:1000603"].comp_dz,
            t_map["METPO:1000607"].comp_dz,
        )
        regions_out.append(
            RegionData(
                region=reg,
                organ_system=org_sys,
                profiles=int(srow["profiles"]),
                pairs=int(srow["pairs"]),
                studies=int(srow["studies"]),
                diseases=int(srow["diseases"]),
                oxygen_symbol=oxy_sym,
                top_inc=select_directional(t_map, direction="inc"),
                top_dec=select_directional(t_map, direction="dec"),
            )
        )
    return regions_out


def make_rounded_rect_polygon(
    x: float,
    y: float,
    w: float,
    h: float,
    r: float,
    *,
    facecolor: str,
    zorder: float,
    n_arc: int = 28,
) -> Polygon:
    rad = min(r, w / 2.0, h / 2.0)
    pts: list[tuple[float, float]] = []
    corners = (
        (x + w - rad, y + h - rad, 0.0, math.pi / 2.0),
        (x + rad, y + h - rad, math.pi / 2.0, math.pi),
        (x + rad, y + rad, math.pi, 1.5 * math.pi),
        (x + w - rad, y + rad, 1.5 * math.pi, 2.0 * math.pi),
    )
    for cx, cy, a0, a1 in corners:
        for th in np.linspace(a0, a1, n_arc):
            pts.append((cx + rad * math.cos(float(th)), cy + rad * math.sin(float(th))))
    return Polygon(pts, closed=True, facecolor=facecolor, edgecolor="none", zorder=zorder)


def map_sil_xy(nx: float, ny: float) -> tuple[float, float]:
    """Map normalized silhouette coordinates into physical inches on the 7.0 x 8.15 canvas."""
    inch_x = 0.05 + (nx - 0.020) * 4.64
    inch_y = 1.05 + (ny - 0.148) * 7.755
    return inch_x, inch_y


def draw_human_silhouette(ax: Any) -> None:
    cx_in, top_in = map_sil_xy(0.145, 0.892)
    _, bot_in = map_sil_xy(0.145, 0.148)
    x_min_emu, x_max_emu = 3958590.0, 5185396.0
    x_mid_emu = 0.5 * (x_min_emu + x_max_emu)
    y_top_emu, y_bot_emu = 770890.0, 4194788.0
    scale_y = (top_in - bot_in) / (y_bot_emu - y_top_emu)
    scale_x = scale_y * 0.92 * (4.64 / 7.755)

    def render_layer(
        shapes: Sequence[tuple[str, int, int, int, int]], color: str, z: float
    ) -> None:
        for kind, sx, sy, scx, scy in shapes:
            w, h = scx * scale_x, scy * scale_y
            x = cx_in + (sx - x_mid_emu) * scale_x
            y = top_in - (sy + scy - y_top_emu) * scale_y
            if kind == "ellipse":
                ax.add_patch(
                    Ellipse(
                        (x + 0.5 * w, y + 0.5 * h),
                        w,
                        h,
                        facecolor=color,
                        edgecolor="none",
                        zorder=z,
                    )
                )
            elif kind == "pill":
                ax.add_patch(
                    make_rounded_rect_polygon(
                        x, y, w, h, 0.5 * min(w, h), facecolor=color, zorder=z
                    )
                )
            elif kind == "roundRect":
                ax.add_patch(
                    make_rounded_rect_polygon(
                        x,
                        y,
                        w,
                        h,
                        (16667.0 / 100000.0) * min(w, h),
                        facecolor=color,
                        zorder=z,
                    )
                )

    render_layer(SLIDE48_OUTER_SHAPES, "#8C8275", z=1.0)
    render_layer(SLIDE48_INNER_SHAPES, "#EAE4D3", z=2.0)


def draw_oxygen_circle(
    ax: Any,
    cx: float,
    cy: float,
    radius: float,
    kind: str,
    *,
    lw: float = 0.95,
    zorder: float = 5.0,
) -> None:
    ink = "#111827"
    if kind == "white":
        ax.add_patch(
            Circle(
                (cx, cy),
                radius=radius,
                facecolor="#FFFFFF",
                edgecolor=ink,
                linewidth=lw,
                zorder=zorder,
            )
        )
    elif kind == "black":
        ax.add_patch(
            Circle(
                (cx, cy), radius=radius, facecolor=ink, edgecolor=ink, linewidth=lw, zorder=zorder
            )
        )
    elif kind == "half":
        ax.add_patch(
            Circle(
                (cx, cy),
                radius=radius,
                facecolor="#FFFFFF",
                edgecolor=ink,
                linewidth=lw,
                zorder=zorder,
            )
        )
        ax.add_patch(
            Wedge(
                (cx, cy),
                r=radius,
                theta1=90.0,
                theta2=270.0,
                facecolor=ink,
                edgecolor="none",
                zorder=zorder + 0.1,
            )
        )
        ax.add_patch(
            Circle(
                (cx, cy),
                radius=radius,
                facecolor="none",
                edgecolor=ink,
                linewidth=lw,
                zorder=zorder + 0.2,
            )
        )
    else:
        raise ValueError(f"Unknown oxygen symbol kind: {kind}")


def scaled_bubble_radius_in(count: int, max_count: int) -> float:
    max_r = 0.112
    min_area_frac = 0.095
    share = min(max(float(count) / float(max_count), 0.0), 1.0)
    area_frac = min_area_frac + (1.0 - min_area_frac) * math.sqrt(share)
    return max_r * math.sqrt(area_frac)


def condition_ribbon_thickness_in(n_conditions: int) -> float:
    return 0.0080 * math.sqrt(float(n_conditions))


def make_sankey_ribbon_patch(
    x0: float,
    y0_bot: float,
    y0_top: float,
    x1: float,
    y1_bot: float,
    y1_top: float,
    *,
    facecolor: str,
    edgecolor: str,
    alpha: float,
    lw: float,
    zorder: float,
) -> PathPatch:
    cx0 = x0 + 0.44 * (x1 - x0)
    cx1 = x1 - 0.44 * (x1 - x0)
    verts = [
        (x0, y0_top),
        (cx0, y0_top),
        (cx1, y1_top),
        (x1, y1_top),
        (x1, y1_bot),
        (cx1, y1_bot),
        (cx0, y0_bot),
        (x0, y0_bot),
        (x0, y0_top),
    ]
    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    return PathPatch(
        MplPath(verts, codes),
        facecolor=facecolor,
        edgecolor=edgecolor,
        alpha=alpha,
        linewidth=lw,
        zorder=zorder,
    )


def segments_properly_intersect(
    p1: tuple[float, float],
    p2: tuple[float, float],
    q1: tuple[float, float],
    q2: tuple[float, float],
) -> bool:
    def orient(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    o1, o2 = orient(p1, p2, q1), orient(p1, p2, q2)
    o3, o4 = orient(q1, q2, p1), orient(q1, q2, p2)
    return (o1 * o2 < -1e-9) and (o3 * o4 < -1e-9)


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
    out_of_bounds = 0
    for artist in fig.findobj(Text):
        if not artist.get_visible():
            continue
        txt = artist.get_text().strip()
        if not txt:
            continue
        fs = float(artist.get_fontsize())
        bb = artist.get_window_extent(renderer=renderer)
        if bb.x0 < 2.0 or bb.y0 < 2.0 or bb.x1 > max_x_px - 2.0 or bb.y1 > max_y_px - 2.0:
            out_of_bounds += 1
        texts.append((txt, fs, (bb.x0 + 0.75, bb.y0 + 0.75, bb.x1 - 0.75, bb.y1 - 0.75)))

    strokes: list[float] = []
    for line in fig.findobj(Line2D):
        if not line.get_visible():
            continue
        lw = float(line.get_linewidth())
        if lw > 0.0 and line.get_linestyle() not in ("None", "none", ""):
            strokes.append(lw)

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

    overlaps = 0
    for i in range(len(texts)):
        t_i, _, (ax0, ay0, ax1, ay1) = texts[i]
        for j in range(i + 1, len(texts)):
            t_j, _, (bx0, by0, bx1, by1) = texts[j]
            if ax0 < bx1 and ax1 > bx0 and ay0 < by1 and ay1 > by0:
                raise ValueError(f"Overlapping text boxes: {t_i!r} and {t_j!r}")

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
        text_overlap_count=overlaps,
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


def build_figure_1(tables_dir: Path = DEFAULT_TABLES_DIR) -> tuple[Figure, PlacedLegibilityReport]:
    regions = load_region_data(tables_dir)
    oxy_counts = {"white": 0, "black": 0, "half": 0}
    for r in regions:
        oxy_counts[r.oxygen_symbol] += 1
    if oxy_counts != {"white": 3, "black": 4, "half": 8}:
        raise ValueError(f"Unexpected regional O2 symbol counts: {oxy_counts}")

    style: dict[RcKeyType, Any] = {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "mtp-fig1-anatomy-15site-v3",
    }

    with mpl.rc_context(style):
        fig = Figure(figsize=(FIG_W_IN, FIG_H_IN), dpi=PNG_DPI)
        canvas: Any = FigureCanvasAgg(fig)
        ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
        ax.set_xlim(0.0, FIG_W_IN)
        ax.set_ylim(0.0, FIG_H_IN)
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")

        # --- Top Legend Row 1: 6 Organ Systems (left) + Shift Direction & Ribbon Width (right) ---
        ax.add_patch(
            FancyBboxPatch(
                (0.08, 7.56),
                4.02,
                0.50,
                boxstyle="round,pad=0.02,rounding_size=0.05",
                facecolor="#f8fafc",
                edgecolor="#cbd5e1",
                linewidth=0.70,
                zorder=1.0,
            )
        )
        legend_systems = (
            "Gastrointestinal",
            "Oral & dental",
            "Airway & respiratory",
            "Urogenital & reproductive",
            "Ocular & cutaneous",
            "Systemic & multi-site",
        )
        col_x_offsets = (0.13, 1.56, 2.82)
        for k, sys_name in enumerate(legend_systems):
            col_hex, _ = DISTINCT_SYSTEM_PALETTE[sys_name]
            r_idx = k // 3
            c_idx = k % 3
            lx = col_x_offsets[c_idx]
            ly = 7.92 - r_idx * 0.22
            ax.add_patch(
                Rectangle(
                    (lx, ly - 0.05),
                    0.10,
                    0.10,
                    facecolor=col_hex,
                    edgecolor="#0f172a",
                    linewidth=0.60,
                    zorder=2.0,
                )
            )
            ax.text(
                lx + 0.13,
                ly,
                sys_name,
                ha="left",
                va="center",
                fontsize=6.55,
                color="#1e293b",
                zorder=2.0,
            )

        ax.add_patch(
            FancyBboxPatch(
                (4.18, 7.56),
                2.74,
                0.50,
                boxstyle="round,pad=0.02,rounding_size=0.05",
                facecolor="#f8fafc",
                edgecolor="#cbd5e1",
                linewidth=0.70,
                zorder=1.0,
            )
        )
        ax.add_patch(
            Rectangle(
                (4.25, 7.87),
                0.11,
                0.09,
                facecolor=RED_INC,
                edgecolor=RED_TEXT,
                linewidth=0.60,
                alpha=0.88,
                zorder=2.0,
            )
        )
        ax.text(
            4.40,
            7.915,
            "\u2191 Disease-increased",
            ha="left",
            va="center",
            fontsize=6.55,
            fontweight="bold",
            color=RED_TEXT,
            zorder=2.0,
        )
        ax.add_patch(
            Rectangle(
                (5.58, 7.87),
                0.11,
                0.09,
                facecolor=BLUE_DEC,
                edgecolor=BLUE_TEXT,
                linewidth=0.60,
                alpha=0.88,
                zorder=2.0,
            )
        )
        ax.text(
            5.73,
            7.915,
            "\u2193 Disease-decreased",
            ha="left",
            va="center",
            fontsize=6.55,
            fontweight="bold",
            color=BLUE_TEXT,
            zorder=2.0,
        )

        ax.text(
            4.25,
            7.69,
            "Conditions:",
            ha="left",
            va="center",
            fontsize=6.55,
            fontweight="bold",
            color="#334155",
            zorder=2.0,
        )
        sx_cur = 4.95
        for c_val, c_lbl in ((4, "4"), (15, "15"), (39, "39"), (138, "138")):
            th_c = condition_ribbon_thickness_in(c_val)
            ax.add_patch(
                Rectangle(
                    (sx_cur, 7.69 - 0.5 * th_c),
                    0.14,
                    th_c,
                    facecolor="#64748b",
                    edgecolor="#334155",
                    linewidth=0.56,
                    alpha=0.88,
                    zorder=2.0,
                )
            )
            ax.text(
                sx_cur + 0.17,
                7.69,
                c_lbl,
                ha="left",
                va="center",
                fontsize=6.55,
                color="#1e293b",
                zorder=2.0,
            )
            sx_cur += 0.47

        # --- Top Legend Row 2: Oxygen-Trait Shift Circle Symbols ---
        ax.add_patch(
            FancyBboxPatch(
                (0.08, 7.22),
                6.84,
                0.24,
                boxstyle="round,pad=0.015,rounding_size=0.04",
                facecolor="#ffffff",
                edgecolor="#cbd5e1",
                linewidth=0.65,
                zorder=1.0,
            )
        )
        ax.text(
            0.15,
            7.34,
            "O\u2082 shift (paired \u0394z):",
            ha="left",
            va="center",
            fontsize=6.6,
            fontweight="bold",
            color="#0f172a",
            zorder=2.0,
        )
        for sym_kind, sym_x, sym_lbl in (
            ("white", 1.56, "Facultative \u2191 / Anaerobe \u2193 (3)"),
            ("black", 3.58, "Anaerobe \u2191 / Facultative \u2193 (4)"),
            ("half", 5.56, "Mixed / Neutral (8)"),
        ):
            draw_oxygen_circle(ax, sym_x, 7.34, radius=0.052, kind=sym_kind, lw=0.95, zorder=3.0)
            ax.text(
                sym_x + 0.085,
                7.34,
                sym_lbl,
                ha="left",
                va="center",
                fontsize=6.55,
                color="#1e293b",
                zorder=3.0,
            )

        # --- Human Silhouette + Systemic Multi-site Inset + Profile Size Key ---
        draw_human_silhouette(ax)
        sys_ax, sys_ay = map_sil_xy(0.060, 0.184)
        ax.add_patch(
            FancyBboxPatch(
                (sys_ax - 0.17, sys_ay - 0.28),
                0.68,
                0.48,
                boxstyle="round,pad=0.015,rounding_size=0.05",
                facecolor="#f8fafc",
                edgecolor="#64748b",
                linestyle="--",
                linewidth=0.70,
                zorder=2.2,
            )
        )
        ax.text(
            sys_ax + 0.17,
            sys_ay - 0.16,
            "Systemic /\nmulti-site",
            ha="center",
            va="center",
            fontsize=6.5,
            color="#475569",
            linespacing=1.05,
            zorder=2.5,
        )

        max_prof = max(r.profiles for r in regions)
        ax.add_patch(
            FancyBboxPatch(
                (0.08, 0.08),
                2.58,
                0.56,
                boxstyle="round,pad=0.015,rounding_size=0.05",
                facecolor="#f8fafc",
                edgecolor="#cbd5e1",
                linewidth=0.65,
                zorder=1.0,
            )
        )
        ax.text(
            1.37,
            0.52,
            "Circle size = # trait profiles",
            ha="center",
            va="center",
            fontsize=6.6,
            fontweight="bold",
            color="#0f172a",
            zorder=2.0,
        )
        for (p_val, p_lbl), px_c in zip(
            ((12, "12"), (70, "70"), (136, "136"), (1190, "1,190")),
            (0.24, 0.72, 1.28, 1.98),
            strict=True,
        ):
            rad_p = scaled_bubble_radius_in(p_val, max_prof)
            py_c = 0.25
            ax.add_patch(
                Circle(
                    (px_c, py_c),
                    rad_p,
                    facecolor="#e2e8f0",
                    edgecolor="#0f172a",
                    linewidth=0.70,
                    zorder=2.0,
                )
            )
            ax.text(
                px_c + rad_p + 0.04,
                py_c,
                p_lbl,
                ha="left",
                va="center",
                fontsize=6.55,
                color="#1e293b",
                zorder=2.5,
            )

        # --- Column Geometry Across 7.00 in ---
        elbow_x = 1.22
        end_x = 1.31
        col_site_x = 1.35
        oxy_cx = 3.32
        sankey_x0 = 3.49
        site_bar_w = 0.075
        sankey_x1 = 4.78
        trait_bar_w = 0.080
        col_trait_x = sankey_x1 + trait_bar_w + 0.08
        right_edge_x = 6.92

        header_y = 6.98
        ax.text(
            col_site_x,
            header_y,
            "Anatomical site (1\u201315)",
            ha="left",
            va="bottom",
            fontsize=7.2,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            oxy_cx,
            header_y,
            "O\u2082",
            ha="center",
            va="bottom",
            fontsize=7.2,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            0.5 * (sankey_x0 + sankey_x1 + trait_bar_w),
            header_y,
            "Condition-weighted links",
            ha="center",
            va="bottom",
            fontsize=7.2,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            col_trait_x,
            header_y,
            "Microbial trait & sites",
            ha="left",
            va="bottom",
            fontsize=7.2,
            fontweight="bold",
            color="#0f172a",
        )
        ax.plot(
            [col_site_x, right_edge_x],
            [header_y - 0.05, header_y - 0.05],
            color="#94a3b8",
            lw=0.80,
            zorder=3.0,
        )

        # --- 15 Head-to-Toe Site Rows ---
        n_sites = len(regions)
        y_first, y_last = 6.68, 0.94
        site_ys = np.linspace(y_first, y_last, n_sites)
        row_h = (y_first - y_last) / (n_sites - 1)

        # Build Sankey edges (59 links)
        edges: list[dict[str, Any]] = []
        for s_idx, reg_data in enumerate(regions):
            thick = condition_ribbon_thickness_in(reg_data.diseases)
            for tr in reg_data.top_inc:
                edges.append(
                    {
                        "s_idx": s_idx,
                        "diseases": reg_data.diseases,
                        "thick": thick,
                        "dir": "inc",
                        "tid": tr.trait_id,
                    }
                )
            for tr in reg_data.top_dec:
                edges.append(
                    {
                        "s_idx": s_idx,
                        "diseases": reg_data.diseases,
                        "thick": thick,
                        "dir": "dec",
                        "tid": tr.trait_id,
                    }
                )

        if len(edges) != 59:
            raise ValueError(f"Expected 59 regional Sankey links, got {len(edges)}")

        present_traits = [tid for tid in CANDIDATE_14_IDS if any(e["tid"] == tid for e in edges)]
        ordered_traits = sorted(
            present_traits,
            key=lambda tid: (
                -round(sum(float(e["thick"]) for e in edges if e["tid"] == tid), 9),
                -sum(int(e["diseases"]) for e in edges if e["tid"] == tid),
                -round(
                    sum(float(e["thick"]) for e in edges if e["tid"] == tid and e["dir"] == "inc"),
                    9,
                ),
                DISPLAY_LABELS[tid],
            ),
        )
        t_rank = {tid: idx for idx, tid in enumerate(ordered_traits)}

        dir_split_gap = 0.015
        min_visual_slot_h = 0.295
        trait_heights: dict[str, float] = {}
        trait_slot_h: dict[str, float] = {}
        trait_inc_h: dict[str, float] = {}
        trait_dec_h: dict[str, float] = {}
        for tid in ordered_traits:
            inc_h = sum(float(e["thick"]) for e in edges if e["tid"] == tid and e["dir"] == "inc")
            dec_h = sum(float(e["thick"]) for e in edges if e["tid"] == tid and e["dir"] == "dec")
            gap = dir_split_gap if (inc_h > 0 and dec_h > 0) else 0.0
            th = inc_h + dec_h + gap
            trait_inc_h[tid] = inc_h
            trait_dec_h[tid] = dec_h
            trait_heights[tid] = th
            trait_slot_h[tid] = max(th, min_visual_slot_h)

        trait_span_top = y_first + 0.14
        trait_span_bot = 0.14
        total_slot_h = sum(trait_slot_h.values())
        between_slot_gap = (trait_span_top - trait_span_bot - total_slot_h) / max(
            len(ordered_traits) - 1, 1
        )
        if between_slot_gap < 0.04:
            raise ValueError(f"Insufficient vertical gap between trait slots: {between_slot_gap}")

        trait_box: dict[str, tuple[float, float]] = {}
        trait_mid_y: dict[str, float] = {}
        y_cursor = trait_span_top
        for tid in ordered_traits:
            sh = trait_slot_h[tid]
            th = trait_heights[tid]
            ymid = y_cursor - 0.5 * sh
            trait_mid_y[tid] = ymid
            trait_box[tid] = (ymid - 0.5 * th, ymid + 0.5 * th)
            y_cursor -= sh + between_slot_gap

        site_box: dict[int, tuple[float, float]] = {}
        for s_idx in range(n_sites):
            s_inc = sorted(
                [e for e in edges if e["s_idx"] == s_idx and e["dir"] == "inc"],
                key=lambda e: t_rank[e["tid"]],
            )
            s_dec = sorted(
                [e for e in edges if e["s_idx"] == s_idx and e["dir"] == "dec"],
                key=lambda e: t_rank[e["tid"]],
            )
            inc_h = sum(float(e["thick"]) for e in s_inc)
            dec_h = sum(float(e["thick"]) for e in s_dec)
            gap = dir_split_gap if (inc_h > 0 and dec_h > 0) else 0.0
            tot_h = inc_h + dec_h + gap
            yc = float(site_ys[s_idx])
            y_top_s = yc + 0.5 * tot_h
            y_bot_s = yc - 0.5 * tot_h
            site_box[s_idx] = (y_bot_s, y_top_s)
            cur = y_top_s
            for e in s_inc:
                e["y0_top"] = cur
                e["y0_bot"] = cur - float(e["thick"])
                cur -= float(e["thick"])
            cur -= gap
            for e in s_dec:
                e["y0_top"] = cur
                e["y0_bot"] = cur - float(e["thick"])
                cur -= float(e["thick"])

        for tid in ordered_traits:
            t_inc = sorted(
                [e for e in edges if e["tid"] == tid and e["dir"] == "inc"],
                key=lambda e: int(e["s_idx"]),
            )
            t_dec = sorted(
                [e for e in edges if e["tid"] == tid and e["dir"] == "dec"],
                key=lambda e: int(e["s_idx"]),
            )
            _y_bot_t, y_top_t = trait_box[tid]
            gap = dir_split_gap if (t_inc and t_dec) else 0.0
            cur = y_top_t
            for e in t_inc:
                e["y1_top"] = cur
                e["y1_bot"] = cur - float(e["thick"])
                cur -= float(e["thick"])
            cur -= gap
            for e in t_dec:
                e["y1_top"] = cur
                e["y1_bot"] = cur - float(e["thick"])
                cur -= float(e["thick"])

        polylines: list[list[tuple[float, float]]] = []
        bubble_specs: list[tuple[float, float, float, str]] = []
        site_colors_ordered: list[tuple[str, str]] = []
        oxy_sym_r = 0.056

        for s_idx, (ry, reg_data, (_, _, (nx0, ny0), n_wps)) in enumerate(
            zip(site_ys, regions, ORIG_HEAD_TO_TOE, strict=True)
        ):
            solid_col, badge_txt_col = DISTINCT_SYSTEM_PALETTE[reg_data.organ_system]
            site_colors_ordered.append((solid_col, badge_txt_col))
            ax0, ay0 = map_sil_xy(nx0, ny0)
            wps = tuple(map_sil_xy(wx, wy) for wx, wy in n_wps)
            rad_b = scaled_bubble_radius_in(reg_data.profiles, max_prof)
            bubble_specs.append((ax0, ay0, rad_b, reg_data.region))

            if s_idx % 2 == 1:
                ax.add_patch(
                    Rectangle(
                        (col_site_x - 0.03, float(ry) - 0.5 * row_h),
                        (sankey_x0 - col_site_x) + 0.03,
                        row_h,
                        facecolor="#f8fafc",
                        edgecolor="none",
                        zorder=0.2,
                    )
                )

            ax.add_patch(
                Circle(
                    (ax0, ay0),
                    rad_b + 0.012,
                    facecolor="white",
                    edgecolor="none",
                    alpha=0.92,
                    zorder=3.8,
                )
            )
            ax.add_patch(
                Circle(
                    (ax0, ay0),
                    rad_b,
                    facecolor=solid_col,
                    edgecolor="#0f172a",
                    linewidth=0.70,
                    alpha=0.96,
                    zorder=4.2,
                )
            )

            first_target = wps[0] if wps else (elbow_x, float(ry))
            dist = math.dist((ax0, ay0), first_target)
            sx = ax0 + rad_b * (first_target[0] - ax0) / dist
            sy = ay0 + rad_b * (first_target[1] - ay0) / dist
            pts = [(sx, sy), *wps, (elbow_x, float(ry)), (end_x, float(ry))]
            polylines.append(pts)
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color="#64748b", lw=0.68, zorder=3.9)

            badge_w, badge_h = 0.175, 0.148
            ax.add_patch(
                Rectangle(
                    (col_site_x, float(ry) - 0.5 * badge_h),
                    badge_w,
                    badge_h,
                    facecolor=solid_col,
                    edgecolor="#0f172a",
                    linewidth=0.58,
                    zorder=3.6,
                )
            )
            ax.text(
                col_site_x + 0.5 * badge_w,
                float(ry),
                f"{s_idx + 1}",
                ha="center",
                va="center",
                fontsize=6.5,
                fontweight="bold",
                color=badge_txt_col,
                zorder=4.2,
            )

            lbl_t = ax.text(
                col_site_x + badge_w + 0.045,
                float(ry),
                reg_data.region,
                ha="left",
                va="center",
                fontsize=6.65,
                fontweight="bold" if reg_data.region == "Feces (stool)" else "normal",
                color="#0f172a",
                zorder=4.0,
            )

            canvas.draw()
            bb_site = lbl_t.get_window_extent(renderer=canvas.get_renderer())
            x_lbl_end = float(ax.transData.inverted().transform((bb_site.x1, 0.0))[0]) + 0.04
            if x_lbl_end < oxy_cx - oxy_sym_r - 0.04:
                ax.plot(
                    [x_lbl_end, oxy_cx - oxy_sym_r - 0.035],
                    [float(ry), float(ry)],
                    color="#cbd5e1",
                    lw=0.60,
                    linestyle=":",
                    zorder=2.0,
                )

            draw_oxygen_circle(
                ax,
                oxy_cx,
                float(ry),
                radius=oxy_sym_r,
                kind=reg_data.oxygen_symbol,
                lw=0.95,
                zorder=4.5,
            )

            yb_s, yt_s = site_box[s_idx]
            ax.add_patch(
                Rectangle(
                    (sankey_x0, yb_s),
                    site_bar_w,
                    yt_s - yb_s,
                    facecolor=solid_col,
                    edgecolor="#0f172a",
                    linewidth=0.58,
                    zorder=5.0,
                )
            )

        # Verify zero leader-line crossings
        for i in range(len(polylines)):
            segs_i = [(polylines[i][k], polylines[i][k + 1]) for k in range(len(polylines[i]) - 1)]
            for j in range(i + 1, len(polylines)):
                segs_j = [
                    (polylines[j][k], polylines[j][k + 1]) for k in range(len(polylines[j]) - 1)
                ]
                for sa in segs_i:
                    for sb in segs_j:
                        if segments_properly_intersect(sa[0], sa[1], sb[0], sb[1]):
                            b_i = bubble_specs[i][3]
                            b_j = bubble_specs[j][3]
                            raise ValueError(f"Leader line crossing between {b_i} and {b_j}")

        # Draw Sankey ribbons (all strokes >= 0.56 pt)
        x_port_left = sankey_x0 + site_bar_w
        x_port_right = sankey_x1
        for e in sorted(edges, key=lambda d: (-float(d["thick"]), 0 if d["dir"] == "dec" else 1)):
            is_inc = e["dir"] == "inc"
            fcol = RED_INC if is_inc else BLUE_DEC
            ecol = RED_TEXT if is_inc else BLUE_TEXT
            z_rib = 2.4 + 0.001 * (140 - int(e["diseases"]))
            ax.add_patch(
                make_sankey_ribbon_patch(
                    x_port_left,
                    float(e["y0_bot"]),
                    float(e["y0_top"]),
                    x_port_right,
                    float(e["y1_bot"]),
                    float(e["y1_top"]),
                    facecolor=fcol,
                    edgecolor=ecol,
                    alpha=0.45,
                    lw=0.56,
                    zorder=z_rib,
                )
            )

        # Draw Right-Hand Trait Bars, Labels, and 15-Cell Connected-Site Mini-Heatmaps
        cell_step = 0.131
        cell_w = 0.124
        cell_h = 0.134

        for tid in ordered_traits:
            yb_t, yt_t = trait_box[tid]
            ymid_slot = trait_mid_y[tid]
            inc_h = trait_inc_h[tid]
            dec_h = trait_dec_h[tid]

            if inc_h > 0:
                ax.add_patch(
                    Rectangle(
                        (sankey_x1, yt_t - inc_h),
                        trait_bar_w,
                        inc_h,
                        facecolor=RED_INC,
                        edgecolor="#0f172a",
                        linewidth=0.58,
                        zorder=5.0,
                    )
                )
            if dec_h > 0:
                ax.add_patch(
                    Rectangle(
                        (sankey_x1, yb_t),
                        trait_bar_w,
                        dec_h,
                        facecolor=BLUE_DEC,
                        edgecolor="#0f172a",
                        linewidth=0.58,
                        zorder=5.0,
                    )
                )

            ax.text(
                col_trait_x,
                ymid_slot + 0.078,
                DISPLAY_LABELS[tid],
                ha="left",
                va="center",
                fontsize=6.85,
                fontweight="bold",
                color="#0f172a",
                zorder=5.0,
            )

            tied_sites = {int(e["s_idx"]) for e in edges if e["tid"] == tid}
            hm_y0 = ymid_slot - 0.128
            for s_idx in range(n_sites):
                cx = col_trait_x + s_idx * cell_step
                is_tied = s_idx in tied_sites
                scol, stxt_col = site_colors_ordered[s_idx]
                ax.add_patch(
                    Rectangle(
                        (cx, hm_y0),
                        cell_w,
                        cell_h,
                        facecolor=scol if is_tied else "#f1f5f9",
                        edgecolor="#0f172a" if is_tied else "#cbd5e1",
                        linewidth=0.58 if is_tied else 0.56,
                        zorder=4.8 if is_tied else 4.1,
                    )
                )
                if is_tied:
                    ax.text(
                        cx + 0.5 * cell_w,
                        hm_y0 + 0.5 * cell_h,
                        f"{s_idx + 1}",
                        ha="center",
                        va="center",
                        fontsize=6.5,
                        fontweight="bold",
                        color=stxt_col,
                        zorder=5.2,
                    )

        report = verify_placed_legibility(fig, placed_width_in=PLACED_WIDTH_IN)
        return fig, report


def save_figure(fig: Figure, output_dir: Path, stem: str) -> dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    saved: dict[str, Path] = {}
    style: dict[RcKeyType, Any] = {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": f"mtp-{stem}-v3",
    }

    with mpl.rc_context(style):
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
        help="Directory containing anatomy_15site_three_arm_summary.tsv and detail TSV.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Output directory for fig_anatomy_15site_fig1_sankey.{png,pdf,svg}.",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    fig, report = build_figure_1(Path(args.tables_dir))
    saved = save_figure(fig, Path(args.output_dir), "fig_anatomy_15site_fig1_sankey")
    print(f"Figure 1 legibility at {report.placed_width_in} in: {report}")
    for ext, path in saved.items():
        print(f"  {ext}: {path} ({path.stat().st_size / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
