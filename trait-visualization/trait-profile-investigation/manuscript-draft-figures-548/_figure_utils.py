"""Shared legibility checks and deterministic figure export for 548-study manuscript figures.

Used by ``draw_fig1_anatomy_15site_sankey.py`` and ``draw_fig8_and_figS7_landscapes.py``
(#2976, #3007, #3008) so that placed-width typography, stroke floors, bounding-box
containment, leader-line crossings, leader-line-against-text intersections, and
text-against-marker collisions are verified identically across all four figures.
"""

from __future__ import annotations

import io
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import PathCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Annotation, Text
from matplotlib.typing import RcKeyType
from PIL import Image

FIG_W_IN = 7.0
PLACED_WIDTH_IN = 6.5
PNG_DPI = 300
MAX_PNG_BYTES = 480 * 1024
LEADER_GID_PREFIX = "leader:"


@dataclass(frozen=True)
class PlacedLegibilityReport:
    """Measured typography, stroke, containment, and collision counts at placed width."""

    drawn_width_in: float
    drawn_height_in: float
    placed_width_in: float
    min_font_drawn_pt: float
    min_font_placed_pt: float
    min_stroke_drawn_pt: float
    min_stroke_placed_pt: float
    text_count: int
    text_overlap_count: int
    leader_crossing_count: int
    marker_overlap_count: int
    out_of_bounds_count: int


def segments_intersect(
    p1: tuple[float, float],
    p2: tuple[float, float],
    q1: tuple[float, float],
    q2: tuple[float, float],
) -> bool:
    """Return True when open segments ``(p1, p2)`` and ``(q1, q2)`` properly cross."""

    def orient(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    o1, o2 = orient(p1, p2, q1), orient(p1, p2, q2)
    o3, o4 = orient(q1, q2, p1), orient(q1, q2, p2)
    return (o1 * o2 < -1e-6) and (o3 * o4 < -1e-6)


def segment_hits_box(
    p1: tuple[float, float],
    p2: tuple[float, float],
    box: tuple[float, float, float, float],
) -> bool:
    """Return True when segment ``(p1, p2)`` enters or crosses ``(x0, y0, x1, y1)``."""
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
    return any(segments_intersect(p1, p2, ea, eb) for ea, eb in edges)


def verify_placed_legibility(
    fig: Figure,
    *,
    placed_width_in: float = PLACED_WIDTH_IN,
    check_scatter_markers: bool = True,
) -> PlacedLegibilityReport:
    """Verify font, stroke, bounds, and zero text/leader/marker collisions at placed width."""
    canvas: Any = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    w_in, h_in = (float(v) for v in fig.get_size_inches())
    scale = placed_width_in / w_in
    dpi = float(fig.dpi)
    max_x_px = w_in * dpi
    max_y_px = h_in * dpi

    texts: list[tuple[Text, str, float, tuple[float, float, float, float]]] = []
    # Each leader entry is (owner_label_or_gid, owner_text_artist_or_none, list_of_segments)
    leaders: list[
        tuple[str, Text | None, list[tuple[tuple[float, float], tuple[float, float]]]]
    ] = []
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
        texts.append((artist, txt, fs, (bb.x0 + 0.75, bb.y0 + 0.75, bb.x1 - 0.75, bb.y1 - 0.75)))
        if isinstance(artist, Annotation) and artist.arrow_patch is not None:
            strokes.append(float(artist.arrow_patch.get_linewidth()))
            verts = np.asarray(artist.arrow_patch.get_path().vertices, dtype=float)
            if verts.shape[0] >= 2:
                pts = artist.arrow_patch.get_patch_transform().transform(verts)
                p0 = (float(pts[0][0]), float(pts[0][1]))
                p1 = (float(pts[-1][0]), float(pts[-1][1]))
                leaders.append((txt, artist, [(p0, p1)]))

    for line in fig.findobj(Line2D):
        if not line.get_visible():
            continue
        lw = float(line.get_linewidth())
        if lw > 0.0 and line.get_linestyle() not in ("None", "none", ""):
            strokes.append(lw)
        mew = float(line.get_markeredgewidth())
        if line.get_marker() not in ("None", "none", "", None) and mew > 0.0:
            strokes.append(mew)
        gid = line.get_gid()
        if isinstance(gid, str) and gid.startswith(LEADER_GID_PREFIX):
            xy = np.asarray(line.get_xydata(), dtype=float)
            if xy.shape[0] >= 2:
                px_pts = line.get_transform().transform(xy)
                segs = [
                    (
                        (float(px_pts[k][0]), float(px_pts[k][1])),
                        (float(px_pts[k + 1][0]), float(px_pts[k + 1][1])),
                    )
                    for k in range(px_pts.shape[0] - 1)
                ]
                leaders.append((gid, None, segs))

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
        _, t_i, _, (ax0, ay0, ax1, ay1) = texts[i]
        for j in range(i + 1, len(texts)):
            _, t_j, _, (bx0, by0, bx1, by1) = texts[j]
            if ax0 < bx1 and ax1 > bx0 and ay0 < by1 and ay1 > by0:
                raise ValueError(f"Overlapping text boxes: {t_i!r} and {t_j!r}")

    for i in range(len(leaders)):
        l_i, owner_i, segs_i = leaders[i]
        for j in range(i + 1, len(leaders)):
            l_j, _, segs_j = leaders[j]
            for sa0, sa1 in segs_i:
                for sb0, sb1 in segs_j:
                    if segments_intersect(sa0, sa1, sb0, sb1):
                        raise ValueError(f"Crossing leader lines: {l_i!r} and {l_j!r}")
        for t_artist, t_txt, _, box in texts:
            if owner_i is not None and t_artist is owner_i:
                continue
            for sa0, sa1 in segs_i:
                if segment_hits_box(sa0, sa1, box):
                    raise ValueError(f"Leader line for {l_i!r} crosses text box {t_txt!r}")

    if check_scatter_markers:
        for ax in fig.axes:
            marker_px: list[tuple[float, float, float]] = []
            for artist_coll in ax.collections:
                if not artist_coll.get_visible() or not isinstance(artist_coll, PathCollection):
                    continue
                pc_any: Any = artist_coll
                raw_offs = np.asarray(pc_any.get_offsets(), dtype=float)
                if raw_offs.size == 0:
                    continue
                offs_px = pc_any.get_offset_transform().transform(raw_offs)
                sizes = np.asarray(pc_any.get_sizes(), dtype=float)
                if sizes.size == 0:
                    continue
                for idx_pt, (mx, my) in enumerate(offs_px):
                    area_pt2 = float(sizes[min(idx_pt, sizes.size - 1)])
                    if area_pt2 <= 0.0:
                        continue
                    # Multiply equal-area radius by 1.15 so triangle and diamond tips are covered
                    rad_px = math.sqrt(area_pt2 / math.pi) * (dpi / 72.0) * 1.15
                    marker_px.append((float(mx), float(my), rad_px))

            if not marker_px:
                continue
            for artist in ax.texts:
                if not artist.get_visible():
                    continue
                txt = artist.get_text().strip()
                if not txt:
                    continue
                bb = Text.get_window_extent(artist, renderer=renderer)
                bx0, by0, bx1, by1 = bb.x0 + 0.75, bb.y0 + 0.75, bb.x1 - 0.75, bb.y1 - 0.75
                for mx, my, rad_px in marker_px:
                    cx = min(max(mx, bx0), bx1)
                    cy = min(max(my, by0), by1)
                    if math.hypot(mx - cx, my - cy) < rad_px:
                        raise ValueError(f"Text box {txt!r} overlaps a plotted data marker")

    min_f_drawn = min(fs for _, _, fs, _ in texts)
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
        leader_crossing_count=0,
        marker_overlap_count=0,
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


def save_figure(
    fig: Figure,
    output_dir: Path,
    stem: str,
    *,
    svg_salt: str | None = None,
) -> dict[str, Path]:
    """Save ``fig`` as size-capped 300-DPI PNG, Type-42 PDF, and editable-text LF SVG."""
    output_dir.mkdir(parents=True, exist_ok=True)
    saved: dict[str, Path] = {}
    style: dict[RcKeyType, Any] = {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": svg_salt if svg_salt is not None else f"mtp-{stem}-v4",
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
