"""Slide-shaped versions of the Table 1 trait maps (#2637).

``just table1-trait-maps`` draws its maps for the page: tall, under a header of statements,
with labels no one can read at slide size. This module draws the same cells for the deck's
wide figure box: condition lists wrap into side-by-side panels, every label is at least as
large as the slide's caveat text, and the header's statements go to the slide's caveat and
to this module's provenance record.

The cells are not a second analysis. The matrix is rebuilt by the maps' own code with the
maps' own defaults and must reproduce, byte for byte, the tables ``just table1-trait-maps``
wrote; otherwise nothing is drawn. The colour ranges and the row selection are the maps'.
"""

from __future__ import annotations

import argparse
import functools
import importlib.metadata
import itertools
import json
import math
import tempfile
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from mtp import table1_trait_maps
from mtp.guild_maps import (
    OTHER_LABEL,
    GuildMatrix,
    _upper_range,
    build_figure_matrix,
    pair_exclusion_note,
    subset_matrix,
    write_matrix_outputs,
)
from mtp.paths import REPO_ROOT, file_sha256
from mtp.provenance_paths import PortablePaths, assert_portable_text
from mtp.table1_trait_maps import (
    FOCUS_PANELS,
    OUTPUT_PREFIX,
    TRAIT_ORDER,
    heatmap_axis_label,
    missing_condition_note,
    missing_conditions,
)
from mtp.trait_guilds import (
    TABLE1_TRAIT_COLORS,
    TABLE1_TRAITS,
    PairExclusion,
    drop_zero_total_pairs,
    load_profiles,
    read_bugsigdb_vintage,
)
from mtp.trait_key_policy import read_recorded_member_ids

SLIDES_DIR = "data/derived/table1_map_slides/"
PROVENANCE_NAME = "table1_map_slides_provenance.json"
TABLES_DIR = "data/derived/table1_traits/"
TABLES = {
    name: f"{TABLES_DIR}{OUTPUT_PREFIX}_{name}.tsv"
    for name in (
        "condition_body_site_matrix",
        "condition_body_site_study_counts",
        "condition_body_site_cell_status",
        "condition_row_clusters",
    )
}
#: What the images are drawn from, under the input root.
INPUT_FILES = {
    "profiles": "data/derived/study_trait_profiles_wide.tsv",
    "experiments": "data/derived/experiments.tsv",
    "column_metadata": "data/derived/taxa_trait_matrix_columns.tsv",
    "bugsigdb_dump": "data/raw/full_dump.csv",
    **TABLES,
}
#: The quantile the publication maps cut each trait's colour range at.
RANGE_QUANTILE = 0.98

# The slide's figure box is 1520 px wide and about 570 px high under a two-line title. One
# drawing unit is one slide pixel, so a font size here is its size on the slide; the slide's
# caveat text is 17 px.
WIDTH, HEIGHT = 1520.0, 570.0
CAVEAT_PX = 17.0
GUTTER = 26.0
MARGIN = 3.0
# Arial is what the maps are laid out for. Liberation Sans has its widths; matplotlib ships
# DejaVu Sans, which is too wide for the combined map, so the recipe refuses it there (#2651)
FONTS = ("Arial", "Liberation Sans", "DejaVu Sans")
INK = "#142335"
DIRECTIONS = (("inc", "+"), ("dec", "\N{MINUS SIGN}"))


@dataclass(frozen=True)
class Layout:
    """How one map is laid out: side-by-side panels, and whether each row is one drawn
    condition-site cell grouped under its body site (``listed``) or one condition across
    every site block."""

    panels: int
    listed: bool
    font: float = 17.5
    # Print each share in its cell and name the traits above the columns
    printed: bool = False


LAYOUTS = {
    "condition_body_site_heatmap": Layout(panels=3, listed=True),
    "focus_feces": Layout(panels=2, listed=False),
    "focus_feces_other": Layout(panels=2, listed=False),
    "focus_cervical": Layout(panels=1, listed=True, font=21.0, printed=True),
    "focus_oral": Layout(panels=1, listed=True, font=21.0, printed=True),
}


def figure_name(name: str) -> str:
    return f"table1_map_{name}.png"


@dataclass(frozen=True)
class Line:
    """One line of a panel: a body-site heading (no cells), or a condition's cells."""

    label: str
    site: str | None = None
    values: tuple[float | None, ...] = ()
    gap_before: bool = False

    @property
    def heading(self) -> bool:
        return not self.values


def map_lines(cut: GuildMatrix, *, listed: bool) -> list[Line]:
    """The lines a map draws, in the matrix's row order."""
    if not listed:
        return [
            Line(
                condition,
                values=tuple(cut.values[row]),
                gap_before=row > 0 and cut.row_clusters[row] != cut.row_clusters[row - 1],
            )
            for row, condition in enumerate(cut.conditions)
        ]
    lines = []
    for site in cut.body_sites:
        columns = [i for i, name in enumerate(cut.columns) if name.split("|", 1)[0] == site]
        drawn = [
            Line(condition, site, tuple(cut.values[row][i] for i in columns))
            for row, condition in enumerate(cut.conditions)
            if any(cut.values[row][i] is not None for i in columns)
        ]
        lines += [Line(site, site), *drawn]
    return lines


def line_units(line: Line, first: bool) -> float:
    return 1.4 if line.gap_before and not first else 1.0


def fill_panels(lines: Sequence[Line], capacity: float) -> list[list[Line]]:
    """Fill panels top to bottom; a body site that runs on repeats its heading, and a
    heading never ends a panel."""
    panels: list[list[Line]] = [[]]
    used = 0.0
    for line in lines:
        need = line_units(line, not panels[-1]) + (1.0 if line.heading else 0.0)
        if panels[-1] and used + need > capacity:
            panels.append([])
            used = 0.0
            if line.site and not line.heading:
                panels[-1].append(Line(f"{line.site} (continued)", line.site))
                used = 1.0
        used += line_units(line, not panels[-1])
        panels[-1].append(line)
    return panels


def wrap_lines(lines: Sequence[Line], panels: int) -> list[list[Line]]:
    """The shortest panels that hold every line in at most ``panels`` of them."""
    for capacity in itertools.count(max(3, len(lines) // panels)):
        filled = fill_panels(lines, capacity)
        if len(filled) <= panels:
            return filled
    raise AssertionError("unreachable")


def colour_ranges(matrix: GuildMatrix) -> dict[str, float]:
    """Each trait's colour-range top, over the full matrix as the publication maps take it."""
    return {
        trait: _upper_range(
            [
                value
                for row in matrix.values
                for column, value in zip(matrix.columns, row, strict=True)
                if value is not None and column.split("|", 1)[1].rsplit("_", 1)[0] == trait
            ],
            RANGE_QUANTILE,
        )
        for trait in TRAIT_ORDER
    }


def cell_colour(trait: str, value: float, top: float) -> str:
    """White to the trait's colour, saturating at the top of its range."""
    share = min(1.0, max(0.0, value / top))
    channels = bytes.fromhex(TABLE1_TRAIT_COLORS[trait].removeprefix("#"))
    return "#" + "".join(f"{round(255 + (c - 255) * share):02x}" for c in channels)


def percent(value: float) -> str:
    """Two significant digits without an exponent, zeros kept: 0.50%, not 0.5%."""
    share = float(f"{100 * value:.1e}")
    decimals = max(0, 1 - math.floor(math.log10(share))) if share else 0
    return f"{share:.{decimals}f}%"


def contrast(colour: str, other: str) -> float:
    """The WCAG contrast ratio of two hex colours."""

    def luminance(value: str) -> float:
        parts = [channel / 255 for channel in bytes.fromhex(value.removeprefix("#"))]
        linear = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in parts]
        return 0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2]

    dark, light = sorted((luminance(colour), luminance(other)))
    return (light + 0.05) / (dark + 0.05)


@functools.cache
def font_family() -> str:
    from matplotlib.font_manager import get_font_names

    installed = set(get_font_names())
    return next((name for name in FONTS if name in installed), FONTS[-1])


def text_width(text: str, size: float, weight: str = "normal") -> float:
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import text_to_path

    prop = FontProperties(family=font_family(), weight=weight, size=size)
    return float(text_to_path.get_text_width_height_descent(text, prop, ismath=False)[0])


def draw(
    cut: GuildMatrix,
    layout: Layout,
    ranges: dict[str, float],
    labels: dict[str, str],
    png: Path,
) -> dict[str, Any]:
    """Draw one map as PNG and SVG and return what was measured: the label size in slide
    pixels, the cell size, and whether anything ran out of room."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    size = layout.font
    panels = wrap_lines(map_lines(cut, listed=layout.listed), layout.panels)
    sites = [""] if layout.listed else cut.body_sites
    block = 2 * len(TRAIT_ORDER)
    site_gap = 14.0
    panel_width = (WIDTH - 2 * MARGIN - GUTTER * (len(panels) - 1)) / len(panels)
    rows = [line for panel in panels for line in panel if not line.heading]
    label_width = max(text_width(line.label, size) for line in rows) + 8
    cell = (panel_width - label_width - site_gap * (len(sites) - 1)) / (block * len(sites))
    line_height = size * 1.18
    header = line_height * (3 if layout.printed else (2 if layout.listed else 3))
    legend = 2 * line_height + 8
    units = max(sum(line_units(line, i == 0) for i, line in enumerate(panel)) for panel in panels)
    row_height = min((HEIGHT - header - legend) / units, 46.0)
    height = header + legend + row_height * units
    # Text must not touch the line above it, nor a direction mark its neighbour
    fits = row_height >= size * 1.02 and cell >= text_width("+", size) + 1

    with matplotlib.rc_context({"font.family": font_family(), "svg.hashsalt": "table1-map-slides"}):
        figure = plt.figure(figsize=(WIDTH / 72, height / 72), dpi=72)
        ax = figure.add_axes((0, 0, 1, 1))
        ax.set_xlim(0, WIDTH)
        ax.set_ylim(height, 0)
        ax.axis("off")

        def write(x: float, y: float, text: str, ha: str = "center", **style: Any) -> None:
            style = {"fontsize": size, "color": INK, **style}
            ax.text(x, y, text, ha=ha, va="center_baseline", **style)

        for index, panel in enumerate(panels):
            left = MARGIN + index * (panel_width + GUTTER)
            for number, site in enumerate(sites):
                start = left + label_width + number * (block * cell + site_gap)
                if site:
                    write(start + block * cell / 2, line_height / 2, site, fontweight="bold")
                columns = slice(number * block, (number + 1) * block)
                if all(v is None for line in panel for v in line.values[columns]):
                    # A site block that runs on into a panel where nothing is drawn in it
                    write(start + block * cell / 2, header + row_height / 2, "no drawn cell")
                    continue
                for position, trait in enumerate(TRAIT_ORDER):
                    x = start + 2 * position * cell
                    if layout.printed:
                        words = labels[trait].split(" ")
                        middle = (len(words) + 1) // 2
                        for row, part in enumerate((words[:middle], words[middle:])):
                            write(x + cell, line_height * (row + 0.5), " ".join(part))
                    else:
                        write(x + cell, header - 1.5 * line_height, str(position + 1))
                    for side, (_key, mark) in enumerate(DIRECTIONS):
                        write(x + (side + 0.5) * cell, header - 0.5 * line_height, mark)
            y = header
            for row, line in enumerate(panel):
                y += (line_units(line, row == 0) - 1) * row_height
                centre = y + row_height / 2
                if line.heading:
                    write(left, centre, line.label, ha="left", fontweight="bold")
                else:
                    write(left + label_width - 6, centre, line.label, ha="right")
                for column, value in enumerate(line.values):
                    if value is None:
                        continue
                    trait = TRAIT_ORDER[column % block // 2]
                    x = left + label_width + column * cell + column // block * site_gap
                    colour = cell_colour(trait, value, ranges[trait])
                    ax.add_patch(
                        Rectangle(
                            (x, y), cell, row_height, facecolor=colour, edgecolor="#c9d4df", lw=0.5
                        )
                    )
                    if layout.printed:
                        write(
                            x + cell / 2,
                            centre,
                            percent(value),
                            fontsize=size - 2,
                            color=max((INK, "#ffffff"), key=lambda ink: contrast(ink, colour)),
                        )
                y += row_height

        # The key: what the marks and numbers mean, and each trait's own colour range
        key = [
            (
                labels[trait] if layout.printed else f"{i}  {labels[trait]}",
                f"≥{percent(ranges[trait])}",
                trait,
            )
            for i, trait in enumerate(TRAIT_ORDER, start=1)
        ]
        key_size = min(size, 17.5)
        marks = ("+ increased", "\N{MINUS SIGN} decreased")
        widths = [max(text_width(name, key_size), 120.0) for name, _top, _trait in key]
        marks_width = max(text_width(mark, key_size) for mark in marks)
        gap = (WIDTH - 2 * MARGIN - marks_width - sum(widths)) / len(key)
        fits = fits and gap >= 8
        first, second = height - 1.55 * line_height, height - 0.5 * line_height
        x = MARGIN
        for y_mark, mark in zip((first, second), marks, strict=True):
            write(x, y_mark, mark, ha="left", fontsize=key_size)
        x = MARGIN + marks_width + gap
        for (name, top, trait), width in zip(key, widths, strict=True):
            write(x, first, name, ha="left", fontsize=key_size)
            write(x, second, "0", ha="left", fontsize=key_size)
            bar = 120.0 - 14 - text_width(top, key_size) - 6
            steps = 24
            for step in range(steps):
                ax.add_patch(
                    Rectangle(
                        (x + 14 + step * bar / steps, second - 7),
                        bar / steps + 0.3,
                        14,
                        facecolor=cell_colour(trait, (step + 0.5) / steps, 1.0),
                        lw=0,
                    )
                )
            write(x + 14 + bar + 4, second, top, ha="left", fontsize=key_size)
            x += width + gap
        figure.savefig(png, dpi=144)
        figure.savefig(png.with_suffix(".svg"), metadata={"Date": None})
        plt.close(figure)
    smallest = min(size, key_size, size - 2 if layout.printed else size)
    return {
        "label_px": smallest,
        "row_px": round(row_height, 2),
        "cell_px": round(cell, 2),
        "height_px": round(height, 1),
        "panels": len(panels),
        "fits": fits,
    }


@dataclass(frozen=True)
class Maps:
    """The publication maps' matrix and cuts, with what their headers state."""

    matrix: GuildMatrix
    cuts: dict[str, GuildMatrix]
    missing: dict[str, str]
    exclusion: PairExclusion


def load_maps(root: Path) -> Maps:
    """Rebuild the matrix as ``just table1-trait-maps`` builds it, and its focus cuts."""
    options = table1_trait_maps.build_parser().parse_args([])
    profiles, _stats = load_profiles(
        root / INPUT_FILES["profiles"],
        root / INPUT_FILES["experiments"],
        TABLE1_TRAITS,
        human_only=not options.include_non_human,
    )
    exclusion = drop_zero_total_pairs(profiles)
    matrix = build_figure_matrix(
        exclusion.profiles,
        max_conditions=options.max_conditions,
        max_body_sites=options.max_body_sites,
        min_studies=options.min_studies,
        n_clusters=options.row_clusters,
        guild_order=TRAIT_ORDER,
        include_other_conditions=options.include_other_conditions,
        include_other_body_sites=not options.drop_other_body_sites,
        mark_no_signal=options.mark_no_signal,
        min_site_conditions=options.min_site_conditions,
    )
    corpus = {profile.condition for profile in exclusion.profiles if profile.condition}
    loaded = {profile.condition for profile in profiles if profile.condition}
    cuts = {"condition_body_site_heatmap": matrix}
    missing = {}
    for panel in FOCUS_PANELS:
        name = f"focus_{panel.slug}"
        cuts[name] = subset_matrix(matrix, conditions=panel.conditions, sites=panel.sites)
        note = missing_condition_note(
            missing_conditions(
                panel.conditions or (),
                corpus_conditions=corpus,
                drawn_conditions=cuts[name].conditions,
                blank_conditions=matrix.dropped_empty_conditions,
                pooled_conditions={
                    label
                    for pool in matrix.pooled
                    if pool.kind == "condition" and pool.bucketed
                    for label in pool.pooled_names
                },
                combined_conditions=matrix.conditions,
                site_dropped_conditions=matrix.dropped_site_conditions,
                zero_total_conditions=loaded - corpus,
            ),
            max_conditions=options.max_conditions,
            min_studies=options.min_studies,
        )
        if note:
            missing[name] = note
    return Maps(matrix, cuts, missing, exclusion)


def changed_tables(matrix: GuildMatrix, root: Path) -> list[str]:
    """The written tables this matrix does not reproduce byte for byte."""
    with tempfile.TemporaryDirectory() as folder:
        return [
            f"{TABLES_DIR}{path.name}"
            for path in write_matrix_outputs(matrix, Path(folder), OUTPUT_PREFIX)
            if not (root / TABLES_DIR / path.name).exists()
            or (root / TABLES_DIR / path.name).read_bytes() != path.read_bytes()
        ]


def map_counts(cut: GuildMatrix, ranges: dict[str, float]) -> dict[str, Any]:
    """What a map draws and leaves out, for the slide's caveat."""
    values = [
        (column.split("|", 1)[1].rsplit("_", 1)[0], value)
        for row in cut.values
        for column, value in zip(cut.columns, row, strict=True)
        if value is not None
    ]
    pools = {pool.kind: pool for pool in cut.pooled}
    return {
        "conditions": len(cut.conditions),
        "body_sites": list(cut.body_sites),
        "values": len(values),
        "saturated": sum(value > ranges[trait] for trait, value in values),
        "other_drawn": OTHER_LABEL in cut.body_sites,
        "left_out": {
            kind: {
                "labels": pool.pooled_labels,
                "total": pool.kept_labels + pool.pooled_labels,
                "profile_percent": round(pool.pooled_share),
            }
            for kind, pool in pools.items()
        },
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument(
        "--input-root",
        type=Path,
        default=REPO_ROOT,
        help="Checkout whose data the deck reads; the images are written into it",
    )
    parser.add_argument("--code-commit", default="", help="Supplied by the Justfile recipe")
    args = parser.parse_args(argv)
    root: Path = args.input_root.resolve()

    maps = load_maps(root)
    changed = changed_tables(maps.matrix, root)
    if changed:
        parser.error(
            f"{', '.join(changed)}: not what this code builds from {root}; run "
            "`just table1-trait-maps` there first"
        )
    labels_by_id = read_recorded_member_ids(root / INPUT_FILES["column_metadata"])
    labels = {trait: heatmap_axis_label(trait, labels_by_id) for trait in TRAIT_ORDER}
    ranges = colour_ranges(maps.matrix)
    output = root / SLIDES_DIR
    output.mkdir(parents=True, exist_ok=True)
    # Never beside images it does not describe
    (output / PROVENANCE_NAME).unlink(missing_ok=True)
    figures: dict[str, Any] = {}
    written: list[Path] = []
    for name, layout in LAYOUTS.items():
        png = output / figure_name(name)
        drawn = draw(maps.cuts[name], layout, ranges, labels, png)
        if not drawn.pop("fits") or drawn["label_px"] < CAVEAT_PX:
            parser.error(
                f"{name}: its labels do not fit a slide at {CAVEAT_PX:g} px in {font_family()}; "
                f"install {FONTS[0]} if it is another font: {drawn}"
            )
        figures[name] = {
            **map_counts(maps.cuts[name], ranges),
            "missing_note": maps.missing.get(name),
            "layout": drawn,
        }
        written += [png, png.with_suffix(".svg")]
    record = output / PROVENANCE_NAME
    portable = PortablePaths.create(record, [root / rel for rel in INPUT_FILES.values()], root=root)
    text = json.dumps(
        {
            "code_commit": args.code_commit,
            "path_basis": portable.declaration,
            "inputs": {
                name: {"path": portable.encode(root / rel), "sha256": file_sha256(root / rel)}
                for name, rel in INPUT_FILES.items()
            },
            "bugsigdb_vintage": read_bugsigdb_vintage(root / INPUT_FILES["bugsigdb_dump"]),
            "range_quantile": RANGE_QUANTILE,
            "colour_range_tops": ranges,
            "excluded_pairs": maps.exclusion.zero_total_experiments,
            "statements": [
                "Each cell is a mean trait fraction, averaged within study then across studies, "
                "as a percentage of the profile's summed trait-assertion counts (taxonomic "
                "rollups can count one reported taxon many times), not of its taxa.",
                "Each trait has its own colour range, the one the publication maps use, cut at "
                f"the {RANGE_QUANTILE:.0%} quantile of observed cells; cells above it saturate.",
                "Rows keep the publication map's order, clustered by Euclidean distance into "
                f"{len(set(maps.matrix.row_clusters))} groups. Gaps separate the groups where rows "
                "are not listed by body site.",
                pair_exclusion_note(maps.exclusion),
                "Annotation shares do not measure patient traits or exposure.",
                "Directions are curated signature labels.",
            ],
            "figures": figures,
            "font": font_family(),
            "outputs": {path.name: file_sha256(path) for path in written},
            "versions": {"matplotlib": importlib.metadata.version("matplotlib")},
        },
        indent=1,
    )
    assert_portable_text(text)
    record.write_text(text + "\n", encoding="utf-8")
    for path in (*written, record):
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
