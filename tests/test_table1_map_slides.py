"""The slide-shaped Table 1 maps draw the publication maps' cells (#2637)."""

from __future__ import annotations

import csv
import html
import json
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pytest

from mtp import table1_map_slides as slides
from mtp import table1_trait_maps
from mtp.guild_maps import GuildMatrix
from mtp.paths import file_sha256
from mtp.table1_trait_maps import TRAIT_ORDER
from mtp.trait_guilds import TABLE1_TRAIT_COLORS, TABLE1_TRAITS

TRAIT_COLUMNS = [ids[0] for ids in TABLE1_TRAITS.values()]
# Sites after the named ones in the cut's alphabetical tie-break, so the last are pooled in Other
FILLER_SITES = tuple(f"Zone {number}" for number in range(1, 7))
CELLS = [
    *((condition, "Feces") for condition in ("Asthma", "Diet", "Rheumatoid arthritis")),
    *((condition, "Saliva") for condition in ("Rheumatoid arthritis", "Smoking behavior")),
    *(
        (condition, site)
        for site in ("Uterine cervix", "Vagina")
        for condition in (
            "Cervical glandular intraepithelial neoplasia",
            "Human papilloma virus infection",
        )
    ),
    *((condition, site) for site in FILLER_SITES for condition in ("Age", "Diet")),
]


@pytest.fixture
def root(tmp_path: Path) -> Path:
    """An input root whose corpus draws every focus panel, with a pooled Other block."""
    profiles = ["\t".join(["study_id", "experiment_id", "inc_dec", *TRAIT_COLUMNS, "METPO:1"])]
    experiments = ["study_id\texperiment_id\tcondition\tbody_site\thost_species"]
    study = 0
    for number, (condition, site) in enumerate(CELLS):
        for _ in range(3):
            study += 1
            name = f"bsdb:{study}"
            experiments.append(f"{name}\t{name}-1\t{condition}\t{site}\tHomo sapiens")
            for side, direction in enumerate(("inc", "dec")):
                counts = [
                    (7 * number + 3 * trait + 5 * side + study) % 11
                    for trait in range(len(TRAIT_COLUMNS))
                ]
                # One trait without signal in one site, so some drawn rows hold blank cells
                counts[4] = 0 if site == "Vagina" else counts[4]
                values = "\t".join(str(value) for value in [*counts, 50])
                profiles.append(f"{name}\t{name}-1\t{direction}\t{values}")
    files = {
        "profiles": "\n".join(profiles) + "\n",
        "experiments": "\n".join(experiments) + "\n",
        "column_metadata": "trait_id\ttrait_name\n",
        "bugsigdb_dump": "# BugSigDB 2026-04-24_00:41_UTC\n",
    }
    for key, text in files.items():
        path = tmp_path / slides.INPUT_FILES[key]
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return tmp_path


def _publication_maps(root: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    """Run `just table1-trait-maps` on the root, keeping its plotly figures unrendered."""
    import plotly.graph_objects as go

    figures: dict[str, Any] = {}

    def keep(figure: Any, path: str, **_kwargs: Any) -> None:
        figures[Path(path).stem.removeprefix("table1_traits_")] = figure

    monkeypatch.setattr(go.Figure, "write_image", keep)
    arguments = {
        "--profile-input": "profiles",
        "--experiments-input": "experiments",
        "--full-dump-input": "bugsigdb_dump",
    }
    argv = [
        text
        for flag, key in arguments.items()
        for text in (flag, str(root / slides.INPUT_FILES[key]))
    ]
    monkeypatch.setattr("sys.argv", ["maps", *argv, "--output-dir", str(root / slides.TABLES_DIR)])
    assert table1_trait_maps.main() == 0
    return figures


def _publication_cells(name: str, figure: Any, cut: GuildMatrix) -> Counter[tuple[Any, ...]]:
    """(condition, site, trait, direction, value, colour-range top, top colour) per cell."""
    cells: Counter[tuple[Any, ...]] = Counter()
    for index, trace in enumerate(figure.data):
        block = [c for c in cut.columns if c.split("|")[0] == cut.body_sites[index // 6]]
        columns = cut.columns if name == "condition_body_site_heatmap" else block
        for condition, row in zip(trace.y, trace.z, strict=True):
            for column, value in zip(columns, row, strict=True):
                if value is not None:
                    site, key = column.split("|")
                    trait, direction = key.rsplit("_", 1)
                    assert trait == trace.name
                    top = trace.colorscale[-1][1]
                    cells[condition, site, trait, direction, value, trace.zmax, top] += 1
    return cells


def _slide_cells(
    layout: slides.Layout, cut: GuildMatrix, ranges: dict[str, float]
) -> Counter[tuple[Any, ...]]:
    cells: Counter[tuple[Any, ...]] = Counter()
    for panel in slides.wrap_lines(slides.map_lines(cut, listed=layout.listed), layout.panels):
        for line in panel:
            for index, value in enumerate(line.values):
                if value is not None:
                    trait = TRAIT_ORDER[index % 12 // 2]
                    site = line.site or cut.body_sites[index // 12]
                    direction = slides.DIRECTIONS[index % 2][0]
                    colour = TABLE1_TRAIT_COLORS[trait]
                    cells[line.label, site, trait, direction, value, ranges[trait], colour] += 1
    return cells


def test_slide_maps_draw_the_publication_maps_cells(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Same rows, sites, values and colour ranges, cut at the same quantile."""
    figures = _publication_maps(root, monkeypatch)
    maps = slides.load_maps(root)
    assert slides.changed_tables(maps.matrix, root) == []
    ranges = slides.colour_ranges(maps.matrix)
    assert set(slides.LAYOUTS) == set(maps.cuts)
    for name, layout in slides.LAYOUTS.items():
        published = _publication_cells(name, figures[name], maps.cuts[name])
        assert published, name
        assert _slide_cells(layout, maps.cuts[name], ranges) == published, name


def test_slide_maps_record_what_the_publication_headers_state(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = _publication_maps(root, monkeypatch)
    monkeypatch.setattr(slides, "draw", lambda *args: _drawn(args[-1]))
    assert slides.main(["--input-root", str(root), "--code-commit", "c" * 40]) == 0
    record = json.loads((root / slides.SLIDES_DIR / slides.PROVENANCE_NAME).read_text())
    assert record["code_commit"] == "c" * 40
    assert record["bugsigdb_vintage"] == "2026-04-24_00:41_UTC"
    assert set(record["figures"]) == set(slides.LAYOUTS)
    header = figures["focus_oral"].layout.title.text
    assert record["figures"]["focus_oral"]["missing_note"] in header
    pooled = record["figures"]["condition_body_site_heatmap"]["left_out"]["body_site"]
    combined = figures["condition_body_site_heatmap"].layout.title.text
    assert (
        f"remaining {pooled['labels']} body sites are pooled into Other "
        f"({pooled['profile_percent']}% of profiles)" in combined
    )
    # The statements the images no longer carry, in the publication maps' words
    assert any("zero retained-annotation total" in text for text in record["statements"])
    groups = len(set(slides.load_maps(root).matrix.row_clusters))
    assert f"by Euclidean distance into {groups} groups" in combined
    assert any(f"Euclidean distance into {groups} groups" in s for s in record["statements"])
    for text in ("do not measure patient traits", "98% quantile", "Directions are curated"):
        assert text in header
        assert any(text in statement for statement in record["statements"]), text
    for name, rel in slides.INPUT_FILES.items():
        assert record["inputs"][name] == {"path": rel, "sha256": file_sha256(root / rel)}


def _drawn(png: Path) -> dict[str, Any]:
    png.write_bytes(png.name.encode())
    png.with_suffix(".svg").write_bytes(png.name.encode())
    return {"fits": True, "label_px": 17.5}


def test_slide_maps_refuse_tables_this_code_does_not_build(
    root: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _publication_maps(root, monkeypatch)
    table = root / slides.TABLES["condition_body_site_matrix"]
    table.write_text(table.read_text().replace("0.", "1.", 1))
    with pytest.raises(SystemExit):
        slides.main(["--input-root", str(root)])
    assert "just table1-trait-maps" in capsys.readouterr().err
    assert not (root / slides.SLIDES_DIR).exists()


def test_a_site_that_runs_on_repeats_its_heading() -> None:
    lines = [slides.Line("Feces", "Feces")]
    lines += [slides.Line(f"c{i}", "Feces", (0.1,)) for i in range(5)]
    lines += [slides.Line("Saliva", "Saliva"), slides.Line("s", "Saliva", (0.1,))]
    panels = slides.wrap_lines(lines, 2)
    assert [line.label for line in panels[0]] == ["Feces", "c0", "c1", "c2", "c3"]
    assert [line.label for line in panels[1]] == [
        "Feces (continued)",
        "c4",
        "Saliva",
        "s",
    ]
    assert not any(panel[-1].heading for panel in panels)


def test_small_shares_keep_two_digits() -> None:
    assert [slides.percent(v) for v in (0.005, 0.0000131, 0.0499, 0.12, 0.996, 1e-7, 0)] == [
        "0.50%",
        "0.0013%",
        "5.0%",
        "12%",
        "100%",
        "0.000010%",
        "0%",
    ]


MARKS = {"inc": "+", "dec": "\N{MINUS SIGN}"}
SITES = {site for _condition, site in CELLS} | {"Other"}


@dataclass(frozen=True)
class Text:
    """A text of a drawn map: where it starts, on the image."""

    words: str
    x: float
    y: float


def _image_parts(svg: Path) -> tuple[list[tuple[float, float, float, float, str]], list[Text]]:
    """A drawn map's cells (left, top, right, bottom, fill) and texts, read from its SVG."""
    source = svg.read_text(encoding="utf-8")
    number = r"([\d.]+)"
    corner = rf"{number} {number} \n"
    cells = [
        (float(m[1]), float(m[2]), float(m[3]), float(m[6]), m[7])
        for m in re.finditer(
            rf'<path d="M {corner}L {corner}L {corner}L [^"]*" clip-path="[^"]*" '
            r'style="fill: (#\w{6}); stroke: #c9d4df',
            source,
        )
    ]
    texts = [
        Text(html.unescape(m[1]), float(m[2]), float(m[3]))
        for m in re.finditer(
            rf'<!-- (.*?) -->\s*<g [^>]*transform="translate\({number} {number}\)', source
        )
    ]
    return cells, texts


def _cells_read_back(
    svg: Path, labels: dict[str, str], *, listed: bool
) -> dict[tuple[str, str, str, str], tuple[str, str]]:
    """Each drawn cell as a reader finds it, by its row label, site heading, trait heading and
    the + or - above it: its fill and printed share."""
    cells, texts = _image_parts(svg)
    found: dict[tuple[str, str, str, str], tuple[str, str]] = {}
    top = min(cell[1] for cell in cells)
    width = cells[0][2] - cells[0][0]
    marks = sorted((t for t in texts if t.words in MARKS.values() and t.y < top), key=lambda t: t.x)
    for left, upper, right, lower, fill in cells:
        row = [t for t in texts if upper < t.y < lower and t.x < left and "%" not in t.words]
        name = max(row, key=lambda t: t.x).words
        at = next(i for i, t in enumerate(marks) if left < t.x < right)
        mark = marks[at]
        pair = left if mark.words == "+" else left - width
        heads = [t for t in texts if t.y < mark.y - 1 and pair - 1 < t.x < pair + 2 * width]
        heading = " ".join(t.words for t in sorted(heads, key=lambda t: t.y))
        trait = next(
            trait
            for number, trait in enumerate(TRAIT_ORDER, start=1)
            if labels[trait] == heading or str(number) in heading.split()
        )
        # The heading over the rows in a listed map, or over the cell's block of twelve columns
        block = marks[at // 12 * 12 : at // 12 * 12 + 12]
        headings = [t for t in texts if t.words in SITES]
        if listed:
            site = max((t for t in headings if t.y < upper), key=lambda t: t.y)
        else:
            site = next(t for t in headings if block[0].x < t.x < block[-1].x)
        prints = [t.words for t in texts if upper < t.y < lower and left < t.x < right]
        key = (name, site.words, trait, mark.words)
        assert key not in found, key
        found[key] = (fill, prints[0] if prints else "")
    return found


@pytest.mark.parametrize("name", ["focus_oral", "focus_feces_other"])
def test_a_drawn_map_shows_the_written_tables_cells(
    name: str, root: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Read back from the image: every cell sits under its headings, with its colour and its
    printed share, and the labels fit (#2639). In the font CI has, so any machine agrees."""
    monkeypatch.setattr(slides, "font_family", lambda: "DejaVu Sans")
    _publication_maps(root, monkeypatch)
    maps = slides.load_maps(root)
    labels = {trait: trait.replace("_", " ") for trait in TRAIT_ORDER}
    ranges = slides.colour_ranges(maps.matrix)
    png = tmp_path / f"{name}.png"
    cut = maps.cuts[name]
    drawn = slides.draw(cut, slides.LAYOUTS[name], ranges, labels, png)
    assert drawn["fits"], drawn
    assert png.stat().st_size
    with (root / slides.TABLES["condition_body_site_matrix"]).open(encoding="utf-8") as handle:
        table = list(csv.DictReader(handle, delimiter="\t"))
    tops = {}
    for trait in TRAIT_ORDER:
        values = sorted(
            float(value)
            for row in table
            for column, value in row.items()
            if value and column.partition("|")[2].rsplit("_", 1)[0] == trait
        )
        tops[trait] = values[round(0.98 * (len(values) - 1))]
    expected = {
        (row["condition"], site, trait, mark): float(row[f"{site}|{trait}_{direction}"])
        for row in table
        for site in cut.body_sites
        for trait in TRAIT_ORDER
        for direction, mark in MARKS.items()
        if row["condition"] in cut.conditions and row[f"{site}|{trait}_{direction}"]
    }
    found = _cells_read_back(png.with_suffix(".svg"), labels, listed=slides.LAYOUTS[name].listed)
    assert found.keys() == expected.keys()
    for key, value in expected.items():
        fill, printed = found[key]
        colour = bytes.fromhex(TABLE1_TRAIT_COLORS[key[2]].removeprefix("#"))
        share = min(1.0, value / tops[key[2]])
        for channel, full in zip(bytes.fromhex(fill[1:]), colour, strict=True):
            assert channel == pytest.approx(255 + (full - 255) * share, abs=1.6), key
        if slides.LAYOUTS[name].printed:
            assert float(printed.removesuffix("%")) == pytest.approx(100 * value, rel=0.051), key


@pytest.mark.parametrize(
    "drawn", [{"fits": False, "label_px": 17.5}, {"fits": True, "label_px": 16}]
)
def test_slide_maps_refuse_labels_that_do_not_fit(
    drawn: dict[str, Any],
    root: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    _publication_maps(root, monkeypatch)
    monkeypatch.setattr(slides, "draw", lambda *_args: dict(drawn))
    with pytest.raises(SystemExit):
        slides.main(["--input-root", str(root)])
    assert "labels do not fit a slide at 17 px" in capsys.readouterr().err
    assert not (root / slides.SLIDES_DIR / slides.PROVENANCE_NAME).exists()


def test_printed_shares_stand_out_from_their_cell() -> None:
    """The ink with the higher contrast, where a brightness cut gave 3.4:1 (#2646)."""
    assert slides.contrast("#ffffff", "#000000") == pytest.approx(21)
    for fill in ("#d96f1a", "#009e73"):
        assert slides.contrast(slides.INK, fill) > 4.5 > slides.contrast("#ffffff", fill)
