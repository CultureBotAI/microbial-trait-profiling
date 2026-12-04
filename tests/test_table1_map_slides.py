"""The slide-shaped Table 1 maps draw the publication maps' cells (#2637)."""

from __future__ import annotations

import json
from collections import Counter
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
    assert [slides.percent(v) for v in (0.005, 0.0000131, 0.0499, 0.12)] == [
        "0.50%",
        "0.0013%",
        "5.0%",
        "12%",
    ]


def test_draw_measures_a_map(root: Path, tmp_path: Path) -> None:
    """A map renders as PNG and SVG with labels at least as large as the slide's caveat."""
    maps = slides.load_maps(root)
    labels = {trait: trait.replace("_", " ") for trait in TRAIT_ORDER}
    for name in ("focus_oral", "focus_feces_other"):
        png = tmp_path / f"{name}.png"
        drawn = slides.draw(
            maps.cuts[name],
            slides.LAYOUTS[name],
            slides.colour_ranges(maps.matrix),
            labels,
            png,
        )
        assert drawn["label_px"] >= slides.CAVEAT_PX
        assert png.stat().st_size
        assert png.with_suffix(".svg").stat().st_size
