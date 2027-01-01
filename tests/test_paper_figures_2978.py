"""Check the archived tables and drawing code of four 548-study paper figures (#2978)."""

from __future__ import annotations

import importlib
import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
import pytest
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.text import Text

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "adhoc"))
figures = importlib.import_module("issue2978_paper_figures")
parkinson = importlib.import_module("issue2978_parkinson_figures")


def tables_for(name: str) -> dict[str, pd.DataFrame]:
    return {stem: figures.read_table(stem) for stem in figures.FIGURES[name][2]}


def draw(name: str, tables: dict[str, pd.DataFrame]) -> Figure:
    function, style, _, _ = figures.FIGURES[name]
    with figures.drawing_style(style):
        fig = function(tables)
        fig.canvas.draw()
    assert isinstance(fig, Figure)
    return fig


def words(fig: Figure) -> str:
    return "\n".join(t.get_text() for t in fig.findobj(Text) if isinstance(t, Text))


def test_every_archived_table_is_pinned_and_unchanged() -> None:
    archived = {path.stem for path in figures.ARCHIVE.glob("*.tsv")}
    assert archived == set(figures.TABLES) - {figures.CALLS}
    for stem in figures.TABLES:
        assert not figures.read_table(stem).empty


def test_changed_table_is_refused(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    changed = tmp_path / f"{figures.PER_TRAIT}.tsv"
    changed.write_bytes((figures.ARCHIVE / changed.name).read_bytes() + b"\n")
    monkeypatch.setattr(figures, "ARCHIVE", tmp_path)
    with pytest.raises(ValueError, match="SHA-256 differs"):
        figures.read_table(figures.PER_TRAIT)


def test_trait_calls() -> None:
    table = figures.read_table(figures.CALLS)
    found = {name: len(traits) for name, traits in figures.called_traits(table).items()}
    assert found == {"contrast": 9, "ora": 327, "sign": 2, "contrast_bh": 27, "sign_bh": 87}
    fig = draw("trait-calls", {figures.CALLS: table})
    text = words(fig)
    plt.close(fig)
    for expected in ("318 called by ORA only", "237 ORA only", "\n3\n", "\n24\n", "\n63\n"):
        assert expected in text


def test_trait_calls_refuse_a_table_that_breaks_the_nesting() -> None:
    table = figures.read_table(figures.CALLS)
    table.loc[table.study_t_q_by.le(0.05), "ora_total_lists"] = 0
    with pytest.raises(ValueError, match="no longer nested"):
        figures.called_traits(table)


def test_count_shifts_includes_the_threshold() -> None:
    pairs = pd.DataFrame({"t1": [1.0, -1.0, 0.99], "t2": [2.0, 0.0, -0.99]}, index=["a", "b", "c"])
    counts = figures.count_shifts(pairs)
    assert counts[figures.PER_TRAIT].to_dict("list") == {"up": [1, 1], "down": [1, 0]}
    assert counts[figures.PER_COMPARISON].to_dict("list") == {"up": [2, 0, 0], "down": [0, 1, 0]}


@pytest.mark.parametrize(
    ("largest", "last"), [(19, "1\u201320"), (20, "1\u201320"), (21, "21\u201340")]
)
def test_bins_cover_the_largest_count(largest: int, last: str) -> None:
    edges, labels = figures.bins(largest, 20)
    assert labels[-1] == last
    assert edges[-2] <= largest < edges[-1]


def test_shift_counts_draw_every_marked_shift() -> None:
    fig = draw("shift-counts", tables_for("shift-counts"))
    bars = fig.axes[0].patches
    heights = [bar.get_height() for bar in bars if isinstance(bar, Rectangle)]
    text = words(fig)
    plt.close(fig)
    assert sum(h for h in heights if h == h) == 71_140
    assert "71,140 marked shifts across 342 traits" in text
    assert "925 of 935 comparisons" in text


@pytest.mark.parametrize("name", list(figures.FIGURES))
def test_no_text_runs_off_the_page(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    # Settings left behind by other code must not reach the figures.
    monkeypatch.setitem(mpl.rcParams, "axes.labelsize", 40)
    monkeypatch.setitem(mpl.rcParams, "axes.labelpad", 30)
    fig = draw(name, tables_for(name))
    page = fig.bbox
    outside = [
        text.get_text()
        for text in fig.findobj(Text)
        if isinstance(text, Text) and text.get_visible() and text.get_text().strip()
        for box in [text.get_window_extent()]
        if box.x0 < page.x0 or box.y0 < page.y0 or box.x1 > page.x1 or box.y1 > page.y1
    ]
    plt.close(fig)
    assert outside == []


def test_shift_counts_refuse_tables_that_disagree() -> None:
    tables = tables_for("shift-counts")
    per_trait = tables[figures.PER_TRAIT]
    per_trait["up"] = per_trait["up"] + 1
    with pytest.raises(ValueError, match="disagree"):
        draw("shift-counts", tables)


@pytest.mark.parametrize("name", ["disease-tests", "parkinson-profile"])
def test_parkinson_figures_draw_and_leave_the_tables_alone(name: str) -> None:
    tables = tables_for(name)
    before = {stem: table.copy() for stem, table in tables.items()}
    fig = draw(name, tables)
    text = words(fig)
    plt.close(fig)
    assert "Roseburia" in text
    for stem, table in tables.items():
        pd.testing.assert_frame_equal(table, before[stem])


def test_parkinson_figures_refuse_changed_results() -> None:
    tables = tables_for("disease-tests")
    tests = tables[parkinson.TRAIT]
    tests.loc[tests.index[0], "q_value"] = 0.01
    with pytest.raises(ValueError, match="no trait at q"):
        draw("disease-tests", tables)


def test_draw_command_writes_figures_and_receipt_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    output = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["issue2978", "draw", str(output), "trait-calls"])
    figures.main()
    receipt = json.loads((output / "receipt.json").read_text(encoding="utf-8"))
    assert set(receipt["output_sha256"]) == {"trait-calls.pdf", "trait-calls.png"}
    assert receipt["input_sha256"] == {figures.CALLS: figures.TABLES[figures.CALLS]}
    with pytest.raises(SystemExit):
        figures.main()


def test_figures_draw_without_git_data(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A release archive has no Git data; the receipt then says that the commit is unknown."""
    monkeypatch.setattr(figures, "REPO_ROOT", tmp_path)
    figures.render(["shift-counts"], tmp_path / "out")
    receipt = json.loads((tmp_path / "out" / "receipt.json").read_text(encoding="utf-8"))
    assert receipt["commit"] is None
    assert sorted(receipt["output_sha256"]) == ["shift-counts.pdf", "shift-counts.png"]
