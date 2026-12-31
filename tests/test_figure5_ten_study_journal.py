"""Check the harmonized 548-study Figure 5 print copy against its two pinned sources (#1046)."""

from __future__ import annotations

import hashlib
import importlib
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from git import Actor, Repo

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/adhoc"))
renderer = importlib.import_module("issue1046_print")


@pytest.mark.parametrize("dirty", [False, True])
def test_receipt_uses_state_before_writing_inside_checkout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, dirty: bool
) -> None:
    output = tmp_path / "proof"
    who = Actor("Test", "")
    with Repo.init(tmp_path) as repo:
        (tmp_path / "source").write_text("original", encoding="utf-8")
        repo.index.add(["source"])
        head = repo.index.commit("fixture", author=who, committer=who).hexsha
        if dirty:
            (tmp_path / "prior-change").write_text("untracked", encoding="utf-8")
        monkeypatch.setattr(renderer.panels, "REPO_ROOT", tmp_path)
        monkeypatch.setattr(renderer.panels, "DEFAULT_ARCHIVE_DIR", tmp_path / "archive")
        monkeypatch.setattr(renderer, "draw", lambda *_a, **_kw: plt.figure(figsize=(1, 1)))
        monkeypatch.setattr(sys, "argv", ["issue1046_print.py", "5", str(output)])
        renderer.main()
        receipt = json.loads((output / "receipt.json").read_text(encoding="utf-8"))
        assert receipt["producer_dirty"] is dirty
        assert receipt["producer_commit"] == head
        assert repo.is_dirty(untracked_files=True)
        for name in ("Figure_5.pdf", "Figure_5.png"):
            raw = (output / name).read_bytes()
            assert raw
            assert hashlib.sha256(raw).hexdigest() == receipt["outputs_sha256"][name]


def test_harmonized_panel_uses_unique_studies_and_preserves_broad_groups() -> None:
    sources: dict[str, str] = {}
    fig = renderer.draw("5", sources, ten_studies=True)
    try:
        ten = renderer.TEN_DIR / renderer.TEN_TABLE
        groups = renderer.panels.DEFAULT_ARCHIVE_DIR / "stool_6groups_9traits_548.tsv"
        assert sources == {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (ten, groups)
        }
        assert any("10 studies" in t.get_text() for t in fig.texts)
        assert any("HIV-negative controls" in t.get_text() for t in fig.texts)
        for ax, path, expected in zip(fig.axes[:2], (ten, groups), (63, 54), strict=True):
            table = pd.read_csv(path, sep="\t")
            assert len(table) == expected
            np.testing.assert_array_equal(
                np.asarray(ax.collections[0].get_array()).ravel(),
                table.study_mean_delta_z.to_numpy(),
            )
            labels = [
                item.get_text() for item in ax.texts if item.get_text().startswith(("+", "\u2212"))
            ]
            assert labels == [
                f"{value:+.2f}".replace("-", "\u2212") + ("*" if p <= 0.05 else "")
                for value, p in zip(table.study_mean_delta_z, table.study_wilcoxon_p, strict=True)
            ]
        counts = pd.read_csv(ten, sep="\t").groupby("condition").first()
        assert len(counts) == 7
        assert counts.n_studies.min() == 10
        assert counts.loc["Chronic constipation", "n_studies"] == 10
        assert counts.loc["HIV infection", "n_studies"] == 13
        assert counts.loc["HIV infection", "n_comparisons"] == 14
    finally:
        plt.close(fig)


def test_s4_uses_comparison_means_and_the_original_direction_measure() -> None:
    sources: dict[str, str] = {}
    fig = renderer.draw("S4", sources, ten_studies=True)
    try:
        assert len(sources) == 3
        assert any("Nominal comparison" in t.get_text() for t in fig.texts)
        for axis, name in zip(
            fig.axes[:2], (renderer.TEN_TABLE, "stool_6groups_9traits_548.tsv"), strict=True
        ):
            data = renderer.read_table(name, {})
            np.testing.assert_array_equal(
                np.asarray(axis.collections[0].get_array()).ravel(), data.comparison_mean_delta_z
            )
            labels = [t.get_text() for t in axis.texts if t.get_text().startswith(("+", "\u2212"))]
            assert labels == [
                f"{value:+.2f}".replace("-", "\u2212") + ("*" if p <= 0.05 else "")
                for value, p in zip(
                    data.comparison_mean_delta_z, data.comparison_wilcoxon_p, strict=True
                )
            ]
        scatter = fig.axes[-1]
        source = renderer.read_table("slide40_342_union_traits_summary.tsv", {})
        active = source.loc[source.noel_active >= 50]
        assert len(active) == 314
        pairs = sorted(zip(active.experiment_mean_delta_z, active.noel_pct_up, strict=True))
        drawn = sorted(
            tuple(point) for layer in scatter.collections for point in layer.get_offsets()
        )
        np.testing.assert_allclose(drawn, pairs)
    finally:
        plt.close(fig)


def test_new_copy_refuses_wrong_figure_or_source(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    with pytest.raises(ValueError, match="only to Figure 5"):
        renderer.draw("S5", {}, ten_studies=True)
    monkeypatch.setattr(renderer, "TEN_DIR", tmp_path)
    (tmp_path / renderer.TEN_TABLE).write_bytes(b"substituted\n")
    with pytest.raises(ValueError, match="SHA-256 differs"):
        renderer.read_table(renderer.TEN_TABLE, {})


@pytest.mark.parametrize("name", ["3", "S4"])
def test_journal_scatter_marks_the_pooled_nine(name: str) -> None:
    source = renderer.read_table("slide40_342_union_traits_summary.tsv", {})
    x_col, vote = (
        ("experiment_mean_delta_z", "noel") if name == "S4" else ("study_mean_delta_z", "sdz")
    )
    fig = renderer.draw(name, {}, ten_studies=name == "S4")
    try:
        ax = fig.axes[-1]
        by_size: dict[float, set[tuple[float, float]]] = {}
        for layer in ax.collections:
            points = {(float(x), float(y)) for x, y in layer.get_offsets()}
            by_size.setdefault(float(layer.get_sizes()[0]), set()).update(points)
        passing = source[source.study_t_q_by <= 0.05]
        assert len(passing) == 9
        assert by_size[54.0] == set(zip(passing[x_col], passing[f"{vote}_pct_up"], strict=True))
        labels = {t.get_text(): t for t in ax.texts}
        gray = {
            "Anaerobic",
            "Thiosulfate oxidation (9 taxa)",
            "Moderately halophilic",
            "Coccus shaped",
            "Fermentation",
        }
        assert len(by_size[34.0]) == len(gray)
        assert {k for k, t in labels.items() if t.get_color() == renderer.panels.SUBINK} == gray
        assert labels["Aerobic"].get_color() == renderer.panels.RED_DARK
        assert labels["Low pH delta"].get_color() == renderer.panels.BLUE_DARK
        assert [t.get_text() for t in ax.get_legend().get_texts()] == [
            "Passes Analysis A, higher in disease (4)",
            "Passes Analysis A, lower in disease (5)",
            "Other labeled traits",
            "\u226410 reported carrier taxa",
        ]
    finally:
        plt.close(fig)


def test_journal_scatter_refuses_a_table_with_another_pooled_set() -> None:
    source = renderer.read_table("slide40_342_union_traits_summary.tsv", {})
    aerobic = source.trait == "METPO:1000602"
    changed = source.copy()
    changed.loc[aerobic, "study_t_q_by"] = 0.2
    with pytest.raises(ValueError, match="differ from POOLED_9_TRAITS"):
        renderer.panels.check_pooled_traits(changed)
    changed = source.copy()
    changed.loc[aerobic, "study_mean_delta_z"] *= -1
    with pytest.raises(ValueError, match="Shift directions"):
        renderer.panels.check_pooled_traits(changed)
