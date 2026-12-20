"""Verify archived manuscript Figures 3, 5, and S5 masters and producer scripts (#1046)."""

from __future__ import annotations

import hashlib
import importlib
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
ARCHIVE_DIR = REPO_ROOT / "trait-visualization" / "archive" / "manuscript-figs-3-5-s5"
sys.path.insert(0, str(REPO_ROOT / "scripts" / "adhoc"))

ncasm_figs = importlib.import_module("issue1046_generate_manuscript_ncasm_figures")
slide36_fig = importlib.import_module("issue1046_generate_slide36_figure")
print_figs = importlib.import_module("issue1046_print")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_archived_master_artwork_matches_readme_sha256_and_vector_text() -> None:
    readme = (ARCHIVE_DIR / "README.md").read_text(encoding="utf-8")
    entries = re.findall(r"\| `([^`]+\.(?:pdf|svg|png))` \| ([^|]+) \| `([0-9a-f]{64})` \|", readme)
    assert len(entries) == 9

    for filename, spec_col, expected_sha in entries:
        path = ARCHIVE_DIR / filename
        assert path.is_file(), f"Missing archived master: {filename}"
        assert _sha256(path) == expected_sha, f"SHA-256 mismatch for {filename}"
        if filename.endswith(".png"):
            dims = re.search(r"`(\d+)\s*\u00d7\s*(\d+)\s*px`", spec_col)
            assert dims is not None
            with Image.open(path) as img:
                assert img.size == (int(dims.group(1)), int(dims.group(2)))
        elif filename.endswith(".svg"):
            svg_text = path.read_text(encoding="utf-8")
            assert "<text" in svg_text
        elif filename.endswith(".pdf"):
            pdf_bytes = path.read_bytes()
            assert pdf_bytes.startswith(b"%PDF-")


def test_archived_backing_tables_invariants() -> None:
    s342 = pd.read_csv(ARCHIVE_DIR / "slide40_342_union_traits_summary.tsv", sep="\t")
    assert len(s342) == 342
    active = s342[s342["sdz_active"] >= 50]
    assert len(active) == 314
    r_val = float(np.corrcoef(active["study_mean_delta_z"], active["sdz_pct_up"])[0, 1])
    assert round(r_val, 6) == 0.783924

    d7 = pd.read_csv(ARCHIVE_DIR / "stool_7diseases_9traits_548.tsv", sep="\t")
    g6 = pd.read_csv(ARCHIVE_DIR / "stool_6groups_9traits_548.tsv", sep="\t")
    assert len(d7) == 63
    assert len(g6) == 54

    taxa = pd.read_csv(ARCHIVE_DIR / "slide36_3221_taxa_study_recurrence.tsv", sep="\t")
    ranks = pd.read_csv(ARCHIVE_DIR / "slide36_rank_singleton_summary.tsv", sep="\t")
    assert len(taxa) == 3221
    assert int(taxa["has_traits"].sum()) == 2363
    assert int((~taxa["has_traits"]).sum()) == 858
    assert len(ranks) == 14


def test_other_cores_and_coverage_are_rejected_before_rendering(tmp_path: Path) -> None:
    (tmp_path / "run.json").write_text("{}", encoding="utf-8")
    (tmp_path / "taxa_kgmicrobe_coverage_details.tsv").write_bytes(b"other cohort")
    output = tmp_path / "out"
    with pytest.raises(ValueError, match="SHA-256"):
        ncasm_figs.build_all_figures(
            tmp_path, ARCHIVE_DIR / "slide40_342_union_traits_summary.tsv", output
        )
    with pytest.raises(ValueError, match="SHA-256"):
        slide36_fig.generate_slide36_figure(tmp_path, output)
    assert not output.exists()


def test_s5_replay_reconciles_every_taxon_and_diagnostic_field(tmp_path: Path) -> None:
    slide36_fig.generate_slide36_figure(slide36_fig.DEFAULT_COVERAGE_DIR, tmp_path)
    name = "slide36_3221_taxa_study_recurrence.tsv"
    archived = pd.read_csv(ARCHIVE_DIR / name, sep="\t", index_col="taxon_id")
    replay = pd.read_csv(tmp_path / "tables" / name, sep="\t", index_col="taxon_id")
    pd.testing.assert_index_equal(archived.index, replay.index)
    pd.testing.assert_index_equal(archived.columns, replay.columns)
    changes = archived.fillna("").ne(replay.fillna("")).to_numpy()
    assert {(archived.index[i], archived.columns[j]) for i, j in np.argwhere(changes)} == {
        ("NCBITaxon:749906", "taxonomy_group"),
        ("NCBITaxon:749906", "taxonomy_status"),
        ("NCBITaxon:749906", "diagnosis_category"),
        ("NCBITaxon:749906", "suggested_remediation"),
        ("NCBITaxon:155900", "taxonomy_group"),
        ("NCBITaxon:155900", "taxonomy_status"),
    }


@pytest.mark.parametrize(
    ("x_col", "vote"), [("study_mean_delta_z", "sdz"), ("experiment_mean_delta_z", "noel")]
)
def test_scatter_uses_panel_specific_study_votes(x_col: str, vote: str) -> None:
    s342 = pd.read_csv(ARCHIVE_DIR / "slide40_342_union_traits_summary.tsv", sep="\t")
    plt.switch_backend("Agg")
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    try:
        ncasm_figs.draw_slide40_scatter(ax, s342, x_col=x_col)
        offsets = np.vstack(
            [np.asarray(layer.get_offsets(), dtype=float) for layer in ax.collections]
        )
        plotted = [tuple(row) for row in offsets]
        active = s342[s342[f"{vote}_active"] >= 50]
        expected = list(zip(active[x_col], active[f"{vote}_pct_up"], strict=True))
        assert len(plotted) == 314
        np.testing.assert_allclose(sorted(plotted), sorted(expected), atol=0, rtol=0)
    finally:
        plt.close(fig)


def test_jitter_is_deterministic() -> None:
    taxa = pd.read_csv(ARCHIVE_DIR / "slide36_3221_taxa_study_recurrence.tsv", sep="\t")
    coords_a = slide36_fig.compute_jittered_coordinates(taxa, seed=20261116)
    coords_b = slide36_fig.compute_jittered_coordinates(taxa, seed=20261116)
    np.testing.assert_array_equal(coords_a["x_log10"], coords_b["x_log10"])
    np.testing.assert_array_equal(coords_a["y_strip"], coords_b["y_strip"])


def test_journal_heatmaps_keep_every_value_and_nominal_mark() -> None:
    sources: dict[str, str] = {}
    fig = print_figs.draw("5", sources)
    try:
        for ax, count, slug in zip(fig.axes[:2], (63, 54), ("7diseases", "6groups"), strict=True):
            name = f"stool_{slug}_9traits_548.tsv"
            assert sources[name] == _sha256(ARCHIVE_DIR / name)
            table = pd.read_csv(ARCHIVE_DIR / name, sep="\t")
            values = np.asarray(ax.collections[0].get_array()).ravel()
            assert len(values) == count
            np.testing.assert_array_equal(values, table["study_mean_delta_z"].to_numpy())
            printed = {
                item.get_position(): item.get_text()
                for item in ax.texts
                if item.get_position()[0] < 9
            }
            assert len(printed) == count
            for i, (effect, p) in enumerate(
                zip(table.study_mean_delta_z, table.study_wilcoxon_p, strict=True)
            ):
                label = printed[(i % 9 + 0.5, i // 9 + 0.5)]
                assert label.endswith("*") == (p <= 0.05)
                assert label.rstrip("*").replace("\u2212", "-") == f"{effect:+.2f}"
    finally:
        plt.close(fig)


@pytest.mark.parametrize(("name", "marks"), [("3", 314), ("S5", 3221)])
def test_journal_point_counts(name: str, marks: int) -> None:
    sources: dict[str, str] = {}
    fig = print_figs.draw(name, sources)
    try:
        assert sum(len(layer.get_offsets()) for layer in fig.axes[0].collections) == marks
        assert sources
        for filename, digest in sources.items():
            assert _sha256(ARCHIVE_DIR / filename) == digest
    finally:
        plt.close(fig)
