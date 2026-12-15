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
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
ARCHIVE_DIR = REPO_ROOT / "trait-visualization" / "archive" / "manuscript-figs-3-5-s5"
sys.path.insert(0, str(REPO_ROOT / "scripts" / "adhoc"))

ncasm_figs = importlib.import_module("issue1046_generate_manuscript_ncasm_figures")
slide36_fig = importlib.import_module("issue1046_generate_slide36_figure")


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


def test_producer_plotting_and_jitter_functions_are_deterministic() -> None:
    s342 = pd.read_csv(ARCHIVE_DIR / "slide40_342_union_traits_summary.tsv", sep="\t")
    plt.switch_backend("Agg")
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    try:
        ncasm_figs.draw_slide40_scatter(ax, s342)
        assert len(ax.collections) >= 4
    finally:
        plt.close(fig)

    taxa = pd.read_csv(ARCHIVE_DIR / "slide36_3221_taxa_study_recurrence.tsv", sep="\t")
    coords_a = slide36_fig.compute_jittered_coordinates(taxa, seed=20261116)
    coords_b = slide36_fig.compute_jittered_coordinates(taxa, seed=20261116)
    np.testing.assert_array_equal(coords_a["x_log10"], coords_b["x_log10"])
    np.testing.assert_array_equal(coords_a["y_strip"], coords_b["y_strip"])
