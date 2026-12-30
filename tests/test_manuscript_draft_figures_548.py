"""Verify the self-contained 548-study manuscript figures 1, 8A, 8B, and S7 (#2976)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from types import ModuleType

import matplotlib.pyplot as plt
import pandas as pd
import pytest
from matplotlib.text import Text

ROOT = Path(__file__).resolve().parents[1]
FIG_PKG_DIR = ROOT / "trait-visualization/trait-profile-investigation/manuscript-draft-figures-548"


def _load_script_module(name: str, filename: str) -> ModuleType:
    path = FIG_PKG_DIR / filename
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


fig1_mod = _load_script_module(
    "draw_fig1_anatomy_15site_sankey", "draw_fig1_anatomy_15site_sankey.py"
)
fig8_mod = _load_script_module(
    "draw_fig8_and_figS7_landscapes", "draw_fig8_and_figS7_landscapes.py"
)


def test_fig1_anatomy_sankey_legibility_wording_and_data() -> None:
    fig, report = fig1_mod.build_figure_1(fig1_mod.DEFAULT_TABLES_DIR)
    try:
        assert report.drawn_width_in == 7.0
        assert report.min_font_placed_pt >= 6.0
        assert report.min_stroke_placed_pt >= 0.50
        assert report.text_overlap_count == 0
        assert report.out_of_bounds_count == 0

        rendered_texts = [t.get_text().strip() for t in fig.texts] + [
            t.get_text().strip() for ax in fig.axes for t in ax.texts if t.get_text().strip()
        ]
        joined = "\n".join(rendered_texts)
        assert "catabolism" not in joined.lower()
        assert "Cellulose breakdown" in rendered_texts
        assert "Xylan breakdown" in rendered_texts
        assert "Lignin breakdown\u2020" in rendered_texts
        assert "Arsenate reduction\u2020" in rendered_texts
        assert "Thiosulfate oxidation\u2020" in rendered_texts
        assert "Head-to-Toe Microbial Trait Shifts" not in joined
    finally:
        plt.close(fig)


def test_fig8a_fig8b_and_figs7_legibility_and_unified_terminology() -> None:
    df = fig8_mod.load_verified_table(fig8_mod.DEFAULT_TABLES_DIR)
    assert len(df) == 342

    for builder, expected_prefix in (
        (fig8_mod.build_figure_8a, "A   Paired shift against study votes"),
        (fig8_mod.build_figure_8b, "B   Paired shift against ORA direction"),
        (fig8_mod.build_figure_s7, "Taxon-level ORA directional landscape"),
    ):
        fig, report = builder(df)
        try:
            assert report.drawn_width_in == 7.0
            assert report.min_font_placed_pt >= 6.0
            assert report.min_stroke_placed_pt >= 0.50
            assert report.text_overlap_count == 0
            assert report.out_of_bounds_count == 0

            ax = fig.axes[0]
            assert ax.get_title(loc="left").startswith(expected_prefix)
            all_txt = "\n".join(t.get_text() for t in fig.findobj(Text) if t.get_text().strip())
            assert "Headline" not in all_txt
            assert "pinned" not in all_txt.lower()
            assert "Selected reference traits" not in all_txt
        finally:
            plt.close(fig)


def test_cli_writes_only_to_explicit_tmp_dir_and_rejects_tampered_tables(
    tmp_path: Path,
) -> None:
    out_dir = tmp_path / "rendered"
    assert fig1_mod.main(["--output-dir", str(out_dir)]) == 0
    assert fig8_mod.main(["--output-dir", str(out_dir)]) == 0

    for stem in (
        "fig_anatomy_15site_fig1_sankey",
        "fig6_paired_trait_shift_landscape",
        "fig8b_paired_shift_vs_ora_direction",
        "figS_fig6_ora_and_cross_method_comparison",
    ):
        for ext in ("png", "pdf", "svg"):
            fpath = out_dir / f"{stem}.{ext}"
            assert fpath.is_file()
            assert fpath.stat().st_size > 0
            if ext in ("png", "svg"):
                assert fpath.stat().st_size < 500 * 1024
            if ext == "svg":
                assert "<text" in fpath.read_text(encoding="utf-8")

    bad_tables = tmp_path / "bad_tables"
    bad_tables.mkdir()
    for tsv_path in fig1_mod.DEFAULT_TABLES_DIR.glob("*.tsv"):
        (bad_tables / tsv_path.name).write_bytes(b"corrupted\n")

    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        fig1_mod.build_figure_1(bad_tables)
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        fig8_mod.load_verified_table(bad_tables)


def test_committed_figures_exist_and_stay_under_size_limit() -> None:
    fig_dir = FIG_PKG_DIR / "figures"
    summary = pd.read_csv(FIG_PKG_DIR / "tables" / fig1_mod.SUMMARY_TSV_NAME, sep="\t")
    assert int(summary["studies"].sum()) >= 548
    for stem in (
        "fig_anatomy_15site_fig1_sankey",
        "fig6_paired_trait_shift_landscape",
        "fig8b_paired_shift_vs_ora_direction",
        "figS_fig6_ora_and_cross_method_comparison",
    ):
        for ext in ("png", "pdf", "svg"):
            target = fig_dir / f"{stem}.{ext}"
            assert target.is_file()
            if ext in ("png", "svg"):
                assert target.stat().st_size < 500 * 1024
            if ext == "svg":
                assert "<text" in target.read_text(encoding="utf-8")
