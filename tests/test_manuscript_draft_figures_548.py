"""Verify the self-contained 548-study manuscript figures 1, 8A, 8B, and S7 (#2976, #3003-#3008)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from types import ModuleType

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.text import Text
from scipy.stats import binomtest

from mtp.enrichment_stats import benjamini_hochberg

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


utils_mod = _load_script_module("_figure_utils", "_figure_utils.py")
ora_table_mod = _load_script_module("build_fig8_ora_table", "build_fig8_ora_table.py")
fig1_mod = _load_script_module(
    "draw_fig1_anatomy_15site_sankey", "draw_fig1_anatomy_15site_sankey.py"
)
fig8_mod = _load_script_module(
    "draw_fig8_and_figS7_landscapes", "draw_fig8_and_figS7_landscapes.py"
)

EXPECTED_STEMS: tuple[str, ...] = (
    "fig_anatomy_15site_fig1_sankey",
    "fig8a_paired_trait_shift_landscape",
    "fig8b_paired_shift_vs_ora_direction",
    "figS7_ora_direction_landscape",
)


def test_fig1_anatomy_sankey_legibility_wording_scales_and_link_rule() -> None:
    fig, report = fig1_mod.build_figure_1(fig1_mod.DEFAULT_TABLES_DIR)
    try:
        assert report.drawn_width_in == 7.0
        assert report.min_font_placed_pt >= 6.0
        assert report.min_stroke_placed_pt >= 0.50
        assert report.text_overlap_count == 0
        assert report.leader_crossing_count == 0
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

        # Square-root area and ribbon thickness encodings (#3004)
        r_min = fig1_mod.scaled_bubble_radius_in(12, 1190)
        r_max = fig1_mod.scaled_bubble_radius_in(1190, 1190)
        assert round((r_min / r_max) ** 2, 3) == 0.186
        w_min = fig1_mod.condition_ribbon_thickness_in(4)
        w_max = fig1_mod.condition_ribbon_thickness_in(138)
        assert round(w_max / w_min, 2) == round((138 / 4) ** 0.5, 2)

        # Link selection prefers >= 2 non-tied studies before |study_dz| (#3005)
        regions = {r.region: r for r in fig1_mod.load_region_data(fig1_mod.DEFAULT_TABLES_DIR)}
        skin_dec_ids = [tr.trait_id for tr in regions["Skin"].top_dec]
        assert "METPO:1000602" in skin_dec_ids
        assert "METPO:2000103|GO:0046274" not in skin_dec_ids
        stomach_inc_ids = [tr.trait_id for tr in regions["Stomach & esophagus"].top_inc]
        assert "METPO:1000845" in stomach_inc_ids
        assert "METPO:2000103|pathways:thiosulfate_oxidation" not in stomach_inc_ids
    finally:
        plt.close(fig)


def test_fig8a_fig8b_and_figs7_mark_pooled_nine_and_pass_legibility() -> None:
    df = fig8_mod.load_verified_table(fig8_mod.DEFAULT_TABLES_DIR)
    assert len(df) == 342

    # Derive the pooled nine directly from study_t_q_by <= 0.05 (#3003)
    passing = df.loc[df["study_t_q_by"] <= 0.05]
    assert len(passing) == 9
    derived_inc = set(passing.loc[passing["study_mean_delta_z"] > 0, "trait"])
    derived_dec = set(passing.loc[passing["study_mean_delta_z"] < 0, "trait"])
    assert derived_inc == set(fig8_mod.POOLED_INC_IDS)
    assert derived_dec == set(fig8_mod.POOLED_DEC_IDS)

    expected_specs = (
        (
            fig8_mod.build_figure_8a,
            "A   Paired shift against study votes",
            "study_mean_delta_z",
            "sdz_pct_up",
            [
                "Passes Analysis A, higher in disease (4)",
                "Passes Analysis A, lower in disease (5)",
                "Other labeled traits",
                "\u226410 reported carrier taxa",
            ],
        ),
        (
            fig8_mod.build_figure_8b,
            "B   Paired shift against ORA direction (294 traits with \u226510 enriched lists)",
            "study_mean_delta_z",
            "ora_pct_inc_lists",
            None,
        ),
        (
            fig8_mod.build_figure_s7,
            "Taxon-level ORA directional landscape",
            "ora_study_mean_delta",
            "ora_study_pct_up",
            [
                "Passes Analysis A, higher in disease (4)",
                "Passes Analysis A, lower in disease (5)",
                "Other labeled traits",
                "\u226410 reported carrier taxa",
                "Additional ORA BH q \u2264 0.05 trait",
            ],
        ),
    )

    for builder, expected_prefix, x_col, y_col, expected_legend in expected_specs:
        fig, report = builder(df)
        try:
            assert report.drawn_width_in == 7.0
            assert report.min_font_placed_pt >= 6.0
            assert report.min_stroke_placed_pt >= 0.50
            assert report.text_overlap_count == 0
            assert report.leader_crossing_count == 0
            assert report.marker_overlap_count == 0
            assert report.out_of_bounds_count == 0

            ax = fig.axes[0]
            assert ax.get_title(loc="left").startswith(expected_prefix)
            all_txt = "\n".join(t.get_text() for t in fig.findobj(Text) if t.get_text().strip())
            assert "Headline" not in all_txt
            assert "pinned" not in all_txt.lower()
            assert "Fixed-panel" not in all_txt
            assert "Selected reference traits" not in all_txt

            # Check plotted triangle coordinates match the 9 pooled traits (#3003)
            triangle_pts: set[tuple[float, float]] = set()
            for coll in ax.collections:
                sizes = coll.get_sizes()
                if len(sizes) > 0 and round(float(sizes[0]), 1) == 58.0:
                    for xv, yv in coll.get_offsets():
                        triangle_pts.add((round(float(xv), 6), round(float(yv), 6)))
            expected_pts = {
                (round(float(xv), 6), round(float(yv), 6))
                for xv, yv in zip(passing[x_col], passing[y_col], strict=True)
            }
            assert triangle_pts == expected_pts

            # Check label colors and weights follow the pooled set (#3003)
            labels = {t.get_text(): t for t in ax.texts if "\n" not in t.get_text()}
            assert labels["Aerobic"].get_color() == fig8_mod.RED_DARK
            assert labels["Aerobic"].get_fontweight() == "bold"
            assert labels["Low pH delta"].get_color() == fig8_mod.BLUE_DARK
            assert labels["Low pH delta"].get_fontweight() == "bold"
            for other_lbl in ("Thiosulfate oxidation (9 taxa)", "Moderately halophilic"):
                assert labels[other_lbl].get_color() == fig8_mod.SUBINK
                assert labels[other_lbl].get_fontweight() == "normal"
            ana_key = "Anaerobic (\u2191 in ORA)" if y_col == "ora_study_pct_up" else "Anaerobic"
            assert labels[ana_key].get_color() == fig8_mod.SUBINK
            assert labels[ana_key].get_fontweight() == "normal"

            if expected_legend is not None:
                assert len(fig.legends) == 1
                assert [t.get_text() for t in fig.legends[0].get_texts()] == expected_legend
        finally:
            plt.close(fig)

    # Verify Figure 8B computes its counts from the table rather than literals (#3008)
    reduced = df.copy()
    bg_candidates = reduced.loc[
        (reduced["ora_total_lists"] >= 10)
        & (~reduced["trait"].isin(set(fig8_mod.POOLED_INC_IDS) | set(fig8_mod.POOLED_DEC_IDS)))
        & (~reduced["trait"].isin(set(fig8_mod.OTHER_LABELED_IDS)))
    ]
    drop_trait = str(bg_candidates.iloc[0]["trait"])
    reduced.loc[reduced["trait"] == drop_trait, "ora_total_lists"] = 5
    fig_8b_mod, _ = fig8_mod.build_figure_8b(reduced)
    try:
        ax_mod = fig_8b_mod.axes[0]
        assert "293 traits with \u226510 enriched lists" in ax_mod.get_title(loc="left")
        box_txt = "\n".join(t.get_text() for t in ax_mod.texts)
        assert "293 of 342 traits with \u226510 enriched lists" in box_txt
    finally:
        plt.close(fig_8b_mod)


def test_check_pooled_traits_refuses_altered_pooled_set_or_signs() -> None:
    df = fig8_mod.load_verified_table(fig8_mod.DEFAULT_TABLES_DIR)
    altered_q = df.copy()
    altered_q.loc[altered_q["trait"] == "METPO:1000602", "study_t_q_by"] = 0.25
    with pytest.raises(ValueError, match="differ from POOLED_INC_IDS"):
        fig8_mod.check_pooled_traits(altered_q)

    altered_sign = df.copy()
    altered_sign.loc[altered_sign["trait"] == "METPO:1000602", "study_mean_delta_z"] *= -1.0
    with pytest.raises(ValueError, match="Shift directions"):
        fig8_mod.check_pooled_traits(altered_sign)


def test_legibility_checker_catches_leader_text_and_text_marker_collisions() -> None:
    # 1. Leader polyline crossing a text box (#3007)
    fig_leader = Figure(figsize=(7.0, 4.0), dpi=300)
    FigureCanvasAgg(fig_leader)
    ax1 = fig_leader.add_axes((0.1, 0.1, 0.8, 0.8))
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 1.0)
    ax1.text(0.5, 0.5, "Systemic / multi-site", ha="center", va="center", fontsize=8.0)
    ax1.plot([0.2, 0.8], [0.5, 0.5], lw=0.8, gid="leader:test_region")
    with pytest.raises(ValueError, match="crosses text box"):
        utils_mod.verify_placed_legibility(fig_leader, check_scatter_markers=False)
    plt.close(fig_leader)

    # 2. Label box overlapping a plotted scatter marker (#3007)
    fig_marker = Figure(figsize=(7.0, 4.0), dpi=300)
    FigureCanvasAgg(fig_marker)
    ax2 = fig_marker.add_axes((0.1, 0.1, 0.8, 0.8))
    ax2.set_xlim(0.0, 1.0)
    ax2.set_ylim(0.0, 1.0)
    ax2.scatter([0.5], [0.5], s=40)
    ax2.text(0.5, 0.5, "Overlapping label", ha="center", va="center", fontsize=8.0)
    with pytest.raises(ValueError, match="overlaps a plotted data marker"):
        utils_mod.verify_placed_legibility(fig_marker, check_scatter_markers=True)
    plt.close(fig_marker)


def test_ora_table_producer_matches_committed_identities_and_synthetic_fixture(
    tmp_path: Path,
) -> None:
    # 1. Verify committed 342-trait table identities against slide40 and binomial/FDR rules (#3006)
    committed = fig8_mod.load_verified_table(fig8_mod.DEFAULT_TABLES_DIR)
    slide40 = pd.read_csv(ora_table_mod.DEFAULT_SLIDE40_TSV, sep="\t")
    merged_check = committed.merge(slide40, on="trait", suffixes=("", "_s40"))
    assert len(merged_check) == 342
    for col in slide40.columns:
        if col in ("trait", "trait_label"):
            rhs = col if col == "trait" else f"{col}_s40"
            assert (merged_check[col].fillna("") == merged_check[rhs].fillna("")).all()
        else:
            diff = (merged_check[col] - merged_check[f"{col}_s40"]).abs().max()
            assert float(diff) <= 5e-7

    assert (
        committed["ora_total_lists"] == committed["ora_inc_lists"] + committed["ora_dec_lists"]
    ).all()
    assert (
        committed["ora_net_lists"] == committed["ora_inc_lists"] - committed["ora_dec_lists"]
    ).all()
    assert (
        committed["ora_studies_scored"]
        == committed["ora_studies_up"] + committed["ora_studies_down"]
    ).all()
    assert (committed["ora_studies_tied"] == 548 - committed["ora_studies_scored"]).all()

    pvals_for_fdr: list[float] = []
    for row in committed.to_dict("records"):
        scored = int(row["ora_studies_scored"])
        up = int(row["ora_studies_up"])
        if scored > 0:
            expected_p = float(binomtest(up, scored, p=0.5, alternative="two-sided").pvalue)
            assert abs(float(row["ora_direction_p"]) - expected_p) <= 1e-6
            pvals_for_fdr.append(expected_p)
        else:
            assert pd.isna(row["ora_direction_p"])
            pvals_for_fdr.append(1.0)

    expected_by = benjamini_hochberg(pvals_for_fdr, family_size=342, method="by")
    expected_bh = benjamini_hochberg(pvals_for_fdr, family_size=342, method="bh")
    assert np.allclose(committed["ora_direction_by_q"].to_numpy(), expected_by, atol=2e-6)
    assert np.allclose(committed["ora_direction_bh_q"].to_numpy(), expected_bh, atol=2e-6)

    # 2. Run compute_trait_shift_vs_ora_table on a synthetic 3-study, 2-trait fixture (#3006)
    cols_path = tmp_path / "taxa_trait_matrix_columns.tsv"
    pd.DataFrame(
        [
            {
                "column_id": "METPO:1000602",
                "object_name": "aerobic",
                "predicate_name": "has phenotype",
                "member_ids": "METPO:1000602",
            },
            {
                "column_id": "METPO:1000845",
                "object_name": "Acetogenesis",
                "predicate_name": "has phenotype",
                "member_ids": "METPO:1000845",
            },
        ]
    ).to_csv(cols_path, sep="\t", index=False)

    # Background of M=200 unique taxa: 10 carry METPO:1000602, 10 carry METPO:1000845
    ttm_rows = []
    for idx in range(200):
        ttm_rows.append(
            {
                "taxon_id": f"NCBITaxon:{1000 + idx}",
                "METPO:1000602": 1 if idx < 10 else 0,
                "METPO:1000845": 1 if 10 <= idx < 20 else 0,
            }
        )
    ttm_df = pd.DataFrame(ttm_rows)

    # 3 studies, 4 comparisons (s2 has 2 comparisons whose inc/dec hits cancel to a study tie!)
    ora_df = pd.DataFrame(
        [
            # s1-e1: inc strongly enriched for 602 (8/10 vs 10/200), dec unenriched
            {
                "study_id": "s1",
                "experiment_id": "e1",
                "inc_dec": "inc",
                "taxa_count": 10,
                "METPO:1000602": 8,
                "METPO:1000845": 0,
            },
            {
                "study_id": "s1",
                "experiment_id": "e1",
                "inc_dec": "dec",
                "taxa_count": 10,
                "METPO:1000602": 0,
                "METPO:1000845": 0,
            },
            # s2-e1 (inc hit on 602) and s2-e2 (dec hit on 602) -> study s2 ties (S = +1 - 1 = 0)!
            {
                "study_id": "s2",
                "experiment_id": "e1",
                "inc_dec": "inc",
                "taxa_count": 10,
                "METPO:1000602": 8,
                "METPO:1000845": 0,
            },
            {
                "study_id": "s2",
                "experiment_id": "e1",
                "inc_dec": "dec",
                "taxa_count": 10,
                "METPO:1000602": 0,
                "METPO:1000845": 0,
            },
            {
                "study_id": "s2",
                "experiment_id": "e2",
                "inc_dec": "inc",
                "taxa_count": 10,
                "METPO:1000602": 0,
                "METPO:1000845": 0,
            },
            {
                "study_id": "s2",
                "experiment_id": "e2",
                "inc_dec": "dec",
                "taxa_count": 10,
                "METPO:1000602": 8,
                "METPO:1000845": 0,
            },
            # s3-e1: inc hit on 602
            {
                "study_id": "s3",
                "experiment_id": "e1",
                "inc_dec": "inc",
                "taxa_count": 10,
                "METPO:1000602": 8,
                "METPO:1000845": 0,
            },
            {
                "study_id": "s3",
                "experiment_id": "e1",
                "inc_dec": "dec",
                "taxa_count": 10,
                "METPO:1000602": 0,
                "METPO:1000845": 0,
            },
        ]
    )
    wide_df = ora_df.drop(columns=["taxa_count"]).copy()
    slide40_syn = pd.DataFrame(
        [
            {"trait": "METPO:1000602", "trait_label": "aerobic"},
            {"trait": "METPO:1000845", "trait_label": "Acetogenesis"},
        ]
    )
    syn_out = ora_table_mod.compute_trait_shift_vs_ora_table(
        slide40_df=slide40_syn,
        wide_df=wide_df,
        ora_df=ora_df,
        ttm_df=ttm_df,
        cols_path=cols_path,
        expected_trait_count=2,
        expected_study_count=3,
    ).set_index("trait")

    # METPO:1000602: 3 inc lists enriched, 1 dec list enriched; s1 (+1), s2 (0 tied), s3 (+1)
    assert int(syn_out.at["METPO:1000602", "ora_inc_lists"]) == 3
    assert int(syn_out.at["METPO:1000602", "ora_dec_lists"]) == 1
    assert float(syn_out.at["METPO:1000602", "ora_pct_inc_lists"]) == 75.0
    assert int(syn_out.at["METPO:1000602", "ora_studies_up"]) == 2
    assert int(syn_out.at["METPO:1000602", "ora_studies_down"]) == 0
    assert int(syn_out.at["METPO:1000602", "ora_studies_scored"]) == 2
    assert int(syn_out.at["METPO:1000602", "ora_studies_tied"]) == 1
    assert np.isclose(float(syn_out.at["METPO:1000602", "ora_study_mean_delta"]), 2.0 / 3.0)
    assert np.isclose(float(syn_out.at["METPO:1000602", "ora_direction_p"]), 0.5)

    # METPO:1000845: 0 enriched lists -> untestable NaN percentages and p-value, q = 1.0
    assert int(syn_out.at["METPO:1000845", "ora_total_lists"]) == 0
    assert pd.isna(syn_out.at["METPO:1000845", "ora_pct_inc_lists"])
    assert pd.isna(syn_out.at["METPO:1000845", "ora_direction_p"])
    assert float(syn_out.at["METPO:1000845", "ora_direction_bh_q"]) == 1.0


def test_cli_writes_only_to_explicit_tmp_dir_and_rejects_tampered_tables(
    tmp_path: Path,
) -> None:
    out_dir = tmp_path / "rendered"
    assert fig1_mod.main(["--output-dir", str(out_dir)]) == 0
    assert fig8_mod.main(["--output-dir", str(out_dir)]) == 0

    for stem in EXPECTED_STEMS:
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
    # 548 unique corpus studies contribute 568 region-study memberships across the 15 sites
    # because multi-site studies span more than one anatomical region (#3008).
    assert int(summary["studies"].sum()) == 568

    for stem in EXPECTED_STEMS:
        for ext in ("png", "pdf", "svg"):
            target = fig_dir / f"{stem}.{ext}"
            assert target.is_file()
            if ext in ("png", "svg"):
                assert target.stat().st_size < 500 * 1024
            if ext == "svg":
                assert "<text" in target.read_text(encoding="utf-8")

    # Ensure stale pre-rename figure stems are gone (#3008)
    for stale in ("fig6_paired_trait_shift_landscape", "figS_fig6_ora_and_cross_method_comparison"):
        assert not list(fig_dir.glob(f"{stale}.*"))
