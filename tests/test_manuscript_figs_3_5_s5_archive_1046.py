"""Verify archived manuscript Figures 3, 5, and S5 masters and producer scripts (#1046)."""

from __future__ import annotations

import argparse
import hashlib
import html
import importlib
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from PIL import Image

from mtp.condition_harmonization import HIV_VS_CONTROL, NEITHER, read_audit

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


@pytest.mark.parametrize(
    ("height", "ratios", "gap", "panel"),
    [(4.3, [1.0], 0, 0), (9.0, [1.12, 1.0], 0.60, 0), (15.0, [1.32, 1.08, 0.98], 0.62, 1)],
)
def test_large_panel_a_keeps_rows_legible_and_other_panels_unchanged(
    height: float, ratios: list[float], gap: float, panel: int
) -> None:
    def sizes(rows: int) -> np.ndarray:
        h, weights, spacing = ncasm_figs._panel_a_layout(rows, height, ratios, gap, panel)
        if rows == 7:
            assert (h, weights, spacing) == (height, ratios, gap)
        fig = plt.figure(figsize=(9.8, h))
        try:
            grid = fig.add_gridspec(len(weights), 1, height_ratios=weights, hspace=spacing)
            return np.array([grid[i].get_position(fig).height * h for i in range(len(weights))])
        finally:
            plt.close(fig)

    baseline, expanded = sizes(7), sizes(34)
    np.testing.assert_allclose(np.delete(expanded, panel), np.delete(baseline, panel))
    # Allow for the horizontal color bar and its padding.
    assert expanded[panel] * (1 - 0.055 - 0.08) * 72 / 34 > 12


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


def _stool(sizes: dict[str, tuple[int, int]]) -> pd.DataFrame:
    """Stool comparisons of made-up conditions, given their comparison and study counts."""
    rows = [
        (f"{name}-study-{number % studies}", f"{name}-comparison-{number}", name)
        for name, (comparisons, studies) in sizes.items()
        for number in range(comparisons)
    ]
    frame = pd.DataFrame(rows, columns=["study_id", "experiment_id", "condition"])
    return frame.sample(frac=1, random_state=0).set_index(["study_id", "experiment_id"])


def _panel_a(stool: pd.DataFrame, rule: str) -> list[str]:
    selection = ncasm_figs.parse_panel_a_rule(rule)
    return [name for name, _ in ncasm_figs.panel_a_groups(stool, selection)]


def test_default_panel_a_rule_is_the_archived_selection() -> None:
    selection = ncasm_figs.parse_panel_a_rule("min-comparisons:17")
    assert selection == ncasm_figs.ARCHIVED_PANEL_A
    table = pd.read_csv(ARCHIVE_DIR / selection.table_name, sep="\t")
    archived = table.drop_duplicates("condition").set_index("condition")
    sizes = {
        str(name): (int(row["n_comparisons"]), int(row["n_studies"]))
        for name, row in archived.iterrows()
    }
    # The last condition is one comparison short, whatever its number of studies.
    stool = _stool({**sizes, "Many studies": (16, 16)})
    groups = ncasm_figs.panel_a_groups(stool, selection)
    assert [name for name, _ in groups] == list(archived.index)
    for name, group in groups:
        assert (len(group), group.index.get_level_values("study_id").nunique()) == sizes[name]
    artwork = html.unescape(
        (ARCHIVE_DIR / "fig5_slides43_44_stool_multiscale_heatmaps.svg").read_text(encoding="utf-8")
    )
    assert selection.panel_title([name for name, _ in groups]) in artwork
    assert selection.suffix == ""


def test_study_rule_counts_unique_studies_and_not_comparisons() -> None:
    stool = _stool({"Few studies": (40, 9), "One each": (10, 10), "Most studies": (12, 11)})
    assert _panel_a(stool, "min-studies:10") == ["Most studies", "One each"]
    assert _panel_a(stool, "min-comparisons:12") == ["Few studies", "Most studies"]


@pytest.mark.parametrize(
    ("rule", "sizes"),
    [
        ("min-studies:10", {"C": (30, 10), "A": (11, 10), "B": (20, 10), "D": (50, 9)}),
        ("min-comparisons:10", {"C": (10, 2), "A": (10, 9), "B": (10, 4), "D": (9, 9)}),
    ],
)
def test_conditions_tied_at_the_minimum_are_all_kept_by_name(
    rule: str, sizes: dict[str, tuple[int, int]]
) -> None:
    assert _panel_a(_stool(sizes), rule) == ["A", "B", "C"]


def test_harmonized_labels_use_the_paired_condition_strata() -> None:
    audit = read_audit().reset_index()
    direct = audit[audit["scope"] == HIV_VS_CONTROL].groupby("condition").head(2)
    other = audit[audit["scope"] == NEITHER].head(2)
    rows = pd.concat([direct, other])
    stool = rows.assign(study_id=[f"study-{i}" for i in range(len(rows))]).set_index(
        ["study_id", "experiment_id"]
    )[["condition"]]
    recorded = ncasm_figs.PanelASelection(unit="studies", minimum=1)
    names = [name for name, _ in ncasm_figs.panel_a_groups(stool, recorded)]
    assert sorted(names) == sorted(set(rows["condition"]))
    harmonized = ncasm_figs.PanelASelection(unit="studies", minimum=1, labels="harmonized")
    [(name, group)] = ncasm_figs.panel_a_groups(stool, harmonized)
    assert name == "HIV infection"
    assert set(group.index.get_level_values("experiment_id")) == set(direct["experiment_id"])


def test_panel_a_outputs_name_the_rule() -> None:
    names = set()
    conditions = ["Obesity", "HIV infection"]
    for labels in ("recorded", "harmonized"):
        selection = ncasm_figs.PanelASelection(unit="studies", minimum=10, labels=labels)
        assert "min10studies" in selection.table_name
        assert "min10studies" in selection.suffix
        names.add(selection.table_name)
        for title in (
            selection.panel_title(conditions),
            selection.standalone_title(conditions),
            selection.sensitivity_title(conditions),
        ):
            assert "2 " in title
            assert "\u226510 studies" in title
            assert ("HIV-versus-control comparisons only" in title) == (labels == "harmonized")
            assert ("not only HIV versus control" in title) == (labels == "recorded")
    assert len(names | {ncasm_figs.ARCHIVED_PANEL_A.table_name}) == 3


@pytest.mark.parametrize("labels", ["recorded", "harmonized"])
def test_panel_a_mentions_hiv_only_when_it_has_an_hiv_row(labels: str) -> None:
    selection = ncasm_figs.PanelASelection(unit="studies", minimum=20, labels=labels)
    assert "HIV" not in selection.panel_title(["Obesity", "Colorectal cancer"])


def test_the_selection_reaches_the_written_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # 935 comparisons in 548 studies, as the producer requires. Obesity has more
    # comparisons, colorectal cancer more studies; the rest is not stool.
    traits = [*ncasm_figs.PINNED_9_TRAITS, *(f"made-up:{i}" for i in range(333))]
    rows = [(f"o{i % 9}", f"o{i}", "Obesity", "Feces") for i in range(40)]
    rows += [(f"c{i}", f"c{i}", "Colorectal cancer", "Feces") for i in range(12)]
    rows += [(f"s{i % 527}", f"s{i}", "Asthma", "Sputum") for i in range(883)]
    experiments = pd.DataFrame(
        rows, columns=["study_id", "experiment_id", "condition", "body_site"]
    ).assign(group_0_name="", group_1_name="")
    pairs = pd.DataFrame(
        np.random.default_rng(0).normal(size=(len(rows), len(traits))),
        columns=traits,
        index=pd.MultiIndex.from_frame(experiments[["study_id", "experiment_id"]]),
    )
    files = {
        "run.json": pd.DataFrame(),
        "study_trait_profiles_wide.tsv": pd.DataFrame(columns=traits),
        "taxa_trait_matrix_columns.tsv": pd.DataFrame({"column_id": traits, "object_name": traits}),
        "experiments.tsv": experiments,
    }
    monkeypatch.setattr(
        ncasm_figs,
        "verified_bytes",
        lambda path, _digest: files[path.name].to_csv(sep="\t", index=False).encode(),
    )
    monkeypatch.setattr(
        ncasm_figs,
        "compute_composition_contrasts",
        lambda _counts, columns: SimpleNamespace(pair_contrasts=pairs[columns]),
    )
    for rule, condition in (
        ("min-comparisons:17", "Obesity"),
        ("min-studies:10", "Colorectal cancer"),
    ):
        selection = ncasm_figs.panel_a_selection(ncasm_figs.parse_panel_a_rule(rule), None)
        diseases, _ = ncasm_figs.compute_stool_tables(tmp_path, tmp_path, selection)
        written = pd.read_csv(tmp_path / selection.table_name, sep="\t")
        for table in (diseases, written):
            assert list(table["condition"].unique()) == [condition]
            assert list(table["trait"]) == ncasm_figs.PINNED_9_TRAITS
        kept = experiments[experiments["condition"] == condition]
        assert set(written["n_comparisons"]) == {len(kept)}
        assert set(written["n_studies"]) == {kept["study_id"].nunique()}


@pytest.mark.parametrize(
    "text", ["min-studies", "min-studies:0", "min-studies:-1", "min-studies:x", "top:7", ""]
)
def test_malformed_panel_a_rules_are_refused(text: str) -> None:
    with pytest.raises(argparse.ArgumentTypeError, match="min-comparisons:N or min-studies:N"):
        ncasm_figs.parse_panel_a_rule(text)


def test_panel_a_refuses_an_empty_selection_and_unknown_labels() -> None:
    stool = _stool({"A": (3, 2)})
    with pytest.raises(ValueError, match="No stool condition has \u22653 studies"):
        _panel_a(stool, "min-studies:3")
    with pytest.raises(ValueError, match="Unknown condition labels"):
        ncasm_figs.panel_a_groups(stool, ncasm_figs.PanelASelection(labels="other"))


@pytest.mark.parametrize(
    ("options", "expected"),
    [
        ([], {}),
        (
            ["--panel-a-rule", "min-studies:10"],
            {"unit": "studies", "minimum": 10, "labels": "harmonized"},
        ),
        (
            ["--panel-a-rule", "min-studies:10", "--panel-a-labels", "recorded"],
            {"unit": "studies", "minimum": 10, "labels": "recorded"},
        ),
        (["--panel-a-labels", "harmonized"], {"labels": "harmonized"}),
    ],
)
def test_command_line_passes_the_panel_a_selection(
    options: list[str],
    expected: dict[str, object],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seen: list[object] = []

    def record(*args: object) -> list[Path]:
        seen.append(args[-1])
        return []

    monkeypatch.setattr(ncasm_figs, "build_all_figures", record)
    monkeypatch.setattr(
        sys, "argv", ["figures", "--core-run", "core", "--output-dir", str(tmp_path), *options]
    )
    ncasm_figs.main()
    assert seen == [ncasm_figs.PanelASelection(**expected)]
