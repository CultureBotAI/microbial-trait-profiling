"""Exercise the empirical and sensitivity cut paths through the command-line entry point."""

from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest
from scipy.cluster.hierarchy import fcluster

from mtp import anatomical_cluster_enrichment as enrichment
from mtp.anatomical_15site_cooccurrence import SHARED_14_TRAITS, RegionSummary, TraitCall


@pytest.fixture
def regions() -> list[RegionSummary]:
    # Two pairs of traits share a site. Both within-site merges occur at distance zero,
    # so there is a two-cluster horizontal cut but no three-cluster horizontal cut.
    calls = [
        TraitCall(tid, label, 1.0, 100.0, 1, 1, 0, 0, False)
        for tid, label in list(SHARED_14_TRAITS.items())[:4]
    ]
    return [
        RegionSummary(site, "system", 1, 2, 1, 1, "white", 0.0, 0.0, tuple(pair), ())
        for site, pair in [("site A", calls[:2]), ("site B", calls[2:])]
    ]


def test_tied_merge_heights_cannot_be_reported_as_an_extra_cut(
    regions: list[RegionSummary],
) -> None:
    ordered, _, tree, leaves, metrics = enrichment.build_dendrogram_and_metrics(regions)
    assert [m.k for m in metrics] == [2]
    assert len(enrichment.extract_diagonal_clusters(ordered, tree, leaves, 2)) == 2
    with pytest.raises(ValueError, match=r"Requested k=3.*produces 2"):
        enrichment.extract_diagonal_clusters(ordered, tree, leaves, 3)


@pytest.mark.parametrize(("k", "message"), [(3, "not realized"), (13, "invalid choice")])
def test_unavailable_cut_reports_usage_error_without_writing(
    regions: list[RegionSummary],
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    k: int,
    message: str,
) -> None:
    monkeypatch.setattr(enrichment, "compute_15site_summaries", Mock(return_value=regions))
    with pytest.raises(SystemExit) as exc:
        enrichment.main(["--n-clusters", str(k), "--output-dir", str(tmp_path)])
    assert exc.value.code == 2
    assert message in capsys.readouterr().err
    assert list(tmp_path.iterdir()) == []


def test_explicit_cut_keeps_publication_outputs_and_records_selection_method(
    regions: list[RegionSummary],
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    ordered, cooc, *_ = enrichment.build_dendrogram_and_metrics(regions)
    # The original fixed groups need not be adjacent in the new empirical tree.
    curated_two = ((ordered[0], ordered[2]), (ordered[1], ordered[3]))
    monkeypatch.setattr(enrichment, "CURATED_C1_C8_MEMBERS", curated_two)
    load_regions = Mock(return_value=regions)
    load_cohort = Mock()
    monkeypatch.setattr(enrichment, "compute_15site_summaries", load_regions)
    monkeypatch.setattr(enrichment, "build_study_level_cohort", load_cohort)
    for method in (
        "score_anatomy_enrichment",
        "score_category_enrichment",
        "score_condition_enrichment",
    ):
        monkeypatch.setattr(enrichment, method, Mock(return_value=pd.DataFrame()))
    draw = Mock()
    monkeypatch.setattr(enrichment, "render_cluster_enrichment_figure", draw)

    args = ["--output-dir", str(tmp_path)]
    assert enrichment.main(args) == 0
    canonical = tmp_path / "cluster_validation_metrics.tsv"
    before = canonical.read_bytes()
    assert draw.call_args.kwargs["selection_method"] == "empirical"
    assert draw.call_args.args[-1] == tmp_path

    assert enrichment.main([*args, "--partition", "empirical"]) == 0
    assert canonical.read_bytes() == before
    assert draw.call_args.kwargs["selection_method"] == "empirical"
    assert draw.call_args.args[-1] == tmp_path

    assert enrichment.main([*args, "--partition", "curated"]) == 0
    assert canonical.read_bytes() == before
    assert draw.call_args.kwargs["selection_method"] == "curated"
    curated_dir = tmp_path / "curated-k-2"
    assert draw.call_args.args[-1] == curated_dir
    assert draw.call_args.args[0] == [trait for group in curated_two for trait in group]
    order = [0, 2, 1, 3]
    np.testing.assert_array_equal(draw.call_args.args[1], cooc[np.ix_(order, order)])

    assert enrichment.main([*args, "--partition", "curated", "--exclude-within-patient"]) == 0
    assert draw.call_args.args[-1] == tmp_path / "without-within-patient" / "curated-k-2"
    assert draw.call_args.kwargs["exclude_within_patient"] is True
    assert load_regions.call_args.kwargs["exclude_within_patient"] is True
    assert load_cohort.call_args.kwargs["exclude_within_patient"] is True
    assert canonical.read_bytes() == before

    assert enrichment.main([*args, "--n-clusters", "2"]) == 0
    assert canonical.read_bytes() == before
    assert draw.call_args.kwargs["selection_method"] == "sensitivity"
    sensitivity_dir = tmp_path / "sensitivity-k-2"
    assert draw.call_args.args[-1] == sensitivity_dir

    curated_metrics = pd.read_csv(curated_dir / canonical.name, sep="\t")
    assert list(curated_metrics.loc[curated_metrics["selected"], "k"]) == [2]
    assert list(curated_metrics.loc[curated_metrics["selected"], "selection_method"]) == ["curated"]
    for directory, mode in [(tmp_path, "empirical"), (sensitivity_dir, "sensitivity")]:
        metrics = pd.read_csv(directory / canonical.name, sep="\t")
        assert list(metrics.loc[metrics["selected"], "k"]) == [2]
        assert set(metrics["selection_method"]) == {mode}


@pytest.mark.parametrize("partition", ["empirical", "curated"])
def test_explicit_selection_flags_conflict_before_loading_inputs(
    partition: str, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    load_inputs = Mock()
    monkeypatch.setattr(enrichment, "compute_15site_summaries", load_inputs)
    with pytest.raises(SystemExit) as exc:
        enrichment.main(
            ["--output-dir", str(tmp_path), "--partition", partition, "--n-clusters", "8"]
        )
    assert exc.value.code == 2
    load_inputs.assert_not_called()
    assert list(tmp_path.iterdir()) == []


def test_export_defaults_to_empirical_and_requires_a_curated_partition_metric(
    regions: list[RegionSummary], tmp_path: Path
) -> None:
    ordered, cooc, tree, leaves, metrics = enrichment.build_dendrogram_and_metrics(regions)
    clusters = enrichment.extract_diagonal_clusters(ordered, tree, leaves, 2)
    frame = pd.DataFrame()
    args = (metrics, 2, clusters, frame, frame, frame)
    paths = enrichment.export_cluster_enrichment_tables(*args, tmp_path)
    table = pd.read_csv(paths["validation"], sep="\t")
    assert table.loc[table["selected"], "selection_method"].tolist() == ["empirical"]
    for row in table.itertuples():
        np.testing.assert_array_equal(
            fcluster(tree, t=row.cut_distance, criterion="distance"),
            fcluster(tree, t=row.k, criterion="maxclust"),
        )

    invalid = tmp_path / "invalid"
    with pytest.raises(ValueError, match="Supply a curated metric"):
        enrichment.export_cluster_enrichment_tables(*args, invalid, selection_method="curated")
    with pytest.raises(ValueError, match="selected partition"):
        enrichment.export_cluster_enrichment_tables(
            *args, invalid, selection_method="curated", curated_metric=metrics[0]
        )
    curated = enrichment.evaluate_partition_metric(ordered, cooc, metrics[0].cophenetic_r, clusters)
    with pytest.raises(ValueError, match="Supply a curated metric"):
        enrichment.export_cluster_enrichment_tables(*args, invalid, curated_metric=curated)
    assert not invalid.exists()
