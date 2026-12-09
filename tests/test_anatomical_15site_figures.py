"""Exercise the cohort captions and isolation of the sensitivity figure bundle."""

from pathlib import Path
from unittest.mock import Mock

import pytest

from mtp import anatomical_15site_cooccurrence as site


def test_caption_keeps_unique_studies_separate_from_regional_totals() -> None:
    summaries = [
        site.RegionSummary("A", "Skin", 2, 4, 2, 1, "half", 0.0, 0.0, (), ()),
        site.RegionSummary("B", "Skin", 3, 6, 3, 2, "half", 0.0, 0.0, (), ()),
    ]
    assert site._cohort_caption(summaries, (4, 5, 2)) == (
        "4 studies · 5 paired comparisons · 10 profiles · 2 condition labels"
    )
    with pytest.raises(ValueError, match="pair counts disagree"):
        site._cohort_caption(summaries, (4, 6, 2))


@pytest.mark.parametrize("exclude", [False, True])
def test_cli_routes_figures_and_table_to_same_cohort(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, exclude: bool
) -> None:
    compute, oxygen, heatmap, table = (Mock() for _ in range(4))
    monkeypatch.setattr(site, "compute_15site_summaries", compute)
    monkeypatch.setattr(site, "render_main_oxygen_figure", oxygen)
    monkeypatch.setattr(site, "render_cooccurrence_heatmap", heatmap)
    monkeypatch.setattr(site, "export_supp_table_tsv", table)
    args = ["--repo-root", str(tmp_path), "--output-dir", str(tmp_path)]
    if exclude:
        args.append("--exclude-within-patient")
    assert site.main(args) == 0
    compute.assert_called_once_with(
        tmp_path, ora_profiles_path=None, taxa_matrix_path=None, exclude_within_patient=exclude
    )
    out = tmp_path / "without-within-patient" if exclude else tmp_path
    for figure in (oxygen, heatmap):
        figure.assert_called_once_with(
            compute.return_value, out, cohort_totals=site.COHORT_TOTALS[exclude]
        )
    table.assert_called_once_with(compute.return_value, out)
