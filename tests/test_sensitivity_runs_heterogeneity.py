"""Spread between stool conditions, label groupings and detectable shifts (#2981)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from mtp.sensitivity_runs import heterogeneity as run
from mtp.sensitivity_runs import stage
from mtp.sensitivity_runs.conditions import stool_conditions
from mtp.sensitivity_runs.extended import EXTRA_NAMES
from mtp.sensitivity_runs.gate import Baseline
from mtp.sensitivity_runs.runs import RunOutput
from test_sensitivity_runs_conditions import LAYOUT, TRAITS, build_baseline, draw

DECLARED = run.Declaration(
    TRAITS[:2],
    {run.SEPARATE: {}, "joined": {"Beta or Gamma": ("Beta", "Gamma")}},
    "Beta",
)

ORDER = ("Alpha", "Gamma", "Epsilon", "Beta")


@pytest.fixture
def baseline() -> Baseline:
    return build_baseline(draw([*LAYOUT, ("Epsilon", "Feces", range(71, 75), 1)]))


@pytest.fixture
def output(baseline: Baseline) -> RunOutput:
    return run.build_heterogeneity(baseline, declared=DECLARED)


def test_the_run_is_opt_in_and_its_declaration_is_part_of_the_producer() -> None:
    assert run.NAME in EXTRA_NAMES
    assert run.NAME not in stage.selected_runs(None)
    assert "methods/sensitivity_stool_heterogeneity.json" in stage._producer(None)["code_inventory"]


def test_the_committed_declaration_holds_the_five_traits_and_three_groupings() -> None:
    declared = run.read_declaration()
    assert len(declared.traits) == 5
    assert list(declared.groupings) == [
        "separate",
        "constipation_merged",
        "inflammatory_bowel_disease_merged",
    ]
    assert declared.positive_control == "Ulcerative colitis"


@pytest.mark.parametrize(
    "change",
    [
        {"groupings": {"joined": {"A or B": ["A", "B"]}}},
        {"groupings": {"separate": {}, "joined": {"A": ["A"]}}},
        {"groupings": {"separate": {}, "joined": {"x": ["A", "B"], "y": ["B", "C"]}}},
        {"traits": ["t", "t"]},
        {"traits": []},
    ],
)
def test_an_unusable_declaration_is_refused(
    change: dict[str, object], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw = {"traits": ["t"], "groupings": {"separate": {}}, "positive_control": "A", **change}
    path = tmp_path / "declaration.json"
    path.write_text(json.dumps(raw))
    monkeypatch.setattr(run, "DECLARATION_PATH", path)
    with pytest.raises(ValueError, match=r"Declare distinct traits|Merged condition labels"):
        run.read_declaration()


def test_zero_between_condition_variance_gives_the_fixed_effect_mean() -> None:
    means, variances = np.array([0.1, -0.4, 0.9, 0.3]), np.array([0.04, 0.01, 0.25, 0.09])
    pooled = run.random_effects(means, variances, tau2=0.0)
    assert pooled.mean == pytest.approx(np.average(means, weights=1 / variances), rel=1e-12)
    assert pooled.i2 == 0


def test_equal_variances_give_the_closed_form_estimate() -> None:
    means, v = np.array([-1.0, 0.0, 0.5, 2.5]), 0.2
    pooled = run.random_effects(means, np.full(4, v))
    spread = float(means.var(ddof=1))
    assert pooled.tau2 == pytest.approx(spread - v, rel=1e-9)
    assert pooled.mean == pytest.approx(means.mean(), rel=1e-12)
    assert pooled.standard_error == pytest.approx(np.sqrt(spread / 4), rel=1e-9)
    assert pooled.i2 == pytest.approx((spread - v) / spread, rel=1e-9)
    # Q-profile limits: 3 * spread / (tau2 + v) equals each chi-square quantile.
    for limit, tail in ((pooled.tau2_low, 0.975), (pooled.tau2_high, 0.025)):
        assert limit == pytest.approx(max(0, 3 * spread / stats.chi2.ppf(tail, 3) - v), rel=1e-9)
    reach = stats.t.ppf(0.975, 2) * np.sqrt(spread - v + spread / 4)
    assert pooled.prediction_high - pooled.mean == pytest.approx(reach, rel=1e-9)


def test_close_means_give_no_spread_and_an_interval_that_is_not_narrowed() -> None:
    pooled = run.random_effects(np.array([0.1, 0.11, 0.09]), np.full(3, 0.3))
    assert pooled.tau2 == pooled.tau2_low == pooled.i2 == 0
    assert pooled.standard_error == pytest.approx(np.sqrt(0.1), rel=1e-12)


@pytest.mark.parametrize(
    ("means", "variances"),
    [([0.1, 0.2], [1.0, 1.0]), ([0.1, 0.2, 0.3], [1.0, 0.0, 1.0]), ([0.1, np.nan, 0.3], [1.0] * 3)],
)
def test_unusable_condition_means_are_refused(means: list[float], variances: list[float]) -> None:
    with pytest.raises(ValueError, match=r"prediction interval|positive variances"):
        run.random_effects(np.array(means), np.array(variances))


@pytest.mark.parametrize("studies", [3, 12, 36])
def test_the_detectable_shift_has_the_stated_power_in_simulation(studies: int) -> None:
    shift = run.detectable_shift(studies, 1.7, alpha=0.05, power=0.8)
    random = np.random.default_rng(2981)
    draws = random.normal(shift, 1.7, size=(20_000, studies))
    found = stats.ttest_1samp(draws, 0.0, axis=1).pvalue <= 0.05
    assert found.mean() == pytest.approx(0.8, abs=0.012)
    assert run.detectable_shift(studies, 1.7, alpha=0.05 / 170, power=0.8) > shift


def test_one_study_has_no_detectable_shift() -> None:
    assert np.isnan(run.detectable_shift(1, 1.0, alpha=0.05, power=0.8))


def _study_means(baseline: Baseline, condition: str, trait: str) -> pd.Series:
    """Study means of one stool condition, without the module's helpers."""
    kept = baseline.pairs.index.isin(stool_conditions(baseline).strata[condition])
    return baseline.pairs[kept][trait].groupby(level="study_id").mean()


def test_forest_rows_equal_the_stool_conditions_and_end_with_the_summaries(
    baseline: Baseline, output: RunOutput
) -> None:
    table = output.table
    assert list(table.columns) == run.COLUMNS
    rows = table[(table.grouping == run.SEPARATE) & (table.trait == TRAITS[0])]
    # Studies: five, five, four and three. Delta has two and is left out.
    assert rows.condition.iloc[:4].tolist() == list(ORDER)
    assert rows.row_kind.iloc[4:].tolist() == [run.ROW_POOLED, run.ROW_PREDICTION] * 2
    assert rows.row_order.tolist() == list(range(1, 9))
    assert rows.loc[rows.positive_control, "condition"].tolist() == ["Beta"]
    studies = _study_means(baseline, "Beta", TRAITS[0])
    beta = rows.set_index("condition").loc["Beta"]
    interval = stats.ttest_1samp(studies, 0.0).confidence_interval(0.95)
    assert beta.mean_delta_z == pytest.approx(studies.mean(), rel=1e-12)
    assert (beta.interval_low, beta.interval_high) == pytest.approx(
        (interval.low, interval.high), rel=1e-9
    )


def test_the_pooled_row_follows_from_the_study_means(baseline: Baseline, output: RunOutput) -> None:
    groups = [_study_means(baseline, name, TRAITS[1]) for name in ORDER]
    sizes = np.array([len(group) for group in groups])
    squares = sum(((group - group.mean()) ** 2).sum() for group in groups)
    within = squares / (sizes.sum() - len(ORDER))
    expected = run.random_effects(np.array([group.mean() for group in groups]), within / sizes)
    table = output.table
    row = table[
        (table.grouping == run.SEPARATE)
        & (table.trait == TRAITS[1])
        & (table.variance_rule == run.POOLED_WITHIN)
        & (table.row_kind == run.ROW_POOLED)
    ].iloc[0]
    assert row.mean_delta_z == pytest.approx(expected.mean, rel=1e-12)
    assert row.tau2 == pytest.approx(expected.tau2, abs=1e-12)
    assert row.within_condition_sd == pytest.approx(np.sqrt(within), rel=1e-12)


def test_a_grouping_joins_only_the_declared_labels(baseline: Baseline, output: RunOutput) -> None:
    rows = output.table[(output.table.grouping == "joined") & (output.table.trait == TRAITS[0])]
    names = rows.condition.dropna().tolist()
    assert names == ["Beta or Gamma", "Alpha", "Epsilon"]
    joined = run.merge_strata(
        stool_conditions(baseline).strata, {"Beta or Gamma": ("Beta", "Gamma")}
    )
    assert "Delta" in joined
    assert "Beta" not in joined
    with pytest.raises(ValueError, match="absent"):
        run.merge_strata(joined, {"new": ("Beta", "Alpha")})


def test_shared_studies_are_reported_and_an_absent_control_refuses(
    baseline: Baseline, output: RunOutput
) -> None:
    # Study 1 gives a mean to Alpha and to Gamma.
    shared = output.counts["groupings"][run.SEPARATE]
    assert shared["studies_in_more_than_one_condition"] == 1
    assert shared["pairs"] == [{"conditions": ["Alpha", "Gamma"], "studies": 1}]
    absent = run.Declaration(DECLARED.traits, DECLARED.groupings, "Delta")
    with pytest.raises(ValueError, match="positive control"):
        run.build_heterogeneity(baseline, declared=absent)


def test_study_means_without_variation_are_refused() -> None:
    cells: list[dict[str, object]] = []
    groups = {name: np.zeros(3) for name in ("a", "b", "c")}
    with pytest.raises(ValueError, match="do not vary"):
        run._trait_rows(cells, groups, alpha_corrected=0.01, totals={})


def test_counts_are_whole_numbers(output: RunOutput) -> None:
    assert isinstance(output.table["studies"].dtype, pd.Int64Dtype)
