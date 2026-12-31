"""The joint stool pattern against its two nulls (#3017)."""

from __future__ import annotations

from collections import Counter
from typing import Any

import numpy as np
import pandas as pd
import pytest
from numpy.typing import NDArray
from scipy import stats

from mtp.sensitivity_runs import joint, joint_null, stage
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs
from mtp.trait_guilds import Profile

TRAITS = list(joint.DIRECTIONS)
DRAWS = 4_000


def _rows(signs: NDArray[np.int8], null: str) -> dict[tuple[int, ...], dict[str, Any]]:
    rows = [
        row
        for row in joint_null.null_rows(signs, "study_vote", draws=DRAWS, seed=1)
        if row["null"] == null
    ]
    return dict(zip(joint_null.PATTERNS, rows, strict=True))


def _linked(studies: int, match: float, seed: int) -> NDArray[np.int8]:
    """Three identical votes per study, which match the declared direction at a given rate."""
    rng = np.random.default_rng(seed)
    one = np.where(rng.random(studies) < match, 1, -1)
    return np.repeat(one[:, None], 3, axis=1).astype(np.int8)


def _independent(studies: int, match: float, seed: int) -> NDArray[np.int8]:
    rng = np.random.default_rng(seed)
    return np.where(rng.random((studies, 3)) < match, 1, -1).astype(np.int8)


def test_the_run_is_opt_in() -> None:
    assert stage.selected_runs([joint_null.NAME]) == [joint_null.NAME]
    assert joint_null.NAME not in stage.selected_runs(None)


def test_codes_name_the_pattern_of_every_study() -> None:
    signs = np.asarray(joint_null.PATTERNS, dtype=np.int8)
    assert joint_null.pattern_codes(signs).tolist() == list(range(27))
    assert joint_null.PATTERNS[0] == joint_null.DECLARED
    assert joint_null.PATTERNS[-1] == joint_null.MIRROR


def test_the_independence_null_keeps_the_votes_of_each_trait() -> None:
    signs = np.random.default_rng(5).integers(-1, 2, size=(40, 3)).astype(np.int8)
    counts = joint_null.null_counts(signs, joint_null.INDEPENDENCE, draws=50)
    patterns = np.asarray(joint_null.PATTERNS)
    for trait in range(3):
        for sign in (-1, 0, 1):
            drawn = counts[:, patterns[:, trait] == sign].sum(axis=1)
            assert set(drawn.tolist()) == {int((signs[:, trait] == sign).sum())}


def test_the_direction_null_only_moves_a_study_to_its_mirror_pattern() -> None:
    signs = np.random.default_rng(6).integers(-1, 2, size=(40, 3)).astype(np.int8)
    observed = Counter(joint_null.pattern_codes(signs).tolist())
    counts = joint_null.null_counts(signs, joint_null.DIRECTION, draws=50)
    for place in range(27):
        pair = observed[place] + (observed[26 - place] if place != 13 else 0)
        both = counts[:, place] + (counts[:, 26 - place] if place != 13 else 0)
        assert set(both.tolist()) == {pair}


@pytest.mark.parametrize("null", joint_null.NULLS)
def test_exact_expectations_equal_the_simulated_means(null: str) -> None:
    signs = np.random.default_rng(7).choice([-1, 0, 1], size=(120, 3), p=[0.3, 0.1, 0.6])
    rows = _rows(signs.astype(np.int8), null)
    assert sum(row["expected"] for row in rows.values()) == pytest.approx(120)
    for row in rows.values():
        assert row["simulated_mean"] == pytest.approx(row["expected"], abs=0.35)


def test_linked_votes_exceed_independence_but_not_the_direction_null() -> None:
    signs = _linked(200, 0.5, seed=8)
    declared = joint_null.DECLARED
    assert _rows(signs, joint_null.INDEPENDENCE)[declared]["p_value"] == 1 / (DRAWS + 1)
    assert _rows(signs, joint_null.DIRECTION)[declared]["p_value"] > 0.05


def test_shifted_independent_votes_exceed_the_direction_null_only() -> None:
    signs = _independent(200, 0.7, seed=9)
    declared = joint_null.DECLARED
    assert _rows(signs, joint_null.INDEPENDENCE)[declared]["p_value"] > 0.05
    row = _rows(signs, joint_null.DIRECTION)[declared]
    assert row["p_value"] == 1 / (DRAWS + 1)
    pair = int((np.abs(signs.sum(axis=1)) == 3).sum())
    exact = stats.binomtest(row["observed"], pair, alternative="greater").pvalue
    assert row["exact_p_value"] == pytest.approx(exact)


def test_monte_carlo_and_exact_direction_values_agree() -> None:
    signs = np.repeat(np.array([[1]] * 15 + [[-1]] * 9), 3, axis=1).astype(np.int8)
    row = _rows(signs, joint_null.DIRECTION)[joint_null.DECLARED]
    assert row["p_value"] == pytest.approx(row["exact_p_value"], abs=0.02)


def _baseline() -> Baseline:
    """Twelve stool studies of one condition and one saliva study, all annotated."""
    rng = np.random.default_rng(10)
    keys = [(f"s{i}", f"e{i}") for i in range(13)]
    index = pd.MultiIndex.from_tuples(keys, names=["study_id", "experiment_id"])
    sites = {key: "Feces" if number < 12 else "Saliva" for number, key in enumerate(keys)}
    profiles = []
    for study, experiment in keys:
        for direction in ("inc", "dec"):
            guilds = dict(zip(TRAITS, map(int, rng.integers(0, 4, 3)), strict=True))
            total = sum(guilds.values()) + 2
            profiles.append(
                Profile(study, experiment, direction, "c", sites[study, experiment], guilds, total)
            )
    inputs = BoundInputs(
        traits=tuple(TRAITS),
        labels=dict(zip(TRAITS, TRAITS, strict=True)),
        profiles=pd.DataFrame(),
        screen_profiles=tuple(profiles),
        body_sites=sites,
        conditions=pd.DataFrame({"condition": ["c"] * 13}, index=index),
        reported={},
        matrix={},
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    pairs = pd.DataFrame(rng.normal(size=(13, 3)), index=index, columns=TRAITS)
    return Baseline(inputs=inputs, pairs=pairs)


def test_observed_patterns_are_those_of_the_joint_run() -> None:
    base = _baseline()
    output = joint_null.build_joint_null(base, draws=200)
    table = output.table
    assert len(table) == 2 * 2 * 27
    assert table.groupby(["basis", "null"])["observed"].sum().tolist() == [12] * 4
    released = joint.build_joint(base).table.to_dict("records")
    for cell in released:
        if cell["test"] == "counts" and cell["denominator"] == "eligible":
            if cell["population"] != "all_stool":
                continue
            rows = [
                row
                for row in table.to_dict("records")
                if (row["basis"], row["pattern"]) == (cell["basis"], "declared")
            ]
            for row in rows:
                assert row["observed"] == cell["all_three"]
                assert row["family_size"] == 4
            independent = next(r for r in rows if r["null"] == joint_null.INDEPENDENCE)
            assert independent["expected"] == pytest.approx(cell["expected_all_three"])
    assert int(table["p_value"].notna().sum()) == 4


def test_refuses_counts_that_differ_from_the_joint_run() -> None:
    base = _baseline()
    rows = joint_null.build_joint_null(base, draws=10).table.to_dict("records")
    changed: list[dict[str, Any]] = [{str(k): v for k, v in row.items()} for row in rows]
    changed[0]["observed"] += 1
    with pytest.raises(GateMismatch, match="joint_directions"):
        joint_null.check_joint(base, changed)
