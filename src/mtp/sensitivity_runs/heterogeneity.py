"""How much the stool shifts vary between conditions, and what the tests could detect (#2981).

The run summarizes the condition means of a short declared trait list with a
random-effects model and gives, for each condition, the smallest mean shift a
study t test would detect. It makes no test. The per-condition tests, the
contrasts with the other stool studies and the Kruskal-Wallis test are in
``conditions``.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from itertools import combinations
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import integrate, optimize, stats

from mtp.paths import REPO_ROOT
from mtp.sensitivity_runs.conditions import (
    CONFIDENCE,
    ConditionSet,
    _condition_cells,
    _declared_traits,
    _released_directions,
    _stratum,
    stool_conditions,
)
from mtp.sensitivity_runs.contrasts import MISSING, VARIANCE_FLOOR, study_means
from mtp.sensitivity_runs.gate import Baseline
from mtp.sensitivity_runs.inputs import PairKey
from mtp.sensitivity_runs.runs import Z_ALL_LISTS, RunOutput, _restricted, _studies

NAME = "stool_heterogeneity"
DECLARATION_PATH = REPO_ROOT / "methods/sensitivity_stool_heterogeneity.json"
SEPARATE = "separate"
MINIMUM_STUDIES = 3
POWER = 0.80
ALPHA = 0.05

POOLED_WITHIN = "pooled_within_condition"
OWN = "own_condition"
VARIANCE_RULES = (POOLED_WITHIN, OWN)

ROW_CONDITION = "condition"
ROW_POOLED = "pooled_mean"
ROW_PREDICTION = "prediction_interval"

COLUMNS = [
    "run",
    "grouping",
    "trait",
    "trait_label",
    "row_kind",
    "row_order",
    "variance_rule",
    "condition",
    "positive_control",
    "released_direction",
    "z_basis",
    "conditions",
    "comparisons",
    "studies",
    "condition_study_means",
    "mean_delta_z",
    "interval_low",
    "interval_high",
    "study_delta_z_sd",
    "studies_up",
    "studies_down",
    "studies_tied",
    "within_condition_sd",
    "detectable_shift",
    "detectable_shift_corrected",
    "standard_error",
    "tau2",
    "tau2_low",
    "tau2_high",
    "i2",
    "i2_low",
    "i2_high",
    "cochran_q",
]
_COUNTS = (
    "row_order",
    "released_direction",
    "conditions",
    "comparisons",
    "studies",
    "condition_study_means",
    "studies_up",
    "studies_down",
    "studies_tied",
)
Groupings = dict[str, dict[str, tuple[str, ...]]]


@dataclass(frozen=True)
class Declaration:
    """The traits, the label groupings and the named positive control of the run."""

    traits: tuple[str, ...]
    groupings: Groupings
    positive_control: str


def read_declaration() -> Declaration:
    raw = json.loads(DECLARATION_PATH.read_bytes())
    groupings: Groupings = {
        str(name): {str(new): tuple(labels) for new, labels in merged.items()}
        for name, merged in raw["groupings"].items()
    }
    traits = tuple(raw["traits"])
    if groupings.get(SEPARATE) != {} or not traits or len(set(traits)) != len(traits):
        raise ValueError("Declare distinct traits and a grouping that merges nothing")
    for name, merged in groupings.items():
        labels = [label for members in merged.values() for label in members]
        if len(set(labels)) != len(labels) or any(len(m) < 2 for m in merged.values()):
            raise ValueError(f"Merged condition labels overlap or stand alone: {name}")
    return Declaration(traits, groupings, str(raw["positive_control"]))


def merge_strata(
    strata: Mapping[str, frozenset[PairKey]], merged: Mapping[str, Sequence[str]]
) -> dict[str, frozenset[PairKey]]:
    """Join the declared conditions; every declared label must name a stool condition."""
    result = dict(strata)
    for name, labels in merged.items():
        absent = [label for label in labels if label not in strata]
        if absent or name in strata:
            raise ValueError(f"Cannot merge stool conditions into {name!r}; absent: {absent}")
        result[name] = frozenset().union(*(result.pop(label) for label in labels))
    return result


@dataclass(frozen=True)
class Pooled:
    """A random-effects summary of condition means."""

    mean: float
    standard_error: float
    low: float
    high: float
    prediction_low: float
    prediction_high: float
    tau2: float
    tau2_low: float
    tau2_high: float
    i2: float
    i2_low: float
    i2_high: float
    cochran_q: float


def _weighted(means: NDArray[np.float64], variances: NDArray[np.float64], tau2: float) -> Any:
    weights = 1.0 / (variances + tau2)
    center = float((weights * means).sum() / weights.sum())
    return weights, center, float((weights * (means - center) ** 2).sum())


def _solve_tau2(means: NDArray[np.float64], variances: NDArray[np.float64], target: float) -> float:
    """The between-condition variance at which the generalized Q equals ``target``.

    Q falls as the variance grows. A Q already at or below the target gives zero.
    """

    def excess(tau2: float) -> float:
        return float(_weighted(means, variances, tau2)[2]) - target

    if excess(0.0) <= 0:
        return 0.0
    upper = float(variances.max() + np.ptp(means) ** 2)
    while excess(upper) > 0:
        upper *= 2
    return float(optimize.brentq(excess, 0.0, upper, xtol=1e-14, rtol=1e-13))


def random_effects(
    means: NDArray[np.float64], variances: NDArray[np.float64], *, tau2: float | None = None
) -> Pooled:
    """Paule-Mandel summary with a Q-profile interval; ``tau2`` fixes the variance instead."""
    count = len(means)
    if count < 3 or len(variances) != count:
        raise ValueError("A prediction interval needs at least three conditions")
    if not (np.isfinite(means).all() and np.isfinite(variances).all() and (variances > 0).all()):
        raise ValueError("Condition means need finite values and positive variances")
    degrees = count - 1
    tail = (1 - CONFIDENCE) / 2
    between = _solve_tau2(means, variances, degrees) if tau2 is None else tau2
    low = _solve_tau2(means, variances, float(stats.chi2.ppf(1 - tail, degrees)))
    high = _solve_tau2(means, variances, float(stats.chi2.ppf(tail, degrees)))
    weights, center, spread = _weighted(means, variances, between)
    # The scale of the interval is never below that of the plain model.
    error = float(np.sqrt(max(1.0, spread / degrees) / weights.sum()))
    half = float(stats.t.ppf(1 - tail, degrees)) * error
    reach = float(stats.t.ppf(1 - tail, count - 2) * np.sqrt(between + error**2))
    fixed, _, cochran = _weighted(means, variances, 0.0)
    typical = float(degrees * fixed.sum() / (fixed.sum() ** 2 - (fixed**2).sum()))

    def share(value: float) -> float:
        return value / (value + typical)

    return Pooled(
        center,
        error,
        center - half,
        center + half,
        center - reach,
        center + reach,
        between,
        low,
        high,
        share(between),
        share(low),
        share(high),
        cochran,
    )


@cache
def detectable_shift(studies: int, deviation: float, *, alpha: float, power: float) -> float:
    """The mean shift a two-sided one-sample t test finds with the stated power."""
    if studies < 2 or deviation <= 0:
        return MISSING
    degrees = studies - 1
    critical = float(stats.t.isf(alpha / 2, degrees))

    def shortfall(noncentrality: float) -> float:
        # Average the normal power over the sampling distribution of the standard deviation.
        # The noncentral t distribution of SciPy is undefined at few degrees of freedom here.
        def found(quantile: float) -> float:
            bound = critical * np.sqrt(stats.chi2.ppf(quantile, degrees) / degrees)
            return float(
                stats.norm.cdf(noncentrality - bound) + stats.norm.cdf(-noncentrality - bound)
            )

        return float(integrate.quad(found, 0.0, 1.0, epsabs=1e-9, limit=200)[0]) - power

    upper = critical + 2.0
    while shortfall(upper) < 0:
        upper *= 2
    noncentrality = float(optimize.brentq(shortfall, 0.0, upper, xtol=1e-8))
    return noncentrality * deviation / float(np.sqrt(studies))


def _overlap(strata: Mapping[str, frozenset[PairKey]]) -> dict[str, Any]:
    """Studies that give a mean to more than one condition."""
    members = {name: _studies(kept) for name, kept in strata.items()}
    shared = [
        {"conditions": [first, second], "studies": len(members[first] & members[second])}
        for first, second in combinations(sorted(members), 2)
        if members[first] & members[second]
    ]
    every = [study for studies in members.values() for study in studies]
    return {
        "studies_in_more_than_one_condition": sum(every.count(s) > 1 for s in set(every)),
        "pairs": shared,
    }


def _trait_rows(
    cells: Sequence[Mapping[str, Any]],
    groups: Mapping[str, NDArray[np.float64]],
    *,
    alpha_corrected: float,
    totals: Mapping[str, int],
) -> list[dict[str, Any]]:
    """The forest rows of one trait: conditions by size, then the two summary rows."""
    values = list(groups.values())
    sizes = np.asarray([len(group) for group in values], dtype=float)
    means = np.asarray([group.mean() for group in values])
    squares = np.asarray([float(((group - group.mean()) ** 2).sum()) for group in values])
    within = float(squares.sum() / (sizes.sum() - len(values)))
    if within <= VARIANCE_FLOOR:
        raise ValueError("Study means do not vary within conditions")
    deviation = float(np.sqrt(within))
    rows: list[dict[str, Any]] = [
        {
            "row_kind": ROW_CONDITION,
            "condition": cell["population"],
            "conditions": 1,
            "comparisons": cell["comparisons"],
            "studies": cell["studies"],
            "condition_study_means": cell["studies"],
            "mean_delta_z": cell["study_mean_delta_z"],
            "interval_low": cell["ci95_low"],
            "interval_high": cell["ci95_high"],
            "study_delta_z_sd": cell["study_delta_z_sd"],
            **{key: cell[key] for key in ("studies_up", "studies_down", "studies_tied")},
            "within_condition_sd": deviation,
            "detectable_shift": detectable_shift(
                cell["studies"], deviation, alpha=ALPHA, power=POWER
            ),
            "detectable_shift_corrected": detectable_shift(
                cell["studies"], deviation, alpha=alpha_corrected, power=POWER
            ),
        }
        for cell in cells
    ]
    rules = {POOLED_WITHIN: within / sizes, OWN: squares / (sizes - 1) / sizes}
    for rule in VARIANCE_RULES:
        pooled = random_effects(means, rules[rule])
        shared = {
            "variance_rule": rule,
            "conditions": len(values),
            **totals,
            "condition_study_means": int(sizes.sum()),
            "mean_delta_z": pooled.mean,
            "within_condition_sd": deviation,
            "standard_error": pooled.standard_error,
            "tau2": pooled.tau2,
            "tau2_low": pooled.tau2_low,
            "tau2_high": pooled.tau2_high,
            "i2": pooled.i2,
            "i2_low": pooled.i2_low,
            "i2_high": pooled.i2_high,
            "cochran_q": pooled.cochran_q,
        }
        rows.append(
            {
                **shared,
                "row_kind": ROW_POOLED,
                "interval_low": pooled.low,
                "interval_high": pooled.high,
            }
        )
        rows.append(
            {
                **shared,
                "row_kind": ROW_PREDICTION,
                "interval_low": pooled.prediction_low,
                "interval_high": pooled.prediction_high,
            }
        )
    return rows


def build_heterogeneity(baseline: Baseline, *, declared: Declaration) -> RunOutput:
    """Forest rows, random-effects summary and detectable shifts for each label grouping."""
    traits = _declared_traits(baseline, declared.traits)
    released = _released_directions(baseline, traits)
    recorded = stool_conditions(baseline).strata
    pairs = baseline.pairs[traits]
    records: list[dict[str, Any]] = []
    populations: list[dict[str, Any]] = []
    summaries: dict[str, Any] = {}
    for grouping, merged in declared.groupings.items():
        joined = merge_strata(recorded, merged)
        names = ConditionSet("min-studies", MINIMUM_STUDIES).select(joined)
        strata = {name: joined[name] for name in names}
        if grouping == SEPARATE and declared.positive_control not in strata:
            raise ValueError("The declared positive control is not a reported stool condition")
        cells = _condition_cells(baseline, strata, traits, released)
        means = {
            name: study_means(_restricted(pairs, kept), traits) for name, kept in strata.items()
        }
        every = frozenset().union(*strata.values())
        totals = {"comparisons": len(every), "studies": len(_studies(every))}
        for trait in traits:
            rows = _trait_rows(
                [cell for cell in cells if cell["trait"] == trait],
                {name: frame[trait].to_numpy(dtype=float) for name, frame in means.items()},
                alpha_corrected=ALPHA / len(cells),
                totals=totals,
            )
            records.extend(
                {
                    "run": NAME,
                    "grouping": grouping,
                    "trait": trait,
                    "trait_label": baseline.inputs.labels[trait],
                    "row_order": order,
                    "positive_control": row.get("condition") == declared.positive_control,
                    "released_direction": released[trait],
                    "z_basis": Z_ALL_LISTS,
                    **row,
                }
                for order, row in enumerate(rows, start=1)
            )
        populations.extend(
            {**_stratum(name, kept), "grouping": grouping} for name, kept in strata.items()
        )
        summaries[grouping] = {
            "conditions": len(strata),
            **totals,
            "condition_by_trait_cells": len(cells),
            **_overlap(strata),
        }
    table = pd.DataFrame.from_records(records).reindex(columns=COLUMNS)
    for column in _COUNTS:
        table[column] = table[column].astype("Int64")
    return RunOutput(table, populations, {"traits": len(traits), "groupings": summaries})
