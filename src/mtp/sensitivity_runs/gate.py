"""Refuse a sensitivity run unless the rebuild equals the released tables (#2952).

Four quantities are rebuilt from the bound sources with the functions every
sensitivity population uses, then compared with the pinned parent bundle: the
list counts, the per-comparison and per-study paired shifts with their study
means, the study t test probabilities with BY and BH values, and the study
sign-test votes with their probabilities. Counts, votes and statuses must be
identical. Floating-point values must agree within the declared tolerance,
which absorbs only arithmetic differences between library builds.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from mtp.sensitivity_runs.contrasts import (
    MISSING,
    population_contrasts,
    study_means,
    study_sign_rows,
    study_t_rows,
)
from mtp.sensitivity_runs.inputs import BoundInputs, list_counts
from mtp.three_test_table.reader import CompletedTable
from mtp.trait_screen import _cell as _screen_cell

GATE_PASSED = "rebuild_equals_release"
# Shifts and their means are differences of standardized values, so agreement near
# zero is absolute. Probabilities span many orders of magnitude, so theirs is relative.
SHIFT_TOLERANCE = {"relative": 1e-10, "absolute": 1e-12}
PROBABILITY_TOLERANCE = {"relative": 1e-10, "absolute": 0.0}


class GateMismatch(ValueError):
    """The rebuild from the bound sources differs from the released tables."""


@dataclass(frozen=True)
class Baseline:
    """The gate-checked whole population every sensitivity run starts from."""

    inputs: BoundInputs
    pairs: pd.DataFrame
    record: dict[str, Any] = field(default_factory=dict)


def _number(value: object) -> float:
    """Read one released cell; a blank inferential cell is missing."""
    if isinstance(value, str):
        if not value:
            return MISSING
        return float(value)
    if isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool):
        return float(value)
    raise GateMismatch(f"Released cell is not numerical: {value!r}")


def _released(evidence: pd.DataFrame, column: str) -> NDArray[np.float64]:
    if column not in evidence:
        raise GateMismatch(f"Released evidence lacks the column {column}")
    return np.asarray([_number(value) for value in evidence[column]], dtype=float)


def _as_exported(values: NDArray[np.float64]) -> NDArray[np.float64]:
    """Round rebuilt sign-test probabilities as the native screen writes them.

    The parent takes these columns from the native screen's table, which stores
    a limited number of significant digits. The comparison is made at that
    precision, with the screen's own cell formatter.
    """
    return np.asarray(
        [MISSING if math.isnan(value) else float(_screen_cell(float(value))) for value in values],
        dtype=float,
    )


def _same_floats(
    check: str,
    rebuilt: NDArray[np.float64],
    released: NDArray[np.float64],
    tolerance: dict[str, float],
) -> dict[str, Any]:
    """Compare two aligned arrays; a value missing on one side only is a difference."""
    if rebuilt.shape != released.shape:
        raise GateMismatch(f"{check}: rebuilt and released shapes differ")
    missing = np.isnan(rebuilt) & np.isnan(released)
    with np.errstate(invalid="ignore"):
        gap = np.abs(rebuilt - released)
        bound = np.maximum(
            tolerance["relative"] * np.maximum(np.abs(rebuilt), np.abs(released)),
            tolerance["absolute"],
        )
        same = missing | (gap <= bound)
    if not bool(same.all()):
        position = tuple(int(index) for index in np.argwhere(~same)[0])
        raise GateMismatch(
            f"{check}: rebuilt value differs from the released table at position {position} "
            f"(rebuilt {rebuilt[position]!r}, released {released[position]!r}); "
            f"{int((~same).sum())} of {same.size} values differ"
        )
    defined = gap[~missing]
    return {
        "rule": "within_tolerance",
        "tolerance": tolerance,
        "values_compared": int(same.size),
        "values_missing_on_both_sides": int(missing.sum()),
        "largest_absolute_difference": float(defined.max()) if defined.size else 0.0,
    }


def _same_exact(check: str, rebuilt: list[Any], released: list[Any]) -> dict[str, Any]:
    if len(rebuilt) != len(released):
        raise GateMismatch(f"{check}: rebuilt and released lengths differ")
    for position, (first, second) in enumerate(zip(rebuilt, released, strict=True)):
        if first != second:
            raise GateMismatch(
                f"{check}: rebuilt value differs from the released table at row {position} "
                f"(rebuilt {first!r}, released {second!r})"
            )
    return {"rule": "identical", "values_compared": len(rebuilt)}


def _whole_number(value: object) -> int:
    number = _number(value)
    if not math.isfinite(number) or not number.is_integer():
        raise GateMismatch(f"Released count is not an integer: {value!r}")
    return int(number)


def _counts(evidence: pd.DataFrame, column: str) -> list[int]:
    if column not in evidence:
        raise GateMismatch(f"Released evidence lacks the column {column}")
    return [_whole_number(value) for value in evidence[column]]


def _check_list_counts(inputs: BoundInputs) -> dict[str, Any]:
    """Reported taxa and the taxon trait matrix must give back every bound list count."""
    keys = inputs.list_keys
    rebuilt = list_counts(inputs.reported, inputs.matrix, inputs.traits)
    bound = inputs.profiles[list(inputs.traits)].to_numpy(dtype=np.int64)
    for position, key in enumerate(keys):
        if not np.array_equal(rebuilt[key], bound[position]):
            raise GateMismatch(
                "list_counts: reported taxa do not rebuild the released counts of list "
                f"{'/'.join(key)}"
            )
    return {"rule": "identical", "lists_compared": len(keys), "traits": len(inputs.traits)}


def _aligned(check: str, rebuilt: pd.DataFrame, released: pd.DataFrame) -> NDArray[np.float64]:
    """Order the released ledger as the rebuild; the two must name the same rows."""
    if set(rebuilt.index) != set(released.index) or len(rebuilt) != len(released):
        raise GateMismatch(f"{check}: rebuilt and released rows name different units")
    if list(released.columns) != list(rebuilt.columns):
        raise GateMismatch(f"{check}: rebuilt and released trait columns differ")
    return released.loc[rebuilt.index].to_numpy(dtype=float)


def check_release(bundle: CompletedTable, inputs: BoundInputs) -> Baseline:
    """Rebuild the released tables from the bound sources, or refuse."""
    traits = list(inputs.traits)
    evidence = bundle.evidence
    if evidence.trait.tolist() != traits:
        raise GateMismatch("trait_family: released evidence rows differ from the bound family")
    checks: dict[str, Any] = {"list_counts": _check_list_counts(inputs)}

    pairs = population_contrasts(inputs.profiles, traits)
    studies = study_means(pairs, traits)
    checks["comparison_delta_z"] = _same_floats(
        "comparison_delta_z",
        pairs.to_numpy(dtype=float),
        _aligned("comparison_delta_z", pairs, bundle.pair_delta_z),
        SHIFT_TOLERANCE,
    )
    checks["study_delta_z"] = _same_floats(
        "study_delta_z",
        studies.to_numpy(dtype=float),
        _aligned("study_delta_z", studies, bundle.study_delta_z),
        SHIFT_TOLERANCE,
    )

    contrast = study_t_rows(pairs, traits)
    paired = set(pairs.index)
    in_pair = [(study, experiment) in paired for study, experiment, _ in inputs.list_keys]
    paired_profiles = inputs.profiles.loc[in_pair]
    zero_total = int(paired_profiles[traits].sum(axis=1).eq(0).sum())
    for column, count in (
        ("composition_family_size", len(traits)),
        ("composition_input_profiles", len(inputs.profiles)),
        ("composition_profiles", len(paired_profiles)),
        ("composition_pairs", len(pairs)),
        ("composition_studies", len(studies)),
        ("composition_zero_total_profiles", zero_total),
    ):
        checks[column] = _same_exact(column, [count] * len(traits), _counts(evidence, column))
    checks["study_t_status"] = _same_exact(
        "study_t_status", contrast.status.tolist(), evidence["study_t_status"].tolist()
    )
    for released, rebuilt, tolerance in (
        ("study_mean_delta_z", "study_mean_delta_z", SHIFT_TOLERANCE),
        ("study_t_p", "p_value", PROBABILITY_TOLERANCE),
        ("study_t_q_by", "q_by", PROBABILITY_TOLERANCE),
        ("study_t_q_bh", "q_bh", PROBABILITY_TOLERANCE),
    ):
        checks[released] = _same_floats(
            released,
            contrast[rebuilt].to_numpy(dtype=float),
            _released(evidence, released),
            tolerance,
        )

    comparisons = {(profile.study_id, profile.experiment_id) for profile in inputs.screen_profiles}
    if comparisons != paired:
        raise GateMismatch("sign_population: sign-test and paired-contrast comparisons differ")
    votes = study_sign_rows(inputs.screen_profiles, traits)
    for released, rebuilt in (
        ("noel_studies_up", "studies_up"),
        ("noel_studies_down", "studies_down"),
        ("noel_studies_tied", "studies_tied"),
    ):
        checks[released] = _same_exact(
            released, [int(value) for value in votes[rebuilt]], _counts(evidence, released)
        )
    checks["noel_status"] = _same_exact(
        "noel_status",
        [reason or status for status, reason in zip(votes.status, votes.reason, strict=True)],
        evidence["noel_status"].tolist(),
    )
    for released, rebuilt in (
        ("noel_p_value", "p_value"),
        ("noel_q_by_nominal", "q_by"),
        ("noel_q_bh_nominal", "q_bh"),
    ):
        checks[released] = {
            **_same_floats(
                released,
                _as_exported(votes[rebuilt].to_numpy(dtype=float)),
                _released(evidence, released),
                PROBABILITY_TOLERANCE,
            ),
            "rebuilt_value": "rounded as the native screen exports it before comparison",
        }

    record = {
        "status": GATE_PASSED,
        "rebuilt_from": ["count_profiles", "experiments", "reported_taxa", "taxa_matrix"],
        "compared_with": [
            "per_trait_evidence.tsv",
            "composition_pair_delta_z.tsv",
            "composition_study_delta_z.tsv",
        ],
        "lists": len(inputs.profiles),
        "comparisons": len(pairs),
        "studies": len(studies),
        "checks": checks,
    }
    return Baseline(inputs=inputs, pairs=pairs, record=record)
