"""Stool-condition runs of the paired contrast (#2952 run 4, #2953 run 2).

``condition_left_out`` asks whether a condition shifts in the direction of the
remaining studies once that condition is taken out of the reference.
``stool_conditions`` reports the paired contrast of a declared trait list in
every harmonized stool condition with enough studies, tests each large
condition against the other stool studies, and splits the variance of the study
means between and within conditions.

Conditions are the paired strata of ``mtp.condition_harmonization``. Every value
is a mean of the gate-checked per-comparison Delta-z of the whole population, so
no z score is refitted here. A direction does not depend on that choice:
refitting divides all comparison values of a trait by one positive number.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import stats

from mtp import condition_harmonization
from mtp.condition_harmonization import (
    HARMONIZED_CONDITION,
    condition_strata,
    with_contrast_scope,
)
from mtp.delta_z_derived.tables import STOOL_BODY_SITE
from mtp.paths import REPO_ROOT
from mtp.sensitivity_runs.contrasts import (
    MISSING,
    TEST_STUDY_T,
    TEST_WELCH,
    VARIANCE_FLOOR,
    family_q_values,
    study_means,
    study_sign_rows,
    study_t_rows,
    welch_rows,
)
from mtp.sensitivity_runs.gate import Baseline
from mtp.sensitivity_runs.inputs import Identity, PairKey
from mtp.sensitivity_runs.runs import (
    Z_ALL_LISTS,
    DeclaredRun,
    RunOutput,
    _restricted,
    _studies,
    site_partition,
)
from mtp.three_test_table.stage import _inventory
from mtp.trait_lists import DeclaredTraitList, load_trait_list
from mtp.trait_screen import TESTED

LEFT_OUT = "condition_left_out"
STOOL_CONDITIONS = "stool_conditions"
CONDITION_RUN_NAMES = (LEFT_OUT, STOOL_CONDITIONS)

TRAIT_LIST = REPO_ROOT / "methods" / "trait_lists" / "headline_ten_phenotype.txt"
# Aerobic and obligately anaerobic, reported beside the declared list by #2953.
ADDITIONAL_TRAITS = ("METPO:1000602", "METPO:1000607")
CONFIDENCE = 0.95
DIRECTION_FLOOR = 1e-12
EQUAL_STUDIES = "equal_studies"
EQUAL_COMPARISONS = "equal_comparisons"
WEIGHTINGS = (EQUAL_STUDIES, EQUAL_COMPARISONS)
TEST_KRUSKAL = "kruskal_wallis"
DIRECTION_COUNT = "direction_count"

CONDITION_FAMILY_IDS = {
    TEST_STUDY_T: "mt-sensitivity-runs-condition-mean",
    TEST_WELCH: "mt-sensitivity-runs-condition-welch",
    TEST_KRUSKAL: "mt-sensitivity-runs-condition-spread",
}

LEFT_OUT_COLUMNS = [
    "run",
    "condition_set",
    "condition_rank",
    "condition",
    "weighting",
    "reference_population",
    "z_basis",
    "trait",
    "trait_label",
    "comparisons",
    "studies",
    "condition_mean_delta_z",
    "released_direction",
    "matches_released_direction",
    "comparisons_left_out",
    "reference_comparisons",
    "reference_studies",
    "reference_mean_delta_z",
    "reestimated_direction",
    "matches_reestimated_direction",
]
CONDITION_COLUMNS = [
    "run",
    "population",
    "z_basis",
    "test",
    "trait",
    "trait_label",
    "correction_family",
    "family_size",
    "minimum_studies",
    "conditions",
    "comparisons",
    "studies",
    "reference_comparisons",
    "reference_studies",
    "status",
    "reason",
    "released_direction",
    "matches_released_direction",
    "conditions_matching",
    "conditions_without_direction",
    "study_mean_delta_z",
    "ci95_low",
    "ci95_high",
    "study_delta_z_sd",
    "reference_mean_delta_z",
    "mean_difference",
    "statistic",
    "studies_up",
    "studies_down",
    "studies_tied",
    "condition_study_means",
    "variance_between",
    "variance_within",
    "share_between",
    "p_value",
    "q_bh",
    "q_by",
]
_COUNTS = (
    "condition_rank",
    "comparisons",
    "studies",
    "released_direction",
    "comparisons_left_out",
    "reference_comparisons",
    "reference_studies",
    "reestimated_direction",
    "family_size",
    "minimum_studies",
    "conditions",
    "conditions_matching",
    "conditions_without_direction",
    "studies_up",
    "studies_down",
    "studies_tied",
    "condition_study_means",
)

_SET_RULE = re.compile(r"(most-comparisons|min-studies):([1-9][0-9]*)")


@dataclass(frozen=True)
class ConditionSet:
    """A declared rule that picks stool conditions, largest first and then by name.

    ``most-comparisons:N`` takes the N conditions with the most comparisons.
    ``min-studies:N`` takes every condition with at least N unique studies.
    """

    rule: Literal["most-comparisons", "min-studies"]
    number: int

    @classmethod
    def parse(cls, text: str) -> ConditionSet:
        match = _SET_RULE.fullmatch(text)
        if match is None:
            raise ValueError(f"Condition set is not most-comparisons:N or min-studies:N: {text!r}")
        rule: Literal["most-comparisons", "min-studies"] = (
            "most-comparisons" if match[1] == "most-comparisons" else "min-studies"
        )
        return cls(rule, int(match[2]))

    @property
    def name(self) -> str:
        return f"{self.rule}:{self.number}"

    def select(self, strata: Mapping[str, frozenset[PairKey]]) -> list[str]:
        """The conditions of the set, in report order."""
        by_studies = self.rule == "min-studies"
        sizes = {
            name: len(_studies(pairs)) if by_studies else len(pairs)
            for name, pairs in strata.items()
        }
        ordered = sorted(sizes, key=lambda name: (-sizes[name], name))
        chosen = (
            [name for name in ordered if sizes[name] >= self.number]
            if by_studies
            else ordered[: self.number]
        )
        if not chosen or (not by_studies and len(chosen) < self.number):
            raise ValueError(f"The stool conditions do not fill the declared set {self.name}")
        return chosen


@dataclass(frozen=True)
class Declarations:
    """What a caller may declare for the condition runs, with the defaults of the issues."""

    trait_list: DeclaredTraitList
    additional_traits: tuple[str, ...] = ADDITIONAL_TRAITS
    condition_sets: tuple[ConditionSet, ...] = (
        ConditionSet("most-comparisons", 7),
        ConditionSet("min-studies", 10),
    )
    minimum_studies: int = 3
    count_floors: tuple[int, ...] = (3, 5, 10)
    contrast_minimum: int = 10
    trait_list_path: Path | None = None


def default_declarations(condition_sets: Sequence[ConditionSet] | None = None) -> Declarations:
    """The committed trait list with the condition sets named by the caller, if any."""
    declared = Declarations(load_trait_list(TRAIT_LIST), trait_list_path=TRAIT_LIST)
    if condition_sets is None:
        return declared
    if not condition_sets or len(set(condition_sets)) != len(condition_sets):
        raise ValueError("Name each condition set once")
    return Declarations(
        declared.trait_list,
        condition_sets=tuple(condition_sets),
        trait_list_path=TRAIT_LIST,
    )


def trait_list_inputs(trait_list: DeclaredTraitList, path: Path | None) -> dict[Path, Identity]:
    """Hash and size of a file-backed declared trait list, checked against what was parsed."""
    if path is None:
        return {}
    identity = _inventory(path)
    if identity["sha256"] != trait_list.sha256:
        raise ValueError("Declared trait list identity changed while reading")
    return {path: identity}


def harmonization_inputs() -> dict[Path, Identity]:
    """Hashes and sizes of the committed condition alias and HIV contrast audit tables."""
    return {
        condition_harmonization.ALIASES_PATH: _inventory(condition_harmonization.ALIASES_PATH),
        condition_harmonization.AUDIT_PATH: _inventory(condition_harmonization.AUDIT_PATH),
    }


@dataclass(frozen=True)
class StoolConditions:
    """The stool strata, and every comparison that names each condition."""

    feces: frozenset[PairKey]
    strata: dict[str, frozenset[PairKey]]
    named: dict[str, frozenset[PairKey]]


def _grouped(frame: pd.DataFrame, column: str) -> dict[str, frozenset[PairKey]]:
    """Comparisons by condition name; a comparison without a recorded name joins no group."""
    named = frame[frame[column].str.strip().ne("")]
    return {
        str(name): frozenset(zip(rows["study_id"], rows["experiment_id"], strict=True))
        for name, rows in named.groupby(column, sort=True)
    }


def stool_conditions(baseline: Baseline) -> StoolConditions:
    """Harmonized condition strata of the paired population.

    ``strata`` holds the exact-stool comparisons that count for each condition.
    ``named`` holds all comparisons recorded under it, at any body site and
    including the contrasts the harmonization keeps out of its stratum.
    """
    whole = list(baseline.pairs.index)
    frame = baseline.inputs.conditions.loc[whole].reset_index()
    feces = site_partition(whole, baseline.inputs.body_sites)["feces"]
    eligible = _grouped(condition_strata(frame, unit="paired"), "condition")
    stool = {name: pairs & feces for name, pairs in eligible.items()}
    return StoolConditions(
        feces=feces,
        strata={name: pairs for name, pairs in stool.items() if pairs},
        named=_grouped(with_contrast_scope(frame), HARMONIZED_CONDITION),
    )


def direction(value: float) -> int:
    """The sign of a mean shift; a mean within the floor has no direction."""
    if not np.isfinite(value):
        raise ValueError("A mean shift is not finite")
    return 0 if abs(value) <= DIRECTION_FLOOR else int(np.sign(value))


def _matches(first: int, second: int) -> bool:
    return first != 0 and first == second


def weighted_means(pairs: pd.DataFrame, weighting: str) -> pd.Series:
    """Mean Delta-z of each trait with equal study weights or equal comparison weights."""
    if pairs.empty:
        raise ValueError("A mean shift needs at least one comparison")
    if weighting == EQUAL_STUDIES:
        return study_means(pairs, list(pairs.columns)).mean()
    if weighting == EQUAL_COMPARISONS:
        return pairs.mean()
    raise ValueError(f"Unknown weighting: {weighting!r}")


def _released_directions(baseline: Baseline, traits: Sequence[str]) -> dict[str, int]:
    """The sign of each trait's equal-study mean over the whole population."""
    means = weighted_means(baseline.pairs[list(traits)], EQUAL_STUDIES)
    return {trait: direction(float(means[trait])) for trait in traits}


def _declared_traits(baseline: Baseline, traits: Sequence[str]) -> list[str]:
    missing = [trait for trait in traits if trait not in baseline.inputs.traits]
    if missing:
        raise ValueError(f"Declared traits absent from the bound trait family: {missing}")
    if len(set(traits)) != len(traits):
        raise ValueError("A declared trait is named twice")
    return list(traits)


def _frame(records: Sequence[Mapping[str, object]], columns: Sequence[str]) -> pd.DataFrame:
    table = pd.DataFrame.from_records(list(records)).reindex(columns=list(columns))
    for column in columns:
        if column in _COUNTS:
            table[column] = table[column].astype("Int64")
        elif column.startswith("matches_"):
            table[column] = table[column].astype("boolean")
    return table


def _stratum(name: str, kept: frozenset[PairKey]) -> dict[str, Any]:
    return {
        "population": name,
        "rule": f"harmonized stool stratum; body_site is exactly {STOOL_BODY_SITE!r}",
        "comparisons": len(kept),
        "studies": len(_studies(kept)),
    }


def build_condition_left_out(baseline: Baseline, declared: Declarations) -> RunOutput:
    """Direction matches with every reference direction re-estimated without the condition."""
    traits = _declared_traits(baseline, declared.trait_list.trait_ids)
    conditions = stool_conditions(baseline)
    pairs = baseline.pairs[traits]
    released = _released_directions(baseline, traits)
    whole = frozenset(pairs.index)
    records: list[dict[str, object]] = []
    summaries: dict[str, Any] = {}
    reported: dict[str, frozenset[PairKey]] = {}
    for chosen in declared.condition_sets:
        names = chosen.select(conditions.strata)
        start = len(records)
        for rank, name in enumerate(names, start=1):
            kept, left_out = conditions.strata[name], conditions.named[name]
            reported[name] = kept
            for weighting in WEIGHTINGS:
                values = weighted_means(_restricted(pairs, kept), weighting)
                for population, members in (
                    ("all_sites", whole),
                    ("feces", conditions.feces),
                ):
                    rest = members - left_out
                    references = weighted_means(_restricted(pairs, rest), weighting)
                    for trait in traits:
                        value, reference = float(values[trait]), float(references[trait])
                        records.append(
                            {
                                "run": LEFT_OUT,
                                "condition_set": chosen.name,
                                "condition_rank": rank,
                                "condition": name,
                                "weighting": weighting,
                                "reference_population": population,
                                "z_basis": Z_ALL_LISTS,
                                "trait": trait,
                                "trait_label": baseline.inputs.labels[trait],
                                "comparisons": len(kept),
                                "studies": len(_studies(kept)),
                                "condition_mean_delta_z": value,
                                "released_direction": released[trait],
                                "matches_released_direction": _matches(
                                    direction(value), released[trait]
                                ),
                                "comparisons_left_out": len(members & left_out),
                                "reference_comparisons": len(rest),
                                "reference_studies": len(_studies(rest)),
                                "reference_mean_delta_z": reference,
                                "reestimated_direction": direction(reference),
                                "matches_reestimated_direction": _matches(
                                    direction(value), direction(reference)
                                ),
                            }
                        )
        summaries[chosen.name] = {
            "conditions": names,
            "matches": _match_counts(records[start:]),
        }
    counts = {
        "comparisons": len(whole),
        "studies": len(_studies(whole)),
        "traits": len(traits),
        "condition_sets": summaries,
    }
    populations = [_stratum(name, reported[name]) for name in sorted(reported)]
    return RunOutput(_frame(records, LEFT_OUT_COLUMNS), populations, counts)


def _match_counts(records: Sequence[Mapping[str, object]]) -> list[dict[str, object]]:
    """Cells, matches and changes for each weighting and reference population."""
    table = pd.DataFrame.from_records(list(records))
    counts: list[dict[str, object]] = []
    for (weighting, population), cells in table.groupby(
        ["weighting", "reference_population"], sort=False
    ):
        fixed = cells["matches_released_direction"]
        again = cells["matches_reestimated_direction"]
        turned = cells["released_direction"] != cells["reestimated_direction"]
        counts.append(
            {
                "weighting": weighting,
                "reference_population": population,
                "cells": len(cells),
                "matches_released_direction": int(fixed.sum()),
                "matches_reestimated_direction": int(again.sum()),
                "cells_with_a_changed_match": int((fixed != again).sum()),
                "cells_with_a_changed_reference_direction": int(turned.sum()),
            }
        )
    return counts


def _condition_cells(
    baseline: Baseline,
    strata: Mapping[str, frozenset[PairKey]],
    traits: Sequence[str],
    released: Mapping[str, int],
) -> list[dict[str, Any]]:
    """Mean shift, interval, t test and study votes of each condition and trait."""
    records: list[dict[str, Any]] = []
    for name, kept in strata.items():
        # One family holds every condition-by-trait cell, so the corrections these
        # helpers make over a single population are not used.
        shifts = study_t_rows(_restricted(baseline.pairs, kept)[list(traits)], traits)
        votes = study_sign_rows(
            [
                profile
                for profile in baseline.inputs.screen_profiles
                if (profile.study_id, profile.experiment_id) in kept
            ],
            traits,
        )
        for shift, vote in zip(shifts.to_dict("records"), votes.to_dict("records"), strict=True):
            trait, mean, studies = shift["trait"], shift["study_mean_delta_z"], shift["studies"]
            half = MISSING
            if shift["status"] == TESTED:
                spread = shift["study_delta_z_sd"] / np.sqrt(studies)
                half = float(stats.t.ppf((1 + CONFIDENCE) / 2, studies - 1) * spread)
            records.append(
                {
                    "population": name,
                    "test": TEST_STUDY_T,
                    "trait": trait,
                    "conditions": 1,
                    **{
                        key: shift[key]
                        for key in (
                            "comparisons",
                            "studies",
                            "status",
                            "reason",
                            "study_mean_delta_z",
                            "study_delta_z_sd",
                            "p_value",
                        )
                    },
                    "statistic": shift["t_statistic"],
                    "ci95_low": mean - half,
                    "ci95_high": mean + half,
                    "matches_released_direction": _matches(direction(mean), released[trait]),
                    **{key: vote[key] for key in ("studies_up", "studies_down", "studies_tied")},
                }
            )
    return records


def _condition_contrasts(
    baseline: Baseline,
    conditions: StoolConditions,
    names: Sequence[str],
    traits: Sequence[str],
) -> list[dict[str, Any]]:
    """Welch test of each large condition against the stool studies that do not record it."""
    records: list[dict[str, Any]] = []
    stool = _restricted(baseline.pairs, conditions.feces)[list(traits)]
    for name in names:
        inside = conditions.strata[name]
        shared = _studies(conditions.named[name] & conditions.feces)
        outside = frozenset(pair for pair in conditions.feces if pair[0] not in shared)
        first = study_means(_restricted(stool, inside), traits)
        second = study_means(_restricted(stool, outside), traits)
        rows = welch_rows(
            first,
            second,
            traits,
            comparisons=len(inside),
            reference_comparisons=len(outside),
        )
        for row in rows.to_dict("records"):
            low = high = MISSING
            if row["status"] == TESTED:
                interval = stats.ttest_ind(
                    first[row["trait"]], second[row["trait"]], equal_var=False
                ).confidence_interval(CONFIDENCE)
                low, high = float(interval.low), float(interval.high)
            kept = {
                str(key): value
                for key, value in row.items()
                if key not in {"test", "t_statistic", "q_by", "q_bh"}
            }
            records.append(
                {
                    "population": name,
                    "test": TEST_WELCH,
                    "conditions": 1,
                    **kept,
                    "statistic": row["t_statistic"],
                    "ci95_low": low,
                    "ci95_high": high,
                }
            )
    return records


def variance_components(groups: Sequence[NDArray[np.float64]]) -> tuple[float, float]:
    """Between- and within-group variance of a one-way random-effects decomposition.

    The method-of-moments estimate for groups of unequal size. A negative
    between-group estimate is reported as zero.
    """
    values = np.concatenate(list(groups))
    sizes = np.asarray([len(group) for group in groups], dtype=float)
    total, count = float(sizes.sum()), len(groups)
    centers = np.asarray([group.mean() for group in groups])
    between = float((sizes * (centers - values.mean()) ** 2).sum()) / (count - 1)
    within = float(sum(((group - group.mean()) ** 2).sum() for group in groups) / (total - count))
    balance = (total - float((sizes**2).sum()) / total) / (count - 1)
    return max(0.0, (between - within) / balance), within


def _condition_spread(
    baseline: Baseline, strata: Mapping[str, frozenset[PairKey]], traits: Sequence[str]
) -> list[dict[str, Any]]:
    """Kruskal-Wallis test and variance decomposition of the study means across conditions."""
    pairs = baseline.pairs[list(traits)]
    means = [study_means(_restricted(pairs, kept), traits) for kept in strata.values()]
    every = frozenset().union(*strata.values()) if strata else frozenset()
    rows = sum(len(frame) for frame in means)
    records: list[dict[str, Any]] = []
    for trait in traits:
        groups = [frame[trait].to_numpy(dtype=float) for frame in means]
        reason = ""
        between = within = share = statistic = probability = MISSING
        if len(groups) < 2 or rows <= len(groups):
            reason = "insufficient_support"
        elif float(np.ptp(np.concatenate(groups))) <= VARIANCE_FLOOR:
            reason = "insufficient_variance"
        else:
            result = stats.kruskal(*groups)
            statistic, probability = float(result.statistic), float(result.pvalue)
            between, within = variance_components(groups)
            share = between / (between + within) if between + within > 0 else MISSING
        records.append(
            {
                "population": "all_reported_conditions",
                "test": TEST_KRUSKAL,
                "trait": trait,
                "conditions": len(groups),
                "comparisons": len(every),
                "studies": len(_studies(every)),
                "condition_study_means": rows,
                "status": "untestable" if reason else TESTED,
                "reason": reason,
                "statistic": statistic,
                "variance_between": between,
                "variance_within": within,
                "share_between": share,
                "p_value": probability,
            }
        )
    return records


def _corrected(records: Sequence[dict[str, Any]], test: str) -> list[dict[str, Any]]:
    """Correct every row of one test as one family, untestable rows held at p = 1."""
    probabilities = [row["p_value"] if row["status"] == TESTED else None for row in records]
    q_by, q_bh = family_q_values(probabilities) if records else ([], [])
    return [
        {
            **row,
            "correction_family": CONDITION_FAMILY_IDS[test],
            "family_size": len(records),
            "q_by": by,
            "q_bh": bh,
        }
        for row, by, bh in zip(records, q_by, q_bh, strict=True)
    ]


def _direction_counts(
    cells: Sequence[Mapping[str, Any]], traits: Sequence[str], floors: Sequence[int]
) -> list[dict[str, Any]]:
    """How many conditions shift in the released direction, by minimum study count."""
    records: list[dict[str, Any]] = []
    for floor in floors:
        for trait in traits:
            kept = [cell for cell in cells if cell["trait"] == trait and cell["studies"] >= floor]
            records.append(
                {
                    "population": f"conditions_with_at_least_{floor}_studies",
                    "test": DIRECTION_COUNT,
                    "trait": trait,
                    "minimum_studies": floor,
                    "conditions": len(kept),
                    "conditions_matching": sum(
                        bool(cell["matches_released_direction"]) for cell in kept
                    ),
                    "conditions_without_direction": sum(
                        direction(cell["study_mean_delta_z"]) == 0 for cell in kept
                    ),
                }
            )
    return records


def build_stool_conditions(baseline: Baseline, declared: Declarations) -> RunOutput:
    """The declared traits in every harmonized stool condition with enough studies."""
    traits = _declared_traits(
        baseline, [*declared.trait_list.trait_ids, *declared.additional_traits]
    )
    released = _released_directions(baseline, traits)
    conditions = stool_conditions(baseline)
    names = ConditionSet("min-studies", declared.minimum_studies).select(conditions.strata)
    strata = {name: conditions.strata[name] for name in names}
    large = [name for name in names if len(_studies(strata[name])) >= declared.contrast_minimum]
    cells = _corrected(_condition_cells(baseline, strata, traits, released), TEST_STUDY_T)
    contrasts = _corrected(_condition_contrasts(baseline, conditions, large, traits), TEST_WELCH)
    spread = _corrected(_condition_spread(baseline, strata, traits), TEST_KRUSKAL)
    counted = _direction_counts(cells, traits, declared.count_floors)
    records = [
        {
            "run": STOOL_CONDITIONS,
            "z_basis": Z_ALL_LISTS,
            "trait_label": baseline.inputs.labels[row["trait"]],
            "released_direction": released[row["trait"]],
            **row,
        }
        for row in [*cells, *counted, *contrasts, *spread]
    ]
    every = frozenset().union(*strata.values())
    memberships = [study for kept in strata.values() for study in _studies(kept)]
    counts = {
        "comparisons": len(every),
        "studies": len(_studies(every)),
        "stool_comparisons": len(conditions.feces),
        "stool_studies": len(_studies(conditions.feces)),
        "stool_conditions_before_the_study_minimum": len(conditions.strata),
        "conditions": len(names),
        "conditions_tested_against_other_stool_studies": len(large),
        "studies_in_more_than_one_condition": len(
            {study for study in memberships if memberships.count(study) > 1}
        ),
        "traits": len(traits),
    }
    return RunOutput(
        _frame(records, CONDITION_COLUMNS),
        [_stratum(name, kept) for name, kept in strata.items()],
        counts,
    )


def condition_runs(declared: Declarations) -> dict[str, DeclaredRun]:
    """The condition runs with what the caller declared."""
    inputs = {
        **harmonization_inputs(),
        **trait_list_inputs(declared.trait_list, declared.trait_list_path),
    }
    common = {
        "site_rule": f"experiments.body_site is exactly {STOOL_BODY_SITE!r}",
        "condition_rule": (
            "paired strata of mtp.condition_harmonization; a comparison without a recorded "
            "condition joins no stratum"
        ),
        "z_bases": [Z_ALL_LISTS],
        "trait_list": declared.trait_list.provenance(),
        "released_direction": (
            "sign of the equal-study mean Delta-z of the whole population in the released table"
        ),
        "direction_floor": DIRECTION_FLOOR,
    }
    return {
        LEFT_OUT: DeclaredRun(
            LEFT_OUT,
            "Direction matches of stool conditions with the condition left out of the reference",
            {
                **common,
                "condition_sets": [chosen.name for chosen in declared.condition_sets],
                "condition_order": "size named by the rule, largest first, then name",
                "weightings": list(WEIGHTINGS),
                "weighting_rule": "the condition and its reference use the same weights",
                "left_out": (
                    "every comparison whose recorded label is the condition or an alias of it, at "
                    "any body site and with any contrast scope; a label that lists several "
                    "conditions is a condition of its own and stays"
                ),
                "reference_populations": ["all_sites", "feces"],
                "correction_families": {},
            },
            partial(build_condition_left_out, declared=declared),
            inputs=inputs,
        ),
        STOOL_CONDITIONS: DeclaredRun(
            STOOL_CONDITIONS,
            "Paired contrast of a declared trait list in each harmonized stool condition",
            {
                **common,
                "additional_traits": list(declared.additional_traits),
                "minimum_studies": declared.minimum_studies,
                "direction_count_minimum_studies": list(declared.count_floors),
                "contrast_minimum_studies": declared.contrast_minimum,
                "contrast_reference": (
                    "stool studies without a stool comparison whose recorded label is the "
                    "condition or an alias of it"
                ),
                "interval": f"two-sided {CONFIDENCE:.0%} t interval of the study means",
                "votes": "study sign-test votes; comparisons with a zero-total list are left out",
                "variance_components": "one-way random effects, method of moments, floored at zero",
                "family": "every row of one test in this run; untestable rows are held at p = 1",
                "primary_correction": "BH",
                "comparison_correction": "BY",
                "threshold": "BH q <= 0.05 (inclusive); q values are written, no call column",
                "correction_families": dict(CONDITION_FAMILY_IDS),
            },
            partial(build_stool_conditions, declared=declared),
            inputs=inputs,
        ),
    }
