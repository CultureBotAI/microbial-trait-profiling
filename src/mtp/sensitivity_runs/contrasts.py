"""Per-population tests of the sensitivity runs, each over the whole trait family (#2952).

Three tests share one correction rule. The paired composition contrast is a
one-sample t test of equal-weight study means of per-comparison Delta-z. The
study sign test is the native directional screen. The Welch test compares the
study means of two disjoint sets of studies. Every test is corrected over all
retained traits: an untestable trait keeps its slot at p = 1 and is reported
missing. Transforms, pairing and votes come from the modules that produced the
released tables; nothing here refits or rescales a statistic of its own.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from mtp.composition_calibration.adapters.jed_composition import compute_composition_contrasts
from mtp.multiple_testing import adjusted_probabilities, load_policy
from mtp.three_test_table.composition import _t_reason
from mtp.trait_guilds import Profile, drop_zero_total_pairs
from mtp.trait_screen import TESTED, run_screen

TEST_STUDY_T = "study_t"
TEST_STUDY_SIGN = "study_sign"
TEST_WELCH = "welch_t"
VARIANCE_FLOOR = 1e-12
MISSING = float("nan")


def require_family(columns: Iterable[object], traits: Sequence[str]) -> None:
    """Refuse a table whose trait columns are not exactly the declared family, in order."""
    if [str(column) for column in columns] != list(traits):
        raise ValueError("Trait columns differ from the declared trait family")


def family_q_values(probabilities: Sequence[float | None]) -> tuple[list[float], list[float]]:
    """BY (primary) and BH adjusted values over every member of the family."""
    held = [1.0 if value is None else value for value in probabilities]
    by, bh = adjusted_probabilities(held, policy=load_policy())
    q_by = [
        MISSING if value is None else float(q) for value, q in zip(probabilities, by, strict=True)
    ]
    q_bh = [
        MISSING if value is None else float(q) for value, q in zip(probabilities, bh, strict=True)
    ]
    return q_by, q_bh


def population_contrasts(profiles: pd.DataFrame, traits: Sequence[str]) -> pd.DataFrame:
    """Per-comparison Delta-z with z scores fitted on exactly the lists supplied."""
    contrasts = compute_composition_contrasts(profiles, list(traits)).pair_contrasts
    require_family(contrasts.columns, traits)
    if not np.isfinite(contrasts.to_numpy(dtype=float)).all():
        raise ValueError("Nonfinite transformed composition contrast")
    return contrasts


def study_means(pairs: pd.DataFrame, traits: Sequence[str]) -> pd.DataFrame:
    """Equal-weight means of the comparisons of each study."""
    require_family(pairs.columns, traits)
    if pairs.empty:
        return pd.DataFrame(columns=list(traits), dtype=float)
    return pairs.groupby(level="study_id").mean()


def study_t_rows(pairs: pd.DataFrame, traits: Sequence[str]) -> pd.DataFrame:
    """One-sample t test of study-mean Delta-z against zero for every trait."""
    studies = study_means(pairs, traits)
    records: list[dict[str, object]] = []
    probabilities: list[float | None] = []
    for trait in traits:
        values = studies[trait].to_numpy(dtype=float)
        reason = _t_reason(values)
        statistic = probability = MISSING
        if not reason:
            result = stats.ttest_1samp(values, 0.0)
            statistic, probability = float(result.statistic), float(result.pvalue)
        probabilities.append(None if reason else probability)
        records.append(
            {
                "trait": trait,
                "comparisons": len(pairs),
                "studies": len(studies),
                "status": "untestable" if reason else TESTED,
                "reason": reason,
                "study_mean_delta_z": float(values.mean()) if len(values) else MISSING,
                "study_delta_z_sd": float(np.std(values, ddof=1)) if len(values) >= 2 else MISSING,
                "t_statistic": statistic,
                "p_value": probability,
            }
        )
    table = pd.DataFrame.from_records(records)
    table["q_by"], table["q_bh"] = family_q_values(probabilities)
    table.insert(1, "test", TEST_STUDY_T)
    return table


def study_sign_rows(profiles: Sequence[Profile], traits: Sequence[str]) -> pd.DataFrame:
    """The native study sign test on the supplied lists; zero-total comparisons drop out."""
    kept = drop_zero_total_pairs(profiles)
    screen = run_screen(list(profiles), list(traits))
    if [row.trait for row in screen.rows] != list(traits) or screen.family_size != len(traits):
        raise ValueError("Sign-test rows differ from the declared trait family")
    comparisons = len({(profile.study_id, profile.experiment_id) for profile in kept.profiles})
    records = [
        {
            "trait": row.trait,
            "test": TEST_STUDY_SIGN,
            "comparisons": comparisons,
            "studies": kept.studies_after,
            "status": TESTED if row.test_status == TESTED else "untestable",
            "reason": "" if row.test_status == TESTED else row.test_status,
            "studies_up": row.studies_up,
            "studies_down": row.studies_down,
            "studies_tied": row.studies_tied,
            "share_up": MISSING if row.share_up is None else row.share_up,
            "p_value": MISSING if row.p_value is None else row.p_value,
            "q_by": MISSING if row.by_q_nominal is None else row.by_q_nominal,
            "q_bh": MISSING if row.bh_q_nominal is None else row.bh_q_nominal,
        }
        for row in screen.rows
    ]
    return pd.DataFrame.from_records(records)


def welch_rows(
    group: pd.DataFrame,
    reference: pd.DataFrame,
    traits: Sequence[str],
    *,
    comparisons: int,
    reference_comparisons: int,
) -> pd.DataFrame:
    """Welch t test of two disjoint sets of study means for every trait."""
    require_family(group.columns, traits)
    require_family(reference.columns, traits)
    if set(group.index) & set(reference.index):
        raise ValueError("Welch groups share a study")
    records: list[dict[str, object]] = []
    probabilities: list[float | None] = []
    for trait in traits:
        first = group[trait].to_numpy(dtype=float)
        second = reference[trait].to_numpy(dtype=float)
        reason = ""
        if len(first) < 2 or len(second) < 2:
            reason = "insufficient_support"
        elif max(float(np.std(first, ddof=1)), float(np.std(second, ddof=1))) <= VARIANCE_FLOOR:
            reason = "insufficient_variance"
        statistic = probability = MISSING
        if not reason:
            result = stats.ttest_ind(first, second, equal_var=False)
            statistic, probability = float(result.statistic), float(result.pvalue)
        probabilities.append(None if reason else probability)
        mean = float(first.mean()) if len(first) else MISSING
        reference_mean = float(second.mean()) if len(second) else MISSING
        records.append(
            {
                "trait": trait,
                "test": TEST_WELCH,
                "comparisons": comparisons,
                "studies": len(first),
                "reference_comparisons": reference_comparisons,
                "reference_studies": len(second),
                "status": "untestable" if reason else TESTED,
                "reason": reason,
                "study_mean_delta_z": mean,
                "reference_mean_delta_z": reference_mean,
                "mean_difference": mean - reference_mean,
                "t_statistic": statistic,
                "p_value": probability,
            }
        )
    table = pd.DataFrame.from_records(records)
    table["q_by"], table["q_bh"] = family_q_values(probabilities)
    return table
