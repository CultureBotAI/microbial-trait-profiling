"""Joint stool directions in complete pairs, with ties displayed separately (#2953)."""

from __future__ import annotations

from itertools import combinations
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from mtp.guild_maps import SIGN_TOLERANCE
from mtp.sensitivity_runs.conditions import DIRECTION_FLOOR, ConditionSet, stool_conditions
from mtp.sensitivity_runs.contrasts import family_q_values, study_means
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.runs import RunOutput, _restricted
from mtp.table1_trait_maps import study_trait_contrasts
from mtp.trait_guilds import drop_zero_total_pairs

NAME = "joint_directions"
DIRECTIONS = {"METPO:1000608": 1, "METPO:2000103|GO:0045493": -1, "METPO:2000103|GO:0030245": -1}
JOINT_FAMILY = "mt-sensitivity-runs-joint"


def joint_counts(aligned: pd.DataFrame) -> dict[str, Any]:
    """Expectations use the three empirical match rates on exactly the stated denominator."""
    matches = (aligned > 0).sum(axis=1)
    n = len(aligned)
    a, b, c = (aligned > 0).mean().tolist()
    return {
        "studies": n,
        "all_three": int((matches == 3).sum()),
        "at_least_two": int((matches >= 2).sum()),
        "none": int((matches == 0).sum()),
        "all_opposite": int((aligned < 0).all(axis=1).sum()),
        "any_tie": int((aligned == 0).any(axis=1).sum()),
        "expected_all_three": n * a * b * c,
        "expected_at_least_two": n * (a * b + a * c + b * c - 2 * a * b * c),
        "expected_none": n * (1 - a) * (1 - b) * (1 - c),
    }


def _associations(values: pd.DataFrame, aligned: pd.DataFrame) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for x, y in combinations(DIRECTIONS, 2):
        signed = aligned.loc[(aligned[x] != 0) & (aligned[y] != 0)]
        first, second = signed[x] > 0, signed[y] > 0
        a, b = int((first & second).sum()), int((first & ~second).sum())
        c, d = int((~first & second).sum()), int((~first & ~second).sum())
        testable = first.nunique() == second.nunique() == 2
        odds, p = stats.fisher_exact([[a, b], [c, d]]) if testable else (np.nan, np.nan)
        rows.append(
            {
                "trait": x,
                "partner": y,
                "test": "fisher",
                "studies": len(signed),
                "both": a,
                "first_only": b,
                "second_only": c,
                "neither": d,
                "odds_ratio": odds,
                "p_value": p,
            }
        )
        testable = len(values) >= 3 and min(values[x].nunique(), values[y].nunique()) > 1
        rho, p = stats.spearmanr(values[x], values[y]) if testable else (np.nan, np.nan)
        rows.append(
            {
                "trait": x,
                "partner": y,
                "test": "spearman",
                "studies": len(values),
                "rho": rho,
                "p_value": p,
            }
        )
    return rows


def _summarize(values: pd.DataFrame, *, vote_basis: bool = False) -> list[dict[str, Any]]:
    if values.empty or not np.isfinite(values.to_numpy()).all():
        raise GateMismatch("Joint directions require finite study values")
    floor = SIGN_TOLERANCE if vote_basis else DIRECTION_FLOOR
    signs = values.gt(floor).astype(int) - values.lt(-floor).astype(int)
    aligned = signs.mul(pd.Series(DIRECTIONS), axis=1)
    signed = aligned.loc[(aligned != 0).all(axis=1)]
    return [
        {"test": "counts", "denominator": "eligible", **joint_counts(aligned)},
        {"test": "counts", "denominator": "all_signed", **joint_counts(signed)},
        # Correlate signed votes in the observed orientation, keeping zero as a tie.
        *_associations(signs if vote_basis else values, aligned),
    ]


def build_joint(base: Baseline) -> RunOutput:
    traits = list(DIRECTIONS)
    conditions = stool_conditions(base)
    selected = ConditionSet("min-studies", 10).select(conditions.strata)
    eligible = drop_zero_total_pairs(list(base.inputs.screen_profiles)).profiles
    complete = frozenset((p.study_id, p.experiment_id) for p in eligible)
    populations: list[dict[str, Any]] = []
    records: list[dict[str, Any]] = []
    for name, scope in [
        ("all_stool", conditions.feces),
        *((n, conditions.strata[n]) for n in selected),
    ]:
        kept = scope & complete
        shifts = study_means(_restricted(base.pairs, kept)[traits], traits)
        profiles = [p for p in eligible if (p.study_id, p.experiment_id) in kept]
        votes = pd.DataFrame.from_dict(study_trait_contrasts(profiles, traits), orient="index")
        if set(shifts.index) != set(votes.index):
            raise GateMismatch("Joint directions have different eligible studies")
        populations.append(
            {
                "population": name,
                "comparisons": len(kept),
                "studies": len(shifts),
                "comparisons_before_complete_pairs": len(scope),
                "studies_before_complete_pairs": len({pair[0] for pair in scope}),
            }
        )
        for basis, values in (("study_mean_delta_z", shifts), ("study_vote", votes[traits])):
            for row in _summarize(values, vote_basis=basis == "study_vote"):
                records.append(
                    {
                        "run": NAME,
                        "population": name,
                        "basis": basis,
                        "comparisons": len(kept),
                        "eligible_studies": len(shifts),
                        **row,
                    }
                )
    table = pd.DataFrame.from_records(records)
    tests = table.loc[table.test != "counts"]
    for (metric, test), cells in tests.groupby(["basis", "test"]):
        by, bh = family_q_values([None if pd.isna(p) else float(p) for p in cells.p_value])
        table.loc[cells.index, "q_by"] = by
        table.loc[cells.index, "q_bh"] = bh
        table.loc[cells.index, "correction_family"] = f"{JOINT_FAMILY}:{metric}:{test}"
        table.loc[cells.index, "family_size"] = len(cells)
    return RunOutput(table, populations, {"conditions": len(selected), "traits": len(traits)})
