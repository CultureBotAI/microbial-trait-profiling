"""The joint stool pattern of three declared directions against two nulls (#3017).

``joint_directions`` counts the studies that show the three declared directions
together. This run writes every pattern of the three study signs and compares it
with an independence null, which permutes each trait's signs over the studies, and
with a direction null, which exchanges the increased and decreased lists of whole
studies and so keeps the link between the traits.
"""

from __future__ import annotations

from itertools import product
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import stats

from mtp.guild_maps import SIGN_TOLERANCE
from mtp.sensitivity_runs import joint
from mtp.sensitivity_runs.conditions import CONFIDENCE, DIRECTION_FLOOR, stool_conditions
from mtp.sensitivity_runs.contrasts import family_q_values, study_means
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.runs import RunOutput, _population, _restricted
from mtp.table1_trait_maps import study_trait_contrasts
from mtp.trait_guilds import drop_zero_total_pairs

NAME = "joint_null"
FAMILY = "mt-sensitivity-runs-joint-null"
DRAWS = 100_000
SEED = 3017
BATCH = 5_000
INDEPENDENCE = "independence"
DIRECTION = "direction"
NULLS = (INDEPENDENCE, DIRECTION)
MEAN_BASIS = "study_mean_delta_z"
VOTE_BASIS = "study_vote"

SIGNS = (1, 0, -1)
# Every pattern of three signs, each as match (+1), tie (0) or opposite (-1) to its
# declared direction. The declared pattern is the first and its mirror image the last.
PATTERNS = tuple(product(SIGNS, repeat=len(joint.DIRECTIONS)))
DECLARED = (1,) * len(joint.DIRECTIONS)
MIRROR = (-1,) * len(joint.DIRECTIONS)
WORDS = {1: "match", 0: "tie", -1: "opposite"}

COLUMNS = [
    "run",
    "basis",
    "null",
    "sign_1",
    "sign_2",
    "sign_3",
    "pattern",
    "studies",
    "observed",
    "expected",
    "simulated_mean",
    "range_low",
    "range_high",
    "draws",
    "p_value",
    "exact_p_value",
    "q_by",
    "q_bh",
    "correction_family",
    "family_size",
]

Signs = NDArray[np.int8]


def pattern_codes(signs: Signs) -> NDArray[np.int64]:
    """The place in ``PATTERNS`` of every row of signs, over the last axis."""
    weights = 3 ** np.arange(signs.shape[-1] - 1, -1, -1)
    codes: NDArray[np.int64] = ((1 - signs.astype(np.int64)) * weights).sum(axis=-1)
    return codes


def _tally(codes: NDArray[np.int64]) -> NDArray[np.int64]:
    """Studies per pattern for each draw, with one row per draw."""
    draws = len(codes)
    offsets = np.arange(draws)[:, None] * len(PATTERNS)
    counted = np.bincount((codes + offsets).ravel(), minlength=draws * len(PATTERNS))
    return counted.reshape(draws, len(PATTERNS))


def null_counts(
    signs: Signs, null: str, *, draws: int = DRAWS, seed: int = SEED
) -> NDArray[np.int64]:
    """Studies per pattern in every random draw of one null."""
    rng = np.random.default_rng([seed, NULLS.index(null)])
    studies, traits = signs.shape
    parts = []
    for start in range(0, draws, BATCH):
        size = min(BATCH, draws - start)
        drawn = np.empty((size, studies, traits), dtype=np.int8)
        if null == INDEPENDENCE:
            for trait in range(traits):
                repeated = np.broadcast_to(signs[:, trait], (size, studies))
                drawn[:, :, trait] = rng.permuted(repeated, axis=1)
        else:
            flips = rng.integers(0, 2, size=(size, studies, 1), dtype=np.int8) * 2 - 1
            drawn[:] = signs[None, :, :] * flips
        parts.append(_tally(pattern_codes(drawn)))
    return np.concatenate(parts)


def expected_counts(signs: Signs, null: str) -> NDArray[np.float64]:
    """The exact expected number of studies per pattern."""
    studies = len(signs)
    if null == DIRECTION:
        observed = np.bincount(pattern_codes(signs), minlength=len(PATTERNS))
        # A flipped study moves to the mirror pattern, which is the same distance from the end.
        return np.asarray((observed + observed[::-1]) / 2, dtype=np.float64)
    rates = {sign: (signs == sign).mean(axis=0) for sign in SIGNS}
    return np.asarray(
        [
            studies * float(np.prod([rates[sign][place] for place, sign in enumerate(pattern)]))
            for pattern in PATTERNS
        ]
    )


def _signs(values: pd.DataFrame, floor: float) -> Signs:
    if values.empty or not np.isfinite(values.to_numpy()).all():
        raise GateMismatch("Joint directions require finite study values")
    signs = values.gt(floor).astype(int) - values.lt(-floor).astype(int)
    aligned = signs.mul(pd.Series(joint.DIRECTIONS), axis=1)[list(joint.DIRECTIONS)]
    return aligned.to_numpy(dtype=np.int8)


def null_rows(
    signs: Signs, basis: str, *, draws: int = DRAWS, seed: int = SEED
) -> list[dict[str, Any]]:
    """One row for each null and pattern. Only the declared pattern is tested."""
    observed = np.bincount(pattern_codes(signs), minlength=len(PATTERNS))
    tail = (1 - CONFIDENCE) / 2
    rows = []
    for null in NULLS:
        counts = null_counts(signs, null, draws=draws, seed=seed)
        expected = expected_counts(signs, null)
        low, high = np.quantile(counts, [tail, 1 - tail], axis=0)
        for place, pattern in enumerate(PATTERNS):
            row: dict[str, Any] = {
                "run": NAME,
                "basis": basis,
                "null": null,
                **{f"sign_{number}": WORDS[sign] for number, sign in enumerate(pattern, start=1)},
                "pattern": {DECLARED: "declared", MIRROR: "mirror"}.get(pattern, ""),
                "studies": len(signs),
                "observed": int(observed[place]),
                "expected": float(expected[place]),
                "simulated_mean": float(counts[:, place].mean()),
                "range_low": float(low[place]),
                "range_high": float(high[place]),
                "draws": draws,
            }
            if pattern == DECLARED:
                reached = int((counts[:, place] >= observed[place]).sum())
                row["p_value"] = (reached + 1) / (draws + 1)
                row["correction_family"] = FAMILY
                if null == DIRECTION:
                    pair = int(observed[place] + observed[PATTERNS.index(MIRROR)])
                    row["exact_p_value"] = (
                        float(stats.binom.sf(observed[place] - 1, pair, 0.5)) if pair else 1.0
                    )
            rows.append(row)
    return rows


def build_joint_null(base: Baseline, *, draws: int = DRAWS, seed: int = SEED) -> RunOutput:
    """All patterns in stool under both nulls, for the study means and for the votes."""
    traits = list(joint.DIRECTIONS)
    feces = stool_conditions(base).feces
    eligible = drop_zero_total_pairs(list(base.inputs.screen_profiles)).profiles
    kept = feces & {(p.study_id, p.experiment_id) for p in eligible}
    means = study_means(_restricted(base.pairs, kept)[traits], traits)
    profiles = [p for p in eligible if (p.study_id, p.experiment_id) in kept]
    votes = pd.DataFrame.from_dict(study_trait_contrasts(profiles, traits), orient="index")
    signs = {
        MEAN_BASIS: _signs(means, DIRECTION_FLOOR),
        VOTE_BASIS: _signs(votes[traits], SIGN_TOLERANCE),
    }
    rows = [
        row
        for basis, values in signs.items()
        for row in null_rows(values, basis, draws=draws, seed=seed)
    ]
    check_joint(base, rows)
    tested = [row for row in rows if row["pattern"] == "declared"]
    adjusted = family_q_values([row["p_value"] for row in tested])
    for row, q_by, q_bh in zip(tested, *adjusted, strict=True):
        row.update(q_by=q_by, q_bh=q_bh, family_size=len(tested))
    table = pd.DataFrame.from_records(rows).reindex(columns=COLUMNS)
    table["family_size"] = table["family_size"].astype("Int64")
    return RunOutput(
        table,
        [_population("feces", "stool comparisons with both lists annotated", kept, len(feces))],
        {"patterns": len(PATTERNS), "draws": draws, "seed": seed},
    )


def check_joint(base: Baseline, rows: list[dict[str, Any]]) -> None:
    """The observed counts must be those of ``joint_directions``."""
    released = joint.build_joint(base).table
    counts = released[
        (released["population"] == "all_stool")
        & (released["test"] == "counts")
        & (released["denominator"] == "eligible")
    ]
    for cell in counts.to_dict("records"):
        mine = [r for r in rows if r["basis"] == cell["basis"] and r["null"] == INDEPENDENCE]
        found = {
            "studies": sum(r["observed"] for r in mine),
            "all_three": sum(r["observed"] for r in mine if r["pattern"] == "declared"),
            "all_opposite": sum(r["observed"] for r in mine if r["pattern"] == "mirror"),
            "any_tie": sum(r["observed"] for r in mine if "tie" in r.values()),
        }
        if any(int(cell[name]) != value for name, value in found.items()):
            raise GateMismatch("The patterns differ from the joint_directions run")
