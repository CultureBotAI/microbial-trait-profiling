"""The paired contrast by sequencing type, without short lists and as log ratios (#3018).

Every variant is tested over the whole trait family with the study t test and with
study-level sign flips. The run also names the traits whose matrix columns are
identical and repeats the correction with one trait of each such group.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from mtp.delta_z_derived.tables import STOOL_BODY_SITE
from mtp.multiplicity.families import rows as product_rows
from mtp.sensitivity_runs.contrasts import (
    MISSING,
    TEST_STUDY_T,
    TEST_WELCH,
    family_q_values,
    study_means,
    study_t_rows,
    welch_rows,
)
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import ListKey, PairKey, list_counts
from mtp.sensitivity_runs.ledger import ALL_SITES, FECES
from mtp.sensitivity_runs.runs import FAMILY_IDS, RunOutput, _population, _restricted, _studies
from mtp.sensitivity_runs.runs import site_partition as partition_sites
from mtp.trait_screen import TESTED

NAME = "contrast_variants"
RELEASED = "released"
SIXTEEN_S = "sixteen_s_only"
SHOTGUN = "shotgun_only"
LONGER = "three_or_more_taxa"
LOG_RATIO = "centred_log_ratio"
EQUAL_TOTAL = "centred_log_ratio_equal_total"
TOTAL_ONLY = "centred_log_ratio_total_only"
LOG_RATIOS = (LOG_RATIO, EQUAL_TOTAL, TOTAL_ONLY)
SEQUENCING = {SIXTEEN_S: "16S", SHOTGUN: "WMS"}
MINIMUM_TAXA = 3
PSEUDOCOUNT = 0.5
# The scale of the released transform, log1p of 1000 times the share.
COMMON_TOTAL = 1_000
FLIPS = 10_000
SEED = 3018
WELCH_POPULATION = "sixteen_s_only_studies_against_shotgun_only_studies"
FLIP_FAMILY = "mt-sensitivity-runs-sign-flip"

ROW_TEST = "test"
ROW_CONTRAST = "sequencing_difference"
ROW_DUPLICATE = "identical_traits"

COLUMNS = [
    "run",
    "row_kind",
    "variant",
    "population",
    "test",
    "trait",
    "trait_label",
    "identical_to",
    "comparisons",
    "studies",
    "reference_comparisons",
    "reference_studies",
    "status",
    "reason",
    "study_mean_delta_z",
    "study_delta_z_sd",
    "reference_mean_delta_z",
    "mean_difference",
    "t_statistic",
    "p_value",
    "q_by",
    "q_bh",
    "correction_family",
    "family_size",
    "q_by_one_per_group",
    "q_bh_one_per_group",
    "family_size_one_per_group",
    "flip_p_value",
    "flip_family_p_value",
    "flip_correction_family",
]
_COUNTS = (
    "comparisons",
    "studies",
    "reference_comparisons",
    "reference_studies",
    "family_size",
    "family_size_one_per_group",
)
Values = NDArray[np.float64]


def read_sequencing(path: Path, digest: str | None) -> dict[PairKey, str]:
    """The recorded sequencing type of every experiment."""
    return {
        (row["study_id"], row["experiment_id"]): row["sequencing_type"]
        for row in product_rows(path, digest)
    }


def identical_traits(
    matrix: Mapping[str, NDArray[np.int64]], traits: Sequence[str]
) -> dict[str, str]:
    """Each trait whose matrix column repeats an earlier one, with the first of its group."""
    table = np.vstack([matrix[taxon] for taxon in sorted(matrix)])
    first: dict[bytes, str] = {}
    repeated: dict[str, str] = {}
    for place, trait in enumerate(traits):
        leader = first.setdefault(table[:, place].tobytes(), trait)
        if leader != trait:
            repeated[trait] = leader
    return repeated


def log_ratio_contrasts(baseline: Baseline, variant: str = LOG_RATIO) -> pd.DataFrame:
    """Per-comparison differences of standardized centred log-ratio values.

    With a constant added to every count, the value of a trait depends on the number of
    annotations of its list as well as on its share. ``EQUAL_TOTAL`` removes that by
    scaling every list to one total. ``TOTAL_ONLY`` keeps nothing else: both lists of a
    comparison get their pooled shares, each with its own total.
    """
    inputs = baseline.inputs
    keys = inputs.list_keys
    place: dict[ListKey, int] = {key: number for number, key in enumerate(keys)}
    pairs = list(baseline.pairs.index)
    up = [place[study, experiment, "inc"] for study, experiment in pairs]
    down = [place[study, experiment, "dec"] for study, experiment in pairs]
    built = list_counts(inputs.reported, inputs.matrix, inputs.traits)
    counts = np.vstack([built[key] for key in keys]).astype(float)
    totals = counts.sum(axis=1, keepdims=True)
    if variant == EQUAL_TOTAL:
        counts = counts / totals.clip(min=1) * COMMON_TOTAL
    elif variant == TOTAL_ONLY:
        pooled = (counts[up] + counts[down]) / (totals[up] + totals[down]).clip(min=1)
        counts[up], counts[down] = pooled * totals[up], pooled * totals[down]
    elif variant != LOG_RATIO:
        raise ValueError(f"Unknown log-ratio variant: {variant}")
    logs = np.log(counts + PSEUDOCOUNT)
    ratios = logs - logs.mean(axis=1, keepdims=True)
    spread = ratios.std(axis=0)
    scores = np.divide(
        ratios - ratios.mean(axis=0), spread, out=np.zeros_like(ratios), where=spread > 0
    )
    return pd.DataFrame(
        scores[up] - scores[down], index=baseline.pairs.index, columns=list(inputs.traits)
    )


def longer_pairs(baseline: Baseline) -> frozenset[PairKey]:
    """Comparisons in which both lists name at least the declared number of taxa."""
    reported = baseline.inputs.reported
    return frozenset(
        (study, experiment)
        for study, experiment in baseline.pairs.index
        if all(len(reported[study, experiment, side]) >= MINIMUM_TAXA for side in ("inc", "dec"))
    )


def _absolute_t(means: Values, squares: Values, studies: int) -> Values:
    """|t| of a mean, given the mean of squares, which a sign flip does not change."""
    variance = np.maximum(squares - means**2, 0.0) * studies / (studies - 1)
    error = np.sqrt(variance / studies)
    result: Values = np.divide(np.abs(means), error, out=np.zeros_like(means), where=error > 0)
    return result


def sign_flips(values: Values, *, flips: int = FLIPS, seed: int = SEED) -> tuple[Values, Values]:
    """Two-sided p-values per trait, and family-wise p-values from the largest |t|."""
    studies = len(values)
    squares = (values**2).mean(axis=0)
    observed = _absolute_t(values.mean(axis=0), squares, studies)
    rng = np.random.default_rng(seed)
    signs = rng.integers(0, 2, size=(flips, studies)).astype(float) * 2 - 1
    drawn = _absolute_t(signs @ values / studies, squares, studies)
    # A flip that returns the observed signs must count as reaching the observed value.
    reached = drawn >= observed * (1 - 1e-9)
    largest = drawn.max(axis=1)[:, None] >= observed * (1 - 1e-9)
    return (reached.sum(axis=0) + 1) / (flips + 1), (largest.sum(axis=0) + 1) / (flips + 1)


def _reduced(table: pd.DataFrame, repeated: Mapping[str, str]) -> pd.DataFrame:
    """Corrected values with one trait per group of identical traits; others stay blank."""
    kept = ~table["trait"].isin(list(repeated))
    held = [None if pd.isna(value) else float(value) for value in table.loc[kept, "p_value"]]
    q_by, q_bh = family_q_values(held)
    table.loc[kept, "q_by_one_per_group"] = q_by
    table.loc[kept, "q_bh_one_per_group"] = q_bh
    table["family_size_one_per_group"] = int(kept.sum())
    return table


def _tested(
    variant: str,
    population: str,
    pairs: pd.DataFrame,
    traits: Sequence[str],
    repeated: Mapping[str, str],
    flips: int,
) -> pd.DataFrame:
    table = study_t_rows(pairs, traits)
    values = study_means(pairs, traits).to_numpy(dtype=float)
    single, family = sign_flips(values, flips=flips)
    tested = table["status"].eq(TESTED).to_numpy()
    table["flip_p_value"] = np.where(tested, single, MISSING)
    table["flip_family_p_value"] = np.where(tested, family, MISSING)
    table["flip_correction_family"] = FLIP_FAMILY
    table["correction_family"] = FAMILY_IDS[TEST_STUDY_T]
    table["row_kind"], table["variant"], table["population"] = ROW_TEST, variant, population
    return _reduced(table, repeated)


def _difference(
    population: str,
    pairs: pd.DataFrame,
    groups: Mapping[str, frozenset[PairKey]],
    traits: Sequence[str],
    repeated: Mapping[str, str],
) -> pd.DataFrame:
    """Welch contrast of studies with one sequencing type only."""
    both = _studies(groups[SIXTEEN_S]) & _studies(groups[SHOTGUN])
    single = {
        name: frozenset(pair for pair in kept if pair[0] not in both)
        for name, kept in groups.items()
    }
    means = {name: study_means(_restricted(pairs, kept), traits) for name, kept in single.items()}
    table = welch_rows(
        means[SIXTEEN_S],
        means[SHOTGUN],
        traits,
        comparisons=len(single[SIXTEEN_S]),
        reference_comparisons=len(single[SHOTGUN]),
    )
    table["row_kind"], table["variant"] = ROW_CONTRAST, WELCH_POPULATION
    table["population"], table["correction_family"] = population, FAMILY_IDS[TEST_WELCH]
    return _reduced(table, repeated)


def build_variants(
    baseline: Baseline, *, sequencing: Mapping[PairKey, str], flips: int = FLIPS
) -> RunOutput:
    """Every variant for all sites and for stool, then the groups of identical traits."""
    traits = baseline.inputs.traits
    whole = frozenset(baseline.pairs.index)
    recorded = {pair: sequencing[pair] for pair in whole}
    groups = {
        name: frozenset(pair for pair in whole if recorded[pair] == value)
        for name, value in SEQUENCING.items()
    }
    if frozenset().union(*groups.values()) != whole:
        raise GateMismatch("A comparison is neither 16S nor shotgun")
    feces = partition_sites(baseline.pairs.index, baseline.inputs.body_sites)["feces"]
    repeated = identical_traits(baseline.inputs.matrix, traits)
    variants: dict[str, tuple[pd.DataFrame, frozenset[PairKey]]] = {
        RELEASED: (baseline.pairs, whole),
        **{name: (baseline.pairs, kept) for name, kept in groups.items()},
        LONGER: (baseline.pairs, longer_pairs(baseline)),
        **{name: (log_ratio_contrasts(baseline, name), whole) for name in LOG_RATIOS},
    }
    tables: list[pd.DataFrame] = []
    populations: list[dict[str, Any]] = []
    for population, scope in ((ALL_SITES, whole), (FECES, feces)):
        for name, (pairs, members) in variants.items():
            kept = members & scope
            tables.append(
                _tested(name, population, _restricted(pairs, kept), traits, repeated, flips)
            )
            rule = f"{name} within {population}"
            populations.append(_population(population, rule, kept, len(scope)) | {"variant": name})
        within = {name: kept & scope for name, kept in groups.items()}
        tables.append(_difference(population, baseline.pairs, within, traits, repeated))
    tables.append(
        pd.DataFrame(
            [
                {"row_kind": ROW_DUPLICATE, "trait": trait, "identical_to": leader}
                for trait, leader in repeated.items()
            ],
            columns=["row_kind", "trait", "identical_to"],
        )
    )
    table = pd.concat(tables, ignore_index=True)
    table["run"] = NAME
    table["trait_label"] = table["trait"].map(baseline.inputs.labels)
    table.loc[table["row_kind"] != ROW_DUPLICATE, "family_size"] = len(traits)
    table = table.reindex(columns=COLUMNS)
    for column in _COUNTS:
        table[column] = table[column].astype("Int64")
    return RunOutput(
        table,
        populations,
        {
            "traits": len(traits),
            "traits_repeating_another": len(repeated),
            "stool_site": STOOL_BODY_SITE,
            "flips": flips,
            "seed": SEED,
        },
    )
