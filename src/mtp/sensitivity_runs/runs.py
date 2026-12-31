"""The declared sensitivity runs of the whole trait family (#2952).

The two stool-condition runs of a declared trait list are in ``conditions``.
Each run names its populations of comparisons, the lists the z scores are
fitted on, and the tests applied. A further run is one more entry in ``RUNS``
whose builder returns one long table and its population ledger.

Two z bases are used. ``all_lists`` takes the per-comparison Delta-z of the
gate-checked whole population and only restricts which comparisons enter the
study means. ``population_lists`` refits the z scores on exactly the lists of
the comparisons kept, so both the scale and the restriction change.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from mtp.delta_z_derived.tables import STOOL_BODY_SITE, validate_stool_body_site
from mtp.sensitivity_runs.contrasts import (
    TEST_STUDY_SIGN,
    TEST_STUDY_T,
    TEST_WELCH,
    population_contrasts,
    study_means,
    study_sign_rows,
    study_t_rows,
    welch_rows,
)
from mtp.sensitivity_runs.gate import Baseline
from mtp.sensitivity_runs.inputs import Identity, ListKey, PairKey, list_counts, profile_frame

Z_ALL_LISTS = "all_lists"
Z_POPULATION_LISTS = "population_lists"
Z_NOT_USED = "not_used"

# Broadest to narrowest. A reported rank outside this ladder refuses the rank run.
RANK_LADDER = (
    "superkingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "subspecies",
    "strain",
    "isolate",
)
RANK_FLOORS = {"family_or_below": "family", "genus_or_below": "genus"}

COLUMNS = [
    "run",
    "population",
    "z_basis",
    "test",
    "trait",
    "trait_label",
    "family_size",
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
    "studies_up",
    "studies_down",
    "studies_tied",
    "share_up",
    "p_value",
    "q_by",
    "q_bh",
]
COUNT_COLUMNS = [
    "family_size",
    "comparisons",
    "studies",
    "reference_comparisons",
    "reference_studies",
    "studies_up",
    "studies_down",
    "studies_tied",
]


@dataclass(frozen=True)
class RunOutput:
    """One long table with the populations and cells it reports."""

    table: pd.DataFrame
    populations: list[dict[str, Any]]
    counts: dict[str, Any]


@dataclass(frozen=True)
class DeclaredRun:
    """A named run, its declared rules, and the builder that applies them."""

    name: str
    description: str
    policies: Mapping[str, Any]
    build: Callable[[Baseline], RunOutput]
    inputs: Mapping[Path, Identity] = field(default_factory=dict)


def site_partition(
    comparisons: Iterable[PairKey], body_sites: Mapping[PairKey, str]
) -> dict[str, frozenset[PairKey]]:
    """Split comparisons into the exact stool site and every other site."""
    whole = list(comparisons)
    if any(pair not in body_sites for pair in whole):
        raise ValueError("A comparison has no experiment metadata")
    feces = frozenset(pair for pair in whole if validate_stool_body_site(body_sites[pair]))
    strata = {"feces": feces, "other": frozenset(whole) - feces}
    check_partition(strata, whole)
    return strata


def check_partition(strata: Mapping[str, frozenset[PairKey]], whole: Sequence[PairKey]) -> None:
    """Strata must be disjoint by comparison and together cover the whole population."""
    members = [pair for stratum in strata.values() for pair in stratum]
    if len(members) != len(set(members)):
        raise ValueError("Strata share a comparison")
    if set(members) != set(whole) or len(whole) != len(set(whole)):
        raise ValueError("Strata do not cover the whole population exactly once")


def keeps_rank(floor: str) -> Callable[[str], bool]:
    """Keep taxa reported at the floor rank or at any narrower rank."""
    position = RANK_LADDER.index(floor)

    def keep(rank: str) -> bool:
        if rank not in RANK_LADDER:
            raise ValueError(f"Reported rank is outside the declared ladder: {rank!r}")
        return RANK_LADDER.index(rank) >= position

    return keep


def annotated_pairs(
    counts: Mapping[ListKey, NDArray[np.int64]], comparisons: Iterable[PairKey]
) -> frozenset[PairKey]:
    """Comparisons in which both lists keep at least one annotation."""
    return frozenset(
        pair
        for pair in comparisons
        if all(int(counts[(*pair, direction)].sum()) > 0 for direction in ("inc", "dec"))
    )


def _studies(pairs: Iterable[PairKey]) -> set[str]:
    return {study for study, _ in pairs}


def _restricted(pairs: pd.DataFrame, kept: frozenset[PairKey]) -> pd.DataFrame:
    return pairs.loc[[pair in kept for pair in pairs.index]]


def _lists_of(baseline: Baseline, kept: frozenset[PairKey]) -> pd.DataFrame:
    """The bound count rows of the lists of the comparisons kept, in bound order."""
    mask = [(study, experiment) in kept for study, experiment, _ in baseline.inputs.list_keys]
    return baseline.inputs.profiles.loc[mask].reset_index(drop=True)


def _cell(
    rows: pd.DataFrame, baseline: Baseline, *, run: str, population: str, z_basis: str
) -> pd.DataFrame:
    """Give one population's rows the run identity and the shared column layout."""
    traits = baseline.inputs.traits
    if rows.trait.tolist() != list(traits):
        raise ValueError("A sensitivity cell does not carry the whole trait family")
    cell = rows.copy()
    cell["run"] = run
    cell["population"] = population
    cell["z_basis"] = z_basis
    cell["trait_label"] = [baseline.inputs.labels[trait] for trait in traits]
    cell["family_size"] = len(traits)
    return cell.reindex(columns=COLUMNS)


def _table(cells: Sequence[pd.DataFrame]) -> pd.DataFrame:
    table = pd.concat(cells, ignore_index=True)
    for column in COUNT_COLUMNS:
        table[column] = table[column].astype("Int64")
    return table[COLUMNS]


def _population(name: str, rule: str, kept: frozenset[PairKey], whole: int) -> dict[str, Any]:
    return {
        "population": name,
        "rule": rule,
        "comparisons": len(kept),
        "studies": len(_studies(kept)),
        "comparisons_left_out": whole - len(kept),
    }


def _two_basis_cells(
    baseline: Baseline, kept: frozenset[PairKey], *, run: str, population: str
) -> list[pd.DataFrame]:
    """The paired contrast of one population under both z bases."""
    traits = baseline.inputs.traits
    refit = population_contrasts(_lists_of(baseline, kept), traits)
    if set(refit.index) != set(kept):
        raise ValueError("Refitted comparisons differ from the declared population")
    return [
        _cell(
            study_t_rows(_restricted(baseline.pairs, kept), traits),
            baseline,
            run=run,
            population=population,
            z_basis=Z_ALL_LISTS,
        ),
        _cell(
            study_t_rows(refit, traits),
            baseline,
            run=run,
            population=population,
            z_basis=Z_POPULATION_LISTS,
        ),
    ]


def build_site_strata(baseline: Baseline) -> RunOutput:
    """Both tests within the stool site and within all other sites, and a Welch contrast."""
    run = "site_strata"
    inputs = baseline.inputs
    traits = inputs.traits
    whole = list(baseline.pairs.index)
    strata = site_partition(whole, inputs.body_sites)
    cells: list[pd.DataFrame] = []
    populations: list[dict[str, Any]] = []
    rules = {
        "feces": f"body_site is exactly {STOOL_BODY_SITE!r}",
        "other": f"body_site is any other value than exactly {STOOL_BODY_SITE!r}",
    }
    for name, kept in strata.items():
        cells.extend(_two_basis_cells(baseline, kept, run=run, population=name))
        votes = study_sign_rows(
            [
                profile
                for profile in inputs.screen_profiles
                if (profile.study_id, profile.experiment_id) in kept
            ],
            traits,
        )
        cells.append(_cell(votes, baseline, run=run, population=name, z_basis=Z_NOT_USED))
        populations.append(_population(name, rules[name], kept, len(whole)))
    in_both = _studies(strata["feces"]) & _studies(strata["other"])
    single = {
        name: frozenset(pair for pair in kept if pair[0] not in in_both)
        for name, kept in strata.items()
    }
    welch = welch_rows(
        study_means(_restricted(baseline.pairs, single["feces"]), traits),
        study_means(_restricted(baseline.pairs, single["other"]), traits),
        traits,
        comparisons=len(single["feces"]),
        reference_comparisons=len(single["other"]),
    )
    population = "feces_only_studies_against_other_only_studies"
    cells.append(_cell(welch, baseline, run=run, population=population, z_basis=Z_ALL_LISTS))
    populations.append(
        {
            "population": population,
            "rule": "studies with comparisons in one stratum only; studies in both are left out",
            "comparisons": len(single["feces"]),
            "studies": len(_studies(single["feces"])),
            "reference_comparisons": len(single["other"]),
            "reference_studies": len(_studies(single["other"])),
            "studies_in_both_strata_left_out": len(in_both),
        }
    )
    counts = {
        "comparisons": len(whole),
        "studies": len(_studies(whole)),
        "studies_in_both_strata": len(in_both),
    }
    return RunOutput(_table(cells), populations, counts)


def build_reported_rank(baseline: Baseline) -> RunOutput:
    """The paired contrast after leaving out taxa reported above a rank floor."""
    run = "reported_rank"
    inputs = baseline.inputs
    traits = inputs.traits
    whole = list(baseline.pairs.index)
    paired = frozenset(whole)
    cells: list[pd.DataFrame] = []
    populations: list[dict[str, Any]] = []
    for name, floor in RANK_FLOORS.items():
        keep = keeps_rank(floor)
        counts = list_counts(inputs.reported, inputs.matrix, traits, keep_rank=keep)
        kept = annotated_pairs(counts, whole)
        keys = [key for key in inputs.list_keys if key[:2] in kept]
        contrasts = population_contrasts(profile_frame(counts, keys, traits), traits)
        if set(contrasts.index) != set(kept):
            raise ValueError("Rank-filtered comparisons differ from the declared population")
        cells.append(
            _cell(
                study_t_rows(contrasts, traits),
                baseline,
                run=run,
                population=name,
                z_basis=Z_POPULATION_LISTS,
            )
        )
        reported = [
            rank
            for key, taxa in inputs.reported.items()
            if key[:2] in paired
            for rank in taxa.values()
        ]
        populations.append(
            {
                **_population(
                    name,
                    f"taxa reported at {floor} rank or narrower; both lists keep an annotation",
                    kept,
                    len(whole),
                ),
                "reported_taxa_in_lists": len(reported),
                "reported_taxa_in_lists_left_out": sum(not keep(rank) for rank in reported),
            }
        )
    return RunOutput(
        _table(cells), populations, {"comparisons": len(whole), "studies": len(_studies(whole))}
    )


def build_complete_pairs(baseline: Baseline) -> RunOutput:
    """The paired contrast on comparisons in which both lists carry annotations."""
    run = "complete_pairs"
    inputs = baseline.inputs
    whole = list(baseline.pairs.index)
    bound = inputs.profiles[list(inputs.traits)].to_numpy(dtype=np.int64)
    counts = {key: bound[position] for position, key in enumerate(inputs.list_keys)}
    kept = annotated_pairs(counts, whole)
    population = "both_lists_annotated"
    cells = _two_basis_cells(baseline, kept, run=run, population=population)
    populations = [
        _population(
            population,
            "both lists of the comparison have a retained-annotation total above zero",
            kept,
            len(whole),
        )
    ]
    return RunOutput(
        _table(cells), populations, {"comparisons": len(whole), "studies": len(_studies(whole))}
    )


# Registry identifiers of the correction families (methods/multiple_testing_families.yaml).
FAMILY_IDS = {
    TEST_STUDY_T: "mt-sensitivity-runs-study-t",
    TEST_STUDY_SIGN: "mt-sensitivity-runs-study-sign",
    TEST_WELCH: "mt-sensitivity-runs-site-welch",
}


def _families(*tests: str) -> dict[str, str]:
    return {test: FAMILY_IDS[test] for test in tests}


_COMMON = {
    "family": "all retained traits of the bound run; untestable traits are held at p = 1",
    "family_unit": "one family for each population, z basis and test",
    "primary_correction": "BY",
    "comparison_correction": "BH",
    "threshold": "BY q <= 0.05 (inclusive); q values are written, no call column",
    "study_weighting": "equal-weight mean of the comparisons of each study",
    "transform": "log1p(1000 * share of retained annotations), population-SD z score",
}

RUNS: dict[str, DeclaredRun] = {
    run.name: run
    for run in (
        DeclaredRun(
            "site_strata",
            "Paired contrast and study sign test within the stool site and all other sites",
            {
                **_COMMON,
                "site_field": "experiments.body_site",
                "site_value": STOOL_BODY_SITE,
                "site_rule": "exact literal; case or whitespace variants refuse the run",
                "z_bases": [Z_ALL_LISTS, Z_POPULATION_LISTS],
                "correction_families": _families(TEST_STUDY_T, TEST_STUDY_SIGN, TEST_WELCH),
                "sign_test_zero_total": "comparisons with a zero-total list are left out",
                "welch_values": "all-lists study means of studies in one stratum only",
                "welch_untestable": "fewer than two studies in a group, or no variance in both",
            },
            build_site_strata,
        ),
        DeclaredRun(
            "reported_rank",
            "Paired contrast after leaving out taxa reported above family or above genus rank",
            {
                **_COMMON,
                "rank_field": "reported_taxa.taxonomic_rank",
                "rank_ladder": list(RANK_LADDER),
                "rank_floors": dict(RANK_FLOORS),
                "pair_rule": "a comparison stays only if both lists keep an annotation",
                "z_bases": [Z_POPULATION_LISTS],
                "correction_families": _families(TEST_STUDY_T),
            },
            build_reported_rank,
        ),
        DeclaredRun(
            "complete_pairs",
            "Paired contrast on comparisons in which both lists carry annotations",
            {
                **_COMMON,
                "pair_rule": "comparisons with a zero-total list are left out",
                "z_bases": [Z_ALL_LISTS, Z_POPULATION_LISTS],
                "correction_families": _families(TEST_STUDY_T),
            },
            build_complete_pairs,
        ),
    )
}
