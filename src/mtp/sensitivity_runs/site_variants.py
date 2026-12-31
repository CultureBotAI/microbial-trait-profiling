"""Stool against other sites under every analysis variant, for five traits (#2982).

Each variant follows the recipe that introduced it: ``site_strata``,
``reported_rank``, ``oxygen_rules`` and ``trait_carriers``. Those runs report
some variants for all sites or for stool only. This run gives every variant for
all sites, stool and the other sites, with the shift each site could detect.
"""

from __future__ import annotations

import json
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import stats

from mtp.contribution_inputs import Base, Graph, load_base
from mtp.paths import REPO_ROOT
from mtp.sensitivity_runs import carriers
from mtp.sensitivity_runs.conditions import CONFIDENCE
from mtp.sensitivity_runs.contrasts import (
    MISSING,
    TEST_STUDY_SIGN,
    TEST_STUDY_T,
    TEST_WELCH,
    population_contrasts,
    study_means,
    study_sign_rows,
    study_t_rows,
    welch_rows,
)
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.heterogeneity import ALPHA, POWER, detectable_shift
from mtp.sensitivity_runs.inputs import ListKey, PairKey, list_counts, profile_frame
from mtp.sensitivity_runs.oxygen import Groups, apply_rule
from mtp.sensitivity_runs.runs import (
    FAMILY_IDS,
    RANK_FLOORS,
    Z_ALL_LISTS,
    Z_POPULATION_LISTS,
    RunOutput,
    _restricted,
    _studies,
    annotated_pairs,
    keeps_rank,
    site_partition,
)
from mtp.three_test_table.reader import CompletedTable
from mtp.trait_screen import TESTED

NAME = "site_variants"
DECLARATION_PATH = REPO_ROOT / "methods/sensitivity_site_variants.json"
RELEASED = "released"
REFITTED = "refitted_within_site"
WITHOUT = "without_two_leading_families"
OXYGEN_RULES = ("majority", "presence", "majority_presence")
WHOLE = "all_sites"

ROW_SITE = "site"
ROW_CONTRAST = "site_difference"
ROW_STUDY = "study_in_both"

COLUMNS = [
    "run",
    "row_kind",
    "variant",
    "lineages",
    "z_basis",
    "population",
    "trait",
    "trait_label",
    "released_direction",
    "study_id",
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
    "interval_low",
    "interval_high",
    "t_statistic",
    "p_value",
    "q_by",
    "q_bh",
    "correction_family",
    "studies_up",
    "studies_down",
    "studies_tied",
    "share_in_released_direction",
    "sign_p_value",
    "sign_q_by",
    "sign_q_bh",
    "sign_correction_family",
    "detectable_shift",
    "family_size",
]
_COUNTS = (
    "released_direction",
    "comparisons",
    "studies",
    "reference_comparisons",
    "reference_studies",
    "studies_up",
    "studies_down",
    "studies_tied",
    "family_size",
)
Counts = Mapping[ListKey, NDArray[np.int64]]


def read_declaration() -> dict[str, tuple[str, ...]]:
    """The families left out for each trait, which are its two leading ones in stool."""
    raw = json.loads(DECLARATION_PATH.read_bytes())["lineages_left_out"]
    declared = {str(trait): tuple(sorted(lineages)) for trait, lineages in raw.items()}
    if not declared or any(len(set(v)) != 2 or len(v) != 2 for v in declared.values()):
        raise ValueError("Declare two different families for each trait")
    return declared


@dataclass(frozen=True)
class Variant:
    """The list counts of one analysis variant and the comparisons it keeps."""

    name: str
    counts: Counts
    kept: frozenset[PairKey]
    traits: tuple[str, ...]
    lineages: str = ""


def lineage_counts(
    baseline: Baseline, graph: Graph, declared: Mapping[str, Sequence[str]]
) -> dict[tuple[str, ...], Counts]:
    """List counts of all sites without each declared pair of families."""
    traits = baseline.inputs.traits
    reported = {key: baseline.inputs.reported[key] for key in baseline.inputs.list_keys}
    built = carriers.source_counts(reported, graph, traits)
    carriers.check_counts(built, baseline)
    ancestry = [graph.ancestors(source) for source in built.sources]
    result: dict[tuple[str, ...], Counts] = {}
    for lineages in sorted({tuple(value) for value in declared.values()}):
        without = np.asarray([bool(set(lineages) & lines) for lines in ancestry])
        result[lineages] = dict(zip(built.keys, built.counts(without), strict=True))
    return result


def variants(
    baseline: Baseline,
    groups: Groups,
    declared: Mapping[str, tuple[str, ...]],
    removed: Mapping[tuple[str, ...], Counts],
) -> Iterator[Variant]:
    """The variants in the order of the table."""
    inputs = baseline.inputs
    whole = frozenset(baseline.pairs.index)
    shown = tuple(declared)
    yield Variant(
        RELEASED, list_counts(inputs.reported, inputs.matrix, inputs.traits), whole, shown
    )
    for name, floor in RANK_FLOORS.items():
        counts = list_counts(
            inputs.reported, inputs.matrix, inputs.traits, keep_rank=keeps_rank(floor)
        )
        yield Variant(name, counts, annotated_pairs(counts, whole), shown)
    places = {name: [inputs.traits.index(t) for t in group] for name, group in groups.items()}
    for rule in OXYGEN_RULES:
        matrix = apply_rule(inputs.matrix, places, rule)
        yield Variant(rule, list_counts(inputs.reported, matrix, inputs.traits), whole, shown)
    for lineages, left in removed.items():
        named = tuple(trait for trait, value in declared.items() if value == lineages)
        yield Variant(WITHOUT, left, annotated_pairs(left, whole), named, "+".join(lineages))


def _shifts(variant: Variant, baseline: Baseline, kept: frozenset[PairKey]) -> pd.DataFrame:
    """Per-comparison Delta-z with z scores fitted on the lists of ``kept``."""
    keys = [key for key in baseline.inputs.list_keys if key[:2] in kept]
    traits = baseline.inputs.traits
    return population_contrasts(profile_frame(variant.counts, keys, traits), traits)


def _votes(variant: Variant, baseline: Baseline, kept: frozenset[PairKey]) -> pd.DataFrame:
    """The study sign test of the variant's own shares."""
    traits = baseline.inputs.traits
    profiles = []
    for profile in baseline.inputs.screen_profiles:
        if (profile.study_id, profile.experiment_id) in kept:
            vector = variant.counts[profile.study_id, profile.experiment_id, profile.inc_dec]
            guilds = dict(zip(traits, map(int, vector), strict=True))
            profiles.append(replace(profile, total=int(vector.sum()), guild_counts=guilds))
    return study_sign_rows(profiles, traits)


def _records(table: pd.DataFrame, traits: Sequence[str]) -> dict[str, dict[str, Any]]:
    rows = [{str(k): v for k, v in row.items()} for row in table.to_dict("records")]
    return {str(row["trait"]): row for row in rows if row["trait"] in set(traits)}


def site_rows(
    variant: Variant,
    baseline: Baseline,
    kept: frozenset[PairKey],
    shifts: pd.DataFrame,
    directions: Mapping[str, int],
    labels: Mapping[str, str],
) -> list[dict[str, Any]]:
    """Mean, interval, votes and detectable shift of one variant at one site."""
    traits = baseline.inputs.traits
    tests = _records(study_t_rows(_restricted(shifts, kept), traits), variant.traits)
    votes = _records(_votes(variant, baseline, kept), variant.traits)
    rows: list[dict[str, Any]] = []
    for trait in variant.traits:
        test, vote = tests[trait], votes[trait]
        studies, deviation = test["studies"], test["study_delta_z_sd"]
        half = detectable = MISSING
        if test["status"] == TESTED:
            half = float(stats.t.ppf((1 + CONFIDENCE) / 2, studies - 1)) * deviation
            half /= float(np.sqrt(studies))
            detectable = detectable_shift(studies, deviation, alpha=ALPHA, power=POWER)
        voted = vote["studies_up"] + vote["studies_down"]
        along = vote["studies_up"] if directions[trait] > 0 else vote["studies_down"]
        mean = test["study_mean_delta_z"]
        rows.append(
            {
                **{key: value for key, value in test.items() if key != "test"},
                **labels,
                "row_kind": ROW_SITE,
                "interval_low": mean - half,
                "interval_high": mean + half,
                "correction_family": FAMILY_IDS[TEST_STUDY_T],
                **{key: vote[key] for key in ("studies_up", "studies_down", "studies_tied")},
                "share_in_released_direction": along / voted if voted else MISSING,
                **{f"sign_{key}": vote[key] for key in ("p_value", "q_by", "q_bh")},
                "sign_correction_family": FAMILY_IDS[TEST_STUDY_SIGN],
                "detectable_shift": detectable,
            }
        )
    return rows


def contrast_rows(
    variant: Variant,
    traits: Sequence[str],
    shifts: pd.DataFrame,
    strata: Mapping[str, frozenset[PairKey]],
    labels: Mapping[str, str],
) -> list[dict[str, Any]]:
    """Welch difference with its interval; studies with both sites are left out."""
    both = _studies(strata["feces"]) & _studies(strata["other"])
    single = {
        name: frozenset(pair for pair in kept if pair[0] not in both)
        for name, kept in strata.items()
    }
    means = {name: study_means(_restricted(shifts, kept), traits) for name, kept in single.items()}
    tests = _records(
        welch_rows(
            means["feces"],
            means["other"],
            traits,
            comparisons=len(single["feces"]),
            reference_comparisons=len(single["other"]),
        ),
        variant.traits,
    )
    rows: list[dict[str, Any]] = []
    for trait in variant.traits:
        test = tests[trait]
        low = high = MISSING
        if test["status"] == TESTED:
            result = stats.ttest_ind(
                means["feces"][trait].to_numpy(dtype=float),
                means["other"][trait].to_numpy(dtype=float),
                equal_var=False,
            )
            interval = result.confidence_interval(CONFIDENCE)
            low, high = float(interval.low), float(interval.high)
        rows.append(
            {
                **{key: value for key, value in test.items() if key != "test"},
                **labels,
                "row_kind": ROW_CONTRAST,
                "population": "feces_only_studies_against_other_only_studies",
                "interval_low": low,
                "interval_high": high,
                "correction_family": FAMILY_IDS[TEST_WELCH],
            }
        )
    return rows


def study_rows(
    baseline: Baseline, strata: Mapping[str, frozenset[PairKey]], traits: Sequence[str]
) -> list[dict[str, Any]]:
    """Released means of the studies that compare both stool and another site."""
    both = sorted(_studies(strata["feces"]) & _studies(strata["other"]))
    rows: list[dict[str, Any]] = []
    for site, kept in strata.items():
        pairs = _restricted(baseline.pairs, kept)
        means = study_means(pairs, baseline.inputs.traits)
        for study in both:
            rows.extend(
                {
                    "row_kind": ROW_STUDY,
                    "variant": RELEASED,
                    "z_basis": Z_ALL_LISTS,
                    "population": site,
                    "study_id": study,
                    "trait": trait,
                    "comparisons": sum(pair[0] == study for pair in kept),
                    "studies": 1,
                    "study_mean_delta_z": float(means[trait].loc[study]),
                }
                for trait in traits
            )
    return rows


def build_site_variants(
    baseline: Baseline,
    *,
    bundle: CompletedTable,
    edges: Path,
    nodes: Path,
    groups: Groups,
    declared: Mapping[str, tuple[str, ...]],
) -> RunOutput:
    """Bind the graph, then compare the sites under every variant."""
    graph = carriers.bound_graph(baseline, bundle, edges, nodes)
    product = bundle.sources.product
    base = load_base(
        product("count_profiles"),
        product("experiments"),
        product("reported_taxa"),
        product("taxa_matrix"),
    )
    check_leading_families(baseline, base, graph, declared, carriers.read_declaration())
    return variant_output(baseline, graph, groups, declared)


def check_leading_families(
    baseline: Baseline,
    base: Base,
    graph: Graph,
    declared: Mapping[str, tuple[str, ...]],
    rule: carriers.Declaration,
) -> None:
    """The families left out must be the two leading ones of ``trait_carriers`` in stool."""
    inputs = baseline.inputs
    traits = list(inputs.traits)
    built = carriers.source_counts(
        {key: inputs.reported[key] for key in inputs.list_keys}, graph, traits
    )
    stool = site_partition(baseline.pairs.index, inputs.body_sites)["feces"]
    limits = replace(rule, traits=tuple(declared))
    top = carriers.rank_carriers(built, graph, base, stool, traits, limits).top
    for trait, lineages in declared.items():
        leading = top[trait, "family"][: rule.joint]
        if set(leading) != set(lineages):
            raise GateMismatch(
                f"The leading families of {trait} are {leading}, not {list(lineages)}"
            )


def variant_output(
    baseline: Baseline, graph: Graph, groups: Groups, declared: Mapping[str, tuple[str, ...]]
) -> RunOutput:
    """Every row of the assembled table."""
    traits = baseline.inputs.traits
    if not set(declared) <= set(traits):
        raise ValueError("Declared trait absent from the bound trait family")
    whole = site_partition(baseline.pairs.index, baseline.inputs.body_sites)
    pooled = study_means(baseline.pairs, traits).mean()
    directions = {trait: 1 if float(pooled.loc[trait]) > 0 else -1 for trait in declared}
    rows: list[dict[str, Any]] = []
    populations: list[dict[str, Any]] = []
    removed = lineage_counts(baseline, graph, declared)
    for variant in variants(baseline, groups, declared, removed):
        shifts = _shifts(variant, baseline, variant.kept)
        if variant.name == RELEASED and not np.allclose(
            shifts.loc[baseline.pairs.index, list(traits)],
            baseline.pairs[list(traits)],
            atol=1e-12,
        ):
            raise GateMismatch("The released variant does not return the released contrasts")
        strata = {name: kept & variant.kept for name, kept in whole.items()}
        labels = {"variant": variant.name, "lineages": variant.lineages}
        basis = (
            Z_ALL_LISTS if variant.kept == frozenset(baseline.pairs.index) else (Z_POPULATION_LISTS)
        )
        for site, kept in {WHOLE: variant.kept, **strata}.items():
            rows.extend(
                site_rows(
                    variant,
                    baseline,
                    kept,
                    shifts,
                    directions,
                    {**labels, "population": site, "z_basis": basis},
                )
            )
            populations.append(
                {
                    **labels,
                    "population": site,
                    "comparisons": len(kept),
                    "studies": len(_studies(kept)),
                    "comparisons_left_out": len(whole.get(site, baseline.pairs.index)) - len(kept),
                }
            )
        rows.extend(contrast_rows(variant, traits, shifts, strata, {**labels, "z_basis": basis}))
        if variant.name == RELEASED:
            for site, kept in strata.items():
                refitted = _shifts(variant, baseline, kept)
                rows.extend(
                    site_rows(
                        variant,
                        baseline,
                        kept,
                        refitted,
                        directions,
                        {
                            "variant": REFITTED,
                            "lineages": "",
                            "population": site,
                            "z_basis": Z_POPULATION_LISTS,
                        },
                    )
                )
    rows.extend(study_rows(baseline, whole, tuple(declared)))
    table = pd.DataFrame.from_records(rows)
    table["run"], table["family_size"] = NAME, len(traits)
    table["trait_label"] = table["trait"].map(baseline.inputs.labels)
    table["released_direction"] = table["trait"].map(directions)
    table = table.reindex(columns=COLUMNS)
    for column in _COUNTS:
        table[column] = table[column].astype("Int64")
    both = _studies(whole["feces"]) & _studies(whole["other"])
    return RunOutput(
        table,
        populations,
        {
            "traits": len(declared),
            "variants": len({(p["variant"], p["lineages"]) for p in populations}) + 1,
            "studies_in_both_strata": len(both),
        },
    )
