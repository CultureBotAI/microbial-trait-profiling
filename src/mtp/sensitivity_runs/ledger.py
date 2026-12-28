"""Study, comparison and list counts of the paired population by condition and site (#2979).

Displays and tables quote counts for a condition or a body site, and the counts
depend on which rule was applied: all sites or the stool site, every comparison
recorded under a condition or only those its harmonized stratum keeps. This run
writes each of those counts once, from the gate-checked paired population and
with the grouping functions the other runs use. It runs no test.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import Any

import pandas as pd

from mtp.condition_harmonization import (
    ALIASES_PATH,
    CONTRAST_SCOPE,
    HARMONIZED_CONDITION,
    condition_strata,
    read_aliases,
    with_contrast_scope,
)
from mtp.sensitivity_runs import regional
from mtp.sensitivity_runs.conditions import stool_conditions
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import PairKey
from mtp.sensitivity_runs.runs import RunOutput, _population, _studies, site_partition

NAME = "corpus_ledger"

ALL_SITES = "all_sites"
FECES = "feces"
OTHER = "other"
POPULATIONS = (ALL_SITES, FECES, OTHER)

LEVEL_WHOLE = "whole"
LEVEL_CONDITION = "condition"
LEVEL_RECORDED = "recorded_condition"
LEVEL_BODY_SITE = "body_site"
LEVEL_REGION = "region"
LEVELS = (LEVEL_WHOLE, LEVEL_CONDITION, LEVEL_RECORDED, LEVEL_BODY_SITE, LEVEL_REGION)

RECORDED = "recorded"
STRATUM = "stratum"
UNALIASED = "unaliased"
NOT_RECORDED = "not_recorded"

LISTS_PER_COMPARISON = 2

COLUMNS = [
    "run",
    "level",
    "population",
    "harmonized_condition",
    "recorded_condition",
    "relation",
    "contrast_scope",
    "counting",
    "body_site",
    "region",
    "studies",
    "comparisons",
    "lists",
]


def read_relations() -> dict[str, str]:
    """The declared relation of every aliased label to its harmonized condition."""
    table = pd.read_csv(ALIASES_PATH, sep="\t", dtype=str, keep_default_na=False)
    relations = dict(zip(table["condition"], table["relation"], strict=True))
    if set(relations) != set(read_aliases()) or any(
        not value.strip() for value in relations.values()
    ):
        raise GateMismatch("Condition aliases lack a declared relation")
    return relations


def _row(level: str, population: str, pairs: Iterable[PairKey], **labels: str) -> dict[str, Any]:
    kept = frozenset(pairs)
    return {
        "run": NAME,
        "level": level,
        "population": population,
        **labels,
        "studies": len(_studies(kept)),
        "comparisons": len(kept),
        "lists": LISTS_PER_COMPARISON * len(kept),
    }


def _groups(frame: pd.DataFrame, columns: list[str]) -> dict[tuple[str, ...], frozenset[PairKey]]:
    """Comparisons of every observed combination of the named columns, in sorted order."""
    return {
        tuple(str(value) for value in (key if isinstance(key, tuple) else (key,))): frozenset(
            zip(rows["study_id"], rows["experiment_id"], strict=True)
        )
        for key, rows in frame.groupby(columns, sort=True)
    }


def _check_cover(
    level: str, cells: Iterable[frozenset[PairKey]], whole: frozenset[PairKey]
) -> None:
    """The cells of one level must hold every comparison of the population exactly once."""
    members = [pair for cell in cells for pair in cell]
    if len(members) != len(set(members)) or set(members) != set(whole):
        raise GateMismatch(f"Ledger level {level} does not cover its population exactly once")


def _check_conditions(
    base: Baseline,
    recorded: Mapping[str, frozenset[PairKey]],
    stratum: Mapping[str, frozenset[PairKey]],
    feces: frozenset[PairKey],
) -> None:
    """The ledger's condition groups must be those the stool-condition runs use."""
    used = stool_conditions(base)
    if used.feces != feces or dict(used.named) != dict(recorded):
        raise GateMismatch("Ledger conditions differ from the recorded condition groups")
    stool = {name: pairs & feces for name, pairs in stratum.items() if pairs & feces}
    if dict(used.strata) != stool:
        raise GateMismatch("Ledger conditions differ from the stool condition strata")
    if any(not stratum.get(name, frozenset()) <= pairs for name, pairs in recorded.items()):
        raise GateMismatch("A condition stratum holds a comparison recorded elsewhere")
    if set(stratum) - set(recorded):
        raise GateMismatch("A condition stratum has no recorded comparison")


def build_ledger(base: Baseline) -> RunOutput:
    """Count the paired population at every level a display or table quotes."""
    whole = list(base.pairs.index)
    everything = frozenset(whole)
    sites = site_partition(whole, base.inputs.body_sites)
    populations = {ALL_SITES: everything, FECES: sites["feces"], OTHER: sites["other"]}
    frame = base.inputs.conditions.loc[whole].reset_index()
    scoped = with_contrast_scope(frame)
    scoped["recorded_condition"] = frame["condition"].astype(str)
    named = scoped[scoped["recorded_condition"].str.strip().ne("")]
    recorded = {key[0]: pairs for key, pairs in _groups(named, [HARMONIZED_CONDITION]).items()}
    kept = condition_strata(frame, unit="paired")
    kept = kept[kept["condition"].str.strip().ne("")]
    stratum = {key[0]: pairs for key, pairs in _groups(kept, ["condition"]).items()}
    _check_conditions(base, recorded, stratum, populations[FECES])

    records = [_row(LEVEL_WHOLE, name, pairs) for name, pairs in populations.items()]
    for condition, pairs in recorded.items():
        for population, scope in populations.items():
            if not pairs & scope:
                continue
            for counting, members in (
                (RECORDED, pairs),
                (STRATUM, stratum.get(condition, frozenset())),
            ):
                records.append(
                    _row(
                        LEVEL_CONDITION,
                        population,
                        members & scope,
                        harmonized_condition=condition,
                        counting=counting,
                    )
                )

    relations = read_relations()
    labels = _groups(scoped, ["recorded_condition", HARMONIZED_CONDITION, CONTRAST_SCOPE])
    _check_cover(LEVEL_RECORDED, labels.values(), everything)
    for (label, condition, scope_name), pairs in labels.items():
        blank = not label.strip()
        for population, scope in populations.items():
            if pairs & scope:
                records.append(
                    _row(
                        LEVEL_RECORDED,
                        population,
                        pairs & scope,
                        harmonized_condition="" if blank else condition,
                        recorded_condition=label,
                        relation=NOT_RECORDED if blank else relations.get(label, UNALIASED),
                        contrast_scope=scope_name,
                    )
                )

    regions = regional.regions(base)
    region_of = {pair: name for name, pairs in regions.items() for pair in pairs}
    located = pd.DataFrame.from_records(
        [
            (study, experiment, base.inputs.body_sites[study, experiment])
            for study, experiment in whole
        ],
        columns=["study_id", "experiment_id", "body_site"],
    )
    located["region"] = [region_of[pair] for pair in whole]
    cells = _groups(located, ["body_site", "region"])
    _check_cover(LEVEL_BODY_SITE, cells.values(), everything)
    for (site, region), pairs in cells.items():
        population = FECES if pairs <= populations[FECES] else OTHER
        if not pairs <= populations[population]:
            raise GateMismatch(f"Body site spans the stool and other strata: {site}")
        records.append(_row(LEVEL_BODY_SITE, population, pairs, body_site=site, region=region))
    for region in sorted(regions):
        records.append(_row(LEVEL_REGION, ALL_SITES, regions[region], region=region))

    table = pd.DataFrame.from_records(records).reindex(columns=COLUMNS)
    text = [column for column in COLUMNS if column not in ("studies", "comparisons", "lists")]
    table[text] = table[text].fillna("")
    outside = everything - frozenset(pair for pairs in stratum.values() for pair in pairs)
    return RunOutput(
        table,
        [
            _population(name, rule, populations[name], len(whole))
            for name, rule in (
                (ALL_SITES, "every paired comparison of the bound run"),
                (FECES, "body site is exactly Feces"),
                (OTHER, "every other body site"),
            )
        ],
        {
            "harmonized_conditions": len(recorded),
            "recorded_conditions": len({label for label, _, _ in labels if label.strip()}),
            "aliased_recorded_conditions": len(
                {label for label, _, _ in labels if label in relations}
            ),
            "comparisons_without_recorded_condition": len(everything) - len(named),
            "comparisons_outside_condition_strata": len(outside),
            "body_sites": len({site for site, _ in cells}),
            "body_sites_in_several_regions": len(cells) - len({site for site, _ in cells}),
            "regions": len(regions),
        },
    )
