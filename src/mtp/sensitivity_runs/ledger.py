"""Study, comparison and list counts of the paired population by condition and site (#2979).

Displays and tables quote counts for a condition or a body site, and the counts
depend on which rule was applied: all sites or the stool site, every comparison
recorded under a condition or only those its harmonized stratum keeps. This run
writes each of those counts once, from the gate-checked paired population and
with the grouping functions the other runs use. It runs no test.

Every row counts the comparisons of its cell that lie in its population, and a
cell has a row only in a population where it has a comparison. Comparisons add
across the cells of a level; studies do not, so a label or a body site that is
split into cells also has a row that joins them (``all_scopes``, ``all_regions``).
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

import pandas as pd

from mtp.condition_harmonization import (
    ALIASES_PATH,
    CONTRAST_SCOPE,
    HARMONIZED_CONDITION,
    HIV_VS_CONTROL,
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
# The contrast scopes a paired condition stratum keeps: not audited, or HIV against control.
STRATUM_SCOPES = ("", HIV_VS_CONTROL)

CANONICAL = "canonical"
RELATIONS = (CANONICAL, "synonym", "subtype")
UNALIASED = "unaliased"
NOT_RECORDED = "not_recorded"
ALL_SCOPES = "all_scopes"
ALL_REGIONS = "all_regions"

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
COUNTS = ("studies", "comparisons", "lists")
LABEL_COLUMNS = [column for column in COLUMNS[3:] if column not in COUNTS]
# The labels a level fills: those that name its cell, then those that describe the cell.
LEVEL_LABELS: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    LEVEL_WHOLE: ((), ()),
    LEVEL_CONDITION: (("harmonized_condition", "counting"), ()),
    LEVEL_RECORDED: (
        ("recorded_condition", "contrast_scope"),
        ("harmonized_condition", "relation"),
    ),
    LEVEL_BODY_SITE: (("body_site", "region"), ()),
    LEVEL_REGION: (("region",), ()),
}


def read_relations(path: Path = ALIASES_PATH) -> dict[str, str]:
    """The declared relation of every aliased label, read from the table that names the labels."""
    aliases = read_aliases(path)
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    relations = dict(zip(table["condition"], table["relation"], strict=True))
    for label, relation in relations.items():
        if relation not in RELATIONS:
            raise GateMismatch(f"Condition alias {label!r} has no declared relation: {relation!r}")
        if (relation == CANONICAL) != (label == aliases[label]):
            raise GateMismatch(f"Only the harmonized name is canonical: {label!r}")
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


def _rows(
    level: str,
    populations: Mapping[str, frozenset[PairKey]],
    pairs: frozenset[PairKey],
    **labels: str,
) -> list[dict[str, Any]]:
    """One row for every population in which the cell has a comparison."""
    return [
        _row(level, name, pairs & scope, **labels)
        for name, scope in populations.items()
        if pairs & scope
    ]


def _groups(frame: pd.DataFrame, columns: list[str]) -> dict[tuple[str, ...], frozenset[PairKey]]:
    """Comparisons of every observed combination of the named columns, in sorted order."""
    return {
        tuple(str(value) for value in (key if isinstance(key, tuple) else (key,))): frozenset(
            zip(rows["study_id"], rows["experiment_id"], strict=True)
        )
        for key, rows in frame.groupby(columns, sort=True)
    }


def _joined(
    cells: Mapping[tuple[str, ...], frozenset[PairKey]],
) -> dict[str, frozenset[PairKey]]:
    """The comparisons of each first label, over every cell that carries it."""
    joined: dict[str, frozenset[PairKey]] = {}
    for key, pairs in cells.items():
        joined[key[0]] = joined.get(key[0], frozenset()) | pairs
    return joined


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
    audited: Mapping[str, frozenset[PairKey]],
    feces: frozenset[PairKey],
) -> None:
    """The condition groups must follow the audited scopes and be those the stool runs use.

    ``stratum`` comes from the harmonization's own paired strata and ``audited`` from the
    contrast scope of each comparison. They must agree at every body site. The stool
    part must then be what ``stool_conditions`` hands to the stool-condition runs.
    """
    if dict(stratum) != dict(audited):
        raise GateMismatch("Ledger condition strata differ from the audited contrast scopes")
    used = stool_conditions(base)
    if used.feces != feces or dict(used.named) != dict(recorded):
        raise GateMismatch("Ledger conditions differ from the recorded condition groups")
    stool = {name: pairs & feces for name, pairs in stratum.items() if pairs & feces}
    if dict(used.strata) != stool:
        raise GateMismatch("Ledger conditions differ from the stool condition strata")


def _sums(rows: pd.DataFrame, column: str) -> dict[str, int]:
    return {
        str(key): int(value) for key, value in rows.groupby(column)["comparisons"].sum().items()
    }


def _check_rows(table: pd.DataFrame) -> None:
    """Each row must be a well-formed row of its level."""
    level, comparisons, studies = table["level"], table["comparisons"], table["studies"]
    if (
        list(table.columns) != COLUMNS
        or table["run"].ne(NAME).any()
        or not set(level) <= set(LEVELS)
        or not set(table["population"]) <= set(POPULATIONS)
        or table[list(COUNTS)].lt(0).any().any()
        or table["lists"].ne(LISTS_PER_COMPARISON * comparisons).any()
        or studies.gt(comparisons).any()
        or studies.eq(0).ne(comparisons.eq(0)).any()
    ):
        raise GateMismatch("Ledger rows carry an unknown label or inconsistent counts")
    for name, (key, described) in LEVEL_LABELS.items():
        rows = table[level == name]
        unused = [column for column in LABEL_COLUMNS if column not in (*key, *described)]
        if (
            any(rows[column].ne("").any() for column in unused)
            or rows.duplicated(["population", *key]).any()
        ):
            raise GateMismatch(f"Ledger rows of level {name} repeat a key or fill another label")
    stratum = (level == LEVEL_CONDITION) & (table["counting"] == STRATUM)
    if not set(table.loc[level == LEVEL_CONDITION, "counting"]) <= {RECORDED, STRATUM}:
        raise GateMismatch("Ledger condition rows carry an unknown counting")
    # Only a whole population or a stratum can be empty; any other cell has a row where it occurs.
    if (comparisons.eq(0) & (level != LEVEL_WHOLE) & ~stratum).any():
        raise GateMismatch("Ledger has a row without a comparison")
    labels = table[level == LEVEL_RECORDED]
    attributes = labels.groupby("recorded_condition")[["harmonized_condition", "relation"]]
    if attributes.nunique().gt(1).any().any():
        raise GateMismatch("A recorded label has more than one harmonized condition or relation")


def check_table(table: pd.DataFrame, populations: Mapping[str, frozenset[PairKey]]) -> None:
    """Refuse a table whose rows disagree with one another or with a population.

    Comparisons add across the cells of a level, so every level must add up to its
    population, the levels must add up to one another, and each cell over all sites
    must be the sum of its stool and other rows. Studies do not add; they are
    checked on the whole rows here and on the comparison sets before this.
    """
    if list(populations) != list(POPULATIONS):
        raise GateMismatch("Ledger populations are not the declared ones")
    _check_rows(table)
    for name, pairs in populations.items():
        rows = table[table["population"] == name]
        whole = rows[rows["level"] == LEVEL_WHOLE]
        if len(whole) != 1 or (
            int(whole["comparisons"].iloc[0]),
            int(whole["studies"].iloc[0]),
        ) != (len(pairs), len(_studies(pairs))):
            raise GateMismatch(f"Ledger has no whole row that equals the population {name}")
        labels = rows[rows["level"] == LEVEL_RECORDED]
        scopes = labels[labels["contrast_scope"] != ALL_SCOPES]
        labels = labels[labels["contrast_scope"] == ALL_SCOPES]
        sites = rows[rows["level"] == LEVEL_BODY_SITE]
        cells = sites[sites["region"] != ALL_REGIONS]
        sites = sites[sites["region"] == ALL_REGIONS]
        regions = rows[rows["level"] == LEVEL_REGION]
        for what, part in (
            ("recorded labels", labels),
            ("recorded labels by contrast scope", scopes),
            ("body sites", sites),
            ("body sites by region", cells),
            ("regions", regions),
        ):
            if int(part["comparisons"].sum()) != len(pairs):
                raise GateMismatch(f"Ledger rows of {what} do not add up to the population {name}")
        if (
            _sums(scopes, "recorded_condition") != _sums(labels, "recorded_condition")
            or _sums(cells, "body_site") != _sums(sites, "body_site")
            or _sums(cells, "region") != _sums(regions, "region")
        ):
            raise GateMismatch(f"Ledger levels disagree in the population {name}")
        named = labels[labels["relation"] != NOT_RECORDED]
        recorded = _sums(named, "harmonized_condition")
        kept = _sums(
            scopes[
                scopes["relation"].ne(NOT_RECORDED) & scopes["contrast_scope"].isin(STRATUM_SCOPES)
            ],
            "harmonized_condition",
        )
        expected = {
            RECORDED: recorded,
            STRATUM: {condition: kept.get(condition, 0) for condition in {*recorded, *kept}},
        }
        conditions = rows[rows["level"] == LEVEL_CONDITION]
        for counting, counts in expected.items():
            if _sums(conditions[conditions["counting"] == counting], "harmonized_condition") != (
                counts
            ):
                raise GateMismatch(
                    f"Ledger {counting} condition rows disagree with the recorded labels "
                    f"in the population {name}"
                )
    by_population = (
        table.groupby(["level", *LABEL_COLUMNS, "population"])["comparisons"]
        .sum()
        .unstack("population", fill_value=0)
        .reindex(columns=list(POPULATIONS), fill_value=0)
    )
    if by_population[ALL_SITES].ne(by_population[FECES] + by_population[OTHER]).any():
        raise GateMismatch("Ledger rows of all sites are not the sum of the stool and other sites")


def build_ledger(base: Baseline) -> RunOutput:
    """Count the paired population at every level a display or table quotes."""
    whole = list(base.pairs.index)
    everything = frozenset(whole)
    sites = site_partition(whole, base.inputs.body_sites)
    populations = {ALL_SITES: everything, FECES: sites["feces"], OTHER: sites["other"]}
    frame = base.inputs.conditions.loc[whole].reset_index()
    scoped = with_contrast_scope(frame)
    # Every label without a visible character is the one group "no recorded condition".
    blank = frame["condition"].astype(str).str.strip().eq("")
    scoped["recorded_condition"] = frame["condition"].astype(str).mask(blank, "")
    scoped[HARMONIZED_CONDITION] = scoped[HARMONIZED_CONDITION].astype(str).mask(blank, "")
    named = scoped[~blank]
    recorded = {key[0]: pairs for key, pairs in _groups(named, [HARMONIZED_CONDITION]).items()}
    kept = condition_strata(frame, unit="paired")
    kept = kept[kept["condition"].str.strip().ne("")]
    stratum = {key[0]: pairs for key, pairs in _groups(kept, ["condition"]).items()}
    in_scope = named[named[CONTRAST_SCOPE].isin(STRATUM_SCOPES)]
    audited = {key[0]: pairs for key, pairs in _groups(in_scope, [HARMONIZED_CONDITION]).items()}
    _check_conditions(base, recorded, stratum, audited, populations[FECES])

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
    harmonized = {label: condition for label, condition, _ in labels}
    if len(harmonized) != len({(label, condition) for label, condition, _ in labels}):
        raise GateMismatch("A recorded label has more than one harmonized condition")
    described = {
        label: {
            "harmonized_condition": condition,
            "recorded_condition": label,
            "relation": relations.get(label, UNALIASED) if label else NOT_RECORDED,
        }
        for label, condition in harmonized.items()
    }
    for label, pairs in _joined(labels).items():
        records += _rows(
            LEVEL_RECORDED, populations, pairs, **described[label], contrast_scope=ALL_SCOPES
        )
    for (label, _condition, scope_name), pairs in labels.items():
        records += _rows(
            LEVEL_RECORDED, populations, pairs, **described[label], contrast_scope=scope_name
        )

    regions = regional.regions(base)
    if regions.get(regional.STOOL, frozenset()) != populations[FECES]:
        raise GateMismatch("The stool region differs from the comparisons of the stool site")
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
    for site, pairs in _joined(cells).items():
        records += _rows(LEVEL_BODY_SITE, populations, pairs, body_site=site, region=ALL_REGIONS)
    for (site, region), pairs in cells.items():
        records += _rows(LEVEL_BODY_SITE, populations, pairs, body_site=site, region=region)
    for region in sorted(regions):
        records += _rows(LEVEL_REGION, populations, regions[region], region=region)

    table = pd.DataFrame.from_records(records).reindex(columns=COLUMNS)
    text = [column for column in COLUMNS if column not in COUNTS]
    table[text] = table[text].fillna("")
    check_table(table, populations)
    outside = everything - frozenset(pair for pairs in stratum.values() for pair in pairs)
    regions_of_site = Counter(site for site, _region in cells)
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
            "recorded_conditions": len([label for label in harmonized if label]),
            "aliased_recorded_conditions": len(
                [label for label in harmonized if label in relations]
            ),
            "comparisons_without_recorded_condition": int(blank.sum()),
            "comparisons_outside_condition_strata": len(outside),
            "body_sites": len(regions_of_site),
            "body_sites_in_several_regions": sum(
                1 for count in regions_of_site.values() if count > 1
            ),
            "regions": len(regions),
        },
    )
