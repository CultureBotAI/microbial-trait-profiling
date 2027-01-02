"""Counts, crosswalks and refusals of the corpus ledger (#2979)."""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from mtp.anatomical_15site_cooccurrence import REGION_OVERRIDES
from mtp.condition_harmonization import (
    ALIASES_PATH,
    HIV_VS_CONTROL,
    MIXED_SUPPORT,
    WITHIN_HIV,
    condition_strata,
    read_audit,
)
from mtp.sensitivity_runs import ledger, regional, stage
from mtp.sensitivity_runs.conditions import stool_conditions
from mtp.sensitivity_runs.extended import EXTRA_NAMES
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs, PairKey
from mtp.sensitivity_runs.runs import RunOutput

HIV = "HIV infection"
VIRUS = "Human immunodeficiency virus"
SUBTYPE = "HIV-1 infection"
MUCOSA = "Intestinal & colorectal mucosa"
TONGUE = "Oral mucosa & tongue"
Comparisons = dict[tuple[str, str], tuple[str, str]]

# (study, experiment) -> (recorded condition, body site). The first four are experiments
# of methods/hiv_contrast_audit.tsv with the condition that audit read; the test below
# checks the scopes this population relies on.
COMPARISONS: Comparisons = {
    ("bsdb:24451087", "bsdb:24451087-1"): (HIV, "Feces"),
    ("bsdb:24399150", "bsdb:24399150-1"): (HIV, "Colonic mucosa"),
    ("bsdb:26962942", "bsdb:26962942-1"): (VIRUS, "Feces"),
    ("bsdb:26962942", "bsdb:26962942-3"): (VIRUS, "Feces"),
    # One study with a comparison in stool and one outside it.
    ("s1", "e1"): ("condition alpha", "Feces"),
    ("s1", "e2"): ("condition alpha", "Saliva"),
    ("s2", "e1"): ("condition beta", "Feces"),
    # No recorded condition.
    ("s3", "e1"): ("", "Saliva"),
}
# (lists, studies, recorded conditions) of each region, as the region gate counts them.
TARGETS = {regional.STOOL: (10, 4, 4), "Saliva": (4, 2, 1), MUCOSA: (2, 1, 1)}

# The cases of #2985-#2994. Outside stool: a contrast its stratum leaves out, a
# partly supported experiment, and a condition recorded nowhere else. One body site
# is assigned to three regions, and two forms of a missing label share a study.
EDGES: Comparisons = {
    ("bsdb:24451087", "bsdb:24451087-1"): (HIV, "Feces"),
    ("bsdb:26962942", "bsdb:26962942-3"): (VIRUS, "Saliva"),
    ("bsdb:31078141", "bsdb:31078141-1"): (HIV, "Saliva"),
    ("s1", "e1"): ("condition gamma", "Saliva"),
    ("s1", "e2"): ("condition gamma", "Saliva"),
    ("s2", "e1"): (" ", "Saliva"),
    ("s2", "e2"): ("", "Feces"),
}
# A condition whose only comparison is out of scope at every site, and a population
# without stool (#2995, #2997).
OUT_OF_SCOPE: Comparisons = {
    ("bsdb:39044127", "bsdb:39044127-1"): (SUBTYPE, "Saliva"),
    ("s1", "e1"): ("condition alpha", "Feces"),
}
OUT_OF_SCOPE_TARGETS = {regional.STOOL: (2, 1, 1), "Saliva": (2, 1, 1)}
NO_STOOL: Comparisons = {("s1", "e1"): ("condition alpha", "Saliva")}
EDGE_OVERRIDES = {("s1", "e2"): ("Saliva", MUCOSA), ("s2", "e1"): ("Saliva", TONGUE)}
EDGE_TARGETS = {
    regional.STOOL: (4, 2, 1),
    "Saliva": (6, 3, 3),
    MUCOSA: (2, 1, 1),
    TONGUE: (2, 1, 0),
}


def _population(comparisons: Comparisons | None = None) -> Baseline:
    chosen = COMPARISONS if comparisons is None else comparisons
    index = pd.MultiIndex.from_tuples(list(chosen), names=["study_id", "experiment_id"])
    inputs = BoundInputs(
        traits=("t",),
        labels={"t": "t"},
        profiles=pd.DataFrame(),
        screen_profiles=(),
        body_sites={pair: site for pair, (_condition, site) in chosen.items()},
        conditions=pd.DataFrame(
            {"condition": [condition for condition, _site in chosen.values()]}, index=index
        ),
        reported={},
        matrix={},
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    return Baseline(inputs=inputs, pairs=pd.DataFrame({"t": 0.0}, index=index))


def _site_populations(comparisons: Comparisons) -> dict[str, frozenset[PairKey]]:
    whole = frozenset(comparisons)
    feces = frozenset(pair for pair, (_condition, site) in comparisons.items() if site == "Feces")
    return {ledger.ALL_SITES: whole, ledger.FECES: feces, ledger.OTHER: whole - feces}


@pytest.fixture
def table(monkeypatch: pytest.MonkeyPatch) -> pd.DataFrame:
    monkeypatch.setattr(regional, "REGION_TARGETS", TARGETS)
    return ledger.build_ledger(_population()).table


@pytest.fixture
def edges(monkeypatch: pytest.MonkeyPatch) -> RunOutput:
    monkeypatch.setattr(regional, "REGION_TARGETS", EDGE_TARGETS)
    for pair, override in EDGE_OVERRIDES.items():
        monkeypatch.setitem(REGION_OVERRIDES, pair, override)
    return ledger.build_ledger(_population(EDGES))


def _records(frame: pd.DataFrame) -> list[dict[str, Any]]:
    return [dict(zip(frame.columns, row, strict=True)) for row in frame.to_numpy().tolist()]


def _counts(table: pd.DataFrame, level: str, **labels: str) -> dict[str, tuple[int, int, int]]:
    """(studies, comparisons, lists) of the selected rows, by population."""
    rows = table[table.level == level]
    for column, value in labels.items():
        rows = rows[rows[column] == value]
    assert not rows.population.duplicated().any()
    return {
        str(row["population"]): (int(row["studies"]), int(row["comparisons"]), int(row["lists"]))
        for row in _records(rows)
    }


def test_the_populations_rely_on_the_audited_scopes() -> None:
    audit = read_audit()
    recorded = {**COMPARISONS, **EDGES, **OUT_OF_SCOPE}
    scopes = {
        experiment: audit.loc[experiment, "scope"]
        for _study, experiment in recorded
        if experiment in audit.index
    }
    assert scopes == {
        "bsdb:24451087-1": HIV_VS_CONTROL,
        "bsdb:24399150-1": HIV_VS_CONTROL,
        "bsdb:26962942-1": HIV_VS_CONTROL,
        "bsdb:26962942-3": WITHIN_HIV,
        "bsdb:31078141-1": MIXED_SUPPORT,
        "bsdb:39044127-1": WITHIN_HIV,
    }
    for (_study, experiment), (condition, _site) in recorded.items():
        if experiment in audit.index:
            assert audit.loc[experiment, "condition"] == condition


def test_the_ledger_is_opt_in() -> None:
    assert ledger.NAME in EXTRA_NAMES
    assert stage.selected_runs([ledger.NAME]) == [ledger.NAME]
    assert ledger.NAME not in stage.selected_runs(None)


def test_whole_population_by_site(table: pd.DataFrame) -> None:
    assert list(table.columns) == ledger.COLUMNS
    assert set(table.run) == {ledger.NAME}
    assert set(table.level) == set(ledger.LEVELS)
    assert _counts(table, ledger.LEVEL_WHOLE) == {
        ledger.ALL_SITES: (6, 8, 16),
        ledger.FECES: (4, 5, 10),
        # s1 has a comparison on each side, so the two strata share a study.
        ledger.OTHER: (3, 3, 6),
    }
    assert (table.lists == ledger.LISTS_PER_COMPARISON * table.comparisons).all()


def test_a_condition_counts_what_is_recorded_and_what_its_stratum_keeps(
    table: pd.DataFrame,
) -> None:
    recorded = _counts(
        table, ledger.LEVEL_CONDITION, harmonized_condition=HIV, counting=ledger.RECORDED
    )
    stratum = _counts(
        table, ledger.LEVEL_CONDITION, harmonized_condition=HIV, counting=ledger.STRATUM
    )
    # Two recorded labels join; the within-HIV comparison stays out of the stratum only.
    assert recorded == {
        ledger.ALL_SITES: (3, 4, 8),
        ledger.FECES: (2, 3, 6),
        ledger.OTHER: (1, 1, 2),
    }
    assert stratum == {
        ledger.ALL_SITES: (3, 3, 6),
        ledger.FECES: (2, 2, 4),
        ledger.OTHER: (1, 1, 2),
    }
    alpha = {
        counting: _counts(
            table, ledger.LEVEL_CONDITION, harmonized_condition="condition alpha", counting=counting
        )
        for counting in (ledger.RECORDED, ledger.STRATUM)
    }
    assert alpha[ledger.RECORDED] == alpha[ledger.STRATUM]
    assert alpha[ledger.RECORDED][ledger.ALL_SITES] == (1, 2, 4)
    # A condition is listed only in the populations where it is recorded.
    beta = _counts(
        table,
        ledger.LEVEL_CONDITION,
        harmonized_condition="condition beta",
        counting=ledger.RECORDED,
    )
    assert set(beta) == {ledger.ALL_SITES, ledger.FECES}
    # A comparison without a recorded condition belongs to no condition.
    assert "" not in set(table[table.level == ledger.LEVEL_CONDITION].harmonized_condition)


def test_the_crosswalk_names_the_relation_and_scope_of_each_recorded_label(
    table: pd.DataFrame,
) -> None:
    rows = table[(table.level == ledger.LEVEL_RECORDED) & (table.population == ledger.ALL_SITES)]
    crosswalk = {
        (row["recorded_condition"], row["contrast_scope"]): (
            row["harmonized_condition"],
            row["relation"],
            int(row["comparisons"]),
        )
        for row in _records(rows)
    }
    cells = {
        (HIV, HIV_VS_CONTROL): (HIV, "canonical", 2),
        (VIRUS, HIV_VS_CONTROL): (HIV, "synonym", 1),
        (VIRUS, WITHIN_HIV): (HIV, "synonym", 1),
        ("condition alpha", ""): ("condition alpha", ledger.UNALIASED, 2),
        ("condition beta", ""): ("condition beta", ledger.UNALIASED, 1),
        ("", ""): ("", ledger.NOT_RECORDED, 1),
    }
    joined = {
        (HIV, ledger.ALL_SCOPES): (HIV, "canonical", 2),
        (VIRUS, ledger.ALL_SCOPES): (HIV, "synonym", 2),
        ("condition alpha", ledger.ALL_SCOPES): ("condition alpha", ledger.UNALIASED, 2),
        ("condition beta", ledger.ALL_SCOPES): ("condition beta", ledger.UNALIASED, 1),
        ("", ledger.ALL_SCOPES): ("", ledger.NOT_RECORDED, 1),
    }
    assert crosswalk == {**cells, **joined}
    # Each population is covered once by the labels, and once by their scope cells.
    level = table[table.level == ledger.LEVEL_RECORDED]
    for population, (_studies, comparisons, _lists) in _counts(table, ledger.LEVEL_WHOLE).items():
        rows = level[level.population == population]
        whole = rows.contrast_scope == ledger.ALL_SCOPES
        assert rows[whole].comparisons.sum() == rows[~whole].comparisons.sum() == comparisons


def test_a_label_recorded_under_two_scopes_has_one_row_that_joins_them(
    table: pd.DataFrame,
) -> None:
    # One study has a comparison in each scope of the label: its scope rows count the
    # study twice, and only the joined row gives the studies of the label (#2985).
    by_scope = [
        _counts(table, ledger.LEVEL_RECORDED, recorded_condition=VIRUS, contrast_scope=scope)
        for scope in (HIV_VS_CONTROL, WITHIN_HIV)
    ]
    assert [counts[ledger.ALL_SITES] for counts in by_scope] == [(1, 1, 2), (1, 1, 2)]
    assert _counts(
        table, ledger.LEVEL_RECORDED, recorded_condition=VIRUS, contrast_scope=ledger.ALL_SCOPES
    ) == {ledger.ALL_SITES: (1, 2, 4), ledger.FECES: (1, 2, 4)}


def test_body_sites_map_to_regions_and_site_strata(table: pd.DataFrame) -> None:
    sites = table[table.level == ledger.LEVEL_BODY_SITE]
    expected = {
        ("Feces", regional.STOOL): {ledger.ALL_SITES: (4, 5), ledger.FECES: (4, 5)},
        ("Saliva", "Saliva"): {ledger.ALL_SITES: (2, 2), ledger.OTHER: (2, 2)},
        ("Colonic mucosa", MUCOSA): {ledger.ALL_SITES: (1, 1), ledger.OTHER: (1, 1)},
    }
    by_region: dict[tuple[str, str], dict[str, tuple[int, int]]] = {}
    for row in _records(sites):
        by_region.setdefault((row["body_site"], row["region"]), {})[row["population"]] = (
            int(row["studies"]),
            int(row["comparisons"]),
        )
    # A body site in one region has the same counts in its joined row.
    assert by_region == {
        **expected,
        **{(site, ledger.ALL_REGIONS): counts for (site, _region), counts in expected.items()},
    }
    regions = table[table.level == ledger.LEVEL_REGION]
    everywhere = regions[regions.population == ledger.ALL_SITES]
    assert {
        row["region"]: (int(row["lists"]), int(row["studies"])) for row in _records(everywhere)
    } == {name: target[:2] for name, target in TARGETS.items()}
    assert set(regions[regions.population == ledger.FECES].region) == {regional.STOOL}
    assert set(regions[regions.population == ledger.OTHER].region) == {"Saliva", MUCOSA}


def test_run_counts_and_populations(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", TARGETS)
    result = ledger.build_ledger(_population())
    assert result.counts == {
        "harmonized_conditions": 3,
        "recorded_conditions": 4,
        "aliased_recorded_conditions": 2,
        "comparisons_without_recorded_condition": 1,
        # The within-HIV comparison and the one without a recorded condition.
        "comparisons_outside_condition_strata": 2,
        "body_sites": 3,
        "body_sites_in_several_regions": 0,
        "regions": 3,
    }
    assert [
        (entry["population"], entry["comparisons"], entry["studies"], entry["comparisons_left_out"])
        for entry in result.populations
    ] == [(ledger.ALL_SITES, 8, 6, 0), (ledger.FECES, 5, 4, 3), (ledger.OTHER, 3, 3, 5)]


def test_a_stratum_leaves_out_contrasts_at_every_site(edges: RunOutput) -> None:
    table = edges.table
    hiv = {
        counting: _counts(
            table, ledger.LEVEL_CONDITION, harmonized_condition=HIV, counting=counting
        )
        for counting in (ledger.RECORDED, ledger.STRATUM)
    }
    assert hiv[ledger.RECORDED] == {
        ledger.ALL_SITES: (3, 3, 6),
        ledger.FECES: (1, 1, 2),
        ledger.OTHER: (2, 2, 4),
    }
    # Outside stool the condition is recorded twice, within HIV and with partial support.
    # The paired stratum keeps neither, so its row there is zero.
    assert hiv[ledger.STRATUM] == {
        ledger.ALL_SITES: (1, 1, 2),
        ledger.FECES: (1, 1, 2),
        ledger.OTHER: (0, 0, 0),
    }
    scopes = table[
        (table.level == ledger.LEVEL_RECORDED)
        & (table.population == ledger.OTHER)
        & (table.harmonized_condition == HIV)
        & (table.contrast_scope != ledger.ALL_SCOPES)
    ]
    assert {(row["recorded_condition"], row["contrast_scope"]) for row in _records(scopes)} == {
        (VIRUS, WITHIN_HIV),
        (HIV, MIXED_SUPPORT),
    }
    # A condition recorded only outside stool has no stool row.
    gamma = {
        counting: _counts(
            table, ledger.LEVEL_CONDITION, harmonized_condition="condition gamma", counting=counting
        )
        for counting in (ledger.RECORDED, ledger.STRATUM)
    }
    assert (
        gamma[ledger.RECORDED]
        == gamma[ledger.STRATUM]
        == {ledger.ALL_SITES: (1, 2, 4), ledger.OTHER: (1, 2, 4)}
    )


def test_every_form_of_a_missing_label_is_one_group(edges: RunOutput) -> None:
    table = edges.table
    missing = table[
        (table.level == ledger.LEVEL_RECORDED) & (table.relation == ledger.NOT_RECORDED)
    ]
    assert set(missing.recorded_condition) == set(missing.harmonized_condition) == {""}
    for scope in ("", ledger.ALL_SCOPES):
        # The study with a blank label in stool and a whitespace label in saliva counts once.
        assert _counts(
            table, ledger.LEVEL_RECORDED, relation=ledger.NOT_RECORDED, contrast_scope=scope
        ) == {ledger.ALL_SITES: (1, 2, 4), ledger.FECES: (1, 1, 2), ledger.OTHER: (1, 1, 2)}
    assert edges.counts["comparisons_without_recorded_condition"] == 2
    assert edges.counts["recorded_conditions"] == 3
    assert edges.counts["harmonized_conditions"] == 2


def test_a_body_site_in_several_regions_is_one_body_site(edges: RunOutput) -> None:
    table = edges.table
    saliva = table[(table.level == ledger.LEVEL_BODY_SITE) & (table.body_site == "Saliva")]
    assert {
        (row["region"], row["population"]): (int(row["studies"]), int(row["comparisons"]))
        for row in _records(saliva)
    } == {
        ("Saliva", ledger.ALL_SITES): (3, 3),
        ("Saliva", ledger.OTHER): (3, 3),
        (MUCOSA, ledger.ALL_SITES): (1, 1),
        (MUCOSA, ledger.OTHER): (1, 1),
        (TONGUE, ledger.ALL_SITES): (1, 1),
        (TONGUE, ledger.OTHER): (1, 1),
        # s1 has saliva comparisons in two regions and counts once in the joined row.
        (ledger.ALL_REGIONS, ledger.ALL_SITES): (4, 5),
        (ledger.ALL_REGIONS, ledger.OTHER): (4, 5),
    }
    assert edges.counts["body_sites"] == 2
    assert edges.counts["body_sites_in_several_regions"] == 1
    assert edges.counts["regions"] == 4
    assert edges.counts["comparisons_outside_condition_strata"] == 4


def test_a_condition_with_every_comparison_out_of_scope_has_an_empty_stratum(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", OUT_OF_SCOPE_TARGETS)
    result = ledger.build_ledger(_population(OUT_OF_SCOPE))
    table = result.table
    counts = {
        counting: _counts(
            table, ledger.LEVEL_CONDITION, harmonized_condition=HIV, counting=counting
        )
        for counting in (ledger.RECORDED, ledger.STRATUM)
    }
    assert counts == {
        ledger.RECORDED: {ledger.ALL_SITES: (1, 1, 2), ledger.OTHER: (1, 1, 2)},
        ledger.STRATUM: {ledger.ALL_SITES: (0, 0, 0), ledger.OTHER: (0, 0, 0)},
    }
    label = table[(table.level == ledger.LEVEL_RECORDED) & (table.recorded_condition == SUBTYPE)]
    assert set(label.relation) == {"subtype"}
    assert set(label.harmonized_condition) == {HIV}
    assert set(label.contrast_scope) == {WITHIN_HIV, ledger.ALL_SCOPES}
    assert result.counts["comparisons_outside_condition_strata"] == 1
    assert result.counts["harmonized_conditions"] == 2


def test_a_population_without_stool_is_counted(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", {"Saliva": (2, 1, 1)})
    table = ledger.build_ledger(_population(NO_STOOL)).table
    assert _counts(table, ledger.LEVEL_WHOLE) == {
        ledger.ALL_SITES: (1, 1, 2),
        ledger.FECES: (0, 0, 0),
        ledger.OTHER: (1, 1, 2),
    }
    # The empty stool population has its whole row and no other.
    assert set(table[table.population == ledger.FECES].level) == {ledger.LEVEL_WHOLE}


def test_refuses_a_population_whose_regions_differ_from_the_release(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", {**TARGETS, "Saliva": (4, 3, 1)})
    with pytest.raises(GateMismatch, match="Region population differs"):
        ledger.build_ledger(_population())


def test_refuses_a_stool_region_that_is_not_the_stool_site(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A stool comparison assigned to another region leaves every region gate satisfied.
    monkeypatch.setattr(
        regional, "REGION_TARGETS", {**TARGETS, regional.STOOL: (8, 3, 3), MUCOSA: (4, 2, 2)}
    )
    monkeypatch.setitem(REGION_OVERRIDES, ("s2", "e1"), ("Feces", MUCOSA))
    with pytest.raises(GateMismatch, match="stool region differs"):
        ledger.build_ledger(_population())


def test_refuses_condition_groups_that_differ_from_the_condition_runs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", TARGETS)
    used = stool_conditions(_population())
    for changed in (
        dataclasses.replace(used, named={**used.named, HIV: frozenset()}),
        dataclasses.replace(used, strata={**used.strata, HIV: used.named[HIV]}),
        dataclasses.replace(used, feces=frozenset()),
    ):
        monkeypatch.setattr(ledger, "stool_conditions", lambda _base, changed=changed: changed)
        with pytest.raises(GateMismatch, match="Ledger conditions differ"):
            ledger.build_ledger(_population())


def test_refuses_a_stratum_that_keeps_another_contrast_outside_stool(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", EDGE_TARGETS)
    for pair, override in EDGE_OVERRIDES.items():
        monkeypatch.setitem(REGION_OVERRIDES, pair, override)

    def every_contrast(frame: pd.DataFrame, *, unit: Any) -> pd.DataFrame:
        return condition_strata(frame, all_contrasts=True, unit=unit)

    # The stool strata are unchanged, so only the scopes of the other sites can refuse.
    monkeypatch.setattr(ledger, "condition_strata", every_contrast)
    with pytest.raises(GateMismatch, match="audited contrast scopes"):
        ledger.build_ledger(_population(EDGES))


def _changed(table: pd.DataFrame, rows: pd.Series, **values: Any) -> pd.DataFrame:
    result = table.copy()
    assert rows.any()
    for column, value in values.items():
        result.loc[rows, column] = value
    return result


def _with(table: pd.DataFrame, like: pd.Series, **values: Any) -> pd.DataFrame:
    """The table with one more row: a copy of the selected row with the given values."""
    assert like.sum() == 1
    return pd.concat([table, table[like].assign(**values)], ignore_index=True)


def _table_refusals(table: pd.DataFrame) -> list[tuple[str, pd.DataFrame]]:
    """Tables that each break one rule of the written rows, with the refusal expected."""
    level, population = table.level, table.population
    label, scope = table.recorded_condition, table.contrast_scope
    everywhere, feces, other = (
        population == name for name in (ledger.ALL_SITES, ledger.FECES, ledger.OTHER)
    )
    whole = level == ledger.LEVEL_WHOLE
    recorded = level == ledger.LEVEL_RECORDED
    site = level == ledger.LEVEL_BODY_SITE
    region = level == ledger.LEVEL_REGION
    condition = level == ledger.LEVEL_CONDITION
    cell = site & (table.region != ledger.ALL_REGIONS)
    alpha = recorded & (label == "condition alpha")
    beta = recorded & (label == "condition beta")
    saliva, mucosa = table.body_site == "Saliva", table.body_site == "Colonic mucosa"
    hiv_stratum = condition & (table.harmonized_condition == HIV) & (table.counting == "stratum")
    beta_recorded = (
        condition
        & (table.harmonized_condition == "condition beta")
        & (table.counting == "recorded")
    )

    def moved(first: pd.Series, second: pd.Series) -> pd.DataFrame:
        """Two comparisons of the first row and one of the second become one and two."""
        result = _changed(table, first, studies=1, comparisons=1, lists=2)
        return _changed(result, second, studies=1, comparisons=2, lists=4)

    counts = "unknown label or inconsistent counts"
    key = "repeat a key or fill another label"
    return [
        (counts, _changed(table, region, lists=3)),
        (counts, _changed(table, alpha & everywhere & (scope == ""), studies=3)),
        (counts, _changed(table, alpha & everywhere & (scope == ""), studies=0)),
        (counts, _changed(table, alpha & everywhere & (scope == ""), studies=-1)),
        (counts, _with(table, whole & feces, level="bogus")),
        (counts, _with(table, whole & feces, population="bogus")),
        (counts, _with(table, whole & feces, run="bogus")),
        (key, pd.concat([table, table.head(1)], ignore_index=True)),
        (key, _with(table, alpha & everywhere & (scope == ""), relation="synonym")),
        (key, _changed(table, region & feces, counting=ledger.RECORDED)),
        ("unknown counting", _changed(table, hiv_stratum & feces, counting="bogus")),
        (
            "row without a comparison",
            _with(table, cell & other & saliva, region=MUCOSA, studies=0, comparisons=0, lists=0),
        ),
        (
            "more than one harmonized condition or relation",
            _changed(table, alpha & (scope == ""), relation="synonym"),
        ),
        ("no whole row that equals the population feces", table[~(whole & feces)]),
        (
            "no whole row that equals the population other",
            _changed(table, whole & other, comparisons=2, lists=4, studies=2),
        ),
        (
            "no whole row that equals the population other",
            _changed(table, whole & other, studies=2),
        ),
        (
            "of recorded labels do not add up to the population all_sites",
            table[~(beta & everywhere & (scope == ledger.ALL_SCOPES))],
        ),
        (
            "recorded labels by contrast scope do not add up",
            table[~(recorded & (scope == WITHIN_HIV))],
        ),
        ("of body sites do not add up to the population other", table[~(site & other & ~cell)]),
        ("body sites by region do not add up to the population other", table[~(cell & other)]),
        ("regions do not add up to the population feces", table[~(region & feces)]),
        (
            "levels disagree in the population all_sites",
            moved(alpha & everywhere & (scope == ""), beta & everywhere & (scope == "")),
        ),
        (
            "levels disagree in the population all_sites",
            moved(cell & everywhere & saliva, cell & everywhere & mucosa),
        ),
        (
            "levels disagree in the population all_sites",
            moved(
                region & everywhere & (table.region == "Saliva"),
                region & everywhere & (table.region == MUCOSA),
            ),
        ),
        (
            "recorded condition rows disagree",
            _changed(table, beta_recorded & everywhere, comparisons=2, lists=4),
        ),
        (
            "stratum condition rows disagree",
            _changed(table, hiv_stratum & feces, comparisons=3, lists=6),
        ),
        # Each population adds up, and the two site strata no longer add up to all sites.
        (
            "not the sum of the stool and other sites",
            moved(
                (site | region) & other & saliva_rows(table),
                (site | region) & other & ~saliva_rows(table),
            ),
        ),
    ]


def saliva_rows(table: pd.DataFrame) -> pd.Series:
    """Rows of the saliva body site and of the saliva region."""
    return (table.body_site == "Saliva") | (
        (table.level == ledger.LEVEL_REGION) & (table.region == "Saliva")
    )


def test_refuses_written_rows_that_disagree(table: pd.DataFrame) -> None:
    populations = _site_populations(COMPARISONS)
    ledger.check_table(table, populations)
    refusals = _table_refusals(table)
    assert len(refusals) == 27
    for message, changed in refusals:
        with pytest.raises(GateMismatch, match=message):
            ledger.check_table(changed, populations)
    with pytest.raises(GateMismatch, match="not the declared ones"):
        ledger.check_table(table, {ledger.ALL_SITES: populations[ledger.ALL_SITES]})


def test_the_ledger_checks_the_rows_it_writes(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", TARGETS)
    row = ledger._row

    def one_more(level: str, population: str, pairs: Any, **labels: str) -> dict[str, Any]:
        result = row(level, population, pairs, **labels)
        if level == ledger.LEVEL_REGION and labels["region"] == "Saliva":
            result.update(comparisons=result["comparisons"] + 1, lists=result["lists"] + 2)
        return result

    monkeypatch.setattr(ledger, "_row", one_more)
    with pytest.raises(GateMismatch, match="regions do not add up to the population all_sites"):
        ledger.build_ledger(_population())


@pytest.mark.parametrize(
    ("level", "cell"),
    [
        (ledger.LEVEL_RECORDED, ("condition beta", "condition beta", "")),
        (ledger.LEVEL_BODY_SITE, ("Saliva", "Saliva")),
    ],
)
def test_the_ledger_checks_that_each_level_covers_the_population(
    monkeypatch: pytest.MonkeyPatch, level: str, cell: tuple[str, ...]
) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", TARGETS)
    groups = ledger._groups

    def without_the_cell(frame: pd.DataFrame, columns: list[str]) -> dict[tuple[str, ...], Any]:
        cells = groups(frame, columns)
        cells.pop(cell, None)
        return cells

    ledger.build_ledger(_population())
    monkeypatch.setattr(ledger, "_groups", without_the_cell)
    with pytest.raises(GateMismatch, match=f"level {level} does not cover"):
        ledger.build_ledger(_population())


def test_refuses_a_level_that_misses_or_repeats_a_comparison() -> None:
    whole = frozenset({("s1", "e1"), ("s2", "e1")})
    ledger._check_cover("level", [frozenset({("s1", "e1")}), frozenset({("s2", "e1")})], whole)
    for cells in (
        [frozenset({("s1", "e1")})],
        [whole, frozenset({("s1", "e1")})],
        [whole | {("s3", "e1")}],
    ):
        with pytest.raises(GateMismatch, match="exactly once"):
            ledger._check_cover("level", cells, whole)


def test_refuses_an_alias_table_without_a_declared_relation_for_every_label(
    tmp_path: Path,
) -> None:
    aliases = pd.read_csv(ALIASES_PATH, sep="\t", dtype=str, keep_default_na=False)
    relations = ledger.read_relations()
    assert relations == dict(zip(aliases["condition"], aliases["relation"], strict=True))
    assert set(relations.values()) == set(ledger.RELATIONS)
    assert relations[HIV] == ledger.CANONICAL
    path = tmp_path / "condition_aliases.tsv"
    canonical = aliases["relation"] == ledger.CANONICAL
    refused = {
        "no declared relation: ''": aliases.assign(relation=""),
        # The ledger's own values for labels outside the table are not relations.
        "no declared relation: 'unaliased'": aliases.assign(
            relation=aliases["relation"].where(canonical, ledger.UNALIASED)
        ),
        "no declared relation: 'not_recorded'": aliases.assign(
            relation=aliases["relation"].where(canonical, ledger.NOT_RECORDED)
        ),
        "Only the harmonized name is canonical": aliases.assign(relation=ledger.CANONICAL),
        "Only the harmonized name is canonical: 'HIV infection'": aliases.assign(
            relation="synonym"
        ),
    }
    for message, changed in refused.items():
        changed.to_csv(path, sep="\t", index=False)
        with pytest.raises(GateMismatch, match=message):
            ledger.read_relations(path)
    pd.concat([aliases, aliases.tail(1)]).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="lists a condition label twice"):
        ledger.read_relations(path)
