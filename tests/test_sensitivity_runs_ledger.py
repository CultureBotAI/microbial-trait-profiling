"""Counts, crosswalks and refusals of the corpus ledger (#2979)."""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from mtp.condition_harmonization import ALIASES_PATH, HIV_VS_CONTROL, WITHIN_HIV, read_audit
from mtp.sensitivity_runs import ledger, regional, stage
from mtp.sensitivity_runs.conditions import stool_conditions
from mtp.sensitivity_runs.extended import EXTRA_NAMES
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs

HIV = "HIV infection"
VIRUS = "Human immunodeficiency virus"
MUCOSA = "Intestinal & colorectal mucosa"

# (study, experiment) -> (recorded condition, body site). The first four are experiments
# of methods/hiv_contrast_audit.tsv with the condition that audit read; the test below
# checks the scopes this population relies on.
COMPARISONS: dict[tuple[str, str], tuple[str, str]] = {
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
TARGETS = {regional.STOOL: (10, 4, 4), "Saliva": (4, 2, 2), MUCOSA: (2, 1, 1)}


def _population(comparisons: dict[tuple[str, str], tuple[str, str]] | None = None) -> Baseline:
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


@pytest.fixture
def table(monkeypatch: pytest.MonkeyPatch) -> pd.DataFrame:
    monkeypatch.setattr(regional, "REGION_TARGETS", TARGETS)
    return ledger.build_ledger(_population()).table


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


def test_the_population_relies_on_the_audited_scopes() -> None:
    audit = read_audit()
    scopes = {
        experiment: audit.loc[experiment, "scope"]
        for _study, experiment in COMPARISONS
        if experiment in audit.index
    }
    assert scopes == {
        "bsdb:24451087-1": HIV_VS_CONTROL,
        "bsdb:24399150-1": HIV_VS_CONTROL,
        "bsdb:26962942-1": HIV_VS_CONTROL,
        "bsdb:26962942-3": WITHIN_HIV,
    }
    for (_study, experiment), (condition, _site) in COMPARISONS.items():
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
    assert crosswalk == {
        (HIV, HIV_VS_CONTROL): (HIV, "canonical", 2),
        (VIRUS, HIV_VS_CONTROL): (HIV, "synonym", 1),
        (VIRUS, WITHIN_HIV): (HIV, "synonym", 1),
        ("condition alpha", ""): ("condition alpha", ledger.UNALIASED, 2),
        ("condition beta", ""): ("condition beta", ledger.UNALIASED, 1),
        ("", ""): ("", ledger.NOT_RECORDED, 1),
    }
    # Each population is covered once by the recorded labels.
    for population, (_studies, comparisons, _lists) in _counts(table, ledger.LEVEL_WHOLE).items():
        level = table[(table.level == ledger.LEVEL_RECORDED) & (table.population == population)]
        assert level.comparisons.sum() == comparisons


def test_body_sites_map_to_regions_and_site_strata(table: pd.DataFrame) -> None:
    sites = table[table.level == ledger.LEVEL_BODY_SITE]
    assert {
        (row["body_site"], row["region"], row["population"]): (
            int(row["studies"]),
            int(row["comparisons"]),
        )
        for row in _records(sites)
    } == {
        ("Feces", regional.STOOL, ledger.FECES): (4, 5),
        ("Saliva", "Saliva", ledger.OTHER): (2, 2),
        ("Colonic mucosa", MUCOSA, ledger.OTHER): (1, 1),
    }
    regions = table[table.level == ledger.LEVEL_REGION]
    assert set(regions.population) == {ledger.ALL_SITES}
    assert {
        row["region"]: (int(row["lists"]), int(row["studies"])) for row in _records(regions)
    } == {name: target[:2] for name, target in TARGETS.items()}
    assert sites.comparisons.sum() == regions.comparisons.sum() == len(COMPARISONS)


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


def test_refuses_a_population_whose_regions_differ_from_the_release(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(regional, "REGION_TARGETS", {**TARGETS, "Saliva": (4, 3, 2)})
    with pytest.raises(GateMismatch, match="Region population differs"):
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


def test_refuses_an_alias_without_a_declared_relation(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aliases = pd.read_csv(ALIASES_PATH, sep="\t", dtype=str, keep_default_na=False)
    assert set(ledger.read_relations().values()) <= {"canonical", "synonym", "subtype"}
    path = tmp_path / "condition_aliases.tsv"
    aliases.assign(relation="").to_csv(path, sep="\t", index=False)
    monkeypatch.setattr(ledger, "ALIASES_PATH", path)
    with pytest.raises(GateMismatch, match="declared relation"):
        ledger.read_relations()
