"""Oxygen annotations traced to their records, panels and site differences (#2980)."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

from mtp.sensitivity_runs import oxygen, oxygen_sources, stage
from mtp.sensitivity_runs.contrasts import population_contrasts
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs, list_counts, profile_frame
from mtp.sensitivity_runs.runs import RunOutput

GROUPS = oxygen.read_groups()
AEROBIC, ANAEROBIC, OBLIGATE = "METPO:1000602", "METPO:1000603", "METPO:1000607"
OTHER = "t:other"
TRAITS = (*(trait for group in GROUPS.values() for trait in group), OTHER)
HEADER = (
    "id\tsubject\tpredicate\tobject\trelation\tagent_type\tagent_type\t"
    "knowledge_level\tknowledge_source\tmeta\tprimary_knowledge_source"
)
# Genus 10 holds species 11 and 12, genus 20 holds species 21; both are in phylum 1.
SUBCLASS = (
    ("NCBITaxon:10", "NCBITaxon:1"),
    ("NCBITaxon:20", "NCBITaxon:1"),
    ("NCBITaxon:11", "NCBITaxon:10"),
    ("NCBITaxon:12", "NCBITaxon:10"),
    ("NCBITaxon:21", "NCBITaxon:20"),
    ("kgmicrobe.strain:a", "NCBITaxon:11"),
    ("kgmicrobe.strain:b", "NCBITaxon:11"),
)
PHENOTYPES = (
    ("NCBITaxon:11", ANAEROBIC, "infores:madin_etal"),
    ("kgmicrobe.strain:a", ANAEROBIC, "infores:bacdive"),
    ("kgmicrobe.strain:b", OBLIGATE, "infores:bacdive"),
    ("NCBITaxon:12", "METPO:1000605", "infores:madin_etal"),
    ("NCBITaxon:21", oxygen.FAC, ""),
    ("kgmicrobe.strain:unlinked", oxygen.FAC, "infores:bacdive"),
)
# Expected annotated taxa: 10 has 11 (anaerobic, obligate) and 12 (facultative); 20 has 21.
CELLS = {
    "NCBITaxon:1": {ANAEROBIC: 1, OBLIGATE: 1, oxygen.FAC: 2},
    "NCBITaxon:10": {ANAEROBIC: 1, OBLIGATE: 1, oxygen.FAC: 1, OTHER: 3},
    "NCBITaxon:20": {oxygen.FAC: 1, OTHER: 2},
    "NCBITaxon:30": {OTHER: 1},
}
DECLARED = oxygen_sources.Declaration(
    {"NCBITaxon:10": "Ten", "NCBITaxon:30": "Thirty"}, (oxygen.FAC, OTHER), 1
)
NAMES = {
    "NCBITaxon:1": "One",
    "NCBITaxon:10": "Ten",
    "NCBITaxon:20": "Twenty",
    "NCBITaxon:30": "Thirty",
}


def _edges(path: Path) -> Path:
    lines = [HEADER]
    lines.extend(
        f"s{i}\t{a}\tbiolink:subclass_of\t{b}\t\t\t\t\t\t\t" for i, (a, b) in enumerate(SUBCLASS)
    )
    lines.extend(
        f"p{i}\t{subject}\tbiolink:has_phenotype\t{trait}\t\t\t\t\tGraph\t\t{source}"
        for i, (subject, trait, source) in enumerate(PHENOTYPES)
    )
    target = path / "edges.tsv"
    target.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return target


def _matrix(cells: Mapping[str, Mapping[str, int]] = CELLS) -> dict[str, Any]:
    return {
        taxon: np.asarray([row.get(trait, 0) for trait in TRAITS], dtype=np.int64)
        for taxon, row in cells.items()
    }


def _baseline() -> Baseline:
    # Study s0 has a stool and a saliva comparison and must not enter the site contrast.
    lists: dict[tuple[str, str, str], dict[str, str]] = {}
    sites: dict[tuple[str, str], str] = {}
    taxa = ("NCBITaxon:1", "NCBITaxon:10", "NCBITaxon:20", "NCBITaxon:30")
    layout = [("s0", "Feces"), ("s0", "Saliva")]
    layout += [(f"s{i}", "Feces" if i < 5 else "Saliva") for i in range(1, 9)]
    for number, (study, site) in enumerate(layout):
        pair = (study, f"e{number}")
        sites[pair] = site
        lists[(*pair, "inc")] = {taxa[number % 4]: "genus", taxa[3]: "genus"}
        lists[(*pair, "dec")] = {taxa[(number // 2) % 3]: "genus"}
    keys = list(lists)
    counts = list_counts(lists, _matrix(), TRAITS)
    profiles = profile_frame(counts, keys, TRAITS)
    inputs = BoundInputs(
        traits=TRAITS,
        labels={trait: f"label {trait}" for trait in TRAITS},
        profiles=profiles,
        screen_profiles=(),
        body_sites=sites,
        conditions=pd.DataFrame(),
        reported=lists,
        matrix=_matrix(),
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    return Baseline(inputs, population_contrasts(profiles, TRAITS))


def _run(path: Path, base: Baseline) -> RunOutput:
    return oxygen_sources.build_oxygen_sources(
        base, edges=_edges(path), names=NAMES, groups=GROUPS, declared=DECLARED
    )


@pytest.fixture(name="table")
def _table(tmp_path: Path) -> pd.DataFrame:
    return _run(tmp_path, _baseline()).table


def test_the_run_is_opt_in_and_its_declaration_is_readable() -> None:
    assert stage.selected_runs([oxygen_sources.NAME]) == [oxygen_sources.NAME]
    assert oxygen_sources.NAME not in stage.selected_runs(None)
    declared = oxygen_sources.read_declaration()
    assert oxygen.FAC in declared.traits
    assert len(declared.genera) == 11


@pytest.mark.parametrize(
    "change",
    [
        {"top_facultative_taxa_per_direction": 0},
        {"top_facultative_taxa_per_direction": True},
        {"panel_genera": {}},
        {"panel_traits": [OTHER]},
        {"panel_traits": [oxygen.FAC, oxygen.FAC]},
    ],
)
def test_refuses_an_incomplete_declaration(
    change: dict[str, object], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw = json.loads(oxygen_sources.DECLARATION_PATH.read_text(encoding="utf-8")) | change
    path = tmp_path / "declaration.json"
    path.write_text(json.dumps(raw), encoding="utf-8")
    monkeypatch.setattr(oxygen_sources, "DECLARATION_PATH", path)
    with pytest.raises(ValueError, match=r"positive whole number|distinct traits"):
        oxygen_sources.read_declaration()


def _cells(table: pd.DataFrame, kind: str) -> dict[tuple[str, str], dict[str, Any]]:
    """The rows of one kind by taxon and trait."""
    rows: list[dict[str, Any]] = [
        {str(key): value for key, value in row.items()}
        for row in table[table["row_kind"] == kind].to_dict("records")
    ]
    cells = {(str(row["taxon_id"]), str(row["trait"])): row for row in rows}
    assert len(cells) == len(rows)
    return cells


def test_the_trace_adds_up_to_every_released_cell(table: pd.DataFrame, tmp_path: Path) -> None:
    cells = _cells(table, "oxygen_class")
    assert len(cells) == 3 * 9
    for (taxon, trait), row in cells.items():
        assert row["annotated_taxa"] == row["released_count"] == CELLS[taxon].get(trait, 0)
    evidence = oxygen_sources.read_evidence(_edges(tmp_path), GROUPS)
    changed = _matrix(CELLS | {"NCBITaxon:20": {oxygen.FAC: 2}})
    with pytest.raises(GateMismatch, match="NCBITaxon:20"):
        oxygen_sources.check_evidence(evidence, changed, TRAITS, GROUPS)


def test_each_class_names_its_records_and_sources(table: pd.DataFrame) -> None:
    cells = _cells(table, "oxygen_class")
    # The strain and its species carry one annotation of the genus from two records.
    anaerobic = cells["NCBITaxon:10", ANAEROBIC]
    assert anaerobic["annotated_taxa"] == 1
    assert (anaerobic["taxon_records"], anaerobic["strain_records"]) == (1, 1)
    assert anaerobic["sources"] == "infores:bacdive=1;infores:madin_etal=1"
    assert cells["NCBITaxon:10", oxygen.FAC]["sources"] == "infores:madin_etal=1"
    assert cells["NCBITaxon:1", oxygen.FAC]["sources"] == (
        "infores:madin_etal=1;unresolved_source=1"
    )
    evidence = _cells(table[table["trait"] != ANAEROBIC], "evidence")
    row = evidence["NCBITaxon:10", oxygen.FAC]
    assert (row["annotated_taxon"], row["record_id"]) == ("NCBITaxon:12", "NCBITaxon:12")
    assert (row["graph_object"], row["edge_id"]) == ("METPO:1000605", "p3")
    assert "kgmicrobe.strain:unlinked" not in set(table["record_id"])


def test_a_taxon_with_two_oxygen_groups_is_marked(table: pd.DataFrame) -> None:
    cells = _cells(table, "oxygen_class")
    ten = [row for (taxon, _), row in cells.items() if taxon == "NCBITaxon:10"]
    assert all(row["conflict"] for row in ten)
    assert {(row["majority_group"], row["oxygen_groups"]) for row in ten} == {("anaerobic", 2)}
    assert cells["NCBITaxon:10", oxygen.FAC]["group_share"] == pytest.approx(1 / 3)
    assert cells["NCBITaxon:10", ANAEROBIC]["group_share"] == pytest.approx(2 / 3)
    assert not cells["NCBITaxon:10", oxygen.FAC]["in_majority_group"]
    empty = cells["NCBITaxon:30", oxygen.FAC]
    assert (empty["conflict"], empty["majority_group"]) == (False, "none")
    assert cells["NCBITaxon:1", oxygen.FAC]["majority_group"] == "tie"


def test_taxa_are_chosen_by_the_facultative_count_they_supply(table: pd.DataFrame) -> None:
    chosen = {
        taxon: row["selected_as"] for (taxon, _), row in _cells(table, "oxygen_class").items()
    }
    # Stool lists name taxon 1 most often in both directions and it has the largest count.
    assert chosen["NCBITaxon:1"] == "increased_1;decreased_1"
    assert chosen["NCBITaxon:30"] == "panel"
    assert "NCBITaxon:20" not in chosen


def test_the_second_panel_drops_only_minority_oxygen_groups(table: pd.DataFrame) -> None:
    panel = _cells(table, "panel")
    changed = {key: (row["released_count"], row["majority_count"]) for key, row in panel.items()}
    assert changed == {
        ("NCBITaxon:10", oxygen.FAC): (1, 0),
        ("NCBITaxon:10", OTHER): (3, 3),
        ("NCBITaxon:30", oxygen.FAC): (0, 0),
        ("NCBITaxon:30", OTHER): (1, 1),
    }


def test_the_site_difference_leaves_out_studies_of_both_sites(tmp_path: Path) -> None:
    base = _baseline()
    output = _run(tmp_path, base)
    rows = output.table[output.table["row_kind"] == "site_difference"]
    sizes = {str(rule): len(set(group["trait"])) for rule, group in rows.groupby("rule")}
    assert sizes == dict.fromkeys(oxygen.RULES, len(TRAITS))
    assert set(rows["studies"]) == set(rows["reference_studies"]) == {4}
    assert {p["studies_in_both_strata_left_out"] for p in output.populations} == {1}
    means = base.pairs.groupby(level="study_id").mean()
    stool, other = means.loc[["s1", "s2", "s3", "s4"]], means.loc[["s5", "s6", "s7", "s8"]]
    released = rows[rows["rule"] == "released"]
    assert released["trait"].tolist() == list(TRAITS)
    np.testing.assert_allclose(
        released["mean_difference"].to_numpy(dtype=float),
        (stool.mean() - other.mean()).loc[list(TRAITS)].to_numpy(dtype=float),
    )


def test_refuses_contrasts_that_differ_from_the_release_and_wrong_names(tmp_path: Path) -> None:
    base = _baseline()
    moved = Baseline(base.inputs, base.pairs + 0.01)
    with pytest.raises(GateMismatch, match="released rule"):
        _run(tmp_path, moved)
    with pytest.raises(ValueError, match="another reported name"):
        oxygen_sources.build_oxygen_sources(
            base,
            edges=_edges(tmp_path),
            names=NAMES | {"NCBITaxon:10": "Eleven"},
            groups=GROUPS,
            declared=DECLARED,
        )
