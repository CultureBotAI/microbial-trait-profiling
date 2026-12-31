"""Carriers of each trait in stool, and shifts without them (#2983)."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

from mtp.contribution_inputs import Base, Graph
from mtp.sensitivity_runs import carriers, stage
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs, ListKey
from mtp.sensitivity_runs.runs import RunOutput
from mtp.taxon_contributions import reconcile
from mtp.taxon_influence import removal
from mtp.three_test_table.composition import PROFILE_KEYS

TRAITS = ("t:a", "t:b", "t:c")


def taxon(name: str) -> str:
    return f"NCBITaxon:{name}"


# root 1 > families 10 and 20 > genera 11, 12 and 21 > species. 30 has no family.
PARENTS = {
    "10": "1",
    "20": "1",
    "30": "1",
    "11": "10",
    "12": "10",
    "21": "20",
    "111": "11",
    "112": "11",
    "121": "12",
    "211": "21",
    "301": "30",
}
HELD = {
    "111": {"t:a", "t:b"},
    "112": {"t:a"},
    "121": {"t:a", "t:c"},
    "211": {"t:b", "t:c"},
    "21": {"t:b"},
    "301": {"t:a", "t:b", "t:c"},
}
RANKS = dict.fromkeys(("10", "20"), "family") | dict.fromkeys(("11", "12", "21"), "genus")
REPORTED = {
    ("s1", "e1", "inc"): ("10", "211"),
    ("s1", "e1", "dec"): ("20", "111", "301"),
    ("s1", "e2", "inc"): ("11", "301"),
    ("s1", "e2", "dec"): ("20", "12", "30"),
    ("s2", "e1", "inc"): ("1",),
    ("s2", "e1", "dec"): ("21", "11", "301"),
    ("s3", "e1", "inc"): ("12", "20"),
    ("s3", "e1", "dec"): ("10", "30"),
    ("s4", "e1", "inc"): ("111", "112"),
    ("s4", "e1", "dec"): ("20", "99"),
    ("s5", "e1", "inc"): ("30",),
    ("s5", "e1", "dec"): ("1", "211"),
}
SITES = {key[:2]: "Saliva" if key[0] == "s5" else "Feces" for key in REPORTED}
DECLARED = carriers.Declaration(TRAITS, 2, 2, 2, 3, {taxon("99"): (taxon("20"),)})


def _graph() -> Graph:
    return Graph(
        {taxon(k): {taxon(v)} for k, v in PARENTS.items()},
        {taxon(k): set(v) for k, v in HELD.items()},
        {},
        {taxon(k): f"name {k}" for k in ["1", *PARENTS]},
        False,
    )


def _counts(names: tuple[str, ...], graph: Graph) -> dict[str, int]:
    """Each annotated taxon counts once for every reported taxon at or above it."""
    total: Counter[str] = Counter()
    for name in names:
        for source, held in graph.traits.items():
            if taxon(name) in graph.ancestors(source):
                total.update(held)
    return {trait: total[trait] for trait in TRAITS}


def _setup() -> tuple[Baseline, Base, Graph]:
    graph = _graph()
    profiles = {key: _counts(names, graph) for key, names in REPORTED.items()}
    frame = pd.DataFrame.from_records(
        [dict(zip(PROFILE_KEYS, key, strict=True)) | row for key, row in profiles.items()]
    )
    pairs = sorted(SITES)
    inputs = BoundInputs(
        traits=TRAITS,
        labels={trait: trait.upper() for trait in TRAITS},
        profiles=frame,
        screen_profiles=(),
        body_sites=dict(SITES),
        conditions=pd.DataFrame(),
        reported={key: {taxon(n): "" for n in names} for key, names in REPORTED.items()},
        matrix={},
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    index = pd.MultiIndex.from_tuples(pairs, names=["study_id", "experiment_id"])
    baseline = Baseline(inputs, pd.DataFrame(0.0, index=index, columns=list(TRAITS)))
    base = Base(
        list(TRAITS),
        {},
        profiles,
        {},
        {key: {taxon(n): {"x"} for n in names} for key, names in REPORTED.items()},
        {},
        {taxon("99"): "older name"},
        {taxon(k): v for k, v in RANKS.items()},
        [],
    )
    return baseline, base, graph


STOOL = frozenset(pair for pair, site in SITES.items() if site == "Feces")


@pytest.fixture(name="output")
def _output() -> RunOutput:
    return carriers.carrier_output(*_setup(), DECLARED, [])


def _records(table: pd.DataFrame) -> list[dict[str, Any]]:
    return [{str(k): v for k, v in row.items()} for row in table.to_dict("records")]


def _exclusion(
    table: pd.DataFrame, scenario: str, mapping: str = "released"
) -> dict[str, dict[str, Any]]:
    """The rows of one removal by trait."""
    rows = table[(table["scenario"] == scenario) & (table["mapping"] == mapping)]
    found = {str(row["trait"]): row for row in _records(rows)}
    assert sorted(found) == sorted(TRAITS)
    return found


def test_the_run_is_opt_in_and_its_declaration_is_part_of_the_inventory() -> None:
    assert stage.selected_runs([carriers.NAME]) == [carriers.NAME]
    assert carriers.NAME not in stage.selected_runs(None)
    declared = carriers.read_declaration()
    assert len(set(declared.traits)) == len(declared.traits)
    assert len(carriers.read_archived()) == 15


@pytest.mark.parametrize(
    "change",
    [
        {"minimum_studies": 0},
        {"joint_top_families": 1},
        {"joint_top_families": 9, "top_per_trait_and_rank": 8},
        {"carrier_rows": 1},
        {"minimum_studies": True},
        {"minimum_studies": 2.5},
        {"alternative_mapping": {"NCBITaxon:1": []}},
        {"alternative_mapping": {"NCBITaxon:1": ["NCBITaxon:1"]}},
    ],
)
def test_refuses_limits_that_do_not_fit_together(
    change: dict[str, object], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw = json.loads(carriers.DECLARATION_PATH.read_text(encoding="utf-8")) | change
    path = tmp_path / "declaration.json"
    path.write_text(json.dumps(raw), encoding="utf-8")
    monkeypatch.setattr(carriers, "DECLARATION_PATH", path)
    with pytest.raises(ValueError, match=r"limits|alternative mapping"):
        carriers.read_declaration()


def test_rebuilt_counts_must_equal_every_released_cell() -> None:
    baseline, _, graph = _setup()
    built = carriers.source_counts(baseline.inputs.reported, graph, TRAITS)
    assert carriers.check_counts(built, baseline) == len(REPORTED) * len(TRAITS)
    baseline.inputs.profiles["t:b"] += 1
    with pytest.raises(GateMismatch, match="Annotation counts"):
        carriers.check_counts(built, baseline)
    fewer = dict(list(baseline.inputs.reported.items())[1:])
    with pytest.raises(GateMismatch, match="Carrier lists"):
        carriers.check_counts(carriers.source_counts(fewer, graph, TRAITS), baseline)


@pytest.mark.parametrize("lineage", ["10", "20", "11", "21", "111", "30"])
def test_a_removal_equals_the_one_of_the_influence_analysis(lineage: str) -> None:
    baseline, base, graph = _setup()
    built = carriers.source_counts(baseline.inputs.reported, graph, TRAITS)
    without = np.asarray([taxon(lineage) in graph.ancestors(s) for s in built.sources])
    remaining, _, _ = removal(base, graph, reconcile(base, graph), taxon(lineage))
    expected = [[remaining[key][trait] for trait in TRAITS] for key in built.keys]
    assert built.counts(without).tolist() == expected


def test_a_lineage_without_the_trait_leaves_its_counts_unchanged() -> None:
    baseline, _, graph = _setup()
    built = carriers.source_counts(baseline.inputs.reported, graph, TRAITS)
    without = np.asarray([taxon("11") in graph.ancestors(s) for s in built.sources])
    changed = built.counts() - built.counts(without)
    assert (changed[:, TRAITS.index("t:c")] == 0).all()
    assert (changed[:, TRAITS.index("t:a")] > 0).any()


def test_carriers_split_the_stool_count_and_keep_unresolved_annotations(
    output: RunOutput,
) -> None:
    released = {key: _counts(names, _graph()) for key, names in REPORTED.items()}
    carried = [
        row
        for row in _records(output.table)
        if row["row_kind"] == "carrier" and row["rank"] == "family"
    ]
    for trait in TRAITS:
        for side in ("inc", "dec"):
            rows = [r for r in carried if (r["trait"], r["direction"]) == (trait, side)]
            # Two families and the unresolved group make up the whole count.
            total = sum(v[trait] for k, v in released.items() if k[0] != "s5" and k[2] == side)
            counts = [row["carrier_count"] for row in rows]
            assert sum(counts) == total
            assert counts == sorted(counts, reverse=True)
            assert sum(row["carrier_share"] for row in rows) == pytest.approx(1)
            assert [row["position"] for row in rows] == list(range(1, len(rows) + 1))
            assert "unresolved_rank" in {row["lineages"] for row in rows}
    [row] = [
        r
        for r in carried
        if (r["trait"], r["direction"], r["lineages"]) == ("t:a", "dec", taxon("10"))
    ]
    # Lists with 111 (s1), 12 (s1), 11 (s2) and 10 (s3) hold 1, 1, 2 and 3 carriers of t:a.
    assert (row["carrier_count"], row["carrier_studies"]) == (7, 3)


def test_only_resolved_lineages_with_enough_studies_are_removed() -> None:
    baseline, base, graph = _setup()
    built = carriers.source_counts(baseline.inputs.reported, graph, TRAITS)
    ranked = carriers.rank_carriers(built, graph, base, STOOL, TRAITS, DECLARED)
    assert ranked.top["t:a", "family"] == [taxon("10")]
    assert ranked.top["t:b", "family"] == [taxon("20"), taxon("10")]
    chosen = carriers.scenarios(ranked, [(taxon("30"),)], DECLARED)
    assert chosen[taxon("30"),] == ["archived"]
    assert chosen[taxon("10"), taxon("20")] == ["t:b", "t:c"]
    assert chosen[taxon("10"),] == ["t:a", "t:b", "t:c"]
    stricter = carriers.Declaration(TRAITS, 2, 5, 2, 3, {})
    none = carriers.rank_carriers(built, graph, base, STOOL, TRAITS, stricter)
    assert set(map(tuple, none.top.values())) == {()}


def _by_hand(lineage: str | None, trait: str) -> tuple[float, float, int, int]:
    """Equal-study share differences on the comparisons that survive a removal."""
    graph = _graph()
    kept = _graph()
    for source in list(kept.traits):
        if lineage and taxon(lineage) in graph.ancestors(source):
            del kept.traits[source]
    before: dict[str, list[float]] = {}
    after: dict[str, list[float]] = {}
    for study, experiment in sorted(STOOL):
        shares: list[tuple[float, float]] = []
        for side in ("inc", "dec"):
            key: ListKey = (study, experiment, side)
            full, left = _counts(REPORTED[key], graph), _counts(REPORTED[key], kept)
            if not sum(full.values()) or not sum(left.values()):
                break
            shares.append((full[trait] / sum(full.values()), left[trait] / sum(left.values())))
        if len(shares) == 2:
            before.setdefault(study, []).append(shares[0][0] - shares[1][0])
            after.setdefault(study, []).append(shares[0][1] - shares[1][1])
    return (
        float(np.mean([np.mean(v) for v in before.values()])),
        float(np.mean([np.mean(v) for v in after.values()])),
        sum(map(len, before.values())),
        len(before),
    )


@pytest.mark.parametrize("lineage", ["10", "20", "11", "21"])
def test_before_and_after_use_the_same_comparisons(lineage: str, output: RunOutput) -> None:
    rows = _exclusion(output.table, f"exclude_{taxon(lineage)}")
    whole = _exclusion(output.table, "baseline")
    for trait, row in rows.items():
        before, after, comparisons, studies = _by_hand(lineage, trait)
        assert row["before_matched_share_difference"] == pytest.approx(before)
        assert row["after_share_difference"] == pytest.approx(after)
        assert (row["comparisons"], row["studies"]) == (comparisons, studies)
        assert row["matched_attenuation_percent"] == pytest.approx(100 * (1 - after / before))
        assert row["before_share_difference"] == pytest.approx(_by_hand(None, trait)[0])
        assert row["comparisons_eligible"] == whole[trait]["comparisons"]
        # A removal that empties lists leaves fewer comparisons than were eligible.
        assert lineage != "20" or row["comparisons"] < row["comparisons_eligible"]


def test_the_baseline_changes_nothing_and_every_scenario_corrects_the_whole_family(
    output: RunOutput,
) -> None:
    for row in _exclusion(output.table, "baseline").values():
        assert row["attenuation_percent"] == pytest.approx(0)
        assert row["before_mean_delta_z"] == pytest.approx(row["study_mean_delta_z"])
    tests = [row for row in _records(output.table) if row["row_kind"] == "exclusion"]
    sizes = Counter((row["mapping"], row["scenario"]) for row in tests)
    assert set(sizes.values()) == {len(TRAITS)} == {row["family_size"] for row in tests}
    assert {row["correction_family"] for row in tests} == {carriers.FAMILY}
    assert set(output.table["population"]) == {"feces"}


def test_the_alternative_mapping_counts_a_remapped_taxon_once(
    output: RunOutput,
) -> None:
    baseline, _, graph = _setup()
    changed = carriers.source_counts(
        baseline.inputs.reported, graph, TRAITS, {taxon("99"): (taxon("20"),)}
    ).counts()
    released = carriers.source_counts(baseline.inputs.reported, graph, TRAITS).counts()
    # The one list with 99 already names 20, so the family still counts once.
    np.testing.assert_array_equal(changed, released)
    split = carriers.source_counts(
        baseline.inputs.reported, graph, TRAITS, {taxon("99"): (taxon("11"), taxon("12"))}
    ).counts()
    row = list(REPORTED).index(("s4", "e1", "dec"))
    assert (split[row] - released[row]).tolist() == [3, 1, 1]
    assert (np.delete(split, row, axis=0) == np.delete(released, row, axis=0)).all()
    [record] = output.counts["alternative_mapping"]
    assert record["annotated_in_the_graph"] is False
    assert (record["decreased_stool_lists"], record["increased_lists"]) == (1, 0)
    repeated = set(output.table.loc[output.table["mapping"] == "alternative", "scenario"])
    assert "baseline" in repeated
    assert f"exclude_{taxon('20')}" in repeated
    assert f"exclude_{taxon('11')}" not in repeated


def test_an_archived_exclusion_must_be_reproduced() -> None:
    baseline, base, graph = _setup()
    before, after, comparisons, studies = _by_hand("20", "t:b")
    whole, _, eligible, eligible_studies = _by_hand(None, "t:b")
    record = {
        "scenario": "one family",
        "lineage": taxon("20"),
        "trait_key": "t:b",
        "before_pairs": str(eligible),
        "before_studies": str(eligible_studies),
        "after_pairs": str(comparisons),
        "after_studies": str(studies),
        "before_effect": repr(whole),
        "after_effect": repr(after),
        "before_matched_effect": repr(before),
    }
    kept = carriers.carrier_output(baseline, base, graph, DECLARED, [record])
    assert kept.counts["verified_archived_exclusions"] == 1
    for field, value in (("after_effect", "0.5"), ("after_pairs", str(comparisons + 1))):
        with pytest.raises(GateMismatch, match="one family"):
            carriers.carrier_output(baseline, base, graph, DECLARED, [record | {field: value}])


def test_refuses_a_removal_that_empties_every_comparison() -> None:
    baseline, _, graph = _setup()
    built = carriers.source_counts(baseline.inputs.reported, graph, TRAITS)
    empty = np.zeros_like(built.counts())
    with pytest.raises(ValueError, match="leaves no comparison"):
        carriers.exclusion_rows(built.counts(), empty, built.keys, STOOL, TRAITS)
