"""Traits against families and genera on held-out stool studies (#3016)."""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd
import pytest

from mtp.contribution_inputs import Base, Graph
from mtp.sensitivity_runs import carriers, recurrence, stage
from mtp.sensitivity_runs.contrasts import population_contrasts
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs, list_counts, profile_frame
from mtp.sensitivity_runs.recurrence import EVERY, FLOOR, TRAIT, VOTE, Features

TRAITS = ("t:a", "t:b", "t:c")
STUDIES = 24
SPLITS = 200


def taxon(number: int) -> str:
    return f"NCBITaxon:{number}"


# Phylum 1, families 10 to 40, two genera in each, and four species in every genus.
FAMILIES = (10, 20, 30, 40)
PARENTS = dict.fromkeys(FAMILIES, 1)
PARENTS |= {family + n: family for family in FAMILIES for n in (1, 2)}
PARENTS |= {genus * 10 + n: genus for genus in list(PARENTS) if genus % 10 for n in (1, 2, 3, 4)}
SPECIES = [number for number in PARENTS if number > 100]
RANKS = {1: "phylum", **dict.fromkeys(FAMILIES, "family")}
RANKS |= {number: "species" if number > 100 else "genus" for number in PARENTS if number % 10}
HELD = {
    number: {"t:c", *(["t:a"] if number % 10 < 3 else []), *(["t:b"] if number % 2 else [])}
    for number in SPECIES
}
DECLARED = carriers.Declaration(TRAITS[:1], 2, 2, 2, 3, {})


def _setup(planted: str) -> tuple[Baseline, Base, Graph]:
    """One stool comparison per study, with an effect of a family, a trait or neither."""
    rng = np.random.default_rng(3016)

    def draw(among: Sequence[int], size: int) -> list[int]:
        return [int(number) for number in rng.choice(list(among), size=size, replace=False)]

    inside = [number for number in SPECIES if number < 200]
    outside = [number for number in SPECIES if number > 200]
    carrying = [number for number in SPECIES if "t:a" in HELD[number]]
    lacking = [number for number in SPECIES if "t:a" not in HELD[number]]
    chosen: dict[tuple[str, str, str], list[int]] = {}
    for study in range(STUDIES + 1):
        key = (f"s{study:02}", "e1")
        if planted == "family":
            size = 3 + study % 3
            lists = [*draw(inside, size), *draw(outside, 6 - size)], draw(outside, 6)
        elif planted == "trait":
            lists = draw(carrying, 6), draw(lacking, 6)
        else:
            lists = draw(SPECIES, 6), draw(SPECIES, 6)
        chosen[(*key, "inc")], chosen[(*key, "dec")] = lists
    chosen["s00", "e1", "inc"].append(1)
    graph = Graph(
        {taxon(k): {taxon(v)} for k, v in PARENTS.items()},
        {taxon(k): set(v) for k, v in HELD.items()},
        {},
        {taxon(k): f"name {k}" for k in RANKS},
        False,
    )
    matrix = {
        name: np.asarray(
            [
                sum(
                    trait in held and name in graph.ancestors(s) for s, held in graph.traits.items()
                )
                for trait in TRAITS
            ],
            dtype=np.int64,
        )
        for name in map(taxon, RANKS)
    }
    reported = {key: {taxon(n): RANKS[n] for n in names} for key, names in chosen.items()}
    profiles = profile_frame(list_counts(reported, matrix, TRAITS), list(reported), TRAITS)
    sites = {key[:2]: "Saliva" if key[0] == f"s{STUDIES}" else "Feces" for key in reported}
    inputs = BoundInputs(
        traits=TRAITS,
        labels={trait: f"label {trait}" for trait in TRAITS},
        profiles=profiles,
        screen_profiles=(),
        body_sites=sites,
        conditions=pd.DataFrame(),
        reported=reported,
        matrix=matrix,
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    ranks = {taxon(k): v for k, v in RANKS.items()}
    base = Base(list(TRAITS), {}, {}, {}, {}, {}, {}, ranks, [])
    return Baseline(inputs, population_contrasts(profiles, TRAITS)), base, graph


def _rows(planted: str) -> list[dict[str, Any]]:
    output = recurrence.recurrence_output(*_setup(planted), DECLARED, splits=SPLITS)
    return [{str(k): v for k, v in row.items()} for row in output.table.to_dict("records")]


def _select(rows: list[dict[str, Any]], **where: Any) -> list[dict[str, Any]]:
    return [row for row in rows if all(row[key] == value for key, value in where.items())]


@pytest.mark.parametrize(("planted", "winner"), [("family", "family"), ("trait", TRAIT)])
@pytest.mark.parametrize("criterion", recurrence.CRITERIA)
def test_the_planted_kind_leads_on_held_out_studies(
    planted: str, winner: str, criterion: str
) -> None:
    rows = _select(_rows(planted), row_kind="kind", criterion=criterion, leading=1)
    for basis in (EVERY, FLOOR):
        found = {row["kind"]: row for row in _select(rows, basis=basis)}
        assert max(found, key=lambda kind: float(found[kind]["mean_vote"])) == winner
        assert found[winner]["mean_vote"] > 0.8
        assert found[winner]["most_chosen"] == (taxon(10) if winner == "family" else "t:a")


def test_features_without_an_effect_score_near_zero() -> None:
    rng = np.random.default_rng(1)
    values = rng.normal(size=(60, 300))
    selection = recurrence.choose_halves(60, 500, 2)
    halves = recurrence.halve(Features("genus", [str(n) for n in range(300)], values), selection)
    for criterion in recurrence.CRITERIA:
        places = recurrence.leading_places(halves, criterion, 5)
        scores = recurrence.held_out(halves, criterion, places)
        assert abs(scores["mean_vote"].mean()) < 0.06
        assert abs(scores["effect"].mean()) < 0.06
        # The same features look strong on the half that chose them.
        assert np.take_along_axis(np.abs(halves.chosen[criterion]), places, axis=1).mean() > 0.35


def test_each_split_divides_the_studies_in_two() -> None:
    selection = recurrence.choose_halves(9, 50, 1)
    assert selection.shape == (50, 9)
    assert set(selection.sum(axis=1)) == {4}
    assert len(np.unique(selection, axis=0)) > 20
    with pytest.raises(ValueError, match="four studies"):
        recurrence.choose_halves(3, 5, 1)


def test_scores_follow_their_definition() -> None:
    values = np.asarray([[2.0, 0], [1, 0], [-1, 0], [3, 0], [-2, 1], [0, 0], [4, 0]])
    selection = np.asarray([[True, True, True, False, False, False, False]])
    halves = recurrence.halve(Features("genus", ["x", "y"], values), selection)
    assert recurrence.leading_places(halves, VOTE, 1).tolist() == [[0]]
    first = recurrence.held_out(halves, VOTE, np.asarray([[0]]))
    held = values[3:, 0]
    assert first["mean_vote"][0] == pytest.approx((2 - 1) / 4)
    assert first["agreement"][0] == pytest.approx(2 / 3)
    assert first["coverage"][0] == pytest.approx(3 / 4)
    assert first["effect"][0] == pytest.approx(held.mean() / held.std(ddof=1))
    # A feature that no selection study names has no direction to score.
    second = recurrence.held_out(halves, VOTE, np.asarray([[1]]))
    assert (second["mean_vote"][0], second["effect"][0]) == (0, 0)
    assert np.isnan(second["agreement"][0])


def test_lineage_shares_count_the_reported_taxa_at_or_below() -> None:
    lists = {
        ("s1", "e1", "inc"): {"a": "", "b": "", "c": "", "d": ""},
        ("s1", "e1", "dec"): {"a": "", "d": ""},
        ("s1", "e2", "inc"): {"c": ""},
        ("s1", "e2", "dec"): {"a": ""},
    }
    lineages = {"a": "F", "b": "F", "c": "G", "d": ""}
    found = recurrence.lineage_features(lists, lineages, [("s1", "e1"), ("s1", "e2")], "family")
    assert found.names == ["F", "G"]
    f = (np.log1p(500) - np.log1p(500) + 0 - np.log1p(1000)) / 2
    g = (np.log1p(250) - 0 + np.log1p(1000) - 0) / 2
    np.testing.assert_allclose(found.values, [[f, g]])


def test_traits_keep_their_released_votes_and_effects() -> None:
    baseline, base, graph = _setup("none")
    output = recurrence.recurrence_output(baseline, base, graph, DECLARED, splits=5)
    rows = [{str(k): v for k, v in row.items()} for row in output.table.to_dict("records")]
    stool = baseline.pairs.drop(index=(f"s{STUDIES}", "e1"))
    for trait in TRAITS:
        row = _select(rows, row_kind="feature", basis=EVERY, feature=trait)[0]
        values = stool[trait].to_numpy(dtype=float)
        assert row["studies"] == STUDIES
        assert row["studies_up"] == (values > 0).sum()
        assert row["effect"] == pytest.approx(values.mean() / values.std(ddof=1))


def test_reports_the_taxa_above_family_rank() -> None:
    rows = _rows("none")
    row = _select(rows, row_kind="mentions")[0]
    assert row["mentions"] == 12 * STUDIES + 1
    assert (row["mentions_above_family"], row["mentions_with_family"]) == (1, 12 * STUDIES)
    assert row["annotations_above_family"] == sum(map(len, HELD.values()))
    assert row["annotations"] > row["annotations_above_family"]


def test_declared_traits_stand_beside_their_carriers() -> None:
    rows = _rows("trait")
    found = _select(rows, row_kind="declared", basis=EVERY, criterion=VOTE)
    assert Counter(row["kind"] for row in found) == {TRAIT: 1, "family": 2, "genus": 2}
    differences = _select(rows, row_kind="declared_difference", basis=EVERY, criterion=VOTE)
    assert [row["compared_with"] for row in differences] == [
        "best_carrier_family",
        "best_carrier_genus",
    ]
    assert all(row["mean_vote"] > 0.5 for row in differences)
    assert all(row["share_of_splits_higher"] > 0.95 for row in differences)


def test_a_carrier_must_be_named_by_the_lists() -> None:
    baseline, _base, graph = _setup("none")
    reported = baseline.inputs.reported
    ranks = {taxon(k): v for k, v in RANKS.items()}
    # Family 40 stays in every list, but only through a mention of its phylum.
    for names in reported.values():
        for name in [n for n in names if n == taxon(40) or taxon(40) in graph.ancestors(n)]:
            del names[name]
            names[taxon(1)] = "phylum"
    pairs = sorted({key[:2] for key in reported})
    lineages = {
        rank: {
            name: graph.ranked(name, rank, ranks)[0]
            for names in reported.values()
            for name in names
        }
        for rank in ("family", "genus")
    }

    def top(minimum: int) -> dict[tuple[str, str], list[str]]:
        limits = carriers.Declaration(TRAITS[:1], 9, minimum, 2, 3, {})
        return recurrence.reported_carriers(baseline, pairs, lineages, limits)

    held = Counter(
        lineages["family"][name]
        for names in reported.values()
        for name in names
        if name != taxon(1)
        for _ in range(int(baseline.inputs.matrix[name][0]))
    )
    assert taxon(40) not in held
    assert set(top(1)["t:a", "family"]) == {taxon(10), taxon(20), taxon(30)}
    assert [held[name] for name in top(1)["t:a", "family"]] == sorted(held.values(), reverse=True)
    assert not {taxon(41), taxon(42)} & set(top(1)["t:a", "genus"])
    assert top(len(pairs) + 1) == {("t:a", "family"): [], ("t:a", "genus"): []}


def test_the_run_is_opt_in_and_repeats() -> None:
    assert stage.selected_runs([recurrence.NAME]) == [recurrence.NAME]
    assert recurrence.NAME not in stage.selected_runs(None)
    first, second = (
        recurrence.recurrence_output(*_setup("none"), DECLARED, splits=20).table for _ in range(2)
    )
    pd.testing.assert_frame_equal(first, second)


def test_refuses_counts_that_differ_from_the_release() -> None:
    baseline, base, graph = _setup("none")
    graph.traits[taxon(SPECIES[0])].add("t:a" if SPECIES[0] % 10 >= 3 else "t:b")
    graph.traits[taxon(SPECIES[1])].discard("t:c")
    with pytest.raises(GateMismatch, match="rebuilt from the graph"):
        recurrence.recurrence_output(baseline, base, graph, DECLARED, splits=5)
