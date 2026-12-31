"""Stool against other sites under every variant (#2982)."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from mtp.contribution_inputs import Base, Graph
from mtp.sensitivity_runs import carriers, oxygen, runs, site_variants, stage
from mtp.sensitivity_runs.contrasts import population_contrasts
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs, list_counts, profile_frame
from mtp.sensitivity_runs.runs import RunOutput
from mtp.trait_guilds import Profile

GROUPS = oxygen.read_groups()
OBLIGATE, CELLULOSE = "METPO:1000607", "t:cellulose"
TRAITS = (*(trait for group in GROUPS.values() for trait in group), CELLULOSE)
SHOWN = (oxygen.FAC, OBLIGATE, CELLULOSE)


def taxon(number: int) -> str:
    return f"NCBITaxon:{number}"


# Phylum 1 holds families 10, 20 and 30, their genera 11, 21 and 31, and species below.
PARENTS = {10: 1, 20: 1, 30: 1, 11: 10, 21: 20, 31: 30, 111: 11, 211: 21, 212: 21, 311: 31}
RANKS = {
    1: "phylum",
    10: "family",
    20: "family",
    30: "family",
    11: "genus",
    21: "genus",
    31: "genus",
}
RANKS |= dict.fromkeys((111, 211, 212, 311), "species")
HELD = {
    111: {oxygen.FAC, CELLULOSE},
    211: {OBLIGATE, "METPO:1000602"},
    212: {oxygen.FAC},
    21: {OBLIGATE},
    311: {CELLULOSE, OBLIGATE, "METPO:1000604"},
}
DECLARED = {
    oxygen.FAC: (taxon(10), taxon(20)),
    OBLIGATE: (taxon(20), taxon(30)),
    CELLULOSE: (taxon(10), taxon(30)),
}


def _graph() -> Graph:
    return Graph(
        {taxon(child): {taxon(parent)} for child, parent in PARENTS.items()},
        {taxon(number): set(held) for number, held in HELD.items()},
        {},
        {},
        False,
    )


def _baseline() -> Baseline:
    """Twelve stool and nine other studies, two of them with comparisons at both."""
    rng = np.random.default_rng(2982)
    graph = _graph()
    matrix: dict[str, Any] = {}
    for number in RANKS:
        total: Counter[str] = Counter()
        for source, held in graph.traits.items():
            if taxon(number) in graph.ancestors(source):
                total.update(held)
        matrix[taxon(number)] = np.asarray([total[t] for t in TRAITS], dtype=np.int64)
    layout = [(f"s{i:02}", "Feces") for i in range(12)]
    layout += [(f"s{i:02}", "Saliva") for i in range(10, 21)]
    layout += [("s03", "Feces")]
    reported: dict[tuple[str, str, str], dict[str, str]] = {}
    sites: dict[tuple[str, str], str] = {}
    numbers = list(RANKS)
    for place, (study, site) in enumerate(layout):
        pair = (study, f"e{place}")
        sites[pair] = site
        for side in ("inc", "dec"):
            chosen = rng.choice(numbers, size=int(rng.integers(1, 5)), replace=False)
            reported[(*pair, side)] = {taxon(int(n)): RANKS[int(n)] for n in chosen}
    # One comparison names only a phylum, so the rank variants drop it.
    reported["s00", "e0", "inc"] = {taxon(1): "phylum"}
    counts = list_counts(reported, matrix, TRAITS)
    profiles = profile_frame(counts, list(reported), TRAITS)
    screen = tuple(
        Profile(
            study,
            experiment,
            side,
            "test",
            sites[study, experiment],
            dict(zip(TRAITS, map(int, vector), strict=True)),
            int(vector.sum()),
        )
        for (study, experiment, side), vector in counts.items()
    )
    inputs = BoundInputs(
        traits=TRAITS,
        labels={trait: f"label {trait}" for trait in TRAITS},
        profiles=profiles,
        screen_profiles=screen,
        body_sites=sites,
        conditions=pd.DataFrame(),
        reported=reported,
        matrix=matrix,
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    return Baseline(inputs, population_contrasts(profiles, TRAITS))


@pytest.fixture(name="baseline", scope="module")
def _shared_baseline() -> Baseline:
    return _baseline()


@pytest.fixture(name="output", scope="module")
def _output(baseline: Baseline) -> RunOutput:
    return site_variants.variant_output(baseline, _graph(), GROUPS, DECLARED)


def _records(table: pd.DataFrame) -> list[dict[str, Any]]:
    return [{str(k): v for k, v in row.items()} for row in table.to_dict("records")]


def _cells(output: RunOutput, kind: str) -> dict[tuple[str, str, str], dict[str, Any]]:
    rows = [row for row in _records(output.table) if row["row_kind"] == kind]
    cells = {(row["variant"], row["population"], row["trait"]): row for row in rows}
    assert len(cells) == len(rows)
    return cells


def _same(first: dict[str, Any], second: dict[str, Any], names: dict[str, str]) -> None:
    for left, right in names.items():
        assert first[left] == pytest.approx(second[right], abs=1e-12, nan_ok=True), left


T_CELL = dict.fromkeys(
    ("comparisons", "studies", "study_mean_delta_z", "study_delta_z_sd", "p_value", "q_by", "q_bh")
)
T_NAMES = {name: name for name in T_CELL}
VOTE_NAMES = {name: name for name in ("studies_up", "studies_down", "studies_tied")} | {
    f"sign_{name}": name for name in ("p_value", "q_by", "q_bh")
}
WELCH = "feces_only_studies_against_other_only_studies"


def test_the_run_is_opt_in_and_declares_the_leading_families() -> None:
    assert stage.selected_runs([site_variants.NAME]) == [site_variants.NAME]
    assert site_variants.NAME not in stage.selected_runs(None)
    declared = site_variants.read_declaration()
    assert set(declared) <= set(carriers.read_declaration().traits)
    assert len(declared) == 5


@pytest.mark.parametrize("value", [{}, {"a": ["x"]}, {"a": ["x", "x"]}, {"a": ["x", "y", "z"]}])
def test_refuses_a_declaration_without_two_families(
    value: dict[str, list[str]], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = tmp_path / "declaration.json"
    path.write_text(json.dumps({"lineages_left_out": value}), encoding="utf-8")
    monkeypatch.setattr(site_variants, "DECLARATION_PATH", path)
    with pytest.raises(ValueError, match="two different families"):
        site_variants.read_declaration()


def test_released_and_refitted_cells_equal_the_site_strata_run(
    baseline: Baseline, output: RunOutput
) -> None:
    cells, contrasts = _cells(output, "site"), _cells(output, "site_difference")
    source = {
        (row["population"], row["z_basis"], row["test"], row["trait"]): row
        for row in _records(runs.build_site_strata(baseline).table)
    }
    for trait in SHOWN:
        for site in ("feces", "other"):
            released = cells["released", site, trait]
            _same(released, source[site, "all_lists", "study_t", trait], T_NAMES)
            _same(released, source[site, "not_used", "study_sign", trait], VOTE_NAMES)
            refitted = cells["refitted_within_site", site, trait]
            _same(refitted, source[site, "population_lists", "study_t", trait], T_NAMES)
        names = {name: name for name in ("mean_difference", "p_value", "q_by", "studies")}
        _same(
            contrasts["released", WELCH, trait],
            source[WELCH, "all_lists", "welch_t", trait],
            names | {"reference_studies": "reference_studies"},
        )


def test_rank_cells_equal_the_reported_rank_run(baseline: Baseline, output: RunOutput) -> None:
    cells = _cells(output, "site")
    source = _records(runs.build_reported_rank(baseline).table)
    compared = [row for row in source if row["trait"] in SHOWN]
    assert len(compared) == 2 * len(SHOWN)
    for row in compared:
        cell = cells[row["population"], "all_sites", row["trait"]]
        _same(cell, row, T_NAMES)
        assert cell["comparisons"] < cells["released", "all_sites", row["trait"]]["comparisons"]


def test_counting_rule_cells_equal_the_oxygen_run(
    baseline: Baseline, output: RunOutput, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(oxygen, "check_oxygen", lambda *_: {})
    source = {
        (row["rule"], row["population"], row["test"], row["trait"]): row
        for row in _records(
            oxygen.build_oxygen(baseline, edges=Path(), groups=GROUPS, headline=SHOWN).table
        )
        if row["row_kind"] == "test"
    }
    cells = _cells(output, "site")
    for rule in ("majority", "presence", "majority_presence"):
        for site, other in {"all_sites": "pooled", "feces": "feces", "other": "other"}.items():
            for trait in SHOWN:
                cell = cells[rule, site, trait]
                _same(cell, source[rule, other, "study_t", trait], T_NAMES)
                _same(cell, source[rule, other, "study_sign", trait], VOTE_NAMES)


def test_each_trait_loses_its_own_families_at_every_site(
    baseline: Baseline, output: RunOutput
) -> None:
    cells = _cells(output, "site")
    graph = _graph()
    for trait, lineages in DECLARED.items():
        left = _graph()
        for source in list(left.traits):
            if set(lineages) & graph.ancestors(source):
                del left.traits[source]
        counts = {
            key: np.asarray(
                [
                    sum(
                        t in held and name in left.ancestors(source)
                        for name in names
                        for source, held in left.traits.items()
                    )
                    for t in TRAITS
                ],
                dtype=np.int64,
            )
            for key, names in baseline.inputs.reported.items()
        }
        kept = runs.annotated_pairs(counts, baseline.pairs.index)
        keys = [key for key in baseline.inputs.list_keys if key[:2] in kept]
        shifts = population_contrasts(profile_frame(counts, keys, TRAITS), TRAITS)
        for site, name in {"feces": "Feces", "other": "Saliva"}.items():
            at_site = [pair for pair in kept if baseline.inputs.body_sites[pair] == name]
            means = shifts.loc[sorted(at_site)].groupby(level="study_id")[trait].mean()
            cell = cells["without_two_leading_families", site, trait]
            assert cell["lineages"] == "+".join(lineages)
            assert (cell["comparisons"], cell["studies"]) == (len(at_site), len(means))
            assert cell["study_mean_delta_z"] == pytest.approx(float(means.mean()))


def test_intervals_and_votes_follow_from_the_study_means(
    baseline: Baseline, output: RunOutput
) -> None:
    cells, contrasts = _cells(output, "site"), _cells(output, "site_difference")
    means = baseline.pairs.groupby(level="study_id").mean()
    for trait in SHOWN:
        cell = cells["released", "all_sites", trait]
        values = means[trait].to_numpy(dtype=float)
        expected = stats.ttest_1samp(values, 0.0).confidence_interval(0.95)
        assert cell["interval_low"] == pytest.approx(float(expected.low))
        assert cell["interval_high"] == pytest.approx(float(expected.high))
        assert cell["released_direction"] == np.sign(values.mean())
        ahead = "studies_up" if values.mean() > 0 else "studies_down"
        voted = cell["studies_up"] + cell["studies_down"]
        assert cell["share_in_released_direction"] == pytest.approx(cell[ahead] / voted)
        assert cell["detectable_shift"] > 0
        contrast = contrasts["released", WELCH, trait]
        assert contrast["interval_low"] < contrast["mean_difference"] < contrast["interval_high"]
        excludes_zero = contrast["interval_low"] > 0 or contrast["interval_high"] < 0
        assert excludes_zero == (contrast["p_value"] < 0.05)


def test_studies_of_both_sites_are_listed_and_left_out(
    baseline: Baseline, output: RunOutput
) -> None:
    rows = [row for row in _records(output.table) if row["row_kind"] == "study_in_both"]
    assert {(row["study_id"], row["population"]) for row in rows} == {
        (study, site) for study in ("s10", "s11") for site in ("feces", "other")
    }
    for row in rows:
        site = "Feces" if row["population"] == "feces" else "Saliva"
        pairs = [
            pair
            for pair, name in baseline.inputs.body_sites.items()
            if pair[0] == row["study_id"] and name == site
        ]
        shifts = baseline.pairs[str(row["trait"])]
        expected = float(np.mean([shifts[pair] for pair in pairs]))
        assert row["study_mean_delta_z"] == pytest.approx(expected)
    contrast = _cells(output, "site_difference")["released", WELCH, CELLULOSE]
    assert (contrast["studies"], contrast["reference_studies"]) == (10, 9)


def test_refuses_a_baseline_that_differs_from_the_release(baseline: Baseline) -> None:
    moved = Baseline(baseline.inputs, baseline.pairs + 0.01)
    with pytest.raises(GateMismatch, match="released variant"):
        site_variants.variant_output(moved, _graph(), GROUPS, DECLARED)


def test_refuses_families_that_no_longer_lead(baseline: Baseline) -> None:
    base = Base(list(TRAITS), {}, {}, {}, {}, {}, {}, {taxon(k): v for k, v in RANKS.items()}, [])
    rule = carriers.Declaration((), 5, 1, 2, 10, {})
    # Only two families hold each of these traits, so both lead whatever the lists are.
    held = {
        trait: {n // 10 * 10 if n < 100 else n // 100 * 10 for n in HELD if trait in HELD[n]}
        for trait in SHOWN
    }
    leading = {trait: tuple(taxon(n) for n in sorted(held[trait])) for trait in SHOWN}
    assert leading == DECLARED
    site_variants.check_leading_families(baseline, base, _graph(), leading, rule)
    stale = {**leading, CELLULOSE: (taxon(10), taxon(20))}
    with pytest.raises(GateMismatch, match="leading families of t:cellulose"):
        site_variants.check_leading_families(baseline, base, _graph(), stale, rule)
