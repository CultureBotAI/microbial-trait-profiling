"""Populations, filters and tests of the declared sensitivity runs (#2952)."""

from __future__ import annotations

import json
import tempfile
from collections.abc import Iterator, Mapping
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from numpy.typing import NDArray
from scipy import stats

from mtp.datamodel.core_products_pydantic import TaxonomicRankEnum
from mtp.sensitivity_runs import contrasts
from mtp.sensitivity_runs.gate import Baseline, check_release
from mtp.sensitivity_runs.inputs import PairKey, load_inputs
from mtp.sensitivity_runs.runs import (
    COLUMNS,
    FAMILY_IDS,
    RANK_FLOORS,
    RANK_LADDER,
    RUNS,
    check_partition,
    keeps_rank,
    site_partition,
)
from sensitivity_runs_fixture import (
    COMPARISONS,
    FECES,
    HUMAN,
    LABELS,
    MATRIX,
    PAIRED,
    TRAITS,
    SyntheticParent,
    expected_counts,
    synthetic_parent,
    taxon_rank,
    write_experiments,
    write_reported,
)

Lists = Mapping[tuple[str, str, str], tuple[int, ...]]
REPOSITORY = Path(__file__).resolve().parents[1]


@pytest.fixture
def tmp_path() -> Iterator[Path]:
    """Use durable synthetic artifacts independently of the process temporary root."""
    root = REPOSITORY / ".tmp" / "sensitivity-runs-run-tests"
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="case-", dir=root) as directory:
        yield Path(directory)


@pytest.fixture
def parent(tmp_path: Path) -> SyntheticParent:
    return synthetic_parent(tmp_path)


@pytest.fixture
def baseline(parent: SyntheticParent) -> Baseline:
    return check_release(parent.bundle, load_inputs(parent.bundle))


def bound_lists(kept: frozenset[PairKey] = PAIRED) -> dict[tuple[str, str, str], tuple[int, ...]]:
    """The fixture's paired lists, counted by hand."""
    return {
        (*pair, direction): expected_counts(taxa)
        for pair, (_site, _host, increased, decreased) in COMPARISONS.items()
        if pair in kept
        for direction, taxa in (("inc", increased), ("dec", decreased))
    }


def oracle_study_values(lists: Lists) -> pd.DataFrame:
    """Study means of Delta-z written out from the definition, without the adapter."""
    keys = sorted(lists)
    counts = np.asarray([lists[key] for key in keys], dtype=float)
    totals = counts.sum(axis=1, keepdims=True)
    shares = np.divide(counts, totals, out=np.zeros_like(counts), where=totals > 0)
    values = np.log1p(1000.0 * shares)
    spread = values.std(axis=0)
    safe = np.where(spread > 1e-12, spread, 1.0)
    z = np.where(spread > 1e-12, (values - values.mean(axis=0)) / safe, 0.0)
    by_list = dict(zip(keys, z, strict=True))
    pairs = sorted({key[:2] for key in keys})
    delta = pd.DataFrame(
        [by_list[(*pair, "inc")] - by_list[(*pair, "dec")] for pair in pairs],
        index=pd.MultiIndex.from_tuples(pairs, names=["study_id", "experiment_id"]),
        columns=list(TRAITS),
    )
    return delta.groupby(level="study_id").mean()


def oracle_t(values: NDArray[np.float64]) -> float:
    return float(stats.ttest_1samp(values, 0.0).pvalue)


def cell(table: pd.DataFrame, population: str, z_basis: str, test: str) -> pd.DataFrame:
    rows = table[
        (table.population == population) & (table.z_basis == z_basis) & (table.test == test)
    ]
    assert rows.trait.tolist() == list(TRAITS)
    return rows.set_index("trait")


def test_strata_are_disjoint_by_comparison_and_cover_the_whole(baseline: Baseline) -> None:
    whole = list(baseline.pairs.index)
    strata = site_partition(whole, baseline.inputs.body_sites)
    assert strata["feces"] == FECES - {("S12", "E1")}
    assert not strata["feces"] & strata["other"]
    assert strata["feces"] | strata["other"] == set(whole) == PAIRED
    assert len(strata["feces"]) + len(strata["other"]) == len(whole)
    # A value that only contains the word, and every other site, is not the stool site.
    assert ("S05", "E1") in strata["other"]
    assert {baseline.inputs.body_sites[pair] for pair in strata["feces"]} == {"Feces"}


def test_partition_check_refuses_overlap_and_gaps() -> None:
    first, second, third = ("S1", "E1"), ("S1", "E2"), ("S2", "E1")
    with pytest.raises(ValueError, match="share a comparison"):
        check_partition(
            {"feces": frozenset({first, second}), "other": frozenset({second, third})},
            [first, second, third],
        )
    with pytest.raises(ValueError, match="do not cover"):
        check_partition(
            {"feces": frozenset({first}), "other": frozenset({third})}, [first, second, third]
        )
    with pytest.raises(ValueError, match="do not cover"):
        check_partition(
            {"feces": frozenset({first, second}), "other": frozenset({third})}, [first, third]
        )


def test_site_partition_refuses_a_noncanonical_stool_spelling_and_missing_metadata() -> None:
    pair = ("S1", "E1")
    with pytest.raises(ValueError, match="non-canonical stool body_site"):
        site_partition([pair], {pair: "feces"})
    with pytest.raises(ValueError, match="no experiment metadata"):
        site_partition([pair], {})


def test_site_strata_report_both_tests_under_both_z_bases(baseline: Baseline) -> None:
    output = RUNS["site_strata"].build(baseline)
    table = output.table
    assert list(table.columns) == COLUMNS
    assert set(table.run) == {"site_strata"}
    assert set(table.family_size) == {len(TRAITS)}
    assert table.trait_label.tolist()[: len(TRAITS)] == [LABELS[trait] for trait in TRAITS]
    # Seven cells, each with the whole family.
    assert len(table) == 7 * len(TRAITS)
    strata = site_partition(list(baseline.pairs.index), baseline.inputs.body_sites)
    for name, kept in strata.items():
        studies = sorted({study for study, _ in kept})
        # (a) z scores as fitted on all lists: only the comparisons entering the means change.
        all_lists = baseline.pairs.loc[[pair in kept for pair in baseline.pairs.index]]
        expected = all_lists.groupby(level="study_id").mean()
        rows = cell(table, name, "all_lists", "study_t")
        assert rows.comparisons.tolist() == [len(kept)] * len(TRAITS)
        assert rows.studies.tolist() == [len(studies)] * len(TRAITS)
        np.testing.assert_allclose(rows.study_mean_delta_z, expected.mean(), rtol=1e-12, atol=1e-14)
        # (b) z scores refitted on the lists of the stratum.
        refit = oracle_study_values(bound_lists(kept))
        rows = cell(table, name, "population_lists", "study_t")
        np.testing.assert_allclose(rows.study_mean_delta_z, refit.mean(), rtol=1e-10, atol=1e-12)
        for trait in TRAITS:
            if rows.status[trait] == "tested":
                assert rows.p_value[trait] == pytest.approx(oracle_t(refit[trait].to_numpy()))


def test_refitting_rescales_the_shift_but_not_the_t_statistic(baseline: Baseline) -> None:
    table = RUNS["site_strata"].build(baseline).table
    for name in ("feces", "other"):
        fitted = cell(table, name, "all_lists", "study_t")
        refit = cell(table, name, "population_lists", "study_t")
        tested = fitted.status == "tested"
        assert tested.equals(refit.status == "tested")
        np.testing.assert_allclose(fitted.t_statistic[tested], refit.t_statistic[tested], rtol=1e-9)
        np.testing.assert_allclose(fitted.p_value[tested], refit.p_value[tested], rtol=1e-9)
        assert not np.allclose(fitted.study_mean_delta_z[tested], refit.study_mean_delta_z[tested])


def test_untestable_traits_stay_missing_and_keep_their_slot_in_the_family(
    baseline: Baseline,
) -> None:
    table = RUNS["site_strata"].build(baseline).table
    absent = TRAITS[4]
    for z_basis, test in (
        ("all_lists", "study_t"),
        ("population_lists", "study_t"),
        ("not_used", "study_sign"),
    ):
        rows = cell(table, "other", z_basis, test)
        assert rows.status[absent] == "untestable"
        assert rows.reason[absent] == "all_tied"
        assert rows.loc[absent, ["p_value", "q_by", "q_bh"]].isna().all()
        tested = [trait for trait in TRAITS if trait != absent]
        assert (rows.status[tested] == "tested").all()
        held = [*rows.p_value[tested], 1.0]
        np.testing.assert_allclose(
            rows.q_by[tested], stats.false_discovery_control(held, method="by")[:-1]
        )
        np.testing.assert_allclose(
            rows.q_bh[tested], stats.false_discovery_control(held, method="bh")[:-1]
        )
        # A family of the testable traits alone would give smaller BY values.
        smaller = stats.false_discovery_control(list(rows.p_value[tested]), method="by")
        assert (np.asarray(rows.q_by[tested]) >= smaller).all()


def test_sign_test_votes_once_per_study_and_leaves_out_zero_total_comparisons(
    baseline: Baseline,
) -> None:
    table = RUNS["site_strata"].build(baseline).table
    rows = cell(table, "other", "not_used", "study_sign")
    # The other stratum has six comparisons; one has a list without annotations.
    assert rows.comparisons.tolist() == [5] * len(TRAITS)
    assert rows.studies.tolist() == [5] * len(TRAITS)
    assert (rows.studies_up + rows.studies_down + rows.studies_tied == 5).all()
    lists = bound_lists()
    for trait_index, trait in enumerate(TRAITS):
        votes = {"up": 0, "down": 0, "tied": 0}
        for study in sorted({study for study, _ in PAIRED}):
            differences = []
            for pair in sorted(PAIRED):
                site = COMPARISONS[pair][0]
                inc, dec = lists[(*pair, "inc")], lists[(*pair, "dec")]
                if pair[0] != study or site == "Feces" or not sum(inc) or not sum(dec):
                    continue
                differences.append(inc[trait_index] / sum(inc) - dec[trait_index] / sum(dec))
            if differences:
                mean = float(np.mean(differences))
                votes["up" if mean > 1e-12 else "down" if mean < -1e-12 else "tied"] += 1
        assert (rows.studies_up[trait], rows.studies_down[trait], rows.studies_tied[trait]) == (
            votes["up"],
            votes["down"],
            votes["tied"],
        )
        if votes["up"] + votes["down"]:
            expected = stats.binomtest(votes["up"], votes["up"] + votes["down"], 0.5).pvalue
            assert rows.p_value[trait] == pytest.approx(expected)


def test_welch_test_leaves_out_studies_with_comparisons_in_both_strata(baseline: Baseline) -> None:
    output = RUNS["site_strata"].build(baseline)
    assert output.counts == {"comparisons": 12, "studies": 10, "studies_in_both_strata": 1}
    population = "feces_only_studies_against_other_only_studies"
    rows = cell(output.table, population, "all_lists", "welch_t")
    ledger = {entry["population"]: entry for entry in output.populations}
    assert ledger[population]["studies_in_both_strata_left_out"] == 1
    assert (ledger["feces"]["studies"], ledger["other"]["studies"]) == (5, 6)
    assert (ledger["feces"]["comparisons"], ledger["other"]["comparisons"]) == (6, 6)
    studies = baseline.pairs.groupby(level="study_id").mean()
    feces_only, other_only = ["S01", "S02", "S07", "S09"], ["S04", "S05", "S06", "S08", "S10"]
    assert rows.studies.tolist() == [4] * len(TRAITS)
    assert rows.reference_studies.tolist() == [5] * len(TRAITS)
    assert rows.comparisons.tolist() == [5] * len(TRAITS)
    assert rows.reference_comparisons.tolist() == [5] * len(TRAITS)
    probabilities = []
    for trait in TRAITS:
        first = studies.loc[feces_only, trait].to_numpy()
        second = studies.loc[other_only, trait].to_numpy()
        expected = stats.ttest_ind(first, second, equal_var=False)
        assert rows.t_statistic[trait] == pytest.approx(float(expected.statistic))
        assert rows.p_value[trait] == pytest.approx(float(expected.pvalue))
        assert rows.mean_difference[trait] == pytest.approx(first.mean() - second.mean())
        probabilities.append(float(expected.pvalue))
    np.testing.assert_allclose(rows.q_by, stats.false_discovery_control(probabilities, method="by"))


def test_welch_rows_refuse_a_shared_study_and_mark_thin_groups_untestable() -> None:
    traits = list(TRAITS)
    first = pd.DataFrame(1.0, index=["S1", "S2"], columns=traits)
    first.iloc[0] = 2.0
    with pytest.raises(ValueError, match="share a study"):
        contrasts.welch_rows(first, first, traits, comparisons=2, reference_comparisons=2)
    single = pd.DataFrame(1.0, index=["S3"], columns=traits)
    rows = contrasts.welch_rows(first, single, traits, comparisons=2, reference_comparisons=1)
    assert set(rows.status) == {"untestable"}
    assert set(rows.reason) == {"insufficient_support"}
    assert rows[["p_value", "q_by", "q_bh"]].isna().all().all()
    flat = pd.DataFrame(1.0, index=["S4", "S5"], columns=traits)
    other = pd.DataFrame(3.0, index=["S6", "S7"], columns=traits)
    assert set(
        contrasts.welch_rows(flat, other, traits, comparisons=2, reference_comparisons=2).reason
    ) == {"insufficient_variance"}


def test_family_columns_must_be_the_declared_family() -> None:
    frame = pd.DataFrame(
        [[0.1, 0.2]],
        index=pd.MultiIndex.from_tuples([("S1", "E1")], names=["study_id", "experiment_id"]),
        columns=list(TRAITS[:2]),
    )
    with pytest.raises(ValueError, match="differ from the declared trait family"):
        contrasts.study_t_rows(frame, TRAITS)
    with pytest.raises(ValueError, match="differ from the declared trait family"):
        contrasts.study_t_rows(frame[list(reversed(TRAITS[:2]))], TRAITS[:2])


def test_rank_ladder_covers_every_declared_rank_and_orders_the_floors() -> None:
    assert set(RANK_LADDER) == {rank.value for rank in TaxonomicRankEnum}
    assert len(set(RANK_LADDER)) == len(RANK_LADDER)
    family, genus = keeps_rank("family"), keeps_rank("genus")
    assert [rank for rank in RANK_LADDER if not family(rank)] == [
        "superkingdom",
        "phylum",
        "class",
        "order",
    ]
    assert [rank for rank in RANK_LADDER if not genus(rank)] == [
        "superkingdom",
        "phylum",
        "class",
        "order",
        "family",
    ]
    assert RANK_FLOORS == {"family_or_below": "family", "genus_or_below": "genus"}
    for rank in ("", "kingdom", "Genus"):
        with pytest.raises(ValueError, match="outside the declared ladder"):
            genus(rank)


def filtered_lists(floor: str) -> dict[tuple[str, str, str], tuple[int, ...]]:
    """Hand-built lists after the rank filter, keeping pairs with two annotated lists."""
    kept_ranks = RANK_LADDER[RANK_LADDER.index(floor) :]
    lists = {}
    for pair in sorted(PAIRED):
        _site, _host, increased, decreased = COMPARISONS[pair]
        sides = {
            direction: expected_counts(
                tuple(taxon for taxon in taxa if taxon_rank(taxon) in kept_ranks)
            )
            for direction, taxa in (("inc", increased), ("dec", decreased))
        }
        if all(sum(counts) > 0 for counts in sides.values()):
            lists.update({(*pair, direction): counts for direction, counts in sides.items()})
    return lists


def test_rank_filter_drops_pairs_with_an_emptied_list(baseline: Baseline) -> None:
    output = RUNS["reported_rank"].build(baseline)
    ledger = {entry["population"]: entry for entry in output.populations}
    # Phylum-only list, and the list that had no annotation before any filter.
    assert ledger["family_or_below"]["comparisons"] == 10
    assert ledger["family_or_below"]["comparisons_left_out"] == 2
    # The genus floor also empties the list that held only family-rank taxa.
    assert ledger["genus_or_below"]["comparisons"] == 9
    assert ledger["genus_or_below"]["comparisons_left_out"] == 3
    assert ledger["family_or_below"]["studies"] == 8
    assert ledger["genus_or_below"]["studies"] == 7
    for name, floor in RANK_FLOORS.items():
        lists = filtered_lists(floor)
        pairs = {key[:2] for key in lists}
        assert ("S06", "E1") not in pairs
        assert ("S08", "E1") not in pairs
        assert (("S07", "E1") in pairs) == (floor == "family")
        rows = cell(output.table, name, "population_lists", "study_t")
        assert rows.comparisons.tolist() == [len(pairs)] * len(TRAITS)
        assert rows.studies.tolist() == [len({study for study, _ in pairs})] * len(TRAITS)
        # Counts are rebuilt from the kept taxa only, and z scores refitted on the kept lists.
        expected = oracle_study_values(lists)
        np.testing.assert_allclose(rows.study_mean_delta_z, expected.mean(), rtol=1e-10, atol=1e-12)
        for trait in TRAITS:
            if rows.status[trait] == "tested":
                assert rows.p_value[trait] == pytest.approx(oracle_t(expected[trait].to_numpy()))
    assert ledger["family_or_below"]["reported_taxa_in_lists"] == 38
    assert ledger["family_or_below"]["reported_taxa_in_lists_left_out"] == 3
    assert ledger["genus_or_below"]["reported_taxa_in_lists_left_out"] == 8


def test_rank_filter_changes_a_list_that_keeps_some_taxa() -> None:
    # A kept comparison loses its family-rank taxon at the genus floor only.
    assert filtered_lists("family")[("S01", "E1", "dec")] == expected_counts(("t_sp2", "t_fam1"))
    assert filtered_lists("genus")[("S01", "E1", "dec")] == expected_counts(("t_sp2",))
    assert MATRIX["t_fam1"][0] == "family"


def test_rank_run_refuses_a_rank_outside_the_ladder(parent: SyntheticParent) -> None:
    write_reported(parent.paths["reported_taxa"], ranks={"t_gen2": ""})
    parent.rebind()
    baseline = check_release(parent.bundle, load_inputs(parent.bundle))
    with pytest.raises(ValueError, match="outside the declared ladder"):
        RUNS["reported_rank"].build(baseline)


def test_complete_pairs_leave_out_comparisons_with_a_zero_total_list(baseline: Baseline) -> None:
    output = RUNS["complete_pairs"].build(baseline)
    (entry,) = output.populations
    assert (entry["comparisons"], entry["studies"], entry["comparisons_left_out"]) == (11, 9, 1)
    kept = PAIRED - {("S08", "E1")}
    refit = oracle_study_values(bound_lists(kept))
    rows = cell(output.table, "both_lists_annotated", "population_lists", "study_t")
    np.testing.assert_allclose(rows.study_mean_delta_z, refit.mean(), rtol=1e-10, atol=1e-12)
    fitted = cell(output.table, "both_lists_annotated", "all_lists", "study_t")
    all_lists = baseline.pairs.loc[[pair in kept for pair in baseline.pairs.index]]
    np.testing.assert_allclose(
        fitted.study_mean_delta_z, all_lists.groupby(level="study_id").mean().mean(), rtol=1e-12
    )
    assert (fitted.comparisons == 11).all()
    assert (fitted.studies == 9).all()
    assert len(output.table) == 2 * len(TRAITS)


def test_runs_refuse_a_changed_site_spelling(parent: SyntheticParent) -> None:
    write_experiments(parent.paths["experiments"], sites={("S04", "E1"): " Feces "})
    parent.rebind()
    parent.release()
    baseline = check_release(parent.bundle, load_inputs(parent.bundle))
    with pytest.raises(ValueError, match="non-canonical stool body_site"):
        RUNS["site_strata"].build(baseline)


def test_correction_families_named_by_the_runs_are_registered() -> None:
    registry = json.loads(
        (REPOSITORY / "methods" / "multiple_testing_families.yaml").read_text(encoding="utf-8")
    )
    registered = {family["family_id"]: family for family in registry["families"]}
    assert set(FAMILY_IDS.values()) <= set(registered)
    for run in RUNS.values():
        named = run.policies["correction_families"]
        assert named == {test: FAMILY_IDS[test] for test in named}
        for identifier in named.values():
            outputs = {output["file"] for output in registered[identifier]["outputs"]}
            assert f"{run.name}.tsv" in outputs
    assert set(RUNS["site_strata"].policies["correction_families"]) == set(FAMILY_IDS)


def test_population_is_the_parents_human_paired_comparisons(baseline: Baseline) -> None:
    whole = set(baseline.pairs.index)
    assert whole == PAIRED
    assert ("S11", "E1") not in whole
    assert ("S12", "E1") not in whole
    assert all(COMPARISONS[pair][1] == HUMAN for pair in whole)
    assert sorted(RUNS) == ["complete_pairs", "reported_rank", "site_strata"]
