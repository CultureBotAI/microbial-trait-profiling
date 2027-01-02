"""Checks on sensitivity outputs, populations and failure gates (#2952, #2953)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mtp.anatomical_15site_cooccurrence import SHARED_14_TRAITS, count_recorded_conditions
from mtp.sensitivity_runs import joint, lineage, oxygen, regional, stage
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs
from mtp.sensitivity_runs.runs import check_partition
from mtp.trait_guilds import Profile


def test_extended_runs_are_opt_in() -> None:
    assert list(stage.RUN_NAMES) == stage.selected_runs(None)
    for name in (regional.NAME, joint.NAME, oxygen.NAME, lineage.NAME):
        assert stage.selected_runs([name]) == [name]
        assert name not in stage.selected_runs(None)


def test_archive_rejects_changed_values_or_incomplete_trait_family() -> None:
    index = pd.MultiIndex.from_tuples(
        [("p", "1"), ("p", "2"), ("q", "3")], names=["study_id", "experiment_id"]
    )
    pairs = pd.DataFrame({"a": [1.0, 2.0, 3.0], "b": [1.0, 1.0, 4.0]}, index=index)
    saved = pd.DataFrame(
        {"effect": [2.0, 2.0], "pairs": [3, 3], "studies": [2, 2]}, index=["b", "a"]
    )
    lineage.check_archived_means(pairs, saved)
    with pytest.raises(GateMismatch):
        lineage.check_archived_means(pairs, saved.iloc[:1])
    with pytest.raises(GateMismatch):
        lineage.check_archived_means(pairs, saved.assign(effect=[1.90, 2.0]))


def test_vote_ties_are_not_opposite_and_expectations_use_matching_denominator() -> None:
    # Half of each margin aligns. One study ties on all three traits.
    aligned = pd.DataFrame([[1, 1, 1], [1, 1, -1], [-1, -1, 1], [0, 0, 0]])
    row = joint.joint_counts(aligned)
    assert (row["studies"], row["all_three"], row["at_least_two"], row["none"]) == (4, 1, 2, 1)
    assert (row["any_tie"], row["all_opposite"]) == (1, 0)
    assert row["expected_all_three"] == row["expected_none"] == 0.5
    assert row["expected_at_least_two"] == 2.0


def test_joint_pairwise_support_excludes_only_the_ties_in_that_pair() -> None:
    values = pd.DataFrame(
        [[1, -1, -1], [1, 1, 1], [-1, 1, -1], [-1, -1, 1], [0, 1, 1]],
        columns=list(joint.DIRECTIONS),
    )
    rows = joint._summarize(values)
    assert [row["studies"] for row in rows[:2]] == [5, 4]
    fisher = [row for row in rows if row["test"] == "fisher"]
    assert [row["studies"] for row in fisher] == [4, 4, 5]
    assert fisher[0]["odds_ratio"] == 1
    assert fisher[0]["p_value"] == 1
    assert rows[0]["all_three"] == 1
    assert rows[0]["all_opposite"] == 0


def test_joint_rank_correlation_uses_votes_only_on_the_vote_basis() -> None:
    values = pd.DataFrame(
        [[0.1, 0.2, 1], [0.2, 0.1, 1], [-0.1, -0.2, 1], [-0.2, -0.1, 1]],
        columns=list(joint.DIRECTIONS),
    )
    continuous = joint._summarize(values)
    votes = joint._summarize(values, vote_basis=True)
    assert next(r["rho"] for r in continuous if r["test"] == "spearman") == pytest.approx(0.6)
    assert next(r["rho"] for r in votes if r["test"] == "spearman") == pytest.approx(1)
    # Retain the zero votes as the middle rank, including at the sign-test tolerance.
    values.loc[4] = [1e-12, -1e-12, 1]
    ties = joint._summarize(values, vote_basis=True)
    first = next(r for r in ties if r["test"] == "spearman")
    assert first["studies"] == 5
    assert first["rho"] == pytest.approx(1)
    assert next(r["studies"] for r in ties if r["test"] == "fisher") == 4
    assert ties[0]["any_tie"] == 1


def test_oxygen_reconstruction_unions_strains_and_multiple_paths(tmp_path: Path) -> None:
    path = tmp_path / "graph.tsv"
    text = (
        "id\tsubject\tpredicate\tobject\n"
        "a\tNCBITaxon:2\tbiolink:subclass_of\tNCBITaxon:1\n"
        "b\tNCBITaxon:3\tbiolink:subclass_of\tNCBITaxon:1\n"
        "c\tNCBITaxon:2\tbiolink:subclass_of\tNCBITaxon:3\n"
        "d\tkgmicrobe.strain:s\tbiolink:subclass_of\tNCBITaxon:2\n"
        "e\tkgmicrobe.strain:s\tbiolink:has_phenotype\tMETPO:1000605\n"
        "f\tNCBITaxon:2\tbiolink:has_phenotype\tMETPO:1000612\n"
        "g\tNCBITaxon:3\tbiolink:has_phenotype\tMETPO:1000602\n"
    )
    path.write_text(text, encoding="utf-8")
    matrix = {"NCBITaxon:1": np.array([1, 1]), "NCBITaxon:2": np.array([1, 0])}
    columns = [oxygen.FAC, "METPO:1000602"]
    groups = {"facultative": columns[:1], "aerobic": columns[1:]}
    assert oxygen.check_oxygen(path, matrix, columns, groups)["verified_cells"] == 4
    path.write_text(text.replace("g\tNCBITaxon:3", "g\tNCBITaxon:4"), encoding="utf-8")
    with pytest.raises(GateMismatch, match="Oxygen reconstruction"):
        oxygen.check_oxygen(path, matrix, columns, groups)


def test_oxygen_rules_tie_before_binarizing_and_preserve_nonoxygen_traits() -> None:
    raw = {"x": np.array([2, 3, 5, 9]), "y": np.array([4, 3, 5, 2])}
    groups = {"first": [0, 1], "second": [2]}
    assert oxygen.leading(raw["x"], groups) == ["first", "second"]
    assert oxygen.leading(np.zeros(4, dtype=np.int64), groups) == []
    majority = oxygen.apply_rule(raw, groups, "majority")
    assert majority["x"].tolist() == [2, 3, 5, 9]
    assert majority["y"].tolist() == [4, 3, 0, 2]
    for mode in ("presence", "majority_presence"):
        result = oxygen.apply_rule(raw, groups, mode)
        assert set(np.concatenate(list(result.values()))) <= {0, 1}
        assert result["y"][2] == (mode == "presence")
    assert raw["y"].tolist() == [4, 3, 5, 2]


def _population() -> Baseline:
    # Shared study s0 contributes to each site but cannot enter either Welch arm.
    traits = tuple(SHARED_14_TRAITS)
    keys = [
        (f"s{i}", f"e{side}-{i}")
        for side in range(2)
        for i in ([0, 1, 2, 3] if side == 0 else [0, 4, 5, 6])
    ]
    sites = dict(zip(keys, ["Feces"] * 4 + ["Saliva"] * 4, strict=True))
    index = pd.MultiIndex.from_tuples(keys, names=["study_id", "experiment_id"])
    pairs = pd.DataFrame(
        np.tile(np.arange(8, dtype=float)[:, None], (1, len(traits))),
        index=index,
        columns=list(traits),
    )
    profiles = tuple(
        Profile(s, e, d, "test", sites[s, e], dict.fromkeys(traits, 1), len(traits))
        for s, e in keys
        for d in ("inc", "dec")
    )
    inputs = BoundInputs(
        traits=traits,
        labels=dict(zip(traits, traits, strict=True)),
        profiles=pd.DataFrame(),
        screen_profiles=profiles,
        body_sites=sites,
        conditions=pd.DataFrame({"condition": ["test"] * 8}, index=index),
        reported={},
        matrix={},
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    return Baseline(inputs=inputs, pairs=pairs)


def test_region_population_disjoint_and_welch_drops_overlap(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    base = _population()
    targets = {regional.STOOL: (8, 4, 1), "Saliva": (8, 4, 1)}
    monkeypatch.setattr(regional, "REGION_TARGETS", targets)
    regions = regional.regions(base)
    stool, saliva = regions[regional.STOOL], regions["Saliva"]
    assert stool.isdisjoint(saliva)
    with pytest.raises(ValueError, match="share a comparison"):
        check_partition({"a": stool, "b": stool | saliva}, list(base.pairs.index))
    difference = regional._contrast(base, saliva, stool, list(base.inputs.traits))
    assert (difference.studies == 3).all()
    assert (difference.reference_studies == 3).all()
    assert (difference.shared_studies_excluded == 1).all()
    np.testing.assert_allclose(difference.mean_difference, 4.0)
    targets["Saliva"] = (8, 5, 1)
    with pytest.raises(GateMismatch, match="population"):
        regional.regions(base)


def test_region_gate_ignores_blank_and_whitespace_conditions_like_released_targets(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    base = _population()
    base.inputs.conditions["condition"] = [
        "",
        " ",
        "",
        "\t",
        "alpha",
        "",
        "alpha",
        "   ",
    ]
    tsv_path = tmp_path / "paired_metadata.tsv"
    frame = base.inputs.conditions.reset_index()
    frame["body_site"] = [base.inputs.body_sites[pair] for pair in base.pairs.index]
    frame.to_csv(tsv_path, sep="\t", index=False)

    # Released targets in anatomical_15site_cooccurrence come from default pd.read_csv,
    # where empty cells parse as NaN and are excluded from condition counts.
    parsed_na = pd.read_csv(tsv_path, sep="\t")
    stool_na = parsed_na[parsed_na["body_site"] == "Feces"]["condition"]
    saliva_na = parsed_na[parsed_na["body_site"] == "Saliva"]["condition"]
    assert count_recorded_conditions(stool_na) == 0
    assert count_recorded_conditions(saliva_na) == 1

    monkeypatch.setattr(
        regional,
        "REGION_TARGETS",
        {regional.STOOL: (8, 4, 0), "Saliva": (8, 4, 1)},
    )
    assigned = regional.regions(base)
    assert len(assigned[regional.STOOL]) == 4
    assert len(assigned["Saliva"]) == 4

    monkeypatch.setattr(
        regional,
        "REGION_TARGETS",
        {regional.STOOL: (8, 4, 0), "Saliva": (8, 4, 2)},
    )
    with pytest.raises(GateMismatch, match="Region population differs for Saliva"):
        regional.regions(base)


def test_region_gate_checks_votes_and_declared_family(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(
        regional, "REGION_TARGETS", {regional.STOOL: (8, 4, 1), "Saliva": (8, 4, 1)}
    )
    reference = pd.DataFrame.from_records(
        [
            {
                "anatomical_region": name,
                "trait_id": trait,
                "studies": 4,
                "comparisons": 4,
                "arm_a_mean_dz": mean,
                "arm_c_n_up": 0,
                "arm_c_n_scored": 0,
            }
            for name, mean in ((regional.STOOL, 1.5), ("Saliva", 5.5))
            for trait in regional.CORE_TRAITS[:4]
        ]
    )
    path = tmp_path / "cells.tsv"
    reference.to_csv(path, sep="\t", index=False)
    monkeypatch.setattr(regional, "REGIONAL_TABLE", path)
    result = regional.build_regional(_population())
    assert result.counts["verified_cells"] == 8
    table = result.table
    assert set(table.family_size.dropna()) == {6}
    assert table.q_bh.notna().sum() == 12
    assert table[table.population == regional.STOOL].q_bh.isna().all()
    # The published ocular lignin value rounds to -0.6138, not the adjacent -0.6139.
    means = table.loc[table.test == "study_t"].copy()
    first = (means.population == regional.STOOL) & (means.trait == reference.loc[0, "trait_id"])
    means.loc[first, "comparison_mean_delta_z"] = -0.6138494810980337
    boundary = reference.copy()
    boundary.loc[0, "arm_a_mean_dz"] = -0.6138
    regional.verify_cells(means, boundary)
    boundary.loc[0, "arm_a_mean_dz"] = -0.6139
    with pytest.raises(GateMismatch, match="Regional comparisons"):
        regional.verify_cells(means, boundary)
    reference.loc[0, "arm_c_n_up"] = 1
    reference.to_csv(path, sep="\t", index=False)
    with pytest.raises(GateMismatch, match="votes"):
        regional.build_regional(_population())
