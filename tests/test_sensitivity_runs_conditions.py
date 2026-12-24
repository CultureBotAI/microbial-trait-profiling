"""Condition sets, left-out references and the condition-by-trait run (#2952, #2953)."""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from mtp.condition_harmonization import (
    GROUP_NAMES,
    HIV_VS_CONTROL,
    MIXED_SUPPORT,
    NEITHER,
    read_audit,
)
from mtp.sensitivity_runs.conditions import (
    ADDITIONAL_TRAITS,
    CONDITION_COLUMNS,
    CONDITION_FAMILY_IDS,
    CONDITION_RUN_NAMES,
    DIRECTION_COUNT,
    EQUAL_COMPARISONS,
    EQUAL_STUDIES,
    LEFT_OUT,
    LEFT_OUT_COLUMNS,
    STOOL_CONDITIONS,
    TEST_KRUSKAL,
    TRAIT_LIST,
    ConditionSet,
    Declarations,
    _direction_counts,
    build_condition_left_out,
    build_stool_conditions,
    condition_runs,
    default_declarations,
    direction,
    stool_conditions,
    variance_components,
    weighted_means,
)
from mtp.sensitivity_runs.contrasts import TEST_STUDY_T, TEST_WELCH, population_contrasts
from mtp.sensitivity_runs.gate import Baseline
from mtp.sensitivity_runs.inputs import BoundInputs
from mtp.trait_guilds import Profile
from mtp.trait_lists import DeclaredTraitList

REPOSITORY = Path(__file__).resolve().parents[1]
TRAITS = ("METPO:9100001", "METPO:9100002", "METPO:9100003", "METPO:9100004")
# Three declared traits and one additional trait.
DECLARED = Declarations(
    DeclaredTraitList(TRAITS[:3], "made_up_list.txt", "0" * 64),
    additional_traits=TRAITS[3:],
    condition_sets=(ConditionSet("most-comparisons", 2), ConditionSet("min-studies", 4)),
    minimum_studies=3,
    count_floors=(3, 4),
    contrast_minimum=4,
)


class Comparison(NamedTuple):
    study: str
    experiment: str
    condition: str
    site: str
    increased: tuple[int, ...]
    decreased: tuple[int, ...]
    groups: tuple[str, str] = ("controls", "cases")


def draw(layout: Sequence[tuple[str, str, Sequence[int], int]]) -> list[Comparison]:
    """Comparisons with fixed pseudo-random counts: condition, site, studies, repeats."""
    random = np.random.default_rng(20261222)
    rows = []
    for condition, site, studies, repeats in layout:
        for study in studies:
            for repeat in range(repeats):
                counts = random.integers(1, 9, size=(2, len(TRAITS)))
                rows.append(
                    Comparison(
                        f"S{study:02d}",
                        f"S{study:02d}-{condition}-{site}-{repeat}",
                        condition,
                        site,
                        tuple(int(value) for value in counts[0]),
                        tuple(int(value) for value in counts[1]),
                    )
                )
    return rows


LAYOUT: list[tuple[str, str, Sequence[int], int]] = [
    ("Alpha", "Feces", range(1, 6), 1),
    ("Beta", "Feces", range(11, 14), 3),
    ("Gamma", "Feces", range(21, 25), 1),
    ("Delta", "Feces", range(31, 33), 4),
    ("", "Feces", range(51, 55), 1),
    # Alpha outside stool; study 5 also has a stool comparison of Alpha.
    ("Alpha", "Saliva", range(5, 8), 2),
    # Study 1 compares a second condition in stool.
    ("Gamma", "Feces", range(1, 2), 1),
    ("Zeta", "Skin", range(61, 66), 1),
]


def build_baseline(rows: Sequence[Comparison]) -> Baseline:
    """A gate-free baseline over made-up comparisons, with Delta-z from the shared adapter."""
    records = [
        {
            "study_id": row.study,
            "experiment_id": row.experiment,
            "inc_dec": side,
            **dict(zip(TRAITS, counts, strict=True)),
        }
        for row in rows
        for side, counts in (("inc", row.increased), ("dec", row.decreased))
    ]
    profiles = pd.DataFrame.from_records(records)
    conditions = pd.DataFrame(
        {
            "study_id": [row.study for row in rows],
            "experiment_id": [row.experiment for row in rows],
            "condition": [row.condition for row in rows],
            **{name: [row.groups[side] for row in rows] for side, name in enumerate(GROUP_NAMES)},
        }
    ).set_index(["study_id", "experiment_id"])
    inputs = BoundInputs(
        traits=TRAITS,
        labels={trait: f"label of {trait}" for trait in TRAITS},
        profiles=profiles,
        screen_profiles=tuple(
            Profile(
                study_id=str(record["study_id"]),
                experiment_id=str(record["experiment_id"]),
                inc_dec=str(record["inc_dec"]),
                condition="",
                body_site="",
                guild_counts={trait: int(str(record[trait])) for trait in TRAITS},
                total=sum(int(str(record[trait])) for trait in TRAITS),
            )
            for record in records
        ),
        body_sites={(row.study, row.experiment): row.site for row in rows},
        conditions=conditions,
        reported={},
        matrix={},
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    return Baseline(inputs=inputs, pairs=population_contrasts(profiles, TRAITS))


@pytest.fixture
def rows() -> list[Comparison]:
    return draw(LAYOUT)


@pytest.fixture
def baseline(rows: list[Comparison]) -> Baseline:
    return build_baseline(rows)


def records(table: pd.DataFrame) -> list[dict[str, Any]]:
    return [{str(key): value for key, value in row.items()} for row in table.to_dict("records")]


def by_hand(baseline: Baseline, experiments: set[str], weighting: str) -> pd.Series:
    """Mean Delta-z of named comparisons, written out without the module's helpers."""
    table = baseline.pairs.reset_index()
    kept = table[table["experiment_id"].isin(experiments)]
    if weighting == EQUAL_STUDIES:
        kept = kept.groupby("study_id", as_index=False)[list(TRAITS)].mean()
    return kept[list(TRAITS)].mean()


def test_condition_set_rules_are_parsed_and_named() -> None:
    assert ConditionSet.parse("most-comparisons:7") == ConditionSet("most-comparisons", 7)
    assert ConditionSet.parse("min-studies:10").name == "min-studies:10"
    for text in ("", "min-studies", "min-studies:0", "most-studies:3", "min-studies:-2"):
        with pytest.raises(ValueError, match="Condition set is not"):
            ConditionSet.parse(text)


def test_condition_sets_select_by_their_own_unit_and_keep_ties(baseline: Baseline) -> None:
    strata = stool_conditions(baseline).strata
    # Beta has nine comparisons in three studies, Delta eight in two.
    assert ConditionSet("most-comparisons", 2).select(strata) == ["Beta", "Delta"]
    # Alpha and Gamma both have five studies; ties are kept and ordered by name.
    assert ConditionSet("min-studies", 5).select(strata) == ["Alpha", "Gamma"]
    assert ConditionSet("min-studies", 3).select(strata) == ["Alpha", "Gamma", "Beta"]
    for unfilled in (ConditionSet("min-studies", 6), ConditionSet("most-comparisons", 5)):
        with pytest.raises(ValueError, match="do not fill the declared set"):
            unfilled.select(strata)


def test_strata_hold_exact_stool_comparisons_and_named_holds_every_site(
    baseline: Baseline,
) -> None:
    conditions = stool_conditions(baseline)
    assert set(conditions.strata) == {"Alpha", "Beta", "Gamma", "Delta"}
    sites = baseline.inputs.body_sites
    assert {sites[pair] for kept in conditions.strata.values() for pair in kept} == {"Feces"}
    assert {sites[pair] for pair in conditions.named["Alpha"]} == {"Feces", "Saliva"}
    assert len(conditions.named["Alpha"]) == len(conditions.strata["Alpha"]) + 6
    # Comparisons without a recorded condition stay in the stool population only.
    assert "" not in conditions.named
    assert len(conditions.feces) == sum(map(len, conditions.strata.values())) + 4


def audited() -> list[Comparison]:
    """Audited HIV comparisons of three scopes and both recorded names, all set in stool."""
    audit = read_audit().reset_index()
    chosen = pd.concat(
        [
            audit[(audit["scope"] == HIV_VS_CONTROL) & (audit["condition"] == name)].head(2)
            for name in ("HIV infection", "Human immunodeficiency virus")
        ]
        + [audit[audit["scope"] == scope].head(1) for scope in (NEITHER, MIXED_SUPPORT)]
    )
    drawn = draw([("HIV", "Feces", range(70, 70 + len(chosen)), 1)])
    return [
        row._replace(
            experiment=str(record["experiment_id"]),
            condition=str(record["condition"]),
            groups=(str(record[GROUP_NAMES[0]]), str(record[GROUP_NAMES[1]])),
        )
        for row, record in zip(drawn, chosen.to_dict("records"), strict=True)
    ]


def test_aliased_labels_join_one_stratum_and_other_scopes_are_only_left_out(
    rows: list[Comparison],
) -> None:
    baseline = build_baseline([*rows, *audited()])
    conditions = stool_conditions(baseline)
    assert "Human immunodeficiency virus" not in conditions.named
    assert len(conditions.strata["HIV infection"]) == 4
    # The within-scope and mixed-support comparisons still name the condition.
    assert len(conditions.named["HIV infection"]) == 6
    assert conditions.strata["HIV infection"] < conditions.named["HIV infection"]
    contrasts = build_stool_conditions(baseline, DECLARED).table
    welch = contrasts[(contrasts.test == TEST_WELCH) & (contrasts.population == "HIV infection")]
    stool = {study for study, _ in conditions.feces}
    named = {study for study, _ in conditions.named["HIV infection"]}
    assert set(welch.studies) == {4}
    assert set(welch.reference_studies) == {len(stool - named)}


def test_an_unaudited_aliased_comparison_stops_the_run(rows: list[Comparison]) -> None:
    unknown = rows[0]._replace(experiment="not-audited", condition="HIV infection")
    with pytest.raises(ValueError, match="does not cover 1 experiments"):
        stool_conditions(build_baseline([*rows[1:], unknown]))


def test_direction_has_a_floor_and_refuses_a_missing_mean() -> None:
    assert [direction(value) for value in (0.2, -0.2, 0.0, 1e-13, -1e-13)] == [1, -1, 0, 0, 0]
    with pytest.raises(ValueError, match="not finite"):
        direction(float("nan"))


def test_weightings_differ_when_studies_have_unequal_comparisons(baseline: Baseline) -> None:
    pairs = baseline.pairs
    experiments = set(pairs.index.get_level_values("experiment_id"))
    for weighting in (EQUAL_STUDIES, EQUAL_COMPARISONS):
        np.testing.assert_allclose(
            weighted_means(pairs, weighting), by_hand(baseline, experiments, weighting), atol=1e-14
        )
    assert not np.allclose(
        weighted_means(pairs, EQUAL_STUDIES), weighted_means(pairs, EQUAL_COMPARISONS)
    )
    with pytest.raises(ValueError, match="Unknown weighting"):
        weighted_means(pairs, "equal_taxa")
    with pytest.raises(ValueError, match="at least one comparison"):
        weighted_means(pairs.iloc[:0], EQUAL_STUDIES)


def test_reference_is_estimated_without_any_comparison_of_the_condition(
    baseline: Baseline, rows: list[Comparison]
) -> None:
    output = build_condition_left_out(baseline, DECLARED)
    table = output.table
    assert list(table.columns) == LEFT_OUT_COLUMNS
    # Two sets of two conditions, two weightings, two references and the declared list only.
    assert len(table) == 2 * 2 * 2 * 2 * 3
    assert list(dict.fromkeys(table.trait)) == list(TRAITS[:3])
    assert list(dict.fromkeys(table.condition_set)) == ["most-comparisons:2", "min-studies:4"]
    released = by_hand(baseline, {row.experiment for row in rows}, EQUAL_STUDIES)
    for cell in records(table):
        inside = {
            row.experiment
            for row in rows
            if row.condition == cell["condition"] and row.site == "Feces"
        }
        rest = {
            row.experiment
            for row in rows
            if row.condition != cell["condition"]
            and (cell["reference_population"] == "all_sites" or row.site == "Feces")
        }
        value = by_hand(baseline, inside, str(cell["weighting"]))[cell["trait"]]
        reference = by_hand(baseline, rest, str(cell["weighting"]))[cell["trait"]]
        assert cell["condition_mean_delta_z"] == pytest.approx(value, abs=1e-12)
        assert cell["reference_mean_delta_z"] == pytest.approx(reference, abs=1e-12)
        assert (cell["comparisons"], cell["reference_comparisons"]) == (len(inside), len(rest))
        assert cell["released_direction"] == np.sign(released[cell["trait"]])
        assert cell["reestimated_direction"] == np.sign(reference)
        assert cell["matches_released_direction"] == (
            np.sign(value) == np.sign(released[cell["trait"]])
        )
        assert cell["matches_reestimated_direction"] == (np.sign(value) == np.sign(reference))


def test_leaving_a_dominant_condition_out_turns_the_reference_and_the_match() -> None:
    up, down = (9, 1, 1, 1), (1, 9, 1, 1)
    # Alpha alone makes the first trait rise in the whole population.
    rows = [Comparison(f"S{i}", f"E{i}", "Alpha", "Feces", up, down) for i in range(6)]
    rows += [Comparison(f"T{i}", f"F{i}", "Beta", "Feces", down, up) for i in range(4)]
    declared = Declarations(
        DeclaredTraitList(TRAITS[:2], "made_up_list.txt", "0" * 64),
        condition_sets=(ConditionSet("min-studies", 4),),
    )
    output = build_condition_left_out(build_baseline(rows), declared)
    cells = output.table[output.table.trait == TRAITS[0]].groupby("condition").first()
    assert cells.released_direction.to_dict() == {"Alpha": 1, "Beta": 1}
    assert cells.reestimated_direction.to_dict() == {"Alpha": -1, "Beta": 1}
    assert cells.matches_released_direction.to_dict() == {"Alpha": True, "Beta": False}
    assert cells.matches_reestimated_direction.to_dict() == {"Alpha": False, "Beta": False}
    summary = output.counts["condition_sets"]["min-studies:4"]
    assert summary["conditions"] == ["Alpha", "Beta"]
    assert [
        (
            entry["cells"],
            entry["matches_released_direction"],
            entry["matches_reestimated_direction"],
            entry["cells_with_a_changed_match"],
            entry["cells_with_a_changed_reference_direction"],
        )
        for entry in summary["matches"]
    ] == [(4, 2, 0, 2, 2)] * 4


def test_condition_cells_report_the_study_means_their_interval_and_votes(
    baseline: Baseline, rows: list[Comparison]
) -> None:
    output = build_stool_conditions(baseline, DECLARED)
    table = output.table
    assert list(table.columns) == CONDITION_COLUMNS
    cells = table[table.test == TEST_STUDY_T]
    # Delta has two studies and stays out; the additional trait is in.
    assert list(dict.fromkeys(cells.population)) == ["Alpha", "Gamma", "Beta"]
    assert len(cells) == 3 * len(TRAITS)
    for cell in records(cells):
        kept = [row for row in rows if row.condition == cell["population"] and row.site == "Feces"]
        column = TRAITS.index(str(cell["trait"]))
        pairs = baseline.pairs.reset_index()
        pairs = pairs[pairs.experiment_id.isin([row.experiment for row in kept])]
        studies = pairs.groupby("study_id")[cell["trait"]].mean()
        expected = stats.ttest_1samp(studies, 0.0)
        interval = expected.confidence_interval(0.95)
        assert (cell["comparisons"], cell["studies"]) == (len(kept), len(studies))
        assert cell["study_mean_delta_z"] == pytest.approx(studies.mean())
        assert cell["p_value"] == pytest.approx(expected.pvalue)
        assert (cell["ci95_low"], cell["ci95_high"]) == pytest.approx((interval.low, interval.high))
        votes: dict[str, list[float]] = {}
        for row in kept:
            share = row.increased[column] / sum(row.increased)
            votes.setdefault(row.study, []).append(
                share - row.decreased[column] / sum(row.decreased)
            )
        means = [float(np.mean(values)) for values in votes.values()]
        assert cell["studies_up"] == sum(value > 1e-12 for value in means)
        assert cell["studies_down"] == sum(value < -1e-12 for value in means)
        assert cell["studies_up"] + cell["studies_down"] + cell["studies_tied"] == len(means)
    assert output.counts["conditions"] == 3
    assert output.counts["stool_conditions_before_the_study_minimum"] == 4
    assert output.counts["studies_in_more_than_one_condition"] == 1
    assert output.counts["stool_studies"] == len({row.study for row in rows if row.site == "Feces"})
    assert [entry["population"] for entry in output.populations] == ["Alpha", "Gamma", "Beta"]


def test_each_test_is_corrected_over_all_of_its_rows(baseline: Baseline) -> None:
    table = build_stool_conditions(baseline, DECLARED).table
    expected = {TEST_STUDY_T: 3 * 4, TEST_WELCH: 2 * 4, TEST_KRUSKAL: 4}
    for test, size in expected.items():
        family = table[table.test == test]
        assert len(family) == size
        assert set(family.family_size) == {size}
        assert set(family.correction_family) == {CONDITION_FAMILY_IDS[test]}
        for column, method in (("q_bh", "bh"), ("q_by", "by")):
            np.testing.assert_allclose(
                family[column], stats.false_discovery_control(family.p_value, method=method)
            )
    counted = table[table.test == DIRECTION_COUNT]
    assert (
        counted[["p_value", "q_bh", "q_by", "family_size", "correction_family"]].isna().all().all()
    )


def test_direction_counts_use_the_declared_floors(baseline: Baseline) -> None:
    table = build_stool_conditions(baseline, DECLARED).table
    cells = table[table.test == TEST_STUDY_T]
    counted = table[table.test == DIRECTION_COUNT]
    assert len(counted) == 2 * len(TRAITS)
    released = np.sign(weighted_means(baseline.pairs, EQUAL_STUDIES))
    for row in records(counted):
        kept = cells[(cells.trait == row["trait"]) & (cells.studies >= row["minimum_studies"])]
        assert row["conditions"] == len(kept) == {3: 3, 4: 2}[row["minimum_studies"]]
        assert row["released_direction"] == released[row["trait"]]
        assert row["conditions_matching"] == int(
            (np.sign(kept.study_mean_delta_z) == released[row["trait"]]).sum()
        )
        assert row["conditions_without_direction"] == 0


def test_a_condition_without_a_direction_is_counted_as_such() -> None:
    cells = [
        {"trait": TRAITS[0], "studies": studies, "study_mean_delta_z": mean}
        | {"matches_released_direction": mean > 0}
        for studies, mean in ((3, 0.0), (4, 0.5), (5, -0.5), (12, 0.0))
    ]
    counted = _direction_counts(cells, TRAITS[:1], (3, 4))
    assert [
        (row["conditions"], row["conditions_matching"], row["conditions_without_direction"])
        for row in counted
    ] == [(4, 1, 2), (3, 1, 1)]


def test_large_conditions_are_tested_against_stool_studies_that_never_report_them(
    baseline: Baseline, rows: list[Comparison]
) -> None:
    table = build_stool_conditions(baseline, DECLARED).table
    contrasts = table[table.test == TEST_WELCH]
    assert list(dict.fromkeys(contrasts.population)) == ["Alpha", "Gamma"]
    stool = baseline.pairs.reset_index()
    stool = stool[stool.experiment_id.isin([row.experiment for row in rows if row.site == "Feces"])]
    for row in records(contrasts):
        named = [
            item for item in rows if item.condition == row["population"] and item.site == "Feces"
        ]
        inside = stool[stool.experiment_id.isin([item.experiment for item in named])]
        outside = stool[~stool.study_id.isin([item.study for item in named])]
        first = inside.groupby("study_id")[row["trait"]].mean()
        second = outside.groupby("study_id")[row["trait"]].mean()
        assert not set(first.index) & set(second.index)
        expected = stats.ttest_ind(first, second, equal_var=False)
        interval = expected.confidence_interval(0.95)
        assert (row["studies"], row["reference_studies"]) == (len(first), len(second))
        assert (row["comparisons"], row["reference_comparisons"]) == (len(inside), len(outside))
        assert row["mean_difference"] == pytest.approx(first.mean() - second.mean())
        assert row["p_value"] == pytest.approx(expected.pvalue)
        assert (row["ci95_low"], row["ci95_high"]) == pytest.approx((interval.low, interval.high))


def test_spread_across_conditions(baseline: Baseline) -> None:
    table = build_stool_conditions(baseline, DECLARED).table
    cells = table[table.test == TEST_STUDY_T]
    spread = table[table.test == TEST_KRUSKAL].set_index("trait")
    strata = stool_conditions(baseline).strata
    for trait in TRAITS:
        groups = [
            baseline.pairs[trait].loc[sorted(strata[name])].groupby(level="study_id").mean()
            for name in dict.fromkeys(cells.population)
        ]
        assert spread.p_value[trait] == pytest.approx(stats.kruskal(*groups).pvalue)
        assert spread.conditions[trait] == 3
        assert spread.condition_study_means[trait] == sum(map(len, groups))
        # Study 1 is in two conditions, so it gives two study means.
        assert spread.studies[trait] == sum(map(len, groups)) - 1
        assert 0 <= spread.share_between[trait] <= 1


def test_variance_components_of_equal_groups_follow_the_textbook_estimate() -> None:
    groups = [np.array([1.0, 3.0]), np.array([5.0, 7.0]), np.array([9.0, 11.0])]
    # Mean squares are 32 between and 2 within, with two values in every group.
    between, within = variance_components(groups)
    assert (between, within) == pytest.approx((15.0, 2.0))
    same = [np.array([0.0, 2.0]), np.array([0.0, 2.0])]
    assert variance_components(same) == (0.0, 2.0)


def test_variance_components_of_unequal_groups_use_the_balance_term() -> None:
    groups = [np.array([1.0, 3.0]), np.array([5.0, 7.0, 9.0]), np.array([10.0])]
    # Mean squares are 305/12 between and 10/3 within. The balance term for sizes
    # 2, 3 and 1 is (6 - 14/6) / 2 = 11/6; the plain mean group size would be 2.
    assert variance_components(groups) == pytest.approx((265 / 22, 10 / 3))


def test_one_condition_leaves_the_spread_untestable_and_missing(rows: list[Comparison]) -> None:
    alone = [row for row in rows if row.condition in {"Alpha", ""}]
    table = build_stool_conditions(build_baseline(alone), DECLARED).table
    spread = table[table.test == TEST_KRUSKAL]
    assert set(spread.status) == {"untestable"}
    assert set(spread.reason) == {"insufficient_support"}
    assert spread[["p_value", "q_bh", "q_by", "share_between"]].isna().all().all()


def test_declared_traits_must_belong_to_the_bound_family(baseline: Baseline) -> None:
    absent = Declarations(DeclaredTraitList(("METPO:1",), "made_up_list.txt", "0" * 64))
    for build in (build_condition_left_out, build_stool_conditions):
        with pytest.raises(ValueError, match="absent from the bound trait family"):
            build(baseline, absent)
    repeated = Declarations(DECLARED.trait_list, additional_traits=TRAITS[:1], minimum_studies=3)
    with pytest.raises(ValueError, match="named twice"):
        build_stool_conditions(baseline, repeated)


def test_defaults_are_the_committed_list_and_the_sets_of_the_issue() -> None:
    declared = default_declarations()
    assert declared.trait_list.source_name == TRAIT_LIST.name
    assert declared.additional_traits == ADDITIONAL_TRAITS
    assert not set(declared.additional_traits) & set(declared.trait_list.trait_ids)
    assert [chosen.name for chosen in declared.condition_sets] == [
        "most-comparisons:7",
        "min-studies:10",
    ]
    chosen = ConditionSet("min-studies", 5)
    assert default_declarations([chosen]).condition_sets == (chosen,)
    for refused in ([], [chosen, chosen]):
        with pytest.raises(ValueError, match="Name each condition set once"):
            default_declarations(refused)


def test_run_policies_record_the_declarations_and_registered_families() -> None:
    runs = condition_runs(DECLARED)
    assert tuple(runs) == CONDITION_RUN_NAMES == (LEFT_OUT, STOOL_CONDITIONS)
    for run in runs.values():
        assert run.policies["trait_list"] == DECLARED.trait_list.provenance()
        json.dumps(dict(run.policies), allow_nan=False)
    assert runs[LEFT_OUT].policies["condition_sets"] == ["most-comparisons:2", "min-studies:4"]
    assert runs[LEFT_OUT].policies["correction_families"] == {}
    named: Mapping[str, str] = runs[STOOL_CONDITIONS].policies["correction_families"]
    assert named == CONDITION_FAMILY_IDS
    registry = json.loads(
        (REPOSITORY / "methods" / "multiple_testing_families.yaml").read_text(encoding="utf-8")
    )
    registered = {family["family_id"]: family for family in registry["families"]}
    for test, identifier in named.items():
        family = registered[identifier]
        assert family["primary_procedure"] == runs[STOOL_CONDITIONS].policies["primary_correction"]
        [output] = family["outputs"]
        assert output["file"] == f"{STOOL_CONDITIONS}.tsv"
        assert output["column"].endswith(f"where test is {test}")
