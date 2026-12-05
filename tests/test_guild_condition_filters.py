"""Aerobe and anaerobe v2 condition filters and the paired-d minimum (#645)."""

import importlib.util
import math
import sys
from pathlib import Path
from types import ModuleType

import pandas as pd
import pytest

from mtp.trait_guilds import OXYGEN_GUILDS

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))


def load_script(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        f"guild_filters_{name}", SCRIPTS_DIR / f"{name}.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # Dataclasses in the scripts look their module up in sys.modules.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


aerobe = load_script("investigate_facultative_aerobe_expansion")
condition_followup = load_script("investigate_facultative_aerobe_condition_followup")
anaerobe = load_script("investigate_gut_anaerobe_depletion")
followup = load_script("analyze_enrichment_infographic_followup")
guild_maps = load_script("create_condition_body_site_guild_maps")
workflow_diagram = load_script("create_profile_enrichment_guild_assignment_diagram")
oxygen_switches = load_script("investigate_taxa_oxygen_switches")

# Display labels as `oxygen_term_labels` resolves them under facultative_union_v1 (#2437)
OXYGEN_TERM_LABELS = {
    "METPO:1000602": "aerobic",
    "METPO:1000604": "microaerophilic",
    "METPO:1000606": "obligately aerobic",
    "METPO:1000603": "anaerobic",
    "METPO:1000607": "obligately anaerobic",
    "METPO:1000611": "strictly anaerobic",
    "METPO:1000608": "facultative (aerobe or anaerobe)",
}


@pytest.mark.parametrize(
    "label",
    [
        "Time",
        "Timepoint",
        "Clinical treatment",
        "Health study participation",
        "Glucose",
        "Socioeconomic status",
        "Tumor stage",
    ],
)
def test_broad_covariate_labels_are_excluded_across_guild_scripts(label: str) -> None:
    assert aerobe.is_excluded_condition_label(label)
    assert anaerobe.is_excluded_condition_label(label)
    assert workflow_diagram.is_excluded_condition_label(label)
    assert not oxygen_switches.is_disease_state_condition(label)
    for config in (guild_maps.FACULTATIVE_CONFIG, guild_maps.ANAEROBE_CONFIG):
        assert guild_maps.is_excluded_condition_label(label, config.excluded_condition_labels)


def test_excluded_condition_label_sets_are_aligned() -> None:
    expected = set(aerobe.EXCLUDED_CONDITION_SUMMARY_LABELS)
    assert set(anaerobe.EXCLUDED_CONDITION_SUMMARY_LABELS) == expected
    assert set(workflow_diagram.EXCLUDED_CONDITION_LABELS) == expected
    assert set(guild_maps.FACULTATIVE_CONFIG.excluded_condition_labels) == expected
    assert set(guild_maps.ANAEROBE_CONFIG.excluded_condition_labels) == expected


def test_disease_labels_stay_in_aerobe_condition_summaries() -> None:
    assert not aerobe.is_excluded_condition_label("Parkinson's disease")
    assert not anaerobe.is_excluded_condition_label("Parkinson's disease")
    excluded = guild_maps.FACULTATIVE_CONFIG.excluded_condition_labels
    assert not guild_maps.is_excluded_condition_label("Parkinson's disease", excluded)


def test_select_top_conditions_requires_at_least_three_comparator_profiles() -> None:
    aerobe_summary = pd.DataFrame(
        [
            {
                "condition": "Sparse comparator condition",
                "increased_profile_count": 5,
                "decreased_profile_count": 2,
                "study_count": 4,
                "increased_minus_decreased_guild_z": 1.2,
                "increased_mean_guild_z": 0.8,
            },
            {
                "condition": "Balanced comparator condition",
                "increased_profile_count": 5,
                "decreased_profile_count": 3,
                "study_count": 4,
                "increased_minus_decreased_guild_z": 0.9,
                "increased_mean_guild_z": 0.7,
            },
        ]
    )
    aerobe_top = aerobe.select_top_conditions(aerobe_summary, limit=10)
    assert list(aerobe_top["condition"]) == ["Balanced comparator condition"]

    anaerobe_summary = pd.DataFrame(
        [
            {
                "condition": "Acute graft vs. host disease",
                "decreased_profile_count": 6,
                "increased_profile_count": 2,
                "study_count": 3,
                "decreased_minus_increased_guild_z": 1.3,
                "decreased_mean_guild_z": 0.5,
            },
            {
                "condition": "Crohn's disease",
                "decreased_profile_count": 6,
                "increased_profile_count": 3,
                "study_count": 3,
                "decreased_minus_increased_guild_z": 0.9,
                "decreased_mean_guild_z": 0.4,
            },
        ]
    )
    anaerobe_top = anaerobe.select_top_conditions(anaerobe_summary, limit=10)
    assert list(anaerobe_top["condition"]) == ["Crohn's disease"]


@pytest.mark.parametrize("module", [aerobe, anaerobe], ids=["aerobe", "anaerobe"])
def test_target_taxon_stacked_bars_have_distinct_colors_and_hatches(
    module: ModuleType,
) -> None:
    colors = module.TARGET_TAXON_COLORS
    hatches = module.TARGET_TAXON_HATCHES
    assert set(colors) == set(hatches)
    assert len(set(colors.values())) == len(colors)
    assert len(set(hatches.values())) == len(hatches)


def paired_profiles(pair_count: int) -> pd.DataFrame:
    """`pair_count` experiments, each with one increased and one decreased profile."""
    rows = []
    for index in range(pair_count):
        experiment = f"s{index}-1"
        rows.append((f"s{index}", experiment, "inc", 1.0 + index * 0.1))
        rows.append((f"s{index}", experiment, "dec", -0.5 + index * 0.05))
    return pd.DataFrame(rows, columns=["study_id", "experiment_id", "inc_dec", "guild_z_mean"])


@pytest.mark.parametrize("module", [aerobe, anaerobe], ids=["aerobe", "anaerobe"])
def test_paired_d_needs_five_matched_pairs(module: ModuleType) -> None:
    four = module.paired_guild_enrichment_stats(paired_profiles(4))
    five = module.paired_guild_enrichment_stats(paired_profiles(5))

    assert four["paired_profile_pair_count"] == 4
    assert math.isnan(four["paired_standardized_mean_difference"])
    assert math.isnan(four["paired_t_test_p_value"])
    assert five["paired_profile_pair_count"] == 5
    assert math.isfinite(five["paired_standardized_mean_difference"])
    assert math.isfinite(five["paired_t_test_p_value"])


def test_oxygen_switch_summary_uses_side_specific_study_counts() -> None:
    taxon_condition = pd.DataFrame(
        [
            {
                "taxon_id": "NCBITaxon:1",
                "taxon_name": "Example taxon",
                "taxonomic_rank": "species",
                "oxygen_class": "anaerobic_only",
                "condition": "Alcoholic hepatitis",
                "dominant_direction": "increased",
                "profile_count": 10,
                "study_count": 7,
                "increased_profile_count": 6,
                "decreased_profile_count": 4,
                "increased_study_count": 4,
                "decreased_study_count": 4,
                "aerobic_traits": "",
                "anaerobic_traits": "anaerobic",
                "facultative_traits": "",
                "body_site_displays": "Gut / feces",
            },
            {
                "taxon_id": "NCBITaxon:1",
                "taxon_name": "Example taxon",
                "taxonomic_rank": "species",
                "oxygen_class": "anaerobic_only",
                "condition": "Single-study side condition",
                "dominant_direction": "increased",
                "profile_count": 6,
                "study_count": 3,
                "increased_profile_count": 4,
                "decreased_profile_count": 2,
                "increased_study_count": 1,
                "decreased_study_count": 2,
                "aerobic_traits": "",
                "anaerobic_traits": "anaerobic",
                "facultative_traits": "",
                "body_site_displays": "Gut / feces",
            },
            {
                "taxon_id": "NCBITaxon:1",
                "taxon_name": "Example taxon",
                "taxonomic_rank": "species",
                "oxygen_class": "anaerobic_only",
                "condition": "COVID-19",
                "dominant_direction": "decreased",
                "profile_count": 21,
                "study_count": 14,
                "increased_profile_count": 6,
                "decreased_profile_count": 15,
                "increased_study_count": 5,
                "decreased_study_count": 11,
                "aerobic_traits": "",
                "anaerobic_traits": "anaerobic",
                "facultative_traits": "",
                "body_site_displays": "Gut / feces",
            },
        ]
    )
    switches = oxygen_switches.summarize_taxon_switches(taxon_condition)
    assert len(switches) == 1
    row = switches.iloc[0]
    assert row["increased_dominant_condition_count"] == 1
    assert row["top_increased_conditions"] == "Alcoholic hepatitis (6 profiles, 4 studies)"
    assert row["top_decreased_conditions"] == "COVID-19 (15 profiles, 11 studies)"


def test_aerobe_v2_expansion_derives_aerobe_set_from_oxygen_guilds() -> None:
    assert tuple(aerobe.GUILD_TRAITS) == OXYGEN_GUILDS["aerobe"]
    assert "METPO:1000608" not in aerobe.GUILD_TRAITS
    assert tuple(aerobe.KG_MICROBE_TAXON_UNIVERSE_TRAITS) == OXYGEN_GUILDS["aerobe"]
    assert "METPO:1000608" not in aerobe.GUILD_TRAIT_SELECTION_JUSTIFICATIONS
    assert "facultatively aerobic" not in aerobe.GUILD_SPECIFIC_NOTE
    assert tuple(condition_followup.GUILD_TRAITS) == OXYGEN_GUILDS["aerobe"]


def test_enrichment_infographic_followup_derives_aerobe_set_from_oxygen_guilds() -> None:
    assert tuple(followup.GUILD_TRAITS["aerobe_v2"]) == OXYGEN_GUILDS["aerobe"]
    assert "METPO:1000608" not in followup.GUILD_TRAITS["aerobe_v2"]
    assert tuple(followup.GUILD_TRAITS["anaerobe_v2_depletion"]) == OXYGEN_GUILDS["anaerobe"]


def test_workflow_diagram_derives_aerobe_set_from_oxygen_guilds() -> None:
    assert tuple(workflow_diagram.AEROBE_GUILD_TRAITS) == OXYGEN_GUILDS["aerobe"]
    assert "METPO:1000608" not in workflow_diagram.AEROBE_GUILD_TRAITS
    assert tuple(workflow_diagram.ANAEROBE_GUILD_TRAITS) == OXYGEN_GUILDS["anaerobe"]


def test_oxygen_switch_set_is_labelled_as_its_own_construct(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert hasattr(oxygen_switches, "OXYGEN_SWITCH_AEROBIC_TERMS")
    assert tuple(oxygen_switches.OXYGEN_SWITCH_AEROBIC_TERMS) == (
        "METPO:1000602",
        "METPO:1000604",
        "METPO:1000606",
    )
    assert tuple(oxygen_switches.OXYGEN_SWITCH_FACULTATIVE_TERMS) == ("METPO:1000608",)
    assert tuple(oxygen_switches.OXYGEN_SWITCH_AEROBIC_TERMS) != OXYGEN_GUILDS["aerobe"]
    monkeypatch.setattr(oxygen_switches, "OUTPUT_DIR", tmp_path)
    oxygen_switches.write_report(
        metadata=pd.DataFrame({"study_id": ["s1"]}),
        occurrences=pd.DataFrame({"taxon_id": ["NCBITaxon:1"]}),
        global_oxygen=pd.DataFrame(
            {
                "oxygen_class": ["aerobic_only"],
                "taxon_profile_count": [1],
                "taxon_count": [1],
                "study_count": [1],
                "increased_taxon_profile_count": [1],
                "decreased_taxon_profile_count": [0],
                "direction_balance": [1.0],
            }
        ),
        condition_scores=pd.DataFrame({"aerobe_up_anaerobe_down_score": pd.Series(dtype=float)}),
        switch_summary=pd.DataFrame(),
        conflicts=pd.DataFrame(),
        labels=OXYGEN_TERM_LABELS,
        hiv_sensitivity=pd.DataFrame({"aerobe_up_anaerobe_down_score": pd.Series(dtype=float)}),
    )
    report_text = (tmp_path / "README.md").read_text(encoding="utf-8")
    assert "not the shared oxygen guild" in report_text
    assert "facultative" in report_text
    assert "microaerophilic" in report_text


@pytest.mark.parametrize(
    ("signals", "expected"),
    [
        ((1, 0, 0), "aerobic_only"),
        ((0, 2, 0), "anaerobic_only"),
        ((0, 0, 1), "facultative_only"),
        # The facultative annotation decides only without an aerobic or anaerobic one (#2462)
        ((1, 0, 1), "aerobic_only"),
        ((0, 1, 1), "anaerobic_only"),
        ((1, 1, 0), "mixed_oxygen_annotation"),
        ((1, 1, 1), "mixed_oxygen_annotation"),
        ((0, 0, 0), "unannotated"),
    ],
)
def test_oxygen_switch_facultative_column_is_its_own_class(
    signals: tuple[int, int, int], expected: str
) -> None:
    aerobic, anaerobic, facultative = signals
    row = pd.Series(
        {
            "aerobic_trait_signal": aerobic,
            "anaerobic_trait_signal": anaerobic,
            "facultative_trait_signal": facultative,
        }
    )
    assert oxygen_switches.classify_oxygen(row) == expected


def _oxygen_columns_table(path: Path, facultative_members: str) -> Path:
    rows = [
        (trait_id, name, f'["{trait_id}"]')
        for trait_id, name in {
            **oxygen_switches.OXYGEN_SWITCH_AEROBIC_TERMS,
            **oxygen_switches.OXYGEN_SWITCH_ANAEROBIC_TERMS,
        }.items()
    ]
    rows.append(("METPO:1000608", "facultatively aerobic", facultative_members))
    pd.DataFrame(rows, columns=["column_id", "object_name", "trait_member_ids_json"]).to_csv(
        path, sep="\t", index=False
    )
    return path


@pytest.mark.parametrize("remove_direct", [False, True])
def test_hiv_oxygen_sensitivity_reports_support_when_strict_score_drops_out(
    monkeypatch: pytest.MonkeyPatch,
    remove_direct: bool,
) -> None:
    monkeypatch.setattr(oxygen_switches, "MIN_CONDITION_CLASS_OCCURRENCES", 2)
    monkeypatch.setattr(oxygen_switches, "MIN_CONDITION_STUDIES", 1)
    frame = pd.DataFrame(
        [
            ("bsdb:24399150-1", "aerobic_only"),
            ("bsdb:29411528-2", "aerobic_only"),
            ("bsdb:31078141-1", "anaerobic_only"),
            ("bsdb:24451087-1", "anaerobic_only"),
        ],
        columns=["experiment_id", "oxygen_class"],
    )
    frame = frame.assign(
        condition="HIV infection",
        study_id=frame["experiment_id"].str.split("-").str[0],
        direction="increased",
        profile_id=frame["experiment_id"] + "|inc",
        taxon_id="example",
        body_site="Feces",
        body_site_display="Feces",
    )
    if remove_direct:
        frame["experiment_id"] = "bsdb:29411528-2"
    sensitivity = oxygen_switches.hiv_contrast_sensitivity(frame).set_index("hiv_contrasts")
    strict = sensitivity.loc["hiv_vs_control"]
    assert strict["aerobic_only_taxon_profile_count"] == (0 if remove_direct else 1)
    assert not strict["meets_score_threshold"]
    assert pd.isna(strict["aerobe_up_anaerobe_down_score"])
    assert sensitivity.loc["all", "aerobic_only_taxon_profile_count"] == 2
    assert sensitivity.loc["all", "meets_score_threshold"]
    assert sensitivity.loc["all", "aerobe_up_anaerobe_down_score"] == 0


def test_oxygen_switches_group_hiv_by_contrast_scope_and_keep_pooled_rows() -> None:
    occurrences = pd.DataFrame(
        {
            "experiment_id": ["bsdb:39854172-1", "bsdb:26962942-3", "bsdb:1-1"],
            "condition": ["Human immunodeficiency virus"] * 2 + ["Asthma"],
            "condition_display": ["old"] * 3,
            "condition_rollup_rule": ["old"] * 3,
        }
    )
    before = occurrences.copy()
    strata = oxygen_switches.condition_occurrences(occurrences)
    assert strata["condition"].tolist() == ["HIV infection", "Asthma"]
    assert "old" not in set(strata["condition_display"])
    everything = oxygen_switches.condition_occurrences(occurrences, all_contrasts=True)
    assert everything["condition"].tolist() == ["HIV infection", "HIV infection", "Asthma"]
    pd.testing.assert_frame_equal(occurrences, before)


def test_oxygen_switch_labels_name_the_merged_facultative_column(tmp_path: Path) -> None:
    merged = _oxygen_columns_table(
        tmp_path / "merged.tsv", '["METPO:1000605","METPO:1000608","METPO:1000612"]'
    )
    raw = _oxygen_columns_table(tmp_path / "raw.tsv", '["METPO:1000608"]')
    assert oxygen_switches.oxygen_term_labels(merged) == OXYGEN_TERM_LABELS
    assert oxygen_switches.oxygen_term_labels(raw)["METPO:1000608"] == "facultatively aerobic"


def test_oxygen_switch_report_keeps_facultative_off_the_aerobic_side(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(oxygen_switches, "OUTPUT_DIR", tmp_path)
    oxygen_switches.write_report(
        metadata=pd.DataFrame({"study_id": ["s1"]}),
        occurrences=pd.DataFrame({"taxon_id": ["NCBITaxon:1"]}),
        global_oxygen=pd.DataFrame(
            {
                "oxygen_class": ["facultative_only"],
                "taxon_profile_count": [1],
                "taxon_count": [1],
                "study_count": [1],
                "increased_taxon_profile_count": [1],
                "decreased_taxon_profile_count": [0],
                "direction_balance": [1.0],
            }
        ),
        condition_scores=pd.DataFrame({"aerobe_up_anaerobe_down_score": pd.Series(dtype=float)}),
        switch_summary=pd.DataFrame(),
        conflicts=pd.DataFrame(),
        labels=OXYGEN_TERM_LABELS,
        hiv_sensitivity=pd.DataFrame({"aerobe_up_anaerobe_down_score": pd.Series(dtype=float)}),
    )
    report_text = (tmp_path / "README.md").read_text(encoding="utf-8")
    assert (
        "HIV profiles outside the direct comparison contribute to the global balance "
        "and the all-contrast HIV sensitivity analysis."
    ) in report_text
    assert "aerobic = aerobic, microaerophilic, obligately aerobic;" in report_text
    assert "facultative = facultative (aerobe or anaerobe)." in report_text
    assert "facultatively aerobic" not in report_text
    assert "| facultative_only |" in report_text


def _condition_profiles_for_nominal_test() -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    specs = [
        ("Parkinson's disease", 5, 1.4, -0.4),
        ("Crohn's disease", 5, 1.1, -0.3),
        ("Ulcerative colitis", 5, 0.95, -0.25),
        ("Exposure", 5, 1.6, -0.5),
        ("Blood measurement", 5, 1.5, -0.45),
        ("Rare condition", 4, 1.35, -0.38),
    ]
    for cond_idx, (condition, pair_count, inc_base, dec_base) in enumerate(specs):
        for pair_idx in range(pair_count):
            study_id = f"bsdb:{cond_idx}-{pair_idx}"
            experiment_id = f"{study_id}-1"
            shift = pair_idx * 0.12
            for direction, base in (("inc", inc_base + shift), ("dec", dec_base - shift * 0.5)):
                rows.append(
                    {
                        "study_id": study_id,
                        "experiment_id": experiment_id,
                        "inc_dec": direction,
                        "condition": condition,
                        "body_site_group": "Feces",
                        "guild_z_mean": base if direction == "inc" else -base,
                        "oxygen_tolerance_z_mean": base,
                        "anaerobe_z_mean": -base,
                    }
                )
    return pd.DataFrame(rows)


@pytest.mark.parametrize("module", [aerobe, anaerobe], ids=["aerobe", "anaerobe"])
def test_condition_summary_and_labels_report_nominal_paired_t_test_counts(
    module: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#1414, #1458, #1614: excluded labels are filtered and shown/tested counts are stated."""
    metadata = _condition_profiles_for_nominal_test()
    raw_summary = module.summarize_group(metadata, "condition", min_profiles=5)
    assert list(raw_summary.columns[-2:]) == ["p_value_type", "n_tests"]
    raw_by_cond = raw_summary.set_index("condition")
    assert raw_by_cond.loc["Parkinson's disease", "p_value_type"] == "nominal"
    assert raw_by_cond.loc["Crohn's disease", "p_value_type"] == "nominal"
    assert raw_by_cond.loc["Ulcerative colitis", "p_value_type"] == "nominal"
    assert raw_by_cond.loc["Exposure", "p_value_type"] == "not_tested"
    assert math.isnan(raw_by_cond.loc["Exposure", "paired_t_test_p_value"])
    assert raw_by_cond.loc["Blood measurement", "p_value_type"] == "not_tested"
    assert math.isnan(raw_by_cond.loc["Blood measurement", "paired_t_test_p_value"])
    assert raw_by_cond.loc["Rare condition", "p_value_type"] == "not_tested"
    assert set(raw_summary["n_tests"]) == {3}

    filtered = module.remove_excluded_condition_labels(raw_summary)
    assert "Exposure" not in set(filtered["condition"])
    assert "Blood measurement" not in set(filtered["condition"])
    filtered_by_cond = filtered.set_index("condition")
    assert filtered_by_cond.loc["Parkinson's disease", "p_value_type"] == "nominal"
    assert filtered_by_cond.loc["Crohn's disease", "p_value_type"] == "nominal"
    assert filtered_by_cond.loc["Ulcerative colitis", "p_value_type"] == "nominal"
    assert filtered_by_cond.loc["Rare condition", "p_value_type"] == "not_tested"
    assert set(filtered["n_tests"]) == {3}

    pd_row = next(
        row for row in filtered.itertuples(index=False) if row.condition == "Parkinson's disease"
    )
    rare_row = next(
        row for row in filtered.itertuples(index=False) if row.condition == "Rare condition"
    )
    pd_label = module.paired_smd_label(pd_row)
    assert "nominal p=" in pd_label
    assert "(3 condition tests after excluding broad study-design labels)" in pd_label
    assert module.paired_smd_label(rare_row) == "paired d=NA, p=NA (not tested), n=4"
    without_n_tests = next(filtered.drop(columns=["n_tests"]).itertuples(index=False))
    with pytest.raises(AttributeError):
        module.paired_smd_label(without_n_tests)

    top2 = module.select_top_conditions(raw_summary, limit=2)
    assert list(top2["condition"]) == ["Parkinson's disease", "Rare condition"]
    assert set(top2["n_shown"]) == {2}
    assert set(top2["n_shown_tested"]) == {1}
    assert set(top2["n_tests"]) == {3}
    top_pd_row = next(
        row for row in top2.itertuples(index=False) if row.condition == "Parkinson's disease"
    )
    top_rare_row = next(
        row for row in top2.itertuples(index=False) if row.condition == "Rare condition"
    )
    top_pd_label = module.paired_smd_label(top_pd_row)
    assert (
        "(one of 3 condition tests; shown: top 2 eligible conditions by guild-z difference, "
        "1 of them tested)" in top_pd_label
    )
    assert module.paired_smd_label(top_rare_row) == "paired d=NA, p=NA (not tested), n=4"
    top1_row = next(module.select_top_conditions(raw_summary, limit=1).itertuples(index=False))
    assert "shown: top 1 eligible condition by guild-z difference, " in module.paired_smd_label(
        top1_row
    )

    monkeypatch.setattr(module, "OUTPUT_DIR", tmp_path)
    empty_occ = pd.DataFrame(columns=["inc_dec", "profile_id", "study_id", "exclusion_reason"])
    crohn_dict = next(
        row._asdict()
        for row in filtered.itertuples(index=False)
        if row.condition == "Crohn's disease"
    )
    extra_rows = []
    for extra_idx in range(6):
        base = dict(crohn_dict)
        base["condition"] = f"Extra disease {extra_idx}"
        extra_rows.append(base)
    nine_cond_summary = pd.concat([raw_summary, pd.DataFrame(extra_rows)], ignore_index=True)
    if module is aerobe:
        module.write_summary_report(
            direction_summary=pd.DataFrame(
                {
                    "trait": list(module.GUILD_TRAITS.values()),
                    "increased_minus_decreased_z": [0.5, 0.4],
                }
            ),
            body_site_summary=pd.DataFrame(
                {
                    "body_site_group": ["Feces"],
                    "profile_count": [10],
                    "increased_mean_guild_z": [0.2],
                    "increased_minus_decreased_guild_z": [0.1],
                }
            ),
            condition_summary=nine_cond_summary,
            taxa_summary=pd.DataFrame(
                {
                    "target_taxon_name": ["Escherichia coli"],
                    "increased": [5],
                    "decreased": [1],
                    "increased_profile_tendency": [0.667],
                }
            ),
            condition_taxa_summary=pd.DataFrame(
                {
                    "target_taxon_name": ["Escherichia coli"],
                    "condition": ["Parkinson's disease"],
                    "body_site_group": ["Feces"],
                    "increased_profile_count": [4],
                    "decreased_profile_count": [1],
                    "increased_study_count": [3],
                }
            ),
            inferred_group_summary=pd.DataFrame(),
            kg_microbe_taxon_universe=pd.DataFrame({"taxon_id": ["NCBITaxon:1"]}),
            top_increased_profiles=pd.DataFrame(
                {
                    "profile_id": ["p1"],
                    "condition": ["Parkinson's disease"],
                    "body_site": ["Feces"],
                    "guild_z_mean": [1.2],
                    "title": ["Study"],
                }
            ),
            excluded_occurrences=empty_occ,
        )
    else:
        module.write_summary_report(
            direction_summary=pd.DataFrame(
                {
                    "trait": list(module.GUILD_TRAITS.values()),
                    "decreased_minus_increased_z": [0.5, 0.4],
                }
            ),
            body_site_summary=pd.DataFrame(
                {
                    "body_site_group": ["Feces"],
                    "profile_count": [10],
                    "increased_mean_guild_z": [-0.1],
                    "decreased_mean_guild_z": [0.3],
                    "decreased_minus_increased_guild_z": [0.4],
                }
            ),
            condition_summary=nine_cond_summary,
            taxa_summary=pd.DataFrame(
                {
                    "target_taxon_name": ["Faecalibacterium prausnitzii"],
                    "decreased": [5],
                    "increased": [1],
                    "depletion_bias": [0.667],
                }
            ),
            condition_taxa_summary=pd.DataFrame(
                {
                    "target_taxon_name": ["Faecalibacterium prausnitzii"],
                    "condition": ["Parkinson's disease"],
                    "body_site_group": ["Feces"],
                    "decreased_profile_count": [4],
                    "increased_profile_count": [1],
                    "decreased_study_count": [3],
                }
            ),
            trait_enriched_profile_counts=pd.DataFrame(),
            condition_enriched_profile_counts=pd.DataFrame(),
            body_site_enriched_profile_summary=pd.DataFrame(),
            inferred_group_summary=pd.DataFrame(),
            kg_microbe_taxon_universe=pd.DataFrame({"taxon_id": ["NCBITaxon:1"]}),
            top_depletion_profiles=pd.DataFrame(
                {
                    "profile_id": ["p1"],
                    "condition": ["Parkinson's disease"],
                    "body_site": ["Feces"],
                    "guild_z_mean": [1.2],
                    "title": ["Study"],
                }
            ),
            excluded_occurrences=empty_occ,
        )

    readme = (tmp_path / "README.md").read_text(encoding="utf-8")
    assert "| nominal paired p |" in readme
    assert (
        "Reported paired p values are uncorrected two-sided paired t-test nominal p-values "
        "across 9 tested conditions after excluding broad study-design labels in "
        "`condition_guild_summary.tsv` (shown above: top 8 eligible conditions by guild-z "
        "difference, 7 of them tested)."
    ) in readme
