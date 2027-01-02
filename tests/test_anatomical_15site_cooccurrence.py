"""Unit tests for the 15-site oxygen-axis figure and directional trait co-occurrence module."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mtp.anatomical_15site_cooccurrence import (
    COHORT_TOTALS,
    REGION_MAP,
    REGION_ORDER,
    REGION_TARGETS,
    SHARED_14_TRAITS,
    RegionSummary,
    TraitCall,
    arm_c_experiment_fraction_differences,
    arm_c_regional_study_votes,
    assign_anatomical_regions,
    build_cooccurrence_matrix,
    classify_oxygen_axis,
    composition_counts,
    compute_tier12_ora_upper_global,
    count_recorded_conditions,
    export_supp_table_tsv,
    paired_profiles,
    release_ora_traits,
)


def test_region_order_matches_targets_and_map() -> None:
    ordered_names = [name for name, _ in REGION_ORDER]
    assert len(ordered_names) == 15
    assert set(ordered_names) == set(REGION_TARGETS)
    assert set(REGION_MAP.values()) == set(ordered_names)


def test_count_recorded_conditions_agrees_between_missing_and_string_readers(
    tmp_path: Path,
) -> None:
    path = tmp_path / "conditions.tsv"
    path.write_text(
        "study_id\tcondition\ns1\talpha\ns2\t\ns3\t   \ns4\talpha\ns5\tbeta\n",
        encoding="utf-8",
    )
    with_missing = pd.read_csv(path, sep="\t")
    as_strings = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    assert count_recorded_conditions(with_missing["condition"]) == 2
    assert count_recorded_conditions(as_strings["condition"]) == 2
    assert count_recorded_conditions(pd.Series([None, np.nan, "", " \t "])) == 0


def test_classify_oxygen_axis_boundaries() -> None:
    assert classify_oxygen_axis(0.33, -0.32) == "white"
    assert classify_oxygen_axis(0.10, -0.10) == "white"
    assert classify_oxygen_axis(-0.21, 0.75) == "black"
    assert classify_oxygen_axis(-0.17, 0.104) == "black"
    assert classify_oxygen_axis(0.16, 0.18) == "half"
    assert classify_oxygen_axis(-0.33, 0.05) == "half"


def _sample_summaries() -> list[RegionSummary]:
    return [
        RegionSummary(
            region="Feces (stool)",
            system="Gastrointestinal",
            comparisons=595,
            profiles=1190,
            studies=355,
            diseases=138,
            oxygen_symbol="white",
            fac_mean_dz=0.33,
            ana_mean_dz=-0.32,
            inc_top=(TraitCall("t1", "Arsenate reduction", 0.38, 64.5, 149, 231, 44, 20, True),),
            dec_top=(TraitCall("t2", "Cellulose breakdown", -0.37, 35.7, 111, 311, 65, 90, True),),
        ),
        RegionSummary(
            region="Dental plaque & gingiva",
            system="Oral & dental",
            comparisons=29,
            profiles=58,
            studies=21,
            diseases=15,
            oxygen_symbol="black",
            fac_mean_dz=-0.21,
            ana_mean_dz=0.75,
            inc_top=(TraitCall("t3", "Obligate anaerobe", 0.73, 83.3, 15, 18, 4, 1, True),),
            dec_top=(TraitCall("t4", "Facultative O2", -0.43, 44.4, 8, 18, 2, 2, False),),
        ),
        RegionSummary(
            region="Vagina & reproductive tract",
            system="Urogenital & reproductive",
            comparisons=32,
            profiles=64,
            studies=25,
            diseases=15,
            oxygen_symbol="black",
            fac_mean_dz=-0.23,
            ana_mean_dz=0.25,
            inc_top=(TraitCall("t3", "Obligate anaerobe", 0.52, 52.2, 12, 23, 7, 0, True),),
            dec_top=(TraitCall("t4", "Facultative O2", -0.51, 21.1, 4, 19, 3, 7, True),),
        ),
    ]


def test_build_cooccurrence_matrix_symmetry_and_counts() -> None:
    traits, cooc = build_cooccurrence_matrix(_sample_summaries())
    assert len(traits) == 4
    assert cooc.shape == (4, 4)
    assert np.array_equal(cooc, cooc.T)

    idx = {t: i for i, t in enumerate(traits)}
    assert cooc[idx["↑ Obligate anaerobe"], idx["↑ Obligate anaerobe"]] == 2
    assert cooc[idx["↓ Facultative O2"], idx["↓ Facultative O2"]] == 2
    assert cooc[idx["↑ Obligate anaerobe"], idx["↓ Facultative O2"]] == 2
    assert cooc[idx["↑ Arsenate reduction"], idx["↑ Obligate anaerobe"]] == 0


def test_export_supp_table_tsv_per_trait_rows(tmp_path: Path) -> None:
    tsv_path = export_supp_table_tsv(_sample_summaries(), tmp_path)
    df = pd.read_csv(tsv_path, sep="\t")
    assert len(df) == 6
    assert list(df["concordance"].value_counts().to_dict().keys()) == ["★ (3/3)", "2/3 (A+C)"]
    # Verify every 3-arm star row has directional ORA agreement
    for _, row in df.iterrows():
        if row["concordance"] == "★ (3/3)":
            if str(row["direction_rank"]).startswith("↑"):
                assert int(row["arm_b_ora_inc"]) > int(row["arm_b_ora_dec"])
            else:
                assert int(row["arm_b_ora_dec"]) > int(row["arm_b_ora_inc"])


def test_compute_tier12_ora_upper_global_testable_set_and_thresholds() -> None:
    # Build synthetic universe M=100 where t_rare has K=10, t_dense has K=80, t_zero has K=0
    taxa_matrix = pd.DataFrame(
        {
            "taxon_id": [f"tax_{i}" for i in range(100)],
            "t_rare": [1] * 10 + [0] * 90,
            "t_dense": [1] * 80 + [0] * 20,
            "t_zero": [0] * 100,
        }
    )
    ora_df = pd.DataFrame(
        [
            # Pair 1: inc has strong enrichment in t_rare (10/10 hits, fold=10.0) and
            # high count in t_dense (10/10 hits, fold=1.25 < 1.5 -> must fail fold threshold)
            {
                "study_id": "S1",
                "experiment_id": "E1",
                "inc_dec": "inc",
                "taxa_count": 10,
                "t_rare": 10,
                "t_dense": 10,
                "t_zero": 0,
            },
            {
                "study_id": "S1",
                "experiment_id": "E1",
                "inc_dec": "dec",
                "taxa_count": 10,
                "t_rare": 1,
                "t_dense": 8,
                "t_zero": 0,
            },
            # Pair 2: empty draw profile (N=0) excluded from BH family size and never significant
            {
                "study_id": "S2",
                "experiment_id": "E1",
                "inc_dec": "inc",
                "taxa_count": 0,
                "t_rare": 0,
                "t_dense": 0,
                "t_zero": 0,
            },
            {
                "study_id": "S2",
                "experiment_id": "E1",
                "inc_dec": "dec",
                "taxa_count": 10,
                "t_rare": 0,
                "t_dense": 8,
                "t_zero": 0,
            },
        ]
    )
    sig = compute_tier12_ora_upper_global(ora_df, taxa_matrix, ["t_rare", "t_dense", "t_zero"])
    assert list(sig.columns) == [
        "study_id",
        "experiment_id",
        "inc_dec",
        "t_rare",
        "t_dense",
        "t_zero",
    ]
    assert bool(sig.loc[0, "t_rare"]) is True
    assert bool(sig.loc[0, "t_dense"]) is False  # fold = 1.25 < 1.5
    assert not sig["t_zero"].any()  # K == 0 excluded
    assert not sig.loc[2, ["t_rare", "t_dense", "t_zero"]].any()  # N == 0 excluded


def test_compute_tier12_ora_upper_global_rejects_unmatched_pairs() -> None:
    taxa_matrix = pd.DataFrame({"t1": [1, 0, 1, 0]})
    unmatched = pd.DataFrame(
        [
            {"study_id": "S1", "experiment_id": "E1", "inc_dec": "inc", "taxa_count": 2, "t1": 1},
        ]
    )
    with pytest.raises(ValueError, match="unmatched inc/dec"):
        compute_tier12_ora_upper_global(unmatched, taxa_matrix, ["t1"])


def test_six_source_specific_assignments_and_within_patient_exclusion() -> None:
    rows = [
        ("39469457", "5", "Mucosa of pyloric antrum", "Stomach & esophagus"),
        ("33565055", "1", "Cheek,Forehead", "Skin"),
        ("33565055", "3", "Cheek,Forehead", "Skin"),
        ("33565055", "4", "Cheek,Forehead", "Skin"),
        ("33879972", "2", "Mucus", "Intestinal & colorectal mucosa"),
        ("40013792", "1", "Mucosa", "Intestinal & colorectal mucosa"),
        ("40013792", "2", "Feces", "Feces (stool)"),
    ]
    eligible = pd.DataFrame(
        [(f"bsdb:{s}", f"bsdb:{s}-{e}", site) for s, e, site, _ in rows],
        columns=["study_id", "experiment_id", "body_site"],
    )
    primary = assign_anatomical_regions(eligible)
    assert primary["region"].tolist() == [region for _, _, _, region in rows]
    assert "region" not in eligible
    exclusion = assign_anatomical_regions(eligible, exclude_within_patient=True)
    assert exclusion["experiment_id"].tolist() == [
        key for key in primary["experiment_id"] if key != "bsdb:40013792-1"
    ]
    assert COHORT_TOTALS == {False: (548, 935, 211), True: (547, 934, 210)}

    changed_source = eligible.copy()
    changed_source.loc[0, "body_site"] = "Feces"
    with pytest.raises(ValueError, match="Source body site changed"):
        assign_anatomical_regions(changed_source)
    other_study = eligible.copy()
    other_study.loc[5, "study_id"] = "another-study"
    with pytest.raises(ValueError, match="Unmapped body sites"):
        assign_anatomical_regions(other_study)


def test_pair_coverage_is_checked_against_the_intended_contrasts() -> None:
    experiments = pd.DataFrame({"study_id": ["S1", "S2"], "experiment_id": ["E1", "E1"]})
    data = experiments.merge(pd.DataFrame({"inc_dec": ["inc", "dec"]}), how="cross")
    unrelated = pd.DataFrame({"study_id": ["outside"], "experiment_id": ["E3"], "inc_dec": ["dec"]})
    pd.testing.assert_frame_equal(paired_profiles(pd.concat([data, unrelated]), experiments), data)
    for lost in [[1], [2, 3]]:
        with pytest.raises(ValueError, match="Expected paired inc/dec"):
            paired_profiles(data.drop(index=lost), experiments)
    with pytest.raises(ValueError, match="Expected paired inc/dec"):
        paired_profiles(data.replace({"inc": "unknown"}), experiments)
    with pytest.raises(pd.errors.MergeError):
        paired_profiles(pd.concat([data, data.iloc[[0]]]), experiments)
    with pytest.raises(pd.errors.MergeError):
        paired_profiles(data, pd.concat([experiments, experiments.iloc[[0]]]))
    with pytest.raises(ValueError, match="Missing study_id"):
        paired_profiles(data, experiments.replace({"S1": " "}))


@pytest.mark.parametrize("bad_count", [-1, 0.5, np.nan, np.inf])
def test_composition_rejects_invalid_counts_and_retains_multiplicity(bad_count: float) -> None:
    profiles = pd.DataFrame({"a": [4, 0], "b": [2, 1]})
    assert composition_counts(profiles, ["b", "a"]).tolist() == [[2, 4], [1, 0]]
    with pytest.raises(ValueError, match="finite nonnegative integers"):
        composition_counts(profiles.assign(b=[bad_count, 1]), ["a", "b"])


def test_numeric_inputs_reject_complex_and_missing_counts() -> None:
    with pytest.raises(ValueError, match="finite nonnegative integers"):
        composition_counts(pd.DataFrame({"trait": [1 + 2j]}), ["trait"])
    with pytest.raises(ValueError, match="finite nonnegative integers"):
        composition_counts(pd.DataFrame({"trait": pd.array([pd.NA], dtype="Int64")}), ["trait"])


def test_release_reconciles_all_traits_across_the_three_inputs() -> None:
    traits = list(SHARED_14_TRAITS) + [f"other-{n}" for n in range(328)]
    ora_header = ["study_id", "experiment_id", "inc_dec", "taxa_count", "mediadive.medium:33"]
    taxon_header = ["taxon_id", "taxon_name", "taxonomic_rank", "mediadive.medium:101"]
    reversed_traits = traits[::-1]
    actual = release_ora_traits(traits, ora_header + reversed_traits, taxon_header + traits)
    assert actual == reversed_traits
    with pytest.raises(ValueError, match=r"ORA profiles.*missing .*other-327"):
        release_ora_traits(traits, ora_header + traits[:-1], taxon_header + traits)
    with pytest.raises(ValueError, match=r"Taxa background.*missing .*other-327.*extra .*wrong"):
        release_ora_traits(traits, ora_header + traits, taxon_header + traits[:-1] + ["wrong"])
    with pytest.raises(ValueError, match="342 distinct"):
        release_ora_traits(traits[:-1], ora_header + traits[:-1], taxon_header + traits[:-1])


def _ora_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    # K=3 distinct taxa in a population of four. One taxon has two annotations.
    background = pd.DataFrame({"taxon_id": ["a", "b", "c", "d"], "trait": [2, 1, 1, 0]})
    profiles = pd.DataFrame(
        {
            "study_id": ["s", "s"],
            "experiment_id": ["e", "e"],
            "inc_dec": ["inc", "dec"],
            "taxa_count": [3, 3],
            "trait": [2, 3],
        }
    )
    return profiles, background


def test_ora_counts_each_annotated_taxon_once() -> None:
    profiles, background = _ora_data()
    deduplicated_annotations = background.assign(trait=[1, 1, 1, 0])
    pd.testing.assert_frame_equal(
        compute_tier12_ora_upper_global(profiles, background, ["trait"]),
        compute_tier12_ora_upper_global(profiles, deduplicated_annotations, ["trait"]),
    )
    with pytest.raises(ValueError, match="column names must be unique"):
        compute_tier12_ora_upper_global(
            profiles, pd.concat([background, background[["taxon_id"]]], axis=1), ["trait"]
        )


@pytest.mark.parametrize(
    ("draws", "observed", "message"),
    [
        (5, 2, "exceeds the background"),
        (3, 1, "hypergeometric support"),
        (2, 3, "hypergeometric support"),
        (4, 4, "hypergeometric support"),
        (0, 1, "hypergeometric support"),
        (2.5, 2, "ORA sample counts"),
        (-1, 0, "ORA sample counts"),
        (np.nan, 0, "ORA sample counts"),
        (np.inf, 0, "ORA sample counts"),
        (3, 2.5, "ORA observation counts"),
        (3, -1, "ORA observation counts"),
        (3, np.nan, "ORA observation counts"),
        (3, np.inf, "ORA observation counts"),
    ],
)
def test_ora_rejects_impossible_observations(draws: float, observed: float, message: str) -> None:
    profiles, background = _ora_data()
    profiles = profiles.assign(taxa_count=draws, trait=observed)
    with pytest.raises(ValueError, match=message):
        compute_tier12_ora_upper_global(profiles, background, ["trait"])


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1, 0.5])
def test_ora_rejects_invalid_background_annotations(bad: float) -> None:
    profiles, background = _ora_data()
    background = background.assign(trait=[bad, 1, 1, 0])
    with pytest.raises(ValueError, match="Background taxon-trait matrix counts"):
        compute_tier12_ora_upper_global(profiles, background, ["trait"])


@pytest.mark.parametrize(
    "taxon_ids", [["a", " a ", "c", "d"], ["a", "", "c", "d"], ["a", None, "c", "d"]]
)
def test_ora_validates_background_taxon_identity(taxon_ids: list[str | None]) -> None:
    profiles, background = _ora_data()
    background = background.assign(taxon_id=pd.Series(taxon_ids, index=background.index))
    with pytest.raises(ValueError, match="nonempty, unique taxon_id"):
        compute_tier12_ora_upper_global(profiles, background, ["trait"])
    with pytest.raises(ValueError, match="identify each background taxon"):
        compute_tier12_ora_upper_global(profiles, background.drop(columns="taxon_id"), ["trait"])


@pytest.mark.parametrize(
    ("dz", "ora_inc", "ora_dec", "label"),
    [
        (1, 1, 1, "1/3 (A; C tied)"),
        (-1, 1, 2, "2/3 (A+B; C tied)"),
        (-1, 2, 1, "1/3 (A; C tied)"),
        (1, 2, 1, "2/3 (A+B; C tied)"),
    ],
)
def test_study_vote_tie_is_neutral(dz: int, ora_inc: int, ora_dec: int, label: str) -> None:
    call = TraitCall("t", "Trait", dz, 50.0, 3, 6, ora_inc, ora_dec, False)
    assert call.arm_c_tied
    assert call.concordance_label == label


def test_arm_c_excludes_pair_when_one_side_has_zero_retained_total() -> None:
    wide_t12 = pd.DataFrame(
        [
            # S1 E1: both sides positive (inc=3/4=0.75, dec=1/4=0.25 -> diff=+0.50)
            {"study_id": "S1", "experiment_id": "E1", "inc_dec": "inc", "t1": 3, "t2": 1},
            {"study_id": "S1", "experiment_id": "E1", "inc_dec": "dec", "t1": 1, "t2": 3},
            # S1 E2: dec side has zero retained annotations -> whole pair excluded from S1 mean
            {"study_id": "S1", "experiment_id": "E2", "inc_dec": "inc", "t1": 0, "t2": 4},
            {"study_id": "S1", "experiment_id": "E2", "inc_dec": "dec", "t1": 0, "t2": 0},
            # S2 E1: inc side has zero retained annotations -> S2 has no eligible Arm C pair
            {"study_id": "S2", "experiment_id": "E1", "inc_dec": "inc", "t1": 0, "t2": 0},
            {"study_id": "S2", "experiment_id": "E1", "inc_dec": "dec", "t1": 4, "t2": 0},
        ]
    )
    diffs = arm_c_experiment_fraction_differences(wide_t12, ["t1", "t2"])
    assert diffs[["study_id", "experiment_id"]].to_dict(orient="records") == [
        {"study_id": "S1", "experiment_id": "E1"}
    ]
    assert diffs.loc[0, "t1"] == pytest.approx(0.5)
    assert diffs.loc[0, "t2"] == pytest.approx(-0.5)
    study_means = diffs.groupby("study_id")[["t1", "t2"]].mean()
    assert list(study_means.index) == ["S1"]
    assert study_means.loc["S1", "t1"] == pytest.approx(0.5)


@pytest.mark.parametrize("count_dtype", [None, "float64", "int64"])
def test_arm_c_aligns_complete_positive_pairs_by_key(count_dtype: str | None) -> None:
    profiles = pd.DataFrame(
        [
            ("paired", "a", "inc", 3, 1),
            ("inc-only", "a", "inc", 3, 1),
            ("paired", "b", "inc", 1, 3),
            ("dec-only", "a", "dec", 4, 0),
            ("paired", "b", "dec", 3, 1),
            ("paired", "a", "dec", 1, 3),
            ("zero", "both", "inc", 0, 0),
            ("zero", "both", "dec", 0, 0),
        ],
        columns=["study_id", "experiment_id", "inc_dec", "t1", "t2"],
    )
    trait_cols = ["t1", "t2"]
    counts = None if count_dtype is None else profiles[trait_cols].to_numpy(dtype=count_dtype)
    actual = arm_c_experiment_fraction_differences(profiles, trait_cols, counts=counts)
    expected = pd.DataFrame(
        [("paired", "a", 0.5, -0.5), ("paired", "b", -0.5, 0.5)],
        columns=["study_id", "experiment_id", *trait_cols],
    )
    pd.testing.assert_frame_equal(actual, expected)


def test_arm_c_votes_use_each_eligible_study_once_within_its_region() -> None:
    contrasts = pd.DataFrame(
        [
            ("S1", "a", "R1", "native"),
            ("S1", "b", "R1", "native"),
            ("S2", "excluded", "R1", "native"),
            ("S2", "a", "R1", "reversed"),
            ("S3", "a", "R1", "native"),
            ("S3", "b", "R1", "reversed"),
            ("S1", "other-site", "R2", "reversed"),
            ("S4", "excluded", "R3", "native"),
        ],
        columns=["study_id", "experiment_id", "region", "c_orient"],
    )
    differences = pd.DataFrame(
        [
            ("S2", "a", 0.5, 1e-12),
            ("S3", "b", 0.25, 0.0),
            ("S1", "a", 0.25, 0.0),
            ("S1", "other-site", 0.5, 0.0),
            ("S3", "a", 0.25, 0.0),
            ("S1", "b", 0.5, 0.0),
        ],
        columns=["study_id", "experiment_id", "t1", "t2"],
    )
    up, down = arm_c_regional_study_votes(contrasts, differences, ["t1", "t2"])
    # S1 votes up once in R1 and down in R2. S2 votes down in R1, and S3 splits evenly.
    assert up["t1"].to_dict() == {"R1": 1, "R2": 0, "R3": 0}
    assert down["t1"].to_dict() == {"R1": 1, "R2": 1, "R3": 0}
    assert up["t2"].sum() == down["t2"].sum() == 0
    empty_up, empty_down = arm_c_regional_study_votes(contrasts, differences.iloc[:0], ["t1"])
    assert empty_up["t1"].eq(0).all()
    assert empty_down["t1"].eq(0).all()
    assert list(empty_up.index) == list(empty_down.index) == ["R1", "R2", "R3"]


def test_supplement_table_renderer_preserves_lf_and_matches_committed_methods(
    tmp_path: Path,
) -> None:
    import importlib.util

    repo_root = Path(__file__).resolve().parents[1]
    script_path = repo_root / "scripts" / "adhoc" / "render_2636_supplement_table.py"
    spec = importlib.util.spec_from_file_location("render_2636_supplement_table", script_path)
    assert spec is not None
    assert spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    assert b"\r" not in mod.METHODS.read_bytes()
    assert mod.update_methods_table(mod.METHODS, mod.SOURCE, check=True) is True

    tsv_path = export_supp_table_tsv(_sample_summaries(), tmp_path)
    methods_copy = tmp_path / "methods.md"
    methods_copy.write_bytes(
        b"# Heading\r\n\r\n<!-- table-s4:start -->\r\nstale\r\n<!-- table-s4:end -->\r\n"
    )
    assert mod.update_methods_table(methods_copy, tsv_path, check=True) is False
    assert mod.update_methods_table(methods_copy, tsv_path, check=False) is True
    written = methods_copy.read_bytes()
    assert b"\r" not in written
    assert mod.update_methods_table(methods_copy, tsv_path, check=True) is True
    methods_copy.write_bytes(written.replace(b"\n", b"\r\n"))
    assert mod.update_methods_table(methods_copy, tsv_path, check=True) is False
    assert mod.update_methods_table(methods_copy, tsv_path, check=False) is True
    assert methods_copy.read_bytes() == written
