"""Unit tests for the 15-site oxygen-axis figure and directional trait co-occurrence module."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mtp.anatomical_15site_cooccurrence import (
    REGION_MAP,
    REGION_ORDER,
    REGION_TARGETS,
    RegionSummary,
    TraitCall,
    build_cooccurrence_matrix,
    classify_oxygen_axis,
    compute_tier12_ora_upper_global,
    export_supp_table_tsv,
)


def test_region_order_matches_targets_and_map() -> None:
    ordered_names = [name for name, _ in REGION_ORDER]
    assert len(ordered_names) == 15
    assert set(ordered_names) == set(REGION_TARGETS)
    assert set(REGION_MAP.values()) == set(ordered_names)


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
