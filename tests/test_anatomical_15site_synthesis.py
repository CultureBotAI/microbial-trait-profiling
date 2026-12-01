"""Unit tests for the 15-site anatomical three-arm synthesis module (#2592)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from mtp.anatomical_15site_synthesis import (
    AEROBIC_TRAIT_ID,
    DEFAULT_TRAIT_LIST,
    REGION_SPECS,
    REQUIRED_POLICY,
    TOP_7_SITES,
    classify_oxygen_row2,
    compute_arm_a_and_c,
    compute_ora_upper_global,
    main,
    map_anatomical_region,
)
from mtp.trait_key_policy import policy_member_ids_for_trait
from mtp.trait_lists import load_trait_list


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_map_anatomical_region_enforces_exact_feces_and_rollups() -> None:
    rollup = {
        "Saliva": "Oral cavity / dental",
        "Subgingival dental plaque": "Oral cavity / dental",
        "Tongue": "Oral cavity / dental",
        "Nasopharynx": "Upper airway / nasal",
        "Conjunctiva": "Ocular / eye",
        "Sputum": "Lower airway / lung",
        "Milk": "Breast / milk",
        "Stomach": "Stomach / esophagus",
        "Skin of body": "Skin",
        "Colon": "Lower GI tract",
        "Urine": "Urinary tract",
        "Uterine cervix": "Vaginal / reproductive",
        "Vagina": "Vaginal / reproductive",
        "Blood": "Blood / systemic",
    }
    assert map_anatomical_region("Feces", rollup) == "Feces (stool)"
    assert map_anatomical_region("Feces,Blood", rollup) == "Blood, neonatal & multi-site"
    assert map_anatomical_region("Saliva", rollup) == "Saliva"
    assert map_anatomical_region("Subgingival dental plaque", rollup) == "Dental plaque & gingiva"
    assert map_anatomical_region("Tongue", rollup) == "Oral mucosa & tongue"
    assert map_anatomical_region("Uterine cervix", rollup) == "Uterine cervix & uterus"
    assert map_anatomical_region("Vagina", rollup) == "Vagina & reproductive tract"
    assert map_anatomical_region("Colon", rollup) == "Intestinal & colorectal mucosa"
    assert map_anatomical_region("Rectal lumen", {"Rectal lumen": "Other"}) == (
        "Intestinal & colorectal mucosa"
    )

    with pytest.raises(ValueError, match="Non-canonical stool spelling"):
        map_anatomical_region("feces", rollup)
    with pytest.raises(ValueError, match="Blank body_site"):
        map_anatomical_region("   ", rollup)
    with pytest.raises(ValueError, match="Unmapped body_site"):
        map_anatomical_region("Unknown tissue", rollup)


def test_compute_arm_a_and_c_and_validation_guards() -> None:
    profiles = pd.DataFrame(
        [
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "inc", "t1": 8, "t2": 2},
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "dec", "t1": 2, "t2": 8},
            {"study_id": "s2", "experiment_id": "e2", "inc_dec": "inc", "t1": 0, "t2": 0},
            {"study_id": "s2", "experiment_id": "e2", "inc_dec": "dec", "t1": 5, "t2": 5},
        ]
    )
    dz, dsh = compute_arm_a_and_c(profiles, ["t1", "t2"])
    dz_vals = dz.to_numpy(dtype=float)
    dsh_vals = dsh.to_numpy(dtype=float)
    assert dz_vals[0, 0] > 0.0
    assert dz_vals[0, 1] < 0.0
    assert pytest.approx(float(dsh_vals[0, 0]), rel=1e-9) == 0.6
    assert pd.isna(dsh_vals[1, 0])

    unmatched = profiles.iloc[:-1].copy()
    with pytest.raises(ValueError, match="unmatched inc/dec"):
        compute_arm_a_and_c(unmatched, ["t1", "t2"])


def test_compute_ora_upper_global_respects_zero_k_zero_n_and_thresholds() -> None:
    ttm = pd.DataFrame(
        {
            "subject_id": [f"NCBITaxon:{i}" for i in range(1, 101)],
            "t_hit": [1 if i <= 7 else 0 for i in range(1, 101)],
            "t_zero": [0 for _ in range(100)],
        }
    )
    # C(7,4) / C(100,4) = 35 / 3,921,225 ≈ 8.926e-6:
    # With 2 N>0 profiles (m=2), BH q = 1.785e-5 <= 0.001 (hit).
    # If 200 N==0 profiles were wrongly included in m (m=202), BH q ≈ 1.80e-3 > 0.001 (missed).
    base_rows = [
        {
            "study_id": "s1",
            "experiment_id": "e1",
            "inc_dec": "inc",
            "taxa_count": 4,
            "t_hit": 4,
            "t_zero": 0,
        },
        {
            "study_id": "s1",
            "experiment_id": "e1",
            "inc_dec": "dec",
            "taxa_count": 4,
            "t_hit": 0,
            "t_zero": 0,
        },
    ]
    zero_n_rows = [
        {
            "study_id": f"sz{j}",
            "experiment_id": f"ez{j}",
            "inc_dec": direction,
            "taxa_count": 0,
            "t_hit": 0,
            "t_zero": 0,
        }
        for j in range(100)
        for direction in ("inc", "dec")
    ]
    ora = pd.DataFrame([*base_rows, *zero_n_rows])
    sig = compute_ora_upper_global(ora, ttm, ["t_hit", "t_zero"])
    assert bool(sig["t_hit"].iloc[0]) is True
    assert bool(sig["t_hit"].iloc[1]) is False
    assert bool(sig["t_zero"].iloc[0]) is False
    assert not bool(sig["t_hit"].iloc[2:].any())

    with pytest.raises(ValueError, match="unmatched inc/dec"):
        compute_ora_upper_global(pd.DataFrame(base_rows[:1]), ttm, ["t_hit", "t_zero"])


def test_classify_oxygen_row2_modes() -> None:
    dz_fac = pd.DataFrame(
        {
            "METPO:1000608": [0.8, 0.7, 0.6],
            "METPO:1000607": [-0.6, -0.5, -0.4],
            "METPO:1000603": [-0.4, -0.3, -0.2],
        }
    )
    assert classify_oxygen_row2(5, dz_fac, dz_fac) == ("Low support (<10s)", "3:0", "low")
    assert classify_oxygen_row2(15, dz_fac, dz_fac) == (
        "Facultative \u2191 / Obl.\u2193",
        "3:0",
        "fac_up",
    )

    dz_inv = pd.DataFrame(
        {
            "METPO:1000608": [-0.5, -0.4, 0.1],
            "METPO:1000607": [0.6, 0.5, 0.3],
            "METPO:1000603": [0.4, 0.4, 0.2],
        }
    )
    assert classify_oxygen_row2(15, dz_inv, dz_inv) == (
        "Obl. anaerobe \u2191 (Inverts)",
        "0:2",
        "ana_up",
    )


def test_end_to_end_cli_writes_verified_artifacts_and_guards_overwrite(tmp_path: Path) -> None:
    declared = load_trait_list(DEFAULT_TRAIT_LIST)
    all_traits = [*declared.trait_ids, AEROBIC_TRAIT_ID]

    core_dir = tmp_path / "core_run"
    (core_dir / "steps/count_profiles/derived").mkdir(parents=True)
    (core_dir / "steps/ora_profiles/derived").mkdir(parents=True)
    (core_dir / "steps/export_tables/derived").mkdir(parents=True)
    (core_dir / "steps/taxa_matrix/derived").mkdir(parents=True)

    col_rows = []
    for tid in all_traits:
        members = (
            list(policy_member_ids_for_trait(tid, trait_key_policy=REQUIRED_POLICY))
            if tid == "METPO:1000608"
            else [tid]
        )
        col_rows.append(
            {
                "column_id": tid,
                "object_name": tid.split(":")[-1],
                "trait_key_policy": REQUIRED_POLICY,
                "trait_member_ids_json": json.dumps(members),
            }
        )
    pd.DataFrame(col_rows).to_csv(
        core_dir / "steps/taxa_matrix/derived/taxa_trait_matrix_columns.tsv",
        sep="\t",
        index=False,
    )

    ttm_rows = []
    for idx in range(1, 61):
        row_t: dict[str, int | str] = {"subject_id": f"NCBITaxon:{idx}"}
        for t_idx, tid in enumerate(all_traits):
            row_t[tid] = 1 if (idx + t_idx) % 5 == 0 else 0
        ttm_rows.append(row_t)
    pd.DataFrame(ttm_rows).to_csv(
        core_dir / "steps/taxa_matrix/derived/taxa_trait_matrix.tsv",
        sep="\t",
        index=False,
    )

    rollup_sites = [
        ("Feces", "Feces"),
        ("Saliva", "Oral cavity / dental"),
        ("Dental plaque", "Oral cavity / dental"),
        ("Tongue", "Oral cavity / dental"),
        ("Nasopharynx", "Upper airway / nasal"),
        ("Conjunctiva", "Ocular / eye"),
        ("Lung", "Lower airway / lung"),
        ("Milk", "Breast / milk"),
        ("Stomach", "Stomach / esophagus"),
        ("Skin epithelium", "Skin"),
        ("Colon", "Lower GI tract"),
        ("Urine", "Urinary tract"),
        ("Uterine cervix", "Vaginal / reproductive"),
        ("Vagina", "Vaginal / reproductive"),
        ("Blood", "Blood / systemic"),
    ]
    rollup_path = tmp_path / "rollups.tsv"
    rollup_records = [
        {"raw_body_site": raw, "body_site_group": grp}
        for raw, grp in rollup_sites
        if raw != "Feces"
    ]
    pd.DataFrame(rollup_records).to_csv(rollup_path, sep="\t", index=False)

    exp_rows = []
    cnt_rows = []
    ora_rows = []
    for s_idx, (raw_bs, _) in enumerate(rollup_sites):
        for rep in range(2):
            sid = f"bsdb:{1000 + s_idx * 10 + rep}"
            eid = f"{sid}-1"
            exp_rows.append(
                {
                    "study_id": sid,
                    "experiment_id": eid,
                    "condition": f"Condition_{s_idx % 3}",
                    "body_site": raw_bs,
                }
            )
            inc_row: dict[str, int | str] = {
                "study_id": sid,
                "experiment_id": eid,
                "inc_dec": "inc",
            }
            dec_row: dict[str, int | str] = {
                "study_id": sid,
                "experiment_id": eid,
                "inc_dec": "dec",
            }
            ora_inc: dict[str, int | str] = {
                "study_id": sid,
                "experiment_id": eid,
                "inc_dec": "inc",
                "taxa_count": 6,
            }
            ora_dec: dict[str, int | str] = {
                "study_id": sid,
                "experiment_id": eid,
                "inc_dec": "dec",
                "taxa_count": 6,
            }
            for t_idx, tid in enumerate(all_traits):
                inc_row[tid] = (t_idx % 4) + 2 if t_idx < 7 else 1
                dec_row[tid] = 1 if t_idx < 7 else (t_idx % 4) + 2
                ora_inc[tid] = 3 if t_idx == 0 else 0
                ora_dec[tid] = 3 if t_idx == 7 else 0
            cnt_rows.extend([inc_row, dec_row])
            ora_rows.extend([ora_inc, ora_dec])

    pd.DataFrame(exp_rows).to_csv(
        core_dir / "steps/export_tables/derived/experiments.tsv", sep="\t", index=False
    )
    pd.DataFrame(cnt_rows).to_csv(
        core_dir / "steps/count_profiles/derived/study_trait_profiles_wide.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(ora_rows).to_csv(
        core_dir / "steps/ora_profiles/derived/study_trait_profiles_ora_wide.tsv",
        sep="\t",
        index=False,
    )

    out_dir = tmp_path / "out_synthesis"
    rc = main(
        [
            "--core-run",
            str(core_dir),
            "--body-site-rollups",
            str(rollup_path),
            "--output-dir",
            str(out_dir),
            "--code-commit",
            "abc1234",
        ]
    )
    assert rc == 0

    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["code_commit"] == "abc1234"
    assert prov["trait_key_policy"] == REQUIRED_POLICY
    assert prov["corpus_totals"]["pairs"] == 30
    assert len(prov["outputs"]) == 7
    for fname, expected_hash in prov["outputs"].items():
        fpath = out_dir / fname
        assert fpath.is_file()
        assert fpath.stat().st_size < 500 * 1024
        assert _sha256(fpath) == expected_hash

    summary_df = pd.read_csv(out_dir / "anatomy_15site_three_arm_summary.tsv", sep="\t")
    assert len(summary_df) == len(REGION_SPECS)
    top7_df = pd.read_csv(out_dir / "anatomy_top7_strong_dz_by_trait.tsv", sep="\t")
    assert list(top7_df["anatomical_region"]) == list(TOP_7_SITES)

    with pytest.raises(FileExistsError, match="--overwrite"):
        main(
            [
                "--core-run",
                str(core_dir),
                "--body-site-rollups",
                str(rollup_path),
                "--output-dir",
                str(out_dir),
            ]
        )

    # Reject non-union column metadata
    bad_cols_path = core_dir / "steps/taxa_matrix/derived/taxa_trait_matrix_columns.tsv"
    bad_cols = pd.read_csv(bad_cols_path, sep="\t")
    bad_cols.loc[bad_cols["column_id"] == "METPO:1000608", "trait_member_ids_json"] = (
        '["METPO:1000608"]'
    )
    bad_cols.to_csv(bad_cols_path, sep="\t", index=False)
    with pytest.raises(ValueError, match="do not match facultative_union_v1"):
        main(
            [
                "--core-run",
                str(core_dir),
                "--body-site-rollups",
                str(rollup_path),
                "--output-dir",
                str(out_dir),
                "--overwrite",
            ]
        )
