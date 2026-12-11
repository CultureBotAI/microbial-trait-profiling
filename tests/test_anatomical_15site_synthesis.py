"""Unit tests for the 15-site anatomical three-arm synthesis module (#2592, #2752-#2762)."""

from __future__ import annotations

import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from mtp.anatomical_15site_synthesis import (
    AEROBIC_TRAIT_ID,
    DEFAULT_OUTPUT_DIR,
    DEFAULT_TRAIT_LIST,
    FIGURE_WIDTH_IN,
    OWNED_OUTPUT_FILES,
    REQUIRED_POLICY,
    TOP_7_COUNT,
    TOP_7_MIN_STUDIES,
    UNVERIFIED_EXPLICIT_LABEL,
    RegionRecord,
    RegionTraitStats,
    _select_directional_candidates,
    build_anatomical_15site_synthesis,
    classify_oxygen_row2,
    compute_arm_a_and_c,
    compute_ora_upper_global,
    main,
    map_anatomical_region,
    resolve_inputs,
    select_top_regions,
)
from mtp.trait_key_policy import policy_member_ids_for_trait
from mtp.trait_lists import load_trait_list


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_map_anatomical_region_exact_feces_before_trim_and_six_overrides() -> None:
    """Verify #2759 (literal Feces before strip) and #2752 (six source-verified overrides)."""
    rollup = {"Saliva": "Oral cavity / dental"}
    assert map_anatomical_region("Feces", rollup) == "Feces (stool)"
    assert map_anatomical_region("Feces,Blood", rollup) == "Blood, neonatal & multi-site"
    assert map_anatomical_region("Saliva", rollup) == "Saliva"

    # #2759: padded, case-variant, and compound non-canonical stool strings must fail
    for bad_stool in (" Feces ", "Feces ", " Feces", "\tFeces\n", "feces", "FECES", "Feces,feces"):
        with pytest.raises(ValueError, match="stool spelling"):
            map_anatomical_region(bad_stool, rollup)
    with pytest.raises(ValueError, match="whitespace"):
        map_anatomical_region("Saliva ", rollup)
    with pytest.raises(ValueError, match="Blank body_site"):
        map_anatomical_region("   ", rollup)

    # #2752: six source-verified experiment overrides match mtp.anatomical_15site_cooccurrence
    six_cases = [
        ("bsdb:39469457", "bsdb:39469457-5", "Mucosa of pyloric antrum", "Stomach & esophagus"),
        ("bsdb:33565055", "bsdb:33565055-1", "Cheek,Forehead", "Skin"),
        ("bsdb:33565055", "bsdb:33565055-3", "Cheek,Forehead", "Skin"),
        ("bsdb:33565055", "bsdb:33565055-4", "Cheek,Forehead", "Skin"),
        ("bsdb:33879972", "bsdb:33879972-2", "Mucus", "Intestinal & colorectal mucosa"),
        ("bsdb:40013792", "bsdb:40013792-1", "Mucosa", "Intestinal & colorectal mucosa"),
    ]
    for sid, eid, raw_site, expected_region in six_cases:
        assert (
            map_anatomical_region(raw_site, rollup, study_id=sid, experiment_id=eid)
            == expected_region
        )
        # Without the verified experiment override, generic/ambiguous site strings must fail
        with pytest.raises(ValueError, match="override"):
            map_anatomical_region(
                raw_site,
                {raw_site: "Oral cavity / dental"},
                study_id="bsdb:99999999",
                experiment_id="bsdb:99999999-1",
            )

    # Override fails if source body_site changes
    with pytest.raises(ValueError, match="Source body site changed"):
        map_anatomical_region(
            "Feces",
            rollup,
            study_id="bsdb:39469457",
            experiment_id="bsdb:39469457-5",
        )


def test_compute_arm_a_and_c_and_validation_guards() -> None:
    """Verify Arm C zero-denominator exclusion and strict integer count validation."""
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

    with pytest.raises(ValueError, match="finite nonnegative integers"):
        compute_arm_a_and_c(profiles.assign(t1=[1.5, 2, 0, 5]), ["t1", "t2"])

    unmatched = profiles.iloc[:-1].copy()
    with pytest.raises(ValueError, match="unmatched inc/dec"):
        compute_arm_a_and_c(unmatched, ["t1", "t2"])


def test_ora_validates_support_integers_and_unique_taxon_ids_before_adjustment() -> None:
    """Verify #2758: shared validated ORA contract rejects invalid support and duplicate taxa."""
    ttm = pd.DataFrame(
        {
            "taxon_id": [f"NCBITaxon:{i}" for i in range(1, 101)],
            "t_hit": [1 if i <= 7 else 0 for i in range(1, 101)],
            "t_zero": [0 for _ in range(100)],
        }
    )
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

    # Exact #2758 counterexample: 4-taxon background with K=1 carrier, draw n=1, observed k=2
    bg4 = pd.DataFrame({"taxon_id": ["t1", "t2", "t3", "t4"], "tr": [1, 0, 0, 0]})
    bad_support = pd.DataFrame(
        [
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "inc", "taxa_count": 1, "tr": 2},
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "dec", "taxa_count": 1, "tr": 0},
        ]
    )
    with pytest.raises(ValueError, match="hypergeometric support"):
        compute_ora_upper_global(bad_support, bg4, ["tr"])

    # Fractional input rejected instead of silently truncated
    frac_ora = pd.DataFrame(
        [
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "inc", "taxa_count": 2.5, "tr": 1},
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "dec", "taxa_count": 2.0, "tr": 0},
        ]
    )
    with pytest.raises(ValueError, match="ORA sample counts"):
        compute_ora_upper_global(frac_ora, bg4, ["tr"])

    # Duplicate or missing taxon_id rejected
    dup_bg = bg4.assign(taxon_id=["t1", "t1", "t3", "t4"])
    valid_ora = pd.DataFrame(
        [
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "inc", "taxa_count": 1, "tr": 1},
            {"study_id": "s1", "experiment_id": "e1", "inc_dec": "dec", "taxa_count": 1, "tr": 0},
        ]
    )
    with pytest.raises(ValueError, match="nonempty, unique taxon_id"):
        compute_ora_upper_global(valid_ora, dup_bg, ["tr"])
    with pytest.raises(ValueError, match="identify each background taxon"):
        compute_ora_upper_global(valid_ora, bg4.drop(columns=["taxon_id"]), ["tr"])


def test_classify_oxygen_row2_requires_two_trait_opposite_study_means() -> None:
    """Verify #2755: Dental/Vaginal positive-positive means are not marked Inverts."""
    dz_fac = pd.DataFrame(
        {
            "METPO:1000608": [0.8, 0.7, 0.6],
            "METPO:1000607": [-0.6, -0.5, -0.4],
            "METPO:1000603": [-0.4, -0.3, -0.2],
        }
    )
    assert classify_oxygen_row2(5, dz_fac, dz_fac) == ("Exploratory (<10s)", "3:0", "low")
    assert classify_oxygen_row2(15, dz_fac, dz_fac) == ("Fac \u2191 / Obl \u2193", "3:0", "fac_up")

    # True two-trait inversion: Obl >= +0.20, Fac < 0, and q_obl_up > q_fac_up
    dz_inv = pd.DataFrame(
        {
            "METPO:1000608": [-0.5, -0.4, 0.1],
            "METPO:1000607": [0.6, 0.5, 0.3],
            "METPO:1000603": [0.0, 0.0, 0.0],
        }
    )
    assert classify_oxygen_row2(15, dz_inv, dz_inv) == (
        "Obl \u2191 / Fac \u2193 (Inv)",
        "0:2",
        "ana_up",
    )

    # Dental (+0.0593 / +0.7312) and Vaginal (+0.1517 / +0.4693): both means positive -> NOT Inverts
    dz_dental_pairs = pd.DataFrame(
        {
            "METPO:1000608": [-0.2, -0.1, 0.48],
            "METPO:1000607": [0.8, 0.7, 0.7],
        }
    )
    dz_dental_studies = pd.DataFrame(
        {
            "METPO:1000608": [0.0593, 0.0593],
            "METPO:1000607": [0.7312, 0.7312],
        }
    )
    badge, quad, kind = classify_oxygen_row2(21, dz_dental_pairs, dz_dental_studies)
    assert "Inv" not in badge
    assert kind == "co_up"
    assert quad == "0:2"

    # Broader METPO:1000603 alone cannot trigger Inverts when METPO:1000607 < 0.20
    dz_broad_only = pd.DataFrame(
        {
            "METPO:1000608": [-0.3, -0.2, -0.1],
            "METPO:1000607": [0.05, 0.05, 0.05],
            "METPO:1000603": [0.9, 0.9, 0.9],
        }
    )
    badge_b, _, kind_b = classify_oxygen_row2(15, dz_broad_only, dz_broad_only)
    assert "Inv" not in badge_b
    assert kind_b != "ana_up"


def test_strict_concordance_star_requires_raw_majority_and_labels_ties() -> None:
    """Verify #2754: 11/22 tied vote never earns a 3-arm star, and >=2 scored studies preferred."""
    vaginal_obl = RegionTraitStats(
        trait_id="METPO:1000607",
        display_label="Obligately anaerobic",
        figure_label="Obligately anaerobic",
        official_label="obligately anaerobic",
        study_dz=0.4693,
        study_ci95_low=0.1,
        study_ci95_high=0.8,
        study_t_p=0.01,
        comp_dz=0.5166,
        sdz_up=15,
        sdz_active=22,
        sdz_pct_up=68.2,
        noel_up=11,
        noel_active=22,
        noel_pct_up=50.0,
        ora_inc=9,
        ora_dec=2,
    )
    assert vaginal_obl.arm_c_tied is True
    assert vaginal_obl.strict_3arm_inc is False
    assert vaginal_obl.concordance_label("inc") == "2/3 (A+B; C tied)"

    # 1/1 single-study raw vote is passed over when >=2 scored-study candidates exist
    one_of_one = RegionTraitStats(
        "t_rare",
        "Rare",
        "Rare",
        "rare",
        0.95,
        None,
        None,
        None,
        0.95,
        1,
        1,
        100.0,
        1,
        1,
        100.0,
        1,
        0,
    )
    multi_a = RegionTraitStats(
        "t_a", "A", "A", "a", 0.51, None, None, None, 0.50, 3, 4, 75.0, 3, 4, 75.0, 1, 0
    )
    multi_b = RegionTraitStats(
        "t_b", "B", "B", "b", 0.46, None, None, None, 0.45, 4, 4, 100.0, 4, 4, 100.0, 0, 0
    )
    assert one_of_one.strict_3arm_inc is False
    selected = _select_directional_candidates(
        ["t_rare", "t_a", "t_b"],
        {"t_rare": one_of_one, "t_a": multi_a, "t_b": multi_b},
        direction="inc",
    )
    assert [s.trait_id for s in selected] == ["t_a", "t_b"]
    assert multi_a.strict_3arm_inc is True
    assert multi_b.strict_3arm_inc is False

    for direction, sign in (("inc", 1), ("dec", -1)):
        tied = replace(multi_a, trait_id="t_tie", study_dz=sign * 0.7, noel_up=2)
        backed = replace(multi_a, study_dz=sign * 0.4, noel_up=3 if sign == 1 else 1)
        single = replace(one_of_one, study_dz=sign * 0.95, noel_up=int(sign == 1))
        other_single = replace(single, trait_id="t_other", study_dz=sign * 0.8)
        second_backed = replace(backed, trait_id="t_second", study_dz=sign * 0.3)
        for candidates, expected in (
            ([single, other_single, backed], [backed, single]),
            ([backed, second_backed, tied], [tied, backed]),
        ):
            by_id = {t.trait_id: t for t in candidates}
            assert (
                list(_select_directional_candidates(list(by_id), by_id, direction=direction))
                == expected
            )

    opposing = replace(multi_a, noel_up=1, noel_active=5, ora_inc=4, ora_dec=1)
    assert opposing.concordance_label("inc") == "2/3 (A+B)"
    assert opposing.concordance_label("dec") == "1/3 (C)"
    assert replace(opposing, noel_up=5).concordance_label("dec") == "0/3 (none)"
    with pytest.raises(ValueError, match="direction"):
        opposing.concordance_label("invalid")


@pytest.mark.parametrize(("obligate_mean", "expected"), [(0.18, "mixed"), (0.20, "co_up")])
def test_oxygen_coincrease_uses_existing_obligate_threshold(
    obligate_mean: float, expected: str
) -> None:
    means = pd.DataFrame({"METPO:1000608": [0.27], "METPO:1000607": [obligate_mean]})
    assert classify_oxygen_row2(12, means, means)[2] == expected


def test_top7_site_selection_enforces_study_cutoff_and_effect_ranking() -> None:
    """Verify #2753: dynamic ranking over studies >= 12 by max |study_dz|."""
    dummy_t = RegionTraitStats(
        "t", "T", "T", "t", 0.1, None, None, None, 0.1, 2, 3, 66.7, 2, 3, 66.7, 0, 0
    )
    specs = [
        ("Low_support_huge_effect", 9, 18, 1.20),
        ("Below_12_studies", 11, 22, 0.95),
        ("Site_A", 20, 31, 0.4384),  # e.g. Oral mucosa
        ("Site_B", 16, 35, 0.3652),  # e.g. Intestinal
        ("Site_C", 355, 595, 0.3881),
        ("Site_D", 21, 29, 0.7613),
        ("Site_E", 15, 21, 0.6378),
        ("Site_F", 12, 22, 0.6138),
        ("Site_G", 22, 43, 0.5730),
        ("Site_H", 25, 32, 0.5011),
        ("Site_I", 43, 68, 0.2782),
    ]
    recs = [
        RegionRecord(
            region_index=idx,
            region=name,
            organ_system="Gastrointestinal",
            anchor_x=1.0,
            anchor_y=1.0,
            badge_x=1.5,
            badge_y=1.0,
            radius=0.05,
            pairs=pairs,
            profiles=2 * pairs,
            studies=studies,
            diseases=5,
            low_support=studies < 10,
            oxygen_badge="Mixed / Neutral",
            fac_vs_obl_quadrant="1:1",
            fac_study_dz=0.0,
            obl_study_dz=0.0,
            oxygen_kind="mixed",
            max_abs_study_dz=max_dz,
            top_inc=(dummy_t,),
            top_dec=(dummy_t,),
            traits={"t": dummy_t},
        )
        for idx, (name, studies, pairs, max_dz) in enumerate(specs, start=1)
    ]
    top7 = select_top_regions(recs, min_studies=TOP_7_MIN_STUDIES, top_k=TOP_7_COUNT)
    assert len(top7) == 7
    assert all(r.studies >= TOP_7_MIN_STUDIES for r in top7)
    assert [r.region for r in top7] == [
        "Site_D",
        "Site_E",
        "Site_F",
        "Site_G",
        "Site_H",
        "Site_A",
        "Site_C",
    ]


def _build_synthetic_dataset(
    tmp_path: Path, extra_trait: str | None = None
) -> tuple[dict[str, Path], list[str]]:
    declared = load_trait_list(DEFAULT_TRAIT_LIST)
    all_traits = [*declared.trait_ids, AEROBIC_TRAIT_ID]
    if extra_trait is not None:
        all_traits.append(extra_trait)
    data_dir = tmp_path / "inputs"
    data_dir.mkdir(parents=True)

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
    col_path = data_dir / "taxa_trait_matrix_columns.tsv"
    pd.DataFrame(col_rows).to_csv(col_path, sep="\t", index=False)

    ttm_rows = []
    for idx in range(1, 61):
        row_t: dict[str, int | str] = {"taxon_id": f"NCBITaxon:{idx}"}
        for t_idx, tid in enumerate(all_traits):
            row_t[tid] = 1 if (idx + t_idx) % 5 == 0 else 0
        ttm_rows.append(row_t)
    ttm_path = data_dir / "taxa_trait_matrix.tsv"
    pd.DataFrame(ttm_rows).to_csv(ttm_path, sep="\t", index=False)

    sites = [
        "Feces",
        "Saliva",
        "Dental plaque",
        "Tongue",
        "Nasopharynx",
        "Conjunctiva",
        "Lung",
        "Milk",
        "Stomach",
        "Skin epithelium",
        "Colon",
        "Urine",
        "Uterine cervix",
        "Vagina",
        "Blood",
    ]
    rollup_path = data_dir / "rollups.tsv"
    pd.DataFrame([{"raw_body_site": "Saliva", "body_site_group": "Oral cavity / dental"}]).to_csv(
        rollup_path, sep="\t", index=False
    )

    exp_rows = []
    cnt_rows = []
    ora_rows = []
    for s_idx, raw_bs in enumerate(sites):
        n_reps = 14 if raw_bs == "Feces" else 2
        for rep in range(n_reps):
            sid = f"bsdb:{1000 + s_idx * 20 + rep}"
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
                if raw_bs == "Feces" and t_idx == 0:
                    # Strong consistent shift across 14 studies -> tiny positive p < 1e-8 (#2756)
                    inc_row[tid] = 20 + (rep % 2)
                    dec_row[tid] = 1
                else:
                    inc_row[tid] = (t_idx % 4) + 2 if t_idx < 7 else 1
                    dec_row[tid] = 1 if t_idx < 7 else (t_idx % 4) + 2
                ora_inc[tid] = 3 if t_idx == 0 else 0
                ora_dec[tid] = 3 if t_idx == 7 else 0
            cnt_rows.extend([inc_row, dec_row])
            ora_rows.extend([ora_inc, ora_dec])

    exp_path = data_dir / "experiments.tsv"
    cnt_path = data_dir / "study_trait_profiles_wide.tsv"
    ora_path = data_dir / "study_trait_profiles_ora_wide.tsv"
    pd.DataFrame(exp_rows).to_csv(exp_path, sep="\t", index=False)
    pd.DataFrame(cnt_rows).to_csv(cnt_path, sep="\t", index=False)
    pd.DataFrame(ora_rows).to_csv(ora_path, sep="\t", index=False)
    return (
        {
            "profiles": cnt_path,
            "ora_profiles": ora_path,
            "experiments": exp_path,
            "taxa_matrix": ttm_path,
            "column_metadata": col_path,
            "body_site_rollups": rollup_path,
        },
        all_traits,
    )


def test_explicit_mode_unverified_labels_pvalues_and_safe_replacement(tmp_path: Path) -> None:
    """Verify #2756 (p-values), #2757 (explicit vs core labels), and #2760 (atomic publish)."""
    import matplotlib

    paths, all_traits = _build_synthetic_dataset(tmp_path)

    # #2757: --core-run without run.json is rejected
    fake_core = tmp_path / "no_manifest_core"
    fake_core.mkdir()
    with pytest.raises(FileNotFoundError, match=r"run\.json"):
        main(["--core-run", str(fake_core), "--output-dir", str(tmp_path / "unused")])

    out_dir = tmp_path / "out_synthesis"
    sentinel = out_dir / "unrelated_notes.txt"
    if sys.platform != "win32":
        out_dir.mkdir()
        sentinel.write_text("keep this note\n", encoding="utf-8")

    explicit_args = [
        "--profiles",
        str(paths["profiles"]),
        "--ora-profiles",
        str(paths["ora_profiles"]),
        "--experiments",
        str(paths["experiments"]),
        "--taxa-matrix",
        str(paths["taxa_matrix"]),
        "--column-metadata",
        str(paths["column_metadata"]),
        "--body-site-rollups",
        str(paths["body_site_rollups"]),
        "--output-dir",
        str(out_dir),
        "--code-commit",
        "commit_v1",
    ]
    assert main(explicit_args) == 0
    if sys.platform == "win32":
        sentinel.write_text("keep this note\n", encoding="utf-8")
    # #2760: unrelated sentinel survives initial publish
    assert sentinel.read_text(encoding="utf-8") == "keep this note\n"

    prov_v1 = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    # #2757: explicit mode never claims release cohort/orientation/rollup or 342 traits
    assert prov_v1["verification_mode"] == UNVERIFIED_EXPLICIT_LABEL
    assert prov_v1["contrast_population"] == UNVERIFIED_EXPLICIT_LABEL
    assert prov_v1["direction_basis"] == UNVERIFIED_EXPLICIT_LABEL
    assert prov_v1["strain_rollup"] == UNVERIFIED_EXPLICIT_LABEL
    assert prov_v1["corpus_totals"]["retained_traits"] == len(all_traits)
    readme_txt = (out_dir / "README.md").read_text(encoding="utf-8")
    assert UNVERIFIED_EXPLICIT_LABEL in readme_txt
    assert "`342` retained" not in readme_txt
    svg_txt = (out_dir / "anatomy_15site_three_arm_synthesis.svg").read_text(encoding="utf-8")
    assert f"({len(all_traits)} traits)" in svg_txt
    assert "342 traits" not in svg_txt
    labels = ET.fromstring(svg_txt).findall(".//{http://www.w3.org/2000/svg}text")
    assert any(f"({len(all_traits)} traits)" in "".join(label.itertext()) for label in labels)
    pdf_bytes = (out_dir / "anatomy_15site_three_arm_synthesis.pdf").read_bytes()
    assert b"/Subtype /CIDFontType2" in pdf_bytes
    assert b"/FontFile2" in pdf_bytes
    assert b"/Subtype /Type3" not in pdf_bytes

    replay_dir = tmp_path / "replay"
    with matplotlib.rc_context(
        {"font.sans-serif": ["Helvetica"], "pdf.use14corefonts": True, "savefig.bbox": "tight"}
    ):
        assert main([*explicit_args, "--output-dir", str(replay_dir)]) == 0
    for name in OWNED_OUTPUT_FILES:
        assert (out_dir / name).read_bytes() == (replay_dir / name).read_bytes(), name
    assert prov_v1["outputs"] == {
        name: _sha256(replay_dir / name) for name in OWNED_OUTPUT_FILES if name != "provenance.json"
    }

    # #2761: legibility metrics recorded and within journal limits
    leg = prov_v1["figure_legibility"]
    assert leg["width_in"] == pytest.approx(FIGURE_WIDTH_IN)
    assert leg["min_font_pt"] >= 6.0
    assert leg["min_stroke_pt"] >= 0.5
    assert leg["text_overlap_count"] == 0
    assert leg["text_line_crossing_count"] == 0

    # #2756: small fecal p-value (< 1e-6) retained as positive float, never 0.0
    detail_df = pd.read_csv(out_dir / "anatomy_15site_all_traits_detail.tsv", sep="\t")
    fecal_lead = detail_df.loc[
        (detail_df["anatomical_region"] == "Feces (stool)")
        & (detail_df["trait_id"] == all_traits[0])
    ].iloc[0]
    assert 0.0 < float(fecal_lead["study_t_p"]) < 1e-6

    # Save v1 snapshot of all 8 owned files
    v1_bytes = {fname: (out_dir / fname).read_bytes() for fname in OWNED_OUTPUT_FILES}
    if sys.platform == "win32":
        with pytest.raises(FileExistsError, match="new output directory"):
            main([*explicit_args, "--overwrite", "--code-commit", "commit_v2"])
        assert sentinel.read_text(encoding="utf-8") == "keep this note\n"
        assert {name: (out_dir / name).read_bytes() for name in OWNED_OUTPUT_FILES} == v1_bytes
        return

    # #2760: inject failure halfway through replacement -> v1 restored intact + sentinel preserved
    parsed_ns = resolve_inputs(
        type(
            "Args",
            (),
            {
                "core_run": None,
                "profiles": paths["profiles"],
                "ora_profiles": paths["ora_profiles"],
                "experiments": paths["experiments"],
                "taxa_matrix": paths["taxa_matrix"],
                "column_metadata": paths["column_metadata"],
                "body_site_rollups": paths["body_site_rollups"],
                "trait_list": DEFAULT_TRAIT_LIST,
            },
        )()
    )
    calls = 0

    def failing_replace(src: Path, dst: Path) -> None:
        nonlocal calls
        calls += 1
        if calls == 4:
            raise OSError("Injected mid-publish failure")
        src.replace(dst)

    with pytest.raises(OSError, match="Injected mid-publish failure"):
        build_anatomical_15site_synthesis(
            parsed_ns,
            out_dir,
            code_commit="commit_failed",
            overwrite=True,
            replace_fn=failing_replace,
        )

    assert sentinel.read_text(encoding="utf-8") == "keep this note\n"
    for fname, expected_content in v1_bytes.items():
        assert (out_dir / fname).read_bytes() == expected_content
        assert not (out_dir / fname).is_symlink()
    assert not (out_dir / ".mtp-synthesis-publication").exists()

    # Successful --overwrite replaces owned files and still preserves sentinel
    assert main([*explicit_args, "--overwrite", "--code-commit", "commit_v2"]) == 0
    assert sentinel.read_text(encoding="utf-8") == "keep this note\n"
    prov_v2 = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov_v2["code_commit"] == "commit_v2"


def test_core_manifest_verification_detects_tampering(tmp_path: Path) -> None:
    """Verify #2757: valid run.json binds cohort semantics and rejects tampered artifacts."""
    custom_trait = "METPO:1000900"
    paths, _ = _build_synthetic_dataset(tmp_path, extra_trait=custom_trait)
    custom_list = tmp_path / "custom_traits.txt"
    custom_list.write_text(f"{custom_trait}\n{AEROBIC_TRAIT_ID}\n", encoding="utf-8")
    core_dir = tmp_path / "verified_core"
    core_dir.mkdir()
    cs_path = core_dir / "contrast_selection.json"
    cs_path.write_text(
        json.dumps(
            {
                "population": "custom_subset_controls",
                "output_direction_basis": "disease_vs_comparison",
            }
        ),
        encoding="utf-8",
    )
    manifest: dict[str, Any] = {
        "run_id": "run-synth-01",
        "status": "completed",
        "error": None,
        "trait_key_policy": REQUIRED_POLICY,
        "contrast_population": "custom_subset_controls",
        "direction_basis": "disease_vs_comparison",
        "parameters": [{"name": "strain_rollup", "value": "off"}],
        "artifacts": [
            {
                "product_id": "count_profiles",
                "path": str(paths["profiles"]),
                "sha256": _sha256(paths["profiles"]),
            },
            {
                "product_id": "ora_profiles",
                "path": str(paths["ora_profiles"]),
                "sha256": _sha256(paths["ora_profiles"]),
            },
            {
                "product_id": "experiments",
                "path": str(paths["experiments"]),
                "sha256": _sha256(paths["experiments"]),
            },
            {
                "product_id": "taxa_matrix",
                "path": str(paths["taxa_matrix"]),
                "sha256": _sha256(paths["taxa_matrix"]),
            },
            {
                "product_id": "feature_metadata",
                "path": str(paths["column_metadata"]),
                "sha256": _sha256(paths["column_metadata"]),
            },
            {
                "product_id": "contrast_selection",
                "path": str(cs_path),
                "sha256": _sha256(cs_path),
            },
        ],
    }
    manifest_path = core_dir / "run.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    out_dir = tmp_path / "core_out"
    args = [
        "--core-run",
        str(core_dir),
        "--body-site-rollups",
        str(paths["body_site_rollups"]),
        "--output-dir",
        str(out_dir),
        "--trait-list",
        str(custom_list),
    ]
    assert main(args) == 0
    assert main([*args, "--exclude-within-patient"]) == 0
    for directory in (out_dir, out_dir / "without-within-patient"):
        readme = (directory / "README.md").read_text()
        svg = (directory / "anatomy_15site_three_arm_synthesis.svg").read_text()
        assert "42-study" in readme
        assert "42 studies" in svg
        assert "custom_traits.txt" in readme
        assert "2 distinct traits" in readme
        assert "Candidates: 2 traits" in svg
        for release_text in ("Tier 1+2", "548-study", "547-study", "13-trait"):
            assert release_text not in readme
            assert release_text not in svg
        columns = pd.read_csv(directory / "anatomy_top7_strong_dz_by_trait.tsv", sep="\t").columns
        assert f"{custom_trait}_study_dz" in columns
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["verification_mode"] == "verified_core_manifest"
    assert prov["contrast_population"] == "custom_subset_controls"
    assert prov["strain_rollup"] == "off"
    assert prov["extra_candidate_traits"] == []

    # Tamper artifact digest -> must fail
    manifest["artifacts"][0]["sha256"] = "0" * 64
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        main(
            [
                "--core-run",
                str(core_dir),
                "--body-site-rollups",
                str(paths["body_site_rollups"]),
                "--output-dir",
                str(tmp_path / "core_out_bad"),
            ]
        )


def test_committed_synthesis_artifacts_integrity_and_pvalues() -> None:
    """Verify #2756, #2761, and #2762 on the committed tracked synthesis bundle."""
    prov_path = DEFAULT_OUTPUT_DIR / "provenance.json"
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    assert prov["verification_mode"] == "verified_core_manifest"
    assert prov["corpus_totals"] == {
        "candidate_traits": 14,
        "diseases": 211,
        "pairs": 935,
        "profiles": 1870,
        "retained_traits": 342,
        "studies": 548,
    }
    leg = prov["figure_legibility"]
    assert leg["width_in"] == pytest.approx(7.2)
    assert leg["min_font_pt"] >= 6.0
    assert leg["min_stroke_pt"] >= 0.5
    assert leg["text_overlap_count"] == 0
    assert leg["text_line_crossing_count"] == 0

    assert set(prov["outputs"]) == set(OWNED_OUTPUT_FILES) - {"provenance.json"}
    for fname, expected_sha in prov["outputs"].items():
        fpath = DEFAULT_OUTPUT_DIR / fname
        assert fpath.is_file(), f"Missing committed artifact {fname}"
        assert fpath.stat().st_size < 500 * 1024
        assert _sha256(fpath) == expected_sha

    detail = pd.read_csv(DEFAULT_OUTPUT_DIR / "anatomy_15site_all_traits_detail.tsv", sep="\t")
    valid_p = detail["study_t_p"].dropna().to_numpy(dtype=float)
    assert len(valid_p) > 0
    assert bool(np.all(valid_p > 0.0)), "Found non-positive nominal p-value in detail TSV"

    # Check Feces t-test p-values round-trip with t-statistic from study_dz and 95% CI
    feces = detail.loc[detail["anatomical_region"] == "Feces (stool)"]
    n_studies = int(feces["studies"].iloc[0])
    t_crit = float(stats.t.ppf(0.975, n_studies - 1))
    for _, row in feces.iterrows():
        half = 0.5 * (float(row["study_ci95_high"]) - float(row["study_ci95_low"]))
        se = half / t_crit
        t_stat = float(row["study_dz"]) / se
        expected_p = float(2.0 * stats.t.sf(abs(t_stat), df=n_studies - 1))
        assert float(row["study_t_p"]) == pytest.approx(expected_p, rel=1e-9)
