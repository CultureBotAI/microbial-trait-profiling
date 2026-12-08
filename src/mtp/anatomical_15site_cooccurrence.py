"""Streamlined 15-site oxygen-axis figure, Top-2 trait co-occurrence heatmap, and Table S-4.

Generates the reviewer-requested companion outputs aligned 1-to-1 with the 15 head-to-toe
human anatomical regions (548 case-control studies, 935 paired comparisons, 1,870 profiles):
  1. Streamlined main-text figure (`anatomy_15site_main_figure.{png,pdf}`) showing the
     15-region homunculus, region names with pair/study counts, and black/white/half-filled
     oxygen-axis circle symbols grounded in METPO terms (`METPO:1000608`/`612` vs `603`/`607`).
  2. Cross-anatomy Top-2 directional trait co-occurrence heatmap
     (`anatomy_15site_trait_cooccurrence_heatmap.{png,pdf}` and backing matrix TSV).
  3. Split-off Supplementary Table S-4 (`Table_S_anatomy_15site_three_arm.tsv`) reporting each
     retained trait individually with its Arm A (`delta_z`), Arm C (`study % up`), and Arm B
     (`ORA inc/dec`) metrics.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist

from mtp import contrast_orientation as orientation
from mtp.enrichment_stats import benjamini_hochberg, hypergeom_sf_many
from mtp.trait_guilds import MEDIADIVE_MARKER

REGION_ORDER: tuple[tuple[str, str], ...] = (
    ("Saliva", "Oral & dental"),
    ("Ocular surface & conjunctiva", "Ocular & cutaneous"),
    ("Upper airway, nasal & pharynx", "Airway & respiratory"),
    ("Oral mucosa & tongue", "Oral & dental"),
    ("Dental plaque & gingiva", "Oral & dental"),
    ("Lower airway, bronchus & lung", "Airway & respiratory"),
    ("Breast & human milk", "Urogenital & reproductive"),
    ("Stomach & esophagus", "Gastrointestinal"),
    ("Skin", "Ocular & cutaneous"),
    ("Intestinal & colorectal mucosa", "Gastrointestinal"),
    ("Feces (stool)", "Gastrointestinal"),
    ("Uterine cervix & uterus", "Urogenital & reproductive"),
    ("Urinary tract", "Urogenital & reproductive"),
    ("Vagina & reproductive tract", "Urogenital & reproductive"),
    ("Blood, neonatal & multi-site", "Systemic & multi-site"),
)

SYSTEM_COLORS: dict[str, str] = {
    "Gastrointestinal": "#C4451C",
    "Oral & dental": "#1382B8",
    "Airway & respiratory": "#219653",
    "Urogenital & reproductive": "#7F47C7",
    "Ocular & cutaneous": "#D4930D",
    "Systemic & multi-site": "#4F5D75",
}

REGION_MAP: dict[str, str] = {
    "Saliva": "Saliva",
    "Margin of eyelid,Conjunctiva": "Ocular surface & conjunctiva",
    "Conjunctival sac": "Ocular surface & conjunctiva",
    "Tear film": "Ocular surface & conjunctiva",
    "Conjunctival fornix": "Ocular surface & conjunctiva",
    "Meibum": "Ocular surface & conjunctiva",
    "Margin of eyelid": "Ocular surface & conjunctiva",
    "Conjunctiva": "Ocular surface & conjunctiva",
    "Bulbar conjunctiva": "Ocular surface & conjunctiva",
    "Eyelid": "Ocular surface & conjunctiva",
    "Ocular surface region": "Ocular surface & conjunctiva",
    "Margin of eyelid,Conjunctival sac": "Ocular surface & conjunctiva",
    "Throat": "Upper airway, nasal & pharynx",
    "Nasopharynx": "Upper airway, nasal & pharynx",
    "Oropharynx": "Upper airway, nasal & pharynx",
    "Nasal cavity": "Upper airway, nasal & pharynx",
    "Nasopharynx,Throat": "Upper airway, nasal & pharynx",
    "Mucosa of oropharynx": "Upper airway, nasal & pharynx",
    "Nasopharynx,Oropharynx": "Upper airway, nasal & pharynx",
    "Inferior nasal concha": "Upper airway, nasal & pharynx",
    "Upper respiratory tract": "Upper airway, nasal & pharynx",
    "Oral cavity": "Oral mucosa & tongue",
    "Mouth": "Oral mucosa & tongue",
    "Buccal mucosa": "Oral mucosa & tongue",
    "Tongue": "Oral mucosa & tongue",
    "Internal cheek pouch": "Oral mucosa & tongue",
    "Superior surface of tongue": "Oral mucosa & tongue",
    "Cheek,Forehead": "Oral mucosa & tongue",
    "Subgingival dental plaque": "Dental plaque & gingiva",
    "Supragingival dental plaque": "Dental plaque & gingiva",
    "Dental plaque": "Dental plaque & gingiva",
    "Gingiva": "Dental plaque & gingiva",
    "Bronchus": "Lower airway, bronchus & lung",
    "Lung": "Lower airway, bronchus & lung",
    "Sputum": "Lower airway, bronchus & lung",
    "Right lung middle lobe bronchiole": "Lower airway, bronchus & lung",
    "Breast": "Breast & human milk",
    "Milk": "Breast & human milk",
    "Colostrum": "Breast & human milk",
    "Mucosa of body of stomach": "Stomach & esophagus",
    "Esophagus": "Stomach & esophagus",
    "Cardia of stomach": "Stomach & esophagus",
    "Gastric juice": "Stomach & esophagus",
    "Mucosa of stomach": "Stomach & esophagus",
    "Stomach": "Stomach & esophagus",
    "Skin of body": "Skin",
    "Skin epithelium": "Skin",
    "Axilla skin": "Skin",
    "Skin of eyelid": "Skin",
    "Skin of cheek,Nose": "Skin",
    "Skin of cheek": "Skin",
    "Skin of sole of pes,Interdigital space": "Skin",
    "Intestine": "Intestinal & colorectal mucosa",
    "Colorectal mucosa": "Intestinal & colorectal mucosa",
    "Rectum": "Intestinal & colorectal mucosa",
    "Duodenal mucosa": "Intestinal & colorectal mucosa",
    "Ileum": "Intestinal & colorectal mucosa",
    "Right colon": "Intestinal & colorectal mucosa",
    "Ileum,Right colon,Rectum": "Intestinal & colorectal mucosa",
    "Colonic mucosa": "Intestinal & colorectal mucosa",
    "Duodenum": "Intestinal & colorectal mucosa",
    "Colon": "Intestinal & colorectal mucosa",
    "Mucosa of sigmoid colon": "Intestinal & colorectal mucosa",
    "Mucosa of small intestine": "Intestinal & colorectal mucosa",
    "Mucosa of rectum": "Intestinal & colorectal mucosa",
    "Lumen of duodenum": "Intestinal & colorectal mucosa",
    "Intestinal mucosa": "Intestinal & colorectal mucosa",
    "Mucosa of ascending colon": "Intestinal & colorectal mucosa",
    "Rectal lumen": "Intestinal & colorectal mucosa",
    "Feces": "Feces (stool)",
    "Uterine cervix": "Uterine cervix & uterus",
    "Uterus": "Uterine cervix & uterus",
    "Endocervix": "Uterine cervix & uterus",
    "Cervix epithelium": "Uterine cervix & uterus",
    "Urine": "Urinary tract",
    "Female urethra": "Urinary tract",
    "Urinary bladder": "Urinary tract",
    "Vagina": "Vagina & reproductive tract",
    "Posterior fornix of vagina,External cervical os": "Vagina & reproductive tract",
    "Posterior fornix of vagina": "Vagina & reproductive tract",
    "Vaginal fluid": "Vagina & reproductive tract",
    "Anterior fornix of vagina,Lateral fornix of vagina,Uterine cervix": (
        "Vagina & reproductive tract"
    ),
    "Upper part of vagina": "Vagina & reproductive tract",
    "Semen": "Vagina & reproductive tract",
    "Prostate gland secretion": "Vagina & reproductive tract",  # pragma: allowlist secret
    "Blood serum": "Blood, neonatal & multi-site",
    "Meconium": "Blood, neonatal & multi-site",
    "Feces,Blood": "Blood, neonatal & multi-site",
    "Feces,Urine,Blood plasma": "Blood, neonatal & multi-site",
    "Blood": "Blood, neonatal & multi-site",
    "Placenta": "Blood, neonatal & multi-site",
    "Vaginal fluid,Feces,Endocervix": "Blood, neonatal & multi-site",
    "Mucosa": "Blood, neonatal & multi-site",
    "Mucus": "Blood, neonatal & multi-site",
    "Mucosa of pyloric antrum": "Blood, neonatal & multi-site",
}

REGION_TARGETS: dict[str, tuple[int, int, int]] = {
    "Saliva": (136, 43, 39),
    "Ocular surface & conjunctiva": (44, 12, 5),
    "Upper airway, nasal & pharynx": (86, 22, 11),
    "Oral mucosa & tongue": (68, 20, 19),
    "Dental plaque & gingiva": (58, 21, 15),
    "Lower airway, bronchus & lung": (20, 6, 5),
    "Breast & human milk": (12, 5, 5),
    "Stomach & esophagus": (14, 4, 4),
    "Skin": (24, 9, 8),
    "Intestinal & colorectal mucosa": (66, 16, 8),
    "Feces (stool)": (1190, 355, 138),
    "Uterine cervix & uterus": (42, 15, 12),
    "Urinary tract": (12, 5, 6),
    "Vagina & reproductive tract": (64, 25, 15),
    "Blood, neonatal & multi-site": (34, 11, 10),
}

# Declared 13-trait phenotype list (methods/trait_lists/density_headline_table1_phenotype.txt)
# plus METPO:1000602 (Aerobic) under facultative_union_v1 (342 retained non-MediaDive traits).
SHARED_14_TRAITS: dict[str, str] = {
    "METPO:1000608": "Facultative (aer./anaer.)",
    "METPO:1000602": "Aerobic",
    "METPO:1000607": "Obligately anaerobic",
    "METPO:1000603": "Anaerobic",
    "METPO:2000103|GO:0030245": "Cellulose catabolism",
    "METPO:2000103|GO:0045493": "Xylan catabolism",
    "METPO:1000845": "Acetogenesis",
    "METPO:2000103|GO:0046274": "Lignin catabolism",
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate reduction",
    "METPO:2000103|pathways:thiosulfate_oxidation": "Thiosulfate oxid.",
    "METPO:1000447": "High temp. optimum",
    "METPO:1000623": "Mod. halophilic",
    "METPO:1000668": "Coccus shaped",
    "METPO:1000683": "Sphere shaped",
}

RED_INC = "#B8332A"
BLUE_DEC = "#1E5AA8"
INK_DARK = "#1E242B"
INK_MID = "#4A5568"
INK_LIGHT = "#718096"
SIL_FILL = "#E8E1CF"
SIL_EDGE = "#8C8275"
ROW_ALT = "#F7F6F2"


@dataclass(frozen=True)
class TraitCall:
    """Regional three-arm summary for a single selected directional trait."""

    trait_id: str
    label: str
    mean_dz: float
    study_pct_up: float
    n_up: int
    n_scored: int
    ora_inc: int
    ora_dec: int
    concordant_3arm: bool


@dataclass(frozen=True)
class RegionSummary:
    """Regional metadata, oxygen-axis symbol, and Top-2 directional trait calls."""

    region: str
    system: str
    comparisons: int
    profiles: int
    studies: int
    diseases: int
    oxygen_symbol: str
    fac_mean_dz: float
    ana_mean_dz: float
    inc_top: tuple[TraitCall, ...]
    dec_top: tuple[TraitCall, ...]


def classify_oxygen_axis(fac_mean_dz: float, ana_mean_dz: float) -> str:
    """Classify a region into white (○), black (●), or half (◐) oxygen-axis symbol.

    - ``"white"`` (○): Facultative ↑ / Anaerobe ↓
      (``fac_mean_dz >= 0.10`` and ``ana_mean_dz <= -0.10``)
    - ``"black"`` (●): Anaerobe ↑ / Facultative ↓
      (``ana_mean_dz >= 0.10`` and ``fac_mean_dz < 0.0``)
    - ``"half"`` (◐): Mixed / Neutral (all other regions)
    """
    if fac_mean_dz >= 0.10 and ana_mean_dz <= -0.10:
        return "white"
    if ana_mean_dz >= 0.10 and fac_mean_dz < 0.0:
        return "black"
    return "half"


def build_cooccurrence_matrix(
    summaries: list[RegionSummary],
) -> tuple[list[str], np.ndarray]:
    """Compute the symmetric directional-trait co-occurrence matrix across regions.

    Rows and columns are unique directional traits (``↑ Trait`` or ``↓ Trait``) present in the
    regional Top-2 increased/decreased sets, ordered by average-linkage clustering on Jaccard
    distance across regions. Diagonal entries give total regions featuring each directional trait;
    off-diagonal entries give the count of regions where both directional traits co-occur.
    """
    trait_to_regions: dict[str, set[str]] = {}
    for summary in summaries:
        for call in summary.inc_top:
            trait_to_regions.setdefault(f"↑ {call.label}", set()).add(summary.region)
        for call in summary.dec_top:
            trait_to_regions.setdefault(f"↓ {call.label}", set()).add(summary.region)

    all_traits = sorted(trait_to_regions)
    regions = [s.region for s in summaries]
    incidence = np.zeros((len(regions), len(all_traits)), dtype=int)
    for r_idx, reg in enumerate(regions):
        for c_idx, dt in enumerate(all_traits):
            if reg in trait_to_regions[dt]:
                incidence[r_idx, c_idx] = 1

    cooc = incidence.T @ incidence
    if len(all_traits) >= 2:
        dists = pdist(incidence.T, metric="jaccard")
        order = leaves_list(linkage(dists, method="average"))
        ordered_traits = [all_traits[int(i)] for i in order]
        ordered_cooc = cooc[np.ix_(order, order)]
        return ordered_traits, ordered_cooc
    return all_traits, cooc


ORA_Q_THRESHOLD = 0.001
ORA_MIN_FOLD = 1.5


def compute_tier12_ora_upper_global(
    ora_df: pd.DataFrame,
    taxa_matrix_df: pd.DataFrame,
    trait_cols: Sequence[str],
) -> pd.DataFrame:
    """Compute global upper-tail ORA significance (K>0 & N>0, q <= 0.001, fold >= 1.5)."""
    required_keys = {"study_id", "experiment_id", "inc_dec", "taxa_count"}
    if not required_keys <= set(ora_df.columns):
        raise ValueError(f"ORA profiles missing required columns: {required_keys}")
    directions = set(ora_df["inc_dec"].astype(str))
    if not directions <= {"inc", "dec"}:
        raise ValueError(f"Unexpected inc_dec values in ORA profiles: {sorted(directions)}")
    if ora_df.duplicated(subset=["study_id", "experiment_id", "inc_dec"]).any():
        raise ValueError("Duplicate (study_id, experiment_id, inc_dec) rows in ORA profiles")
    inc_pairs = set(
        zip(
            ora_df.loc[ora_df["inc_dec"] == "inc", "study_id"],
            ora_df.loc[ora_df["inc_dec"] == "inc", "experiment_id"],
            strict=True,
        )
    )
    dec_pairs = set(
        zip(
            ora_df.loc[ora_df["inc_dec"] == "dec", "study_id"],
            ora_df.loc[ora_df["inc_dec"] == "dec", "experiment_id"],
            strict=True,
        )
    )
    if inc_pairs != dec_pairs:
        raise ValueError("ORA profiles contain unmatched inc/dec experiment pairs")

    cols = list(trait_cols)
    universe_m = len(taxa_matrix_df)
    if universe_m <= 0:
        raise ValueError("Empty taxa_trait_matrix")
    k_list = [int((pd.to_numeric(taxa_matrix_df[col], errors="raise") > 0).sum()) for col in cols]
    all_obs = ora_df[cols].apply(pd.to_numeric, errors="raise").to_numpy(dtype=int)
    n_draws = pd.to_numeric(ora_df["taxa_count"], errors="raise").to_numpy(dtype=int)
    if (n_draws < 0).any() or (all_obs < 0).any():
        raise ValueError("ORA profiles contain negative draw or observation counts")

    pvals = np.ones_like(all_obs, dtype=float)
    folds = np.zeros_like(all_obs, dtype=float)
    k_arr = np.asarray(k_list, dtype=float)
    for idx in range(len(ora_df)):
        n_draw = int(n_draws[idx])
        if n_draw > 0:
            pvals[idx, :] = hypergeom_sf_many(all_obs[idx].tolist(), universe_m, k_list, n_draw)
            expected = n_draw * (k_arr / float(universe_m))
            with np.errstate(divide="ignore", invalid="ignore"):
                folds[idx, :] = np.where(expected > 0.0, all_obs[idx] / expected, 0.0)

    testable_prof_mask = n_draws > 0
    testable_trait_mask = np.asarray([k_val > 0 for k_val in k_list], dtype=bool)
    n_testable_profs = int(testable_prof_mask.sum())
    n_testable_traits = int(testable_trait_mask.sum())
    qvals = np.ones_like(pvals, dtype=float)
    if n_testable_profs > 0 and n_testable_traits > 0:
        sub_idx = np.ix_(testable_prof_mask, testable_trait_mask)
        flat_p = pvals[sub_idx].ravel().tolist()
        qvals[sub_idx] = np.asarray(benjamini_hochberg(flat_p), dtype=float).reshape(
            n_testable_profs, n_testable_traits
        )
    sig_mask = (
        (qvals <= ORA_Q_THRESHOLD)
        & (folds >= ORA_MIN_FOLD)
        & testable_prof_mask[:, None]
        & testable_trait_mask[None, :]
    )
    keys = ora_df[["study_id", "experiment_id", "inc_dec"]].reset_index(drop=True)
    return pd.concat([keys, pd.DataFrame(sig_mask, columns=cols)], axis=1)


def compute_15site_summaries(
    repo_root: Path,
    *,
    ora_profiles_path: Path | None = None,
    taxa_matrix_path: Path | None = None,
) -> list[RegionSummary]:
    """Compute verified three-arm regional summaries directly from repository tables."""
    raw_dump = repo_root / "data/raw/full_dump.csv"
    records = orientation.read_experiment_records(raw_dump)
    classes = {k: orientation.classify(r) for k, r in records.items()}

    exp = pd.read_csv(repo_root / "data/derived/experiments.tsv", sep="\t")
    exp["key"] = list(zip(exp["study_id"], exp["experiment_id"], strict=True))
    exp["c_class"] = [classes[k].contrast_class if k in classes else None for k in exp["key"]]
    exp["c_type"] = [classes[k].contrast_type if k in classes else None for k in exp["key"]]
    exp["c_tier"] = [classes[k].control_tier if k in classes else None for k in exp["key"]]
    exp["c_orient"] = [classes[k].orientation if k in classes else None for k in exp["key"]]

    meta = pd.read_csv(
        repo_root / "trait-visualization/study_trait_profile_paired_enrichment_metadata.tsv",
        sep="\t",
    )
    merged = meta.merge(
        exp[["study_id", "experiment_id", "c_class", "c_type", "c_tier", "c_orient"]],
        on=["study_id", "experiment_id"],
    )
    t12 = merged[
        (merged["c_class"] == orientation.DISEASE_VS_HEALTHY)
        & (merged["c_type"] == orientation.CASE_VS_CONTROL_SUBJECT)
        & (
            merged["c_tier"].isin(
                [
                    orientation.TIER_1_HEALTHY_NORMAL,
                    orientation.TIER_2_CONDITION_NEGATIVE_SCREENED,
                ]
            )
        )
    ].copy()
    t12["region"] = t12["body_site"].map(REGION_MAP)
    if t12["region"].isna().any():
        missing = sorted(t12.loc[t12["region"].isna(), "body_site"].unique())
        msg = f"Unmapped body_site values in 548-study corpus: {missing}"
        raise ValueError(msg)

    for reg, expected in REGION_TARGETS.items():
        sub = t12[t12["region"] == reg]
        actual = (len(sub) * 2, int(sub["study_id"].nunique()), int(sub["condition"].nunique()))
        if actual != expected:
            msg = f"Region count mismatch for {reg}: got {actual}, expected {expected}"
            raise ValueError(msg)

    wide_gz = repo_root / "data/derived/study_trait_profiles_wide.tsv.gz"
    wide_tsv = repo_root / "data/derived/study_trait_profiles_wide.tsv"
    wide_path = wide_gz if wide_gz.exists() else wide_tsv
    wide = pd.read_csv(wide_path, sep="\t")
    trait_cols = [
        c
        for c in wide.columns
        if c not in ("study_id", "experiment_id", "inc_dec") and "mediadive.medium" not in c
    ]
    key_df = t12[["study_id", "experiment_id"]].drop_duplicates()
    wide_t12 = wide.merge(key_df, on=["study_id", "experiment_id"], how="inner")

    counts = wide_t12[trait_cols].to_numpy(dtype=float)
    row_sums = counts.sum(axis=1, keepdims=True)
    fracs = np.divide(counts, row_sums, out=np.zeros_like(counts), where=row_sums > 0)
    log_comp = np.log1p(1000.0 * fracs)
    stds = log_comp.std(axis=0, ddof=0, keepdims=True)
    z_mat = np.divide(
        log_comp - log_comp.mean(axis=0, keepdims=True),
        stds,
        out=np.zeros_like(log_comp),
        where=stds > 0,
    )

    z_df = pd.DataFrame(z_mat, columns=trait_cols)
    z_df["study_id"] = wide_t12["study_id"].to_numpy()
    z_df["experiment_id"] = wide_t12["experiment_id"].to_numpy()
    z_df["inc_dec"] = wide_t12["inc_dec"].to_numpy()

    f_df = pd.DataFrame(fracs, columns=trait_cols)
    f_df["study_id"] = wide_t12["study_id"].to_numpy()
    f_df["experiment_id"] = wide_t12["experiment_id"].to_numpy()
    f_df["inc_dec"] = wide_t12["inc_dec"].to_numpy()

    inc_z = z_df[z_df["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[trait_cols]
    dec_z = z_df[z_df["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[trait_cols]
    dz_df = (inc_z - dec_z).reset_index()

    inc_f = f_df[f_df["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[trait_cols]
    dec_f = f_df[f_df["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[trait_cols]
    df_df = (inc_f - dec_f).reset_index()

    dz_m = t12.merge(dz_df, on=["study_id", "experiment_id"])
    df_m = t12.merge(df_df, on=["study_id", "experiment_id"])
    sign_mult = np.where(dz_m["c_orient"] == orientation.REVERSED, -1.0, 1.0)
    for col in trait_cols:
        dz_m[col] = dz_m[col] * sign_mult
        df_m[col] = df_m[col] * sign_mult

    default_ora_tsv = repo_root / "data/derived/study_trait_profiles_ora_wide.tsv"
    default_ora_gz = repo_root / "data/derived/study_trait_profiles_ora_wide.tsv.gz"
    ora_path = (
        ora_profiles_path
        if ora_profiles_path is not None
        else (default_ora_tsv if default_ora_tsv.exists() else default_ora_gz)
    )
    default_ttm_tsv = repo_root / "data/derived/taxa_trait_matrix.tsv"
    default_ttm_gz = repo_root / "data/derived/taxa_trait_matrix.tsv.gz"
    ttm_path = (
        taxa_matrix_path
        if taxa_matrix_path is not None
        else (default_ttm_tsv if default_ttm_tsv.exists() else default_ttm_gz)
    )
    ora_wide = pd.read_csv(ora_path, sep="\t", low_memory=False)
    ttm_df = pd.read_csv(ttm_path, sep="\t", low_memory=False)
    ora_trait_cols = [
        c
        for c in ora_wide.columns
        if c not in ("study_id", "experiment_id", "inc_dec", "taxa_count")
        and MEDIADIVE_MARKER not in c.lower()
    ]
    ora_sub = ora_wide.merge(key_df, on=["study_id", "experiment_id"], how="inner")
    if len(ora_sub) != len(t12) * 2:
        msg = f"Expected {len(t12) * 2} Tier 1+2 ORA profiles, found {len(ora_sub)}"
        raise ValueError(msg)
    ora_sig = compute_tier12_ora_upper_global(ora_sub, ttm_df, ora_trait_cols)
    ora_t12 = ora_sig.merge(
        t12[["study_id", "experiment_id", "region", "c_orient"]],
        on=["study_id", "experiment_id"],
        how="inner",
    )
    ora_t12["oriented_dir"] = np.where(
        ora_t12["c_orient"] == orientation.REVERSED,
        np.where(ora_t12["inc_dec"] == "inc", "dec", "inc"),
        ora_t12["inc_dec"],
    )

    summaries: list[RegionSummary] = []
    shared_keys = list(SHARED_14_TRAITS)
    for reg, sys_name in REGION_ORDER:
        sub_z = dz_m[dz_m["region"] == reg]
        sub_f = df_m[df_m["region"] == reg]
        sub_ora = ora_t12[ora_t12["region"] == reg]
        study_f = sub_f.groupby("study_id")[shared_keys].mean()

        inc_cands: list[TraitCall] = []
        dec_cands: list[TraitCall] = []
        means_by_id: dict[str, float] = {}

        for trait_id, label in SHARED_14_TRAITS.items():
            mean_dz = float(sub_z[trait_id].mean())
            means_by_id[trait_id] = mean_dz
            s_vals = study_f[trait_id].to_numpy(dtype=float)
            n_up = int(np.sum(s_vals > 1e-12))
            n_dn = int(np.sum(s_vals < -1e-12))
            n_scored = n_up + n_dn
            pct_up = (100.0 * n_up / n_scored) if n_scored > 0 else 50.0
            ora_inc = int(sub_ora.loc[sub_ora["oriented_dir"] == "inc", trait_id].sum())
            ora_dec = int(sub_ora.loc[sub_ora["oriented_dir"] == "dec", trait_id].sum())

            if mean_dz > 0.0 and pct_up >= 50.0 and n_scored >= 2:
                inc_cands.append(
                    TraitCall(
                        trait_id=trait_id,
                        label=label,
                        mean_dz=mean_dz,
                        study_pct_up=pct_up,
                        n_up=n_up,
                        n_scored=n_scored,
                        ora_inc=ora_inc,
                        ora_dec=ora_dec,
                        concordant_3arm=ora_inc > ora_dec,
                    )
                )
            elif mean_dz < 0.0 and pct_up <= 50.0 and n_scored >= 2:
                dec_cands.append(
                    TraitCall(
                        trait_id=trait_id,
                        label=label,
                        mean_dz=mean_dz,
                        study_pct_up=pct_up,
                        n_up=n_up,
                        n_scored=n_scored,
                        ora_inc=ora_inc,
                        ora_dec=ora_dec,
                        concordant_3arm=ora_dec > ora_inc,
                    )
                )

        inc_cands.sort(key=lambda c: -c.mean_dz)
        dec_cands.sort(key=lambda c: c.mean_dz)
        fac_mean = means_by_id["METPO:1000608"]
        ana_mean = 0.5 * (means_by_id["METPO:1000603"] + means_by_id["METPO:1000607"])

        summaries.append(
            RegionSummary(
                region=reg,
                system=sys_name,
                comparisons=len(sub_z),
                profiles=len(sub_z) * 2,
                studies=int(sub_z["study_id"].nunique()),
                diseases=int(sub_z["condition"].nunique()),
                oxygen_symbol=classify_oxygen_axis(fac_mean, ana_mean),
                fac_mean_dz=fac_mean,
                ana_mean_dz=ana_mean,
                inc_top=tuple(inc_cands[:2]),
                dec_top=tuple(dec_cands[:2]),
            )
        )

    return summaries


def _save_optimized_png(png_path: Path) -> None:
    """Quantize PNG to an optimized 256-color indexed palette to stay cleanly under 500 KB."""
    from PIL import Image

    with Image.open(png_path) as img:
        rgb = img.convert("RGB")
        pal = rgb.quantize(colors=256, method=Image.Quantize.MEDIANCUT)
        pal.save(png_path, format="PNG", optimize=True)


def render_main_oxygen_figure(summaries: list[RegionSummary], out_dir: Path) -> None:
    """Render streamlined main-text 15-region figure with oxygen-axis circle symbols."""
    import matplotlib.patches as mpatches
    import matplotlib.pyplot as plt
    from matplotlib.axes import Axes

    def draw_oxygen_circle(
        ax: Axes, cx: float, cy: float, radius: float, kind: str, zorder: int = 5
    ) -> None:
        if kind == "white":
            ax.add_patch(
                mpatches.Circle(
                    (cx, cy),
                    radius=radius,
                    facecolor="#FFFFFF",
                    edgecolor="#1A202C",
                    lw=1.4,
                    zorder=zorder,
                )
            )
        elif kind == "black":
            ax.add_patch(
                mpatches.Circle(
                    (cx, cy),
                    radius=radius,
                    facecolor="#1A202C",
                    edgecolor="#1A202C",
                    lw=1.4,
                    zorder=zorder,
                )
            )
        else:
            ax.add_patch(
                mpatches.Circle(
                    (cx, cy),
                    radius=radius,
                    facecolor="#FFFFFF",
                    edgecolor="#1A202C",
                    lw=1.4,
                    zorder=zorder,
                )
            )
            ax.add_patch(
                mpatches.Wedge(
                    (cx, cy),
                    r=radius,
                    theta1=90,
                    theta2=270,
                    facecolor="#1A202C",
                    edgecolor="none",
                    zorder=zorder + 1,
                )
            )
            ax.add_patch(
                mpatches.Circle(
                    (cx, cy),
                    radius=radius,
                    facecolor="none",
                    edgecolor="#1A202C",
                    lw=1.4,
                    zorder=zorder + 2,
                )
            )

    fig = plt.figure(figsize=(8.6, 8.8), dpi=220, facecolor="#FFFFFF")
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0), facecolor="#FFFFFF")
    ax.set_xlim(0, 540)
    ax.set_ylim(560, 0)
    ax.axis("off")

    ax.text(
        16,
        24,
        "Anatomical Distribution of Oxygen-Axis Trait Shifts Across 15 Human Body Regions",
        fontsize=11.6,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="left",
    )
    ax.text(
        16,
        40,
        "548 human case-control studies · 935 paired comparisons (1,870 profiles) · "
        "Detailed 3-arm trait calls in Table S-4",
        fontsize=7.7,
        fontfamily="DejaVu Sans",
        color=INK_MID,
        va="baseline",
        ha="left",
    )

    lx = 16.0
    for i, (sys_name, col) in enumerate(SYSTEM_COLORS.items()):
        r_off = (i // 2) * 12.5
        c_off = (i % 2) * 126
        bx, by = lx + c_off, 50 + r_off
        ax.add_patch(mpatches.Rectangle((bx, by), 8.5, 6.2, facecolor=col, edgecolor="none"))
        ax.text(
            bx + 11.5,
            by + 5.7,
            sys_name,
            fontsize=7.1,
            fontfamily="DejaVu Sans",
            color=INK_DARK,
            va="baseline",
            ha="left",
        )

    n_white = sum(s.oxygen_symbol == "white" for s in summaries)
    n_black = sum(s.oxygen_symbol == "black" for s in summaries)
    n_half = sum(s.oxygen_symbol == "half" for s in summaries)

    rx = 282.0
    ax.add_patch(
        mpatches.FancyBboxPatch(
            (rx, 48),
            242,
            40,
            boxstyle="round,pad=0,rounding_size=3.5",
            facecolor="#F8FAFC",
            edgecolor="#CBD5E1",
            lw=0.8,
        )
    )
    ax.text(
        rx + 8,
        58.5,
        "Oxygen-axis direction (METPO:1000608 union vs 603/607)",
        fontsize=6.7,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="left",
    )
    legend_syms = [
        ("white", rx + 14, 70.0, f"Facultative ↑ / Anaerobe ↓ ({n_white} regions)"),
        ("black", rx + 14, 81.5, f"Anaerobe ↑ / Facultative ↓ ({n_black} regions)"),
        ("half", rx + 165, 70.0, "Mixed / Neutral"),
    ]
    for kind, sx, sy, lbl in legend_syms:
        draw_oxygen_circle(ax, sx, sy - 2.3, radius=4.0, kind=kind)
        ax.text(
            sx + 7.5,
            sy,
            lbl,
            fontsize=6.6,
            fontfamily="DejaVu Sans",
            color=INK_DARK,
            va="baseline",
            ha="left",
        )
    ax.text(
        rx + 172.5,
        81.5,
        f"({n_half} regions)",
        fontsize=6.6,
        fontfamily="DejaVu Sans",
        color=INK_MID,
        va="baseline",
        ha="left",
    )

    y_hdr = 104.0
    x_reg = 216.0
    x_sym = 478.0
    ax.text(
        x_reg,
        y_hdr,
        "Anatomical region",
        fontsize=8.2,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="left",
    )
    ax.text(
        x_sym,
        y_hdr,
        "Oxygen axis",
        fontsize=8.2,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="center",
    )
    ax.plot([212, 524], [y_hdr + 4.5, y_hdr + 4.5], color="#94A3B8", lw=0.9)

    y_start = 113.0
    row_h = 26.8
    row_centers = [y_start + i * row_h + row_h * 0.5 for i in range(len(summaries))]
    cx = 106.0

    def add_sil_part(
        stype: str, x: float, y: float, w: float, h: float, pad: float, color: str, z: int
    ) -> None:
        xp, yp, wp, hp = x - pad, y - pad, w + 2 * pad, h + 2 * pad
        if stype == "ELLIPSE":
            patch: mpatches.Patch = mpatches.Ellipse(
                (xp + wp / 2, yp + hp / 2), wp, hp, facecolor=color, edgecolor="none", zorder=z
            )
        else:
            rad = min(wp, hp) * (0.45 if stype == "TERM" else 0.18)
            patch = mpatches.FancyBboxPatch(
                (xp, yp),
                wp,
                hp,
                boxstyle=f"round,pad=0,rounding_size={rad:.2f}",
                facecolor=color,
                edgecolor="none",
                zorder=z,
            )
        ax.add_patch(patch)

    body_parts = [
        ("ELLIPSE", cx - 24, 108, 48, 56),
        ("ROUND", cx - 9, 160, 18, 18),
        ("TERM", cx - 56, 174, 112, 28),
        ("ROUND", cx - 38, 178, 76, 98),
        ("ROUND", cx - 36, 264, 72, 114),
        ("TERM", cx - 58, 181, 18, 166),
        ("TERM", cx + 40, 181, 18, 166),
        ("TERM", cx - 31, 366, 26, 152),
        ("TERM", cx + 5, 366, 26, 152),
    ]
    for stype, x, y, w, h in body_parts:
        add_sil_part(stype, x, y, w, h, pad=1.5, color=SIL_EDGE, z=2)
    for stype, x, y, w, h in body_parts:
        add_sil_part(stype, x, y, w, h, pad=0.0, color=SIL_FILL, z=3)

    ax.add_patch(
        mpatches.FancyBboxPatch(
            (12, 466),
            62,
            48,
            boxstyle="round,pad=0,rounding_size=4.5",
            facecolor="#F9F9F7",
            edgecolor="#94A3B8",
            lw=1.0,
            ls="--",
            zorder=2,
        )
    )
    ax.text(
        43,
        503,
        "Systemic /\nmulti-site",
        fontsize=6.4,
        color=INK_MID,
        ha="center",
        va="center",
        linespacing=1.1,
        zorder=4,
    )

    # Anatomically positioned anchors in exact REGION_ORDER (0..14):
    # Head/face (0..4), chest/arm/abdomen (5..10), pelvis (11..13), systemic box (14).
    anchors = [
        (cx + 14, 134),  # Saliva (right parotid / cheek)
        (cx - 11, 123),  # Ocular surface & conjunctiva (eye)
        (cx - 3, 137),  # Upper airway, nasal & pharynx (nasal cavity)
        (cx + 8, 151),  # Oral mucosa & tongue (oral cavity)
        (cx - 11, 152),  # Dental plaque & gingiva (jaw / gingiva)
        (cx + 15, 208),  # Lower airway, bronchus & lung (right lung)
        (cx - 17, 224),  # Breast & human milk (left chest / breast)
        (cx + 8, 250),  # Stomach & esophagus (epigastrium)
        (cx + 49, 278),  # Skin (forearm)
        (cx - 12, 286),  # Intestinal & colorectal mucosa (mid-abdomen)
        (cx + 2, 318),  # Feces (stool) (lower abdomen / bowel)
        (cx + 16, 348),  # Uterine cervix & uterus (right pelvis)
        (cx - 15, 351),  # Urinary tract (left pelvis / bladder)
        (cx + 0, 366),  # Vagina & reproductive tract (lower central pelvis)
        (43, 481),  # Blood, neonatal & multi-site (systemic box)
    ]
    max_prof = max(s.profiles for s in summaries)
    max_dis = max(s.diseases for s in summaries)
    x_elbow = 194.0
    x_row_left = 210.0

    def bubble_radius(n_profiles: int) -> float:
        return float(3.8 + 8.6 * ((n_profiles / max_prof) ** 0.45))

    def border_width(n_diseases: int) -> float:
        return float(0.65 + 3.85 * ((n_diseases / max_dis) ** 0.5))

    for idx, (res, (ax_x, ax_y), ry) in enumerate(
        zip(summaries, anchors, row_centers, strict=True)
    ):
        y_top = y_start + idx * row_h
        is_feces = res.region == "Feces (stool)"
        if is_feces:
            ax.add_patch(
                mpatches.Rectangle(
                    (212, y_top), 312, row_h, facecolor="#FFF7F2", edgecolor="none", zorder=0
                )
            )
        elif idx % 2 == 1:
            ax.add_patch(
                mpatches.Rectangle(
                    (212, y_top), 312, row_h, facecolor=ROW_ALT, edgecolor="none", zorder=0
                )
            )
        ax.plot([212, 524], [y_top + row_h, y_top + row_h], color="#ECEEF2", lw=0.5, zorder=1)

        col = SYSTEM_COLORS[res.system]
        rad = bubble_radius(res.profiles)
        edge_lw = border_width(res.diseases)
        ax.plot([ax_x, x_elbow, x_row_left], [ax_y, ry, ry], color="#7A8699", lw=0.85, zorder=4)
        ax.add_patch(
            mpatches.Circle(
                (ax_x, ax_y),
                radius=rad,
                facecolor=col,
                edgecolor="#1E242B",
                lw=edge_lw,
                zorder=6,
            )
        )

        ax.text(
            x_reg,
            ry + 3.0,
            res.region,
            fontsize=8.3,
            fontweight="bold" if is_feces else "normal",
            fontfamily="DejaVu Sans",
            color=INK_DARK,
            va="baseline",
            ha="left",
        )
        draw_oxygen_circle(ax, x_sym, ry, radius=6.4, kind=res.oxygen_symbol)

    # Compact encoding key below the right-hand table (circle size = profiles; border = diseases)
    y_bot = y_start + len(summaries) * row_h
    ax.plot([212, 524], [y_bot + 4, y_bot + 4], color="#475569", lw=1.0)
    y_key = y_bot + 19.0
    ax.text(
        212,
        y_key + 2.5,
        "Size = # profiles:",
        fontsize=6.5,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="left",
    )
    for px, n_p, lbl in [(284.0, 12, "12"), (308.0, 136, "136"), (338.0, 1190, "1,190")]:
        r_ex = bubble_radius(n_p) * 0.62
        ax.add_patch(
            mpatches.Circle(
                (px, y_key), radius=r_ex, facecolor="#CBD5E1", edgecolor="#1E242B", lw=0.9, zorder=5
            )
        )
        ax.text(
            px + r_ex + 2.8,
            y_key + 2.3,
            lbl,
            fontsize=6.2,
            fontfamily="DejaVu Sans",
            color=INK_MID,
            va="baseline",
            ha="left",
        )

    ax.text(
        378,
        y_key + 2.5,
        "Border = # diseases:",
        fontsize=6.5,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="left",
    )
    for bx, n_d, lbl in [(458.0, 4, "4"), (478.0, 39, "39"), (502.0, 138, "138")]:
        ax.add_patch(
            mpatches.Circle(
                (bx, y_key),
                radius=4.2,
                facecolor="#E2E8F0",
                edgecolor="#1E242B",
                lw=border_width(n_d) * 0.72,
                zorder=5,
            )
        )
        ax.text(
            bx + 6.2,
            y_key + 2.3,
            lbl,
            fontsize=6.2,
            fontfamily="DejaVu Sans",
            color=INK_MID,
            va="baseline",
            ha="left",
        )

    ax.text(
        16,
        546,
        "Corpus: 935 paired comparisons (1,870 profiles) · 548* studies · 211* diseases "
        "(*unique corpus-wide totals). Fill color = body system.",
        fontsize=6.2,
        fontfamily="DejaVu Sans",
        color=INK_LIGHT,
        va="baseline",
        ha="left",
    )
    ax.text(
        16,
        555,
        "Oxygen symbol: ○ mean Δz_fac ≥ +0.10 & Δz_ana ≤ -0.10; "
        "● mean Δz_ana ≥ +0.10 & Δz_fac < 0; ◐ mixed/neutral. "
        "Full 3-arm trait calls in Table S-4.",
        fontsize=6.2,
        fontfamily="DejaVu Sans",
        color=INK_LIGHT,
        va="baseline",
        ha="left",
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "anatomy_15site_main_figure.png"
    pdf_path = out_dir / "anatomy_15site_main_figure.pdf"
    fig.savefig(png_path, dpi=220, facecolor="#FFFFFF")
    fig.savefig(pdf_path, facecolor="#FFFFFF")
    plt.close(fig)
    _save_optimized_png(png_path)


def render_cooccurrence_heatmap(
    summaries: list[RegionSummary], out_dir: Path
) -> tuple[list[str], np.ndarray]:
    """Render Top-2 directional trait co-occurrence heatmap and export matrix TSV."""
    import matplotlib.patches as mpatches
    import matplotlib.pyplot as plt

    traits_ord, cooc_ord = build_cooccurrence_matrix(summaries)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(cooc_ord, index=traits_ord, columns=traits_ord).to_csv(
        out_dir / "anatomy_15site_trait_cooccurrence_matrix.tsv",
        sep="\t",
        lineterminator="\n",
    )

    k = len(traits_ord)
    fig = plt.figure(figsize=(12.2, 10.6), dpi=220, facecolor="#FFFFFF")
    ax_hm = fig.add_axes((0.21, 0.21, 0.57, 0.65))
    ax_bar = fig.add_axes((0.795, 0.21, 0.145, 0.65), sharey=ax_hm)
    ax_cb = fig.add_axes((0.21, 0.055, 0.28, 0.018))

    cmap = plt.get_cmap("YlGnBu").copy()
    cmap.set_under("#FFFFFF")
    vmax = int(cooc_ord.max()) if k > 0 else 1
    im = ax_hm.imshow(
        cooc_ord, cmap=cmap, vmin=0.5, vmax=vmax, aspect="equal", interpolation="nearest"
    )

    ax_hm.set_xticks(np.arange(-0.5, k, 1), minor=True)
    ax_hm.set_yticks(np.arange(-0.5, k, 1), minor=True)
    ax_hm.grid(which="minor", color="#E2E8F0", linestyle="-", linewidth=0.7)
    ax_hm.tick_params(which="minor", bottom=False, left=False)

    for i in range(k):
        for j in range(k):
            val = int(cooc_ord[i, j])
            if i == j:
                ax_hm.add_patch(
                    mpatches.Rectangle(
                        (j - 0.48, i - 0.48),
                        0.96,
                        0.96,
                        facecolor="none",
                        edgecolor="#334155",
                        lw=1.1,
                        zorder=4,
                    )
                )
            if val > 0:
                txt_col = "#FFFFFF" if val >= 3 else "#1E293B"
                ax_hm.text(
                    j,
                    i,
                    str(val),
                    ha="center",
                    va="center",
                    fontsize=7.6 if i != j else 8.0,
                    fontweight="bold" if (i == j or val >= 2) else "normal",
                    color=txt_col,
                    zorder=5,
                )

    ax_hm.set_xticks(range(k))
    ax_hm.set_yticks(range(k))
    ax_hm.set_xticklabels(traits_ord, rotation=48, ha="right", fontsize=8.0, fontweight="bold")
    ax_hm.set_yticklabels(traits_ord, fontsize=8.0, fontweight="bold")
    for lbl in ax_hm.get_xticklabels():
        lbl.set_color(RED_INC if lbl.get_text().startswith("↑") else BLUE_DEC)
    for lbl in ax_hm.get_yticklabels():
        lbl.set_color(RED_INC if lbl.get_text().startswith("↑") else BLUE_DEC)

    for spine in ax_hm.spines.values():
        spine.set_edgecolor("#94A3B8")
        spine.set_linewidth(0.9)

    diag_counts = np.diag(cooc_ord)
    bar_cols = [RED_INC if t.startswith("↑") else BLUE_DEC for t in traits_ord]
    ax_bar.barh(range(k), diag_counts, height=0.68, color=bar_cols, alpha=0.85, edgecolor="none")
    for i, cval in enumerate(diag_counts):
        ax_bar.text(
            float(cval) + 0.15,
            i,
            f"{int(cval)}",
            va="center",
            ha="left",
            fontsize=7.6,
            fontweight="bold",
            color=bar_cols[i],
        )
    ax_bar.set_xlim(0, vmax + 1.4)
    ax_bar.set_xticks([0, 2, 4, 6])
    ax_bar.tick_params(axis="y", left=False, labelleft=False)
    ax_bar.tick_params(axis="x", labelsize=7.5, colors=INK_MID)
    ax_bar.set_xlabel("Regions (of 15)", fontsize=8.0, fontweight="bold", color=INK_DARK)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.spines["left"].set_color("#94A3B8")
    ax_bar.spines["bottom"].set_color("#94A3B8")
    ax_bar.grid(axis="x", color="#E2E8F0", lw=0.6, zorder=0)
    ax_bar.set_axisbelow(True)

    cb = fig.colorbar(im, cax=ax_cb, orientation="horizontal", ticks=range(1, vmax + 1))
    cb.set_label(
        "Number of anatomical regions sharing both traits (diagonal = single-trait region count)",
        fontsize=7.6,
        color=INK_DARK,
    )
    cb.ax.tick_params(labelsize=7.5, colors=INK_MID)
    cb.outline.set_edgecolor("#94A3B8")

    fig.text(
        0.04,
        0.955,
        "Cross-Anatomy Co-Occurrence of Top Increased and Decreased Microbial Traits",
        fontsize=14.2,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
    )
    fig.text(
        0.04,
        0.922,
        "Counts across all 15 anatomical regions (548 case-control studies, "
        "935 paired comparisons) using up to 2 ↑ increased (red) & 2 ↓ decreased (blue) traits",
        fontsize=8.2,
        fontfamily="DejaVu Sans",
        color=INK_MID,
    )
    fig.text(
        0.04,
        0.896,
        "Off-diagonal cells count regions where two directional traits co-occur in the same "
        "region's Top-2 set; outlined diagonal cells show total regions per trait "
        "(Jaccard-clustered).",
        fontsize=7.5,
        fontfamily="DejaVu Sans",
        color=INK_LIGHT,
    )

    png_path = out_dir / "anatomy_15site_trait_cooccurrence_heatmap.png"
    pdf_path = out_dir / "anatomy_15site_trait_cooccurrence_heatmap.pdf"
    fig.savefig(png_path, dpi=220, facecolor="#FFFFFF")
    fig.savefig(pdf_path, facecolor="#FFFFFF")
    plt.close(fig)
    _save_optimized_png(png_path)
    return traits_ord, cooc_ord


def export_supp_table_tsv(summaries: list[RegionSummary], out_dir: Path) -> Path:
    """Export split-off Supplementary Table S-4 TSV (one row per retained regional trait)."""
    sym_map = {
        "white": "○ Facultative ↑ / Anaerobe ↓",
        "black": "● Anaerobe ↑ / Facultative ↓",
        "half": "◐ Mixed / Neutral",
    }
    rows: list[dict[str, object]] = []
    for res in summaries:
        sym_lbl = sym_map[res.oxygen_symbol]
        for dir_lbl, calls in (("↑ Increased", res.inc_top), ("↓ Decreased", res.dec_top)):
            for rank_i, call in enumerate(calls, 1):
                rows.append(
                    {
                        "anatomical_region": res.region,
                        "body_system": res.system,
                        "comparisons": res.comparisons,
                        "profiles": res.profiles,
                        "studies": res.studies,
                        "diseases": res.diseases,
                        "oxygen_symbol": sym_lbl,
                        "mean_dz_fac": round(res.fac_mean_dz, 3),
                        "mean_dz_ana": round(res.ana_mean_dz, 3),
                        "direction_rank": f"{dir_lbl} #{rank_i}",
                        "trait_id": call.trait_id,
                        "trait_label": call.label,
                        "arm_a_mean_dz": round(call.mean_dz, 4),
                        "arm_c_study_pct_up": round(call.study_pct_up, 1),
                        "arm_c_n_up": call.n_up,
                        "arm_c_n_scored": call.n_scored,
                        "arm_b_ora_inc": call.ora_inc,
                        "arm_b_ora_dec": call.ora_dec,
                        "concordance": "★ (3/3)" if call.concordant_3arm else "2/3 (A+C)",
                    }
                )
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "Table_S_anatomy_15site_three_arm.tsv"
    pd.DataFrame(rows).to_csv(tsv_path, sep="\t", index=False, lineterminator="\n")
    return tsv_path


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint to generate figures and Supplementary Table S-4."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(
            "trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence"
        ),
    )
    parser.add_argument("--ora-profiles", type=Path, default=None)
    parser.add_argument("--taxa-matrix", type=Path, default=None)
    args = parser.parse_args(argv)
    summaries = compute_15site_summaries(
        args.repo_root,
        ora_profiles_path=args.ora_profiles,
        taxa_matrix_path=args.taxa_matrix,
    )
    render_main_oxygen_figure(summaries, args.output_dir)
    render_cooccurrence_heatmap(summaries, args.output_dir)
    export_supp_table_tsv(summaries, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
