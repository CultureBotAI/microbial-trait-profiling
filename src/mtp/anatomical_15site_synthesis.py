"""Generate the 15-site anatomical three-arm synthesis figure and Top-7 trait table (#2592).

Consumes a verified Tier 1+2 subject-control human case-control core run (or explicit profile,
ORA, experiment, and matrix tables) built under ``phenotype`` strain rollup and the
``facultative_union_v1`` trait-key policy (342 retained non-MediaDive traits). Produces:

* ``anatomy_15site_three_arm_synthesis.{png,svg,pdf}``: 15-region head-to-toe anatomical
  silhouette and three-arm synthesis table reporting equal-weight study-mean Delta-z (Arm A),
  study-level raw-share sign consistency (Arm C, Noel % up), and global upper-tail ORA
  enriched profile counts (Arm B, BH q <= 0.001, fold >= 1.5).
* ``anatomy_15site_three_arm_summary.tsv``: 15-region summary matching the figure rows.
* ``anatomy_top7_strong_dz_by_trait.tsv``: reduced Top-7 well-powered (n >= 12 studies)
  strong-shift anatomy-by-trait table across the three methods.
* ``anatomy_15site_all_traits_detail.tsv``: long 15 x 14 region-by-trait detail table.
* ``README.md`` and ``provenance.json``: scope declaration, regeneration command, and SHA-256
  hashes of all inputs and outputs.

All results quantify curated KG-Microbe/METPO trait-annotation representation among reported
BugSigDB differential-abundance taxon lists, not direct in vivo physiological activity or
abundance (see ``methods/biological_interpretation.md``).
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import shutil
import tempfile
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from mtp.enrichment_stats import benjamini_hochberg, hypergeom_sf_many
from mtp.paths import REPO_ROOT
from mtp.trait_guilds import MEDIADIVE_MARKER
from mtp.trait_key_policy import (
    TraitKeyPolicy,
    display_trait_label,
    policy_member_ids_for_trait,
    read_recorded_member_ids,
)
from mtp.trait_lists import DeclaredTraitList, load_trait_list

__all__ = [
    "AEROBIC_TRAIT_ID",
    "DEFAULT_OUTPUT_DIR",
    "DEFAULT_ROLLUP_TSV",
    "DEFAULT_TRAIT_LIST",
    "PNG_DPI",
    "REGION_SPECS",
    "REQUIRED_POLICY",
    "TOP_7_SITES",
    "RegionTraitStats",
    "SynthesisInputs",
    "build_anatomical_15site_synthesis",
    "classify_oxygen_row2",
    "compute_arm_a_and_c",
    "compute_ora_upper_global",
    "main",
    "map_anatomical_region",
    "parse_args",
]

REQUIRED_POLICY: TraitKeyPolicy = "facultative_union_v1"

DEFAULT_OUTPUT_DIR = (
    REPO_ROOT
    / "trait-visualization"
    / "trait-profile-investigation"
    / "anatomical-15site-tier1-2-subject-controls"
)
DEFAULT_ROLLUP_TSV = (
    REPO_ROOT
    / "trait-visualization"
    / "trait-profile-investigation"
    / "all-bugsigdb-condition-body-site-maps"
    / "all_bugsigdb_decreased_profile_condition_body_site_map_v3_grouped_body_site_rollups.tsv"
)
DEFAULT_TRAIT_LIST = REPO_ROOT / "methods" / "trait_lists" / "density_headline_table1_phenotype.txt"

AEROBIC_TRAIT_ID = "METPO:1000602"
FACULTATIVE_TRAIT_ID = "METPO:1000608"
OBLIGATE_ANAEROBE_ID = "METPO:1000607"
ANAEROBIC_TRAIT_ID = "METPO:1000603"

PNG_DPI = 220
ORA_Q_THRESHOLD = 0.001
ORA_MIN_FOLD = 1.5
LOW_SUPPORT_STUDY_CUTOFF = 10
ZERO_TOLERANCE = 1e-12
STAR_SUFFIX = " \u2605"

SYSTEM_COLORS: dict[str, tuple[str, str]] = {
    "Gastrointestinal": ("#c2410c", "#fed7aa"),
    "Oral & dental": ("#0284c7", "#bae6fd"),
    "Airway & respiratory": ("#16a34a", "#bbf7d0"),
    "Urogenital & reproductive": ("#7c3aed", "#ddd6fe"),
    "Ocular & cutaneous": ("#ca8a04", "#fef08a"),
    "Systemic & multi-site": ("#475569", "#cbd5e1"),
}

SLIDE48_OUTER_SHAPES: tuple[tuple[str, int, int, int, int], ...] = (
    ("ellipse", 4339590, 770890, 464700, 540900),
    ("roundRect", 4466590, 1215390, 210900, 261600),
    ("pill", 3983990, 1393190, 1176012, 337824),
    ("roundRect", 4174490, 1418590, 795000, 972900),
    ("roundRect", 4212590, 2205990, 718800, 1049100),
    ("pill", 3958590, 1443990, 223506, 1658610),
    ("pill", 4961890, 1443990, 223506, 1658610),
    ("pill", 4250690, 3069590, 299700, 1125198),
    ("pill", 4593590, 3069590, 299700, 1125198),
)

SLIDE48_INNER_SHAPES: tuple[tuple[str, int, int, int, int], ...] = (
    ("ellipse", 4356100, 787400, 431700, 507900),
    ("roundRect", 4483100, 1231900, 177900, 228600),
    ("pill", 4000500, 1409700, 1143018, 304776),
    ("roundRect", 4191000, 1435100, 762000, 939900),
    ("roundRect", 4229100, 2222500, 685800, 1016100),
    ("pill", 3975100, 1460500, 190512, 1625616),
    ("pill", 4978400, 1460500, 190512, 1625616),
    ("pill", 4267200, 3086100, 266706, 1092204),
    ("pill", 4610100, 3086100, 266706, 1092204),
)

REGION_SPECS: dict[str, tuple[str, tuple[float, float]]] = {
    "Saliva": ("Oral & dental", (0.306, 0.892)),
    "Ocular surface & conjunctiva": ("Ocular & cutaneous", (0.233, 0.888)),
    "Upper airway, nasal & pharynx": ("Airway & respiratory", (0.255, 0.858)),
    "Oral mucosa & tongue": ("Oral & dental", (0.278, 0.826)),
    "Dental plaque & gingiva": ("Oral & dental", (0.212, 0.806)),
    "Lower airway, bronchus & lung": ("Airway & respiratory", (0.296, 0.675)),
    "Breast & human milk": ("Urogenital & reproductive", (0.208, 0.650)),
    "Stomach & esophagus": ("Gastrointestinal", (0.300, 0.568)),
    "Skin": ("Ocular & cutaneous", (0.381, 0.495)),
    "Intestinal & colorectal mucosa": ("Gastrointestinal", (0.255, 0.478)),
    "Feces (stool)": ("Gastrointestinal", (0.255, 0.388)),
    "Uterine cervix & uterus": ("Urogenital & reproductive", (0.294, 0.320)),
    "Urinary tract": ("Urogenital & reproductive", (0.216, 0.314)),
    "Vagina & reproductive tract": ("Urogenital & reproductive", (0.255, 0.262)),
    "Blood, neonatal & multi-site": ("Systemic & multi-site", (0.088, 0.138)),
}

TOP_7_SITES: tuple[str, ...] = (
    "Feces (stool)",
    "Dental plaque & gingiva",
    "Intestinal & colorectal mucosa",
    "Vagina & reproductive tract",
    "Uterine cervix & uterus",
    "Upper airway, nasal & pharynx",
    "Ocular surface & conjunctiva",
)

COMPACT_DISPLAY_LABELS: dict[str, str] = {
    "METPO:1000608": "Facultative (aerobe/anaerobe)",
    "METPO:1000602": "Aerobic",
    "METPO:1000603": "Anaerobic",
    "METPO:1000607": "Obligately anaerobic",
    "METPO:2000103|GO:0030245": "Cellulose catabolism",
    "METPO:2000103|GO:0045493": "Xylan catabolism",
    "METPO:1000845": "Acetogenesis",
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate reduction\u2020",
    "METPO:2000103|GO:0046274": "Lignin catabolism\u2020",
    "METPO:2000103|pathways:thiosulfate_oxidation": "Thiosulfate oxid.",
    "METPO:1000447": "High temp. optimum",
    "METPO:1000623": "Mod. halophilic",
    "METPO:1000668": "Coccus shaped\u2021",
    "METPO:1000683": "Sphere shaped\u2021",
}

COLUMN_SLUGS: dict[str, str] = {
    "METPO:1000608": "Facultative_aerobe_anaerobe",
    "METPO:1000602": "Aerobic",
    "METPO:1000603": "Anaerobic",
    "METPO:1000607": "Obligately_anaerobic",
    "METPO:2000103|GO:0030245": "Cellulose_catabolism",
    "METPO:2000103|GO:0045493": "Xylan_catabolism",
    "METPO:1000845": "Acetogenesis",
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate_reduction",
    "METPO:2000103|GO:0046274": "Lignin_catabolism",
    "METPO:2000103|pathways:thiosulfate_oxidation": "Thiosulfate_oxid",
    "METPO:1000447": "High_temp_optimum",
    "METPO:1000623": "Mod_halophilic",
    "METPO:1000668": "Coccus_shaped",
    "METPO:1000683": "Sphere_shaped",
}


@dataclass(frozen=True)
class SynthesisInputs:
    """Resolved input file paths for the 15-site anatomical synthesis."""

    profiles: Path
    ora_profiles: Path
    experiments: Path
    taxa_matrix: Path
    column_metadata: Path
    body_site_rollups: Path
    trait_list: Path


@dataclass(frozen=True)
class RegionTraitStats:
    """Per-region, per-trait three-arm summary quantities."""

    trait_id: str
    display_label: str
    official_label: str
    study_dz: float
    study_ci95_low: float | None
    study_ci95_high: float | None
    study_t_p: float | None
    comp_dz: float
    sdz_up: int
    sdz_active: int
    sdz_pct_up: float | None
    noel_up: int
    noel_active: int
    noel_pct_up: float | None
    ora_inc: int
    ora_dec: int


@dataclass(frozen=True)
class RegionRecord:
    """All summary and per-trait statistics for one anatomical region."""

    region: str
    organ_system: str
    anchor_x: float
    anchor_y: float
    radius: float
    pairs: int
    profiles: int
    studies: int
    diseases: int
    low_support: bool
    oxygen_badge: str
    fac_vs_obl_quadrant: str
    oxygen_kind: str
    top_inc: tuple[RegionTraitStats, ...]
    top_dec: tuple[RegionTraitStats, ...]
    traits: dict[str, RegionTraitStats]


@dataclass(frozen=True)
class _RegionOrderItem:
    region: str
    organ_system: str
    anchor_x: float
    anchor_y: float
    profiles: int
    order_key: float


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _display_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return path.name


def map_anatomical_region(raw_body_site: str, raw_to_v3: dict[str, str]) -> str:
    """Map an exact BugSigDB ``body_site`` string onto one of the 15 anatomical regions."""
    site = raw_body_site.strip()
    if not site:
        raise ValueError("Blank body_site is not permitted in 15-site anatomical synthesis")
    if site.lower() == "feces" and site != "Feces":
        raise ValueError(f"Non-canonical stool spelling refused (#1157): {raw_body_site!r}")
    if site == "Feces":
        return "Feces (stool)"
    if "," in site and "Feces" in site:
        return "Blood, neonatal & multi-site"
    if site not in raw_to_v3:
        raise ValueError(f"Unmapped body_site absent from v3 rollup table: {site!r}")
    v3 = raw_to_v3[site]
    lower = site.lower()
    if v3 == "Oral cavity / dental":
        if "saliva" in lower:
            return "Saliva"
        if any(token in lower for token in ("plaque", "gingiv", "dental")):
            return "Dental plaque & gingiva"
        return "Oral mucosa & tongue"
    if v3 == "Upper airway / nasal":
        return "Upper airway, nasal & pharynx"
    if v3 == "Ocular / eye":
        return "Ocular surface & conjunctiva"
    if v3 in ("Lower airway / lung", "Bronchial / tracheal"):
        return "Lower airway, bronchus & lung"
    if v3 == "Breast / milk":
        return "Breast & human milk"
    if v3 == "Stomach / esophagus":
        return "Stomach & esophagus"
    if v3 == "Skin":
        return "Skin"
    if v3 in ("Lower GI tract", "Intestinal / GI mucosa") or site == "Rectal lumen":
        return "Intestinal & colorectal mucosa"
    if v3 == "Urinary tract":
        return "Urinary tract"
    if v3 in ("Vaginal / reproductive", "Reproductive / genital"):
        if (
            any(token in lower for token in ("cervix", "cervical", "endocervix", "uterus"))
            and "vagina" not in lower
        ):
            return "Uterine cervix & uterus"
        return "Vagina & reproductive tract"
    return "Blood, neonatal & multi-site"


def compute_arm_a_and_c(
    profiles_df: pd.DataFrame,
    trait_cols: Sequence[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute paired composition z-score contrasts (Arm A) and raw-share contrasts (Arm C)."""
    required_keys = {"study_id", "experiment_id", "inc_dec"}
    if not required_keys <= set(profiles_df.columns):
        raise ValueError(f"Profiles table missing required columns: {required_keys}")
    directions = set(profiles_df["inc_dec"].astype(str))
    if not directions <= {"inc", "dec"}:
        raise ValueError(f"Unexpected inc_dec values in profiles table: {sorted(directions)}")
    if profiles_df.duplicated(subset=["study_id", "experiment_id", "inc_dec"]).any():
        raise ValueError("Duplicate (study_id, experiment_id, inc_dec) rows in profiles table")

    cols = list(trait_cols)
    mat = profiles_df[cols].apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
    if np.isnan(mat).any() or (mat < 0).any():
        raise ValueError("Profile trait matrix contains NaN or negative counts")

    totals = mat.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        shares = np.where(totals > 0.0, mat / totals, np.nan)
        fracs_zero = np.where(totals > 0.0, mat / totals, 0.0)

    log_mat = np.log1p(1000.0 * fracs_zero)
    means = log_mat.mean(axis=0, keepdims=True)
    stds = log_mat.std(axis=0, ddof=0, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        z_mat = np.where(stds > ZERO_TOLERANCE, (log_mat - means) / stds, 0.0)

    keys = profiles_df[["study_id", "experiment_id", "inc_dec"]].reset_index(drop=True)
    z_df = pd.concat([keys, pd.DataFrame(z_mat, columns=cols)], axis=1)
    sh_df = pd.concat([keys, pd.DataFrame(shares, columns=cols)], axis=1)

    z_inc = z_df.loc[z_df["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[cols]
    z_dec = z_df.loc[z_df["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[cols]
    if set(z_inc.index) != set(z_dec.index):
        raise ValueError("Count profiles contain unmatched inc/dec experiment pairs")
    common = z_inc.index
    pair_dz = z_inc.loc[common] - z_dec.loc[common]

    sh_inc = sh_df.loc[sh_df["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[cols]
    sh_dec = sh_df.loc[sh_df["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[cols]
    pair_dshare = sh_inc.loc[common] - sh_dec.loc[common]
    return pair_dz, pair_dshare


def compute_ora_upper_global(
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


def classify_oxygen_row2(
    n_studies: int,
    dz_pairs: pd.DataFrame,
    dz_studies: pd.DataFrame,
) -> tuple[str, str, str]:
    """Classify regional oxygen pattern under Row 2 (METPO:1000608 vs METPO:1000607)."""
    x_vec = dz_pairs[FACULTATIVE_TRAIT_ID]
    y_vec = dz_pairs[OBLIGATE_ANAEROBE_ID]
    q_fac_up = int(((x_vec > 0.0) & (y_vec < 0.0)).sum())
    q_ana_up = int(((x_vec < 0.0) & (y_vec > 0.0)).sum())
    fac_st = float(dz_studies[FACULTATIVE_TRAIT_ID].mean()) if n_studies > 0 else 0.0
    obl_st = float(dz_studies[OBLIGATE_ANAEROBE_ID].mean()) if n_studies > 0 else 0.0
    ana_st = float(dz_studies[ANAEROBIC_TRAIT_ID].mean()) if n_studies > 0 else 0.0
    quad_str = f"{q_fac_up}:{q_ana_up}"

    if n_studies < LOW_SUPPORT_STUDY_CUTOFF:
        return ("Low support (<10s)", quad_str, "low")
    if fac_st >= 0.20 and obl_st <= -0.20 and q_fac_up > q_ana_up:
        return ("Facultative \u2191 / Obl.\u2193", quad_str, "fac_up")
    if (obl_st >= 0.25 or ana_st >= 0.25) and q_ana_up > q_fac_up:
        return ("Obl. anaerobe \u2191 (Inverts)", quad_str, "ana_up")
    if fac_st <= -0.25 and obl_st < 0.25:
        return ("Facultative \u2193", quad_str, "fac_dn")
    return ("Mixed / Balanced", quad_str, "mixed")


def _scaled_bubble_radius(count: int, max_count: int) -> float:
    max_r = 0.0255
    min_area_frac = 0.095
    share = min(max(float(count) / float(max_count), 0.0), 1.0)
    area_frac = min_area_frac + (1.0 - min_area_frac) * math.sqrt(share)
    return max_r * math.sqrt(area_frac)


def _segments_properly_intersect(
    p1: tuple[float, float],
    p2: tuple[float, float],
    q1: tuple[float, float],
    q2: tuple[float, float],
) -> bool:
    def orient(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    o1, o2 = orient(p1, p2, q1), orient(p1, p2, q2)
    o3, o4 = orient(q1, q2, p1), orient(q1, q2, p2)
    return (o1 * o2 < -1e-9) and (o3 * o4 < -1e-9)


def _verify_union_column_metadata(
    columns_df: pd.DataFrame,
    column_metadata_path: Path,
    candidate_ids: Sequence[str],
) -> tuple[list[str], dict[str, str]]:
    if not {"column_id", "object_name"} <= set(columns_df.columns):
        raise ValueError("Column metadata must contain column_id and object_name")
    dedup = columns_df.drop_duplicates("column_id").set_index("column_id")
    if "trait_key_policy" in dedup.columns:
        policies = set(dedup["trait_key_policy"].dropna().astype(str))
        if policies and policies != {REQUIRED_POLICY}:
            raise ValueError(
                f"Expected trait_key_policy={REQUIRED_POLICY!r}, got {sorted(policies)}"
            )
    if "trait_member_ids_json" not in dedup.columns:
        raise ValueError("Column metadata missing trait_member_ids_json required for union check")

    member_map = read_recorded_member_ids(column_metadata_path)
    recorded_members = member_map.get(FACULTATIVE_TRAIT_ID, ())
    expected_members = set(
        policy_member_ids_for_trait(FACULTATIVE_TRAIT_ID, trait_key_policy=REQUIRED_POLICY)
    )
    if set(recorded_members) != expected_members:
        raise ValueError(
            f"{FACULTATIVE_TRAIT_ID} members {recorded_members} do not match {REQUIRED_POLICY}"
        )

    retained = [
        str(cid)
        for cid in columns_df["column_id"].astype(str)
        if MEDIADIVE_MARKER not in str(cid).lower()
    ]
    missing = [tid for tid in candidate_ids if tid not in dedup.index]
    if missing:
        raise ValueError(f"Declared candidate traits missing from column metadata: {missing}")

    official_labels: dict[str, str] = {}
    name_series = dedup["object_name"].astype(str)
    for tid in candidate_ids:
        raw_name = str(name_series.loc[tid]).strip()
        official_labels[tid] = display_trait_label(tid, raw_name, member_map.get(tid))
    return retained, official_labels


def _is_strict_inc(item: RegionTraitStats) -> bool:
    noel_pct = item.noel_pct_up
    if item.study_dz <= 0.0 or noel_pct is None:
        return False
    if noel_pct > 50.0:
        return True
    sdz_pct = item.sdz_pct_up if item.sdz_pct_up is not None else 0.0
    return abs(noel_pct - 50.0) < 1e-9 and sdz_pct > 50.0


def _is_fallback_inc(item: RegionTraitStats) -> bool:
    noel_pct = item.noel_pct_up
    return item.study_dz > 0.0 and noel_pct is not None and noel_pct >= 50.0


def _is_strict_dec(item: RegionTraitStats) -> bool:
    noel_pct = item.noel_pct_up
    if item.study_dz >= 0.0 or noel_pct is None:
        return False
    if noel_pct < 50.0:
        return True
    sdz_pct = item.sdz_pct_up if item.sdz_pct_up is not None else 100.0
    return abs(noel_pct - 50.0) < 1e-9 and sdz_pct < 50.0


def _is_fallback_dec(item: RegionTraitStats) -> bool:
    noel_pct = item.noel_pct_up
    return item.study_dz < 0.0 and noel_pct is not None and noel_pct <= 50.0


def _compute_region_records(
    profiles_df: pd.DataFrame,
    ora_df: pd.DataFrame,
    experiments_df: pd.DataFrame,
    taxa_matrix_df: pd.DataFrame,
    columns_df: pd.DataFrame,
    column_metadata_path: Path,
    rollup_df: pd.DataFrame,
    declared_list: DeclaredTraitList,
) -> tuple[list[RegionRecord], list[str], dict[str, int]]:
    candidate_ids = [*declared_list.trait_ids]
    if AEROBIC_TRAIT_ID not in candidate_ids:
        candidate_ids.append(AEROBIC_TRAIT_ID)

    retained_traits, official_labels = _verify_union_column_metadata(
        columns_df, column_metadata_path, candidate_ids
    )
    missing_profile_cols = [col for col in retained_traits if col not in profiles_df.columns]
    if missing_profile_cols:
        raise ValueError(
            f"Retained columns missing from profiles table: {missing_profile_cols[:5]}"
        )

    raw_to_v3 = dict(
        zip(
            rollup_df["raw_body_site"].astype(str),
            rollup_df["body_site_group"].astype(str),
            strict=True,
        )
    )

    pair_dz, pair_dshare = compute_arm_a_and_c(profiles_df, retained_traits)
    ora_sig = compute_ora_upper_global(ora_df, taxa_matrix_df, retained_traits)
    ora_inc = ora_sig.loc[ora_sig["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[
        retained_traits
    ]
    ora_dec = ora_sig.loc[ora_sig["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[
        retained_traits
    ]
    if set(ora_inc.index) != set(pair_dz.index) or set(ora_dec.index) != set(pair_dz.index):
        raise ValueError("ORA profile keys do not match count profile experiment pairs")

    exp_cols = ["study_id", "experiment_id", "condition", "body_site"]
    exp_dedup = experiments_df[exp_cols].drop_duplicates(subset=["study_id", "experiment_id"])
    exp_indexed = exp_dedup.set_index(["study_id", "experiment_id"])
    missing_exp = [key for key in pair_dz.index if key not in exp_indexed.index]
    if missing_exp:
        raise ValueError(f"Experiments metadata missing {len(missing_exp)} paired experiments")
    meta = exp_indexed.loc[pair_dz.index].copy()
    if (meta["condition"].astype(str).str.strip() == "").any():
        raise ValueError("Blank condition label in experiments metadata")
    meta["region"] = [
        map_anatomical_region(str(bs), raw_to_v3) for bs in meta["body_site"].astype(str)
    ]

    s_ratio = (0.875 - 0.085) / (0.925 - 0.065)
    elbow_x = 0.378
    order_items: list[_RegionOrderItem] = []
    for reg, (org_sys, (ax0, ay0)) in REGION_SPECS.items():
        new_ax = 0.205 + (ax0 - 0.255) * s_ratio
        new_ay = 0.875 - (0.925 - ay0) * s_ratio
        n_pairs = int((meta["region"] == reg).sum())
        order_items.append(
            _RegionOrderItem(
                region=reg,
                organ_system=org_sys,
                anchor_x=new_ax,
                anchor_y=new_ay,
                profiles=2 * n_pairs,
                order_key=new_ay - 0.55 * (elbow_x - new_ax),
            )
        )
    order_items.sort(key=lambda item: (item.order_key, item.profiles), reverse=True)
    max_prof = max((item.profiles for item in order_items), default=1)
    max_prof = max(max_prof, 1)

    records: list[RegionRecord] = []
    for rmeta in order_items:
        reg = rmeta.region
        sub_meta = meta.loc[meta["region"] == reg]
        idx = sub_meta.index
        dz_p = pair_dz.loc[idx]
        dz_s = dz_p.groupby(level="study_id").mean()
        dsh_s = pair_dshare.loc[idx].groupby(level="study_id").mean()

        n_pairs = len(idx)
        n_studies = len(dz_s)
        n_diseases = int(sub_meta["condition"].nunique())
        oxy_badge, quad_str, oxy_kind = classify_oxygen_row2(n_studies, dz_p, dz_s)

        t_map: dict[str, RegionTraitStats] = {}
        for tid in candidate_ids:
            sm = float(dz_s[tid].mean()) if n_studies > 0 else 0.0
            cm = float(dz_p[tid].mean()) if n_pairs > 0 else 0.0
            sdz_vec = dz_s[tid].dropna()
            sdz_up = int((sdz_vec > ZERO_TOLERANCE).sum())
            sdz_act = sdz_up + int((sdz_vec < -ZERO_TOLERANCE).sum())
            sdz_pct = (100.0 * sdz_up / sdz_act) if sdz_act > 0 else None

            ci_low: float | None = None
            ci_high: float | None = None
            t_pval: float | None = None
            n_vec = len(sdz_vec)
            if n_vec >= 2:
                sd_val = float(sdz_vec.std(ddof=1))
                if sd_val > ZERO_TOLERANCE:
                    t_crit = float(stats.t.ppf(0.975, n_vec - 1))
                    half = t_crit * sd_val / math.sqrt(n_vec)
                    ci_low = sm - half
                    ci_high = sm + half
                    t_pval = float(stats.ttest_1samp(sdz_vec.to_numpy(dtype=float), 0.0).pvalue)

            sh_vec = dsh_s[tid].dropna()
            noel_up = int((sh_vec > ZERO_TOLERANCE).sum())
            noel_act = noel_up + int((sh_vec < -ZERO_TOLERANCE).sum())
            noel_pct = (100.0 * noel_up / noel_act) if noel_act > 0 else None

            oi = int(ora_inc.loc[idx, tid].sum()) if n_pairs > 0 else 0
            od = int(ora_dec.loc[idx, tid].sum()) if n_pairs > 0 else 0

            t_map[tid] = RegionTraitStats(
                trait_id=tid,
                display_label=COMPACT_DISPLAY_LABELS.get(tid, official_labels[tid]),
                official_label=official_labels[tid],
                study_dz=sm,
                study_ci95_low=ci_low,
                study_ci95_high=ci_high,
                study_t_p=t_pval,
                comp_dz=cm,
                sdz_up=sdz_up,
                sdz_active=sdz_act,
                sdz_pct_up=sdz_pct,
                noel_up=noel_up,
                noel_active=noel_act,
                noel_pct_up=noel_pct,
                ora_inc=oi,
                ora_dec=od,
            )

        inc_candidates = [t_map[tid] for tid in candidate_ids if _is_strict_inc(t_map[tid])]
        if len(inc_candidates) < 2:
            inc_candidates = [t_map[tid] for tid in candidate_ids if _is_fallback_inc(t_map[tid])]
        inc_candidates.sort(key=lambda item: item.study_dz, reverse=True)

        dec_candidates = [t_map[tid] for tid in candidate_ids if _is_strict_dec(t_map[tid])]
        if len(dec_candidates) < 2:
            dec_candidates = [t_map[tid] for tid in candidate_ids if _is_fallback_dec(t_map[tid])]
        dec_candidates.sort(key=lambda item: item.study_dz)

        records.append(
            RegionRecord(
                region=reg,
                organ_system=rmeta.organ_system,
                anchor_x=rmeta.anchor_x,
                anchor_y=rmeta.anchor_y,
                radius=_scaled_bubble_radius(rmeta.profiles, max_prof),
                pairs=n_pairs,
                profiles=2 * n_pairs,
                studies=n_studies,
                diseases=n_diseases,
                low_support=n_studies < LOW_SUPPORT_STUDY_CUTOFF,
                oxygen_badge=oxy_badge,
                fac_vs_obl_quadrant=quad_str,
                oxygen_kind=oxy_kind,
                top_inc=tuple(inc_candidates[:2]),
                top_dec=tuple(dec_candidates[:2]),
                traits=t_map,
            )
        )

    corpus_totals = {
        "studies": int(meta.index.get_level_values("study_id").nunique()),
        "diseases": int(meta["condition"].nunique()),
        "pairs": len(pair_dz),
        "profiles": 2 * len(pair_dz),
        "retained_traits": len(retained_traits),
        "candidate_traits": len(candidate_ids),
    }
    return records, candidate_ids, corpus_totals


def _render_synthesis_figure(
    records: Sequence[RegionRecord],
    totals: dict[str, int],
    staging_dir: Path,
) -> tuple[Path, Path, Path]:
    import matplotlib
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Polygon, Rectangle
    from matplotlib.typing import RcKeyType
    from PIL import Image

    style: dict[RcKeyType, Any] = {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "mtp-anatomical-15site-v1",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    }

    def make_rounded_rect(
        x: float,
        y: float,
        w: float,
        h: float,
        r: float,
        *,
        facecolor: str,
        zorder: float,
        n_arc: int = 36,
    ) -> Polygon:
        rad = min(r, w / 2.0, h / 2.0)
        pts: list[tuple[float, float]] = []
        corners = [
            (x + w - rad, y + h - rad, 0.0, math.pi / 2.0),
            (x + rad, y + h - rad, math.pi / 2.0, math.pi),
            (x + rad, y + rad, math.pi, 1.5 * math.pi),
            (x + w - rad, y + rad, 1.5 * math.pi, 2.0 * math.pi),
        ]
        for cx, cy, a0, a1 in corners:
            for theta in np.linspace(a0, a1, n_arc):
                pts.append((cx + rad * math.cos(float(theta)), cy + rad * math.sin(float(theta))))
        return Polygon(pts, closed=True, facecolor=facecolor, edgecolor="none", zorder=zorder)

    with matplotlib.rc_context(style):
        fig = Figure(figsize=(17.6, 10.5))
        FigureCanvasAgg(fig)
        ax = fig.add_subplot(111)
        ax.set_xlim(0.0, 1.945)
        ax.set_ylim(0.0, 1.165)
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")

        ax.text(
            0.025,
            1.125,
            "Head-to-Toe Microbial Trait-Annotation Shifts Across All 15 Human Anatomical Regions",
            ha="left",
            va="top",
            fontsize=15.8,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            0.025,
            1.083,
            (
                f"Aligned 1-to-1 with Tier 1+2 case\u2013control corpus "
                f"({totals['studies']} studies \u00b7 {totals['pairs']} paired comparisons \u00b7 "
                f"{totals['profiles']:,} profiles; phenotype rollup, facultative_union_v1, "
                f"{totals['retained_traits']} traits)  |  "
                "Three-arm synthesis: Trait shift (\u0394z), Noel (%\u2191), and ORA (inc/dec)"
            ),
            ha="left",
            va="top",
            fontsize=8.35,
            color="#334155",
        )

        legend_items = (
            ("Gastrointestinal", "#c2410c"),
            ("Oral & dental", "#0284c7"),
            ("Airway & respiratory", "#16a34a"),
            ("Urogenital & reproductive", "#7c3aed"),
            ("Ocular & cutaneous", "#ca8a04"),
            ("Systemic & multi-site", "#475569"),
        )
        for k_idx, (sys_name, col_hex) in enumerate(legend_items):
            r_idx = k_idx // 3
            c_idx = k_idx % 3
            lx = 0.025 + c_idx * 0.240
            ly_leg = 1.036 - r_idx * 0.028
            ax.add_patch(
                Rectangle(
                    (lx, ly_leg - 0.007),
                    0.020,
                    0.014,
                    facecolor=col_hex,
                    edgecolor="none",
                )
            )
            ax.text(
                lx + 0.026,
                ly_leg,
                sys_name,
                ha="left",
                va="center",
                fontsize=8.0,
                color="#1e293b",
            )

        ax.add_patch(
            FancyBboxPatch(
                (0.760, 0.996),
                1.160,
                0.056,
                boxstyle="round,pad=0.006,rounding_size=0.012",
                facecolor="#f8fafc",
                edgecolor="#cbd5e1",
                linewidth=0.9,
                zorder=1,
            )
        )
        ax.text(
            0.776,
            1.036,
            "\u2191 Red = Higher annotation share in disease-increased lists (top)",
            ha="left",
            va="center",
            fontsize=7.8,
            fontweight="bold",
            color="#b91c1c",
        )
        ax.text(
            1.355,
            1.036,
            "\u2193 Blue = Higher annotation share in disease-decreased lists (bottom)",
            ha="left",
            va="center",
            fontsize=7.8,
            fontweight="bold",
            color="#1d4ed8",
        )
        ax.text(
            0.776,
            1.010,
            (
                "Selection: Study-mean \u0394z (Arm A) concordant with Noel study %\u2191 (Arm C); "
                "\u2605 = ORA concordant (Arm B, global BH q \u2264 0.001, fold \u2265 1.5)  |  "
                "\u2020 Enterobacterales rollup  |  \u2021 Density-sensitive"
            ),
            ha="left",
            va="center",
            fontsize=7.05,
            color="#475569",
        )

        # Draw Slide 48 two-layer human silhouette
        x_mid_emu = 0.5 * (3958590.0 + 5185396.0)
        y_top_emu, y_bot_emu = 770890.0, 4194788.0
        scale = (0.875 - 0.085) / (y_bot_emu - y_top_emu)
        for shapes, fill_col, z_val in (
            (SLIDE48_OUTER_SHAPES, "#8C8275", 1.0),
            (SLIDE48_INNER_SHAPES, "#EAE4D3", 2.0),
        ):
            for kind, shape_x, shape_y, shape_cx, shape_cy in shapes:
                w, h = shape_cx * scale, shape_cy * scale
                x = 0.205 + (shape_x - x_mid_emu) * scale
                y = 0.875 - (shape_y + shape_cy - y_top_emu) * scale
                if kind == "ellipse":
                    ax.add_patch(
                        Ellipse(
                            (x + 0.5 * w, y + 0.5 * h),
                            w,
                            h,
                            facecolor=fill_col,
                            edgecolor="none",
                            zorder=z_val,
                        )
                    )
                elif kind == "pill":
                    ax.add_patch(
                        make_rounded_rect(
                            x, y, w, h, 0.5 * min(w, h), facecolor=fill_col, zorder=z_val
                        )
                    )
                elif kind == "roundRect":
                    ax.add_patch(
                        make_rounded_rect(
                            x,
                            y,
                            w,
                            h,
                            (16667.0 / 100000.0) * min(w, h),
                            facecolor=fill_col,
                            zorder=z_val,
                        )
                    )

        sys_rec = next(rec for rec in records if rec.region == "Blood, neonatal & multi-site")
        ax.add_patch(
            FancyBboxPatch(
                (sys_rec.anchor_x - 0.060, sys_rec.anchor_y - 0.046),
                0.120,
                0.076,
                boxstyle="round,pad=0.006,rounding_size=0.012",
                facecolor="#f8fafc",
                edgecolor="#8C8275",
                linestyle="--",
                linewidth=0.9,
                zorder=1,
            )
        )
        ax.text(
            sys_rec.anchor_x,
            sys_rec.anchor_y - 0.030,
            "Systemic /\nmulti-site",
            ha="center",
            va="center",
            fontsize=6.4,
            color="#475569",
            linespacing=1.05,
            zorder=2,
        )

        elbow_x, end_x = 0.378, 0.408
        col_reg_x = 0.418
        col_oxy_cx = 0.785
        col_traits_x = 0.922
        bar_zero_x = 1.565
        col_noel_cx = 1.758
        col_ora_cx = 1.875
        table_right_x = 1.925

        header_y = 0.960
        ax.text(
            col_reg_x,
            header_y,
            "Anatomical region (pairs \u00b7 studies)",
            ha="left",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            col_oxy_cx,
            header_y,
            "Oxygen quadrant (Row 2)",
            ha="center",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            col_traits_x,
            header_y,
            "Top 2 \u2191 & \u2193 declared traits (facultative_union_v1)",
            ha="left",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            bar_zero_x,
            header_y,
            "Lead study \u0394z",
            ha="center",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            col_noel_cx,
            header_y,
            "Noel %\u2191",
            ha="center",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            col_ora_cx,
            header_y,
            "ORA inc/dec",
            ha="center",
            va="bottom",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
        )
        ax.plot(
            [col_reg_x - 0.006, table_right_x],
            [header_y - 0.008, header_y - 0.008],
            color="#94a3b8",
            lw=1.0,
            zorder=3,
        )

        n_rows = len(records)
        y_first, y_last = 0.918, 0.118
        row_ys = np.linspace(y_first, y_last, n_rows)
        row_h = (y_first - y_last) / max(n_rows - 1, 1)

        dz_scale = 0.095
        axis_bot_y = y_last - row_h * 0.52
        axis_top_y = header_y - 0.008
        for tv in (-1.0, -0.5, 0.0, 0.5, 1.0):
            vx = bar_zero_x + tv * dz_scale
            ax.plot(
                [vx, vx],
                [axis_bot_y, axis_top_y],
                color="#64748b" if tv == 0.0 else "#e2e8f0",
                lw=0.95 if tv == 0.0 else 0.65,
                zorder=2 if tv == 0.0 else 0.8,
            )
            lbl_t = "0" if tv == 0.0 else f"{tv:+.1f}"
            ax.text(
                vx,
                axis_bot_y - 0.007,
                lbl_t,
                ha="center",
                va="top",
                fontsize=6.9,
                color="#64748b",
            )
        ax.plot(
            [col_reg_x - 0.006, table_right_x],
            [axis_bot_y, axis_bot_y],
            color="#94a3b8",
            lw=1.0,
            zorder=3,
        )

        badge_styles = {
            "fac_up": ("#fef3c7", "#d97706", "#78350f"),
            "ana_up": ("#ccfbf1", "#0d9488", "#115e59"),
            "fac_dn": ("#dbeafe", "#2563eb", "#1e3a8a"),
            "mixed": ("#f1f5f9", "#cbd5e1", "#334155"),
            "low": ("#f8fafc", "#cbd5e1", "#64748b"),
        }

        polylines: list[list[tuple[float, float]]] = []
        for idx, (ry_np, rec) in enumerate(zip(row_ys, records, strict=True)):
            ry = float(ry_np)
            solid_col, _ = SYSTEM_COLORS[rec.organ_system]
            is_feces = rec.region == "Feces (stool)"
            is_top7 = rec.region in TOP_7_SITES
            is_low = rec.low_support

            if idx % 2 == 1:
                ax.add_patch(
                    Rectangle(
                        (col_reg_x - 0.006, ry - row_h / 2.0),
                        table_right_x - (col_reg_x - 0.006),
                        row_h,
                        facecolor="#f8fafc",
                        edgecolor="none",
                        zorder=0.2,
                    )
                )
            if idx > 0:
                ax.plot(
                    [col_reg_x - 0.006, table_right_x],
                    [ry + row_h / 2.0, ry + row_h / 2.0],
                    color="#e2e8f0",
                    lw=0.55,
                    zorder=1,
                )

            ax.add_patch(
                Circle(
                    (rec.anchor_x, rec.anchor_y),
                    rec.radius + 0.0020,
                    facecolor="white",
                    edgecolor="none",
                    alpha=0.88,
                    zorder=3.8,
                )
            )
            ax.add_patch(
                Circle(
                    (rec.anchor_x, rec.anchor_y),
                    rec.radius,
                    facecolor=solid_col,
                    edgecolor="#0f172a",
                    linewidth=0.80,
                    alpha=0.93,
                    zorder=4.0,
                )
            )

            dist = math.dist((rec.anchor_x, rec.anchor_y), (elbow_x, ry))
            start_x = rec.anchor_x + rec.radius * (elbow_x - rec.anchor_x) / dist
            start_y = rec.anchor_y + rec.radius * (ry - rec.anchor_y) / dist
            pts = [(start_x, start_y), (elbow_x, ry), (end_x, ry)]
            polylines.append(pts)
            ax.plot(
                [pt[0] for pt in pts],
                [pt[1] for pt in pts],
                color="#64748b",
                lw=0.85,
                zorder=4.5,
            )

            reg_color = "#0f172a" if is_top7 else ("#64748b" if is_low else "#1e293b")
            ax.text(
                col_reg_x,
                ry + 0.0095,
                rec.region,
                ha="left",
                va="center",
                fontsize=8.1 if is_feces else 7.8,
                fontweight="bold" if is_top7 else "normal",
                style="italic" if is_low else "normal",
                color=reg_color,
            )
            sub_txt = f"{rec.pairs} pairs ({rec.profiles} prof) \u00b7 {rec.studies} studies"
            if is_low:
                sub_txt += "  [exploratory <10s]"
            ax.text(
                col_reg_x,
                ry - 0.0110,
                sub_txt,
                ha="left",
                va="center",
                fontsize=6.65,
                color="#64748b",
            )

            bfill, bedge, btxt = badge_styles[rec.oxygen_kind]
            ax.add_patch(
                FancyBboxPatch(
                    (col_oxy_cx - 0.118, ry - 0.0045),
                    0.236,
                    0.024,
                    boxstyle="round,pad=0.003,rounding_size=0.007",
                    facecolor=bfill,
                    edgecolor=bedge,
                    linestyle="--" if is_low else "-",
                    linewidth=0.75,
                    zorder=2,
                )
            )
            ax.text(
                col_oxy_cx,
                ry + 0.0075,
                rec.oxygen_badge,
                ha="center",
                va="center",
                fontsize=6.75,
                fontweight="bold",
                color=btxt,
                zorder=3,
            )
            ax.text(
                col_oxy_cx,
                ry - 0.0135,
                f"Fac/Obl quad {rec.fac_vs_obl_quadrant}",
                ha="center",
                va="center",
                fontsize=6.2,
                color="#64748b",
                zorder=3,
            )

            y_top_line = ry + 0.0105
            y_bot_line = ry - 0.0105

            if rec.top_inc:
                inc_names = [
                    f"{t.display_label}{STAR_SUFFIX if t.ora_inc > t.ora_dec else ''}"
                    for t in rec.top_inc
                ]
                ax.text(
                    col_traits_x,
                    y_top_line,
                    "\u2191  " + ",  ".join(inc_names),
                    ha="left",
                    va="center",
                    fontsize=7.25,
                    fontweight="bold",
                    color="#991b1b",
                )
                lead_up = rec.top_inc[0]
                w_up = min(abs(lead_up.study_dz), 1.15) * dz_scale
                ax.add_patch(
                    Rectangle(
                        (bar_zero_x, y_top_line - 0.0068),
                        w_up,
                        0.0136,
                        facecolor="#dc2626" if not is_low else "#ef4444",
                        alpha=0.92 if not is_low else 0.62,
                        edgecolor="none",
                        zorder=3,
                    )
                )
                ax.text(
                    bar_zero_x + w_up + 0.005,
                    y_top_line,
                    f"{lead_up.study_dz:+.2f}",
                    ha="left",
                    va="center",
                    fontsize=6.9,
                    fontweight="bold",
                    color="#991b1b",
                )
                noel_up_pct = lead_up.noel_pct_up or 0.0
                ax.text(
                    col_noel_cx,
                    y_top_line,
                    f"{noel_up_pct:.0f}% ({lead_up.noel_up}/{lead_up.noel_active})",
                    ha="center",
                    va="center",
                    fontsize=6.8,
                    color="#991b1b",
                )
                ora_bold_up = "bold" if lead_up.ora_inc > lead_up.ora_dec else "normal"
                ax.text(
                    col_ora_cx,
                    y_top_line,
                    f"{lead_up.ora_inc}/{lead_up.ora_dec}",
                    ha="center",
                    va="center",
                    fontsize=6.8,
                    fontweight=ora_bold_up,
                    color="#991b1b" if ora_bold_up == "bold" else "#64748b",
                )

            if rec.top_dec:
                dec_names = [
                    f"{t.display_label}{STAR_SUFFIX if t.ora_dec > t.ora_inc else ''}"
                    for t in rec.top_dec
                ]
                ax.text(
                    col_traits_x,
                    y_bot_line,
                    "\u2193  " + ",  ".join(dec_names),
                    ha="left",
                    va="center",
                    fontsize=7.25,
                    fontweight="bold",
                    color="#1e40af",
                )
                lead_dn = rec.top_dec[0]
                w_dn = min(abs(lead_dn.study_dz), 1.15) * dz_scale
                ax.add_patch(
                    Rectangle(
                        (bar_zero_x - w_dn, y_bot_line - 0.0068),
                        w_dn,
                        0.0136,
                        facecolor="#2563eb" if not is_low else "#3b82f6",
                        alpha=0.92 if not is_low else 0.62,
                        edgecolor="none",
                        zorder=3,
                    )
                )
                ax.text(
                    bar_zero_x - w_dn - 0.005,
                    y_bot_line,
                    f"{lead_dn.study_dz:+.2f}",
                    ha="right",
                    va="center",
                    fontsize=6.9,
                    fontweight="bold",
                    color="#1e40af",
                )
                noel_dn_pct = lead_dn.noel_pct_up or 0.0
                ax.text(
                    col_noel_cx,
                    y_bot_line,
                    f"{noel_dn_pct:.0f}% ({lead_dn.noel_up}/{lead_dn.noel_active})",
                    ha="center",
                    va="center",
                    fontsize=6.8,
                    color="#1e40af",
                )
                ora_bold_dn = "bold" if lead_dn.ora_dec > lead_dn.ora_inc else "normal"
                ax.text(
                    col_ora_cx,
                    y_bot_line,
                    f"{lead_dn.ora_inc}/{lead_dn.ora_dec}",
                    ha="center",
                    va="center",
                    fontsize=6.8,
                    fontweight=ora_bold_dn,
                    color="#1e40af" if ora_bold_dn == "bold" else "#64748b",
                )

        for i_idx in range(len(polylines)):
            for j_idx in range(i_idx + 1, len(polylines)):
                for seg_a in (
                    (polylines[i_idx][0], polylines[i_idx][1]),
                    (polylines[i_idx][1], polylines[i_idx][2]),
                ):
                    for seg_b in (
                        (polylines[j_idx][0], polylines[j_idx][1]),
                        (polylines[j_idx][1], polylines[j_idx][2]),
                    ):
                        if _segments_properly_intersect(seg_a[0], seg_a[1], seg_b[0], seg_b[1]):
                            raise ValueError(
                                f"Leader line intersection between row {i_idx} and row {j_idx}"
                            )

        ax.text(
            col_reg_x,
            0.056,
            (
                f"Total corpus accounted for: {totals['pairs']} paired comparisons "
                f"({totals['profiles']:,} profiles) \u00b7 {totals['studies']}* unique studies "
                f"\u00b7 {totals['diseases']}* diseases (100% of Tier 1+2 intro corpus)"
            ),
            ha="left",
            va="center",
            fontsize=7.9,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            0.025,
            0.028,
            (
                "*Unique corpus-wide totals (studies and conditions may span multiple anatomical "
                "regions; exact literal 'Feces' rule #1093/#1157 applied). Values quantify "
                "curated KG-Microbe/METPO trait-annotation shares across BugSigDB differential "
                "taxon lists, not direct in vivo abundance or metabolic flux (#179)."
            ),
            ha="left",
            va="center",
            fontsize=6.85,
            color="#475569",
        )
        ax.text(
            0.025,
            0.010,
            (
                "Trait basis: declared 13-trait phenotype list "
                "(density_headline_table1_phenotype.txt, #1045/#1123) + Aerobic (METPO:1000602) "
                "under facultative_union_v1 (342 traits, #1129). Oxygen quadrants compare "
                "METPO:1000608 vs METPO:1000607 (Row 2, #1052; subject to compositional closure). "
                "Regions with <10 studies are marked exploratory."
            ),
            ha="left",
            va="center",
            fontsize=6.85,
            color="#475569",
        )

        fig.subplots_adjust(left=0.005, right=0.995, top=0.992, bottom=0.008)
        png_path = staging_dir / "anatomy_15site_three_arm_synthesis.png"
        svg_path = staging_dir / "anatomy_15site_three_arm_synthesis.svg"
        pdf_path = staging_dir / "anatomy_15site_three_arm_synthesis.pdf"
        png_buf = io.BytesIO()
        fig.savefig(png_buf, format="png", dpi=PNG_DPI, facecolor="white")
        png_buf.seek(0)
        with Image.open(png_buf) as raw_img:
            quantized = raw_img.convert("RGB").quantize(
                colors=256,
                method=Image.Quantize.FASTOCTREE,
                dither=Image.Dither.NONE,
            )
            quantized.save(png_path, format="PNG", optimize=True)
        fig.savefig(svg_path, facecolor="white", metadata={"Date": None})
        svg_path.write_bytes(svg_path.read_bytes().replace(b"\r\n", b"\n"))
        fig.savefig(pdf_path, facecolor="white", metadata={"CreationDate": None})
        return png_path, svg_path, pdf_path


def _write_tables_and_readme(
    records: Sequence[RegionRecord],
    candidate_ids: Sequence[str],
    totals: dict[str, int],
    staging_dir: Path,
) -> tuple[Path, Path, Path, Path]:
    rec_by_region = {rec.region: rec for rec in records}

    summary_rows: list[dict[str, Any]] = []
    detail_rows: list[dict[str, Any]] = []
    for rec in records:
        lead_up = rec.top_inc[0] if rec.top_inc else None
        lead_dn = rec.top_dec[0] if rec.top_dec else None
        summary_rows.append(
            {
                "anatomical_region": rec.region,
                "organ_system": rec.organ_system,
                "pairs": rec.pairs,
                "profiles": rec.profiles,
                "studies": rec.studies,
                "diseases": rec.diseases,
                "low_support_lt10_studies": rec.low_support,
                "oxygen_quadrant_badge": rec.oxygen_badge,
                "fac_vs_obl_discordant_pairs": rec.fac_vs_obl_quadrant,
                "top_increased_traits": "; ".join(
                    f"{t.display_label}{' *' if t.ora_inc > t.ora_dec else ''}" for t in rec.top_inc
                ),
                "top_decreased_traits": "; ".join(
                    f"{t.display_label}{' *' if t.ora_dec > t.ora_inc else ''}" for t in rec.top_dec
                ),
                "lead_increased_trait_id": lead_up.trait_id if lead_up else None,
                "lead_increased_study_dz": round(lead_up.study_dz, 4) if lead_up else None,
                "lead_increased_comp_dz": round(lead_up.comp_dz, 4) if lead_up else None,
                "lead_increased_noel_pct_up": (
                    round(lead_up.noel_pct_up, 2)
                    if (lead_up and lead_up.noel_pct_up is not None)
                    else None
                ),
                "lead_increased_noel_up_active": (
                    f"{lead_up.noel_up}/{lead_up.noel_active}" if lead_up else None
                ),
                "lead_increased_ora_inc_dec": (
                    f"{lead_up.ora_inc}/{lead_up.ora_dec}" if lead_up else None
                ),
                "lead_decreased_trait_id": lead_dn.trait_id if lead_dn else None,
                "lead_decreased_study_dz": round(lead_dn.study_dz, 4) if lead_dn else None,
                "lead_decreased_comp_dz": round(lead_dn.comp_dz, 4) if lead_dn else None,
                "lead_decreased_noel_pct_up": (
                    round(lead_dn.noel_pct_up, 2)
                    if (lead_dn and lead_dn.noel_pct_up is not None)
                    else None
                ),
                "lead_decreased_noel_up_active": (
                    f"{lead_dn.noel_up}/{lead_dn.noel_active}" if lead_dn else None
                ),
                "lead_decreased_ora_inc_dec": (
                    f"{lead_dn.ora_inc}/{lead_dn.ora_dec}" if lead_dn else None
                ),
            }
        )
        for tid in candidate_ids:
            ts = rec.traits[tid]
            detail_rows.append(
                {
                    "anatomical_region": rec.region,
                    "organ_system": rec.organ_system,
                    "pairs": rec.pairs,
                    "studies": rec.studies,
                    "low_support_lt10_studies": rec.low_support,
                    "trait_id": ts.trait_id,
                    "trait_label": ts.official_label,
                    "display_label": ts.display_label,
                    "study_dz": round(ts.study_dz, 4),
                    "study_ci95_low": (
                        round(ts.study_ci95_low, 4) if ts.study_ci95_low is not None else None
                    ),
                    "study_ci95_high": (
                        round(ts.study_ci95_high, 4) if ts.study_ci95_high is not None else None
                    ),
                    "study_t_p": round(ts.study_t_p, 6) if ts.study_t_p is not None else None,
                    "comp_dz": round(ts.comp_dz, 4),
                    "sdz_up": ts.sdz_up,
                    "sdz_active": ts.sdz_active,
                    "sdz_pct_up": round(ts.sdz_pct_up, 2) if ts.sdz_pct_up is not None else None,
                    "noel_up": ts.noel_up,
                    "noel_active": ts.noel_active,
                    "noel_pct_up": round(ts.noel_pct_up, 2) if ts.noel_pct_up is not None else None,
                    "ora_inc": ts.ora_inc,
                    "ora_dec": ts.ora_dec,
                }
            )

    top7_rows: list[dict[str, Any]] = []
    for reg in TOP_7_SITES:
        if reg not in rec_by_region:
            continue
        rec = rec_by_region[reg]
        row_t7: dict[str, Any] = {
            "anatomical_region": rec.region,
            "pairs": rec.pairs,
            "studies": rec.studies,
            "oxygen_quadrant_badge": rec.oxygen_badge,
            "fac_vs_obl_discordant_pairs": rec.fac_vs_obl_quadrant,
        }
        for tid in candidate_ids:
            ts = rec.traits[tid]
            slug = COLUMN_SLUGS[tid]
            row_t7[f"{slug}_study_dz"] = round(ts.study_dz, 3)
            row_t7[f"{slug}_comp_dz"] = round(ts.comp_dz, 3)
            row_t7[f"{slug}_noel_pct_up"] = (
                round(ts.noel_pct_up, 1) if ts.noel_pct_up is not None else None
            )
            row_t7[f"{slug}_ora_inc_dec"] = f"{ts.ora_inc}/{ts.ora_dec}"
        top7_rows.append(row_t7)

    summary_path = staging_dir / "anatomy_15site_three_arm_summary.tsv"
    top7_path = staging_dir / "anatomy_top7_strong_dz_by_trait.tsv"
    detail_path = staging_dir / "anatomy_15site_all_traits_detail.tsv"
    pd.DataFrame(summary_rows).to_csv(summary_path, sep="\t", index=False, lineterminator="\n")
    pd.DataFrame(top7_rows).to_csv(top7_path, sep="\t", index=False, lineterminator="\n")
    pd.DataFrame(detail_rows).to_csv(detail_path, sep="\t", index=False, lineterminator="\n")

    table_header = (
        "| Anatomical region | Pairs | Studies | Row 2 oxygen quadrant (`Fac:Obl`) "
        "| Lead increased trait (`study_dz`, `Noel %`, `ORA`) "
        "| Lead decreased trait (`study_dz`, `Noel %`, `ORA`) |"
    )
    md_lines = [
        "# 15-Site Human Anatomical Three-Arm Trait-Annotation Synthesis",
        "",
        "- **Host / sequencing scope:** `Homo sapiens`; `16S`, `WMS`.",
        (
            "- **Contrast population:** `disease_vs_healthy_tier1_2_subject_controls`; "
            "direction basis: `disease_vs_comparison` (#188)."
        ),
        (
            "- **Upstream trait matrix scope:** `phenotype` strain rollup (#788); "
            f"`{REQUIRED_POLICY}` trait-key policy (`{totals['retained_traits']}` retained "
            "non-MediaDive traits, merging `METPO:1000605`, `METPO:1000608`, and `METPO:1000612` "
            "into `METPO:1000608` displayed as `facultative (aerobe or anaerobe)`, #1129/#1138)."
        ),
        (
            f"- **Corpus totals:** `{totals['studies']}` unique studies, "
            f"`{totals['diseases']}` conditions, `{totals['pairs']}` paired comparisons "
            f"(`{totals['profiles']}` profiles). "
            'Exact literal `body_site == "Feces"` defines stool (#1093, #1157).'
        ),
        (
            "- **Candidate trait set:** declared 13-trait list "
            "`methods/trait_lists/density_headline_table1_phenotype.txt` (#1045/#1123) plus "
            "`METPO:1000602` (`aerobic`)."
        ),
        "",
        "## Three-Arm Quantities",
        "",
        (
            "1. **Arm A (Trait shift, `study_dz`):** equal-weight study-mean paired transformed "
            "annotation-share contrast (`log1p(1000 * fraction)` standardized across paired input "
            "profiles with `ddof=0`; `comp_dz` is persisted alongside it in the TSV tables)."
        ),
        (
            "2. **Arm C (Noel `% up`):** percentage of non-tied studies "
            "(`|mean share diff| > 1e-12`) with higher untransformed trait-annotation share "
            "in increased than decreased lists."
        ),
        (
            "3. **Arm B (ORA `inc/dec`):** profile counts enriched in the global upper-tail "
            "hypergeometric family (`mt-core-ora-upper-global`, Benjamini-Hochberg `q <= 0.001`, "
            "`fold >= 1.5`; `ora-study-enrichment-direction-v1`). Enrichment in decreased lists "
            "is upper-tail over-representation among decreased signatures, distinct from "
            "lower-tail depletion."
        ),
        "",
        "## Top-7 Well-Powered Anatomical Regions (`n >= 12` Studies)",
        "",
        table_header,
        "| --- | ---: | ---: | --- | --- | --- |",
    ]
    for reg in TOP_7_SITES:
        if reg not in rec_by_region:
            continue
        rec = rec_by_region[reg]
        up_cell = "none"
        if rec.top_inc:
            lu = rec.top_inc[0]
            up_cell = (
                f"{lu.display_label} (`{lu.study_dz:+.2f}`, "
                f"`{(lu.noel_pct_up or 0.0):.0f}%`, `{lu.ora_inc}/{lu.ora_dec}`)"
            )
        dn_cell = "none"
        if rec.top_dec:
            ld = rec.top_dec[0]
            dn_cell = (
                f"{ld.display_label} (`{ld.study_dz:+.2f}`, "
                f"`{(ld.noel_pct_up or 0.0):.0f}%`, `{ld.ora_inc}/{ld.ora_dec}`)"
            )
        md_lines.append(
            f"| {rec.region} | {rec.pairs} | {rec.studies} | "
            f"{rec.oxygen_badge} (`{rec.fac_vs_obl_quadrant}`) | {up_cell} | {dn_cell} |"
        )

    md_lines.extend(
        [
            "",
            "## Interpretation Limits (`methods/biological_interpretation.md`)",
            "",
            (
                "- Values measure alignment between taxa reported in BugSigDB "
                "differential-abundance signatures and organism-level KG-Microbe/METPO "
                "annotations (including descendant and BacDive `phenotype` strain rollup); "
                "they do not measure in vivo physiological activity, patient-level trait "
                "abundance, oxygen exposure, or metabolite flux (#179)."
            ),
            (
                "- `Arsenate reduction` and `Lignin catabolism` (`\u2020`) reflect narrow "
                "taxonomic rollup in Enterobacterales / *Escherichia*, and `Coccus shaped` / "
                "`Sphere shaped` (`\u2021`) are sensitive to per-taxon curation density "
                "(#189, #190)."
            ),
            (
                "- Anatomical strata with fewer than 10 studies are marked exploratory on "
                "the figure and in `low_support_lt10_studies`. All regional p-values in "
                "`anatomy_15site_all_traits_detail.tsv` are nominal."
            ),
            "",
            "## Regeneration",
            "",
            "Regenerate from a verified Tier 1+2 `phenotype` core run (`facultative_union_v1`):",
            "",
            "```sh",
            "just anatomical-15site-tier1-2 <path-to-tier12-phenotype-core-run> --overwrite",
            "```",
            "",
            "Input and output SHA-256 digests are recorded in `provenance.json`.",
            "",
        ]
    )
    readme_path = staging_dir / "README.md"
    readme_path.write_text("\n".join(md_lines), encoding="utf-8", newline="\n")
    return summary_path, top7_path, detail_path, readme_path


def resolve_inputs(args: argparse.Namespace) -> SynthesisInputs:
    """Resolve core-run directory or explicit table flags into validated file paths."""
    if args.core_run is not None:
        core_dir = Path(args.core_run)
        profiles = (
            core_dir / "steps" / "count_profiles" / "derived" / "study_trait_profiles_wide.tsv"
        )
        ora_profiles = (
            core_dir / "steps" / "ora_profiles" / "derived" / "study_trait_profiles_ora_wide.tsv"
        )
        experiments = core_dir / "steps" / "export_tables" / "derived" / "experiments.tsv"
        taxa_matrix = core_dir / "steps" / "taxa_matrix" / "derived" / "taxa_trait_matrix.tsv"
        column_metadata = (
            core_dir / "steps" / "taxa_matrix" / "derived" / "taxa_trait_matrix_columns.tsv"
        )
    else:
        required_flags = (
            args.profiles,
            args.ora_profiles,
            args.experiments,
            args.taxa_matrix,
            args.column_metadata,
        )
        if any(val is None for val in required_flags):
            raise ValueError(
                "Provide either --core-run or all five explicit table paths "
                "(--profiles, --ora-profiles, --experiments, --taxa-matrix, --column-metadata)"
            )
        profiles = Path(args.profiles)
        ora_profiles = Path(args.ora_profiles)
        experiments = Path(args.experiments)
        taxa_matrix = Path(args.taxa_matrix)
        column_metadata = Path(args.column_metadata)

    inputs = SynthesisInputs(
        profiles=profiles,
        ora_profiles=ora_profiles,
        experiments=experiments,
        taxa_matrix=taxa_matrix,
        column_metadata=column_metadata,
        body_site_rollups=Path(args.body_site_rollups),
        trait_list=Path(args.trait_list),
    )
    for field_name, file_path in (
        ("profiles", inputs.profiles),
        ("ora_profiles", inputs.ora_profiles),
        ("experiments", inputs.experiments),
        ("taxa_matrix", inputs.taxa_matrix),
        ("column_metadata", inputs.column_metadata),
        ("body_site_rollups", inputs.body_site_rollups),
        ("trait_list", inputs.trait_list),
    ):
        if not file_path.is_file():
            raise FileNotFoundError(f"Missing required {field_name} file: {file_path}")
    return inputs


def build_anatomical_15site_synthesis(
    inputs: SynthesisInputs,
    output_dir: Path,
    *,
    code_commit: str = "unspecified",
    overwrite: bool = False,
) -> dict[str, Any]:
    """Execute the three-arm 15-site anatomical synthesis and write outputs atomically."""
    if output_dir.exists() and any(output_dir.iterdir()) and not overwrite:
        raise FileExistsError(
            f"Output directory {output_dir} is non-empty; pass --overwrite to replace it"
        )

    declared_list = load_trait_list(inputs.trait_list)
    profiles_df = pd.read_csv(inputs.profiles, sep="\t", low_memory=False)
    ora_df = pd.read_csv(inputs.ora_profiles, sep="\t", low_memory=False)
    experiments_df = pd.read_csv(inputs.experiments, sep="\t", dtype=str, keep_default_na=False)
    taxa_matrix_df = pd.read_csv(inputs.taxa_matrix, sep="\t", low_memory=False)
    columns_df = pd.read_csv(inputs.column_metadata, sep="\t", low_memory=False)
    rollup_df = pd.read_csv(inputs.body_site_rollups, sep="\t", dtype=str, keep_default_na=False)

    records, candidate_ids, totals = _compute_region_records(
        profiles_df=profiles_df,
        ora_df=ora_df,
        experiments_df=experiments_df,
        taxa_matrix_df=taxa_matrix_df,
        columns_df=columns_df,
        column_metadata_path=inputs.column_metadata,
        rollup_df=rollup_df,
        declared_list=declared_list,
    )

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging_dir = Path(
        tempfile.mkdtemp(
            prefix=f".{output_dir.name}.",
            suffix=".partial",
            dir=output_dir.parent,
        )
    )
    try:
        png_path, svg_path, pdf_path = _render_synthesis_figure(records, totals, staging_dir)
        summary_path, top7_path, detail_path, readme_path = _write_tables_and_readme(
            records, candidate_ids, totals, staging_dir
        )

        produced_files = (
            png_path,
            svg_path,
            pdf_path,
            summary_path,
            top7_path,
            detail_path,
            readme_path,
        )
        provenance: dict[str, Any] = {
            "schema_version": "anatomical-15site-three-arm-v1",
            "code_commit": code_commit,
            "contrast_population": "disease_vs_healthy_tier1_2_subject_controls",
            "direction_basis": "disease_vs_comparison",
            "strain_rollup": "phenotype",
            "trait_key_policy": REQUIRED_POLICY,
            "ora_specification": {
                "family": "mt-core-ora-upper-global",
                "q_threshold": ORA_Q_THRESHOLD,
                "min_fold": ORA_MIN_FOLD,
            },
            "low_support_study_cutoff": LOW_SUPPORT_STUDY_CUTOFF,
            "trait_list": declared_list.provenance(),
            "extra_candidate_traits": [AEROBIC_TRAIT_ID],
            "corpus_totals": totals,
            "inputs": {
                "profiles": {
                    "path": _display_path(inputs.profiles),
                    "sha256": _sha256_file(inputs.profiles),
                },
                "ora_profiles": {
                    "path": _display_path(inputs.ora_profiles),
                    "sha256": _sha256_file(inputs.ora_profiles),
                },
                "experiments": {
                    "path": _display_path(inputs.experiments),
                    "sha256": _sha256_file(inputs.experiments),
                },
                "taxa_matrix": {
                    "path": _display_path(inputs.taxa_matrix),
                    "sha256": _sha256_file(inputs.taxa_matrix),
                },
                "column_metadata": {
                    "path": _display_path(inputs.column_metadata),
                    "sha256": _sha256_file(inputs.column_metadata),
                },
                "body_site_rollups": {
                    "path": _display_path(inputs.body_site_rollups),
                    "sha256": _sha256_file(inputs.body_site_rollups),
                },
                "trait_list": {
                    "path": _display_path(inputs.trait_list),
                    "sha256": _sha256_file(inputs.trait_list),
                },
            },
            "outputs": {f.name: _sha256_file(f) for f in produced_files},
        }
        prov_path = staging_dir / "provenance.json"
        prov_path.write_text(
            json.dumps(provenance, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )

        output_dir.mkdir(parents=True, exist_ok=True)
        (output_dir / "provenance.json").unlink(missing_ok=True)
        staged_names = {p.name for p in staging_dir.iterdir()}
        for item in sorted(staging_dir.iterdir(), key=lambda p: p.name == "provenance.json"):
            if item.name != "provenance.json":
                item.replace(output_dir / item.name)
        for existing in list(output_dir.iterdir()):
            if existing.name not in staged_names and existing.is_file():
                existing.unlink()
        prov_path.replace(output_dir / "provenance.json")
    finally:
        shutil.rmtree(staging_dir, ignore_errors=True)
    return provenance


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments with abbreviation disabled (#617)."""
    parser = argparse.ArgumentParser(
        description="Generate 15-site anatomical three-arm synthesis figure and Top-7 trait table.",
        allow_abbrev=False,
    )
    parser.add_argument(
        "--core-run",
        type=Path,
        default=None,
        help="Path to a verified Tier 1+2 phenotype core run directory.",
    )
    parser.add_argument("--profiles", type=Path, default=None, help="Count profiles wide TSV.")
    parser.add_argument("--ora-profiles", type=Path, default=None, help="ORA profiles wide TSV.")
    parser.add_argument("--experiments", type=Path, default=None, help="Experiments metadata TSV.")
    parser.add_argument("--taxa-matrix", type=Path, default=None, help="Taxa-trait matrix TSV.")
    parser.add_argument(
        "--column-metadata", type=Path, default=None, help="Taxa-trait matrix columns TSV."
    )
    parser.add_argument(
        "--body-site-rollups",
        type=Path,
        default=DEFAULT_ROLLUP_TSV,
        help="Grouped body-site v3 rollup mapping TSV.",
    )
    parser.add_argument(
        "--trait-list",
        type=Path,
        default=DEFAULT_TRAIT_LIST,
        help="Declared phenotype trait-list file.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Destination directory for figures, tables, README.md, and provenance.json.",
    )
    parser.add_argument(
        "--code-commit",
        type=str,
        default="unspecified",
        help="Git commit hash (+dirty when modified) recorded in provenance.json.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace an existing non-empty output directory.",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint."""
    args = parse_args(argv)
    inputs = resolve_inputs(args)
    build_anatomical_15site_synthesis(
        inputs=inputs,
        output_dir=Path(args.output_dir),
        code_commit=str(args.code_commit),
        overwrite=bool(args.overwrite),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
