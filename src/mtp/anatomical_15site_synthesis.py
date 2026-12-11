"""Generate the 15-site anatomical three-arm synthesis figure and Top-7 trait table (#2592).

Consumes a verified Tier 1+2 subject-control human case-control core run (or explicit profile,
ORA, experiment, and matrix tables, reported explicitly as unverified when no core run manifest
is supplied) under the ``facultative_union_v1`` trait-key policy. Produces:

* ``anatomy_15site_three_arm_synthesis.{png,svg,pdf}``: 7.2-inch journal-width two-panel
  anatomical locator and 15-region three-arm synthesis reporting equal-weight study-mean
  Delta-z (Arm A), study-level raw-share sign consistency on positive-total pairs (Arm C),
  and global upper-tail ORA enriched profile counts (Arm B, BH q <= 0.001, fold >= 1.5).
* ``anatomy_15site_three_arm_summary.tsv``: 15-region summary matching the figure rows.
* ``anatomy_top7_strong_dz_by_trait.tsv``: reduced Top-7 well-powered (n >= 12 studies)
  strong-shift anatomy-by-trait table ranked dynamically by max |study_dz|.
* ``anatomy_15site_all_traits_detail.tsv``: long 15 x 14 region-by-trait detail table with
  unrounded floating-point nominal t-test probabilities.
* ``README.md`` and ``provenance.json``: scope declaration, figure legibility metrics,
  regeneration command, and SHA-256 hashes of all inputs and outputs.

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
import os
import shutil
import sys
import tempfile
from collections.abc import Callable, Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from mtp.anatomical_15site_cooccurrence import (
    REGION_MAP,
    REGION_ORDER,
    REGION_OVERRIDES,
    WITHIN_PATIENT_CONTRAST,
    composition_counts,
    compute_tier12_ora_upper_global,
    release_ora_traits,
)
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
    "FIGURE_HEIGHT_IN",
    "FIGURE_WIDTH_IN",
    "OWNED_OUTPUT_FILES",
    "PNG_DPI",
    "REGION_SPECS",
    "REQUIRED_POLICY",
    "TOP_7_COUNT",
    "TOP_7_MIN_STUDIES",
    "UNVERIFIED_EXPLICIT_LABEL",
    "FigureLegibilityReport",
    "RegionRecord",
    "RegionTraitStats",
    "SynthesisInputs",
    "build_anatomical_15site_synthesis",
    "classify_oxygen_row2",
    "compute_arm_a_and_c",
    "compute_ora_upper_global",
    "inspect_synthesis_figure_legibility",
    "main",
    "map_anatomical_region",
    "parse_args",
    "resolve_inputs",
    "select_top_regions",
]

REQUIRED_POLICY: TraitKeyPolicy = "facultative_union_v1"
RELEASE_CONTRAST_POPULATION = "disease_vs_healthy_tier1_2_subject_controls"
RELEASE_DIRECTION_BASIS = "disease_vs_comparison"
RELEASE_STRAIN_ROLLUP = "phenotype"
UNVERIFIED_EXPLICIT_LABEL = "unverified_explicit_inputs"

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

OWNED_OUTPUT_FILES: tuple[str, ...] = (
    "anatomy_15site_three_arm_synthesis.png",
    "anatomy_15site_three_arm_synthesis.svg",
    "anatomy_15site_three_arm_synthesis.pdf",
    "anatomy_15site_three_arm_summary.tsv",
    "anatomy_top7_strong_dz_by_trait.tsv",
    "anatomy_15site_all_traits_detail.tsv",
    "README.md",
    "provenance.json",
)

AEROBIC_TRAIT_ID = "METPO:1000602"
FACULTATIVE_TRAIT_ID = "METPO:1000608"
OBLIGATE_ANAEROBE_ID = "METPO:1000607"

FIGURE_WIDTH_IN = 7.2
FIGURE_HEIGHT_IN = 9.6
PNG_DPI = 300
ORA_Q_THRESHOLD = 0.001
ORA_MIN_FOLD = 1.5
LOW_SUPPORT_STUDY_CUTOFF = 10
MIN_SCORED_STUDIES_PRIMARY = 2
TOP_7_MIN_STUDIES = 12
TOP_7_COUNT = 7
ZERO_TOLERANCE = 1e-12
STAR_SUFFIX = "\u2605"

SYSTEM_COLORS: dict[str, tuple[str, str]] = {
    "Gastrointestinal": ("#c2410c", "#fed7aa"),
    "Oral & dental": ("#0284c7", "#bae6fd"),
    "Airway & respiratory": ("#16a34a", "#bbf7d0"),
    "Urogenital & reproductive": ("#7c3aed", "#ddd6fe"),
    "Ocular & cutaneous": ("#ca8a04", "#fef08a"),
    "Systemic & multi-site": ("#475569", "#cbd5e1"),
}

# Region -> (organ_system, (homunculus_x, homunculus_y), (badge_x, badge_y))
# Coordinates live in Panel A's local [0.0, 2.38] x [0.0, 2.15] inch box.
REGION_LOCATOR_SPECS: dict[str, tuple[str, tuple[float, float], tuple[float, float]]] = {
    "Saliva": ("Oral & dental", (1.28, 1.88), (1.84, 2.02)),
    "Ocular surface & conjunctiva": ("Ocular & cutaneous", (1.10, 1.95), (0.48, 2.03)),
    "Upper airway, nasal & pharynx": ("Airway & respiratory", (1.17, 1.84), (0.48, 1.84)),
    "Oral mucosa & tongue": ("Oral & dental", (1.24, 1.75), (1.84, 1.82)),
    "Dental plaque & gingiva": ("Oral & dental", (1.11, 1.74), (0.48, 1.65)),
    "Lower airway, bronchus & lung": ("Airway & respiratory", (1.28, 1.44), (1.84, 1.56)),
    "Breast & human milk": ("Urogenital & reproductive", (1.06, 1.38), (0.48, 1.42)),
    "Stomach & esophagus": ("Gastrointestinal", (1.24, 1.21), (1.84, 1.32)),
    "Skin": ("Ocular & cutaneous", (1.50, 1.06), (1.92, 1.08)),
    "Intestinal & colorectal mucosa": ("Gastrointestinal", (1.10, 1.03), (0.48, 1.15)),
    "Feces (stool)": ("Gastrointestinal", (1.19, 0.84), (1.84, 0.84)),
    "Uterine cervix & uterus": ("Urogenital & reproductive", (1.28, 0.67), (1.84, 0.62)),
    "Urinary tract": ("Urogenital & reproductive", (1.07, 0.64), (0.48, 0.72)),
    "Vagina & reproductive tract": ("Urogenital & reproductive", (1.18, 0.52), (1.84, 0.38)),
    "Blood, neonatal & multi-site": ("Systemic & multi-site", (0.46, 0.25), (0.86, 0.25)),
}

REGION_SPECS: dict[str, tuple[str, tuple[float, float]]] = {
    reg: (sys_name, anchor) for reg, (sys_name, anchor, _) in REGION_LOCATOR_SPECS.items()
}

OVERRIDE_RAW_SITES: frozenset[str] = frozenset(raw for raw, _ in REGION_OVERRIDES.values())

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

FIGURE_TRAIT_LABELS: dict[str, str] = {
    "METPO:1000608": "Facultative (aer./anaer.)",
    "METPO:1000602": "Aerobic",
    "METPO:1000603": "Anaerobic",
    "METPO:1000607": "Obligately anaerobic",
    "METPO:2000103|GO:0030245": "Cellulose catab.",
    "METPO:2000103|GO:0045493": "Xylan catab.",
    "METPO:1000845": "Acetogenesis",
    "METPO:2000103|pathways:arsenate_reduction": "Arsenate red.\u2020",
    "METPO:2000103|GO:0046274": "Lignin catab.\u2020",
    "METPO:2000103|pathways:thiosulfate_oxidation": "Thiosulfate oxid.",
    "METPO:1000447": "High temp. opt.",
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
    """Resolved input file paths and cohort verification metadata."""

    profiles: Path
    ora_profiles: Path
    experiments: Path
    taxa_matrix: Path
    column_metadata: Path
    body_site_rollups: Path
    trait_list: Path
    core_manifest: Path | None = None
    core_run_id: str | None = None
    verification_mode: str = UNVERIFIED_EXPLICIT_LABEL
    contrast_population: str = UNVERIFIED_EXPLICIT_LABEL
    direction_basis: str = UNVERIFIED_EXPLICIT_LABEL
    strain_rollup: str = UNVERIFIED_EXPLICIT_LABEL


@dataclass(frozen=True)
class RegionTraitStats:
    """Per-region, per-trait three-arm summary quantities."""

    trait_id: str
    display_label: str
    figure_label: str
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

    @property
    def arm_c_tied(self) -> bool:
        """True when scorable raw-share study votes split 50/50."""
        return self.noel_active > 0 and (2 * self.noel_up == self.noel_active)

    @property
    def strict_3arm_inc(self) -> bool:
        """True only when all 3 arms strictly support an increase (>=2 scorable studies)."""
        return (
            self.study_dz > 0.0
            and self.noel_active >= MIN_SCORED_STUDIES_PRIMARY
            and (2 * self.noel_up > self.noel_active)
            and self.ora_inc > self.ora_dec
        )

    @property
    def strict_3arm_dec(self) -> bool:
        """True only when all 3 arms strictly support a decrease (>=2 scorable studies)."""
        return (
            self.study_dz < 0.0
            and self.noel_active >= MIN_SCORED_STUDIES_PRIMARY
            and (2 * self.noel_up < self.noel_active)
            and self.ora_dec > self.ora_inc
        )

    def concordance_label(self, direction: str) -> str:
        """Describe directional agreement across Arms A, C, and B without conflating ties."""
        ora_agrees = (
            self.ora_inc > self.ora_dec if direction == "inc" else self.ora_dec > self.ora_inc
        )
        if self.noel_active < MIN_SCORED_STUDIES_PRIMARY:
            return (
                f"low-n ({self.noel_up}/{self.noel_active}; A+B)"
                if ora_agrees
                else f"low-n ({self.noel_up}/{self.noel_active}; A)"
            )
        if self.arm_c_tied:
            return "2/3 (A+B; C tied)" if ora_agrees else "1/3 (A; C tied)"
        if (direction == "inc" and self.strict_3arm_inc) or (
            direction == "dec" and self.strict_3arm_dec
        ):
            return "\u2605 (3/3)"
        return "2/3 (A+C)"


@dataclass(frozen=True)
class RegionRecord:
    """All summary and per-trait statistics for one anatomical region."""

    region_index: int
    region: str
    organ_system: str
    anchor_x: float
    anchor_y: float
    badge_x: float
    badge_y: float
    radius: float
    pairs: int
    profiles: int
    studies: int
    diseases: int
    low_support: bool
    oxygen_badge: str
    fac_vs_obl_quadrant: str
    fac_study_dz: float
    obl_study_dz: float
    oxygen_kind: str
    max_abs_study_dz: float
    top_inc: tuple[RegionTraitStats, ...]
    top_dec: tuple[RegionTraitStats, ...]
    traits: dict[str, RegionTraitStats]


@dataclass(frozen=True)
class FigureLegibilityReport:
    """Measured print-width typography, stroke, and collision diagnostics."""

    width_in: float
    height_in: float
    min_font_pt: float
    max_font_pt: float
    min_stroke_pt: float
    text_count: int
    text_overlap_count: int
    text_line_crossing_count: int
    out_of_bounds_count: int = 0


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


def map_anatomical_region(
    raw_body_site: str,
    raw_to_v3: dict[str, str] | None = None,
    *,
    study_id: str | None = None,
    experiment_id: str | None = None,
) -> str:
    """Map an unmodified BugSigDB ``body_site`` string onto the 15 release regions.

    Validates the exact literal ``"Feces"`` spelling before any whitespace trimming
    (#1093, #1157, #2759) and applies the six source-verified experiment overrides and
    canonical ``REGION_MAP`` crosswalk from ``mtp.anatomical_15site_cooccurrence`` (#2713, #2752).
    """
    if not isinstance(raw_body_site, str) or raw_body_site == "" or raw_body_site.strip() == "":
        raise ValueError("Blank body_site is not permitted in 15-site anatomical synthesis")
    if raw_body_site == "Feces":
        if study_id is not None and experiment_id is not None:
            key = (study_id, experiment_id)
            if key in REGION_OVERRIDES and REGION_OVERRIDES[key][0] != "Feces":
                expected_site = REGION_OVERRIDES[key][0]
                raise ValueError(
                    f"Source body site changed for {key}: expected {expected_site!r}, got 'Feces'"
                )
        return "Feces (stool)"
    trimmed = raw_body_site.strip()
    if trimmed.lower() == "feces":
        raise ValueError(f"Non-canonical stool spelling refused (#1093, #1157): {raw_body_site!r}")
    if raw_body_site != trimmed:
        raise ValueError(
            f"Leading or trailing whitespace in body_site refused (#2759): {raw_body_site!r}"
        )
    tokens = [tok.strip() for tok in raw_body_site.split(",")]
    if any(tok.lower() == "feces" and tok != "Feces" for tok in tokens):
        raise ValueError(
            f"Non-canonical stool spelling in compound body_site refused (#1157): {raw_body_site!r}"
        )

    if study_id is not None and experiment_id is not None:
        key = (study_id, experiment_id)
        if key in REGION_OVERRIDES:
            expected_raw, target_region = REGION_OVERRIDES[key]
            if raw_body_site != expected_raw:
                raise ValueError(
                    f"Source body site changed for {key}: "
                    f"expected {expected_raw!r}, got {raw_body_site!r}"
                )
            return target_region

    if raw_body_site in OVERRIDE_RAW_SITES:
        raise ValueError(
            f"Unmapped or experiment-specific body_site requires source override (#2713, #2752): "
            f"{raw_body_site!r} (study_id={study_id!r}, experiment_id={experiment_id!r})"
        )
    if raw_body_site in REGION_MAP:
        return REGION_MAP[raw_body_site]

    if "," in raw_body_site and "Feces" in tokens:
        return "Blood, neonatal & multi-site"
    if raw_to_v3 is None or raw_body_site not in raw_to_v3:
        raise ValueError(f"Unmapped body_site absent from release crosswalk: {raw_body_site!r}")

    v3 = raw_to_v3[raw_body_site]
    lower = raw_body_site.lower()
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
    if v3 in ("Lower GI tract", "Intestinal / GI mucosa") or raw_body_site == "Rectal lumen":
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
    """Compute paired composition z-score contrasts (Arm A) and raw-share contrasts (Arm C).

    Arm C excludes complete experiment pairs whenever either side's retained total is zero
    by setting zero-total profile shares to ``NaN`` (``methods/three_arm_statistics.md``).
    """
    required_keys = {"study_id", "experiment_id", "inc_dec"}
    if not required_keys <= set(profiles_df.columns):
        raise ValueError(f"Profiles table missing required columns: {required_keys}")
    if not profiles_df.columns.is_unique:
        raise ValueError("Profiles table column names must be unique")
    for key in ("study_id", "experiment_id"):
        vals = profiles_df[key].astype("string").str.strip()
        if vals.isna().any() or vals.eq("").any():
            raise ValueError(f"Missing {key} in profiles table")
    directions = set(profiles_df["inc_dec"].astype(str))
    if not directions <= {"inc", "dec"}:
        raise ValueError(f"Unexpected inc_dec values in profiles table: {sorted(directions)}")
    if profiles_df.duplicated(subset=["study_id", "experiment_id", "inc_dec"]).any():
        raise ValueError("Duplicate (study_id, experiment_id, inc_dec) rows in profiles table")

    cols = list(trait_cols)
    mat = composition_counts(profiles_df, cols)

    totals = mat.sum(axis=1, keepdims=True)
    shares = np.divide(mat, totals, out=np.full_like(mat, np.nan), where=totals > 0.0)
    fracs_zero = np.divide(mat, totals, out=np.zeros_like(mat), where=totals > 0.0)

    log_mat = np.log1p(1000.0 * fracs_zero)
    means = log_mat.mean(axis=0, keepdims=True)
    stds = log_mat.std(axis=0, ddof=0, keepdims=True)
    z_mat = np.divide(
        log_mat - means,
        stds,
        out=np.zeros_like(log_mat),
        where=stds > ZERO_TOLERANCE,
    )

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
    """Compute global upper-tail ORA significance using the shared validated contract (#2758)."""
    return compute_tier12_ora_upper_global(ora_df, taxa_matrix_df, trait_cols)


def classify_oxygen_row2(
    n_studies: int,
    dz_pairs: pd.DataFrame,
    dz_studies: pd.DataFrame,
) -> tuple[str, str, str]:
    """Classify regional oxygen pattern strictly from METPO:1000608 vs METPO:1000607 (#2755).

    Pair-level discordant quadrants count pairs with ``(Fac > 0, Obl < 0)`` versus
    ``(Fac < 0, Obl > 0)``. Regional study-mean badges require opposite study-mean signs
    for both ``Fac ↑ / Obl ↓`` and ``Obl ↑ / Fac ↓ (Inverts)``; positive means on both
    traits are labeled ``Co-increased (+)`` rather than an inversion.
    """
    x_vec = dz_pairs[FACULTATIVE_TRAIT_ID]
    y_vec = dz_pairs[OBLIGATE_ANAEROBE_ID]
    q_fac_up = int(((x_vec > 0.0) & (y_vec < 0.0)).sum())
    q_obl_up = int(((x_vec < 0.0) & (y_vec > 0.0)).sum())
    fac_st = float(dz_studies[FACULTATIVE_TRAIT_ID].mean()) if n_studies > 0 else 0.0
    obl_st = float(dz_studies[OBLIGATE_ANAEROBE_ID].mean()) if n_studies > 0 else 0.0
    quad_str = f"{q_fac_up}:{q_obl_up}"

    if n_studies < LOW_SUPPORT_STUDY_CUTOFF:
        return ("Exploratory (<10s)", quad_str, "low")
    if fac_st >= 0.20 and obl_st <= -0.20 and q_fac_up > q_obl_up:
        return ("Fac \u2191 / Obl \u2193", quad_str, "fac_up")
    if obl_st >= 0.20 and fac_st < 0.0 and q_obl_up > q_fac_up:
        return ("Obl \u2191 / Fac \u2193 (Inv)", quad_str, "ana_up")
    if fac_st <= -0.20 and obl_st <= 0.0:
        return ("Fac \u2193 (Obl \u2264 0)", quad_str, "fac_dn")
    if fac_st > 0.0 and obl_st >= 0.20:
        return ("Co-inc. (both +)", quad_str, "co_up")
    return ("Mixed / Neutral", quad_str, "mixed")


def select_top_regions(
    records: Sequence[RegionRecord],
    *,
    min_studies: int = TOP_7_MIN_STUDIES,
    top_k: int = TOP_7_COUNT,
) -> list[RegionRecord]:
    """Select regions with ``studies >= min_studies`` ranked by ``max |study_dz|`` (#2753)."""
    if min_studies < 1 or top_k < 1:
        raise ValueError("min_studies and top_k must be positive integers")
    eligible = [rec for rec in records if rec.studies >= min_studies]
    eligible.sort(
        key=lambda rec: (-rec.max_abs_study_dz, -rec.studies, -rec.pairs, rec.region),
    )
    return eligible[:top_k]


def _scaled_bubble_radius_in(count: int, max_count: int) -> float:
    max_r = 0.105
    min_area_frac = 0.095
    share = min(max(float(count) / float(max_count), 0.0), 1.0)
    area_frac = min_area_frac + (1.0 - min_area_frac) * math.sqrt(share)
    return max_r * math.sqrt(area_frac)


def _verify_union_column_metadata(
    columns_df: pd.DataFrame,
    column_metadata_path: Path,
    candidate_ids: Sequence[str],
) -> tuple[list[str], dict[str, str]]:
    if not {"column_id", "object_name"} <= set(columns_df.columns):
        raise ValueError("Column metadata must contain column_id and object_name")
    if columns_df["column_id"].duplicated().any():
        raise ValueError("Duplicate column_id entries in column metadata")
    dedup = columns_df.set_index("column_id")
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
    if not retained:
        raise ValueError("No retained non-MediaDive trait columns found in column metadata")
    missing = [tid for tid in candidate_ids if tid not in dedup.index]
    if missing:
        raise ValueError(f"Declared candidate traits missing from column metadata: {missing}")

    official_labels: dict[str, str] = {}
    name_series = dedup["object_name"].astype(str)
    for tid in candidate_ids:
        raw_name = str(name_series.loc[tid]).strip()
        official_labels[tid] = display_trait_label(tid, raw_name, member_map.get(tid))
    return retained, official_labels


def _reconcile_retained_traits(
    retained_traits: Sequence[str],
    profiles_df: pd.DataFrame,
    ora_df: pd.DataFrame,
    taxa_matrix_df: pd.DataFrame,
    *,
    require_release_342: bool,
) -> list[str]:
    """Ensure identical non-MediaDive trait columns across profiles, ORA, and background (#2758)."""
    expected = list(retained_traits)
    expected_set = set(expected)
    prof_non_meta = [
        str(col)
        for col in profiles_df.columns
        if str(col) not in {"study_id", "experiment_id", "inc_dec"}
        and MEDIADIVE_MARKER not in str(col).lower()
    ]
    if set(prof_non_meta) != expected_set:
        missing = sorted(expected_set - set(prof_non_meta))[:5]
        extra = sorted(set(prof_non_meta) - expected_set)[:5]
        raise ValueError(
            f"Count profiles retained traits disagree with column metadata: "
            f"missing={missing}, extra={extra}"
        )
    if require_release_342:
        return release_ora_traits(
            expected, ora_df.columns.tolist(), taxa_matrix_df.columns.tolist()
        )
    ora_non_meta = [
        str(col)
        for col in ora_df.columns
        if str(col) not in {"study_id", "experiment_id", "inc_dec", "taxa_count"}
        and MEDIADIVE_MARKER not in str(col).lower()
    ]
    ttm_non_meta = [
        str(col)
        for col in taxa_matrix_df.columns
        if str(col) not in {"taxon_id", "taxon_name", "taxonomic_rank"}
        and MEDIADIVE_MARKER not in str(col).lower()
    ]
    if set(ora_non_meta) != expected_set:
        raise ValueError("ORA profiles retained traits disagree with column metadata")
    if set(ttm_non_meta) != expected_set:
        raise ValueError("Taxa background matrix retained traits disagree with column metadata")
    return ora_non_meta


def _select_directional_candidates(
    candidate_ids: Sequence[str],
    t_map: dict[str, RegionTraitStats],
    *,
    direction: str,
) -> tuple[RegionTraitStats, ...]:
    """Select up to 2 traits prioritizing >=2 scorable studies and strict majority (#2754)."""
    if direction == "inc":
        strict_pool = [
            t_map[tid]
            for tid in candidate_ids
            if t_map[tid].study_dz > 0.0
            and t_map[tid].noel_active >= MIN_SCORED_STUDIES_PRIMARY
            and (2 * t_map[tid].noel_up > t_map[tid].noel_active)
        ]
        tied_pool = [
            t_map[tid]
            for tid in candidate_ids
            if t_map[tid].study_dz > 0.0
            and t_map[tid].noel_active >= MIN_SCORED_STUDIES_PRIMARY
            and (2 * t_map[tid].noel_up >= t_map[tid].noel_active)
        ]
        low_n_pool = [
            t_map[tid]
            for tid in candidate_ids
            if t_map[tid].study_dz > 0.0
            and t_map[tid].noel_active >= 1
            and (2 * t_map[tid].noel_up >= t_map[tid].noel_active)
        ]
        pool = (
            tied_pool
            if len(tied_pool) >= 2
            else (strict_pool if len(strict_pool) >= 2 else low_n_pool)
        )
        pool.sort(key=lambda item: item.study_dz, reverse=True)
        return tuple(pool[:2])

    strict_dec = [
        t_map[tid]
        for tid in candidate_ids
        if t_map[tid].study_dz < 0.0
        and t_map[tid].noel_active >= MIN_SCORED_STUDIES_PRIMARY
        and (2 * t_map[tid].noel_up < t_map[tid].noel_active)
    ]
    tied_dec = [
        t_map[tid]
        for tid in candidate_ids
        if t_map[tid].study_dz < 0.0
        and t_map[tid].noel_active >= MIN_SCORED_STUDIES_PRIMARY
        and (2 * t_map[tid].noel_up <= t_map[tid].noel_active)
    ]
    low_n_dec = [
        t_map[tid]
        for tid in candidate_ids
        if t_map[tid].study_dz < 0.0
        and t_map[tid].noel_active >= 1
        and (2 * t_map[tid].noel_up <= t_map[tid].noel_active)
    ]
    pool_dec = (
        tied_dec if len(tied_dec) >= 2 else (strict_dec if len(strict_dec) >= 2 else low_n_dec)
    )
    pool_dec.sort(key=lambda item: item.study_dz)
    return tuple(pool_dec[:2])


def _compute_region_records(
    profiles_df: pd.DataFrame,
    ora_df: pd.DataFrame,
    experiments_df: pd.DataFrame,
    taxa_matrix_df: pd.DataFrame,
    columns_df: pd.DataFrame,
    column_metadata_path: Path,
    rollup_df: pd.DataFrame,
    declared_list: DeclaredTraitList,
    *,
    exclude_within_patient: bool = False,
    require_release_342: bool = False,
) -> tuple[list[RegionRecord], list[str], dict[str, int]]:
    candidate_ids = [*declared_list.trait_ids]
    if AEROBIC_TRAIT_ID not in candidate_ids:
        candidate_ids.append(AEROBIC_TRAIT_ID)

    retained_traits, official_labels = _verify_union_column_metadata(
        columns_df, column_metadata_path, candidate_ids
    )
    ora_trait_cols = _reconcile_retained_traits(
        retained_traits,
        profiles_df,
        ora_df,
        taxa_matrix_df,
        require_release_342=require_release_342,
    )

    if exclude_within_patient:
        wp_study, wp_exp = WITHIN_PATIENT_CONTRAST
        profiles_df = profiles_df.loc[
            ~((profiles_df["study_id"] == wp_study) & (profiles_df["experiment_id"] == wp_exp))
        ].reset_index(drop=True)
        ora_df = ora_df.loc[
            ~((ora_df["study_id"] == wp_study) & (ora_df["experiment_id"] == wp_exp))
        ].reset_index(drop=True)
        experiments_df = experiments_df.loc[
            ~(
                (experiments_df["study_id"] == wp_study)
                & (experiments_df["experiment_id"] == wp_exp)
            )
        ].reset_index(drop=True)

    raw_to_v3 = dict(
        zip(
            rollup_df["raw_body_site"].astype(str),
            rollup_df["body_site_group"].astype(str),
            strict=True,
        )
    )

    pair_dz, pair_dshare = compute_arm_a_and_c(profiles_df, retained_traits)
    ora_sig = compute_ora_upper_global(ora_df, taxa_matrix_df, ora_trait_cols)
    ora_inc = ora_sig.loc[ora_sig["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[
        retained_traits
    ]
    ora_dec = ora_sig.loc[ora_sig["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[
        retained_traits
    ]
    if set(ora_inc.index) != set(pair_dz.index) or set(ora_dec.index) != set(pair_dz.index):
        raise ValueError("ORA profile keys do not match count profile experiment pairs")

    exp_cols = ["study_id", "experiment_id", "condition", "body_site"]
    if not set(exp_cols) <= set(experiments_df.columns):
        raise ValueError(f"Experiments metadata missing required columns: {set(exp_cols)}")
    if experiments_df.duplicated(subset=["study_id", "experiment_id"]).any():
        raise ValueError("Duplicate (study_id, experiment_id) rows in experiments metadata")
    exp_indexed = experiments_df[exp_cols].set_index(["study_id", "experiment_id"])
    missing_exp = [key for key in pair_dz.index if key not in exp_indexed.index]
    if missing_exp:
        raise ValueError(f"Experiments metadata missing {len(missing_exp)} paired experiments")
    meta = exp_indexed.loc[pair_dz.index].copy()
    if (meta["condition"].astype(str).str.strip() == "").any():
        raise ValueError("Blank condition label in experiments metadata")
    meta["region"] = [
        map_anatomical_region(
            str(bs),
            raw_to_v3,
            study_id=str(sid),
            experiment_id=str(eid),
        )
        for (sid, eid), bs in zip(meta.index, meta["body_site"], strict=True)
    ]

    ordered_regions = [reg for reg, _ in REGION_ORDER]
    max_prof = max((2 * int((meta["region"] == reg).sum()) for reg in ordered_regions), default=1)
    max_prof = max(max_prof, 1)

    records: list[RegionRecord] = []
    for r_idx, reg in enumerate(ordered_regions, start=1):
        org_sys, (ax, ay), (bx, by) = REGION_LOCATOR_SPECS[reg]
        sub_meta = meta.loc[meta["region"] == reg]
        idx = sub_meta.index
        dz_p = pair_dz.loc[idx]
        dz_s = dz_p.groupby(level="study_id").mean()
        dsh_s = pair_dshare.loc[idx].groupby(level="study_id").mean()

        n_pairs = len(idx)
        n_studies = len(dz_s)
        n_diseases = int(sub_meta["condition"].nunique())
        oxy_badge, quad_str, oxy_kind = classify_oxygen_row2(n_studies, dz_p, dz_s)
        fac_st = float(dz_s[FACULTATIVE_TRAIT_ID].mean()) if n_studies > 0 else 0.0
        obl_st = float(dz_s[OBLIGATE_ANAEROBE_ID].mean()) if n_studies > 0 else 0.0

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
                figure_label=FIGURE_TRAIT_LABELS.get(tid, official_labels[tid]),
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

        top_inc = _select_directional_candidates(candidate_ids, t_map, direction="inc")
        top_dec = _select_directional_candidates(candidate_ids, t_map, direction="dec")
        max_abs_dz = max((abs(ts.study_dz) for ts in t_map.values()), default=0.0)

        records.append(
            RegionRecord(
                region_index=r_idx,
                region=reg,
                organ_system=org_sys,
                anchor_x=ax,
                anchor_y=ay,
                badge_x=bx,
                badge_y=by,
                radius=_scaled_bubble_radius_in(2 * n_pairs, max_prof),
                pairs=n_pairs,
                profiles=2 * n_pairs,
                studies=n_studies,
                diseases=n_diseases,
                low_support=n_studies < LOW_SUPPORT_STUDY_CUTOFF,
                oxygen_badge=oxy_badge,
                fac_vs_obl_quadrant=quad_str,
                fac_study_dz=fac_st,
                obl_study_dz=obl_st,
                oxygen_kind=oxy_kind,
                max_abs_study_dz=max_abs_dz,
                top_inc=top_inc,
                top_dec=top_dec,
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


def _segment_intersects_bbox(
    p1: tuple[float, float],
    p2: tuple[float, float],
    x0: float,
    y0: float,
    x1: float,
    y1: float,
) -> bool:
    """True when segment p1->p2 intersects interior of box [x0, x1] x [y0, y1]."""
    if max(p1[0], p2[0]) <= x0 or min(p1[0], p2[0]) >= x1:
        return False
    if max(p1[1], p2[1]) <= y0 or min(p1[1], p2[1]) >= y1:
        return False
    dx = p2[0] - p1[0]
    dy = p2[1] - p1[1]
    t0, t1 = 0.0, 1.0
    for p_val, q_val in (
        (-dx, p1[0] - x0),
        (dx, x1 - p1[0]),
        (-dy, p1[1] - y0),
        (dy, y1 - p1[1]),
    ):
        if abs(p_val) < 1e-12:
            if q_val <= 0.0:
                return False
        else:
            r = q_val / p_val
            if p_val < 0.0:
                if r > t1:
                    return False
                if r > t0:
                    t0 = r
            else:
                if r < t0:
                    return False
                if r < t1:
                    t1 = r
    return t0 < t1


def inspect_synthesis_figure_legibility(fig: Any) -> FigureLegibilityReport:
    """Measure font sizes, stroke weights, bounds, overlaps, and crossings (#2761)."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.text import Text

    canvas: Any = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    width_in, height_in = (float(v) for v in fig.get_size_inches())
    dpi = float(fig.dpi)
    max_x_px = width_in * dpi
    max_y_px = height_in * dpi

    texts: list[tuple[str, float, tuple[float, float, float, float]]] = []
    out_of_bounds = 0
    for artist in fig.findobj(Text):
        if not artist.get_visible():
            continue
        content = artist.get_text().strip()
        if not content:
            continue
        fsize = float(artist.get_fontsize())
        bb = artist.get_window_extent(renderer=renderer)
        if bb.x0 < 3.0 or bb.y0 < 3.0 or bb.x1 > max_x_px - 3.0 or bb.y1 > max_y_px - 3.0:
            out_of_bounds += 1
        # Shrink 0.75 px inward to ignore harmless ascender/descender cell padding touches
        texts.append((content, fsize, (bb.x0 + 0.75, bb.y0 + 0.75, bb.x1 - 0.75, bb.y1 - 0.75)))

    stroke_weights: list[float] = []
    segments_px: list[tuple[tuple[float, float], tuple[float, float]]] = []
    for line in fig.findobj(Line2D):
        if not line.get_visible():
            continue
        lw = float(line.get_linewidth())
        if lw <= 0.0 or line.get_linestyle() in ("None", "none", ""):
            continue
        stroke_weights.append(lw)
        xy = line.get_xydata()
        pts = line.get_transform().transform(xy)
        for k_i in range(len(pts) - 1):
            p_a = (float(pts[k_i][0]), float(pts[k_i][1]))
            p_b = (float(pts[k_i + 1][0]), float(pts[k_i + 1][1]))
            if math.dist(p_a, p_b) > 0.5:
                segments_px.append((p_a, p_b))

    for patch in fig.findobj(Patch):
        if not patch.get_visible():
            continue
        lw = float(patch.get_linewidth())
        ec = patch.get_edgecolor()
        has_edge = lw > 0.0 and (
            (isinstance(ec, tuple) and len(ec) == 4 and ec[3] > 0.0)
            or (isinstance(ec, str) and ec.lower() != "none")
        )
        if has_edge:
            stroke_weights.append(lw)

    overlap_count = 0
    for i_idx in range(len(texts)):
        _, _, (ax0, ay0, ax1, ay1) = texts[i_idx]
        for j_idx in range(i_idx + 1, len(texts)):
            _, _, (bx0, by0, bx1, by1) = texts[j_idx]
            if ax0 < bx1 and ax1 > bx0 and ay0 < by1 and ay1 > by0:
                overlap_count += 1

    crossing_count = 0
    px_pad = max(0.5, 0.006 * dpi)
    for _, _, (tx0, ty0, tx1, ty1) in texts:
        inner_x0, inner_y0 = tx0 + px_pad, ty0 + px_pad
        inner_x1, inner_y1 = tx1 - px_pad, ty1 - px_pad
        if inner_x1 <= inner_x0 or inner_y1 <= inner_y0:
            continue
        for seg_a, seg_b in segments_px:
            if _segment_intersects_bbox(seg_a, seg_b, inner_x0, inner_y0, inner_x1, inner_y1):
                crossing_count += 1

    font_sizes = [fs for _, fs, _ in texts]
    return FigureLegibilityReport(
        width_in=round(width_in, 4),
        height_in=round(height_in, 4),
        min_font_pt=round(min(font_sizes), 2) if font_sizes else 0.0,
        max_font_pt=round(max(font_sizes), 2) if font_sizes else 0.0,
        min_stroke_pt=round(min(stroke_weights), 2) if stroke_weights else 0.0,
        text_count=len(texts),
        text_overlap_count=overlap_count,
        text_line_crossing_count=crossing_count,
        out_of_bounds_count=out_of_bounds,
    )


def _format_trait_item(ts: RegionTraitStats, direction: str) -> str:
    star = STAR_SUFFIX if (ts.strict_3arm_inc if direction == "inc" else ts.strict_3arm_dec) else ""
    suffix = ""
    if ts.noel_active < MIN_SCORED_STUDIES_PRIMARY:
        suffix = " [n<2]"
    elif ts.arm_c_tied:
        suffix = " [=]"
    return f"{ts.figure_label}{star}{suffix}"


def _build_synthesis_figure(
    records: Sequence[RegionRecord],
    top7_regions: set[str],
    totals: dict[str, int],
    inputs: SynthesisInputs,
    *,
    exclude_within_patient: bool = False,
) -> Any:
    """Build native 7.2 x 9.6 in journal-width two-panel anatomical synthesis figure (#2761)."""
    import matplotlib
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Polygon, Rectangle
    from matplotlib.typing import RcKeyType

    style: dict[RcKeyType, Any] = {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "mtp-anatomical-15site-v2",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    }

    def rounded_poly(
        x: float,
        y: float,
        w: float,
        h: float,
        r: float,
        *,
        facecolor: str,
        edgecolor: str = "none",
        lw: float = 0.0,
        zorder: float = 1.0,
        n_arc: int = 20,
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
        return Polygon(
            pts,
            closed=True,
            facecolor=facecolor,
            edgecolor=edgecolor,
            linewidth=lw,
            zorder=zorder,
        )

    with matplotlib.rc_context(style):
        fig = Figure(figsize=(FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN), dpi=PNG_DPI)
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
        ax.set_xlim(0.0, FIGURE_WIDTH_IN)
        ax.set_ylim(0.0, FIGURE_HEIGHT_IN)
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")

        # --- Panel A (y = 7.36 .. 9.52 in): Anatomical Locator + Scope & Method Key ---
        loc_x0, loc_y0 = 0.08, 7.36
        # Draw clean anatomical silhouette centered at x = loc_x0 + 1.18 = 1.26 in
        sil_cx = loc_x0 + 1.18
        body_parts: tuple[tuple[str, float, float, float, float, float], ...] = (
            ("ellipse", sil_cx - 0.16, loc_y0 + 1.66, 0.32, 0.38, 0.16),
            ("rect", sil_cx - 0.07, loc_y0 + 1.52, 0.14, 0.18, 0.04),
            ("rect", sil_cx - 0.40, loc_y0 + 1.36, 0.80, 0.20, 0.10),
            ("rect", sil_cx - 0.27, loc_y0 + 0.84, 0.54, 0.68, 0.08),
            ("rect", sil_cx - 0.25, loc_y0 + 0.42, 0.50, 0.52, 0.08),
            ("rect", sil_cx - 0.41, loc_y0 + 0.56, 0.13, 0.96, 0.065),
            ("rect", sil_cx + 0.28, loc_y0 + 0.56, 0.13, 0.96, 0.065),
            ("rect", sil_cx - 0.22, loc_y0 + 0.03, 0.18, 0.48, 0.08),
            ("rect", sil_cx + 0.04, loc_y0 + 0.03, 0.18, 0.48, 0.08),
        )
        for kind, px, py, pw, ph, pr in body_parts:
            if kind == "ellipse":
                ax.add_patch(
                    Ellipse(
                        (px + 0.5 * pw, py + 0.5 * ph),
                        pw,
                        ph,
                        facecolor="#EAE4D3",
                        edgecolor="#8C8275",
                        linewidth=0.75,
                        zorder=1.2,
                    )
                )
            else:
                ax.add_patch(
                    rounded_poly(
                        px,
                        py,
                        pw,
                        ph,
                        pr,
                        facecolor="#EAE4D3",
                        edgecolor="#8C8275",
                        lw=0.65,
                        zorder=1.1,
                    )
                )

        # Systemic / multi-site box in bottom-left of locator
        ax.add_patch(
            FancyBboxPatch(
                (loc_x0 + 0.14, loc_y0 + 0.06),
                0.86,
                0.34,
                boxstyle="round,pad=0.01,rounding_size=0.04",
                facecolor="#f8fafc",
                edgecolor="#64748b",
                linestyle="--",
                linewidth=0.65,
                zorder=1.3,
            )
        )
        ax.text(
            loc_x0 + 0.57,
            loc_y0 + 0.12,
            "Systemic",
            ha="center",
            va="center",
            fontsize=6.1,
            color="#475569",
            zorder=2.0,
        )

        # Locator markers and numbered callout pills 1..15
        for rec in records:
            solid_col, _ = SYSTEM_COLORS[rec.organ_system]
            mx = loc_x0 + rec.anchor_x
            my = loc_y0 + rec.anchor_y
            bx = loc_x0 + rec.badge_x
            by = loc_y0 + rec.badge_y
            rad = max(0.036, min(rec.radius, 0.088))

            ax.add_patch(
                Circle(
                    (mx, my),
                    rad,
                    facecolor=solid_col,
                    edgecolor="#0f172a",
                    linewidth=0.65,
                    alpha=0.92,
                    zorder=3.2,
                )
            )
            pill_r = 0.078
            dist = math.dist((mx, my), (bx, by))
            if dist > rad + pill_r + 0.01:
                sx = mx + (rad + 0.008) * (bx - mx) / dist
                sy = my + (rad + 0.008) * (by - my) / dist
                ex = bx - (pill_r + 0.008) * (bx - mx) / dist
                ey = by - (pill_r + 0.008) * (by - my) / dist
                ax.plot(
                    [sx, ex],
                    [sy, ey],
                    color="#64748b",
                    linewidth=0.65,
                    zorder=2.5,
                )
            ax.add_patch(
                Circle(
                    (bx, by),
                    pill_r,
                    facecolor="white",
                    edgecolor=solid_col,
                    linewidth=0.80,
                    zorder=4.0,
                )
            )
            ax.text(
                bx,
                by,
                str(rec.region_index),
                ha="center",
                va="center",
                fontsize=6.1,
                fontweight="bold",
                color="#0f172a",
                zorder=4.5,
            )

        # Panel A right-hand header, scope, and legends (x = 2.38 .. 7.08 in)
        rx0 = 2.38
        ax.text(
            rx0,
            9.44,
            "A  15-Site Anatomical Trait-Annotation Synthesis",
            ha="left",
            va="top",
            fontsize=9.4,
            fontweight="bold",
            color="#0f172a",
        )
        if inputs.verification_mode == "verified_core_manifest":
            cohort_note = (
                "547-study sensitivity (40013792-1 excl.)"
                if exclude_within_patient
                else "Tier 1+2 cohort"
            )
            scope_line = (
                f"{cohort_note}: {totals['studies']} studies \u00b7 {totals['pairs']} pairs "
                f"({totals['profiles']:,} prof.) \u00b7 {inputs.strain_rollup} \u00b7 "
                f"{REQUIRED_POLICY} ({totals['retained_traits']} traits)"
            )
        else:
            scope_line = (
                f"Explicit inputs (unverified cohort/rollup): "
                f"{totals['studies']} studies \u00b7 {totals['pairs']} pairs "
                f"({totals['profiles']:,} prof.) \u00b7 "
                f"{REQUIRED_POLICY} ({totals['retained_traits']} traits)"
            )
        ax.text(
            rx0,
            9.20,
            scope_line,
            ha="left",
            va="top",
            fontsize=6.3,
            color="#334155",
        )

        # 6 body-system swatches (2 rows x 3 columns)
        legend_systems = tuple(SYSTEM_COLORS.items())
        for k_idx, (sys_name, (col_hex, _)) in enumerate(legend_systems):
            r_i = k_idx // 3
            c_i = k_idx % 3
            lx = rx0 + c_i * 1.56
            ly = 8.92 - r_i * 0.19
            ax.add_patch(
                Rectangle(
                    (lx, ly - 0.045),
                    0.10,
                    0.09,
                    facecolor=col_hex,
                    edgecolor="#0f172a",
                    linewidth=0.55,
                )
            )
            ax.text(
                lx + 0.13,
                ly,
                sys_name,
                ha="left",
                va="center",
                fontsize=6.2,
                color="#1e293b",
            )

        # Method & badge explanation box
        ax.add_patch(
            FancyBboxPatch(
                (rx0, 7.42),
                4.68,
                1.14,
                boxstyle="round,pad=0.02,rounding_size=0.05",
                facecolor="#f8fafc",
                edgecolor="#cbd5e1",
                linewidth=0.65,
                zorder=1.0,
            )
        )
        key_lines = (
            (
                8.45,
                "#0f172a",
                "bold",
                "Row 2 oxygen (METPO:1000608 Facultative vs METPO:1000607 Obligately anaerobic):",
            ),
            (
                8.27,
                "#334155",
                "normal",
                (
                    "Q a:b = pair quadrants (Fac>0,Obl<0 : Fac<0,Obl>0); "
                    "\u03bc f/o = study-mean \u0394z."
                ),
            ),
            (
                8.09,
                "#334155",
                "normal",
                (
                    "Fac\u2191/Obl\u2193 (\u03bcf\u2265+.20,\u03bco\u2264\u2212.20,Qa>Qb) \u00b7 "
                    "Obl\u2191/Fac\u2193 Inv (\u03bco\u2265+.20,\u03bcf<0,Qb>Qa) \u00b7 "
                    "Co-inc (both +)."
                ),
            ),
            (
                7.88,
                "#991b1b",
                "bold",
                (
                    "\u2191 Top sub-row: disease-increased share  |  "
                    "\u2193 Bottom sub-row: disease-decreased share"
                ),
            ),
            (
                7.69,
                "#334155",
                "normal",
                (
                    "Selection: |study \u0394z| with Arm C \u226550% (\u2191) or "
                    "\u226450% (\u2193), \u22652 scored studies ([=] = 50/50 tie)."
                ),
            ),
            (
                7.51,
                "#334155",
                "normal",
                (
                    "\u2605 = strict 3/3 (study \u0394z + strict Arm C majority + "
                    "ORA inc\u2260dec) \u00b7 \u2020 Enterobact. \u00b7 \u2021 density."
                ),
            ),
        )
        for ky, kcol, kw, ktxt in key_lines:
            ax.text(
                rx0 + 0.06,
                ky,
                ktxt,
                ha="left",
                va="center",
                fontsize=6.1,
                fontweight=kw,
                color=kcol,
                zorder=2.0,
            )

        # --- Panel B (y = 0.48 .. 7.26 in): Full-Width 15-Region Synthesis Table ---
        table_left = 0.08
        table_right = 7.12
        col_num_x = 0.16
        col_reg_x = 0.27
        col_oxy_cx = 2.29
        col_trt_x = 2.82
        bar_zero_x = 5.49
        bar_scale = 0.17
        col_dz_rx = 6.00
        col_armc_cx = 6.44
        col_ora_cx = 6.95

        ax.text(
            table_left,
            7.22,
            (
                "B  Regional Three-Arm Synthesis (bold = Top-7 |study \u0394z|, "
                "n \u2265 12 studies; italic = <10 studies)"
            ),
            ha="left",
            va="center",
            fontsize=6.9,
            fontweight="bold",
            color="#0f172a",
        )

        hdr_y = 6.99
        headers = (
            (col_reg_x, "left", "Region (pairs \u00b7 studies)"),
            (col_oxy_cx, "center", "Row 2 Oxygen"),
            (col_trt_x, "left", "Top 2 \u2191 / \u2193 Traits"),
            (bar_zero_x, "center", "Lead \u0394z"),
            (col_dz_rx, "right", "\u0394z"),
            (col_armc_cx, "center", "Arm C (up/n)"),
            (col_ora_cx, "center", "ORA"),
        )
        for hx, halign, hlabel in headers:
            ax.text(
                hx,
                hdr_y,
                hlabel,
                ha=halign,
                va="bottom",
                fontsize=6.4,
                fontweight="bold",
                color="#0f172a",
            )

        top_rule_y = 6.94
        bot_rule_y = 0.56
        n_rows = len(records)
        row_h = (top_rule_y - bot_rule_y) / max(n_rows, 1)

        ax.plot(
            [table_left, table_right],
            [top_rule_y, top_rule_y],
            color="#475569",
            linewidth=0.80,
            zorder=3.0,
        )
        ax.plot(
            [bar_zero_x, bar_zero_x],
            [bot_rule_y, top_rule_y],
            color="#94a3b8",
            linewidth=0.65,
            zorder=1.5,
        )

        badge_colors = {
            "fac_up": ("#fef3c7", "#b45309", "#78350f"),
            "ana_up": ("#ccfbf1", "#0f766e", "#115e59"),
            "fac_dn": ("#dbeafe", "#1d4ed8", "#1e3a8a"),
            "co_up": ("#fce7f3", "#be185d", "#831843"),
            "mixed": ("#f1f5f9", "#94a3b8", "#334155"),
            "low": ("#f8fafc", "#94a3b8", "#475569"),
        }

        for idx, rec in enumerate(records):
            row_top = top_rule_y - idx * row_h
            row_bot = row_top - row_h
            ry = 0.5 * (row_top + row_bot)
            y_up = ry + 0.24 * row_h
            y_dn = ry - 0.24 * row_h
            solid_col, _ = SYSTEM_COLORS[rec.organ_system]
            is_top7 = rec.region in top7_regions
            is_low = rec.low_support

            if idx % 2 == 1:
                ax.add_patch(
                    Rectangle(
                        (table_left, row_bot),
                        table_right - table_left,
                        row_h,
                        facecolor="#f8fafc",
                        edgecolor="none",
                        zorder=0.2,
                    )
                )
            if idx > 0:
                ax.plot(
                    [table_left, table_right],
                    [row_top, row_top],
                    color="#cbd5e1",
                    linewidth=0.55,
                    zorder=1.0,
                )

            # Numbered index pill matching Panel A
            ax.add_patch(
                Circle(
                    (col_num_x, ry),
                    0.070,
                    facecolor="white",
                    edgecolor=solid_col,
                    linewidth=0.80,
                    zorder=3.0,
                )
            )
            ax.text(
                col_num_x,
                ry,
                str(rec.region_index),
                ha="center",
                va="center",
                fontsize=6.1,
                fontweight="bold",
                color="#0f172a",
                zorder=3.5,
            )

            ax.text(
                col_reg_x,
                y_up,
                rec.region,
                ha="left",
                va="center",
                fontsize=6.25,
                fontweight="bold" if is_top7 else "normal",
                style="italic" if is_low else "normal",
                color="#0f172a" if is_top7 else ("#475569" if is_low else "#1e293b"),
            )
            sub_meta_str = f"{rec.pairs}p \u00b7 {rec.studies}s" + (" [<10s]" if is_low else "")
            ax.text(
                col_reg_x,
                y_dn,
                sub_meta_str,
                ha="left",
                va="center",
                fontsize=6.1,
                color="#475569",
            )

            bfill, bedge, btxt = badge_colors[rec.oxygen_kind]
            ax.add_patch(
                FancyBboxPatch(
                    (col_oxy_cx - 0.43, y_up - 0.066),
                    0.86,
                    0.132,
                    boxstyle="round,pad=0.008,rounding_size=0.03",
                    facecolor=bfill,
                    edgecolor=bedge,
                    linestyle="--" if is_low else "-",
                    linewidth=0.60,
                    zorder=2.0,
                )
            )
            ax.text(
                col_oxy_cx,
                y_up,
                rec.oxygen_badge,
                ha="center",
                va="center",
                fontsize=6.1,
                fontweight="bold",
                color=btxt,
                zorder=2.5,
            )
            oxy_stats_str = (
                f"Q {rec.fac_vs_obl_quadrant} \u00b7 "
                f"{rec.fac_study_dz:+.2f}/{rec.obl_study_dz:+.2f}"
            )
            ax.text(
                col_oxy_cx,
                y_dn,
                oxy_stats_str,
                ha="center",
                va="center",
                fontsize=6.1,
                color="#334155",
                zorder=2.5,
            )

            if rec.top_inc:
                inc_str = "\u2191 " + ", ".join(_format_trait_item(t, "inc") for t in rec.top_inc)
                ax.text(
                    col_trt_x,
                    y_up,
                    inc_str,
                    ha="left",
                    va="center",
                    fontsize=6.15,
                    fontweight="bold",
                    color="#991b1b",
                )
                lead_up = rec.top_inc[0]
                w_up = min(abs(lead_up.study_dz), 1.12) * bar_scale
                ax.add_patch(
                    Rectangle(
                        (bar_zero_x, y_up - 0.048),
                        w_up,
                        0.096,
                        facecolor="#dc2626" if not is_low else "#f87171",
                        edgecolor="none",
                        zorder=2.5,
                    )
                )
                ax.text(
                    col_dz_rx,
                    y_up,
                    f"{lead_up.study_dz:+.2f}",
                    ha="right",
                    va="center",
                    fontsize=6.15,
                    fontweight="bold",
                    color="#991b1b",
                )
                up_pct = lead_up.noel_pct_up or 0.0
                tie_mark_up = "=" if lead_up.arm_c_tied else ""
                ax.text(
                    col_armc_cx,
                    y_up,
                    f"{up_pct:.0f}%{tie_mark_up} ({lead_up.noel_up}/{lead_up.noel_active})",
                    ha="center",
                    va="center",
                    fontsize=6.1,
                    color="#991b1b" if not lead_up.arm_c_tied else "#475569",
                )
                ax.text(
                    col_ora_cx,
                    y_up,
                    f"{lead_up.ora_inc}/{lead_up.ora_dec}",
                    ha="center",
                    va="center",
                    fontsize=6.1,
                    fontweight="bold" if lead_up.ora_inc > lead_up.ora_dec else "normal",
                    color="#991b1b" if lead_up.ora_inc > lead_up.ora_dec else "#475569",
                )

            if rec.top_dec:
                dec_str = "\u2193 " + ", ".join(_format_trait_item(t, "dec") for t in rec.top_dec)
                ax.text(
                    col_trt_x,
                    y_dn,
                    dec_str,
                    ha="left",
                    va="center",
                    fontsize=6.15,
                    fontweight="bold",
                    color="#1e40af",
                )
                lead_dn = rec.top_dec[0]
                w_dn = min(abs(lead_dn.study_dz), 1.12) * bar_scale
                ax.add_patch(
                    Rectangle(
                        (bar_zero_x - w_dn, y_dn - 0.048),
                        w_dn,
                        0.096,
                        facecolor="#2563eb" if not is_low else "#60a5fa",
                        edgecolor="none",
                        zorder=2.5,
                    )
                )
                ax.text(
                    col_dz_rx,
                    y_dn,
                    f"{lead_dn.study_dz:+.2f}",
                    ha="right",
                    va="center",
                    fontsize=6.15,
                    fontweight="bold",
                    color="#1e40af",
                )
                dn_pct = lead_dn.noel_pct_up or 0.0
                tie_mark_dn = "=" if lead_dn.arm_c_tied else ""
                ax.text(
                    col_armc_cx,
                    y_dn,
                    f"{dn_pct:.0f}%{tie_mark_dn} ({lead_dn.noel_up}/{lead_dn.noel_active})",
                    ha="center",
                    va="center",
                    fontsize=6.1,
                    color="#1e40af" if not lead_dn.arm_c_tied else "#475569",
                )
                ax.text(
                    col_ora_cx,
                    y_dn,
                    f"{lead_dn.ora_inc}/{lead_dn.ora_dec}",
                    ha="center",
                    va="center",
                    fontsize=6.1,
                    fontweight="bold" if lead_dn.ora_dec > lead_dn.ora_inc else "normal",
                    color="#1e40af" if lead_dn.ora_dec > lead_dn.ora_inc else "#475569",
                )

        ax.plot(
            [table_left, table_right],
            [bot_rule_y, bot_rule_y],
            color="#475569",
            linewidth=0.80,
            zorder=3.0,
        )

        # Footer (y = 0.12 .. 0.44 in)
        ax.text(
            table_left,
            0.39,
            (
                f"Totals: {totals['pairs']} paired comparisons ({totals['profiles']:,} profiles) "
                f"\u00b7 {totals['studies']} unique studies \u00b7 "
                f"{totals['diseases']} condition labels (literal 'Feces' rule #1093/#1157)."
            ),
            ha="left",
            va="center",
            fontsize=6.15,
            fontweight="bold",
            color="#0f172a",
        )
        ax.text(
            table_left,
            0.23,
            (
                "Candidates: 13-trait list + Aerobic (METPO:1000602) across "
                f"{totals['retained_traits']} retained {REQUIRED_POLICY} traits; "
                "ORA: global BH q \u2264 0.001, fold \u2265 1.5."
            ),
            ha="left",
            va="center",
            fontsize=6.1,
            color="#475569",
        )
        ax.text(
            table_left,
            0.08,
            (
                "Interpretation: trait-annotation shares across BugSigDB signatures, "
                "not direct in vivo physiological activity, cell density, or flux (#179)."
            ),
            ha="left",
            va="center",
            fontsize=6.1,
            color="#475569",
        )
        return fig


def _render_synthesis_figure(
    records: Sequence[RegionRecord],
    top7_records: Sequence[RegionRecord],
    totals: dict[str, int],
    inputs: SynthesisInputs,
    staging_dir: Path,
    *,
    exclude_within_patient: bool = False,
) -> tuple[Path, Path, Path, FigureLegibilityReport]:
    import matplotlib.pyplot as plt
    from PIL import Image

    top7_set = {rec.region for rec in top7_records}
    fig = _build_synthesis_figure(
        records,
        top7_set,
        totals,
        inputs,
        exclude_within_patient=exclude_within_patient,
    )
    try:
        report = inspect_synthesis_figure_legibility(fig)
        if report.min_font_pt < 6.0:
            raise ValueError(f"Synthesis figure text below 6.0 pt: {report.min_font_pt} pt")
        if report.min_stroke_pt < 0.5:
            raise ValueError(f"Synthesis figure stroke below 0.5 pt: {report.min_stroke_pt} pt")
        if report.text_overlap_count > 0:
            raise ValueError(
                f"Synthesis figure has {report.text_overlap_count} overlapping text bounding boxes"
            )
        if report.text_line_crossing_count > 0:
            raise ValueError(
                f"Synthesis figure has {report.text_line_crossing_count} text/line crossings"
            )
        if report.out_of_bounds_count > 0:
            raise ValueError(
                f"Synthesis figure has {report.out_of_bounds_count} out-of-bounds text elements"
            )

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
            quantized.save(png_path, format="PNG", optimize=True, dpi=(PNG_DPI, PNG_DPI))
        fig.savefig(svg_path, facecolor="white", metadata={"Date": None})
        svg_path.write_bytes(svg_path.read_bytes().replace(b"\r\n", b"\n"))
        fig.savefig(pdf_path, facecolor="white", metadata={"CreationDate": None, "ModDate": None})
    finally:
        plt.close(fig)
    return png_path, svg_path, pdf_path, report


def _write_tables_and_readme(
    records: Sequence[RegionRecord],
    top7_records: Sequence[RegionRecord],
    candidate_ids: Sequence[str],
    totals: dict[str, int],
    inputs: SynthesisInputs,
    legibility: FigureLegibilityReport,
    staging_dir: Path,
    *,
    exclude_within_patient: bool = False,
) -> tuple[Path, Path, Path, Path]:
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
                "fac_study_dz": round(rec.fac_study_dz, 4),
                "obl_study_dz": round(rec.obl_study_dz, 4),
                "max_abs_study_dz": round(rec.max_abs_study_dz, 4),
                "top_increased_traits": "; ".join(
                    f"{t.display_label}{' *' if t.strict_3arm_inc else ''}"
                    f"{' [C tied]' if t.arm_c_tied else ''}"
                    for t in rec.top_inc
                ),
                "top_decreased_traits": "; ".join(
                    f"{t.display_label}{' *' if t.strict_3arm_dec else ''}"
                    f"{' [C tied]' if t.arm_c_tied else ''}"
                    for t in rec.top_dec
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
                "lead_increased_concordance": (
                    lead_up.concordance_label("inc") if lead_up else None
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
                "lead_decreased_concordance": (
                    lead_dn.concordance_label("dec") if lead_dn else None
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
                    "study_dz": ts.study_dz,
                    "study_ci95_low": ts.study_ci95_low,
                    "study_ci95_high": ts.study_ci95_high,
                    "study_t_p": ts.study_t_p,
                    "comp_dz": ts.comp_dz,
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
    for rank_i, rec in enumerate(top7_records, start=1):
        row_t7: dict[str, Any] = {
            "rank": rank_i,
            "anatomical_region": rec.region,
            "pairs": rec.pairs,
            "studies": rec.studies,
            "max_abs_study_dz": round(rec.max_abs_study_dz, 4),
            "oxygen_quadrant_badge": rec.oxygen_badge,
            "fac_vs_obl_discordant_pairs": rec.fac_vs_obl_quadrant,
            "fac_study_dz": round(rec.fac_study_dz, 4),
            "obl_study_dz": round(rec.obl_study_dz, 4),
        }
        for tid in candidate_ids:
            ts = rec.traits[tid]
            slug = COLUMN_SLUGS[tid]
            row_t7[f"{slug}_study_dz"] = round(ts.study_dz, 3)
            row_t7[f"{slug}_comp_dz"] = round(ts.comp_dz, 3)
            row_t7[f"{slug}_noel_pct_up"] = (
                round(ts.noel_pct_up, 1) if ts.noel_pct_up is not None else None
            )
            row_t7[f"{slug}_noel_up_active"] = f"{ts.noel_up}/{ts.noel_active}"
            row_t7[f"{slug}_ora_inc_dec"] = f"{ts.ora_inc}/{ts.ora_dec}"
        top7_rows.append(row_t7)

    summary_path = staging_dir / "anatomy_15site_three_arm_summary.tsv"
    top7_path = staging_dir / "anatomy_top7_strong_dz_by_trait.tsv"
    detail_path = staging_dir / "anatomy_15site_all_traits_detail.tsv"
    pd.DataFrame(summary_rows).to_csv(summary_path, sep="\t", index=False, lineterminator="\n")
    pd.DataFrame(top7_rows).to_csv(top7_path, sep="\t", index=False, lineterminator="\n")
    pd.DataFrame(detail_rows).to_csv(detail_path, sep="\t", index=False, lineterminator="\n")

    if inputs.verification_mode == "verified_core_manifest":
        excl_clause = (
            " (`without-within-patient` sensitivity excluding `bsdb:40013792-1`); "
            if exclude_within_patient
            else (
                " (primary 548-study cohort retaining `bsdb:40013792-1`; pass "
                "`--exclude-within-patient` for the 547-study exclusion sensitivity); "
            )
        )
        pop_line = (
            f"- **Contrast population:** `{inputs.contrast_population}`"
            + excl_clause
            + f"direction basis: `{inputs.direction_basis}` (#188)."
        )
        rollup_line = (
            f"- **Upstream trait matrix scope:** `{inputs.strain_rollup}` strain rollup (#788); "
            f"`{REQUIRED_POLICY}` trait-key policy (`{totals['retained_traits']}` retained "
            "non-MediaDive traits, merging `METPO:1000605`, `METPO:1000608`, and `METPO:1000612` "
            "into `METPO:1000608` displayed as `facultative (aerobe or anaerobe)`, #1129/#1138)."
        )
    else:
        pop_line = (
            f"- **Contrast population / direction basis:** `{UNVERIFIED_EXPLICIT_LABEL}` "
            "(explicit table mode without a verified `run.json` core manifest)."
        )
        rollup_line = (
            f"- **Upstream trait matrix scope:** `{UNVERIFIED_EXPLICIT_LABEL}` strain rollup; "
            f"`{REQUIRED_POLICY}` trait-key policy (`{totals['retained_traits']}` retained "
            "non-MediaDive traits)."
        )

    table_header = (
        "| Rank | Anatomical region | Pairs | Studies | Max `|study_dz|` "
        "| Row 2 oxygen (`Q`, `μ Fac/Obl`) "
        "| Lead increased trait (`study_dz`, `Arm C`, `ORA`) "
        "| Lead decreased trait (`study_dz`, `Arm C`, `ORA`) |"
    )
    md_lines = [
        "# 15-Site Human Anatomical Three-Arm Trait-Annotation Synthesis",
        "",
        "- **Host / sequencing scope:** `Homo sapiens`; `16S`, `WMS`.",
        pop_line,
        rollup_line,
        (
            f"- **Corpus totals:** `{totals['studies']}` unique studies, "
            f"`{totals['diseases']}` recorded condition labels, "
            f"`{totals['pairs']}` paired comparisons (`{totals['profiles']}` profiles). "
            'Exact unmodified literal `body_site == "Feces"` defines stool (#1093, #1157, #2759), '
            "and the six source-verified experiment overrides match "
            "`mtp.anatomical_15site_cooccurrence` (#2713, #2752)."
        ),
        (
            "- **Candidate trait set:** declared 13-trait list "
            "`methods/trait_lists/density_headline_table1_phenotype.txt` (#1045/#1123) plus "
            "`METPO:1000602` (`aerobic`)."
        ),
        (
            f"- **Journal-width figure geometry (`#2761`):** "
            f"`{legibility.width_in:.1f} x {legibility.height_in:.1f}` in "
            f"(1:1 double-column width), minimum font `{legibility.min_font_pt:.2f}` pt, "
            f"minimum stroke `{legibility.min_stroke_pt:.2f}` pt, "
            f"`{legibility.text_overlap_count}` text overlaps, "
            f"`{legibility.text_line_crossing_count}` text/line crossings."
        ),
        "",
        "## Three-Arm Quantities & Concordance Rules",
        "",
        (
            "1. **Arm A (Trait shift, `study_dz`):** equal-weight study-mean paired transformed "
            "annotation-share contrast (`log1p(1000 * fraction)` standardized across paired input "
            "profiles with `ddof=0`; `comp_dz` and full-precision nominal `study_t_p` are "
            "persisted in `anatomy_15site_all_traits_detail.tsv`, #2756)."
        ),
        (
            "2. **Arm C (Noel `% up`):** percentage of non-tied studies "
            "(`|mean share diff| > 1e-12`) with higher untransformed trait-annotation share "
            "in increased than decreased lists, excluding complete experiment pairs where either "
            "direction has zero retained annotations (`methods/three_arm_statistics.md`). "
            "Candidate selection requires `>= 2` scorable studies when available; `50/50` "
            "study-vote splits are labeled `[C tied]` and never earn a strict three-arm "
            "concordance star (`★`, #2754)."
        ),
        (
            "3. **Arm B (ORA `inc/dec`):** profile counts enriched in the global upper-tail "
            "hypergeometric family (`mt-core-ora-upper-global`, Benjamini-Hochberg `q <= 0.001`, "
            "`fold >= 1.5`, validated against unique background `taxon_id` and hypergeometric "
            "support, #2758)."
        ),
        (
            "4. **Row 2 oxygen classification (`#2755`):** compares only `METPO:1000608` "
            "(`Facultative`) and `METPO:1000607` (`Obligately anaerobic`). Pair-level discordant "
            "quadrants (`Q a:b`) count `(Fac > 0, Obl < 0)` vs `(Fac < 0, Obl > 0)` pairs, while "
            "regional badges additionally require opposite regional study-mean signs "
            "(`Fac ↑ / Obl ↓` requires `μ_Fac >= +0.20`, `μ_Obl <= -0.20`, `Qa > Qb`; "
            "`Obl ↑ / Fac ↓ (Inv)` requires `μ_Obl >= +0.20`, `μ_Fac < 0`, `Qb > Qa`; "
            "positive means on both traits are labeled `Co-inc. (both +)`)."
        ),
        "",
        (
            f"## Top-7 Well-Powered Anatomical Regions "
            f"(`studies >= {TOP_7_MIN_STUDIES}`, Ranked by `max |study_dz|`, `#2753`)"
        ),
        "",
        table_header,
        "| ---: | --- | ---: | ---: | ---: | --- | --- | --- |",
    ]
    for rank_i, rec in enumerate(top7_records, start=1):
        up_cell = "none"
        if rec.top_inc:
            lu = rec.top_inc[0]
            tie_s = "=" if lu.arm_c_tied else ""
            star_s = " ★" if lu.strict_3arm_inc else ""
            up_cell = (
                f"{lu.display_label}{star_s} (`{lu.study_dz:+.2f}`, "
                f"`{(lu.noel_pct_up or 0.0):.0f}%{tie_s} ({lu.noel_up}/{lu.noel_active})`, "
                f"`{lu.ora_inc}/{lu.ora_dec}`)"
            )
        dn_cell = "none"
        if rec.top_dec:
            ld = rec.top_dec[0]
            tie_d = "=" if ld.arm_c_tied else ""
            star_d = " ★" if ld.strict_3arm_dec else ""
            dn_cell = (
                f"{ld.display_label}{star_d} (`{ld.study_dz:+.2f}`, "
                f"`{(ld.noel_pct_up or 0.0):.0f}%{tie_d} ({ld.noel_up}/{ld.noel_active})`, "
                f"`{ld.ora_inc}/{ld.ora_dec}`)"
            )
        oxy_cell = (
            f"{rec.oxygen_badge} (`Q {rec.fac_vs_obl_quadrant}`, "
            f"`μ {rec.fac_study_dz:+.2f}/{rec.obl_study_dz:+.2f}`)"
        )
        md_lines.append(
            f"| {rank_i} | {rec.region} | {rec.pairs} | {rec.studies} | "
            f"`{rec.max_abs_study_dz:.4f}` | {oxy_cell} | {up_cell} | {dn_cell} |"
        )

    md_lines.extend(
        [
            "",
            "## Interpretation Limits (`methods/biological_interpretation.md`)",
            "",
            (
                "- Values measure alignment between taxa reported in BugSigDB "
                "differential-abundance signatures and organism-level KG-Microbe/METPO "
                "annotations; they do not measure in vivo physiological activity, "
                "patient-level trait abundance, oxygen exposure, or metabolite flux (#179)."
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
            (
                "Regenerate the primary 548-study synthesis (and optional 547-study "
                "`--exclude-within-patient` sensitivity) from a verified Tier 1+2 `phenotype` "
                "core run (`facultative_union_v1`):"
            ),
            "",
            "```sh",
            "just anatomical-15site-tier1-2 <path-to-tier12-core-run> --overwrite",
            (
                "just anatomical-15site-tier1-2 <path-to-tier12-core-run> "
                "--exclude-within-patient --overwrite"
            ),
            "```",
            "",
            "Input and output SHA-256 digests are recorded in `provenance.json`.",
            "",
        ]
    )
    readme_path = staging_dir / "README.md"
    readme_path.write_text("\n".join(md_lines), encoding="utf-8", newline="\n")
    return summary_path, top7_path, detail_path, readme_path


def _verify_core_manifest_inputs(
    core_arg: Path,
    body_site_rollups: Path,
    trait_list: Path,
) -> SynthesisInputs:
    """Verify core run manifest status, parameters, and consumed artifact digests (#2757)."""
    manifest_path = core_arg if core_arg.name == "run.json" else core_arg / "run.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"Missing core run manifest {manifest_path}; pass explicit table flags when running "
            "on unverified standalone inputs (#2757)"
        )
    core_dir = manifest_path.parent
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    if data.get("status") != "completed" or data.get("error") is not None:
        raise ValueError(
            f"Core run {manifest_path} is not completed cleanly: {data.get('status')!r}"
        )
    policy = str(data.get("trait_key_policy", ""))
    if policy != REQUIRED_POLICY:
        raise ValueError(f"Core run trait_key_policy={policy!r} does not match {REQUIRED_POLICY!r}")

    params = {
        str(item["name"]): str(item["value"])
        for item in data.get("parameters", [])
        if isinstance(item, dict) and "name" in item and "value" in item
    }
    contrast_pop = str(data.get("contrast_population") or params.get("contrast_population") or "")
    direction_basis = str(data.get("direction_basis") or "")
    strain_rollup = str(params.get("strain_rollup") or "")
    if not contrast_pop or not direction_basis or not strain_rollup:
        raise ValueError(
            "Core run manifest missing contrast_population, direction_basis, or strain_rollup"
        )

    artifacts_by_id = {
        str(art["product_id"]): art
        for art in data.get("artifacts", [])
        if isinstance(art, dict) and "product_id" in art
    }
    required_products = {
        "profiles": "count_profiles",
        "ora_profiles": "ora_profiles",
        "experiments": "experiments",
        "taxa_matrix": "taxa_matrix",
        "column_metadata": "feature_metadata",
    }
    resolved_paths: dict[str, Path] = {}
    for field_name, prod_id in required_products.items():
        if prod_id not in artifacts_by_id:
            raise ValueError(f"Core run manifest missing required artifact {prod_id!r}")
        art = artifacts_by_id[prod_id]
        rel_path = Path(str(art["path"]))
        full_path = rel_path if rel_path.is_absolute() else (core_dir / rel_path)
        if not full_path.is_file():
            raise FileNotFoundError(f"Missing core artifact {prod_id} at {full_path}")
        expected_sha = str(art.get("sha256", ""))
        actual_sha = _sha256_file(full_path)
        if not expected_sha or actual_sha != expected_sha:
            raise ValueError(
                f"Core artifact {prod_id} SHA-256 mismatch: "
                f"expected {expected_sha}, got {actual_sha}"
            )
        resolved_paths[field_name] = full_path

    if contrast_pop != "all_contrasts":
        cs_art = artifacts_by_id.get("contrast_selection")
        if cs_art is None:
            raise ValueError("Filtered core run manifest missing contrast_selection artifact")
        cs_rel = Path(str(cs_art["path"]))
        cs_path = cs_rel if cs_rel.is_absolute() else (core_dir / cs_rel)
        if not cs_path.is_file() or _sha256_file(cs_path) != str(cs_art.get("sha256", "")):
            raise ValueError("Core contrast_selection provenance missing or digest mismatch")
        cs_data = json.loads(cs_path.read_text(encoding="utf-8"))
        if str(cs_data.get("population", "")) != contrast_pop:
            raise ValueError("contrast_selection population disagrees with run.json")
        if str(cs_data.get("output_direction_basis", "")) != direction_basis:
            raise ValueError("contrast_selection output_direction_basis disagrees with run.json")

    return SynthesisInputs(
        profiles=resolved_paths["profiles"],
        ora_profiles=resolved_paths["ora_profiles"],
        experiments=resolved_paths["experiments"],
        taxa_matrix=resolved_paths["taxa_matrix"],
        column_metadata=resolved_paths["column_metadata"],
        body_site_rollups=body_site_rollups,
        trait_list=trait_list,
        core_manifest=manifest_path,
        core_run_id=str(data.get("run_id") or ""),
        verification_mode="verified_core_manifest",
        contrast_population=contrast_pop,
        direction_basis=direction_basis,
        strain_rollup=strain_rollup,
    )


def resolve_inputs(args: argparse.Namespace) -> SynthesisInputs:
    """Resolve verified core-run manifest or explicit unverified table paths (#2757)."""
    rollups_path = Path(args.body_site_rollups)
    trait_list_path = Path(args.trait_list)
    if args.core_run is not None:
        explicit_flags = (
            args.profiles,
            args.ora_profiles,
            args.experiments,
            args.taxa_matrix,
            args.column_metadata,
        )
        if any(val is not None for val in explicit_flags):
            raise ValueError("Do not combine --core-run with explicit table flags")
        inputs = _verify_core_manifest_inputs(Path(args.core_run), rollups_path, trait_list_path)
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
        inputs = SynthesisInputs(
            profiles=Path(args.profiles),
            ora_profiles=Path(args.ora_profiles),
            experiments=Path(args.experiments),
            taxa_matrix=Path(args.taxa_matrix),
            column_metadata=Path(args.column_metadata),
            body_site_rollups=rollups_path,
            trait_list=trait_list_path,
            verification_mode=UNVERIFIED_EXPLICIT_LABEL,
            contrast_population=UNVERIFIED_EXPLICIT_LABEL,
            direction_basis=UNVERIFIED_EXPLICIT_LABEL,
            strain_rollup=UNVERIFIED_EXPLICIT_LABEL,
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


def _default_replace_file(src: Path, dst: Path) -> None:
    src.replace(dst)


_PUBLICATION_DIR = ".mtp-synthesis-publication"
_PUBLICATION_STAMP = "mtp anatomical 15-site publication v1\n"


def _finish_publication(output: Path, state: Path) -> None:
    """Restore flat files from the selected generation; safe to resume after interruption."""
    if not state.exists() and not state.is_symlink():
        return
    marker = state / "owner"
    current = state / "current"
    if (
        state.is_symlink()
        or not state.is_dir()
        or not marker.is_file()
        or marker.is_symlink()
        or marker.read_bytes() != _PUBLICATION_STAMP.encode()
    ):
        raise FileExistsError(f"Unrecognized publication directory: {state}")
    if sys.platform == "win32":
        if current.is_symlink() or not current.is_file():
            raise FileExistsError(f"Unrecognized publication directory: {state}")
        current_bytes = current.read_bytes()
        if current_bytes not in (b"old\n", b"new\n"):
            raise FileExistsError(f"Unrecognized publication directory: {state}")
        selected_generation = "new" if current_bytes == b"new\n" else "old"
    else:
        if not current.is_symlink() or current.readlink() not in (Path("old"), Path("new")):
            raise FileExistsError(f"Unrecognized publication directory: {state}")
        selected_generation = current.readlink().name
    # Only our complete layout is eligible for recovery and retirement (#2779).
    directories = {"old", "new", "render"}
    names = {child.name for child in state.iterdir()}
    if not directories <= names or names - directories - {"owner", "current", "next", "alias"}:
        raise FileExistsError(f"Unrecognized publication directory layout: {state}")
    for directory in directories:
        child = state / directory
        if (
            child.is_symlink()
            or not child.is_dir()
            or any(
                p.name not in OWNED_OUTPUT_FILES or p.is_symlink() or not p.is_file()
                for p in child.iterdir()
            )
        ):
            raise FileExistsError(f"Unrecognized generation contents: {child}")
    if sys.platform == "win32":
        if "next" in names:
            optional_next = state / "next"
            if (
                optional_next.is_symlink()
                or not optional_next.is_file()
                or optional_next.read_bytes() != b"new\n"
            ):
                raise FileExistsError(
                    f"Unrecognized item in publication directory: {optional_next}"
                )
        if "alias" in names:
            optional_alias = state / "alias"
            if optional_alias.is_symlink() or not optional_alias.is_file():
                raise FileExistsError(
                    f"Unrecognized item in publication directory: {optional_alias}"
                )
        selected_dir = state / selected_generation
        if selected_generation == "new" and any(
            not (selected_dir / name).is_file() for name in OWNED_OUTPUT_FILES
        ):
            raise FileExistsError(
                f"Incomplete committed generation in publication directory: {selected_dir}"
            )
        alias = state / "alias"
        for name in OWNED_OUTPUT_FILES:
            target = output / name
            selected = selected_dir / name
            if selected.is_file():
                shutil.copy2(selected, alias)
                alias.replace(target)
            elif target.is_file() and not target.is_symlink():
                target.unlink()
    else:
        aliases = {Path(state.name) / "current" / name for name in OWNED_OUTPUT_FILES}
        for name, targets in (("next", {Path("new")}), ("alias", aliases)):
            optional = state / name
            if name in names and (not optional.is_symlink() or optional.readlink() not in targets):
                raise FileExistsError(f"Unrecognized item in publication directory: {optional}")

        for name in OWNED_OUTPUT_FILES:
            target = output / name
            if target.is_symlink() and target.readlink() == Path(state.name) / "current" / name:
                selected = current / name
                if selected.is_file():
                    selected.replace(target)
                else:
                    # Interrupted first publication, or an originally missing artifact.
                    target.unlink()

    # Retire the entire journal before unlinking its marker or either generation.
    with tempfile.TemporaryDirectory(dir=output, prefix=".mtp-retire-") as retiring:
        state.rename(Path(retiring) / "publication")


@contextmanager
def _writer_lock(output: Path) -> Iterator[None]:
    """Let the kernel release ownership even if the writer is terminated."""
    if sys.platform == "win32":
        # O_TEMPORARY deletes our exclusively created file on last close.
        # O_EXCL leaves any competing writer or pre-existing user file intact.
        flags = os.O_RDWR | os.O_CREAT | os.O_EXCL | os.O_TEMPORARY
        descriptor = os.open(output / ".mtp-synthesis-writer.lock", flags, 0o600)
    else:
        import fcntl

        descriptor = os.open(output, os.O_RDONLY | os.O_DIRECTORY)
    try:
        if sys.platform != "win32":
            fcntl.flock(descriptor, fcntl.LOCK_EX)
        yield
    finally:
        os.close(descriptor)


@contextmanager
def _publication_workspace(output: Path, *, overwrite: bool) -> Iterator[Path]:
    """Exclude competing publishers on the actual destination, including through aliases."""
    output.mkdir(parents=True, exist_ok=True)
    with _writer_lock(output):
        state = output / _PUBLICATION_DIR
        _finish_publication(output, state)
        for name in OWNED_OUTPUT_FILES:
            existing = output / name
            if not existing.exists() and not existing.is_symlink():
                continue
            if not overwrite:
                raise FileExistsError(
                    f"Output directory {output} already contains synthesis outputs "
                    f"({name}); pass --overwrite to replace them"
                )
            if not existing.is_file():
                raise ValueError(f"Cannot replace synthesis output that is not a file: {existing}")

        # Expose recovery metadata only once all of its fields are in place.
        with tempfile.TemporaryDirectory(dir=output, prefix=".mtp-init-") as initial:
            journal = Path(initial) / "publication"
            journal.mkdir(mode=0o700)
            (journal / "owner").write_bytes(_PUBLICATION_STAMP.encode())
            for subdir in ("old", "new", "render"):
                (journal / subdir).mkdir()
            if sys.platform == "win32":
                # Native Windows requires elevated SeCreateSymbolicLinkPrivilege for
                # symlinks and MoveFileExW refuses directory-symlink replacement.
                # Snapshot existing owned files and record the active generation in a
                # regular commit-pointer file replaced atomically via Path.replace (#2780).
                for name in OWNED_OUTPUT_FILES:
                    existing = output / name
                    if existing.is_file():
                        shutil.copy2(existing, journal / "old" / name)
                (journal / "current").write_bytes(b"old\n")
            else:
                # Probe the same directory-link replacement the commit uses while
                # all paths are private. Some filesystems lack this capability.
                try:
                    (journal / "current").symlink_to("new", target_is_directory=True)
                    (journal / "next").symlink_to("old", target_is_directory=True)
                    (journal / "next").replace(journal / "current")
                except OSError as error:
                    raise OSError(
                        "Publishing into an existing directory requires atomic directory-symlink "
                        "replacement. Use a filesystem with symlink support or a new output path."
                    ) from error
            journal.rename(state)
        try:
            yield state
        finally:
            _finish_publication(output, state)


def _install_generation(
    staging_dir: Path, state: Path, replace_fn: Callable[[Path, Path], None]
) -> None:
    """Switch every owned output from the old bytes to the new bytes in one rename."""
    output = state.parent
    for name in OWNED_OUTPUT_FILES:
        replace_fn(staging_dir / name, state / "new" / name)
        if sys.platform != "win32":
            existing = output / name
            if existing.is_file():
                shutil.copy2(existing, state / "old" / name)
    if sys.platform == "win32":
        following = state / "next"
        following.write_bytes(b"new\n")
        following.replace(state / "current")
        return
    # Each alias initially reads the same bytes as the flat file it replaces.
    # Unrelated names and directories stay in place throughout publication.
    for name in OWNED_OUTPUT_FILES:
        alias = state / "alias"
        alias.symlink_to(Path(state.name) / "current" / name)
        alias.replace(output / name)
    following = state / "next"
    following.symlink_to("new", target_is_directory=True)
    following.replace(state / "current")


@contextmanager
def _staged_synthesis(
    output: Path, *, overwrite: bool, replace_fn: Callable[[Path, Path], None]
) -> Iterator[Path]:
    with _publication_workspace(output, overwrite=overwrite) as state:
        staging = state / "render"
        yield staging
        _install_generation(staging, state, replace_fn)


def build_anatomical_15site_synthesis(
    inputs: SynthesisInputs,
    output_dir: Path,
    *,
    code_commit: str = "unspecified",
    overwrite: bool = False,
    exclude_within_patient: bool = False,
    replace_fn: Callable[[Path, Path], None] = _default_replace_file,
) -> dict[str, Any]:
    """Execute the three-arm 15-site anatomical synthesis and write outputs safely."""
    target_dir = output_dir / "without-within-patient" if exclude_within_patient else output_dir
    if target_dir.exists() and not overwrite and not (target_dir / _PUBLICATION_DIR).exists():
        existing_owned = [f for f in OWNED_OUTPUT_FILES if (target_dir / f).exists()]
        if existing_owned:
            raise FileExistsError(
                f"Output directory {target_dir} already contains synthesis outputs "
                f"({existing_owned[0]}); pass --overwrite to replace them"
            )

    require_release_342 = (
        inputs.verification_mode == "verified_core_manifest"
        and inputs.strain_rollup == RELEASE_STRAIN_ROLLUP
        and inputs.contrast_population == RELEASE_CONTRAST_POPULATION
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
        exclude_within_patient=exclude_within_patient,
        require_release_342=require_release_342,
    )
    top7_records = select_top_regions(records)

    with _staged_synthesis(target_dir, overwrite=overwrite, replace_fn=replace_fn) as staging_dir:
        png_path, svg_path, pdf_path, legibility = _render_synthesis_figure(
            records,
            top7_records,
            totals,
            inputs,
            staging_dir,
            exclude_within_patient=exclude_within_patient,
        )
        summary_path, top7_path, detail_path, readme_path = _write_tables_and_readme(
            records,
            top7_records,
            candidate_ids,
            totals,
            inputs,
            legibility,
            staging_dir,
            exclude_within_patient=exclude_within_patient,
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
        input_records: dict[str, dict[str, str]] = {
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
        }
        if inputs.core_manifest is not None:
            input_records["core_manifest"] = {
                "path": _display_path(inputs.core_manifest),
                "sha256": _sha256_file(inputs.core_manifest),
            }

        provenance: dict[str, Any] = {
            "schema_version": "anatomical-15site-three-arm-v2",
            "code_commit": code_commit,
            "verification_mode": inputs.verification_mode,
            "core_run_id": inputs.core_run_id,
            "contrast_population": inputs.contrast_population,
            "direction_basis": inputs.direction_basis,
            "strain_rollup": inputs.strain_rollup,
            "exclude_within_patient": exclude_within_patient,
            "trait_key_policy": REQUIRED_POLICY,
            "ora_specification": {
                "family": "mt-core-ora-upper-global",
                "q_threshold": ORA_Q_THRESHOLD,
                "min_fold": ORA_MIN_FOLD,
            },
            "low_support_study_cutoff": LOW_SUPPORT_STUDY_CUTOFF,
            "top7_selection": {
                "min_studies": TOP_7_MIN_STUDIES,
                "top_k": TOP_7_COUNT,
                "ranking_statistic": "max_abs_study_dz",
                "selected_regions": [rec.region for rec in top7_records],
            },
            "figure_legibility": {
                "width_in": legibility.width_in,
                "height_in": legibility.height_in,
                "min_font_pt": legibility.min_font_pt,
                "max_font_pt": legibility.max_font_pt,
                "min_stroke_pt": legibility.min_stroke_pt,
                "text_overlap_count": legibility.text_overlap_count,
                "text_line_crossing_count": legibility.text_line_crossing_count,
            },
            "trait_list": declared_list.provenance(),
            "extra_candidate_traits": [AEROBIC_TRAIT_ID],
            "corpus_totals": totals,
            "inputs": input_records,
            "outputs": {f.name: _sha256_file(f) for f in produced_files},
        }
        prov_path = staging_dir / "provenance.json"
        prov_path.write_text(
            json.dumps(provenance, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )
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
        help="Path to a verified core run directory or its run.json manifest.",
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
        "--exclude-within-patient",
        action="store_true",
        help="Exclude bsdb:40013792-1 and write sensitivity outputs under without-within-patient/.",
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
        help="Replace existing synthesis outputs in the destination directory.",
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
        exclude_within_patient=bool(args.exclude_within_patient),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
