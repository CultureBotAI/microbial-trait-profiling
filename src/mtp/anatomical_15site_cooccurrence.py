"""Streamlined 15-site oxygen-axis figure, Top-2 trait co-occurrence heatmap, and Table S-4.

Generates manuscript companion outputs for 15 human anatomical regions. The primary
analysis uses the released Tier 1+2 cohort. A sensitivity excludes one comparison
of tumor and normal tissue from the same patients.
  1. Streamlined main-text figure (`anatomy_15site_main_figure.{png,pdf}`) showing the
     15-region homunculus (bubble size = profiles, border width = recorded condition labels),
     region names, body systems, and black/white/half-filled oxygen-axis circle symbols
     grounded in METPO terms (`METPO:1000608`/`612` vs `603`/`607`).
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
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from matplotlib.figure import Figure

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist

from mtp import contrast_orientation as orientation
from mtp.enrichment_stats import benjamini_hochberg, hypergeom_sf_many
from mtp.trait_guilds import retained_trait_columns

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
    "Gastrointestinal": "#642A08",
    "Oral & dental": "#638BBE",
    "Airway & respiratory": "#166450",
    "Urogenital & reproductive": "#351D4B",
    "Ocular & cutaneous": "#D5A337",
    "Systemic & multi-site": "#ACD1DE",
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
}

# The original labels below require an experiment-specific interpretation, validated
# against the source records. Do not reuse a generic mucosal label for another study.
WITHIN_PATIENT_CONTRAST = ("bsdb:40013792", "bsdb:40013792-1")
REGION_OVERRIDES = {
    ("bsdb:39469457", "bsdb:39469457-5"): ("Mucosa of pyloric antrum", "Stomach & esophagus"),
    ("bsdb:33565055", "bsdb:33565055-1"): ("Cheek,Forehead", "Skin"),
    ("bsdb:33565055", "bsdb:33565055-3"): ("Cheek,Forehead", "Skin"),
    ("bsdb:33565055", "bsdb:33565055-4"): ("Cheek,Forehead", "Skin"),
    ("bsdb:33879972", "bsdb:33879972-2"): ("Mucus", "Intestinal & colorectal mucosa"),
    WITHIN_PATIENT_CONTRAST: ("Mucosa", "Intestinal & colorectal mucosa"),
}
# Indexed by exclude_within_patient. Totals are unique studies, contrasts and condition labels.
COHORT_TOTALS = {False: (548, 935, 211), True: (547, 934, 210)}
REGION_TARGETS: dict[str, tuple[int, int, int]] = {
    "Saliva": (136, 43, 39),
    "Ocular surface & conjunctiva": (44, 12, 5),
    "Upper airway, nasal & pharynx": (86, 22, 11),
    "Oral mucosa & tongue": (62, 19, 18),
    "Dental plaque & gingiva": (58, 21, 15),
    "Lower airway, bronchus & lung": (20, 6, 5),
    "Breast & human milk": (12, 5, 5),
    "Stomach & esophagus": (16, 4, 4),
    "Skin": (30, 10, 9),
    "Intestinal & colorectal mucosa": (70, 18, 10),
    "Feces (stool)": (1190, 355, 138),
    "Uterine cervix & uterus": (42, 15, 12),
    "Urinary tract": (12, 5, 6),
    "Vagina & reproductive tract": (64, 25, 15),
    "Blood, neonatal & multi-site": (28, 8, 7),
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

    @property
    def arm_c_tied(self) -> bool:
        return 2 * self.n_up == self.n_scored

    @property
    def concordance_label(self) -> str:
        """Report directional agreement using the exact study vote."""
        if self.arm_c_tied:
            if self.mean_dz * (self.ora_inc - self.ora_dec) > 0:
                return "2/3 (A+B; C tied)"
            return "1/3 (A; C tied)"
        return "★ (3/3)" if self.concordant_3arm else "2/3 (A+C)"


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


def assign_anatomical_regions(
    eligible: pd.DataFrame, *, exclude_within_patient: bool = False
) -> pd.DataFrame:
    """Map eligible contrasts to anatomy and optionally omit the paired tissue comparison."""
    result = eligible.copy()
    regions = result["body_site"].map(REGION_MAP)
    for (study, experiment), (source_site, region) in REGION_OVERRIDES.items():
        match = result["study_id"].eq(study) & result["experiment_id"].eq(experiment)
        if not result.loc[match, "body_site"].eq(source_site).fillna(False).all():
            raise ValueError(f"Source body site changed for {experiment}; expected {source_site}")
        regions.loc[match] = region
    if regions.isna().any():
        missing = result.loc[regions.isna(), ["experiment_id", "body_site"]]
        raise ValueError(f"Unmapped body sites in Tier 1+2 contrasts: {missing.to_dict('records')}")
    result["region"] = regions
    if exclude_within_patient:
        study, experiment = WITHIN_PATIENT_CONTRAST
        exclude = result["study_id"].eq(study) & result["experiment_id"].eq(experiment)
        result = result.loc[~exclude].copy()
    return result


def count_recorded_conditions(conditions: pd.Series) -> int:
    """Count distinct recorded condition labels, ignoring missing or whitespace-only cells."""
    present = conditions.dropna().astype(str)
    return int(present[present.str.strip().ne("")].nunique())


def paired_profiles(profiles: pd.DataFrame, experiments: pd.DataFrame) -> pd.DataFrame:
    """Select exactly one inc and one dec profile for each intended study/experiment key."""
    keys = ["study_id", "experiment_id"]
    for key in keys:
        values = experiments[key].astype("string").str.strip()
        if values.isna().any() or values.eq("").any():
            raise ValueError(f"Missing {key} in eligible contrasts")
    expected = experiments[keys].merge(pd.DataFrame({"inc_dec": ["inc", "dec"]}), how="cross")
    selected = profiles.merge(experiments[keys], on=keys, validate="many_to_one")
    direction_keys = [*keys, "inc_dec"]
    coverage = expected.merge(
        selected[direction_keys],
        on=direction_keys,
        how="outer",
        validate="one_to_one",
        indicator=True,
    )
    invalid = coverage.loc[coverage["_merge"] != "both", direction_keys]
    if not invalid.empty:
        raise ValueError(f"Expected paired inc/dec profiles for each contrast: {invalid.head()}")
    return selected


def _count_values(frame: pd.DataFrame, columns: Sequence[str], source: str) -> np.ndarray:
    cols = list(columns)
    if not cols or len(set(cols)) != len(cols) or not frame.columns.is_unique:
        raise ValueError(f"{source} must have a nonempty set of unique count columns")
    missing = set(cols) - set(frame.columns)
    if missing:
        raise ValueError(f"{source} lacks count columns: {sorted(missing)}")
    counts = frame[cols]
    if any(pd.api.types.is_complex_dtype(dtype) for dtype in counts.dtypes):
        raise ValueError(f"{source} counts must be finite nonnegative integers")
    values = counts.to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError(f"{source} counts must be finite nonnegative integers")
    return values


def composition_counts(profiles: pd.DataFrame, trait_cols: Sequence[str]) -> np.ndarray:
    """Read validated raw annotation counts, including traits with multiple assertions."""
    return _count_values(profiles, trait_cols, "Composition profile")


def release_ora_traits(
    composition_traits: Sequence[str], ora_columns: Sequence[str], background_columns: Sequence[str]
) -> list[str]:
    """Reconcile the release's complete non-MediaDive family before adjusting ORA p-values."""
    expected = set(composition_traits)
    if len(composition_traits) != 342 or len(expected) != 342:
        raise ValueError(
            "Composition profiles must contain 342 distinct retained trait identifiers"
        )
    _, ora_traits, _ = retained_trait_columns(ora_columns)
    background_metadata = {"taxon_id", "taxon_name", "taxonomic_rank"}
    _, background_traits, _ = retained_trait_columns(
        [col for col in background_columns if col not in background_metadata]
    )
    for name, traits in (("ORA profiles", ora_traits), ("Taxa background", background_traits)):
        present = set(traits)
        if present != expected or len(present) != len(traits):
            raise ValueError(
                f"{name} retained traits differ from the composition matrix: "
                f"missing {sorted(expected - present)}, extra {sorted(present - expected)}, "
                f"duplicates {len(traits) - len(present)}"
            )
    return ora_traits


def compute_tier12_ora_upper_global(
    ora_df: pd.DataFrame,
    taxa_matrix_df: pd.DataFrame,
    trait_cols: Sequence[str],
) -> pd.DataFrame:
    """Compute global upper-tail ORA significance (K>0 & N>0, q <= 0.001, fold >= 1.5)."""
    required_keys = {"study_id", "experiment_id", "inc_dec", "taxa_count"}
    if not required_keys <= set(ora_df.columns):
        raise ValueError(f"ORA profiles missing required columns: {required_keys}")
    if not ora_df.columns.is_unique or not taxa_matrix_df.columns.is_unique:
        raise ValueError("ORA and background matrix column names must be unique")
    for key in ("study_id", "experiment_id"):
        values = ora_df[key].astype("string").str.strip()
        if values.isna().any() or values.eq("").any():
            raise ValueError(f"Missing {key} in ORA profiles")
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
    if "taxon_id" not in taxa_matrix_df:
        raise ValueError("Taxa matrix must identify each background taxon with taxon_id")
    taxon_ids = taxa_matrix_df["taxon_id"].astype("string").str.strip()
    if taxon_ids.isna().any() or taxon_ids.eq("").any() or taxon_ids.duplicated().any():
        raise ValueError("Taxa matrix requires nonempty, unique taxon_id values")
    background = _count_values(taxa_matrix_df, cols, "Background taxon-trait matrix")
    # Entries count annotations. A taxon with two annotations still contributes one
    # success to its trait's background prevalence.
    k_arr = (background > 0).sum(axis=0)
    draws = _count_values(ora_df, ["taxa_count"], "ORA sample")[:, 0]
    observed = _count_values(ora_df, cols, "ORA observation")
    if (draws > universe_m).any():
        raise ValueError("ORA draw count exceeds the background population")
    n_draws = draws.astype(int)
    lower = np.maximum(0, n_draws[:, None] - (universe_m - k_arr))
    upper = np.minimum(n_draws[:, None], k_arr)
    if ((observed < lower) | (observed > upper)).any():
        raise ValueError("ORA observations outside the hypergeometric support")
    all_obs = observed.astype(int)
    k_list = k_arr.tolist()

    pvals = np.ones_like(all_obs, dtype=float)
    folds = np.zeros_like(all_obs, dtype=float)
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


def arm_c_experiment_fraction_differences(
    wide_t12: pd.DataFrame,
    trait_cols: Sequence[str],
    *,
    counts: np.ndarray | None = None,
) -> pd.DataFrame:
    """Compute paired Arm C fractions, optionally reusing the validated profile counts."""
    trait_list = list(trait_cols)
    count_mat = counts if counts is not None else composition_counts(wide_t12, trait_list)
    row_sums = count_mat.sum(axis=1, keepdims=True, dtype=float)
    fracs = np.divide(
        count_mat,
        row_sums,
        out=np.full(count_mat.shape, np.nan, dtype=float),
        where=row_sums > 0,
    )
    f_df = pd.DataFrame(fracs, columns=trait_list)
    f_df["study_id"] = wide_t12["study_id"].to_numpy()
    f_df["experiment_id"] = wide_t12["experiment_id"].to_numpy()
    f_df["inc_dec"] = wide_t12["inc_dec"].to_numpy()
    positive: pd.DataFrame = f_df.loc[row_sums[:, 0] > 0].set_index(["study_id", "experiment_id"])
    inc = positive[positive["inc_dec"] == "inc"][trait_list]
    dec = positive[positive["inc_dec"] == "dec"][trait_list]
    paired = inc.index.intersection(dec.index, sort=False)
    return (inc.reindex(paired) - dec.reindex(paired)).reset_index()


def arm_c_regional_study_votes(
    contrasts: pd.DataFrame, differences: pd.DataFrame, traits: Sequence[str]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Count one signed vote per study and trait within each anatomical region."""
    keys = ["study_id", "experiment_id"]
    trait_cols = list(traits)
    eligible = contrasts[[*keys, "region", "c_orient"]].merge(
        differences[[*keys, *trait_cols]], on=keys, how="inner", validate="one_to_one"
    )
    eligible = eligible.set_index(["region", "study_id"])
    signs = np.where(eligible["c_orient"] == orientation.REVERSED, -1.0, 1.0)
    oriented = eligible[trait_cols].mul(signs, axis="index")
    means = oriented.groupby(level=["region", "study_id"]).mean()
    regions = contrasts["region"].drop_duplicates()
    up = (means > 1e-12).groupby(level="region").sum().reindex(regions, fill_value=0)
    down = (means < -1e-12).groupby(level="region").sum().reindex(regions, fill_value=0)
    return up, down


def compute_15site_summaries(
    repo_root: Path,
    *,
    ora_profiles_path: Path | None = None,
    taxa_matrix_path: Path | None = None,
    exclude_within_patient: bool = False,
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
        how="left",
        validate="one_to_one",
        indicator=True,
    )
    if (merged["_merge"] != "both").any() or merged["c_class"].isna().any():
        raise ValueError("Paired metadata lacks matching experiment or orientation records")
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
    t12 = assign_anatomical_regions(t12, exclude_within_patient=exclude_within_patient)
    totals = (
        int(t12["study_id"].nunique()),
        len(t12),
        count_recorded_conditions(t12["condition"]),
    )
    if totals != COHORT_TOTALS[exclude_within_patient]:
        raise ValueError(f"Unexpected study, contrast and condition totals: {totals}")
    targets = REGION_TARGETS.copy()
    if exclude_within_patient:
        targets["Intestinal & colorectal mucosa"] = (68, 17, 9)
    for reg, expected in targets.items():
        sub = t12[t12["region"] == reg]
        actual = (
            len(sub) * 2,
            int(sub["study_id"].nunique()),
            count_recorded_conditions(sub["condition"]),
        )
        if actual != expected:
            msg = f"Region count mismatch for {reg}: got {actual}, expected {expected}"
            raise ValueError(msg)

    wide_gz = repo_root / "data/derived/study_trait_profiles_wide.tsv.gz"
    wide_tsv = repo_root / "data/derived/study_trait_profiles_wide.tsv"
    wide_path = wide_gz if wide_gz.exists() else wide_tsv
    wide = pd.read_csv(wide_path, sep="\t")
    _, trait_cols, _ = retained_trait_columns(wide.columns.tolist())
    wide_t12 = paired_profiles(wide, t12)

    counts = composition_counts(wide_t12, trait_cols)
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

    inc_z = z_df[z_df["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[trait_cols]
    dec_z = z_df[z_df["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[trait_cols]
    dz_df = (inc_z - dec_z).reset_index()
    df_df = arm_c_experiment_fraction_differences(wide_t12, trait_cols, counts=counts)

    dz_m = t12.merge(dz_df, on=["study_id", "experiment_id"], validate="one_to_one")
    dz_sign_mult = np.where(dz_m["c_orient"] == orientation.REVERSED, -1.0, 1.0)
    for col in trait_cols:
        dz_m[col] = dz_m[col] * dz_sign_mult
    up_votes, down_votes = arm_c_regional_study_votes(t12, df_df, list(SHARED_14_TRAITS))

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
    ora_trait_cols = release_ora_traits(
        trait_cols, ora_wide.columns.tolist(), ttm_df.columns.tolist()
    )
    ora_sub = paired_profiles(ora_wide, t12)
    ora_sig = compute_tier12_ora_upper_global(ora_sub, ttm_df, ora_trait_cols)
    ora_t12 = ora_sig.merge(
        t12[["study_id", "experiment_id", "region", "c_orient"]],
        on=["study_id", "experiment_id"],
        how="inner",
        validate="many_to_one",
    )
    ora_t12["oriented_dir"] = np.where(
        ora_t12["c_orient"] == orientation.REVERSED,
        np.where(ora_t12["inc_dec"] == "inc", "dec", "inc"),
        ora_t12["inc_dec"],
    )

    summaries: list[RegionSummary] = []
    for reg, sys_name in REGION_ORDER:
        sub_z = dz_m[dz_m["region"] == reg]
        sub_ora = ora_t12[ora_t12["region"] == reg]
        regional_up = up_votes.loc[reg].to_dict()
        regional_down = down_votes.loc[reg].to_dict()

        inc_cands: list[TraitCall] = []
        dec_cands: list[TraitCall] = []
        means_by_id: dict[str, float] = {}

        for trait_id, label in SHARED_14_TRAITS.items():
            mean_dz = float(sub_z[trait_id].mean())
            means_by_id[trait_id] = mean_dz
            n_up = int(regional_up[trait_id])
            n_dn = int(regional_down[trait_id])
            n_scored = n_up + n_dn
            pct_up = (100.0 * n_up / n_scored) if n_scored > 0 else 50.0
            ora_inc = int(sub_ora.loc[sub_ora["oriented_dir"] == "inc", trait_id].sum())
            ora_dec = int(sub_ora.loc[sub_ora["oriented_dir"] == "dec", trait_id].sum())

            if mean_dz > 0.0 and n_up >= n_dn and n_scored >= 2:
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
                        concordant_3arm=n_up > n_dn and ora_inc > ora_dec,
                    )
                )
            elif mean_dz < 0.0 and n_up <= n_dn and n_scored >= 2:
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
                        concordant_3arm=n_up < n_dn and ora_dec > ora_inc,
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
                diseases=count_recorded_conditions(sub_z["condition"]),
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
        pal.save(png_path, format="PNG", optimize=True, dpi=img.info.get("dpi", (320, 320)))


def _cohort_caption(
    summaries: list[RegionSummary], cohort_totals: tuple[int, int, int] | None
) -> str:
    """Describe the disjoint pairs and use the validated unique totals when supplied."""
    pairs = sum(summary.comparisons for summary in summaries)
    profiles = sum(summary.profiles for summary in summaries)
    caption = f"{pairs:,} paired comparisons · {profiles:,} profiles"
    if cohort_totals is None:
        return caption
    studies, expected_pairs, diseases = cohort_totals
    if expected_pairs != pairs:
        raise ValueError("Regional pair counts disagree with the cohort total")
    return f"{studies:,} studies · {caption} · {diseases:,} condition labels"


MAIN_FIG_SIZE_IN: tuple[float, float] = (7.2, 7.8)
MAIN_AX_XLIM: tuple[float, float] = (0.0, 540.0)
MAIN_AX_YLIM: tuple[float, float] = (585.0, 0.0)


def map_bubble_radius(n_profiles: int, max_profiles: int) -> float:
    """Map regional profile count to homunculus circle radius in axis data units."""
    return float(3.8 + 8.6 * ((n_profiles / max_profiles) ** 0.45))


def map_border_width(n_condition_labels: int, max_condition_labels: int) -> float:
    """Map regional recorded condition-label count to circle stroke width in points."""
    return float(0.65 + 3.85 * ((n_condition_labels / max_condition_labels) ** 0.5))


def _build_main_oxygen_figure(
    summaries: Sequence[RegionSummary],
    *,
    cohort_totals: tuple[int, int, int] | None = None,
) -> Figure:
    """Construct the main-text 15-region figure with calibrated legend and routed leaders."""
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
                    edgecolor="#151515",
                    lw=1.4,
                    zorder=zorder,
                )
            )
        elif kind == "black":
            ax.add_patch(
                mpatches.Circle(
                    (cx, cy),
                    radius=radius,
                    facecolor="#151515",
                    edgecolor="#151515",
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
                    edgecolor="#151515",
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
                    facecolor="#151515",
                    edgecolor="none",
                    zorder=zorder + 1,
                )
            )
            ax.add_patch(
                mpatches.Circle(
                    (cx, cy),
                    radius=radius,
                    facecolor="none",
                    edgecolor="#151515",
                    lw=1.4,
                    zorder=zorder + 2,
                )
            )

    fig: Figure = plt.figure(figsize=MAIN_FIG_SIZE_IN, dpi=320, facecolor="#FFFFFF")
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0), facecolor="#FFFFFF")
    ax.set_xlim(*MAIN_AX_XLIM)
    ax.set_ylim(*MAIN_AX_YLIM)
    ax.axis("off")

    ax.text(
        16,
        24,
        f"Oxygen-axis trait shifts across {len(summaries)} human anatomical regions",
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
        _cohort_caption(list(summaries), cohort_totals),
        fontsize=7.7,
        fontfamily="DejaVu Sans",
        color=INK_MID,
        va="baseline",
        ha="left",
    )

    ax.text(
        16,
        60,
        "Direction of the paired oxygen-trait shift",
        fontsize=7.4,
        fontweight="bold",
        color=INK_DARK,
    )
    legend = (
        ("white", 21, "Facultative ↑ / anaerobe ↓"),
        ("black", 206, "Anaerobe ↑ / facultative ↓"),
        ("half", 401, "Mixed or neutral"),
    )
    for kind, symbol_x, label in legend:
        count = sum(res.oxygen_symbol == kind for res in summaries)
        draw_oxygen_circle(ax, symbol_x, 74, radius=3.8, kind=kind)
        ax.text(symbol_x + 8, 74, f"{label} ({count})", va="center", fontsize=7, color=INK_DARK)

    y_hdr = 104.0
    x_reg = 216.0
    x_system = 375.0
    x_sym = 505.0
    ax.text(
        x_reg,
        y_hdr,
        "Anatomical region",
        fontsize=8.0,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="left",
    )
    ax.text(x_system, y_hdr, "Body system", fontsize=8.0, fontweight="bold", color=INK_DARK)
    ax.text(
        x_sym,
        y_hdr,
        "Oxygen axis",
        fontsize=8.0,
        fontweight="bold",
        fontfamily="DejaVu Sans",
        color=INK_DARK,
        va="baseline",
        ha="center",
    )
    ax.plot([212, 524], [y_hdr + 4.5, y_hdr + 4.5], color="#999999", lw=0.9)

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
            edgecolor="#999999",
            lw=1.0,
            ls="--",
            zorder=2,
        )
    )
    ax.text(
        43,
        503,
        "Systemic /\nmulti-site",
        fontsize=6.6,
        color=INK_MID,
        ha="center",
        va="center",
        linespacing=1.1,
        zorder=4,
    )

    # Anatomically positioned anchors and intermediate leader waypoints in exact REGION_ORDER:
    # Head/face (0..4), chest/arm/abdomen (5..10), pelvis (11..13), systemic box (14).
    # Waypoints route every leader polyline clear of all neighboring markers and strokes.
    anchor_routes: list[tuple[tuple[float, float], tuple[tuple[float, float], ...]]] = [
        ((cx + 14.0, 129.0), ()),  # Saliva (right parotid / cheek)
        ((cx - 11.0, 121.0), ((cx + 22.0, 113.0),)),  # Ocular surface & conjunctiva (eye)
        ((cx - 5.0, 136.0), ((cx + 26.0, 147.0),)),  # Upper airway, nasal & pharynx
        ((cx + 7.0, 154.0), ()),  # Oral mucosa & tongue (oral cavity)
        ((cx - 12.0, 152.0), ((cx + 4.0, 168.0),)),  # Dental plaque & gingiva (jaw / gingiva)
        ((cx + 15.0, 208.0), ()),  # Lower airway, bronchus & lung (right lung)
        ((cx - 17.0, 224.0), ((cx + 22.0, 238.0),)),  # Breast & human milk (left breast)
        ((cx + 8.0, 250.0), ((cx + 58.0, 272.0),)),  # Stomach & esophagus (epigastrium)
        ((cx + 49.0, 294.0), ()),  # Skin (forearm)
        ((cx - 12.0, 286.0), ((cx + 30.0, 305.0),)),  # Intestinal & colorectal mucosa
        ((cx + 2.0, 318.0), ((cx + 30.0, 336.0),)),  # Feces (stool) (lower bowel)
        ((cx + 16.0, 345.0), ((cx + 32.0, 353.0),)),  # Uterine cervix & uterus (right pelvis)
        ((cx - 15.0, 352.0), ((cx + 30.0, 363.0),)),  # Urinary tract (left pelvis / bladder)
        ((cx + 0.0, 368.0), ()),  # Vagina & reproductive tract (lower central pelvis)
        ((43.0, 481.0), ()),  # Blood, neonatal & multi-site (systemic box)
    ]
    max_prof = max(s.profiles for s in summaries)
    max_dis = max(s.diseases for s in summaries)
    min_prof = min(s.profiles for s in summaries)
    min_dis = min(s.diseases for s in summaries)
    x_elbow = 194.0
    x_row_left = 210.0

    for idx, (res, ((ax_x, ax_y), waypoints), ry) in enumerate(
        zip(summaries, anchor_routes[: len(summaries)], row_centers, strict=True)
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
        ax.plot([212, 524], [y_top + row_h, y_top + row_h], color="#E4E4E4", lw=0.6, zorder=1)

        col = SYSTEM_COLORS[res.system]
        rad = map_bubble_radius(res.profiles, max_prof)
        edge_lw = map_border_width(res.diseases, max_dis)
        leader_pts = [(ax_x, ax_y), *waypoints, (x_elbow, ry), (x_row_left, ry)]
        ax.plot(
            [pt[0] for pt in leader_pts],
            [pt[1] for pt in leader_pts],
            color="#777777",
            lw=0.85,
            zorder=4,
            gid=f"anatomy-leader-{idx}",
        )
        ax.add_patch(
            mpatches.Circle(
                (ax_x, ax_y),
                radius=rad,
                facecolor=col,
                edgecolor="#151515",
                lw=edge_lw,
                zorder=6,
                gid=f"anatomy-marker-{idx}",
            )
        )

        ax.text(
            x_reg,
            ry,
            res.region,
            fontsize=8.1,
            fontweight="bold" if is_feces else "normal",
            fontfamily="DejaVu Sans",
            color=INK_DARK,
            va="center",
            ha="left",
        )
        ax.text(x_system, ry, res.system, fontsize=6.8, va="center", color=INK_DARK)
        draw_oxygen_circle(ax, x_sym, ry, radius=6.4, kind=res.oxygen_symbol)

    y_bot = y_start + len(summaries) * row_h
    ax.plot([212, 524], [y_bot + 4, y_bot + 4], color="#555555", lw=1.0)

    # Calibrated encoding key drawn at exact map body radius and stroke width scales
    y_key = y_bot + 28.0
    sorted_profs = sorted(s.profiles for s in summaries)
    sorted_dis = sorted(s.diseases for s in summaries)
    mid_prof = sorted_profs[-2] if len(sorted_profs) >= 2 else min_prof
    mid_dis = sorted_dis[-2] if len(sorted_dis) >= 2 else min_dis
    pt_to_data = (MAIN_AX_XLIM[1] - MAIN_AX_XLIM[0]) / (MAIN_FIG_SIZE_IN[0] * 72.0)

    ax.text(
        16,
        y_key,
        "Size = # profiles:",
        fontsize=6.5,
        fontweight="bold",
        color=INK_DARK,
        va="center",
        gid="legend-size-title",
    )
    for idx_p, (px, n_p) in enumerate(((105.0, min_prof), (143.0, mid_prof), (192.0, max_prof))):
        r_ex = map_bubble_radius(n_p, max_prof)
        ax.add_patch(
            mpatches.Circle(
                (px, y_key),
                radius=r_ex,
                facecolor="#D6DCE5",
                edgecolor="#151515",
                lw=1.0,
                zorder=5,
                gid=f"legend-size-{idx_p}",
            )
        )
        ax.text(
            px + r_ex + 3.6,
            y_key,
            f"{n_p:,}",
            fontsize=6.3,
            color=INK_MID,
            va="center",
            gid=f"legend-size-label-{idx_p}",
        )

    ax.text(
        262,
        y_key,
        "Border = # condition labels:",
        fontsize=6.5,
        fontweight="bold",
        color=INK_DARK,
        va="center",
        gid="legend-border-title",
    )
    border_ref_radius = 6.2
    for idx_d, (bx, n_d) in enumerate(((402.0, min_dis), (441.0, mid_dis), (485.0, max_dis))):
        lw_ex = map_border_width(n_d, max_dis)
        ax.add_patch(
            mpatches.Circle(
                (bx, y_key),
                radius=border_ref_radius,
                facecolor="#E8ECEF",
                edgecolor="#151515",
                lw=lw_ex,
                zorder=5,
                gid=f"legend-border-{idx_d}",
            )
        )
        ax.text(
            bx + border_ref_radius + 0.5 * lw_ex * pt_to_data + 3.2,
            y_key,
            f"{n_d:,}",
            fontsize=6.3,
            color=INK_MID,
            va="center",
            gid=f"legend-border-label-{idx_d}",
        )

    ax.text(
        16,
        y_bot + 58.0,
        "Open: facultative Δz ≥ 0.10 and anaerobe Δz ≤ -0.10. "
        "Filled: anaerobe Δz ≥ 0.10 and facultative Δz < 0. Half-filled: other shifts. "
        "Full counts in Table S-4.",
        fontsize=6.5,
        color=INK_MID,
        gid="legend-oxygen-note",
    )
    return fig


def render_main_oxygen_figure(
    summaries: list[RegionSummary],
    out_dir: Path,
    *,
    cohort_totals: tuple[int, int, int] | None = None,
) -> None:
    """Render streamlined main-text 15-region figure with oxygen-axis circle symbols."""
    import matplotlib.pyplot as plt

    fig = _build_main_oxygen_figure(summaries, cohort_totals=cohort_totals)
    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "anatomy_15site_main_figure.png"
    pdf_path = out_dir / "anatomy_15site_main_figure.pdf"
    fig.savefig(png_path, dpi=320, facecolor="#FFFFFF")
    fig.savefig(
        pdf_path, dpi=320, facecolor="#FFFFFF", metadata={"CreationDate": None, "ModDate": None}
    )
    plt.close(fig)
    _save_optimized_png(png_path)


def render_cooccurrence_heatmap(
    summaries: list[RegionSummary],
    out_dir: Path,
    *,
    cohort_totals: tuple[int, int, int] | None = None,
) -> tuple[list[str], np.ndarray]:
    """Render the Top-2 regional co-occurrence matrix at journal double-column width."""
    import matplotlib.patches as mpatches
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    traits_ord, cooc_ord = build_cooccurrence_matrix(summaries)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(cooc_ord, index=traits_ord, columns=traits_ord).to_csv(
        out_dir / "anatomy_15site_trait_cooccurrence_matrix.tsv",
        sep="\t",
        lineterminator="\n",
    )

    k = len(traits_ord)
    width, height = 6.65, 6.22
    bottom, side = 0.62, 4.63
    fig = plt.figure(figsize=(width, height), facecolor="white")
    ax_hm = fig.add_axes((1.82 / width, bottom / height, side / width, side / height))
    fig.text(
        0.025,
        0.965,
        "Regional co-occurrence of directional trait calls",
        fontsize=10,
        fontweight="bold",
        color=INK_DARK,
    )
    fig.text(
        0.025,
        0.93,
        f"{len(summaries)} anatomical regions · {_cohort_caption(summaries, cohort_totals)}",
        fontsize=7.0,
        color=INK_DARK,
    )
    fig.text(
        0.025,
        0.897,
        "Cells count regions sharing a pair of Top-2 calls "
        "(outlined diagonal = regions per trait). Blank cells indicate zero.",
        fontsize=6.9,
        color=INK_DARK,
    )

    vmax = int(cooc_ord.max()) if k else 1
    cmap = LinearSegmentedColormap.from_list("regional_counts", ["#EDF4F6", "#81ABBC"])
    cmap.set_under("white")
    ax_hm.imshow(cooc_ord, cmap=cmap, vmin=0.5, vmax=vmax, aspect="equal", interpolation="nearest")
    for i in range(k):
        ax_hm.add_patch(
            mpatches.Rectangle(
                (i - 0.47, i - 0.47), 0.94, 0.94, facecolor="none", edgecolor="#555555", lw=0.6
            )
        )
        for j in range(k):
            count = int(cooc_ord[i, j])
            if count:
                ax_hm.text(
                    j,
                    i,
                    str(count),
                    ha="center",
                    va="center",
                    fontsize=6.7,
                    color=INK_DARK,
                    fontweight="bold" if i == j else "normal",
                )

    colors = ["#933A19" if trait.startswith("↑") else "#164C7A" for trait in traits_ord]
    ax_hm.set_yticks(
        range(k), [f"{i + 1}  {trait}" for i, trait in enumerate(traits_ord)], fontsize=6.8
    )
    ax_hm.set_xticks(range(k), [str(i + 1) for i in range(k)], fontsize=6.7)
    ax_hm.tick_params(axis="both", length=0, pad=2)
    for label, color in zip(ax_hm.get_yticklabels(), colors, strict=True):
        label.set_color(color)
    for spine in ax_hm.spines.values():
        spine.set_edgecolor("#869399")
        spine.set_linewidth(0.6)
    ax_hm.set_xlabel(
        "Column numbers follow the trait order on the left.",
        fontsize=6.9,
        color=INK_DARK,
        labelpad=5,
    )

    png_path = out_dir / "anatomy_15site_trait_cooccurrence_heatmap.png"
    pdf_path = out_dir / "anatomy_15site_trait_cooccurrence_heatmap.pdf"
    fig.savefig(png_path, dpi=320, facecolor="white")
    fig.savefig(
        pdf_path, dpi=320, facecolor="white", metadata={"CreationDate": None, "ModDate": None}
    )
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
                        "concordance": call.concordance_label,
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
    parser.add_argument(
        "--exclude-within-patient",
        action="store_true",
        help="Exclude the within-patient comparison and write under without-within-patient/.",
    )
    args = parser.parse_args(argv)
    summaries = compute_15site_summaries(
        args.repo_root,
        ora_profiles_path=args.ora_profiles,
        taxa_matrix_path=args.taxa_matrix,
        exclude_within_patient=args.exclude_within_patient,
    )
    out_dir = (
        args.output_dir / "without-within-patient"
        if args.exclude_within_patient
        else args.output_dir
    )
    totals = COHORT_TOTALS[args.exclude_within_patient]
    render_main_oxygen_figure(summaries, out_dir, cohort_totals=totals)
    render_cooccurrence_heatmap(summaries, out_dir, cohort_totals=totals)
    export_supp_table_tsv(summaries, out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
