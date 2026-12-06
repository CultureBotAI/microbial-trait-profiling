"""Diagonal trait-cluster enrichment across anatomical sites and clinical conditions.

Follow-up to ``mtp.anatomical_15site_cooccurrence`` (#2598 / #2673). Takes the
15-region Top-2 directional trait co-occurrence dendrogram (average-linkage UPGMA
on pairwise Jaccard distance), selects the number of non-overlapping diagonal
clusters ``k`` empirically (maximizing mean Jaccard silhouette width over all
partitions with zero directional contradictions and zero singletons), projects
each cluster upstream to the 548 unique Tier 1+2 case-control studies, and tests
enrichment across:

1. Individual curated BugSigDB conditions (``>= 5`` unique studies; independent
   of cluster discovery),
2. Standardized clinical disease categories mapped 1-to-1 from all 211 Tier 1+2
   conditions and their curated ontology IDs in ``data/raw/full_dump.csv``
   (independent of cluster discovery), and
3. Body systems and anatomical regions (explicitly labeled post-selection /
   descriptive because cluster discovery used the 15-region Top-2 matrix).

Every output adheres to ``methods/biological_interpretation.md``: values measure
alignment between reported BugSigDB taxon signatures and organism-level
KG-Microbe/METPO trait annotations rather than in vivo physiological activity.
"""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.colors import TwoSlopeNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.cluster.hierarchy import cophenet, dendrogram, fcluster, leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import fisher_exact, mannwhitneyu, norm

from mtp import condition_harmonization
from mtp import contrast_orientation as orientation
from mtp.anatomical_15site_cooccurrence import (
    BLUE_DEC,
    INK_DARK,
    INK_LIGHT,
    INK_MID,
    RED_INC,
    REGION_MAP,
    REGION_ORDER,
    SHARED_14_TRAITS,
    RegionSummary,
    compute_15site_summaries,
    compute_tier12_ora_upper_global,
)
from mtp.enrichment_stats import benjamini_hochberg
from mtp.trait_guilds import MEDIADIVE_MARKER

MIN_CONDITION_STUDIES = 5
MIN_CATEGORY_STUDIES = 5
BH_ALPHA = 0.05

# Complete 1-to-1 clinical disease category map for all 211 conditions present in
# the 548-study Tier 1+2 human case-control corpus (traceable to Condition and
# EFO ID columns in data/raw/full_dump.csv).
CONDITION_CATEGORY_MAP: dict[str, str] = {
    # Neoplasms & cancer
    "Colorectal cancer": "Neoplasms & cancer",
    "Colorectal adenoma": "Neoplasms & cancer",
    "Breast cancer": "Neoplasms & cancer",
    "Pancreatic carcinoma": "Neoplasms & cancer",
    "Gastric cancer": "Neoplasms & cancer",
    "Squamous cell carcinoma": "Neoplasms & cancer",
    "Oral squamous cell carcinoma": "Neoplasms & cancer",
    "Lung cancer": "Neoplasms & cancer",
    "Cervical cancer": "Neoplasms & cancer",
    "Esophageal cancer": "Neoplasms & cancer",
    "Colorectal carcinoma": "Neoplasms & cancer",
    "Esophageal squamous cell carcinoma": "Neoplasms & cancer",
    "Gastric adenocarcinoma": "Neoplasms & cancer",
    "Cervical glandular intraepithelial neoplasia": "Neoplasms & cancer",
    "Hepatocellular carcinoma": "Neoplasms & cancer",
    "Prostate cancer": "Neoplasms & cancer",
    "Head and neck carcinoma": "Neoplasms & cancer",
    "Endometrial cancer": "Neoplasms & cancer",
    "Multiple myeloma": "Neoplasms & cancer",
    "Head and neck squamous cell carcinoma": "Neoplasms & cancer",
    "Acute lymphoblastic leukemia": "Neoplasms & cancer",
    "Digestive system cancer": "Neoplasms & cancer",
    "Colon carcinoma": "Neoplasms & cancer",
    "Colorectal adenocarcinoma": "Neoplasms & cancer",
    "Colorectal Gastrointestinal Stromal Tumor": "Neoplasms & cancer",
    "Colorectal cancer,Diabetes mellitus": "Neoplasms & cancer",
    "Bladder carcinoma": "Neoplasms & cancer",
    "Cancer": "Neoplasms & cancer",
    "Breast ductal carcinoma in situ": "Neoplasms & cancer",
    "Cervical carcinoma": "Neoplasms & cancer",
    "Cervical glandular intraepithelial neoplasia,Cervical cancer": "Neoplasms & cancer",
    "Cervical squamous cell carcinoma": "Neoplasms & cancer",
    "Breast carcinoma": "Neoplasms & cancer",
    "Glioma": "Neoplasms & cancer",
    "Genital neoplasm, female": "Neoplasms & cancer",
    "Nasopharyngeal squamous cell carcinoma": "Neoplasms & cancer",
    "Intestinal polyp": "Neoplasms & cancer",
    "Hyperplastic Polyp": "Neoplasms & cancer",
    "Ovarian cancer": "Neoplasms & cancer",
    "Peutz-Jeghers Polyp": "Neoplasms & cancer",
    "Pituitary Gland Adenoma": "Neoplasms & cancer",
    "Oral leukoplakia": "Neoplasms & cancer",
    "Thyroid carcinoma": "Neoplasms & cancer",
    "Tongue neoplasm": "Neoplasms & cancer",
    # Infectious & viral diseases
    "COVID-19": "Infectious & viral diseases",
    "HIV infection": "Infectious & viral diseases",
    "Human papilloma virus infection": "Infectious & viral diseases",
    "Human immunodeficiency virus": "Infectious & viral diseases",
    "Chronic hepatitis B virus infection": "Infectious & viral diseases",
    "Pneumonia": "Infectious & viral diseases",
    "Chronic hepatitis C virus infection": "Infectious & viral diseases",
    "Bacterial vaginosis": "Infectious & viral diseases",
    "Chlamydia trachomatis": "Infectious & viral diseases",
    "Chlamydia trachomatis infectious disease": "Infectious & viral diseases",
    "Blastocystis hominis infectious disease": "Infectious & viral diseases",
    "Helminthiasis": "Infectious & viral diseases",
    "Helicobacter pylori": "Infectious & viral diseases",
    "Hepatitis": "Infectious & viral diseases",
    "Human papillomavirus": "Infectious & viral diseases",
    "HIV mother to child transmission": "Infectious & viral diseases",
    "Parasitic infection": "Infectious & viral diseases",
    "Pulmonary tuberculosis": "Infectious & viral diseases",
    "SARS-CoV-2-related disease": "Infectious & viral diseases",
    "Respiratory tract infectious disease": "Infectious & viral diseases",
    "Respiratory Syncytial Virus Infection": "Infectious & viral diseases",
    "Schistosomiasis": "Infectious & viral diseases",
    "SARS coronavirus": "Infectious & viral diseases",
    "Streptococcal infection": "Infectious & viral diseases",
    "Urinary tract infection": "Infectious & viral diseases",
    "Vulvovaginal candidiasis": "Infectious & viral diseases",
    # Metabolic & endocrine disorders
    "Obesity": "Metabolic & endocrine",
    "Type II diabetes mellitus": "Metabolic & endocrine",
    "Gestational diabetes": "Metabolic & endocrine",
    "Type I diabetes mellitus": "Metabolic & endocrine",
    "Non-alcoholic fatty liver disease": "Metabolic & endocrine",
    "Diabetes mellitus": "Metabolic & endocrine",
    "Prediabetes syndrome": "Metabolic & endocrine",
    "Diabetic retinopathy": "Metabolic & endocrine",
    "Diabetic neuropathy": "Metabolic & endocrine",
    "Autoimmune type 1 diabetes": "Metabolic & endocrine",
    "Hashimoto's thyroiditis": "Metabolic & endocrine",
    "Graves disease": "Metabolic & endocrine",
    "Malnutrition": "Metabolic & endocrine",
    "Hyperglycemia": "Metabolic & endocrine",
    "Hypertriglyceridemia": "Metabolic & endocrine",
    "Hypothyroidism": "Metabolic & endocrine",
    "Non-alcoholic steatohepatitis": "Metabolic & endocrine",
    "Phenylketonuria": "Metabolic & endocrine",
    "Postmenopausal osteoporosis": "Metabolic & endocrine",
    "Rare dyslipidemia,Polycystic ovary syndrome": "Metabolic & endocrine",
    # Neurological & neuropsychiatric
    "Parkinson's disease": "Neurological & psychiatric",
    "Schizophrenia": "Neurological & psychiatric",
    "Multiple sclerosis": "Neurological & psychiatric",
    "Autism": "Neurological & psychiatric",
    "Alzheimer's disease": "Neurological & psychiatric",
    "Major depressive disorder": "Neurological & psychiatric",
    "Chronic fatigue syndrome": "Neurological & psychiatric",
    "Depressive disorder": "Neurological & psychiatric",
    "Autism spectrum disorder": "Neurological & psychiatric",
    "Attention deficit-hyperactivity disorder": "Neurological & psychiatric",
    "Attention deficit hyperactivity disorder": "Neurological & psychiatric",
    "Amyotrophic lateral sclerosis": "Neurological & psychiatric",
    "Encephalitis": "Neurological & psychiatric",
    "Down syndrome": "Neurological & psychiatric",
    "Dementia": "Neurological & psychiatric",
    "Chronic inflammatory demyelinating polyradiculoneuropathy": "Neurological & psychiatric",
    "Bipolar disorder": "Neurological & psychiatric",
    "Anorexia nervosa": "Neurological & psychiatric",
    "Anxiety": "Neurological & psychiatric",
    "Fibromyalgia": "Neurological & psychiatric",
    "Mood disorder": "Neurological & psychiatric",
    "Lewy body dementia": "Neurological & psychiatric",
    "Neuromyelitis optica": "Neurological & psychiatric",
    "Relapsing-remitting multiple sclerosis": "Neurological & psychiatric",
    "Spinal cord injury": "Neurological & psychiatric",
    "Social anxiety disorder": "Neurological & psychiatric",
    "Sleep Disorder": "Neurological & psychiatric",
    "Schizophrenia,Metabolic syndrome": "Neurological & psychiatric",
    "Unipolar depression": "Neurological & psychiatric",
    # Inflammatory bowel disease (IBD)
    "Ulcerative colitis": "Inflammatory bowel disease",
    "Crohn's disease": "Inflammatory bowel disease",
    # Functional & other GI
    "Irritable bowel syndrome": "Functional & other GI",
    "Chronic constipation": "Functional & other GI",
    "Constipation": "Functional & other GI",
    "Diarrhea": "Functional & other GI",
    "Cholestasis": "Functional & other GI",
    "Autoimmune Hepatitis": "Functional & other GI",
    "Necrotizing enterocolitis": "Functional & other GI",
    "Mucositis": "Functional & other GI",
    "Peptic esophagitis": "Functional & other GI",
    # Allergic & respiratory
    "Asthma": "Allergic & respiratory",
    "Food allergy": "Allergic & respiratory",
    "Allergic rhinitis": "Allergic & respiratory",
    "Chronic obstructive pulmonary disease": "Allergic & respiratory",
    "Milk allergic reaction": "Allergic & respiratory",
    "Abnormality of the respiratory system": "Allergic & respiratory",
    "Egg allergy": "Allergic & respiratory",
    "Asthma,Allergic rhinitis,Food allergy,Dermatitis": "Allergic & respiratory",
    "Atopic asthma": "Allergic & respiratory",
    "Allergic asthma": "Allergic & respiratory",
    "Food allergy,Dermatitis": "Allergic & respiratory",
    "Obstructive sleep apnea": "Allergic & respiratory",
    # Dermatologic & cutaneous
    "Psoriasis": "Dermatologic & cutaneous",
    "Atopic eczema": "Dermatologic & cutaneous",
    "Eczema": "Dermatologic & cutaneous",
    "Acne": "Dermatologic & cutaneous",
    "Vitiligo": "Dermatologic & cutaneous",
    "Hidradenitis suppurativa": "Dermatologic & cutaneous",
    "Pemphigus vulgaris": "Dermatologic & cutaneous",
    "Psoriasis vulgaris": "Dermatologic & cutaneous",
    "Pruritus": "Dermatologic & cutaneous",
    "Rosacea": "Dermatologic & cutaneous",
    # Autoimmune & musculoskeletal
    "Rheumatoid arthritis": "Autoimmune & musculoskeletal",
    "Autoimmune disease": "Autoimmune & musculoskeletal",
    "Arthritis": "Autoimmune & musculoskeletal",
    "Graft versus host disease": "Autoimmune & musculoskeletal",
    "Common variable immunodeficiency": "Autoimmune & musculoskeletal",
    "Behcet's syndrome": "Autoimmune & musculoskeletal",
    "Ankylosing spondylitis": "Autoimmune & musculoskeletal",
    "Anterior uveitis,Ankylosing spondylitis": "Autoimmune & musculoskeletal",
    "Henoch-Schoenlein purpura": "Autoimmune & musculoskeletal",
    "Juvenile idiopathic arthritis": "Autoimmune & musculoskeletal",
    "Osteoarthritis,Rheumatoid arthritis": "Autoimmune & musculoskeletal",
    "Sjogren syndrome": "Autoimmune & musculoskeletal",
    "Systemic lupus erythematosus": "Autoimmune & musculoskeletal",
    # Reproductive & obstetric
    "Polycystic ovary syndrome": "Reproductive & obstetric",
    "Endometriosis": "Reproductive & obstetric",
    "Spontaneous preterm birth": "Reproductive & obstetric",
    "Preterm premature rupture of the membranes": "Reproductive & obstetric",
    "Premature birth": "Reproductive & obstetric",
    "Vulvovaginitis": "Reproductive & obstetric",
    "Cervix erosion": "Reproductive & obstetric",
    "Adenomyosis": "Reproductive & obstetric",
    "Overactive bladder": "Reproductive & obstetric",
    "Vaginitis": "Reproductive & obstetric",
    # Renal & urologic
    "Chronic kidney disease": "Renal & urologic",
    "Chronic kidney disease,Stage 5 chronic kidney disease": "Renal & urologic",
    "Nephrolithiasis": "Renal & urologic",
    "Kidney disease": "Renal & urologic",
    "Nephrolithiasis,Urolithiasis": "Renal & urologic",
    "Urolithiasis,Nephrolithiasis": "Renal & urologic",
    # Oral & periodontal
    "Periodontitis": "Oral & periodontal",
    "Gingivitis": "Oral & periodontal",
    "Dental fluorosis": "Oral & periodontal",
    "Chronic periodontitis": "Oral & periodontal",
    "Aggressive periodontitis": "Oral & periodontal",
    "Halitosis": "Oral & periodontal",
    # Ocular & sensory
    "Dry eye syndrome": "Ocular & sensory",
    "Glaucoma": "Ocular & sensory",
    "Anterior uveitis": "Ocular & sensory",
    "Meibomian cyst": "Ocular & sensory",
    "Keratoconjunctivitis": "Ocular & sensory",
    "Graves ophthalmopathy": "Ocular & sensory",
    "Open-angle glaucoma": "Ocular & sensory",
    # Cardiovascular, hematologic & other
    "Hypertension": "Cardiovascular & other",
    "Iron deficiency anemia": "Cardiovascular & other",
    "Stroke": "Cardiovascular & other",
    "Ischemic stroke": "Cardiovascular & other",
    "Coronary artery disease": "Cardiovascular & other",
    "Cardiovascular disease": "Cardiovascular & other",
    "Cerebral infarction": "Cardiovascular & other",
    "Atrial fibrillation": "Cardiovascular & other",
    "Anemia": "Cardiovascular & other",
    "Essential thrombocythemia": "Cardiovascular & other",
    "Clinical treatment": "Cardiovascular & other",
    "Health trait": "Cardiovascular & other",
    "Exercise": "Cardiovascular & other",
    "Neonatal jaundice": "Cardiovascular & other",
    "Multiple chemical sensitivity": "Cardiovascular & other",
    "Metabolic toxicity": "Cardiovascular & other",
    "Inflammation": "Cardiovascular & other",
}

CLUSTER_PALETTE: tuple[str, ...] = (
    "#C0392B",
    "#2471A3",
    "#1E8449",
    "#B7950B",
    "#7D3C98",
    "#D35400",
    "#17A589",
    "#5D6D7E",
    "#AF7AC5",
    "#2E86C1",
)


@dataclass(frozen=True)
class ClusterCutMetric:
    """Validation metrics for one candidate cut ``k`` on the UPGMA/Jaccard tree."""

    k: int
    cut_distance: float
    merge_gap: float
    cophenetic_r: float
    mean_silhouette: float
    n_contradictions: int
    n_singletons: int
    min_size: int
    max_size: int
    mean_within_jaccard: float
    mean_between_jaccard: float
    within_between_ratio: float
    admissible: bool


@dataclass(frozen=True)
class DiagonalCluster:
    """One non-overlapping contiguous trait cluster along the heatmap diagonal."""

    cluster_id: str
    short_name: str
    start_idx: int
    end_idx: int
    directional_traits: tuple[str, ...]
    trait_ids: tuple[str, ...]
    signs: tuple[int, ...]


@dataclass(frozen=True)
class StudyCohortData:
    """Study-level Tier 1+2 cohort matrices for cluster scoring and enrichment."""

    study_dz: pd.DataFrame
    study_ora_net: pd.DataFrame
    study_conditions: dict[str, set[str]]
    study_categories: dict[str, set[str]]
    study_regions: dict[str, set[str]]
    study_systems: dict[str, set[str]]
    study_region_dz: pd.DataFrame
    study_region_conditions: dict[tuple[str, str], set[str]]
    study_region_categories: dict[tuple[str, str], set[str]]
    condition_ontology: dict[str, str]


def _mean_silhouette_precomputed(dist_matrix: np.ndarray, labels: np.ndarray) -> float:
    """Compute mean silhouette width from a symmetric precomputed distance matrix."""
    n = len(labels)
    if n < 2:
        return 0.0
    unique_labels = np.unique(labels)
    if len(unique_labels) < 2 or len(unique_labels) >= n:
        return 0.0
    scores = np.zeros(n, dtype=float)
    for idx in range(n):
        same = [j for j in range(n) if labels[j] == labels[idx] and j != idx]
        if not same:
            scores[idx] = 0.0
            continue
        a_val = float(np.mean([dist_matrix[idx, j] for j in same]))
        b_val = min(
            float(np.mean([dist_matrix[idx, j] for j in range(n) if labels[j] == cl]))
            for cl in unique_labels
            if cl != labels[idx]
        )
        denom = max(a_val, b_val)
        scores[idx] = (b_val - a_val) / denom if denom > 0.0 else 0.0
    return float(np.mean(scores))


def _count_directional_contradictions(
    ordered_traits: Sequence[str],
    labels_in_order: Sequence[int],
) -> int:
    """Count distinct traits whose ``↑`` and ``↓`` forms fall inside the same cluster."""
    by_cluster: dict[int, list[str]] = {}
    for dt, cl in zip(ordered_traits, labels_in_order, strict=True):
        by_cluster.setdefault(int(cl), []).append(dt)
    total = 0
    for members in by_cluster.values():
        ups = {t[2:] for t in members if t.startswith("↑ ")}
        dns = {t[2:] for t in members if t.startswith("↓ ")}
        total += len(ups & dns)
    return total


def build_dendrogram_and_metrics(
    summaries: list[RegionSummary],
    max_k_eval: int = 12,
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, list[ClusterCutMetric]]:
    """Build the 15 x N directional-trait Jaccard UPGMA tree and validate cuts ``k``."""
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
    d_vec = pdist(incidence.T, metric="jaccard")
    dist_matrix = squareform(d_vec)
    sim_matrix = 1.0 - dist_matrix
    z_tree = linkage(d_vec, method="average")
    coph_r, _ = cophenet(z_tree, d_vec)
    leaf_order = leaves_list(z_tree)
    ordered_traits = [all_traits[int(i)] for i in leaf_order]
    ordered_cooc = cooc[np.ix_(leaf_order, leaf_order)]

    n_traits = len(all_traits)
    upper_k = min(max_k_eval, n_traits - 1)
    metrics: list[ClusterCutMetric] = []
    for k in range(2, upper_k + 1):
        labels = fcluster(z_tree, t=k, criterion="maxclust")
        ordered_labels = [int(labels[int(i)]) for i in leaf_order]
        sil = _mean_silhouette_precomputed(dist_matrix, labels)
        contras = _count_directional_contradictions(ordered_traits, ordered_labels)
        counts = pd.Series(labels).value_counts()
        n_sing = int((counts == 1).sum())
        in_sims: list[float] = []
        out_sims: list[float] = []
        for i in range(n_traits):
            for j in range(i + 1, n_traits):
                if labels[i] == labels[j]:
                    in_sims.append(float(sim_matrix[i, j]))
                else:
                    out_sims.append(float(sim_matrix[i, j]))
        mean_in = float(np.mean(in_sims)) if in_sims else 0.0
        mean_out = float(np.mean(out_sims)) if out_sims else 0.0
        ratio = mean_in / mean_out if mean_out > 0.0 else float("inf")
        merge_idx = n_traits - k
        cut_d = float(z_tree[merge_idx, 2])
        prev_d = float(z_tree[merge_idx - 1, 2]) if merge_idx > 0 else 0.0
        gap = cut_d - prev_d
        metrics.append(
            ClusterCutMetric(
                k=k,
                cut_distance=cut_d,
                merge_gap=gap,
                cophenetic_r=float(coph_r),
                mean_silhouette=sil,
                n_contradictions=contras,
                n_singletons=n_sing,
                min_size=int(counts.min()),
                max_size=int(counts.max()),
                mean_within_jaccard=mean_in,
                mean_between_jaccard=mean_out,
                within_between_ratio=ratio,
                admissible=(contras == 0 and n_sing == 0),
            )
        )
    return ordered_traits, ordered_cooc, z_tree, leaf_order, metrics


def select_empirical_k(metrics: Sequence[ClusterCutMetric]) -> int:
    """Select ``k`` maximizing silhouette width among contradiction-free, zero-singleton cuts."""
    admissible = [m for m in metrics if m.admissible]
    if not admissible:
        msg = "No admissible cluster cut satisfies zero contradictions and zero singletons"
        raise ValueError(msg)
    best = max(admissible, key=lambda m: (m.mean_silhouette, m.within_between_ratio))
    return best.k


def _make_cluster_short_name(cluster_id: str, members: Sequence[str]) -> str:
    """Build a concise descriptive label from a cluster's top directional traits."""
    abbrevs = {
        "Facultative (aer./anaer.)": "Facultative",
        "Obligately anaerobic": "Oblig. anaer.",
        "Cellulose catabolism": "Cellulose",
        "Xylan catabolism": "Xylan",
        "Lignin catabolism": "Lignin",
        "Arsenate reduction": "Arsenate",
        "Thiosulfate oxid.": "Thiosulfate",
        "High temp. optimum": "High temp.",
        "Mod. halophilic": "Halophilic",
        "Coccus shaped": "Coccus",
        "Sphere shaped": "Sphere",
    }
    short_parts = [f"{m[:2]}{abbrevs.get(m[2:], m[2:])}" for m in members[:2]]
    suffix = f" (+{len(members) - 2})" if len(members) > 2 else ""
    return f"{cluster_id}: {' / '.join(short_parts)}{suffix}"


def extract_diagonal_clusters(
    ordered_traits: Sequence[str],
    z_tree: np.ndarray,
    leaf_order: np.ndarray,
    k: int,
) -> list[DiagonalCluster]:
    """Extract contiguous non-overlapping diagonal clusters for tree cut ``k``."""
    raw_labels = fcluster(z_tree, t=k, criterion="maxclust")
    ordered_labels = [int(raw_labels[int(i)]) for i in leaf_order]
    label_to_id = {v: tid for tid, v in SHARED_14_TRAITS.items()}

    clusters: list[DiagonalCluster] = []
    pos = 0
    cluster_num = 1
    while pos < len(ordered_traits):
        cur_label = ordered_labels[pos]
        end = pos
        while end + 1 < len(ordered_traits) and ordered_labels[end + 1] == cur_label:
            end += 1
        members = tuple(ordered_traits[pos : end + 1])
        tids = tuple(label_to_id[m[2:]] for m in members)
        signs = tuple(1 if m.startswith("↑ ") else -1 for m in members)
        cid = f"C{cluster_num}"
        clusters.append(
            DiagonalCluster(
                cluster_id=cid,
                short_name=_make_cluster_short_name(cid, members),
                start_idx=pos,
                end_idx=end,
                directional_traits=members,
                trait_ids=tids,
                signs=signs,
            )
        )
        cluster_num += 1
        pos = end + 1
    return clusters


def build_study_level_cohort(
    repo_root: Path,
    *,
    ora_profiles_path: Path | None = None,
    taxa_matrix_path: Path | None = None,
) -> StudyCohortData:
    """Load and orient the 548-study Tier 1+2 corpus for study-level enrichment."""
    raw_dump = repo_root / "data/raw/full_dump.csv"
    records = orientation.read_experiment_records(raw_dump)
    classes = {k: orientation.classify(r) for k, r in records.items()}

    raw_cond_efo = (
        pd.read_csv(raw_dump, skiprows=1, usecols=["Condition", "EFO ID"], low_memory=False)
        .dropna(subset=["Condition"])
        .drop_duplicates(subset=["Condition"])
    )
    condition_ontology = {
        str(row["Condition"]): str(row["EFO ID"])
        for _, row in raw_cond_efo.iterrows()
        if pd.notna(row["EFO ID"])
    }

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
        exp[
            [
                "study_id",
                "experiment_id",
                "group_0_name",
                "group_1_name",
                "c_class",
                "c_type",
                "c_tier",
                "c_orient",
            ]
        ],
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
        missing_sites = sorted(t12.loc[t12["region"].isna(), "body_site"].unique())
        msg = f"Unmapped body_site values in Tier 1+2 corpus: {missing_sites}"
        raise ValueError(msg)
    region_to_system = dict(REGION_ORDER)
    t12["system"] = t12["region"].map(region_to_system)
    t12["category"] = t12["condition"].map(CONDITION_CATEGORY_MAP)
    if t12["category"].isna().any():
        missing_conds = sorted(t12.loc[t12["category"].isna(), "condition"].unique())
        msg = f"Unmapped condition values in Tier 1+2 corpus: {missing_conds}"
        raise ValueError(msg)

    wide_gz = repo_root / "data/derived/study_trait_profiles_wide.tsv.gz"
    wide_tsv = repo_root / "data/derived/study_trait_profiles_wide.tsv"
    wide = pd.read_csv(wide_gz if wide_gz.exists() else wide_tsv, sep="\t")
    trait_cols = [
        c
        for c in wide.columns
        if c not in ("study_id", "experiment_id", "inc_dec", "taxa_count")
        and MEDIADIVE_MARKER not in c.lower()
    ]
    key_df = t12[["study_id", "experiment_id"]].drop_duplicates()
    wide_t12 = wide.merge(key_df, on=["study_id", "experiment_id"], how="inner")

    x_raw = wide_t12[trait_cols].to_numpy(dtype=float)
    row_sum = x_raw.sum(axis=1, keepdims=True)
    row_sum[row_sum == 0.0] = 1.0
    log_f = np.log1p(1000.0 * (x_raw / row_sum))
    sd = log_f.std(axis=0, ddof=0)
    sd[sd == 0.0] = 1.0
    z_mat = (log_f - log_f.mean(axis=0)) / sd

    declared = list(SHARED_14_TRAITS.keys())
    z_df = pd.concat(
        [
            wide_t12[["study_id", "experiment_id", "inc_dec"]].reset_index(drop=True),
            pd.DataFrame(z_mat, columns=trait_cols)[declared],
        ],
        axis=1,
    )
    inc_z = z_df[z_df["inc_dec"] == "inc"].set_index(["study_id", "experiment_id"])[declared]
    dec_z = z_df[z_df["inc_dec"] == "dec"].set_index(["study_id", "experiment_id"])[declared]
    dz_df = (inc_z - dec_z).reset_index()

    dz_m = t12[
        [
            "study_id",
            "experiment_id",
            "group_0_name",
            "group_1_name",
            "region",
            "system",
            "condition",
            "category",
            "c_orient",
        ]
    ].merge(dz_df, on=["study_id", "experiment_id"])
    sign_mult = np.where(dz_m["c_orient"] == orientation.REVERSED, -1.0, 1.0)
    for col in declared:
        dz_m[col] = dz_m[col] * sign_mult

    # Apply repository-wide HIV harmonization & contrast scoping (#2605, #2675):
    # individual conditions harmonize HIV labels (hiv_vs_control paired contrasts only),
    # while clinical disease groups follow condition_harmonization.GROUPS_HIV_VS_CONTROL_ONLY.
    cond_dz_m = condition_harmonization.condition_strata(dz_m, unit="paired")
    cat_dz_m = condition_harmonization.group_strata(dz_m, unit="paired")

    # Arm B Tier 1+2 ORA hits per study (net inc - dec hits per trait)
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
    ora_sig = compute_tier12_ora_upper_global(ora_sub, ttm_df, ora_trait_cols)
    ora_m = ora_sig.merge(
        t12[["study_id", "experiment_id", "c_orient"]],
        on=["study_id", "experiment_id"],
        how="inner",
    )
    ora_m["oriented_sign"] = np.where(
        (ora_m["inc_dec"] == "inc") ^ (ora_m["c_orient"] == orientation.REVERSED),
        1,
        -1,
    )
    signed_ora = pd.DataFrame(
        {col: ora_m[col].astype(int) * ora_m["oriented_sign"] for col in declared}
    )
    signed_ora["study_id"] = ora_m["study_id"].to_numpy()
    study_ora_net = signed_ora.groupby("study_id")[declared].sum()

    study_dz = dz_m.groupby("study_id")[declared].mean()
    study_ora_net = study_ora_net.reindex(study_dz.index, fill_value=0)

    study_conditions: dict[str, set[str]] = {str(sid): set() for sid in study_dz.index}
    for sid, grp in cond_dz_m.groupby("study_id"):
        study_conditions[str(sid)] = set(grp["condition"].astype(str))
    study_categories: dict[str, set[str]] = {str(sid): set() for sid in study_dz.index}
    for sid, grp in cat_dz_m.groupby("study_id"):
        study_categories[str(sid)] = set(grp["category"].astype(str))
    study_regions = {
        str(sid): set(grp["region"].astype(str)) for sid, grp in dz_m.groupby("study_id")
    }
    study_systems = {
        str(sid): set(grp["system"].astype(str)) for sid, grp in dz_m.groupby("study_id")
    }

    study_region_dz = dz_m.groupby(["study_id", "region"])[declared].mean()
    study_region_conditions: dict[tuple[str, str], set[str]] = {
        (str(k[0]), str(k[1])): set() for k in study_region_dz.index
    }
    for k, grp in cond_dz_m.groupby(["study_id", "region"]):
        study_region_conditions[(str(k[0]), str(k[1]))] = set(grp["condition"].astype(str))
    study_region_categories: dict[tuple[str, str], set[str]] = {
        (str(k[0]), str(k[1])): set() for k in study_region_dz.index
    }
    for k, grp in cat_dz_m.groupby(["study_id", "region"]):
        study_region_categories[(str(k[0]), str(k[1]))] = set(grp["category"].astype(str))

    return StudyCohortData(
        study_dz=study_dz,
        study_ora_net=study_ora_net,
        study_conditions=study_conditions,
        study_categories=study_categories,
        study_regions=study_regions,
        study_systems=study_systems,
        study_region_dz=study_region_dz,
        study_region_conditions=study_region_conditions,
        study_region_categories=study_region_categories,
        condition_ontology=condition_ontology,
    )


def compute_cluster_study_scores(
    dz_table: pd.DataFrame,
    cluster: DiagonalCluster,
) -> tuple[pd.Series, pd.Series]:
    """Compute continuous sign-aligned cluster score and binary activation per row."""
    cols = [
        float(sgn) * dz_table[tid].to_numpy(dtype=float)
        for tid, sgn in zip(cluster.trait_ids, cluster.signs, strict=True)
    ]
    mat = np.column_stack(cols)
    mean_score = pd.Series(mat.mean(axis=1), index=dz_table.index, dtype=float)
    frac_pos = (mat > 0.0).mean(axis=1)
    active = pd.Series((mean_score.to_numpy() > 0.0) & (frac_pos >= 0.5), index=dz_table.index)
    return mean_score, active


def compute_cluster_ora_activation(
    ora_net_table: pd.DataFrame,
    cluster: DiagonalCluster,
) -> pd.Series:
    """Return whether each study has positive net Arm B Tier 1+2 ORA alignment for ``cluster``."""
    cols = [
        int(sgn) * ora_net_table[tid].to_numpy(dtype=int)
        for tid, sgn in zip(cluster.trait_ids, cluster.signs, strict=True)
    ]
    net_sum = np.column_stack(cols).sum(axis=1)
    return pd.Series(net_sum > 0, index=ora_net_table.index)


def cochran_mantel_haenszel_greater(
    strata_tables: Sequence[tuple[int, int, int, int]],
) -> tuple[float, float]:
    """Compute stratified 2x2 CMH common odds ratio and upper-tail p-value.

    Each stratum tuple is ``(a, b, c, d)`` where ``a`` = active & in-group,
    ``b`` = inactive & in-group, ``c`` = active & out-group, ``d`` = inactive & out-group.
    """
    num_or = 0.0
    den_or = 0.0
    sum_diff = 0.0
    sum_var = 0.0
    for a, b, c, d in strata_tables:
        n = a + b + c + d
        if n <= 1:
            continue
        r1 = a + b
        r2 = c + d
        c1 = a + c
        c2 = b + d
        if r1 == 0 or r2 == 0 or c1 == 0 or c2 == 0:
            continue
        num_or += (a * d) / n
        den_or += (b * c) / n
        expected = (r1 * c1) / n
        var = (r1 * r2 * c1 * c2) / ((n**2) * (n - 1))
        sum_diff += a - expected
        sum_var += var

    cmh_or = (num_or / den_or) if den_or > 0.0 else (float("inf") if num_or > 0.0 else float("nan"))
    if sum_var <= 0.0:
        return cmh_or, 1.0
    # Upper-tail continuity-corrected CMH Z-statistic
    z_stat = (
        (sum_diff - 0.5) / float(np.sqrt(sum_var))
        if sum_diff > 0.5
        else sum_diff / float(np.sqrt(sum_var))
    )
    p_val = float(norm.sf(z_stat))
    return cmh_or, p_val


def _test_group_enrichment(
    cohort: StudyCohortData,
    clusters: Sequence[DiagonalCluster],
    group_names: Sequence[str],
    study_membership: dict[str, set[str]],
    *,
    strata_membership: dict[tuple[str, str], set[str]] | None = None,
    group_col: str,
    post_selection: bool = False,
    group_kind_map: Mapping[str, str] | None = None,
    extra_meta: Mapping[str, Mapping[str, object]] | None = None,
) -> pd.DataFrame:
    """Evaluate study-level MWU, Fisher, stratified CMH, and Arm B ORA across clusters."""
    study_ids = [str(s) for s in cohort.study_dz.index]
    regions = [r for r, _ in REGION_ORDER]
    rows: list[dict[str, object]] = []

    for cluster in clusters:
        sc, active = compute_cluster_study_scores(cohort.study_dz, cluster)
        ora_active = compute_cluster_ora_activation(cohort.study_ora_net, cluster)
        sr_active = (
            compute_cluster_study_scores(cohort.study_region_dz, cluster)[1]
            if strata_membership is not None
            else None
        )
        n_active_total = int(active.sum())
        n_ora_total = int(ora_active.sum())

        for gname in group_names:
            in_mask = np.asarray([gname in study_membership[sid] for sid in study_ids], dtype=bool)
            n_in = int(in_mask.sum())
            n_out = len(study_ids) - n_in
            if n_in == 0 or n_out == 0:
                continue
            x_in = sc.to_numpy()[in_mask]
            x_out = sc.to_numpy()[~in_mask]
            u_stat, mwu_p = mannwhitneyu(x_in, x_out, alternative="greater")
            r_rb = float(2.0 * u_stat / (n_in * n_out) - 1.0)

            act_arr = active.to_numpy(dtype=bool)
            a = int(np.sum(act_arr & in_mask))
            b = int(np.sum((~act_arr) & in_mask))
            c = int(np.sum(act_arr & (~in_mask)))
            d = int(np.sum((~act_arr) & (~in_mask)))
            fisher_or, fisher_p = fisher_exact([[a, b], [c, d]], alternative="greater")

            ora_arr = ora_active.to_numpy(dtype=bool)
            oa = int(np.sum(ora_arr & in_mask))
            ob = int(np.sum((~ora_arr) & in_mask))
            oc = int(np.sum(ora_arr & (~in_mask)))
            od = int(np.sum((~ora_arr) & (~in_mask)))
            ora_or, ora_p = fisher_exact([[oa, ob], [oc, od]], alternative="greater")

            cmh_or = float("nan")
            cmh_p = float("nan")
            if strata_membership is not None and sr_active is not None:
                strata_tables: list[tuple[int, int, int, int]] = []
                sr_index = list(sr_active.index)
                sr_vals = sr_active.to_numpy(dtype=bool)
                for reg in regions:
                    reg_indices = [idx for idx, (_, r_name) in enumerate(sr_index) if r_name == reg]
                    if not reg_indices:
                        continue
                    sa = sb = sc_cnt = sd = 0
                    for idx in reg_indices:
                        key = (str(sr_index[idx][0]), str(sr_index[idx][1]))
                        is_in = gname in strata_membership[key]
                        is_act = bool(sr_vals[idx])
                        if is_act and is_in:
                            sa += 1
                        elif (not is_act) and is_in:
                            sb += 1
                        elif is_act and (not is_in):
                            sc_cnt += 1
                        else:
                            sd += 1
                    strata_tables.append((sa, sb, sc_cnt, sd))
                cmh_or, cmh_p = cochran_mantel_haenszel_greater(strata_tables)

            row: dict[str, object] = {
                "cluster_id": cluster.cluster_id,
                "cluster_name": cluster.short_name,
                "cluster_size": len(cluster.directional_traits),
                "cluster_active_studies": n_active_total,
                "cluster_ora_studies": n_ora_total,
                group_col: gname,
                "n_studies": n_in,
                "median_score_in": round(float(np.median(x_in)), 4),
                "median_score_out": round(float(np.median(x_out)), 4),
                "rank_biserial_r": round(r_rb, 4),
                "mwu_p": float(mwu_p),
                "active_in": a,
                "fisher_or": round(float(fisher_or), 4) if np.isfinite(fisher_or) else float("inf"),
                "fisher_p": float(fisher_p),
                "cmh_anatomy_or": (round(float(cmh_or), 4) if np.isfinite(cmh_or) else cmh_or),
                "cmh_anatomy_p": float(cmh_p) if np.isfinite(cmh_p) else float("nan"),
                "ora_active_in": oa,
                "ora_fisher_or": round(float(ora_or), 4) if np.isfinite(ora_or) else float("inf"),
                "ora_fisher_p": float(ora_p),
                "post_selection_descriptive": post_selection,
            }
            if group_kind_map is not None:
                row["anatomy_level"] = group_kind_map[gname]
            if extra_meta is not None and gname in extra_meta:
                row.update(extra_meta[gname])
            rows.append(row)
    return pd.DataFrame(rows)


def score_condition_enrichment(
    cohort: StudyCohortData,
    clusters: Sequence[DiagonalCluster],
    min_studies: int = MIN_CONDITION_STUDIES,
) -> pd.DataFrame:
    """Family 1: individual BugSigDB condition enrichment (``>= min_studies``) with BH FDR."""
    cond_counts: dict[str, int] = {}
    for conds in cohort.study_conditions.values():
        for cond in conds:
            cond_counts[cond] = cond_counts.get(cond, 0) + 1
    eligible = sorted(
        [c for c, n in cond_counts.items() if n >= min_studies],
        key=lambda c: (-cond_counts[c], c),
    )
    extra = {
        c: {
            "clinical_category": CONDITION_CATEGORY_MAP[c],
            "ontology_id": cohort.condition_ontology.get(c, ""),
        }
        for c in eligible
    }
    df = _test_group_enrichment(
        cohort,
        clusters,
        eligible,
        cohort.study_conditions,
        strata_membership=cohort.study_region_conditions,
        group_col="condition",
        post_selection=False,
        extra_meta=extra,
    )
    df["bh_q"] = benjamini_hochberg(df["mwu_p"].tolist())
    df["significant_bh_005"] = df["bh_q"] <= BH_ALPHA
    return df.sort_values(["bh_q", "mwu_p", "cluster_id"]).reset_index(drop=True)


def score_category_enrichment(
    cohort: StudyCohortData,
    clusters: Sequence[DiagonalCluster],
    min_studies: int = MIN_CATEGORY_STUDIES,
) -> pd.DataFrame:
    """Family 2: clinical disease category enrichment (``>= min_studies``) with BH FDR."""
    cat_counts: dict[str, int] = {}
    for cats in cohort.study_categories.values():
        for cat in cats:
            cat_counts[cat] = cat_counts.get(cat, 0) + 1
    eligible = sorted(
        [cat for cat, n in cat_counts.items() if n >= min_studies],
        key=lambda cat: (-cat_counts[cat], cat),
    )
    cat_cond_counts: dict[str, int] = {}
    for cat in CONDITION_CATEGORY_MAP.values():
        cat_cond_counts[cat] = cat_cond_counts.get(cat, 0) + 1
    extra = {cat: {"n_curated_conditions": cat_cond_counts.get(cat, 0)} for cat in eligible}
    df = _test_group_enrichment(
        cohort,
        clusters,
        eligible,
        cohort.study_categories,
        strata_membership=cohort.study_region_categories,
        group_col="clinical_category",
        post_selection=False,
        extra_meta=extra,
    )
    df["bh_q"] = benjamini_hochberg(df["mwu_p"].tolist())
    df["significant_bh_005"] = df["bh_q"] <= BH_ALPHA
    return df.sort_values(["bh_q", "mwu_p", "cluster_id"]).reset_index(drop=True)


def score_anatomy_enrichment(
    cohort: StudyCohortData,
    clusters: Sequence[DiagonalCluster],
) -> pd.DataFrame:
    """Family 3 (post-selection descriptive): body-system & 15-region study-level association."""
    systems = sorted({sys for _, sys in REGION_ORDER})
    regions = [reg for reg, _ in REGION_ORDER]
    combined_membership: dict[str, set[str]] = {}
    for sid in cohort.study_dz.index:
        s_str = str(sid)
        combined_membership[s_str] = set(cohort.study_systems[s_str]) | set(
            cohort.study_regions[s_str]
        )
    all_groups = systems + regions
    kind_map = dict.fromkeys(systems, "body_system") | dict.fromkeys(regions, "anatomical_region")
    df = _test_group_enrichment(
        cohort,
        clusters,
        all_groups,
        combined_membership,
        strata_membership=None,
        group_col="anatomical_group",
        post_selection=True,
        group_kind_map=kind_map,
    )
    df["bh_q"] = benjamini_hochberg(df["mwu_p"].tolist())
    df["significant_bh_005"] = df["bh_q"] <= BH_ALPHA
    return df.sort_values(["anatomy_level", "bh_q", "mwu_p", "cluster_id"]).reset_index(drop=True)


def _save_quantized_png(fig: Figure, out_png: Path, dpi: int = 220) -> None:
    """Save a crisp PNG quantized to 256 colors to stay well below large-file limits."""
    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", facecolor="white")
    with Image.open(out_png) as img:
        quantized = img.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT)
        quantized.save(out_png, format="PNG", optimize=True)


def _draw_enrichment_dotplot(
    ax: Axes,
    df: pd.DataFrame,
    row_col: str,
    row_order: Sequence[str],
    cluster_ids: Sequence[str],
    title: str,
    subtitle: str,
    norm_r: TwoSlopeNorm,
    *,
    show_cmh_marker: bool = False,
) -> None:
    """Render a publication dot-plot (color = rank-biserial r, size = n_studies, ring = BH q)."""
    ax.set_facecolor("white")
    n_rows = len(row_order)
    n_cols = len(cluster_ids)
    cmap = plt.get_cmap("RdBu_r")

    for r_idx in range(n_rows):
        if r_idx % 2 == 1:
            ax.axhspan(r_idx - 0.5, r_idx + 0.5, color="#F7F8FA", zorder=0)
    ax.grid(axis="x", color="#E2E8F0", linewidth=0.5, zorder=1)

    lookup = {(str(row[row_col]), str(row["cluster_id"])): row for _, row in df.iterrows()}
    for r_idx, r_name in enumerate(row_order):
        for c_idx, cid in enumerate(cluster_ids):
            rec = lookup.get((r_name, cid))
            if rec is None:
                continue
            r_val = float(rec["rank_biserial_r"])
            p_val = float(rec["mwu_p"])
            q_val = float(rec["bh_q"])
            n_st = int(rec["n_studies"])
            if p_val > 0.20 and abs(r_val) < 0.10:
                ax.scatter(
                    c_idx, r_idx, s=14, color="#CBD5E1", alpha=0.45, edgecolors="none", zorder=2
                )
                continue
            size = float(np.clip(35.0 + 18.0 * np.sqrt(n_st), 45.0, 260.0))
            color = cmap(norm_r(np.clip(r_val, -0.6, 0.6)))
            if q_val <= BH_ALPHA:
                edge_col, lw = INK_DARK, 1.8
            elif p_val <= 0.05:
                edge_col, lw = "#475569", 0.9
            else:
                edge_col, lw = "none", 0.0
            ax.scatter(
                c_idx,
                r_idx,
                s=size,
                color=color,
                edgecolors=edge_col,
                linewidths=lw,
                zorder=3,
            )
            if show_cmh_marker:
                cmh_p = float(rec["cmh_anatomy_p"])
                if np.isfinite(cmh_p) and cmh_p <= 0.05 and p_val <= 0.05:
                    ax.scatter(
                        c_idx,
                        r_idx,
                        s=16,
                        marker="d",
                        color="white",
                        edgecolors=INK_DARK,
                        linewidths=0.6,
                        zorder=4,
                    )

    row_study_counts = {
        str(r[row_col]): int(r["n_studies"])
        for _, r in df.drop_duplicates(subset=[row_col]).iterrows()
    }
    y_labels = [f"{name} (n={row_study_counts.get(name, 0)})" for name in row_order]
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(y_labels, fontsize=7.6, color=INK_DARK)
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(cluster_ids, fontsize=8.5, fontweight="bold", color=INK_DARK)
    ax.set_xlim(-0.6, n_cols - 0.4)
    ax.set_ylim(n_rows - 0.5, -0.5)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#CBD5E1")
    ax.spines["bottom"].set_color("#CBD5E1")
    ax.set_title(title, fontsize=10.2, fontweight="bold", color=INK_DARK, loc="left", pad=14)
    ax.text(0.0, 1.01, subtitle, transform=ax.transAxes, fontsize=7.5, color=INK_MID)


def render_cluster_enrichment_figure(
    ordered_traits: Sequence[str],
    ordered_cooc: np.ndarray,
    z_tree: np.ndarray,
    clusters: Sequence[DiagonalCluster],
    anatomy_df: pd.DataFrame,
    category_df: pd.DataFrame,
    condition_df: pd.DataFrame,
    selected_metric: ClusterCutMetric,
    out_dir: Path,
) -> tuple[Path, Path]:
    """Render the 3-panel diagonal cluster + anatomy/condition enrichment figure."""
    out_dir.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(17.8, 11.6), facecolor="white")
    outer = gridspec.GridSpec(
        1,
        2,
        width_ratios=[1.12, 1.0],
        wspace=0.52,
        left=0.11,
        right=0.97,
        top=0.91,
        bottom=0.13,
        figure=fig,
    )

    # Left column: dendrogram on top + bracketed 25x25 co-occurrence heatmap
    left_gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, height_ratios=[0.17, 1.0], hspace=0.03, subplot_spec=outer[0]
    )
    ax_dend = fig.add_subplot(left_gs[0])
    ax_heat = fig.add_subplot(left_gs[1])

    cut_thresh = selected_metric.cut_distance - 1e-4
    dendrogram(
        z_tree,
        ax=ax_dend,
        color_threshold=cut_thresh,
        above_threshold_color="#94A3B8",
        no_labels=True,
    )
    ax_dend.axhline(cut_thresh, color=RED_INC, linestyle="--", linewidth=1.1, alpha=0.85)
    for spine in ("top", "right", "bottom"):
        ax_dend.spines[spine].set_visible(False)
    ax_dend.spines["left"].set_color("#CBD5E1")
    ax_dend.set_ylabel("Jaccard d", fontsize=7.5, color=INK_MID)
    ax_dend.tick_params(axis="y", labelsize=6.8, colors=INK_MID)
    ax_dend.set_ylim(0.0, 1.05)
    ax_dend.set_xticks([])
    ax_dend.set_title(
        "A. Diagonal Trait Co-Occurrence Clusters (UPGMA / Jaccard)",
        fontsize=10.5,
        fontweight="bold",
        color=INK_DARK,
        loc="left",
        pad=16,
    )
    ax_dend.text(
        0.0,
        1.03,
        f"Empirical cut: k={selected_metric.k} "
        f"(max silhouette={selected_metric.mean_silhouette:.3f}, "
        f"cophenetic r={selected_metric.cophenetic_r:.2f}, 0 contradictions, 0 singletons)",
        transform=ax_dend.transAxes,
        ha="left",
        fontsize=7.6,
        color=RED_INC,
        fontweight="bold",
    )

    k_dim = len(ordered_traits)
    masked = np.ma.masked_where(ordered_cooc == 0, ordered_cooc)
    cmap_h = plt.get_cmap("YlGnBu").copy()
    cmap_h.set_bad("#FAFBFC")
    vmax = max(int(ordered_cooc.max()), 5)
    ax_heat.imshow(
        masked, cmap=cmap_h, vmin=0.5, vmax=vmax, aspect="equal", interpolation="nearest"
    )
    ax_heat.set_xticks(range(k_dim))
    ax_heat.set_yticks(range(k_dim))
    ax_heat.set_xticklabels(ordered_traits, rotation=50, ha="right", fontsize=7.1)
    ax_heat.set_yticklabels(ordered_traits, fontsize=7.1)
    for idx, dt in enumerate(ordered_traits):
        col = RED_INC if dt.startswith("↑ ") else BLUE_DEC
        ax_heat.get_xticklabels()[idx].set_color(col)
        ax_heat.get_yticklabels()[idx].set_color(col)
    ax_heat.set_xticks(np.arange(-0.5, k_dim, 1), minor=True)
    ax_heat.set_yticks(np.arange(-0.5, k_dim, 1), minor=True)
    ax_heat.grid(which="minor", color="#E2E8F0", linewidth=0.4)
    ax_heat.tick_params(which="minor", length=0)

    for i in range(k_dim):
        for j in range(k_dim):
            val = int(ordered_cooc[i, j])
            if val > 0:
                ax_heat.text(
                    j,
                    i,
                    str(val),
                    ha="center",
                    va="center",
                    fontsize=6.3,
                    fontweight="bold" if i == j else "normal",
                    color="white" if val >= 3 else INK_DARK,
                )

    for c_idx, cl in enumerate(clusters):
        col = CLUSTER_PALETTE[c_idx % len(CLUSTER_PALETTE)]
        span = cl.end_idx - cl.start_idx + 1
        ax_heat.add_patch(
            Rectangle(
                (cl.start_idx - 0.48, cl.start_idx - 0.48),
                span - 0.04,
                span - 0.04,
                fill=False,
                edgecolor=col,
                linewidth=2.2,
                zorder=5,
            )
        )
        ax_heat.text(
            cl.end_idx + 0.65,
            (cl.start_idx + cl.end_idx) / 2.0,
            cl.cluster_id,
            va="center",
            ha="left",
            fontsize=8.2,
            fontweight="bold",
            color=col,
            clip_on=False,
        )

    # Right column: Panel B (Body Systems & Regions) + Panel C (Categories & Conditions)
    right_gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, height_ratios=[0.95, 1.15], hspace=0.34, subplot_spec=outer[1]
    )
    ax_anat = fig.add_subplot(right_gs[0])
    ax_cond = fig.add_subplot(right_gs[1])

    cluster_ids = [c.cluster_id for c in clusters]
    norm_r = TwoSlopeNorm(vmin=-0.6, vcenter=0.0, vmax=0.6)

    # Panel B rows: all 6 body systems + top regions with p <= 0.05 (up to 6)
    sys_df = anatomy_df[anatomy_df["anatomy_level"] == "body_system"]
    reg_df = anatomy_df[anatomy_df["anatomy_level"] == "anatomical_region"]
    sys_order = sys_df.groupby("anatomical_group")["mwu_p"].min().sort_values().index.tolist()
    top_regs = (
        reg_df[reg_df["mwu_p"] <= 0.05]
        .groupby("anatomical_group")["mwu_p"]
        .min()
        .sort_values()
        .head(6)
        .index.tolist()
    )
    anat_order = sys_order + top_regs
    _draw_enrichment_dotplot(
        ax_anat,
        anatomy_df[anatomy_df["anatomical_group"].isin(anat_order)],
        "anatomical_group",
        anat_order,
        cluster_ids,
        "B. Anatomical Habitat Association (Study-Level, N = 548)",
        "Post-selection / descriptive (from 15-site Top-2 matrix); bold ring = BH q ≤ 0.05",
        norm_r,
    )
    if top_regs:
        ax_anat.axhline(len(sys_order) - 0.5, color="#94A3B8", linestyle=":", linewidth=0.9)

    # Panel C rows: top 8 clinical categories + top 6 individual conditions by min p-value
    cat_top = (
        category_df.groupby("clinical_category")["mwu_p"].min().sort_values().head(8).index.tolist()
    )
    cond_top = condition_df.groupby("condition")["mwu_p"].min().sort_values().head(6).index.tolist()
    cat_sub = category_df[category_df["clinical_category"].isin(cat_top)].copy()
    cat_sub["label"] = cat_sub["clinical_category"].map(lambda s: f"[Cat] {s}")
    cond_sub = condition_df[condition_df["condition"].isin(cond_top)].copy()
    cond_sub["label"] = cond_sub["condition"]
    combined_cond = pd.concat([cat_sub, cond_sub], ignore_index=True)
    cond_order = [f"[Cat] {c}" for c in cat_top] + cond_top
    _draw_enrichment_dotplot(
        ax_cond,
        combined_cond,
        "label",
        cond_order,
        cluster_ids,
        "C. Clinical Disease Category & Condition Enrichment (Independent Test)",
        f"Bold = BH q ≤ 0.05; thin = p ≤ 0.05; diamond = CMH p ≤ 0.05; "
        f"{condition_harmonization.HIV_SHORT_NOTE}",
        norm_r,
        show_cmh_marker=True,
    )
    ax_cond.axhline(len(cat_top) - 0.5, color="#94A3B8", linestyle=":", linewidth=0.9)

    # Align dendrogram box horizontally 1-to-1 with the square heatmap
    fig.canvas.draw()
    h_pos = ax_heat.get_position()
    d_pos = ax_dend.get_position()
    ax_dend.set_position((h_pos.x0, h_pos.y1 + 0.012, h_pos.width, d_pos.height))

    # Shared colorbar cleanly above footer
    sm = plt.cm.ScalarMappable(cmap=plt.get_cmap("RdBu_r"), norm=norm_r)
    sm.set_array([])
    cax = fig.add_axes((0.60, 0.055, 0.34, 0.014))
    cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.set_label(
        "Study-level rank-biserial r_rb (positive = stronger cluster alignment in group)",
        fontsize=7.8,
        color=INK_DARK,
    )
    cbar.ax.tick_params(labelsize=7.2, colors=INK_MID)

    fig.suptitle(
        "Diagonal Trait-Cluster Enrichment Across Human Body Regions and Clinical Conditions",
        fontsize=13.5,
        fontweight="bold",
        color=INK_DARK,
        y=0.97,
    )
    fig.text(
        0.5,
        0.006,
        "Curated human case-control BugSigDB corpus (548 studies, 935 paired comparisons, "
        "342 phenotype + facultative_union_v1 traits). "
        "Trait annotations reflect organism-level KG-Microbe/METPO records mapped to signatures.",
        ha="center",
        fontsize=7.4,
        color=INK_LIGHT,
    )

    out_png = out_dir / "anatomy_15site_cluster_enrichment.png"
    out_pdf = out_dir / "anatomy_15site_cluster_enrichment.pdf"
    _save_quantized_png(fig, out_png, dpi=220)
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_png, out_pdf


def export_cluster_enrichment_tables(
    metrics: Sequence[ClusterCutMetric],
    selected_k: int,
    clusters: Sequence[DiagonalCluster],
    condition_df: pd.DataFrame,
    category_df: pd.DataFrame,
    anatomy_df: pd.DataFrame,
    out_dir: Path,
) -> dict[str, Path]:
    """Write machine-readable validation, cluster-definition, and enrichment TSVs."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}

    val_rows = [
        {
            "k": m.k,
            "cut_distance": round(m.cut_distance, 4),
            "merge_gap": round(m.merge_gap, 4),
            "cophenetic_r": round(m.cophenetic_r, 4),
            "mean_silhouette": round(m.mean_silhouette, 4),
            "n_contradictions": m.n_contradictions,
            "n_singletons": m.n_singletons,
            "min_size": m.min_size,
            "max_size": m.max_size,
            "mean_within_jaccard": round(m.mean_within_jaccard, 4),
            "mean_between_jaccard": round(m.mean_between_jaccard, 4),
            "within_between_ratio": round(m.within_between_ratio, 3),
            "admissible": m.admissible,
            "selected": m.k == selected_k,
        }
        for m in metrics
    ]
    p_val = out_dir / "cluster_validation_metrics.tsv"
    pd.DataFrame(val_rows).to_csv(p_val, sep="\t", index=False, lineterminator="\n")
    paths["validation"] = p_val

    def_rows: list[dict[str, object]] = []
    for cl in clusters:
        for dt, tid, sgn in zip(cl.directional_traits, cl.trait_ids, cl.signs, strict=True):
            def_rows.append(
                {
                    "cluster_id": cl.cluster_id,
                    "cluster_name": cl.short_name,
                    "diagonal_start_idx": cl.start_idx,
                    "diagonal_end_idx": cl.end_idx,
                    "cluster_size": len(cl.directional_traits),
                    "directional_trait": dt,
                    "trait_id": tid,
                    "direction_sign": sgn,
                }
            )
    p_def = out_dir / "cluster_definitions.tsv"
    pd.DataFrame(def_rows).to_csv(p_def, sep="\t", index=False, lineterminator="\n")
    paths["definitions"] = p_def

    p_cond = out_dir / "cluster_condition_enrichment.tsv"
    condition_df.to_csv(p_cond, sep="\t", index=False, lineterminator="\n")
    paths["condition"] = p_cond

    p_cat = out_dir / "cluster_disease_category_enrichment.tsv"
    category_df.to_csv(p_cat, sep="\t", index=False, lineterminator="\n")
    paths["category"] = p_cat

    p_anat = out_dir / "cluster_anatomy_enrichment.tsv"
    anatomy_df.to_csv(p_anat, sep="\t", index=False, lineterminator="\n")
    paths["anatomy"] = p_anat
    return paths


def main(argv: list[str] | None = None) -> int:
    """Run empirical diagonal cluster selection and anatomy/condition enrichment."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path())
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(
            "trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence"
        ),
    )
    parser.add_argument(
        "--n-clusters",
        type=int,
        default=None,
        help="Optional override for cluster count k (default: empirically selected).",
    )
    parser.add_argument("--ora-profiles", type=Path, default=None)
    parser.add_argument("--taxa-matrix", type=Path, default=None)
    args = parser.parse_args(argv)

    summaries = compute_15site_summaries(
        args.repo_root,
        ora_profiles_path=args.ora_profiles,
        taxa_matrix_path=args.taxa_matrix,
    )
    ordered_traits, ordered_cooc, z_tree, leaf_order, metrics = build_dendrogram_and_metrics(
        summaries
    )
    selected_k = args.n_clusters if args.n_clusters is not None else select_empirical_k(metrics)
    selected_metric = next(m for m in metrics if m.k == selected_k)
    clusters = extract_diagonal_clusters(ordered_traits, z_tree, leaf_order, selected_k)

    cohort = build_study_level_cohort(
        args.repo_root,
        ora_profiles_path=args.ora_profiles,
        taxa_matrix_path=args.taxa_matrix,
    )
    condition_df = score_condition_enrichment(cohort, clusters)
    category_df = score_category_enrichment(cohort, clusters)
    anatomy_df = score_anatomy_enrichment(cohort, clusters)

    export_cluster_enrichment_tables(
        metrics, selected_k, clusters, condition_df, category_df, anatomy_df, args.output_dir
    )
    render_cluster_enrichment_figure(
        ordered_traits,
        ordered_cooc,
        z_tree,
        clusters,
        anatomy_df,
        category_df,
        condition_df,
        selected_metric,
        args.output_dir,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
