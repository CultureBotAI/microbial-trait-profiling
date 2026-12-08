"""Diagonal trait-cluster enrichment across anatomical sites and clinical conditions.

Follow-up to ``mtp.anatomical_15site_cooccurrence`` (#2598 / #2673). Takes the
15-region Top-2 directional trait co-occurrence dendrogram (average-linkage UPGMA
on pairwise Jaccard distance), selects the flat cut maximizing mean silhouette
among cuts with no directional contradictions or singletons, and offers the
curated ``C1``-``C8`` partition and explicit tree cuts as sensitivity analyses.
It projects each cluster to the studies in the released Tier 1+2 cohort
and tests enrichment across:

1. Individual curated BugSigDB conditions with at least five eligible studies,
2. Clinical categories assigned to the 211 recorded condition labels, and
3. Body systems and anatomical regions (explicitly labeled post-selection /
   descriptive because cluster discovery used the 15-region Top-2 matrix).

The clinical comparisons reuse the discovery studies. The empirical selection
algorithm uses the anatomical trait matrix. Values measure
alignment between reported BugSigDB taxon signatures and organism-level
KG-Microbe/METPO trait annotations rather than in vivo physiological activity.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.cluster.hierarchy import cophenet, dendrogram, fcluster, leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import fisher_exact, mannwhitneyu, norm

from mtp import condition_harmonization
from mtp import contrast_orientation as orientation
from mtp.anatomical_15site_cooccurrence import (
    INK_DARK,
    REGION_ORDER,
    SHARED_14_TRAITS,
    RegionSummary,
    assign_anatomical_regions,
    composition_counts,
    compute_15site_summaries,
    compute_tier12_ora_upper_global,
    paired_profiles,
    release_ora_traits,
)
from mtp.enrichment_stats import benjamini_hochberg
from mtp.trait_guilds import retained_trait_columns

_paired_profiles = paired_profiles

MIN_CONDITION_STUDIES = 5
MIN_CATEGORY_STUDIES = 5
BH_ALPHA = 0.05
MAX_CLUSTERS = 12

# Curated non-overlapping 8-cluster diagonal partition (C1-C8) refining the flat k=7
# UPGMA partition along the ordered 25-trait diagonal:
#   - C2 adds '↑ Anaerobic' (moved from C3),
#   - C5 removes '↑ Coccus shaped' and '↑ High temp. optimum',
#   - C6 captures the {'↑ Coccus shaped', '↑ High temp. optimum'} UPGMA clade
#     between C5 and old C6 (shifting old C6/C7 to C7/C8).
CURATED_C1_C8_MEMBERS: tuple[tuple[str, ...], ...] = (
    ("↓ Coccus shaped", "↑ Acetogenesis", "↑ Cellulose catabolism"),
    (
        "↑ Sphere shaped",
        "↓ Acetogenesis",
        "↑ Obligately anaerobic",
        "↓ High temp. optimum",
        "↑ Anaerobic",
    ),
    ("↓ Facultative (aer./anaer.)", "↑ Lignin catabolism", "↓ Mod. halophilic"),
    ("↑ Thiosulfate oxid.", "↓ Sphere shaped"),
    ("↑ Aerobic", "↓ Arsenate reduction", "↓ Obligately anaerobic"),
    ("↑ Coccus shaped", "↑ High temp. optimum"),
    ("↓ Cellulose catabolism", "↑ Arsenate reduction", "↓ Xylan catabolism"),
    (
        "↓ Aerobic",
        "↓ Lignin catabolism",
        "↑ Facultative (aer./anaer.)",
        "↓ Thiosulfate oxid.",
    ),
)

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
    """Paired contrasts with oriented Arm A shifts, Arm B hit balances and group labels."""

    comparisons: pd.DataFrame
    condition_ontology: dict[str, str]
    methods_dir: Path = condition_harmonization.METHODS_DIR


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
    max_k_eval: int = MAX_CLUSTERS,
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
        counts = pd.Series(labels).value_counts()
        # Tied merge heights can produce fewer than k clusters at any horizontal cut.
        if len(counts) != k:
            continue
        ordered_labels = [int(labels[int(i)]) for i in leaf_order]
        sil = _mean_silhouette_precomputed(dist_matrix, labels)
        contras = _count_directional_contradictions(ordered_traits, ordered_labels)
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
        next_merge = float(z_tree[merge_idx, 2])
        last_merge = float(z_tree[merge_idx - 1, 2])
        gap = next_merge - last_merge
        cut_distance = last_merge + gap / 2
        metrics.append(
            ClusterCutMetric(
                k=k,
                cut_distance=cut_distance,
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


def extract_curated_clusters(
    ordered_traits: Sequence[str],
    curated_groups: Sequence[Sequence[str]] | None = None,
) -> list[DiagonalCluster]:
    """Build contiguous non-overlapping diagonal clusters from an explicit partition."""
    groups = CURATED_C1_C8_MEMBERS if curated_groups is None else curated_groups
    if not groups or any(not group for group in groups):
        raise ValueError("A curated partition requires nonempty groups")
    if len(set(ordered_traits)) != len(ordered_traits):
        raise ValueError("Ordered directional traits must be unique")
    flat_expected = [t for grp in groups for t in grp]
    if list(ordered_traits) != flat_expected:
        msg = (
            "Curated diagonal clusters do not match ordered heatmap traits: "
            f"expected {flat_expected}, got {list(ordered_traits)}"
        )
        raise ValueError(msg)
    label_to_id = {v: tid for tid, v in SHARED_14_TRAITS.items()}
    clusters: list[DiagonalCluster] = []
    pos = 0
    for cluster_num, grp in enumerate(groups, 1):
        members = tuple(grp)
        end = pos + len(members) - 1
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
        pos = end + 1
    return clusters


def evaluate_partition_metric(
    ordered_traits: Sequence[str],
    ordered_cooc: np.ndarray,
    cophenetic_r: float,
    clusters: Sequence[DiagonalCluster],
) -> ClusterCutMetric:
    """Compute Jaccard silhouette, within/between similarity, and admissibility for ``clusters``."""
    n_traits = len(ordered_traits)
    if not n_traits or len(set(ordered_traits)) != n_traits:
        raise ValueError("A partition requires a nonempty sequence of unique directional traits")
    if ordered_cooc.shape != (n_traits, n_traits):
        raise ValueError("Co-occurrence matrix dimensions must match the ordered traits")
    ordered_labels = np.zeros(n_traits, dtype=int)
    for c_idx, cl in enumerate(clusters, 1):
        if not 0 <= cl.start_idx <= cl.end_idx < n_traits:
            raise ValueError(f"Invalid diagonal interval for {cl.cluster_id}")
        span = slice(cl.start_idx, cl.end_idx + 1)
        if tuple(ordered_traits[span]) != cl.directional_traits:
            raise ValueError(f"Members of {cl.cluster_id} do not match its diagonal interval")
        if np.any(ordered_labels[span]):
            raise ValueError(f"Overlapping diagonal interval for {cl.cluster_id}")
        ordered_labels[span] = c_idx
    if np.any(ordered_labels == 0):
        raise ValueError("The partition must cover every ordered directional trait")

    diag = np.diag(ordered_cooc).astype(float)
    union = diag[:, None] + diag[None, :] - ordered_cooc.astype(float)
    sim_matrix = np.divide(
        ordered_cooc.astype(float),
        union,
        out=np.ones_like(union, dtype=float),
        where=union > 0.0,
    )
    np.fill_diagonal(sim_matrix, 1.0)
    dist_matrix = 1.0 - sim_matrix

    sil = _mean_silhouette_precomputed(dist_matrix, ordered_labels)
    contras = _count_directional_contradictions(ordered_traits, ordered_labels.tolist())
    sizes = [len(cl.directional_traits) for cl in clusters]
    n_sing = sum(1 for sz in sizes if sz == 1)

    in_sims: list[float] = []
    out_sims: list[float] = []
    for i in range(n_traits):
        for j in range(i + 1, n_traits):
            if ordered_labels[i] == ordered_labels[j]:
                in_sims.append(float(sim_matrix[i, j]))
            else:
                out_sims.append(float(sim_matrix[i, j]))
    mean_in = float(np.mean(in_sims)) if in_sims else 0.0
    mean_out = float(np.mean(out_sims)) if out_sims else 0.0
    ratio = mean_in / mean_out if mean_out > 0.0 else float("inf")

    return ClusterCutMetric(
        k=len(clusters),
        cut_distance=float("nan"),
        merge_gap=float("nan"),
        cophenetic_r=float(cophenetic_r),
        mean_silhouette=sil,
        n_contradictions=contras,
        n_singletons=n_sing,
        min_size=min(sizes) if sizes else 0,
        max_size=max(sizes) if sizes else 0,
        mean_within_jaccard=mean_in,
        mean_between_jaccard=mean_out,
        within_between_ratio=ratio,
        admissible=(contras == 0 and n_sing == 0),
    )


def extract_diagonal_clusters(
    ordered_traits: Sequence[str],
    z_tree: np.ndarray,
    leaf_order: np.ndarray,
    k: int,
) -> list[DiagonalCluster]:
    """Extract contiguous non-overlapping diagonal clusters for tree cut ``k``."""
    raw_labels = fcluster(z_tree, t=k, criterion="maxclust")
    realized = len(np.unique(raw_labels))
    if realized != k:
        msg = f"Requested k={k}, but the tree cut produces {realized} clusters"
        raise ValueError(msg)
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
    exclude_within_patient: bool = False,
) -> StudyCohortData:
    """Load and orient eligible contrasts before composition scaling and ORA adjustment."""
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
    _, trait_cols, _ = retained_trait_columns(wide.columns.tolist())
    wide_t12 = _paired_profiles(wide, t12)

    x_raw = composition_counts(wide_t12, trait_cols)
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

    # Compute the canonical ORA family once. Select the eligible comparisons for each
    # downstream family before aggregating either arm to studies.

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
    ora_sub = _paired_profiles(ora_wide, t12)
    ora_sig = compute_tier12_ora_upper_global(ora_sub, ttm_df, ora_trait_cols)
    ora_m = ora_sig.merge(
        t12[["study_id", "experiment_id", "c_orient"]],
        on=["study_id", "experiment_id"],
        how="inner",
        validate="many_to_one",
    )
    ora_m["oriented_sign"] = np.where(
        (ora_m["inc_dec"] == "inc") ^ (ora_m["c_orient"] == orientation.REVERSED),
        1,
        -1,
    )
    signed_ora = pd.DataFrame(
        {f"ora_{col}": ora_m[col].astype(int) * ora_m["oriented_sign"] for col in declared}
    )
    keys = ["study_id", "experiment_id"]
    signed_ora[keys] = ora_m[keys]
    ora_net = signed_ora.groupby(keys).sum()
    comparisons = dz_m.merge(ora_net, on=keys, validate="one_to_one")
    return StudyCohortData(
        comparisons=comparisons,
        condition_ontology=condition_ontology,
        methods_dir=repo_root / "methods",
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
        return cmh_or, float("nan")
    # Signed asymptotic CMH score test without a continuity correction.
    z_stat = sum_diff / float(np.sqrt(sum_var))
    p_val = float(norm.sf(z_stat))
    return cmh_or, p_val


def _binary_table(active: np.ndarray, in_group: np.ndarray) -> tuple[int, int, int, int]:
    return (
        int(np.count_nonzero(active & in_group)),
        int(np.count_nonzero(~active & in_group)),
        int(np.count_nonzero(active & ~in_group)),
        int(np.count_nonzero(~active & ~in_group)),
    )


def _binary_fisher(table: tuple[int, int, int, int]) -> tuple[float, float]:
    a, b, c, d = table
    odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    # An all-inactive or all-active cohort has undefined odds, not infinite odds.
    return round(float(odds), 4), float(p)


def _single_region_sensitivity(
    active: pd.Series, membership: np.ndarray, single_regions: pd.Series
) -> dict[str, float | int]:
    """Compare binary activation on independent studies with unambiguous anatomy.

    Only strata with both comparison groups and both outcomes inform the CMH score.
    The companion crude Fisher estimate uses exactly those same studies.
    """
    studies = pd.DataFrame({"active": active, "in_group": membership})
    studies["region"] = single_regions.reindex(studies.index)
    single = studies.dropna(subset=["region"])
    informative = []
    for _, group in single.groupby("region"):
        table = _binary_table(group["active"].to_numpy(), group["in_group"].to_numpy())
        a, b, c, d = table
        if min(a + b, c + d, a + c, b + d) > 0:
            informative.append(table)
    odds, p = cochran_mantel_haenszel_greater(informative)
    totals = np.asarray(informative, dtype=int).reshape(-1, 4).sum(axis=0)
    a, b, c, d = (int(v) for v in totals)
    crude_or, crude_p = (
        _binary_fisher((a, b, c, d)) if informative else (float("nan"), float("nan"))
    )
    return {
        "cmh_single_region_studies": len(single),
        "cmh_informative_strata": len(informative),
        "cmh_studies_in": a + b,
        "cmh_studies_out": c + d,
        "cmh_unstratified_fisher_or": crude_or,
        "cmh_unstratified_fisher_p": crude_p,
        "cmh_anatomy_or": round(odds, 4),
        "cmh_anatomy_p": p,
    }


def _test_group_enrichment(
    family: pd.DataFrame,
    clusters: Sequence[DiagonalCluster],
    *,
    label: str,
    group_col: str,
    min_studies: int,
    post_selection: bool = False,
) -> pd.DataFrame:
    """Score each study once, using only focal contrasts for studies that have them.

    A study without a focal contrast contributes all of its eligible contrasts to
    the comparison group. An excluded contrast contributes to neither group.
    """
    counts = family.groupby(label)["study_id"].nunique()
    traits = sorted({tid for cluster in clusters for tid in cluster.trait_ids})
    ora_traits = [f"ora_{tid}" for tid in traits]
    region_membership = family[["study_id", "region"]].drop_duplicates()
    single_regions = region_membership.loc[
        ~region_membership["study_id"].duplicated(keep=False)
    ].set_index("study_id")["region"]
    rows: list[dict[str, object]] = []
    for group_name in counts.index[counts >= min_studies]:
        focal = family[label] == group_name
        focal_studies = family.loc[focal, "study_id"].unique()
        selected = family.loc[focal | ~family["study_id"].isin(focal_studies)]
        by_study = selected.groupby("study_id")
        dz = by_study[traits].mean()
        ora = by_study[ora_traits].sum()
        ora.columns = traits
        membership = dz.index.isin(focal_studies)
        n_in, n_out = int(membership.sum()), int((~membership).sum())
        if n_out == 0:
            continue
        for cluster in clusters:
            scores, activation = compute_cluster_study_scores(dz, cluster)
            active = activation.to_numpy(dtype=bool)
            ora_active = compute_cluster_ora_activation(ora, cluster).to_numpy(dtype=bool)
            x_in, x_out = scores.to_numpy()[membership], scores.to_numpy()[~membership]
            u_stat, mwu_p = mannwhitneyu(x_in, x_out, alternative="greater")
            act_table = _binary_table(active, membership)
            ora_table = _binary_table(ora_active, membership)
            fisher_or, fisher_p = _binary_fisher(act_table)
            ora_or, ora_p = _binary_fisher(ora_table)
            row: dict[str, object] = {
                "cluster_id": cluster.cluster_id,
                "cluster_name": cluster.short_name,
                "cluster_size": len(cluster.directional_traits),
                "cluster_active_studies": int(active.sum()),
                "cluster_ora_studies": int(ora_active.sum()),
                group_col: group_name,
                "n_studies": n_in,
                "n_studies_out": n_out,
                "median_score_in": round(float(np.median(x_in)), 4),
                "median_score_out": round(float(np.median(x_out)), 4),
                "rank_biserial_r": round(float(2.0 * u_stat / (n_in * n_out) - 1.0), 4),
                "mwu_p": float(mwu_p),
                "active_in": act_table[0],
                "fisher_or": fisher_or,
                "fisher_p": fisher_p,
                "ora_active_in": ora_table[0],
                "ora_fisher_or": ora_or,
                "ora_fisher_p": ora_p,
                "post_selection_descriptive": post_selection,
            }
            if not post_selection:
                row.update(_single_region_sensitivity(activation, membership, single_regions))
            rows.append(row)
    return pd.DataFrame(rows)


def _adjust_family(frame: pd.DataFrame) -> pd.DataFrame:
    """Apply BH across the entire primary MWU family."""
    if not frame.empty:
        frame["bh_q"] = benjamini_hochberg(frame["mwu_p"].tolist())
        frame["significant_bh_005"] = frame["bh_q"] <= BH_ALPHA
        frame = frame.sort_values(["bh_q", "mwu_p", "cluster_id"]).reset_index(drop=True)
    return frame


def score_condition_enrichment(
    cohort: StudyCohortData,
    clusters: Sequence[DiagonalCluster],
    min_studies: int = MIN_CONDITION_STUDIES,
) -> pd.DataFrame:
    """Family 1: individual conditions, restricted to eligible paired contrasts."""
    family = condition_harmonization.condition_strata(
        cohort.comparisons, unit="paired", methods_dir=cohort.methods_dir
    )
    result = _test_group_enrichment(
        family, clusters, label="condition", group_col="condition", min_studies=min_studies
    )
    if not result.empty:
        result["clinical_category"] = result["condition"].map(CONDITION_CATEGORY_MAP)
        result["ontology_id"] = (
            result["condition"].map(cohort.condition_ontology).astype("string").fillna("")
        )
    return _adjust_family(result)


def score_category_enrichment(
    cohort: StudyCohortData,
    clusters: Sequence[DiagonalCluster],
    min_studies: int = MIN_CATEGORY_STUDIES,
) -> pd.DataFrame:
    """Family 2: grouped conditions under the registered group-strata contrast policy."""
    family = condition_harmonization.group_strata(
        cohort.comparisons, unit="paired", methods_dir=cohort.methods_dir
    )
    result = _test_group_enrichment(
        family, clusters, label="category", group_col="clinical_category", min_studies=min_studies
    )
    if not result.empty:
        counts = pd.Series(CONDITION_CATEGORY_MAP).value_counts()
        result["n_curated_conditions"] = result["clinical_category"].map(counts)
    return _adjust_family(result)


def score_anatomy_enrichment(
    cohort: StudyCohortData,
    clusters: Sequence[DiagonalCluster],
) -> pd.DataFrame:
    """Family 3: body systems and regions share one post-selection descriptive BH family."""
    blocks = []
    for label, level in [("system", "body_system"), ("region", "anatomical_region")]:
        frame = _test_group_enrichment(
            cohort.comparisons,
            clusters,
            label=label,
            group_col="anatomical_group",
            min_studies=1,
            post_selection=True,
        )
        frame["anatomy_level"] = level
        blocks.append(frame)
    return _adjust_family(pd.concat(blocks, ignore_index=True))


def _save_quantized_png(fig: Figure, out_png: Path, dpi: int = 320) -> None:
    """Keep the raster companion compact while retaining print resolution."""
    fig.savefig(out_png, dpi=dpi, facecolor="white")
    with Image.open(out_png) as img:
        quantized = img.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT)
        quantized.save(out_png, format="PNG", dpi=(dpi, dpi), optimize=True)


def _draw_enrichment_dotplot(
    ax: Axes,
    df: pd.DataFrame,
    row_col: str,
    row_order: Sequence[str],
    cluster_ids: Sequence[str],
    norm_r: TwoSlopeNorm,
    *,
    show_cmh_marker: bool = False,
) -> None:
    """Encode each tested effect and study count, with separate primary and CMH marks."""
    cmap = plt.get_cmap("RdBu_r")
    positions = {name: i for i, name in enumerate(row_order)}
    columns = {cid: i for i, cid in enumerate(cluster_ids)}
    row_counts = df.set_index(row_col)["n_studies"].to_dict()

    for i in range(1, len(row_order), 2):
        ax.axhspan(i - 0.5, i + 0.5, color="#F3F5F6", linewidth=0, zorder=0)
    for _, rec in df.iterrows():
        x = columns[str(rec["cluster_id"])]
        y = positions[str(rec[row_col])]
        effect = float(rec["rank_biserial_r"])
        color = cmap(norm_r(effect))
        # A minimum area keeps small groups visible. The area then grows with n.
        area = 28.0 + 0.16 * int(rec["n_studies"])
        if float(rec["bh_q"]) <= BH_ALPHA:
            width = 1.6
        elif float(rec["mwu_p"]) <= 0.05:
            width = 0.65
        else:
            width = 0.0
        ax.scatter(
            x,
            y,
            s=area,
            marker="s" if effect < 0 else "o",
            color=color,
            edgecolors=INK_DARK,
            linewidths=width,
            zorder=2,
        )
        if show_cmh_marker and float(rec["cmh_anatomy_p"]) <= 0.05:
            ax.scatter(
                x, y, s=10, marker="D", color="white", edgecolors=INK_DARK, linewidths=0.6, zorder=3
            )

    ax.set_yticks(range(len(row_order)), [f"{name}  ({row_counts[name]})" for name in row_order])
    ax.set_xticks(range(len(cluster_ids)), cluster_ids)
    ax.tick_params(axis="both", labelsize=7.0, length=0, colors=INK_DARK, pad=2.5)
    ax.set_xlim(-0.5, len(cluster_ids) - 0.5)
    ax.set_ylim(len(row_order) - 0.5, -0.5)
    for spine in ax.spines.values():
        spine.set_visible(False)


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
    *,
    selection_method: str = "empirical",
    exclude_within_patient: bool = False,
) -> tuple[Path, Path]:
    """Draw the matrix and aligned enrichment panels at journal double-column width."""
    out_dir.mkdir(parents=True, exist_ok=True)
    sys_df = anatomy_df[anatomy_df["anatomy_level"] == "body_system"]
    reg_df = anatomy_df[anatomy_df["anatomy_level"] == "anatomical_region"]
    systems = sys_df.groupby("anatomical_group")["mwu_p"].min().sort_values().index.tolist()
    top_regions = (
        reg_df[reg_df["mwu_p"] <= 0.05]
        .groupby("anatomical_group")["mwu_p"]
        .min()
        .sort_values()
        .head(6)
        .index.tolist()
    )
    anatomy_order = systems + top_regions
    categories = (
        category_df.groupby("clinical_category")["mwu_p"].min().sort_values().head(8).index.tolist()
    )
    conditions = (
        condition_df.groupby("condition")["mwu_p"].min().sort_values().head(6).index.tolist()
    )
    selected_categories = category_df[category_df["clinical_category"].isin(categories)].assign(
        label=lambda df: df["clinical_category"]
    )
    selected_conditions = condition_df[condition_df["condition"].isin(conditions)].assign(
        label=lambda df: df["condition"]
    )
    clinical = pd.concat([selected_categories, selected_conditions], ignore_index=True)
    clinical_order = categories + conditions

    # Lay out in physical inches so fonts and row pitches survive print reduction.
    page_width = 7.2
    fixed_membership = selection_method == "curated"
    heat_left, heat_size = 1.88, 4.20
    heat_top = 0.72 if fixed_membership else 1.32
    panels_top = heat_top + heat_size + 0.30
    dots_top = panels_top + 0.58
    anatomy_height = 0.15 * len(anatomy_order)
    clinical_height = 0.15 * len(clinical_order)
    legend_top = dots_top + max(anatomy_height, clinical_height) + 0.27
    page_height = legend_top + 0.85
    fig = plt.figure(figsize=(page_width, page_height), facecolor="white")

    def axes_at(left: float, top: float, width: float, height: float) -> Axes:
        return fig.add_axes(
            (
                left / page_width,
                1 - (top + height) / page_height,
                width / page_width,
                height / page_height,
            )
        )

    def label(top: float, content: str, *, left: float = 0.16, heading: bool = False) -> None:
        fig.text(
            left / page_width,
            1 - top / page_height,
            content,
            va="top",
            color=INK_DARK,
            fontsize=9.5 if heading else 7.2,
            fontweight="bold" if heading else "normal",
        )

    cohort_note = " (within-patient pair excluded)" if exclude_within_patient else ""
    label(0.10, f"A   Regional co-occurrence of directional trait calls{cohort_note}", heading=True)
    if selection_method == "curated":
        cut_label = "Fixed-membership sensitivity"
    elif selection_method == "empirical":
        cut_label = "Empirical cut"
    else:
        cut_label = "Sensitivity cut"
    tree_metric = "" if fixed_membership else f"    Cophenetic r {selected_metric.cophenetic_r:.2f}"
    label(
        0.30,
        f"{cut_label} k = {selected_metric.k}    Silhouette {selected_metric.mean_silhouette:.3f}"
        f"{tree_metric}"
        f"    Contradictions {selected_metric.n_contradictions}"
        f"    Singletons {selected_metric.n_singletons}",
    )
    if fixed_membership:
        label(0.46, "Cells count regions. Boxes group traits by their original C1-C8 membership.")
    else:
        label(0.46, "Cells count regions. The numbered rows and columns use the same trait order.")
        ax_dend = axes_at(heat_left, 0.65, heat_size, 0.62)
        dendrogram(z_tree, ax=ax_dend, no_labels=True, link_color_func=lambda _: "#405666")
        if np.isfinite(selected_metric.cut_distance):
            ax_dend.axhline(
                selected_metric.cut_distance, color="#8C3620", linestyle="--", linewidth=0.85
            )
        ax_dend.set_ylabel("Jaccard\ndistance", fontsize=7, rotation=0, ha="right", va="center")
        ax_dend.set_ylim(0, 1.05)
        ax_dend.set_yticks([0, 0.5, 1])
        ax_dend.tick_params(axis="both", labelsize=7, length=2, width=0.6)
        ax_dend.set_xticks([])
        for name in ("top", "right", "bottom"):
            ax_dend.spines[name].set_visible(False)

    ax_heat = axes_at(heat_left, heat_top, heat_size, heat_size)
    dim = len(ordered_traits)
    masked = np.ma.masked_where(ordered_cooc == 0, ordered_cooc)
    heat_cmap = LinearSegmentedColormap.from_list("region_counts", ["#ECF4F7", "#80ABBC"])
    heat_cmap.set_bad("white")
    ax_heat.imshow(
        masked,
        cmap=heat_cmap,
        vmin=1,
        vmax=max(2, int(ordered_cooc.max())),
        aspect="equal",
        interpolation="nearest",
    )
    ax_heat.set_xticks(range(dim), [str(i + 1) for i in range(dim)])
    ax_heat.set_yticks(range(dim), [f"{i + 1}  {trait}" for i, trait in enumerate(ordered_traits)])
    ax_heat.tick_params(axis="both", length=0, pad=3, labelsize=7, colors=INK_DARK)
    for tick, trait in zip(ax_heat.get_yticklabels(), ordered_traits, strict=True):
        tick.set_color("#893422" if trait.startswith("↑") else "#24557B")
    for i, j in zip(*np.nonzero(ordered_cooc), strict=True):
        ax_heat.text(
            j,
            i,
            str(int(ordered_cooc[i, j])),
            ha="center",
            va="center",
            fontsize=6.7,
            color=INK_DARK,
        )
    for cl in clusters:
        span = cl.end_idx - cl.start_idx + 1
        ax_heat.add_patch(
            Rectangle(
                (cl.start_idx - 0.5, cl.start_idx - 0.5),
                span,
                span,
                fill=False,
                edgecolor="#203F54",
                linewidth=1.1,
                clip_on=False,
            )
        )
        ax_heat.text(
            1.018,
            (cl.start_idx + cl.end_idx) / 2,
            cl.cluster_id,
            transform=ax_heat.get_yaxis_transform(),
            va="center",
            ha="left",
            fontsize=7.2,
            fontweight="bold",
            color=INK_DARK,
        )
    for spine in ax_heat.spines.values():
        spine.set_linewidth(0.6)
        spine.set_color("#71808A")

    cluster_ids = [cl.cluster_id for cl in clusters]
    largest_effect = max(
        table["rank_biserial_r"].abs().max() for table in (anatomy_df, category_df, condition_df)
    )
    bound = max(0.1, np.ceil(10 * largest_effect) / 10)
    norm_r = TwoSlopeNorm(vmin=-bound, vcenter=0.0, vmax=bound)
    label(panels_top, "B   Post-selection anatomical associations", heading=True)
    label(panels_top + 0.20, "All body systems, then up to six regions ranked")
    label(panels_top + 0.35, "by minimum nominal Mann-Whitney p ≤ 0.05.")
    ax_anat = axes_at(1.84, dots_top, 1.67, anatomy_height)
    _draw_enrichment_dotplot(
        ax_anat,
        anatomy_df[anatomy_df["anatomical_group"].isin(anatomy_order)],
        "anatomical_group",
        anatomy_order,
        cluster_ids,
        norm_r,
    )
    if top_regions:
        ax_anat.axhline(len(systems) - 0.5, color="#6E7A81", linestyle=":", linewidth=0.8)

    label(panels_top, "C   Exploratory clinical comparisons", left=3.72, heading=True)
    label(panels_top + 0.20, "Up to eight categories, then up to six conditions,", left=3.72)
    label(panels_top + 0.35, "ranked by minimum nominal Mann-Whitney p.", left=3.72)
    ax_clin = axes_at(5.40, dots_top, 1.67, clinical_height)
    _draw_enrichment_dotplot(
        ax_clin,
        clinical,
        "label",
        clinical_order,
        cluster_ids,
        norm_r,
        show_cmh_marker=True,
    )
    if categories and conditions:
        ax_clin.axhline(len(categories) - 0.5, color="#6E7A81", linestyle=":", linewidth=0.8)

    label(
        legend_top,
        "Circles show nonnegative effects and squares show negative effects. "
        "Area increases with study count (in parentheses).",
    )
    label(
        legend_top + 0.15,
        "Outlines mark BH q ≤ 0.05 (thick) or nominal Mann-Whitney p ≤ 0.05 (thin). "
        "Diamonds mark nominal CMH p ≤ 0.05.",
    )
    label(legend_top + 0.39, "Rank-biserial correlation")
    label(legend_top + 0.54, "Positive = higher score in group")
    sm = plt.cm.ScalarMappable(cmap=plt.get_cmap("RdBu_r"), norm=norm_r)
    colorbar = fig.colorbar(
        sm,
        cax=axes_at(2.60, legend_top + 0.40, 4.30, 0.11),
        orientation="horizontal",
        ticks=[-bound, 0, bound],
    )
    colorbar.ax.tick_params(labelsize=7, length=2.5, width=0.6)

    out_png = out_dir / "anatomy_15site_cluster_enrichment.png"
    out_pdf = out_dir / "anatomy_15site_cluster_enrichment.pdf"
    _save_quantized_png(fig, out_png)
    fig.savefig(
        out_pdf, dpi=320, facecolor="white", metadata={"CreationDate": None, "ModDate": None}
    )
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
    *,
    selection_method: str = "empirical",
    curated_metric: ClusterCutMetric | None = None,
) -> dict[str, Path]:
    """Write machine-readable validation, cluster-definition, and enrichment TSVs."""
    if selection_method not in {"empirical", "sensitivity", "curated"}:
        raise ValueError(f"Unknown selection method {selection_method!r}")
    if (selection_method == "curated") != (curated_metric is not None):
        raise ValueError("Supply a curated metric exactly when exporting a curated partition")
    if curated_metric is not None and (
        curated_metric.k != selected_k
        or curated_metric.k != len(clusters)
        or not np.isnan(curated_metric.cut_distance)
        or not np.isnan(curated_metric.merge_gap)
    ):
        raise ValueError(
            "The curated metric must describe the selected partition and have no tree cut"
        )
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}

    flat_method = "empirical" if curated_metric is not None else selection_method
    candidates = [
        (metric, flat_method, curated_metric is None and metric.k == selected_k)
        for metric in metrics
    ]
    if curated_metric is not None:
        candidates.append((curated_metric, "curated", True))
    val_rows = [
        {
            "k": m.k,
            "cut_distance": m.cut_distance,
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
            "selected": selected,
            "selection_method": method,
        }
        for m, method, selected in candidates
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
    """Run diagonal cluster selection and study-level anatomy/condition enrichment."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path())
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(
            "trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence"
        ),
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--partition",
        choices=("curated", "empirical"),
        help=(
            "Use the empirical publication cut (default) or write the curated sensitivity "
            "partition under OUTPUT_DIR/curated-k-K/."
        ),
    )
    selection.add_argument(
        "--n-clusters",
        type=int,
        choices=range(2, MAX_CLUSTERS + 1),
        help="Use an explicit dendrogram cut and save outputs under OUTPUT_DIR/sensitivity-k-K/.",
    )
    parser.add_argument("--ora-profiles", type=Path, default=None)
    parser.add_argument("--taxa-matrix", type=Path, default=None)
    parser.add_argument(
        "--exclude-within-patient",
        action="store_true",
        help="Exclude the paired colon tissues and write under OUTPUT_DIR/without-within-patient/.",
    )
    args = parser.parse_args(argv)

    summaries = compute_15site_summaries(
        args.repo_root,
        ora_profiles_path=args.ora_profiles,
        taxa_matrix_path=args.taxa_matrix,
        exclude_within_patient=args.exclude_within_patient,
    )
    ordered_traits, ordered_cooc, z_tree, leaf_order, metrics = build_dendrogram_and_metrics(
        summaries
    )
    out_dir = args.output_dir
    if args.exclude_within_patient:
        out_dir = out_dir / "without-within-patient"
    curated_metric: ClusterCutMetric | None = None
    if args.partition == "curated":
        selection_method = "curated"
        fixed_order = [trait for group in CURATED_C1_C8_MEMBERS for trait in group]
        if len(fixed_order) != len(ordered_traits) or set(fixed_order) != set(ordered_traits):
            raise ValueError("Fixed C1-C8 membership must cover all observed directional traits")
        positions = {trait: i for i, trait in enumerate(ordered_traits)}
        order = [positions[trait] for trait in fixed_order]
        ordered_cooc = ordered_cooc[np.ix_(order, order)]
        ordered_traits = fixed_order
        clusters = extract_curated_clusters(ordered_traits)
        coph_r = metrics[0].cophenetic_r if metrics else 0.0
        selected_metric = evaluate_partition_metric(ordered_traits, ordered_cooc, coph_r, clusters)
        curated_metric = selected_metric
        selected_k = selected_metric.k
        out_dir = out_dir / f"curated-k-{selected_k}"
    else:
        metrics_by_k = {m.k: m for m in metrics}
        if args.n_clusters is None:
            selection_method = "empirical"
            selected_k = select_empirical_k(metrics)
        else:
            selection_method = "sensitivity"
            selected_k = args.n_clusters
            if selected_k not in metrics_by_k:
                avail = sorted(metrics_by_k)
                parser.error(f"k={selected_k} is not realized by the tree; available cuts: {avail}")
            out_dir = out_dir / f"sensitivity-k-{selected_k}"
        selected_metric = metrics_by_k[selected_k]
        clusters = extract_diagonal_clusters(ordered_traits, z_tree, leaf_order, selected_k)

    cohort = build_study_level_cohort(
        args.repo_root,
        ora_profiles_path=args.ora_profiles,
        taxa_matrix_path=args.taxa_matrix,
        exclude_within_patient=args.exclude_within_patient,
    )
    condition_df = score_condition_enrichment(cohort, clusters)
    category_df = score_category_enrichment(cohort, clusters)
    anatomy_df = score_anatomy_enrichment(cohort, clusters)

    export_cluster_enrichment_tables(
        metrics,
        selected_k,
        clusters,
        condition_df,
        category_df,
        anatomy_df,
        out_dir,
        selection_method=selection_method,
        curated_metric=curated_metric,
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
        out_dir,
        selection_method=selection_method,
        exclude_within_patient=args.exclude_within_patient,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
