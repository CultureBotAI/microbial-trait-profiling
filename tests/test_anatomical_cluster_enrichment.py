"""Unit tests for diagonal trait-cluster selection and anatomy/condition enrichment."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist

from mtp.anatomical_cluster_enrichment import (
    CONDITION_CATEGORY_MAP,
    ClusterCutMetric,
    DiagonalCluster,
    StudyCohortData,
    cochran_mantel_haenszel_greater,
    compute_cluster_ora_activation,
    compute_cluster_study_scores,
    extract_diagonal_clusters,
    score_anatomy_enrichment,
    score_category_enrichment,
    score_condition_enrichment,
    select_empirical_k,
)


def test_condition_category_map_complete_and_clean() -> None:
    assert len(CONDITION_CATEGORY_MAP) == 211
    categories = set(CONDITION_CATEGORY_MAP.values())
    assert len(categories) == 14
    for cond, cat in CONDITION_CATEGORY_MAP.items():
        assert cond.strip() == cond
        assert cond
        assert cat.strip() == cat
        assert cat


def test_select_empirical_k_excludes_contradictions_and_singletons() -> None:
    metrics = [
        ClusterCutMetric(2, 0.97, 0.02, 0.80, 0.50, 1, 0, 10, 15, 0.2, 0.1, 2.0, False),
        ClusterCutMetric(4, 0.93, 0.01, 0.80, 0.18, 0, 0, 3, 8, 0.25, 0.05, 5.0, True),
        ClusterCutMetric(7, 0.91, 0.05, 0.80, 0.24, 0, 0, 2, 5, 0.33, 0.04, 8.2, True),
        ClusterCutMetric(8, 0.86, 0.02, 0.80, 0.30, 0, 1, 1, 5, 0.35, 0.04, 8.7, False),
    ]
    assert select_empirical_k(metrics) == 7

    with pytest.raises(ValueError, match="No admissible cluster cut"):
        select_empirical_k([metrics[0], metrics[3]])


def test_extract_diagonal_clusters_contiguous_spans() -> None:
    # Two clean disjoint blocks of 2 directional traits across 4 synthetic regions
    traits = ["↑ Aerobic", "↑ Anaerobic", "↓ Aerobic", "↓ Anaerobic"]
    incidence = np.array(
        [
            [1, 0, 0, 1],
            [1, 0, 0, 1],
            [0, 1, 1, 0],
            [0, 1, 1, 0],
        ],
        dtype=int,
    )
    z_tree = linkage(pdist(incidence.T, metric="jaccard"), method="average")
    leaf_order = leaves_list(z_tree)
    ordered = [traits[int(i)] for i in leaf_order]
    clusters = extract_diagonal_clusters(ordered, z_tree, leaf_order, k=2)

    assert len(clusters) == 2
    assert clusters[0].start_idx == 0
    assert clusters[0].end_idx == 1
    assert clusters[1].start_idx == 2
    assert clusters[1].end_idx == 3
    for cl in clusters:
        assert len(cl.directional_traits) == len(cl.trait_ids) == len(cl.signs) == 2
        for dt, sgn in zip(cl.directional_traits, cl.signs, strict=True):
            assert sgn == (1 if dt.startswith("↑ ") else -1)


def test_cochran_mantel_haenszel_greater_stratified_and_confounded() -> None:
    # Strong consistent within-stratum enrichment across 2 strata
    cmh_or, cmh_p = cochran_mantel_haenszel_greater([(18, 2, 4, 16), (15, 3, 5, 17)])
    assert cmh_or > 10.0
    assert cmh_p < 1e-5

    # Pure confounding across strata (50% active in stratum 1, 10% in stratum 2 regardless of group)
    conf_or, conf_p = cochran_mantel_haenszel_greater([(10, 10, 5, 5), (1, 9, 2, 18)])
    assert np.isclose(conf_or, 1.0, atol=1e-6)
    assert conf_p > 0.4


def test_cluster_enrichment_scoring_and_flags() -> None:
    # 20 synthetic studies: S0..S9 are Crohn's disease in Feces with strong C1 shift;
    # S10..S19 are Asthma in Lower airway with opposite shift.
    study_ids = [f"S{i}" for i in range(20)]
    dz = pd.DataFrame(
        {
            "METPO:1000608": [2.0] * 10 + [-1.5] * 10,
            "METPO:1000607": [-2.0] * 10 + [1.5] * 10,
        },
        index=study_ids,
    )
    ora_net = pd.DataFrame(
        {
            "METPO:1000608": [2] * 10 + [0] * 10,
            "METPO:1000607": [-2] * 10 + [0] * 10,
        },
        index=study_ids,
    )
    sr_index = pd.MultiIndex.from_tuples(
        [
            (f"S{i}", "Feces (stool)" if i < 10 else "Lower airway, bronchus & lung")
            for i in range(20)
        ],
        names=["study_id", "region"],
    )
    sr_dz = dz.copy()
    sr_dz.index = sr_index

    cohort = StudyCohortData(
        study_dz=dz,
        study_ora_net=ora_net,
        study_conditions={f"S{i}": {"Crohn's disease" if i < 10 else "Asthma"} for i in range(20)},
        study_categories={
            f"S{i}": {"Inflammatory bowel disease" if i < 10 else "Allergic & respiratory"}
            for i in range(20)
        },
        study_regions={
            f"S{i}": {"Feces (stool)" if i < 10 else "Lower airway, bronchus & lung"}
            for i in range(20)
        },
        study_systems={
            f"S{i}": {"Gastrointestinal" if i < 10 else "Airway & respiratory"} for i in range(20)
        },
        study_region_dz=sr_dz,
        study_region_conditions={
            (f"S{i}", "Feces (stool)" if i < 10 else "Lower airway, bronchus & lung"): {
                "Crohn's disease" if i < 10 else "Asthma"
            }
            for i in range(20)
        },
        study_region_categories={
            (f"S{i}", "Feces (stool)" if i < 10 else "Lower airway, bronchus & lung"): {
                "Inflammatory bowel disease" if i < 10 else "Allergic & respiratory"
            }
            for i in range(20)
        },
        condition_ontology={"Crohn's disease": "EFO:0000384", "Asthma": "MONDO:0004979"},
    )
    cluster = DiagonalCluster(
        cluster_id="C1",
        short_name="C1: ↑ Facultative / ↓ Oblig. anaer.",
        start_idx=0,
        end_idx=1,
        directional_traits=("↑ Facultative (aer./anaer.)", "↓ Obligately anaerobic"),
        trait_ids=("METPO:1000608", "METPO:1000607"),
        signs=(1, -1),
    )

    sc, active = compute_cluster_study_scores(dz, cluster)
    assert bool(active.iloc[:10].all())
    assert not bool(active.iloc[10:].any())
    assert float(sc.iloc[0]) == pytest.approx(2.0)

    ora_act = compute_cluster_ora_activation(ora_net, cluster)
    assert bool(ora_act.iloc[:10].all())
    assert not bool(ora_act.iloc[10:].any())

    cond_df = score_condition_enrichment(cohort, [cluster], min_studies=5)
    assert not bool(cond_df["post_selection_descriptive"].any())
    crohns = cond_df[cond_df["condition"] == "Crohn's disease"].iloc[0]
    assert bool(crohns["significant_bh_005"])
    assert float(crohns["rank_biserial_r"]) == pytest.approx(1.0)

    cat_df = score_category_enrichment(cohort, [cluster], min_studies=5)
    assert not bool(cat_df["post_selection_descriptive"].any())
    ibd = cat_df[cat_df["clinical_category"] == "Inflammatory bowel disease"].iloc[0]
    assert bool(ibd["significant_bh_005"])

    anat_df = score_anatomy_enrichment(cohort, [cluster])
    assert bool(anat_df["post_selection_descriptive"].all())
    feces = anat_df[anat_df["anatomical_group"] == "Feces (stool)"].iloc[0]
    assert bool(feces["significant_bh_005"])
