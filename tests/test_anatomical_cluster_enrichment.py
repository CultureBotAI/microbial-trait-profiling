"""Unit tests for diagonal trait-cluster selection and anatomy/condition enrichment."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist

from mtp.anatomical_cluster_enrichment import (
    CONDITION_CATEGORY_MAP,
    CURATED_C1_C8_MEMBERS,
    ClusterCutMetric,
    DiagonalCluster,
    StudyCohortData,
    _paired_profiles,
    cochran_mantel_haenszel_greater,
    compute_cluster_ora_activation,
    compute_cluster_study_scores,
    evaluate_partition_metric,
    extract_curated_clusters,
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


def test_condition_scoring_uses_both_tables_from_cohorts_checkout(tmp_path: Path) -> None:
    methods = tmp_path / "methods"
    methods.mkdir()
    (methods / "condition_aliases.tsv").write_text(
        "condition\tharmonized_condition\nHIV infection\tHIV-1 infection\n"
    )
    (methods / "hiv_contrast_audit.tsv").write_text(
        "experiment_id\tcondition\tscope\n"
        "bsdb:24399150-1\tHIV infection\thiv_vs_control\n"
        "bsdb:24451087-1\tHIV infection\tneither\n"
    )
    contrasts = pd.DataFrame(
        [
            ("bsdb:24399150", "bsdb:24399150-1", "HIV infection", "Skin", 2, 1),
            ("bsdb:24451087", "bsdb:24451087-1", "HIV infection", "Skin", -3, -1),
            ("S3", "E3", "Obesity", "Skin", 0, 0),
        ],
        columns=["study_id", "experiment_id", "condition", "region", "trait", "ora_trait"],
    )
    cluster = DiagonalCluster("C1", "C1", 0, 0, ("↑ trait",), ("trait",), (1,))
    default = StudyCohortData(contrasts, {})
    default_rows = score_condition_enrichment(default, [cluster], min_studies=1).set_index(
        "condition"
    )
    assert default_rows.loc["HIV infection", "n_studies"] == 2
    selected = replace(default, methods_dir=methods)
    selected_rows = score_condition_enrichment(selected, [cluster], min_studies=1).set_index(
        "condition"
    )
    assert set(selected_rows.index) == {"HIV-1 infection", "Obesity"}
    selected_group = selected_rows.loc["HIV-1 infection"]
    assert (
        selected_group.n_studies,
        selected_group.n_studies_out,
        selected_group.median_score_in,
    ) == (1, 1, 2)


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
    comparisons = pd.concat([dz, ora_net.add_prefix("ora_")], axis=1)
    comparisons["study_id"] = study_ids
    comparisons["experiment_id"] = [sid + "-1" for sid in study_ids]
    comparisons["condition"] = ["Crohn's disease"] * 10 + ["Asthma"] * 10
    comparisons["category"] = comparisons["condition"].map(CONDITION_CATEGORY_MAP)
    comparisons["region"] = ["Feces (stool)"] * 10 + ["Lower airway, bronchus & lung"] * 10
    comparisons["system"] = ["Gastrointestinal"] * 10 + ["Airway & respiratory"] * 10
    cohort = StudyCohortData(
        comparisons=comparisons,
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


def test_scope_before_study_scoring_and_disjoint_comparison_studies() -> None:
    # The audited paper has one direct HIV comparison and one unsupported comparison.
    # The all-contrasts category sensitivity includes both. A second paper has only
    # a mixed-support HIV experiment and should disappear from the paired condition family.
    rows = [
        ("bsdb:29411528", "bsdb:29411528-1", "HIV infection", "Feces (stool)", 1, 1),
        ("bsdb:29411528", "bsdb:29411528-2", "HIV infection", "Skin", -9, -2),
        ("bsdb:29411528", "other-1", "Asthma", "Skin", 30, 5),
        ("bsdb:31078141", "bsdb:31078141-1", "HIV infection", "Skin", -10, -3),
        ("other", "other-2", "Asthma", "Feces (stool)", -1, 0),
    ]
    traits = ["METPO:1000608"]
    contrasts = pd.DataFrame(
        rows,
        columns=["study_id", "experiment_id", "condition", "region", *traits, "ora_METPO:1000608"],
    )
    contrasts["category"] = contrasts["condition"].map(CONDITION_CATEGORY_MAP)
    contrasts["system"] = contrasts["region"].map(
        {"Feces (stool)": "Gastrointestinal", "Skin": "Integumentary"}
    )
    cluster = DiagonalCluster("C1", "C1", 0, 0, ("↑ Facultative",), tuple(traits), (1,))
    cohort = StudyCohortData(contrasts, {})
    conditions = score_condition_enrichment(cohort, [cluster], min_studies=1).set_index("condition")
    hiv = conditions.loc["HIV infection"]
    assert (hiv.n_studies, hiv.n_studies_out, hiv.median_score_in, hiv.median_score_out) == (
        1,
        1,
        1,
        -1,
    )
    assert (hiv.active_in, hiv.ora_active_in, hiv.cmh_single_region_studies) == (1, 1, 1)
    categories = score_category_enrichment(cohort, [cluster], min_studies=1).set_index(
        "clinical_category"
    )
    infectious = categories.loc["Infectious & viral diseases"]
    assert (
        infectious.n_studies,
        infectious.n_studies_out,
        infectious.median_score_in,
        infectious.median_score_out,
    ) == (2, 1, -7, -1)
    assert (infectious.active_in, infectious.ora_active_in) == (0, 0)
    sites = score_anatomy_enrichment(cohort, [cluster]).set_index("anatomical_group")
    stool = sites.loc["Feces (stool)"]
    assert (
        stool.n_studies,
        stool.n_studies_out,
        stool.median_score_in,
        stool.median_score_out,
    ) == (2, 1, 0, -10)
    assert (stool.active_in, stool.ora_active_in) == (1, 1)


def test_cmh_uses_single_region_studies_and_reports_an_informative_crude_comparison() -> None:
    # Four informative studies in one region, one study in an uninformative stratum
    # and one study spanning both regions (excluded from CMH across the family).
    rows = [
        ("A", "Asthma", "Skin", 1),
        ("B", "Asthma", "Skin", -1),
        ("C", "Psoriasis", "Skin", -1),
        ("D", "Psoriasis", "Skin", -1),
        ("E", "Psoriasis", "Feces (stool)", 1),
        ("F", "Asthma", "Feces (stool)", 1),
        ("F", "Asthma", "Skin", 1),
    ]
    contrasts = pd.DataFrame(rows, columns=["study_id", "condition", "region", "trait"])
    contrasts["experiment_id"] = contrasts.index.astype(str)
    contrasts["ora_trait"] = 0
    cluster = DiagonalCluster("C1", "C1", 0, 0, ("↑ trait",), ("trait",), (1,))
    result = score_condition_enrichment(StudyCohortData(contrasts, {}), [cluster], min_studies=1)
    asthma = result.set_index("condition").loc["Asthma"]
    assert (asthma.n_studies, asthma.n_studies_out, asthma.cmh_single_region_studies) == (3, 3, 5)
    assert (asthma.cmh_informative_strata, asthma.cmh_studies_in, asthma.cmh_studies_out) == (
        1,
        2,
        2,
    )
    assert np.isposinf(asthma.cmh_unstratified_fisher_or)
    assert asthma.cmh_unstratified_fisher_p == pytest.approx(0.5)
    assert np.isnan(asthma.ora_fisher_or)


def test_cmh_sparse_or_uninformative_strata() -> None:
    # At residual 0.5 and 1 with symmetric margins, compare the signed score
    # against its one-sided normal survival probability without a correction.
    _, half = cochran_mantel_haenszel_greater([(1, 0, 0, 1)])
    _, one = cochran_mantel_haenszel_greater([(2, 0, 0, 2)])
    assert half == pytest.approx(0.15865525393145707)
    assert one == pytest.approx(0.0416322583317752)
    assert one < half
    odds, p = cochran_mantel_haenszel_greater([(3, 2, 0, 0)])
    assert np.isnan(odds)
    assert np.isnan(p)


def test_missing_and_duplicate_paired_profile_keys() -> None:
    keys = pd.DataFrame({"study_id": ["A"], "experiment_id": ["A-1"]})
    inc = keys.assign(inc_dec="inc")
    complete = pd.concat([inc, keys.assign(inc_dec="dec")])
    assert len(_paired_profiles(complete, keys)) == 2
    with pytest.raises(ValueError, match="Expected paired"):
        _paired_profiles(inc, keys)
    with pytest.raises(ValueError, match="Expected paired"):
        _paired_profiles(complete.iloc[:0], keys)
    with pytest.raises(pd.errors.MergeError):
        _paired_profiles(pd.concat([complete, inc]), keys)


def test_curated_c1_c8_partition_structure_and_metrics() -> None:
    ordered = [t for grp in CURATED_C1_C8_MEMBERS for t in grp]
    assert len(CURATED_C1_C8_MEMBERS) == 8
    assert len(ordered) == 25
    clusters = extract_curated_clusters(ordered)
    assert [c.cluster_id for c in clusters] == [f"C{i}" for i in range(1, 9)]
    assert [len(c.directional_traits) for c in clusters] == [3, 5, 3, 2, 3, 2, 3, 4]
    assert "↑ Anaerobic" in clusters[1].directional_traits
    assert "↑ Anaerobic" not in clusters[2].directional_traits
    assert clusters[4].directional_traits == (
        "↑ Aerobic",
        "↓ Arsenate reduction",
        "↓ Obligately anaerobic",
    )
    assert clusters[5].directional_traits == ("↑ Coccus shaped", "↑ High temp. optimum")
    assert clusters[6].directional_traits == (
        "↓ Cellulose catabolism",
        "↑ Arsenate reduction",
        "↓ Xylan catabolism",
    )

    cooc = np.eye(25, dtype=int) * 2
    for cl in clusters:
        for i in range(cl.start_idx, cl.end_idx + 1):
            for j in range(cl.start_idx, cl.end_idx + 1):
                if i != j:
                    cooc[i, j] = 1
    metric = evaluate_partition_metric(ordered, cooc, 0.8008, clusters)
    assert metric.k == 8
    assert metric.n_contradictions == 0
    assert metric.n_singletons == 0
    assert metric.admissible
    assert metric.mean_silhouette > 0.0

    with pytest.raises(ValueError, match="do not match ordered heatmap traits"):
        extract_curated_clusters(list(reversed(ordered)))


def test_partition_metrics_require_exact_nonoverlapping_membership() -> None:
    groups = CURATED_C1_C8_MEMBERS[:2]
    ordered = [trait for group in groups for trait in group]
    with pytest.raises(ValueError, match="nonempty groups"):
        extract_curated_clusters(ordered, (groups[0], (), groups[1]))
    first, second = extract_curated_clusters(ordered, groups)
    cooc = np.eye(len(ordered), dtype=int)
    with pytest.raises(ValueError, match="cover every"):
        evaluate_partition_metric(ordered, cooc, 0.8, [second])
    with pytest.raises(ValueError, match="Overlapping"):
        evaluate_partition_metric(ordered, cooc, 0.8, [first, first, second])
    with pytest.raises(ValueError, match="Invalid diagonal interval"):
        evaluate_partition_metric(
            ordered, cooc, 0.8, [first, replace(second, end_idx=len(ordered))]
        )
    with pytest.raises(ValueError, match="do not match"):
        evaluate_partition_metric(
            ordered, cooc, 0.8, [first, replace(second, directional_traits=groups[0])]
        )
