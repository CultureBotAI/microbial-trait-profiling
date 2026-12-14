"""Rebuild #1047 manuscript result rows from saved release tables (2026-12-11).

Inputs: the C2 assembly's quantitative tables, the 548-study manuscript analysis
bundle, and the repository's tracked coverage tables. Output: a claim ledger TSV.
Pass the manuscript and analysis bundle roots explicitly; see the CLI help.
"""

import argparse
import csv
import io
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from issue1047_cohort_enrichment_ledger import tracked_bytes, tracked_digest, verified_bytes
from scipy.stats import false_discovery_control, wilcoxon

ROOT = Path(__file__).resolve().parents[2]
CORE = "run-45e0c71a8fe14187b887a50644283250"
# pragma: allowlist nextline secret
ANALYSIS = "559ab0b8d094c544f6b56cb50e1142c38fd00d48"
# pragma: allowlist nextline secret
PD_COMMIT = "2fab634a9efd56ba8c1c1ea0b1b80e964a0a4639"
# pragma: allowlist nextline secret
FIGURE_CODE = "4a3c6d0c9a00e38d14fd4c04130a8a225f3b7a7e"
# pragma: allowlist nextline secret
FIGURE_3_COMMIT = "f86fed645b3db2fe03b4030d22807f2cd5252e59"
FIGURE_3_TABLE = Path(
    "trait-visualization/archive/manuscript-figs-3-5-s5/slide40_342_union_traits_summary.tsv"
)
TABLES = "data_tables/m5_final_run_20261204/tier12-phenotype"
PD_DIR = "figures/fig6_fig7_548_hiv_2fab634_20261207"
SCAN = "m5_C2-final-559ab0b-assembled-20261123_tier12-phenotype_selection-scan"
COVER = "trait-visualization/trait-profile-investigation/taxa-coverage-tier1-2-subject-controls"
FIELDS = [
    "claim_id",
    "location",
    "value",
    "unit",
    "population",
    "run_id",
    "producer_commit",
    "source_path",
    "sha256",
    "field",
    "selection",
    "verification",
]
POP = "548-study subject-control cohort"
PD = "Parkinson's disease"
CELL = "METPO:2000103|GO:0030245"
ARMS = Path("P-358485d/runs/tier12-phenotype/arms")
# Release arm manifest digests recorded in tier12-phenotype/verified.json.
ARM_MANIFESTS = {
    # pragma: allowlist nextline secret
    "jed": "8dc94c5a8981613a6d821edd89523e87ff8afdc6a2eecf2decf4ececa2d73eba",
    # pragma: allowlist nextline secret
    "noel": "e09008677af9771c14dd0fec131ee5a93399eb1896e0feed949bca914e48f97a",
}
# pragma: allowlist nextline secret
COVERAGE_MANIFEST_COMMIT = "34fe02c34be03531431e354cd7c320a3d242f9bf"
# Saved C2 phenotype exports, including the pair-table hash in three_test_run.json.
# The Figure 6 and 7 exports match the run_post_2fab634 source tables.
# The S3 export matches the case-control out548/six-shared-traits result at FIGURE_CODE.
EXPORT_DIGESTS = {
    # pragma: allowlist nextline secret
    "trait_summary.tsv": "1044ab9ea70632212ab998a9a4b546dd8211ac5535282d811370d70eb1f1bfe1",
    # pragma: allowlist nextline secret
    "stool_disease_shifts.tsv": "d4a36a93f60ae930ddeed94fcf15a30debf51a9f6fa54b80f04d56877e758fc3",
    "stool_study_sensitivity.tsv": (
        # pragma: allowlist nextline secret
        "7b369f1da7e82836b4eee3809a06b39006dd82aa023cae5736baf4c67b2b40ff"
    ),
    "composition_pair_delta_z.tsv": (
        # pragma: allowlist nextline secret
        "630ae812042f9654854ceca93a732161c34213ec0e3783d611ee0024dacb3de9"
    ),
    "pd_condition_taxon_trait_network_condition_taxon_tests.tsv": (
        # pragma: allowlist nextline secret
        "4f668fd2ee673a7a5292b97ef5e8433ce7a48447b62619c0ce375f2d13f132df"
    ),
    "pd_condition_taxon_trait_network_condition_trait_tests.tsv": (
        # pragma: allowlist nextline secret
        "4b6833a9d60e2fd9a5441bea50ef09b6a54075b6e7fe24dd8b2102823fbd36af"
    ),
    "pd_ecological_reporter_combined_condition_selection.tsv": (
        # pragma: allowlist nextline secret
        "5e70b7d214fff4d0f85988614223aeeb8d9e54b56afe83f771fa07ea6b02e4e6"
    ),
    "pd_ecological_reporter_combined_condition_trait_summary.tsv": (
        # pragma: allowlist nextline secret
        "ad2cccb1c997b0810f864f9175eca02165e8daaaef82760dfbb91355189bedca"
    ),
    "six_shared_trait_condition_body_site_direction_contrasts.tsv": (
        # pragma: allowlist nextline secret
        "43762e104fc3c56884656f6155b3919f4e5def738960c5d5605bdf04f8105aa0"
    ),
    "selection_scan_triples.tsv.gz": (
        # pragma: allowlist nextline secret
        "83176ae47f6d741558530c3077f8f330122612fc212fc26389cbb86ce7b0d3de"
    ),
}


class Source:
    """Bind each calculation to the byte identity and logical path of its input."""

    def __init__(self, path, logical, run, commit, expected):
        self.logical = str(logical)
        self.run = run
        self.commit = commit
        self.sha = expected
        self.data = verified_bytes(path, expected)

    def table(self):
        compression = "gzip" if self.logical.endswith(".gz") else None
        return pd.read_csv(
            io.BytesIO(self.data), sep="\t", compression=compression, low_memory=False
        )


def slug(value):
    return re.sub("[^a-z0-9]+", "-", value.lower()).strip("-")


def emit(rows, source, key, loc, val, unit, field, where):
    rows.append(
        [
            key,
            loc,
            str(val),
            unit,
            POP,
            source.run,
            source.commit,
            source.logical,
            source.sha,
            field,
            where,
            "recomputed from source bytes",
        ]
    )


def figure_three_coordinates(summary, artwork):
    """Verify the two coordinates and study vote of every trait against the archived plot."""
    summary = summary.sort_index()
    art = artwork.set_index("trait").sort_index()
    if not art.index.is_unique:
        raise ValueError("Duplicate trait in the published Figure 3 coordinates")
    pd.testing.assert_index_equal(art.index, summary.index)
    for plotted, field in (
        ("sdz_active", "sdz_active_studies"),
        ("sdz_up", "sdz_up"),
        ("sdz_down", "sdz_down"),
    ):
        np.testing.assert_array_equal(art[plotted], summary[field])
    np.testing.assert_allclose(
        art.study_mean_delta_z, summary.study_mean_delta_z, rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(
        art.sdz_pct_up, 100 * summary.sdz_up / summary.sdz_active_studies, rtol=0, atol=1e-12
    )
    active = art[art.sdz_active >= 50]
    return len(active), active.study_mean_delta_z.corr(active.sdz_pct_up)


def composition(rows, source, nine):
    t = source.table().set_index("trait")
    if not t.noel_studies_scored.eq(t.noel_studies_up + t.noel_studies_down).all():
        raise ValueError("Direction-test support differs from the non-tied study count")
    art = pd.read_csv(io.BytesIO(tracked_bytes(ROOT, FIGURE_3_COMMIT, FIGURE_3_TABLE)), sep="\t")
    n_figure3, figure3_r = figure_three_coordinates(t, art)
    raw_active = t[t.noel_studies_scored >= 50]
    by = t[t.study_t_q_by <= 0.05]
    bh = t[t.study_t_q_bh <= 0.05]
    enriched = t.ora_enriched_inc + t.ora_enriched_dec

    def add(key, val, unit, field, rule, loc="Results; Table 1"):
        emit(rows, source, "composition-" + key, loc, val, unit, field, rule)

    if not t.composition_zero_total_policy.eq("retained_as_zero_fraction").all():
        raise ValueError("Unexpected composition zero-total policy")
    for field, unit in (
        ("composition_pairs", "paired experiments"),
        ("composition_studies", "studies"),
    ):
        [denominator] = t[field].unique()
        emit(
            rows,
            source,
            field.replace("_", ".", 1),
            "Methods paired composition (Analysis A)",
            denominator,
            unit,
            field,
            "constant across traits; zero-total profiles retained as zero fractions",
        )
    add("by", len(by), "traits", "study_t_q_by", "count q <= 0.05")
    add("bh", len(bh), "traits", "study_t_q_bh", "count q <= 0.05")
    add(
        "bh-only",
        len(bh) - len(by),
        "traits",
        "study_t_q_bh,study_t_q_by",
        "BH q <= 0.05 and BY q > 0.05",
    )
    add("strong-bh", (t.study_t_q_bh <= 0.001).sum(), "traits", "study_t_q_bh", "count q <= 0.001")
    add(
        "up",
        (by.study_mean_delta_z > 0).sum(),
        "traits",
        "study_mean_delta_z",
        "BY q <= 0.05 and mean > 0",
    )
    add(
        "down",
        (by.study_mean_delta_z < 0).sum(),
        "traits",
        "study_mean_delta_z",
        "BY q <= 0.05 and mean < 0",
    )
    for trait, row in by.sort_index().iterrows():
        add(
            "dz-" + slug(trait),
            f"{row.study_mean_delta_z:.2f}",
            "mean delta-z",
            "study_mean_delta_z",
            f"trait = {trait}; study_t_q_by <= 0.05",
        )
    add(
        "candidate-overlap",
        len(by.index.intersection(nine)),
        "traits",
        "study_t_q_by",
        "BY q <= 0.05 intersect direction-traits",
        "Results; Figure 5",
    )
    voting = np.sign(by.ora_enriched_inc - by.ora_enriched_dec)
    add(
        "directions-agree",
        (voting == np.sign(by.study_mean_delta_z)).sum(),
        "traits",
        "ora_enriched_inc,ora_enriched_dec,study_mean_delta_z",
        "composition BY discoveries; ORA list balance and mean shift have the same sign",
    )
    for trait, qval in t.loc[t.noel_q_by_nominal <= 0.05, "noel_q_by_nominal"].items():
        add("sign-by-q-" + slug(trait), f"{qval:.3f}", "BY q", "noel_q_by_nominal", trait)
    add(
        "anaerobic-ora",
        enriched.at["METPO:1000603"],
        "lists",
        "ora_enriched_inc,ora_enriched_dec",
        "trait = METPO:1000603; sum both directions",
    )
    add(
        "bh-no-ora",
        (enriched.loc[bh.index] == 0).sum(),
        "traits",
        "study_t_q_bh,ora_enriched_inc,ora_enriched_dec",
        "composition BH q <= 0.05 without any enriched list",
    )
    for method in ("bh", "by"):
        col = f"noel_q_{method}_nominal"
        add(
            "sign-" + method,
            (t[col] <= 0.05).sum(),
            "traits",
            col,
            "directional study sign test; q <= 0.05",
        )
        col = f"ora_direction_{method}_q"
        add(
            "ora-asymmetry-" + method,
            (t[col] <= 0.05).sum(),
            "traits",
            col,
            "ORA directional asymmetry; q <= 0.05",
        )
    add(
        "corr-active",
        n_figure3,
        "traits",
        "sdz_active_studies",
        "at least 50 studies with a non-tied study-mean paired delta-z",
        "Figure 3",
    )
    for key, val in (
        ("corr-study", f"{figure3_r:.2f}"),
        ("corr-study-unrounded", repr(float(figure3_r))),
    ):
        add(
            key,
            val,
            "Pearson r",
            "study_mean_delta_z,sdz_up,sdz_active_studies",
            "sdz_active_studies >= 50; all mean and vote coordinates checked against "
            f"{FIGURE_3_COMMIT}:{FIGURE_3_TABLE}",
            "Figure 3",
        )
    add(
        "corr-comparison",
        f"{raw_active.experiment_mean_delta_z.corr(raw_active.noel_share_up):.2f}",
        "Pearson r",
        "experiment_mean_delta_z,noel_share_up",
        "historical comparison-weighted panel; at least 50 non-tied raw-fraction study votes",
        "Figure S4",
    )
    add(
        "ora-repeated",
        (enriched >= 2).sum(),
        "traits",
        "ora_enriched_inc,ora_enriched_dec",
        "sum of directional list counts >= 2",
    )
    add(
        "ora-repeated-no-by",
        ((enriched >= 2) & ~t.index.isin(by.index)).sum(),
        "traits",
        "ora_enriched_inc,ora_enriched_dec,study_t_q_by",
        "sum >= 2 and no composition BY discovery",
    )
    add(
        "ora-unique-no-bh",
        ((enriched > 0) & ~t.index.isin(bh.index)).sum(),
        "traits",
        "ora_enriched_inc,ora_enriched_dec,study_t_q_bh",
        "sum > 0 and no composition BH discovery",
    )
    for direction in ("inc", "dec"):
        col = "ora_enriched_" + direction
        add(
            "temperature-" + direction,
            int(t.at["METPO:1000447", col]),
            "lists",
            col,
            "trait = METPO:1000447",
        )
    standard = t.study_mean_delta_z.abs() / t.study_delta_z_sd
    add(
        "standardized-min-by",
        f"{standard[standard.index.isin(by.index)].min():.3f}",
        "absolute standardized shift",
        "study_mean_delta_z,study_delta_z_sd,study_t_q_by",
        "minimum abs(mean)/SD among BY discoveries",
    )
    add(
        "standardized-max-rest",
        f"{standard[~standard.index.isin(by.index)].max():.3f}",
        "absolute standardized shift",
        "study_mean_delta_z,study_delta_z_sd,study_t_q_by",
        "maximum abs(mean)/SD among remaining traits",
    )
    active_ora = enriched > 0
    rho = t.study_mean_delta_z[active_ora].abs().corr(enriched[active_ora], method="spearman")
    add(
        "ora-rank",
        f"{rho:.2f}",
        "Spearman rho",
        "study_mean_delta_z,ora_enriched_inc,ora_enriched_dec",
        "absolute mean shift against sum of enriched lists among traits with >=1 enriched list",
    )


def stool(rows, get, nine):
    direction = np.array([1] * 4 + [-1] * 5)
    for file, weighting, loc in (
        ("stool_study_sensitivity.tsv", "study", "Figure 5A"),
        ("stool_disease_shifts.tsv", "comparison", "Figure S4B"),
    ):
        source = get(file)
        t = source.table()
        cells = t.pivot(index="condition", columns="trait", values="mean_delta_z").loc[:, nine]
        same = np.sign(cells).eq(direction).sum(axis=1)
        if weighting == "study":
            for row in (
                t[["condition", "n_studies", "n_comparisons"]].drop_duplicates().itertuples()
            ):
                for col, unit in (("n_studies", "studies"), ("n_comparisons", "comparisons")):
                    emit(
                        rows,
                        source,
                        "stool-" + slug(row.condition) + "-" + unit,
                        loc,
                        getattr(row, col),
                        unit,
                        col,
                        "exact Feces; " + row.condition,
                    )
        for condition, n in same.items():
            key = f"stool-{weighting}-{slug(condition)}"
            emit(
                rows,
                source,
                key,
                loc,
                n,
                "direction-matched traits",
                "condition,trait,mean_delta_z",
                f"{condition}; nine direction-traits in file order, signs ++++-----",
            )
        emit(
            rows,
            source,
            f"stool-{weighting}-matched",
            loc,
            same.sum(),
            "matched cells",
            "condition,trait,mean_delta_z",
            "sum of direction matches over seven diagnoses",
        )
        emit(
            rows,
            source,
            f"stool-{weighting}-cells",
            loc,
            cells.size,
            "cells",
            "condition,trait",
            "number of unique diagnosis-by-trait cells",
        )


def pd_results(rows, get):
    source = get("pd_condition_taxon_trait_network_condition_trait_tests.tsv")
    t = source.table().dropna(subset=["q_value"])

    def add(key, val, unit, field, rule, loc="Figure 6"):
        emit(rows, source, "pd-" + key, loc, val, unit, field, rule)

    add("trait-tests", len(t), "condition-trait tests", "q_value", "finite BH q")
    add(
        "eligible-conditions",
        t.condition.nunique(),
        "conditions",
        "condition,q_value",
        "distinct conditions with finite trait-test q",
    )
    add(
        "trait-min-q",
        f"{t.q_value.min():.2f}",
        "BH q",
        "q_value",
        "minimum over eligible condition-trait tests",
    )
    add("traits-q20", (t.q_value <= 0.2).sum(), "condition-trait tests", "q_value", "q <= 0.20")
    add("traits-q05", (t.q_value <= 0.05).sum(), "condition-trait tests", "q_value", "q <= 0.05")
    for item in t[t.condition == PD].itertuples():
        tag = slug(item.trait_id)
        add(
            tag + "-shift",
            f"{item.mean_contrast:.2f}",
            "mean delta-z",
            "mean_contrast",
            f"condition = {PD}; trait_id = {item.trait_id}",
        )
        add(
            tag + "-p",
            f"{item.p_value:.2g}",
            "nominal p",
            "p_value",
            f"condition = {PD}; trait_id = {item.trait_id}",
        )
    source = get("pd_condition_taxon_trait_network_condition_taxon_tests.tsv")
    t = source.table().dropna(subset=["q_value"])
    add("taxon-tests", len(t), "condition-taxon tests", "q_value", "finite BH q")
    add(
        "taxon-discoveries",
        (t.q_value <= 0.05).sum(),
        "condition-taxon tests",
        "q_value",
        "q <= 0.05",
    )
    add(
        "taxon-exploratory",
        ((t.q_value > 0.05) & (t.q_value <= 0.20)).sum(),
        "condition-taxon tests",
        "q_value",
        "0.05 < q <= 0.20",
    )
    for row in t[t.q_value <= 0.05].itertuples():
        rule = f"condition = {row.condition}; taxon_id = {row.taxon_id}"
        add("taxon-" + slug(row.taxon_id) + "-q", f"{row.q_value:.3f}", "BH q", "q_value", rule)
        for col in ("increased_only_studies", "decreased_only_studies"):
            add("taxon-" + slug(row.taxon_id) + "-" + col, getattr(row, col), "studies", col, rule)
    source = get("pd_ecological_reporter_combined_condition_selection.tsv")
    selected = source.table().condition
    add(
        "selected-conditions",
        selected.nunique(),
        "conditions",
        "condition",
        "unique conditions satisfying figure selection",
        "Figure 7",
    )
    source = get("pd_ecological_reporter_combined_condition_trait_summary.tsv")
    summary = source.table()
    target = summary[
        (summary.condition == PD) & (summary.trait == "ecological-reporter composite")
    ].squeeze()
    for col in ("ci_low", "ci_high"):
        add(
            "composite-" + col,
            f"{target[col]:.2f}",
            "delta-z",
            col,
            "Parkinson's disease, composite, 95% interval",
            "Figure 7",
        )
    t = summary.pivot(
        index="condition", columns="trait", values="study_weighted_mean_contrast"
    ).loc[selected]
    composite = t["ecological-reporter composite"]
    rule = "restricted to pd-selected-conditions; equal-study means"
    add(
        "upper-right",
        ((composite > 0) & (t["cellulose catabolic process"] < 0)).sum(),
        "conditions",
        "trait,study_weighted_mean_contrast",
        rule + "; composite > 0 and cellulose < 0",
        "Figure 7",
    )
    add(
        "composite",
        f"{composite[PD]:.2f}",
        "mean delta-z",
        "study_weighted_mean_contrast",
        rule + "; Parkinson's disease, composite",
        "Figure 7",
    )
    add(
        "exceed-composite",
        (composite > composite[PD]).sum(),
        "conditions",
        "study_weighted_mean_contrast",
        rule + "; composite exceeds the Parkinson's mean",
        "Figure 7",
    )


def selection(rows, bundle):
    filename = "selection_scan_triples.tsv.gz"
    source = Source(
        bundle / SCAN / filename,
        f"bundle/{SCAN}/{filename}",
        CORE,
        ANALYSIS,
        EXPORT_DIGESTS[filename],
    )
    t = source.table()

    def add(key, val, unit, field, rule):
        emit(rows, source, "scan-" + key, "Results; selection sensitivity", val, unit, field, rule)

    cols = ["condition_a", "condition_b", "condition_c"]
    add(
        "conditions",
        len(set(t[cols].to_numpy().ravel())),
        "conditions",
        ",".join(cols),
        "distinct condition labels across slots",
    )
    add(
        "triples",
        len(t[cols].drop_duplicates()),
        "triples",
        ",".join(cols),
        "distinct ordered records of condition triples",
    )
    add("traits", t.trait_id.nunique(), "traits", "trait_id", "distinct traits")
    tests = t[t.test_status.eq("tested") & np.isfinite(t.u6_p_mean_distance)]
    add(
        "test-family",
        len(tests),
        "trait-triple tests",
        "test_status,u6_p_mean_distance",
        "tested with finite mean-distance p",
    )
    add(
        "bh-discoveries",
        (false_discovery_control(tests.u6_p_mean_distance, method="bh") <= 0.05).sum(),
        "trait-triple tests",
        "u6_p_mean_distance",
        "BH across scan-test-family, q <= 0.05",
    )
    lead = tests[(tests.trait_id == CELL) & tests.is_lead_triple].squeeze()
    for field, unit, val in (
        ("rank_mean_distance", "rank", int(lead.rank_mean_distance)),
        ("u6_p_mean_distance", "empirical p", f"{lead.u6_p_mean_distance:.2f}"),
        ("u6_draws", "permutations", int(lead.u6_draws)),
    ):
        add(
            "cellulose-" + field,
            val,
            unit,
            field,
            "lead triple and cellulose trait; mean-distance test",
        )


def anatomical(rows, pair, archive, nine):
    """Use the same case-control pairs, grouped as in the manuscript display."""
    from create_condition_body_site_guild_maps import v3_fully_grouped_condition_display_label

    meta = arm_source(archive, "jed", "profile_heatmap/paired_metadata.tsv")
    keys = ["study_id", "experiment_id"]
    m = meta.table()[[*keys, "condition", "body_site"]]
    d = pair.table()[[*keys, *nine]].merge(
        m, on=keys, validate="one_to_one", how="outer", indicator=True
    )
    if not d["_merge"].eq("both").all():
        raise ValueError("Paired metadata and delta-z table cover different comparisons")
    emit(
        rows,
        meta,
        "anatomy-pairs",
        "Figure 5; Figure S4",
        len(m),
        "comparisons",
        "study_id,experiment_id",
        "one-to-one join with composition pair deltas; no unmatched keys",
    )
    stool = d[d.body_site.str.strip() == "Feces"].copy()
    stool["category"] = [v3_fully_grouped_condition_display_label(v)[0] for v in stool.condition]
    groups = [
        "Neurologic / cognitive disease",
        "Metabolic / endocrine",
        "GI / digestive disease",
        "Infectious disease",
        "Colorectal neoplasia",
        "Cancer / neoplasia",
    ]
    conditions = stool.groupby("category")
    matrices = {
        "study": stool.groupby(["category", "study_id"])[nine].mean().groupby(level=0).mean(),
        "comparison": conditions[nine].mean(),
    }
    for weight, all_groups in matrices.items():
        loc = "Figure 5B" if weight == "study" else "Figure S4C"
        scores = np.sign(all_groups.loc[groups]).eq([1] * 4 + [-1] * 5)
        rule = (
            f"anatomy-pairs, Feces; v3 fully grouped conditions; equal {weight} weight;"
            " direction-traits"
        )
        for name, count in scores.sum(axis=1).items():
            emit(
                rows,
                pair,
                f"category-{weight}-{slug(name)}",
                loc,
                count,
                "matched traits",
                "paired trait deltas",
                rule + "; " + name,
            )
        emit(
            rows,
            pair,
            "categories-" + weight + "-matched",
            loc,
            int(scores.sum().sum()),
            "matched cells",
            "paired trait deltas",
            rule + "; six displayed categories",
        )
        emit(
            rows,
            pair,
            "categories-" + weight + "-cells",
            loc,
            scores.size,
            "cells",
            "paired trait deltas",
            rule + "; six displayed categories",
        )
    for name in groups:
        count = conditions.get_group(name).study_id.nunique()
        emit(
            rows,
            meta,
            "category-studies-" + slug(name),
            "Figure 5B",
            count,
            "studies",
            "body_site,condition,study_id",
            "Feces; v3 fully grouped condition = " + name,
        )
    sites = d.body_site.str.lower()
    patterns = {
        "oral": "saliva|plaque|oral|throat|tongue|gingiva|mouth|buccal|oropharynx|tonsil",
        "cervicovaginal": "vagin|cervix",
        "cervicovaginal-nonfecal": "vagin|cervix",
    }
    for site, pattern in patterns.items():
        mask = sites.str.contains(pattern, na=False)
        rule = f"anatomy-pairs; lower(body_site) matches {pattern}; within-study mean"
        if site == "cervicovaginal":
            rule += "; historical label filter includes mixed fecal specimen bsdb:30778155-1"
        elif site == "cervicovaginal-nonfecal":
            mask &= ~sites.str.contains(r"feces|faeces|stool|fecal|faecal", na=False)
            rule += "; exclude any label containing feces, faeces, stool, fecal or faecal"
        selected = d[mask]
        emit(
            rows,
            meta,
            site + "-studies",
            "Results; Figure 5",
            selected.study_id.nunique(),
            "studies",
            "body_site,study_id",
            rule,
        )
        for trait in ("METPO:1000603", "METPO:1000608"):
            effect = selected.groupby("study_id")[trait].mean()
            emit(
                rows,
                pair,
                site + "-shift-" + slug(trait),
                "Results; Figure 5",
                f"{effect.mean():.2f}",
                "mean delta-z",
                trait,
                rule + "; equal study weight",
            )
            pval = wilcoxon(effect[effect.abs() > 1e-12]).pvalue
            emit(
                rows,
                pair,
                site + "-p-" + slug(trait),
                "Results; Figure 5",
                f"{pval:.2g}",
                "nominal p",
                trait,
                rule + "; two-sided signed-rank test, abs(delta-z) > 1e-12",
            )


def supplement(rows, source):
    all_cells = source.table()
    cells = all_cells[all_cells.view_key == "grouped_direction_contrast"]
    tested = cells[cells.fisher_p_value.notna()]
    emit(
        rows,
        source,
        "s3-tests",
        "Figure S3",
        len(tested),
        "cells",
        "view_key,fisher_p_value",
        "grouped_direction_contrast; finite Fisher p",
    )
    flags = tested[tested.selected_after_bh]
    emit(
        rows,
        source,
        "s3-bh",
        "Figure S3",
        len(flags),
        "cells",
        "view_key,selected_after_bh",
        "grouped_direction_contrast; selected after BH",
    )
    for row in flags.itertuples():
        emit(
            rows,
            source,
            "s3-bh-" + slug(row.condition_body_site_pair + row.trait_id),
            "Figure S3",
            f"{row.fisher_q_value:.3g}",
            "BH q",
            "fisher_q_value",
            f"grouped_direction_contrast; {row.condition_body_site_pair}; {row.trait_id}",
        )


def arm_source(archive, arm, filename):
    path = ARMS / arm / filename
    manifest_path = archive / ARMS / arm / "arm_run.json"
    manifest = json.loads(verified_bytes(manifest_path, ARM_MANIFESTS[arm]))
    expected = {row["path"]: row["sha256"] for row in manifest["outputs"]}
    expected.update(
        {"inputs/" + Path(row["path"]).name: row["sha256"] for row in manifest["prepared_inputs"]}
    )
    return Source(archive / path, path, manifest["id"], manifest["git_commit"], expected[filename])


def cellulose(rows, archive):
    """Rebuild the signed fractions and leave-out on their separate scales."""
    from create_pd_cellulose_analysis import build_cellulose_model_tables

    keys = ["study_id", "experiment_id", "direction"]
    families = {"Lachnospiraceae": "NCBITaxon:186803", "Oscillospiraceae": "NCBITaxon:216572"}

    def noel(filename):
        return arm_source(archive, "noel", "table1_taxon_influence/" + filename)

    def add(src, key, value, unit, field, rule):
        emit(rows, src, "cellulose-" + key, "Results; Figures 6 and 7", value, unit, field, rule)

    pc_source = noel("profile_counts.tsv.gz")
    pc = pc_source.table()
    pc = pc[(pc.body_site == "Feces") & (pc.trait_key == CELL)].set_index(keys)
    add(
        pc_source,
        "stool-studies",
        pc.index.get_level_values("study_id").nunique(),
        "studies",
        "body_site,trait_key,study_id",
        "Feces; cellulose",
    )
    add(
        pc_source,
        "stool-pairs",
        len(pc.index.droplevel("direction").unique()),
        "comparisons",
        "body_site,trait_key,study_id,experiment_id",
        "Feces; cellulose; distinct pairs",
    )
    reps_source = noel("profile_reported_taxa.tsv.gz")
    reps = reps_source.table()
    reps = reps[reps.body_site == "Feces"][[*keys, "reported_taxon"]].drop_duplicates()
    add(
        reps_source,
        "reported-taxa",
        reps.reported_taxon.nunique(),
        "taxa",
        "reported_taxon,body_site",
        "distinct reported taxa in stool profiles for the contribution join",
    )
    source = noel("source_contributions.tsv.gz")
    contributions = source.table()
    contributions = contributions[contributions.trait_key == CELL]
    long = reps.merge(
        contributions[["reported_taxon", "count_contribution", "genus", "family"]],
        on="reported_taxon",
    )
    total = pc.full_non_mediadive_total

    def summed(frame):
        return frame.groupby(keys).count_contribution.sum().reindex(total.index, fill_value=0)

    baseline = summed(long)
    if not baseline.eq(pc.profile_count).all():
        raise ValueError("Taxon contributions do not reconstruct every stool profile count")

    def difference(profile):
        wide = profile.unstack("direction")
        return (wide.inc - wide.dec).groupby("study_id").mean()

    def contrast(frame):
        return difference(summed(frame) / total.where(total > 0))

    full = contrast(long)
    rule = (
        "cellulose-stool-pairs; cellulose-reported-taxa join; paired proportions over positive"
        " all-trait totals, then equal study weights"
    )
    add(
        source,
        "valid-fraction-studies",
        full.notna().sum(),
        "studies",
        "count_contribution",
        rule + "; count defined study means",
    )
    shares = {}
    for name, taxon in families.items():
        fraction = contrast(long[long.family == taxon]).mean() / full.mean()
        shares[name] = fraction
        add(
            source,
            slug(name),
            f"{100 * fraction:.1f}",
            "percent of signed fraction shift",
            "family,count_contribution",
            rule + "; " + taxon,
        )
    add(
        source,
        "two-families",
        f"{100 * sum(shares.values()):.1f}",
        "percent of signed fraction shift",
        "family,count_contribution",
        rule + "; sum both family contributions",
    )
    genera = {g: contrast(group).mean() / full.mean() for g, group in long.groupby("genus")}
    genus = max(genera, key=genera.get)
    add(
        source,
        "largest-genus",
        f"{100 * genera[genus]:.1f}",
        "percent of signed fraction shift",
        "genus,count_contribution",
        rule + f"; maximum signed genus share ({genus})",
    )
    matrix = arm_source(archive, "jed", "inputs/study_trait_profiles_wide.tsv")
    w = matrix.table()
    raw = w.drop(columns=["study_id", "experiment_id", "inc_dec"])
    raw = raw.loc[:, ~raw.columns.str.contains("mediadive", case=False)]
    denom = raw.sum(axis=1)
    matrix_totals = (
        w[["study_id", "experiment_id", "inc_dec"]]
        .rename(columns={"inc_dec": "direction"})
        .assign(total=denom)
        .set_index(keys)
    )
    if not matrix_totals.total.reindex(total.index).eq(total).all():
        raise ValueError(
            "The profile matrix and contribution ledger disagree on stool denominators"
        )
    log_all = np.log1p(1000 * w[CELL].div(denom.where(denom > 0)).fillna(0))
    mean, sd = log_all.mean(), log_all.std(ddof=0)
    add(
        matrix,
        "reference-profiles",
        len(w),
        "profiles",
        CELL,
        "entire selected matrix; global log-fraction reference for fixed-scale leave-out",
    )

    def zshift(counts):
        return difference(
            (np.log1p(1000 * counts.div(total.where(total > 0)).fillna(0)) - mean) / sd
        )

    base = zshift(baseline)
    leaveout = zshift(summed(long[~long.family.isin(families.values())]))
    rule = (
        "cellulose-stool-pairs, cellulose-reported-taxa and cellulose-reference-profiles; fixed"
        " non-MediaDive totals and pooled standardization; both families removed from numerator"
    )
    add(
        source,
        "two-families-removed",
        f"{100 * (1 - leaveout.mean() / base.mean()):.1f}",
        "percent reduction in mean delta-z",
        "family,count_contribution",
        rule,
    )
    add(
        source,
        "residual-p",
        f"{wilcoxon(leaveout[leaveout != 0]).pvalue:.3g}",
        "nominal p",
        "family,count_contribution",
        rule + "; two-sided Wilcoxon on nonzero study means",
    )
    meta_source = arm_source(archive, "jed", "profile_heatmap/profile_metadata.tsv")
    m = meta_source.table()
    profile_keys = ["study_id", "experiment_id", "inc_dec"]
    frame = m.merge(
        w[profile_keys].assign(cellulose_z=(log_all - mean) / sd),
        on=profile_keys,
        validate="one_to_one",
    )
    add(
        meta_source,
        "model-profiles",
        len(frame),
        "profiles",
        ",".join(profile_keys),
        "joined to cellulose-reference-profiles for study-clustered regression",
    )
    z = frame[["cellulose_z"]].rename(columns={"cellulose_z": CELL})
    model, _ = build_cellulose_model_tables(frame, z)
    interaction = model[
        (model.outcome == "cellulose_z") & (model.term == "pd_x_decreased")
    ].squeeze()
    add(
        matrix,
        "pd-interaction-p",
        f"{interaction.p_value:.2f}",
        "nominal p",
        CELL,
        "cellulose-model-profiles; stool cellulose z, PD by decreased interaction;"
        " OLS with study-clustered SE",
    )
    add(
        matrix,
        "pd-interaction-clusters",
        int(interaction.cluster_count),
        "studies",
        CELL,
        "cellulose-model-profiles; distinct study clusters in PD interaction model",
    )


def study_flips(rows, archive):
    source = arm_source(
        archive, "jed", "composition_calibration/composition_calibration_replicates.tsv"
    )
    table = source.table()
    tests = table[
        (table.stream == "complete_null_study_flip")
        & (table.correction == "BY")
        & (table.threshold == 0.05)
    ]
    if not tests.replicate.is_unique:
        raise ValueError("Multiple BY 0.05 results per study flip")
    rule = "complete_null_study_flip; study unit; BY threshold = 0.05"
    emit(
        rows,
        source,
        "composition-null-flips",
        "Results; composition robustness",
        len(tests),
        "replicates",
        "replicate",
        rule,
    )
    emit(
        rows,
        source,
        "composition-null-with-calls",
        "Results; composition robustness",
        tests.significant.gt(0).sum(),
        "replicates",
        "significant",
        rule + "; at least one discovery",
    )


def coverage(rows):
    filename = Path(COVER) / "taxa_kgmicrobe_coverage_details.tsv"
    manifest_path = Path(COVER) / "provenance.json"
    manifest = json.loads(
        verified_bytes(
            ROOT / manifest_path, tracked_digest(ROOT, COVERAGE_MANIFEST_COMMIT, manifest_path)
        )
    )
    source = Source(
        ROOT / filename,
        filename,
        "taxa-coverage-tier1-2-subject-controls",
        manifest["producer"]["code_commit"],
        manifest["outputs"][filename.name]["sha256"],
    )
    t = source.table()
    annotated = t.has_traits

    def add(key, val, unit, field, rule):
        emit(rows, source, "coverage-" + key, "Figure S5", val, unit, field, rule)

    add("taxa", t.taxon_id.nunique(), "taxa", "taxon_id", "distinct taxon identifiers")
    for group, ix in (("annotated", annotated), ("unannotated", ~annotated)):
        add(group, ix.sum(), "taxa", "has_traits", f"count {group} taxon rows")
        add(
            group + "-single",
            f"{100 * t.loc[ix, 'study_count'].eq(1).mean():.0f}",
            "percent",
            "has_traits,study_count",
            f"within {group} taxa, share appearing in exactly one study",
        )
    add(
        "mentions",
        t.signature_occurrences.sum(),
        "mentions",
        "signature_occurrences",
        "sum across unique taxon rows",
    )
    mapped_share = t.loc[annotated, "signature_occurrences"].sum() / t.signature_occurrences.sum()
    add(
        "mapped-mentions",
        f"{100 * mapped_share:.1f}",
        "percent",
        "has_traits,signature_occurrences",
        "share of mentions for taxa with at least one annotation",
    )


def collect(archive: Path, manuscript_root: Path, bundle: Path) -> list[list[str]]:
    """Collect source-bound claim rows in FIELDS order, excluding the header."""
    sys.path.insert(0, str(ROOT / "scripts"))
    rows = []

    def manuscript(file, directory, run, commit):
        local = Path(directory) / file
        return Source(
            manuscript_root / local,
            Path("manuscript") / local,
            run,
            commit,
            EXPORT_DIGESTS[local.name],
        )

    def get(file):
        return manuscript(file, TABLES, CORE, ANALYSIS)

    def pd_file(file):
        return manuscript(file, PD_DIR, CORE, PD_COMMIT)

    traits = Path("methods/trait_lists/headline_ten_phenotype.txt")
    # pragma: allowlist nextline secret
    trait_commit = "0e49e87d7160829193e1187c4d1a74aba9026a23"
    source = Source(
        ROOT / traits, traits, CORE, trait_commit, tracked_digest(ROOT, trait_commit, traits)
    )
    nine = [
        v.strip()
        for v in source.data.decode("utf-8").splitlines()
        if v.strip() and not v.startswith("#")
    ]
    emit(
        rows,
        source,
        "direction-traits",
        "Figure 5; Figure S4",
        len(nine),
        "traits",
        "ordered identifiers",
        "non-comment lines; first four have positive reference direction, last five negative",
    )
    composition(rows, get("trait_summary.tsv"), nine)
    stool(rows, get, nine)
    pair = manuscript(
        "three-test/composition_pair_delta_z.tsv",
        TABLES,
        "three-test-4caeac7bf6b94d47a52ddb5461fdbc3a",
        ANALYSIS,
    )
    anatomical(rows, pair, archive, nine)
    cellulose(rows, archive)
    study_flips(rows, archive)
    pd_results(rows, pd_file)
    supplement(
        rows,
        manuscript(
            "six_shared_trait_condition_body_site_direction_contrasts.tsv",
            "figures/figS3_548_20261204",
            CORE,
            FIGURE_CODE,
        ),
    )
    selection(rows, bundle)
    coverage(rows)
    if len({row[0] for row in rows}) != len(rows):
        raise ValueError("Duplicate manuscript claim ID")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manuscript", type=Path, required=True, help="root with data_tables/ and figures/"
    )
    parser.add_argument(
        "--bundle",
        type=Path,
        required=True,
        help="root containing the m5_C2...selection-scan/ source table copy",
    )
    parser.add_argument(
        "--archive", type=Path, required=True, help="release archive root containing P-358485d/"
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = collect(args.archive, args.manuscript, args.bundle)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows)


if __name__ == "__main__":
    main()
