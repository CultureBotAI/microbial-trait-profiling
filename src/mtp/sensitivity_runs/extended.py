"""Optional manuscript reruns and the evidence each one consumes (#2952, #2953, #2980 on)."""

from __future__ import annotations

from collections.abc import Sequence
from functools import partial
from pathlib import Path

from mtp.anatomical_15site_cooccurrence import SHARED_14_TRAITS
from mtp.delta_z_derived.tables import STOOL_BODY_SITE
from mtp.guild_maps import SIGN_TOLERANCE
from mtp.sensitivity_runs import (
    carriers,
    contrast_variants,
    enrichment,
    heterogeneity,
    joint,
    joint_null,
    ledger,
    lineage,
    list_sizes,
    oxygen,
    oxygen_sources,
    recurrence,
    regional,
    selection,
    site_variants,
)
from mtp.sensitivity_runs.conditions import CONFIDENCE, DIRECTION_FLOOR
from mtp.sensitivity_runs.gate import GateMismatch
from mtp.sensitivity_runs.inputs import Identity
from mtp.sensitivity_runs.runs import FAMILY_IDS, RANK_FLOORS, DeclaredRun
from mtp.three_test_table.reader import CompletedTable
from mtp.three_test_table.stage import _inventory
from mtp.trait_lists import DeclaredTraitList

EXTRA_NAMES = (
    lineage.NAME,
    regional.NAME,
    joint.NAME,
    oxygen.NAME,
    ledger.NAME,
    selection.NAME,
    oxygen_sources.NAME,
    heterogeneity.NAME,
    carriers.NAME,
    site_variants.NAME,
    joint_null.NAME,
    contrast_variants.NAME,
    list_sizes.NAME,
    enrichment.NAME,
    recurrence.NAME,
)


def bound_graph_file(bundle: CompletedTable, extra: dict[Path, Identity], product: str) -> Path:
    """A graph file of the verified core that the pinned parent also lists as an input."""
    path = bundle.sources.product(product)
    extra[path] = identity = _inventory(path)
    digest = identity["sha256"]
    if (
        bundle.sources.expected_digest(path) != digest
        or bundle.record["inputs"].get(f"{path.name}@sha256:{digest}") != identity
    ):
        raise GateMismatch("Graph input differs from the core or the pinned parent")
    return path


def extend(
    names: Sequence[str],
    bundle: CompletedTable,
    extra: dict[Path, Identity],
    trait_list: DeclaredTraitList,
) -> dict[str, DeclaredRun]:
    """Bind optional inputs only when requested. The normal release gate still runs first."""
    declared: dict[str, DeclaredRun] = {}
    common = {"trait_list": trait_list.provenance()}
    if lineage.NAME in names:
        root, scenarios = lineage.archived_inputs(bundle, extra)
        declared[lineage.NAME] = DeclaredRun(
            lineage.NAME,
            "Study-weighted contrasts after archived lineage exclusions",
            {
                **common,
                "scenarios": scenarios,
                "input": "noel/table1_taxon_influence",
                "correction_families": {"study_t": lineage.FAMILY},
                "primary_correction": "BY",
                "z_basis": "scope refit for archived comparisons, all-list scale also shown",
            },
            partial(lineage.build_lineage, bundle=bundle, root=root, scenarios=scenarios),
        )
    if regional.NAME in names:
        extra[regional.REGIONAL_TABLE] = _inventory(regional.REGIONAL_TABLE)
        declared[regional.NAME] = DeclaredRun(
            regional.NAME,
            "Regional means and differences from stool on disjoint study sets",
            {
                **common,
                "traits": list(SHARED_14_TRAITS),
                "z_basis": "all_lists",
                "regional_correction_traits": list(regional.CORE_TRAITS),
                "correction_families": regional.FAMILIES,
                "primary_correction": "BH",
                "comparison_correction": "BY",
                "confidence": 0.95,
                "reference": "Feces (stool), dropping shared studies on both sides",
            },
            regional.build_regional,
        )
    if joint.NAME in names:
        declared[joint.NAME] = DeclaredRun(
            joint.NAME,
            "Joint stool directions for complete comparisons",
            {
                **common,
                "directions": joint.DIRECTIONS,
                "direction_floor": DIRECTION_FLOOR,
                "vote_tolerance": SIGN_TOLERANCE,
                "spearman_inputs": {
                    "study_mean_delta_z": "continuous study means",
                    "study_vote": "observed fraction signs (-1, 0, +1), including ties",
                },
                "condition_minimum_studies": 10,
                "z_basis": "all_lists",
                "correction_families": {"association": joint.JOINT_FAMILY},
                "primary_correction": "BY",
                "comparison_correction": "BH",
                "expected": "independence given observed marginal match proportions",
            },
            joint.build_joint,
        )
    if oxygen.NAME in names:
        path = bound_graph_file(bundle, extra, "kg_edges")
        groups = oxygen.read_groups()
        declared[oxygen.NAME] = DeclaredRun(
            oxygen.NAME,
            "Oxygen annotation rules and binary taxon contributions",
            {
                **common,
                "groups": groups,
                "rules": list(oxygen.RULES),
                "facultative_members": list(oxygen.FAC_MEMBERS),
                "ties": "retain every oxygen group tied at the largest positive count",
                "correction_families": {
                    "study_t": "mt-sensitivity-runs-study-t",
                    "study_sign": "mt-sensitivity-runs-study-sign",
                },
                "primary_correction": "BY",
                "comparison_correction": "BH",
                "threshold": "BY q <= 0.05",
                "z_basis": "all lists refitted per rule",
            },
            partial(oxygen.build_oxygen, edges=path, groups=groups, headline=trait_list.trait_ids),
        )
    if ledger.NAME in names:
        declared[ledger.NAME] = DeclaredRun(
            ledger.NAME,
            "Study, comparison and list counts by condition, body site and region",
            {
                "population": "paired comparisons of the bound composition contrast",
                "lists": "two lists for each paired comparison",
                "populations": list(ledger.POPULATIONS),
                "population_rule": "a cell has a row in each population where it has a comparison",
                "levels": list(ledger.LEVELS),
                "joined_rows": {
                    ledger.ALL_SCOPES: "a recorded label over all its contrast scopes",
                    ledger.ALL_REGIONS: "a body site over all its regions",
                },
                "site_field": "experiments.body_site",
                "site_value": STOOL_BODY_SITE,
                "site_rule": "exact literal; case or whitespace variants refuse the run",
                "condition_rule": "methods/condition_harmonization.md",
                "condition_countings": {
                    ledger.RECORDED: "every comparison recorded under a label of the condition",
                    ledger.STRATUM: "the comparisons its paired stratum keeps",
                },
                "stratum_contrast_scopes": {
                    "not_audited": "every comparison of a label outside the alias table",
                    "audited": [scope for scope in ledger.STRATUM_SCOPES if scope],
                },
                "relations": {
                    "source": "methods/condition_aliases.tsv",
                    "declared": list(ledger.RELATIONS),
                    ledger.UNALIASED: "a label the alias table does not list",
                    ledger.NOT_RECORDED: "a comparison without a recorded condition",
                },
                "regions": "the 15 released regions, refused unless their released counts hold",
                "tests": "none",
            },
            ledger.build_ledger,
        )
    if selection.NAME in names:
        declared[selection.NAME] = DeclaredRun(
            selection.NAME,
            "What each selection rule leaves of the BugSigDB export",
            {
                "inputs": list(selection.PRODUCTS),
                "steps": [
                    rule.step
                    for rule in (
                        selection.EXPORT,
                        selection.READABLE,
                        *selection.SELECTION.values(),
                        selection.MERGED,
                    )
                ],
                "order": "the order in which the ingest and the population selection apply them",
                "condition_rule": "methods/condition_harmonization.md",
                "tests": "none",
            },
            partial(selection.build_selection, paths=selection.bound_products(bundle, extra)),
        )
    if oxygen_sources.NAME in names:
        path = bound_graph_file(bundle, extra, "kg_edges")
        for used in (oxygen.GROUPS_PATH, oxygen_sources.DECLARATION_PATH):
            extra[used] = _inventory(used)
        groups = oxygen.read_groups()
        panel = oxygen_sources.read_declaration()
        reported = bundle.sources.product("reported_taxa")
        digest = bundle.sources.expected_digest(reported)
        if digest is None:
            raise GateMismatch("The reported taxa are not a product of the verified core")
        declared[oxygen_sources.NAME] = DeclaredRun(
            oxygen_sources.NAME,
            "Source records of oxygen annotations, both carrier panels and the site difference",
            {
                "declaration": "methods/sensitivity_oxygen_sources.json",
                "groups": groups,
                "facultative_members": list(oxygen.FAC_MEMBERS),
                "panel_genera": panel.genera,
                "panel_traits": list(panel.traits),
                "top_facultative_taxa_per_direction": panel.top,
                "top_rule": "stool mentions in the direction times the released count",
                "conflict": "annotations in more than one oxygen group",
                "ties": "retain every oxygen group tied at the largest positive count",
                "rules": list(oxygen.RULES),
                "z_basis": "all lists refitted per rule",
                "site_population": "studies in one stratum only; studies in both are left out",
                "correction_families": {"welch_t": oxygen_sources.FAMILY},
                "primary_correction": "BY",
                "comparison_correction": "BH",
            },
            partial(
                oxygen_sources.build_oxygen_sources,
                edges=path,
                names=oxygen_sources.reported_names(reported, digest),
                groups=groups,
                declared=panel,
            ),
        )
    if heterogeneity.NAME in names:
        path = heterogeneity.DECLARATION_PATH
        extra[path] = _inventory(path)
        declaration = heterogeneity.read_declaration()
        declared[heterogeneity.NAME] = DeclaredRun(
            heterogeneity.NAME,
            "Spread of the stool shifts between conditions and the shifts their tests can detect",
            {
                "declaration": "methods/sensitivity_stool_heterogeneity.json",
                "traits": list(declaration.traits),
                "groupings": {
                    name: {new: list(labels) for new, labels in merged.items()}
                    for name, merged in declaration.groupings.items()
                },
                "positive_control": declaration.positive_control,
                "minimum_studies": heterogeneity.MINIMUM_STUDIES,
                "site_rule": f"experiments.body_site is exactly {STOOL_BODY_SITE!r}",
                "z_basis": "all_lists",
                "estimator": "Paule-Mandel between-condition variance, Q-profile interval",
                "variance_rules": {
                    heterogeneity.POOLED_WITHIN: "one within-condition variance over studies",
                    heterogeneity.OWN: "each condition's own variance over its studies",
                },
                "primary_variance_rule": heterogeneity.POOLED_WITHIN,
                "confidence": CONFIDENCE,
                "power": heterogeneity.POWER,
                "alpha": heterogeneity.ALPHA,
                "alpha_corrected": "alpha divided by the condition-by-trait cells of the grouping",
                "tests": "none",
            },
            partial(heterogeneity.build_heterogeneity, declared=declaration),
        )
    if carriers.NAME in names:
        edges = bound_graph_file(bundle, extra, "kg_edges")
        nodes = bound_graph_file(bundle, extra, "kg_nodes")
        for path in (carriers.DECLARATION_PATH, carriers.ARCHIVED_PATH):
            extra[path] = _inventory(path)
        limits = carriers.read_declaration()
        declared[carriers.NAME] = DeclaredRun(
            carriers.NAME,
            "Carrier families and genera of the called traits in stool, and shifts without them",
            {
                "declaration": "methods/sensitivity_trait_carriers.json",
                "traits": list(limits.traits),
                "carrier_rule": "largest annotation count over the lists of both directions",
                "top_per_trait_and_rank": limits.top,
                "minimum_studies": limits.minimum_studies,
                "joint_removal": f"the {limits.joint} leading families of each trait",
                "archived_scenarios": "docs/manuscript-evidence/figure7-whole-family.tsv",
                "alternative_mapping": {k: list(v) for k, v in limits.alternative.items()},
                "site_rule": f"experiments.body_site is exactly {STOOL_BODY_SITE!r}",
                "pairs": "both lists annotated before and after the removal",
                "z_basis": "refitted on the kept stool lists, before and after separately",
                "correction_families": {"study_t": carriers.FAMILY},
                "primary_correction": "BY",
                "comparison_correction": "BH",
            },
            partial(
                carriers.build_carriers, bundle=bundle, edges=edges, nodes=nodes, declared=limits
            ),
        )
    if site_variants.NAME in names:
        for path in (site_variants.DECLARATION_PATH, oxygen.GROUPS_PATH):
            extra[path] = _inventory(path)
        extra[carriers.DECLARATION_PATH] = _inventory(carriers.DECLARATION_PATH)
        left_out = site_variants.read_declaration()
        groups = oxygen.read_groups()
        declared[site_variants.NAME] = DeclaredRun(
            site_variants.NAME,
            "Five traits in stool and at other sites under every analysis variant",
            {
                "declaration": "methods/sensitivity_site_variants.json",
                "traits": list(left_out),
                "lineages_left_out": {trait: list(value) for trait, value in left_out.items()},
                "groups": groups,
                "variants": [
                    site_variants.RELEASED,
                    site_variants.REFITTED,
                    *RANK_FLOORS,
                    *site_variants.OXYGEN_RULES,
                    site_variants.WITHOUT,
                ],
                "site_rule": f"experiments.body_site is exactly {STOOL_BODY_SITE!r}",
                "contrast_population": "studies in one stratum only; studies in both are left out",
                "confidence": CONFIDENCE,
                "power": heterogeneity.POWER,
                "alpha": heterogeneity.ALPHA,
                "correction_families": FAMILY_IDS,
                "primary_correction": "BY",
                "comparison_correction": "BH",
            },
            partial(
                site_variants.build_site_variants,
                bundle=bundle,
                edges=bound_graph_file(bundle, extra, "kg_edges"),
                nodes=bound_graph_file(bundle, extra, "kg_nodes"),
                groups=groups,
                declared=left_out,
            ),
        )
    if joint_null.NAME in names:
        declared[joint_null.NAME] = DeclaredRun(
            joint_null.NAME,
            "Every joint stool pattern of three directions against two nulls",
            {
                "directions": joint.DIRECTIONS,
                "sign_columns": list(joint.DIRECTIONS),
                "direction_floor": DIRECTION_FLOOR,
                "vote_tolerance": SIGN_TOLERANCE,
                "nulls": {
                    joint_null.INDEPENDENCE: "the signs of each trait permuted over the studies",
                    joint_null.DIRECTION: "all signs of a study reversed with probability 0.5",
                },
                "draws": joint_null.DRAWS,
                "seed": joint_null.SEED,
                "range": CONFIDENCE,
                "p_value": "one-sided, (draws at or above the observed count + 1) / (draws + 1)",
                "correction_families": {"declared_pattern": joint_null.FAMILY},
                "primary_correction": "BY",
                "comparison_correction": "BH",
            },
            joint_null.build_joint_null,
        )
    if contrast_variants.NAME in names:
        experiments = bundle.sources.product("experiments")
        declared[contrast_variants.NAME] = DeclaredRun(
            contrast_variants.NAME,
            "Sequencing type, short lists, log ratios, sign flips and identical traits",
            {
                "sequencing_types": contrast_variants.SEQUENCING,
                "minimum_taxa_per_list": contrast_variants.MINIMUM_TAXA,
                "pseudocount": contrast_variants.PSEUDOCOUNT,
                "common_total": contrast_variants.COMMON_TOTAL,
                "z_basis": "all_lists; the log-ratio values are standardized over all lists too",
                "flips": contrast_variants.FLIPS,
                "seed": contrast_variants.SEED,
                "identical_traits": "equal annotation counts for every matrix taxon",
                "site_rule": f"experiments.body_site is exactly {STOOL_BODY_SITE!r}",
                "correction_families": {
                    **{name: FAMILY_IDS[name] for name in ("study_t", "welch_t")},
                    "sign_flip": contrast_variants.FLIP_FAMILY,
                },
                "primary_correction": "BY",
                "comparison_correction": "BH",
            },
            partial(
                contrast_variants.build_variants,
                sequencing=contrast_variants.read_sequencing(
                    experiments, bundle.sources.expected_digest(experiments)
                ),
            ),
        )
    if list_sizes.NAME in names:
        declared[list_sizes.NAME] = DeclaredRun(
            list_sizes.NAME,
            "Reported taxa, annotated taxa and annotations of increased and decreased lists",
            {
                "measures": list(list_sizes.MEASURES),
                "study_value": "mean log2((increased + 1) / (decreased + 1))",
                "correction_families": {"study_t_and_sign": list_sizes.FAMILY},
                "primary_correction": "BY",
                "comparison_correction": "BH",
            },
            list_sizes.build_list_sizes,
        )
    if enrichment.NAME in names:
        declared[enrichment.NAME] = DeclaredRun(
            enrichment.NAME,
            "The study vote on enriched stool lists against two backgrounds",
            {
                "call_rule": "upper tail, BH over all lists and traits of the population",
                "q_threshold": enrichment.Q_THRESHOLD,
                "minimum_fold": enrichment.MINIMUM_FOLD,
                "backgrounds": [enrichment.MATRIX, enrichment.STOOL],
                "correction_families": {"study_sign": enrichment.FAMILY},
                "primary_correction": "BY",
                "comparison_correction": "BH",
            },
            partial(enrichment.build_enrichment, evidence=bundle.evidence),
        )
    if recurrence.NAME in names:
        extra[carriers.DECLARATION_PATH] = _inventory(carriers.DECLARATION_PATH)
        limits = carriers.read_declaration()
        declared[recurrence.NAME] = DeclaredRun(
            recurrence.NAME,
            "Traits, families and genera scored on stool studies held out of their selection",
            {
                "declaration": "methods/sensitivity_trait_carriers.json",
                "traits": list(limits.traits),
                "kinds": list(recurrence.KINDS),
                "carrier_rule": "most annotations on taxa reported at or below the lineage",
                "carriers_per_trait_and_rank": limits.top,
                "carrier_minimum_studies": limits.minimum_studies,
                "share_of_a_lineage": "reported taxa at or below it / reported taxa of the list",
                "transform": f"log1p({recurrence.SHARE_SCALE} x share) for every kind",
                "bases": [recurrence.EVERY, recurrence.FLOOR],
                "splits": recurrence.SPLITS,
                "seed": recurrence.SEED,
                "split_rule": "half of the studies choose the features and their directions",
                "criteria": list(recurrence.CRITERIA),
                "leading_features": list(recurrence.LEADING),
                "range": CONFIDENCE,
                "range_meaning": "spread over splits of one set of studies, not a confidence range",
                "tests": "none",
            },
            partial(
                recurrence.build_recurrence,
                bundle=bundle,
                edges=bound_graph_file(bundle, extra, "kg_edges"),
                nodes=bound_graph_file(bundle, extra, "kg_nodes"),
                declared=limits,
            ),
        )
    return declared
