"""Optional manuscript reruns and the supplemental evidence each one consumes (#2952, #2953)."""

from __future__ import annotations

from collections.abc import Sequence
from functools import partial
from pathlib import Path

from mtp.anatomical_15site_cooccurrence import SHARED_14_TRAITS
from mtp.delta_z_derived.tables import STOOL_BODY_SITE
from mtp.guild_maps import SIGN_TOLERANCE
from mtp.sensitivity_runs import joint, ledger, lineage, oxygen, regional
from mtp.sensitivity_runs.conditions import DIRECTION_FLOOR
from mtp.sensitivity_runs.gate import GateMismatch
from mtp.sensitivity_runs.inputs import Identity
from mtp.sensitivity_runs.runs import DeclaredRun
from mtp.three_test_table.reader import CompletedTable
from mtp.three_test_table.stage import _inventory
from mtp.trait_lists import DeclaredTraitList

EXTRA_NAMES = (lineage.NAME, regional.NAME, joint.NAME, oxygen.NAME, ledger.NAME)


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
        path = bundle.sources.product("kg_edges")
        extra[path] = identity = _inventory(path)
        digest = identity["sha256"]
        if (
            bundle.sources.expected_digest(path) != digest
            or bundle.record["inputs"].get(f"{path.name}@sha256:{digest}") != identity
        ):
            raise GateMismatch("Oxygen edge input differs from the core or the pinned parent")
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
                "levels": list(ledger.LEVELS),
                "site_field": "experiments.body_site",
                "site_value": STOOL_BODY_SITE,
                "site_rule": "exact literal; case or whitespace variants refuse the run",
                "condition_rule": "methods/condition_harmonization.md",
                "condition_countings": {
                    ledger.RECORDED: "every comparison recorded under a label of the condition",
                    ledger.STRATUM: "the comparisons its paired stratum keeps",
                },
                "relations": "methods/condition_aliases.tsv; other labels are unaliased",
                "regions": "the 15 released regions, refused unless their released counts hold",
                "tests": "none",
            },
            ledger.build_ledger,
        )
    return declared
