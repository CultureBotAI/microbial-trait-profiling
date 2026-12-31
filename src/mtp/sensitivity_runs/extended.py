"""Optional manuscript reruns and the supplemental evidence each one consumes (#2952, #2953)."""

from __future__ import annotations

from collections.abc import Sequence
from functools import partial
from pathlib import Path

from mtp.anatomical_15site_cooccurrence import SHARED_14_TRAITS
from mtp.delta_z_derived.tables import STOOL_BODY_SITE
from mtp.guild_maps import SIGN_TOLERANCE
from mtp.sensitivity_runs import joint, ledger, lineage, oxygen, regional
from mtp.sensitivity_runs.conditions import (
    DIRECTION_FLOOR,
    harmonization_inputs,
    trait_list_inputs,
)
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
    trait_list_path: Path | None = None,
) -> dict[str, DeclaredRun]:
    """Bind optional inputs only when requested. The normal release gate still runs first."""
    declared: dict[str, DeclaredRun] = {}
    common = {"trait_list": trait_list.provenance()}
    trait_inputs = (
        trait_list_inputs(trait_list, trait_list_path)
        if set(names) & {lineage.NAME, regional.NAME, joint.NAME, oxygen.NAME}
        else {}
    )
    if lineage.NAME in names:
        lineage_inputs = dict(trait_inputs)
        root, scenarios = lineage.archived_inputs(bundle, lineage_inputs)
        extra.update(lineage_inputs)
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
            inputs=lineage_inputs,
        )
    if regional.NAME in names:
        regional_inputs = {
            **trait_inputs,
            regional.REGIONAL_TABLE: _inventory(regional.REGIONAL_TABLE),
        }
        extra.update(regional_inputs)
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
            inputs=regional_inputs,
        )
    if joint.NAME in names:
        joint_inputs = {**trait_inputs, **harmonization_inputs()}
        extra.update(joint_inputs)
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
            inputs=joint_inputs,
        )
    if oxygen.NAME in names:
        path = bundle.sources.product("kg_edges")
        identity = _inventory(path)
        digest = identity["sha256"]
        if (
            bundle.sources.expected_digest(path) != digest
            or bundle.record["inputs"].get(f"{path.name}@sha256:{digest}") != identity
        ):
            raise GateMismatch("Oxygen edge input differs from the core or the pinned parent")
        oxygen_inputs = {
            **trait_inputs,
            path: identity,
            oxygen.GROUPS_PATH: _inventory(oxygen.GROUPS_PATH),
        }
        extra.update(oxygen_inputs)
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
            inputs=oxygen_inputs,
        )
    if ledger.NAME in names:
        ledger_inputs = harmonization_inputs()
        extra.update(ledger_inputs)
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
            inputs=ledger_inputs,
        )
    return declared
