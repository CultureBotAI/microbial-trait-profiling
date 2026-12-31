"""Which records give the reported taxa their oxygen annotations (#2980).

``oxygen_rules`` changes how annotations are counted. This run traces the
released counts of selected taxa to the edges of the bound graph, marks taxa
annotated in more than one oxygen group, repeats the carrier panel with the
leading group only, and compares stool with other sites under each rule.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from mtp.multiplicity.families import rows
from mtp.paths import REPO_ROOT
from mtp.sensitivity_runs.contrasts import population_contrasts, study_means, welch_rows
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import PairKey, list_counts, profile_frame
from mtp.sensitivity_runs.oxygen import (
    FAC,
    FAC_MEMBERS,
    RULES,
    Groups,
    _carriers,
    apply_rule,
    leading,
)
from mtp.sensitivity_runs.runs import RunOutput, _restricted, _studies, site_partition
from mtp.workflow.kg_inputs import iter_kg_edges

NAME = "oxygen_sources"
FAMILY = "mt-sensitivity-runs-site-welch"
DECLARATION_PATH = REPO_ROOT / "methods/sensitivity_oxygen_sources.json"
STRAIN = "kgmicrobe.strain:"
TAXON = "NCBITaxon:"

ROW_CLASS = "oxygen_class"
ROW_EVIDENCE = "evidence"
ROW_PANEL = "panel"
ROW_SITE = "site_difference"

COLUMNS = [
    "run",
    "row_kind",
    "taxon_id",
    "taxon_name",
    "taxonomic_rank",
    "selected_as",
    "stool_inc_mentions",
    "stool_dec_mentions",
    "trait",
    "trait_label",
    "oxygen_group",
    "released_count",
    "annotated_taxa",
    "taxon_records",
    "strain_records",
    "sources",
    "group_share",
    "majority_group",
    "oxygen_groups",
    "conflict",
    "in_majority_group",
    "annotated_taxon",
    "record_id",
    "graph_object",
    "edge_id",
    "source",
    "majority_count",
    "rule",
    "comparisons",
    "studies",
    "reference_comparisons",
    "reference_studies",
    "status",
    "reason",
    "study_mean_delta_z",
    "reference_mean_delta_z",
    "mean_difference",
    "t_statistic",
    "p_value",
    "q_by",
    "q_bh",
    "correction_family",
    "family_size",
]
_COUNTS = (
    "stool_inc_mentions",
    "stool_dec_mentions",
    "released_count",
    "annotated_taxa",
    "taxon_records",
    "strain_records",
    "oxygen_groups",
    "majority_count",
    "comparisons",
    "studies",
    "reference_comparisons",
    "reference_studies",
    "family_size",
)
_FLAGS = ("conflict", "in_majority_group")


@dataclass(frozen=True)
class Declaration:
    """The genera and traits of the carrier panel and the number of taxa traced."""

    genera: dict[str, str]
    traits: tuple[str, ...]
    top: int


def read_declaration() -> Declaration:
    raw = json.loads(DECLARATION_PATH.read_bytes())
    top = raw["top_facultative_taxa_per_direction"]
    traits = tuple(raw["panel_traits"])
    if isinstance(top, bool) or not isinstance(top, int) or top < 1:
        raise ValueError("Declare a positive whole number of facultative taxa")
    if not raw["panel_genera"] or len(set(traits)) != len(traits) or FAC not in traits:
        raise ValueError("The panel needs genera and distinct traits with the facultative one")
    return Declaration(dict(raw["panel_genera"]), traits, top)


def reported_names(path: Path, digest: str) -> dict[str, str]:
    """The first reported name of each taxon of the bound list table."""
    names: dict[str, str] = {}
    for row in rows(path, digest):
        names.setdefault(row["taxon_id"], row["taxon_name"])
    return names


@dataclass(frozen=True)
class Record:
    """One phenotype edge: the taxon or strain it describes and where it comes from."""

    edge: str
    subject: str
    object: str
    source: str


@dataclass(frozen=True)
class Evidence:
    """Oxygen records by annotated taxon and trait, with the taxonomy above them."""

    records: dict[tuple[str, str], list[Record]]
    parents: dict[str, set[str]]
    reader: dict[str, Any]

    def above(self, taxon: str) -> set[str]:
        """The taxon and everything it belongs to."""
        found: set[str] = set()
        todo = [taxon]
        while todo:
            current = todo.pop()
            if current not in found:
                found.add(current)
                todo.extend(self.parents.get(current, ()))
        return found

    def below(self, wanted: Iterable[str]) -> dict[tuple[str, str], list[str]]:
        """For each wanted taxon and trait, the annotated taxa counted there."""
        targets = set(wanted)
        found: defaultdict[tuple[str, str], list[str]] = defaultdict(list)
        lines: dict[str, set[str]] = {}
        for taxon, trait in sorted(self.records):
            if taxon not in lines:
                lines[taxon] = self.above(taxon) & targets
            for target in lines[taxon]:
                found[target, trait].append(taxon)
        return dict(found)


def read_evidence(edges: Path, groups: Groups) -> Evidence:
    """Collect oxygen edges with their sources; strains count at their linked taxa."""
    columns = {trait: trait for group in groups.values() for trait in group}
    columns.update(dict.fromkeys(FAC_MEMBERS, FAC))
    parents: defaultdict[str, set[str]] = defaultdict(set)
    strains: defaultdict[str, set[str]] = defaultdict(set)
    held: list[tuple[str, Record]] = []
    reader: dict[str, Any] = {}
    for row in iter_kg_edges(edges, reader):
        subject, predicate, obj = row["subject"], row["predicate"], row["object"]
        if predicate == "biolink:subclass_of" and obj.startswith(TAXON):
            if subject.startswith(TAXON):
                parents[subject].add(obj)
            elif subject.startswith(STRAIN):
                strains[subject].add(obj)
        elif predicate == "biolink:has_phenotype" and obj in columns:
            source = row["primary_knowledge_source"] or "unresolved_source"
            held.append((columns[obj], Record(row["id"], subject, obj, source)))
    records: defaultdict[tuple[str, str], list[Record]] = defaultdict(list)
    for trait, record in held:
        taxa = (
            {record.subject}
            if record.subject.startswith(TAXON)
            else strains.get(record.subject, set())
        )
        for taxon in taxa:
            records[taxon, trait].append(record)
    return Evidence(dict(records), dict(parents), reader)


def check_evidence(
    evidence: Evidence,
    matrix: Mapping[str, NDArray[np.int64]],
    traits: Sequence[str],
    groups: Groups,
) -> tuple[dict[tuple[str, str], list[str]], int]:
    """The traced taxa must add up to every released oxygen cell."""
    below = evidence.below(matrix)
    columns = [trait for group in groups.values() for trait in group]
    for trait in columns:
        place = traits.index(trait)
        for taxon, vector in matrix.items():
            if len(below.get((taxon, trait), ())) != int(vector[place]):
                raise GateMismatch(f"Traced annotations differ from the release: {taxon}, {trait}")
    return below, len(columns) * len(matrix)


def _selected(carriers: pd.DataFrame, declared: Declaration) -> dict[str, list[str]]:
    """The panel genera, then the taxa that supply most of the stool facultative count."""
    chosen = {taxon: ["panel"] for taxon in declared.genera}
    for side, name in (("inc", "increased"), ("dec", "decreased")):
        column = f"stool_{side}_facultative_count"
        ordered = carriers[carriers[column] > 0].sort_values(
            [column, "taxon_id"], ascending=[False, True]
        )
        for position, taxon in enumerate(ordered.taxon_id.head(declared.top), start=1):
            chosen.setdefault(taxon, []).append(f"{name}_{position}")
    return chosen


def trace_rows(
    evidence: Evidence,
    below: Mapping[tuple[str, str], Sequence[str]],
    matrix: Mapping[str, NDArray[np.int64]],
    traits: Sequence[str],
    groups: Groups,
    chosen: Mapping[str, Sequence[str]],
) -> list[dict[str, Any]]:
    """One row per taxon and oxygen class, and one per edge for the panel genera."""
    indices = {name: [traits.index(t) for t in group] for name, group in groups.items()}
    records: list[dict[str, Any]] = []
    for taxon, reasons in chosen.items():
        vector = matrix.get(taxon, np.zeros(len(traits), dtype=np.int64))
        totals = {name: int(vector[places].sum()) for name, places in indices.items()}
        leaders = leading(vector, indices)
        whole = sum(totals.values())
        shared = {
            "taxon_id": taxon,
            "selected_as": ";".join(reasons),
            "majority_group": "tie" if len(leaders) > 1 else (leaders or ["none"])[0],
            "oxygen_groups": sum(total > 0 for total in totals.values()),
            "conflict": sum(total > 0 for total in totals.values()) > 1,
        }
        for name, group in groups.items():
            for trait in group:
                annotated = below.get((taxon, trait), ())
                found = [(t, r) for t in annotated for r in evidence.records[t, trait]]
                # A strain linked to two taxa of the lineage is still one record.
                unique = {record.edge: record for _, record in found}.values()
                cell = {
                    **shared,
                    "trait": trait,
                    "oxygen_group": name,
                    "released_count": int(vector[traits.index(trait)]),
                    "group_share": totals[name] / whole if whole else None,
                    "in_majority_group": name in leaders,
                }
                sources = Counter(record.source for record in unique)
                records.append(
                    {
                        **cell,
                        "row_kind": ROW_CLASS,
                        "annotated_taxa": len(annotated),
                        "taxon_records": sum(r.subject.startswith(TAXON) for r in unique),
                        "strain_records": sum(r.subject.startswith(STRAIN) for r in unique),
                        "sources": ";".join(f"{s}={n}" for s, n in sorted(sources.items())),
                    }
                )
                if "panel" in reasons:
                    records.extend(
                        {
                            **cell,
                            "row_kind": ROW_EVIDENCE,
                            "annotated_taxon": carrier,
                            "record_id": record.subject,
                            "graph_object": record.object,
                            "edge_id": record.edge,
                            "source": record.source,
                        }
                        for carrier, record in found
                    )
    return records


def panel_rows(
    matrix: Mapping[str, NDArray[np.int64]],
    traits: Sequence[str],
    groups: Groups,
    declared: Declaration,
) -> list[dict[str, Any]]:
    """Counts behind each panel cell as released and with the leading oxygen group only."""
    indices = {name: [traits.index(t) for t in group] for name, group in groups.items()}
    zeros = np.zeros(len(traits), dtype=np.int64)
    released = {taxon: matrix.get(taxon, zeros) for taxon in declared.genera}
    changed = apply_rule(released, indices, "majority")
    return [
        {
            "row_kind": ROW_PANEL,
            "taxon_id": taxon,
            "selected_as": "panel",
            "trait": trait,
            "released_count": int(released[taxon][traits.index(trait)]),
            "majority_count": int(changed[taxon][traits.index(trait)]),
        }
        for taxon in declared.genera
        for trait in declared.traits
    ]


def site_rows(
    base: Baseline, groups: Groups, strata: Mapping[str, frozenset[PairKey]]
) -> tuple[list[pd.DataFrame], list[dict[str, Any]]]:
    """Studies of stool only against studies of other sites only, under each rule."""
    inputs = base.inputs
    traits = inputs.traits
    indices = {name: [traits.index(t) for t in group] for name, group in groups.items()}
    both = _studies(strata["feces"]) & _studies(strata["other"])
    single = {
        name: frozenset(pair for pair in kept if pair[0] not in both)
        for name, kept in strata.items()
    }
    frames: list[pd.DataFrame] = []
    populations: list[dict[str, Any]] = []
    for rule in RULES:
        counts = list_counts(inputs.reported, apply_rule(inputs.matrix, indices, rule), traits)
        pairs = population_contrasts(profile_frame(counts, inputs.list_keys, traits), traits)
        if rule == "released" and not np.allclose(
            pairs.loc[base.pairs.index, list(traits)], base.pairs[list(traits)], atol=1e-12
        ):
            raise GateMismatch("The released rule does not return the released contrasts")
        table = welch_rows(
            study_means(_restricted(pairs, single["feces"]), traits),
            study_means(_restricted(pairs, single["other"]), traits),
            traits,
            comparisons=len(single["feces"]),
            reference_comparisons=len(single["other"]),
        )
        frames.append(
            table.drop(columns="test").assign(
                row_kind=ROW_SITE,
                rule=rule,
                correction_family=FAMILY,
                family_size=len(traits),
            )
        )
        populations.append(
            {
                "rule": rule,
                "population": "feces_only_studies_against_other_only_studies",
                "comparisons": len(single["feces"]),
                "studies": len(_studies(single["feces"])),
                "reference_comparisons": len(single["other"]),
                "reference_studies": len(_studies(single["other"])),
                "studies_in_both_strata_left_out": len(both),
            }
        )
    return frames, populations


def build_oxygen_sources(
    base: Baseline,
    *,
    edges: Path,
    names: Mapping[str, str],
    groups: Groups,
    declared: Declaration,
) -> RunOutput:
    """Trace, conflict flags, both panel versions and the site difference."""
    inputs = base.inputs
    traits = inputs.traits
    if not set(declared.traits) <= set(traits):
        raise ValueError("Declared panel trait absent from the bound trait family")
    for taxon, name in declared.genera.items():
        if names.get(taxon) != name:
            raise ValueError(f"Panel genus has another reported name: {taxon}")
    evidence = read_evidence(edges, groups)
    below, verified = check_evidence(evidence, inputs.matrix, traits, groups)
    strata = site_partition(base.pairs.index, inputs.body_sites)
    indices = {name: [traits.index(t) for t in group] for name, group in groups.items()}
    carriers, _ = _carriers(base, indices, strata["feces"])
    chosen = _selected(carriers, declared)
    ranks = {taxon: rank for taxa in inputs.reported.values() for taxon, rank in taxa.items()}
    records = [
        *trace_rows(evidence, below, inputs.matrix, traits, groups, chosen),
        *panel_rows(inputs.matrix, traits, groups, declared),
    ]
    traced = pd.DataFrame.from_records(records)
    mentions = carriers.set_index("taxon_id")
    traced["taxon_name"] = traced.taxon_id.map(names)
    traced["taxonomic_rank"] = traced.taxon_id.map(ranks)
    for side in ("inc", "dec"):
        column = f"stool_{side}_mentions"
        traced[column] = traced.taxon_id.map(mentions[column])
    frames, populations = site_rows(base, groups, strata)
    table = pd.concat([traced, *frames], ignore_index=True)
    table["run"] = NAME
    table["trait_label"] = table.trait.map(inputs.labels)
    group_of = {trait: name for name, group in groups.items() for trait in group}
    table["oxygen_group"] = table.trait.map(group_of)
    table = table.reindex(columns=COLUMNS)
    for column in _COUNTS:
        table[column] = table[column].astype("Int64")
    for column in _FLAGS:
        table[column] = table[column].astype("boolean")
    classes = table[table.row_kind == ROW_CLASS].drop_duplicates("taxon_id")
    return RunOutput(
        table,
        populations,
        {
            "verified_cells": verified,
            "annotated_taxon_trait_pairs": len(evidence.records),
            "traced_taxa": len(chosen),
            "traced_taxa_in_more_than_one_oxygen_group": int(classes.conflict.sum()),
            "panel_cells_removed_by_the_majority_rule": int(
                ((table.released_count > 0) & (table.majority_count == 0)).sum()
            ),
            "edge_reader": evidence.reader,
        },
    )
