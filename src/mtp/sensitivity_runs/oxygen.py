"""Verify oxygen counts against the bound graph, then change annotation rules (#2953)."""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from mtp.paths import REPO_ROOT
from mtp.sensitivity_runs.contrasts import population_contrasts, study_sign_rows, study_t_rows
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import PairKey, list_counts, profile_frame
from mtp.sensitivity_runs.runs import RunOutput, _restricted, site_partition
from mtp.workflow.kg_inputs import iter_kg_edges

NAME = "oxygen_rules"
GROUPS_PATH = REPO_ROOT / "methods/sensitivity_oxygen_groups.json"
FAC = "METPO:1000608"
FAC_MEMBERS = ("METPO:1000605", FAC, "METPO:1000612")
RULES = ("released", "majority", "presence", "majority_presence")
Matrix = Mapping[str, NDArray[np.int64]]
Groups = dict[str, list[str]]


def read_groups() -> Groups:
    groups: Groups = json.loads(GROUPS_PATH.read_bytes())
    columns = [key for group in groups.values() for key in group]
    if (
        set(groups) != {"aerobic", "anaerobic", "facultative", "microaerophilic"}
        or len(columns) != 9
        or len(set(columns)) != 9
        or groups["facultative"] != [FAC]
    ):
        raise ValueError("Expected four disjoint groups of nine retained oxygen traits")
    return groups


def check_oxygen(
    path: Path, matrix: Matrix, traits: Sequence[str], groups: Groups
) -> dict[str, Any]:
    """Count each direct carrier once per union trait at each matrix ancestor."""
    columns = {trait: traits.index(trait) for group in groups.values() for trait in group}
    aliases = {trait: trait for trait in columns}
    aliases.update(dict.fromkeys(FAC_MEMBERS, FAC))
    parents: dict[str, set[str]] = defaultdict(set)
    strains: dict[str, set[str]] = defaultdict(set)
    phenotypes: set[tuple[str, str]] = set()
    audit: dict[str, Any] = {}
    # The repository parser reconstructs the split header and agent fields.
    for row in iter_kg_edges(path, audit):
        subject, predicate, obj = row["subject"], row["predicate"], row["object"]
        if predicate == "biolink:subclass_of" and obj.startswith("NCBITaxon:"):
            if subject.startswith("NCBITaxon:"):
                parents[subject].add(obj)
            elif subject.startswith("kgmicrobe.strain:"):
                strains[subject].add(obj)
        elif predicate == "biolink:has_phenotype" and obj in aliases:
            phenotypes.add((subject, aliases[obj]))
    direct: set[tuple[str, str]] = set()
    for subject, trait in phenotypes:
        if subject.startswith("NCBITaxon:"):
            direct.add((subject, trait))
        else:
            direct.update((taxon, trait) for taxon in strains.get(subject, set()))
    counts: Counter[tuple[str, str]] = Counter()
    for carrier, trait in direct:
        todo, seen = [carrier], set()
        while todo:
            current = todo.pop()
            if current in seen:
                continue
            seen.add(current)
            if current in matrix:
                counts[current, trait] += 1
            todo.extend(parents.get(current, ()))
    for taxon, vector in matrix.items():
        for trait, index in columns.items():
            if counts[taxon, trait] != vector[index]:
                raise GateMismatch(f"Oxygen reconstruction differs at {taxon}, {trait}")
    return {
        "verified_cells": len(matrix) * len(columns),
        "carriers_by_trait": len(direct),
        "edge_reader": audit,
    }


def leading(vector: NDArray[np.int64], groups: dict[str, list[int]]) -> list[str]:
    totals = {name: sum(int(vector[i]) for i in indexes) for name, indexes in groups.items()}
    top = max(totals.values())
    return [name for name, total in totals.items() if total == top and total > 0]


def apply_rule(
    matrix: Matrix, groups: dict[str, list[int]], rule: str
) -> dict[str, NDArray[np.int64]]:
    if rule not in RULES:
        raise ValueError(f"Unknown oxygen rule: {rule}")
    result: dict[str, NDArray[np.int64]] = {}
    for taxon, vector in matrix.items():
        masked = vector.copy()
        if rule in ("majority", "majority_presence"):
            leaders = leading(vector, groups)
            for name, indexes in groups.items():
                if name not in leaders:
                    masked[indexes] = 0
        if rule in ("presence", "majority_presence"):
            masked = (masked > 0).astype(np.int64)
        result[taxon] = masked
    return result


def _carriers(
    base: Baseline, groups: dict[str, list[int]], stool: frozenset[PairKey]
) -> tuple[pd.DataFrame, dict[str, Any]]:
    inputs = base.inputs
    mentions = {
        d: Counter(
            t
            for (s, e, k), taxa in inputs.reported.items()
            if (s, e) in stool and k == d
            for t in taxa
        )
        for d in ("inc", "dec")
    }
    reported = sorted({taxon for taxa in inputs.reported.values() for taxon in taxa})
    positions = [i for indices in groups.values() for i in indices]
    fac = inputs.traits.index(FAC)
    records: list[dict[str, Any]] = []
    for taxon in reported:
        found = taxon in inputs.matrix
        vector = inputs.matrix.get(taxon, np.zeros(len(inputs.traits), dtype=np.int64))
        leaders = leading(vector, groups)
        record: dict[str, Any] = {
            "run": NAME,
            "row_kind": "taxon",
            "taxon_id": taxon,
            "in_matrix": found,
            "majority_group": "tie" if len(leaders) > 1 else (leaders or ["none"])[0],
            **{inputs.traits[i]: int(vector[i]) for i in positions},
        }
        for d, counts in mentions.items():
            record[f"stool_{d}_mentions"] = counts[taxon]
            record[f"stool_{d}_facultative_count"] = counts[taxon] * int(vector[fac])
        records.append(record)
    table = pd.DataFrame.from_records(records)
    top: dict[str, Any] = {}
    for d in mentions:
        col = f"stool_{d}_facultative_count"
        first = table[table[col] > 0].nlargest(5, col)
        total, subtotal = int(table[col].sum()), int(first[col].sum())
        top[d] = {
            "taxon_ids": first.taxon_id.tolist(),
            "numerator": subtotal,
            "denominator": total,
            "share": subtotal / total if total else None,
        }
    return table, top


def build_oxygen(
    base: Baseline, *, edges: Path, groups: Groups, headline: tuple[str, ...]
) -> RunOutput:
    inputs = base.inputs
    traits = inputs.traits
    if not set(headline) <= set(traits):
        raise ValueError("Declared trait absent from oxygen run")
    audit = check_oxygen(edges, inputs.matrix, traits, groups)
    indices = {name: [traits.index(t) for t in group] for name, group in groups.items()}
    populations = {
        "pooled": frozenset(base.pairs.index),
        **site_partition(base.pairs.index, inputs.body_sites),
    }
    carriers, top = _carriers(base, indices, populations["feces"])
    frames = [carriers]
    summaries: list[dict[str, Any]] = []
    reference: dict[tuple[str, str], set[str]] = {}
    for rule in RULES:
        matrix = apply_rule(inputs.matrix, indices, rule)
        counts = list_counts(inputs.reported, matrix, traits)
        pairs = population_contrasts(profile_frame(counts, inputs.list_keys, traits), traits)
        profiles = []
        for profile in inputs.screen_profiles:
            vector = counts[profile.study_id, profile.experiment_id, profile.inc_dec]
            profiles.append(
                replace(
                    profile,
                    total=int(vector.sum()),
                    guild_counts=dict(zip(traits, map(int, vector), strict=True)),
                )
            )
        for name, kept in populations.items():
            present = [p for p in profiles if (p.study_id, p.experiment_id) in kept]
            for table, family in (
                (study_t_rows(_restricted(pairs, kept), traits), "mt-sensitivity-runs-study-t"),
                (study_sign_rows(present, traits), "mt-sensitivity-runs-study-sign"),
            ):
                test = str(table.test.iloc[0])
                hits = set(table.loc[table.q_by <= 0.05, "trait"])
                original = reference.setdefault((name, test), hits)
                summaries.append(
                    {
                        "rule": rule,
                        "population": name,
                        "test": test,
                        "comparisons": int(table.comparisons.iloc[0]),
                        "studies": int(table.studies.iloc[0]),
                        "calls": len(hits),
                        "released_calls_kept": len(original & hits),
                        "released_calls_lost": sorted(original - hits),
                    }
                )
                frames.append(
                    table.assign(
                        run=NAME,
                        row_kind="test",
                        rule=rule,
                        population=name,
                        correction_family=family,
                        family_size=len(traits),
                        declared_trait=table.trait.isin(headline),
                        called=table.trait.isin(hits),
                        called_on_release=table.trait.isin(original),
                        trait_label=table.trait.map(inputs.labels),
                    )
                )
    return RunOutput(
        pd.concat(frames, ignore_index=True),
        summaries,
        {
            "reconstruction": audit,
            "top_five": top,
            "reported_taxa": len(carriers),
            "taxa_in_matrix": int(carriers.in_matrix.sum()),
            "traits": len(traits),
        },
    )
