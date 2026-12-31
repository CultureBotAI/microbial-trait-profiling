"""Which families and genera carry each called trait, and what is left without them (#2983).

``lineage_exclusions`` replays archived scenarios chosen for other traits. This
run names the carriers of each declared trait in the stool lists, removes them
one at a time and in pairs, and repeats the study t test on the same
comparisons before and after. Every count is rebuilt from the bound graph and
must equal the released profiles first.
"""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import sparse

from mtp.contribution_inputs import Base, Graph, load_base, load_graph
from mtp.paths import REPO_ROOT
from mtp.sensitivity_runs.conditions import _declared_traits
from mtp.sensitivity_runs.contrasts import population_contrasts, study_t_rows
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import ListKey, PairKey, profile_frame
from mtp.sensitivity_runs.runs import RunOutput, site_partition
from mtp.three_test_table.reader import CompletedTable
from mtp.workflow.operations import run_strain_rollup
from mtp.workflow.trait_policy import resolve_trait_policy

NAME = "trait_carriers"
FAMILY = "mt-sensitivity-runs-study-t"
DECLARATION_PATH = REPO_ROOT / "methods/sensitivity_trait_carriers.json"
ARCHIVED_PATH = REPO_ROOT / "docs/manuscript-evidence/figure7-whole-family.tsv"
RANKS = ("family", "genus")
RELEASED = "released"
ALTERNATIVE = "alternative"
BASELINE = "baseline"

ROW_CARRIER = "carrier"
ROW_EXCLUSION = "exclusion"

COLUMNS = [
    "run",
    "row_kind",
    "mapping",
    "population",
    "trait",
    "trait_label",
    "direction",
    "rank",
    "position",
    "scenario",
    "lineages",
    "lineage_names",
    "selected_for",
    "carrier_count",
    "carrier_share",
    "carrier_studies",
    "comparisons_eligible",
    "studies_eligible",
    "comparisons",
    "studies",
    "before_share_difference",
    "before_matched_share_difference",
    "after_share_difference",
    "attenuation_percent",
    "matched_attenuation_percent",
    "before_mean_delta_z",
    "study_mean_delta_z",
    "study_delta_z_sd",
    "comparison_mean_delta_z",
    "t_statistic",
    "status",
    "reason",
    "p_value",
    "q_by",
    "q_bh",
    "correction_family",
    "family_size",
]
_COUNTS = (
    "position",
    "carrier_count",
    "carrier_studies",
    "comparisons_eligible",
    "studies_eligible",
    "comparisons",
    "studies",
    "family_size",
)


@dataclass(frozen=True)
class Declaration:
    traits: tuple[str, ...]
    top: int
    minimum_studies: int
    joint: int
    carrier_rows: int
    alternative: dict[str, tuple[str, ...]]


def read_declaration() -> Declaration:
    raw = json.loads(DECLARATION_PATH.read_bytes())
    names = ("top_per_trait_and_rank", "minimum_studies", "joint_top_families", "carrier_rows")
    top, minimum, joint, shown = (raw[name] for name in names)
    if any(isinstance(n, bool) or not isinstance(n, int) for n in (top, minimum, joint, shown)):
        raise ValueError("Carrier limits must be whole numbers")
    if minimum < 1 or not 2 <= joint <= top <= shown:
        raise ValueError("Carrier limits are not nested")
    alternative = {str(k): tuple(v) for k, v in raw["alternative_mapping"].items()}
    if any(not targets or key in targets for key, targets in alternative.items()):
        raise ValueError("An alternative mapping needs at least one other taxon")
    return Declaration(tuple(raw["traits"]), top, minimum, joint, shown, alternative)


@dataclass(frozen=True)
class SourceCounts:
    """How often each annotated taxon is counted in each list, and the traits it carries."""

    keys: tuple[ListKey, ...]
    sources: tuple[str, ...]
    uses: sparse.csr_array
    carried: sparse.csr_array

    def counts(self, without: NDArray[np.bool_] | None = None) -> NDArray[np.int64]:
        """List by trait counts, leaving out the sources marked in ``without``."""
        if without is None:
            product = self.uses @ self.carried
        else:
            kept = np.flatnonzero(~without)
            product = self.uses[:, kept] @ self.carried[kept, :]
        return np.asarray(product.toarray(), dtype=np.int64)


def source_counts(
    reported: Mapping[ListKey, Collection[str]],
    graph: Graph,
    traits: Sequence[str],
    alternative: Mapping[str, Sequence[str]] | None = None,
) -> SourceCounts:
    """Count each annotated taxon once for every reported taxon it rolls up to."""
    lists: dict[ListKey, set[str]] = {}
    for key, taxa in reported.items():
        lists[key] = {taxon for name in taxa for taxon in (alternative or {}).get(name, (name,))}
    targets = sorted({taxon for taxa in lists.values() for taxon in taxa})
    sources = sorted(graph.traits)
    place = {taxon: i for i, taxon in enumerate(targets)}
    column = {trait: i for i, trait in enumerate(traits)}
    rolled = [
        (place[ancestor], j)
        for j, source in enumerate(sources)
        for ancestor in graph.ancestors(source)
        if ancestor in place
    ]
    named = [(i, place[taxon]) for i, taxa in enumerate(lists.values()) for taxon in taxa]
    held = [(j, column[t]) for j, s in enumerate(sources) for t in graph.traits[s] if t in column]

    def incidence(cells: list[tuple[int, int]], shape: tuple[int, int]) -> sparse.csr_array:
        rows, columns = zip(*cells, strict=True) if cells else ((), ())
        ones = np.ones(len(cells), dtype=np.int64)
        return sparse.csr_array((ones, (rows, columns)), shape=shape)

    return SourceCounts(
        tuple(lists),
        tuple(sources),
        incidence(named, (len(lists), len(targets)))
        @ incidence(rolled, (len(targets), len(sources))),
        incidence(held, (len(sources), len(traits))),
    )


def check_counts(built: SourceCounts, baseline: Baseline) -> int:
    """The rebuilt lists must equal the released profiles in every cell."""
    released = baseline.inputs.profiles[list(baseline.inputs.traits)].to_numpy(dtype=np.int64)
    if list(built.keys) != baseline.inputs.list_keys:
        raise GateMismatch("Carrier lists differ from the released lists")
    if not np.array_equal(built.counts(), released):
        raise GateMismatch("Annotation counts rebuilt from the graph differ from the release")
    return int(released.size)


def _stool_rows(keys: Sequence[ListKey], stool: frozenset[PairKey]) -> tuple[Any, Any]:
    """Row numbers of the increased and decreased list of each stool comparison."""
    place = {key: i for i, key in enumerate(keys)}
    pairs = sorted(stool)
    return (
        np.asarray([place[(*pair, "inc")] for pair in pairs]),
        np.asarray([place[(*pair, "dec")] for pair in pairs]),
    )


def _share_means(
    counts: NDArray[np.int64], up: Any, down: Any, studies: NDArray[Any]
) -> NDArray[np.float64]:
    """Equal-study mean of the increased minus decreased annotation share of every trait."""
    shares = counts / counts.sum(axis=1, keepdims=True).clip(min=1)
    difference = pd.DataFrame(shares[up] - shares[down])
    return difference.groupby(studies).mean().mean().to_numpy(dtype=float)


def exclusion_rows(
    before: NDArray[np.int64],
    after: NDArray[np.int64],
    keys: Sequence[ListKey],
    stool: frozenset[PairKey],
    traits: Sequence[str],
) -> pd.DataFrame:
    """The study t test after a removal, beside the same comparisons before it.

    A comparison is eligible when both lists have an annotation before the
    removal. It is kept when both still have one afterwards.
    """
    up, down = _stool_rows(keys, stool)
    full, left = before.sum(axis=1), after.sum(axis=1)
    eligible = (full[up] > 0) & (full[down] > 0)
    kept = eligible & (left[up] > 0) & (left[down] > 0)
    if not kept.any():
        raise ValueError("A removal leaves no comparison with two annotated lists")
    study = np.asarray([keys[i][0] for i in up])

    def share(counts: NDArray[np.int64], mask: NDArray[np.bool_]) -> NDArray[np.float64]:
        return _share_means(counts, up[mask], down[mask], study[mask])

    rows = np.sort(np.concatenate([up[kept], down[kept]]))
    kept_keys = [keys[i] for i in rows]

    def shifts(counts: NDArray[np.int64]) -> pd.DataFrame:
        table = {key: counts[i] for key, i in zip(kept_keys, rows, strict=True)}
        return population_contrasts(profile_frame(table, kept_keys, traits), traits)

    changed = shifts(after)
    result = study_t_rows(changed, traits)
    result["comparison_mean_delta_z"] = changed.mean().loc[list(traits)].to_numpy()
    result["before_mean_delta_z"] = (
        shifts(before).groupby(level="study_id").mean().mean().loc[list(traits)].to_numpy()
    )
    result["comparisons_eligible"] = int(eligible.sum())
    result["studies_eligible"] = len(set(study[eligible]))
    whole, matched, remaining = share(before, eligible), share(before, kept), share(after, kept)
    result["before_share_difference"] = whole
    result["before_matched_share_difference"] = matched
    result["after_share_difference"] = remaining
    with np.errstate(divide="ignore", invalid="ignore"):
        for name, start in (
            ("attenuation_percent", whole),
            ("matched_attenuation_percent", matched),
        ):
            percent = 100 * (1 - remaining / start)
            result[name] = np.where(np.isfinite(percent), percent, np.nan)
    return result


@dataclass(frozen=True)
class Carriers:
    """Resolved lineages of each trait, largest contribution to the stool lists first."""

    rows: list[dict[str, Any]]
    top: dict[tuple[str, str], list[str]]


def rank_carriers(
    built: SourceCounts,
    graph: Graph,
    base: Base,
    stool: frozenset[PairKey],
    traits: Sequence[str],
    declared: Declaration,
) -> Carriers:
    """Rank families and genera by their share of the annotation count of a trait."""
    up, down = _stool_rows(built.keys, stool)
    uses = {"inc": built.uses[up, :], "dec": built.uses[down, :]}
    studies = np.asarray([built.keys[i][0] for i in up])
    resolved = {
        rank: [graph.ranked(source, rank, base.ranks) for source in built.sources] for rank in RANKS
    }
    records: list[dict[str, Any]] = []
    top: dict[tuple[str, str], list[str]] = {}
    for trait in declared.traits:
        carriers = built.carried[:, [list(traits).index(trait)]].toarray().ravel() > 0
        for rank in RANKS:
            members: defaultdict[str, list[int]] = defaultdict(list)
            for j in np.flatnonzero(carriers):
                lineage, status = resolved[rank][j]
                members[lineage or status].append(int(j))
            both: Counter[str] = Counter()
            support: defaultdict[str, set[str]] = defaultdict(set)
            for side, used in uses.items():
                counts: dict[str, int] = {}
                present: dict[str, set[str]] = {}
                for lineage, columns in members.items():
                    per_list = np.asarray(used[:, columns].sum(axis=1)).ravel()
                    counts[lineage] = int(per_list.sum())
                    present[lineage] = set(studies[per_list > 0])
                    both[lineage] += counts[lineage]
                    support[lineage] |= present[lineage]
                total = sum(counts.values())
                ordered = sorted(counts, key=lambda name: (-counts[name], name))
                records.extend(
                    {
                        "row_kind": ROW_CARRIER,
                        "mapping": RELEASED,
                        "trait": trait,
                        "direction": side,
                        "rank": rank,
                        "position": position,
                        "lineages": lineage,
                        "lineage_names": graph.names.get(lineage, base.names.get(lineage, "")),
                        "carrier_count": counts[lineage],
                        "carrier_share": counts[lineage] / total,
                        "carrier_studies": len(present[lineage]),
                    }
                    for position, lineage in enumerate(ordered, start=1)
                    if counts[lineage] and position <= declared.carrier_rows
                )
            top[trait, rank] = [
                name
                for name in sorted(both, key=lambda name: (-both[name], name))
                if name.startswith("NCBITaxon:")
                and both[name] > 0
                and len(support[name]) >= declared.minimum_studies
            ][: declared.top]
    return Carriers(records, top)


def scenarios(
    carriers: Carriers, archived: Sequence[tuple[str, ...]], declared: Declaration
) -> dict[tuple[str, ...], list[str]]:
    """Lineage sets to remove, with the traits that named them; no effect enters the choice."""
    chosen: dict[tuple[str, ...], list[str]] = {lineages: ["archived"] for lineages in archived}
    for (trait, rank), names in carriers.top.items():
        for name in names:
            chosen.setdefault((name,), []).append(trait)
        if rank == "family" and len(names) >= declared.joint:
            chosen.setdefault(tuple(sorted(names[: declared.joint])), []).append(trait)
    return chosen


def read_archived() -> list[dict[str, str]]:
    """The published stool cellulose exclusions, which this run must reproduce."""
    with ARCHIVED_PATH.open(encoding="utf-8", newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    if not records or any(row["scope"] != "feces" for row in records):
        raise ValueError("Expected the archived stool exclusions")
    return records


def archived_lineages(record: Mapping[str, str]) -> tuple[str, ...]:
    return tuple(sorted(record["lineage"].split("+")))


def check_archived(record: Mapping[str, str], rows: pd.DataFrame) -> None:
    """Populations and share differences of one archived exclusion."""
    row = rows[rows["trait"] == record["trait_key"]].to_dict("records")[0]
    counts = {
        "before_pairs": "comparisons_eligible",
        "before_studies": "studies_eligible",
        "after_pairs": "comparisons",
        "after_studies": "studies",
    }
    values = {
        "before_effect": "before_share_difference",
        "after_effect": "after_share_difference",
        "before_matched_effect": "before_matched_share_difference",
    }
    if any(int(record[old]) != int(row[new]) for old, new in counts.items()) or any(
        not np.isclose(float(record[old]), float(row[new]), rtol=1e-9, atol=1e-13)
        for old, new in values.items()
    ):
        raise GateMismatch(f"Exclusion differs from the archived result: {record['scenario']}")


def bound_graph(baseline: Baseline, bundle: CompletedTable, edges: Path, nodes: Path) -> Graph:
    """The taxonomy and retained traits of the bound graph under the core's own policies."""
    return load_graph(
        edges,
        nodes,
        set(baseline.inputs.traits),
        set(),
        strain_rollup=run_strain_rollup(bundle.sources.core),
        trait_key_policy=resolve_trait_policy(bundle.sources.core).policy,
    )


def build_carriers(
    baseline: Baseline,
    *,
    bundle: CompletedTable,
    edges: Path,
    nodes: Path,
    declared: Declaration,
) -> RunOutput:
    """Bind the graph and the core products, then name and remove the carriers."""
    product = bundle.sources.product
    base = load_base(
        product("count_profiles"),
        product("experiments"),
        product("reported_taxa"),
        product("taxa_matrix"),
    )
    graph = bound_graph(baseline, bundle, edges, nodes)
    return carrier_output(baseline, base, graph, declared, read_archived())


def carrier_output(
    baseline: Baseline,
    base: Base,
    graph: Graph,
    declared: Declaration,
    archived: Sequence[Mapping[str, str]],
) -> RunOutput:
    """Every table row of the run from loaded inputs."""
    traits = list(baseline.inputs.traits)
    _declared_traits(baseline, declared.traits)
    stool = site_partition(baseline.pairs.index, baseline.inputs.body_sites)["feces"]
    keys = baseline.inputs.list_keys
    reported = {key: baseline.inputs.reported[key] for key in keys}
    built = source_counts(reported, graph, traits)
    verified = check_counts(built, baseline)
    carriers = rank_carriers(built, graph, base, stool, traits, declared)
    published = {archived_lineages(record): record for record in archived}
    chosen = scenarios(carriers, list(published), declared)
    mapped = source_counts(reported, graph, traits, declared.alternative)
    ancestry = [graph.ancestors(source) for source in built.sources]
    if mapped.sources != built.sources:
        raise ValueError("The two mappings differ in their annotated taxa")

    def label(lineages: Sequence[str]) -> str:
        return " + ".join(graph.names.get(t, base.names.get(t, "")) for t in lineages)

    frames: list[pd.DataFrame] = []
    populations: list[dict[str, Any]] = []
    # The alternative mapping is read for the whole list and for the scenarios it can change.
    substitutes = {t for targets in declared.alternative.values() for t in targets}
    touched = {
        lineages
        for lineages in chosen
        if any(set(lineages) & graph.ancestors(substitute) for substitute in substitutes)
    }
    for mapping, counts in ((RELEASED, built), (ALTERNATIVE, mapped)):
        before = counts.counts()
        for lineages, reasons in {(): ["baseline"], **chosen}.items():
            if mapping == ALTERNATIVE and lineages and lineages not in touched:
                continue
            without = np.asarray([bool(set(lineages) & lines) for lines in ancestry])
            after = counts.counts(without) if lineages else before
            rows = exclusion_rows(before, after, counts.keys, stool, traits)
            if mapping == RELEASED and lineages in published:
                check_archived(published[lineages], rows)
            scenario = "exclude_" + "+".join(lineages) if lineages else BASELINE
            frames.append(
                rows.assign(
                    row_kind=ROW_EXCLUSION,
                    mapping=mapping,
                    scenario=scenario,
                    lineages="+".join(lineages),
                    lineage_names=label(lineages),
                    selected_for=";".join(reasons),
                    correction_family=FAMILY,
                    family_size=len(traits),
                )
            )
            populations.append(
                {
                    "mapping": mapping,
                    "scenario": scenario,
                    "annotated_taxa_removed": int(without.sum()),
                    "comparisons": int(rows["comparisons"].iloc[0]),
                    "studies": int(rows["studies"].iloc[0]),
                }
            )
    table = pd.concat([pd.DataFrame.from_records(carriers.rows), *frames], ignore_index=True)
    table["run"], table["population"] = NAME, "feces"
    table["trait_label"] = table["trait"].map(baseline.inputs.labels)
    table = table.reindex(columns=COLUMNS)
    for column in _COUNTS:
        table[column] = table[column].astype("Int64")
    return RunOutput(
        table,
        populations,
        {
            "verified_cells": verified,
            "verified_archived_exclusions": len(published),
            "annotated_taxa": len(built.sources),
            "scenarios": len(chosen),
            "scenarios_repeated_under_the_alternative_mapping": len(touched),
            "alternative_mapping": _mapping_counts(reported, graph, base, stool, declared),
        },
    )


def _mapping_counts(
    reported: Mapping[ListKey, Collection[str]],
    graph: Graph,
    base: Base,
    stool: frozenset[PairKey],
    declared: Declaration,
) -> list[dict[str, Any]]:
    """How often each remapped taxon is reported, and what the graph holds for it."""
    annotated = {ancestor for source in graph.traits for ancestor in graph.ancestors(source)}
    records: list[dict[str, Any]] = []
    for taxon, targets in declared.alternative.items():
        lists = [key for key, taxa in reported.items() if taxon in taxa]
        records.append(
            {
                "taxon": taxon,
                "name": base.names.get(taxon, ""),
                "annotated_in_the_graph": taxon in annotated,
                "mapped_to": list(targets),
                "increased_lists": sum(key[2] == "inc" for key in lists),
                "decreased_lists": sum(key[2] == "dec" for key in lists),
                "increased_stool_lists": sum(k[2] == "inc" and k[:2] in stool for k in lists),
                "decreased_stool_lists": sum(k[2] == "dec" and k[:2] in stool for k in lists),
            }
        )
    return records
