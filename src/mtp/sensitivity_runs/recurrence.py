"""Do traits recur across stool studies better than families or genera (#3016)?

Traits, families and genera go through one recipe on the same comparisons. The
direction of a feature, and the leading features of each kind, are chosen on one half
of the studies and scored on the other half. A larger choice of features can
therefore not raise the score by itself.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from mtp.contribution_inputs import Base, Graph, load_base
from mtp.sensitivity_runs.carriers import (
    RANKS,
    Declaration,
    bound_graph,
    check_counts,
    source_counts,
)
from mtp.sensitivity_runs.conditions import CONFIDENCE, DIRECTION_FLOOR, _declared_traits
from mtp.sensitivity_runs.contrasts import MISSING, population_contrasts, study_means
from mtp.sensitivity_runs.gate import Baseline
from mtp.sensitivity_runs.inputs import ListKey, PairKey, list_counts, profile_frame
from mtp.sensitivity_runs.runs import (
    RANK_FLOORS,
    RunOutput,
    _population,
    _restricted,
    annotated_pairs,
    keeps_rank,
    site_partition,
)
from mtp.three_test_table.reader import CompletedTable

NAME = "trait_lineage_recurrence"
SPLITS = 2_000
SEED = 3016
TRAIT = "trait"
KINDS = (TRAIT, *RANKS)
EVERY = "every_reported_taxon"
FLOOR = "family_or_below"
VOTE = "study_vote"
EFFECT = "standardized_effect"
CRITERIA = (VOTE, EFFECT)
LEADING = (1, 5)
# Shares enter as log1p(1000 x share), the transform of the released composition contrast.
SHARE_SCALE = 1_000

ROW_FEATURE = "feature"
ROW_KIND = "kind"
ROW_DIFFERENCE = "kind_difference"
ROW_DECLARED = "declared"
ROW_DECLARED_DIFFERENCE = "declared_difference"
ROW_MENTIONS = "mentions"

SCORES = ("mean_vote", "agreement", "coverage", "effect")
COLUMNS = [
    "run",
    "row_kind",
    "basis",
    "criterion",
    "kind",
    "compared_with",
    "trait",
    "feature",
    "feature_label",
    "leading",
    "features",
    "comparisons",
    "studies",
    "studies_up",
    "studies_down",
    "studies_tied",
    "splits",
    *(f"{score}{suffix}" for score in SCORES for suffix in ("", "_low", "_high")),
    "share_of_splits_higher",
    "most_chosen",
    "most_chosen_label",
    "most_chosen_share",
    "mentions",
    "mentions_above_family",
    "mentions_with_family",
    "mentions_with_genus",
    "annotations",
    "annotations_above_family",
]
_COUNTS = (
    "leading",
    "features",
    "comparisons",
    "studies",
    "studies_up",
    "studies_down",
    "studies_tied",
    "splits",
    "mentions",
    "mentions_above_family",
    "mentions_with_family",
    "mentions_with_genus",
    "annotations",
    "annotations_above_family",
)

Floats = NDArray[np.float64]


@dataclass(frozen=True)
class Features:
    """Study means of one kind of feature, one row per study."""

    kind: str
    names: list[str]
    values: Floats

    @property
    def votes(self) -> Floats:
        """The direction of each study, with zero for a tie."""
        return np.sign(np.where(np.abs(self.values) > DIRECTION_FLOOR, self.values, 0.0))


@dataclass(frozen=True)
class Halves:
    """What each half of the studies says about every feature, one row per split."""

    chosen: dict[str, Floats]
    mean_vote: Floats
    voting: Floats
    effect: Floats
    studies: int


def choose_halves(studies: int, splits: int, seed: int) -> NDArray[np.bool_]:
    """The studies of the selection half in each split."""
    if studies < 4:
        raise ValueError("Splitting needs at least four studies")
    order = np.random.default_rng(seed).permuted(
        np.broadcast_to(np.arange(studies), (splits, studies)), axis=1
    )
    return order < studies // 2


def _effects(half: Floats, values: Floats) -> Floats:
    """Mean over standard deviation of the studies in each split, zero without spread."""
    size = half.sum(axis=1)[:, None]
    mean = half @ values / size
    variance = np.clip(half @ values**2 / size - mean**2, 0.0, None) * size / (size - 1)
    result = np.zeros_like(mean)
    spread = variance > 1e-18
    result[spread] = mean[spread] / np.sqrt(variance[spread])
    return np.asarray(result, dtype=np.float64)


def halve(features: Features, selection: NDArray[np.bool_]) -> Halves:
    """Score every feature on both halves of every split."""
    first, second = selection.astype(float), (~selection).astype(float)
    votes = features.votes
    held = int(second[0].sum())
    return Halves(
        {VOTE: first @ votes / first[0].sum(), EFFECT: _effects(first, features.values)},
        second @ votes / held,
        second @ np.abs(votes),
        _effects(second, features.values),
        held,
    )


def held_out(halves: Halves, criterion: str, places: NDArray[np.int64]) -> dict[str, Floats]:
    """Held-out scores of the features at ``places`` (one row per split), averaged per row.

    Every feature is oriented by the selection half, so a feature that reverses in the
    held-out half scores below zero. ``agreement`` is the share of held-out studies
    with a direction that point the same way.
    """
    direction = np.sign(np.take_along_axis(halves.chosen[criterion], places, axis=1))
    vote = direction * np.take_along_axis(halves.mean_vote, places, axis=1)
    voting = np.take_along_axis(halves.voting, places, axis=1)
    agreement = np.full(vote.shape, np.nan)
    some = (voting > 0) & (direction != 0)
    agreement[some] = (1 + vote[some] * halves.studies / voting[some]) / 2
    known = np.isfinite(agreement)
    counted = known.sum(axis=1)
    mean_agreement = np.full(len(vote), np.nan)
    np.divide(
        np.where(known, agreement, 0.0).sum(axis=1), counted, out=mean_agreement, where=counted > 0
    )
    effect = direction * np.take_along_axis(halves.effect, places, axis=1)
    return {
        "mean_vote": vote.mean(axis=1),
        "agreement": mean_agreement,
        "coverage": (voting / halves.studies).mean(axis=1),
        "effect": effect.mean(axis=1),
    }


def leading_places(
    halves: Halves, criterion: str, leading: int, among: Sequence[int] | None = None
) -> NDArray[np.int64]:
    """The strongest features of the selection half; earlier names win ties."""
    strength = np.abs(halves.chosen[criterion])
    allowed = np.arange(strength.shape[1]) if among is None else np.asarray(among)
    order = np.argsort(-strength[:, allowed], axis=1, kind="stable")[:, :leading]
    return np.asarray(allowed[order], dtype=np.int64)


def spread(scores: Mapping[str, Floats]) -> dict[str, float]:
    """Mean and central range over the splits."""
    tail = (1 - CONFIDENCE) / 2
    found: dict[str, float] = {}
    for name, values in scores.items():
        kept = values[np.isfinite(values)]
        middle, low, high = MISSING, MISSING, MISSING
        if len(kept):
            middle = float(kept.mean())
            low, high = (float(v) for v in np.quantile(kept, [tail, 1 - tail]))
        found |= {name: middle, f"{name}_low": low, f"{name}_high": high}
    return found


def difference(first: Mapping[str, Floats], second: Mapping[str, Floats]) -> dict[str, float]:
    """The paired difference over splits, and how often the first scores a higher vote."""
    higher = np.where(first["mean_vote"] > second["mean_vote"], 1.0, 0.0)
    higher[first["mean_vote"] == second["mean_vote"]] = 0.5
    return {
        **spread({name: first[name] - second[name] for name in SCORES}),
        "share_of_splits_higher": float(higher.mean()),
    }


def lineage_features(
    lists: Mapping[ListKey, Mapping[str, str]],
    lineages: Mapping[str, str],
    pairs: Sequence[PairKey],
    kind: str,
) -> Features:
    """Study means of the paired difference in the share of taxa in each lineage."""
    names = sorted(
        {lineages[t] for p in pairs for d in ("inc", "dec") for t in lists[(*p, d)]} - {""}
    )
    place = {name: number for number, name in enumerate(names)}

    def shares(direction: str) -> Floats:
        table = np.zeros((len(pairs), len(names)))
        for row, pair in enumerate(pairs):
            taxa = lists[(*pair, direction)]
            for name, count in Counter(lineages[taxon] for taxon in taxa).items():
                if name:
                    table[row, place[name]] = count / len(taxa)
        return np.log1p(SHARE_SCALE * table)

    index = pd.MultiIndex.from_tuples(pairs, names=["study_id", "experiment_id"])
    contrasts = pd.DataFrame(shares("inc") - shares("dec"), index=index, columns=names)
    return Features(kind, names, study_means(contrasts, names).to_numpy(dtype=float))


def feature_rows(found: Features, labels: Mapping[str, str]) -> list[dict[str, Any]]:
    """Every feature over all studies, without a test."""
    votes = found.votes
    effects = _effects(np.ones((1, len(votes))), found.values)[0]
    return [
        {
            "row_kind": ROW_FEATURE,
            "kind": found.kind,
            "feature": name,
            "feature_label": labels.get(name, ""),
            "studies": len(votes),
            "studies_up": int((votes[:, place] > 0).sum()),
            "studies_down": int((votes[:, place] < 0).sum()),
            "studies_tied": int((votes[:, place] == 0).sum()),
            "mean_vote": float(votes[:, place].mean()),
            "coverage": float(np.abs(votes[:, place]).mean()),
            "effect": float(effects[place]),
        }
        for place, name in enumerate(found.names)
    ]


def benchmark_rows(
    kinds: Mapping[str, Features],
    top: Mapping[tuple[str, str], Sequence[str]],
    labels: Mapping[str, str],
    *,
    splits: int = SPLITS,
    seed: int = SEED,
) -> list[dict[str, Any]]:
    """Held-out scores of the leading features, and of the declared traits and carriers."""
    selection = choose_halves(len(kinds[TRAIT].values), splits, seed)
    halves = {kind: halve(found, selection) for kind, found in kinds.items()}
    rows: list[dict[str, Any]] = []
    for criterion in CRITERIA:
        shared = {"criterion": criterion, "splits": splits, "studies": selection.shape[1]}
        for leading in LEADING:
            scores: dict[str, dict[str, Floats]] = {}
            for kind, found in kinds.items():
                places = leading_places(halves[kind], criterion, leading)
                scores[kind] = held_out(halves[kind], criterion, places)
                (common, times), *_rest = Counter(places[:, 0].tolist()).most_common(1)
                rows.append(
                    {
                        **shared,
                        "row_kind": ROW_KIND,
                        "kind": kind,
                        "leading": leading,
                        "features": len(found.names),
                        **spread(scores[kind]),
                        "most_chosen": found.names[common],
                        "most_chosen_label": labels.get(found.names[common], ""),
                        "most_chosen_share": times / splits,
                    }
                )
            rows.extend(
                {
                    **shared,
                    "row_kind": ROW_DIFFERENCE,
                    "kind": TRAIT,
                    "compared_with": rank,
                    "leading": leading,
                    **difference(scores[TRAIT], scores[rank]),
                }
                for rank in RANKS
            )
        for trait in dict.fromkeys(name for name, _rank in top):
            rows.extend(
                {**shared, **row}
                for row in _declared_rows(trait, kinds, halves, top, labels, criterion)
            )
    return rows


def _declared_rows(
    trait: str,
    kinds: Mapping[str, Features],
    halves: Mapping[str, Halves],
    top: Mapping[tuple[str, str], Sequence[str]],
    labels: Mapping[str, str],
    criterion: str,
) -> list[dict[str, Any]]:
    """One declared trait, each of its carriers, and the trait against its best carrier."""

    def fixed(kind: str, name: str) -> dict[str, Floats]:
        place = kinds[kind].names.index(name)
        places = np.full((len(halves[kind].mean_vote), 1), place, dtype=np.int64)
        return held_out(halves[kind], criterion, places)

    own = fixed(TRAIT, trait)
    members = {
        rank: [name for name in top[trait, rank] if name in kinds[rank].names] for rank in RANKS
    }
    scored = [(TRAIT, trait, own)] + [
        (rank, name, fixed(rank, name)) for rank, names in members.items() for name in names
    ]
    rows: list[dict[str, Any]] = [
        {
            "row_kind": ROW_DECLARED,
            "kind": kind,
            "trait": trait,
            "feature": name,
            "feature_label": labels.get(name, ""),
            **spread(scores),
        }
        for kind, name, scores in scored
    ]
    for rank, names in members.items():
        if names:
            among = sorted(kinds[rank].names.index(name) for name in names)
            places = leading_places(halves[rank], criterion, 1, among)
            best = held_out(halves[rank], criterion, places)
            rows.append(
                {
                    "row_kind": ROW_DECLARED_DIFFERENCE,
                    "kind": TRAIT,
                    "compared_with": f"best_carrier_{rank}",
                    "trait": trait,
                    "feature": trait,
                    "feature_label": labels.get(trait, ""),
                    "features": len(names),
                    **difference(own, best),
                }
            )
    return rows


def reported_carriers(
    baseline: Baseline,
    pairs: Sequence[PairKey],
    lineages: Mapping[str, Mapping[str, str]],
    declared: Declaration,
) -> dict[tuple[str, str], list[str]]:
    """The leading carriers of each trait among the lineages that the lists name.

    A lineage counts the annotations of the taxa reported at or below it. Annotations
    that reach a list through a phylum or class name no lineage and are left out, so
    every carrier has reported taxa to be scored by.
    """
    inputs = baseline.inputs
    column = {trait: number for number, trait in enumerate(inputs.traits)}
    places = [column[trait] for trait in declared.traits]
    top: dict[tuple[str, str], list[str]] = {}
    for rank in RANKS:
        counts: Counter[tuple[str, str]] = Counter()
        support: defaultdict[tuple[str, str], set[str]] = defaultdict(set)
        for pair in pairs:
            for taxon in (t for side in ("inc", "dec") for t in inputs.reported[(*pair, side)]):
                name = lineages[rank][taxon]
                if not name or taxon not in inputs.matrix:
                    continue
                for trait, count in zip(declared.traits, inputs.matrix[taxon][places], strict=True):
                    if count:
                        counts[trait, name] += int(count)
                        support[trait, name].add(pair[0])
        for trait in declared.traits:
            names = [
                name
                for held, name in counts
                if held == trait and len(support[held, name]) >= declared.minimum_studies
            ]
            ordered = sorted(names, key=lambda name: (-counts[trait, name], name))
            top[trait, rank] = ordered[: declared.top]
    return top


def mention_row(
    baseline: Baseline, pairs: Sequence[PairKey], lineages: Mapping[str, Mapping[str, str]]
) -> dict[str, Any]:
    """How many reported taxa, and annotations, lie above family rank or have no lineage."""
    keep = keeps_rank(RANK_FLOORS[FLOOR])
    inputs = baseline.inputs
    cells = [
        (taxon, rank)
        for pair in pairs
        for side in ("inc", "dec")
        for taxon, rank in inputs.reported[(*pair, side)].items()
    ]
    annotations = [int(inputs.matrix[t].sum()) if t in inputs.matrix else 0 for t, _ in cells]
    above = [not keep(rank) for _, rank in cells]
    return {
        "row_kind": ROW_MENTIONS,
        "mentions": len(cells),
        "mentions_above_family": sum(above),
        "mentions_with_family": sum(bool(lineages["family"][taxon]) for taxon, _ in cells),
        "mentions_with_genus": sum(bool(lineages["genus"][taxon]) for taxon, _ in cells),
        "annotations": sum(annotations),
        "annotations_above_family": sum(
            count for count, out in zip(annotations, above, strict=True) if out
        ),
    }


def recurrence_output(
    baseline: Baseline,
    base: Base,
    graph: Graph,
    declared: Declaration,
    *,
    splits: int = SPLITS,
    seed: int = SEED,
) -> RunOutput:
    """The benchmark on every reported taxon, and on taxa at family rank or below."""
    inputs = baseline.inputs
    traits = list(inputs.traits)
    _declared_traits(baseline, declared.traits)
    stool = site_partition(baseline.pairs.index, inputs.body_sites)["feces"]
    built = source_counts({key: inputs.reported[key] for key in inputs.list_keys}, graph, traits)
    verified = check_counts(built, baseline)
    taxa = sorted({taxon for lists in inputs.reported.values() for taxon in lists})
    lineages = {
        rank: {taxon: graph.ranked(taxon, rank, base.ranks)[0] for taxon in taxa} for rank in RANKS
    }
    names = {name for found in lineages.values() for name in found.values() if name}
    labels = {
        **{name: graph.names.get(name, base.names.get(name, "")) for name in names},
        **inputs.labels,
    }
    rows: list[dict[str, Any]] = []
    populations: list[dict[str, Any]] = []
    for basis in (EVERY, FLOOR):
        keep = keeps_rank(RANK_FLOORS[FLOOR])
        if basis == EVERY:
            lists, contrasts = inputs.reported, baseline.pairs
            counts = list_counts(inputs.reported, inputs.matrix, traits)
        else:
            lists = {
                key: {taxon: rank for taxon, rank in found.items() if keep(rank)}
                for key, found in inputs.reported.items()
            }
            counts = list_counts(lists, inputs.matrix, traits)
        kept = annotated_pairs(counts, stool)
        if basis == FLOOR:
            keys = [key for key in inputs.list_keys if key[:2] in kept]
            contrasts = population_contrasts(profile_frame(counts, keys, traits), traits)
        pairs = sorted(kept)
        values = study_means(_restricted(contrasts, kept).sort_index()[traits], traits)
        kinds = {TRAIT: Features(TRAIT, traits, values.to_numpy(dtype=float))}
        kinds |= {rank: lineage_features(lists, lineages[rank], pairs, rank) for rank in RANKS}
        if len({len(found.values) for found in kinds.values()}) != 1:
            raise ValueError("Traits and lineages cover different studies")
        found_rows = [row for found in kinds.values() for row in feature_rows(found, labels)]
        top = reported_carriers(baseline, pairs, lineages, declared)
        found_rows += benchmark_rows(kinds, top, labels, splits=splits, seed=seed)
        if basis == EVERY:
            found_rows.append(mention_row(baseline, pairs, lineages))
        rows.extend({"basis": basis, "comparisons": len(pairs), **row} for row in found_rows)
        populations.append(
            _population(basis, "stool comparisons with both lists annotated", kept, len(stool))
        )
    table = pd.DataFrame.from_records(rows).assign(run=NAME).reindex(columns=COLUMNS)
    for column in _COUNTS:
        table[column] = table[column].astype("Int64")
    return RunOutput(
        table, populations, {"verified_cells": verified, "splits": splits, "seed": seed}
    )


def build_recurrence(
    baseline: Baseline, *, bundle: CompletedTable, edges: Path, nodes: Path, declared: Declaration
) -> RunOutput:
    """Bind the graph and the reported taxa, then run the benchmark."""
    product = bundle.sources.product
    base = load_base(
        product("count_profiles"),
        product("experiments"),
        product("reported_taxa"),
        product("taxa_matrix"),
    )
    return recurrence_output(baseline, base, bound_graph(baseline, bundle, edges, nodes), declared)
