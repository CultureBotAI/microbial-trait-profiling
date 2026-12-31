"""The study vote on enriched lists with a background of stool taxa (#3018).

The released enrichment calls draw each list from every taxon of the taxon-by-trait
matrix. This run repeats the calls and the study sign test for the stool lists, once
with that background and once with the taxa that a stool list reports.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import sparse, stats

from mtp.enrichment_stats import benjamini_hochberg
from mtp.sensitivity_runs.contrasts import MISSING, family_q_values
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import ListKey, PairKey
from mtp.sensitivity_runs.ledger import ALL_SITES, FECES
from mtp.sensitivity_runs.runs import RunOutput, _population, site_partition

NAME = "enrichment_background"
FAMILY = "mt-sensitivity-runs-enrichment-background"
Q_THRESHOLD = 0.001
MINIMUM_FOLD = 1.5
MATRIX = "every_matrix_taxon"
STOOL = "taxa_reported_in_stool"
RELEASED_COLUMNS = {
    "enriched_increased": "ora_enriched_inc",
    "enriched_decreased": "ora_enriched_dec",
    "background_taxa": "ora_background_m",
    "background_carriers": "ora_background_k",
    "studies_up": "ora_direction_studies_up",
    "studies_down": "ora_direction_studies_down",
    "studies_tied": "ora_direction_studies_tied",
}


@dataclass(frozen=True)
class Draws:
    """Which matrix taxa each list reports, and which traits each taxon has."""

    keys: list[ListKey]
    taxa: list[str]
    listed: sparse.csr_matrix
    carried: NDArray[np.int64]


def list_draws(
    reported: Mapping[ListKey, Mapping[str, str]],
    matrix: Mapping[str, NDArray[np.int64]],
    keys: Sequence[ListKey],
) -> Draws:
    """Incidence of matrix taxa in lists, and of traits in matrix taxa."""
    taxa = sorted(matrix)
    place = {taxon: number for number, taxon in enumerate(taxa)}
    cells = [
        (row, place[taxon])
        for row, key in enumerate(keys)
        for taxon in reported[key]
        if taxon in place
    ]
    rows, columns = zip(*cells, strict=True) if cells else ((), ())
    listed = sparse.csr_matrix(
        (np.ones(len(cells), dtype=np.int64), (rows, columns)), shape=(len(keys), len(taxa))
    )
    carried = (np.vstack([matrix[taxon] for taxon in taxa]) > 0).astype(np.int64)
    return Draws(list(keys), taxa, listed, carried)


def enriched(draws: Draws, background: NDArray[np.bool_]) -> NDArray[np.bool_]:
    """Lists and traits that pass the released call rule against one background."""
    counts = np.asarray(draws.listed @ draws.carried)
    sizes = np.asarray(draws.listed.sum(axis=1)).ravel()
    carriers = draws.carried[background].sum(axis=0)
    universe = int(background.sum())
    testable = np.outer(sizes > 0, carriers > 0)
    size, carrier = np.broadcast_arrays(sizes[:, None], carriers[None, :])
    probability = stats.hypergeom.sf(
        counts[testable] - 1, universe, carrier[testable], size[testable]
    )
    adjusted = np.asarray(benjamini_hochberg(probability.tolist(), method="bh"))
    fold = counts[testable] * universe / (size[testable] * carrier[testable])
    called = np.zeros(counts.shape, dtype=bool)
    called[testable] = (adjusted <= Q_THRESHOLD) & (fold >= MINIMUM_FOLD)
    return called


def vote_rows(
    draws: Draws, called: NDArray[np.bool_], background: NDArray[np.bool_], traits: Sequence[str]
) -> pd.DataFrame:
    """Hits by direction and the study sign test of the paired difference in hits."""
    place = {key: number for number, key in enumerate(draws.keys)}
    sizes = np.asarray(draws.listed.sum(axis=1)).ravel()
    pairs = sorted(
        {
            key[:2]
            for key in draws.keys
            if all(sizes[place[key[0], key[1], side]] > 0 for side in ("inc", "dec"))
        }
    )
    sides = {
        side: called[[place[study, experiment, side] for study, experiment in pairs]].astype(int)
        for side in ("inc", "dec")
    }
    balance = pd.DataFrame(sides["inc"] - sides["dec"], index=[study for study, _ in pairs])
    votes = np.sign(balance.groupby(level=0).sum().to_numpy())
    up, down = (votes > 0).sum(axis=0), (votes < 0).sum(axis=0)
    carriers = draws.carried[background].sum(axis=0)
    directions = np.asarray([key[2] for key in draws.keys])
    probabilities = [
        float(stats.binomtest(int(a), int(a + b)).pvalue) if a + b and k else None
        for a, b, k in zip(up, down, carriers, strict=True)
    ]
    q_by, q_bh = family_q_values(probabilities)
    return pd.DataFrame(
        {
            "trait": list(traits),
            "background_taxa": int(background.sum()),
            "background_carriers": carriers,
            "comparisons": len(pairs),
            "studies": len(votes),
            "enriched_increased": called[directions == "inc"].sum(axis=0),
            "enriched_decreased": called[directions == "dec"].sum(axis=0),
            "studies_up": up,
            "studies_down": down,
            "studies_tied": len(votes) - up - down,
            "p_value": [MISSING if p is None else p for p in probabilities],
            "q_by": q_by,
            "q_bh": q_bh,
        }
    )


def check_released(table: pd.DataFrame, evidence: pd.DataFrame) -> None:
    """All lists against every matrix taxon must return the released calls and votes."""
    released = {str(row["trait"]): row for row in evidence.to_dict("records")}
    for row in table.to_dict("records"):
        saved = released[str(row["trait"])]
        for mine, theirs in RELEASED_COLUMNS.items():
            if int(row[mine]) != int(saved[theirs]):
                raise GateMismatch(f"Enrichment differs from the released {theirs}")


def build_enrichment(baseline: Baseline, *, evidence: pd.DataFrame) -> RunOutput:
    """Rebuild the released vote, then restrict the lists and the background to stool."""
    inputs = baseline.inputs
    feces = site_partition(baseline.pairs.index, inputs.body_sites)["feces"]
    scopes: dict[str, frozenset[PairKey]] = {
        ALL_SITES: frozenset(baseline.pairs.index),
        FECES: feces,
    }
    tables: list[pd.DataFrame] = []
    populations: list[dict[str, Any]] = []
    for name, kept in scopes.items():
        keys = [key for key in inputs.list_keys if key[:2] in kept]
        draws = list_draws(inputs.reported, inputs.matrix, keys)
        backgrounds = {MATRIX: np.ones(len(draws.taxa), dtype=bool)}
        if name == FECES:
            backgrounds[STOOL] = np.asarray(draws.listed.sum(axis=0)).ravel() > 0
        for label, background in backgrounds.items():
            called = enriched(draws, background)
            table = vote_rows(draws, called, background, inputs.traits)
            if (name, label) == (ALL_SITES, MATRIX):
                check_released(table, evidence)
            table.insert(0, "background", label)
            table.insert(0, "population", name)
            tables.append(table)
            populations.append(
                _population(name, f"lists of {name} against {label}", kept, len(baseline.pairs))
            )
    table = pd.concat(tables, ignore_index=True)
    table.insert(0, "run", NAME)
    table.insert(4, "trait_label", table["trait"].map(inputs.labels))
    table["correction_family"], table["family_size"] = FAMILY, len(inputs.traits)
    return RunOutput(table, populations, {"traits": len(inputs.traits)})
