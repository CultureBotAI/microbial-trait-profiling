"""Hash-bound lists, reported taxa, ranks, sites and conditions for the sensitivity runs (#2952).

Every table is a file product of the verified core. Its bytes must carry the
digest the core records and must be listed among the inputs of the pinned
parent bundle. Lists are the paired human count profiles of the parent's
composition contrast. No value is taken from an unbound path or from memory.
"""

from __future__ import annotations

import hashlib
import io
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from mtp.condition_harmonization import GROUP_NAMES
from mtp.count_input import TAXON_MATRIX_PREFIX, CountTableReader
from mtp.multiplicity.families import rows
from mtp.three_test_table.composition import PROFILE_KEYS
from mtp.three_test_table.reader import CompletedTable
from mtp.three_test_table.stage import composition_profiles
from mtp.trait_guilds import Profile, load_profiles
from mtp.trait_screen import candidate_slots

ListKey = tuple[str, str, str]
PairKey = tuple[str, str]
Identity = dict[str, Any]

REPORTED_DIRECTIONS = {"increased": "inc", "decreased": "dec"}
REPORTED_FIELDS = ("study_id", "experiment_id", "direction", "taxon_id", "taxonomic_rank")


@dataclass(frozen=True)
class BoundInputs:
    """The parent's analysis population and the sources that rebuild its lists."""

    traits: tuple[str, ...]
    labels: dict[str, str]
    profiles: pd.DataFrame
    screen_profiles: tuple[Profile, ...]
    body_sites: dict[PairKey, str]
    conditions: pd.DataFrame
    reported: dict[ListKey, dict[str, str]]
    matrix: dict[str, NDArray[np.int64]]
    identities: dict[Path, Identity]
    reported_rows: int
    reported_rows_outside_lists: int

    @property
    def list_keys(self) -> list[ListKey]:
        """List identities in the row order of the bound count profiles."""
        return [
            (str(study), str(experiment), str(direction))
            for study, experiment, direction in self.profiles[PROFILE_KEYS].itertuples(
                index=False, name=None
            )
        ]


def _bound_bytes(path: Path, bundle: CompletedTable) -> tuple[bytes, Identity]:
    """Read one source once and bind those bytes to the core and to the parent record."""
    raw = path.read_bytes()
    identity: Identity = {"sha256": hashlib.sha256(raw).hexdigest(), "size_bytes": len(raw)}
    expected = bundle.sources.expected_digest(path)
    if expected is None or identity["sha256"] != expected:
        raise ValueError(f"Sensitivity source differs from the verified core: {path.name}")
    if bundle.record["inputs"].get(f"{path.name}@sha256:{identity['sha256']}") != identity:
        raise ValueError(f"Sensitivity source is not an input of the pinned parent: {path.name}")
    return raw, identity


def _experiments(path: Path, digest: str) -> tuple[dict[PairKey, str], pd.DataFrame]:
    """The body site of each comparison, and its recorded condition and group names."""
    sites: dict[PairKey, str] = {}
    recorded: list[dict[str, str]] = []
    for row in rows(path, digest):
        pair = row["study_id"], row["experiment_id"]
        if pair in sites or not all(value.strip() for value in pair):
            raise ValueError("Missing or duplicate experiment identity")
        sites[pair] = row["body_site"]
        recorded.append(
            {
                "study_id": row["study_id"],
                "experiment_id": row["experiment_id"],
                "condition": row["condition"],
                **{name: row[name] for name in GROUP_NAMES if name in row},
            }
        )
    return sites, pd.DataFrame.from_records(recorded).set_index(["study_id", "experiment_id"])


def _matrix(path: Path, raw: bytes, traits: Sequence[str]) -> dict[str, NDArray[np.int64]]:
    """Parse the retained trait counts of every taxon from the bound bytes."""
    reader = CountTableReader(
        path,
        leading_columns=TAXON_MATRIX_PREFIX,
        key_columns=("taxon_id",),
        count_columns=traits,
        text_stream=io.TextIOWrapper(io.BytesIO(raw), encoding="utf-8", newline=""),
    )
    return {row.key[0]: np.asarray(row.counts, dtype=np.int64) for row in reader}


def _reported(
    path: Path, digest: str, lists: Sequence[ListKey]
) -> tuple[dict[ListKey, dict[str, str]], int, int]:
    """Distinct reported taxa of each list with the rank each was reported at."""
    reported: dict[ListKey, dict[str, str]] = {key: {} for key in lists}
    ranks: dict[str, str] = {}
    total = outside = 0
    for row in rows(path, digest):
        if any(name not in row for name in REPORTED_FIELDS):
            raise ValueError("Reported-taxon table lacks a required column")
        direction = REPORTED_DIRECTIONS.get(row["direction"])
        if direction is None:
            raise ValueError("Unknown reported-taxon direction")
        taxon, rank = row["taxon_id"], row["taxonomic_rank"]
        if not taxon.strip():
            raise ValueError("Reported-taxon row lacks a taxon identifier")
        if ranks.setdefault(taxon, rank) != rank:
            raise ValueError(f"Reported taxon has conflicting ranks: {taxon}")
        total += 1
        key = row["study_id"], row["experiment_id"], direction
        # The reported-taxon product also covers experiments outside the count profiles.
        if key in reported:
            reported[key][taxon] = rank
        else:
            outside += 1
    return reported, total, outside


def load_inputs(bundle: CompletedTable) -> BoundInputs:
    """Read the four bound core products the gate and the runs consume."""
    sources = bundle.sources
    traits = tuple(sources.features["count_profiles"])
    if bundle.evidence.trait.tolist() != list(traits):
        raise ValueError("Parent evidence rows differ from the retained trait family")
    paths = {
        name: sources.product(name)
        for name in ("count_profiles", "experiments", "reported_taxa", "taxa_matrix")
    }
    raw: dict[str, bytes] = {}
    identities: dict[Path, Identity] = {}
    for name, path in paths.items():
        raw[name], identities[path] = _bound_bytes(path, bundle)
    digests = {name: identities[path]["sha256"] for name, path in paths.items()}
    profiles = composition_profiles(sources)
    screen_profiles, _ = load_profiles(
        paths["count_profiles"],
        paths["experiments"],
        candidate_slots(traits),
        reject_missing_counts=True,
        profile_bytes=raw["count_profiles"],
        experiments_bytes=raw["experiments"],
    )
    lists = [
        (str(study), str(experiment), str(direction))
        for study, experiment, direction in profiles[PROFILE_KEYS].itertuples(
            index=False, name=None
        )
    ]
    if len(set(lists)) != len(lists):
        raise ValueError("Duplicate list identity in the bound count profiles")
    reported, total, outside = _reported(paths["reported_taxa"], digests["reported_taxa"], lists)
    body_sites, conditions = _experiments(paths["experiments"], digests["experiments"])
    return BoundInputs(
        traits=traits,
        labels={
            str(trait): str(label)
            for trait, label in zip(bundle.evidence.trait, bundle.evidence.trait_label, strict=True)
        },
        profiles=profiles,
        screen_profiles=tuple(screen_profiles),
        body_sites=body_sites,
        conditions=conditions,
        reported=reported,
        matrix=_matrix(paths["taxa_matrix"], raw["taxa_matrix"], traits),
        identities=identities,
        reported_rows=total,
        reported_rows_outside_lists=outside,
    )


def list_counts(
    reported: Mapping[ListKey, Mapping[str, str]],
    matrix: Mapping[str, NDArray[np.int64]],
    traits: Sequence[str],
    *,
    keep_rank: Callable[[str], bool] | None = None,
) -> dict[ListKey, NDArray[np.int64]]:
    """Sum the trait counts of each list's distinct reported taxa.

    A taxon absent from the matrix contributes nothing, as in the core. With
    ``keep_rank`` a taxon reported at a rank the predicate refuses is left out.
    """
    counts: dict[ListKey, NDArray[np.int64]] = {}
    for key, taxa in reported.items():
        total = np.zeros(len(traits), dtype=np.int64)
        for taxon, rank in taxa.items():
            if keep_rank is not None and not keep_rank(rank):
                continue
            vector = matrix.get(taxon)
            if vector is not None:
                total = total + vector
        counts[key] = total
    return counts


def profile_frame(
    counts: Mapping[ListKey, NDArray[np.int64]], keys: Sequence[ListKey], traits: Sequence[str]
) -> pd.DataFrame:
    """Lay rebuilt counts out as the count-profile table the contrast consumes."""
    identifiers = pd.DataFrame.from_records(list(keys), columns=PROFILE_KEYS)
    values = (
        np.vstack([counts[key] for key in keys])
        if keys
        else np.zeros((0, len(traits)), dtype=np.int64)
    )
    return pd.concat([identifiers, pd.DataFrame(values, columns=list(traits))], axis=1)
