"""Build and verify the historical profile-by-taxon inputs for #263 (2026-12-09).

Input is the steps/ directory of archived core run 49a0c712. Output arrays use
the same lexically sorted full trait names, paired profile keys and taxon IDs
on every run. Unit weights must reproduce both historical profile matrices.
"""

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

EXPERIMENTS = "export_tables/derived/experiments.tsv"
SIGNATURES = "export_tables/derived/signatures.tsv"
OCCURRENCES = "export_tables/derived/bugsigdb_taxa.tsv"
TAXA_MATRIX = "taxa_matrix/derived/taxa_trait_matrix.tsv"
COUNTS = "count_profiles/derived/study_trait_profiles_wide.tsv"
ORA = "ora_profiles/derived/study_trait_profiles_ora_wide.tsv"
# SHA-256 fingerprints of the archived, published input data.
INPUT_SHA256 = {
    # pragma: allowlist nextline secret
    EXPERIMENTS: "403afea98d9b0a5b56939f68bcc9aace56a8eda350232a586806fe7bf30ad230",
    # pragma: allowlist nextline secret
    SIGNATURES: "fa9645fe9ae6e55cc1866a955875a6729f09996f6ee56c0433fe214f372231bb",
    # pragma: allowlist nextline secret
    OCCURRENCES: "e7fa982b23ea82456247bcd841fd97d4fe71518e09eaaa27aee65d9adb271c59",
    # pragma: allowlist nextline secret
    TAXA_MATRIX: "f6de057663f3a3b0026579dfaf341745faac27df7f9c0afd6f5fa3e6aa034178",
    # pragma: allowlist nextline secret
    COUNTS: "6e70724ee807cf24e9c1f371a51421fa5b09d6283fa7f3abcd6620e5492c6a73",
    # pragma: allowlist nextline secret
    ORA: "8ff8b1637039d7d548bd5a3fb956d562ed29e61b2067ca507f7779903799152a",
}
KEY = ["study_id", "experiment_id", "inc_dec"]
DIRECTION = {"increased": "inc", "decreased": "dec"}
ProfileKey = tuple[str, str, str]


def _rows(path: Path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def _paired_profiles(steps: Path) -> list[ProfileKey]:
    human = {
        (row["study_id"], row["experiment_id"])
        for row in _rows(steps / EXPERIMENTS)
        if row["host_species"].strip().lower() == "homo sapiens"
    }
    profiles = set()
    for row in _rows(steps / SIGNATURES):
        experiment = row["study_id"], row["experiment_id"]
        direction = DIRECTION.get(row["direction"].strip().lower())
        if experiment in human and direction:
            profiles.add((*experiment, direction))
    pairs = sorted(
        (s, e, d) for s, e, d in profiles if (s, e, "inc") in profiles and (s, e, "dec") in profiles
    )
    if len(pairs) != 4670 or len({s for s, _, _ in pairs}) != 959:
        raise ValueError("Unexpected number of paired human profiles or studies")
    return pairs


def _taxon_annotations(path: Path) -> tuple[list[str], np.ndarray, list[str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        header = next(csv.reader(handle, delimiter="\t"))
    if header[:3] != ["taxon_id", "taxon_name", "taxonomic_rank"]:
        raise ValueError("Taxon matrix key/metadata columns disagree with the archive")
    traits = sorted(name for name in header[3:] if "mediadive.medium:" not in name)
    if len(traits) != 317 or len(set(traits)) != len(traits):
        raise ValueError("Unexpected analysis trait family")
    frame = pd.read_csv(path, sep="\t", usecols=["taxon_id", *traits]).set_index("taxon_id")
    if len(frame) != 5829 or not frame.index.is_unique:
        raise ValueError("Expected one matrix row for each of the 5,829 distinct taxa")
    frame = frame.sort_index()
    values = np.ascontiguousarray(frame[traits].to_numpy(dtype=np.int64))
    if np.any(values < 0):
        raise ValueError("Negative taxon annotation count")
    return list(frame.index), values, traits


def _profile_incidence(path: Path, profiles: list[ProfileKey], taxa: list[str]) -> csr_matrix:
    row_index = {key: i for i, key in enumerate(profiles)}
    col_index = {key: i for i, key in enumerate(taxa)}
    membership = set()
    for row in _rows(path):
        direction = DIRECTION.get(row["direction"].strip().lower())
        key = row["study_id"], row["experiment_id"], direction
        taxon_id = row["taxon_id"].strip()
        if key in row_index and taxon_id in col_index:
            membership.add((row_index[key], col_index[taxon_id]))
    rows, cols = zip(*sorted(membership), strict=True)
    units = np.ones(len(rows), dtype=np.int64)
    return csr_matrix((units, (rows, cols)), shape=(len(profiles), len(taxa)))


def _verify_profile_matrix(
    path: Path,
    profiles: list[ProfileKey],
    traits: list[str],
    expected: np.ndarray,
    expected_sizes: np.ndarray | None = None,
) -> None:
    columns = KEY + traits
    if expected_sizes is not None:
        columns.append("taxa_count")
    frame = pd.read_csv(path, sep="\t", usecols=columns).set_index(KEY)
    if not frame.index.is_unique:
        raise ValueError(f"Duplicate profile keys in {path.name}")
    frame = frame.loc[pd.MultiIndex.from_tuples(profiles, names=KEY)]
    if not np.array_equal(frame[traits].to_numpy(), expected):
        raise ValueError(f"Unit weights failed to reconstruct {path.name}")
    if expected_sizes is not None and not np.array_equal(frame["taxa_count"], expected_sizes):
        raise ValueError("Taxon membership failed to reproduce native profile draw sizes")


def load_inputs(steps: Path) -> tuple[csr_matrix, np.ndarray, list[ProfileKey], list[str]]:
    """Return incidence, raw annotation counts, profile keys and full trait names."""
    for relative, expected in INPUT_SHA256.items():
        with (steps / relative).open("rb") as handle:
            actual = hashlib.file_digest(handle, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Unexpected SHA-256 for {relative}: {actual}")

    profiles = _paired_profiles(steps)
    taxa, annotations, traits = _taxon_annotations(steps / TAXA_MATRIX)
    incidence = _profile_incidence(steps / OCCURRENCES, profiles, taxa)
    _verify_profile_matrix(steps / COUNTS, profiles, traits, incidence @ annotations)
    _verify_profile_matrix(
        steps / ORA,
        profiles,
        traits,
        incidence @ (annotations > 0),
        expected_sizes=np.asarray(incidence.sum(axis=1)).ravel(),
    )
    return incidence, annotations, profiles, traits


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", type=Path)
    matrix, annotation_counts, keys, names = load_inputs(parser.parse_args().steps)
    print(
        f"Verified both archived matrices across {len(keys)} paired profiles, "
        f"{matrix.shape[1]} taxa and {len(names)} traits ({matrix.nnz} memberships)."
    )
