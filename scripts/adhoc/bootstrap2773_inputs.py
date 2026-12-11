"""Reconstruct the manuscript's 548-study bootstrap inputs for #2773, 2026-12-09.

Input is the tier12-phenotype/arms/ilyas directory from the P-358485d release,
with its sibling core selection record. Output is a sparse profile-by-taxon
incidence matrix, taxon annotation counts, disease-oriented keys and trait IDs.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from bootstrap263_inputs import (
    DIRECTION,
    ProfileKey,
    _profile_incidence,
    _rows,
    _verify_profile_matrix,
)
from scipy.sparse import csr_matrix

CORE_ID = "run-45e0c71a8fe14187b887a50644283250"
PROTOCOL = "manuscript-tier12-548-phenotype-facultative-union-v1-global-taxon-bootstrap-v1"
SEED = 277320261209
POPULATION = "disease_vs_healthy_tier1_2_subject_controls"
# SHA-256 of the prepared-input inventory and the source-to-cohort selection.
# pragma: allowlist nextline secret
ARM_SHA256 = "01aacc93042afb5e45f057da54371ff15cfbc463b858628471dd0cf25c7f79d2"
# pragma: allowlist nextline secret
SELECTION_SHA256 = "22e458b5601b8d27c4d07d5cbe0bd671818927b1d87c0a0373fc08c1372339df"
# pragma: allowlist nextline secret
RANKS_SHA256 = "a1ce7ed568373d18a5a180d84e91a04d8f37f2cf926135d9897190e9afe9ea90"

# Manuscript Table 1, convergent block: disease-oriented increased/decreased ORA
# list counts, among rows passing the independent study-level composition BY test.
# https://docs.google.com/document/d/1b7F9iUHXYBSWOl0t63F345RBYzFPLilzq2qloMGv7mU
MANUSCRIPT_HITS = {
    "METPO:2000103|GO:0030245": (87, 108),
    "METPO:1000608": (100, 80),
    "METPO:2000103|pathways:arsenate_reduction": (67, 43),
    "METPO:2000103|GO:0046274": (50, 10),
    "METPO:1000602": (58, 39),
    "METPO:2000103|GO:0045493": (109, 115),
    "METPO:1000474": (95, 103),
    "METPO:1000845": (20, 54),
    "METPO:1000447": (76, 72),
}
CONVERGENT = frozenset(MANUSCRIPT_HITS)
REFERENCE = frozenset(
    {
        "METPO:2000103|GO:0030245",
        "METPO:1000608",
        "METPO:2000103|pathways:arsenate_reduction",
        "METPO:1000668",
        "METPO:1000683",
        "METPO:1000623",
    }
)


def _check_digest(path: Path, expected: str) -> None:
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
            raise ValueError(f"Release SHA-256 mismatch for {path}")


def _verify_release(arm: Path) -> dict:
    manifest = arm / "arm_run.json"
    _check_digest(manifest, ARM_SHA256)
    record = json.loads(manifest.read_text())
    if (record["core_run_id"], record["contrast_population"], record["direction_basis"]) != (
        CORE_ID,
        POPULATION,
        "disease_vs_comparison",
    ):
        raise ValueError("Unexpected manuscript cohort or direction policy")
    declared = {Path(row["path"]).name: row["sha256"] for row in record["prepared_inputs"]}
    for name in (
        "studies.tsv",
        "experiments.tsv",
        "signatures.tsv",
        "bugsigdb_taxa.tsv",
        "full_dump.csv",
        "feature_catalog.tsv",
        "taxa_trait_matrix.tsv",
        "study_trait_profiles_wide.tsv",
        "study_trait_profiles_ora_wide.tsv",
    ):
        _check_digest(arm / "inputs" / name, declared[name])
    selection = arm.parents[1] / "core" / CORE_ID / "steps/select_contrasts/provenance"
    selection_file = selection / "contrast_selection.json"
    _check_digest(selection_file, SELECTION_SHA256)
    return json.loads(selection_file.read_text())


def _profile_keys(inputs: Path, selection: dict) -> list[ProfileKey]:
    pairs = {(r["study_id"], r["experiment_id"]) for r in selection["selected_experiments"]}
    studies = {r["study_id"] for r in _rows(inputs / "studies.tsv")}
    experiments = {(r["study_id"], r["experiment_id"]) for r in _rows(inputs / "experiments.tsv")}
    if (
        len(studies) != 548
        or len(pairs) != 935
        or studies != {s for s, _ in pairs}
        or experiments != pairs
        or ("bsdb:40013792", "bsdb:40013792-1") not in pairs
    ):
        raise ValueError("Manuscript membership differs from the approved 548-study release")

    reversed_pairs = {
        (r["study_id"], r["experiment_id"]) for r in selection["reversed_experiments"]
    }
    if reversed_pairs != {("bsdb:33773586", "bsdb:33773586-1")}:
        raise ValueError("Unexpected contrast reversal in the primary cohort")
    with (inputs / "full_dump.csv").open(encoding="utf-8", newline="") as handle:
        next(handle)  # Release date and license, before the column header.
        native = {
            row["BSDB ID"].replace("/", "-"): row["Abundance in Group 1"].strip().lower()
            for row in csv.DictReader(handle)
        }
    keys = set()
    opposite = {"increased": "decreased", "decreased": "increased"}
    for row in _rows(inputs / "signatures.tsv"):
        pair = (row["study_id"], row["experiment_id"])
        direction = native[row["signature_id"]]
        if pair in reversed_pairs:
            direction = opposite[direction]
        if direction != row["direction"]:
            raise ValueError(f"Release direction differs from the source for {row['signature_id']}")
        keys.add((*pair, DIRECTION[direction]))
    if keys != {(*pair, d) for pair in pairs for d in ("inc", "dec")}:
        raise ValueError("Expected exactly two directions for each of the 935 comparisons")
    return sorted(keys)


def load_inputs(arm: Path) -> tuple[csr_matrix, np.ndarray, list[ProfileKey], list[str]]:
    """Verify membership, directions, trait definitions, and both deposited count matrices."""
    arm = arm.resolve()
    selection = _verify_release(arm)
    inputs = arm / "inputs"
    profiles = _profile_keys(inputs, selection)

    catalog = pd.read_csv(inputs / "feature_catalog.tsv", sep="\t").set_index("column_id")
    traits = sorted(name for name in catalog.index if "mediadive.medium:" not in name)
    faculty = catalog.loc["METPO:1000608"]
    if (
        len(traits) != 342
        or not catalog.index.is_unique
        or not (CONVERGENT | REFERENCE).issubset(traits)
        or faculty.trait_key_policy != "facultative_union_v1"
        or set(json.loads(faculty.trait_member_ids_json))
        != {"METPO:1000605", "METPO:1000608", "METPO:1000612"}
    ):
        raise ValueError("The 342-trait catalog or facultative union differs from the manuscript")

    frame = pd.read_csv(inputs / "taxa_trait_matrix.tsv", sep="\t", usecols=["taxon_id", *traits])
    frame = frame.set_index("taxon_id").sort_index()
    if len(frame) != 5829 or not frame.index.is_unique:
        raise ValueError("Background must contain the 5,829 release taxa")
    annotation = np.ascontiguousarray(frame[traits].to_numpy(dtype=np.int64))
    incidence = _profile_incidence(inputs / "bugsigdb_taxa.tsv", profiles, list(frame.index))
    _verify_profile_matrix(
        inputs / "study_trait_profiles_wide.tsv", profiles, traits, incidence @ annotation
    )
    _verify_profile_matrix(
        inputs / "study_trait_profiles_ora_wide.tsv",
        profiles,
        traits,
        incidence @ (annotation > 0),
        expected_sizes=np.asarray(incidence.sum(axis=1)).ravel(),
    )

    rank_file = arm / "strata" / "trait_enrichment_traits_overall_ranked_pooled.tsv"
    _check_digest(rank_file, RANKS_SHA256)
    ranked = pd.read_csv(rank_file, comment="#", sep="\t").set_index("trait")
    if not ranked.index.is_unique:
        raise ValueError("Duplicated traits in the manuscript ranked export")
    for trait, expected in MANUSCRIPT_HITS.items():
        if tuple(ranked.loc[trait, ["inc_hits", "dec_hits"]]) != expected:
            raise ValueError(f"Enriched list counts differ from manuscript Table 1 for {trait}")
    return incidence, annotation, profiles, traits


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", type=Path)
    incidence, annotation, profiles, traits = load_inputs(parser.parse_args().arm)
    print(
        f"Verified {len(profiles)} profiles, {incidence.shape[1]} reference taxa, "
        f"{incidence.nnz} profile memberships, and {len(traits)} manuscript traits."
    )
