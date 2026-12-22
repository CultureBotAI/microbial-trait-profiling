"""Small synthetic core and parent bundle for the #2952 sensitivity runs.

Every value is invented. The "release" is computed with the parent's own
producer functions (``composition_table`` and ``run_screen``), so a test of the
gate compares two independent code paths, not one function with itself.
"""

from __future__ import annotations

import io
import json
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pandas as pd

from mtp.paths import file_sha256
from mtp.three_test_table.composition import composition_table
from mtp.three_test_table.stage import composition_profiles
from mtp.trait_guilds import load_profiles
from mtp.trait_screen import candidate_slots, run_screen

TRAITS = ("METPO:9000001", "METPO:9000002", "METPO:9000003", "METPO:9000004", "METPO:9000005")
LABELS = dict(zip(TRAITS, ("alpha", "beta", "gamma", "delta", "epsilon"), strict=True))
MEDIA = "mediadive.medium:1"
PRODUCTS = {
    "count_profiles": "study_trait_profiles_wide.tsv",
    "experiments": "experiments.tsv",
    "reported_taxa": "bugsigdb_taxa.tsv",
    "taxa_matrix": "taxa_trait_matrix.tsv",
}

# taxon -> (reported rank, retained trait counts, growth-medium count)
MATRIX: dict[str, tuple[str, tuple[int, ...], int]] = {
    "t_phy": ("phylum", (3, 1, 0, 0, 0), 5),
    "t_cls": ("class", (1, 2, 0, 1, 0), 0),
    "t_ord": ("order", (0, 1, 2, 0, 0), 0),
    "t_fam1": ("family", (2, 0, 1, 0, 0), 1),
    "t_fam2": ("family", (0, 2, 0, 1, 0), 0),
    "t_gen1": ("genus", (1, 0, 0, 2, 0), 0),
    "t_gen2": ("genus", (0, 1, 1, 0, 0), 0),
    "t_sp1": ("species", (1, 1, 0, 0, 0), 2),
    "t_sp2": ("species", (0, 0, 2, 1, 0), 0),
    "t_sp3": ("species", (2, 0, 0, 1, 0), 0),
    "t_sp4": ("species", (0, 1, 0, 0, 2), 0),
    "t_none": ("species", (0, 0, 0, 0, 0), 3),
}
# A reported taxon the matrix does not carry contributes nothing to a list.
UNMATCHED = ("t_missing", "genus")
HUMAN = "Homo sapiens"

# (study, experiment) -> (body site, host, increased taxa, decreased taxa)
COMPARISONS: dict[tuple[str, str], tuple[str, str, tuple[str, ...], tuple[str, ...]]] = {
    ("S01", "E1"): ("Feces", HUMAN, ("t_sp1", "t_gen1"), ("t_sp2", "t_fam1")),
    ("S01", "E2"): ("Feces", HUMAN, ("t_sp3",), ("t_gen2", "t_sp1")),
    ("S02", "E1"): ("Feces", HUMAN, ("t_gen1", "t_fam2"), ("t_sp2", "t_sp4")),
    ("S03", "E1"): ("Feces", HUMAN, ("t_sp1", "t_sp2"), ("t_gen2",)),
    # The same study also has a comparison outside the stool site.
    ("S03", "E2"): ("Saliva", HUMAN, ("t_gen2",), ("t_sp3",)),
    ("S04", "E1"): ("Saliva", HUMAN, ("t_sp2", "t_gen1"), ("t_sp1",)),
    # A multi-site value that contains the word is not the exact stool site.
    ("S05", "E1"): ("Feces,Blood", HUMAN, ("t_sp3", "t_gen2"), ("t_fam1", "t_sp2")),
    # The increased list holds one taxon reported at phylum rank.
    ("S06", "E1"): ("Skin", HUMAN, ("t_phy",), ("t_sp1",)),
    # The increased list holds only taxa reported at family rank.
    ("S07", "E1"): ("Feces", HUMAN, ("t_fam1", "t_fam2"), ("t_gen1",)),
    # The increased list has no retained annotation at all.
    ("S08", "E1"): ("Saliva", HUMAN, ("t_none",), ("t_sp2",)),
    ("S09", "E1"): ("Feces", HUMAN, ("t_sp2", "t_sp4", "t_missing"), ("t_sp3", "t_cls")),
    ("S10", "E1"): ("Vagina", HUMAN, ("t_ord", "t_sp1"), ("t_gen1",)),
    # Outside the population: another host, and a human comparison with one list.
    ("S11", "E1"): ("Feces", "Mus musculus", ("t_sp1",), ("t_sp2",)),
    ("S12", "E1"): ("Feces", HUMAN, ("t_sp3", "t_gen1"), ()),
}
# Stool strata of the fixture: three studies of alpha and two of beta. S04 records alpha
# outside stool, and S11 is not human.
CONDITIONS = {
    **dict.fromkeys(("S01", "S02", "S04", "S09", "S11"), "condition alpha"),
    **dict.fromkeys(("S03", "S07"), "condition beta"),
}
FECES = frozenset(
    pair
    for pair, (site, host, _inc, dec) in COMPARISONS.items()
    if site == "Feces" and host == HUMAN and dec
)
PAIRED = frozenset(
    pair for pair, (_site, host, _inc, dec) in COMPARISONS.items() if host == HUMAN and dec
)


def taxon_rank(taxon: str) -> str:
    return UNMATCHED[1] if taxon == UNMATCHED[0] else MATRIX[taxon][0]


def expected_counts(taxa: tuple[str, ...]) -> tuple[int, ...]:
    """Sum the retained counts of distinct taxa by hand, independently of the module."""
    total = [0] * len(TRAITS)
    for taxon in sorted(set(taxa)):
        if taxon in MATRIX:
            total = [first + second for first, second in zip(total, MATRIX[taxon][1], strict=True)]
    return tuple(total)


def _write(path: Path, header: list[str], rows: list[list[object]]) -> None:
    lines = ["\t".join(header), *("\t".join(str(value) for value in row) for row in rows)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_matrix(path: Path, matrix: dict[str, tuple[str, tuple[int, ...], int]]) -> None:
    _write(
        path,
        ["taxon_id", "taxon_name", "taxonomic_rank", *TRAITS, MEDIA],
        [
            [taxon, f"name of {taxon}", rank, *counts, media]
            for taxon, (rank, counts, media) in matrix.items()
        ],
    )


def write_reported(path: Path, ranks: dict[str, str] | None = None) -> None:
    """One row per reported taxon; one taxon is reported twice in the same list."""
    rows: list[list[object]] = []
    for (study, experiment), (_site, _host, increased, decreased) in COMPARISONS.items():
        for direction, taxa in (("increased", increased), ("decreased", decreased)):
            for taxon in taxa:
                rank = (ranks or {}).get(taxon, taxon_rank(taxon))
                rows.append(
                    [
                        study,
                        experiment,
                        f"{study}-{experiment}-{direction}",
                        direction,
                        taxon,
                        f"name of {taxon}",
                        rank,
                    ]
                )
    duplicate = list(rows[0])
    duplicate[2] = f"{duplicate[2]}-second-signature"
    rows.append(duplicate)
    _write(
        path,
        [
            "study_id",
            "experiment_id",
            "signature_id",
            "direction",
            "taxon_id",
            "taxon_name",
            "taxonomic_rank",
        ],
        rows,
    )


def write_experiments(path: Path, sites: dict[tuple[str, str], str] | None = None) -> None:
    _write(
        path,
        ["study_id", "experiment_id", "condition", "body_site", "host_species"],
        [
            [
                study,
                experiment,
                CONDITIONS.get(study, f"condition of {study}"),
                (sites or {}).get((study, experiment), site),
                host,
            ]
            for (study, experiment), (site, host, _inc, _dec) in COMPARISONS.items()
        ],
    )


def write_profiles(path: Path) -> None:
    rows: list[list[object]] = []
    for (study, experiment), (_site, _host, increased, decreased) in COMPARISONS.items():
        for direction, taxa in (("inc", increased), ("dec", decreased)):
            if taxa:
                media = sum(MATRIX[taxon][2] for taxon in set(taxa) if taxon in MATRIX)
                rows.append([study, experiment, direction, *expected_counts(taxa), media])
    _write(path, ["study_id", "experiment_id", "inc_dec", *TRAITS, MEDIA], rows)


@dataclass
class SyntheticParent:
    """A stub of the pinned parent bundle over real files of a synthetic core."""

    root: Path
    paths: dict[str, Path]
    manifest: Path
    comparison: Path
    digest: str
    bundle: Any = None
    digests: dict[Path, str] = field(default_factory=dict)

    def rebind(self) -> None:
        """Record the current bytes of every product as the verified core's and the parent's."""
        self.digests.clear()
        self.digests.update({path: file_sha256(path) for path in self.paths.values()})
        inputs = self.bundle.record["inputs"]
        inputs.clear()
        for path in self.paths.values():
            identity = {"sha256": self.digests[path], "size_bytes": path.stat().st_size}
            inputs[f"{path.name}@sha256:{identity['sha256']}"] = identity

    def release(self) -> None:
        """Compute the released tables from the current sources with the parent's producer."""
        sources = self.bundle.sources
        result = composition_table(composition_profiles(sources), TRAITS)
        profiles, _ = load_profiles(
            self.paths["count_profiles"],
            self.paths["experiments"],
            candidate_slots(TRAITS),
            reject_missing_counts=True,
        )
        screen = {row.trait: row for row in run_screen(profiles, TRAITS).rows}
        table = result.table.copy()
        table.insert(1, "trait_label", [LABELS[trait] for trait in TRAITS])
        table["noel_status"] = [screen[trait].test_status for trait in TRAITS]
        for column, attribute in (
            ("noel_studies_up", "studies_up"),
            ("noel_studies_down", "studies_down"),
            ("noel_studies_tied", "studies_tied"),
        ):
            table[column] = [getattr(screen[trait], attribute) for trait in TRAITS]
        # The parent copies these columns from the native screen's table, which
        # stores six significant digits.
        for column, attribute in (
            ("noel_p_value", "p_value"),
            ("noel_q_by_nominal", "by_q_nominal"),
            ("noel_q_bh_nominal", "bh_q_nominal"),
        ):
            values = [getattr(screen[trait], attribute) for trait in TRAITS]
            table[column] = [
                None if value is None else float(format(value, ".6g")) for value in values
            ]
        # The reader parses the evidence with blank cells kept as empty strings.
        text = table.to_csv(sep="\t", index=False)
        self.bundle.evidence = pd.read_csv(io.StringIO(text), sep="\t", keep_default_na=False)
        self.bundle.pair_delta_z = result.pair_contrasts.copy()
        self.bundle.study_delta_z = result.study_contrasts.copy()


def synthetic_parent(root: Path) -> SyntheticParent:
    """Write a synthetic core, bind it, and compute its release."""
    core = root / "sources" / "core"
    core.mkdir(parents=True)
    paths = {name: core / filename for name, filename in PRODUCTS.items()}
    write_matrix(paths["taxa_matrix"], MATRIX)
    write_reported(paths["reported_taxa"])
    write_experiments(paths["experiments"])
    write_profiles(paths["count_profiles"])
    records: dict[str, Path] = {"core": core / "run.json"}
    for name in ("comparison", "noel", "jed", "ilyas"):
        directory = root / "sources" / name
        directory.mkdir()
        records[name] = directory / "run.json"
    for path in records.values():
        path.write_text("{}\n", encoding="utf-8")
    records["comparison"].write_text(
        json.dumps(
            {
                "manifest_path": str(records["comparison"]),
                "core_manifest_path": str(records["core"]),
                **{
                    f"{name}_manifest_path": str(records[name]) for name in ("noel", "jed", "ilyas")
                },
            }
        ),
        encoding="utf-8",
    )
    parent_root = root / "parent"
    parent_root.mkdir()
    record: dict[str, Any] = {
        "version": "three-test-per-trait-v1",
        "run_id": "parent-fixture",
        "code_commit": "a" * 40,
        "code_dirty": False,
        "core_run_id": "core-fixture",
        "comparison_run_id": "comparison-fixture",
        "source_run_ids": {name: f"{name}-fixture" for name in ("noel", "jed", "ilyas")},
        "source_commits": dict.fromkeys(records, "b" * 40),
        "strain_rollup": "phenotype",
        "scope_role": "primary",
        "contrast_population": "disease_vs_healthy_tier1_2_subject_controls",
        "direction_basis": "disease_vs_comparison",
        "family_size": len(TRAITS),
        "retained_traits": list(TRAITS),
        "inputs": {},
    }
    manifest = parent_root / "three_test_run.json"
    manifest.write_text(json.dumps(record), encoding="utf-8")
    parent = SyntheticParent(
        root=root,
        paths=paths,
        manifest=manifest,
        comparison=records["comparison"],
        digest=file_sha256(manifest),
    )
    sources = SimpleNamespace(
        core=SimpleNamespace(
            manifest_path=str(records["core"]),
            definition=SimpleNamespace(products=[]),
            artifacts=[],
        ),
        comparison=SimpleNamespace(manifest_path=str(records["comparison"])),
        arms={
            name: SimpleNamespace(manifest_path=str(records[name]))
            for name in ("noel", "jed", "ilyas")
        },
        features={"count_profiles": TRAITS},
        product=lambda name: paths[name],
        expected_digest=lambda path: parent.digests.get(path),
    )
    snapshot_paths = [manifest, *records.values()]
    parent.bundle = SimpleNamespace(
        manifest=manifest,
        root=parent_root,
        record=record,
        sources=sources,
        evidence=None,
        pair_delta_z=None,
        study_delta_z=None,
        snapshots={
            path: {"sha256": file_sha256(path), "size_bytes": path.stat().st_size}
            for path in snapshot_paths
        },
        resolved_targets={},
    )
    parent.rebind()
    parent.release()
    return parent
