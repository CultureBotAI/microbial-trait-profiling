"""The #2506 test of oxygen co-enrichment against annotation depth, on a synthetic corpus."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mtp import guild_sankeys as gs
from mtp import oxygen_coenrichment as oc
from mtp.provenance_paths import resolve_reference
from mtp.trait_key_policy import FACULTATIVE_TRAIT_ID

OXYGEN = ["METPO:1000602", "METPO:1000604", FACULTATIVE_TRAIT_ID, "METPO:1000603", "METPO:1000607"]
OTHER = [f"METPO:99{i:05d}" for i in range(6)]
TRAITS = OXYGEN + OTHER
NAMES = {
    "METPO:1000602": "aerobic",
    "METPO:1000604": "microaerophilic",
    FACULTATIVE_TRAIT_ID: "facultatively aerobic",
    "METPO:1000603": "anaerobic",
    "METPO:1000607": "obligately anaerobic",
}


def corpus(tmp_path: Path) -> Path:
    """24 profiles (12 experiments, both directions): deep ones hit many traits, shallow ones
    few; returns the ORA table."""
    rng = np.random.default_rng(1)
    rows, experiments, matrix = [], [], []
    for i in range(12):
        study, experiment = f"s{i}", f"e{i}"
        experiments.append((study, experiment, "PD", "Feces", "Homo sapiens"))
        for direction in ("inc", "dec"):
            deep = i % 3 == 0
            hits = set(rng.choice(TRAITS, size=8 if deep else 1, replace=False))
            for trait in TRAITS:
                rows.append(
                    (
                        study,
                        experiment,
                        direction,
                        f"{study}|{experiment}|{direction}",
                        trait,
                        str(trait in hits),
                    )
                )
            counts = [5 if deep else 1 for _ in TRAITS]
            matrix.append((study, experiment, direction, 4 + i % 4, *counts, 0))
    root = tmp_path / "in"
    root.mkdir()
    ranked = root / "trait_enrichment_trait_study_pairs_ranked.tsv"
    table = pd.DataFrame(rows, columns=[*gs.ENRICHMENT_COLUMNS, gs.SIGNIFICANCE_COLUMN])
    header = (
        "# Tail: upper\n# Stat-Threshold: 0.001\n# Min-Fold: 1.5\n"
        f"# Total-Tests-Performed: {len(table)}\n# Exported-Rows: {len(table)}\n"
    )
    ranked.write_text(header + table.to_csv(sep="\t", index=False), encoding="utf-8")
    pd.DataFrame(experiments, columns=list(gs.EXPERIMENT_COLUMNS)).to_csv(
        root / gs.EXPERIMENTS_NAME, sep="\t", index=False
    )
    columns = ["study_id", "experiment_id", "inc_dec", "taxa_count", *TRAITS, "mediadive.medium:1"]
    pd.DataFrame(matrix, columns=columns).to_csv(
        root / oc.PROFILE_MATRIX_NAME, sep="\t", index=False
    )
    meta = ["column_id\tobject_id\tobject_name\ttrait_member_ids_json"]
    for trait in TRAITS:
        members = (
            ["METPO:1000605", trait, "METPO:1000612"] if trait == FACULTATIVE_TRAIT_ID else [trait]
        )
        meta.append(f"{trait}\t{trait}\t{NAMES.get(trait, trait)}\t{json.dumps(members)}")
    (root / gs.COLUMN_METADATA_NAME).write_text("\n".join(meta) + "\n", encoding="utf-8")
    return ranked


def test_depth_excludes_mediadive_and_divides_by_taxa() -> None:
    matrix = pd.DataFrame(
        {
            "study_id": ["s"],
            "experiment_id": ["e"],
            "inc_dec": ["inc"],
            "taxa_count": ["4"],
            "METPO:1": ["6"],
            "METPO:2": ["2"],
            "mediadive.medium:9": ["100"],
        }
    )
    depth = oc.annotation_depth(matrix)
    assert depth.to_dict("records") == [
        {"profile_id": "s|e|inc", "taxa_count": 4, "labels": 8, "depth": 2.0}
    ]
    with pytest.raises(ValueError, match="report no taxa"):
        oc.annotation_depth(matrix.assign(taxa_count="0"))


def test_main_writes_the_three_checks(tmp_path: Path) -> None:
    ranked = corpus(tmp_path)
    out = tmp_path / "out"
    assert (
        oc.main(
            [
                "--enrichment",
                str(ranked),
                "--output-dir",
                str(out),
                "--permutations",
                "40",
                "--code-commit",
                "c" * 40,
            ]
        )
        == 0
    )
    assert sorted(p.name for p in out.iterdir()) == sorted(oc.OUTPUT_NAMES)
    record = json.loads((out / oc.PROVENANCE_NAME).read_text(encoding="utf-8"))
    assert record["code_commit"] == "c" * 40
    assert set(record["inputs"]) == {
        "enrichment",
        "profile_matrix",
        "experiments",
        "column_metadata",
    }
    # No absolute local path; each input resolves from the declared root (#2543)
    assert str(tmp_path) not in (out / oc.PROVENANCE_NAME).read_text(encoding="utf-8")
    assert (
        resolve_reference(
            out / oc.PROVENANCE_NAME,
            record["inputs"]["enrichment"]["path"],
            path_basis=record["path_basis"],
        )
        == ranked.resolve()
    )
    assert record["null"]["draws"] == 40
    assert record["null"]["method"] == "curveball, both margins fixed"
    assert record["ora_thresholds"] == {"q": "0.001", "fold": "1.5"}
    assert set(record["observed"]) == {
        "aerobe+facultative",
        "aerobe+anaerobe",
        "facultative+anaerobe",
        "aerobe+facultative+anaerobe",
    }
    profiles = pd.read_csv(out / "profiles.tsv", sep="\t")
    assert len(profiles) == 24
    assert (
        profiles["n_groups"] == profiles[["aerobe", "facultative", "anaerobe"]].sum(axis=1)
    ).all()
    comparison = pd.read_csv(out / "null_comparison.tsv", sep="\t")
    assert (comparison["p_greater"] > 0).all()
    assert (comparison["p_greater"] <= 1).all()
    # Reproducible for a seed
    out2 = tmp_path / "out2"
    oc.main(
        [
            "--enrichment",
            str(ranked),
            "--output-dir",
            str(out2),
            "--permutations",
            "40",
            "--code-commit",
            "c" * 40,
        ]
    )
    assert (out2 / "null_comparison.tsv").read_bytes() == (out / "null_comparison.tsv").read_bytes()
    # Refuses an existing folder without --overwrite, and other files with it
    assert oc.main(["--enrichment", str(ranked), "--output-dir", str(out)]) == 2
    (out / "notes.txt").write_text("keep", encoding="utf-8")
    assert oc.main(["--enrichment", str(ranked), "--output-dir", str(out), "--overwrite"]) == 2


def test_null_keeps_each_profiles_hit_count(tmp_path: Path) -> None:
    """When every profile is enriched for every trait, the null cannot differ."""
    ranked = corpus(tmp_path)
    table = pd.read_csv(ranked, sep="\t", comment="#", dtype=str)
    table["is_significant"] = "True"
    experiments = pd.read_csv(ranked.with_name(gs.EXPERIMENTS_NAME), sep="\t", dtype=str)
    ora = gs.ora_from_frames(table, experiments)
    meta = ranked.with_name(gs.COLUMN_METADATA_NAME)
    from mtp.trait_key_policy import read_recorded_member_ids

    groups = gs.oxygen_groups(read_recorded_member_ids(meta), gs.read_term_names(meta))
    matrix = pd.read_csv(ranked.with_name(oc.PROFILE_MATRIX_NAME), sep="\t", dtype=str)
    profiles = oc.profile_table(ora, groups, oc.annotation_depth(matrix))
    observed = oc.observed_counts(profiles)
    null = oc.null_counts(ora, groups, profiles, draws=5, seed=0, burn_in=2, thin=1)
    assert (null.to_numpy() == np.array([list(observed.values())] * 5)).all()


def test_missing_matrix_row_is_an_error(tmp_path: Path) -> None:
    ranked = corpus(tmp_path)
    matrix_path = ranked.with_name(oc.PROFILE_MATRIX_NAME)
    matrix = pd.read_csv(matrix_path, sep="\t", dtype=str)
    matrix.iloc[1:].to_csv(matrix_path, sep="\t", index=False)
    with pytest.raises(ValueError, match="no row in the profile matrix"):
        oc.main(
            [
                "--enrichment",
                str(ranked),
                "--output-dir",
                str(tmp_path / "o"),
                "--permutations",
                "2",
            ]
        )


def test_constant_inputs_give_undefined_correlations() -> None:
    frame = pd.DataFrame(
        {
            "profile_id": ["a", "b"],
            "depth": [1.0, 2.0],
            "hits": [3, 3],
            "taxa_count": [1, 2],
            "aerobe": [True, False],
            "n_groups": [1, 0],
        }
    )
    _, found = oc.association(oc.ProfileTable(frame=frame, groups=("aerobe",)))
    assert np.isnan(found["spearman_hits_rho"])
    assert found["spearman_depth_rho"] == pytest.approx(-1.0)


def test_compare_and_markdown() -> None:
    null = pd.DataFrame({"a+b": [1, 2, 3, 4]})
    row = oc.compare({"a+b": 4}, null).iloc[0]
    assert row["null_mean"] == 2.5
    assert row["p_greater"] == pytest.approx(2 / 5)
    assert row["p_less"] == pytest.approx(5 / 5)
    assert oc.markdown_table(pd.DataFrame({"x": [1.234], "y": ["z"]}), ".2f").splitlines() == [
        "| x | y |",
        "|---|---|",
        "| 1.23 | z |",
    ]


def test_curveball_keeps_both_margins_and_mixes() -> None:
    """Every row keeps its number of traits and every trait its number of rows, while the
    matrix changes: the margins the null holds fixed (#2516, #2520)."""
    rng = np.random.default_rng(3)
    rows = [
        set(rng.choice(30, size=int(k), replace=False).tolist()) for k in rng.integers(1, 12, 200)
    ]
    before = [set(row) for row in rows]

    def columns(matrix: list[set[int]]) -> list[int]:
        return [sum(t in row for row in matrix) for t in range(30)]

    for _ in range(20):
        oc.curveball_sweep(rows, rng)
    assert [len(r) for r in rows] == [len(r) for r in before]
    assert columns(rows) == columns(before)
    assert sum(len(a ^ b) for a, b in zip(rows, before, strict=True)) > 0


def test_size_and_depth_table() -> None:
    frame = pd.DataFrame(
        {
            "profile_id": [f"p{i}" for i in range(12)],
            "taxa_count": list(range(1, 13)),
            "depth": [float(i % 4) for i in range(12)],
            "n_groups": [3 if i > 9 else 0 for i in range(12)],
        }
    )
    table = oc.by_size_and_depth(oc.ProfileTable(frame=frame, groups=("a", "b", "c")))
    assert int(table["profiles"].sum()) == 12
    assert int(table["all_groups"].sum()) == 2
    assert set(table["taxa_tercile"].astype(int)) == {1, 2, 3}
