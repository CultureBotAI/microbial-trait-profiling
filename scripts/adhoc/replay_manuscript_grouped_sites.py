"""Replay manuscript Figures 2A and S3, issue #2860, 2026-12-12.

Inputs are a pinned MTP source checkout and the archived four-file 548-study arm.
Write the displayed edges, selected pairs, grouped cells, row ordering and receipt
in a fresh directory. Run each revision in a separate Python process.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from git import Repo

SOURCE_REVISIONS = {
    "4a3c6d0c9a00e38d14fd4c04130a8a225f3b7a7e": "manuscript",
    "5e35719d46428ec90a2521f961c593fa9a7a1bc8": "main",
    "deab0d02a0b213a7440277daae5a8ab515795d47": "corrected",
}
SOURCE_HASHES = {
    "paired_metadata.tsv": "4959cf1ff991db1fc7db31fe98486602279cb2df9820a8836dccf5fcb8b42317",
    "profile_metadata.tsv": "78288ca937a231ae367f409f204ce47697b43b7e76537746ef8cc1cee2f8dab4",
    "study_trait_profiles_wide.tsv": (
        "35cf3754bad880cd25d72fa5ffa4b50376050781e0bb92de93a553804dc09e24"
    ),
    "taxa_trait_matrix_columns.tsv": (
        "db8cdc96a95a758d4685807a7eedc9967c468299d83c85c02e5102eb81774cae"
    ),
}
EFFECT = "increased_minus_decreased_positive_fraction"
PAIR = ["condition", "body_site_group", "focus_direction"]
EDGE = [*PAIR, "trait_id"]
CELL = ["condition_body_site_pair", "trait_id"]
EDGE_VALUES = [
    "trait_label",
    "trait_rank",
    "trait_color",
    "study_count",
    "focus_profile_count",
    "focus_enriched_profile_count",
    "focus_enriched_study_count",
    "focus_enriched_mean_guild_z",
    "rank_score",
    "shared_pattern_rank",
    "line_style",
]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cohort_inputs(cohort: Path) -> dict[str, Path]:
    """Find the four pinned files in a staged directory or the archived Jed arm."""
    paths = {name: cohort / name for name in SOURCE_HASHES}
    if not all(path.is_file() for path in paths.values()):
        for name in SOURCE_HASHES:
            folder = "profile_heatmap" if name.endswith("_metadata.tsv") else "inputs"
            paths[name] = cohort / folder / name
    if {name: digest(path) for name, path in paths.items()} != SOURCE_HASHES:
        raise ValueError("Input files differ from the archived 548-study phenotype arm")
    return paths


def panel_counts(tables: dict[str, pd.DataFrame]) -> dict[str, int]:
    cells = tables["figS3_cells.tsv"]
    leaves = tables["figS3_leaves.tsv"]
    return {
        "fig2a_display_edges": len(tables["fig2a_display_edges.tsv"]),
        "fig2a_selected_directional_pairs": len(tables["fig2a_selected_pairs.tsv"]),
        "figS3_candidate_cells": len(cells),
        "figS3_finite_fisher_p": int(np.isfinite(cells.fisher_p_value).sum()),
        "figS3_colored": int(cells.displayed_in_heatmap.sum()),
        "figS3_selected_after_bh": int(cells.selected_after_bh.sum()),
        "figS3_rows": len(leaves),
        "figS3_clustered": int(leaves.included_in_clustering.sum()),
    }


def run(producer: Path, cohort: Path, output: Path) -> None:
    repository = Repo(producer)
    revision = repository.head.commit.hexsha
    if revision not in SOURCE_REVISIONS:
        raise ValueError(f"Unexpected producer revision {revision}")
    if repository.git.status("--porcelain", "--", "scripts", "src", "methods"):
        raise ValueError("The producer checkout contains uncommitted code or method changes")
    inputs = cohort_inputs(cohort)

    sys.path[:0] = [str(producer / "scripts"), str(producer / "src")]
    sankey = importlib.import_module("create_six_shared_trait_sankeys")
    heatmap = importlib.import_module("create_six_shared_trait_cytoscape_heatmaps")
    metadata = sankey.load_profile_metadata(inputs["profile_metadata.tsv"])
    paired = pd.read_csv(inputs["paired_metadata.tsv"], sep="\t")
    pair_ids = paired.set_index("experiment_id")
    if not pair_ids.index.is_unique:
        raise ValueError("The paired metadata repeats an experiment")
    ids = metadata.pivot(index="experiment_id", columns="inc_dec", values="profile_id")
    intended = pair_ids[["increased_profile_ids", "decreased_profile_ids"]]
    intended = intended.rename(
        columns={"increased_profile_ids": "inc", "decreased_profile_ids": "dec"}
    )
    pd.testing.assert_frame_equal(
        ids.sort_index(), intended.loc[ids.sort_index().index, ids.columns], check_names=False
    )
    counts = (metadata.study_id.nunique(), len(pair_ids), len(metadata), len(ids))
    if counts != (548, 935, 1870, 935):
        raise ValueError(f"Unexpected cohort counts {counts}")
    raw = sankey.load_raw_trait_counts(
        sankey.SHARED_TRAITS, metadata, inputs["study_trait_profiles_wide.tsv"]
    )
    zscores = sankey.build_zscore_matrix(raw, metadata)
    edges, display, _, _ = sankey.build_trait_direction_tables(metadata, zscores)
    # Apply the exact selection routine used twice by write_bidirectional_high_support_outputs.
    selected_frames, pair_frames = [], []
    for direction in sankey.DIRECTION_LABELS.values():
        selected, pairs = sankey.select_shared_high_support_display_edges(
            display.loc[display.focus_direction == direction]
        )
        selected_frames.append(selected)
        pair_frames.append(pairs.assign(focus_direction=direction))
    selected_edges = pd.concat(selected_frames, ignore_index=True)
    selected_edges["line_style"] = selected_edges.focus_direction.map(
        {"increased": "solid", "decreased": "dashed"}
    )
    selected_pairs = pd.concat(pair_frames, ignore_index=True)
    trait_order = (
        edges[["trait_rank", "trait_id", "trait_label"]].drop_duplicates().sort_values("trait_rank")
    )
    grouped = next(mode for mode in heatmap.CONTRAST_MODES if mode.key == "grouped")
    # The native generator reads these full edge TSVs back from disk before testing.
    cells = heatmap.prepare_contrast_cells(
        edges.loc[edges.focus_direction == "increased"],
        edges.loc[edges.focus_direction == "decreased"],
        grouped,
        trait_order,
    )
    ranks = heatmap.select_contrast_rows(cells)
    matrix = heatmap.cell_matrix(cells, ranks, trait_order, value_column=EFFECT)
    clustering = heatmap.build_spearman_clustering(
        matrix, cells, view_key="grouped_direction_contrast", view_label=grouped.label
    )
    leaves = clustering.tree_leaves
    tables = {
        "fig2a_display_edges.tsv": selected_edges[EDGE + EDGE_VALUES],
        "fig2a_selected_pairs.tsv": selected_pairs,
        "figS3_cells.tsv": cells,
        "figS3_leaves.tsv": leaves,
    }
    # Keep each run in a fresh directory; a receipt exists only after all tables were written.
    output.mkdir(exist_ok=False, parents=True)
    for name, frame in tables.items():
        frame.to_csv(output / name, sep="\t", index=False, na_rep="NA", float_format="%.12g")
    receipt = {
        "producer": revision,
        "scenario": SOURCE_REVISIONS[revision],
        "input_sha256": SOURCE_HASHES,
        "input_studies": counts[0],
        "input_paired_comparisons": counts[1],
        "input_directional_lists": counts[2],
        "output_sha256": {name: digest(output / name) for name in tables},
        **panel_counts(tables),
    }
    print(json.dumps(receipt, indent=2))
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("producer", type=Path)
    parser.add_argument("cohort", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.producer.resolve(), args.cohort.resolve(), args.output.resolve())
