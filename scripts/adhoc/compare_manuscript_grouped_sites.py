"""Compare the three 548-study replays and the archived panel sources (#2860, 2026-12-12).

Inputs are three replay directories and the original manuscript figures directory.
Outputs record the manuscript source hashes, scenario comparisons and S3 differences.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
from replay_manuscript_grouped_sites import (
    CELL,
    EDGE,
    EDGE_VALUES,
    EFFECT,
    PAIR,
    SOURCE_HASHES,
    SOURCE_REVISIONS,
    digest,
    panel_counts,
)

S3 = "six_shared_trait_condition_body_site_direction_contrasts.tsv"
LEAVES = "six_shared_trait_signed_direction_cluster_tree_leaves.tsv"
PREFIX = "six_shared_traits_combined_shared_high_support_profile_sankey_"
COHORT_COUNTS = {
    "input_studies": 548,
    "input_paired_comparisons": 935,
    "input_directional_lists": 1870,
}
S3_COLUMNS = [
    "study_count",
    "increased_profile_count",
    "increased_positive_profile_count",
    "decreased_profile_count",
    "decreased_positive_profile_count",
    EFFECT,
    "fisher_p_value",
    "fisher_q_value",
    "passes_support",
    "displayed_in_heatmap",
    "selected_after_bh",
]
PANEL_TABLES = {
    "fig2a_display_edges.tsv": [*EDGE, *EDGE_VALUES],
    "fig2a_selected_pairs.tsv": [
        *PAIR,
        "shared_pattern_rank",
        "shared_pattern_trait_count",
        "shared_pattern_link_count",
        "shared_pattern_focus_profile_count",
        "shared_pattern_max_focus_profile_count",
        "shared_pattern_max_rank_score",
    ],
    "figS3_cells.tsv": [*CELL, *S3_COLUMNS, "view_key", "trait_label", "trait_rank"],
    "figS3_leaves.tsv": [
        "condition_body_site_pair",
        "view_key",
        "clustered_heatmap_order",
        "included_in_clustering",
    ],
}


def verify_archive(original: Path, archive: Path) -> dict[str, str]:
    two = archive / "fig2a_sankey_548_20261204"
    three = archive / "figS3_548_20261204"
    lookup = {
        "fig2a_display_edges.tsv": (two / f"{PREFIX}display_edges.tsv", EDGE),
        "fig2a_selected_pairs.tsv": (two / f"{PREFIX}selected_pairs.tsv", PAIR),
        "figS3_cells.tsv": (three / S3, CELL),
        "figS3_leaves.tsv": (three / LEAVES, ["condition_body_site_pair"]),
    }
    for name, (path, keys) in lookup.items():
        archived = pd.read_csv(path, sep="\t", low_memory=False)
        if "view_key" in archived:
            archived = archived.loc[archived.view_key == "grouped_direction_contrast"]
        replayed = pd.read_csv(original / name, sep="\t")
        actual = replayed.set_index(keys).sort_index()
        historical = archived.set_index(keys).sort_index()[actual.columns]
        pd.testing.assert_frame_equal(actual, historical, check_dtype=False, rtol=1e-10, atol=1e-15)
    return {str(path.relative_to(archive)): digest(path) for path, _ in lookup.values()}


def load_receipt(directory: Path, name: str) -> dict:
    receipt = json.loads((directory / "receipt.json").read_text())
    if SOURCE_REVISIONS.get(receipt.get("producer")) != name or receipt.get("scenario") != name:
        raise ValueError(f"Unexpected {name} revision")
    if receipt.get("input_sha256") != SOURCE_HASHES:
        raise ValueError(f"Unexpected {name} cohort input digests")
    if any(receipt.get(column) != count for column, count in COHORT_COUNTS.items()):
        raise ValueError(f"Unexpected {name} cohort counts")
    hashes = receipt.get("output_sha256")
    if not isinstance(hashes, dict) or set(hashes) != set(PANEL_TABLES):
        raise ValueError(f"Unexpected {name} panel table inventory")
    tables = {}
    for filename, required in PANEL_TABLES.items():
        if digest(directory / filename) != hashes[filename]:
            raise ValueError(f"Modified replay output {directory / filename}")
        table = pd.read_csv(directory / filename, sep="\t")
        missing = set(required).difference(table.columns)
        if missing:
            raise ValueError(f"{name} {filename} missing required columns: {sorted(missing)}")
        if "view_key" in required and not table.view_key.eq("grouped_direction_contrast").all():
            raise ValueError(f"Unexpected view in {name} {filename}")
        for flag in (
            "passes_support",
            "displayed_in_heatmap",
            "selected_after_bh",
            "included_in_clustering",
        ):
            if flag in required and table[flag].dtype != bool:
                raise ValueError(f"{name} {filename} {flag} must contain Boolean True/False values")
        tables[filename] = table
    cells = tables["figS3_cells.tsv"]
    if (cells.selected_after_bh & ~cells.displayed_in_heatmap).any():
        raise ValueError(f"{name} contains a BH-selected cell that is not displayed")
    visible_rows = set(cells.loc[cells.displayed_in_heatmap, "condition_body_site_pair"])
    leaves = tables["figS3_leaves.tsv"].condition_body_site_pair
    if not leaves.is_unique or set(leaves) != visible_rows:
        raise ValueError(f"{name} needs exactly one leaf for each row with a colored cell")
    for field, count in panel_counts(tables).items():
        if type(receipt.get(field)) is not int or receipt[field] != count:
            raise ValueError(f"{name} receipt {field} should be {count} from the panel tables")
    return receipt


def compare(original: Path, main: Path, corrected: Path, archive: Path, output: Path) -> None:
    receipts = {
        name: load_receipt(folder, name)
        for name, folder in (("manuscript", original), ("main", main), ("corrected", corrected))
    }
    archived_hashes = verify_archive(original, archive)
    for name in PANEL_TABLES:
        if digest(original / name) != digest(main / name):
            raise ValueError(f"Manuscript and pre-correction main differ for {name}")
        if name.startswith("fig2a") and digest(main / name) != digest(corrected / name):
            raise ValueError(f"Corrected Figure 2A differs for {name}")

    def cells(folder: Path) -> pd.DataFrame:
        data = pd.read_csv(folder / "figS3_cells.tsv", sep="\t").set_index(CELL)
        if not data.index.is_unique:
            raise ValueError(f"Duplicate cells in {folder}")
        return data[S3_COLUMNS].sort_index()

    before, after = cells(original), cells(corrected)
    union = before.index.union(after.index)
    changes = pd.DataFrame(index=union)
    changes["in_original"] = union.isin(before.index)
    changes["in_corrected"] = union.isin(after.index)
    audit = {}
    for column in S3_COLUMNS:
        old, new = before[column].reindex(union), after[column].reindex(union)
        changes[f"original_{column}"] = old
        changes[f"corrected_{column}"] = new
        common = before.index.intersection(after.index)
        audit[column] = int(before.loc[common, column].ne(after.loc[common, column]).sum())
    selected = after.loc[after.selected_after_bh]
    result = {
        "archived_inputs_sha256": archived_hashes,
        "replays": receipts,
        "matched_cells": len(before.index.intersection(after.index)),
        "removed_cells": len(before.index.difference(after.index)),
        "added_cells": len(after.index.difference(before.index)),
        "changed_values_among_matched_cells": audit,
        "corrected_selected": selected.reset_index().to_dict("records"),
    }
    output.mkdir(parents=True, exist_ok=False)
    changes.to_csv(
        output / "figS3_cell_comparison.tsv", sep="\t", na_rep="NA", float_format="%.12g"
    )
    (output / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("original", "main", "corrected", "archive", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    compare(args.original, args.main, args.corrected, args.archive, args.output)
