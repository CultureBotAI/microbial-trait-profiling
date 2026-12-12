"""Check Figure 2A support and Figure S3 tests for the manuscript (#2860, 2026-12-12).

Read the displayed Sankey edges and signed contrast table from a 548-study
replay. Verify the group-level statistics from counts and print claim evidence.
"""

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact


def sankey_evidence(path: Path) -> None:
    edges = pd.read_csv(path, sep="\t")
    strata = ["condition", "body_site_group", "focus_direction"]
    if edges.empty or edges.duplicated([*strata, "trait_id"]).any():
        raise ValueError("Expected one displayed edge per stratum and trait")
    lists = edges[[*strata, "focus_profile_count"]].drop_duplicates()
    if lists.duplicated(strata).any():
        raise ValueError("List totals disagree between traits in one stratum")
    for label, counts in (
        (
            "Directional lists in displayed strata",
            lists.set_index("body_site_group").focus_profile_count,
        ),
        (
            "Positive-z list-trait links",
            edges.set_index("body_site_group").focus_enriched_profile_count,
        ),
    ):
        stool = counts[counts.index == "Feces"].sum()
        print(f"{label}\t{stool} fecal / {counts.sum()} total")
    print(f"Displayed edges\t{len(edges)}")


def s3_evidence(path: Path) -> None:
    all_cells = pd.read_csv(path, sep="\t")
    cells = all_cells[all_cells.view_key == "grouped_direction_contrast"].copy()
    if cells.empty or cells.duplicated(["condition", "body_site_group", "trait_id"]).any():
        raise ValueError("Expected one grouped contrast per condition, site and trait")
    counts = cells[
        [
            "increased_positive_profile_count",
            "increased_profile_count",
            "decreased_positive_profile_count",
            "decreased_profile_count",
        ]
    ].to_numpy()
    inc, inc_total, dec, dec_total = counts.T
    if not np.isfinite(counts).all() or (counts < 0).any() or (counts != np.floor(counts)).any():
        raise ValueError("Invalid profile counts")
    if (inc > inc_total).any() or (dec > dec_total).any():
        raise ValueError("Positive-z counts exceed the size of a directional list group")
    # Use the full grouped family. The producer assigns p=1 for BH to cells
    # where an empty direction makes the contrast untestable.
    tested = (inc_total > 0) & (dec_total > 0)
    p = np.full(len(cells), np.nan)
    delta = np.full(len(cells), np.nan)
    for i in np.flatnonzero(tested):
        p[i] = fisher_exact(
            [[inc[i], inc_total[i] - inc[i]], [dec[i], dec_total[i] - dec[i]]],
            alternative="two-sided",
        ).pvalue
    delta[tested] = inc[tested] / inc_total[tested] - dec[tested] / dec_total[tested]
    q = false_discovery_control(np.where(tested, p, 1.0), method="bh")
    supported = (np.maximum(inc, dec) >= 3) & (cells.study_count.to_numpy() >= 2)
    displayed = supported & tested & (np.abs(delta) > 0.01)
    selected = supported & (q <= 0.05)
    for column, values in (
        ("fisher_p_value", p),
        ("fisher_q_value", q),
        ("increased_minus_decreased_positive_fraction", delta),
    ):
        np.testing.assert_allclose(cells[column], values, rtol=1e-10, atol=1e-14, equal_nan=True)
    for column, mask in (
        ("passes_support", supported),
        ("displayed_in_heatmap", displayed),
        ("selected_after_bh", selected),
    ):
        np.testing.assert_array_equal(cells[column], mask)
    print(f"Grouped candidate cells\t{len(cells)}")
    print(f"Finite Fisher tests\t{tested.sum()}")
    print(f"Support-eligible cells\t{supported.sum()}")
    print(f"Coloured cells\t{displayed.sum()}")
    print(f"BH-selected cells\t{selected.sum()}")
    print(f"Visible outlined cells\t{(selected & displayed).sum()}")
    for row in cells.loc[displayed & selected].itertuples():
        print(
            f"{row.condition_body_site_pair} | {row.trait_label}\t"
            f"delta={row.increased_minus_decreased_positive_fraction:.6g} "
            f"q={row.fisher_q_value:.6g}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("display_edges", type=Path)
    parser.add_argument("contrasts", type=Path)
    args = parser.parse_args()
    for path in (args.display_edges, args.contrasts):
        print(f"{path.name}\tsha256={hashlib.sha256(path.read_bytes()).hexdigest()}")
    sankey_evidence(args.display_edges)
    s3_evidence(args.contrasts)


if __name__ == "__main__":
    main()
