r"""Verify PR #2636's four cluster partitions from the two Table S-4 exports, 2026-12-08.

Run from the repository root. INPUT_ROOT is the archived project root containing the
eight files in cluster_input_checksums.sha256. Use a separate rebuild directory for
the four independent comparisons. These commands assume the repository's locked
analysis and visualization dependencies and the rendering environment of the release:

    FIG=trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence
    REBUILD=.temp/pr2636-partitions
    mkdir -p "$REBUILD"
    git show "96b5f7423b9a6672b46b826bf2106f27114295e0:$FIG/cluster_definitions.tsv" \
        > "$REBUILD/original-curated-definitions.tsv"
    just anatomical-cluster-enrichment --repo-root "$INPUT_ROOT" --output-dir "$REBUILD"
    just anatomical-cluster-enrichment --repo-root "$INPUT_ROOT" --output-dir "$REBUILD" \
        --partition curated
    just anatomical-cluster-enrichment --repo-root "$INPUT_ROOT" --output-dir "$REBUILD" \
        --exclude-within-patient
    just anatomical-cluster-enrichment --repo-root "$INPUT_ROOT" --output-dir "$REBUILD" \
        --exclude-within-patient --partition curated
    uv run python scripts/adhoc/verify_2636_published_partitions.py "$FIG" "$REBUILD" \
        "$REBUILD/original-curated-definitions.tsv" > "$REBUILD/audit.json"

The JSON gives each cohort's Jaccard cluster metrics, number of tests, BH-significant
counts and minimum q. Each of the five TSVs and the PDF and PNG in every rebuilt
partition must match the corresponding deposited artifact byte for byte.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import false_discovery_control


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def require(condition: object, message: str) -> None:
    if not condition:
        raise ValueError(message)


def silhouette(distance: np.ndarray, labels: np.ndarray) -> float:
    clusters = [np.flatnonzero(labels == group) for group in np.unique(labels)]
    widths = []
    for i, row in enumerate(distance):
        (own,) = [group for group in clusters if i in group]
        others = [row[group].mean() for group in clusters if i not in group]
        if len(own) == 1:
            widths.append(0.0)
        else:
            a = row[own].sum() / (len(own) - 1)
            b = min(others)
            widths.append((b - a) / max(a, b) if max(a, b) else 0.0)
    return float(np.mean(widths))


def groups(labels: np.ndarray, traits: np.ndarray) -> set[frozenset[str]]:
    return {frozenset(traits[labels == group]) for group in np.unique(labels)}


def verify(base: Path, cut: Path, canary: Path, fixed_ref: Path, fixed: bool) -> dict[str, object]:
    table = read(base / "Table_S_anatomy_15site_three_arm.tsv")
    table["directed_trait"] = table["direction_rank"].str[0] + " " + table["trait_label"]
    # Start with the 60 per-region records, independent of the saved co-occurrence matrix.
    census = pd.crosstab(table.directed_trait, table.anatomical_region).sort_index()
    require(census.shape == (25, 15), "Expected 25 directional traits across 15 regions")
    require((census <= 1).all().all(), "A directional trait appears twice in one region")
    require(census.to_numpy().sum() == 60, "Expected 60 regional directional calls")
    matrix = pd.read_csv(
        base / "anatomy_15site_trait_cooccurrence_matrix.tsv", sep="\t", index_col=0
    )
    np.testing.assert_array_equal(matrix.loc[census.index, census.index], census @ census.T)
    traits = census.index.to_numpy()
    condensed = pdist(census.to_numpy(), metric="jaccard")
    tree = linkage(condensed, method="average")
    dist = squareform(condensed)

    defs = read(cut / "cluster_definitions.tsv")
    assignment = defs.set_index("directional_trait").loc[census.index, "cluster_id"].to_numpy()
    require(len(defs) == len(set(defs.directional_trait)) == 25, "Incomplete trait assignment")
    cluster_sizes = defs.groupby("cluster_id").size().sort_index()
    np.testing.assert_array_equal(cluster_sizes, defs.groupby("cluster_id").cluster_size.first())
    require(
        all(len({x[2:] for x in group}) == len(group) for group in groups(assignment, traits)),
        "One cluster contains opposing directions of the same trait",
    )
    metrics = read(cut / "cluster_validation_metrics.tsv")
    empirical = metrics.query('selection_method == "empirical"').set_index("k")
    realized = {}
    for height in sorted(set(tree[:, 2])):
        labels = fcluster(tree, t=height, criterion="distance")
        k = len(set(labels))
        if not 2 <= k <= 12:
            continue
        width = silhouette(dist, labels)
        clusters = groups(labels, traits)
        no_single = all(len(c) > 1 for c in clusters)
        no_contradiction = all(len({t[2:] for t in c}) == len(c) for c in clusters)
        published_cut = empirical.loc[k]
        require(
            bool(published_cut.admissible) == (no_single and no_contradiction),
            f"Admissibility mismatch for k={k}",
        )
        np.testing.assert_allclose(published_cut.mean_silhouette, width, rtol=0, atol=0.00005)
        at_exported_distance = fcluster(tree, t=published_cut.cut_distance, criterion="distance")
        require(
            groups(at_exported_distance, traits) == clusters, f"Incorrect cut distance for k={k}"
        )
        realized[k] = (width, no_single and no_contradiction, clusters)
    require(set(realized) == set(empirical.index), "Missing or extraneous horizontal cuts")
    best = max((width, k) for k, (width, valid, _) in realized.items() if valid)
    require(best[1] == 9, "The best admissible cut no longer has nine clusters")
    selected = metrics[metrics.selected]
    require(len(selected) == 1, "Expected one selected partition")
    row = selected.iloc[0]
    require(row.k == len(set(assignment)), "Reported k differs from the cluster definitions")
    if fixed:
        require(row.selection_method == "curated" and row.k == 8, "Expected the eight fixed groups")
        pd.testing.assert_frame_equal(defs, read(fixed_ref))
        require(groups(assignment, traits) != realized[8][2], "Fixed and tree k=8 groups coincide")
        require(
            pd.isna(row.cut_distance) and pd.isna(row.merge_gap), "A fixed group reports a tree cut"
        )
    else:
        require(row.selection_method == "empirical" and row.k == best[1], "Wrong empirical cut")
        require(groups(assignment, traits) == realized[best[1]][2], "Empirical groups differ")
    width = silhouette(dist, assignment)
    correlation = cophenet(tree, condensed)[0]
    np.testing.assert_allclose(width, row.mean_silhouette, atol=0.00005, rtol=0)
    np.testing.assert_allclose(correlation, row.cophenetic_r, atol=0.00005, rtol=0)
    upper = np.triu(np.ones(dist.shape, dtype=bool), k=1)
    same = assignment[:, None] == assignment
    within = (1 - dist[upper & same]).mean()
    between = (1 - dist[upper & ~same]).mean()
    np.testing.assert_allclose(within / between, row.within_between_ratio, atol=0.0005, rtol=0)
    counts = {}
    for name in ["condition", "disease_category", "anatomy"]:
        family = read(cut / f"cluster_{name}_enrichment.tsv")
        q = false_discovery_control(family.mwu_p, method="bh")
        np.testing.assert_allclose(family.bh_q, q, atol=1e-13, rtol=0)
        np.testing.assert_array_equal(family.significant_bh_005, q <= 0.05)
        require(
            (family.post_selection_descriptive == (name == "anatomy")).all(),
            f"Incorrect post-selection label in the {name} family",
        )
        counts[name] = [len(family), int((q <= 0.05).sum()), float(min(q))]
    files = sorted(p.name for p in cut.glob("cluster_*.tsv"))
    require(len(files) == 5, f"Expected five cluster TSVs under {cut}")
    figures = [f"anatomy_15site_cluster_enrichment.{ext}" for ext in ("png", "pdf")]
    for name in [*files, *figures]:
        require(
            (canary / name).read_bytes() == (cut / name).read_bytes(),
            f"Rebuild differs: {cut / name}",
        )
    return {
        "studies": int((family.n_studies + family.n_studies_out).max()),
        "pairs": int(table.groupby("anatomical_region").comparisons.first().sum()),
        "k": int(row.k),
        "cluster_sizes": cluster_sizes.tolist(),
        "silhouette": width,
        "within_between_ratio": within / between,
        "cophenetic_r": correlation,
        "tree_k8_silhouette": realized[8][0],
        "admissible_k": sorted(k for k, (_, keep, _) in realized.items() if keep),
        "family_rows_BH_hits_min_q": counts,
        "matching_canary_tsvs": files,
        "same_png_as_canary": True,
        "same_pdf_as_canary": True,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("canonical", "canary", "original_curated"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    output = {}
    for sensitivity in (False, True):
        cohort = Path("without-within-patient") if sensitivity else Path(".")
        for fixed in (False, True):
            cut = cohort / "curated-k-8" if fixed else cohort
            output[str(cut)] = verify(
                args.canonical / cohort,
                args.canonical / cut,
                args.canary / cut,
                args.original_curated,
                fixed,
            )
    print(json.dumps(output, indent=2))
