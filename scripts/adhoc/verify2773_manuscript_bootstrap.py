"""Verify the nominal 548-study manuscript fit for #2773 (2026-12-09).

Inputs are the Tier 1+2 phenotype core steps, native enrichment exports and
the paired bootstrap's nominal estimates. Output is a JSON-serializable receipt
comparing all eligible adjusted p-values, calls, and ranked traits in each arm.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from bootstrap2773_inputs import PROTOCOL, SEED
from scipy.stats import false_discovery_control, hypergeom

KEY = ["study_id", "experiment_id", "inc_dec"]
COUNTS = "count_profiles/derived/study_trait_profiles_wide.tsv"
ALL_RESULTS = "trait_enrichment_all_results.tsv"
RANKED = "trait_enrichment_traits_overall_ranked.tsv"
SHA256 = {
    # Public release artifact fingerprints.
    # pragma: allowlist nextline secret
    COUNTS: "35cf3754bad880cd25d72fa5ffa4b50376050781e0bb92de93a553804dc09e24",
    # pragma: allowlist nextline secret
    ALL_RESULTS: "54d8a59d4c0113fc8020387a4de1dd240b7b55a4621a58c281e7550cfb621808",
    # pragma: allowlist nextline secret
    RANKED: "f3e0a4e531e77faf53ba82635f88e6fba824139bf64a59454bcc6b04756e0cdb",
}


def _read(root, name, columns):
    with (Path(root) / name).open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != SHA256[name]:
            raise ValueError(f"Input differs from the deposited Tier 1+2 phenotype run: {name}")
        source.seek(0)
        converters = {"fdr_q": float} if "fdr_q" in columns else None
        return pd.read_csv(source, sep="\t", comment="#", usecols=columns, converters=converters)


def _receipt(q, expected_q, called, expected_called, ranks, expected_ranks):
    np.testing.assert_array_equal(np.isfinite(q), np.isfinite(expected_q))
    valid = np.isfinite(expected_q)
    np.testing.assert_allclose(q[valid], expected_q[valid], rtol=2e-12, atol=0)
    np.testing.assert_array_equal(called, expected_called)
    np.testing.assert_array_equal(ranks, expected_ranks)
    return {
        "verified_q_values": int(valid.sum()),
        "max_absolute_q_difference": float(np.max(np.abs(q[valid] - expected_q[valid]))),
        "calls": int(expected_called.sum()),
        "profiles_with_calls": int(expected_called.any(axis=1).sum()),
        "traits_with_calls": int(expected_called.any(axis=0).sum()),
        "ranked_traits": int((expected_ranks > 0).sum()),
    }


def _assertion_reference(steps, index, traits):
    frame = _read(steps, COUNTS, KEY + traits).set_index(KEY)
    if len(frame) != len(index) or not frame.index.is_unique:
        raise ValueError("Native assertion profile inventory differs from the manuscript cohort")
    counts = frame.loc[index, traits].to_numpy(dtype=np.int64)
    rows, cols = np.nonzero(counts)
    profile_draws = counts.sum(axis=1)[rows]
    background = counts.sum(axis=0)[cols]
    population = int(counts.sum())
    observed = counts[rows, cols]
    p = hypergeom.sf(observed - 1, population, background, profile_draws)
    adjusted = false_discovery_control(p, method="bh")
    fold = observed / (profile_draws * (background / population))
    selected = (adjusted <= 0.001) & (fold >= 1.5)
    expected_q = np.full(counts.shape, np.nan)
    expected_q[rows, cols] = adjusted
    calls = np.zeros(counts.shape, dtype=bool)
    calls[rows, cols] = selected

    positives = pd.DataFrame({"trait": cols, "q": adjusted, "fold": fold})
    summary = (
        positives.loc[selected]
        .groupby("trait")
        .agg(hits=("q", "size"), best_q=("q", "min"), max_fold=("fold", "max"))
    )
    summary["prevalence"] = summary.hits / positives["trait"].value_counts()
    summary["trait_id"] = [traits[j] for j in summary.index]
    ranked = summary.loc[summary.hits >= 2].sort_values(
        ["prevalence", "best_q", "max_fold", "trait_id"],
        ascending=[False, True, False, True],
    )
    ranks = np.zeros(len(traits), dtype=int)
    ranks[ranked.index.to_numpy(dtype=int)] = np.arange(1, len(ranked) + 1)
    return expected_q, calls, ranks


def _taxon_reference(arm_dir, index, traits):
    columns = [*KEY, "trait", "fdr_q", "is_significant"]
    frame = _read(arm_dir, ALL_RESULTS, columns)
    trait_index = pd.Index(traits)
    rows = index.get_indexer(pd.MultiIndex.from_frame(frame[KEY]))
    cols = trait_index.get_indexer(frame["trait"])
    if (rows < 0).any() or (cols < 0).any():
        raise ValueError("Native ORA contains profile or trait keys outside the supplied axes")
    if len(frame) != 639540 or np.unique(rows * len(traits) + cols).size != len(frame):
        raise ValueError("Incomplete or duplicated native ORA profile-trait inventory")
    shape = (len(index), len(traits))
    expected_q = np.full(shape, np.nan)
    expected_q[rows, cols] = frame["fdr_q"].to_numpy()
    calls = np.zeros(shape, dtype=bool)
    calls[rows, cols] = frame["is_significant"].to_numpy(dtype=bool)
    ranked = _read(arm_dir, RANKED, ["trait", "rank"]).set_index("trait")
    if not ranked.index.is_unique or not ranked.index.isin(traits).all():
        raise ValueError("Unexpected native ranked trait")
    ranks = ranked["rank"].reindex(traits, fill_value=0).to_numpy(dtype=int)
    return expected_q, calls, ranks


def verify_nominal(steps, arm_dir, profiles, traits, q, called, ranks):
    """Return a receipt after checking both complete fits against release-based references."""
    traits = list(traits)
    index = pd.MultiIndex.from_tuples(profiles, names=KEY)
    if len(index) != 1870 or not index.is_unique or len(set(traits)) != 342:
        raise ValueError("Expected 1,870 distinct direction profiles and 342 distinct traits")
    if index.get_level_values("study_id").nunique() != 548:
        raise ValueError("Expected the 548-study manuscript cohort")
    report = {}
    for i, (name, reference, source) in enumerate(
        (("assertion", _assertion_reference, steps), ("taxon", _taxon_reference, arm_dir))
    ):
        expected_q, expected_calls, expected_ranks = reference(source, index, traits)
        report[name] = _receipt(
            q[i], expected_q, called[i], expected_calls, ranks[i], expected_ranks
        )
    taxon = report["taxon"]
    if (
        taxon["calls"],
        taxon["profiles_with_calls"],
        taxon["traits_with_calls"],
        taxon["ranked_traits"],
    ) != (37324, 945, 327, 318):
        raise ValueError(f"Manuscript ORA totals differ from the release: {taxon}")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", type=Path, help="Tier 1+2 phenotype core steps directory")
    parser.add_argument("arm_dir", type=Path, help="Tier 1+2 native enrichment output directory")
    parser.add_argument("output", type=Path, help="Completed bootstrap output directory")
    args = parser.parse_args()
    generation = (args.output / "summary").resolve()
    full = generation / "full-summary"
    if not full.is_dir():  # Historical flat exports keep this next to summary/.
        full = args.output / "full-summary"
    archive = (full / "profile_trait_q.npz").resolve(strict=True)
    with np.load(archive) as summary, np.load(args.output / "nominal.npz") as nominal:
        np.testing.assert_array_equal(summary["method"], ["assertion", "taxon"])
        for key in ("protocol", "seed"):
            np.testing.assert_array_equal(summary[key], nominal[key])
        np.testing.assert_array_equal(summary["protocol"], PROTOCOL)
        np.testing.assert_array_equal(summary["seed"], SEED)
        traits = summary["trait"].tolist()
        rows = pd.read_csv(generation / "trait_ranks.tsv", sep="\t")
        if len(rows) != 2 * len(traits):
            raise ValueError("Published nominal ranks have an incomplete coordinate inventory")
        rank_table = rows.pivot(index="method", columns="trait", values="nominal_rank")
        if set(rank_table.index) != {"assertion", "taxon"} or set(rank_table.columns) != set(
            traits
        ):
            raise ValueError("Published nominal ranks have different method or trait coordinates")
        published_ranks = rank_table.loc[["assertion", "taxon"], traits].fillna(0).to_numpy()
        np.testing.assert_array_equal(published_ranks, nominal["rank"])
        receipt = verify_nominal(
            args.steps,
            args.arm_dir,
            [tuple(row) for row in summary["profile"].tolist()],
            summary["trait"].tolist(),
            summary["nominal_q"],
            summary["nominal_call"],
            nominal["rank"],
        )
    print(json.dumps(receipt, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
