"""Summarize #263 nominal and bootstrap NPZ records as TSV and JSON, 2026-12-09.

All replicates count toward call/rank frequencies. Quantiles of q and of ranks
condition on a test or a published rank being available, respectively.
"""

import csv
import fcntl
import gzip
import io
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory, mkdtemp

import numpy as np
from bootstrap263_full_summary import METHODS, PROBABILITIES, conditional_quantiles, summarize_full
from scipy.stats import spearmanr


def _load(path, n_profiles, n_traits, focal, index):
    n_focal = int(focal.sum())
    shapes = {
        "q": (2, n_profiles, n_focal),
        "cell_call": (2, n_profiles, n_focal),
        "rank": (2, n_traits),
        "hits": (2, n_traits),
        "family": (2,),
        "calls": (2,),
    }
    with np.load(path, allow_pickle=False) as archive:
        data = {k: archive[k] for k in shapes}
        if archive["replicate"].item() != index:
            raise ValueError(f"{path}: stored replicate differs from its file index")
        data["replicate"] = index
        data["seed"] = archive["seed"].item()
        data["protocol"] = archive["protocol"].item()
        data["full_sha256"] = archive["full_sha256"].item()
        if index >= 0:
            data["distinct_taxa"] = archive["distinct_taxa"].item()
    for key, shape in shapes.items():
        if data[key].shape != shape:
            raise ValueError(f"{path}: {key} has shape {data[key].shape}, expected {shape}")
    q, called = data["q"], data["cell_call"]
    if q.dtype.kind != "f" or np.any(np.isinf(q)) or np.any((q < 0) | (q > 1)):
        raise ValueError(f"{path}: q must be a probability or NaN")
    if called.dtype.kind != "b" or np.any(called & ~(q <= 0.001)):
        raise ValueError(f"{path}: each positive call needs a tested q <= 0.001")
    for key in ("rank", "hits", "family", "calls"):
        if data[key].dtype.kind not in "iu" or np.any(data[key] < 0):
            raise ValueError(f"{path}: {key} must contain nonnegative integers")
    hits, rank = data["hits"], data["rank"]
    if not np.array_equal(hits[:, focal], called.sum(axis=1)):
        raise ValueError(f"{path}: focal trait hit counts differ from the profile calls")
    if not np.array_equal(hits.sum(axis=1), data["calls"]):
        raise ValueError(f"{path}: trait hit counts differ from all calls")
    if np.any(hits > n_profiles) or np.any(data["calls"] > data["family"]):
        raise ValueError(f"{path}: more hits than available tests")
    if np.any(np.isfinite(q).sum(axis=(1, 2)) > data["family"]):
        raise ValueError(f"{path}: focal tested cells exceed the complete family")
    if not np.array_equal(rank > 0, hits >= 2):
        raise ValueError(f"{path}: ranked traits must have at least two profile hits")
    for values in rank:
        positive = np.sort(values[values > 0])
        if not np.array_equal(positive, np.arange(1, len(positive) + 1)):
            raise ValueError(f"{path}: ranks must be contiguous and unique")
    return data


def _number(value):
    return float(value) if np.isfinite(value) else None


def _spread(values):
    if not len(values):
        return dict.fromkeys(("p05", "median", "p95"))
    return dict(
        zip(("p05", "median", "p95"), map(float, np.quantile(values, PROBABILITIES)), strict=True)
    )


def _cells(path, profiles, trait_ids, nominal, q, called):
    valid = np.isfinite(q)
    eligible, n_calls = valid.sum(axis=0), called.sum(axis=0)
    percentiles = conditional_quantiles(q)
    zero_count = (q == 0).sum(axis=0)
    reps = len(q)
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped,
        io.TextIOWrapper(zipped, encoding="utf-8", newline="") as stream,
    ):
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "method",
                "study_id",
                "experiment_id",
                "direction",
                "trait",
                "nominal_q",
                "nominal_call",
                "replicates",
                "tested_replicates",
                "called_replicates",
                "call_fraction_all",
                "call_fraction_when_tested",
                "q_p05_when_tested",
                "q_median_when_tested",
                "q_p95_when_tested",
                "numeric_zero_q_replicates",
            )
        )
        for m, method in enumerate(METHODS):
            for i, profile in enumerate(profiles):
                for j, trait in enumerate(trait_ids):
                    count = int(eligible[m, i, j])
                    hits = int(n_calls[m, i, j])
                    writer.writerow(
                        (
                            method,
                            *profile,
                            trait,
                            _number(nominal["q"][m, i, j]),
                            int(nominal["cell_call"][m, i, j]),
                            reps,
                            count,
                            hits,
                            hits / reps,
                            hits / count if count else None,
                            *map(_number, percentiles[:, m, i, j]),
                            zero_count[m, i, j],
                        )
                    )


def _traits(path, traits, nominal, records):
    ranks = np.stack([r["rank"] for r in records])
    hits = np.stack([r["hits"] for r in records])
    n_ranked = (ranks > 0).sum(axis=0)
    rank_quantiles = conditional_quantiles(np.where(ranks > 0, ranks, np.nan))
    hit_quantiles = conditional_quantiles(hits)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "method",
                "trait",
                "nominal_rank",
                "nominal_profile_hits",
                "replicates",
                "ranked_replicates",
                "ranked_fraction_all",
                "rank_p05_when_ranked",
                "rank_median_when_ranked",
                "rank_p95_when_ranked",
                "profile_hits_p05",
                "profile_hits_median",
                "profile_hits_p95",
            )
        )
        for m, method in enumerate(METHODS):
            for j, trait in enumerate(traits):
                writer.writerow(
                    (
                        method,
                        trait,
                        nominal["rank"][m, j] or None,
                        nominal["hits"][m, j],
                        len(records),
                        n_ranked[m, j],
                        n_ranked[m, j] / len(records),
                        *map(_number, rank_quantiles[:, m, j]),
                        *map(float, hit_quantiles[:, m, j]),
                    )
                )


def _replicates(path, nominal, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "method",
                "replicate",
                "distinct_taxa_drawn",
                "family_tests",
                "called_profile_trait_cells",
                "ranked_traits",
                "shared_ranked_traits_with_nominal",
                "rank_spearman_shared_with_nominal",
                "shared_top10_traits_with_nominal",
                "focal_tested_cells",
                "focal_called_cells",
                "nominal_focal_calls_retained",
            )
        )
        for i, record in enumerate(records):
            for m, method in enumerate(METHODS):
                old, new = nominal["rank"][m], record["rank"][m]
                shared = (old > 0) & (new > 0)
                corr = (
                    spearmanr(old[shared], new[shared]).statistic if shared.sum() >= 2 else np.nan
                )
                writer.writerow(
                    (
                        method,
                        i,
                        record["distinct_taxa"],
                        record["family"][m],
                        record["calls"][m],
                        (new > 0).sum(),
                        shared.sum(),
                        _number(corr),
                        (shared & (old <= 10) & (new <= 10)).sum(),
                        np.isfinite(record["q"][m]).sum(),
                        record["cell_call"][m].sum(),
                        (nominal["cell_call"][m] & record["cell_call"][m]).sum(),
                    )
                )


def _cross_procedure(path, nominal, records):
    def compare(ranks):
        assertion, taxon = ranks
        shared = (assertion > 0) & (taxon > 0)
        n_assertion, n_shared = int(np.count_nonzero(assertion)), int(shared.sum())
        correlation = (
            spearmanr(assertion[shared], taxon[shared]).statistic if n_shared >= 2 else np.nan
        )
        return {
            "assertion_ranked": n_assertion,
            "taxon_ranked": int(np.count_nonzero(taxon)),
            "shared_ranked": n_shared,
            "fraction_assertion_ranking_retained": n_shared / n_assertion if n_assertion else None,
            "spearman_between_procedures_on_shared_ranks": _number(correlation),
            "shared_top_ten": int((shared & (assertion <= 10) & (taxon <= 10)).sum()),
        }

    baseline = compare(nominal["rank"])
    comparisons = [compare(r["rank"]) for r in records]
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=["replicate", *baseline], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow({"replicate": "nominal", **baseline})
        writer.writerows({"replicate": i, **row} for i, row in enumerate(comparisons))
    return {
        "nominal": baseline,
        "bootstrap": {
            key: _spread([row[key] for row in comparisons if row[key] is not None])
            for key in baseline
        },
    }


FULL_ALIAS = Path("summary/full-summary")
GENERATION_PREFIX = ".bootstrap263-generation-"


def _check_destinations(out):
    alias = out / "full-summary"
    if (alias.exists() or alias.is_symlink()) and not (
        alias.is_symlink() and alias.readlink() == FULL_ALIAS
    ):
        raise ValueError(f"Preserving existing {alias}; use a fresh checkpoint directory")
    current = out / "summary"
    if current.is_symlink():
        target = current.readlink()
        if (
            len(target.parts) == 2
            and target.parts[0].startswith(GENERATION_PREFIX)
            and target.name == "export"
            and (current.is_dir() or not current.exists())
        ):
            return
    elif not current.exists():
        return
    raise ValueError(f"Preserving existing {current}; use a fresh checkpoint directory")


def _publish_summary(out, stage):
    # Keep complete generations for readers that pinned the previous export.
    # Only the summary pointer changes; full-summary always resolves through it.
    # Serialize the small pointer update so a failed first publisher cannot
    # remove the alias installed for a concurrent successful publisher.
    lock = os.open(out, os.O_RDONLY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        _check_destinations(out)
        alias = out / "full-summary"
        current = out / "summary"
        generation = Path(mkdtemp(dir=out, prefix=GENERATION_PREFIX))
        target = Path(generation.name) / "export"
        pointer = stage.parent / "next"
        created_alias = False
        try:
            pointer.symlink_to(target, target_is_directory=True)
            stage.rename(generation / "export")
            if not alias.is_symlink():
                alias.symlink_to(FULL_ALIAS, target_is_directory=True)
                created_alias = True
            pointer.replace(current)
            os.fsync(lock)
        finally:
            if not current.is_symlink() or current.readlink() != target:
                if created_alias:
                    alias.unlink()
                if (generation / "export").exists():
                    (generation / "export").rename(stage)
                generation.rmdir()
    finally:
        os.close(lock)


def summarize(
    out: Path,
    profiles: list[tuple[str, str, str]],
    traits: list[str],
    focal: np.ndarray,
    reps: int,
    *,
    write_supplement=None,
    reference_taxa=None,
    method_file=None,
    input_binding=None,
) -> None:
    if reps < 1 or not profiles or not traits or len(set(profiles)) != len(profiles):
        raise ValueError("Positive replicate count and unique profile keys are required")
    if any(len(p) != 3 or not all(p) or p[2] not in {"inc", "dec"} for p in profiles):
        raise ValueError("Invalid profile identifier")
    if len(set(traits)) != len(traits) or not all(traits):
        raise ValueError("Trait identifiers must be nonempty and unique")
    if focal.shape != (len(traits),) or focal.dtype.kind != "b" or not focal.any():
        raise ValueError("focal must be a nonempty trait selection expressed as a boolean mask")
    _check_destinations(out)
    dims = (len(profiles), len(traits), focal)
    nominal = _load(out / "nominal.npz", *dims, index=-1)
    records = [_load(out / f"rep-{i:04d}.npz", *dims, index=i) for i in range(reps)]
    if any((r["protocol"], r["seed"]) != (nominal["protocol"], nominal["seed"]) for r in records):
        raise ValueError("Checkpoints have inconsistent bootstrap protocols or seeds")
    q = np.stack([r["q"] for r in records])
    called = np.stack([r["cell_call"] for r in records])
    focal_traits = [t for t, keep in zip(traits, focal, strict=True) if keep]
    report = {
        "protocol": nominal["protocol"],
        "seed": nominal["seed"],
        "replicates": reps,
        "focal_traits": focal_traits,
        "arms": {},
    }
    if method_file is not None:
        report["cohort"] = {
            "studies": len({s for s, _, _ in profiles}),
            "paired_experiments": len({(s, e) for s, e, _ in profiles}),
            "directional_profiles": len(profiles),
            "tested_traits": len(traits),
            "reference_taxa": reference_taxa,
            "methods": method_file,
            "input_binding": input_binding,
        }
    report["definitions"] = {
        "cell_call": "BH q <= 0.001 and enrichment fold >= 1.5",
        "q_percentiles": "Computed over draws with a defined test for that cell.",
        "call_retention": "Fraction of all draws in which an original profile-trait call recurs.",
        "rank_eligibility": "At least two called profiles.",
        "cell_archive": "full-summary/profile_trait_q.npz",
    }
    for m, method in enumerate(METHODS):
        mask = nominal["cell_call"][m]
        fraction = called[:, m].mean(axis=0)
        n_mask = int(mask.sum())
        report["arms"][method] = {
            "nominal_family": int(nominal["family"][m]),
            "nominal_profile_trait_calls": int(nominal["calls"][m]),
            "nominal_ranked_traits": int((nominal["rank"][m] > 0).sum()),
            "bootstrap_family": _spread([r["family"][m] for r in records]),
            "bootstrap_profile_trait_calls": _spread([r["calls"][m] for r in records]),
            "bootstrap_ranked_traits": _spread([(r["rank"][m] > 0).sum() for r in records]),
            "nominal_focal_calls": n_mask,
            "retention_fraction_across_nominal_focal_calls": _spread(fraction[mask]),
            "mean_retention_across_nominal_focal_calls": float(fraction[mask].mean())
            if n_mask
            else None,
            "nominal_focal_calls_retained_every_replicate": int((fraction[mask] == 1).sum()),
            "nominal_focal_calls_lost_every_replicate": int((fraction[mask] == 0).sum()),
        }
    with TemporaryDirectory(dir=out, prefix=".bootstrap263-build-") as stage:
        staging = Path(stage) / "export"
        staging.mkdir()
        _cells(staging / "profile_trait_q.tsv.gz", profiles, focal_traits, nominal, q, called)
        _traits(staging / "trait_ranks.tsv", traits, nominal, records)
        _replicates(staging / "replicates.tsv", nominal, records)
        report["cross_procedure"] = _cross_procedure(
            staging / "cross_procedure.tsv", nominal, records
        )
        report["full_family_q"] = summarize_full(
            out, staging, profiles, traits, focal, nominal, records
        )
        if write_supplement is not None:
            report["cohort_results"] = write_supplement(staging, traits, nominal, records)
        (staging / "summary.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        _publish_summary(out, staging)
