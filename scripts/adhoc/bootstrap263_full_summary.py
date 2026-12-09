"""Summarize every #263 bootstrap profile-trait q-value, 2026-12-09.

Inputs are per-replicate full-family checkpoints and matching focal checkpoints.
Outputs include the coordinate-labelled all-cell NPZ and per-profile/trait tables.
"""

import csv
import hashlib
import io
import tempfile
from pathlib import Path

import numpy as np

METHODS = ("assertion", "taxon")
PROBABILITIES = (0.05, 0.50, 0.95)


def conditional_quantiles(values):
    """Linear quantiles over replicate axis, leaving never-observed cells missing.

    >>> data = np.array([[1.0, np.nan, np.nan], [3.0, 0.25, np.nan]])
    >>> expected = [[1.1, 0.25, np.nan], [2.0, 0.25, np.nan], [2.9, 0.25, np.nan]]
    >>> np.testing.assert_allclose(conditional_quantiles(data), expected)
    """
    shape = values.shape[1:]
    ordered = np.sort(values.reshape(len(values), -1), axis=0)
    counts = np.isfinite(ordered).sum(axis=0)
    columns = np.arange(len(counts))
    result = []
    for p in PROBABILITIES:
        position = np.maximum(counts - 1, 0) * p
        lo, hi = position.astype(int), np.ceil(position).astype(int)
        left, right = ordered[lo, columns], ordered[hi, columns]
        result.append((left + (right - left) * (position - lo)).reshape(shape))
    return np.stack(result)


def _read_full(path, shape, focal, small):
    compressed = path.read_bytes()
    if hashlib.sha256(compressed).hexdigest() != small["full_sha256"]:
        raise ValueError(f"{path}: SHA-256 differs from the matching checkpoint")
    with np.load(io.BytesIO(compressed), allow_pickle=False) as record:
        if any(record[k].item() != small[k] for k in ("protocol", "seed", "replicate")):
            raise ValueError(f"{path}: bootstrap identity mismatch")
        q, packed = record["full_q"], record["full_call_packed"]
    if q.shape != shape or q.dtype != np.float64:
        raise ValueError(f"{path}: expected float64 q values in method/profile/trait order")
    if np.isinf(q).any() or np.any((q < 0) | (q > 1)):
        raise ValueError(f"{path}: invalid adjusted p-value")
    if packed.dtype != np.uint8 or packed.shape != ((q.size + 7) // 8,):
        raise ValueError(f"{path}: expected full calls packed in row-major order")
    called = np.unpackbits(packed, count=q.size).reshape(shape).view(np.bool_)
    if np.any(called & ~(q <= 0.001)):
        raise ValueError(f"{path}: positive call lacks a passing q")
    if not np.array_equal(np.isfinite(q).sum(axis=(1, 2)), small["family"]):
        raise ValueError(f"{path}: full-family eligible counts differ")
    if not np.array_equal(called.sum(axis=1), small["hits"]):
        raise ValueError(f"{path}: full-family per-trait call counts differ")
    if not np.array_equal(q[:, :, focal], small["q"], equal_nan=True):
        raise ValueError(f"{path}: full-family q values differ from the focal cut")
    if not np.array_equal(called[:, :, focal], small["cell_call"]):
        raise ValueError(f"{path}: calls differ from the focal cut")
    return q, called


def _cell_group(old_q, old_call, percentiles, tested, called, reps):
    low, median, high = percentiles
    evaluable = np.isfinite(old_q) & (tested > 0)
    called_evaluable = old_call & (tested > 0)
    n_called = int(old_call.sum())
    return {
        "nominal_tested_cells": int(np.isfinite(old_q).sum()),
        "nominal_called_cells": n_called,
        "cells_tested_in_any_replicate": int((tested > 0).sum()),
        "cells_tested_in_all_replicates": int((tested == reps).sum()),
        "nominal_tested_cells_with_boot_q": int(evaluable.sum()),
        "nominal_q_below_boot_p05": int((evaluable & (old_q < low)).sum()),
        "nominal_q_above_boot_p95": int((evaluable & (old_q > high)).sum()),
        "nominal_calls_with_boot_q": int(called_evaluable.sum()),
        "nominal_calls_boot_p95_above_0_001": int((called_evaluable & (high > 0.001)).sum()),
        "nominal_calls_boot_median_above_0_001": int((called_evaluable & (median > 0.001)).sum()),
        "retained_nominal_calls_over_all_replicates": int(called[old_call].sum()),
        "mean_unconditional_retention_of_nominal_calls": (
            float(called[old_call].sum() / (n_called * reps)) if n_called else None
        ),
        "median_nominal_q_across_evaluable_cells": (
            float(np.median(old_q[evaluable])) if evaluable.any() else None
        ),
        "median_cellwise_boot_p05_across_evaluable_cells": (
            float(np.median(low[evaluable])) if evaluable.any() else None
        ),
        "median_cellwise_boot_median_across_evaluable_cells": (
            float(np.median(median[evaluable])) if evaluable.any() else None
        ),
        "median_cellwise_boot_p95_across_evaluable_cells": (
            float(np.median(high[evaluable])) if evaluable.any() else None
        ),
    }


def _group_tables(stage, profiles, traits, old_q, old_call, quantiles, tested, calls, reps):
    by_method = {}
    with (
        (stage / "trait_q_stability.tsv").open("w", encoding="utf-8", newline="") as trait_out,
        (stage / "profile_q_stability.tsv").open("w", encoding="utf-8", newline="") as profile_out,
    ):
        for m, method in enumerate(METHODS):
            data = (old_q[m], old_call[m], quantiles[:, m], tested[m], calls[m])
            by_method[method] = _cell_group(*data, reps)
            if m == 0:
                fields = list(by_method[method])
                trait_writer = csv.DictWriter(
                    trait_out,
                    fieldnames=["method", "trait", *fields],
                    delimiter="\t",
                    lineterminator="\n",
                )
                profile_writer = csv.DictWriter(
                    profile_out,
                    fieldnames=["method", "study_id", "experiment_id", "direction", *fields],
                    delimiter="\t",
                    lineterminator="\n",
                )
                trait_writer.writeheader()
                profile_writer.writeheader()
            for j, trait in enumerate(traits):
                stats = _cell_group(*(a[..., j] for a in data), reps)
                trait_writer.writerow({"method": method, "trait": trait, **stats})
            for i, (study, experiment, direction) in enumerate(profiles):
                stats = _cell_group(*(a[..., i, :] for a in data), reps)
                profile_writer.writerow(
                    {
                        "method": method,
                        "study_id": study,
                        "experiment_id": experiment,
                        "direction": direction,
                        **stats,
                    }
                )
    return by_method


README = """# Full-family taxon bootstrap cell estimates

`profile_trait_q.npz` contains finite float64 q-values including numeric zero.
NaN denotes an untested profile-trait combination. Arrays are indexed by
`method`, `profile` (study, experiment, direction) and `trait`, in that order.
Those three coordinate arrays are included as Unicode strings. Records carry
the bootstrap seed, protocol, and replicate count.

`nominal_q` and `nominal_call` describe the original fit. Each bootstrap cell
has counts `tested_replicates`, `called_replicates`, and
`numeric_zero_q_replicates`. Divide called by total replicates for unconditional
retention, or by tested for the conditional proportion. Each positive call
requires q ≤ 0.001 and fold ≥ 1.5. The `q_p05`, `q_median` and `q_p95` arrays
use linear empirical quantiles over tested replicates only. Untested
replicates carry no numeric q and cannot generate a call.

Per-trait and per-profile tables in the public `summary` directory pool cells
over the other coordinate. Each median across cells gives every eligible cell
one vote, and uses cells tested in the nominal fit and at least one replicate.
These are stability summaries under resampling observed taxa.
"""


def summarize_full(out: Path, stage: Path, profiles, traits, focal, nominal, records):
    """Stream each full checkpoint once, then compute exact quantiles in bounded chunks."""
    reps = len(records)
    shape = (len(METHODS), len(profiles), len(traits))
    full = out / "full"
    old_q, old_call = _read_full(full / "nominal.npz", shape, focal, nominal)
    tested, called, zero = (np.zeros(shape, dtype=np.uint32) for _ in range(3))
    quantiles = np.empty((3, *shape), dtype=np.float64)
    with tempfile.TemporaryDirectory(dir=out, prefix=".full-quantiles-") as scratch:
        store = np.memmap(
            Path(scratch) / "q.bin", dtype=np.float64, mode="w+", shape=(reps, *shape)
        )
        for i, record in enumerate(records):
            q, hit = _read_full(full / f"rep-{i:04d}.npz", shape, focal, record)
            store[i] = q
            tested += np.isfinite(q)
            called += hit
            zero += q == 0
        store.flush()
        # Keep each in-memory quantile sort under about 32 MiB of input.
        chunk = max(1, (32 * 1024**2) // (8 * reps * len(traits)))
        for m in range(len(METHODS)):
            for start in range(0, len(profiles), chunk):
                block = slice(start, start + chunk)
                quantiles[:, m, block, :] = conditional_quantiles(store[:, m, block, :])
        del store
        summary = stage / "full-summary"
        summary.mkdir()
        np.savez_compressed(
            summary / "profile_trait_q.npz",
            method=np.array(METHODS),
            profile=np.array(profiles),
            trait=np.array(traits),
            replicates=reps,
            seed=nominal["seed"],
            protocol=nominal["protocol"],
            nominal_q=old_q,
            nominal_call=old_call,
            tested_replicates=tested,
            called_replicates=called,
            numeric_zero_q_replicates=zero,
            q_p05=quantiles[0],
            q_median=quantiles[1],
            q_p95=quantiles[2],
        )
        (summary / "README.md").write_text(README, encoding="utf-8")
    return _group_tables(stage, profiles, traits, old_q, old_call, quantiles, tested, called, reps)
