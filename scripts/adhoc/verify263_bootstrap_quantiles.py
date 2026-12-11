"""Audit #263 full-cell bootstrap summaries from saved checkpoints, 2026-12-09.

Input is a finished nominal and bootstrap output directory. Print a JSON receipt
after comparing independently calculated cell counts and NumPy linear quantiles
with the published archive. Run after the summary producer has finished.
"""

import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np


def selected_cells(nominal, call, tested, called, zeros, reps):
    """Sample index ranges within each eligibility and stability regime per arm."""
    chosen = set()
    frequencies = {}
    for method, name in enumerate(("assertion", "taxon")):
        counts = tested[method]
        regimes = {
            "always_tested": counts == reps,
            "sometimes_tested": (counts > 0) & (counts < reps),
            "never_tested": counts == 0,
            "nominally_untested": ~np.isfinite(nominal[method]),
            "numeric_zero_in_replicates": zeros[method] > 0,
            "retained_and_lost_nominal_calls": call[method]
            & (called[method] > 0)
            & (called[method] < reps),
            "always_retained_nominal_calls": call[method] & (called[method] == reps),
            "never_retained_nominal_calls": call[method] & (called[method] == 0),
        }
        frequencies[name] = {}
        for label, mask in regimes.items():
            indices = np.flatnonzero(mask)
            frequencies[name][label] = len(indices)
            if indices.size:
                positions = np.linspace(0, len(indices) - 1, min(8, len(indices)), dtype=int)
                for p in indices[positions]:
                    row, col = np.unravel_index(p, mask.shape)
                    chosen.add((method, int(row), int(col)))
    return sorted(chosen), frequencies


def original_values(out, index, shape, positions, seed, protocol):
    name = "nominal.npz" if index < 0 else f"rep-{index:04d}.npz"
    with np.load(out / name, allow_pickle=False) as marker:
        expected = marker["full_sha256"].item()
    raw = (out / "full" / name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"{name}: comparison checkpoint fingerprint differs")
    with np.load(io.BytesIO(raw), allow_pickle=False) as data:
        if (data["replicate"].item(), data["seed"].item(), data["protocol"].item()) != (
            index,
            seed,
            protocol,
        ):
            raise ValueError(f"{name}: checkpoint identity differs")
        q = data["full_q"]
        if q.shape != shape:
            raise ValueError(f"{name}: inconsistent cell coordinates")
        # Direct byte/bit indexing is independent of the producer's np.unpackbits.
        flat = np.ravel_multi_index(positions, shape)
        calls = ((data["full_call_packed"][flat // 8] >> (7 - flat % 8)) & 1).astype(bool)
        return q[positions], calls


def audit(out, expected_reps):
    archive = (out / "full-summary" / "profile_trait_q.npz").resolve(strict=True)
    with np.load(archive, allow_pickle=False) as summary:
        reps = int(summary["replicates"].item())
        if reps != expected_reps:
            raise ValueError(f"Expected {expected_reps} replicates, found {reps}")
        method_names = summary["method"].tolist()
        if method_names != ["assertion", "taxon"]:
            raise ValueError("Unexpected method coordinate")
        seed, protocol = summary["seed"].item(), summary["protocol"].item()
        profile, trait = summary["profile"], summary["trait"]
        nominal, call = summary["nominal_q"], summary["nominal_call"]
        tested, called = summary["tested_replicates"], summary["called_replicates"]
        zeros = summary["numeric_zero_q_replicates"]
        shape = nominal.shape
        if shape != (len(method_names), len(profile), len(trait)):
            raise ValueError("Mismatch between coordinate lengths and cell array")
        cells, frequencies = selected_cells(nominal, call, tested, called, zeros, reps)
        positions = tuple(np.array(v) for v in zip(*cells, strict=True))
        original_q, original_call = original_values(out, -1, shape, positions, seed, protocol)
        np.testing.assert_array_equal(original_q, nominal[positions])
        np.testing.assert_array_equal(original_call, call[positions])
        official = np.stack([summary[k][positions] for k in ("q_p05", "q_median", "q_p95")])

    sampled = np.empty((reps, len(cells)))
    sampled_calls = np.empty(sampled.shape, dtype=bool)
    for index in range(reps):
        sampled[index], sampled_calls[index] = original_values(
            out, index, shape, positions, seed, protocol
        )
    np.testing.assert_array_equal(tested[positions], np.isfinite(sampled).sum(axis=0))
    np.testing.assert_array_equal(called[positions], sampled_calls.sum(axis=0))
    np.testing.assert_array_equal(zeros[positions], (sampled == 0).sum(axis=0))
    reference = np.full(official.shape, np.nan)
    for j, values in enumerate(sampled.T):
        observed = values[np.isfinite(values)]
        if len(observed):
            reference[:, j] = np.quantile(observed, [0.05, 0.50, 0.95], method="linear")
    np.testing.assert_allclose(
        official, reference, rtol=4e-14, atol=np.nextafter(0.0, 1.0), equal_nan=True
    )
    # These strata are present in the requested historical analysis. Their audit is required.
    if not (np.isnan(sampled).any() and np.any(sampled == 0)):
        raise ValueError("Audit sample must include both untested and numerically zero q values")
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {
        "archive_member": "full-summary/profile_trait_q.npz",
        "archive_sha256": digest,
        "protocol": protocol,
        "seed": seed,
        "replicates": reps,
        "checked_cell_count": len(cells),
        "checked_cell_replicate_pairs": sampled.size,
        "checked_untested_values": int(np.isnan(sampled).sum()),
        "checked_numeric_zeros": int((sampled == 0).sum()),
        "maximum_absolute_quantile_difference": float(np.nanmax(np.abs(official - reference))),
        "regime_cell_counts": frequencies,
        "checked_coordinates": [
            [method_names[m], *profile[row].tolist(), trait[col].item()] for m, row, col in cells
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="Directory containing full/ and full-summary/")
    parser.add_argument("--replicates", type=int, default=200)
    args = parser.parse_args()
    print(json.dumps(audit(args.out, args.replicates), indent=2, allow_nan=False))
