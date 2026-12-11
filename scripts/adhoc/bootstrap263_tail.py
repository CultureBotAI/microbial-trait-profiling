"""Inclusive hypergeometric upper tails for the #263 taxon bootstrap, 2026-12-09.

Inputs are observed counts k, profile draws N, background successes K, and one
background population M. Output is a float64 array with the broadcast shape.
Run this file to check the optimized path against SciPy and exact integer tails.
Pass the archived pooled #722 all_results.tsv to verify its entire p-value column.
"""

import math
import operator
import sys
import time

import numpy as np
from scipy.stats import hypergeom


def tail(k, N, K, M):
    """Return P[X >= k] for the historical or production finite-population urn."""
    population = operator.index(M)
    if population <= 0:
        raise ValueError("M must be positive")
    observed, draws, successes = np.broadcast_arrays(k, N, K)
    if any(values.dtype.kind not in "iu" for values in (observed, draws, successes)):
        raise TypeError("k, N and K must contain integers")
    if np.any((draws < 0) | (draws > population) | (successes < 0) | (successes > population)):
        raise ValueError("N and K must be between zero and M")
    # Signed arithmetic matters at k=0 and when computing the lower support.
    observed = observed.astype(np.int64, copy=False)
    draws = draws.astype(np.int64, copy=False)
    successes = successes.astype(np.int64, copy=False)
    certain = observed <= np.maximum(0, draws - (population - successes))
    evaluate = ~certain & (observed <= np.minimum(draws, successes))
    output = np.array(certain, dtype=np.float64)
    if not np.any(evaluate):
        return output
    counts = observed[evaluate]
    sample = draws[evaluate]
    marked = successes[evaluate]
    if population <= 65535:
        # Many production profiles have the same (K, N, k). Pack the three
        # unsigned 16-bit fields into a signed 64-bit integer and call the same
        # SciPy survival function once per distinct tuple.
        keys = (marked << 32) | (sample << 16) | counts
        unique, inverse = np.unique(keys, return_inverse=True)
        probability = hypergeom.sf(
            (unique & 65535) - 1, population, unique >> 32, (unique >> 16) & 65535
        )
        output[evaluate] = probability[inverse]
    else:
        output[evaluate] = hypergeom.sf(counts - 1, population, marked, sample)
    return output


def _self_check():
    for population in (12, 19, 37):
        marked, draws = np.meshgrid(np.arange(population + 1), np.arange(population + 1))
        for k in range(-1, population + 2):
            actual = tail(k, draws, marked, population)
            expected = np.empty_like(actual)
            for idx in np.ndindex(draws.shape):
                n, m = int(draws[idx]), int(marked[idx])
                lower = max(k, 0, n - (population - m))
                numerator = sum(
                    math.comb(m, hit) * math.comb(population - m, n - hit)
                    for hit in range(lower, min(n, m) + 1)
                )
                expected[idx] = numerator / math.comb(population, n)
            np.testing.assert_allclose(actual, expected, rtol=5e-14, atol=0)
    rng = np.random.default_rng(263)
    for population in (5829, 65535, 65536, 106993585):
        draws = rng.integers(1, min(population, 7000), 500)
        marked = rng.integers(1, population, 500)
        k = np.rint(marked * draws / population * rng.uniform(0.01, 4, 500)).astype(np.int64)
        expected = hypergeom.sf(k - 1, population, marked, draws)
        np.testing.assert_array_equal(tail(k, draws, marked, population), expected)
    np.testing.assert_array_equal(tail(0, 4, 1, 20), 1.0)
    np.testing.assert_allclose(tail(1, 4, 1, 20), 0.2)
    np.testing.assert_array_equal(tail(np.uint16(0), np.uint16(4), np.uint16(1), 20), 1.0)
    # Include historical floating point underflow and a positive extreme tail.
    extreme = tail([2000, 200], 2000, 2000000, 100000000)
    np.testing.assert_equal(extreme[0], 0.0)
    np.testing.assert_array_less(0.0, extreme[1])
    np.testing.assert_array_equal(extreme, hypergeom.sf([1999, 199], 100000000, 2000000, 2000))
    print("Combinatorial checks and exact SciPy reference comparisons passed.")


def _check_production_export(path):
    """Compare every pooled #722 probability with the observed, archived test."""
    import pandas as pd

    columns = ["count", "expected", "background_k", "background_m", "p_value"]
    table = pd.read_csv(path, sep="\t", comment="#", usecols=columns)
    populations = table["background_m"].unique()
    np.testing.assert_array_equal(populations, [5829])
    population = int(populations[0])
    # The complete table stores E[X] = N*K/M and K > 0 for every eligible row.
    unrounded = table["expected"].to_numpy() * population / table["background_k"].to_numpy()
    draws = np.rint(unrounded).astype(np.int64)
    np.testing.assert_allclose(unrounded, draws, rtol=0, atol=1e-10)
    start = time.monotonic()
    actual = tail(table["count"], draws, table["background_k"], population)
    seconds = time.monotonic() - start
    expected = table["p_value"].to_numpy()
    np.testing.assert_allclose(actual, expected, rtol=5e-11, atol=0)
    print(f"{len(actual):,} archived p-values verified in {seconds:.2f} s of tail evaluation.")


if __name__ == "__main__":
    _self_check()
    if len(sys.argv) == 2:
        _check_production_export(sys.argv[1])
