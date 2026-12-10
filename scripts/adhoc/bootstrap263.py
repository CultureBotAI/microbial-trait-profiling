"""Reproduce the historical 959-study observed-taxon bootstrap for #263 (2026-12-09).

Inputs: archived #726 core steps, #722 pooled ORA and the original Git export.
Outputs: nominal validation, reproducible per-replicate checkpoints and summary tables.
"""

import argparse
import hashlib
import io
import json
import multiprocessing
import os
import tempfile
from concurrent.futures import ProcessPoolExecutor
from contextlib import suppress
from pathlib import Path

import numpy as np
import pandas as pd
from bootstrap263_inputs import load_inputs
from bootstrap263_tail import tail
from git import Repo

from mtp.enrichment_stats import benjamini_hochberg

OLD = "c75744aa3c43eec90bd63858c2b77ebaf6a40236"  # pragma: allowlist secret
PRODUCTION_SHA256 = (
    "7cf70813d488dd1a993b7598c2ed0f6f8c9d29f11832ddce91d50252653ed2de"  # pragma: allowlist secret
)
SEED = 26320261209
PROTOCOL = "observed-reported-taxon-global-bootstrap-v2"
FOCAL = {
    "METPO:1000608",
    "METPO:2000103|GO:0030245",
    "METPO:1000668",
    "METPO:1000683",
    "METPO:2000103|pathways:arsenate_reduction",
    "METPO:1000623",
}


def arm(count, draws, background, population, assertion):
    rows, cols = np.nonzero(count)
    positives = np.bincount(cols, minlength=count.shape[1])
    testable = (draws[:, None] > 0) & (background[None, :] > 0)
    family = rows.size if assertion else int(testable.sum())
    k = count[rows, cols]
    n = draws[rows]
    K = background[cols]
    p = tail(k, n, K, population)
    adjusted = benjamini_hochberg(p, family_size=family)
    q = np.full(count.shape, np.nan)
    if not assertion:
        q[testable] = 1.0
    q[rows, cols] = adjusted
    fold = k / (n * (K / population))
    chosen = (adjusted <= 0.001) & (fold >= 1.5)
    calls = np.zeros(count.shape, dtype=bool)
    calls[rows[chosen], cols[chosen]] = True
    hits = calls.sum(axis=0)
    denominator = positives if assertion else testable.sum(axis=0)
    best_q = np.full(count.shape[1], np.inf)
    max_fold = np.zeros(count.shape[1])
    np.minimum.at(best_q, cols[chosen], adjusted[chosen])
    np.maximum.at(max_fold, cols[chosen], fold[chosen])
    eligible = np.flatnonzero(hits >= 2)
    # Trait names are sorted on input; their order breaks otherwise exact rank ties.
    order = np.lexsort(
        (eligible, -max_fold[eligible], best_q[eligible], -hits[eligible] / denominator[eligible])
    )
    rank = np.zeros(count.shape[1], dtype=np.int32)
    rank[eligible[order]] = np.arange(1, len(eligible) + 1)
    return q, calls, rank, hits, family


def analyze(inputs, weights, return_full=False):
    incidence, annotation, presence, focal = inputs
    weighted = incidence.multiply(weights[None, :]).tocsr()
    counts = weighted @ annotation
    results = [arm(counts, counts.sum(axis=1), counts.sum(axis=0), int(counts.sum()), True)]
    n = np.asarray(weighted.sum(axis=1)).ravel()
    results.append(arm(weighted @ presence, n, weights @ presence, int(weights.sum()), False))
    q, called, rank, hits, family = zip(*results, strict=True)
    data = {
        "q": np.stack([v[:, focal] for v in q]),
        "cell_call": np.stack([v[:, focal] for v in called]),
        "rank": np.stack(rank),
        "hits": np.stack(hits),
        "family": np.array(family),
        "calls": np.array([a.sum() for a in called]),
    }
    return (data, q, called) if return_full else data


def store_npz(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".npz", delete=False) as handle:
        staging = Path(handle.name)
    try:
        np.savez_compressed(staging, **data)
        os.replace(staging, path)
    finally:
        staging.unlink(missing_ok=True)


def write_checkpoint(path, data, q, called):
    full = path.parent / "full" / path.name
    full.parent.mkdir(exist_ok=True)
    record = {k: data[k] for k in ("protocol", "seed", "replicate")}
    record.update(full_q=np.stack(q), full_call_packed=np.packbits(np.stack(called)))
    # The small checkpoint is a completion marker published after its full-family payload.
    store_npz(full, record)
    with full.open("rb") as handle:
        data["full_sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
    store_npz(path, data)


def git_table(name):
    root = Path(__file__).resolve().parents[2]
    with Repo(root) as repo:
        blob = repo.commit(OLD).tree / f"data/derived/{name}"
        return io.BytesIO(blob.data_stream.read())


def check_nominal(inputs, profiles, traits, archive, out):
    taxon_count = inputs[1].shape[0]
    data, q, called = analyze(inputs, np.ones(taxon_count, dtype=np.int64), return_full=True)
    if list(data["family"]) != [556516, 1480390] or list(data["calls"]) != [64063, 66240]:
        raise ValueError(f"Nominal test/call counts differ: {data['family']}, {data['calls']}")
    ranked = "trait_enrichment_traits_overall_ranked"
    source = archive / "strata"
    prod = archive / "enrichment/all_results.tsv"
    with prod.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != PRODUCTION_SHA256:
            raise ValueError("Production full export SHA-256 differs from #722")
    keys = dict(zip(profiles, range(len(profiles)), strict=True))
    trait_index = dict(zip(traits, range(len(traits)), strict=True))
    records = []
    for i, (rank_input, table) in enumerate(
        [
            (git_table(f"{ranked}.tsv"), git_table("trait_enrichment_results.tsv")),
            (source / f"{ranked}_pooled.tsv", prod),
        ]
    ):
        ranks = pd.read_csv(rank_input, comment="#", sep="\t").set_index("trait")
        expected = ranks["rank"].reindex(traits, fill_value=0).to_numpy()
        np.testing.assert_array_equal(data["rank"][i], expected)
        seen = np.zeros(called[i].shape, dtype=bool)
        max_error = 0.0
        fields = ["study_id", "experiment_id", "inc_dec", "trait", "fdr_q"]
        if i == 1:
            fields.append("is_significant")
        for frame in pd.read_csv(
            table,
            sep="\t",
            comment="#",
            usecols=fields,
            chunksize=80000,
            converters={"fdr_q": float},
        ):
            pos = np.fromiter(
                (
                    keys[k]
                    for k in zip(frame.study_id, frame.experiment_id, frame.inc_dec, strict=True)
                ),
                dtype=int,
            )
            col = frame.trait.map(trait_index).to_numpy()
            actual = q[i][pos, col]
            expect = frame.fdr_q.to_numpy()
            np.testing.assert_allclose(actual, expect, rtol=2e-7, atol=2e-300)
            np.testing.assert_array_equal(
                called[i][pos, col],
                frame.is_significant if i == 1 else np.ones(len(frame), dtype=bool),
            )
            max_error = max(max_error, float(np.max(np.abs(actual - expect))))
            seen[pos, col] = True
        np.testing.assert_array_equal(seen, np.isfinite(q[i]) if i == 1 else called[i])
        records.append(
            {
                "verified_q_values": int(seen.sum()),
                "max_absolute_q_difference": max_error,
                "ranked": len(ranks),
            }
        )
    data.update(protocol=PROTOCOL, seed=SEED, replicate=-1)
    write_checkpoint(out / "nominal.npz", data, q, called)
    (out / "nominal-check.json").write_text(json.dumps(records, indent=2) + "\n")
    return records


def worker_init(inputs, out, protocol=PROTOCOL, seed=SEED):
    global worker_inputs, worker_out, worker_protocol, worker_seed
    worker_inputs, worker_out = inputs, out
    worker_protocol, worker_seed = protocol, seed


def run_rep(index):
    out = worker_out / f"rep-{index:04d}.npz"
    if out.exists():
        with np.load(out) as f:
            if (str(f["protocol"]), int(f["seed"]), int(f["replicate"])) != (
                worker_protocol,
                worker_seed,
                index,
            ):
                raise ValueError(f"Incompatible checkpoint {out}")
            if not np.array_equal(f["hits"].sum(axis=1), f["calls"]):
                raise ValueError(f"Corrupt checkpoint {out}")
            with (worker_out / "full" / out.name).open("rb") as payload:
                if hashlib.file_digest(payload, "sha256").hexdigest() != str(f["full_sha256"]):
                    raise ValueError(f"Corrupt full-family checkpoint {out}")
        return index
    ntaxa = worker_inputs[1].shape[0]
    rng = np.random.default_rng(np.random.SeedSequence([worker_seed, index]))
    weights = np.bincount(rng.integers(ntaxa, size=ntaxa), minlength=ntaxa)
    data, q, called = analyze(worker_inputs, weights, return_full=True)
    data.update(
        protocol=worker_protocol,
        seed=worker_seed,
        replicate=index,
        distinct_taxa=np.count_nonzero(weights),
    )
    write_checkpoint(out, data, q, called)
    return index


def run_replicates(inputs, out, start, stop, workers, protocol, seed):
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context("spawn"),
        initializer=worker_init,
        initargs=(inputs, out, protocol, seed),
    ) as pool:
        for index in pool.map(run_rep, range(start, stop)):
            print(f"Verified checkpoint {index}", flush=True)


def verify_output_cohort(out, protocol, seed, *, initialize=False):
    """Claim a new directory atomically, or verify the identity of an existing run."""
    expected = {"protocol": protocol, "seed": seed}
    binding = out / "bootstrap-cohort.json"
    nominal = out / "nominal.npz"
    payload = out / "full" / nominal.name
    mismatch = "Output directory is bound to another cohort or protocol"
    if not initialize and not nominal.is_file():
        raise FileNotFoundError(f"Run the nominal check first: {nominal}")
    # A legacy initialization could stop after writing the full nominal payload.
    # Validate both available checkpoints before adopting that directory.
    for path in (nominal, payload):
        if path.exists():
            with np.load(path, allow_pickle=False) as record:
                if str(record["protocol"]) != protocol or int(record["seed"]) != seed:
                    raise ValueError(mismatch)
    if not binding.exists():
        if (
            not nominal.exists()
            and not payload.exists()
            and (
                (out / "summary").exists()
                or (out / "full-summary").exists()
                or next(out.glob("rep-*.npz"), None) is not None
                or next(out.glob("full/rep-*.npz"), None) is not None
            )
        ):
            raise ValueError(
                "Prior bootstrap outputs have no nominal identity; use a fresh directory"
            )
        # link() publishes the complete identity and never replaces another claimant.
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=out) as candidate:
            json.dump(expected, candidate)
            candidate.flush()
            with suppress(FileExistsError):
                os.link(candidate.name, binding)
    if json.loads(binding.read_text(encoding="utf-8")) != expected:
        raise ValueError(mismatch)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase", choices=("check", "run", "summarize"))
    p.add_argument("steps", type=Path, help="Historical core's steps directory")
    p.add_argument("archive", type=Path, help="issue720 ORA production refresh directory")
    p.add_argument("out", type=Path)
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--stop", type=int, default=1, help="Exclusive replicate index")
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    if not 0 <= args.start < args.stop or args.workers < 1:
        p.error("Require 0 <= start < stop, and at least one worker")
    args.out.mkdir(parents=True, exist_ok=True)
    verify_output_cohort(args.out, PROTOCOL, SEED, initialize=args.phase == "check")
    incidence, annotation, profiles, traits = load_inputs(args.steps)
    focal = np.isin(traits, list(FOCAL))
    if focal.sum() != 6 or traits != sorted(traits):
        raise ValueError("Unexpected focal or full trait vocabulary")
    inputs = (incidence, annotation, (annotation > 0).astype(np.int64), focal)
    if args.phase == "check":
        print(check_nominal(inputs, profiles, traits, args.archive, args.out), flush=True)
        return
    if args.phase == "summarize":
        from bootstrap263_summary import summarize

        summarize(args.out, profiles, traits, focal, args.stop)
        return
    run_replicates(inputs, args.out, args.start, args.stop, args.workers, PROTOCOL, SEED)


if __name__ == "__main__":
    main()
