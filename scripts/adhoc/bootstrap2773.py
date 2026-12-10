"""Resample the approved 548-study manuscript enrichment cohort (#2773, 2026-12-09).

Input: retained tier12-phenotype ORA arm, with its core steps for nominal checks.
Output: the paired taxon-bootstrap checkpoints, q summaries and manuscript feature activity.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from bootstrap263 import analyze, run_replicates, verify_output_cohort, write_checkpoint
from bootstrap263_summary import summarize
from bootstrap2773_inputs import CONVERGENT, REFERENCE, load_inputs
from verify2773_manuscript_bootstrap import verify_nominal

PROTOCOL = "manuscript-tier12-548-phenotype-facultative-union-v1-global-taxon-bootstrap-v1"
SEED = 277320261209


def manuscript_activity(stage, traits, nominal, records):
    """Report the manuscript's at-least-one-list ORA rule independently of ranking."""
    hits = np.stack([record["hits"] for record in records])
    active = hits > 0
    groups = {"convergent": CONVERGENT, "reference": REFERENCE}
    results = {}
    with (stage / "feature_activity.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "method",
                "trait",
                "convergent_in_manuscript",
                "reference_in_manuscript",
                "nominal_called_profiles",
                "replicates",
                "replicates_with_any_call",
            ]
        )
        for m, method in enumerate(("assertion", "taxon")):
            original = nominal["hits"][m] > 0
            n_active = active[:, m].sum(axis=0)
            results[method] = {
                "nominal_active_traits": int(original.sum()),
                "original_traits_active_every_draw": int(
                    (original & (n_active == len(records))).sum()
                ),
                "groups": {},
            }
            for name, feature_ids in groups.items():
                mask = np.isin(traits, list(feature_ids))
                if int(mask.sum()) != len(feature_ids):
                    raise ValueError(f"Missing {name} Table 1 features")
                results[method]["groups"][name] = {
                    "n_features": len(feature_ids),
                    "replicates_with_every_feature_active": int(
                        active[:, m, mask].all(axis=1).sum()
                    ),
                }
            for j, trait in enumerate(traits):
                writer.writerow(
                    [
                        method,
                        trait,
                        int(trait in CONVERGENT),
                        int(trait in REFERENCE),
                        int(nominal["hits"][m, j]),
                        len(records),
                        int(n_active[j]),
                    ]
                )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("check", "run", "summarize"))
    parser.add_argument("arm", type=Path, help="tier12-phenotype/arms/ilyas directory")
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--steps", type=Path, help="Retained tier12-phenotype core steps (check only)"
    )
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int, default=1, help="Exclusive replicate index")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if not 0 <= args.start < args.stop or args.workers < 1:
        parser.error("Require 0 <= start < stop, and at least one worker")
    if args.phase == "check" and args.steps is None:
        parser.error("check requires --steps for the independent nominal comparison")
    args.out.mkdir(parents=True, exist_ok=True)
    verify_output_cohort(args.out, PROTOCOL, SEED, initialize=args.phase == "check")
    incidence, annotation, profiles, traits = load_inputs(args.arm)
    focal = np.isin(traits, list(CONVERGENT | REFERENCE))
    if int(focal.sum()) != 12 or traits != sorted(traits):
        raise ValueError("Unexpected manuscript feature set or trait order")
    inputs = (incidence, annotation, (annotation > 0).astype(np.int64), focal)
    if args.phase == "check":
        weights = np.ones(len(annotation), dtype=np.int64)
        data, q, called = analyze(inputs, weights, return_full=True)
        receipt = verify_nominal(args.steps, args.arm, profiles, traits, q, called, data["rank"])
        data.update(protocol=PROTOCOL, seed=SEED, replicate=-1)
        write_checkpoint(args.out / "nominal.npz", data, q, called)
        (args.out / "nominal-check.json").write_text(
            json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(json.dumps(receipt), flush=True)
    elif args.phase == "run":
        run_replicates(inputs, args.out, args.start, args.stop, args.workers, PROTOCOL, SEED)
    else:
        summarize(
            args.out, profiles, traits, focal, args.stop, write_supplement=manuscript_activity
        )


if __name__ == "__main__":
    main()
