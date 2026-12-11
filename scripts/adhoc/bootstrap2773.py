"""Resample the approved 548-study manuscript enrichment cohort (#2773, 2026-12-09).

Input: retained tier12-phenotype ORA arm, with its core steps for nominal checks.
Output: the paired taxon-bootstrap checkpoints, q summaries and manuscript feature activity.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from bootstrap263 import (
    analyze,
    publish_nominal,
    run_replicates,
    validate_phase_options,
    verify_output_cohort,
)
from bootstrap263_summary import summarize
from bootstrap2773_inputs import CONVERGENT, PROTOCOL, REFERENCE, SEED, load_inputs
from verify2773_manuscript_bootstrap import verify_nominal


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
                    raise ValueError(f"Missing features from the {name} manuscript group")
                results[method]["groups"][name] = {
                    "n_features": len(feature_ids),
                    "nominal_active_features": int(original[mask].sum()),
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
    parser.add_argument("--start", type=int)
    parser.add_argument("--stop", type=int, help="Exclusive replicate index")
    parser.add_argument("--workers", type=int)
    args = parser.parse_args()
    validate_phase_options(parser, args, 4)
    if args.phase == "check" and args.steps is None:
        parser.error("check requires --steps for the independent nominal comparison")
    if args.phase != "check" and args.steps is not None:
        parser.error("--steps applies only to check")
    args.out.mkdir(parents=True, exist_ok=True)
    if args.phase != "check":
        verify_output_cohort(args.out, PROTOCOL, SEED)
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
        publish_nominal(args.out, data, q, called, receipt)
        print(json.dumps(receipt), flush=True)
    elif args.phase == "run":
        run_replicates(inputs, args.out, args.start, args.stop, args.workers, PROTOCOL, SEED)
    else:
        summarize(
            args.out,
            profiles,
            traits,
            focal,
            args.stop,
            write_supplement=manuscript_activity,
            reference_taxa=len(annotation),
            method_file="methods/manuscript_taxon_bootstrap.md",
            input_binding="scripts/adhoc/bootstrap2773_inputs.py",
        )


if __name__ == "__main__":
    main()
