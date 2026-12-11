"""Check the 548-study synthesis replay against the earlier #2593 output (2026-12-11).

Pass the original and regenerated release directories. Prints the compared tables on
success and raises on a changed selection, vote, input binding, or numerical result.
"""

import argparse
import json
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("replay", type=Path)
    args = parser.parse_args()
    manifests = [
        json.loads((d / "provenance.json").read_bytes()) for d in (args.original, args.replay)
    ]
    original, replay = manifests
    if original["corpus_totals"]["studies"] != 548 or original["exclude_within_patient"]:
        raise ValueError("Expected the 548-study primary cohort")
    if original["inputs"].keys() != replay["inputs"].keys():
        raise ValueError("Replay changed the manifest input set")
    for field in ("corpus_totals", "contrast_population", "direction_basis", "strain_rollup"):
        if original[field] != replay[field]:
            raise ValueError(f"Replay changed {field}")
    for name, record in original["inputs"].items():
        # Independent producer runs can identify the same five data files.
        if name != "core_manifest" and record["sha256"] != replay["inputs"][name]["sha256"]:
            raise ValueError(f"Replay used different input bytes for {name}")
    for name in ("anatomy_15site_three_arm_summary.tsv", "anatomy_top7_strong_dz_by_trait.tsv"):
        if (args.original / name).read_bytes() != (args.replay / name).read_bytes():
            raise ValueError(f"Replay changed the published selections in {name}")
        print(f"{name} matches byte for byte")

    name = "anatomy_15site_all_traits_detail.tsv"
    left, right = (pd.read_csv(d / name, sep="\t") for d in (args.original, args.replay))
    continuous = ["study_dz", "study_ci95_low", "study_ci95_high", "comp_dz"]
    pd.testing.assert_index_equal(left.columns, right.columns)
    pd.testing.assert_frame_equal(
        left.drop(columns=[*continuous, "study_t_p"]),
        right.drop(columns=[*continuous, "study_t_p"]),
        check_exact=True,
    )
    pd.testing.assert_frame_equal(left[continuous], right[continuous], rtol=1e-12, atol=1e-14)
    pd.testing.assert_series_equal(left["study_t_p"], right["study_t_p"], rtol=1e-12, atol=0)
    print(f"{name} matches across {len(left)} rows within the specified floating-point tolerances")


if __name__ == "__main__":
    main()
