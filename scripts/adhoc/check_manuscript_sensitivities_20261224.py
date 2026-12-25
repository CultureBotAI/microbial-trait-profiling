"""Compare #2952 and #2953 outputs with the independent manuscript tables, 2026-12-24.

Inputs are one or more fresh sensitivity output directories and the manuscript
data_tables directory. Print verified row counts. Fail on a missing or changed
comparison. No source table or result is modified.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


def _same(a: Any, b: Any) -> None:
    np.testing.assert_allclose(a, b, atol=1e-11, rtol=1e-8, equal_nan=True)


def _regional(table: pd.DataFrame, refs: Path) -> None:
    previous = pd.read_csv(refs / "n1_region_by_trait.tsv", sep="\t").rename(
        columns={"region": "population"}
    )
    for test, mapping in (
        (
            "study_t",
            {
                "studies": "studies",
                "comparisons": "comparisons",
                "study_mean_dz": "study_mean_delta_z",
                "comparison_mean_dz": "comparison_mean_delta_z",
                "t_p": "p_value",
                "bh_q_nonstool_core": "q_bh",
                "votes_up": "studies_up",
                "votes_down": "studies_down",
            },
        ),
        (
            "welch_t",
            {
                "diff_from_stool": "mean_difference",
                "diff_welch_p": "p_value",
                "diff_bh_q_core": "q_bh",
                "diff_studies_region": "studies",
                "diff_studies_stool": "reference_studies",
            },
        ),
    ):
        expected = (
            previous if test == "study_t" else previous.loc[previous.population != "Feces (stool)"]
        )
        keys = ["population", "trait"]
        before = expected.set_index(keys).sort_index()
        now = table.loc[table.test == test].set_index(keys).sort_index()
        pd.testing.assert_index_equal(before.index, now.index)
        for old, new in mapping.items():
            _same(before[old].to_numpy(), now[new].to_numpy())
        print(f"regional {test}: {len(now)} matched rows")


def _lineage(table: pd.DataFrame, data: Path) -> None:
    archived = pd.read_csv(
        data / "review_sensitivity_20261217" / "u3_lineage_removal_study_weighted_six_traits.tsv",
        sep="\t",
        keep_default_na=False,
    )
    names = {
        "none": "baseline",
        "Escherichia": "exclude_genus_NCBITaxon:561",
        "Enterobacteriaceae": "exclude_family_NCBITaxon:543",
    }
    actual = table.set_index(["scenario", "population", "trait"])
    if not actual.index.is_unique:
        raise ValueError("Duplicate lineage estimate")
    for row in archived.itertuples():
        cell = actual.loc[(names[str(row.removed)], row.scope, row.trait_key), :]
        _same(cell.studies, row.studies)
        _same(cell.study_mean_delta_z_all_lists, row.study_mean_delta_z)
    print(f"lineage: {len(archived)} published study means matched")


def _joint(table: pd.DataFrame, refs: Path) -> None:
    old = pd.read_csv(refs / "n3_stool_joint_by_condition.tsv", sep="\t").set_index("condition")
    votes = table[table.basis == "study_vote"]
    counts = votes[(votes.test == "counts") & (votes.denominator == "eligible")].set_index(
        "population"
    )
    pd.testing.assert_index_equal(
        old.index.sort_values(),
        counts.drop(index="all_stool").index.sort_values(),
        check_names=False,
    )
    _same(counts.loc[old.index, "all_three"], old.all_three)
    _same(counts.loc[old.index, "studies"], old.studies_with_vote)
    prior = pd.read_csv(refs / "n3_stool_pairwise_association_votes.tsv", sep="\t")
    fisher = votes[(votes.test == "fisher") & (votes.population == "all_stool")]
    if len(fisher) != 3:
        raise ValueError("Expected the three pairwise Fisher comparisons")
    for field in (
        "studies",
        "both",
        "first_only",
        "second_only",
        "neither",
        "odds_ratio",
        "fisher_p",
    ):
        _same(fisher["p_value" if field == "fisher_p" else field], prior[field].iloc[:3])
    print(f"joint: {len(old)} condition counts and {len(fisher)} stool vote associations matched")


def _oxygen(record: dict[str, Any], refs: Path) -> None:
    names = {
        "released": "released",
        "majority oxygen group": "majority",
        "one vote per taxon": "presence",
        "both": "majority_presence",
    }
    actual = pd.DataFrame(record["populations"]).set_index(["rule", "population", "test"])
    if not actual.index.is_unique:
        raise ValueError("Duplicate oxygen call summary")
    old = pd.read_csv(refs / "n2_rules_call_counts.tsv", sep="\t")
    if set(old.rule) != set(names):
        raise ValueError("Expected all four oxygen rules")
    for row in old.itertuples():
        rule = names[str(row.rule)]
        for site, test, value in (
            ("pooled", "study_t", row.corpus_A_calls),
            ("pooled", "study_sign", row.corpus_C_calls),
            ("feces", "study_t", row.stool_A_calls),
            ("feces", "study_sign", row.stool_C_calls),
            ("other", "study_t", row.other_sites_A_calls),
        ):
            _same(actual.at[(rule, site, test), "calls"], value)
        _same(actual.at[(rule, "pooled", "study_t"), "released_calls_kept"], row.released_nine_kept)
    print(f"oxygen: {len(old)} call summaries and retention counts matched")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_tables", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    args = parser.parse_args()
    refs = args.data_tables / "review_step3_20261219"
    for directory in args.runs:
        found = 0
        for name in ("regional_traits", "lineage_exclusions", "joint_directions", "oxygen_rules"):
            path = directory / f"{name}.tsv"
            if not path.exists():
                continue
            record = json.loads(path.with_suffix(".json").read_bytes())
            if (
                record["gate"]["status"] != "rebuild_equals_release"
                or record["run"] != name
                or record["outputs"][path.name]["sha256"]
                != hashlib.sha256(path.read_bytes()).hexdigest()
            ):
                raise ValueError(f"Unverified run {path}")
            table = pd.read_csv(path, sep="\t", low_memory=False)
            if len(table) == 0 or len(table) != record["table"]["rows"]:
                raise ValueError(f"Incomplete table {path}")
            if name == "regional_traits":
                _regional(table, refs)
            elif name == "lineage_exclusions":
                _lineage(table, args.data_tables)
            elif name == "joint_directions":
                _joint(table, refs)
            else:
                _oxygen(record, refs)
            found += 1
        if not found:
            raise ValueError(f"No manuscript sensitivity table in {directory}")


if __name__ == "__main__":
    main()
