"""Reconcile the 15 regions and their released cells, then report study-weighted results (#2953)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from mtp.anatomical_15site_cooccurrence import (
    REGION_TARGETS,
    SHARED_14_TRAITS,
    assign_anatomical_regions,
    count_recorded_conditions,
)
from mtp.paths import REPO_ROOT
from mtp.sensitivity_runs.contrasts import (
    TEST_STUDY_T,
    TEST_WELCH,
    family_q_values,
    study_means,
    study_sign_rows,
    study_t_rows,
    welch_rows,
)
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import PairKey
from mtp.sensitivity_runs.runs import RunOutput, _restricted, check_partition
from mtp.trait_screen import TESTED

NAME = "regional_traits"
STOOL = "Feces (stool)"
REGIONAL_TABLE = (
    REPO_ROOT
    / "trait-visualization/trait-profile-investigation"
    / "anatomical-15site-cooccurrence/Table_S_anatomy_15site_three_arm.tsv"
)
CORE_TRAITS = (
    "METPO:1000608",
    "METPO:1000602",
    "METPO:1000603",
    "METPO:1000607",
    "METPO:2000103|GO:0030245",
    "METPO:2000103|GO:0045493",
)
FAMILIES = {
    TEST_STUDY_T: "mt-sensitivity-runs-region-mean",
    TEST_WELCH: "mt-sensitivity-runs-region-welch",
}


def regions(base: Baseline) -> dict[str, frozenset[PairKey]]:
    keys = list(base.pairs.index)
    frame = base.inputs.conditions.loc[keys].reset_index()
    frame["body_site"] = [base.inputs.body_sites[pair] for pair in keys]
    assigned = assign_anatomical_regions(frame)
    result: dict[str, frozenset[PairKey]] = {}
    for name, rows in assigned.groupby("region", sort=False):
        key = str(name)
        actual = (
            2 * len(rows),
            rows.study_id.nunique(),
            count_recorded_conditions(rows.condition),
        )
        if actual != REGION_TARGETS.get(key):
            raise GateMismatch(f"Region population differs for {key}: {actual}")
        result[key] = frozenset(zip(rows.study_id, rows.experiment_id, strict=True))
    check_partition(result, keys)
    if set(result) != set(REGION_TARGETS):
        raise GateMismatch("Missing anatomical region")
    return result


def verify_cells(means: pd.DataFrame, reference: pd.DataFrame) -> None:
    """Check each unique published selection, including both directional vote counts."""
    names = ["anatomical_region", "trait_id"]
    if (
        set(reference.anatomical_region) != set(REGION_TARGETS)
        or not (reference.groupby("anatomical_region").size() == 4).all()
        or reference.duplicated(names).any()
    ):
        raise GateMismatch("Expected four distinct released cells in every region")
    cells = reference.merge(
        means,
        left_on=names,
        right_on=["population", "trait"],
        validate="one_to_one",
        how="left",
        suffixes=("_saved", ""),
    )
    # Match the release writer's round(float, 4), including at rounding boundaries.
    published = cells.comparison_mean_delta_z.map(lambda value: round(float(value), 4))
    if not (
        cells.arm_a_mean_dz.eq(published).all()
        and (cells.arm_c_n_up == cells.studies_up).all()
        and (cells.arm_c_n_scored == cells.studies_up + cells.studies_down).all()
        and (cells.comparisons_saved == cells.comparisons).all()
        and (cells.studies_saved == cells.studies).all()
    ):
        raise GateMismatch("Regional comparisons or votes disagree with the release")


def _contrast(
    base: Baseline, group: frozenset[PairKey], stool: frozenset[PairKey], traits: list[str]
) -> pd.DataFrame:
    shared = {s for s, _ in group} & {s for s, _ in stool}
    left, right = [frozenset(p for p in scope if p[0] not in shared) for scope in (group, stool)]
    a, b = [study_means(_restricted(base.pairs, scope)[traits], traits) for scope in (left, right)]
    results = welch_rows(a, b, traits, comparisons=len(left), reference_comparisons=len(right))
    results["shared_studies_excluded"] = len(shared)
    results["ci95_low"] = results["ci95_high"] = np.nan
    for i, trait in enumerate(traits):
        if results.at[i, "status"] == TESTED:
            interval = stats.ttest_ind(a[trait], b[trait], equal_var=False).confidence_interval(
                0.95
            )
            results.at[i, "ci95_low"], results.at[i, "ci95_high"] = interval.low, interval.high
    return results


def _regional_corrections(table: pd.DataFrame) -> None:
    # Discard helper results for a single population. Each declared family spans 14 regions.
    table["q_by"] = table["q_bh"] = np.nan
    eligible = (table.population != STOOL) & table.trait.isin(CORE_TRAITS)
    for test, family in FAMILIES.items():
        cells = table.loc[eligible & (table.test == test)]
        if len(cells) != len(CORE_TRAITS) * (len(REGION_TARGETS) - 1):
            raise GateMismatch("Incorrect size of regional correction family")
        by, bh = family_q_values(
            [
                p if status == TESTED else None
                for p, status in zip(cells.p_value, cells.status, strict=True)
            ]
        )
        table.loc[cells.index, "q_by"] = by
        table.loc[cells.index, "q_bh"] = bh
        table.loc[cells.index, "correction_family"] = family
        table.loc[cells.index, "family_size"] = len(cells)


def build_regional(base: Baseline) -> RunOutput:
    traits = list(SHARED_14_TRAITS)
    groups = regions(base)
    populations: list[dict[str, Any]] = []
    frames: list[pd.DataFrame] = []
    for name, kept in groups.items():
        pairs = _restricted(base.pairs, kept)[traits]
        means = study_t_rows(pairs, traits)
        profiles = [p for p in base.inputs.screen_profiles if (p.study_id, p.experiment_id) in kept]
        votes = study_sign_rows(profiles, traits).set_index("trait").loc[traits]
        for field in ("studies_up", "studies_down", "studies_tied"):
            means[field] = votes[field].to_numpy()
        means["vote_studies"] = votes.studies.to_numpy()
        means["comparison_mean_delta_z"] = pairs.mean().loc[traits].to_numpy()
        half = (
            stats.t.ppf(0.975, means.studies - 1) * means.study_delta_z_sd / np.sqrt(means.studies)
        )
        means["ci95_low"] = (means.study_mean_delta_z - half).where(means.status == TESTED)
        means["ci95_high"] = (means.study_mean_delta_z + half).where(means.status == TESTED)
        frames.append(means.assign(population=name))
        populations.append(
            {"population": name, "comparisons": len(pairs), "studies": int(means.studies.iloc[0])}
        )
        if name != STOOL:
            frames.append(_contrast(base, kept, groups[STOOL], traits).assign(population=name))
    table = pd.concat(frames, ignore_index=True)
    reference = pd.read_csv(REGIONAL_TABLE, sep="\t")
    verify_cells(table.loc[table.test == TEST_STUDY_T], reference)
    _regional_corrections(table)
    table["trait_label"] = table.trait.map(base.inputs.labels)
    table["run"] = NAME
    return RunOutput(
        table,
        populations,
        {"regions": len(groups), "traits": len(traits), "verified_cells": len(reference)},
    )
