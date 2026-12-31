"""How long the increased and decreased lists are, by body site (#3018)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from mtp.sensitivity_runs.conditions import CONFIDENCE
from mtp.sensitivity_runs.contrasts import MISSING, family_q_values
from mtp.sensitivity_runs.gate import Baseline
from mtp.sensitivity_runs.inputs import PairKey
from mtp.sensitivity_runs.ledger import ALL_SITES
from mtp.sensitivity_runs.runs import RunOutput, _population, site_partition

NAME = "list_sizes"
FAMILY = "mt-sensitivity-runs-list-sizes"
REPORTED = "reported_taxa"
ANNOTATED = "annotated_taxa"
TOTAL = "annotation_total"
MEASURES = (REPORTED, ANNOTATED, TOTAL)
TIE = 1e-12


def measure_lists(baseline: Baseline) -> pd.DataFrame:
    """The three sizes of every list, one row per comparison and one column per side."""
    inputs = baseline.inputs
    records = []
    for study, experiment in baseline.pairs.index:
        row: dict[str, Any] = {"study_id": study, "experiment_id": experiment}
        for side in ("inc", "dec"):
            taxa = inputs.reported[study, experiment, side]
            totals = [int(inputs.matrix[t].sum()) for t in taxa if t in inputs.matrix]
            row[f"{REPORTED}:{side}"] = len(taxa)
            row[f"{ANNOTATED}:{side}"] = sum(total > 0 for total in totals)
            row[f"{TOTAL}:{side}"] = sum(totals)
        records.append(row)
    return pd.DataFrame.from_records(records).set_index(["study_id", "experiment_id"])


def size_row(sizes: pd.DataFrame, measure: str) -> dict[str, Any]:
    """Medians per list, and the study-level log2 ratio of increased to decreased."""
    up, down = (sizes[f"{measure}:{side}"].to_numpy(dtype=float) for side in ("inc", "dec"))
    ratio = pd.Series(np.log2((up + 1) / (down + 1)), index=sizes.index)
    means = ratio.groupby(level="study_id").mean().to_numpy()
    longer, shorter = int((means > TIE).sum()), int((means < -TIE).sum())
    testable = len(means) >= 2 and float(np.std(means, ddof=1)) > TIE
    test = stats.ttest_1samp(means, 0.0) if testable else None
    interval = test.confidence_interval(CONFIDENCE) if test else None
    return {
        "measure": measure,
        "comparisons": len(sizes),
        "studies": len(means),
        "median_increased": float(np.median(up)) if len(up) else MISSING,
        "median_decreased": float(np.median(down)) if len(down) else MISSING,
        "mean_increased": float(up.mean()) if len(up) else MISSING,
        "mean_decreased": float(down.mean()) if len(down) else MISSING,
        "comparisons_increased_longer": int((up > down).sum()),
        "comparisons_decreased_longer": int((up < down).sum()),
        "studies_increased_longer": longer,
        "studies_decreased_longer": shorter,
        "study_mean_log2_ratio": float(means.mean()) if len(means) else MISSING,
        "interval_low": float(interval.low) if interval else MISSING,
        "interval_high": float(interval.high) if interval else MISSING,
        "p_value": float(test.pvalue) if test else MISSING,
        "sign_p_value": (
            float(stats.binomtest(longer, longer + shorter).pvalue) if longer + shorter else MISSING
        ),
    }


def build_list_sizes(baseline: Baseline) -> RunOutput:
    """Sizes for all sites, for stool and for the other sites."""
    whole: frozenset[PairKey] = frozenset(baseline.pairs.index)
    scopes = {
        ALL_SITES: whole,
        **site_partition(baseline.pairs.index, baseline.inputs.body_sites),
    }
    sizes = measure_lists(baseline)
    records = []
    for name, kept in scopes.items():
        chosen = sizes.loc[[pair in kept for pair in sizes.index]]
        records += [
            {"run": NAME, "population": name, **size_row(chosen, measure)} for measure in MEASURES
        ]
    table = pd.DataFrame.from_records(records)
    for prefix in ("", "sign_"):
        held = [None if pd.isna(p) else float(p) for p in table[f"{prefix}p_value"]]
        table[f"{prefix}q_by"], table[f"{prefix}q_bh"] = family_q_values(held)
    table["correction_family"], table["family_size"] = FAMILY, len(table)
    return RunOutput(
        table,
        [
            _population(name, f"comparisons of {name}", kept, len(whole))
            for name, kept in scopes.items()
        ],
        {"measures": len(MEASURES)},
    )
