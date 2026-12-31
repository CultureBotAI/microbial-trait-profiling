#!/usr/bin/env python3
"""Build ``tables/fig8_trait_shift_vs_ora_342_traits.tsv`` from the 548-study core run (#3006).

Joins the committed 17-column paired-shift and sign-test summary table
(``trait-visualization/archive/manuscript-figs-3-5-s5/slide40_342_union_traits_summary.tsv``)
with the global upper-tail hypergeometric ORA calls and study-level ORA directional sign-test
columns computed from the accepted 548-study Tier 1+2 human case-control phenotype core run
(``run-45e0c71a8fe14187b887a50644283250`` at commit ``358485dd62b804254babe4a9b6d27f0b371205df``).

Every input table is verified by SHA-256 before computation, and the rendered 342-row,
35-column TSV reproduces ``tables/fig8_trait_shift_vs_ora_342_traits.tsv`` byte-for-byte.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import binomtest, ttest_1samp

from mtp.anatomical_15site_cooccurrence import compute_tier12_ora_upper_global
from mtp.anatomical_15site_synthesis import compute_arm_a_and_c
from mtp.enrichment_stats import benjamini_hochberg
from mtp.ora_summary_figures import trait_labels
from mtp.trait_guilds import MEDIADIVE_MARKER

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
DEFAULT_SLIDE40_TSV = (
    REPO_ROOT
    / "trait-visualization/archive/manuscript-figs-3-5-s5/slide40_342_union_traits_summary.tsv"
)
DEFAULT_OUTPUT_TSV = HERE / "tables" / "fig8_trait_shift_vs_ora_342_traits.tsv"

# pragma: allowlist nextline secret
ACCEPTED_CORE_RUN_ID = "run-45e0c71a8fe14187b887a50644283250"
# pragma: allowlist nextline secret
ACCEPTED_CORE_COMMIT = "358485dd62b804254babe4a9b6d27f0b371205df"

# pragma: allowlist nextline secret
SLIDE40_SHA256 = "79c5ce5ebe40c533f219d77deff850fe78c13d9ff1f3b9414ad553ffda11f525"
CORE_STEP_SHA256: dict[str, str] = {
    "steps/count_profiles/derived/study_trait_profiles_wide.tsv": (
        # pragma: allowlist nextline secret
        "35cf3754bad880cd25d72fa5ffa4b50376050781e0bb92de93a553804dc09e24"
    ),
    "steps/ora_profiles/derived/study_trait_profiles_ora_wide.tsv": (
        # pragma: allowlist nextline secret
        "16206b7f85e20988342a377d3255a86ce895b228a5bee75ae1795da9971ece4b"
    ),
    "steps/taxa_matrix/derived/taxa_trait_matrix.tsv": (
        # pragma: allowlist nextline secret
        "6638849b04137de73cad556446a1de024765b2a64301f841386fd9ed7bf389af"
    ),
    "steps/taxa_matrix/derived/taxa_trait_matrix_columns.tsv": (
        # pragma: allowlist nextline secret
        "db8cdc96a95a758d4685807a7eedc9967c468299d83c85c02e5102eb81774cae"
    ),
}
# pragma: allowlist nextline secret
EXPECTED_OUTPUT_SHA256 = "e93272d3efc1c1956ab7218e6b3152aad9f66c43ce7a634ae5f280014514a30c"


def read_verified_bytes(path: Path, expected_sha256: str) -> bytes:
    """Read ``path`` and verify its exact SHA-256 digest."""
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected_sha256:
        raise ValueError(f"SHA-256 mismatch for {path}: expected {expected_sha256}, got {digest}")
    return raw


def check_core_manifest(core_run: Path) -> None:
    """Verify that ``core_run/run.json`` records a completed facultative_union_v1 core run."""
    manifest_path = core_run / "run.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Core run manifest not found: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("status") != "completed":
        raise ValueError(f"Core run {manifest_path} is not completed: {manifest.get('status')!r}")
    policy = manifest.get("trait_key_policy")
    if policy != "facultative_union_v1":
        raise ValueError(f"Expected trait_key_policy='facultative_union_v1', got {policy!r}")


def compute_trait_shift_vs_ora_table(
    slide40_df: pd.DataFrame,
    wide_df: pd.DataFrame,
    ora_df: pd.DataFrame,
    ttm_df: pd.DataFrame,
    cols_path: Path,
    *,
    expected_trait_count: int = 342,
    expected_study_count: int = 548,
) -> pd.DataFrame:
    """Compute the 35-column paired-shift and directional ORA table.

    ORA directional rules (feeding Figures 8B and S7):
    * List-level binary enrichment call: one-tailed upper hypergeometric survival test
      against all unique background BugSigDB taxa in ``ttm_df``, BH-adjusted globally
      across all testable ``(list, trait)`` cells (``BH q <= 0.001`` and ``fold >= 1.5``,
      computed by ``mtp.anatomical_15site_cooccurrence.compute_tier12_ora_upper_global``).
    * List balance (Figure 8B y-axis): ``ora_inc_lists`` and ``ora_dec_lists`` sum binary
      enrichment calls across increased and decreased lists; ``ora_pct_inc_lists`` is
      ``100 * ora_inc_lists / ora_total_lists`` when ``ora_total_lists > 0`` else ``NaN``.
    * Study-level ORA direction (Figure S7): within each study ``s`` with ``m_s`` paired
      comparisons, ``pair_ora_diff = inc_hit - dec_hit`` in ``{-1, 0, +1}`` is summed to
      ``S_{s,t}`` and averaged to ``d_bar_{s,t} = S_{s,t} / m_s``. Studies with
      ``S_{s,t} == 0`` (including unenriched studies and equal ``inc``/``dec`` hit ties)
      are counted in ``ora_studies_tied``, omitted from ``ora_studies_scored`` and
      ``ora_study_pct_up``, and retained as ``0`` in ``ora_study_mean_delta`` across all
      ``expected_study_count`` studies. ``ora_direction_p`` is the two-sided exact
      binomial test of ``ora_studies_up`` out of ``ora_studies_scored`` against ``p = 0.5``
      (``NaN`` when ``ora_studies_scored == 0``, mapped to ``1.0`` for 342-trait BY/BH).
    """
    cols_df = pd.read_csv(cols_path, sep="\t", low_memory=False)
    trait_cols = [
        str(c)
        for c in cols_df["column_id"]
        if c in ora_df.columns and MEDIADIVE_MARKER not in str(c).lower()
    ]
    if len(trait_cols) != expected_trait_count:
        raise ValueError(f"Expected {expected_trait_count} traits, got {len(trait_cols)}")

    labels = trait_labels(cols_path, trait_cols)

    pair_dz, _ = compute_arm_a_and_c(wide_df, trait_cols)
    study_dz = pair_dz.groupby(level="study_id").mean()
    n_studies = len(study_dz)
    if n_studies != expected_study_count:
        raise ValueError(f"Expected {expected_study_count} studies, got {n_studies}")

    study_t_pvals: list[float] = []
    for trait_id in trait_cols:
        vec = study_dz[trait_id].to_numpy(dtype=float)
        if float(np.std(vec, ddof=1)) > 0.0:
            study_t_pvals.append(float(ttest_1samp(vec, 0.0).pvalue))
        else:
            study_t_pvals.append(1.0)

    study_q_by_map = dict(
        zip(
            trait_cols,
            benjamini_hochberg(study_t_pvals, family_size=expected_trait_count, method="by"),
            strict=True,
        )
    )
    study_q_bh_map = dict(
        zip(
            trait_cols,
            benjamini_hochberg(study_t_pvals, family_size=expected_trait_count, method="bh"),
            strict=True,
        )
    )

    ora_sig = compute_tier12_ora_upper_global(ora_df, ttm_df, trait_cols)
    sig_idx = ora_sig.set_index(["study_id", "experiment_id", "inc_dec"])[trait_cols].astype(
        np.int64
    )
    inc_hits = sig_idx.xs("inc", level="inc_dec")
    dec_hits = sig_idx.xs("dec", level="inc_dec")
    if not inc_hits.index.equals(dec_hits.index):
        dec_hits = dec_hits.reindex(inc_hits.index)
    pair_ora_diff = inc_hits - dec_hits

    pair_studies = pair_ora_diff.index.get_level_values("study_id").to_numpy()
    unique_studies, inv_idx = np.unique(pair_studies, return_inverse=True)
    n_ora_studies = len(unique_studies)
    if n_ora_studies != expected_study_count:
        raise ValueError(f"Expected {expected_study_count} ORA studies, got {n_ora_studies}")

    diff_mat = pair_ora_diff[trait_cols].to_numpy(dtype=np.int64)
    study_num_mat = np.zeros((n_ora_studies, len(trait_cols)), dtype=np.int64)
    np.add.at(study_num_mat, inv_idx, diff_mat)
    study_den_arr = np.bincount(inv_idx, minlength=n_ora_studies).astype(float)
    study_mean_arr = (study_num_mat.astype(float) / study_den_arr[:, None]).mean(axis=0)

    ttm_numeric = ttm_df[trait_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    carriers_arr = (ttm_numeric.to_numpy(dtype=float) > 0.0).sum(axis=0)
    inc_tot_arr = inc_hits.to_numpy(dtype=np.int64).sum(axis=0)
    dec_tot_arr = dec_hits.to_numpy(dtype=np.int64).sum(axis=0)

    ora_rows: list[dict[str, Any]] = []
    ora_pvals_held: list[float] = []
    for col_idx, trait_id in enumerate(trait_cols):
        k = int(carriers_arr[col_idx])
        num = study_num_mat[:, col_idx]
        up = int((num > 0).sum()) if k > 0 else 0
        down = int((num < 0).sum()) if k > 0 else 0
        scored = up + down
        p_val = (
            float(binomtest(up, scored, p=0.5, alternative="two-sided").pvalue)
            if scored > 0
            else 1.0
        )
        ora_pvals_held.append(p_val if (k > 0 and scored > 0) else 1.0)
        inc_l = int(inc_tot_arr[col_idx])
        dec_l = int(dec_tot_arr[col_idx])
        tot_l = inc_l + dec_l
        ora_rows.append(
            {
                "trait": trait_id,
                "display_label": labels[trait_id],
                "background_k": k,
                "study_t_q_bh": study_q_bh_map[trait_id],
                "study_t_q_by_recheck": study_q_by_map[trait_id],
                "ora_inc_lists": inc_l,
                "ora_dec_lists": dec_l,
                "ora_total_lists": tot_l,
                "ora_net_lists": inc_l - dec_l,
                "ora_pct_inc_lists": (100.0 * inc_l / tot_l) if tot_l > 0 else np.nan,
                "ora_studies_up": up,
                "ora_studies_down": down,
                "ora_studies_scored": scored,
                "ora_studies_tied": expected_study_count - scored,
                "ora_study_pct_up": (100.0 * up / scored) if scored > 0 else np.nan,
                "ora_study_mean_delta": float(study_mean_arr[col_idx]),
                "ora_direction_p": p_val if scored > 0 else np.nan,
            }
        )

    ora_table = pd.DataFrame(ora_rows)
    ora_table["ora_direction_by_q"] = benjamini_hochberg(
        ora_pvals_held, family_size=expected_trait_count, method="by"
    )
    ora_table["ora_direction_bh_q"] = benjamini_hochberg(
        ora_pvals_held, family_size=expected_trait_count, method="bh"
    )

    merged = slide40_df.merge(ora_table, on="trait", how="inner", validate="one_to_one")
    if len(merged) != expected_trait_count:
        raise ValueError(f"Expected {expected_trait_count} merged rows, got {len(merged)}")
    return merged


def format_table_bytes(df: pd.DataFrame) -> bytes:
    """Serialize ``df`` with 6-decimal floats and LF line endings."""
    buf = io.BytesIO()
    df.to_csv(buf, sep="\t", index=False, float_format="%.6f", lineterminator="\n")
    return buf.getvalue()


def build_verified_table_bytes(
    core_run: Path,
    slide40_path: Path = DEFAULT_SLIDE40_TSV,
) -> bytes:
    """Verify all pinned inputs, compute the 342-trait table, and check output SHA-256."""
    check_core_manifest(core_run)
    s40_raw = read_verified_bytes(slide40_path, SLIDE40_SHA256)
    step_bytes: dict[str, bytes] = {
        rel: read_verified_bytes(core_run / rel, sha) for rel, sha in CORE_STEP_SHA256.items()
    }
    cols_path = core_run / "steps/taxa_matrix/derived/taxa_trait_matrix_columns.tsv"

    df = compute_trait_shift_vs_ora_table(
        slide40_df=pd.read_csv(io.BytesIO(s40_raw), sep="\t"),
        wide_df=pd.read_csv(
            io.BytesIO(step_bytes["steps/count_profiles/derived/study_trait_profiles_wide.tsv"]),
            sep="\t",
            low_memory=False,
        ),
        ora_df=pd.read_csv(
            io.BytesIO(step_bytes["steps/ora_profiles/derived/study_trait_profiles_ora_wide.tsv"]),
            sep="\t",
            low_memory=False,
        ),
        ttm_df=pd.read_csv(
            io.BytesIO(step_bytes["steps/taxa_matrix/derived/taxa_trait_matrix.tsv"]),
            sep="\t",
            low_memory=False,
        ),
        cols_path=cols_path,
    )
    out_bytes = format_table_bytes(df)
    digest = hashlib.sha256(out_bytes).hexdigest()
    if digest != EXPECTED_OUTPUT_SHA256:
        raise ValueError(
            f"Generated table SHA-256 {digest} differs from pinned {EXPECTED_OUTPUT_SHA256}"
        )
    return out_bytes


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--core-run",
        type=Path,
        required=True,
        help=(
            f"Path to the accepted 548-study phenotype core run ({ACCEPTED_CORE_RUN_ID} "
            f"at commit {ACCEPTED_CORE_COMMIT}) containing run.json and steps/."
        ),
    )
    parser.add_argument(
        "--slide40-summary",
        type=Path,
        default=DEFAULT_SLIDE40_TSV,
        help="Path to the committed 17-column slide40_342_union_traits_summary.tsv.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT_TSV,
        help="Destination TSV path for fig8_trait_shift_vs_ora_342_traits.tsv.",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    out_bytes = build_verified_table_bytes(Path(args.core_run), Path(args.slide40_summary))
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(out_bytes)
    print(f"Wrote {out_path} ({len(out_bytes)} bytes, SHA-256 {EXPECTED_OUTPUT_SHA256})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
