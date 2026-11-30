"""Does three-group oxygen co-enrichment track annotation depth? A test of #2506.

The oxygen-group Sankeys (#2464) find 183 profiles ORA-enriched for all three oxygen groups
(aerobe guild, merged facultative column, anaerobe guild). Oxygen preferences largely
exclude each other at the taxon level, so the hypothesis is that some of this
co-enrichment reflects how well a signature's taxa are annotated, not oxygen preference:
taxa that carry many curated labels make a profile clear the per-trait hypergeometric
threshold for many traits at once.

Three checks, on the same inputs and group definitions as the Sankeys:

1. Association. A profile's annotation depth (mean non-MediaDive labels per reported taxon,
   from the ORA profile matrix) and its total number of significant traits, by the number
   of oxygen groups it is enriched for (0 to 3), with Spearman correlations.
2. Conditional null. Keep each profile's total number of significant traits K and each
   trait's overall hit rate, and redraw which K traits each profile is enriched for
   (weighted sampling without replacement, Gumbel top-k). If co-enrichment were only a
   matter of how many traits a profile clears, the observed counts would sit inside the
   null distribution.
3. Stratification. The share of profiles enriched for all three groups within quartiles of
   annotation depth.

These describe annotation and ORA calls on reported taxon signatures, not organism
abundance or physiology; the null is an approximation that ignores trait correlations
other than through hit counts.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from mtp.guild_sankeys import (
    COLUMN_METADATA_NAME,
    EXPERIMENTS_NAME,
    OraInput,
    OxygenGroup,
    check_complete,
    enriched_profiles,
    load_ora,
    oxygen_groups,
    read_header,
    read_term_names,
    sha256,
)
from mtp.paths import DERIVED_DATA_DIR
from mtp.trait_guilds import retained_trait_columns
from mtp.trait_key_policy import read_recorded_member_ids

DEFAULT_OUTPUT_DIR = DERIVED_DATA_DIR / "oxygen_coenrichment"
PROFILE_MATRIX_NAME = "study_trait_profiles_ora_wide.tsv"
PROVENANCE_NAME = "oxygen_coenrichment_provenance.json"
REPORT_NAME = "oxygen_coenrichment_report.md"
PERMUTATIONS = 1000
# Curveball chain: sweeps discarded before the first draw, and sweeps between draws (#2516)
BURN_IN_SWEEPS = 200
THIN_SWEEPS = 10
SEED = 2506
PROFILE_KEY = ("study_id", "experiment_id", "inc_dec")


def annotation_depth(profile_matrix: pd.DataFrame) -> pd.DataFrame:
    """profile_id, taxa_count, labels and depth (labels per reported taxon) per profile.

    Labels count every retained (non-MediaDive) trait a profile's taxa carry; the ORA tests
    the same columns.
    """
    header = list(profile_matrix.columns)
    _, columns, _ = retained_trait_columns(header)
    if "taxa_count" not in header:
        msg = "the profile matrix has no taxa_count column"
        raise ValueError(msg)
    counts = profile_matrix[columns].apply(pd.to_numeric, errors="raise")
    taxa = pd.to_numeric(profile_matrix["taxa_count"], errors="raise")
    if (taxa <= 0).any():
        msg = f"{int((taxa <= 0).sum())} profiles report no taxa"
        raise ValueError(msg)
    frame = pd.DataFrame(
        {
            "profile_id": profile_matrix[list(PROFILE_KEY)].astype(str).agg("|".join, axis=1),
            "taxa_count": taxa.astype(int),
            "labels": counts.sum(axis=1).astype(int),
        }
    )
    frame["depth"] = frame["labels"] / frame["taxa_count"]
    return frame


@dataclass(frozen=True)
class ProfileTable:
    """One row per ORA profile: depth, total significant traits, and group membership."""

    frame: pd.DataFrame  # profile_id, taxa_count, labels, depth, hits, <group keys>, n_groups
    groups: tuple[str, ...]


def profile_table(
    ora: OraInput, groups: Sequence[OxygenGroup], depth: pd.DataFrame
) -> ProfileTable:
    """Join the ORA profiles to their depth; every ORA profile must have a matrix row."""
    frame = ora.profiles[["profile_id"]].merge(depth, on="profile_id", how="left")
    missing = int(frame["depth"].isna().sum())
    if missing:
        msg = f"{missing} ORA profiles have no row in the profile matrix"
        raise ValueError(msg)
    hits = ora.hits.groupby("profile_id").size()
    frame["hits"] = frame["profile_id"].map(hits).fillna(0).astype(int)
    keys = []
    for group in groups:
        frame[group.key] = frame["profile_id"].isin(enriched_profiles(ora, group))
        keys.append(group.key)
    frame["n_groups"] = frame[keys].sum(axis=1).astype(int)
    return ProfileTable(frame=frame, groups=tuple(keys))


def association(table: ProfileTable) -> tuple[pd.DataFrame, dict[str, float]]:
    """Medians by number of groups enriched, and Spearman correlations with it."""
    frame = table.frame
    by_groups = (
        frame.groupby("n_groups")
        .agg(
            profiles=("profile_id", "size"),
            median_depth=("depth", "median"),
            median_taxa=("taxa_count", "median"),
            median_hits=("hits", "median"),
        )
        .reindex(range(len(table.groups) + 1), fill_value=0)
        .reset_index()
    )
    found: dict[str, float] = {}
    for column in ("depth", "hits", "taxa_count"):
        if frame[column].nunique() < 2 or frame["n_groups"].nunique() < 2:
            # Undefined for a constant input; recorded as such rather than warned about
            found[f"spearman_{column}_rho"] = float("nan")
            found[f"spearman_{column}_p"] = float("nan")
            continue
        rho, p = stats.spearmanr(frame[column], frame["n_groups"])
        found[f"spearman_{column}_rho"] = float(rho)
        found[f"spearman_{column}_p"] = float(p)
    return by_groups, found


def combinations(groups: Sequence[str]) -> list[tuple[str, ...]]:
    """Every pair of groups and all of them together."""
    pairs = [(a, b) for i, a in enumerate(groups) for b in groups[i + 1 :]]
    return [*pairs, tuple(groups)]


def observed_counts(table: ProfileTable) -> dict[str, int]:
    frame = table.frame
    return {
        "+".join(combo): int(frame[list(combo)].all(axis=1).sum())
        for combo in combinations(table.groups)
    }


def hit_rows(ora: OraInput, table: ProfileTable) -> tuple[list[set[int]], list[str]]:
    """Each profile's significant traits as a set of trait indices, in table order."""
    traits = sorted(ora.tested_traits)
    index = {trait: i for i, trait in enumerate(traits)}
    by_profile: dict[str, set[int]] = {}
    for profile, trait in zip(ora.hits["profile_id"], ora.hits["trait"], strict=True):
        by_profile.setdefault(profile, set()).add(index[trait])
    return [set(by_profile.get(p, set())) for p in table.frame["profile_id"]], traits


def curveball_sweep(rows: list[set[int]], rng: np.random.Generator) -> None:
    """One curveball sweep (Strona et al. 2014): pair the rows at random and, in each pair,
    reshuffle the traits only one of the two holds. Every row keeps its number of traits and
    every trait its number of rows, so the profile x trait matrix keeps both margins."""
    order = rng.permutation(len(rows))
    for a, b in zip(order[0::2], order[1::2], strict=False):
        first, second = rows[a], rows[b]
        only_first, only_second = first - second, second - first
        if not only_first or not only_second:
            continue
        pool = sorted(only_first | only_second)
        rng.shuffle(pool)
        shared = first & second
        rows[a] = shared | set(pool[: len(only_first)])
        rows[b] = shared | set(pool[len(only_first) :])


def null_counts(
    ora: OraInput,
    groups: Sequence[OxygenGroup],
    table: ProfileTable,
    draws: int,
    seed: int,
    burn_in: int = BURN_IN_SWEEPS,
    thin: int = THIN_SWEEPS,
) -> pd.DataFrame:
    """Co-enrichment counts in matrices that keep every profile's number of significant
    traits and every trait's number of significant profiles (#2516).

    A curveball chain starts from the observed matrix, runs ``burn_in`` sweeps, then
    records one draw every ``thin`` sweeps. A group counts as enriched in a profile when
    any of its terms is drawn there.
    """
    rows, traits = hit_rows(ora, table)
    index = {trait: i for i, trait in enumerate(traits)}
    members = {g.key: frozenset(index[t] for t in g.terms) for g in groups}
    combos = combinations([g.key for g in groups])
    active = [row for row in rows if row]
    rng = np.random.default_rng(seed)
    for _ in range(burn_in):
        curveball_sweep(active, rng)
    found = []
    for _ in range(draws):
        for _ in range(thin):
            curveball_sweep(active, rng)
        enriched = [{g for g, cols in members.items() if row & cols} for row in active]
        found.append(
            {"+".join(combo): sum(set(combo) <= hit for hit in enriched) for combo in combos}
        )
    return pd.DataFrame(found)


def compare(observed: Mapping[str, int], null: pd.DataFrame) -> pd.DataFrame:
    """Observed count, the null's mean and 95% interval, their ratio, and empirical p-values
    for the observed count being at least, or at most, the null's (#2519)."""
    rows = []
    for name, count in observed.items():
        values = null[name].to_numpy()
        rows.append(
            {
                "groups": name,
                "observed": count,
                "null_mean": float(values.mean()),
                "null_low": float(np.percentile(values, 2.5)),
                "null_high": float(np.percentile(values, 97.5)),
                "ratio": float(count / values.mean()) if values.mean() > 0 else float("nan"),
                "p_greater": float((1 + (values >= count).sum()) / (1 + len(values))),
                "p_less": float((1 + (values <= count).sum()) / (1 + len(values))),
            }
        )
    return pd.DataFrame(rows)


def by_depth_quartile(table: ProfileTable) -> pd.DataFrame:
    """Share of profiles enriched for all groups, and for none, by depth quartile."""
    frame = table.frame.copy()
    # Quartiles of the depth ranks: tied depths would leave quantile edges that coincide
    frame["depth_quartile"] = pd.qcut(frame["depth"].rank(method="first"), 4, labels=[1, 2, 3, 4])
    every = len(table.groups)
    return (
        frame.groupby("depth_quartile", observed=True)
        .agg(
            profiles=("profile_id", "size"),
            depth_low=("depth", "min"),
            depth_high=("depth", "max"),
            all_groups=("n_groups", lambda s: int((s == every).sum())),
            no_group=("n_groups", lambda s: int((s == 0).sum())),
        )
        .assign(all_groups_share=lambda f: f["all_groups"] / f["profiles"])
        .reset_index()
    )


def markdown_table(frame: pd.DataFrame, float_format: str) -> str:
    """A pipe table, floats formatted with ``float_format``, without an extra dependency."""

    def cell(value: Any) -> str:
        return format(value, float_format) if isinstance(value, float) else str(value)

    header = "| " + " | ".join(str(c) for c in frame.columns) + " |"
    rule = "|" + "|".join("---" for _ in frame.columns) + "|"
    rows = ["| " + " | ".join(cell(v) for v in row) + " |" for row in frame.itertuples(index=False)]
    return "\n".join([header, rule, *rows])


def by_size_and_depth(table: ProfileTable) -> pd.DataFrame:
    """All-group share by taxa-count tercile and depth quartile: whether depth matters once
    signature size is held roughly fixed (#2517)."""
    frame = table.frame.copy()
    frame["taxa_tercile"] = pd.qcut(frame["taxa_count"].rank(method="first"), 3, labels=[1, 2, 3])
    frame["depth_quartile"] = pd.qcut(frame["depth"].rank(method="first"), 4, labels=[1, 2, 3, 4])
    every = len(table.groups)
    return (
        frame.groupby(["taxa_tercile", "depth_quartile"], observed=True)
        .agg(
            profiles=("profile_id", "size"),
            taxa_low=("taxa_count", "min"),
            taxa_high=("taxa_count", "max"),
            all_groups=("n_groups", lambda s: int((s == every).sum())),
        )
        .assign(all_groups_share=lambda f: f["all_groups"] / f["profiles"])
        .reset_index()
    )


CORRELATION_NAMES = {
    "spearman_depth_rho": "annotation depth, Spearman rho",
    "spearman_depth_p": "annotation depth, p",
    "spearman_hits_rho": "significant traits, Spearman rho",
    "spearman_hits_p": "significant traits, p",
    "spearman_taxa_count_rho": "taxa count, Spearman rho",
    "spearman_taxa_count_p": "taxa count, p",
}


def report(
    by_groups: pd.DataFrame,
    correlations: Mapping[str, float],
    comparison: pd.DataFrame,
    quartiles: pd.DataFrame,
    permutations: int,
    size_depth: pd.DataFrame | None = None,
) -> str:
    """The run's tables as Markdown, with the reading rule the issue set."""
    lines = [
        "# Oxygen co-enrichment and annotation depth (#2506)",
        "",
        "Generated by `just oxygen-coenrichment`; numbers describe profile-level ORA calls on",
        "reported taxon signatures, not organism abundance. Depth = mean non-MediaDive labels per",
        "reported taxon.",
        "",
        "## Profiles by number of oxygen groups enriched",
        "",
        markdown_table(by_groups, ".2f"),
        "",
        "## Spearman correlations with the number of groups enriched",
        "",
        *(
            f"- {CORRELATION_NAMES.get(name, name)}: {value:.3g}"
            for name, value in correlations.items()
        ),
        "",
        f"## Conditional null ({permutations} draws keeping every profile's and every trait's"
        " number of significant calls)",
        "",
        markdown_table(comparison, ".3g"),
        "",
        "## All-group co-enrichment by depth quartile",
        "",
        markdown_table(quartiles, ".3g"),
        "",
        *(
            [
                "## All-group share by taxa-count tercile and depth quartile",
                "",
                markdown_table(size_depth, ".3g"),
                "",
            ]
            if size_depth is not None
            else []
        ),
    ]
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--enrichment", type=Path, required=True)
    parser.add_argument(
        "--profile-matrix", type=Path, help=f"Default: {PROFILE_MATRIX_NAME} beside --enrichment"
    )
    parser.add_argument("--experiments", type=Path)
    parser.add_argument("--column-metadata", type=Path)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--permutations", type=int, default=PERMUTATIONS, help="Null draws")
    parser.add_argument(
        "--burn-in", type=int, default=BURN_IN_SWEEPS, help="Curveball sweeps before the first draw"
    )
    parser.add_argument(
        "--thin", type=int, default=THIN_SWEEPS, help="Curveball sweeps between draws"
    )
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--code-commit", default="")
    return parser


OUTPUT_NAMES = (
    "by_groups.tsv",
    "null_comparison.tsv",
    "by_depth_quartile.tsv",
    "by_size_and_depth.tsv",
    "profiles.tsv",
    REPORT_NAME,
    PROVENANCE_NAME,
)


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    enrichment: Path = args.enrichment
    inputs = {
        "enrichment": enrichment,
        "profile_matrix": args.profile_matrix or enrichment.with_name(PROFILE_MATRIX_NAME),
        "experiments": args.experiments or enrichment.with_name(EXPERIMENTS_NAME),
        "column_metadata": args.column_metadata or enrichment.with_name(COLUMN_METADATA_NAME),
    }
    output_dir: Path = args.output_dir
    present = [p.name for p in output_dir.iterdir()] if output_dir.exists() else []
    foreign = [name for name in present if name not in OUTPUT_NAMES and name != ".DS_Store"]
    if foreign or (present and not args.overwrite):
        print(
            f"{output_dir} holds {present}; pass --overwrite (only this module's files)",
            file=sys.stderr,
        )
        return 2
    if args.permutations < 1 or args.burn_in < 0 or args.thin < 1:
        print("--permutations and --thin must be at least 1, --burn-in at least 0", file=sys.stderr)
        return 2

    header = read_header(enrichment)
    column_metadata = inputs["column_metadata"]
    groups = oxygen_groups(
        read_recorded_member_ids(column_metadata), read_term_names(column_metadata)
    )
    ora = load_ora(enrichment, inputs["experiments"])
    check_complete(ora, header, groups)
    matrix = pd.read_csv(inputs["profile_matrix"], sep="\t", dtype=str, keep_default_na=False)
    table = profile_table(ora, groups, annotation_depth(matrix))
    by_groups, correlations = association(table)
    observed = observed_counts(table)
    null = null_counts(ora, groups, table, args.permutations, args.seed, args.burn_in, args.thin)
    comparison = compare(observed, null)
    quartiles = by_depth_quartile(table)
    size_depth = by_size_and_depth(table)

    output_dir.mkdir(parents=True, exist_ok=True)
    for name in present:
        (output_dir / name).unlink()
    by_groups.to_csv(output_dir / "by_groups.tsv", sep="\t", index=False)
    comparison.to_csv(output_dir / "null_comparison.tsv", sep="\t", index=False)
    quartiles.to_csv(output_dir / "by_depth_quartile.tsv", sep="\t", index=False)
    size_depth.to_csv(output_dir / "by_size_and_depth.tsv", sep="\t", index=False)
    table.frame.to_csv(output_dir / "profiles.tsv", sep="\t", index=False)
    (output_dir / REPORT_NAME).write_text(
        report(by_groups, correlations, comparison, quartiles, args.permutations, size_depth),
        encoding="utf-8",
    )
    outputs = [output_dir / name for name in OUTPUT_NAMES if name != PROVENANCE_NAME]
    provenance: dict[str, Any] = {
        "code_commit": args.code_commit,
        "script_sha256": sha256(Path(__file__).resolve()),
        "inputs": {
            name: {"path": str(path.resolve()), "sha256": sha256(path)}
            for name, path in inputs.items()
        },
        "groups": [{"key": g.key, "label": g.label, "terms": list(g.terms)} for g in groups],
        "ora_thresholds": {"q": header["Stat-Threshold"], "fold": header["Min-Fold"]},
        "null": {
            "method": "curveball, both margins fixed",
            "draws": args.permutations,
            "burn_in_sweeps": args.burn_in,
            "thin_sweeps": args.thin,
            "seed": args.seed,
        },
        "versions": {
            name: importlib.metadata.version(name) for name in ("numpy", "pandas", "scipy")
        },
        "observed": observed,
        "correlations": correlations,
        "outputs": {path.name: sha256(path) for path in outputs},
    }
    (output_dir / PROVENANCE_NAME).write_text(
        json.dumps(provenance, indent=1) + "\n", encoding="utf-8"
    )
    print((output_dir / REPORT_NAME).read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
