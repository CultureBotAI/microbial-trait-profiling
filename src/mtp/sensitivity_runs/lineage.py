"""Re-read the archived exclusion scenarios at equal study weight (#2952, run 5)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from mtp.contribution_inputs import load_base, rows
from mtp.native_taxon_influence import reconstruct
from mtp.sensitivity_runs.contrasts import population_contrasts, study_t_rows
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import Identity, profile_frame
from mtp.sensitivity_runs.runs import RunOutput, _restricted
from mtp.taxon_influence import scope_keys
from mtp.three_test_table.reader import CompletedTable
from mtp.three_test_table.stage import _inventory

NAME = "lineage_exclusions"
FAMILY = "mt-sensitivity-runs-study-t"


def archived_inputs(bundle: CompletedTable, extra: dict[Path, Identity]) -> tuple[Path, list[str]]:
    """Bind the exact arm's files before using a scenario name to address any of them."""
    root = Path(bundle.sources.arms["noel"].manifest_path).parent / "table1_taxon_influence"

    def bind(path: Path) -> None:
        identity = _inventory(path)
        if identity["sha256"] != bundle.sources.expected_digest(path):
            raise GateMismatch(f"Archived lineage input differs from the bound arm: {path.name}")
        extra[path] = identity

    for filename in ("scenarios.tsv", "manifest.json", "native_composition.tsv.gz"):
        bind(root / filename)
    scenarios = ["baseline"]
    for row in rows(root / "scenarios.tsv"):
        if row["status"] == "run":
            name = row["scenario"]
            if not name.startswith("exclude_") or Path(name).name != name or name in scenarios:
                raise GateMismatch(f"Unexpected or duplicate lineage scenario: {name!r}")
            scenarios.append(name)
    if len(scenarios) == 1:
        raise GateMismatch("No lineage exclusions declared")
    for scenario in scenarios:
        for filename in ("profile_counts.tsv.gz", "removed_source_counts.tsv.gz"):
            bind(root / scenario.replace(":", "_") / filename)
    return root, scenarios


def check_archived_means(pairs: pd.DataFrame, saved: pd.DataFrame) -> None:
    """An exact family and the comparison-weighted archived calculation must agree."""
    if not saved.index.is_unique or set(saved.index) != set(pairs.columns):
        raise GateMismatch("Missing or duplicate archived lineage trait")
    if not (
        (saved["pairs"] == len(pairs)).all()
        and (saved["studies"] == pairs.index.get_level_values("study_id").nunique()).all()
        and np.allclose(
            pairs.mean().to_numpy(),
            saved.loc[pairs.columns, "effect"].to_numpy(),
            rtol=1e-9,
            atol=1e-11,
        )
    ):
        raise GateMismatch("Reconstructed lineage shifts differ from the archived comparisons")


def build_lineage(
    baseline: Baseline, *, bundle: CompletedTable, root: Path, scenarios: list[str]
) -> RunOutput:
    """Reconstruct all traits from the sparse removals; the saved profile subset is a check."""
    product = bundle.sources.product
    base = load_base(
        product("count_profiles"),
        product("experiments"),
        product("reported_taxa"),
        product("taxa_matrix"),
    )
    traits = list(baseline.inputs.traits)
    keys = baseline.inputs.list_keys
    if set(base.profiles) != set(keys) or base.columns != traits:
        raise GateMismatch("Lineage reconstruction has a different population or family")
    scopes = json.loads((root / "manifest.json").read_bytes())["protocol"]["scopes"]
    members = {scope["id"]: frozenset(k[:2] for k in scope_keys(base, scope)) for scope in scopes}
    archived = pd.read_csv(root / "native_composition.tsv.gz", sep="\t")
    if (
        len(members) != len(scopes)
        or set(archived.scope) != set(members)
        or set(archived.scenario) != set(scenarios)
        or members.get("pooled") != frozenset(baseline.pairs.index)
    ):
        raise GateMismatch("Archived scenarios or scopes differ from their declaration")
    saved = archived.set_index(["scenario", "scope", "trait_key"]).sort_index()
    cells: list[pd.DataFrame] = []
    populations: list[dict[str, Any]] = []
    for scenario in scenarios:
        restored = reconstruct(base, root / scenario.replace(":", "_"))
        counts = {
            key: np.array([row[t] for t in traits], dtype=np.int64) for key, row in restored.items()
        }
        profiles = profile_frame(counts, keys, traits)
        pooled = population_contrasts(profiles, traits)
        if scenario == "baseline" and not np.allclose(
            pooled.loc[baseline.pairs.index], baseline.pairs, rtol=1e-10, atol=1e-12
        ):
            raise GateMismatch("Lineage baseline differs from the released paired shifts")
        for scope, kept in members.items():
            subset = profiles.loc[[k[:2] in kept for k in keys]].reset_index(drop=True)
            local = pooled if scope == "pooled" else population_contrasts(subset, traits)
            reference = saved.loc[(scenario, scope), :]
            check_archived_means(local, reference)
            # The manuscript also reads the stool subset on the common all-list scale.
            on_full = _restricted(pooled, kept)
            rows_t = study_t_rows(local, traits)
            rows_t["study_mean_delta_z_all_lists"] = (
                on_full.groupby(level="study_id").mean().mean().loc[traits].to_numpy()
            )
            rows_t["archived_comparison_mean_delta_z"] = reference.loc[traits, "effect"].to_numpy()
            rows_t["comparison_mean_delta_z_all_lists"] = on_full.mean().loc[traits].to_numpy()
            rows_t["trait_label"] = [baseline.inputs.labels[t] for t in traits]
            cells.append(
                rows_t.assign(
                    run=NAME,
                    scenario=scenario,
                    population=scope,
                    z_basis="refitted_within_scope",
                    correction_family=FAMILY,
                    family_size=len(traits),
                )
            )
            populations.append(
                {
                    "scenario": scenario,
                    "population": scope,
                    "comparisons": len(kept),
                    "studies": len({key[0] for key in kept}),
                }
            )
    return RunOutput(
        pd.concat(cells, ignore_index=True),
        populations,
        {
            "scenarios_including_baseline": len(scenarios),
            "scopes": len(members),
            "traits": len(traits),
            "verified_archived_means": len(saved),
        },
    )
