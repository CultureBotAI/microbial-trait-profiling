"""Contrast variants, list sizes and the enrichment background (#3018)."""

from __future__ import annotations

from dataclasses import replace
from itertools import product
from typing import Any

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from mtp.sensitivity_runs import contrast_variants, enrichment, list_sizes, stage
from mtp.sensitivity_runs.contrasts import population_contrasts, study_t_rows
from mtp.sensitivity_runs.gate import Baseline, GateMismatch
from mtp.sensitivity_runs.inputs import BoundInputs, list_counts, profile_frame
from mtp.sensitivity_runs.ledger import ALL_SITES, FECES

TRAITS = ("t1", "t2", "t3", "t1_copy")
FLIPS = 2_000


def _baseline(
    *, longest: int = 6, zeros: float = 1 / 3, planted: int = 0
) -> tuple[Baseline, dict[tuple[str, str], str]]:
    """Twenty studies of four traits, of which the last repeats the first.

    The first ``planted`` increased lists hold every carrier of the third trait.
    """
    rng = np.random.default_rng(3018)
    matrix = {}
    for number in range(30):
        three = rng.choice(3, size=3, p=[zeros, (1 - zeros) / 2, (1 - zeros) / 2])
        matrix[f"x{number:02}"] = np.asarray([*three, three[0]], dtype=np.int64)
    taxa = [*matrix, "unmatched"]
    reported, sites, sequencing = {}, {}, {}
    for number in range(22):
        study = f"s{min(number, 19):02}"
        pair = (study, f"e{number}")
        sites[pair] = "Feces" if number < 14 else "Saliva"
        sequencing[pair] = "WMS" if number % 3 == 0 else "16S"
        for side in ("inc", "dec"):
            size = int(rng.integers(1, longest + 1))
            chosen = rng.choice(taxa, size=size, replace=False)
            if side == "inc" and number < planted:
                chosen = np.asarray([taxon for taxon, values in matrix.items() if values[2]])
            reported[(*pair, side)] = {str(taxon): "species" for taxon in chosen}
    counts = list_counts(reported, matrix, TRAITS)
    profiles = profile_frame(counts, list(reported), TRAITS)
    inputs = BoundInputs(
        traits=TRAITS,
        labels={trait: f"label {trait}" for trait in TRAITS},
        profiles=profiles,
        screen_profiles=(),
        body_sites=sites,
        conditions=pd.DataFrame(),
        reported=reported,
        matrix=matrix,
        identities={},
        reported_rows=0,
        reported_rows_outside_lists=0,
    )
    return Baseline(inputs, population_contrasts(profiles, TRAITS)), sequencing


def _records(table: pd.DataFrame, **where: str) -> list[dict[str, Any]]:
    rows = [{str(k): v for k, v in row.items()} for row in table.to_dict("records")]
    return [row for row in rows if all(row[key] == value for key, value in where.items())]


@pytest.mark.parametrize("name", [contrast_variants.NAME, list_sizes.NAME, enrichment.NAME])
def test_the_runs_are_opt_in(name: str) -> None:
    assert stage.selected_runs([name]) == [name]
    assert name not in stage.selected_runs(None)


def test_variants_keep_the_declared_comparisons_and_the_released_values() -> None:
    base, sequencing = _baseline()
    table = contrast_variants.build_variants(base, sequencing=sequencing, flips=FLIPS).table
    stool = {pair for pair, site in base.inputs.body_sites.items() if site == "Feces"}
    longer = {
        pair
        for pair in base.pairs.index
        if min(len(base.inputs.reported[(*pair, side)]) for side in ("inc", "dec")) >= 3
    }
    assert 0 < len(longer) < len(base.pairs)
    members = {
        contrast_variants.RELEASED: set(base.pairs.index),
        contrast_variants.SIXTEEN_S: {p for p, kind in sequencing.items() if kind == "16S"},
        contrast_variants.SHOTGUN: {p for p, kind in sequencing.items() if kind == "WMS"},
        contrast_variants.LONGER: longer,
    }
    for (name, kept), population in product(members.items(), (ALL_SITES, FECES)):
        chosen = kept & stool if population == FECES else kept
        expected = study_t_rows(base.pairs.loc[sorted(chosen)], TRAITS).to_dict("records")
        rows = _records(table, row_kind="test", variant=name, population=population)
        assert [row["trait"] for row in rows] == list(TRAITS)
        for row, other in zip(rows, expected, strict=True):
            for column in ("comparisons", "studies", "study_mean_delta_z", "p_value", "q_by"):
                assert row[column] == pytest.approx(other[column], nan_ok=True)


def test_log_ratios_follow_their_definition() -> None:
    base, _sequencing = _baseline()
    inputs = base.inputs
    counts = list_counts(inputs.reported, inputs.matrix, TRAITS)
    logs = {key: np.log(vector + 0.5) for key, vector in counts.items()}
    ratios = {key: value - value.mean() for key, value in logs.items()}
    every = np.vstack([ratios[key] for key in inputs.list_keys])
    result = contrast_variants.log_ratio_contrasts(base)
    for pair in base.pairs.index:
        difference = ratios[(*pair, "inc")] - ratios[(*pair, "dec")]
        expected = difference / every.std(axis=0)
        np.testing.assert_allclose(np.asarray(result.loc[[pair]])[0], expected, atol=1e-12)


def test_log_ratios_without_and_with_only_the_total() -> None:
    base, _sequencing = _baseline()
    counts = list_counts(base.inputs.reported, base.inputs.matrix, TRAITS)

    def centred(vector: np.ndarray[Any, Any]) -> np.ndarray[Any, Any]:
        logs = np.log(vector + 0.5)
        return np.asarray(logs - logs.mean())

    equal, own = {}, {}
    for pair in base.pairs.index:
        up, down = (counts[(*pair, side)].astype(float) for side in ("inc", "dec"))
        pooled = (up + down) / max(up.sum() + down.sum(), 1)
        for side, vector in (("inc", up), ("dec", down)):
            equal[(*pair, side)] = centred(1000 * vector / max(vector.sum(), 1))
            own[(*pair, side)] = centred(pooled * vector.sum())
    for name, values in (
        (contrast_variants.EQUAL_TOTAL, equal),
        (contrast_variants.TOTAL_ONLY, own),
    ):
        spread = np.vstack([values[key] for key in base.inputs.list_keys]).std(axis=0)
        result = contrast_variants.log_ratio_contrasts(base, name)
        for pair in base.pairs.index:
            expected = (values[(*pair, "inc")] - values[(*pair, "dec")]) / spread
            np.testing.assert_allclose(np.asarray(result.loc[[pair]])[0], expected, atol=1e-12)
    with pytest.raises(ValueError, match="Unknown log-ratio variant"):
        contrast_variants.log_ratio_contrasts(base, "other")


def test_every_sign_flip_of_a_small_sample_gives_the_exact_value() -> None:
    values = np.asarray([[1.0, 0.4], [2.0, -0.1], [0.5, 0.3], [1.5, -0.8], [0.7, 0.2]])
    signs = np.asarray(list(product((-1, 1), repeat=5)))
    observed = np.abs(stats.ttest_1samp(values, 0.0).statistic)
    drawn = np.asarray([np.abs(stats.ttest_1samp(values * s[:, None], 0).statistic) for s in signs])
    exact = (drawn >= observed - 1e-9).mean(axis=0)
    family = (drawn.max(axis=1)[:, None] >= observed - 1e-9).mean(axis=0)
    single, largest = contrast_variants.sign_flips(values, flips=40_000)
    np.testing.assert_allclose(single, exact, atol=0.01)
    np.testing.assert_allclose(largest, family, atol=0.01)


def test_identical_traits_share_one_place_in_the_reduced_family() -> None:
    base, sequencing = _baseline()
    assert contrast_variants.identical_traits(base.inputs.matrix, TRAITS) == {"t1_copy": "t1"}
    table = contrast_variants.build_variants(base, sequencing=sequencing, flips=10).table
    copies = _records(table, row_kind=contrast_variants.ROW_DUPLICATE)
    assert [(row["trait"], row["identical_to"]) for row in copies] == [("t1_copy", "t1")]
    rows = _records(table, row_kind="test", variant="released", population=ALL_SITES)
    q_values = {row["trait"]: row["q_by_one_per_group"] for row in rows}
    assert np.isnan(q_values.pop("t1_copy"))
    p_values = [row["p_value"] for row in rows if row["trait"] in q_values]
    expected = stats.false_discovery_control(p_values, method="by")
    np.testing.assert_allclose(list(q_values.values()), expected)
    assert {row["family_size_one_per_group"] for row in rows} == {3}


def test_sequencing_contrast_leaves_out_studies_with_both_types() -> None:
    base, sequencing = _baseline()
    table = contrast_variants.build_variants(base, sequencing=sequencing, flips=10).table
    # Study s19 has comparisons 19 to 21, of which 21 is shotgun.
    row = _records(table, row_kind=contrast_variants.ROW_CONTRAST, population=ALL_SITES)[0]
    assert row["studies"] + row["reference_studies"] == 19
    assert row["comparisons"] + row["reference_comparisons"] == 19


def test_refuses_an_undeclared_sequencing_type() -> None:
    base, sequencing = _baseline()
    sequencing[next(iter(sequencing))] = "PCR"
    with pytest.raises(GateMismatch, match="neither 16S nor shotgun"):
        contrast_variants.build_variants(base, sequencing=sequencing, flips=10)


def test_list_sizes_count_taxa_and_annotations() -> None:
    base, _sequencing = _baseline()
    table = list_sizes.build_list_sizes(base).table
    assert len(table) == 9
    lists = base.inputs.reported
    row = _records(table, population=ALL_SITES, measure=list_sizes.REPORTED)[0]
    up = [len(lists[(*pair, "inc")]) for pair in base.pairs.index]
    down = [len(lists[(*pair, "dec")]) for pair in base.pairs.index]
    assert (row["mean_increased"], row["median_decreased"]) == (np.mean(up), np.median(down))
    ratio = pd.Series(np.log2((np.asarray(up) + 1) / (np.asarray(down) + 1)))
    means = ratio.groupby([study for study, _ in base.pairs.index]).mean()
    assert row["study_mean_log2_ratio"] == pytest.approx(means.mean())
    assert row["p_value"] == pytest.approx(stats.ttest_1samp(means, 0).pvalue)
    annotated = _records(table, population=ALL_SITES, measure=list_sizes.ANNOTATED)[0]
    matrix = base.inputs.matrix
    expected = [
        sum(matrix[taxon].sum() > 0 for taxon in lists[(*pair, "inc")] if taxon in matrix)
        for pair in base.pairs.index
    ]
    assert annotated["mean_increased"] == pytest.approx(np.mean(expected))


def _evidence(base: Baseline) -> pd.DataFrame:
    """Released columns computed one list and trait at a time."""
    matrix, lists = base.inputs.matrix, base.inputs.reported
    carriers = {t: sum(v[i] > 0 for v in matrix.values()) for i, t in enumerate(TRAITS)}
    cells: dict[tuple[Any, ...], tuple[float, float]] = {}
    for key, taxa in lists.items():
        known = [taxon for taxon in taxa if taxon in matrix]
        for place, trait in enumerate(TRAITS):
            if known:
                count = sum(matrix[taxon][place] > 0 for taxon in known)
                p = stats.hypergeom.sf(count - 1, len(matrix), carriers[trait], len(known))
                cells[(*key, trait)] = p, count * len(matrix) / (len(known) * carriers[trait])
    adjusted = stats.false_discovery_control([p for p, _ in cells.values()])
    hits = {
        key
        for (key, (_p, fold)), q in zip(cells.items(), adjusted, strict=True)
        if q <= enrichment.Q_THRESHOLD and fold >= enrichment.MINIMUM_FOLD
    }
    rows = []
    known_pairs = [
        pair
        for pair in base.pairs.index
        if all(set(lists[(*pair, side)]) & set(matrix) for side in ("inc", "dec"))
    ]
    for trait in TRAITS:
        votes: dict[str, int] = {}
        for study, experiment in known_pairs:
            up = (study, experiment, "inc", trait) in hits
            down = (study, experiment, "dec", trait) in hits
            votes[study] = votes.get(study, 0) + int(up) - int(down)
        rows.append(
            {
                "trait": trait,
                "ora_enriched_inc": sum(k[2] == "inc" and k[3] == trait for k in hits),
                "ora_enriched_dec": sum(k[2] == "dec" and k[3] == trait for k in hits),
                "ora_background_m": len(matrix),
                "ora_background_k": carriers[trait],
                "ora_direction_studies_up": sum(v > 0 for v in votes.values()),
                "ora_direction_studies_down": sum(v < 0 for v in votes.values()),
                "ora_direction_studies_tied": sum(v == 0 for v in votes.values()),
            }
        )
    return pd.DataFrame.from_records(rows)


def test_enrichment_returns_the_released_votes_and_restricts_the_background() -> None:
    base, _sequencing = _baseline(zeros=0.8, planted=8)
    evidence = _evidence(base)
    assert evidence["ora_enriched_inc"].tolist()[2] >= 8
    table = enrichment.build_enrichment(base, evidence=evidence).table
    assert table.groupby(["population", "background"]).ngroups == 3
    stool = {
        taxon
        for key, taxa in base.inputs.reported.items()
        if base.inputs.body_sites[key[:2]] == "Feces"
        for taxon in taxa
        if taxon in base.inputs.matrix
    }
    rows = _records(table, population=FECES, background=enrichment.STOOL)
    assert {row["background_taxa"] for row in rows} == {len(stool)}
    # Only stool lists, drawn from only the taxa they report, computed the slow way.
    kept = {
        k: v for k, v in base.inputs.reported.items() if base.inputs.body_sites[k[:2]] == "Feces"
    }
    inputs = replace(
        base.inputs,
        reported=kept,
        matrix={taxon: base.inputs.matrix[taxon] for taxon in stool},
    )
    pairs = base.pairs.loc[[pair for pair in base.pairs.index if (*pair, "inc") in kept]]
    slow = {row["trait"]: row for row in _records(_evidence(Baseline(inputs, pairs)))}
    for row in rows:
        for mine, theirs in enrichment.RELEASED_COLUMNS.items():
            assert row[mine] == slow[row["trait"]][theirs]
    assert len(stool) < len(base.inputs.matrix)
    changed = evidence.assign(ora_enriched_inc=evidence["ora_enriched_inc"] + 1)
    with pytest.raises(GateMismatch, match="ora_enriched_inc"):
        enrichment.build_enrichment(base, evidence=changed)
