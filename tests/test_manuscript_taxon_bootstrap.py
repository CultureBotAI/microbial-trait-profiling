"""Regression checks for the 548-study manuscript bootstrap (#2773)."""

import csv
import importlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import numpy as np
import pytest


def test_manuscript_activity_counts_single_profile_hits(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    manuscript = importlib.import_module("bootstrap2773")
    traits = sorted(manuscript.CONVERGENT | manuscript.REFERENCE)
    shape = (2, len(traits))
    nominal = {"hits": np.ones(shape, dtype=int)}
    inactive = np.ones(shape, dtype=int)
    inactive[1, traits.index("METPO:1000608")] = 0
    stats = manuscript.manuscript_activity(tmp_path, traits, nominal, [nominal, {"hits": inactive}])
    assert stats["taxon"]["original_traits_active_every_draw"] == len(traits) - 1
    assert stats["assertion"]["groups"]["convergent"]["replicates_with_every_feature_active"] == 2
    assert stats["taxon"]["groups"]["reference"]["replicates_with_every_feature_active"] == 1
    with (tmp_path / "feature_activity.tsv").open() as handle:
        table = list(csv.DictReader(handle, delimiter="\t"))
    row = next(r for r in table if r["trait"] == "METPO:1000608" and r["method"] == "taxon")
    assert row["nominal_called_profiles"] == row["replicates_with_any_call"] == "1"


def test_historical_and_primary_outputs_cannot_be_mixed(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    historical = importlib.import_module("bootstrap263")
    primary = importlib.import_module("bootstrap2773")
    np.savez(tmp_path / "nominal.npz", protocol=historical.PROTOCOL, seed=historical.SEED)
    with pytest.raises(ValueError, match="another cohort"):
        historical.verify_output_cohort(tmp_path, primary.PROTOCOL, primary.SEED)


def test_competing_cohorts_cannot_claim_the_same_fresh_directory(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    historical = importlib.import_module("bootstrap263")
    primary = importlib.import_module("bootstrap2773")
    contenders = [(historical.PROTOCOL, historical.SEED), (primary.PROTOCOL, primary.SEED)]
    at_link = Barrier(2)
    real_link = os.link

    def concurrent_link(source: str, destination: Path) -> None:
        at_link.wait(timeout=10)
        real_link(source, destination)

    monkeypatch.setattr(os, "link", concurrent_link)
    with ThreadPoolExecutor(max_workers=2) as pool:
        attempts = [
            pool.submit(historical.verify_output_cohort, tmp_path, *cohort, initialize=True)
            for cohort in contenders
        ]
    winners = [
        cohort
        for cohort, attempt in zip(contenders, attempts, strict=True)
        if attempt.exception() is None
    ]
    assert len(winners) == 1
    for attempt in attempts:
        if attempt.exception() is not None:
            with pytest.raises(ValueError, match="another cohort"):
                attempt.result()
    protocol, seed = winners[0]
    assert json.loads((tmp_path / "bootstrap-cohort.json").read_text()) == {
        "protocol": protocol,
        "seed": seed,
    }
    historical.verify_output_cohort(tmp_path, protocol, seed, initialize=True)


@pytest.mark.parametrize("existing", ["small", "full", "both"])
def test_legacy_nominal_can_be_adopted_only_by_its_own_cohort(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, existing: str
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    historical = importlib.import_module("bootstrap263")
    primary = importlib.import_module("bootstrap2773")
    if existing in ("small", "both"):
        np.savez(tmp_path / "nominal.npz", protocol=primary.PROTOCOL, seed=primary.SEED)
    if existing in ("full", "both"):
        (tmp_path / "full").mkdir()
        np.savez(tmp_path / "full/nominal.npz", protocol=primary.PROTOCOL, seed=primary.SEED)
    with pytest.raises(ValueError, match="another cohort"):
        historical.verify_output_cohort(
            tmp_path, historical.PROTOCOL, historical.SEED, initialize=True
        )
    assert not (tmp_path / "bootstrap-cohort.json").exists()
    historical.verify_output_cohort(tmp_path, primary.PROTOCOL, primary.SEED, initialize=True)
    assert (tmp_path / "bootstrap-cohort.json").is_file()
    if existing == "full":
        with pytest.raises(FileNotFoundError, match="nominal check"):
            historical.verify_output_cohort(tmp_path, primary.PROTOCOL, primary.SEED)


def test_unidentified_preexisting_replicates_are_preserved(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    historical = importlib.import_module("bootstrap263")
    orphan = tmp_path / "rep-0000.npz"
    orphan.write_bytes(b"original")
    with pytest.raises(ValueError, match="no nominal identity"):
        historical.verify_output_cohort(
            tmp_path, historical.PROTOCOL, historical.SEED, initialize=True
        )
    assert orphan.read_bytes() == b"original"
    assert not (tmp_path / "bootstrap-cohort.json").exists()
