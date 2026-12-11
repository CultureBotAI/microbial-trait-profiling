"""Regression checks for the 548-study manuscript bootstrap (#2773)."""

import csv
import importlib
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import numpy as np
import pytest
from scipy.sparse import csr_matrix


def test_manuscript_activity_counts_single_profile_hits(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    manuscript = importlib.import_module("bootstrap2773")
    traits = sorted(manuscript.CONVERGENT | manuscript.REFERENCE)
    shape = (2, len(traits))
    nominal = {"hits": np.ones(shape, dtype=int)}
    nominal["hits"][0, traits.index("METPO:2000103|GO:0046274")] = 0
    inactive = np.ones(shape, dtype=int)
    inactive[1, traits.index("METPO:1000608")] = 0
    stats = manuscript.manuscript_activity(tmp_path, traits, nominal, [nominal, {"hits": inactive}])
    assert stats["taxon"]["original_traits_active_every_draw"] == len(traits) - 1
    group = stats["assertion"]["groups"]["convergent"]
    assert group["nominal_active_features"] == 8
    assert group["replicates_with_every_feature_active"] == 1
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


def test_manuscript_resume_checks_the_full_payload(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    historical = importlib.import_module("bootstrap263")
    primary = importlib.import_module("bootstrap2773")
    incidence = csr_matrix(np.eye(2, dtype=int))
    annotations = np.ones((2, 1), dtype=int)
    inputs = (incidence, annotations, annotations, np.array([True]))
    record, q, called = historical.analyze(inputs, np.ones(2, dtype=int), return_full=True)
    record.update(protocol=primary.PROTOCOL, seed=primary.SEED, replicate=0, distinct_taxa=2)
    historical.write_checkpoint(tmp_path / "rep-0000.npz", record, q, called)
    monkeypatch.setattr(historical, "worker_inputs", inputs, raising=False)
    monkeypatch.setattr(historical, "worker_out", tmp_path, raising=False)
    monkeypatch.setattr(historical, "worker_protocol", primary.PROTOCOL, raising=False)
    monkeypatch.setattr(historical, "worker_seed", primary.SEED, raising=False)
    assert historical.run_rep(0) == 0
    assert historical.run_rep(0) == 0
    np.savez(tmp_path / "full/rep-0000.npz", protocol=historical.PROTOCOL, seed=historical.SEED)
    with pytest.raises(ValueError, match="SHA-256"):
        historical.run_rep(0)


@pytest.mark.parametrize("module", ["bootstrap263", "bootstrap2773"])
def test_invalid_check_inputs_leave_the_directory_unclaimed(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, module: str
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    driver = importlib.import_module(module)
    missing = str(tmp_path / "missing")
    out = tmp_path / "output"
    arguments = (
        [missing, missing, str(out)]
        if module == "bootstrap263"
        else [missing, str(out), "--steps", missing]
    )
    monkeypatch.setattr(sys, "argv", [module, "check", *arguments])
    with pytest.raises(FileNotFoundError):
        driver.main()
    assert not (out / "bootstrap-cohort.json").exists()


def test_interrupted_receipt_preserves_the_previous_json(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    engine = importlib.import_module("bootstrap263")
    record = {"protocol": engine.PROTOCOL, "seed": engine.SEED, "replicate": -1}
    q = np.ones((2, 1, 1))
    engine.publish_nominal(tmp_path, record, q, q < 0.001, {"complete": True})
    with pytest.raises(ValueError, match="Out of range float"):
        engine.publish_nominal(tmp_path, record, q, q < 0.001, {"invalid": float("nan")})
    assert json.loads((tmp_path / "nominal-check.json").read_text()) == {"complete": True}


def test_verifier_rejects_consistent_but_incorrect_manuscript_seed(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    verifier = importlib.import_module("verify2773_manuscript_bootstrap")
    (tmp_path / "full-summary").mkdir()
    for member in ("nominal.npz", "full-summary/profile_trait_q.npz"):
        np.savez(
            tmp_path / member, method=["assertion", "taxon"], protocol=verifier.PROTOCOL, seed=1
        )
    monkeypatch.setattr(sys, "argv", ["verify", str(tmp_path), str(tmp_path), str(tmp_path)])
    with pytest.raises(AssertionError):
        verifier.main()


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
    if existing != "both":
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
