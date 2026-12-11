"""Check observed taxon multiplicities, eligibility and adjusted tails for #263."""

import csv
import gzip
import importlib
import json
from pathlib import Path
from types import ModuleType

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.sparse import csr_matrix
from scipy.stats import false_discovery_control, hypergeom


@pytest.fixture
def bootstrap(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts" / "adhoc"))
    return importlib.import_module("bootstrap263")


def small_inputs() -> tuple[csr_matrix, NDArray[np.int64], NDArray[np.int64], NDArray[np.bool_]]:
    # Taxon A occurs in both first profiles. Taxon B occurs in profiles 0 and 2.
    incidence = csr_matrix([[1, 1, 0, 0, 0], [1, 0, 1, 0, 0], [0, 1, 0, 0, 1], [0, 0, 0, 1, 0]])
    annotations = np.array([[4, 0, 0], [0, 2, 1], [0, 3, 0], [1, 0, 0], [0, 0, 1]])
    return incidence, annotations, (annotations > 0).astype(int), np.ones(3, dtype=bool)


def test_global_weights_and_bh_families(bootstrap: ModuleType) -> None:
    # A and C are sampled twice, across all their occurrences. B and E disappear.
    result = bootstrap.analyze(small_inputs(), np.array([2, 0, 2, 1, 0]))
    np.testing.assert_array_equal(result["family"], [4, 6])

    # All four positive assertion cells are tested. The background contains
    # 23 assertions (17 for trait 0 and six for trait 1 across all profiles).
    q_old = np.full((4, 3), np.nan)
    p_old = hypergeom.sf([7, 7, 5, 0], 23, [17, 17, 6, 17], [8, 14, 14, 1])
    q_old[[0, 1, 1, 3], [0, 0, 1, 0]] = false_discovery_control(p_old, method="bh")
    np.testing.assert_allclose(result["q"][0], q_old, rtol=1e-13, atol=0)

    # Test the full 3-by-2 eligible taxon family, including both k=0 cells.
    # The empty profile and the trait that lost its background stay untested.
    q_taxon = np.full((4, 3), np.nan)
    p_taxon = hypergeom.sf(np.array([[2, 0], [2, 2], [1, 0]]) - 1, 5, [3, 2], [[2], [4], [1]])
    q_taxon[np.ix_([0, 1, 3], [0, 1])] = false_discovery_control(p_taxon, axis=None).reshape(3, 2)
    np.testing.assert_allclose(result["q"][1], q_taxon, rtol=1e-13, atol=0)


def test_two_profile_support_in_both_arms(bootstrap: ModuleType) -> None:
    # Two profiles contain the four rare, well-annotated taxa. The third contains
    # the remaining twenty. Raw assertions and distinct-taxon presence both vary.
    incidence = np.zeros((3, 24), dtype=int)
    incidence[:2, :4] = 1
    incidence[2, 4:] = 1
    annotations = np.zeros((24, 2), dtype=int)
    annotations[:4, 0] = 20
    annotations[4:, 1] = 1
    inputs = (
        csr_matrix(incidence),
        annotations,
        (annotations > 0).astype(int),
        np.array([1, 1], bool),
    )
    result = bootstrap.analyze(inputs, np.ones(24, dtype=int))
    # The two rare-taxon calls have fold 6 in production and fold 180/160
    # in the assertion urn. Only production clears the 1.5 fold threshold.
    production_p = hypergeom.sf(
        np.array([4, 0, 4, 0, 0, 20]) - 1, 24, [4, 20] * 3, [4, 4, 4, 4, 20, 20]
    )
    expected = false_discovery_control(production_p, method="bh").reshape(3, 2)
    np.testing.assert_allclose(result["q"][1], expected, rtol=1e-13, atol=0)
    np.testing.assert_array_equal(
        result["cell_call"][1], [[True, False], [True, False], [False, False]]
    )
    np.testing.assert_array_equal(result["hits"], [[0, 1], [2, 0]])
    np.testing.assert_array_equal(result["rank"], [[0, 0], [1, 0]])


def _write_summary_inputs(
    bootstrap: ModuleType, tmp_path: Path
) -> tuple[list[tuple[str, str, str]], NDArray[np.bool_]]:
    incidence, annotation, presence, _ = small_inputs()
    focal = np.array([False, False, True])
    inputs = incidence, annotation, presence, focal
    baseline = np.ones(5, dtype=int)
    for name, weights, index in (
        ("nominal.npz", baseline, -1),
        ("rep-0000.npz", baseline, 0),
        ("rep-0001.npz", np.array([2, 0, 2, 1, 0]), 1),
    ):
        checkpoint, q, called = bootstrap.analyze(inputs, weights, return_full=True)
        checkpoint.update(seed=bootstrap.SEED, protocol=bootstrap.PROTOCOL, replicate=index)
        if index >= 0:
            checkpoint["distinct_taxa"] = np.count_nonzero(weights)
        bootstrap.write_checkpoint(tmp_path / name, checkpoint, q, called)
    profiles = [("s", "e0", "inc"), ("s", "e0", "dec"), ("s", "e1", "inc"), ("s", "e1", "dec")]
    return profiles, focal


def test_summary_conditions_q_on_eligibility(bootstrap: ModuleType, tmp_path: Path) -> None:
    profiles, focal = _write_summary_inputs(bootstrap, tmp_path)
    with np.load(tmp_path / "full" / "nominal.npz") as payload:
        nominal_q = payload["full_q"]
        assert nominal_q.shape == (2, 4, 3)
    importlib.import_module("bootstrap263_summary").summarize(
        tmp_path, profiles, ["a", "b", "c"], focal, 2
    )
    with gzip.open(tmp_path / "summary" / "profile_trait_q.tsv.gz", "rt") as handle:
        cells = list(csv.DictReader(handle, delimiter="\t"))
    for method, label in enumerate(("assertion", "taxon")):
        row = next(
            r
            for r in cells
            if (r["method"], r["experiment_id"], r["direction"], r["trait"])
            == (label, "e1", "inc", "c")
        )
        assert int(row["tested_replicates"]) == 1
        assert float(row["q_median_when_tested"]) == pytest.approx(nominal_q[method, 2, 2])


@pytest.mark.parametrize("fail_at", ["tables", "pointer"])
def test_summary_publication_and_retry(
    bootstrap: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fail_at: str
) -> None:
    profiles, focal = _write_summary_inputs(bootstrap, tmp_path)
    summarize = importlib.import_module("bootstrap263_summary").summarize
    traits = ["a", "b", "c"]
    public = tmp_path / "summary"
    full = tmp_path / "full-summary"

    def check_generation(reps: int) -> None:
        assert full.resolve() == public.resolve() / "full-summary"
        assert json.loads((public / "summary.json").read_text())["replicates"] == reps
        with np.load(full / "profile_trait_q.npz") as archive:
            assert archive["replicates"].item() == reps
        with (public / "trait_ranks.tsv").open() as stream:
            assert {int(r["replicates"]) for r in csv.DictReader(stream, delimiter="\t")} == {reps}

    summarize(tmp_path, profiles, traits, focal, 1)
    first = public.resolve()
    check_generation(1)
    with monkeypatch.context() as patch:
        if fail_at == "tables":

            def interrupt_tables(stage: Path, *_: object) -> None:
                assert (stage / "full-summary" / "profile_trait_q.npz").is_file()
                raise OSError("interrupted")

            patch.setattr(
                importlib.import_module("bootstrap263_full_summary"),
                "_group_tables",
                interrupt_tables,
            )
        else:

            def interrupt_switch(pointer: Path, target: Path) -> Path:
                assert target == public
                assert (tmp_path / pointer.readlink() / "summary.json").is_file()
                raise OSError("interrupted")

            patch.setattr(Path, "replace", interrupt_switch)
        with pytest.raises(OSError, match="interrupted"):
            summarize(tmp_path, profiles, traits, focal, 2)
    assert public.resolve() == first
    assert list(tmp_path.glob(".bootstrap263-generation-*")) == [first.parent]
    check_generation(1)
    summarize(tmp_path, profiles, traits, focal, 2)
    check_generation(2)
    assert public.resolve() != first
    assert json.loads((first / "summary.json").read_text())["replicates"] == 1


@pytest.mark.parametrize("name", ["summary", "full-summary"])
def test_summary_preserves_existing_directories(
    bootstrap: ModuleType, tmp_path: Path, name: str
) -> None:
    profiles, focal = _write_summary_inputs(bootstrap, tmp_path)
    existing = tmp_path / name
    existing.mkdir()
    unrelated = existing / "existing-result"
    unrelated.write_text("original")
    summarize = importlib.import_module("bootstrap263_summary").summarize
    with pytest.raises(ValueError, match="Preserving existing"):
        summarize(tmp_path, profiles, ["a", "b", "c"], focal, 1)
    assert unrelated.read_text() == "original"
    assert not existing.is_symlink()


def test_first_publication_failure_and_managed_broken_link_recover(
    bootstrap: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    profiles, focal = _write_summary_inputs(bootstrap, tmp_path)
    summarize = importlib.import_module("bootstrap263_summary").summarize
    with monkeypatch.context() as patch:

        def interrupt(pointer: Path, target: Path) -> Path:
            assert pointer.is_symlink()
            assert target == tmp_path / "summary"
            raise OSError("interrupt first publication")

        patch.setattr(Path, "replace", interrupt)
        with pytest.raises(OSError, match="interrupt first"):
            summarize(tmp_path, profiles, ["a", "b", "c"], focal, 1)
    assert not (tmp_path / "full-summary").is_symlink()
    assert not list(tmp_path.glob(".bootstrap263-generation-*"))
    (tmp_path / "summary").symlink_to(".bootstrap263-generation-missing/export")
    summarize(tmp_path, profiles, ["a", "b", "c"], focal, 1)
    assert (tmp_path / "full-summary/profile_trait_q.npz").is_file()


def test_empty_assertion_background_has_no_tests(bootstrap: ModuleType) -> None:
    counts = np.zeros((2, 3), dtype=int)
    q, called, rank, hits, family = bootstrap.arm(
        counts, counts.sum(axis=1), counts.sum(axis=0), 0, True
    )
    assert np.isnan(q).all()
    assert not called.any()
    assert not rank.any()
    assert not hits.any()
    assert family == 0


def test_replicate_seed_independent_of_run_order(bootstrap: ModuleType, tmp_path: Path) -> None:
    inputs = small_inputs()
    for run, order in (("first", (0, 3)), ("second", (3, 0))):
        out = tmp_path / run
        out.mkdir()
        bootstrap.worker_init(inputs, out)
        for index in order:
            assert bootstrap.run_rep(index) == index
    for index in (0, 3):
        path = f"rep-{index:04d}.npz"
        rng = np.random.default_rng(np.random.SeedSequence([bootstrap.SEED, index]))
        weights = np.bincount(rng.integers(5, size=5), minlength=5)
        expected = bootstrap.analyze(inputs, weights)
        with (
            np.load(tmp_path / "first" / path) as first,
            np.load(tmp_path / "second" / path) as second,
        ):
            for field, value in expected.items():
                np.testing.assert_array_equal(first[field], value)
                np.testing.assert_array_equal(second[field], value)
