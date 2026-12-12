"""The gram-stain Sankey binds a verified core run and protects its record (#147)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from mtp import gram_sankey
from mtp.corpus_identity import CorpusIdentity
from mtp.paths import REPO_ROOT, file_sha256
from mtp.workflow.consumers import CoreBundle, open_core_bundle, verify_consumer_record
from mtp.workflow.operations import OPERATIONS, validate_execution_product
from mtp.workflow.runtime import execute_workflow


@pytest.fixture
def bundle(tmp_path: Path) -> CoreBundle:
    fixture = REPO_ROOT / "tests/fixtures/workflow"
    nodes = tmp_path / "nodes.tsv"
    edges = tmp_path / "edges.tsv"
    nodes.write_text(
        (fixture / "merged-kg_nodes.tsv").read_text(encoding="utf-8")
        + "METPO:1000698\tbiolink:PhenotypicQuality\tgram positive\n"
        + "METPO:1000699\tbiolink:PhenotypicQuality\tgram negative\n",
        encoding="utf-8",
    )
    edges.write_text(
        (fixture / "merged-kg_edges.tsv").read_text(encoding="utf-8")
        + "pos\tNCBITaxon:300\tbiolink:has_phenotype\tMETPO:1000698\tfixture:annotation\n"
        + "neg\tNCBITaxon:300\tbiolink:has_phenotype\tMETPO:1000699\tfixture:annotation\n",
        encoding="utf-8",
    )
    run = execute_workflow(
        REPO_ROOT / "workflows/bugsigdb_core.yaml",
        {"raw_dump": fixture / "full_dump.csv", "kg_edges": edges, "kg_nodes": nodes},
        tmp_path / "core",
        OPERATIONS,
        validator=validate_execution_product,
        repository_root=REPO_ROOT,
    )
    return open_core_bundle(Path(run.manifest_path))


def test_a_core_run_binds_the_sankey_and_its_record_is_not_reused(
    bundle: CoreBundle, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def reject_default_identity(*_args: object, **_kwargs: object) -> CorpusIdentity:
        raise AssertionError("A core run consulted the default KG sidecar")

    monkeypatch.setattr(gram_sankey, "corpus_identity", reject_default_identity)
    output = tmp_path / "sankey"
    command = ["--core-run", str(bundle.manifest), "--output-dir", str(output), "--no-figures"]
    assert gram_sankey.main(command) == 0
    assert gram_sankey.main(command) == 0

    record = verify_consumer_record(output / "core_consumption.json")
    assert record.consumer == "mtp.gram_sankey"
    identity = json.loads((output / "corpus_identity.json").read_text(encoding="utf-8"))
    assert identity["matrix"]["path"] == str(bundle.path("count_profiles"))
    assert identity["experiments"]["sha256"] == file_sha256(bundle.path("experiments"))

    before = {path.name: path.read_bytes() for path in output.iterdir()}
    with pytest.raises(ValueError, match="fresh output directory"):
        gram_sankey.main(["--output-dir", str(output), "--no-figures"])
    assert {path.name: path.read_bytes() for path in output.iterdir()} == before


def test_a_core_run_rejects_a_conflicting_input(bundle: CoreBundle, tmp_path: Path) -> None:
    output = tmp_path / "sankey"
    with pytest.raises(ValueError, match="conflicts"):
        gram_sankey.main(
            [
                "--core-run",
                str(bundle.manifest),
                "--profile-input",
                str(tmp_path / "other.tsv"),
                "--output-dir",
                str(output),
            ]
        )
    assert not output.exists()
