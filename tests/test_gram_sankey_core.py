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
    monkeypatch.setattr(gram_sankey, "read_bugsigdb_vintage", reject_default_identity)
    output = tmp_path / "sankey"
    command = ["--core-run", str(bundle.manifest), "--output-dir", str(output), "--no-figures"]
    assert gram_sankey.main(command) == 0
    assert gram_sankey.main(command) == 0

    record = verify_consumer_record(output / "core_consumption.json")
    assert record.consumer == "mtp.gram_sankey"
    identity = json.loads((output / "corpus_identity.json").read_text(encoding="utf-8"))
    assert identity["matrix"]["path"] == str(bundle.path("count_profiles"))
    assert identity["experiments"]["sha256"] == file_sha256(bundle.path("experiments"))
    assert identity["bugsigdb_vintage"] == "fixture-629"

    before = {path.name: path.read_bytes() for path in output.iterdir()}
    with pytest.raises(ValueError, match="fresh output directory"):
        gram_sankey.main(["--output-dir", str(output), "--no-figures"])
    assert {path.name: path.read_bytes() for path in output.iterdir()} == before


@pytest.mark.parametrize("failure", ["receipt", "promotion", "retirement"])
@pytest.mark.parametrize("rerun", [False, True])
def test_failed_publication_preserves_previous_generation(
    bundle: CoreBundle, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str, rerun: bool
) -> None:
    from mtp.workflow import consumers

    output = tmp_path / "sankey"
    command = ["--core-run", str(bundle.manifest), "--output-dir", str(output), "--no-figures"]
    if rerun:
        assert gram_sankey.main(command) == 0
        (output / "notes").write_text("keep", encoding="utf-8")
    before = {p.name: p.read_bytes() for p in output.glob("*")}
    if failure == "receipt":

        def fail_receipt(*_args: object, **_kwargs: object) -> None:
            raise OSError("receipt failure")

        monkeypatch.setattr(consumers, "write_consumer_record", fail_receipt)
    else:
        replace = Path.replace

        def fail_promotion(path: Path, target: Path) -> Path:
            if failure == "retirement" and target.name == "previous" and path.parent == output:
                raise OSError("retirement failure")
            if (
                failure == "promotion"
                and target == output / "core_consumption.json"
                and path.parent.name.endswith(".partial")
            ):
                raise OSError("promotion failure")
            return replace(path, target)

        monkeypatch.setattr(Path, "replace", fail_promotion)
    with pytest.raises(OSError, match=f"{failure} failure"):
        gram_sankey.main([*command, "--min-studies", "97"])
    assert {p.name: p.read_bytes() for p in output.glob("*")} == before
    if rerun:
        assert (
            verify_consumer_record(output / "core_consumption.json").consumer == "mtp.gram_sankey"
        )


def test_receipt_writers_share_the_publication_lock(bundle: CoreBundle, tmp_path: Path) -> None:
    from mtp.workflow.consumers import consumer_publication, write_consumer_record

    output = tmp_path / "sankey"
    output.mkdir()
    receipt = output / "core_consumption.json"
    command = ["--core-run", str(bundle.manifest), "--output-dir", str(output), "--no-figures"]
    other = output / "other.tsv"
    other.write_text("other output\n", encoding="utf-8")
    with consumer_publication(receipt, "mtp.gram_sankey"):
        with pytest.raises(FileExistsError):
            write_consumer_record(bundle, receipt, consumer="mtp.trait_screen", outputs=[other])
        with pytest.raises(FileExistsError):
            gram_sankey.main(command)
    assert list(output.iterdir()) == [other]
    assert gram_sankey.main(command) == 0
    with pytest.raises(ValueError, match=r"belongs to mtp\.gram_sankey"):
        write_consumer_record(bundle, receipt, consumer="mtp.trait_screen", outputs=[other])
    assert verify_consumer_record(receipt).consumer == "mtp.gram_sankey"


@pytest.mark.parametrize("product", ["count_profiles", "experiments", "source_identity"])
def test_snapshot_is_bound_to_verified_input(
    bundle: CoreBundle, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, product: str
) -> None:
    from mtp.workflow import consumers

    target = bundle.path(product)
    original = Path.read_bytes

    def changed_bytes(path: Path) -> bytes:
        return original(path) + (b"\n" if path == target else b"")

    def verified(*_args: object, **_kwargs: object) -> CoreBundle:
        monkeypatch.setattr(Path, "read_bytes", changed_bytes)
        return bundle

    monkeypatch.setattr(consumers, "open_core_bundle", verified)
    output = tmp_path / "sankey"
    with pytest.raises(ValueError, match=f"verified core artifact: {product}"):
        gram_sankey.main(
            ["--core-run", str(bundle.manifest), "--output-dir", str(output), "--no-figures"]
        )
    assert not output.exists()


def test_map_writers_preserve_sankey_identity(
    bundle: CoreBundle, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from mtp import guild_maps, table1_trait_maps

    output = tmp_path / "sankey"
    args = ["--core-run", str(bundle.manifest), "--output-dir", str(output)]
    assert gram_sankey.main([*args, "--no-figures"]) == 0
    before = {p.name: p.read_bytes() for p in output.iterdir()}
    for module in (guild_maps, table1_trait_maps):
        monkeypatch.setattr("sys.argv", [module.__name__, *args])
        with pytest.raises(ValueError, match=r"belongs to mtp\.gram_sankey"):
            module.main()
        assert {p.name: p.read_bytes() for p in output.iterdir()} == before
        assert (
            verify_consumer_record(output / "core_consumption.json").consumer == "mtp.gram_sankey"
        )


@pytest.mark.parametrize("rerun", [False, True])
def test_shared_receipt_failure_allows_retry(
    bundle: CoreBundle, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, rerun: bool
) -> None:
    from mtp.workflow.consumers import write_consumer_record

    output = tmp_path / "consumer"
    output.mkdir()
    result = output / "result.tsv"
    result.write_text("analysis\n", encoding="utf-8")
    receipt = output / "core_consumption.json"

    def publish() -> Path:
        return write_consumer_record(bundle, receipt, consumer="test", outputs=[result])

    if rerun:
        publish()
    before = {p.name: p.read_bytes() for p in output.iterdir()}
    replace = Path.replace

    def fail_once(source: Path, target: Path) -> Path:
        if target == receipt and source.parent.name != ".core_consumption.json.previous":
            raise OSError("receipt promotion failed")
        return replace(source, target)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "replace", fail_once)
        with pytest.raises(OSError, match="receipt promotion failed"):
            publish()
    assert {p.name: p.read_bytes() for p in output.iterdir()} == before
    assert verify_consumer_record(publish()).consumer == "test"


def test_core_run_respects_foreign_receipt(bundle: CoreBundle, tmp_path: Path) -> None:
    output = tmp_path / "sankey"
    command = ["--core-run", str(bundle.manifest), "--output-dir", str(output), "--no-figures"]
    assert gram_sankey.main(command) == 0
    receipt = output / "core_consumption.json"
    data = json.loads(receipt.read_bytes())
    data["consumer"] = "mtp.trait_screen"
    receipt.write_text(json.dumps(data), encoding="utf-8")
    before = {p.name: p.read_bytes() for p in output.iterdir()}
    with pytest.raises(ValueError, match=r"belongs to mtp\.trait_screen"):
        gram_sankey.main(command)
    assert {p.name: p.read_bytes() for p in output.iterdir()} == before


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
