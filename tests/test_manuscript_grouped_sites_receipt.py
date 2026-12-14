"""Check frozen cohort and panel table coverage before comparing manuscript replays (#2861)."""

import json
import runpy
import shutil
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/adhoc/compare_manuscript_grouped_sites.py"
CORRECTED = ROOT / "methods/manuscript-grouped-sites/corrected"


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ("output_sha256", "panel table inventory"),
        ("extra_table", "panel table inventory"),
        ("input_sha256", "cohort input digests"),
        ("input_paired_comparisons", "cohort counts"),
        ("scenario", "revision"),
        ("figS3_selected_after_bh", "figS3_selected_after_bh should be 4"),
    ],
)
def test_refuses_incomplete_receipt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, change: str, reason: str
) -> None:
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    load_receipt = runpy.run_path(str(SCRIPT))["load_receipt"]
    folder = tmp_path / "corrected"
    shutil.copytree(CORRECTED, folder)
    validated = load_receipt(folder, "corrected")
    if change == "output_sha256":
        del validated[change]["figS3_leaves.tsv"]
    elif change == "extra_table":
        validated["output_sha256"]["extra.tsv"] = validated["output_sha256"]["figS3_cells.tsv"]
    elif change == "input_sha256":
        del validated[change]["paired_metadata.tsv"]
    elif change == "scenario":
        validated[change] = "main"
    else:
        validated[change] -= 1
    (folder / "receipt.json").write_text(json.dumps(validated))
    with pytest.raises(ValueError, match=reason):
        load_receipt(folder, "corrected")


@pytest.mark.parametrize(
    ("filename", "column"),
    [
        ("fig2a_display_edges.tsv", "focus_enriched_profile_count"),
        ("fig2a_selected_pairs.tsv", "shared_pattern_rank"),
        ("figS3_cells.tsv", "trait_rank"),
        ("figS3_leaves.tsv", "clustered_heatmap_order"),
    ],
)
def test_requires_rendering_columns_even_when_hashes_match(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, filename: str, column: str
) -> None:
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    script = runpy.run_path(str(SCRIPT))
    folder = tmp_path / "corrected"
    shutil.copytree(CORRECTED, folder)
    path = folder / filename
    frame = pd.read_csv(path, sep="\t").drop(columns=column)
    frame.to_csv(path, sep="\t", index=False)
    receipt_path = folder / "receipt.json"
    receipt = json.loads(receipt_path.read_text())
    receipt["output_sha256"][filename] = script["digest"](path)
    receipt_path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match=rf"missing required columns: .*{column}"):
        script["load_receipt"](folder, "corrected")


@pytest.mark.parametrize("archived", [True, False], ids=["archived-arm", "staged"])
def test_cohort_layout_preserves_input_hash_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, archived: bool
) -> None:
    replay = runpy.run_path(str(SCRIPT.with_name("replay_manuscript_grouped_sites.py")))
    files = {}
    for name in replay["SOURCE_HASHES"]:
        directory = tmp_path
        if archived:
            directory /= (
                "profile_heatmap"
                if name in ("paired_metadata.tsv", "profile_metadata.tsv")
                else "inputs"
            )
        directory.mkdir(exist_ok=True)
        path = directory / name
        path.write_text(name)
        files[name] = path
        monkeypatch.setitem(replay["SOURCE_HASHES"], name, replay["digest"](path))
    assert replay["cohort_inputs"](tmp_path) == files
    files["profile_metadata.tsv"].write_text("changed")
    with pytest.raises(ValueError, match="Input files differ"):
        replay["cohort_inputs"](tmp_path)


@pytest.mark.parametrize("mutation", ["historical", "duplicate"])
def test_rejects_leaves_that_do_not_cover_the_colored_rows(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mutation: str
) -> None:
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    script = runpy.run_path(str(SCRIPT))
    folder = tmp_path / "corrected"
    shutil.copytree(CORRECTED, folder)
    name = "figS3_leaves.tsv"
    path = folder / name
    if mutation == "historical":
        fixture = ROOT / "tests/fixtures/manuscript_grouped_sites/original_figS3_leaves.tsv"
        original = json.loads((CORRECTED.parent / "comparison/comparison.json").read_text())
        assert script["digest"](fixture) == original["replays"]["manuscript"]["output_sha256"][name]
        shutil.copyfile(fixture, path)
    else:
        leaves = pd.read_csv(path, sep="\t")
        pd.concat([leaves, leaves.iloc[:1]]).to_csv(path, sep="\t", index=False)

    leaves = pd.read_csv(path, sep="\t")
    receipt_path = folder / "receipt.json"
    receipt = json.loads(receipt_path.read_text())
    receipt["output_sha256"][name] = script["digest"](path)
    receipt["figS3_rows"] = len(leaves)
    receipt["figS3_clustered"] = int(leaves.included_in_clustering.sum())
    receipt_path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="exactly one leaf for each row with a colored cell"):
        script["load_receipt"](folder, "corrected")


@pytest.mark.parametrize(
    ("flag", "single_leaf"),
    [
        ("displayed_in_heatmap", False),
        ("displayed_in_heatmap", True),
        ("selected_after_bh", False),
        ("included_in_clustering", False),
        ("passes_support", False),
    ],
)
def test_numeric_flags_cannot_be_used_as_row_masks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, flag: str, single_leaf: bool
) -> None:
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    script = runpy.run_path(str(SCRIPT))
    folder = tmp_path / "corrected"
    shutil.copytree(CORRECTED, folder)
    receipt_path = folder / "receipt.json"
    receipt = json.loads(receipt_path.read_text())
    name = "figS3_leaves.tsv" if flag == "included_in_clustering" else "figS3_cells.tsv"
    table_path = folder / name
    data = pd.read_csv(table_path, sep="\t")
    data[flag] = data[flag].astype(int)
    data.to_csv(table_path, sep="\t", index=False)
    receipt["output_sha256"][name] = script["digest"](table_path)
    if single_leaf:
        leaf_path = folder / "figS3_leaves.tsv"
        forged = pd.read_csv(leaf_path, sep="\t").iloc[:1].copy()
        forged["condition_body_site_pair"] = "Activity / lifestyle score | Feces"
        forged.to_csv(leaf_path, sep="\t", index=False)
        receipt["output_sha256"][leaf_path.name] = script["digest"](leaf_path)
        receipt["figS3_rows"] = 1
        receipt["figS3_clustered"] = int(forged.included_in_clustering.sum())
    receipt_path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match=f"{flag} must contain Boolean"):
        script["load_receipt"](folder, "corrected")


def test_hidden_selected_cell_is_rejected(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    script = runpy.run_path(str(SCRIPT))
    folder = tmp_path / "corrected"
    shutil.copytree(CORRECTED, folder)
    path = folder / "figS3_cells.tsv"
    cells = pd.read_csv(path, sep="\t")
    cells.loc[cells.index[cells.selected_after_bh][0], "displayed_in_heatmap"] = False
    cells.to_csv(path, sep="\t", index=False)
    receipt_path = folder / "receipt.json"
    receipt = json.loads(receipt_path.read_text())
    receipt["output_sha256"][path.name] = script["digest"](path)
    receipt["figS3_colored"] = int(cells.displayed_in_heatmap.sum())
    receipt_path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="BH-selected cell that is not displayed"):
        script["load_receipt"](folder, "corrected")
