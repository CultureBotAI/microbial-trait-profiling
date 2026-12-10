r"""Replay PR #2636's site assignments on the frozen Tier 1+2 data, 2026-12-08.

Run from the current repository root with Python 3.11 and its analysis dependencies.
The figure code must come from PR #2705's original commit before the anatomical fixes.
Set INPUT_ROOT to the archived project root with the eight files named in
cluster_input_checksums.sha256. Each run writes Table S-4 and replay.json to a fresh
output directory. Create the historical source checkout once:

    git worktree add --detach .temp/pr2636-original 96b5f7423b9a6672b46b826bf2106f27114295e0

Then, for example, reproduce the corrected-sites counterfactual:

    PYTHONPATH="$PWD/.temp/pr2636-original/src" uv run python -B \
        scripts/adhoc/replay_2636_anatomical_crosswalk.py --input-root "$INPUT_ROOT" \
        --output-dir .temp/pr2636-replay-sites sites

Use baseline or sites-and-exclusion as the final argument, with distinct output
directories, for the original or leave-one-comparison-out results.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from mtp import anatomical_15site_cooccurrence as sites
from mtp import anatomical_cluster_enrichment as clusters

METADATA = Path("trait-visualization/study_trait_profile_paired_enrichment_metadata.tsv")
FIGURE_DIR = Path("trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence")
CHECKSUMS = Path(__file__).resolve().parents[2] / FIGURE_DIR / "cluster_input_checksums.sha256"
SOURCE_COMMIT = "96b5f7423b9a6672b46b826bf2106f27114295e0"  # pragma: allowlist secret
SITES_SHA256 = (
    "443738315bd2d97e33f4a7ece867f98d7e955b0fbafc3982b9a0618ee7cb800a"  # pragma: allowlist secret
)
CLUSTERS_SHA256 = (
    "cbed8e002c892bb26a2ffdc657aad3cbf99c9611ec0b5edd416688bdf4ad22be"  # pragma: allowlist secret
)
SOURCE_HASHES = {
    Path(sites.__file__): SITES_SHA256,
    Path(clusters.__file__): CLUSTERS_SHA256,
}

# These are experiment-specific overrides, including the three eligible skin
# pairs. Generic "Mucus" and "Mucosa" in other studies require separate evidence.
CORRECTIONS = {
    "bsdb:39469457-5": ("Mucosa of pyloric antrum", "Stomach & esophagus"),
    "bsdb:33565055-1": ("Cheek,Forehead", "Skin"),
    "bsdb:33565055-3": ("Cheek,Forehead", "Skin"),
    "bsdb:33565055-4": ("Cheek,Forehead", "Skin"),
    "bsdb:33879972-2": ("Mucus", "Intestinal & colorectal mucosa"),
    "bsdb:40013792-1": ("Mucosa", "Intestinal & colorectal mucosa"),
}
CORRECTED_TARGETS = {
    "Stomach & esophagus": (16, 4, 4),
    "Oral mucosa & tongue": (62, 19, 18),
    "Skin": (30, 10, 9),
    "Intestinal & colorectal mucosa": (70, 18, 10),
    "Blood, neonatal & multi-site": (28, 8, 7),
}
WITHIN_PATIENT = "bsdb:40013792-1"


def verified_inputs(root: Path) -> list[Path]:
    result = []
    for line in CHECKSUMS.read_text().splitlines():
        expected, filename = line.split(maxsplit=1)
        path = Path(filename)
        with (root / path).open("rb") as handle:
            actual = hashlib.file_digest(handle, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Input checksum mismatch: {path}")
        result.append(path)
    return result


def replay(root: Path, output: Path, scenario: str) -> None:
    for module_path, expected in SOURCE_HASHES.items():
        if hashlib.sha256(module_path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Historical replay requires {module_path.name} from {SOURCE_COMMIT}")
    files = verified_inputs(root)
    output.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=output) as temp:
        scratch = Path(temp)
        for relpath in files:
            (scratch / relpath).parent.mkdir(exist_ok=True, parents=True)
            if relpath != METADATA:
                (scratch / relpath).symlink_to((root / relpath).resolve())

        found: set[str] = set()
        extra_sites: dict[str, str] = {}
        with (
            (root / METADATA).open(newline="") as source,
            (scratch / METADATA).open("w", newline="") as target,
        ):
            reader = csv.DictReader(source, delimiter="\t")
            if reader.fieldnames is None:
                raise ValueError("Paired metadata has no header")
            writer = csv.DictWriter(target, reader.fieldnames, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in reader:
                experiment = row["experiment_id"]
                if scenario != "baseline" and experiment in CORRECTIONS:
                    old_site, region = CORRECTIONS[experiment]
                    if experiment in found or row["body_site"] != old_site:
                        raise ValueError(f"Unexpected source row for {experiment}")
                    found.add(experiment)
                    if scenario == "sites-and-exclusion" and experiment == WITHIN_PATIENT:
                        continue
                    # An internal row identifier lets the unmodified producer
                    # apply this override to the specified experiment only.
                    row["body_site"] = experiment
                    extra_sites[experiment] = region
                writer.writerow(row)
        if scenario != "baseline" and found != set(CORRECTIONS):
            raise ValueError(f"Missing source rows: {set(CORRECTIONS) - found}")

        targets = {} if scenario == "baseline" else CORRECTED_TARGETS.copy()
        if scenario == "sites-and-exclusion":
            targets["Intestinal & colorectal mucosa"] = (68, 17, 9)
        with patch.dict(sites.REGION_MAP, extra_sites), patch.dict(sites.REGION_TARGETS, targets):
            summaries = sites.compute_15site_summaries(scratch)

    table = sites.export_supp_table_tsv(summaries, output)
    traits, _, _, _, metrics = clusters.build_dendrogram_and_metrics(summaries)
    best_k = clusters.select_empirical_k(metrics)
    try:
        clusters.extract_curated_clusters(traits)
    except ValueError as exc:
        curated_status = str(exc)
    else:
        curated_status = "accepted"
    record = {
        "source_revision": SOURCE_COMMIT,
        "scenario": scenario,
        "table_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
        "regions": {s.region: [s.profiles, s.studies, s.diseases] for s in summaries},
        "traits_in_tree_order": traits,
        "admissible_silhouettes": {m.k: m.mean_silhouette for m in metrics if m.admissible},
        "selected_empirical_k": best_k,
        "submitted_curated_partition": curated_status,
    }
    (output / "replay.json").write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    print(f"{scenario}: {record['table_sha256']} | {len(traits)} traits | k={best_k}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("scenario", choices=("baseline", "sites", "sites-and-exclusion"))
    args = parser.parse_args()
    replay(args.input_root.resolve(), args.output_dir.resolve(), args.scenario)
