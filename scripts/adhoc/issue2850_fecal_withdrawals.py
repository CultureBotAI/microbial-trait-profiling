"""Extract the Figure 7 stool cellulose sensitivity from the 548-study core (#2850, 2026-12-12).

Input: an influence-extension directory with its core receipt. Output: TSV on stdout.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

from scipy.stats import binomtest

from mtp.paths import file_sha256

# SHA-256 fingerprints of the published core manifest and analysis protocol.
CORE = (
    "5a445c05f6614e7b4042e8aee407d10c2a7dee3b68f2a4752150c41aad921c98"  # pragma: allowlist secret
)
PROTOCOL = (
    "366857b28d00228c52323fc6c7ed68848c037d09fa06ed15c8f453f553aebfd6"  # pragma: allowlist secret
)
PUBLISHED_EFFECTS = (
    "527748b1be69554e88471d959103c902b9551b55126813ea1da1c70bd0b2c34f"  # pragma: allowlist secret
)
TRAIT = "METPO:2000103|GO:0030245"
FAMILIES = {"NCBITaxon:186803", "NCBITaxon:216572", "NCBITaxon:186803+NCBITaxon:216572"}
COLUMNS = (
    "scope",
    "trait_key",
    "rank",
    "lineage",
    "name",
    "scenario",
    "before_pairs",
    "before_studies",
    "before_effect",
    "after_pairs",
    "after_studies",
    "after_effect",
    "after_positive",
    "after_negative",
    "after_ties",
    "after_p",
    "effect_reduction_percent",
    "lost_pairs",
    "gained_pairs",
    "before_matched_pairs",
    "before_matched_studies",
    "before_matched_effect",
    "after_matched_pairs",
    "after_matched_studies",
    "after_matched_effect",
    "matched_effect_reduction_percent",
)


def extract(directory: Path) -> list[dict[str, str]]:
    receipt = json.loads((directory / "core_consumption.json").read_text())
    provenance_path = directory / "extension_provenance.json"
    provenance = json.loads(provenance_path.read_text())
    effects = directory / "lineage_fraction_effects.tsv"
    if (
        receipt["run_manifest_sha256"] != CORE
        or provenance["core_manifest_sha256"] != CORE
        or provenance["protocol_sha256"] != PROTOCOL
        or provenance["completed"] is not True
        or provenance["reconciliation_mismatches"] != 0
    ):
        raise ValueError("Expected the completed extension on the manuscript phenotype core")
    for path in (effects, provenance_path):
        recorded = [
            entry["sha256"] for entry in receipt["outputs"] if Path(entry["path"]).name == path.name
        ]
        if recorded != [file_sha256(path)]:
            raise ValueError(f"Receipt hash differs for {path.name}")
    effects_hash = file_sha256(effects)
    if effects_hash != provenance["outputs"][effects.name]:
        raise ValueError("Effects differ from the recorded analysis")
    if effects_hash != PUBLISHED_EFFECTS:
        raise ValueError("Full effects table differs from the published 684-row manuscript result")
    with effects.open(newline="", encoding="utf-8") as stream:
        rows = [
            row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["scope"] == "feces"
            and row["trait_key"] == TRAIT
            and (row["rank"] == "genus" or row["lineage"] in FAMILIES)
        ]
    if (
        {r["lineage"] for r in rows if r["rank"] == "family"} != FAMILIES
        or len({r["lineage"] for r in rows if r["rank"] == "genus"}) != 12
        or len(rows) != 15
    ):
        raise ValueError("Incomplete or duplicate stool withdrawal panel")
    for row in rows:
        positive, negative, tied = (
            int(row[f"after_{field}"]) for field in ("positive", "negative", "ties")
        )
        for prefix in ("", "matched_"):
            before = float(row[f"before_{prefix}effect"])
            after = float(row[f"after_{prefix}effect"])
            reported = float(row[f"{prefix}effect_reduction_percent"])
            if not math.isclose(100 * (1 - after / before), reported, rel_tol=1e-12, abs_tol=1e-12):
                raise ValueError(f"{prefix}effect reduction disagrees for {row['scenario']}")
        for unit in ("pairs", "studies"):
            matched = int(row[f"before_matched_{unit}"])
            if matched != int(row[f"after_matched_{unit}"]) or not 0 < matched <= min(
                int(row[f"before_{unit}"]), int(row[f"after_{unit}"])
            ):
                raise ValueError(f"Matched {unit} disagree for {row['scenario']}")
        common_pairs = int(row["before_matched_pairs"])
        if (
            int(row["before_pairs"]) - int(row["lost_pairs"]) != common_pairs
            or int(row["after_pairs"]) - int(row["gained_pairs"]) != common_pairs
        ):
            raise ValueError(f"Matched pairs disagree with gains and losses for {row['scenario']}")
        p = binomtest(positive, positive + negative, p=0.5).pvalue
        if positive + negative + tied != int(row["after_studies"]) or not math.isclose(
            p, float(row["after_p"]), rel_tol=1e-12, abs_tol=0.0
        ):
            raise ValueError(f"Effects or sign-test counts disagree for {row['scenario']}")
    return sorted(rows, key=lambda row: (row["rank"], row["name"]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    rows = extract(parser.parse_args().directory)
    writer = csv.DictWriter(
        sys.stdout, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore"
    )
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
