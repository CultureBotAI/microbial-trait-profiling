"""Compare a saved manuscript's headline numbers with the evidence ledger (#2854, 2026-12-11).

Read a Google Docs JSON snapshot and claims.tsv. Emit only locations, values,
claim IDs and verdicts. Match each reported number once within its paragraph.
"""

import argparse
import csv
import json
import re
import sys
from decimal import Decimal
from pathlib import Path

# A single placeholder captures the printed value. Context disambiguates repeated counts.
CHECKS = {
    "The corpus contains": (
        ("cohort.studies", "contains {} human"),
        ("cohort.pairs", "with {} disease-versus-healthy"),
        ("cohort.lists", "giving {} taxon lists"),
        ("s4.stool.studies", "site ({} studies"),
        ("s4.stool.comparisons", "studies, {} comparisons), followed by saliva"),
    ),
    "Figure 2B.": (
        ("ora.tests", "({} tests:"),
        ("cohort.traits", "\N{MULTIPLICATION SIGN} {} traits"),
    ),
    "Figure 3.": (
        ("composition-corr-active", "across {} active"),
        ("composition-corr-study", "Pearson r = {} across"),
    ),
    "Figure 4A.": (("ora.calls", "The {} significant"), ("ora.active_traits", "across {} active")),
    "Figure 4B.": (("ora.active_lists", "Active lists ({} of"),),
    "The size of the convergent set": (
        ("bootstrap.replicates", "replacement {} times"),
        ("bootstrap.lignin_active", "lignin breakdown did so in {}."),
        ("composition-ora-rank", "Spearman \N{GREEK SMALL LETTER RHO} = {}"),
    ),
    "Table S-4.": (
        ("s4.primary.all_arms", "holds for {} of the"),
        ("s4.primary.rows", "of the {} selections"),
        ("s4.sensitivity.all_arms", "and for {} of"),
        ("s4.sensitivity.studies", "excluded ({} studies"),
    ),
    "Figure S5.": (
        ("coverage-taxa", "one of {} unique"),
        ("coverage-annotated", "grey dots; n = {})"),
        ("coverage-unannotated", "open red circles; n = {})"),
    ),
    "Taxonomic provenance explains": (
        ("cellulose-two-families", "{}% of the signed"),
        ("cellulose-lachnospiraceae", "Lachnospiraceae ({}%)"),
        ("cellulose-oscillospiraceae", "Oscillospiraceae ({}%)"),
        ("cellulose-largest-genus", "no single genus contributes more than {}%"),
        ("cellulose-two-families-removed", "removing both families eliminates {}%"),
        ("cellulose-residual-p", "residual nominal p = {}"),
    ),
}
DIFFERENT_METHOD = {"cellulose-two-families-removed", "cellulose-residual-p"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot", type=Path)
    p.add_argument("ledger", type=Path)
    args = p.parse_args()
    body = json.loads(args.snapshot.read_text())["body"]["content"]
    paragraphs = [
        (
            node.get("startIndex", 0),
            "".join(
                e.get("textRun", {}).get("content", "") for e in node["paragraph"]["elements"]
            ).strip(),
        )
        for node in body
        if "paragraph" in node
    ]
    with args.ledger.open(newline="") as stream:
        claims = {r["claim_id"]: r["value"] for r in csv.DictReader(stream, delimiter="\t")}
    rows = []
    for anchor, checks in CHECKS.items():
        [(offset, paragraph)] = [(i, s) for i, s in paragraphs if s.startswith(anchor)]
        for key, context in checks:
            before, after = context.split("{}")
            pattern = re.escape(before) + r"(\d+(?:,\d{3})*(?:\.\d+)?)" + re.escape(after)
            [display] = re.findall(pattern, paragraph)
            stated, evidence = Decimal(display.replace(",", "")), Decimal(claims[key])
            if key in DIFFERENT_METHOD:
                verdict = "withdrawal definition unresolved (#2850)"
            elif key == "cellulose-largest-genus":
                verdict = (
                    "within stated ceiling"
                    if evidence <= stated
                    else "exceeds stated ceiling (#2850)"
                )
            else:
                verdict = "matches" if stated == evidence else "differs"
            rows.append((key, offset, anchor, display, claims[key], verdict))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        (
            "claim_id",
            "paragraph_start_utf16",
            "paragraph_anchor",
            "printed_value",
            "evidence_value",
            "comparison",
        )
    )
    writer.writerows(rows)


if __name__ == "__main__":
    main()
