"""Rebuild the unified 548-study manuscript claims TSV (#1047, 2026-12-11).

Read the MTP runs archive, retained manuscript tables and analysis bundle.
Write the verified claim rows to stdout after all inputs have been processed.
"""

import argparse
import csv
import sys
from pathlib import Path

from issue1047_cohort_enrichment_ledger import HEADER
from issue1047_cohort_enrichment_ledger import collect as cohort_rows
from issue1047_manuscript_analysis_results import FIELDS
from issue1047_manuscript_analysis_results import collect as result_rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "manuscript", "bundle"):
        p.add_argument(f"--{key}", type=Path, required=True)
    args = p.parse_args()
    if tuple(FIELDS) != HEADER:
        raise ValueError("Claim ledger schemas differ")
    rows = [*cohort_rows(args.archive), *result_rows(args.archive, args.manuscript, args.bundle)]
    if any(len(row) != len(HEADER) for row in rows) or len({r[0] for r in rows}) != len(rows):
        raise ValueError("Duplicate claim ID or invalid row width")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows)


if __name__ == "__main__":
    main()
