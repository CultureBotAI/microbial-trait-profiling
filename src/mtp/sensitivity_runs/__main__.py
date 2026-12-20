"""Run declared sensitivity runs of the paired contrast and the study sign test.

The runs are bound to one pinned completed three-test table. Nothing is written
unless the rebuild from the bound sources equals the released tables.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from mtp.sensitivity_runs.runs import RUNS
from mtp.sensitivity_runs.stage import run_sensitivity


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--three-test-run", type=Path, required=True)
    parser.add_argument("--three-test-sha256", required=True)
    parser.add_argument("--comparison-run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--family-size",
        type=int,
        required=True,
        help="declared number of traits in the correction family; must equal the bound run",
    )
    parser.add_argument(
        "--run",
        action="append",
        choices=sorted(RUNS),
        help="a declared run to publish; repeat to name several (default: every declared run)",
    )
    parser.add_argument("--code-commit")
    args = parser.parse_args(argv)
    if args.family_size < 1:
        parser.error("--family-size must be positive")
    records = run_sensitivity(
        args.three_test_run,
        args.comparison_run,
        args.output,
        expected_sha256=args.three_test_sha256,
        family_size=args.family_size,
        runs=args.run,
        code_commit=args.code_commit,
    )
    for name, record in records.items():
        print(f"{record['run_id']}: {name}; gate {record['gate']['status']}; {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
