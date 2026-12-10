"""Render the Table S-4 TSV into its marked manuscript section for PR #2636 (2026-12-08).

Reads the primary regional summary and replaces only the table between the HTML
comments in the Methods file. Use --check to verify the committed rendering.
"""

import argparse
import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUTPUT = REPO / "trait-visualization/trait-profile-investigation/anatomical-15site-cooccurrence"
SOURCE = OUTPUT / "Table_S_anatomy_15site_three_arm.tsv"
METHODS = REPO / "methods/anatomical_15site_cooccurrence_and_supp.md"
START = "<!-- table-s4:start -->"
END = "<!-- table-s4:end -->"


def rendered_table(source: Path) -> str:
    header = (
        "| Anatomical region | Pairs (studies) | Oxygen symbol | Direction and rank | Trait | "
        "Arm A mean Δz | Arm C %↑ (up/scored) | Arm B ORA (inc/dec) | Concordance |"
    )
    lines = [header, "| --- | ---: | --- | --- | --- | ---: | ---: | ---: | --- |"]
    with source.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            cells = [
                row["anatomical_region"],
                f"{row['comparisons']} ({row['studies']})",
                row["oxygen_symbol"],
                row["direction_rank"],
                row["trait_label"],
                f"{float(row['arm_a_mean_dz']):+.4f}",
                (
                    f"{float(row['arm_c_study_pct_up']):.1f}% "
                    f"({row['arm_c_n_up']}/{row['arm_c_n_scored']})"
                ),
                f"{row['arm_b_ora_inc']}/{row['arm_b_ora_dec']}",
                row["concordance"],
            ]
            lines.append("| " + " | ".join(cell.replace("|", "\\|") for cell in cells) + " |")
    if len(lines) == 2:
        raise ValueError(f"No regional calls in {source}")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify the table without editing")
    args = parser.parse_args()
    original = METHODS.read_text(encoding="utf-8")
    if (
        original.count(START) != 1
        or original.count(END) != 1
        or original.index(START) > original.index(END)
    ):
        parser.error("The Methods must contain one ordered pair of Table S-4 markers")
    before, section = original.split(START)
    _, after = section.split(END)
    updated = f"{before}{START}\n\n{rendered_table(SOURCE)}\n\n{END}{after}"
    if original != updated:
        if args.check:
            parser.exit(1, "The Table S-4 Markdown differs from the primary TSV.\n")
        METHODS.write_text(updated, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
