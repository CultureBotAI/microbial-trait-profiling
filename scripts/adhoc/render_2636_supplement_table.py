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


def update_methods_table(methods_path: Path, source_path: Path, *, check: bool = False) -> bool:
    raw = methods_path.read_bytes().decode("utf-8")
    normalized = raw.replace("\r\n", "\n").replace("\r", "\n")
    if (
        normalized.count(START) != 1
        or normalized.count(END) != 1
        or normalized.index(START) > normalized.index(END)
    ):
        raise ValueError("The Methods must contain one ordered pair of Table S-4 markers")
    before, section = normalized.split(START)
    _, after = section.split(END)
    updated = f"{before}{START}\n\n{rendered_table(source_path)}\n\n{END}{after}"
    if raw != updated:
        if check:
            return False
        methods_path.write_text(updated, encoding="utf-8", newline="\n")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify the table without editing")
    args = parser.parse_args()
    try:
        ok = update_methods_table(METHODS, SOURCE, check=args.check)
    except ValueError as exc:
        parser.error(str(exc))
    if not ok:
        parser.exit(1, "The Table S-4 Markdown or line endings differ from the primary TSV.\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
