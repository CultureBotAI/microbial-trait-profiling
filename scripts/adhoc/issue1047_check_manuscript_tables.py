"""Check the six exported manuscript tables against the 548-study inputs (#1047, 2026-12-11).

Read a DOCX, the tier12 phenotype trait summary, ORA discoveries and regional S-4
TSV. Write a machine-readable inventory to stdout. Preserve the draft privately.
"""

import argparse
import csv
import hashlib
import io
import json
import re
import sys
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import median

from bootstrap2773_inputs import ARM_SHA256
from manuscript_snapshot_2882 import tables, verify_historical_docx
from verify_reexported_inventory_2882 import verify_contents

from mtp.paths import file_sha256
from mtp.quoted_results import OraCalls
from mtp.trait_guilds import TABLE1_TRAITS

MINUS = "\N{MINUS SIGN}"
AGREEMENT = {
    "★ (3/3)": "★ A+B+C",
    "2/3 (A+C)": "A+C",
    "1/3 (A; C tied)": "A (C tied)",
    "2/3 (A+B; C tied)": "A+B (C tied)",
}


def check_ora_caption(caption, calls):
    rule = re.search(r"\bORA\s*\(BH q ≤ ([\d.]+) and fold enrichment ≥ ([\d.]+)\b", caption)
    if not rule or (Decimal(rule[1]), Decimal(rule[2])) != (
        Decimal(calls.p_threshold),
        Decimal(calls.fold),
    ):
        raise ValueError("Table 1 caption ORA rule differs from the primary release thresholds")


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(
            csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t")
        )


def numbers(cell):
    return re.findall(r"[+-]?\d+(?:\.\d+)?", cell.replace(MINUS, "-"))


def validate_cell(table, key, shown, expected):
    values = [Decimal(v) for v in numbers(shown)]
    if len(values) != len(expected):
        raise ValueError(f"Unrecognized {table} cell for {key}: {shown}")
    for value, source in zip(values, expected, strict=True):
        reference = Decimal(str(source))
        if reference.quantize(Decimal(1).scaleb(value.as_tuple().exponent)) != value:
            raise ValueError(f"{table} {key}: displayed {value}, source {source}")


def check_main(rows, traits, ora, ranked):
    summary = {r["trait"]: r for r in traits}
    folds = defaultdict(list)
    for r in ora:
        folds[r["trait"]].append(float(r["fold"]))
    discoveries = {k for k, r in summary.items() if k in folds and float(r["study_t_q_by"]) <= 0.05}
    ref_terms = {term for terms in TABLE1_TRAITS.values() for term in terms}
    reference = {k for k in summary if k.rsplit("|", 1)[-1] in ref_terms}
    ora_only = [r["trait"] for r in ranked if float(summary[r["trait"]]["study_t_q_bh"]) > 0.05]
    expected_members = [discoveries, reference - discoveries, set(ora_only[:10])]
    sections = []
    labels = {
        "METPO:1000608": "facultative (aerobe or anaerobe)",
        "METPO:2000006|CHEBI:17814": "D-salicin (carbon source)",
    }
    for row in rows[1:]:
        if len(row) == 1:
            headings = ("Convergent", "Other reference traits", "ORA-only")
            if len(sections) >= len(headings) or not row[0].startswith(headings[len(sections)]):
                raise ValueError(f"Unexpected Table 1 section: {row[0]}")
            sections.append([])
            continue
        key, label, total, fold, inc_dec, dz_q, votes_q = row
        r = summary[key]
        if not sections or key in sections[-1]:
            raise ValueError(f"Ungrouped or duplicate Table 1 trait: {key}")
        sections[-1].append(key)
        if label != labels.get(key, r["trait_label"].replace("_", " ")):
            raise ValueError(f"Table 1 trait name disagrees with {key}: {label}")
        inc, dec = int(r["ora_enriched_inc"]), int(r["ora_enriched_dec"])
        for actual, expected in (
            (total, [inc + dec]),
            (fold, [median(folds[key])]),
            (inc_dec, [inc, dec]),
            (dz_q, [r["study_mean_delta_z"], r["study_t_q_by"]]),
            (votes_q, [r["noel_studies_up"], r["noel_studies_down"], r["noel_q_by_nominal"]]),
        ):
            validate_cell("Table 1", key, actual, expected)
    if [set(keys) for keys in sections] != expected_members:
        raise ValueError("Table 1 membership differs from release selections")
    return "section membership, trait labels and all numeric cells checked"


def check_regional(rows, source, traits):
    names = {r["trait"]: r["trait_label"].lower().replace("_", " ") for r in traits}
    names["METPO:1000608"] = "facultative (aerobe or anaerobe)"
    previous = None
    for actual, r in zip(rows[1:], source, strict=True):
        site = r["anatomical_region"]
        expected = [
            site if site != previous else "",
            f"{r['comparisons']} ({r['studies']})" if site != previous else "",
            r["oxygen_symbol"].split()[0] if site != previous else "",
            " ".join([r["direction_rank"].split()[0], r["direction_rank"].split("#")[1]]),
            names[r["trait_id"]],
            format(float(r["arm_a_mean_dz"]), "+.2f").replace("-", MINUS),
            f"{float(r['arm_c_study_pct_up']):.1f} ({r['arm_c_n_up']}/{r['arm_c_n_scored']})",
            f"{r['arm_b_ora_inc']}/{r['arm_b_ora_dec']}",
            AGREEMENT[r["concordance"]],
        ]
        if actual != expected:
            raise ValueError(
                f"Table S-4 discrepancy for {site}, {r['direction_rank']}: {actual} / {expected}"
            )
        previous = site
    return f"all nine fields checked against the primary regional table ({len(source)} rows)"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("docx", "trait_summary", "ora", "regional"):
        p.add_argument(key, type=Path)
    p.add_argument(
        "--equivalent-export",
        type=Path,
        metavar="INVENTORY",
        help="First verify a re-exported DOCX against figures.tsv and tables.tsv in this folder.",
    )
    args = p.parse_args()
    if args.equivalent_export:
        document = args.docx.read_bytes()
        verify_contents(document, args.equivalent_export)
    else:
        document = verify_historical_docx(args.docx)
    data, captions = tables(io.BytesIO(document))
    traits = read_tsv(args.trait_summary)
    receipt = args.ora.with_name("arm_run.json")
    if file_sha256(receipt) != ARM_SHA256:
        raise ValueError("Unexpected ORA arm receipt")
    hashes = {
        entry["path"]: entry["sha256"] for entry in json.loads(receipt.read_text())["outputs"]
    }
    ranked = args.ora.with_name("trait_enrichment_traits_overall_ranked.tsv")
    for path in (args.ora, ranked):
        if file_sha256(path) != hashes[path.name]:
            raise ValueError(f"Table 1 source differs from the ORA receipt: {path.name}")
    with args.ora.open(encoding="utf-8") as stream:
        check_ora_caption(captions["1"], OraCalls.from_header(stream))
    checked = {
        "1": check_main(
            data["1"],
            traits,
            read_tsv(args.ora),
            read_tsv(ranked),
        ),
        "S-4": check_regional(data["S-4"], read_tsv(args.regional), traits),
    }
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        ("table", "rows_including_header", "normalized_cell_text_sha256", "verification")
    )
    for key, matrix in data.items():
        encoded = json.dumps(matrix, ensure_ascii=False, separators=(",", ":")).encode()
        writer.writerow(
            (
                key,
                len(matrix),
                hashlib.sha256(encoded).hexdigest(),
                checked.get(key, "exported cells inventoried"),
            )
        )


if __name__ == "__main__":
    main()
