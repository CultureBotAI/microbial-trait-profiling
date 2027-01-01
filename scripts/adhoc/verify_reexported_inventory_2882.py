"""Compare figures and table matrices in a new DOCX export with the Dec 11 inventory.

Inputs: a local DOCX, and the directory with figures.tsv and tables.tsv of that inventory, which
is kept with the private manuscript records (#3033).
Outputs: the DOCX SHA-256, matched figure/table counts and table labels.
Word media filenames are local to a ZIP. This checks figure bytes against their captions
and all normalized cell matrices without asserting full document identity. #2882, 2026-12-13.
"""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

from inventory_manuscript_figures_1046 import captioned_images
from manuscript_snapshot_2882 import tables


def expected_rows(inventory, filename):
    with (inventory / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def verify_contents(data, inventory):
    with ZipFile(io.BytesIO(data)) as doc:
        images = captioned_images(doc)
        actual = [
            (label, hashlib.sha256(doc.read(member)).hexdigest())
            for label, member in images.items()
        ]
    expected = [
        (row["figure"], row["embedded_sha256"]) for row in expected_rows(inventory, "figures.tsv")
    ]
    if actual != expected:
        raise ValueError("Caption order or an embedded figure differs from the Dec 11 inventory")

    matrices, _ = tables(io.BytesIO(data))
    actual = []
    for label, cells in matrices.items():
        normalized = json.dumps(cells, ensure_ascii=False, separators=(",", ":")).encode()
        actual.append((label, len(cells), hashlib.sha256(normalized).hexdigest()))
    expected = [
        (row["table"], int(row["rows_including_header"]), row["normalized_cell_text_sha256"])
        for row in expected_rows(inventory, "tables.tsv")
    ]
    if actual != expected:
        raise ValueError("Table labels, order or cell contents differ from the Dec 11 inventory")
    return {
        "docx_sha256": hashlib.sha256(data).hexdigest(),
        "matches_figure_labels_order_and_bytes": len(images),
        "matches_table_labels_order_and_normalized_cells": list(matrices),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("docx", type=Path)
    parser.add_argument("inventory", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify_contents(args.docx.read_bytes(), args.inventory), indent=2))


if __name__ == "__main__":
    main()
