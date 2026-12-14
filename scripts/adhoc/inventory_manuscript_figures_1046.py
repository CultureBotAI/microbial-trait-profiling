"""Inventory the figure bytes in a manuscript DOCX against source artwork (#1046, 2026-12-11).

Read an exported DOCX, a tab-separated source map and its manuscript directory.
Emit a TSV on stdout; neither the draft nor its artwork is changed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import re
import sys
from pathlib import Path
from zipfile import ZipFile

from defusedxml import ElementTree
from manuscript_snapshot_2882 import verify_historical_docx
from PIL import Image, ImageChops, ImageStat

NS = {
    "w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}
CAPTION = re.compile(r"^Figure\s+(S?\d+[A-Z]?)\s*[:.]")
FIELDS = (
    "figure",
    "docx_member",
    "embedded_sha256",
    "source_image",
    "source_sha256",
    "comparison",
    "mean_abs_rgb_difference_0_255",
    "evidence_path",
    "evidence_sha256",
    "population_or_scope",
    "producer",
)


def captioned_images(doc: ZipFile) -> dict[str, str]:
    """Pair each displayed inline drawing with its following numbered figure caption."""
    document = ElementTree.fromstring(doc.read("word/document.xml"))
    rels = ElementTree.fromstring(doc.read("word/_rels/document.xml.rels"))
    targets = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
    pending: list[str] = []
    figures: dict[str, str] = {}
    for p in document.findall(".//w:body/w:p", NS):
        for drawing in p.findall(".//a:blip", NS):
            target = targets[drawing.attrib[f"{{{NS['r']}}}embed"]]
            if not target.startswith("media/") or ".." in Path(target).parts:
                raise ValueError(f"Unexpected embedded image target {target}")
            pending.append(f"word/{target}")
        label = CAPTION.match("".join(t.text or "" for t in p.findall(".//w:t", NS)).strip())
        if label:
            figure = label.group(1)
            if figure in figures or len(pending) != 1:
                raise ValueError(f"Figure {figure} has ambiguous image association: {pending}")
            figures[figure] = pending.pop()
    if pending:
        raise ValueError(f"Found images without captions: {pending}")
    return figures


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def compare(embedded: bytes, candidate: bytes) -> tuple[str, str]:
    if embedded == candidate:
        return "identical bytes", "0"
    with Image.open(io.BytesIO(embedded)) as image, Image.open(io.BytesIO(candidate)) as source:
        placed = image.convert("RGB")
        resized = source.convert("RGB").resize(placed.size, Image.Resampling.LANCZOS)
        diff = ImageChops.difference(placed, resized)
        mean = sum(ImageStat.Stat(diff).mean) / 3
        result = "identical pixels after resize" if diff.getbbox() is None else "compared pixels"
        return result, f"{mean:.4f}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("docx", type=Path)
    parser.add_argument("source_map", type=Path)
    parser.add_argument("manuscript_dir", type=Path)
    parser.add_argument("--archive", required=True, type=Path, help="root containing P-358485d/")
    args = parser.parse_args()
    with args.source_map.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with ZipFile(io.BytesIO(verify_historical_docx(args.docx))) as doc:
        figures = captioned_images(doc)
        if list(figures) != [row["figure"] for row in rows]:
            raise ValueError(
                f"Figure map differs from caption order in the document: {list(figures)}"
            )
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for row in rows:
            member = figures[row["figure"]]
            embedded = doc.read(member)
            source_hash, comparison, mean = "", "export only", ""
            if row["source_image"]:
                candidate = (args.manuscript_dir / row["source_image"]).read_bytes()
                source_hash = sha(candidate)
                comparison, mean = compare(embedded, candidate)
            evidence = row["evidence_path"]
            hashes = []
            for entry in evidence.split(" | ") if evidence else []:
                if entry.startswith("repo/"):
                    evidence_file = Path(__file__).resolve().parents[2] / entry.removeprefix(
                        "repo/"
                    )
                elif entry.startswith("archive/"):
                    evidence_file = args.archive / entry.removeprefix("archive/")
                else:
                    evidence_file = args.manuscript_dir / entry
                hashes.append(sha(evidence_file.read_bytes()))
            writer.writerow(
                [
                    row["figure"],
                    member,
                    sha(embedded),
                    row["source_image"],
                    source_hash,
                    comparison,
                    mean,
                    evidence,
                    " | ".join(hashes),
                    row["population_or_scope"],
                    row["producer"],
                ]
            )


if __name__ == "__main__":
    main()
