"""Check the source DOCX for the December 11 figure and table inventories (#2882, 2026-12-13).

Input is a private export path. A different source raises an error before its tables or figures
are interpreted. The audit's published README records this exact artifact digest.
"""

import hashlib
import re
from pathlib import Path
from zipfile import ZipFile

from defusedxml import ElementTree

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
LABEL = re.compile(r"^Table (S-[1-4]|[12])[:.]")

# pragma: allowlist nextline secret
HISTORICAL_DOCX_SHA256 = "0671ae21ffdb53f36451e921133eb8b549bb836913592debba223d5e5f4a11e6"


def verify_historical_docx(path: Path) -> bytes:
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != HISTORICAL_DOCX_SHA256:
        raise ValueError(
            f"Historical DOCX SHA-256 mismatch: expected {HISTORICAL_DOCX_SHA256}, got {digest}"
        )
    return data


def content(element):
    return "".join(t.text or "" for t in element.iter(W + "t")).strip()


def tables(docx):
    with ZipFile(docx) as doc:
        body = ElementTree.fromstring(doc.read("word/document.xml")).find(W + "body")
    result = {}
    captions = {}
    pending = None
    for node in body:
        if node.tag == W + "p" and (match := LABEL.match(content(node))):
            if pending or match[1] in result:
                raise ValueError("Duplicate or unused table caption")
            pending = match[1]
            captions[pending] = content(node)
        if node.tag == W + "tbl":
            if not pending:
                raise ValueError("Uncaptioned manuscript table")
            result[pending] = [
                [content(c) for c in r.findall(W + "tc")] for r in node.findall(W + "tr")
            ]
            pending = None
    if pending or list(result) != ["1", "2", "S-1", "S-2", "S-3", "S-4"]:
        raise ValueError(f"Unexpected table inventory: {list(result)}")
    return result, captions
