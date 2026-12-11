"""The profile columns, reference taxa and carrier counts used by production ORA."""

from __future__ import annotations

import csv
import hashlib
from collections.abc import Collection, Sequence
from pathlib import Path

from mtp.count_input import PROFILE_KEY_COLUMNS, open_input_text, parse_ora_count
from mtp.trait_guilds import MEDIADIVE_MARKER


def ora_trait_columns(header: Sequence[str]) -> list[str]:
    """Select candidate traits in producer order from the ORA profile header."""
    metadata = {*PROFILE_KEY_COLUMNS, "taxa_count"}
    return [col for col in header if col not in metadata and MEDIADIVE_MARKER not in col.lower()]


def read_corpus_taxa(path: Path | None) -> tuple[set[str], str]:
    """Parse and hash one corpus buffer without inferring profile eligibility."""
    if path is None:
        raise ValueError("profile_corpus requires --corpus-taxa-file")
    if not path.is_file():
        raise ValueError("corpus taxon file is missing or is not a regular file")
    content = path.read_bytes()
    lines = [line for line in content.decode("utf-8").splitlines() if line.strip()]
    if not lines:
        raise ValueError("corpus taxon file is empty")
    header = lines[0].split("\t")
    if "taxon_id" in header:
        records = csv.DictReader(lines, delimiter="\t")
        taxa = {(row.get("taxon_id") or "").strip() for row in records}
    elif any("\t" in line for line in lines):
        raise ValueError("corpus TSV requires a taxon_id column")
    else:
        taxa = {line.strip() for line in lines}
    if not taxa or "" in taxa:
        raise ValueError("corpus taxon file has empty taxon_id values")
    return taxa, hashlib.sha256(content).hexdigest()


def read_ora_background(
    path: Path, candidates: Collection[str], corpus_taxa: set[str] | None
) -> tuple[int, dict[str, int]]:
    """Count reference rows (M) and carriers (K) under the chosen taxon membership."""
    counts = dict.fromkeys(candidates, 0)
    selected_rows = 0
    observed_taxa: set[str] = set()
    source = str(path)
    with open_input_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = set(reader.fieldnames or ())
        if corpus_taxa is not None and "taxon_id" not in header:
            raise ValueError("corpus background requires matrix taxon_id column")
        columns = [col for col in candidates if col in header]
        for line, row in enumerate(reader, start=2):
            if corpus_taxa is not None:
                taxon = row["taxon_id"]
                if taxon not in corpus_taxa:
                    continue
                observed_taxa.add(taxon)
            selected_rows += 1
            for col in columns:
                if parse_ora_count(row[col], col, line, source) > 0:
                    counts[col] += 1
    if corpus_taxa is not None and corpus_taxa != observed_taxa:
        raise ValueError(f"Unknown corpus taxon_id values: {sorted(corpus_taxa - observed_taxa)}")
    if not selected_rows:
        raise ValueError(f"Taxa matrix file {path} contains no taxon rows")
    return selected_rows, counts
