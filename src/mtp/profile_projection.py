"""Verify that one count-profile table is a declared projection of another (#1003).

The native influence run (#190) read the all-host profile table, while the
integrated table is built from the human profile table. Both come from the same
count step: the human table keeps a subset of the all-host rows and columns, and
its cells are copied unchanged. This module checks that claim from the files
themselves, so the integration can bind evidence computed on the larger table to
the smaller one without asserting that they agree.

The check passes only when all of the following hold:

* the target header is the source header with some columns removed, in the
  same order, and every removed column is a MediaDive medium column, which the
  influence producer drops when it reads a profile table;
* every target row (keyed by study, experiment and direction) is a source row,
  and its cells equal the source cells on every target column;
* every removed column is zero on every target row;
* every removed row belongs to an experiment whose host is not Homo sapiens,
  which the influence producer drops as non-human;
* the target rows keep their source order.

Together these mean that the influence producer's retained human paired
profiles and non-MediaDive trait columns are identical for the two tables.
The check reports what it compared; it is not a scientific assessment.
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
from collections import Counter
from collections.abc import Iterator, Sequence
from pathlib import Path

from mtp.paths import file_sha256
from mtp.trait_guilds import MEDIADIVE_MARKER

PROJECTION_VERSION = "profile-row-column-projection-v1"
KEY_COLUMNS = ("study_id", "experiment_id", "inc_dec")
HUMAN_HOST = "Homo sapiens"

Key = tuple[str, str, str]


def _header(path: Path) -> list[str]:
    with path.open(encoding="utf-8", newline="") as handle:
        header = next(csv.reader(handle, delimiter="\t", strict=True), None)
    if not header:
        raise ValueError(f"empty profile table: {path.name}")
    if tuple(header[: len(KEY_COLUMNS)]) != KEY_COLUMNS:
        raise ValueError(f"{path.name} does not start with {', '.join(KEY_COLUMNS)}")
    if len(set(header)) != len(header):
        raise ValueError(f"{path.name} has duplicate columns")
    return header


def _rows(path: Path, width: int) -> Iterator[list[str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        next(reader)
        for number, row in enumerate(reader, start=2):
            if len(row) != width:
                raise ValueError(f"{path.name} line {number} has {len(row)} fields, not {width}")
            yield row


def _is_zero(value: str) -> bool:
    try:
        return float(value) == 0
    except ValueError:
        return False


def _hosts(experiments: Path) -> dict[tuple[str, str], str]:
    hosts: dict[tuple[str, str], str] = {}
    with experiments.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", strict=True):
            hosts[(row["study_id"], row["experiment_id"])] = (row.get("host_species") or "").strip()
    return hosts


def verify_profile_projection(source: Path, target: Path, experiments: Path) -> dict[str, object]:
    """Return the verified projection record, or raise ValueError naming what differs."""
    source_header = _header(source)
    target_header = _header(target)
    kept = set(target_header)
    available = set(source_header)
    missing = [column for column in target_header if column not in available]
    if missing:
        raise ValueError(f"target columns absent from the source: {', '.join(missing[:5])}")
    if [column for column in source_header if column in kept] != target_header:
        raise ValueError("target columns are not in source order")
    dropped_columns = [column for column in source_header if column not in kept]
    not_mediadive = [c for c in dropped_columns if MEDIADIVE_MARKER not in c.lower()]
    if not_mediadive:
        raise ValueError(
            f"removed columns are not MediaDive medium columns: {', '.join(not_mediadive[:5])}"
        )

    width = len(KEY_COLUMNS)
    kept_index = [index for index, column in enumerate(source_header) if column in kept]
    dropped_index = [index for index, column in enumerate(source_header) if column not in kept]
    source_by_key: dict[Key, tuple[int, list[str]]] = {}
    for position, row in enumerate(_rows(source, len(source_header))):
        key = (row[0], row[1], row[2])
        if key in source_by_key:
            raise ValueError(f"duplicate source profile key: {key}")
        source_by_key[key] = (position, row)

    seen: set[Key] = set()
    last_position = -1
    cells = 0
    for row in _rows(target, len(target_header)):
        key = (row[0], row[1], row[2])
        if key in seen:
            raise ValueError(f"duplicate target profile key: {key}")
        seen.add(key)
        match = source_by_key.get(key)
        if match is None:
            raise ValueError(f"target profile absent from the source: {key}")
        position, source_row = match
        if position < last_position:
            raise ValueError("target profiles are not in source order")
        last_position = position
        if [source_row[index] for index in kept_index] != row:
            raise ValueError(f"target profile differs from the source on a shared column: {key}")
        cells += len(row) - width
        nonzero = [source_header[i] for i in dropped_index if not _is_zero(source_row[i])]
        if nonzero:
            raise ValueError(f"removed column is not zero on target profile {key}: {nonzero[0]}")

    hosts = _hosts(experiments)
    dropped_hosts: Counter[str] = Counter()
    for key in sorted(source_by_key.keys() - seen):
        host = hosts.get(key[:2])
        if host is None:
            raise ValueError(f"removed profile has no experiment metadata: {key}")
        if host == HUMAN_HOST:
            raise ValueError(f"removed profile belongs to a human experiment: {key}")
        dropped_hosts[host] += 1

    return {
        "version": PROJECTION_VERSION,
        "result": "verified",
        "source": {
            "path": str(source.resolve()),
            "sha256": file_sha256(source),
            "rows": len(source_by_key),
            "columns": len(source_header),
        },
        "target": {
            "path": str(target.resolve()),
            "sha256": file_sha256(target),
            "rows": len(seen),
            "columns": len(target_header),
        },
        "experiments": {"path": str(experiments.resolve()), "sha256": file_sha256(experiments)},
        "key_columns": list(KEY_COLUMNS),
        "shared_trait_columns": len(target_header) - width,
        "cells_compared": cells,
        "cells_differing": 0,
        "removed_columns": dropped_columns,
        "removed_column_count": len(dropped_columns),
        "removed_column_rule": (
            f"every removed column contains '{MEDIADIVE_MARKER}' and is zero on every target row"
        ),
        "removed_rows": sum(dropped_hosts.values()),
        "removed_row_hosts": dict(sorted(dropped_hosts.items())),
        "removed_row_rule": (
            f"every removed row belongs to an experiment whose host is not {HUMAN_HOST}"
        ),
        "target_rows_in_source_order": True,
        "consequence": (
            "the influence producer keeps human paired profiles and non-MediaDive columns, "
            "so it reads the same profiles and values from either table"
        ),
    }


#: The input name under which a native influence manifest records the profile table.
PROFILE_INPUT_NAME = "study_trait_profiles_wide.tsv"


def stage_source(source: Path, manifest: Path, destination: Path) -> str:
    """Copy the profile table a native run read, after checking its recorded digest.

    The expected digest comes from the run's own manifest, never from the caller,
    so only the bytes the influence evidence was computed on can be staged.
    """
    content = json.loads(manifest.read_text(encoding="utf-8"))
    inputs = content.get("input_sha256") if isinstance(content, dict) else None
    expected = inputs.get(PROFILE_INPUT_NAME) if isinstance(inputs, dict) else None
    if not isinstance(expected, str) or not expected:
        raise ValueError(f"{manifest} records no {PROFILE_INPUT_NAME} digest")
    actual = file_sha256(source)
    if actual != expected:
        raise ValueError(f"{source} has sha256 {actual}, but {manifest.name} records {expected}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)
    if file_sha256(destination) != expected:
        raise ValueError(f"copy at {destination} does not match {expected}")
    return expected


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    stage = commands.add_parser("stage", help="Copy a run's profile table after a digest check")
    stage.add_argument("source", type=Path)
    stage.add_argument("--manifest", type=Path, required=True)
    stage.add_argument("--destination", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        digest = stage_source(args.source, args.manifest, args.destination)
    except (OSError, ValueError, json.JSONDecodeError) as error:
        parser.error(str(error))
    print(f"{args.destination} sha256 {digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
