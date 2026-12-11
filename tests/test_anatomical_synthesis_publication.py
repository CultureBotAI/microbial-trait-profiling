"""Exercise interrupted and competing synthesis publishers (#2760, #2766, #2779, #2780).

Validated on Linux (POSIX directory-symlink switch and POSIX signal audit) and on native
Windows (win32 exclusive temporary writer lock and journaled commit-pointer recovery
without elevated symlink permissions); macOS uses the POSIX path.
"""

from __future__ import annotations

import hashlib
import json
import multiprocessing
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

if sys.platform == "win32":
    from multiprocessing.connection import PipeConnection as _PipeEndpoint
else:
    from multiprocessing.connection import Connection as _PipeEndpoint

from mtp.anatomical_15site_synthesis import (
    OWNED_OUTPUT_FILES,
    _default_replace_file,
    _publication_workspace,
    _staged_synthesis,
)


def _write_generation(directory: Path, version: str) -> None:
    manifest: dict[str, str] = {}
    for name in OWNED_OUTPUT_FILES:
        if name != "provenance.json":
            data = f"{version}/{name}\n".encode()
            (directory / name).write_bytes(data)
            manifest[name] = hashlib.sha256(data).hexdigest()
    (directory / "provenance.json").write_text(json.dumps(manifest), encoding="utf-8")


def _assert_generation(directory: Path, version: str) -> None:
    manifest = json.loads((directory / "provenance.json").read_bytes())
    for name, digest in manifest.items():
        data = (directory / name).read_bytes()
        assert data == f"{version}/{name}\n".encode()
        assert hashlib.sha256(data).hexdigest() == digest
    assert len(manifest) == len(OWNED_OUTPUT_FILES) - 1


def _writer(
    directory: Path, version: str, overwrite: bool, phase: str, connection: _PipeEndpoint
) -> None:
    original_replace = Path.replace
    flattened = 0

    def replace(source: Path, target: Path) -> Path:
        nonlocal flattened
        switch = source.name == "next" and source.parent == directory / ".mtp-synthesis-publication"
        flattening = target.parent == directory and (
            source.parent.name == "current" or (sys.platform == "win32" and source.name == "alias")
        )
        if switch and phase == "before":
            connection.send("paused")
            connection.recv()
        result = original_replace(source, target)
        if switch and phase == "after":
            connection.send("paused")
            connection.recv()
        if flattening and phase == "flatten":
            flattened += 1
            if flattened == 3:
                connection.send("paused")
                connection.recv()
        return result

    connection.send("started")
    try:
        with (
            patch.object(Path, "replace", replace),
            _staged_synthesis(
                directory, overwrite=overwrite, replace_fn=_default_replace_file
            ) as d,
        ):
            _write_generation(d, version)
    except FileExistsError:
        connection.send("already exists")
    else:
        connection.send("published")
    finally:
        connection.close()


def _receive(connection: _PipeEndpoint) -> str:
    assert connection.poll(30), "publisher did not reach the expected operation"
    return str(connection.recv())


@pytest.mark.parametrize(
    ("phase", "visible"),
    [("before", "old"), ("after", "new"), ("flatten", "new")],
)
def test_hard_termination_keeps_one_generation(tmp_path: Path, phase: str, visible: str) -> None:
    output = tmp_path / "output"
    output.mkdir()
    _write_generation(output, "old")  # Existing flat-file release.
    nested = output / "without-within-patient"
    nested.mkdir()
    sentinel = nested / "keep.bin"
    sentinel.write_bytes(b"\0\1")
    ctx = multiprocessing.get_context("spawn")
    parent, child = ctx.Pipe()
    writer = ctx.Process(target=_writer, args=(output, "new", True, phase, child))
    writer.start()
    child.close()
    try:
        assert _receive(parent) == "started"
        assert _receive(parent) == "paused"
        writer.kill()
        writer.join(30)
        assert writer.exitcode not in (None, 0)
        if sys.platform != "win32":
            _assert_generation(output, visible)
        elif phase in ("before", "after"):
            # On Windows without symlinks, flat files remain at "old" until journal recovery runs.
            _assert_generation(output, "old")
        else:
            assert (output / ".mtp-synthesis-publication").is_dir()
        with (
            pytest.raises(FileExistsError, match="overwrite"),
            _publication_workspace(output, overwrite=False),
        ):
            pytest.fail("existing complete outputs were overwritten")
        _assert_generation(output, visible)
        assert all(not (output / name).is_symlink() for name in OWNED_OUTPUT_FILES)
        assert not (output / ".mtp-synthesis-publication").exists()
        assert sentinel.read_bytes() == b"\0\1"
    finally:
        if writer.is_alive():
            writer.kill()
        writer.join()
        parent.close()


@pytest.mark.parametrize("overwrite", [False, True])
def test_competing_writers(tmp_path: Path, overwrite: bool) -> None:
    output = tmp_path / "output"
    output.mkdir()
    if overwrite:
        _write_generation(output, "old")
    ctx = multiprocessing.get_context("spawn")
    a, child_a = ctx.Pipe()
    b, child_b = ctx.Pipe()
    first = ctx.Process(target=_writer, args=(output, "first", overwrite, "before", child_a))
    second = ctx.Process(target=_writer, args=(output, "second", overwrite, "", child_b))
    first.start()
    child_a.close()
    try:
        assert _receive(a) == "started"
        assert _receive(a) == "paused"
        second.start()
        child_b.close()
        assert _receive(b) == "started"
        sentinel = output / "new-user-note.txt"
        sentinel.write_text("created during publication", encoding="utf-8")
        a.send("resume")
        assert _receive(a) == "published"
        result = _receive(b)
        # Windows can reject the second writer while its exclusive file is held.
        if result == "published":
            assert overwrite
            _assert_generation(output, "second")
        else:
            assert result == "already exists"
            _assert_generation(output, "first")
        assert all(not (output / name).is_symlink() for name in OWNED_OUTPUT_FILES)
        assert sentinel.read_text(encoding="utf-8") == "created during publication"
    finally:
        for proc in (first, second):
            if proc.is_alive():
                proc.kill()
            if proc.pid is not None:
                proc.join()
        a.close()
        b.close()
        child_b.close()


@pytest.mark.parametrize("name", ["alias", "next"])
def test_preserve_unrecognized_journal_contents(tmp_path: Path, name: str) -> None:
    output = tmp_path / "out"

    def create_collision() -> None:
        with _publication_workspace(output, overwrite=True) as state:
            unrelated = state / name
            unrelated.mkdir()
            (unrelated / "note").write_bytes(b"keep")

    with pytest.raises(FileExistsError, match="Unrecognized item"):
        create_collision()
    assert (output / ".mtp-synthesis-publication" / name / "note").read_bytes() == b"keep"
