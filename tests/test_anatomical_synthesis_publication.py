"""Exercise interrupted and competing synthesis publishers (#2760, #2766, #2779, #2780).

POSIX publishers switch generations in place. Native Windows publishes a fresh directory
with one rename and refuses an existing destination before touching its contents.
"""

from __future__ import annotations

import hashlib
import json
import multiprocessing
import sys
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import pytest

from mtp import anatomical_15site_synthesis as synthesis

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
    original_publish = synthesis._publish_fresh_directory
    flattened = 0

    def replace(source: Path, target: Path) -> Path:
        nonlocal flattened
        switch = source.name == "next" and source.parent == directory / ".mtp-synthesis-publication"
        flattening = target.parent == directory and source.parent.name == "current"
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

    def publish(source: Path, target: Path) -> None:
        if phase == "before":
            connection.send("paused")
            connection.recv()
        original_publish(source, target)
        if phase == "after":
            connection.send("paused")
            connection.recv()

    connection.send("started")
    try:
        with (
            ExitStack() as hooks,
            patch.object(Path, "replace", replace),
            patch.object(synthesis, "_publish_fresh_directory", publish),
        ):
            if sys.platform != "win32" and phase == "contend":
                import fcntl

                original_flock = fcntl.flock

                def probe_lock(fd: int, operation: int) -> None:
                    with pytest.raises(BlockingIOError):
                        original_flock(fd, operation | fcntl.LOCK_NB)
                    connection.send("contended")
                    original_flock(fd, operation)

                hooks.enter_context(patch.object(fcntl, "flock", probe_lock))
            with _staged_synthesis(
                directory, overwrite=overwrite, replace_fn=_default_replace_file
            ) as d:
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
@pytest.mark.skipif(sys.platform == "win32", reason="POSIX in-place publication")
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
        _assert_generation(output, visible)
        assert sentinel.read_bytes() == b"\0\1"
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


@pytest.mark.parametrize(("overwrite", "kill_first"), [(False, False), (True, False), (True, True)])
@pytest.mark.skipif(sys.platform == "win32", reason="POSIX directory lock")
def test_competing_writers(tmp_path: Path, overwrite: bool, kill_first: bool) -> None:
    output = tmp_path / "output"
    output.mkdir()
    if overwrite:
        _write_generation(output, "old")
    ctx = multiprocessing.get_context("spawn")
    a, child_a = ctx.Pipe()
    b, child_b = ctx.Pipe()
    first = ctx.Process(target=_writer, args=(output, "first", overwrite, "before", child_a))
    second = ctx.Process(target=_writer, args=(output, "second", overwrite, "contend", child_b))
    first.start()
    child_a.close()
    try:
        assert _receive(a) == "started"
        assert _receive(a) == "paused"
        second.start()
        child_b.close()
        assert _receive(b) == "started"
        assert _receive(b) == "contended"
        sentinel = output / "new-user-note.txt"
        sentinel.write_text("created during publication", encoding="utf-8")
        if kill_first:
            first.kill()
            first.join(30)
            assert first.exitcode not in (None, 0)
        else:
            a.send("resume")
            assert _receive(a) == "published"
        result = _receive(b)
        assert result == ("published" if overwrite else "already exists")
        _assert_generation(output, "second" if overwrite else "first")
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
@pytest.mark.skipif(sys.platform == "win32", reason="POSIX recovery journal")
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


@pytest.mark.parametrize("phase", ["before", "after", "competing"])
def test_fresh_directory_commit(tmp_path: Path, phase: str) -> None:
    output = tmp_path / "release"
    ctx = multiprocessing.get_context("spawn")
    parent, child = ctx.Pipe()
    pause = "before" if phase == "competing" else phase
    writer = ctx.Process(target=_writer, args=(output, "new", phase == "competing", pause, child))
    writer.start()
    child.close()
    try:
        assert _receive(parent) == "started"
        assert _receive(parent) == "paused"
        if phase == "competing":
            # A second writer wins the destination while the first is staged.
            with _staged_synthesis(output, overwrite=True, replace_fn=_default_replace_file) as d:
                _write_generation(d, "winner")
            note = output / "user-note"
            note.write_bytes(b"keep")
            parent.send("resume")
            assert _receive(parent) == "already exists"
            _assert_generation(output, "winner")
            assert note.read_bytes() == b"keep"
        else:
            writer.kill()
            writer.join(30)
            assert writer.exitcode not in (None, 0)
            if phase == "before":
                assert not output.exists()
                with _staged_synthesis(
                    output, overwrite=False, replace_fn=_default_replace_file
                ) as d:
                    _write_generation(d, "retry")
                _assert_generation(output, "retry")
            else:
                _assert_generation(output, "new")
    finally:
        if writer.is_alive():
            writer.kill()
        writer.join()
        parent.close()


def test_fresh_directory_on_filesystem_without_symlinks(tmp_path: Path) -> None:
    output = tmp_path / "fresh"
    with (
        patch.object(Path, "symlink_to", side_effect=OSError("Symlinks unavailable")),
        _staged_synthesis(output, overwrite=False, replace_fn=_default_replace_file) as staging,
    ):
        _write_generation(staging, "new")
    _assert_generation(output, "new")
    note = output / "notes.txt"
    note.write_bytes(b"keep")
    with (
        patch.object(Path, "symlink_to", side_effect=OSError("Symlinks unavailable")),
        pytest.raises(OSError, match=r"new output directory|atomic directory-symlink"),
        _staged_synthesis(output, overwrite=True, replace_fn=_default_replace_file),
    ):
        pytest.fail("An overwrite without atomic replacement support should be refused")
    _assert_generation(output, "new")
    assert note.read_bytes() == b"keep"
    assert {p.name for p in output.iterdir()} == {*OWNED_OUTPUT_FILES, note.name}


def test_fresh_directory_preserves_competing_empty_directory(tmp_path: Path) -> None:
    output = tmp_path / "result"

    def simulate_race() -> None:
        with _staged_synthesis(output, overwrite=True, replace_fn=_default_replace_file) as staging:
            _write_generation(staging, "new")
            output.mkdir()

    with pytest.raises(FileExistsError):
        simulate_race()
    assert output.is_dir()
    assert list(output.iterdir()) == []
