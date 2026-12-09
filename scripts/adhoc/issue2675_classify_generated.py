"""List material changes among #2675's regenerated release products (2026-12-05).

Read tracked files from Git HEAD and the current checkout. Print one TSV line
per changed product so the transfer can exclude Matplotlib metadata churn.
"""

import io
import re
import zipfile
from pathlib import Path

from git import Repo
from PIL import Image, ImageChops


def normalized_svg(data: bytes) -> bytes:
    """Ignore timestamps and randomly generated SVG identifiers."""
    without_date = re.sub(rb"<dc:date>[^<]*</dc:date>", b"", data)
    ids: dict[bytes, bytes] = {}

    def normalize_id(match: re.Match[bytes]) -> bytes:
        value = match.group()
        if value not in ids:
            ids[value] = f"id{len(ids)}".encode()
        return ids[value]

    return re.sub(rb"\b(?:p|m|C\d*_\d*_|h)[0-9a-f]{10}\b", normalize_id, without_date)


def png_changed(old: bytes, new: bytes) -> bool:
    with Image.open(io.BytesIO(old)) as before, Image.open(io.BytesIO(new)) as after:
        if before.size != after.size:
            return True
        diff = ImageChops.difference(before.convert("RGBA"), after.convert("RGBA"))
        return any(channel.getbbox() is not None for channel in diff.split())


def changed(path: str, old: bytes, new: bytes) -> bool:
    if old == new:
        return False
    if path.endswith(".svg"):
        return normalized_svg(old) != normalized_svg(new)
    if path.endswith(".pdf"):
        # Matplotlib dates every export even when the pages are byte-identical.
        timestamp = rb"/(?:CreationDate|ModDate) \(D:[^)]*\)"
        return re.sub(timestamp, b"", old) != re.sub(timestamp, b"", new)
    if path.endswith(".png"):
        return png_changed(old, new)
    if path.endswith(".pptx"):
        with zipfile.ZipFile(io.BytesIO(old)) as before, zipfile.ZipFile(io.BytesIO(new)) as after:
            names = set(before.namelist())
            return names != set(after.namelist()) or any(
                changed(name, before.read(name), after.read(name)) for name in names
            )
    return True


def main() -> None:
    with Repo(Path.cwd()) as repo:
        for entry in repo.head.commit.diff(None, paths=["trait-visualization", "data/derived"]):
            name = entry.b_path or entry.a_path
            if name is None:
                raise ValueError("Git diff entry lacks a path")
            worktree_file = Path(name)
            is_changed = (
                entry.a_blob is None
                or not worktree_file.is_file()
                or changed(name, entry.a_blob.data_stream.read(), worktree_file.read_bytes())
            )
            print("content" if is_changed else "metadata", name, sep="\t")


if __name__ == "__main__":
    main()
