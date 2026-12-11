"""Verify the 15-site publisher at real interruption boundaries (#2760, #2766, #2779).

2026-12-10. From a checkout with development dependencies on macOS or Linux, run
`uv run python scripts/adhoc/verify_synthesis_generation_recovery.py canary` or
replace `canary` with `all` for the full independent fault-injection audit.
Results, logs and generated inputs are kept under .tmp/issue2760-independent/.

By default, prepare both inputs using the checked-in dataset builder in
tests/test_anatomical_15site_synthesis.py and reverse the inc/dec direction
for the second run. To reuse the Dec 9 evidence or a fixture printed by
`prepare`, pass `--inputs DIR` before the case name. DIR holds inputs-v1.json
and inputs-v2.json (absolute paths for profiles, ora_profiles, experiments,
taxa_matrix, column_metadata and body_site_rollups) and reference-v1/
(the seven first-generation artifacts and their provenance.json).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import multiprocessing
import os
import shutil
import signal
import sys
import tempfile
import time
import traceback
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

AUDIT = Path(__file__).resolve().parents[2]
SENTINELS = {
    "owner-notes.txt": b"preserve this note\n",
    "without-within-patient/nested.bin": bytes(range(32)),
}
CONTROL = ".mtp-synthesis-publication"


ARTIFACTS = (
    "anatomy_15site_three_arm_synthesis.png",
    "anatomy_15site_three_arm_synthesis.svg",
    "anatomy_15site_three_arm_synthesis.pdf",
    "anatomy_15site_three_arm_summary.tsv",
    "anatomy_top7_strong_dz_by_trait.tsv",
    "anatomy_15site_all_traits_detail.tsv",
    "README.md",
)


def check_equal(actual, expected):
    if actual != expected:
        raise AssertionError(f"Expected {expected!r}, got {actual!r}")


def fingerprint(directory: Path) -> dict[str, str]:
    manifest = json.loads((directory / "provenance.json").read_text())
    outputs = manifest["outputs"]
    check_equal(set(outputs), set(ARTIFACTS))
    hashes = {name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in outputs}
    check_equal(hashes, outputs)
    for name, expected in SENTINELS.items():
        check_equal((directory / name).read_bytes(), expected)
    return {
        "code_commit": manifest["code_commit"],
        **hashes,
        "manifest": hashlib.sha256((directory / "provenance.json").read_bytes()).hexdigest(),
    }


def seed(case: Path, source: Path | None) -> Path:
    dest = case / "visible"
    dest.mkdir(parents=True)
    for name, content in SENTINELS.items():
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    if source:
        for name in [*ARTIFACTS, "provenance.json"]:
            shutil.copy2(source / name, dest / name)
        fingerprint(dest)
    return dest


def reap(child, timeout=120):
    child.join(timeout)
    if child.is_alive():
        child.kill()
        child.join(15)
        raise TimeoutError(f"Publisher timed out: {child.name}")
    return child.exitcode


def wait_for(path: Path, child, *, allow_exit: bool = False) -> None:
    deadline = time.monotonic() + 120
    while not path.exists():
        if not child.is_alive():
            if allow_exit:
                return
            raise AssertionError(f"Child exited {child.exitcode} before {path}")
        if time.monotonic() > deadline:
            raise TimeoutError(path)
        time.sleep(0.025)


def audit_worker(args):
    # Import from the candidate explicitly; the audit checkout holds only the harness.
    sys.path.insert(0, str(args.candidate / "src"))
    from mtp import anatomical_15site_synthesis as synthesis

    check_equal(Path(synthesis.__file__).resolve().parent.parent, args.candidate / "src")
    dest = args.case / "visible"
    signal_dir = args.case / args.writer
    signal_dir.mkdir()
    records = json.loads((args.inputs / f"inputs-{args.version}.json").read_text())
    inp = synthesis.resolve_inputs(
        argparse.Namespace(core_run=None, trait_list=synthesis.DEFAULT_TRAIT_LIST, **records)
    )
    original_replace = Path.replace
    original_publish = synthesis._publication_workspace

    def pause():
        (signal_dir / "paused").touch()
        deadline = time.monotonic() + 120
        while not (signal_dir / "resume").exists():
            if time.monotonic() > deadline:
                raise TimeoutError(signal_dir)
            time.sleep(0.025)

    def replace(src, dst):
        target = Path(dst)
        switch = target.name == "current" and target.parent.name == CONTROL
        projection = target.parent == dest and target.suffix == ".pdf"
        if switch and args.pause == "before":
            pause()
        result = original_replace(src, dst)
        if switch and args.pause == "after":
            pause()
        if projection and args.pause == "link-old" and src.name == "alias":
            pause()
        if projection and args.pause == "flatten-new" and src.parent.name == "current":
            pause()
        return result

    def publish(*objects, **kwargs):
        (signal_dir / "publishing").touch()
        return original_publish(*objects, **kwargs)

    Path.replace = replace
    synthesis._publication_workspace = publish
    moves = 0

    def fail_fourth(src, dst):
        nonlocal moves
        moves += 1
        if moves == 4:
            raise OSError("controlled failure before the fourth replacement")
        return src.replace(dst)

    options = {"replace_fn": fail_fourth} if args.writer == "fail-fourth" else {}
    try:
        synthesis.build_anatomical_15site_synthesis(
            inp, dest, overwrite=args.overwrite, code_commit=args.writer, **options
        )
    except FileExistsError as exc:
        print(f"Refused: {exc}", flush=True)
        return 23
    except OSError as exc:
        if str(exc) != "controlled failure before the fourth replacement":
            raise
        return 24
    return 0


def child_main(args):
    with (
        (args.case / f"{args.writer}.log").open("w") as log,
        redirect_stdout(log),
        redirect_stderr(log),
    ):
        try:
            status = audit_worker(args)
        except BaseException:
            traceback.print_exc()
            raise
    raise SystemExit(status)


def start(args, case, writer, *, version="v2", pause="none", overwrite=True):
    worker_args = argparse.Namespace(
        candidate=args.candidate,
        inputs=args.inputs,
        case=case,
        writer=writer,
        version=version,
        pause=pause,
        overwrite=overwrite,
    )
    child = multiprocessing.get_context("spawn").Process(
        name=writer, target=child_main, args=(worker_args,)
    )
    child.start()
    return child


def ordinary_files(directory):
    for name in [*ARTIFACTS, "provenance.json"]:
        path = directory / name
        if not path.is_file() or path.is_symlink():
            raise AssertionError(f"Expected regular file after recovery: {path}")


def run_case(args, case):
    if args.test == "canary":
        dest = seed(case, None)
        check_equal(reap(start(args, case, "canary", overwrite=False)), 0)
        actual = fingerprint(dest)
        check_equal(actual["code_commit"], "canary")
        ordinary_files(dest)
        return actual
    if args.test.startswith("io-error"):
        dest = seed(case, args.inputs / "reference-v1")
        names = [*json.loads((dest / "provenance.json").read_text())["outputs"], "provenance.json"]
        if args.test.endswith("partial"):
            for name in names[:2]:
                (dest / name).unlink()

        def snapshot():
            return {
                name: hashlib.sha256((dest / name).read_bytes()).hexdigest()
                for name in [*names, *SENTINELS]
                if (dest / name).exists()
            }

        initial = snapshot()
        check_equal(reap(start(args, case, "fail-fourth")), 24)
        check_equal(snapshot(), initial)
        return {"unchanged_files": sorted(initial)}
    if args.test.startswith("collision"):
        dest = seed(case, args.inputs / "reference-v1")
        before = fingerprint(dest)
        marker = dest / CONTROL
        if args.test == "collision-dir":
            marker.mkdir()
            marker = marker / "personal.txt"
        marker.write_bytes(b"unrelated owner content")
        result = reap(start(args, case, "collision"))
        check_equal(marker.read_bytes(), b"unrelated owner content")
        after = fingerprint(dest)
        if result == 0:
            check_equal(after["code_commit"], "collision")
        else:
            check_equal(result, 23)
            check_equal(after, before)
        return {"exit_status": result, "visible_generation": after["code_commit"]}
    new = args.test == "race-no-overwrite"
    dest = seed(case, None if new else args.inputs / "reference-v1")
    initial = None if new else fingerprint(dest)
    where = "after" if args.test.endswith("after") else "before"
    if args.test in ("kill-link-old", "kill-flatten-new"):
        where = args.test.removeprefix("kill-")
    a = start(args, case, "writer-A", overwrite=not new, pause=where)
    try:
        wait_for(case / "writer-A/paused", a)
        if args.test.startswith("race"):
            b = start(args, case, "writer-B", version="v1", overwrite=not new)
            try:
                wait_for(case / "writer-B/publishing", b, allow_exit=True)
                (case / "writer-A/resume").touch()
                status = [reap(a), reap(b)]
                check_equal(sorted(status), [0, 23] if new else [0, 0])
                final = fingerprint(dest)
                check_equal(final["code_commit"], "writer-A" if new else "writer-B")
                ordinary_files(dest)
                return {"statuses": status, "final_generation": final["code_commit"]}
            finally:
                if b.is_alive():
                    b.kill()
                    b.join(15)
        sig = signal.SIGINT if args.test.startswith("int") else signal.SIGKILL
        os.kill(a.pid, sig)
        status = reap(a, 30)
        if status == 0:
            raise AssertionError("Writer survived the injected signal")
        after = fingerprint(dest)
        if where in ("before", "link-old"):
            check_equal(after, initial)
        else:
            check_equal(after["code_commit"], "writer-A")
        if args.test.startswith("unexpected-"):
            slot = dest / CONTROL / args.test.removeprefix("unexpected-")
            prior = case / "saved-transient"
            if slot.is_symlink():
                slot.rename(prior)
            slot.mkdir()
            (slot / "owner-note.txt").write_bytes(b"owner recovery note")
            check_equal(reap(start(args, case, "reserved-retry")), 23)
            check_equal((slot / "owner-note.txt").read_bytes(), b"owner recovery note")
            check_equal(fingerprint(dest), after)
            slot.rename(case / "retained-user-directory")
            if prior.is_symlink():
                prior.rename(slot)
        check_equal(reap(start(args, case, "default-retry", overwrite=False)), 23)
        check_equal(fingerprint(dest), after)
        check_equal(reap(start(args, case, "explicit-retry")), 0)
        retry = fingerprint(dest)
        check_equal(retry["code_commit"], "explicit-retry")
        ordinary_files(dest)
        return {"signal_exit": status, "after_signal": after, "after_retry": retry}
    finally:
        if a.is_alive():
            a.kill()
            a.join(15)


CASES = [
    "canary",
    "collision-dir",
    "collision-file",
    "unexpected-alias",
    "unexpected-next",
    "int-before",
    "int-after",
    "kill-before",
    "kill-after",
    "kill-link-old",
    "kill-flatten-new",
    "io-error",
    "io-error-partial",
    "race-overwrite",
    "race-no-overwrite",
]


def prepare_fixture(candidate, scratch):
    import pandas as pd

    sys.path.insert(0, str(candidate / "src"))
    sys.path.insert(0, str(candidate / "tests"))
    from mtp import anatomical_15site_synthesis as synthesis
    from test_anatomical_15site_synthesis import _build_synthetic_dataset

    fixture = Path(tempfile.mkdtemp(dir=scratch, prefix="inputs-"))
    for version in ("v1", "v2"):
        tables, _ = _build_synthetic_dataset(fixture / version)
        if version == "v2":
            for key in ("profiles", "ora_profiles"):
                rows = pd.read_csv(tables[key], sep="\t")
                rows["inc_dec"] = rows["inc_dec"].map({"inc": "dec", "dec": "inc"})
                if rows["inc_dec"].isna().any():
                    raise ValueError(f"Unrecognized profile direction in {tables[key]}")
                rows.to_csv(tables[key], sep="\t", index=False)
        records = {name: str(path) for name, path in tables.items()}
        (fixture / f"inputs-{version}.json").write_text(json.dumps(records, indent=2) + "\n")
        if version == "v1":
            inputs = synthesis.resolve_inputs(
                argparse.Namespace(
                    core_run=None, trait_list=synthesis.DEFAULT_TRAIT_LIST, **records
                )
            )
            dest = fixture / "reference-v1"
            synthesis.build_anatomical_15site_synthesis(inputs, dest, code_commit=version)
            # Validate without relying on the generator's own file list.
            recorded = json.loads((dest / "provenance.json").read_bytes())["outputs"]
            check_equal(
                recorded,
                {
                    name: hashlib.sha256((dest / name).read_bytes()).hexdigest()
                    for name in ARTIFACTS
                },
            )
    return fixture


def verify_case(args, scratch, case_name, source, code_hash):
    args.test = case_name
    case = Path(tempfile.mkdtemp(dir=scratch, prefix=f"{case_name}-"))
    print(case, flush=True)
    result = run_case(args, case)
    check_equal(hashlib.sha256(source.read_bytes()).hexdigest(), code_hash)
    record = {
        "case": case_name,
        "candidate": str(args.candidate),
        "inputs": str(args.inputs),
        "module_sha256": code_hash,
        "result": result,
    }
    receipt = case / "verified.json"
    receipt.write_text(json.dumps(record, indent=2) + "\n")
    print("verified", receipt, flush=True)
    return str(receipt.relative_to(scratch))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--candidate", type=Path, default=AUDIT)
    parser.add_argument(
        "--inputs", type=Path, help="Existing fixture with the layout described above"
    )
    parser.add_argument("test", choices=[*CASES, "prepare", "all"])
    args = parser.parse_args()
    if os.name != "posix":
        parser.error("This independent audit uses POSIX SIGINT and SIGKILL.")
    args.candidate = args.candidate.resolve()
    scratch = AUDIT / ".tmp/issue2760-independent"
    scratch.mkdir(exist_ok=True, parents=True)
    if args.inputs is None or args.test == "prepare":
        args.inputs = prepare_fixture(args.candidate, scratch)
        print("Prepared inputs:", args.inputs, flush=True)
    else:
        args.inputs = args.inputs.resolve()
    if args.test == "prepare":
        return
    source = args.candidate / "src/mtp/anatomical_15site_synthesis.py"
    code_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    cases = CASES if args.test == "all" else [args.test]
    passed = {
        case_name: verify_case(args, scratch, case_name, source, code_hash) for case_name in cases
    }
    if len(cases) > 1:
        # Keep separate invocation results, including runs with different fixtures.
        summary = (scratch / passed["canary"]).parent / "summary.json"
        summary.write_text(
            json.dumps(
                {
                    "candidate": str(args.candidate),
                    "module_sha256": code_hash,
                    "inputs": str(args.inputs),
                    "passed": passed,
                },
                indent=2,
            )
            + "\n"
        )
        print(summary, flush=True)


if __name__ == "__main__":
    main()
