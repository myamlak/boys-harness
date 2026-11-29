#!/usr/bin/env python3
"""Build the untracked record under papers-harness-repo/accuracy-claim-audit.

Copies the scripts, logs and results, compresses the three large comparison
tables, computes digests, and writes provenance.json, commands.txt and
MANIFEST.sha256.  It does not touch any tracked file in either repository.
"""
from __future__ import annotations

import hashlib
import json
import lzma
import shutil
import subprocess
import sys
import time
from pathlib import Path

SCRATCH = Path(r"C:\Users\myaml\dev\_mpfr-crosscheck")
RECORD = Path(r"C:\Users\myaml\dev\papers-harness-repo\accuracy-claim-audit\mpfr-crosscheck")
BOYS = Path(r"C:\Users\myaml\dev\_boys-library")
HARNESS = Path(r"C:\Users\myaml\dev\papers-harness-repo")
ARBENV = SCRATCH / "arbenv"
WHEELHOUSE = SCRATCH / "wheelhouse"

sys.path.insert(0, str(ARBENV))
import flint  # noqa: E402

sys.path.insert(0, str(SCRATCH / "scripts"))
import boys_mpfr as B  # noqa: E402


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git(*args: str) -> str:
    return subprocess.run(["git", "-C", *args], capture_output=True, text=True,
                          check=True).stdout.strip()


def copy(src: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)


def compress(src: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(src, "rb") as fi, lzma.open(dest, "wb", preset=6) as fo:
        shutil.copyfileobj(fi, fo, length=1 << 20)


def main() -> int:
    (RECORD / "scripts").mkdir(parents=True, exist_ok=True)
    (RECORD / "results").mkdir(parents=True, exist_ok=True)
    (RECORD / "logs").mkdir(parents=True, exist_ok=True)

    scripts = [
        "boys_mpfr.py", "compare_references.py", "compare_arb.py",
        "scan_inputs.py", "check_duplicates.py", "inspect_over_half.py",
        "inspect_arb.py", "inspect_paperc.py", "probe_mpfr.py",
        "probe_arb3.py", "probe_arb_extremes.py", "extract_record_numbers.py",
        "make_record.py",
    ]
    for name in scripts:
        copy(SCRATCH / "scripts" / name, RECORD / "scripts" / name)

    plain_results = [
        "self_validation.json", "comparison_summary.json", "arb_summary.json",
        "arb_comparisons.csv", "paperc_f1_comparisons.csv",
        "boys45_comparisons.csv", "r4_comparisons.csv",
        "gate_comparisons.csv", "far_comparisons.csv",
    ]
    for name in plain_results:
        copy(SCRATCH / "results" / name, RECORD / "results" / name)
    for name in ("amplification_comparisons.csv", "heldout_comparisons.csv",
                 "product_comparisons.csv"):
        compress(SCRATCH / "results" / name,
                 RECORD / "results" / (name + ".xz"))

    for name in ("self_validation.log", "comparison.log", "arb.log",
                 "scan_inputs.log", "duplicates.log"):
        copy(SCRATCH / "logs" / name, RECORD / "logs" / name)

    commands = [
        ("stack", r'python -c "import gmpy2; print(gmpy2.version(), gmpy2.mpfr_version(), gmpy2.mpc_version())"', 0,
         "gmpy2 2.3.1, MPFR 4.2.2, MPC 1.4.0"),
        ("stack", r'python -c "import sys; sys.path.insert(0, r\'C:\\Users\\myaml\\dev\\_mpfr-crosscheck\\arbenv\'); import flint; print(flint.__version__)"', 0,
         "python-flint 0.9.0"),
        ("install", r'python -m pip download python-flint --no-deps --only-binary=:all: -d C:\Users\myaml\dev\_mpfr-crosscheck\wheelhouse', 0,
         "wheel saved: python_flint-0.9.0-cp314-cp314-win_amd64.whl"),
        ("install", r'python -m pip install --no-deps --target C:\Users\myaml\dev\_mpfr-crosscheck\arbenv C:\Users\myaml\dev\_mpfr-crosscheck\wheelhouse\python_flint-0.9.0-cp314-cp314-win_amd64.whl', 0,
         "pip reported success; the package imports"),
        ("validation", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\boys_mpfr.py --validate --out C:\Users\myaml\dev\_mpfr-crosscheck\results\self_validation.json', 0,
         "self-validation; see logs/self_validation.log"),
        ("comparison", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\compare_references.py --sets gate,far,boys45,amplification,product,heldout,r4,paperc_f1 --outdir C:\Users\myaml\dev\_mpfr-crosscheck\results --summary C:\Users\myaml\dev\_mpfr-crosscheck\results\comparison_summary.json', 0,
         "413,163 cells over 8 sets; 81.2 s; see logs/comparison.log"),
        ("arb", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\compare_arb.py --outdir C:\Users\myaml\dev\_mpfr-crosscheck\results --summary C:\Users\myaml\dev\_mpfr-crosscheck\results\arb_summary.json', 0,
         "279 cells; see logs/arb.log"),
        ("inputs", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\scan_inputs.py', 0,
         "input grid scan; see logs/scan_inputs.log"),
        ("inputs", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\check_duplicates.py', 0,
         "duplicate record check; see logs/duplicates.log"),
        ("inspection", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\inspect_over_half.py product', 0,
         "the three product cells outside the half-unit bound"),
        ("inspection", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\inspect_arb.py', 0,
         "Arb agreement split by route"),
        ("inspection", r'python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\extract_record_numbers.py', 0,
         "numbers used in README.md"),
    ]
    commands_text = "\n".join(
        ["Exact commands and exit codes", ""]
        + [f"[{group}] exit {code}\n  {cmd}\n  {note}\n" for group, cmd, code, note in commands]
        + ["All commands use absolute paths; the working directory does not matter.",
           "No tracked file in either repository was modified; this directory is untracked.",
           "Decompress the large tables with: xz -dk product_comparisons.csv.xz heldout_comparisons.csv.xz amplification_comparisons.csv.xz", ""]
    )
    (RECORD / "commands.txt").write_text(commands_text, encoding="utf-8")

    summary = json.loads((SCRATCH / "results/comparison_summary.json").read_text())
    arb = json.loads((SCRATCH / "results/arb_summary.json").read_text())
    val = json.loads((SCRATCH / "results/self_validation.json").read_text())

    hypotheses = {
        "boys_reference.csv": ("boys", "tests/data/boys_reference.csv",
                               "45-digit committed grid (88 arguments, 33 orders)"),
        "boys_accuracy_gate_reference.csv": ("boys", "tests/data/boys_accuracy_gate_reference.csv",
                                             "25-digit accuracy gate (1,797 arguments, 33 orders)"),
        "boys_far_gate_reference.csv": ("boys", "tests/data/boys_far_gate_reference.csv",
                                        "25-digit far gate (2,302 arguments, 33 orders)"),
        "amplification_reference.csv": ("harness", "amplification-sweeps/amplification-form/data/reference.csv",
                                        "Paper A 60-digit reference (836 arguments, 33 orders)"),
        "product_reference.csv": ("harness", "amplification-sweeps/product-amplification/first-sweep-9353/sweeps/product_amplification/data/reference.csv",
                                  "Paper A published 60-digit reference (9,353 arguments, 33 orders)"),
        "heldout_reference.csv": ("harness", "amplification-sweeps/held-out/data/reference.csv",
                                  "Paper A held-out 60-digit reference (1,300 arguments, 33 orders)"),
        "r4_cells.csv": ("harness", "boys-crossover/r4-and-9353/r4-cells.csv",
                         "Paper A R4 45-digit subset (2,409 cells)"),
        "paperc_f1_validation.json": ("harness", "coefficient-count-sweep/results-second-instance-f1/f1_validation.json",
                                      "Paper C F0/F1 validation samples (10 arguments, 25 digits)"),
        "product_reference_9352.csv.xz": ("harness", "amplification-sweeps/product-amplification/data/reference.csv.xz",
                                          "Paper A predecessor 60-digit reference (9,352 arguments, 33 orders)"),
    }
    inputs = []
    for label, (repo, rel, role) in hypotheses.items():
        base = BOYS if repo == "boys" else HARNESS
        path = base / rel
        entry = {
            "label": label,
            "repository": repo,
            "path": str(path),
            "role": role,
            "sha256": sha256(path),
            "bytes": path.stat().st_size,
        }
        if path.suffix == ".xz":
            h = hashlib.sha256()
            with lzma.open(path, "rb") as f:
                for chunk in iter(lambda: f.read(1 << 20), b""):
                    h.update(chunk)
            entry["decompressed_sha256"] = h.hexdigest()
        if repo == "boys":
            blob = subprocess.run(["git", "-C", str(BOYS), "show", f"v5.3.1:{rel}"],
                                  capture_output=True, check=True).stdout
            entry["sha256_at_tag_v5_3_1"] = hashlib.sha256(blob).hexdigest()
            entry["byte_identical_to_tag_v5_3_1"] = (entry["sha256"] == entry["sha256_at_tag_v5_3_1"])
        inputs.append(entry)

    wheel = WHEELHOUSE / "python_flint-0.9.0-cp314-cp314-win_amd64.whl"
    provenance = {
        "record": "MPFR/Arb cross-check of the Boys reference values behind Papers A and C",
        "purpose": ("Independent check of the reference route. Not a new accuracy "
                    "claim. No deposited value was adjusted."),
        "created_local": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "environment": {
            "python": sys.version,
            "platform": __import__("platform").platform(),
            "gmpy2": __import__("gmpy2").version(),
            "mpfr": __import__("gmpy2").mpfr_version(),
            "mpc": __import__("gmpy2").mpc_version(),
            "python_flint": flint.__version__,
            "arb_prec_bits": 500,
            "arb_prec_decimal_digits": 500 * __import__("math").log10(2.0),
        },
        "repositories": {
            "boys": {
                "path": str(BOYS),
                "head": git(str(BOYS), "rev-parse", "HEAD"),
                "describe": git(str(BOYS), "describe", "--tags", "--always", "--dirty"),
                "tag_v5_3_1": git(str(BOYS), "rev-parse", "v5.3.1"),
                "dirty_entries": len(git(str(BOYS), "status", "--porcelain").splitlines()),
                "note": ("The dirty state is pre-existing. The three input files are "
                         "byte-identical to their v5.3.1 blobs."),
            },
            "papers_harness": {
                "path": str(HARNESS),
                "head": git(str(HARNESS), "rev-parse", "HEAD"),
                "describe": git(str(HARNESS), "describe", "--tags", "--always", "--dirty"),
                "input_files_clean_at_head": {
                    rel: (git(str(HARNESS), "status", "--porcelain", "--", rel) == "")
                    for repo, rel, _role in hypotheses.values() if repo == "harness"
                },
                "note": ("The harness working tree has pre-existing changes. "
                         "This record is a new untracked directory."),
            },
        },
        "arb_install": {
            "wheel": str(wheel),
            "wheel_sha256": sha256(wheel),
            "target": str(ARBENV),
            "note": "Installed only into the scratch tree; the system Python was not changed.",
        },
        "inputs": inputs,
        "runs": [
            {"name": "self-validation", "runtime_s": val["runtime_s"],
             "worst": val["worst"], "verdict": val["verdict"]},
            {"name": "deposited comparison", "total_runtime_s": summary["total_runtime_s"],
             "total_cells": sum(s["cells_checked"] for s in summary["sets"]),
             "sets": [{"set": s["set"], "cells": s["cells_checked"],
                       "max_rel": s["max_rel"], "cell": s["max_cell"],
                       "over_half": s["over_half_ulp"], "over_one": s["over_one_ulp"],
                       "runtime_s": s["runtime_s"]} for s in summary["sets"]]},
            {"name": "arb", "cells": arb["cells"],
             "max_series": arb["max_rel_mpfr_vs_gamma_series"],
             "max_leading": arb["max_rel_mpfr_vs_gamma_leading"],
             "over_bound": arb["leading_cells_over_proven_bound"],
             "runtime_s": arb["runtime_s"]},
        ],
        "commands_txt": "commands.txt",
        "readme": "README.md",
    }

    file_digests = {}
    for path in sorted(RECORD.rglob("*")):
        if path.is_file() and path.name not in ("provenance.json", "MANIFEST.sha256"):
            file_digests[str(path.relative_to(RECORD)).replace("\\", "/")] = {
                "sha256": sha256(path), "bytes": path.stat().st_size}
    provenance["files"] = file_digests
    (RECORD / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n",
                                            encoding="utf-8")

    manifest = []
    for path in sorted(RECORD.rglob("*")):
        if path.is_file() and path.name != "MANIFEST.sha256":
            manifest.append(f"{sha256(path)}  {path.relative_to(RECORD).as_posix()}")
    (RECORD / "MANIFEST.sha256").write_bytes(("\n".join(manifest) + "\n").encode("utf-8"))

    print(f"record built at {RECORD}")
    print(f"files: {len(manifest)}, bytes: {sum(p.stat().st_size for p in RECORD.rglob('*') if p.is_file())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
