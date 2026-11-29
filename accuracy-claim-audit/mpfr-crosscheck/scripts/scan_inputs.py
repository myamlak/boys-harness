#!/usr/bin/env python3
"""Summarize the deposited Boys reference grids this check compares against."""
from __future__ import annotations

import csv
import hashlib
import lzma
import sys
from pathlib import Path

ROOT = Path(r"C:\Users\myaml\dev")
FILES = [
    ROOT / "_boys-library/tests/data/boys_reference.csv",
    ROOT / "_boys-library/tests/data/boys_accuracy_gate_reference.csv",
    ROOT / "_boys-library/tests/data/boys_far_gate_reference.csv",
    ROOT / "papers-harness-repo/amplification-sweeps/amplification-form/data/reference.csv",
    ROOT / "papers-harness-repo/amplification-sweeps/product-amplification/data/reference.csv.xz",
    ROOT / "papers-harness-repo/amplification-sweeps/held-out/data/reference.csv",
    ROOT / "papers-harness-repo/amplification-sweeps/seed-spliced/data/reference.csv",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def summarize(path: Path) -> None:
    print(path)
    if not path.is_file():
        print("  MISSING")
        return
    print("  sha256:", sha256(path))
    opener = lzma.open if path.suffix == ".xz" else open
    with opener(path, "rt", newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
    header = reader.fieldnames or []
    print("  header:", header)
    print("  rows:", len(rows))
    ns = set()
    xs = []
    value_fields = [h for h in header if h == "value" or h.startswith("f")]
    for row in rows:
        if row.get("n") not in (None, ""):
            ns.add(int(row["n"]))
        try:
            xs.append(float(row["x"]))
        except (KeyError, ValueError):
            pass
    print("  distinct n:", len(ns), "range:", (min(ns), max(ns)) if ns else None)
    print("  distinct x:", len(set(xs)), "range:", (min(xs), max(xs)) if xs else None)
    print("  value fields:", value_fields[:4], "..." if len(value_fields) > 4 else "")
    if rows:
        r = rows[1] if len(rows) > 1 else rows[0]
        sample = {k: r.get(k) for k in (["band", "x", "n", "value"] + value_fields[:2]) if k in r}
        print("  sample row:", sample)


if __name__ == "__main__":
    for p in FILES:
        summarize(p)
