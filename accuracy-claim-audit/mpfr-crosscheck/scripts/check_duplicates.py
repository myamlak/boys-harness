#!/usr/bin/env python3
"""Check that duplicate Paper A reference files are copies, not new grids."""
import csv
import hashlib
import lzma
from pathlib import Path

PAPERS = Path(r"C:\Users\myaml\dev\papers-harness-repo")
AMP = PAPERS / "amplification-sweeps"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_wide(path: Path):
    opener = lzma.open if path.suffix == ".xz" else open
    with opener(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle)
        out = {}
        for row in reader:
            key = (row["band"], row["x"])
            out[key] = tuple(row[f"f{n}"] for n in range(33))
        return out


files = [
    AMP / "amplification-form/data/reference.csv",
    AMP / "seed-spliced/data/reference.csv",
    AMP / "product-amplification/first-sweep-9353/sweeps/amplification_form/data/reference.csv",
    AMP / "product-amplification/first-sweep-9353/sweeps/product_amplification/data/reference.csv",
    AMP / "product-amplification/data/reference.csv.xz",
    AMP / "held-out/data/reference.csv",
    AMP / "held-out-v531/data/reference.csv",
]
print("=== digests ===")
for path in files:
    print(f"{sha256(path)}  {path}")
    if path.suffix == ".xz":
        h = hashlib.sha256()
        with lzma.open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        print(f"{h.hexdigest()}  {path} (decompressed)")

small = read_wide(AMP / "product-amplification/data/reference.csv.xz")
big = read_wide(AMP / "product-amplification/first-sweep-9353/sweeps/product_amplification/data/reference.csv")
missing = [k for k in small if k not in big]
extra = [k for k in big if k not in small]
mismatch = [k for k in small if k in big and small[k] != big[k]]
print("\n=== product 9,352 (xz) vs 9,353 (published) ===")
print(f"9,352-file rows: {len(small)}; 9,353-file rows: {len(big)}")
print(f"missing from big: {len(missing)}; extra in big: {len(extra)}")
print(f"extra keys: {extra}")
print(f"value mismatches on shared keys: {len(mismatch)}")
if mismatch:
    for key in mismatch[:10]:
        print("  mismatch", key)

amp = read_wide(AMP / "amplification-form/data/reference.csv")
seed = read_wide(AMP / "seed-spliced/data/reference.csv")
print("\n=== amplification-form vs seed-spliced ===")
print(f"rows: {len(amp)} vs {len(seed)}; identical dict: {amp == seed}")
