#!/usr/bin/env python3
"""Count composition-audit design rows at x > 31, where v5.5.0 changes the default fp64 value.

Usage: python composition_far_rows.py CELLS.csv.xz [CELLS.csv.xz ...]
"""
import collections
import csv
import lzma
import sys

for path in sys.argv[1:]:
    total = far = 0
    by_precision = collections.Counter()
    with lzma.open(path, "rt", newline="") as f:
        for row in csv.DictReader(f):
            total += 1
            if float(row["x"]) > 31.0:
                far += 1
                by_precision[row["precision"]] += 1
    print(f"{path}: rows {total}, x>31 {far}, by precision {dict(sorted(by_precision.items()))}")
