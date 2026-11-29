#!/usr/bin/env python3
"""List every comparison cell above its record's half-unit bound."""
import csv
import sys
from pathlib import Path

results = Path(r"C:\Users\myaml\dev\_mpfr-crosscheck\results")
for name in sys.argv[1:]:
    path = results / f"{name}_comparisons.csv"
    if not path.is_file():
        print(f"{name}: missing {path}")
        continue
    rows = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("over_half_ulp") == "1":
                rows.append(row)
    print(f"=== {name}: {len(rows)} cells over half-ulp ===")
    for row in rows:
        print(f"  n={row['n']:>2} x={row['x']:<24} band={row.get('band',''):<3} "
              f"rel={row['rel_diff']} digits={row['digits_agree']} "
              f"dep={row['deposited']} mpfr={row['mpfr']}")
