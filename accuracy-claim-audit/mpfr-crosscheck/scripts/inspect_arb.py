#!/usr/bin/env python3
"""Split the Arb comparison by MPFR route and show the largest differences."""
import csv
from pathlib import Path

path = Path(r"C:\Users\myaml\dev\_mpfr-crosscheck\results\arb_comparisons.csv")
rows = list(csv.DictReader(open(path, newline="", encoding="utf-8")))
for route in ("series", "leading"):
    subset = [r for r in rows if r["route"] == route]
    mg = [(float(r["rel_mpfr_gamma"]), r) for r in subset if r["rel_mpfr_gamma"]]
    m1 = [(float(r["rel_mpfr_1f1"]), r) for r in subset if r["rel_mpfr_1f1"]]
    print(f"=== {route}: {len(subset)} cells ===")
    if mg:
        v, r = max(mg, key=lambda t: t[0])
        print(f"  mpfr vs gamma max rel {v:.6e} at n={r['n']} x={r['x']}")
    if m1:
        v, r = max(m1, key=lambda t: t[0])
        print(f"  mpfr vs 1f1   max rel {v:.6e} at n={r['n']} x={r['x']}")
    bad = [r for r in subset
           if r["rel_mpfr_gamma"] and float(r["rel_mpfr_gamma"]) > 1e-110]
    print(f"  cells above 1e-110 vs gamma: {len(bad)}")
    for r in bad[:10]:
        print(f"    n={r['n']} x={r['x']} rel={r['rel_mpfr_gamma']} "
              f"bound_log10={r.get('correction_bound_log10','')} "
              f"ratio={r.get('rel_over_bound_log10','')}")
g1 = [float(r["rel_gamma_1f1"]) for r in rows if r["rel_gamma_1f1"]]
print(f"=== gamma vs 1f1: {len(g1)} cells, max {max(g1) if g1 else 'n/a'} ===")
