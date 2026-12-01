"""Summarise the per-point dumps: route counts and failing sets."""
import csv
import json
import lzma
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CELLS = os.environ["CELLS"]
DUMPS = ["out_region_a.json", "out_rat_a.json", "out_rat_b.json", "out_orders_rat.json"]

per = {}
for f in DUMPS:
    m = defaultdict(float)
    with open(os.path.join(ROOT, "out", f), encoding="utf-8") as fh:
        for n, x, rel in json.load(fh):
            k = (int(n), round(float(x), 10))
            m[k] = max(m[k], rel)
    per[f] = m

xs, ns = set(), set()
with lzma.open(CELLS, "rt") as fh:
    for row in csv.DictReader(fh):
        if row["precision"] == "fp64":
            xs.add(round(float(row["x"]), 10))
            ns.add(int(row["n"]))
xs, ns = sorted(xs), sorted(ns)

# Row maxima for the bodies without a per-point dump, from the deposit's logs.
CHEB_FIXED = {"middle_shipped": 6.594e-15, "packed_chebyshev": 1.67e-15,
              "tabulated": 2.082e-15, "extended_fit": 2.194e-16,
              "uniform_chebyshev": 3.348e-16, "far": 3.331e-16}
RAT_FIXED = {"middle_narrow": 7.469e-15, "served_narrow": 7.462e-16,
             "uniform_rational": 3.449e-16, "far": 3.331e-16}
THR = 1e-13 / 8


def g(m, n, x):
    return m.get((n, round(x, 10)), 0.0)


def route(x, n):
    cheb = max(g(per["out_region_a.json"], n, x), *CHEB_FIXED.values())
    rat = max(g(per["out_rat_a.json"], n, x), g(per["out_rat_b.json"], n, x),
              g(per["out_orders_rat.json"], n, x), g(per["out_region_a.json"], n, x),
              *RAT_FIXED.values())
    return cheb, rat


cheb_fail, rat_fail = [], []
for x in xs:
    for n in ns:
        c, r = route(x, n)
        if c > THR:
            cheb_fail.append([n, x, c])
        if r > THR:
            rat_fail.append([n, x, r])

summary = {
    "grid": {"arguments": len(xs), "orders": len(ns), "points": len(xs) * len(ns),
             "x": xs, "n": ns},
    "threshold": "8*rho(x,n) < 1e-13 (rho = R/F0); the fit term tau is additional",
    "chebyshev": {"below": len(xs) * len(ns) - len(cheb_fail),
                  "exceptions": sorted(cheb_fail)},
    "rational": {"below": len(xs) * len(ns) - len(rat_fail),
                 "exceptions": sorted(rat_fail)},
    "inputs": {
        "boys": "v5.0.0 482fd338",
        "cells": "composition-audit/records/cells/cells-msvc-fused.csv.xz",
        "python": "3.14.7", "mpmath": "1.4.1",
        "scripts": DUMPS,
        "fixed_rows": {"chebyshev": CHEB_FIXED, "rational": RAT_FIXED},
    },
}
with open(os.path.join(ROOT, "summary.json"), "w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=1)
print("cheb below", summary["chebyshev"]["below"],
      "exceptions", len(cheb_fail))
print("rat below", summary["rational"]["below"], "exceptions", len(rat_fail))
