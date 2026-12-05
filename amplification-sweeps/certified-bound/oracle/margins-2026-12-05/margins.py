"""Separation margins of the 48 oracle-separated comparisons.

The oracle radius is the smallest magnitude-interval radius whose interval
contains the measured error, h* = ||e| - |t||.  At that radius the band
interval takes, over the comparison set x >= theta0, the maximum of the lower
endpoints and the maximum of the upper endpoints separately, in the metric's
own units (the relative metric divides by F at each point).  A comparison
separates in favour of the measured winner when the winner's upper endpoint
is below the loser's lower endpoint.

For each separated comparison the margin here is the band gap

    max(lower_ship, lower_product) - min(upper_ship, upper_product),

positive exactly when the bands separate.  The record reports the smallest
margin, its comparison, and how far it lies above the paper's
reference-and-route uncertainty 5.066e-59.

Usage:
    python -I margins.py CELLS_CERT OUTDIR

Writes margins.csv (one row per separated comparison) and summary.json.
"""
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

THETA0 = 1.0855252345349333
UNCERTAINTY = 5.066e-59


def main(cells_path, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    data = defaultdict(dict)
    with open(cells_path, newline="") as h:
        for r in csv.DictReader(h):
            data[(r["band"], float(r["x"]), int(r["n"]))][r["method"]] = dict(
                t=float(r["t"]), e=float(r["e"]), r=float(r["r"]),
                F=float(r["F"]))
    def points(b, n):
        return sorted(x for (bb, x, nn) in data
                      if bb == b and nn == n and x >= THETA0)

    def scale(d, met):
        return 1.0 / d["F"] if met == "relative" else 1.0

    def band(b, n, met, m):
        lo, hi = [], []
        for x in points(b, n):
            d = data[(b, x, n)][m]
            sc = scale(d, met)
            t = abs(d["t"]) * sc
            h = abs(abs(d["e"]) * sc - t)
            lo.append(max(0.0, t - h))
            hi.append(t + h)
        return max(lo), max(hi)

    def measured_max(b, n, met, m):
        return max(abs(data[(b, x, n)][m]["e"]) * scale(data[(b, x, n)][m], met)
                   for x in points(b, n))

    rows = []
    strict = 0
    for b in ("A1", "A2"):
        for met in ("absolute", "relative"):
            for n in range(33):
                es = measured_max(b, n, met, "ship")
                ep = measured_max(b, n, met, "product")
                if es == ep:
                    continue
                strict += 1
                winner = "ship" if es < ep else "product"
                loser = "product" if winner == "ship" else "ship"
                ls, hs = band(b, n, met, "ship")
                lp, hp = band(b, n, met, "product")
                separated = (hs < lp) if winner == "ship" else (hp < ls)
                if not separated:
                    continue
                margin = max(ls, lp) - min(hs, hp)
                assert margin > 0.0, (b, met, n)
                rows.append(dict(band=b, metric=met, n=n, winner=winner,
                                 margin=margin, sLo=ls, sHi=hs,
                                 pLo=lp, pHi=hp))
    rows.sort(key=lambda r: r["margin"])
    with open(out / "margins.csv", "w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["band", "metric", "n", "winner", "margin", "sLo", "sHi",
                    "pLo", "pHi"])
        for r in rows:
            w.writerow([r["band"], r["metric"], r["n"], r["winner"],
                        repr(r["margin"]), repr(r["sLo"]), repr(r["sHi"]),
                        repr(r["pLo"]), repr(r["pHi"])])
    smallest = rows[0]
    summary = dict(strict=strict, separated=len(rows),
                   smallest_margin=dict(
                       margin=smallest["margin"], band=smallest["band"],
                       metric=smallest["metric"], n=smallest["n"],
                       winner=smallest["winner"]),
                   smallest_margin_orders_above_uncertainty=math.log10(
                       smallest["margin"] / UNCERTAINTY),
                   uncertainty=UNCERTAINTY,
                   theta0=THETA0)
    with open(out / "summary.json", "w") as h:
        json.dump(summary, h, indent=1)
        h.write("\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
