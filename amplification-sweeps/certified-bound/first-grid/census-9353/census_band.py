"""Band-aggregation and disjointness census over a certify.py cell table.

This is the band stage of code/certify.py, applied as a separate pass so it
can run on a grid whose arguments differ from the model record's band-max
arguments (the 9,353-argument first grid does; the model record's band-max
points belong to the 836-argument grid, and certify.py stops at that stage).

Inputs are the cells_cert.csv that certify.py writes before its model stage,
whose t, C and F columns are the values the band stage consumes.  The
interval formulas are certify.py's, unchanged:

    eps = 1e-45 + 2^-51 |t|
    lo  = max(0, |t| - eps - C)          hi = |t| + eps + C
    relative: lo / F(1+1e-55), hi / F(1-1e-55)

per cell, then the largest lower and upper bounds over the comparison set
x >= theta0, per band, metric, order and evaluator.  The two band intervals
separate when max(lower) > min(upper); the separation gap is
max(lower) - min(upper), and the cross ratio is min(upper) / max(lower),
below 1 exactly when they separate.  The smallest cross ratio is the
comparison closest to separation.

Usage:
    python -I census_band.py CELLS_CERT OUTDIR

Writes band_cert.csv (one row per band, metric and order) and summary.json.
"""
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from mpmath import mp, mpf

mp.dps = 70
EPS_BASE = mpf("1e-45")
F_REL = mpf("1e-55")
THETA0 = 1.0855252345349333


def main(cells_path, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows = defaultdict(lambda: dict(sLo=None, sHi=None, pLo=None, pHi=None,
                                    sAt=None, pAt=None))
    n_cells = 0
    n_pop = 0
    with open(cells_path, newline="") as h:
        for r in csv.DictReader(h):
            n_cells += 1
            x = float(r["x"])
            if x < THETA0:
                continue
            n_pop += 1
            b, n = r["band"], int(r["n"])
            meth = r["method"]
            t = mpf(r["t"])
            tf = float(t)
            c = float(r["C"])
            F = mpf(r["F"])
            eps = float(EPS_BASE + mpf(2) ** -51 * abs(tf))
            for met in ("absolute", "relative"):
                lo = max(0.0, abs(tf) - eps - c)
                hi = abs(tf) + eps + c
                if met == "relative":
                    Fhi = float(F * (1 + F_REL))
                    Flo = float(F * (1 - F_REL))
                    lo = lo / Fhi
                    hi = hi / Flo
                row = rows[(b, met, n)]
                pl, ph, pat = ("sLo", "sHi", "sAt") if meth == "ship" \
                    else ("pLo", "pHi", "pAt")
                if row[pl] is None or lo > row[pl]:
                    row[pl] = lo
                    row[pat] = x
                if row[ph] is None or hi > row[ph]:
                    row[ph] = hi

    out_rows = []
    for (b, met, n), row in sorted(rows.items()):
        if row["sLo"] is None or row["pLo"] is None:
            continue
        if row["sHi"] < row["pLo"]:
            cert = "ship"
        elif row["pHi"] < row["sLo"]:
            cert = "product"
        else:
            cert = ""
        gap = max(row["sLo"], row["pLo"]) - min(row["sHi"], row["pHi"])
        denom = max(row["sLo"], row["pLo"])
        ratio = (min(row["sHi"], row["pHi"]) / denom) if denom > 0.0 \
            else float("inf")
        out_rows.append(dict(band=b, metric=met, n=n, cert=cert,
                             sLo=row["sLo"], sHi=row["sHi"],
                             pLo=row["pLo"], pHi=row["pHi"],
                             sAt=row["sAt"], pAt=row["pAt"],
                             gap=gap, cross_ratio=ratio))

    with open(out / "band_cert.csv", "w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["band", "metric", "n", "cert", "sLo", "sHi", "pLo",
                    "pHi", "sAt", "pAt", "separation_gap", "cross_ratio"])
        for r in out_rows:
            w.writerow([r["band"], r["metric"], r["n"], r["cert"],
                        repr(r["sLo"]), repr(r["sHi"]), repr(r["pLo"]),
                        repr(r["pHi"]), repr(r["sAt"]), repr(r["pAt"]),
                        repr(r["gap"]), repr(r["cross_ratio"])])

    counts = Counter(r["cert"] or "overlap" for r in out_rows)
    per_group = Counter((r["band"], r["metric"], r["cert"] or "overlap")
                        for r in out_rows)
    closest = min(out_rows, key=lambda r: r["cross_ratio"])
    summary = dict(cells=n_cells, population_cells=n_pop,
                   comparisons=len(out_rows), counts=dict(counts),
                   per_group=dict((f"{b}/{m}/{c}", v)
                                  for (b, m, c), v in sorted(per_group.items())),
                   closest_to_separation=dict(
                       cross_ratio=closest["cross_ratio"],
                       separation_gap=closest["gap"],
                       band=closest["band"], metric=closest["metric"],
                       n=closest["n"], cert=closest["cert"]),
                   theta0=THETA0)
    with open(out / "summary.json", "w") as h:
        json.dump(summary, h, indent=1)
        h.write("\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
