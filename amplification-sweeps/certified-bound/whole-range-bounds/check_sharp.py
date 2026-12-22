"""Every measured error against the sharper bounds.  usage: check_sharp.py CSV..."""
import csv, sys, statistics
from multiprocessing import Pool
import numpy as np
from flint import arb
import sharp as S
def job(a):
    path, bi, part = a
    band = "A1" if bi == 0 else "A2"
    rows = {(r["method"], int(r["n"]), float(r["x"])): r for r in csv.DictReader(open(path, newline=""))
            if r["band"] == band and float(r["x"]) >= S.TH0}
    xs = sorted({k[2] for k in rows})[part::4]; g = S.Grid(xs, xs); o, _, _ = S.bounds(g, bi); res = []
    for (m, n), (D, C) in o.items():
        for i, x in enumerate(xs):
            r = rows[(m, n, x)]; t = arb(r["t"]); rr = abs(float(r["e"]) - float(r["t"]))
            res.append((m, r.get("mode", "all"), rr / C[i], (abs(float(r["t"])) - 1.1e-45) / D[i], abs(D[i] / abs(float(r["t"])) - 1) if float(r["t"]) else 0, float(r["C"]) / C[i]))
    return res
if __name__ == "__main__":
    with Pool(4) as p:
        for path in sys.argv[1:]:
            R = sum(p.map(job, [(path, b, k) for b in (0, 1) for k in range(4)]), [])
            print(path.split("/")[-1], len(R))
            for m in sorted({q[:2] for q in R}):
                q = [z for z in R if z[:2] == m]; rat = [z[5] for z in q]
                print("  %-8s %-9s %6d  max |r|/C %.3f  max |Delta|/D %.12f  max |D/|Delta|-1| %.1e  old/new C median %.2f [%.2f, %.2f]" % (
                    *m, len(q), max(z[2] for z in q), max(z[3] for z in q), max(z[4] for z in q), statistics.median(rat), min(rat), max(rat)))
