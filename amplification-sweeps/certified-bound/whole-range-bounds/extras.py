"""Tightness of the bound on the comparison sets, and the factor by which the
winner's rounding bound would have to shrink in the unproved comparisons."""
import csv, sys, statistics
from collections import defaultdict
from multiprocessing import Pool
import numpy as np
import sharp as S
def job(a):
    path, bi, k = a; d = defaultdict(dict)
    for r in csv.DictReader(open(path, newline="")):
        if r["band"] == ("A1", "A2")[bi] and float(r["x"]) >= S.TH0:
            d[float(r["x"])][(r["method"], int(r["n"]))] = (float(r["t"]), float(r["e"]), float(r["F"]))
    xs = sorted(d)[k::4]; g = S.Grid(xs, xs); o, _, _ = S.bounds(g, bi)
    return [(bi, m, n, x, *d[x][(m, n)], C[i]) for (m, n), (D, C) in o.items() for i, x in enumerate(xs)]
if __name__ == "__main__":
    for path in sys.argv[1:]:
        with Pool(4) as p: R = sum(p.map(job, [(path, b, k) for b in (0, 1) for k in range(4)]), [])
        rr = [(abs(e - t) / C, bi, m, n, x) for bi, m, n, x, t, e, F, C in R]
        q = sorted(1 / z[0] for z in rr if z[0] > 0); print(path.split("/")[-1], len(R), "worst", max(rr), "bound/actual median %.2f quartiles %.2f %.2f" % (statistics.median(q), q[len(q) // 4], q[3 * len(q) // 4]))
        P = defaultdict(list)
        for z in R: P[(z[0], z[2], z[1])].append(z[3:])
        need = []
        for b in (0, 1):
            for n in range(33):
                s, p = np.array(P[(b, n, "ship")]), np.array(P[(b, n, "product")])
                if (s[:, 1] == p[:, 1]).all(): continue
                for met in "ar":
                    W = [1 / v[:, 3] if met == "r" else 1.0 for v in (s, p)]
                    es, ep = [np.max(abs(v[:, 2]) * w) for v, w in zip((s, p), W)]
                    if es == ep: continue
                    v, w, L = (s, W[0], ep) if es < ep else (p, W[1], es)
                    lam = np.min((L - abs(v[:, 1]) * w) / (v[:, 4] * w))
                    if lam <= 1: need.append((1 / lam, b, met, n, "ship" if es < ep else "product"))
        need.sort(); print("  unproved", len(need), "factor min %.3f median %.2f max %.2f" % (need[0][0], statistics.median(z[0] for z in need), need[-1][0]), "<=1.5:", sum(z[0] <= 1.5 for z in need), "<=2:", sum(z[0] <= 2 for z in need), "won by recurrence:", sum(z[4] == "ship" for z in need))
        if "9353" not in path:
            for b, m, n in ((0, "a", 16), (0, "a", 2), (0, "a", 1)):
                for ev in ("ship", "product"):
                    v = np.array(P[(b, n, ev)]); print("  fig", b, m, n, ev, "lower %.5e upper %.5e maxDelta %.5e maxerr %.5e" % (max(0, np.max(abs(v[:, 1]) - v[:, 4])), np.max(abs(v[:, 1]) + v[:, 4]), np.max(abs(v[:, 1])), np.max(abs(v[:, 2]))))
