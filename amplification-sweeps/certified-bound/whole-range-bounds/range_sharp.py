"""One-bound test with the sharper bounds, at the tested arguments and over
whole comparison ranges.
usage: python3 range_sharp.py N NAME=CELLS_CSV [NAME=CELLS_CSV ...]
N = subintervals per band (split further at the kernel's thresholds)."""
import csv, sys
from collections import Counter, defaultdict
from multiprocessing import Pool
import numpy as np
import sharp as S
CH = 8
def rng(a):
    bi, N, part = a
    G = S.band_grid(bi, N); g = S.Grid(G.x1[part::CH], G.x2[part::CH])
    o, _, flo = S.bounds(g, bi); r = {}
    for (m, n), (D, C) in o.items():
        U = (D + C) * S.GUARD
        r[(bi, m, n, "absolute")] = U.max(); r[(bi, m, n, "relative")] = (U / flo[n]).max() * S.GUARD
    return r
def pts(a):
    path, bi, part = a; band = ("A1", "A2")[bi]
    d = defaultdict(dict)
    for r in csv.DictReader(open(path, newline="")):
        if r["band"] == band and float(r["x"]) >= S.TH0:
            d[float(r["x"])][(r["method"], int(r["n"]))] = (float(r["t"]), float(r["e"]), float(r["F"]))
    xs = sorted(d)[part::CH]; g = S.Grid(xs, xs); o, _, _ = S.bounds(g, bi); r = {}
    for m in ("ship", "product"):
        for n in range(33):
            t, e, F = np.array([d[x][(m, n)] for x in xs]).T; U = sum(o[(m, n)]) * S.GUARD
            for met, w in (("absolute", 1.0), ("relative", 1 / F)):
                # e: less the reference error (5e-59 F) and the last-digit rounding of the printed values
                r[(bi, m, n, met)] = (np.max(abs(e) * w), np.max(abs(t) * w), np.max(U * w) * (1 + 1e-14),
                                    np.max((abs(t) * (1 - 1e-14) - o[(m, n)][1] * S.GUARD) * w), np.max(abs(e - t) / o[(m, n)][1]))
            r[(bi, n)] = all(d[x][("ship", n)][0] == d[x][("product", n)][0] for x in xs)
    return r
def merge(l):
    o = {}
    for r in l:
        for k, v in r.items():
            o[k] = v if k not in o else (o[k] and v if isinstance(v, bool) else np.maximum(o[k], v))
    return o
if __name__ == "__main__":
    N = int(sys.argv[1])
    with Pool(4) as p:
        U = merge(p.map(rng, [(b, N, k) for b in (0, 1) for k in range(CH)]))
        for a in sys.argv[2:]:
            name, path = a.split("=", 1)
            P = merge(p.map(pts, [(path, b, k) for b in (0, 1) for k in range(CH)], chunksize=1))
            cnt = Counter(); lines = []
            for b in (0, 1):
                for met in ("absolute", "relative"):
                    for n in range(33):
                        s, q = P[(b, "ship", n, met)], P[(b, "product", n, met)]
                        if s[0] == q[0] or P[(b, n)]: continue
                        w, l = ("ship", "product") if s[0] < q[0] else ("product", "ship")
                        W, L = P[(b, w, n, met)], P[(b, l, n, met)]
                        case = "L" if W[1] > L[1] else "E" if W[1] == L[1] else "S"
                        lo = L[0] * (1 - 1e-13); pt, ra = lo / W[2], lo / U[(b, w, n, met)]
                        tw = max(L[3], 0) * (1 - 1e-13); cnt[(case, w, "all")] += 1; cnt[(case, w, "two")] += int(tw > W[2]); cnt[(case, w, "tworange")] += int(tw > U[(b, w, n, met)]); cnt[(case, w, "tested")] += int(pt > 1); cnt[(case, w, "range")] += int(ra > 1)
                        lines.append("B%d %-8s %2d %-10s %s  winner [%.4e, %.4e] loser [%.4e, %.4e] U=%.4e L=%.4e  tested %8.3f  range %8.3f %s" % (
                            b + 1, met, n, "direct" if w == "product" else "recurrence", case, max(W[3], 0), W[2], max(L[3], 0), L[2], U[(b, w, n, met)], lo, pt, ra, "PROVED" if ra > 1 else ""))
            print("==", name, "N", N)
            for c in "LES":
                print("  case", c, {(w, k): cnt[(c, w, k)] for w in ("product", "ship") for k in ("all", "two", "tworange", "tested", "range")})
            print("  total", {k: sum(v for q, v in cnt.items() if q[2] == k) for k in ("all", "two", "tworange", "tested", "range")})
            print("\n".join(lines))
