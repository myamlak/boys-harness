"""For each comparison that only the smallest sound radius separates (836-argument
grid), find the factor by which the certified radius h = C + eps of both evaluators
must be scaled down, uniformly, for the band intervals to separate in the measured
direction. Logic and input as classify_9353.py (boys-harness, tag
paper-a-data-2026-12-18). usage: python3 -I shrink_factor.py cells_cert.csv"""
import csv, sys, statistics
from collections import defaultdict
TH = 1.0855252345349333
data = defaultdict(dict)
for r in csv.DictReader(open(sys.argv[1], newline="")):
    data[(r["band"], float(r["x"]), int(r["n"]))][r["method"]] = dict(
        t=float(r["t"]), e=float(r["e"]), C=float(r["C"]), eps=float(r["eps"]),
        F=float(r["F"]), mode=r["mode"])
P = defaultdict(list)
for (b, x, n) in data:
    if x >= TH: P[(b, n)].append(x)
sc = lambda d, met: 1.0 / d["F"] if met == "relative" else 1.0
def mx(b, n, met, m, k): return max(abs(data[(b, x, n)][m][k]) * sc(data[(b, x, n)][m], met) for x in P[(b, n)])
def band(b, n, met, m, mode, lam=1.0):
    lo = hi = 0.0
    for x in P[(b, n)]:
        d = data[(b, x, n)][m]; s = sc(d, met); t = abs(d["t"]) * s
        h = abs(abs(d["e"]) * s - t) if mode == "magmin" else lam * (d["C"] + d["eps"]) * s
        lo = max(lo, max(0.0, t - h)); hi = max(hi, t + h)
    return lo, hi
def sep(b, n, met, mode, lam=1.0):
    ls, hs = band(b, n, met, "ship", mode, lam); lp, hp = band(b, n, met, "product", mode, lam)
    return "ship" if hs < lp else "product" if hp < ls else None
out = []
for b in ("A1", "A2"):
    for met in ("absolute", "relative"):
        for n in range(33):
            es, ep = mx(b, n, met, "ship", "e"), mx(b, n, met, "product", "e")
            if es == ep: continue
            meas = "ship" if es < ep else "product"
            ts, tp = mx(b, n, met, "ship", "t"), mx(b, n, met, "product", "t")
            if ts == tp or (meas == "ship") == (ts > tp): continue
            if sep(b, n, met, "magmin") != meas: continue
            lo, hi = 0.0, 1.0          # sep(lo) true (lam->0 gives point truncation), sep(hi) false
            assert sep(b, n, met, "cert", 1e-30) == meas
            lo = 1e-30
            for _ in range(200):
                mid = (lo * hi) ** 0.5
                if sep(b, n, met, "cert", mid) == meas: lo = mid
                else: hi = mid
            out.append((b, met, n, meas, 1.0 / lo))
f = sorted(o[4] for o in out)
print("comparisons", len(out))
print("shrink factor: min %.4g  q1 %.4g  median %.4g  q3 %.4g  max %.4g" % (
    f[0], statistics.quantiles(f, n=4)[0], statistics.median(f), statistics.quantiles(f, n=4)[2], f[-1]))
for o in sorted(out, key=lambda o: o[4]): print(*o[:4], "%.4g" % o[4])
