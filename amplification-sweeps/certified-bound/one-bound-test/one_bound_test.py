"""One-bound test for Paper A.

For each comparison (band, error measure, order) between the direct evaluator
("product") and the recurrence evaluator ("ship") over the comparison set
(x >= theta_0), compare the upper end of the winner's band interval,
U = max(|t| + C + eps), with the loser's largest measured error.  Prints the
counts by case, the cases proved, and the factor by which the winner's
rounding bound would have to shrink for each unproved comparison.

Input: a per-point CSV with columns band,x,n,method,t,e,C,eps,F
  main test set : amplification-sweeps/certified-bound/results-underflow-fix/cells_cert.csv
  dense test set: output of first-grid/classification-9353/validate_first_grid_dump.py
  held-out set  : output of heldout_dump.py in this folder
usage: python3 -I one_bound_test.py CELLS_CSV
"""
import csv, statistics, sys
from collections import Counter, defaultdict

TH = 1.0855252345349333                     # theta_0
data = defaultdict(dict)
for r in csv.DictReader(open(sys.argv[1], newline="")):
    data[(r["band"], float(r["x"]), int(r["n"]))][r["method"]] = dict(
        t=float(r["t"]), e=float(r["e"]), C=float(r["C"]), eps=float(r["eps"]), F=float(r["F"]))
P = defaultdict(list)
for (b, x, n) in data:
    if x >= TH:
        P[(b, n)].append(x)

def sc(d, met): return 1.0 / d["F"] if met == "relative" else 1.0
def mx(b, n, met, m, k): return max(abs(data[(b, x, n)][m][k]) * sc(data[(b, x, n)][m], met) for x in P[(b, n)])
def h(d): return d["C"] + d["eps"]
def upper(b, n, met, m): return max((abs(data[(b, x, n)][m]["t"]) + h(data[(b, x, n)][m])) * sc(data[(b, x, n)][m], met) for x in P[(b, n)])
def same_fit(b, n): return all(data[(b, x, n)]["ship"]["t"] == data[(b, x, n)]["product"]["t"] for x in P[(b, n)])
def smallest_radius_band(b, n, met, m):     # band interval with the smallest valid radius ||e|-|t||
    lo = hi = 0.0
    for x in P[(b, n)]:
        d = data[(b, x, n)][m]; s = sc(d, met); t = abs(d["t"]) * s; r = abs(abs(d["e"]) * s - t)
        lo = max(lo, max(0.0, t - r)); hi = max(hi, t + r)
    return lo, hi

cases, proved, need, ratios = Counter(), Counter(), [], []
for b in ("A1", "A2"):
    for met in ("absolute", "relative"):
        for n in range(33):
            es, ep = mx(b, n, met, "ship", "e"), mx(b, n, met, "product", "e")
            if es == ep: cases["exact tie"] += 1; continue
            if same_fit(b, n): cases["same fit"] += 1; continue
            win, lose = ("ship", "product") if es < ep else ("product", "ship")
            tw, tl = mx(b, n, met, win, "t"), mx(b, n, met, lose, "t")
            if tw > tl: case = "larger approximation error wins"
            elif tw == tl: case = "equal approximation errors"
            else:
                _, hw = smallest_radius_band(b, n, met, win); ll, _ = smallest_radius_band(b, n, met, lose)
                case = "smaller wins, smallest valid radius separates" if hw < ll else "smaller wins, no valid radius separates"
            cases[case] += 1
            U, L = upper(b, n, met, win), (ep if win == "ship" else es)
            if U < L:
                proved[case] += 1; ratios.append(L / U)
            else:
                lam = min((L - abs(data[(b, x, n)][win]["t"]) * sc(data[(b, x, n)][win], met))
                          / (h(data[(b, x, n)][win]) * sc(data[(b, x, n)][win], met)) for x in P[(b, n)])
                need.append(1 / lam)

for c in sorted(cases): print("%-48s %3d  proved %3d" % (c, cases[c], proved[c]))
mc = sum(v for k, v in cases.items() if k not in ("exact tie", "same fit"))
print("comparisons between the two evaluators", mc, " proved", sum(proved.values()))
print("smallest loser/upper ratio among proved %.4g" % min(ratios))
need.sort()
print("unproved", len(need), " shrink factor min %.4g median %.4g max %.4g" % (need[0], statistics.median(need), need[-1]))
for k in (2, 4, 10): print("  factor <= %d proves %d" % (k, sum(1 for v in need if v <= k)))

# How far could the rounding bound shrink and still contain every measured
# rounding error on the comparison sets?  And what does a halved bound prove?
worst = max((abs(d["e"] - d["t"]) - d["eps"]) / d["C"] for (b, x, n), dd in data.items()
            if x >= TH for d in dd.values() if d["C"] > 0)
print("largest |e - t| / C over the comparison sets %.4g" % worst)
half = 0
for b in ("A1", "A2"):
    for met in ("absolute", "relative"):
        for n in range(33):
            es, ep = mx(b, n, met, "ship", "e"), mx(b, n, met, "product", "e")
            if es == ep or same_fit(b, n): continue
            win = "ship" if es < ep else "product"; L = ep if win == "ship" else es
            U = max((abs(data[(b, x, n)][win]["t"]) + 0.5 * data[(b, x, n)][win]["C"] + data[(b, x, n)][win]["eps"])
                    * sc(data[(b, x, n)][win], met) for x in P[(b, n)])
            half += U < L
print("proved with the rounding bound halved", half)
