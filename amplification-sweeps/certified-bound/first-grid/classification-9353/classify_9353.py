"""Paper A r9 review: the comparison classification of main Section 4 on the
9,353-argument first grid.  Logic copied from the deposited
amplification-sweeps/certified-bound/oracle/analysis.py (paper-a-review-evidence-
2026-12-05-v2): measured ordering, truncation class (reversal / tie / same-fit /
agreeing), and separation at the certified radius and at the smallest sound
magnitude radius ||e|-|t||.  Input: a cells table with band,x,n,method,t,e,r,C,eps,F,mode
written by validate_first_grid_dump.py (validate_first_grid.py plus a dump).
usage: python3 classify_9353.py CELLS_CSV"""
import csv, sys, json
from collections import defaultdict
TH = 1.0855252345349333
data = defaultdict(dict)
for r in csv.DictReader(open(sys.argv[1], newline="")):
    data[(r["band"], float(r["x"]), int(r["n"]))][r["method"]] = dict(
        t=float(r["t"]), e=float(r["e"]), r=float(r["r"]), C=float(r["C"]),
        eps=float(r["eps"]), F=float(r["F"]), mode=r["mode"])
P = defaultdict(list)
for (b, x, n) in data:
    if x >= TH: P[(b, n)].append(x)
sc = lambda d, met: 1.0 / d["F"] if met == "relative" else 1.0
def mx(b, n, met, m, k): return max(abs(data[(b, x, n)][m][k]) * sc(data[(b, x, n)][m], met) for x in P[(b, n)])
def band(b, n, met, m, mode):
    lo = hi = 0.0
    for x in P[(b, n)]:
        d = data[(b, x, n)][m]; s = sc(d, met); t = abs(d["t"]) * s
        h = abs(abs(d["e"]) * s - t) if mode == "magmin" else (d["C"] + d["eps"]) * s
        lo = max(lo, max(0.0, t - h)); hi = max(hi, t + h)
    return lo, hi
def sep(b, n, met, mode):
    ls, hs = band(b, n, met, "ship", mode); lp, hp = band(b, n, met, "product", mode)
    return "ship" if hs < lp else "product" if hp < ls else None
st = defaultdict(int); rows = []
for b in ("A1", "A2"):
    for met in ("absolute", "relative"):
        for n in range(33):
            es, ep = mx(b, n, met, "ship", "e"), mx(b, n, met, "product", "e")
            if es == ep: st["measured_tie"] += 1; continue
            st["strict"] += 1; meas = "ship" if es < ep else "product"
            ts, tp = mx(b, n, met, "ship", "t"), mx(b, n, met, "product", "t")
            if ts == tp:
                same = all(data[(b, x, n)]["ship"]["mode"] == "same-fit" for x in P[(b, n)])
                cls = "same_fit_tie" if same else "mixed_tie"
            elif (meas == "ship") == (ts > tp): cls = "reversal"
            else: cls = "agreeing"
            c, m = sep(b, n, met, "cert"), sep(b, n, met, "magmin")
            if cls == "agreeing": cls += "_magmin_sep" if m == meas else "_no_sep"
            st[cls] += 1
            st["cert_sep"] += (c == meas); st["cert_wrong"] += (c not in (None, meas))
            st["magmin_sep"] += (m == meas); st["magmin_wrong"] += (m not in (None, meas))
            rows.append((b, met, n, meas, cls))
print(json.dumps(dict(st), indent=1, sort_keys=True))
json.dump(dict(stats=dict(st), rows=rows), open(sys.argv[1] + ".classes.json", "w"), indent=0)
