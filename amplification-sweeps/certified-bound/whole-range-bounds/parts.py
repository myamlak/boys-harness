"""Where the recurrence evaluator's rounding error comes from, and how large
the winning margins are, on the main test set (comparison sets x >= theta0)."""
import csv, sys, math, statistics
from collections import defaultdict, Counter
import os
sys.path.insert(0, os.environ.get("CERT_CODE", "../../code"))
import model
model.configure(kernel=os.environ.get("BOYS_ROOT"))
from mpmath import mp, mpf
import bounds, range_proof as R
mp.dps = 50
EXP = model.load_exp()
rows = defaultdict(dict)
for r in csv.DictReader(open(sys.argv[1], newline="")):
    x = float(r["x"])
    if x < R.TH: continue
    rows[(r["band"], int(r["n"]))].setdefault(r["method"], {})[x] = r
def sc(r, met): return 1.0 / float(r["F"]) if met == "relative" else 1.0
def worst(b, n, met, m, col="e"):
    best = (-1, None)
    for x, r in rows[(b, n)][m].items():
        v = abs(float(r[col])) * sc(r, met)
        if v > best[0]: best = (v, x)
    return best

def parts(n, x):
    """Split r of the recurrence evaluator at x (upward path or seed) into
    seed rounding (amplified), exponential, and the recurrence steps."""
    expx = EXP[x][1]
    seed_d = model.eval_ext_seed(x)[0]
    seed_x = bounds.ext_poly().value(mpf(x))
    A = R.amp(n, x)
    # exact sensitivity of s_n to expx: d_l = ((l-1/2) d_{l-1} - 1)/x
    d = mpf(0)
    for l in range(1, n + 1): d = ((l - mpf(1) / 2) * d - 1) / mpf(x)
    return float(A * (mpf(seed_d) - seed_x)), float(d * (mpf(expx) - mp.exp(-mpf(x)) / 2))

cases = Counter(); paths = Counter(); rev = []
margins = []
for b in ("A1", "A2"):
    for met in ("absolute", "relative"):
        for n in range(33):
            es, xs = worst(b, n, met, "ship"); ep, xp = worst(b, n, met, "product")
            same = all(rows[(b, n)]["ship"][x]["t"] == rows[(b, n)]["product"][x]["t"] for x in rows[(b, n)]["ship"])
            if es == ep or same: continue
            win = "ship" if es < ep else "product"
            tw = worst(b, n, met, win, "t")[0]; tl = worst(b, n, met, "product" if win == "ship" else "ship", "t")[0]
            case = "L" if tw > tl else ("E" if tw == tl else "S")
            W, Lv = min(es, ep), max(es, ep)
            margins.append((Lv / W, case, b, met, n))
            if case in ("L", "E"):
                r = rows[(b, n)]["ship"][xs]; mode = r["mode"]
                rr = float(r["r"]); line = [b, met, n, win, mode, xs, rr]
                if mode in ("recursed", "seed"):
                    s, e = parts(n, xs); line += [s, e, rr - s - e]
                rev.append((case, line))
print("comparisons", len(margins), Counter(m[1] for m in margins))
print("\nloser = recurrence at its worst argument, reversals (L) and equal (E):")
for case, l in rev:
    if len(l) > 7:
        print(case, "%s %-8s n=%2d win=%-7s %-8s x=%.4f r=%+.3e seed=%+.3e exp=%+.3e steps=%+.3e" % tuple(l))
    else:
        print(case, "%s %-8s n=%2d win=%-7s %-8s x=%.4f r=%+.3e" % tuple(l))
print("\nmode at loser's worst:", Counter((c, l[4]) for c, l in rev))
rat = sorted(m[0] for m in margins)
print("\nmargin = loser worst / winner worst over all", len(rat))
for th in (1.01, 1.1, 1.5, 2, 10):
    print("  >= %.2f: %d of %d; reversals: %d of %d" % (th, sum(v >= th for v in rat), len(rat),
          sum(m[0] >= th for m in margins if m[1] == "L"), sum(m[1] == "L" for m in margins)))
print("  reversal margins:", " ".join("%.3g" % m[0] for m in sorted(margins) if m[1] == "L"))
print("  median all %.3g, median reversals %.3g" % (statistics.median(rat), statistics.median([m[0] for m in margins if m[1] == "L"])))
