"""One-bound test with the approximation error bounded in advance.

The one-bound test of Paper A compares the upper end of the winner's interval,
U = max over the comparison set of (|Delta| + C + eps), with the loser's
largest measured error.  Here |Delta| is replaced by a bound built in advance
from the stored coefficients alone, with no 70 digit calculation:

  * a stored fit p of order n: the anchored residual identity of
    ../../apriori-bound/bounds.py, E(x) = rho E(a) + (1 - rho) [R]/(2n+1),
    with the residual R = 2x p' + (2n+1) p - exp(-x) enclosed on [a, x];
  * the recurrence evaluator on its upward path: Delta = A_n(x) E_seed(x),
    since exact recurrence from the seed s gives s_n - F_n = A_n (s - F_0).

Two enclosures of R are used:
  sampled : R's Chebyshev expansion sampled at 1,600 points per piece, plus
            the largest change between neighbouring samples (rigorous);
  coef    : the whole-piece interval from R's Chebyshev coefficients.

The rounding bound C is the one of the paper (column C of the cell table).
The margin is eps = 1e-45 + 2^-51 A.  The script also checks that the bound
built in advance contains |Delta| at every point of the comparison sets.

usage: BOYS_INCLUDE=<boys v5.3.2>/include/boys PYTHONPATH=<apriori-bound> python3 advance_one_bound.py CELLS_CSV
(PYTHONPATH must name a directory holding bounds.py, core.py and coeffs.py; the __main__ block runs without -I)
"""
import csv, sys, statistics
from collections import Counter, defaultdict
from mpmath import mp, mpf
import bounds

mp.dps = 60
SAMPLES = 1600
TH = 1.0855252345349333


class Prefix:
    """Rigorous [min, max] of R on [a, x] for x in the piece of poly."""
    def __init__(self, poly):
        self.poly = poly
        self.step = mpf(2) / SAMPLES
        vals = [bounds.p_value(poly.R, -1 + self.step * j) for j in range(SAMPLES + 1)]
        self.lo, self.hi = [], []
        lo = hi = vals[0]
        for v in vals:
            lo, hi = min(lo, v), max(hi, v)
            self.lo.append(lo); self.hi.append(hi)
        self.corr = poly.deriv_l1 * self.step / 2 + poly.tail

    def interval(self, x, method):
        if method == "coef":
            return self.poly.coef_interval
        t = self.poly.t(x)
        k = min(SAMPLES, max(0, int(mp.ceil((t + 1) / self.step))))
        return self.lo[k] - self.corr, self.hi[k] + self.corr


_pre = {}
def pre(key, poly):
    if key not in _pre:
        _pre[key] = Prefix(poly)
    return _pre[key]


def fit_err(n, band_index, x, method):
    x = mpf(x); d = 2 * n + 1
    p = bounds.fit_poly(n, band_index)
    if band_index == 0:
        lo, hi = pre(("fit", n, 0), p).interval(x, method)
        return lo / d, hi / d
    first = bounds.fit_poly(n, 0)
    lo0, hi0 = pre(("fit", n, 0), first).interval(first.b, method)
    delta = p.value(first.b) - first.value(first.b)
    rho = (first.b / x) ** (n + mpf(1) / 2)
    lo1, hi1 = pre(("fit", n, 1), p).interval(x, method)
    return (rho * (delta + lo0 / d) + (1 - rho) * lo1 / d,
            rho * (delta + hi0 / d) + (1 - rho) * hi1 / d)


def seed_err(x, method):
    x = mpf(x); ex = bounds.ext_poly(); first = bounds.fit_poly(0, 0)
    delta = ex.value(bounds.EXT_LO) - first.value(bounds.EXT_LO)
    lo0, hi0 = pre(("fit", 0, 0), first).interval(bounds.EXT_LO, method)
    rho = (bounds.EXT_LO / x) ** mpf("0.5")
    lo1, hi1 = pre(("ext",), ex).interval(x, method)
    return rho * (delta + lo0) + (1 - rho) * lo1, rho * (delta + hi0) + (1 - rho) * hi1


def amp(n, x):
    a = mpf(1); x = mpf(x)
    for k in range(1, n + 1):
        a *= (2 * k - 1) / (2 * x)
    return a


THR = None
def path(x, n):
    """The recurrence evaluator's path for x >= theta_0, from the kernel's thresholds."""
    global THR
    if THR is None:
        t = bounds.TABLE["thresholds"]
        THR = [float(t[k]) for k in range(33)]
    if n == 0:
        return "seed"
    return "recursed" if x >= THR[n] else "same-fit"


def advance(band, x, n, method, mode, which):
    bi = 0 if band == "A1" else 1
    if which == "product" or mode == "same-fit":
        lo, hi = fit_err(n, bi, x, method)
    elif mode in ("seed", "recursed"):
        lo, hi = seed_err(x, method)
        a = amp(n, x); lo, hi = a * lo, a * hi
    else:
        raise ValueError(mode)
    return max(abs(lo), abs(hi))


rows = defaultdict(dict)
for r in csv.DictReader(open(sys.argv[1], newline="")):
    if float(r["x"]) < TH:
        continue
    if r.get("mode") is None:
        r["mode"] = "product" if r["method"] == "product" else path(float(r["x"]), int(r["n"]))
    elif r["method"] == "ship":
        assert r["mode"] == path(float(r["x"]), int(r["n"])), (r["x"], r["n"], r["mode"])
    rows[(r["band"], float(r["x"]), int(r["n"]))][r["method"]] = r

P = defaultdict(list)
for (b, x, n) in rows:
    P[(b, n)].append(x)

for method in ("sampled", "coef"):
    A = {}
    worst_cover = 0.0; bad = 0; looseness = []
    for key, dd in rows.items():
        b, x, n = key
        for m, r in dd.items():
            a = advance(b, x, n, method, r["mode"], m)
            A[(key, m)] = a
            t = abs(mpf(r["t"]))
            if a < t: bad += 1
            if t > 0: looseness.append(float(a / t))
    def sc(r, met): return 1.0 / float(r["F"]) if met == "relative" else 1.0
    def mx(b, n, met, m): return max(abs(float(rows[(b, x, n)][m]["e"])) * sc(rows[(b, x, n)][m], met) for x in P[(b, n)])
    def mt(b, n, met, m): return max(abs(float(rows[(b, x, n)][m]["t"])) * sc(rows[(b, x, n)][m], met) for x in P[(b, n)])
    def U(b, n, met, m, f=1.0):
        out = 0.0
        for x in P[(b, n)]:
            r = rows[(b, x, n)][m]; a = float(A[((b, x, n), m)])
            out = max(out, (a + f * float(r["C"]) + 1e-45 + 2.0 ** -51 * a) * sc(r, met))
        return out
    def same_fit(b, n): return all(rows[(b, x, n)]["ship"]["t"] == rows[(b, x, n)]["product"]["t"] for x in P[(b, n)])
    plist = []
    proved = Counter(); cases = Counter(); proved_half = 0; ratios = []
    for b in ("A1", "A2"):
        for met in ("absolute", "relative"):
            for n in range(33):
                es, ep = mx(b, n, met, "ship"), mx(b, n, met, "product")
                if es == ep or same_fit(b, n): continue
                win = "ship" if es < ep else "product"; L = ep if win == "ship" else es
                tw, tl = mt(b, n, met, win), mt(b, n, met, "product" if win == "ship" else "ship")
                case = "L" if tw > tl else ("E" if tw == tl else "S/N")
                cases[case] += 1
                u = U(b, n, met, win)
                ratios.append(L / u)
                if u < L:
                    proved[case] += 1; plist.append((b, met, n))
                if U(b, n, met, win, 0.5) < L: proved_half += 1
    print("method", method)
    print("  points where the advance bound is below |Delta|:", bad)
    print("  advance bound / |Delta|: median %.3g, quartiles %.3g %.3g" % (
        statistics.median(looseness), *statistics.quantiles(looseness, n=4)[0::2]))
    print("  contested", sum(cases.values()), dict(cases))
    print("  one-bound test proves", sum(proved.values()), dict(proved))
    print("  with the rounding bound halved proves", proved_half)
    print("  proved:", " ".join("%s/%s/%d" % k for k in plist))
    ratios.sort()
    print("  loser/U ratio: max %.3g, median %.3g, smallest among proved %.4g" % (
        ratios[-1], statistics.median(ratios), min(v for v in ratios if v > 1)))
    sys.stdout.flush()
