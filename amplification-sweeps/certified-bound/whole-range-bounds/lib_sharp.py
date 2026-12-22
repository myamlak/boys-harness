"""Sharper bound of Libint2 2.13.1 FmEval_Chebyshev7 on cells, and the one-bound
test against the direct evaluator of boys v5.3.2 with the bound of sharp.py.

The only rounding before the powers is fl(7x); 7x - i - 1/2 is then exact.
Given the computed offset z, the powers carry local roundings e2..e7 whose
first-order weights are polynomials in z; second-order terms are covered by
SEC.  d_0 * 1 is exact.  Local roundings: half a unit in the last place of
the binade of the largest result.  Valid for separate and for fused lanes.
usage: python3 lib_sharp.py CELLS_CERT LIBINT_CELLS NCELL NSUB
"""
import csv, lzma, os, sys
from collections import defaultdict
from multiprocessing import Pool
import numpy as np
from flint import arb
import sharp as S
import lib_range as L
loc = S.loc; GUARD = S.GUARD; DEL = 1e-13

def sup(c, z, w):
    """upper bound of |sum c_k z^k| on z +- w (coefficients exact to 1 ulp)"""
    c = np.asarray(c, float); a = np.abs(z) + w
    val = np.polyval(c[::-1], z); d = c[1:] * np.arange(1, len(c)); d1 = np.polyval(d[::-1], z) if len(d) else 0 * z
    dd = np.abs(d[1:]) * np.arange(1, len(d)); d2 = np.polyval(dd[::-1], a) if len(dd) else 0 * z
    return np.abs(val) + np.abs(d1) * w + d2 * w * w / 2 + 1e-14 * np.polyval(np.abs(c)[::-1], a)

def cells(iv, m, x1, x2):
    """(approximation, rounding) on cells [x1, x2] of piece iv"""
    P = L.Piece(iv, m); d = [float(v) for v in L.TAB[iv][m]]
    # offsets in floats: 7x - iv - 1/2, rounding below 1e-13, covered by widening
    z1 = 7 * x1 - iv - 0.5; z2 = 7 * x2 - iv - 0.5; z = (z1 + z2) / 2; w = (z2 - z1) / 2 + 1e-13; a = np.abs(z) + w
    e = [float(v.mid()) for v in P.e]; D = sup(e, z, w) + S.fu(P.rem) + 1e-14 * sum(abs(q) * 0.5001 ** k for k, q in enumerate(e))
    ez = loc(7 * x2 * (1 + 1e-15))
    pw = lambda k: loc(a ** k * (1 + 1e-12))
    c2 = [d[2], d[3], 2 * d[4], 2 * d[5], 2 * d[6], 3 * d[7]]
    c3 = [d[3], 0, d[5], 2 * d[6], d[7]]; c4 = [d[4], 0, 0, d[7]]
    tot = sup([k * d[k] for k in range(1, 8)], z, w) * ez + sup(c2, z, w) * pw(2) + sup(c3, z, w) * pw(3) + sup(c4, z, w) * pw(4) \
        + abs(d[5]) * pw(5) + abs(d[6]) * pw(6) + abs(d[7]) * pw(7)
    tiny = 1e-13 * sum(abs(q) for q in d)
    mo = lambda ks: [d[k] if k in ks else 0.0 for k in range(8)]
    for k in range(1, 8): tot = tot + loc(abs(d[k]) * a ** k * (1 + 1e-12))
    for ks in ((0, 4), (1, 5), (2, 6), (3, 7), (0, 1, 4, 5), (2, 3, 6, 7), range(8)):
        tot = tot + loc(sup(mo(ks), z, w) + tiny)
    return D * GUARD, (tot + 1e-27 * sum(abs(q) for q in d)) * GUARD      # SEC: < 100 products of two roundings

def job(a):
    n, xsv, ref, NC = a; out = {}
    for bi, (lo, hi) in enumerate(((S.TH0, S.B1), (S.B1, S.X0))):
        U = [0.0, 0.0]
        for iv in range(int(lo * 7) - 1, int(hi * 7) + 2):
            xa, xb = max(lo, iv / 7 - DEL), min(hi, (iv + 1) / 7 + DEL)
            if xa >= xb: continue
            e = np.linspace(xa, xb, NC + 1); e[0], e[-1] = xa, xb
            D, C = cells(iv, n, e[:-1], e[1:]); g = (D + C) * GUARD
            Fl = np.array([float(L.F(n, x).mid()) for x in e[1:].tolist()]) * (1 - 1e-15)
            U = [max(U[0], g.max()), max(U[1], (g / Fl).max() * GUARD)]
        out[("range", bi)] = U
        M = [0.0, 0.0]; T = [0.0, 0.0]; r = [0.0, 0.0]
        for x, v in xsv:
            if not lo <= x < hi: continue
            f = L.F(n, x); er = float(abs(arb(v) - f).lower().mid()) * (1 - 1e-15); F = float(f.mid()); X = np.array([x])
            D, C = cells(int(x * 7.0), n, X, X); g = float(((D + C) * GUARD)[0])
            M = [max(M[0], er), max(M[1], er / F * (1 - 1e-15))]; T = [max(T[0], g), max(T[1], g / F * (1 + 1e-14))]
            rr = abs(arb(v) - L.mval([arb(q) for q in L.TAB[int(x * 7.0)][n]], L.Piece(int(x * 7.0), n).s_of(x)))
            r = [max(r[0], er / g), max(r[1], float(rr.mid()) / C[0])]
        out[("meas", bi)] = M; out[("point", bi)] = T; out[("check", bi)] = r
    return n, out

def direct(a):
    bi, N, k = a; G = S.band_grid(bi, N); g = S.Grid(G.x1[k::8], G.x2[k::8]); hi, flo = S.fvals(g); r = {}
    for n in range(33):
        A, b, c = S.fit(n, bi); U = (S.approx(g, A, b, c, n) + S.direct_rounding(g, A, b, c)) * GUARD
        r[(bi, n)] = np.array([U.max(), (U / flo[n]).max() * GUARD])
    return r

if __name__ == "__main__":
    lib = defaultdict(list)
    for ln in lzma.open(sys.argv[2], "rt"):
        if ln.startswith("libint2_chebyshev7 "):
            q = dict(p.split("=", 1) for p in ln.split()[1:]); x = float(q["x"])
            lib[int(q["n"])].append((x, float(q["value"])))
    xs = {x for x, _ in lib[0] if S.TH0 <= x < S.X0}; dm = defaultdict(lambda: [0.0, 0.0]); have = set(); dp = {}
    for r in csv.DictReader(open(sys.argv[1], newline="")):
        x = float(r["x"])
        if r["method"] == "product" and x in xs:
            have.add(x); k = (0 if x < S.B1 else 1, int(r["n"])); e = abs(float(r["e"])) * (1 - 1e-13)
            dm[k] = [max(dm[k][0], e), max(dm[k][1], e / float(r["F"]) * (1 - 1e-14))]
    hx = sorted(have)
    with Pool(4) as p:
        U = {}
        for r in p.map(direct, [(b, int(sys.argv[4]), k) for b in (0, 1) for k in range(8)], chunksize=1):
            for k, v in r.items(): U[k] = np.maximum(U.get(k, 0), v)
        o = dict(p.map(job, [(n, [q for q in lib[n] if q[0] in have], None, int(sys.argv[3])) for n in range(33)], chunksize=1))
    for b in (0, 1):
        g = S.Grid([x for x in hx if (x >= S.B1) == b], [x for x in hx if (x >= S.B1) == b]); hi, flo = S.fvals(g)
        for n in range(33):
            A, bb, c = S.fit(n, b); q = S.approx(g, A, bb, c, n) + S.direct_rounding(g, A, bb, c); dp[(b, n)] = [q.max(), (q / flo[n]).max()]
    print("arguments", sum(x < S.B1 for x in hx), sum(x >= S.B1 for x in hx), " max |error|/bound %.3f  max |rounding|/C %.3f" % tuple(max(o[n][("check", b)][i] for n in o for b in (0, 1)) for i in (0, 1)))
    cnt = defaultdict(lambda: [0, 0, 0]); lines = []
    for b in (0, 1):
        for i, met in enumerate(("absolute", "relative")):
            for n in range(33):
                l, q = o[n][("meas", b)][i], dm[(b, n)][i]; win = "libint2" if l < q else "direct"
                Lo = q if win == "libint2" else l
                pt = Lo / (o[n][("point", b)][i] if win == "libint2" else dp[(b, n)][i]); ra = Lo / (o[n][("range", b)][i] if win == "libint2" else U[(b, n)][i])
                k = cnt[(b + 1, met, win)]; k[0] += 1; k[1] += int(pt > 1); k[2] += int(ra > 1)
                lines.append("B%d %s %2d %-7s L=%.4e margin %.3f tested %.3f range %.3f %s" % (b + 1, met, n, win, Lo, max(l, q) / min(l, q), pt, ra, "PROVED" if ra > 1 else ""))
    for k, v in cnt.items(): print(*k, "comparisons/tested/range", v)
    print("total", np.sum(list(cnt.values()), axis=0)); print("\n".join(lines))
