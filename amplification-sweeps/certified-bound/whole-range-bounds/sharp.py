"""Sharper error bounds of both evaluators (boys v5.3.2), at given arguments
or over whole subintervals.

Rounding: in the direct evaluator, once the mapped argument is computed, and
in the split Clenshaw scheme, once the mapped argument and v = 2t^2 - 1 are
computed, every later operation is linear.  Local roundings therefore reach
the result with exact signed weights, whose sizes are bounded as polynomials
in t.  A local rounding is at most half a unit in the last place of the
binade of the largest possible result, and zero where the operation is exact
(doubling, products with 1 and 1/2, Sterbenz subtractions).
Approximation: p - F_n as a Chebyshev series from the Taylor series of F_n
about the midpoint of the fit, with a proved remainder.
Exact quantities are Arb balls; upper bounds are collected in doubles and
every sum is multiplied by GUARD, which covers its own rounding.
"""
import math, os, sys
import numpy as np
from flint import arb, arb_mat, ctx
import range_arb as R
ctx.prec = 240
u = 2.0 ** -53; ETA = 2.0 ** -1070; GUARD = 1 + 1e-12
TB = R.TABLE; TH0 = R.TH; B1 = TB["pieces"][0]["b"]; X0 = TB["ext_hi"]
THR = TB["thresholds"]
KT = 90
HALF = arb(1) / 2


def fu(v):
    return float(v.abs_upper().mid()) * (1 + 1e-15) + 5e-324


def loc(M):
    """bound on one rounding to nearest whose result has size at most M"""
    return np.where(np.asarray(M) > 0, 2.0 ** (np.frexp(M)[1] - 1.0) * u, 0.0) + ETA


def served(n):
    return TH0 if n == 0 else THR[n]


class Grid:
    """closed cells [x1, x2] (doubles) and Chebyshev values at cell midpoints"""
    def __init__(self, x1, x2):
        self.x1 = np.array(x1); self.x2 = np.array(x2); self.N = len(x1); self.maps = {}

    def map(self, a, b):
        if (a, b) not in self.maps:
            m = (arb(a) + arb(b)) / 2; h = (arb(b) - arb(a)) / 2
            tm, hw = [], []
            for p, q in zip(self.x1.tolist(), self.x2.tolist()):
                t1 = (arb(p) - m) / h; t2 = (arb(q) - m) / h
                if p == q:
                    tm.append(t1); hw.append(0.0); continue
                c = arb(float(((t1 + t2) / 2).mid())); tm.append(c)
                hw.append(max(fu(t2 - c), fu(c - t1)))
            rows = [[arb(1)] * self.N, tm]
            for k in range(2, KT + 1):
                p, q = rows[-1], rows[-2]
                rows.append([2 * t * v - w for t, v, w in zip(tm, p, q)])
            self.maps[(a, b)] = (tm, np.array(hw), arb_mat(rows))
        return self.maps[(a, b)]

    def sups(self, a, b, polys, extra=0.0):
        """upper bounds of |P| on the cells (widened by extra in t)"""
        tm, hw, T = self.map(a, b); hw = hw + extra
        D = KT + 1
        def mat(ps):
            return arb_mat([[p[j] if j < len(p) else arb(0) for j in range(D)] for p in ps]) * T
        def flo(M):
            return np.array([[fu(v) for v in row] for row in M.tolist()])
        V = flo(mat(polys)); V1 = flo(mat([R.cheb_deriv(p) for p in polys]))
        out = np.empty_like(V)
        for i, p in enumerate(polys):
            s2 = sum(fu(v) * j * j * (j * j - 1) / 3 for j, v in enumerate(p))
            l1 = sum(fu(v) for v in p)
            g = V[i] + V1[i] * hw + s2 * hw * hw / 2
            out[i] = np.minimum(g, l1 * (1 + 1e-9)) * GUARD
        return out


def full_cell():
    return R.Cell(arb(-1), arb(1))


def map_error(g, a, b):
    """bound on |t_hat - t| on each cell"""
    x1, x2 = g.x1, g.x2; den = b - a
    dden = fu(arb(b) - arb(a) - arb(den))
    q = 2 * (x2 - a) / den * (1 + 1e-14)                      # size of the quotient
    exact = (a == 0.0) | ((x1 >= a / 2) & (x2 <= 2 * a))      # x - a, Sterbenz
    e = np.where(exact, 0.0, 2 * loc((x2 - a) * (1 + 1e-14)) / den)
    e = e + q * dden / den * 1.001 + loc(q)
    qlo = 2 * (x1 - a) / den * (1 - 1e-14)
    e = e + np.where(qlo >= 0.5, 0.0, loc(np.maximum(np.abs(1 - qlo), 0) + 1e-14))
    return e * GUARD


class Approx:
    def __init__(self, c, a, b, n):
        a, b = arb(a), arb(b); xc = (a + b) / 2; hs = (b - a) / 2
        mono = []; f = arb(1)
        for k in range(KT):
            if k:
                f *= k
            mono.append(R.F(n + k, xc) * (-hs) ** k / f)
        # powers to Chebyshev by Horner
        s = [arb(0)]
        for m in reversed(mono):
            s = R.cheb_mul(s, [arb(0), arb(1)]); s[0] += m
        self.g = R.cheb_add([arb(v) for v in c], s, -1)[:KT + 1]
        self.rem = fu(hs ** KT / (f * KT) / (2 * (n + KT) + 1))


def fit(n, bi):
    p = TB["pieces"][TB["piece_start"][n] + bi]
    return p["a"], p["b"], TB["coeffs"][p["off"]: p["off"] + p["deg"] + 1]


def approx(g, a, b, c, n):
    A = Approx(c, a, b, n)
    return g.sups(a, b, [A.g])[0] + A.rem


def direct_rounding(g, a, b, c):
    deg = len(c) - 1; cell = full_cell(); et = map_error(g, a, b); wid = float(et.max())
    t = R.mapping(cell, a, b); m2 = R.scale2(t); basis = [R.const(1.0), t]
    gam = [None] * (deg + 3); gam[deg + 1] = gam[deg + 2] = [arb(0)]
    for j in range(deg, -1, -1):
        gam[j] = R.cheb_add(R.cheb_add([arb(c[j])], R.cheb_mul([arb(0), arb(2)], gam[j + 1])), gam[j + 2], -1)
    qs, wt = [], []
    for j in range(2, deg + 1):
        pr = R.fma(cell, m2, basis[-1], R.const(0.0)); tj = R.sub(cell, pr, basis[-2])
        basis.append(tj); qs += [pr, tj]; wt += [j, j]
    pv = [R.mul(cell, R.const(c[deg - k]), basis[deg - k]) for k in range(deg)] + [R.const(c[0])]
    qs += pv[:-1]; wt += [None] * deg                           # c_0 * 1 is exact
    w = len(pv)
    while w > 1:
        for k in range(w // 2):
            pv[k] = R.add(cell, pv[2 * k], pv[2 * k + 1]); qs.append(pv[k]); wt.append(None)
        if w % 2:
            pv[w // 2] = pv[w - 1]
        w = (w + 1) // 2
    size = g.sups(a, b, [q.P for q in qs]) + np.array([[fu(q.e)] for q in qs])
    gs = g.sups(a, b, gam[:deg + 1], wid)
    tot = g.sups(a, b, [R.cheb_deriv([arb(v) for v in c])], wid)[0] * et
    for i, j in enumerate(wt):
        tot = tot + loc(size[i]) * (1.0 if j is None else gs[j])
    return tot * GUARD


def clenshaw_rounding(g, a, b, c):
    deg = len(c) - 1; cell = full_cell(); et = map_error(g, a, b); wid = float(et.max())
    t = R.mapping(cell, a, b)
    t2 = R.mul(cell, t, t); v = R.fma(cell, R.const(2.0), t2, R.const(-1.0)); two_v = R.scale2(v)
    qs, wt = [], []                                            # weight: index k of T_k(t)
    def rec(q, k):
        qs.append(q); wt.append(k); return q
    m = deg // 2; mo = (deg + 1) // 2
    b1, b2 = R.const(c[2 * m]), R.const(0.0)
    for k in range(m - 1, 0, -1):
        s = R.sub(cell, R.const(c[2 * k]), b2)
        if k < m - 1: rec(s, 2 * k)                            # first b2 is zero
        b1, b2 = rec(R.fma(cell, two_v, b1, s), 2 * k), b1
    s = rec(R.sub(cell, R.const(c[0]), b2), 0); even = rec(R.fma(cell, v, b1, s), 0)
    o1, o2 = R.const(c[2 * mo - 1]), R.const(0.0)
    for k in range(mo - 2, 0, -1):
        s = R.sub(cell, R.const(c[2 * k + 1]), o2)
        if k < mo - 2: rec(s, 2 * k + 1)
        o1, o2 = rec(R.fma(cell, two_v, o1, s), 2 * k + 1), o1
    s1 = R.sub(cell, two_v, R.const(1.0)); un = rec(R.sub(cell, R.const(c[1]), o2), 1)
    odd = rec(R.fma(cell, s1, o1, un), 1); rec(R.fma(cell, t, odd, even), 0)
    size = g.sups(a, b, [q.P for q in qs] + [t2.P, v.P, s1.P]) + \
        np.array([[fu(q.e)] for q in qs + [t2, v, s1]])
    Tk = [[arb(0)] * k + [arb(1)] for k in range(deg + 1)]
    W = g.sups(a, b, Tk + [R.cheb_mul([arb(0), arb(1)], o1.P)], wid) + 1e-9
    # G(t, v) = sum c_2k T_k(v) + t sum c_2k+1 W_k(v), dG/dv at v = 2t^2 - 1
    vs = [arb(-0), arb(0), arb(1)]                             # v = T_2(t)
    def compose(cv):
        r = [arb(0)]
        for a_ in reversed(cv):
            r = R.cheb_mul(r, vs); r[0] += a_
        return r
    def mono(ev, start):                                       # sum ev_k P_k(v) in powers of v
        p0, p1 = [arb(1)], start; out = [arb(0)] * (len(ev) + 1)
        for k, e in enumerate(ev):
            q = p0 if k == 0 else p1
            for i, z in enumerate(q): out[i] += e * z
            if k >= 1:
                nx = [arb(0)] + [2 * z for z in p1]
                for i, z in enumerate(p0): nx[i] -= z
                p0, p1 = p1, nx
        return out
    ev = mono([arb(z) for z in c[0::2]], [arb(0), arb(1)]); od = mono([arb(z) for z in c[1::2]], [arb(-1), arb(2)])
    d = lambda q: [k * q[k] for k in range(1, len(q))] or [arb(0)]
    Gv = R.cheb_add(compose(d(ev)), R.cheb_mul([arb(0), arb(1)], compose(d(od))))
    Gvv = sum(fu(z) for z in d(d(ev))) + sum(fu(z) for z in d(d(od)))
    rho_v = 2 * loc(size[-3]) + loc(size[-2])
    s = g.sups(a, b, [Gv, R.cheb_deriv([arb(z) for z in c])], wid)
    tot = s[1] * et + s[0] * rho_v + 2 * Gvv * rho_v * rho_v + W[-1] * loc(size[-1])
    for i, k in enumerate(wt):
        tot = tot + loc(size[i]) * W[k]
    return tot * GUARD


def fvals(g):
    """upper F_n at x1, lower F_n at x2 for all orders"""
    hi = np.empty((33, g.N)); lo = np.empty((33, g.N))
    for xs, out, sg in ((g.x1, hi, 1), (g.x2, lo, -1)):
        for i, x in enumerate(xs.tolist()):
            X = arb(x); f = R.F(32, X); ex = (-X).exp()
            for n in range(32, -1, -1):
                out[n, i] = float(f.mid()) * (1 + sg * 1e-15)
                if n: f = (2 * X * f + ex) / (2 * n - 1)
    return hi, lo


def upward(g, fhi, flo, seedE, seedC):
    """(approximation, rounding) bounds of orders 0..32 on the upward path"""
    x1, x2 = g.x1, g.x2
    eta = np.exp(-x1) / 2 * (1 + 1e-13); etalo = np.exp(-x2) / 2 * (1 - 1e-13)
    A = np.ones(g.N); sen = np.zeros(g.N); E = [seedE]; C = [seedC]; ef = seedC
    slack = 1 + 1e-6                                           # sizes: exact value to 1e-6 relative
    for l in range(1, 33):
        f0, f1 = fhi[l - 1] * slack, fhi[l] * slack
        p = (l - 0.5) * f0; num = x2 * f1
        ep = 0.0 if l == 1 else loc(p)
        # p - eta is exact if eta <= p <= 2 eta, i.e. x F_l <= eta
        ea = np.where(num * (1 + 1e-6) <= etalo, 0.0, loc(num))
        ef = ((l - 0.5) * ef + ep + ea) / x1 + loc(f1) + 5 * u * u * f1
        ef = ef * GUARD
        A = A * (l - 0.5) / x1 * (1 + 1e-15); sen = ((l - 0.5) * sen + 1) / x1 * (1 + 1e-15)
        err = ef + sen * eta * 2.0 ** -52
        E.append(seedE * A); C.append(err * GUARD)
        ok = x1 >= served(l)                                      # justifies slack
        assert np.all((E[-1] + C[-1])[ok] <= 1e-7 * flo[l][ok])
    return E, C


def bounds(g, bi, orders=range(33)):
    """dict (method, n) -> (approximation, rounding) on the cells of one band.
    Every cell must lie on one side of every threshold."""
    fhi, flo = fvals(g); out = {}
    a, b, c = TB["ext_lo"], TB["ext_hi"], TB["ext_coeffs"]
    sE = approx(g, a, b, c, 0); sC = clenshaw_rounding(g, a, b, c)
    E, C = upward(g, fhi, flo, sE, sC)
    for n in orders:
        a, b, c = fit(n, bi); D = approx(g, a, b, c, n)
        out[("product", n)] = (D, direct_rounding(g, a, b, c))
        up = g.x1 >= served(n)
        if up.all():
            out[("ship", n)] = (E[n], C[n])
        else:
            K = clenshaw_rounding(g, a, b, c)
            out[("ship", n)] = (np.where(up, E[n], D), np.where(up, C[n], K))
    return out, fhi, flo


def band_grid(bi, N):
    lo, hi = (TH0, B1) if bi == 0 else (B1, X0)
    br = sorted({lo, hi} | {t for t in THR[1:] if lo < t < hi}); x1, x2 = [], []
    for p, q in zip(br, br[1:]):
        k = max(1, math.ceil(N * (q - p) / (hi - lo)))
        e = [p + (q - p) * i / k for i in range(k)] + [q]
        x1 += e[:-1]; x2 += e[1:]
    return Grid(x1, x2)
