"""Range version of the one-bound test .

For a comparison (band, measure, order) proved by the one-bound test with the
approximation error bounded in advance, prove that the winner's error is below
the loser's largest measured error at EVERY real argument of the band's
comparison range, not only at the tested arguments.

Winner's error at x:  |e(x)| <= |Delta(x)| + C(x).
  * |Delta(x)| <= the bound built in advance (bounds.py residual identity,
    sampled enclosure), which holds at every x of the fit's interval.
  * C(x) is the running-error radius of the certified-bound model
    (certified-bound/code/model.py).  Each rule there is monotone in the
    magnitudes of the computed operands and results.  Here every computed
    magnitude is replaced by an upper bound valid for all x in a subinterval:
    the magnitude of the exact value of the same expression (a polynomial in
    the mapped variable t, bounded by its value at the midpoint plus a
    derivative bound times the half width) plus the operand's radius.
    The underflow allowance 2^-1071 is always added.  The result is an upper
    bound on C(x) for every x in the subinterval.
  * Upward recurrence (recurrence evaluator, B2): magnitudes of the exact
    values are bounded by F_l(x1) + A_l(x1) |E_seed| + |d_l(x1)| |expx-e^-x|,
    with F_l, A_l and d_l decreasing in x.

Relative error is divided by F_n(x2), the smallest value on the subinterval.
"""
import csv, math, sys
from collections import defaultdict
import numpy as np
from numpy.polynomial import chebyshev as C
from mpmath import mp, mpf, gammainc
import bounds

mp.dps = 40
U = 2.0 ** -53
U_ADD = U / (1.0 - U)
UF = 2.0 ** -1071
S = 1.0 + 2.0 ** -40
TH = 1.0855252345349333
T = bounds.TABLE


class Q:
    """Exact value as a Chebyshev series in t (numpy), plus radius e."""
    __slots__ = ("P", "e")

    def __init__(self, P, e):
        self.P = np.atleast_1d(np.asarray(P, dtype=float))
        self.e = e


class Ctx:
    """Current subinterval [t1, t2] in t."""
    def __init__(self, t1, t2):
        self.tm = 0.5 * (t1 + t2)
        self.hw = 0.5 * abs(t2 - t1)

    def sup(self, P):
        j = np.arange(len(P), dtype=float)
        a = np.abs(P)
        v = abs(C.chebval(self.tm, P))
        slack = 8.0 * (len(P) + 1) ** 2 * U * a.sum() + 1e-300
        return min(v + (j * j * a).sum() * self.hw, a.sum()) * (1 + 1e-12) + slack


def _finish(ctx, P, prop):
    sa = ctx.sup(P)
    zb = (sa + S * (prop + UF)) / (1.0 - S * U_ADD)
    return Q(P, S * (U_ADD * zb + prop + UF))


def mag(ctx, q):
    return ctx.sup(q.P) + q.e


def add(ctx, a, b):
    return _finish(ctx, C.chebadd(a.P, b.P), a.e + b.e)


def sub(ctx, a, b):
    return _finish(ctx, C.chebsub(a.P, b.P), a.e + b.e)


def mul(ctx, a, b):
    prop = mag(ctx, b) * a.e + mag(ctx, a) * b.e + a.e * b.e
    return _finish(ctx, C.chebmul(a.P, b.P), prop)


def fma(ctx, a, b, c):
    prop = mag(ctx, b) * a.e + mag(ctx, a) * b.e + c.e + a.e * b.e
    return _finish(ctx, C.chebadd(C.chebmul(a.P, b.P), c.P), prop)


def scale2(a):
    return Q(2.0 * a.P, 2.0 * a.e)


def const(v):
    return Q([v], 0.0)


def mapping(ctx, a, b):
    """t = 2(x-a)/(b-a) - 1, x = m + h t; model.mapping's rules."""
    h = 0.5 * (mpf(b) - mpf(a))
    # x - a = h (t + 1): exact value; x and a are doubles.
    xa = Q([float(h), float(h)], 0.0)
    t1 = _finish(ctx, xa.P, 0.0)
    t2 = scale2(t1)
    den = _finish(ctx, np.array([b - a]), 0.0)  # constant b - a, rounded
    dd = abs(b - a)  # computed den; |den_exact - den| <= den.e
    dmin = dd - den.e
    qP = np.array([1.0, 1.0])  # exact T2/DEN = t + 1
    t2mag = mag(ctx, t2)
    sa = ctx.sup(qP)
    prop = t2.e / dmin + t2mag * den.e / (dmin * dmin)
    zb = (sa + S * (prop + UF)) / (1.0 - S * U_ADD)
    q = Q(qP, S * (U_ADD * zb + prop + UF))
    return sub(ctx, q, const(1.0))


def product_value(ctx, a, b, c):
    """model.eval_fit_product with product_basis: the direct evaluator."""
    deg = len(c) - 1
    t = mapping(ctx, a, b)
    basis = [const(1.0), t]
    m2 = scale2(t)
    for _ in range(2, deg + 1):
        prod = fma(ctx, m2, basis[-1], const(0.0))
        basis.append(sub(ctx, prod, basis[-2]))
    pv = [mul(ctx, const(c[deg - k]), basis[deg - k]) for k in range(deg + 1)]
    width = len(pv)
    while width > 1:
        for k in range(width // 2):
            pv[k] = add(ctx, pv[2 * k], pv[2 * k + 1])
        if width % 2:
            pv[width // 2] = pv[width - 1]
        width = (width + 1) // 2
    return pv[0]


def clenshaw_split(ctx, t, c):
    """model.clenshaw_split with the same rules."""
    deg = len(c) - 1
    t2 = mul(ctx, t, t)
    v = fma(ctx, const(2.0), t2, const(-1.0))
    two_v = scale2(v)
    m = deg // 2
    mo = (deg + 1) // 2
    b1, b2 = const(c[2 * m]), const(0.0)
    for k in range(m - 1, 0, -1):
        s = sub(ctx, const(c[2 * k]), b2)
        b0 = fma(ctx, two_v, b1, s)
        b2, b1 = b1, b0
    s = sub(ctx, const(c[0]), b2)
    even = fma(ctx, v, b1, s)
    o1, o2 = const(c[2 * mo - 1]), const(0.0)
    for k in range(mo - 2, 0, -1):
        s = sub(ctx, const(c[2 * k + 1]), o2)
        o0 = fma(ctx, two_v, o1, s)
        o2, o1 = o1, o0
    s = sub(ctx, two_v, const(1.0))
    u = sub(ctx, const(c[1]), o2)
    odd = fma(ctx, s, o1, u)
    return fma(ctx, t, odd, even)


def F(n, x):
    x = mpf(x)
    return gammainc(n + mpf(1) / 2, 0, x) / (2 * x ** (n + mpf(1) / 2))


def amp(n, x):
    a = mpf(1)
    for k in range(1, n + 1):
        a *= (2 * k - 1) / (2 * mpf(x))
    return a


def sens_up(n, x):
    """|d s_n / d expx| for upward recurrence; all d_l negative, so
    |d_l| = ((l - 1/2)|d_{l-1}| + 1)/x, decreasing in x."""
    d = mpf(0)
    for l in range(1, n + 1):
        d = ((l - mpf(1) / 2) * d + 1) / mpf(x)
    return d


def recurrence_C(ctx, x1, x2, n, seed_err_sup):
    """Radius of the recurrence evaluator at order n (upward path), valid on
    [x1, x2]; the seed's exact-value enclosure is the Chebyshev series."""
    a, b, c = T["ext_lo"], T["ext_hi"], T["ext_coeffs"]
    t = mapping(ctx, a, b)
    seed = clenshaw_split(ctx, t, c)
    fmag_seed = mag(ctx, seed)
    ef = seed.e
    ex1 = float(mp.exp(-mpf(x1))) * (1 + 2.0 ** -51)  # |expx| upper bound
    ud = U * (1.0 + 8.0 * U) / (1.0 - U * (1.0 + 8.0 * U))
    fmag = fmag_seed
    for l in range(1, n + 1):
        # exact value of the model's expression: s_l; bound its magnitude
        sl = float(F(l, x1) + amp(l, x1) * seed_err_sup
                   + sens_up(l, x1) * mpf(ex1) * mpf(2) ** -52) * (1 + 1e-12)
        # p = (l - 0.5) * f  (mul with exact constant)
        pex = (l - 0.5) * fmag
        prop = (l - 0.5) * ef
        zb = (pex + S * (prop + UF)) / (1 - S * U_ADD)
        ep = S * (U_ADD * zb + prop + UF)
        # a = p - expx, exact value x * s_l
        aex = float(mpf(x2) * mpf(sl)) * (1 + 1e-12)
        prop = ep
        zb = (aex + S * (prop + UF)) / (1 - S * U_ADD)
        ea = S * (U_ADD * zb + prop + UF)
        # refined division by x >= x1
        qmag = (sl + ea / x1) * (1 + 4 * U)
        ef = (ud * (qmag + ea / x1) + ea / x1) * S
        fmag = sl + ef
    ce = float(sens_up(n, x1)) * ex1 * 2.0 ** -52 * S
    return ef + ce
