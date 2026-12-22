"""Whole-range bounds for Libint2 2.13.1 FmEval_Chebyshev7 (AVX path), in Arb.

Evaluator (x < 117): xo = x*7; iv = int(xo); s = xo - iv - 0.5;
powers s2=s*s, s3=s2*s, s4=s2*s2, s5=s2*s3, s6=s3*s3, s7=s3*s4;
lane k = d[k]*X0[k] + d[k+4]*X1[k] with X0=(1,s,s2,s3), X1=(s4,s5,s6,s7);
F = (lane0 + lane1) + (lane2 + lane3).  libemu.py reproduces every measured
value bit for bit with this order and no contraction.

For each piece iv and order m, on cells of the piece:
  * rounding radius by the running-error rules of the kernel model (u+|z|
    per operation, propagated radii, underflow allowance, safety factor),
    with every size bounded on the cell from the exact value (a polynomial in
    the exact s = 7x - iv - 1/2) plus its radius;
  * approximation error E = p(s(x)) - F_m(x) by the anchored residual
    identity E(x) = rho E(a) + (1 - rho) Rbar/(2m+1), rho = (a/x)^(m+1/2),
    with E(a) computed in Arb at the anchor and R = 2x p'(x) + (2m+1) p - e^-x
    as a Taylor polynomial in s around the piece centre with a proved
    remainder, its range on [a, x] from samples plus derivative bound.
"""
import math
from flint import arb, ctx
import libtab

ctx.prec = 200
U = arb(2) ** -53
U_ADD = U / (1 - U)
UF = arb(2) ** -1071
S = 1 + arb(2) ** -40
HALF = arb(1) / 2
TAB = libtab.load()





def up(b):
    return b.abs_upper()


def F(m, x):
    x = arb(x)
    return x.gamma_lower(m + HALF) / (2 * x ** (m + HALF))


# ------------------------------------------------------------ monomial series
def mval(c, s):
    v = arb(0)
    for a in reversed(c):
        v = v * s + a
    return v


def mder(c):
    return [k * c[k] for k in range(1, len(c))] or [arb(0)]


def madd(a, b, sg=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else arb(0)) + sg * (b[i] if i < len(b) else arb(0)) for i in range(n)]


def mmul(a, b):
    r = [arb(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


class Cell:
    """A cell [s1, s2] in the piece variable s."""
    def __init__(self, s1, s2):
        self.s1, self.s2 = s1, s2
        self.sm = arb(float(((s1 + s2) / 2).mid()))
        self.w = arb.max(up(s2 - self.sm), up(self.sm - s1))
        self.Smax = arb.max(up(s1), up(s2))

    def sup(self, c):
        d = mder(c)
        dsup = arb(0)
        for k, a in enumerate(d):
            dsup += abs(a) * self.Smax ** k
        tot = arb(0)
        for k, a in enumerate(c):
            tot += abs(a) * self.Smax ** k
        return arb.min(up(mval(c, self.sm)) + dsup * self.w, tot)


class Q:
    __slots__ = ("P", "e")
    def __init__(self, P, e):
        self.P, self.e = P, e


def finish(cell, P, prop):
    sa = cell.sup(P)
    zb = (sa + S * (prop + UF)) / (1 - S * U_ADD)
    return Q(P, S * (U_ADD * zb + prop + UF))


def mag(cell, q):
    return cell.sup(q.P) + q.e


def add(cell, a, b):
    return finish(cell, madd(a.P, b.P), a.e + b.e)


def sub(cell, a, b):
    return finish(cell, madd(a.P, b.P, -1), a.e + b.e)


def mul(cell, a, b):
    return finish(cell, mmul(a.P, b.P), mag(cell, b) * a.e + mag(cell, a) * b.e + a.e * b.e)


def const(v):
    return Q([arb(v)], arb(0))


def libint_radius(cell, iv, m):
    """Rounding radius of Libint2's value at order m, valid on the cell."""
    xo = finish(cell, [arb(iv) + HALF, arb(1)], arb(0))          # RN(7x), exact 7x
    y = sub(cell, xo, const(float(iv)))
    s = sub(cell, y, const(0.5))
    s2 = mul(cell, s, s); s3 = mul(cell, s2, s); s4 = mul(cell, s2, s2)
    s5 = mul(cell, s2, s3); s6 = mul(cell, s3, s3); s7 = mul(cell, s3, s4)
    X0 = (const(1.0), s, s2, s3); X1 = (s4, s5, s6, s7)
    d = TAB[iv][m]
    lanes = []
    for k in range(4):
        p0 = mul(cell, const(d[k]), X0[k])
        p1 = mul(cell, const(d[k + 4]), X1[k])
        lanes.append(add(cell, p0, p1))
    tot = add(cell, add(cell, lanes[0], lanes[1]), add(cell, lanes[2], lanes[3]))
    return tot.e


# ------------------------------------------------------------ approximation
K = 24
DELTA = 1e-13          # pieces extended by this much in x on both sides


def binom(n, k):
    return math.comb(n, k)


class Piece:
    """E(s) = p(s) - F_m((s + iv + 1/2)/7) as a polynomial in s with ball
    coefficients, from the Taylor series F_m(xc + h) = sum F_{m+k}(xc)(-h)^k/k!
    and a bound on the remainder (F_{m+K} <= 1/(2(m+K)+1))."""
    def __init__(self, iv, m):
        self.iv, self.m = iv, m
        xc = (arb(iv) + HALF) / 7
        e = [arb(v) for v in TAB[iv][m]] + [arb(0)] * (K - 8)
        for k in range(K):
            e[k] -= F(m + k, xc) * (arb(-1) / 7) ** k / arb(k).fac()
        self.e = e
        smax = HALF + 7 * arb(DELTA) * 2
        self.rem = (smax / 7) ** K / arb(K).fac() / (2 * (m + K) + 1)

    def s_of(self, x):
        return arb(x) * 7 - self.iv - HALF

    def err_sup_cell(self, cell):
        """sup |E| over the cell, by the Taylor shift to its midpoint."""
        sm, w = cell.sm, cell.w
        out = arb(0)
        n = len(self.e)
        for j in range(n):
            b = arb(0)
            for k in range(j, n):
                b += self.e[k] * binom(k, j) * sm ** (k - j)
            out += abs(b) * w ** j if j else abs(b)
        return up(out + self.rem)


def piece_bound(iv, m, lo, hi, ncell, relative):
    """Upper bound of Libint2's error (abs, or rel if relative) on x in
    [max(lo, piece start), min(hi, piece end)]."""
    pa = iv / 7.0 - DELTA; pb = (iv + 1) / 7.0 + DELTA
    xa = max(lo, pa); xb = min(hi, pb)
    if xa >= xb:
        return None
    P = Piece(iv, m)
    out = arb(0)
    for j in range(ncell):
        x1 = xa + (xb - xa) * j / ncell if j else xa
        x2 = xa + (xb - xa) * (j + 1) / ncell if j < ncell - 1 else xb
        cell = Cell(P.s_of(x1), P.s_of(x2))
        u = libint_radius(cell, iv, m) + P.err_sup_cell(cell)
        if relative:
            u = u / F(m, x2)
        out = arb.max(out, u.upper())
    return out
