"""Whole-range one-bound test in ball arithmetic (Arb, via python-flint).

Same construction as range_proof.py and drive.py, but every quantity is an
Arb ball, so no step relies on unchecked floating point or high precision
rounding:

  * the residual R = 2x p' + (2n+1) p - exp(-x) of each stored fit as a
    Chebyshev series with ball coefficients (Bessel coefficients from Arb),
    with a proved bound on the discarded Bessel tail;
  * its prefix enclosures on [a, x] from 1,600 samples plus |R_N'| step/2
    plus the tail;
  * the approximation bound rho E(a) + (1 - rho) R/(2n+1) on a subinterval;
  * the rounding radius of the model's rules with every size bounded on the
    subinterval (Chebyshev series of exact values evaluated at the midpoint
    plus derivative bound times half width);
  * F_n, A_n, the sensitivity and exp(-x) as balls;
  * the loser's measured error reduced by the reference error and by the
    rounding of the printed value.

usage: python3 range_arb.py CELLS_CSV "A1/absolute/4 ..." N
"""
import csv, math, sys, time
from collections import defaultdict
from flint import arb, ctx
import bounds

ctx.prec = 200
TABLE = bounds.TABLE
U = arb(2) ** -53
U_ADD = U / (1 - U)
UF = arb(2) ** -1071
S = 1 + arb(2) ** -40
TH = 1.0855252345349333
SAMPLES = 1600
HALF = arb(1) / 2


def up(b):
    """A ball that contains an upper bound of |b|."""
    return b.abs_upper()


# ---------------------------------------------------------------- series
def cheb_eval(c, t):
    b1 = arb(0); b2 = arb(0)
    for k in range(len(c) - 1, 0, -1):
        b1, b2 = 2 * t * b1 - b2 + c[k], b1
    return t * b1 - b2 + c[0]


def cheb_deriv(c):
    n = len(c) - 1
    if n == 0:
        return [arb(0)]
    d = [arb(0)] * (n + 1)
    for k in range(n, 0, -1):
        d[k - 1] = (d[k + 1] if k + 1 <= n else arb(0)) + 2 * k * c[k]
    d[0] = d[0] / 2
    return d[:n]


def cheb_mul(a, b):
    r = [arb(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x.is_zero():
            continue
        for j, y in enumerate(b):
            p = x * y / 2
            r[i + j] += p
            r[abs(i - j)] += p
    return r


def cheb_add(a, b, sign=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else arb(0)) + sign * (b[i] if i < len(b) else arb(0))
            for i in range(n)]


def l1(c):
    s = arb(0)
    for v in c:
        s += abs(v)
    return s


def l1_j2(c):
    s = arb(0)
    for j, v in enumerate(c):
        s += j * j * abs(v)
    return s


# ---------------------------------------------------------------- residual
class Fit:
    def __init__(self, coefs, a, b, order):
        self.c = [arb(v) for v in coefs]
        self.a, self.b = arb(a), arb(b)
        self.m = (self.a + self.b) / 2
        self.h = (self.b - self.a) / 2
        self.order = order
        g = cheb_deriv(self.c)
        hf = float(self.h.mid())
        N = int(hf) + 80
        P = [arb(0)] * (N + 2)
        sc = 2 * self.m / self.h
        for j, gj in enumerate(g):
            P[j] += sc * gj
        if g:
            P[1] += 2 * g[0]
            for j, gj in enumerate(g):
                if j >= 1:
                    P[j + 1] += gj
                    P[j - 1] += gj
        for j, cj in enumerate(self.c):
            P[j] += (2 * order + 1) * cj
        em = (-self.m).exp()
        R = list(P[:N])
        R[0] -= em * self.h.bessel_i(0)
        for j in range(1, N):
            R[j] -= em * 2 * (-1) ** j * self.h.bessel_i(j)
        # proved tail: I_k(h) <= (h/2)^k / k! * exp(h^2/4)
        hh = self.h / 2
        q = hh / (N + 1)
        assert q.upper() < 0.5
        self.tail = 2 * em * (self.h * self.h / 4).exp() * hh ** N / arb(N).fac() / (1 - q)
        self.R = R
        self.Rd_l1 = l1(cheb_deriv(R))
        # prefix enclosures on t in [-1, t_k]
        step = arb(2) / SAMPLES
        self.step = step
        lo = hi = None
        self.lo, self.hi = [], []
        for k in range(SAMPLES + 1):
            v = cheb_eval(R, -1 + step * k)
            lo = v.lower() if lo is None else arb.min(lo, v.lower())
            hi = v.upper() if hi is None else arb.max(hi, v.upper())
            self.lo.append(lo); self.hi.append(hi)
        self.corr = self.Rd_l1 * step / 2 + self.tail

    def t(self, x):
        return (arb(x) - self.m) / self.h

    def value(self, x):
        return cheb_eval(self.c, self.t(x))

    def enclosure(self, x):
        """Rigorous [lo, hi] of R on t in [-1, t(x)]."""
        t = float(self.t(x).upper().mid()) + 1e-15
        k = min(SAMPLES, max(0, math.ceil((t + 1) / 0.00125)))
        return self.lo[k] - self.corr, self.hi[k] + self.corr


_fits = {}
def fit(n, bi):
    key = (n, bi)
    if key not in _fits:
        idx = TABLE["piece_start"][n] + bi
        p = TABLE["pieces"][idx]
        _fits[key] = Fit(TABLE["coeffs"][p["off"]: p["off"] + p["deg"] + 1], p["a"], p["b"], n)
    return _fits[key]


def ext():
    if "ext" not in _fits:
        _fits["ext"] = Fit(TABLE["ext_coeffs"], TABLE["ext_lo"], TABLE["ext_hi"], 0)
    return _fits["ext"]


def lin_max(rho_ends, A_lo, A_hi, B_lo, B_hi):
    out = arb(0)
    for rho in rho_ends:
        for A in (A_lo, A_hi):
            for B in (B_lo, B_hi):
                out = arb.max(out, up(rho * A + (1 - rho) * B))
    return out


def fit_err_sup(n, bi, x1, x2):
    d = 2 * n + 1
    p = fit(n, bi)
    if bi == 0:
        lo, hi = p.enclosure(x2)
        return arb.max(up(lo), up(hi)) / d
    first = fit(n, 0)
    lo0, hi0 = first.enclosure(first.b)
    delta = p.value(first.b) - first.value(first.b)
    lo1, hi1 = p.enclosure(x2)
    rhos = [(first.b / arb(x)) ** (n + HALF) for x in (x1, x2)]
    return lin_max(rhos, delta + lo0 / d, delta + hi0 / d, lo1 / d, hi1 / d)


def seed_err_sup(x1, x2):
    ex = ext(); first = fit(0, 0)
    delta = ex.value(ex.a) - first.value(ex.a)
    lo0, hi0 = first.enclosure(ex.a)
    lo1, hi1 = ex.enclosure(x2)
    rhos = [(ex.a / arb(x)).sqrt() for x in (x1, x2)]
    return lin_max(rhos, delta + lo0, delta + hi0, lo1, hi1)


# ---------------------------------------------------------------- rounding
class Q:
    __slots__ = ("P", "e")
    def __init__(self, P, e):
        self.P, self.e = P, e


class Cell:
    def __init__(self, t1, t2):
        lo = arb.min(t1.lower(), t2.lower()); hi = arb.max(t1.upper(), t2.upper())
        self.tm = arb(float(((lo + hi) / 2).mid()))  # exact double point
        self.hw = arb.max(up(hi - self.tm), up(self.tm - lo))

    def sup(self, P):
        v = up(cheb_eval(P, self.tm)) + l1_j2(P) * self.hw
        return arb.min(v, l1(P))


def const(v):
    return Q([arb(v)], arb(0))


def finish(cell, P, prop):
    sa = cell.sup(P)
    zb = (sa + S * (prop + UF)) / (1 - S * U_ADD)
    return Q(P, S * (U_ADD * zb + prop + UF))


def mag(cell, q):
    return cell.sup(q.P) + q.e


def add(cell, a, b):
    return finish(cell, cheb_add(a.P, b.P), a.e + b.e)


def sub(cell, a, b):
    return finish(cell, cheb_add(a.P, b.P, -1), a.e + b.e)


def mul(cell, a, b):
    return finish(cell, cheb_mul(a.P, b.P), mag(cell, b) * a.e + mag(cell, a) * b.e + a.e * b.e)


def fma(cell, a, b, c):
    return finish(cell, cheb_add(cheb_mul(a.P, b.P), c.P),
                  mag(cell, b) * a.e + mag(cell, a) * b.e + c.e + a.e * b.e)


def scale2(a):
    return Q([2 * v for v in a.P], 2 * a.e)


def mapping(cell, a, b):
    a, b = arb(a), arb(b)
    h = (b - a) / 2
    t1 = finish(cell, [h, h], arb(0))  # x - a = h (t + 1)
    t2 = scale2(t1)
    den = finish(cell, [b - a], arb(0))
    dmin = (b - a) - den.e
    qP = [arb(1), arb(1)]
    prop = t2.e / dmin + mag(cell, t2) * den.e / (dmin * dmin)
    sa = cell.sup(qP)
    zb = (sa + S * (prop + UF)) / (1 - S * U_ADD)
    q = Q(qP, S * (U_ADD * zb + prop + UF))
    return sub(cell, q, const(1.0))


def product_value(cell, a, b, c):
    deg = len(c) - 1
    t = mapping(cell, a, b)
    basis = [const(1.0), t]
    m2 = scale2(t)
    for _ in range(2, deg + 1):
        prod = fma(cell, m2, basis[-1], const(0.0))
        basis.append(sub(cell, prod, basis[-2]))
    pv = [mul(cell, const(c[deg - k]), basis[deg - k]) for k in range(deg + 1)]
    width = len(pv)
    while width > 1:
        for k in range(width // 2):
            pv[k] = add(cell, pv[2 * k], pv[2 * k + 1])
        if width % 2:
            pv[width // 2] = pv[width - 1]
        width = (width + 1) // 2
    return pv[0]


def clenshaw_split(cell, t, c):
    deg = len(c) - 1
    t2 = mul(cell, t, t)
    v = fma(cell, const(2.0), t2, const(-1.0))
    two_v = scale2(v)
    m = deg // 2; mo = (deg + 1) // 2
    b1, b2 = const(c[2 * m]), const(0.0)
    for k in range(m - 1, 0, -1):
        s = sub(cell, const(c[2 * k]), b2)
        b0 = fma(cell, two_v, b1, s)
        b2, b1 = b1, b0
    s = sub(cell, const(c[0]), b2)
    even = fma(cell, v, b1, s)
    o1, o2 = const(c[2 * mo - 1]), const(0.0)
    for k in range(mo - 2, 0, -1):
        s = sub(cell, const(c[2 * k + 1]), o2)
        o0 = fma(cell, two_v, o1, s)
        o2, o1 = o1, o0
    s = sub(cell, two_v, const(1.0))
    u = sub(cell, const(c[1]), o2)
    odd = fma(cell, s, o1, u)
    return fma(cell, t, odd, even)


def F(n, x):
    x = arb(x)
    return x.gamma_lower(n + HALF) / (2 * x ** (n + HALF))


def amp(n, x):
    a = arb(1); x = arb(x)
    for k in range(1, n + 1):
        a = a * (2 * k - 1) / (2 * x)
    return a


def sens(n, x):
    d = arb(0); x = arb(x)
    for l in range(1, n + 1):
        d = ((l - HALF) * d + 1) / x
    return d


def recurrence_C(cell, x1, x2, n, seed_err):
    a, b, c = TABLE["ext_lo"], TABLE["ext_hi"], TABLE["ext_coeffs"]
    t = mapping(cell, a, b)
    seed = clenshaw_split(cell, t, c)
    ef = seed.e
    fmag = mag(cell, seed)
    eta = (-arb(x1)).exp() / 2 * (1 + arb(2) ** -52)   # |computed eta| <= this (H3)
    ud = U * (1 + 8 * U) / (1 - U * (1 + 8 * U))
    X1 = arb(x1)
    for l in range(1, n + 1):
        sl = F(l, x1) + amp(l, x1) * seed_err + sens(l, x1) * eta * arb(2) ** -52
        pex = (l - HALF) * fmag
        prop = (l - HALF) * ef
        zb = (pex + S * (prop + UF)) / (1 - S * U_ADD)
        ep = S * (U_ADD * zb + prop + UF)
        aex = arb(x2) * sl
        prop = ep
        zb = (aex + S * (prop + UF)) / (1 - S * U_ADD)
        ea = S * (U_ADD * zb + prop + UF)
        qmag = (sl + ea / X1) * (1 + 4 * U)
        ef = (ud * (qmag + ea / X1) + ea / X1) * S
        fmag = sl + ef
    ce = sens(n, x1) * eta * arb(2) ** -52 * S
    return ef + ce


# ---------------------------------------------------------------- driver
def main():
    rows = defaultdict(dict)
    for r in csv.DictReader(open(sys.argv[1], newline="")):
        if float(r["x"]) < TH:
            continue
        rows[(r["band"], int(r["n"]))].setdefault(r["method"], []).append(r)

    def worst(b, n, met, m):
        """Lower bound on the loser's worst error: |e| reduced by the
        reference error (5e-59 F) and the rounding of the printed double."""
        out = arb(0)
        for r in rows[(b, n)][m]:
            Fv = arb(r["F"]); e = abs(arb(r["e"])) * (1 - arb(2) ** -50) - arb("5e-59") * Fv * 2
            v = e / (Fv * (1 + arb(2) ** -50)) if met == "relative" else e
            out = arb.max(out, v.lower())
        return out

    N = int(sys.argv[3])
    b1 = TABLE["pieces"][0]["b"]; x0 = TABLE["ext_hi"]
    for item in sys.argv[2].split():
        b, met, n = item.split("/"); n = int(n)
        es, ep = worst(b, n, met, "ship"), worst(b, n, met, "product")
        win = "ship" if float(es.mid()) < float(ep.mid()) else "product"
        L = ep if win == "ship" else es
        lo, hi = (TH, b1) if b == "A1" else (b1, x0)
        bi = 0 if b == "A1" else 1
        t0 = time.time(); Umax = arb(0)
        for i in range(N):
            # cover [lo, hi] with closed subintervals whose ends are doubles
            x1 = lo + (hi - lo) * i / N if i else lo
            x2 = lo + (hi - lo) * (i + 1) / N if i < N - 1 else hi
            if win == "product":
                p = TABLE["pieces"][TABLE["piece_start"][n] + bi]
                a, bb = p["a"], p["b"]
                c = TABLE["coeffs"][p["off"]: p["off"] + p["deg"] + 1]
                m = (arb(a) + arb(bb)) / 2; h = (arb(bb) - arb(a)) / 2
                cell = Cell((arb(x1) - m) / h, (arb(x2) - m) / h)
                Cs = product_value(cell, a, bb, c).e
                D = fit_err_sup(n, bi, x1, x2)
            else:
                a, bb = TABLE["ext_lo"], TABLE["ext_hi"]
                m = (arb(a) + arb(bb)) / 2; h = (arb(bb) - arb(a)) / 2
                cell = Cell((arb(x1) - m) / h, (arb(x2) - m) / h)
                se = seed_err_sup(x1, x2)
                Cs = recurrence_C(cell, x1, x2, n, se)
                D = se * amp(n, x1)
            u = D + Cs
            if met == "relative":
                u = u / F(n, x2)
            Umax = arb.max(Umax, u.upper())
        ok = Umax.upper() < L.lower()
        print("%-16s winner %-7s L>=%.4e  U<=%.4e  ratio %.3f  %s  (%.0fs)" % (
            item, "direct" if win == "product" else "recurr", float(L.mid()), float(Umax.mid()),
            float((L / Umax).mid()), "PROVED" if ok else "not", time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
