#!/usr/bin/env python3
"""Uniform enclosure of |F_0 - P/Q| for Paper C's [5/6] fit.

The optimality certificate checks the count-12 rational fit on the
2,001-node grid.  This script closes the gap between the nodes: it proves
that the same fit meets the 5e-14 absolute target over the whole interval
[x0, x1].

Method.  Write the paper cell as x = x0 + (W/2)(t + 1), t in [-1, 1], and
e(t) = P(t)/Q(t) - F_0(x(t)).  Cut [-1, 1] into n_sub subintervals of width
h.  On [t_i, t_i + h], expand e in a degree-K Taylor polynomial about t_i:

  e(t_i + s) = sum_{k=0}^{K} e^{(k)}(t_i) s^k / k! + R,
  |R| <= M_{K+1} h^{K+1} / (K+1)!.

The coefficients e^{(k)}(t_i) subtract the exact rational derivative of
P/Q from the interval for (W/2)^k (-1)^k F_k(x(t_i)), so they are the small
difference of two nearly equal quantities at the same point, not the
difference of two independent magnitudes.  The Taylor polynomial is sampled
at NSAMP + 1 points; the between-sample refinement is bounded by the
polynomial's derivative.  M_{K+1} bounds |e^{(K+1)}| on the subinterval
from an interval evaluation of (P/Q)^{(K+1)} and the monotone F_{K+1}.

Derivatives are written as M_k / Q^{k+1}, with M_k built by exact
polynomial arithmetic from the quotient recurrence

  (P/Q)^{(k)} Q = P^{(k)} - sum_{j=1}^{k} C(k, j) (P/Q)^{(k-j)} Q^{(j)}.

Q is checked strictly positive on every subinterval.

All inequalities are evaluated in fixed-point integer interval arithmetic
at scale 10^100: every operation rounds outward (floor for lower endpoints,
ceiling for upper ones).  The trusted ingredients are the alternating-series
remainder bound for F_0, the Boys recurrence, the classical Taylor and
mean-value inequalities, and the directed rounding itself.

Input: the deposited rational certificate JSON for the paper cell
(harness tag count-optimality-2026-11-20), whose `stored_candidate` and
`stored_candidate_binary64` carry the coefficient strings.

Usage:
  python -I rational_enclosure.py --certificate CERT.json --out OUT.json
  python -I rational_enclosure.py --certificate CERT.json --grid-check
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction

sys.set_int_max_str_digits(0)

TARGET = Fraction(5, 10**14)
SCALE_DIGITS = 100
SCALE = 10 ** SCALE_DIGITS
LIMIT = 10 ** (SCALE_DIGITS - 40)  # 1e-40 in scale units
N_TERMS = 260
EXP_TERMS = 260
NSAMP = 100
K_TAYLOR = 5


# ---------------------------------------------------------------------------
# Fixed-point intervals: (lo, hi) integers denote [lo/SCALE, hi/SCALE].


def fp_floor(num: int, den: int) -> int:
    return num // den


def fp_ceil(num: int, den: int) -> int:
    return -((-num) // den)


def fp_from_frac(q: Fraction):
    """Outward-rounded fixed-point interval containing the exact rational."""
    num, den = q.numerator, q.denominator
    return (fp_floor(num * SCALE, den), fp_ceil(num * SCALE, den))


def fp_add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def fp_neg(u):
    return (-u[1], -u[0])


def fp_sub(u, v):
    return (u[0] - v[1], u[1] - v[0])


def fp_mul(u, v):
    prods = (u[0] * v[0], u[0] * v[1], u[1] * v[0], u[1] * v[1])
    return (fp_floor(min(prods), SCALE), fp_ceil(max(prods), SCALE))


def fp_div(u, v):
    if v[0] <= 0 <= v[1]:
        raise ArithmeticError("interval divisor contains zero")
    lows = []
    highs = []
    for a in u:
        for b in v:
            lows.append(fp_floor(a * SCALE, b))
            highs.append(fp_ceil(a * SCALE, b))
    return (min(lows), max(highs))


def fp_pow(u, n):
    out = (SCALE, SCALE)
    for _ in range(n):
        out = fp_mul(out, u)
    return out


def fp_mul_int(u, c: int):
    if c >= 0:
        return (u[0] * c, u[1] * c)
    return (u[1] * c, u[0] * c)


def fp_div_int(u, c: int):
    if c > 0:
        return (fp_floor(u[0], c), fp_ceil(u[1], c))
    return (fp_ceil(u[1], c), fp_floor(u[0], c))


def fp_absmax(u) -> int:
    return max(abs(u[0]), abs(u[1]))


def fp_horner(coeffs, t):
    acc = (coeffs[-1][0], coeffs[-1][1])
    for c in reversed(coeffs[:-1]):
        acc = fp_add(fp_mul(acc, t), c)
    return acc


def fp_bound(u) -> Fraction:
    """A rational upper bound on |value| for the interval u."""
    return Fraction(fp_absmax(u), SCALE)


# ---------------------------------------------------------------------------
# F_0 and F_k enclosures


def f0_bounds(x):
    """Fixed-point interval containing F_0(x) for the positive interval x.

    F_0(x) = sum_{k>=0} (-1)^k x^k / (k! (2k+1)), an alternating series
    whose remainder after n terms is bounded by the first omitted term.
    Terms that round to zero at the fixed-point scale stop the series; the
    remainder is then below one scale unit.
    """
    if x[0] <= 0:
        raise ValueError("x must be positive")
    x_ceil = (x[1] + SCALE - 1) // SCALE
    term = (SCALE, SCALE)
    total = (SCALE, SCALE)
    for k in range(1, N_TERMS):
        term = fp_div_int(fp_mul(term, x), k * (2 * k + 1))
        term = fp_mul_int(term, 2 * k - 1)
        up = fp_absmax(term)
        if up <= LIMIT and k > x_ceil:
            return (total[0] - up, total[1] + up)
        total = fp_add(total, fp_neg(term) if k % 2 else term)
    a_n = fp_div_int(fp_mul(term, x), N_TERMS * (2 * N_TERMS + 1))
    a_n = fp_mul_int(a_n, 2 * N_TERMS - 1)
    a_n1 = fp_div_int(fp_mul(a_n, x), (N_TERMS + 1) * (2 * N_TERMS + 3))
    a_n1 = fp_mul_int(a_n1, 2 * N_TERMS + 1)
    if not (fp_absmax(a_n1) < fp_absmax(a_n) < fp_absmax(term)):
        raise ArithmeticError("alternating-series decrease check failed")
    width = fp_absmax(a_n)
    return (total[0] - width, total[1] + width)


def expneg_bounds(x):
    """Fixed-point interval containing exp(-x) from its Taylor series."""
    x_ceil = (x[1] + SCALE - 1) // SCALE
    term = (SCALE, SCALE)
    total = (SCALE, SCALE)
    for k in range(1, EXP_TERMS):
        term = fp_div_int(fp_neg(fp_mul(term, x)), k)
        up = fp_absmax(term)
        if up <= LIMIT and k > x_ceil:
            return (total[0] - up, total[1] + up)
        total = fp_add(total, term)
    a_n = fp_div_int(fp_neg(fp_mul(term, x)), EXP_TERMS)
    a_n1 = fp_div_int(fp_mul(a_n, x), EXP_TERMS + 1)
    an_up = fp_absmax(a_n)
    an1_up = fp_absmax(a_n1)
    if not (an1_up < an_up):
        raise ArithmeticError("exp series decrease check failed")
    return (total[0] - an_up, total[1] + an_up)


def fk_bounds(x, kmax: int = 6):
    """Intervals containing F_k(x), k = 0..kmax, from F_0 and the recurrence."""
    f0 = f0_bounds(x)
    e = expneg_bounds(x)
    twox = fp_mul_int(x, 2)
    F = [f0]
    for n in range(kmax):
        num = fp_sub(fp_mul_int(F[-1], 2 * n + 1), e)
        F.append(fp_div(num, twox))
    return F


# ---------------------------------------------------------------------------
# Polynomial and interval arithmetic for the rational fit


def deriv(cs):
    if len(cs) <= 1:
        return [Fraction(0)]
    return [i * cs[i] for i in range(1, len(cs))]


def derivatives(cs, kmax):
    out = [list(cs)]
    for _ in range(kmax):
        out.append(deriv(out[-1]))
    return out


def poly_trim(cs):
    out = [Fraction(c) for c in cs]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_add(u, v):
    n = max(len(u), len(v))
    out = [Fraction(0)] * n
    for i, c in enumerate(u):
        out[i] += c
    for i, c in enumerate(v):
        out[i] += c
    return poly_trim(out)


def poly_sub(u, v):
    n = max(len(u), len(v))
    out = [Fraction(0)] * n
    for i, c in enumerate(u):
        out[i] += c
    for i, c in enumerate(v):
        out[i] -= c
    return poly_trim(out)


def poly_mul(u, v):
    out = [Fraction(0)] * (len(u) + len(v) - 1)
    for i, a in enumerate(u):
        if a == 0:
            continue
        for j, b in enumerate(v):
            out[i + j] += a * b
    return poly_trim(out)


def poly_scale(u, s):
    return poly_trim([c * s for c in u])


def poly_pow(u, n):
    out = [Fraction(1)]
    for _ in range(n):
        out = poly_mul(out, u)
    return out


def binom(n, k):
    num = 1
    for i in range(k):
        num = num * (n - i) // (i + 1)
    return num


def rat_numerators(P, Q, kmax):
    """Polynomials M_k with (P/Q)^{(k)} = M_k / Q^{k+1}, k = 0..kmax."""
    Pd = derivatives(P, kmax)
    Qd = derivatives(Q, kmax)
    Qpow = [poly_pow(Q, k) for k in range(kmax + 2)]
    M = [poly_trim(P)]
    for k in range(1, kmax + 1):
        acc = poly_mul(Pd[k], Qpow[k])
        for j in range(1, k + 1):
            term = poly_mul(poly_mul(M[k - j], Qd[j]), Qpow[j - 1])
            acc = poly_sub(acc, poly_scale(term, binom(k, j)))
        M.append(poly_trim(acc))
    return M, Qpow


def fp_coeffs(cs):
    return [fp_from_frac(c) for c in cs]


def rat_value(Mf, Qf, k, t, t_is_interval=False):
    """Interval for (P/Q)^{(k)} = M_k / Q^{k+1} at a point or interval."""
    num = fp_horner(Mf[k], t)
    den = fp_pow(fp_horner(Qf, t), k + 1)
    return fp_div(num, den)


# ---------------------------------------------------------------------------
# The enclosure


def check_cell(key, P, Q, a: Fraction, w: Fraction, n_sub: int,
               nsamp: int, kmax: int, verify_derivs: bool = False):
    h = Fraction(2, n_sub)
    w2 = w / 2
    w2f = fp_from_frac(w2)
    w2_powers = [fp_pow(w2f, k) for k in range(kmax + 2)]
    M, Qpow = rat_numerators(P, Q, kmax + 1)
    Mf = [fp_coeffs(m) for m in M]
    Qf = fp_coeffs(Q)
    if verify_derivs:
        # Exact self-test of the M_k form on (1+2t)/(1+3t) at t = 1/2:
        # R = 4/5, R' = -4/25, R'' = 48/125.
        Ptest = [Fraction(1), Fraction(2)]
        Qtest = [Fraction(1), Fraction(3)]
        Mt, Qt = rat_numerators(Ptest, Qtest, 2)
        Mf_t = [fp_coeffs(m) for m in Mt]
        Qf_t = fp_coeffs(Qtest)
        half = fp_from_frac(Fraction(1, 2))
        got = [rat_value(Mf_t, Qf_t, k, half) for k in range(3)]
        expected = [Fraction(4, 5), Fraction(-4, 25), Fraction(48, 125)]
        for g, e in zip(got, expected):
            if not (g[0] <= e * SCALE <= g[1]):
                raise ArithmeticError("M_k self-test failed: %r" % (got,))
    worst = Fraction(0)
    worst_at = None
    worst_parts = None
    qmin = None
    for i in range(n_sub):
        ti = Fraction(2 * i, n_sub) - 1
        tj = ti + h
        xi = fp_from_frac(a + w * i / n_sub)
        F = fk_bounds(xi, kmax + 1)
        tif = fp_from_frac(ti)
        R = [rat_value(Mf, Qf, k, tif) for k in range(kmax + 1)]
        E = []
        for k in range(kmax + 1):
            sign = -1 if k % 2 else 1
            wk = w2_powers[k]
            flo, fhi = F[k]
            if sign > 0:
                E.append((R[k][0] - fp_mul(wk, (fhi, fhi))[1],
                          R[k][1] - fp_mul(wk, (flo, flo))[0]))
            else:
                E.append((R[k][0] + fp_mul(wk, (flo, flo))[0],
                          R[k][1] + fp_mul(wk, (fhi, fhi))[1]))
        fact = 1
        C = []
        for k in range(kmax + 1):
            if k:
                fact *= k
            C.append(fp_div_int(E[k], fact))
        sh = h / nsamp
        sample_max = 0
        for j in range(nsamp + 1):
            s = fp_from_frac(sh * j)
            val = C[kmax]
            for k in range(kmax - 1, -1, -1):
                val = fp_add(fp_mul(val, s), C[k])
            m = fp_absmax(val)
            if m > sample_max:
                sample_max = m
        mprime = Fraction(0)
        for k in range(1, kmax + 1):
            mprime += (k * Fraction(fp_absmax(C[k]), SCALE)
                       * h ** (k - 1))
        slack = mprime * h / (2 * nsamp)
        ti_lo, tj_hi = ti, tj
        t_interval = (fp_from_frac(ti)[0], fp_from_frac(tj)[1])
        Rint = rat_value(Mf, Qf, kmax + 1, t_interval)
        qint = fp_horner(Qf, t_interval)
        qmin = qint[0] if qmin is None or qint[0] < qmin else qmin
        m_next = (Fraction(fp_absmax(Rint), SCALE)
                  + Fraction(F[kmax + 1][1], SCALE) * w2 ** (kmax + 1))
        fact_next = 1
        for k in range(2, kmax + 2):
            fact_next *= k
        rem = m_next * h ** (kmax + 1) / fact_next
        bound = Fraction(sample_max, SCALE) + slack + rem
        if bound > worst:
            worst = bound
            worst_at = ti
            worst_parts = (Fraction(sample_max, SCALE), slack, rem)
    return {
        "coefficients": key,
        "bound": worst,
        "worst_t": worst_at,
        "sample_max": worst_parts[0],
        "slack": worst_parts[1],
        "remainder": worst_parts[2],
        "denominator_min": Fraction(qmin, SCALE),
        "meets": worst <= TARGET,
    }


def grid_check(P, Q, a: Fraction, w: Fraction, nodes: int = 2001):
    """Upper bound on |e| at the certificate's grid nodes (cross-check)."""
    worst = Fraction(0)
    M, Qpow = rat_numerators(P, Q, 0)
    for i in range(nodes):
        t = fp_from_frac(Fraction(2 * i, nodes - 1) - 1)
        x = fp_from_frac(a + w * Fraction(i, nodes - 1))
        lo, hi = f0_bounds(x)
        q = fp_horner(fp_coeffs(Q), t)
        p = fp_horner(fp_coeffs(P), t)
        r = fp_div(p, q)
        d = fp_sub((lo, hi), r)
        m = fp_absmax(d)
        if Fraction(m, SCALE) > worst:
            worst = Fraction(m, SCALE)
    return worst


def upper_decimal(x: Fraction, places: int = 40):
    scale = 10 ** places
    num = (x.numerator * scale + x.denominator - 1) // x.denominator
    return {"upper_decimal": f"{num // scale}.{num % scale:0{places}d}",
            "float": float(x),
            "rounding": "ceiling to 40 decimal places"}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--certificate", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--n-sub", type=int, default=2000)
    ap.add_argument("--samples", type=int, default=NSAMP)
    ap.add_argument("--k", type=int, default=K_TAYLOR)
    ap.add_argument("--grid-check", action="store_true")
    args = ap.parse_args(argv)

    with open(args.certificate, "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    cert = json.load(open(args.certificate, encoding="utf-8"))
    cell = cert["cell"]
    a = Fraction(cell["x0"])
    w = Fraction(cell["W_paper"])
    # The certificate records the width as an exact rational.  The sweep
    # records use its nearest binary64 value, which differs by less than one
    # unit in the last place; the grid check is repeated under both widths.
    w64 = Fraction(float(w))
    ulp = Fraction(math.ulp(float(w)))
    widths = {
        "exact": str(w),
        "exact_float": float(w),
        "binary64": str(w64),
        "binary64_float": float(w64),
        "difference_ulp": float((w - w64) / ulp),
    }

    sets = (
        ("stored_coefficients",
         [Fraction(s) for s in cert["stored_candidate"]["P"]],
         [Fraction(s) for s in cert["stored_candidate"]["Q"]]),
        ("binary64_coefficients",
         [Fraction(float(s)) for s in cert["stored_candidate_binary64"]["P"]],
         [Fraction(float(s)) for s in cert["stored_candidate_binary64"]["Q"]]),
    )
    results = []
    for label, P, Q in sets:
        r = check_cell(label, P, Q, a, w, args.n_sub, args.samples,
                       args.k, verify_derivs=True)
        results.append(r)
        if args.grid_check:
            g = grid_check(P, Q, a, w)
            g64 = grid_check(P, Q, a, w64)
            r["grid_upper"] = g
            r["grid_upper_binary64_width"] = g64
            if max(g, g64) > r["bound"]:
                raise ArithmeticError(
                    "grid bound exceeds the continuum bound")
            print("%s: grid exact width %.6e, binary64 width %.6e" % (
                label, float(g), float(g64)))
        print("%s: bound %.6e; sample %.6e slack %.3e rem %.3e; "
              "qmin %.6e; meets=%s" % (
                  label, float(r["bound"]),
                  float(r["sample_max"]),
                  float(r["slack"]), float(r["remainder"]),
                  float(r["denominator_min"]), r["meets"]))
        if not r["meets"]:
            print("FAILED: bound exceeds the 5e-14 target", file=sys.stderr)
    payload = {
        "schema": "paper-c-rational-uniform-enclosure-1",
        "cell": {
            "a": str(a), "b": str(a + w), "width": str(w),
            "target": "5e-14 absolute",
        },
        "certificate_sha256": digest,
        "widths": widths,
        "method": {
            "argument": "fixed-point interval Taylor expansion, outward "
                        "rounding",
            "scale_digits": SCALE_DIGITS,
            "degree": args.k,
            "subintervals": args.n_sub,
            "samples_per_subinterval": args.samples + 1,
            "f0_terms": N_TERMS,
            "exp_terms": EXP_TERMS,
            "coordinate": "t = 2(x - x0)/W - 1",
        },
        "results": [],
        "conclusion": (
            "the count-12 [5/6] fit meets the 5e-14 target over the whole "
            "cell, for the stored coefficients and their binary64 roundings"
            if all(r["meets"] for r in results) else
            "the enclosure does not close at the requested parameters"),
    }
    for r in results:
        entry = {
            "coefficients": r["coefficients"],
            "bound": upper_decimal(r["bound"]),
            "worst_t": float(r["worst_t"]),
            "sample_max_float": float(r["sample_max"]),
            "slack_float": float(r["slack"]),
            "remainder_float": float(r["remainder"]),
            "denominator_min_float": float(r["denominator_min"]),
            "meets": r["meets"],
        }
        if "grid_upper" in r:
            entry["grid_upper_float"] = float(r["grid_upper"])
        if "grid_upper_binary64_width" in r:
            entry["grid_upper_binary64_width_float"] = float(
                r["grid_upper_binary64_width"])
        payload["results"].append(entry)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=1)
            fh.write("\n")
        print("wrote", args.out)
    return 0 if all(r["meets"] for r in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
