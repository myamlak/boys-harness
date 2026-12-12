#!/usr/bin/env python3
"""A priori bounds on the stored-fit errors on a star path (Paper D, Task B2/B3).

For every stored formula a configuration of the seven-run star can evaluate,
this script bounds

    eps_fit = sup over the piece of |P(x) - F_n(x)| / F0(x),

with P the exact-real evaluation of the stored formula (coefficients taken as
the exact binary64 values) and F_n the true Boys function in arb at 256 bits.
It covers both evaluation schemes (split Clenshaw on Chebyshev coefficients and
Horner on monomial coefficients), both routes, the shipped, narrow and uniform
partitions, and the rational pairs of the rational route.

The method is the one in the task brief:

  * evaluate e = P - F_n at M = deg + 25 Chebyshev points of the piece;
  * P has degree < M, so the interpolant of e is P minus the interpolant of
    F_n, and sup |I_M e| <= sum of the absolute Chebyshev coefficients;
  * the interpolation remainder is bounded by
      2 ((b - a)/4)^M / M! * max |F_n^(M)|,
    with max |F_n^(M)| <= 1/(2n + 2M + 1);
  * eps_fit <= (sum |c_k| + remainder) / F0(b), F0 decreasing.

For a stored rational pair p/q the same argument applies to e = p - q F_n, so
the interpolant reproduces p exactly; the Leibniz rule bounds the derivatives
of q F_n, and the result is divided by the certified min |q| of the piece from
`_rat_margin.json`.

Formulas built from a fitted seed carry their seed's eps through the exact
recurrence sensitivity:

  * tabulated band, downward: seed = order-32 fit, factor prod_{l=n}^{31}
    x/(l + 1/2) at x = threshold0;
  * extended band, ladder: seed = the extended F0 fit, factor
    prod_{l=1}^{n} (l - 1/2)/x at x = threshold[n] (decreasing in x);
  * region B, ladder: seed = the region-B F0 fit, factor prod_{l=1}^{n}
    (l - 1/2)/x at x = kX0.

The region-B total adds the fast exponential's approximation error from
`fast_exp_bound.json` to the seed's propagated term, because both enter the
same stored formula.  The far body's fit error is common to every
configuration at a point and cancels in the star reconstruction; it is stated,
not bounded.

The script also reads the measured archive and reports the largest
|P_by-order - P_by-argument| / F0 in region A, the fit-level difference the
certified bounds must cover.  Run with `python -I fit_bounds.py`; set
BOYS_SOURCE to the v5.0.0 tree and CELLS to a cell archive (optional).
"""

from __future__ import annotations

import csv
import json
import lzma
import math
import os
import re
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import region_a_g as ra           # noqa: E402  (parse helpers, mpmath dps only)
import rat_margin as rm           # noqa: E402  (exact Bernstein margin helpers)

SOURCE = Path(os.environ.get("BOYS_SOURCE", r"C:/Users/myaml/dev/_boys-v500"))
INCLUDE = SOURCE / "include" / "boys"
CELLS = os.environ.get("CELLS")
TAYLOR_PAD = 25

ctx.prec = 256


def up(value: arb) -> float:
    bound = float(value.upper())
    return math.nextafter(math.nextafter(bound, math.inf), math.inf)


def down(value: arb) -> float:
    bound = float(value.lower())
    return math.nextafter(math.nextafter(bound, -math.inf), -math.inf)


def boys(n: int, x):
    """F_n(x) = 0.5 x^-(n+1/2) gamma(n+1/2, x), in arb."""
    argument = arb(x)
    return 0.5 * argument ** (-(arb(n) + arb(1) / 2)) * arb.gamma_lower(
        argument, arb(n) + arb(1) / 2)


def clenshaw(coefficients, t):
    b1 = arb(0)
    b2 = arb(0)
    for coefficient in reversed(coefficients[1:]):
        b1, b2 = 2 * t * b1 - b2 + arb(coefficient), b1
    return t * b1 - b2 + arb(coefficients[0])


def horner(coefficients, t):
    acc = arb(coefficients[-1])
    for coefficient in reversed(coefficients[:-1]):
        acc = acc * t + arb(coefficient)
    return acc


def poly_eval(coefficients, t, kind):
    return clenshaw(coefficients, t) if kind == "cheb" else horner(coefficients, t)


def chebyshev_coefficients(values, thetas):
    count = len(values)
    chebyshev = [arb(0)] * count
    for j, theta in enumerate(thetas):
        c1 = theta.cos()
        previous = arb(1)      # cos(0 * theta)
        current = c1           # cos(1 * theta)
        for k in range(count):
            chebyshev[k] += values[j] * previous
            previous, current = current, 2 * c1 * current - previous
    return [2 * value / count for value in chebyshev]


def fit_bound(n: int, a: float, b: float, coefficients, mapping=None,
              kind: str = "cheb"):
    """Certified eps_fit of one stored polynomial piece.

    [a, b] is the interval the bound covers; mapping is the polynomial's own
    design interval (default [a, b]).  The two differ only when the extended
    seed, designed on [xext, kX0], is bounded on a sub-cell.
    """
    map_a, map_b = mapping if mapping is not None else (a, b)
    degree = len(coefficients) - 1
    M = degree + TAYLOR_PAD
    thetas = [arb.pi() * (j + arb(1) / 2) / M for j in range(M)]
    values = []
    for theta in thetas:
        t = theta.cos()
        x = arb(a) + (arb(b) - arb(a)) * (t + 1) / 2
        u = 2 * (x - arb(map_a)) / (arb(map_b) - arb(map_a)) - 1
        values.append(poly_eval(coefficients, u, kind) - boys(n, x))
    chebyshev = chebyshev_coefficients(values, thetas)
    size = sum(abs(value) for value in chebyshev)
    width = arb(b) - arb(a)
    remainder = (2 * (width / 4) ** M
                 / arb(math.factorial(M))
                 / (2 * n + 2 * M + 1))
    f0_low = down(boys(0, arb(b)))
    epsilon = float((size + remainder).upper()) / f0_low
    return {
        "n": n, "from": float(a), "to": float(b), "degree": degree,
        "kind": kind, "points": M,
        "sum_chebyshev": float(size.upper()),
        "remainder": float(remainder.upper()),
        "epsilon": epsilon,
    }


def denominator_margin_on(qfull, t0: float, t1: float):
    """Exact lower bound on |q(t)| over the mapped sub-interval [t0, t1]."""
    k = len(qfull) - 1
    if k == 0:
        return qfull[0]
    # Widen by 2^-40 to cover the float construction of the cell edges.
    pad = Fraction(1, 2 ** 40)
    left = Fraction(t0) - pad
    right = Fraction(t1) + pad
    height = right - left
    coefficients = [Fraction(0)] * (k + 1)
    for j in range(k + 1):
        for i in range(j + 1):
            coefficients[i] += (qfull[j] * math.comb(j, i)
                                * left ** (j - i) * height ** i)
    bernstein = rm.bernstein_from_monomial(coefficients, k)
    margin, _, _ = rm.margin_leaf(bernstein, 60)
    if margin is None:
        raise SystemExit("denominator margin is None on a sub-cell")
    return margin


def rational_fit_bound(n: int, a: float, b: float, p, q, dmin,
                       mapping=None, max_width=0.25):
    """Certified eps_fit of one stored rational pair p/q on [a, b].

    p and q are monomial coefficients in the mapped variable t; q is stored
    without its constant term, which is held at 1.  dmin is an exact Fraction
    lower bound on |q(t)| over the piece.  Wide pieces are split into
    sub-cells, each with its own exact denominator margin and its own F0
    normalisation, which is much tighter than one global margin.
    """
    map_a, map_b = mapping if mapping is not None else (a, b)
    m, k = len(p) - 1, len(q)
    M = max(m, k) + TAYLOR_PAD
    qfull = [Fraction(1)] + [Fraction(c) for c in q]
    width = b - a
    count = max(1, math.ceil(width / max_width))
    if count == 1:
        cells = [(a, b, dmin)]
    else:
        edges = [a + width * i / count for i in range(count + 1)]
        cells = []
        for x0, x1 in zip(edges[:-1], edges[1:]):
            t0 = 2.0 * (x0 - map_a) / (map_b - map_a) - 1.0
            t1 = 2.0 * (x1 - map_a) / (map_b - map_a) - 1.0
            cells.append((x0, x1, denominator_margin_on(qfull, t0, t1)))
    best = None
    for x0, x1, margin in cells:
        thetas = [arb.pi() * (j + arb(1) / 2) / M for j in range(M)]
        values = []
        for theta in thetas:
            t = theta.cos()
            x = arb(x0) + (arb(x1) - arb(x0)) * (t + 1) / 2
            u = 2 * (x - arb(map_a)) / (arb(map_b) - arb(map_a)) - 1
            numerator = horner(p, u)
            denominator = 1 + u * horner(q, u)
            values.append(numerator - denominator * boys(n, x))
        chebyshev = chebyshev_coefficients(values, thetas)
        size = sum(abs(value) for value in chebyshev)

        # |d^j q / dx^j| <= (2/w)^j * sum_{i>=j} |q_i| i!/(i-j)!, q in t,
        # with w the piece's own mapped width (dt/dx = 2/w).
        mapping_width = Fraction(map_b) - Fraction(map_a)
        derivative = []
        for j in range(k + 1):
            total = sum(abs(qfull[i]) * math.factorial(i)
                        // math.factorial(i - j)
                        for i in range(j, len(qfull)))
            derivative.append(total * (Fraction(2) / mapping_width) ** j)
        leibniz = arb(0)
        for j in range(k + 1):
            term = (Fraction(math.comb(M, j)) * derivative[j]
                    / (2 * (n + M - j) + 1))
            leibniz += arb(term.numerator) / arb(term.denominator)
        cell_width = arb(x1) - arb(x0)
        remainder = (2 * (cell_width / 4) ** M
                     / arb(math.factorial(M))) * leibniz

        f0_low = down(boys(0, arb(x1)))
        dmin_low = float(margin)
        for _ in range(3):
            dmin_low = math.nextafter(dmin_low, -math.inf)
        denominator_low = dmin_low * f0_low
        for _ in range(3):
            denominator_low = math.nextafter(denominator_low, -math.inf)
        epsilon = float((size + remainder).upper()) / denominator_low
        for _ in range(2):
            epsilon = math.nextafter(epsilon, math.inf)
        row = {
            "n": n, "from": float(a), "to": float(b),
            "cell_from": float(x0), "cell_to": float(x1),
            "cell_margin": float(margin),
            "degree_num": m, "degree_den": k, "points": M,
            "margin_num": margin.numerator, "margin_den": margin.denominator,
            "sum_chebyshev": float(size.upper()),
            "remainder": float(remainder.upper()),
            "epsilon": epsilon,
        }
        if best is None or epsilon > best["epsilon"]:
            best = row
    best["subcells"] = count
    return best


def parse_uniform(text, text_c, name="kFlatCoeffs"):
    kflat = float(ra.sb.parse_scalar(text, "kFlatHi"))
    width = float(ra.sb.parse_scalar(text, "kFlatWidth"))
    intervals = int(re.search(r"kFlatIntervals = (\d+);", text).group(1))
    degree = ra.parse_ints(text, "kFlatDegs")[0]
    offsets = ra.parse_ints(text, "kFlatOffsets")
    coefficients = ra.parse_coeff(text_c, name)
    return {"hi": kflat, "width": width, "intervals": intervals,
            "degree": degree, "offsets": offsets,
            "coefficients": coefficients}


def parse_uniform_rat(text, text_c, margins):
    kflat = float(ra.sb.parse_scalar(text, "kFlatHi"))
    width = float(ra.sb.parse_scalar(text, "kFlatWidth"))
    intervals = int(re.search(r"kFlatRatIntervals = (\d+);", text).group(1))
    offsets = ra.parse_ints(text, "kFlatRatOffsets")
    num_deg = ra.parse_ints(text, "kFlatRatNumDeg")
    den_deg = ra.parse_ints(text, "kFlatRatDenDeg")
    stored = ra.parse_ints(text, "kFlatRatStored")
    coefficients = ra.parse_coeff(text_c, "kFlatRatCoeffs")
    return {"hi": kflat, "width": width, "intervals": intervals,
            "offsets": offsets, "num_deg": num_deg, "den_deg": den_deg,
            "stored": stored, "coefficients": coefficients,
            "margins": margins}


def narrow_ranges(starts, n):
    return range(starts[n], starts[n + 1])


def rational_table(coefficients, offsets, num_deg, den_deg, index):
    off, m, k = offsets[index], num_deg[index], den_deg[index]
    row = coefficients[off:off + m + 1 + k]
    return row[:m + 1], row[m + 1:]


def margin_fraction(entry):
    return Fraction(entry["num"], entry["den"])


def main():
    text = (INCLUDE / "boys_coefficients.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_ship = (INCLUDE / "boys_coefficients_d_coarse_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_ship_mono = (INCLUDE / "boys_coefficients_d_coarse_mono.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_narrow = (INCLUDE / "boys_coefficients_d_narrow_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_narrow_mono = (INCLUDE / "boys_coefficients_d_narrow_mono.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_uniform = (INCLUDE / "boys_coefficients_d_uniform_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_uniform_mono = (INCLUDE / "boys_coefficients_d_uniform_mono.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_uniform_rat = (INCLUDE / "boys_coefficients_d_uniform_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_rat_ship = (INCLUDE / "boys_coefficients_d_coarse_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_rat_narrow = (INCLUDE / "boys_coefficients_d_narrow_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    margins = json.loads((HERE.parent / "_rat_margin.json").read_text(
        encoding="utf-8"))
    fast_exp = json.loads((HERE / "fast_exp_bound.json").read_text(
        encoding="utf-8"))

    kx0 = float(ra.sb.parse_scalar(text, "kX0"))
    xext = float(ra.sb.parse_scalar(text, "kExtendedBX0"))
    thresholds = ra.parse_coeff(text, "kTierThresholds")
    thr0 = float(thresholds[0])
    pieces = ra.parse_pieces(text, "kPieces")
    starts = ra.parse_ints(text, "kNarrowAPieceStart")
    narrow = ra.parse_pieces(text, "kNarrowAPieces")
    ship_coeffs = ra.parse_coeff(text_ship, "kCoeffs")
    ship_mono = ra.parse_coeff(text_ship_mono, "kMonoCoeffs")
    narrow_coeffs = ra.parse_coeff(text_narrow, "kNarrowACoeffs")
    narrow_mono = ra.parse_coeff(text_narrow_mono, "kNarrowAMonoCoeffs")
    extended_coeffs = ra.parse_coeff(text, "kExtendedBcoeffs")
    extended_mono = ra.parse_coeff(text, "kMonoExtendedBcoeffs")
    extended_deg = int(re.search(r"kExtendedBDeg = (\d+);", text).group(1))
    uniform = parse_uniform(text, text_uniform)
    uniform_mono = parse_uniform(text, text_uniform_mono, name="kFlatMonoCoeffs")
    uniform_rat = parse_uniform_rat(text, text_uniform_rat, margins["U"])
    max_order = 32

    rat_a_ship_coeffs = ra.parse_coeff(text_rat_ship, "kRatACoeffs")
    rat_a_ship_off = ra.parse_ints(text, "kRatAOffset")
    rat_a_ship_num = ra.parse_ints(text, "kRatANumDeg")
    rat_a_ship_den = ra.parse_ints(text, "kRatADenDeg")
    rat_a_narrow_coeffs = ra.parse_coeff(text_rat_narrow, "kNarrowRatACoeffs")
    rat_a_narrow_off = ra.parse_ints(text, "kNarrowRatAOffset")
    rat_a_narrow_num = ra.parse_ints(text, "kNarrowRatANumDeg")
    rat_a_narrow_den = ra.parse_ints(text, "kNarrowRatADenDeg")
    rat_a_ship_margin = [margin_fraction(e) for e in margins["A_shipped"]]
    rat_a_narrow_margin = [margin_fraction(e) for e in margins["A_narrow"]]

    out = {
        "meta": {
            "what": "a priori bounds on the stored-fit errors on a star path",
            "source": str(SOURCE),
            "source_revision": "482fd3388c276091834a6c12a642d9de2481c9f2",
            "boundaries": {"kX0": kx0, "extended_from": xext,
                           "threshold0": thr0,
                           "thresholds": thresholds},
            "method": (
                "Chebyshev interpolation of e = P - F_n at deg+25 points, "
                "sum |c_k| + 2((b-a)/4)^M/M! max|F_n^(M)|, divided by F0(b); "
                "rational pairs interpolate p - q F_n and divide by the exact "
                "min |q|"),
            "environment": {"python_flint": __import__("flint").__version__,
                            "mpmath": __import__("mpmath").__version__,
                            "precision_bits": 256},
        },
        "pieces": {"shipped": [], "shipped_mono": [], "narrow": [],
                   "narrow_mono": [], "uniform": [], "uniform_mono": [],
                   "uniform_rat": [], "extended": [],
                   "extended_mono": [], "rat_a_shipped": [],
                   "rat_a_narrow": []},
    }

    # Region-B seed fits (F0 on [kX0, kFlatHi)): shipped one polynomial,
    # narrow one per piece.  The ladder from this seed has the sensitivity
    # prod (l - 1/2)/x, largest at x = kX0.
    kflat = float(ra.sb.parse_scalar(text, "kFlatHi"))
    b_ship_coeffs = ra.parse_coeff(text, "kBcoeffs")
    b_ship_mono = ra.parse_coeff(text, "kMonoBcoeffs")
    b_deg = int(re.search(r"kBDeg = (\d+);", text).group(1))
    b_edges = ra.parse_coeff(text, "kNarrowBEdges")
    b_narrow_coeffs = ra.parse_coeff(text, "kNarrowBcoeffs")
    b_narrow_mono = ra.parse_coeff(text, "kNarrowBMonoCoeffs")
    b_narrow_deg = int(re.search(r"kNarrowBDeg = (\d+);", text).group(1))
    rat_b_num = ra.parse_coeff(text, "kRatBnum")
    rat_b_den = ra.parse_coeff(text, "kRatBden")
    rat_b_num_deg = int(re.search(r"kRatBnumDeg = (\d+);", text).group(1))
    rat_b_den_deg = int(re.search(r"kRatBdenDeg = (\d+);", text).group(1))
    rat_b_narrow_coeffs = ra.parse_coeff(text_rat_narrow, "kNarrowRatBCoeffs")
    rat_b_narrow_off = ra.parse_ints(text, "kNarrowRatBOffset")
    rat_b_narrow_num = ra.parse_ints(text, "kNarrowRatBNumDeg")
    rat_b_narrow_den = ra.parse_ints(text, "kNarrowRatBDenDeg")
    rat_b_ship_margin = margin_fraction(margins["B_shipped"][0])
    rat_b_narrow_margin = [margin_fraction(e) for e in margins["B_narrow"]]

    region_b = {
        "cheb_shipped": [fit_bound(0, kx0, kflat,
                                   b_ship_coeffs[:b_deg + 1])],
        "mono_shipped": [fit_bound(0, kx0, kflat,
                                   b_ship_mono[:b_deg + 1], kind="mono")],
        "cheb_narrow": [
            fit_bound(0, a, b, b_narrow_coeffs[i * (b_narrow_deg + 1):
                                               (i + 1) * (b_narrow_deg + 1)])
            for i, (a, b) in enumerate(zip(b_edges[:-1], b_edges[1:]))
        ],
        "mono_narrow": [
            fit_bound(0, a, b, b_narrow_mono[i * (b_narrow_deg + 1):
                                             (i + 1) * (b_narrow_deg + 1)],
                      kind="mono")
            for i, (a, b) in enumerate(zip(b_edges[:-1], b_edges[1:]))
        ],
        "rat_shipped": [rational_fit_bound(
            0, kx0, kflat, rat_b_num[:rat_b_num_deg + 1],
            rat_b_den[:rat_b_den_deg], rat_b_ship_margin)],
        "rat_narrow": [
            rational_fit_bound(
                0, a, b,
                rat_b_narrow_coeffs[rat_b_narrow_off[i]:
                                    rat_b_narrow_off[i] + rat_b_narrow_num[i] + 1],
                rat_b_narrow_coeffs[
                    rat_b_narrow_off[i] + rat_b_narrow_num[i] + 1:
                    rat_b_narrow_off[i] + rat_b_narrow_num[i] + 1
                    + rat_b_narrow_den[i]],
                rat_b_narrow_margin[i])
            for i, (a, b) in enumerate(zip(b_edges[:-1], b_edges[1:]))
        ],
    }
    for source, rows in region_b.items():
        for index, row in enumerate(rows):
            row["source"] = source
            row["piece"] = index
    out["region_b_seed"] = region_b

    # Seed propagation through the exact upward ladder, factor at kX0.
    out["region_b_ladder"] = {}
    for source, rows in region_b.items():
        seed_max = max(row["epsilon"] for row in rows)
        per_order = {}
        for n in range(max_order + 1):
            factor = 1.0
            for l in range(1, n + 1):
                factor *= (l - 0.5) / kx0
            factor *= 1.0 + 1e-12
            per_order[str(n)] = {"factor": factor,
                                 "epsilon": seed_max * factor,
                                 "seed_epsilon": seed_max}
        out["region_b_ladder"][source] = per_order

    # Shipped pieces: two per order, both schemes.
    for n in range(max_order + 1):
        for half in (0, 1):
            a, b, degree, offset = pieces[2 * n + half]
            bound = fit_bound(n, a, b,
                              ship_coeffs[offset:offset + degree + 1])
            bound["partition"], bound["piece"] = "shipped", half
            out["pieces"]["shipped"].append(bound)
            bound = fit_bound(n, a, b,
                              ship_mono[offset:offset + degree + 1],
                              kind="mono")
            bound["partition"], bound["piece"] = "shipped", half
            out["pieces"]["shipped_mono"].append(bound)

    # Narrow pieces: the per-order ranges, both schemes.
    for n in range(max_order + 1):
        for index in narrow_ranges(starts, n):
            a, b, degree, offset = narrow[index]
            bound = fit_bound(n, a, b,
                              narrow_coeffs[offset:offset + degree + 1])
            bound["partition"], bound["piece"] = "narrow", int(index)
            out["pieces"]["narrow"].append(bound)
            bound = fit_bound(n, a, b,
                              narrow_mono[offset:offset + degree + 1],
                              kind="mono")
            bound["partition"], bound["piece"] = "narrow", int(index)
            out["pieces"]["narrow_mono"].append(bound)

    # Uniform pieces: every order on every interval up to kFlatHi, both
    # schemes of the Chebyshev member, and the rational member's pairs.
    count = 0
    rat_count = 0
    for iv in range(uniform["intervals"]):
        a = iv * uniform["width"]
        b = (iv + 1) * uniform["width"]
        if a >= kflat:
            break
        for n in range(max_order + 1):
            base = uniform["offsets"][iv] + n * (uniform["degree"] + 1)
            coefficients = uniform["coefficients"][
                base:base + uniform["degree"] + 1]
            bound = fit_bound(n, a, b, coefficients)
            bound["partition"], bound["piece"] = "uniform", iv
            out["pieces"]["uniform"].append(bound)
            coefficients = uniform_mono["coefficients"][
                base:base + uniform_mono["degree"] + 1]
            bound = fit_bound(n, a, b, coefficients, kind="mono")
            bound["partition"], bound["piece"] = "uniform", iv
            out["pieces"]["uniform_mono"].append(bound)
            count += 1
        for n in range(max_order + 1):
            base = (uniform_rat["offsets"][iv]
                    + n * uniform_rat["stored"][iv])
            m = uniform_rat["num_deg"][iv]
            k = uniform_rat["den_deg"][iv]
            row = uniform_rat["coefficients"][base:base + m + 1 + k]
            margin = margin_fraction(
                uniform_rat["margins"][iv * (max_order + 1) + n])
            bound = rational_fit_bound(n, a, b, row[:m + 1], row[m + 1:],
                                       margin)
            bound["partition"], bound["piece"] = "uniform", iv
            out["pieces"]["uniform_rat"].append(bound)
            rat_count += 1
    print(f"uniform pieces below kFlatHi: cheb/mono {count}, rational {rat_count}")

    # Rational region-A pairs, bounded on the served part of each piece:
    # order n reads its pair exactly when x >= kTierThresholds[n].
    for n in range(max_order + 1):
        for index in range(2 * n, 2 * n + 2):
            a, b, degree, offset = pieces[index]
            left = max(a, float(thresholds[n]))
            if left >= b:
                continue
            p, q = rational_table(rat_a_ship_coeffs, rat_a_ship_off,
                                  rat_a_ship_num, rat_a_ship_den, index)
            bound = rational_fit_bound(n, left, b, p, q,
                                       rat_a_ship_margin[index],
                                       mapping=(a, b))
            bound["partition"], bound["piece"] = "shipped", index
            out["pieces"]["rat_a_shipped"].append(bound)
    for n in range(max_order + 1):
        for index in narrow_ranges(starts, n):
            a, b, degree, offset = narrow[index]
            left = max(a, float(thresholds[n]))
            if left >= b:
                continue
            p, q = rational_table(rat_a_narrow_coeffs, rat_a_narrow_off,
                                  rat_a_narrow_num, rat_a_narrow_den, index)
            bound = rational_fit_bound(n, left, b, p, q,
                                       rat_a_narrow_margin[index],
                                       mapping=(a, b))
            bound["partition"], bound["piece"] = "narrow", int(index)
            out["pieces"]["rat_a_narrow"].append(bound)

    # Extended seed fit on [xext, kX0).  The ladder is used at x >= thr[n],
    # so the seed error is bounded on sub-cells; the ladder factor is
    # evaluated at the cell's left edge (it decreases in x).
    cell_edges = [xext, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0,
                  10.0, 11.0, kx0]
    extended_cells = []
    extended_cells_mono = []
    for a, b in zip(cell_edges[:-1], cell_edges[1:]):
        bound = fit_bound(0, a, b, extended_coeffs[:extended_deg + 1],
                          mapping=(xext, kx0))
        bound["partition"], bound["piece"] = "extended", len(extended_cells)
        extended_cells.append(bound)
        bound = fit_bound(0, a, b, extended_mono[:extended_deg + 1],
                          mapping=(xext, kx0), kind="mono")
        bound["partition"], bound["piece"] = "extended", len(extended_cells_mono)
        extended_cells_mono.append(bound)
    out["pieces"]["extended"] = extended_cells
    out["pieces"]["extended_mono"] = extended_cells_mono

    by = {}
    for partition in ("shipped", "shipped_mono", "narrow", "narrow_mono",
                      "uniform", "uniform_mono", "uniform_rat"):
        rows = out["pieces"][partition]
        by[partition] = {}
        for row in rows:
            key = row["n"]
            current = by[partition].get(key)
            if current is None or row["epsilon"] > current["epsilon"]:
                by[partition][key] = row
    out["direct_max"] = {
        partition: max(rows.values(), key=lambda row: row["epsilon"])
        for partition, rows in by.items() if rows
    }

    # Downward formula: seed = the order-32 fit on the piece that covers the
    # tabulated band, propagated at x = threshold0.
    downward = {}
    for partition, kind in (("shipped", "cheb"), ("shipped_mono", "mono"),
                            ("narrow", "cheb"), ("narrow_mono", "mono")):
        seed_piece = min(
            (row for row in out["pieces"][partition]
             if row["n"] == max_order and row["from"] <= thr0 <= row["to"]),
            key=lambda row: abs(row["to"] - row["from"]))
        for n in range(max_order + 1):
            product = 1.0
            for l in range(n, max_order):
                product *= thr0 / (l + 0.5)
            product *= 1.0 + 1e-12
            downward.setdefault(str(n), {})[partition] = {
                "factor": product,
                "epsilon": seed_piece["epsilon"] * product,
                "seed_piece": seed_piece["piece"],
                "seed_epsilon": seed_piece["epsilon"],
                "kind": kind,
            }
    out["tabulated_downward"] = downward

    # Extended ladder: seed error on each extended cell, factor at the cell's
    # left edge (>= threshold[n]); the worst cell bounds the order.
    ladder = {}
    for kind, cells in (("cheb", extended_cells), ("mono", extended_cells_mono)):
        ladder[kind] = {}
        for n in range(max_order + 1):
            domain = max(float(thresholds[n]), thr0)
            best = None
            for cell in cells:
                if cell["to"] <= domain:
                    continue
                left = max(cell["from"], domain)
                product = 1.0
                for l in range(1, n + 1):
                    product *= (l - 0.5) / left
                product *= 1.0 + 1e-12
                value = cell["epsilon"] * product
                if best is None or value > best["epsilon"]:
                    best = {"factor": product, "epsilon": value,
                            "from_x": left, "cell_from": cell["from"],
                            "cell_to": cell["to"],
                            "cell_epsilon": cell["epsilon"]}
            ladder[kind][str(n)] = {
                "factor": best["factor"], "epsilon": best["epsilon"],
                "from_x": best["from_x"],
                "cell": [best["cell_from"], best["cell_to"]],
                "cell_epsilon": best["cell_epsilon"],
                "served_in_region_a": domain < kx0,
            }
    out["extended_ladder"] = ladder

    # tau_pack by route: the largest fit-level error a region-A configuration
    # can carry.
    def max_row(rows):
        return max(rows, key=lambda row: row["epsilon"])

    tau_cheb = []
    tau_rat = []
    for partition in ("shipped", "shipped_mono", "narrow", "narrow_mono",
                      "uniform", "uniform_mono"):
        row = out["direct_max"][partition]
        tau_cheb.append((row["epsilon"], "direct/" + partition, row))
    for n, row in downward.items():
        for partition, entry in row.items():
            tau_cheb.append((entry["epsilon"],
                             f"downward/{partition}/n={n}", entry))
    for kind in ("cheb", "mono"):
        for n, row in ladder[kind].items():
            if row["served_in_region_a"]:
                tau_cheb.append((row["epsilon"], f"extended-ladder/{kind}/n={n}",
                                 row))
    tau_rat = list(tau_cheb)
    for partition in ("rat_a_shipped", "rat_a_narrow"):
        row = max_row(out["pieces"][partition])
        tau_rat.append((row["epsilon"], "rational/" + partition, row))
    row = out["direct_max"]["uniform_rat"]
    tau_rat.append((row["epsilon"], "rational/uniform", row))

    def tau_region_a(candidates):
        value, label, row = max(candidates, key=lambda item: item[0])
        return {
            "value": value, "at": label,
            "candidates": sorted(
                ((float(value), label) for value, label, _ in candidates),
                reverse=True)[:12],
        }

    out["tau_region_a"] = {
        "chebyshev": tau_region_a(tau_cheb),
        "rational": tau_region_a(tau_rat),
    }

    # Region-B total fit error per order: propagated seed plus the fast
    # exponential's approximation error (the accurate member's error is the
    # declared UCRT hypothesis and sits in the rounding bound, not here).
    tau_exp = {str(n): float(entry["value"])
               for n, entry in fast_exp["tau_exp"]["per_order"].items()}

    def tau_region_b(sources):
        per_order = {}
        for n in range(max_order + 1):
            seed = max(out["region_b_ladder"][source][str(n)]["epsilon"]
                       for source in sources)
            total = seed + tau_exp[str(n)]
            per_order[str(n)] = {
                "seed": seed,
                "exp": tau_exp[str(n)],
                "total": total,
            }
        worst = max(per_order.items(), key=lambda item: item[1]["total"])
        return {
            "value": worst[1]["total"],
            "at_n": int(worst[0]),
            "seed": worst[1]["seed"],
            "exp": worst[1]["exp"],
            "per_order": per_order,
        }

    out["tau_region_b"] = {
        "chebyshev": tau_region_b(
            ("cheb_shipped", "cheb_narrow", "mono_shipped", "mono_narrow")),
        "rational": tau_region_b(("rat_shipped", "rat_narrow")),
    }

    out["tau_fit"] = {
        route: {
            "value": max(out["tau_region_a"][route]["value"],
                         out["tau_region_b"][route]["value"]),
            "region_a": out["tau_region_a"][route]["value"],
            "region_b": out["tau_region_b"][route]["value"],
        }
        for route in ("chebyshev", "rational")
    }

    # Measured packing difference in region A, if a cell archive is given.
    measured = None
    if CELLS:
        measured = measured_packing_difference(CELLS, kx0)
    out["measured_packing_difference"] = measured

    target = HERE / "fit_bounds.json"
    with open(target, "w", encoding="utf-8") as handle:
        json.dump(out, handle, indent=1)
    print(f"tau_region_a chebyshev {out['tau_region_a']['chebyshev']['value']:.6e}"
          f" at {out['tau_region_a']['chebyshev']['at']}")
    print(f"tau_region_a rational  {out['tau_region_a']['rational']['value']:.6e}"
          f" at {out['tau_region_a']['rational']['at']}")
    print(f"tau_region_b chebyshev {out['tau_region_b']['chebyshev']['value']:.6e}"
          f" at n={out['tau_region_b']['chebyshev']['at_n']}")
    print(f"tau_region_b rational  {out['tau_region_b']['rational']['value']:.6e}"
          f" at n={out['tau_region_b']['rational']['at_n']}")
    print(f"tau_fit chebyshev {out['tau_fit']['chebyshev']['value']:.6e}")
    print(f"tau_fit rational  {out['tau_fit']['rational']['value']:.6e}")
    if measured:
        for route, entry in measured.items():
            print(f"measured max |orders-arguments|/F0 {route}:",
                  entry["max"])
    print("wrote", target)
    return 0


def measured_packing_difference(path, kx0):
    """Largest |P_by-order - P_by-argument| / F0 in region A, per route."""
    routes = ("chebyshev", "rational-minimax")
    values = {route: {} for route in routes}
    f0 = {route: {} for route in routes}
    with lzma.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["precision"] != "fp64" or row["route"] not in routes:
                continue
            x = float(row["x"])
            if not (0.0 < x < kx0):
                continue
            route = row["route"]
            key = (int(row["n"]), row["x_nominal"], row["partition"],
                   row["scheme"], row["form"], row["exp"])
            values[route].setdefault(key, {})[row["pack"]] = float(row["value"])
            if row["n"] == "0" and row["pack"] == "arguments":
                f0[route][key] = float(row["f0"])
    out = {}
    for route in routes:
        worst = {"ratio": 0.0}
        differences = []
        for key, pair in values[route].items():
            if "orders" not in pair or "arguments" not in pair:
                continue
            n, x, partition, scheme, form, exp = key
            base = float(f0[route].get(key, 0.0))
            if base <= 0.0:
                continue
            difference = abs(pair["orders"] - pair["arguments"]) / base
            differences.append((difference, n, x, partition))
            if difference > worst["ratio"]:
                worst = {"ratio": difference, "n": n, "x_nominal": x,
                         "partition": partition}
        differences.sort(reverse=True)
        out[route] = {
            "max": {"ratio": worst.get("ratio"), "n": worst.get("n"),
                    "x_nominal": worst.get("x_nominal"),
                    "partition": worst.get("partition")},
            "top": [{"ratio": d[0], "n": d[1], "x_nominal": d[2],
                     "partition": d[3]} for d in differences[:10]],
            "pairs": len(differences),
        }
    return out


if __name__ == "__main__":
    raise SystemExit(main())
