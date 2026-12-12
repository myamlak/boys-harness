#!/usr/bin/env python3
"""Interval supremum of the state-recurrence rounding bound (Task B3).

The deposited rho_bar values are maxima over the measured grid.  A grid of
points is not a supremum: the formula selection changes at piece edges and
tier thresholds, and the bound varies between grid points.  This script
evaluates the same state recurrence with x as an arb interval on every cell
between consecutive selection boundaries, for every order 0..32 and every
stored formula a star path can evaluate below x = kFlatHi = 31.  The upper
endpoint of each interval evaluation bounds the cell, because every term of
the recurrence is a sum of products of nonnegative quantities.

The cell nodes include every piece edge (shipped, narrow, extended, region B),
every rational region-A piece edge (the rational route fits the shipped
pieces' own intervals, and the narrow rational route the narrow pieces'), every
rational serving threshold (kRatARouteLo is kTierThresholds[0] and
kRatARouteHi is kX0), every tier threshold, kExtendedBX0, kX0, every uniform
0.0625 edge, and the 26 fresh arguments.  The cells tile (0, kFlatHi] without
gaps, and the last cell is closed, [31 - step, 31], because kFlatHi belongs to
the uniform grid.  A nonnegative quantity is evaluated at the upper end of its
ball; every signed state (t, the Clenshaw or Horner states, the seed value and
p(r)) is enclosed as a signed ball over the cell and replaced by
max(|lo|, |hi|).  The separate and fused builds are both evaluated and the
larger bound is taken.  The far body (x > 31) and x = 0 are common to every
configuration and cancel in the star reconstruction, so they are outside the
supremum.

Run with `python -I offgrid_sup.py`; set BOYS_SOURCE to the v5.0.0 tree.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import sys
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import region_a_g as ra           # noqa: E402
import seed_bound as sb           # noqa: E402

ctx.prec = 256
U = arb(1) / arb(2) ** 53
ETA_ACC = arb("1.5e-15")
SOURCE = Path(os.environ.get("BOYS_SOURCE", r"C:/Users/myaml/dev/_boys-v500"))
INCLUDE = SOURCE / "include" / "boys"
FRESH = Path(os.environ.get("FRESH_ARGUMENTS", str(HERE / "fresh-arguments.csv")))
STEP = 0.001
XMAX = 31.0


def pad_up(x):
    return arb(math.nextafter(float(x.upper()), math.inf))


def pad_down(x):
    return arb(math.nextafter(float(x.lower()), -math.inf))


def abs_up(x):
    lo = abs(float(x.lower()))
    hi = abs(float(x.upper()))
    return arb(math.nextafter(max(lo, hi), math.inf))


def ball(a, b):
    """An interval containing [a, b], a and b exact binary64 values."""
    left = arb(a)
    right = arb(b)
    return left + (right - left) * arb(1) / 2


def boys_interval(n, x):
    argument = x
    return (0.5 * argument ** (-(arb(n) + arb(1) / 2))
            * arb.gamma_lower(argument, arb(n) + arb(1) / 2))


# --- interval seed bounds -------------------------------------------------

def i_cheb_list_bound(a, v_abs, dv, w_abs, dw, fused):
    m = len(a) - 1
    M = [arb(0)] * (m + 2)
    for k in range(m, -1, -1):
        M[k] = sum(abs(a[j]) * (j - k + 1) for j in range(k, m + 1))
    E = [arb(0)] * (m + 2)
    B = [arb(0)] * (m + 2)
    B[m] = abs(a[m])
    for k in range(m - 1, -1, -1):
        R_s = U * (abs(a[k]) + B[k + 2])
        S = abs(a[k]) + B[k + 2] + R_s
        if fused:
            R_ma = U * (w_abs * B[k + 1] + S)
        else:
            R_m = U * (w_abs * B[k + 1])
            P = (1 + U) * w_abs * B[k + 1]
            R_a = U * (P + S)
            R_ma = R_m + R_a
        E[k] = w_abs * E[k + 1] + E[k + 2] + dw * M[k + 1] + R_s + R_ma
        B[k] = w_abs * B[k + 1] + B[k + 2] + abs(a[k]) + R_s + R_ma
    return E, B, M


def i_clenshaw_bound(c, t_ball, fused):
    coefficients = [arb(x) for x in c]
    d = len(coefficients) - 1
    m = d // 2
    mo = (d + 1) // 2
    t_abs = abs_up(t_ball)
    t2_lo = float(t_ball.lower()) ** 2
    t2_hi = float(t_ball.upper()) ** 2
    t2 = arb(math.nextafter(max(t2_lo, t2_hi), math.inf))
    R_t2 = U * t2
    v_lo = 2 * min(t2_lo, t2_hi) - 1
    v_hi = 2 * max(t2_lo, t2_hi) - 1
    v_abs = arb(math.nextafter(max(abs(v_lo), abs(v_hi)), math.inf))
    R_v = U * v_abs
    dv = 2 * R_t2 + R_v
    w_abs = 2 * v_abs
    dw = 2 * dv

    even_c = [coefficients[2 * j] for j in range(m + 1)]
    odd_c = [coefficients[2 * j + 1] for j in range(mo)]
    Ee_l, Be_l, Me = i_cheb_list_bound(even_c, v_abs, dv, w_abs, dw, fused)
    Eo_l, Bo_l, Mo = i_cheb_list_bound(odd_c, v_abs, dv, w_abs, dw, fused)

    R_s_e = U * (abs(even_c[0]) + Be_l[2])
    S_e = abs(even_c[0]) + Be_l[2] + R_s_e
    if fused:
        R_ma_e = U * (v_abs * Be_l[1] + S_e)
    else:
        R_m_e = U * (v_abs * Be_l[1])
        P_e = (1 + U) * v_abs * Be_l[1]
        R_a_e = U * (P_e + S_e)
        R_ma_e = R_m_e + R_a_e
    E_e = v_abs * Ee_l[1] + dv * Me[1] + Ee_l[2] + R_s_e + R_ma_e
    B_e = v_abs * Be_l[1] + abs(even_c[0]) + Be_l[2] + R_s_e + R_ma_e

    wm1_abs = 2 * v_abs + 1
    d_wm1 = dw + U * wm1_abs
    R_s_o = U * (abs(odd_c[0]) + Bo_l[2])
    S_o = abs(odd_c[0]) + Bo_l[2] + R_s_o
    if fused:
        R_ma_o = U * (wm1_abs * Bo_l[1] + S_o)
    else:
        R_m_o = U * (wm1_abs * Bo_l[1])
        P_o = (1 + U) * wm1_abs * Bo_l[1]
        R_a_o = U * (P_o + S_o)
        R_ma_o = R_m_o + R_a_o
    E_o = wm1_abs * Eo_l[1] + d_wm1 * Mo[1] + Eo_l[2] + R_s_o + R_ma_o
    B_o = wm1_abs * Bo_l[1] + abs(odd_c[0]) + Bo_l[2] + R_s_o + R_ma_o

    if fused:
        R_final = U * (t_abs * B_o + B_e)
    else:
        R_final = U * (t_abs * B_o) + U * ((1 + U) * t_abs * B_o + B_e)
    E_out = t_abs * E_o + E_e + R_final
    Lc = sum(arb(i) ** 2 * abs(coefficients[i])
             for i in range(1, d + 1))
    return pad_up(E_out + Lc * arb(4) * U)


def i_horner_bound(c, t_ball, fused):
    coefficients = [arb(x) for x in c]
    t_abs = abs_up(t_ball)
    B = abs(coefficients[-1])
    E = arb(0)
    for i in range(len(coefficients) - 2, -1, -1):
        if fused:
            Z = t_abs * B + abs(coefficients[i])
            E = t_abs * E + U * Z
            B = Z + U * Z
        else:
            Rm = U * (t_abs * B)
            P = (1 + U) * t_abs * B
            Ra = U * (P + abs(coefficients[i]))
            E = t_abs * E + Rm + Ra
            B = P + abs(coefficients[i]) + Ra
    L = sum(arb(i) * abs(coefficients[i])
            * max(arb(1), t_abs) ** (i - 1)
            for i in range(1, len(coefficients)))
    return pad_up(E + L * arb(4) * U)


def i_seed_bound(c, t_ball, scheme, fused):
    if scheme == "split-clenshaw":
        return i_clenshaw_bound(c, t_ball, fused)
    return i_horner_bound(c, t_ball, fused)


def horner_ball(c, t):
    acc = arb(c[-1])
    for coefficient in reversed(c[:-1]):
        acc = acc * t + arb(coefficient)
    return acc


def i_rational_bound(p, q, dmin, t_ball, fused):
    numerator = horner_ball(p, t_ball)
    denominator = 1 + t_ball * horner_ball(q, t_ball)
    quotient = abs_up(numerator / denominator)
    e_n = i_horner_bound(p, t_ball, fused)
    e_d = i_horner_bound([1.0] + q, t_ball, fused)
    margin = arb(dmin.numerator) / arb(dmin.denominator)
    return pad_up((e_n + quotient * e_d) / (margin - e_d) + U * quotient)


def i_rq(form, a_abs, x_low):
    if form == "exact-division":
        return U * a_abs / x_low
    if form == "plain-reciprocal":
        return a_abs * (U / x_low) + U * a_abs * (1 + U) / x_low
    q0 = a_abs * (1 + U) / x_low
    c = a_abs * (2 * U)
    r_r = U / x_low
    r_c = U * c
    return ((c + r_c) * r_r + (1 + U) / x_low * r_c
            + U * (q0 + c * (1 + U) / x_low))


def i_ladder_all(nmax, x_ball, f_upper, form, fused, eta, e0_upper, d0):
    x_low = pad_down(arb(x_ball.lower()))
    out = [d0]
    d = d0
    for l in range(1, nmax + 1):
        alpha = arb(l) - arb(1) / 2
        f_abs = f_upper[l - 1] + d
        e_abs = e0_upper * (1 + eta)
        a_abs = alpha * f_abs + e_abs
        r_a = U * alpha * f_abs + U * a_abs
        d = ((alpha * d + eta * e0_upper + r_a) / x_low
             + i_rq(form, a_abs, x_low))
        out.append(pad_up(d))
    return out


# --- parsing helpers ------------------------------------------------------

parse_coeff = ra.parse_coeff
parse_ints = ra.parse_ints
parse_pieces = ra.parse_pieces


def main():
    text = (INCLUDE / "boys_coefficients.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_c = (INCLUDE / "boys_coefficients_d_coarse_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_m = (INCLUDE / "boys_coefficients_d_coarse_mono.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_nc = (INCLUDE / "boys_coefficients_d_narrow_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_nm = (INCLUDE / "boys_coefficients_d_narrow_mono.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_uc = (INCLUDE / "boys_coefficients_d_uniform_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_um = (INCLUDE / "boys_coefficients_d_uniform_mono.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_ur = (INCLUDE / "boys_coefficients_d_uniform_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_rs = (INCLUDE / "boys_coefficients_d_coarse_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_rn = (INCLUDE / "boys_coefficients_d_narrow_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    margins = json.loads((HERE.parent / "_rat_margin.json").read_text(
        encoding="utf-8"))

    kx0 = float(sb.parse_scalar(text, "kX0"))
    kflat = float(sb.parse_scalar(text, "kFlatHi"))
    xext = float(sb.parse_scalar(text, "kExtendedBX0"))
    thresholds = parse_coeff(text, "kTierThresholds")
    thr0 = float(thresholds[0])
    pieces = parse_pieces(text, "kPieces")
    starts = parse_ints(text, "kNarrowAPieceStart")
    npieces = parse_pieces(text, "kNarrowAPieces")
    c_ship = parse_coeff(text_c, "kCoeffs")
    m_ship = parse_coeff(text_m, "kMonoCoeffs")
    c_narrow = parse_coeff(text_nc, "kNarrowACoeffs")
    m_narrow = parse_coeff(text_nm, "kNarrowAMonoCoeffs")
    c_ext = parse_coeff(text, "kExtendedBcoeffs")
    m_ext = parse_coeff(text, "kMonoExtendedBcoeffs")
    extended_deg = int(re.search(r"kExtendedBDeg = (\d+);", text).group(1))
    c_a = parse_coeff(text_rs, "kRatACoeffs")
    o_a = parse_ints(text, "kRatAOffset")
    m_a = parse_ints(text, "kRatANumDeg")
    k_a = parse_ints(text, "kRatADenDeg")
    c_na = parse_coeff(text_rn, "kNarrowRatACoeffs")
    o_na = parse_ints(text, "kNarrowRatAOffset")
    m_na = parse_ints(text, "kNarrowRatANumDeg")
    k_na = parse_ints(text, "kNarrowRatADenDeg")
    dmin_a = [__import__("fractions").Fraction(e["num"], e["den"])
              for e in margins["A_shipped"]]
    dmin_na = [__import__("fractions").Fraction(e["num"], e["den"])
               for e in margins["A_narrow"]]
    b_ship = parse_coeff(text, "kBcoeffs")
    b_ship_mono = parse_coeff(text, "kMonoBcoeffs")
    b_deg = int(re.search(r"kBDeg = (\d+);", text).group(1))
    b_edges = parse_coeff(text, "kNarrowBEdges")
    b_narrow = parse_coeff(text, "kNarrowBcoeffs")
    b_narrow_mono = parse_coeff(text, "kNarrowBMonoCoeffs")
    b_narrow_deg = int(re.search(r"kNarrowBDeg = (\d+);", text).group(1))
    rb_num = parse_coeff(text, "kRatBnum")
    rb_den = parse_coeff(text, "kRatBden")
    rb_nd = int(re.search(r"kRatBnumDeg = (\d+);", text).group(1))
    rb_dd = int(re.search(r"kRatBdenDeg = (\d+);", text).group(1))
    rb_n_coeff = parse_coeff(text_rn, "kNarrowRatBCoeffs")
    rb_n_off = parse_ints(text, "kNarrowRatBOffset")
    rb_n_nd = parse_ints(text, "kNarrowRatBNumDeg")
    rb_n_dd = parse_ints(text, "kNarrowRatBDenDeg")
    rb_dmin = __import__("fractions").Fraction(
        margins["B_shipped"][0]["num"], margins["B_shipped"][0]["den"])
    rb_n_dmin = [__import__("fractions").Fraction(e["num"], e["den"])
                 for e in margins["B_narrow"]]
    flat_width = float(sb.parse_scalar(text, "kFlatWidth"))
    flat_deg = parse_ints(text, "kFlatDegs")[0]
    flat_offsets = parse_ints(text, "kFlatOffsets")
    flat_cheb = parse_coeff(text_uc, "kFlatCoeffs")
    flat_mono = parse_coeff(text_um, "kFlatMonoCoeffs")
    rat_offsets = parse_ints(text, "kFlatRatOffsets")
    rat_nd = parse_ints(text, "kFlatRatNumDeg")
    rat_dd = parse_ints(text, "kFlatRatDenDeg")
    rat_stored = parse_ints(text, "kFlatRatStored")
    rat_coeffs = parse_coeff(text_ur, "kFlatRatCoeffs")
    rat_dmin = {tuple(e["piece"]): __import__("fractions").Fraction(
        e["num"], e["den"]) for e in margins["U"]}

    fresh = []
    if FRESH.exists():
        with open(FRESH, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                fresh.append(float(row["x_nominal"]))

    boundary = set()
    boundary.update((kx0, xext, thr0, kflat))
    boundary.update(thresholds)
    for a, b, _, _ in pieces:
        boundary.update((a, b))
    for a, b, _, _ in npieces:
        boundary.update((a, b))
    boundary.update(b_edges)
    boundary.update(i * flat_width for i in range(1, 497))
    boundary.update(fresh)

    def cells_for(step):
        edges = set(k * step for k in range(1, int(XMAX / step) + 1))
        edges |= boundary
        # Include the closed right end so the last cell is [31 - step, 31].
        edges = sorted(x for x in edges if 0.0 < x <= XMAX)
        out = [(1e-6, edges[0])]
        out += list(zip(edges[:-1], edges[1:]))
        out += [(x, x) for x in fresh if 0.0 < x < XMAX]
        return out

    fine_cells = cells_for(0.001)
    coarse_cells = cells_for(0.01)
    print(f"fine cells: {len(fine_cells)}, coarse cells: {len(coarse_cells)} "
          f"over (0, {XMAX})")

    best = {}
    best_family = {}
    MAXN = 32

    def record(route, scheme, family, value, a, b, n):
        key = (route, scheme)
        row = best.get(key)
        if row is None or value > row["value"]:
            best[key] = {"value": float(value), "from": a, "to": b, "n": n,
                         "family": family}
        fkey = (route, scheme, family)
        frow = best_family.get(fkey)
        if frow is None or value > frow["value"]:
            best_family[fkey] = {"value": float(value), "from": a, "to": b,
                                 "n": n}

    limit = int(os.environ.get("OFFGRID_LIMIT", "0"))
    mode = os.environ.get("OFFGRID_MODE", "")
    done = 0
    for cells, fine in ((fine_cells, True), (coarse_cells, False)):
      if mode == "fine" and not fine:
          continue
      if mode == "coarse" and fine:
          continue
      for index, (a, b) in enumerate(cells):
        if limit and done >= limit:
            break
        done += 1
        if b <= 0.0 or a >= XMAX:
            continue
        x_ball = ball(a, b)
        f_upper = [pad_up(boys_interval(l, x_ball)) for l in range(MAXN + 1)]
        f0_lower = pad_down(boys_interval(0, x_ball))
        e0_upper = pad_up(arb(1) / 2 * (-arb(a)).exp())

        # Region A: direct per-order fits (both routes, by-order lane).
        if not fine and b <= kx0:
            for partition in ("shipped", "narrow"):
                for scheme in ("split-clenshaw", "monotone"):
                    for n in range(MAXN + 1):
                        if partition == "shipped":
                            p = pieces[2 * n]
                            if a >= p[1]:
                                p = pieces[2 * n + 1]
                            pa, pb, deg, off = p
                            c = (c_ship if scheme == "split-clenshaw"
                                 else m_ship)[off:off + deg + 1]
                        else:
                            p = None
                            for i in range(starts[n], starts[n + 1]):
                                aa, bb, dd, oo = npieces[i]
                                if aa <= a < bb:
                                    p = npieces[i]
                                    break
                            if p is None:
                                p = npieces[starts[n + 1] - 1]
                            pa, pb, deg, off = p
                            c = (c_narrow if scheme == "split-clenshaw"
                                 else m_narrow)[off:off + deg + 1]
                        t0 = 2.0 * (a - pa) / (pb - pa) - 1.0
                        t1 = 2.0 * (b - pa) / (pb - pa) - 1.0
                        t_ball = ball(t0, t1)
                        for fused in (True, False):
                            value = i_seed_bound(c, t_ball, scheme, fused) / f0_lower
                            record("chebyshev", scheme,
                                   f"direct/{partition}", value, a, b, n)
                            record("rational", scheme,
                                   f"direct/{partition}", value, a, b, n)

        # Tabulated downward band.
        if fine and b <= thr0:
            for partition in ("shipped", "narrow"):
                for scheme in ("split-clenshaw", "monotone"):
                    if partition == "shipped":
                        pa, pb, deg, off = pieces[2 * MAXN]
                        c0 = (c_ship if scheme == "split-clenshaw"
                              else m_ship)[off:off + deg + 1]
                    else:
                        pa, pb, deg, off = npieces[starts[MAXN + 1] - 1]
                        c0 = (c_narrow if scheme == "split-clenshaw"
                              else m_narrow)[off:off + deg + 1]
                    t0 = 2.0 * (a - pa) / (pb - pa) - 1.0
                    t1 = 2.0 * (b - pa) / (pb - pa) - 1.0
                    t_ball = ball(t0, t1)

                    def poly_ball(coefficients, t):
                        if scheme == "split-clenshaw":
                            b1 = arb(0)
                            b2 = arb(0)
                            for coefficient in reversed(coefficients[1:]):
                                b1, b2 = (2 * t * b1 - b2 + arb(coefficient), b1)
                            value = t * b1 - b2 + arb(coefficients[0])
                        else:
                            value = horner_ball(coefficients, t)
                        return abs_up(value)

                    q32 = poly_ball(c0, t_ball)
                    for fused in (True, False):
                        for form in ("exact-division", "plain-reciprocal",
                                     "refined-reciprocal"):
                            d32 = i_seed_bound(c0, t_ball, scheme, fused)
                            x_up = pad_up(arb(b))
                            q = {MAXN: q32}
                            d = {MAXN: d32}
                            for l in range(MAXN - 1, -1, -1):
                                denominator = arb(l) + arb(1) / 2
                                q[l] = (x_up * q[l + 1] + e0_upper) / denominator
                                numerator = x_up * q[l + 1] + e0_upper
                                step = ((x_up * d[l + 1] + ETA_ACC * e0_upper
                                         + U * abs(numerator)) / denominator)
                                if not fused:
                                    step += (U * (x_up * q[l + 1]
                                                  + x_up * d[l + 1])
                                             / denominator)
                                rho = (U if form != "plain-reciprocal"
                                       else U + U * (1 + U))
                                d[l] = step + rho * q[l]
                            for n in range(MAXN + 1):
                                record("chebyshev", scheme,
                                       f"downward/{partition}/{form}",
                                       d[n] / f0_lower, a, b, n)
                                record("rational", scheme,
                                       f"downward/{partition}/{form}",
                                       d[n] / f0_lower, a, b, n)

        # Extended seed and ladder.
        if fine and thr0 <= a and b <= kx0:
            for scheme, table in (("split-clenshaw", c_ext),
                                  ("monotone", m_ext)):
                t0 = 2.0 * (a - xext) / (kx0 - xext) - 1.0
                t1 = 2.0 * (b - xext) / (kx0 - xext) - 1.0
                t_ball = ball(t0, t1)
                for fused in (True, False):
                    d0 = i_seed_bound(table[:extended_deg + 1], t_ball,
                                      scheme, fused)
                    for form in ("exact-division", "plain-reciprocal",
                                 "refined-reciprocal"):
                        d = i_ladder_all(MAXN, x_ball, f_upper, form, fused,
                                         ETA_ACC, e0_upper, d0)
                        for n in range(MAXN + 1):
                            if a >= thresholds[n]:
                                record("chebyshev", scheme,
                                       f"extended-ladder/{form}",
                                       (d0 + d[n]) / f0_lower, a, b, n)

        # Rational served pairs.
        if not fine and thr0 <= a and b <= kx0:
            for partition in ("shipped", "narrow"):
                for n in range(MAXN + 1):
                    if a < thresholds[n]:
                        continue
                    if partition == "shipped":
                        idx = 2 * n + (1 if a >= pieces[2 * n][1] else 0)
                        pa, pb = pieces[idx][0], pieces[idx][1]
                        off, mm, kk = o_a[idx], m_a[idx], k_a[idx]
                        c = c_a
                        dm = dmin_a[idx]
                    else:
                        idx = starts[n]
                        while idx + 1 < starts[n + 1] and a >= npieces[idx][1]:
                            idx += 1
                        pa, pb = npieces[idx][0], npieces[idx][1]
                        off, mm, kk = o_na[idx], m_na[idx], k_na[idx]
                        c = c_na
                        dm = dmin_na[idx]
                    p = c[off:off + mm + 1]
                    q = c[off + mm + 1:off + mm + 1 + kk]
                    t0 = 2.0 * (a - pa) / (pb - pa) - 1.0
                    t1 = 2.0 * (b - pa) / (pb - pa) - 1.0
                    t_ball = ball(t0, t1)
                    for fused in (True, False):
                        value = i_rational_bound(p, q, dm, t_ball,
                                                 fused) / f0_lower
                        record("rational", "split-clenshaw",
                               f"pair/{partition}", value, a, b, n)
                        record("rational", "monotone",
                               f"pair/{partition}", value, a, b, n)

        # Region-B Chebyshev and rational seeds.
        if fine and kx0 <= a and b <= XMAX:
            for partition in ("shipped", "narrow"):
                if partition == "shipped":
                    pa, pb = kx0, kflat
                    seeds = (("cheb", b_ship[:b_deg + 1], "split-clenshaw"),
                             ("mono", b_ship_mono[:b_deg + 1], "monotone"))
                else:
                    idx = 0
                    while idx + 2 < len(b_edges) and a >= b_edges[idx + 1]:
                        idx += 1
                    pa, pb = float(b_edges[idx]), float(b_edges[idx + 1])
                    lo = idx * (b_narrow_deg + 1)
                    seeds = (("cheb",
                              b_narrow[lo:lo + b_narrow_deg + 1],
                              "split-clenshaw"),
                             ("mono",
                              b_narrow_mono[lo:lo + b_narrow_deg + 1],
                              "monotone"))
                t0 = 2.0 * (a - pa) / (pb - pa) - 1.0
                t1 = 2.0 * (b - pa) / (pb - pa) - 1.0
                t_ball = ball(t0, t1)
                for kind, c, scheme in seeds:
                    for fused in (True, False):
                        d0 = i_seed_bound(c, t_ball, scheme, fused)
                        for form in ("exact-division", "plain-reciprocal",
                                     "refined-reciprocal"):
                            d = i_ladder_all(MAXN, x_ball, f_upper, form,
                                             fused, ETA_ACC, e0_upper, d0)
                            for n in range(MAXN + 1):
                                record("chebyshev", scheme,
                                       f"regionB-seed/{partition}/{kind}/{form}",
                                       (d0 + d[n]) / f0_lower, a, b, n)
                if partition == "shipped":
                    p = rb_num[:rb_nd + 1]
                    q = rb_den[:rb_dd]
                    dm = rb_dmin
                else:
                    idx = 0
                    while idx + 2 < len(b_edges) and a >= b_edges[idx + 1]:
                        idx += 1
                    off = rb_n_off[idx]
                    mm, kk = rb_n_nd[idx], rb_n_dd[idx]
                    p = rb_n_coeff[off:off + mm + 1]
                    q = rb_n_coeff[off + mm + 1:off + mm + 1 + kk]
                    dm = rb_n_dmin[idx]
                for fused in (True, False):
                    d0 = i_rational_bound(p, q, dm, t_ball, fused)
                    for form in ("exact-division", "plain-reciprocal",
                                 "refined-reciprocal"):
                        d = i_ladder_all(MAXN, x_ball, f_upper, form, fused,
                                         ETA_ACC, e0_upper, d0)
                        for n in range(MAXN + 1):
                            for scheme in ("split-clenshaw", "monotone"):
                                record("rational", scheme,
                                       f"regionB-rat-seed/{partition}/{form}",
                                       (d0 + d[n]) / f0_lower, a, b, n)

        # Uniform grid members.
        if not fine and b <= kflat:
            u0 = a / flat_width
            u1 = b / flat_width
            iv = int(u0)
            if iv > 495:
                iv = 495
            t0 = 2.0 * (u0 - iv) - 1.0
            t1 = 2.0 * (u1 - iv) - 1.0
            t_ball = ball(t0, t1)
            base = flat_offsets[iv]
            for n in range(MAXN + 1):
                off = base + n * (flat_deg + 1)
                for scheme, table in (("split-clenshaw", flat_cheb),
                                      ("monotone", flat_mono)):
                    c = table[off:off + flat_deg + 1]
                    for fused in (True, False):
                        value = i_seed_bound(c, t_ball, scheme,
                                             fused) / f0_lower
                        record("chebyshev", scheme, "uniform", value, a, b, n)
                mm, kk = rat_nd[iv], rat_dd[iv]
                row = rat_coeffs[rat_offsets[iv] + n * rat_stored[iv]:
                                 rat_offsets[iv] + (n + 1) * rat_stored[iv]]
                p, q = row[:mm + 1], row[mm + 1:mm + 1 + kk]
                dm = rat_dmin[(iv, n)]
                for fused in (True, False):
                    value = i_rational_bound(p, q, dm, t_ball,
                                             fused) / f0_lower
                    record("rational", "split-clenshaw", "uniform-rat",
                           value, a, b, n)
                    record("rational", "monotone", "uniform-rat",
                           value, a, b, n)

        if index % 500 == 0:
            top = max(best.values(), key=lambda row: row["value"], default=None)
            print(f"  {index}/{len(cells)} x=[{a:.4f},{b:.4f}] "
                  f"max {top['value']:.3e} {top['family']}" if top else "",
                  flush=True)

    out = {
        "meta": {
            "what": "interval supremum of the state-recurrence rounding bound",
            "source": str(SOURCE),
            "source_revision": "482fd3388c276091834a6c12a642d9de2481c9f2",
            "domain": [0.0, XMAX],
            "orders": [0, MAXN],
            "cells": {"fine": len(fine_cells),
                      "coarse": len(coarse_cells)},
            "method": "arb interval evaluation on every cell between selection edges",
            "builds": "fused and separate, larger taken",
            "far_body": "excluded, common to every configuration",
            "environment": {"python_flint": __import__("flint").__version__},
        },
        "max": {
            f"{route}/{'split-clenshaw' if scheme == 'split-clenshaw' else 'horner'}": row
            for (route, scheme), row in best.items()
        },
        "families": {
            f"{route}/{scheme}/{family}": row
            for (route, scheme, family), row in best_family.items()
        },
    }
    target = HERE / "offgrid_rho.json"
    target.write_text(json.dumps(out, indent=1), encoding="utf-8")
    for key, row in sorted(out["max"].items(), key=lambda kv: -kv[1]["value"]):
        print(f"{key:34s} {row['value']:.6e} at [{row['from']:.6f},"
              f"{row['to']:.6f}] n={row['n']} {row['family']}")
    print("wrote", target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
