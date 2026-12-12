#!/usr/bin/env python3
"""Measure the stored-formula fit errors visible in the archive.

For every fp64 row with pack = arguments, evaluate the exact stored formula
the configuration reads (coefficients as stored binary64 values, recurrences
in mpmath at 60 digits) and compare it with the true Boys function.  The
output is the largest |P - F_n| / F0(x) per family, the quantity the a priori
bounds of fit_bounds.py bound.  It also reports the largest
|P_by-order - P_by-argument| / F0 in region A, per route, the measured
fit-level difference the certified bounds must cover.

Usage: python -I measure_fit_errors.py <cells.csv.xz>
"""

from __future__ import annotations

import csv
import lzma
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import region_a_g as ra           # noqa: E402
import full_g as fg               # noqa: E402
import seed_bound as sb           # noqa: E402

# 160 digits: the upward recurrence from F_0 loses about 32.5 decimal digits
# at x = 0.1, n = 32, so 60 digits is not enough for the small-x rows.
mp.mp.dps = 160
SOURCE = Path(os.environ.get("BOYS_SOURCE", r"C:/Users/myaml/dev/_boys-v500"))
INCLUDE = SOURCE / "include" / "boys"


def parse_coeff(text, name):
    return ra.parse_coeff(text, name)


def horner(c, t):
    acc = mp.mpf(c[-1])
    for a in reversed(c[:-1]):
        acc = acc * t + mp.mpf(a)
    return acc


def main():
    cells = sys.argv[1]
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
    text_rs = (INCLUDE / "boys_coefficients_d_coarse_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_rn = (INCLUDE / "boys_coefficients_d_narrow_rat.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_uc = (INCLUDE / "boys_coefficients_d_uniform_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_um = (INCLUDE / "boys_coefficients_d_uniform_mono.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_ur = (INCLUDE / "boys_coefficients_d_uniform_rat.hpp").read_text(
        encoding="utf-8", errors="replace")

    kx0 = float(sb.parse_scalar(text, "kX0"))
    kflat = float(sb.parse_scalar(text, "kFlatHi"))
    xext = float(sb.parse_scalar(text, "kExtendedBX0"))
    thresholds = parse_coeff(text, "kTierThresholds")
    thr0 = float(thresholds[0])
    pieces = ra.parse_pieces(text, "kPieces")
    starts = ra.parse_ints(text, "kNarrowAPieceStart")
    npieces = ra.parse_pieces(text, "kNarrowAPieces")
    c_ship = parse_coeff(text_c, "kCoeffs")
    m_ship = parse_coeff(text_m, "kMonoCoeffs")
    c_narrow = parse_coeff(text_nc, "kNarrowACoeffs")
    m_narrow = parse_coeff(text_nm, "kNarrowAMonoCoeffs")
    c_ext = parse_coeff(text, "kExtendedBcoeffs")
    m_ext = parse_coeff(text, "kMonoExtendedBcoeffs")
    extended_deg = int(re.search(r"kExtendedBDeg = (\d+);", text).group(1))

    c_a = parse_coeff(text_rs, "kRatACoeffs")
    o_a = ra.parse_ints(text, "kRatAOffset")
    m_a = ra.parse_ints(text, "kRatANumDeg")
    k_a = ra.parse_ints(text, "kRatADenDeg")
    c_na = parse_coeff(text_rn, "kNarrowRatACoeffs")
    o_na = ra.parse_ints(text, "kNarrowRatAOffset")
    m_na = ra.parse_ints(text, "kNarrowRatANumDeg")
    k_na = ra.parse_ints(text, "kNarrowRatADenDeg")

    b_ship = sb.parse_array(text, "kBcoeffs")
    b_ship_mono = sb.parse_array(text, "kMonoBcoeffs")
    b_deg = int(re.search(r"kBDeg = (\d+);", text).group(1))
    b_edges = sb.parse_array(text, "kNarrowBEdges")
    b_narrow = sb.parse_array(text, "kNarrowBcoeffs")
    b_narrow_mono = sb.parse_array(text, "kNarrowBMonoCoeffs")
    b_narrow_deg = int(re.search(r"kNarrowBDeg = (\d+);", text).group(1))
    rb_num = sb.parse_array(text, "kRatBnum")
    rb_den = sb.parse_array(text, "kRatBden")
    rb_nd = int(re.search(r"kRatBnumDeg = (\d+);", text).group(1))
    rb_dd = int(re.search(r"kRatBdenDeg = (\d+);", text).group(1))
    rb_n_coeff = parse_coeff(text_rn, "kNarrowRatBCoeffs")
    rb_n_off = ra.parse_ints(text, "kNarrowRatBOffset")
    rb_n_nd = ra.parse_ints(text, "kNarrowRatBNumDeg")
    rb_n_dd = ra.parse_ints(text, "kNarrowRatBDenDeg")

    flat_width = float(sb.parse_scalar(text, "kFlatWidth"))
    per_unit = 1.0 / flat_width
    flat_deg = ra.parse_ints(text, "kFlatDegs")[0]
    flat_offsets = ra.parse_ints(text, "kFlatOffsets")
    flat_cheb = parse_coeff(text_uc, "kFlatCoeffs")
    flat_mono = parse_coeff(text_um, "kFlatMonoCoeffs")
    rat_offsets = ra.parse_ints(text, "kFlatRatOffsets")
    rat_nd = ra.parse_ints(text, "kFlatRatNumDeg")
    rat_dd = ra.parse_ints(text, "kFlatRatDenDeg")
    rat_stored = ra.parse_ints(text, "kFlatRatStored")
    rat_coeffs = parse_coeff(text_ur, "kFlatRatCoeffs")

    def piece(partition, n, x):
        if partition == "shipped":
            p = pieces[2 * n]
            if x >= p[1]:
                p = pieces[2 * n + 1]
            return p
        for i in range(starts[n], starts[n + 1]):
            a, b, d, o = npieces[i]
            if a <= x < b:
                return npieces[i]
        return npieces[starts[n + 1] - 1]

    def direct(partition, n, x, scheme):
        a, b, deg, off = piece(partition, n, x)
        c = (c_ship if partition == "shipped" else c_narrow)
        cm = (m_ship if partition == "shipped" else m_narrow)
        coefficients = (c if scheme == "split-clenshaw" else cm)[
            off:off + deg + 1]
        t = 2 * (mp.mpf(x) - mp.mpf(a)) / mp.mpf(b - a) - 1
        q = (sb.exact_cheb(coefficients, t)
             if scheme == "split-clenshaw" else sb.exact_mono(coefficients, t))
        return q

    def extended(n, x, scheme):
        t = 2 * (mp.mpf(x) - mp.mpf(xext)) / mp.mpf(kx0 - xext) - 1
        coefficients = (c_ext if scheme == "split-clenshaw" else m_ext)[
            :extended_deg + 1]
        q = (sb.exact_cheb(coefficients, t)
             if scheme == "split-clenshaw" else sb.exact_mono(coefficients, t))
        e = mp.mpf("0.5") * mp.e ** (-mp.mpf(x))
        for l in range(1, n + 1):
            q = ((mp.mpf(l) - mp.mpf("0.5")) * q - e) / mp.mpf(x)
        return q

    def rational_pair(partition, n, x):
        if partition == "shipped":
            idx = 2 * n
            if x >= pieces[idx][1]:
                idx = 2 * n + 1
            a, b = pieces[idx][0], pieces[idx][1]
            off, mm, kk = o_a[idx], m_a[idx], k_a[idx]
            c = c_a
        else:
            idx = starts[n]
            while idx + 1 < starts[n + 1] and x >= npieces[idx][1]:
                idx += 1
            a, b = npieces[idx][0], npieces[idx][1]
            off, mm, kk = o_na[idx], m_na[idx], k_na[idx]
            c = c_na
        t = 2 * (mp.mpf(x) - mp.mpf(a)) / mp.mpf(b - a) - 1
        p = c[off:off + mm + 1]
        q = c[off + mm + 1:off + mm + 1 + kk]
        return horner(p, t) / (1 + t * horner(q, t))

    def region_b(partition, x, scheme_route):
        if scheme_route == "rational":
            if partition == "shipped":
                a, b = kx0, kflat
                p, q = rb_num[:rb_nd + 1], rb_den[:rb_dd]
            else:
                idx = 0
                while idx + 2 < len(b_edges) and x >= b_edges[idx + 1]:
                    idx += 1
                a, b = b_edges[idx], b_edges[idx + 1]
                off, mm, kk = rb_n_off[idx], rb_n_nd[idx], rb_n_dd[idx]
                p = rb_n_coeff[off:off + mm + 1]
                q = rb_n_coeff[off + mm + 1:off + mm + 1 + kk]
            t = 2 * (mp.mpf(x) - mp.mpf(a)) / mp.mpf(b - a) - 1
            return horner(p, t) / (1 + t * horner(q, t))
        if partition == "shipped":
            a, b = kx0, kflat
            coefficients = (b_ship if scheme_route == "cheb"
                            else b_ship_mono)[:b_deg + 1]
        else:
            idx = 0
            while idx + 2 < len(b_edges) and x >= b_edges[idx + 1]:
                idx += 1
            a, b = b_edges[idx], b_edges[idx + 1]
            off = idx * (b_narrow_deg + 1)
            coefficients = (b_narrow if scheme_route == "cheb"
                            else b_narrow_mono)[off:off + b_narrow_deg + 1]
        t = 2 * (mp.mpf(x) - mp.mpf(a)) / mp.mpf(b - a) - 1
        if scheme_route == "cheb":
            return sb.exact_cheb(coefficients, t)
        return sb.exact_mono(coefficients, t)

    def uniform(n, x, scheme_route):
        u = x * per_unit
        iv = int(u)
        if iv > len(rat_offsets) - 1:
            iv = len(rat_offsets) - 1
        t = 2 * (mp.mpf(x) * mp.mpf(per_unit) - iv) - 1
        if scheme_route == "rational":
            base = rat_offsets[iv]
            mm, kk = rat_nd[iv], rat_dd[iv]
            row = rat_coeffs[base:base + mm + 1 + kk]
            return horner(row[:mm + 1], t) / (1 + t * horner(row[mm + 1:], t))
        base = flat_offsets[iv] + n * (flat_deg + 1)
        coefficients = (flat_cheb if scheme_route == "cheb"
                        else flat_mono)[base:base + flat_deg + 1]
        return (sb.exact_cheb(coefficients, t)
                if scheme_route == "cheb" else sb.exact_mono(coefficients, t))

    worst = {}
    packing = defaultdict(dict)
    values = defaultdict(dict)
    f0s = {}
    with lzma.open(cells, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["precision"] != "fp64":
                continue
            x = float(row["x"])
            n = int(row["n"])
            key = (n, row["x_nominal"], row["partition"], row["scheme"],
                   row["form"], row["exp"], row["route"])
            values[key][row["pack"]] = float(row["value"])
            if row["n"] == "0" and row["pack"] == "arguments":
                f0s[key] = float(row["f0"])
            if row["pack"] != "arguments":
                continue
            if not (0.0 < x < kflat):
                continue
            route = row["route"]
            partition = row["partition"]
            scheme = row["scheme"]
            family = None
            if partition == "uniform":
                kind = "rat" if route == "rational-minimax" else (
                    "cheb" if scheme == "split-clenshaw" else "mono")
                q = uniform(n, x, kind)
                family = "uniform/" + kind
            elif x < kx0:
                if route == "rational-minimax" and x >= thr0 and x >= thresholds[n]:
                    q = rational_pair(partition, n, x)
                    family = "rational-pair/" + partition
                elif route == "chebyshev" and x >= thr0 and x >= thresholds[n]:
                    q = extended(n, x, scheme)
                    family = "extended-ladder/" + scheme
                else:
                    q = direct(partition, n, x, scheme)
                    family = "direct/" + partition + "/" + scheme
            else:
                if route == "rational-minimax":
                    q = region_b(partition, x, "rational")
                    family = "regionB-rat/" + partition
                else:
                    kind = "cheb" if scheme == "split-clenshaw" else "mono"
                    q = region_b(partition, x, kind)
                    family = "regionB-" + kind + "/" + partition
                e = mp.mpf("0.5") * mp.e ** (-mp.mpf(x))
                for l in range(1, n + 1):
                    q = ((mp.mpf(l) - mp.mpf("0.5")) * q - e) / mp.mpf(x)
            f = fg.sb_boys(n, mp.mpf(x))
            error = abs(q - f[n]) / f[0]
            entry = worst.get(family)
            if entry is None or error > entry["error"]:
                worst[family] = {"error": float(error), "n": n, "x": x,
                                 "partition": partition, "scheme": scheme}

    for key, pair in values.items():
        if "orders" not in pair or "arguments" not in pair:
            continue
        n, x_nom, partition, scheme, form, exp, route = key
        x = float(x_nom)
        if not (0.0 < x < kx0):
            continue
        f0 = f0s.get(key)
        if not f0:
            continue
        difference = abs(pair["orders"] - pair["arguments"]) / f0
        entry = packing.get(route)
        if entry is None or difference > entry["difference"]:
            packing[route] = {"difference": float(difference), "n": n,
                              "x_nominal": x_nom, "partition": partition,
                              "scheme": scheme, "form": form, "exp": exp}

    print("measured stored-formula fit errors, fp64, pack=arguments")
    for family in sorted(worst):
        entry = worst[family]
        print("%-28s %.4e at n=%d x=%.6g %s %s"
              % (family, entry["error"], entry["n"], entry["x"],
                 entry["partition"], entry["scheme"]))
    print("largest region-A packing difference per route")
    for route in sorted(packing):
        entry = packing[route]
        print("%-18s %.4e at n=%d x=%s %s %s"
              % (route, entry["difference"], entry["n"], entry["x_nominal"],
                 entry["partition"], entry["scheme"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
