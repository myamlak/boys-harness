"""Direct g validation for the uniform grid's rational member at boys v5.0.0.

Delivered: one numerator/denominator pair per interval and order, located by
FlatLocate, evaluated by Horner and one division.  Exact: the same stored
pair at the exact mapped argument.  Bound: Horner state bounds on N and D,
the certified denominator margin, the quotient bound.
"""
import csv
import json
import lzma
import math
import os
import re
import sys
from collections import defaultdict

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import seed_bound as sb

mp.mp.dps = 60
U = mp.mpf(2) ** -53


def parse_coeff(text, name):
    m = re.search(
        r"inline constexpr (?:auto|std::array<double,\s*\d+>)\s+%s\s*=\s*"
        r"std::to_array<double>\(\s*\{(.*?)\}\s*\);" % re.escape(name),
        text, re.S)
    if not m:
        raise SystemExit("coefficient array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(1))
    return [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:e[-+]?\d+)?", body)]


def parse_ints(text, name):
    m = re.search(r"inline constexpr auto %s = std::to_array<int>\(\s*\{(.*?)\}\s*\);" % re.escape(name),
                  text, re.S)
    if not m:
        raise SystemExit("int array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(1))
    return [int(x) for x in re.findall(r"[-+]?\d+", body)]


def int_scalar(text, name):
    m = re.search(r"inline constexpr int %s = (\d+);" % re.escape(name), text)
    if not m:
        raise SystemExit("int scalar not found: " + name)
    return int(m.group(1))


def horner_exact(c, t):
    acc = mp.mpf(c[-1])
    for a in reversed(c[:-1]):
        acc = acc * t + mp.mpf(a)
    return acc


def main():
    root = sys.argv[1]
    cells = sys.argv[2]
    inc = os.path.join(root, "include", "boys")
    text = open(os.path.join(inc, "boys_coefficients.hpp"), encoding="utf-8", errors="replace").read()
    text_r = open(os.path.join(inc, "boys_coefficients_d_uniform_rat.hpp"), encoding="utf-8", errors="replace").read()

    kflat = sb.parse_scalar(text, "kFlatHi")
    width = sb.parse_scalar(text, "kFlatWidth")
    per_unit = 1.0 / width
    n_iv = int_scalar(text, "kFlatRatIntervals")
    n_ord = 33
    num_deg = parse_ints(text, "kFlatRatNumDeg")
    den_deg = parse_ints(text, "kFlatRatDenDeg")
    stored = parse_ints(text, "kFlatRatStored")
    offsets = parse_ints(text, "kFlatRatOffsets")
    coeffs = parse_coeff(text_r, "kFlatRatCoeffs")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "_rat_margin.json"),
              encoding="utf-8") as fh:
        margins = json.load(fh)
    dmin = {}
    for e in margins["U"]:
        if e["num"] is not None:
            dmin[tuple(e["piece"])] = mp.mpf(e["num"]) / e["den"]

    fused = "fused" in cells.lower() and "separate" not in cells.lower()
    rows = defaultdict(dict)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["pack"] != "arguments":
                continue
            if row["partition"] != "uniform" or row["route"] != "rational-minimax":
                continue
            x = float(row["x"])
            if not (0.0 < x < kflat):
                continue
            key = (int(row["n"]), x, row["scheme"], row["form"], row["exp"])
            rows[key] = float(row["value"])

    stats = defaultdict(lambda: [mp.mpf(0), None, 0, mp.mpf("inf"), 0, 0])
    for (n, xf, scheme, form, exp), value in rows.items():
        u = xf * per_unit
        iv = int(u)
        if iv > n_iv - 1:
            iv = n_iv - 1
        base = offsets[iv] + n * stored[iv]
        m, k = num_deg[iv], den_deg[iv]
        c = coeffs[base:base + stored[iv]]
        p = c[:m + 1]
        q = c[m + 1:]
        x = mp.mpf(xf)
        t_star = 2 * (x * mp.mpf(per_unit) - iv) - 1
        if fused:
            t_hat = math.fma(2.0, u - float(iv), -1.0)
        else:
            t_hat = 2.0 * (u - float(iv)) - 1.0
        N = horner_exact(p, t_star)
        D = 1 + t_star * horner_exact(q, t_star)
        Q = N / D
        E_N = sb.horner_bound(p, t_hat, 4 * U, fused)
        E_D = sb.horner_bound([1.0] + q, t_hat, 4 * U, fused)
        dm = dmin[(iv, n)]
        if not (E_D < dm):
            print("MARGIN FAIL", iv, n, float(E_D), float(dm))
        R = (E_N + abs(Q) * E_D) / (dm - E_D) + U * abs(Q)
        g = abs(mp.mpf(value) - Q)
        F0 = mp.mpf("0.5") * mp.sqrt(mp.pi / x)
        rel = R / F0
        label = (scheme, form, exp)
        st = stats[label]
        if rel > st[0]:
            st[0] = rel
            st[1] = (n, xf, float(g), float(R))
        if g > 0:
            st[2] += 1
            ratio = float(R / g)
            if ratio < st[3]:
                st[3] = ratio
        if g > R:
            st[4] += 1
        if g == 0:
            st[5] += 1

    print("build", "fused" if fused else "separate", "rows", len(rows))
    for label in sorted(stats):
        st = stats[label]
        worst = st[1]
        print("%-13s %-20s %-8s n=%5d maxR/F0 %.3e at n=%d x=%.5f g=%.3e R=%.3e "
              "minR/g %.3f under %d zero %d"
              % (label[0], label[1], label[2], st[2], float(st[0]), worst[0],
                 worst[1], worst[2], worst[3], float(st[3]), st[4], st[5]))


if __name__ == "__main__":
    main()
