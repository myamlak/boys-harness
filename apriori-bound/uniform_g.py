"""Direct g validation for the uniform grid's Chebyshev member.

Delivered: one per-order fit read interval-major,
    u = x * kFlatPerUnit, iv = int(u), t = MulAdd(2, u - iv, -1),
    base = kFlatOffsets[iv] + order * (kFlatDeg + 1),
and Horner on the mono table or split-Clenshaw on the Chebyshev table.

Exact: the same stored coefficients at t_star = 2 (x*kFlatPerUnit - iv) - 1.
Bound: the seed state recurrence with the map term (4u, conservative; the
actual map is one final rounding).
"""
import csv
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


def main():
    root = sys.argv[1]
    cells = sys.argv[2]
    inc = os.path.join(root, "include", "boys")
    text = open(os.path.join(inc, "boys_coefficients.hpp"), encoding="utf-8", errors="replace").read()
    text_c = open(os.path.join(inc, "boys_coefficients_d_uniform_cheb.hpp"), encoding="utf-8", errors="replace").read()
    text_m = open(os.path.join(inc, "boys_coefficients_d_uniform_mono.hpp"), encoding="utf-8", errors="replace").read()

    kflat = sb.parse_scalar(text, "kFlatHi")
    width = sb.parse_scalar(text, "kFlatWidth")
    per_unit = 1.0 / width
    m_int = re.search(r"inline constexpr int kFlatIntervals = (\d+);", text)
    if not m_int:
        raise SystemExit("kFlatIntervals not found")
    n_int = int(m_int.group(1))
    deg = parse_ints(text, "kFlatDegs")[0]
    offsets = parse_ints(text, "kFlatOffsets")
    c_cheb = parse_coeff(text_c, "kFlatCoeffs")
    c_mono = parse_coeff(text_m, "kFlatMonoCoeffs")
    fused = "fused" in cells.lower() and "separate" not in cells.lower()

    rows = defaultdict(dict)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["pack"] != "arguments":
                continue
            if row["partition"] != "uniform" or row["route"] != "chebyshev":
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
        if iv > n_int - 1:
            iv = n_int - 1
        base = offsets[iv] + n * (deg + 1)
        c = (c_cheb if scheme == "split-clenshaw" else c_mono)[base:base + deg + 1]
        x = mp.mpf(xf)
        t_star = 2 * (x * mp.mpf(per_unit) - iv) - 1
        if fused:
            t_hat = math.fma(2.0, u - float(iv), -1.0)
        else:
            t_hat = 2.0 * (u - float(iv)) - 1.0
        if scheme == "split-clenshaw":
            Q = sb.exact_cheb(c, t_star)
            R = sb.clenshaw_bound(c, t_hat, 4 * U, fused)
        else:
            Q = sb.exact_mono(c, t_star)
            R = sb.horner_bound(c, t_hat, 4 * U, fused)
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

    print("build", "fused" if fused else "separate", "rows", len(rows),
          "deg %d intervals %d per_unit %.17g kFlatHi %.17g" % (deg, n_int, per_unit, kflat))
    for label in sorted(stats):
        st = stats[label]
        worst = st[1]
        print("%-13s %-20s %-8s n=%5d maxR/F0 %.3e at n=%d x=%.5f g=%.3e R=%.3e "
              "minR/g %.3f under %d zero %d"
              % (label[0], label[1], label[2], st[2], float(st[0]), worst[0], worst[1],
                 worst[2], worst[3], float(st[3]), st[4], st[5]))


if __name__ == "__main__":
    main()
