"""Direct g validation for the default far region: the asymptotic series.

Delivered, orders 0..4: the low recurrence f_0 = C r, f_m = f_{m-1} c_m with
c_1 = h, c_{m+1} = c_m + 2h. Orders above 4: the walk
out_l = (w[q] * A[l]) * p, q = l mod 4, p = h4^(floor(l/4)).

Exact: Q = C r A[l] h^l, with C = kBoysHalfSqrtPi, A the stored double
factorial, r = 1/sqrt(x), h = 1/(2x).

Bound: a forward relative bound on r, h, h2, h4, the low states and the walk
registers. Every term is positive, so a relative bound is an absolute bound;
the far terms at the measured x are far from underflow.
"""
import csv
import lzma
import os
import re
import sys
from collections import defaultdict

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import full_g as fg
import seed_bound as sb

mp.mp.dps = 60
U = mp.mpf(2) ** -53


def parse_array_generic(text, name):
    m = re.search(r"%s\s*(\[[^\]]*\])?\s*=\s*\{(.*?)\};" % re.escape(name), text, re.S)
    if not m:
        raise SystemExit("array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(2))
    return [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:e[-+]?\d+)?", body)]


def main():
    root = sys.argv[1]
    cells = sys.argv[2]
    inc = os.path.join(root, "include", "boys")
    text = open(os.path.join(inc, "boys_coefficients.hpp"), encoding="utf-8", errors="replace").read()
    text_i = open(os.path.join(inc, "boys_impl.hpp"), encoding="utf-8", errors="replace").read()

    kflat = sb.parse_scalar(text, "kFlatHi")
    m_const = re.search(r"constexpr double kBoysHalfSqrtPi = ([^;]+);", text_i)
    if not m_const:
        raise SystemExit("kBoysHalfSqrtPi not found")
    cst = mp.mpf(float(m_const.group(1)))
    A = parse_array_generic(text_i, "kDoubleFactorial")
    fused = "fused" in cells.lower() and "separate" not in cells.lower()

    # Forward relative constants: r = 1/sqrt(x); h = 0.5 r^2; h2 = h h; h4 = h2 h2.
    u = U
    dr = 2 * u
    dh = 2 * dr + u
    dh2 = 2 * dh + u
    dh4 = 2 * dh2 + u
    dc = {1: dh}
    for m in range(2, 5):
        dc[m] = ((2 * m - 3) * dc[m - 1] + 2 * dh + u * (2 * m - 1)) / (2 * m - 1)
    df = {0: dr + u}
    for m in range(1, 5):
        df[m] = df[m - 1] + dc[m] + u
    dw = {0: dr + u, 1: dr + dh + 2 * u, 2: dr + dh2 + 2 * u,
          3: dr + dh2 + dh + 3 * u}

    rows = defaultdict(dict)
    values = defaultdict(set)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64":
                continue
            x = float(row["x"])
            if x < kflat:
                continue
            n = int(row["n"])
            key = (n, x)
            rows[key][(row["pack"], row["route"], row["scheme"], row["partition"],
                       row["form"], row["exp"])] = float(row["value"])
            values[key].add(row["value"])

    stats = defaultdict(lambda: [mp.mpf(0), None, 0, mp.mpf("inf"), 0])
    for (n, xf), cellsd in rows.items():
        x = mp.mpf(xf)
        r = 1 / mp.sqrt(x)
        h = 1 / (2 * x)
        Q = cst * r * mp.mpf(A[n]) * h ** n
        for (pack, route, scheme, partition, form, exp), value in cellsd.items():
            if n <= 4:
                rel = df[n]
            else:
                j = n // 4
                dp = j * dh4 + (j - 1) * u if j >= 1 else mp.mpf(0)
                rel = dw[n % 4] + dp + 2 * u
            R = abs(Q) * rel
            g = abs(mp.mpf(value) - Q)
            F0 = fg.sb_boys(0, x)[0]
            relF = R / F0
            st = stats[pack]
            if relF > st[0]:
                st[0] = relF
                st[1] = (n, xf, float(g), float(R))
            if g > 0:
                st[2] += 1
                ratio = float(R / g)
                if ratio < st[3]:
                    st[3] = ratio
            if g > R:
                st[4] += 1

    print("build", "fused" if fused else "separate", "rows", len(rows), "kFlatHi", kflat)
    multi = [(k, len(v)) for k, v in values.items() if len(v) > 1]
    print("points", len(values), "with more than one delivered value", len(multi))
    for (n, xf), count in multi[:5]:
        print("  distinct", count, "at n", n, "x", xf)
    for pack in sorted(stats):
        st = stats[pack]
        worst = st[1]
        print("%-9s n=%5d maxR/F0 %.3e at n=%d x=%.5f g=%.3e R=%.3e minR/g %.3f under %d"
              % (pack, st[2], float(st[0]), worst[0], worst[1], worst[2], worst[3],
                 float(st[3]), st[4]))


if __name__ == "__main__":
    main()
