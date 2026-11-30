"""Answer-3 state-recurrence seed bound against the deposited cube.

At order 0 in region B the delivered value is the seed.  This script evaluates
the exact-real stored formula in mpmath, forms g = delivered - Q, and compares
|g| with the absolute state-recurrence bound of answer 3 (Section 3), including
the map term.  It covers the shipped (degree 24) and narrow (degree 10 per
piece) Chebyshev seeds, in both summation schemes and both builds.
"""
import csv
import lzma
import math
import re
import sys
from collections import defaultdict

import mpmath as mp

mp.mp.dps = 60
U = mp.mpf(2) ** -53
Uf = 2.0 ** -53


def parse_array(text, name):
    m = re.search(r"inline constexpr auto %s = std::to_array<double>\(\s*\{(.*?)\}\s*\);" % name,
                  text, re.S)
    if not m:
        raise SystemExit("array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(1))
    return [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:e[-+]?\d+)?", body)]


def parse_scalar(text, name):
    m = re.search(r"inline constexpr double %s = ([^;]+);" % name, text)
    if not m:
        raise SystemExit("scalar not found: " + name)
    return float(m.group(1))


def r_abs(z):
    return U * abs(z)


def cheb_list_bound(a, v_hat, dv, w_hat, dw, fused):
    """Answer-3 state recurrence for one even/odd coefficient list."""
    m = len(a) - 1
    M = [mp.mpf(0)] * (m + 2)
    for k in range(m, -1, -1):
        M[k] = sum(abs(a[j]) * (j - k + 1) for j in range(k, m + 1))
    E = [mp.mpf(0)] * (m + 2)
    B = [mp.mpf(0)] * (m + 2)
    B[m] = abs(a[m])
    for k in range(m - 1, -1, -1):
        R_s = U * (abs(a[k]) + B[k + 2])
        S = abs(a[k]) + B[k + 2] + R_s
        if fused:
            R_ma = U * (abs(w_hat) * B[k + 1] + S)
        else:
            R_m = U * (abs(w_hat) * B[k + 1])
            P = (1 + U) * abs(w_hat) * B[k + 1]
            R_a = U * (P + S)
            R_ma = R_m + R_a
        E[k] = abs(w_hat) * E[k + 1] + E[k + 2] + dw * M[k + 1] + R_s + R_ma
        B[k] = abs(w_hat) * B[k + 1] + B[k + 2] + abs(a[k]) + R_s + R_ma
    return E, B, M


def clenshaw_bound(c, t_hat, dt_bound, fused):
    c = [mp.mpf(x) for x in c]
    d = len(c) - 1
    m = d // 2
    mo = (d + 1) // 2
    t = mp.mpf(t_hat)

    t2 = mp.mpf(float(t_hat * t_hat))          # RN(t*t)
    R_t2 = U * abs(mp.mpf(t_hat) ** 2)
    v = mp.mpf(float(2.0 * (t_hat * t_hat) - 1.0))  # 2*t2 exact, one rounded subtract
    R_v = U * abs(v)
    dv = 2 * R_t2 + R_v
    w = 2 * v                                   # exact
    dw = 2 * dv

    even_c = [c[2 * j] for j in range(m + 1)]
    odd_c = [c[2 * j + 1] for j in range(mo)]

    Ee_l, Be_l, Me = cheb_list_bound(even_c, v, dv, w, dw, fused)
    Eo_l, Bo_l, Mo = cheb_list_bound(odd_c, v, dv, w, dw, fused)

    # even final: even = MulAdd(v, b1, Sub(c0, b2))
    Rs_e = U * (abs(even_c[0]) + Be_l[2])
    S_e = abs(even_c[0]) + Be_l[2] + Rs_e
    if fused:
        Rma_e = U * (abs(v) * Be_l[1] + S_e)
    else:
        Rm_e = U * (abs(v) * Be_l[1])
        P_e = (1 + U) * abs(v) * Be_l[1]
        Ra_e = U * (P_e + S_e)
        Rma_e = Rm_e + Ra_e
    E_e = abs(v) * Ee_l[1] + dv * Me[1] + Ee_l[2] + Rs_e + Rma_e
    B_e = abs(v) * Be_l[1] + abs(even_c[0]) + Be_l[2] + Rs_e + Rma_e

    # odd final: odd = MulAdd(Sub(twoV,1), o1, Sub(c1, o2))
    wm1 = mp.mpf(float(2.0 * v - 1.0))
    d_wm1 = dw + U * abs(wm1)
    Rs_o = U * (abs(odd_c[0]) + Bo_l[2])
    S_o = abs(odd_c[0]) + Bo_l[2] + Rs_o
    if fused:
        Rma_o = U * (abs(wm1) * Bo_l[1] + S_o)
    else:
        Rm_o = U * (abs(wm1) * Bo_l[1])
        P_o = (1 + U) * abs(wm1) * Bo_l[1]
        Ra_o = U * (P_o + S_o)
        Rma_o = Rm_o + Ra_o
    E_o = abs(wm1) * Eo_l[1] + d_wm1 * Mo[1] + Eo_l[2] + Rs_o + Rma_o
    B_o = abs(wm1) * Bo_l[1] + abs(odd_c[0]) + Bo_l[2] + Rs_o + Rma_o

    if fused:
        R_final = U * (abs(t) * B_o + B_e)
    else:
        R_final = U * (abs(t) * B_o) + U * ((1 + U) * abs(t) * B_o + B_e)
    E_out = abs(t) * E_o + E_e + R_final

    Lc = sum(mp.mpf(i) ** 2 * abs(c[i]) for i in range(1, d + 1))
    return E_out + Lc * dt_bound


def horner_bound(c, t_hat, dt_bound, fused):
    c = [mp.mpf(x) for x in c]
    d = len(c) - 1
    t = mp.mpf(t_hat)
    B = abs(c[d])
    E = mp.mpf(0)
    for i in range(d - 1, -1, -1):
        if fused:
            Z = abs(t) * B + abs(c[i])
            E = abs(t) * E + U * Z
            B = Z + U * Z
        else:
            Rm = U * (abs(t) * B)
            P = (1 + U) * abs(t) * B
            Ra = U * (P + abs(c[i]))
            E = abs(t) * E + Rm + Ra
            B = P + abs(c[i]) + Ra
    L = sum(mp.mpf(i) * abs(c[i]) * max(mp.mpf(1), abs(t)) ** (i - 1)
            for i in range(1, d + 1))
    return E + L * dt_bound


def exact_cheb(c, t):
    c = [mp.mpf(x) for x in c]
    t = mp.mpf(t)
    # Clenshaw in high precision
    b1 = mp.mpf(0)
    b2 = mp.mpf(0)
    for k in range(len(c) - 1, 0, -1):
        b0 = 2 * t * b1 - b2 + c[k]
        b2 = b1
        b1 = b0
    return t * b1 - b2 + c[0]


def exact_mono(c, t):
    t = mp.mpf(t)
    acc = mp.mpf(c[-1])
    for k in range(len(c) - 2, -1, -1):
        acc = acc * t + mp.mpf(c[k])
    return acc


def main():
    cells, header = sys.argv[1], sys.argv[2]
    text = open(header, "r", encoding="utf-8", errors="replace").read()
    kx0 = parse_scalar(text, "kX0")
    kx1 = parse_scalar(text, "kX1")
    kflat = parse_scalar(text, "kFlatHi")
    edges = parse_array(text, "kNarrowBEdges")
    tables = {
        "shipped": (parse_array(text, "kBcoeffs"), parse_array(text, "kMonoBcoeffs")),
        "narrow": (parse_array(text, "kNarrowBcoeffs"), parse_array(text, "kNarrowBMonoCoeffs")),
    }
    print("kX0 %.17g kX1 %.17g kFlatHi %.17g" % (kx0, kx1, kflat))

    rows = defaultdict(dict)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["route"] != "chebyshev":
                continue
            if row["pack"] != "arguments" or row["form"] != "exact-division":
                continue
            if row["exp"] != "accurate" or int(row["n"]) != 0:
                continue
            if row["partition"] not in ("shipped", "narrow"):
                continue
            if row["scheme"] not in ("horner", "split-clenshaw"):
                continue
            x = float(row["x"])
            if not (kx0 <= x < kflat):
                continue
            rows[(row["partition"], row["scheme"], x)] = float(row["value"])

    fused_build = "fused" in cells.lower() and "separate" not in cells.lower()
    for partition in ("shipped", "narrow"):
        for scheme in ("horner", "split-clenshaw"):
            for fused in (fused_build,):
                pts = [(x, v) for (p, s, x), v in rows.items()
                       if p == partition and s == scheme and math.isfinite(v)]
                if not pts:
                    continue
                ratios = []
                worst = None
                for x, value in sorted(pts):
                    if partition == "shipped":
                        a, b = kx0, kflat
                        c_cheb, c_mono = tables[partition]
                        c = c_cheb if scheme == "split-clenshaw" else c_mono
                    else:
                        idx = 0
                        while not (edges[idx] <= x < edges[idx + 1]):
                            idx += 1
                        a, b = edges[idx], edges[idx + 1]
                        off = idx * 11
                        c_all = tables[partition][0 if scheme == "split-clenshaw" else 1]
                        c = c_all[off:off + 11]
                    w = float(b - a)
                    t_hat = 2.0 * (x - a) / w - 1.0
                    t_star = 2 * (mp.mpf(x) - mp.mpf(a)) / mp.mpf(w) - 1
                    dt_meas = abs(mp.mpf(t_hat) - t_star)
                    dt_bound = 4 * U  # map: one subtract, one divide, one subtract
                    if scheme == "split-clenshaw":
                        Q = exact_cheb(c, t_star)
                        R = clenshaw_bound(c, t_hat, dt_bound, fused)
                    else:
                        Q = exact_mono(c, t_star)
                        R = horner_bound(c, t_hat, dt_bound, fused)
                    g = abs(mp.mpf(value) - Q)
                    if g == 0:
                        continue
                    ratio = float(R / g)
                    ratios.append(ratio)
                    if worst is None or ratio > worst[0]:
                        worst = (ratio, x, float(g), float(R), float(dt_meas / U))
                if ratios:
                    ratios.sort()
                    print("%-8s %-13s %-9s n=%4d min %8.3f median %8.3f max %10.3f worst x=%.6g g=%.3e R=%.3e dt/u=%.2f"
                          % (partition, scheme, "fused" if fused else "separate",
                             len(ratios), ratios[0], ratios[len(ratios) // 2], ratios[-1],
                             worst[1], worst[2], worst[3], worst[4]))


if __name__ == "__main__":
    main()
