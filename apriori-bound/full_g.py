"""Direct g = delivered - exact stored formula for the shipped region-B cell.

The exact formula is evaluated in mpmath: the seed is the stored Chebyshev or
monomial sum at the exact mapped argument, the exponential is the stored libm
argument (accurate) or the stored reduced polynomial and k (fast), and the
ladder is the exact recurrence.  The bound is answer 3's seed state recurrence
plus the absolute ladder recurrence, with the seed bound propagated.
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
Uf = 2.0 ** -53


def parse_fixed(text, name):
    m = re.search(r"inline constexpr double %s\[\d+\] = \{(.*?)\};" % name, text, re.S)
    if not m:
        raise SystemExit("fixed array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(1))
    return [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:e[-+]?\d+)?", body)]


def fast_e0(x, text, fused):
    inv = sb.parse_scalar(text, "kRegionBExpLog2e")
    magic = sb.parse_scalar(text, "kRegionBExpRoundMagic")
    hi = sb.parse_scalar(text, "kRegionBExpLn2Head")
    lo = sb.parse_scalar(text, "kRegionBExpLn2Tail")
    coeffs = parse_fixed(text, "kRegionBExpReduced")
    # The source spells x*log2e + magic bare, and the build pins contraction
    # off, so the fast member rounds twice in both builds.
    biased = x * inv + magic
    kd = biased - magic
    k = int(kd)
    r = mp.mpf(x) - mp.mpf(k) * mp.mpf(hi) - mp.mpf(k) * mp.mpf(lo)
    p = mp.mpf(coeffs[-1])
    for c in reversed(coeffs[:-1]):
        p = p * r + mp.mpf(c)
    eta = mp.mpf("6.10") * U
    return mp.mpf("0.5") * mp.mpf(2) ** (-k) * p, eta


def rq(form, A_abs, x):
    if form == "exact-division":
        return U * A_abs / x
    if form == "plain-reciprocal":
        return A_abs * (U / x) + U * A_abs * (1 + U) / x
    q0 = A_abs * (1 + U) / x
    c = A_abs * (2 * U)
    Rr = U / x
    Rc = U * c
    return (c + Rc) * Rr + (1 + U) / x * Rc + U * (q0 + c * (1 + U) / x)


def ladder(n, x, F, form, fused, eta, E0, D):
    for l in range(1, n + 1):
        alpha = mp.mpf(l) - mp.mpf("0.5")
        f_abs = abs(F[l - 1]) + D
        e_abs = abs(E0) * (1 + eta)
        A_abs = alpha * f_abs + e_abs
        # UpwardStep is the bare (l - 0.5) * f - expx, and contraction is
        # pinned off, so it rounds twice even in the fused build.
        RA = U * alpha * f_abs + U * A_abs
        D = (alpha * D + eta * abs(E0) + RA) / x + rq(form, A_abs, x)
    return D


def main():
    cells, header, impl = sys.argv[1], sys.argv[2], sys.argv[3]
    text = open(header, "r", encoding="utf-8", errors="replace").read()
    impl_text = open(impl, "r", encoding="utf-8", errors="replace").read()
    kx0 = sb.parse_scalar(text, "kX0")
    kx1 = sb.parse_scalar(text, "kX1")
    kflat = sb.parse_scalar(text, "kFlatHi")
    partition = sys.argv[4] if len(sys.argv) > 4 else "shipped"
    if partition == "narrow":
        edges = sb.parse_array(text, "kNarrowBEdges")
        n_cheb = sb.parse_array(text, "kNarrowBcoeffs")
        n_mono = sb.parse_array(text, "kNarrowBMonoCoeffs")
        c_cheb = c_mono = None
    else:
        c_cheb = sb.parse_array(text, "kBcoeffs")
        c_mono = sb.parse_array(text, "kMonoBcoeffs")
    fused = "fused" in cells.lower() and "separate" not in cells.lower()

    rows = defaultdict(dict)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["route"] != "chebyshev":
                continue
            if row["partition"] != partition or row["pack"] != "arguments":
                continue
            n = int(row["n"])
            x = float(row["x"])
            if not (kx0 <= x < kflat):
                continue
            rows[(n, x)][(row["scheme"], row["form"], row["exp"])] = float(row["value"])

    stats = defaultdict(lambda: [mp.mpf(0), None, 0, 0])
    cache = {}
    for (n, xf), cellsd in rows.items():
        x = mp.mpf(xf)
        if partition == "narrow":
            idx = 0
            while not (edges[idx] <= xf < edges[idx + 1]):
                idx += 1
            a, b = float(edges[idx]), float(edges[idx + 1])
            off = idx * 11
            piece_cheb = n_cheb[off:off + 11]
            piece_mono = n_mono[off:off + 11]
        else:
            a, b = kx0, kflat
            piece_cheb, piece_mono = c_cheb, c_mono
        w = float(b - a)
        t_hat = 2.0 * (xf - a) / w - 1.0
        t_star = 2 * (x - mp.mpf(a)) / mp.mpf(w) - 1
        if (n, xf) not in cache:
            cache[(n, xf)] = sb_boys(n, x)
        F = cache[(n, xf)]
        e0_acc = mp.mpf("0.5") * mp.e ** (-x)
        e0_fast, eta_fast = fast_e0(xf, impl_text, fused)
        for (scheme, form, exp), value in cellsd.items():
            c = piece_cheb if scheme == "split-clenshaw" else piece_mono
            if scheme == "split-clenshaw":
                Q0 = sb.exact_cheb(c, t_star)
                Rseed = sb.clenshaw_bound(c, t_hat, 4 * U, fused)
            else:
                Q0 = sb.exact_mono(c, t_star)
                Rseed = sb.horner_bound(c, t_hat, 4 * U, fused)
            E0 = e0_fast if exp == "fast" else e0_acc
            # glibc 2.43 conservative source-level bound; used as the declared
            # platform hypothesis on MSVC/UCRT (answer.md, Section 8).
            eta = eta_fast if exp == "fast" else mp.mpf("1.5e-15")
            Q = Q0
            for l in range(1, n + 1):
                Q = ((mp.mpf(l) - mp.mpf("0.5")) * Q - E0) / x
            g = abs(mp.mpf(value) - Q)
            R = Rseed + ladder(n, x, F, form, fused, eta, E0, Rseed)
            rel = R / F[0]
            key = (scheme, form, exp)
            st = stats[key]
            if rel > st[0]:
                st[0] = rel
                st[1] = (n, xf, float(g), float(R))
            if g > 0:
                ratio = float(R / g)
                st[2] += 1
                if len(st) < 5:
                    st.append(ratio)
                elif ratio < st[4]:
                    st[4] = ratio
            if g == 0:
                st[3] += 1

    print("build", "fused" if fused else "separate", "partition", partition)
    for key in sorted(stats):
        st = stats[key]
        minr = st[4] if len(st) >= 5 else float("nan")
        print("%-13s %-20s %-8s maxR/F0 %.3e at n=%d x=%.4f g=%.3e R=%.3e minR/g %.3f"
              % (key[0], key[1], key[2], float(st[0]), st[1][0], st[1][1],
                 st[1][2], st[1][3], minr))


def sb_boys(nmax, x):
    expx = mp.mpf("0.5") * mp.e ** (-x)
    f = mp.gammainc(mp.mpf("0.5"), 0, x) / (2 * x ** mp.mpf("0.5"))
    out = [f]
    for l in range(1, nmax + 1):
        f = ((mp.mpf(l) - mp.mpf("0.5")) * f - expx) / x
        out.append(f)
    return out


if __name__ == "__main__":
    main()
