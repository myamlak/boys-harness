"""Direct g validation for region A, Chebyshev route, every partition.

Bands, as the v5.0.0 bodies split them (boys_impl.hpp, AllOrdersBody):
  tabulated: 0 < x < threshold0.  The body seeds F_32 from the policy's own
             partition fit at the argument and steps the downward recurrence
             f_l = (x f_{l+1} + e^{-x}/2)/(l + 1/2) to order 0.
  extended:  threshold0 <= x < kX0.  Order n is the extended-seed ladder when
             x >= threshold[n] (shared by every partition), otherwise the
             policy's own partition fit at order n.

The exact formula Q is the stored fit at the exact mapped argument, or the
stored extended seed followed by the exact recurrence with E0 = exp(-x)/2.
The bound is answer-3's seed state recurrence plus the absolute ladder
recurrence, with the accurate exponential at 1.5e-15; the tabulated band's
bound propagates the seed bound through the downward recurrence in the
division form the cell names.

Rational-route rows below threshold0 are the Chebyshev lane's values (the
route's fits-first crossover); they are validated against the Chebyshev fit.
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
import full_g as fg
import seed_bound as sb

mp.mp.dps = 60
DUMP = []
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


def parse_pieces(text, name):
    m = re.search(r"inline constexpr auto %s = std::to_array<OrderPiece>\(\s*\{(.*?)\}\s*\);" % re.escape(name),
                  text, re.S)
    if not m:
        raise SystemExit("piece array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(1))
    rows = re.findall(
        r"\{\s*([-+]?\d+\.\d+(?:e[-+]?\d+)?)\s*,\s*([-+]?\d+\.\d+(?:e[-+]?\d+)?)\s*,\s*(\d+)\s*,\s*(\d+)\s*\}",
        body)
    return [(float(a), float(b), int(d), int(o)) for a, b, d, o in rows]


def shipped_piece(pieces, n, x):
    p = pieces[2 * n]
    if x >= p[1]:
        p = pieces[2 * n + 1]
    return p


def narrow_piece(pieces, starts, n, x):
    for i in range(starts[n], starts[n + 1]):
        a, b, d, o = pieces[i]
        if a <= x < b:
            return pieces[i]
    return pieces[starts[n + 1] - 1]


def fit_q_and_bound(c, t_hat, t_star, scheme, fused):
    if scheme == "split-clenshaw":
        return sb.exact_cheb(c, t_star), sb.clenshaw_bound(c, t_hat, 4 * U, fused)
    return sb.exact_mono(c, t_star), sb.horner_bound(c, t_hat, 4 * U, fused)


def main():
    root = sys.argv[1]
    cells = sys.argv[2]
    inc = os.path.join(root, "include", "boys")
    text = open(os.path.join(inc, "boys_coefficients.hpp"), encoding="utf-8", errors="replace").read()
    text_c = open(os.path.join(inc, "boys_coefficients_d_coarse_cheb.hpp"), encoding="utf-8", errors="replace").read()
    text_m = open(os.path.join(inc, "boys_coefficients_d_coarse_mono.hpp"), encoding="utf-8", errors="replace").read()
    text_nc = open(os.path.join(inc, "boys_coefficients_d_narrow_cheb.hpp"), encoding="utf-8", errors="replace").read()
    text_nm = open(os.path.join(inc, "boys_coefficients_d_narrow_mono.hpp"), encoding="utf-8", errors="replace").read()

    kx0 = sb.parse_scalar(text, "kX0")
    xext = sb.parse_scalar(text, "kExtendedBX0")
    thr = parse_coeff(text, "kTierThresholds")
    thr0 = float(thr[0])
    pieces = parse_pieces(text, "kPieces")
    nstarts = parse_ints(text, "kNarrowAPieceStart")
    npieces = parse_pieces(text, "kNarrowAPieces")
    c_ship = parse_coeff(text_c, "kCoeffs")
    m_ship = parse_coeff(text_m, "kMonoCoeffs")
    c_narrow = parse_coeff(text_nc, "kNarrowACoeffs")
    m_narrow = parse_coeff(text_nm, "kNarrowAMonoCoeffs")
    c_ext = parse_coeff(text, "kExtendedBcoeffs")
    m_ext = parse_coeff(text, "kMonoExtendedBcoeffs")

    fused = "fused" in cells.lower() and "separate" not in cells.lower()
    eta_acc = mp.mpf("1.5e-15")

    rows = defaultdict(dict)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["pack"] != "arguments":
                continue
            if row["partition"] not in ("shipped", "narrow"):
                continue
            x = float(row["x"])
            if not (0.0 < x < kx0):
                continue
            n = int(row["n"])
            key = (n, x, row["partition"], row["scheme"], row["route"], row["form"], row["exp"])
            rows[key] = float(row["value"])

    stats = defaultdict(lambda: [mp.mpf(0), None, 0, mp.mpf("inf"), 0, 0])
    skipped = defaultdict(int)

    def partition_fit(partition, n, xf, scheme):
        """Exact stored fit and its evaluation bound at the policy's partition."""
        x = mp.mpf(xf)
        if partition == "narrow":
            a, b, deg, off = narrow_piece(npieces, nstarts, n, xf)
            cf = c_narrow[off:off + deg + 1]
            cm = m_narrow[off:off + deg + 1]
        else:
            a, b, deg, off = shipped_piece(pieces, n, xf)
            cf = c_ship[off:off + deg + 1]
            cm = m_ship[off:off + deg + 1]
        c = cf if scheme == "split-clenshaw" else cm
        w = float(b - a)
        t_hat = 2.0 * (xf - a) / w - 1.0
        t_star = 2 * (x - mp.mpf(a)) / mp.mpf(w) - 1
        return fit_q_and_bound(c, t_hat, t_star, scheme, fused)

    for (n, xf, partition, scheme, route, form, exp), value in rows.items():
        x = mp.mpf(xf)
        band = "tabulated" if xf < thr0 else "extended"

        if band == "extended" and route == "rational-minimax":
            # The rational route's served orders above its crossover read its
            # own fits; rat_a_g.py validates that path. This script's extended
            # model is the Chebyshev route's bands.
            skipped["rational extended path"] += 1
            continue

        if band == "tabulated":
            # The downward recurrence the tabulated body runs: the seed is the
            # policy partition's order-32 fit, the step is (x f + E0)/(l + 1/2).
            # The bound propagates the seed bound down the same recurrence, in
            # the cell's division form, with the exponential's own error term.
            E0 = mp.mpf("0.5") * mp.e ** (-x)
            Qs, Rs = partition_fit(partition, 32, xf, scheme)
            q = {32: Qs}
            d = {32: Rs}
            for l in range(31, -1, -1):
                den = mp.mpf(l) + mp.mpf("0.5")
                q[l] = (x * q[l + 1] + E0) / den
                num = x * q[l + 1] + E0
                step = (x * d[l + 1] + eta_acc * E0 + U * abs(num)) / den
                if not fused:
                    step += U * (x * abs(q[l + 1]) + x * d[l + 1]) / den
                rho = U if form != "plain-reciprocal" else U + U * (1 + U)
                d[l] = step + rho * abs(q[l])
            Q, R = q[n], d[n]
            label = (band, partition, scheme, "down", form, route)
        elif xf >= thr[n]:
            w = float(kx0 - xext)
            t_hat = 2.0 * (xf - xext) / w - 1.0
            t_star = 2 * (x - mp.mpf(xext)) / mp.mpf(w) - 1
            c = c_ext if scheme == "split-clenshaw" else m_ext
            Q0, Rseed = fit_q_and_bound(c, t_hat, t_star, scheme, fused)
            E0 = mp.mpf("0.5") * mp.e ** (-x)
            F = fg.sb_boys(n, x)
            Q = Q0
            for l in range(1, n + 1):
                Q = ((mp.mpf(l) - mp.mpf("0.5")) * Q - E0) / x
            R = Rseed + fg.ladder(n, x, F, form, fused, eta_acc, E0, Rseed)
            label = (band, partition, scheme, "ladder", form, route)
        else:
            # Extended band, below this order's own threshold: the policy's
            # partition fit at the order.
            Q, R = partition_fit(partition, n, xf, scheme)
            label = (band, partition, scheme, "fit", "any", route)

        g = abs(mp.mpf(value) - Q)
        F0 = fg.sb_boys(0, x)[0]
        rel = R / F0
        DUMP.append((n, float(xf), float(rel)))
        st = stats[label]
        if rel > st[0]:
            st[0] = rel
            st[1] = (n, xf, float(g), float(R))
        if g > 0:
            ratio = float(R / g)
            st[2] += 1
            if ratio < st[3]:
                st[3] = ratio
        if g > R:
            st[4] += 1
        if g == 0:
            st[5] += 1

    print("build", "fused" if fused else "separate", "rows", len(rows),
          "threshold0 %.17g kX0 %.17g" % (thr0, kx0))
    for label in sorted(stats, key=lambda z: (z[0], z[1], z[2], z[3])):
        st = stats[label]
        worst = st[1]
        print("%-9s %-7s %-13s %-6s %-20s %-16s n=%5d maxR/F0 %.3e at n=%d x=%.5f "
              "g=%.3e R=%.3e minR/g %.3f under %d zero %d"
              % (label[0], label[1], label[2], label[3], label[4], label[5],
                 st[2], float(st[0]), worst[0], worst[1], worst[2], worst[3],
                 float(st[3]), st[4], st[5]))
    for k, v in sorted(skipped.items()):
        print("skipped:", k, v)


if __name__ == "__main__":
    main()
    import json as _json, os as _os
    with open(_os.environ["PW_OUT"], "w", encoding="utf-8") as _fh:
        _json.dump(DUMP, _fh)
