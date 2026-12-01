"""Direct g validation for the rational region-B seed at boys v5.0.0.

Delivered: the stored numerator/denominator pair at the floating mapped t,
then the upward ladder.  Exact: N/D at the exact t and the exact recurrence.
Bound: Horner state bounds on N and D, the certified denominator margin from
rat_margin.py, the quotient bound, and the ladder recurrence.
"""
import csv
import json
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
    text_r = open(os.path.join(inc, "boys_coefficients_d_coarse_rat.hpp"), encoding="utf-8", errors="replace").read()
    text_nr = open(os.path.join(inc, "boys_coefficients_d_narrow_rat.hpp"), encoding="utf-8", errors="replace").read()
    text_i = open(os.path.join(inc, "boys_impl.hpp"), encoding="utf-8", errors="replace").read()

    kx0 = sb.parse_scalar(text, "kX0")
    kflat = sb.parse_scalar(text, "kFlatHi")
    bnum = parse_coeff(text, "kRatBnum")
    bden = parse_coeff(text, "kRatBden")
    def int_scalar(name):
        m = re.search(r"inline constexpr int %s = (\d+);" % re.escape(name), text)
        if not m:
            raise SystemExit("int scalar not found: " + name)
        return int(m.group(1))

    bnum_deg = int_scalar("kRatBnumDeg")
    bden_deg = int_scalar("kRatBdenDeg")
    nb_edges = parse_coeff(text, "kNarrowBEdges")
    nb_pieces = int_scalar("kNarrowBPieces")
    nb_coeff = parse_coeff(text_nr, "kNarrowRatBCoeffs")
    nb_off = parse_ints(text, "kNarrowRatBOffset")
    nb_m = parse_ints(text, "kNarrowRatBNumDeg")
    nb_k = parse_ints(text, "kNarrowRatBDenDeg")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "_rat_margin.json"),
              encoding="utf-8") as fh:
        margins = json.load(fh)
    dmin_b = mp.mpf(margins["B_shipped"][0]["num"]) / margins["B_shipped"][0]["den"]
    dmin_nb = [mp.mpf(e["num"]) / e["den"] for e in margins["B_narrow"]]

    fused = "fused" in cells.lower() and "separate" not in cells.lower()

    rows = defaultdict(dict)
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["pack"] != "arguments":
                continue
            if row["route"] != "rational-minimax":
                continue
            if row["partition"] not in ("shipped", "narrow"):
                continue
            x = float(row["x"])
            if not (kx0 <= x < kflat):
                continue
            key = (int(row["n"]), x, row["partition"], row["scheme"], row["form"], row["exp"])
            rows[key] = float(row["value"])

    stats = defaultdict(lambda: [mp.mpf(0), None, 0, mp.mpf("inf"), 0, 0])

    for (n, xf, partition, scheme, form, exp), value in rows.items():
        if partition == "shipped":
            a, b = kx0, kflat
            p = bnum
            q = bden
            m, k = bnum_deg, bden_deg
            dmin = dmin_b
        else:
            piece = 0
            while piece + 1 < nb_pieces and xf >= nb_edges[piece + 1]:
                piece += 1
            a, b = nb_edges[piece], nb_edges[piece + 1]
            off = nb_off[piece]
            m, k = nb_m[piece], nb_k[piece]
            c = nb_coeff[off:off + m + 1 + k]
            p = c[:m + 1]
            q = c[m + 1:]
            dmin = dmin_nb[piece]
        x = mp.mpf(xf)
        w = float(b - a)
        t_hat = 2.0 * (xf - a) / w - 1.0
        t_star = 2 * (x - mp.mpf(a)) / mp.mpf(w) - 1
        N = horner_exact(p, t_star)
        D = 1 + t_star * horner_exact(q, t_star)
        Q0 = N / D
        E_N = sb.horner_bound(p, t_hat, 4 * U, fused)
        E_D = sb.horner_bound([1.0] + q, t_hat, 4 * U, fused)
        if not (E_D < dmin):
            print("MARGIN FAIL", partition, n, xf, float(E_D), float(dmin))
        Rseed = (E_N + abs(Q0) * E_D) / (dmin - E_D) + U * abs(Q0)

        E0 = mp.mpf("0.5") * mp.e ** (-x)
        if exp == "fast":
            _, eta = fg.fast_e0(xf, text_i, fused)
        else:
            eta = mp.mpf("1.5e-15")
        F = fg.sb_boys(n, x)
        Q = Q0
        for l in range(1, n + 1):
            Q = ((mp.mpf(l) - mp.mpf("0.5")) * Q - E0) / x
        R = Rseed + fg.ladder(n, x, F, form, fused, eta, E0, Rseed)
        g = abs(mp.mpf(value) - Q)
        F0 = F[0]
        rel = R / F0
        DUMP.append((n, float(xf), float(rel)))
        label = (partition, scheme, form, exp)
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
        print("%-8s %-13s %-20s %-8s n=%5d maxR/F0 %.3e at n=%d x=%.5f g=%.3e R=%.3e "
              "minR/g %.3f under %d zero %d"
              % (label[0], label[1], label[2], label[3], st[2], float(st[0]),
                 worst[0], worst[1], worst[2], worst[3], float(st[3]), st[4], st[5]))


if __name__ == "__main__":
    main()
    import json as _json, os as _os
    with open(_os.environ["PW_OUT"], "w", encoding="utf-8") as _fh:
        _json.dump(DUMP, _fh)
