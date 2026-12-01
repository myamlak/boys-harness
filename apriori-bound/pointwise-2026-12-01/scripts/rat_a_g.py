"""Direct g validation for the rational route in region A at boys v5.0.0.

The extended band is [kRatARouteLo, kX0).  Order n is served by the Chebyshev
extended seed and upward ladder when x >= kTierThresholds[n]; otherwise it is
its own rational per-order fit.  The tabulated band below kRatARouteLo is the
Chebyshev lane's value and is validated there.

Delivered: the stored seed or pair at the floating mapped t, then the ladder
where the order is served.  Exact: the same stored formula at the exact t and
the exact recurrence.  Bound: the seed state recurrence, the certified
denominator margin, the quotient bound and the ladder recurrence.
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


def int_scalar(text, name):
    m = re.search(r"inline constexpr int %s = (\d+);" % re.escape(name), text)
    if not m:
        raise SystemExit("int scalar not found: " + name)
    return int(m.group(1))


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
    text_c = open(os.path.join(inc, "boys_coefficients_d_coarse_rat.hpp"), encoding="utf-8", errors="replace").read()
    text_n = open(os.path.join(inc, "boys_coefficients_d_narrow_rat.hpp"), encoding="utf-8", errors="replace").read()
    text_cc = open(os.path.join(inc, "boys_coefficients_d_coarse_cheb.hpp"), encoding="utf-8", errors="replace").read()
    text_cm = open(os.path.join(inc, "boys_coefficients_d_coarse_mono.hpp"), encoding="utf-8", errors="replace").read()
    text_nc = open(os.path.join(inc, "boys_coefficients_d_narrow_cheb.hpp"), encoding="utf-8", errors="replace").read()
    text_nm = open(os.path.join(inc, "boys_coefficients_d_narrow_mono.hpp"), encoding="utf-8", errors="replace").read()

    kx0 = sb.parse_scalar(text, "kX0")
    xext = sb.parse_scalar(text, "kExtendedBX0")
    route_lo = sb.parse_scalar(text, "kRatARouteLo")
    thr = parse_coeff(text, "kTierThresholds")
    c_ext = parse_coeff(text, "kExtendedBcoeffs")
    m_ext = parse_coeff(text, "kMonoExtendedBcoeffs")
    ext_deg = int_scalar(text, "kExtendedBDeg")
    pieces = parse_pieces(text, "kPieces")
    nstarts = parse_ints(text, "kNarrowAPieceStart")
    npieces = parse_pieces(text, "kNarrowAPieces")
    c_a = parse_coeff(text_c, "kRatACoeffs")
    o_a = parse_ints(text, "kRatAOffset")
    m_a = parse_ints(text, "kRatANumDeg")
    k_a = parse_ints(text, "kRatADenDeg")
    c_na = parse_coeff(text_n, "kNarrowRatACoeffs")
    o_na = parse_ints(text, "kNarrowRatAOffset")
    m_na = parse_ints(text, "kNarrowRatANumDeg")
    k_na = parse_ints(text, "kNarrowRatADenDeg")
    c_ship = parse_coeff(text_cc, "kCoeffs")
    m_ship = parse_coeff(text_cm, "kMonoCoeffs")
    c_narrow = parse_coeff(text_nc, "kNarrowACoeffs")
    m_narrow = parse_coeff(text_nm, "kNarrowAMonoCoeffs")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "_rat_margin.json"),
              encoding="utf-8") as fh:
        margins = json.load(fh)
    dmin_a = [mp.mpf(e["num"]) / e["den"] for e in margins["A_shipped"] if e["num"] is not None]
    dmin_na = [mp.mpf(e["num"]) / e["den"] for e in margins["A_narrow"] if e["num"] is not None]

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
            if not (route_lo <= x < kx0):
                continue
            key = (int(row["n"]), x, row["partition"], row["scheme"], row["form"], row["exp"])
            rows[key] = float(row["value"])

    stats = defaultdict(lambda: [mp.mpf(0), None, 0, mp.mpf("inf"), 0, 0])
    for (n, xf, partition, scheme, form, exp), value in rows.items():
        x = mp.mpf(xf)
        if xf >= thr[n]:
            path = "rational-fit"
            if partition == "shipped":
                idx = 2 * n
                if xf >= pieces[idx][1]:
                    idx = 2 * n + 1
                off, m, k = o_a[idx], m_a[idx], k_a[idx]
                c = c_a[off:off + m + 1 + k]
                dmin_used = dmin_a[idx]
                a, b = pieces[idx][0], pieces[idx][1]
            else:
                idx = nstarts[n]
                while idx + 1 < nstarts[n + 1] and xf >= npieces[idx][1]:
                    idx += 1
                off, m, k = o_na[idx], m_na[idx], k_na[idx]
                c = c_na[off:off + m + 1 + k]
                dmin_used = dmin_na[idx]
                a, b = npieces[idx][0], npieces[idx][1]
            w = float(b - a)
            t_hat = 2.0 * (xf - a) / w - 1.0
            t_star = 2 * (x - mp.mpf(a)) / mp.mpf(w) - 1
            p, q = c[:m + 1], c[m + 1:]
            N = horner_exact(p, t_star)
            D = 1 + t_star * horner_exact(q, t_star)
            Q = N / D
            E_N = sb.horner_bound(p, t_hat, 4 * U, fused)
            E_D = sb.horner_bound([1.0] + q, t_hat, 4 * U, fused)
            if not (E_D < dmin_used):
                print("MARGIN FAIL", partition, n, xf, float(E_D), float(dmin_used))
            R = (E_N + abs(Q) * E_D) / (dmin_used - E_D) + U * abs(Q)
        else:
            path = "cheb-fit"
            if partition == "shipped":
                idx = 2 * n
                if xf >= pieces[idx][1]:
                    idx = 2 * n + 1
                a, b, deg, off = pieces[idx]
                c = (c_ship if scheme == "split-clenshaw" else m_ship)[off:off + deg + 1]
            else:
                idx = nstarts[n]
                while idx + 1 < nstarts[n + 1] and xf >= npieces[idx][1]:
                    idx += 1
                a, b, deg, off = npieces[idx]
                c = (c_narrow if scheme == "split-clenshaw" else m_narrow)[off:off + deg + 1]
            w = float(b - a)
            t_hat = 2.0 * (xf - a) / w - 1.0
            t_star = 2 * (x - mp.mpf(a)) / mp.mpf(w) - 1
            if scheme == "split-clenshaw":
                Q = sb.exact_cheb(c, t_star)
                R = sb.clenshaw_bound(c, t_hat, 4 * U, fused)
            else:
                Q = sb.exact_mono(c, t_star)
                R = sb.horner_bound(c, t_hat, 4 * U, fused)
            dmin_used = None
        g = abs(mp.mpf(value) - Q)
        F0 = fg.sb_boys(0, x)[0]
        rel = R / F0
        DUMP.append((n, float(xf), float(rel)))
        label = (partition, scheme, path, form, exp)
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
        print("%-8s %-13s %-7s %-20s %-8s n=%5d maxR/F0 %.3e at n=%d x=%.5f "
              "g=%.3e R=%.3e minR/g %.3f under %d zero %d"
              % (label[0], label[1], label[2], label[3], label[4], st[2],
                 float(st[0]), worst[0], worst[1], worst[2], worst[3],
                 float(st[3]), st[4], st[5]))


if __name__ == "__main__":
    main()
    import json as _json, os as _os
    with open(_os.environ["PW_OUT"], "w", encoding="utf-8") as _fh:
        _json.dump(DUMP, _fh)
