"""Independent check of the Q-663 per-order model on the rational-route orders rows.

The orders lane's rational handover: served = #{l : x >= thr[l]}; whole groups
of four below served read the rational pair, groups at or above read the
per-order Chebyshev fit, a straddling group is decided order by order.
"""
import csv
import json
import lzma
import os
import sys

import mpmath as mp

sys.path.insert(0, r"C:\Users\myaml\dev\_d-apriori")
import rat_a_g as rg
import seed_bound as sb

mp.mp.dps = 60
DUMP = []
U = mp.mpf(2) ** -53


def main():
    root = os.environ.get("BOYS_SOURCE", r"C:/Users/myaml/dev/_boys-v500")
    cells = sys.argv[1]
    fused = "fused" in cells.lower() and "separate" not in cells.lower()
    inc = root + "/include/boys/"
    text = open(inc + "boys_coefficients.hpp", encoding="utf-8", errors="replace").read()
    text_c = open(inc + "boys_coefficients_d_coarse_rat.hpp", encoding="utf-8", errors="replace").read()
    text_n = open(inc + "boys_coefficients_d_narrow_rat.hpp", encoding="utf-8", errors="replace").read()
    text_cc = open(inc + "boys_coefficients_d_coarse_cheb.hpp", encoding="utf-8", errors="replace").read()
    text_cm = open(inc + "boys_coefficients_d_coarse_mono.hpp", encoding="utf-8", errors="replace").read()
    text_nc = open(inc + "boys_coefficients_d_narrow_cheb.hpp", encoding="utf-8", errors="replace").read()
    text_nm = open(inc + "boys_coefficients_d_narrow_mono.hpp", encoding="utf-8", errors="replace").read()

    kx0 = sb.parse_scalar(text, "kX0")
    thr = rg.parse_coeff(text, "kTierThresholds")
    pieces = rg.parse_pieces(text, "kPieces")
    nstarts = rg.parse_ints(text, "kNarrowAPieceStart")
    npieces = rg.parse_pieces(text, "kNarrowAPieces")
    c_a = rg.parse_coeff(text_c, "kRatACoeffs")
    o_a = rg.parse_ints(text, "kRatAOffset")
    m_a = rg.parse_ints(text, "kRatANumDeg")
    k_a = rg.parse_ints(text, "kRatADenDeg")
    c_na = rg.parse_coeff(text_n, "kNarrowRatACoeffs")
    o_na = rg.parse_ints(text, "kNarrowRatAOffset")
    m_na = rg.parse_ints(text, "kNarrowRatANumDeg")
    k_na = rg.parse_ints(text, "kNarrowRatADenDeg")
    c_ship = rg.parse_coeff(text_cc, "kCoeffs")
    m_ship = rg.parse_coeff(text_cm, "kMonoCoeffs")
    c_narrow = rg.parse_coeff(text_nc, "kNarrowACoeffs")
    m_narrow = rg.parse_coeff(text_nm, "kNarrowAMonoCoeffs")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "_rat_margin.json"), encoding="utf-8") as fh:
        margins = json.load(fh)
    dmin_a = [mp.mpf(e["num"]) / e["den"] for e in margins["A_shipped"] if e["num"] is not None]
    dmin_na = [mp.mpf(e["num"]) / e["den"] for e in margins["A_narrow"] if e["num"] is not None]

    # pieces per partition are indexed by (partition, n, x)
    def piece(partition, n, x):
        if partition == "shipped":
            idx = 2 * n
            if x >= pieces[idx][1]:
                idx = 2 * n + 1
            a, b = pieces[idx][0], pieces[idx][1]
            return a, b, idx
        idx = nstarts[n]
        while idx + 1 < nstarts[n + 1] and x >= npieces[idx][1]:
            idx += 1
        return npieces[idx][0], npieces[idx][1], idx

    def cheb_fit(partition, n, xf, scheme):
        a, b, idx = piece(partition, n, xf)
        if partition == "shipped":
            deg, off = pieces[idx][2], pieces[idx][3]
            c = (c_ship if scheme == "split-clenshaw" else m_ship)[off:off + deg + 1]
        else:
            deg, off = npieces[idx][2], npieces[idx][3]
            c = (c_narrow if scheme == "split-clenshaw" else m_narrow)[off:off + deg + 1]
        w = float(b - a)
        t_hat = 2.0 * (xf - a) / w - 1.0
        t_star = 2 * (mp.mpf(xf) - mp.mpf(a)) / mp.mpf(w) - 1
        if scheme == "split-clenshaw":
            return sb.exact_cheb(c, t_star), sb.clenshaw_bound(c, t_hat, 4 * U, fused)
        return sb.exact_mono(c, t_star), sb.horner_bound(c, t_hat, 4 * U, fused)

    def rat_pair(partition, n, xf):
        a, b, idx = piece(partition, n, xf)
        if partition == "shipped":
            off, m, k = o_a[idx], m_a[idx], k_a[idx]
            c = c_a[off:off + m + 1 + k]
            dmin = dmin_a[idx]
        else:
            off, m, k = o_na[idx], m_na[idx], k_na[idx]
            c = c_na[off:off + m + 1 + k]
            dmin = dmin_na[idx]
        w = float(b - a)
        t_hat = 2.0 * (xf - a) / w - 1.0
        t_star = 2 * (mp.mpf(xf) - mp.mpf(a)) / mp.mpf(w) - 1
        p, q = c[:m + 1], c[m + 1:]
        N = rg.horner_exact(p, t_star)
        D = 1 + t_star * rg.horner_exact(q, t_star)
        Q = N / D
        E_N = sb.horner_bound(p, t_hat, 4 * U, fused)
        E_D = sb.horner_bound([1.0] + q, t_hat, 4 * U, fused)
        R = (E_N + abs(Q) * E_D) / (dmin - E_D) + U * abs(Q)
        return Q, R

    stats = {}
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["pack"] != "orders":
                continue
            if row["route"] != "rational-minimax":
                continue
            if row["partition"] not in ("shipped", "narrow"):
                continue
            x = float(row["x"])
            if not (0.0 < x < kx0):
                continue
            n = int(row["n"])
            part = row["partition"]
            # Served orders (x >= thr[n]) read the rational pair; the rest
            # read the per-order Chebyshev fit.  The cube settles the group
            # question: at a straddling group the decision is per order.
            is_pair = x >= thr[n]
            if is_pair:
                Q, R = rat_pair(part, n, x)
                kind = "pair"
            else:
                Q, R = cheb_fit(part, n, x, row["scheme"])
                kind = "fit"
            g = abs(mp.mpf(float(row["value"])) - Q)
            F0 = rg.fg.sb_boys(0, mp.mpf(x))[0]
            key = (part, kind)
            st = stats.setdefault(key, {"rows": 0, "under": 0, "maxR": mp.mpf(0),
                                        "worst": None, "minratio": mp.mpf("inf")})
            st["rows"] += 1
            if g > R:
                st["under"] += 1
            rel = R / F0
            DUMP.append((n, float(x), float(rel)))
            if rel > st["maxR"]:
                st["maxR"] = rel
                st["worst"] = (n, x)
            if g > 0:
                st["minratio"] = min(st["minratio"], R / g)
    print("build", "fused" if fused else "separate")
    for key in sorted(stats):
        st = stats[key]
        print("%-7s %-4s rows %5d under %d  maxR/F0 %.3e at %s  minR/g %.3f"
              % (key[0], key[1], st["rows"], st["under"], float(st["maxR"]),
                 st["worst"], float(st["minratio"])))


if __name__ == "__main__":
    main()
    import json as _json, os as _os
    with open(_os.environ["PW_OUT"], "w", encoding="utf-8") as _fh:
        _json.dump(DUMP, _fh)
