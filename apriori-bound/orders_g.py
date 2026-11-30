"""Independent check of the Q-663 per-order model on the cube's pack=orders rows.

For each fp64 Chebyshev-route orders row in region A (0 < x < kX0), the lane
reads order n's own stored fit at the mapped argument.  Q is that exact fit;
R is the deposit's seed state recurrence with the map constant 4u (more
conservative than the derived <= 3u(1+u)).  The check is g = |value - Q| <= R.
"""
import csv
import lzma
import sys

import mpmath as mp

sys.path.insert(0, r"C:\Users\myaml\dev\_d-apriori")
import region_a_g as ra
import seed_bound as sb

mp.mp.dps = 60
U = mp.mpf(2) ** -53


def main():
    root = r"C:/Users/myaml/dev/_boys-v500"
    cells = sys.argv[1]
    fused = "fused" in cells.lower() and "separate" not in cells.lower()
    inc = root + "/include/boys/"
    text = open(inc + "boys_coefficients.hpp", encoding="utf-8", errors="replace").read()
    text_c = open(inc + "boys_coefficients_d_coarse_cheb.hpp", encoding="utf-8", errors="replace").read()
    text_m = open(inc + "boys_coefficients_d_coarse_mono.hpp", encoding="utf-8", errors="replace").read()
    text_nc = open(inc + "boys_coefficients_d_narrow_cheb.hpp", encoding="utf-8", errors="replace").read()
    text_nm = open(inc + "boys_coefficients_d_narrow_mono.hpp", encoding="utf-8", errors="replace").read()

    kx0 = sb.parse_scalar(text, "kX0")
    pieces = ra.parse_pieces(text, "kPieces")
    nstarts = ra.parse_ints(text, "kNarrowAPieceStart")
    npieces = ra.parse_pieces(text, "kNarrowAPieces")
    c_ship = ra.parse_coeff(text_c, "kCoeffs")
    m_ship = ra.parse_coeff(text_m, "kMonoCoeffs")
    c_nar = ra.parse_coeff(text_nc, "kNarrowACoeffs")
    m_nar = ra.parse_coeff(text_nm, "kNarrowAMonoCoeffs")

    def fit(partition, n, x, scheme):
        xm = mp.mpf(x)
        if partition == "narrow":
            a, b, deg, off = ra.narrow_piece(npieces, nstarts, n, x)
            cf, cm = c_nar, m_nar
        else:
            a, b, deg, off = ra.shipped_piece(pieces, n, x)
            cf, cm = c_ship, m_ship
        c = cf[off:off + deg + 1] if scheme == "split-clenshaw" else cm[off:off + deg + 1]
        w = float(b - a)
        t_hat = 2.0 * (x - a) / w - 1.0
        t_star = 2 * (xm - mp.mpf(a)) / mp.mpf(w) - 1
        if scheme == "split-clenshaw":
            return sb.exact_cheb(c, t_star), sb.clenshaw_bound(c, t_hat, 4 * U, fused)
        return sb.exact_mono(c, t_star), sb.horner_bound(c, t_hat, 4 * U, fused)

    stats = {}
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["pack"] != "orders":
                continue
            if row["route"] != "chebyshev":
                continue
            if row["partition"] == "uniform":
                # The uniform partition reads the grid body, not the per-order
                # fit; its packed rows are bit-identical to the by-argument
                # rows and covered by the grid bound.
                continue
            x = float(row["x"])
            if not (0.0 < x < kx0):
                continue
            n = int(row["n"])
            part = row["partition"]
            scheme = row["scheme"]
            Q, R = fit(part, n, x, scheme)
            g = abs(mp.mpf(float(row["value"])) - Q)
            F0 = ra.fg.sb_boys(0, mp.mpf(x))[0]
            key = (part, scheme)
            st = stats.setdefault(key, {"rows": 0, "under": 0, "maxR": mp.mpf(0),
                                        "worst": None, "minratio": mp.mpf("inf")})
            st["rows"] += 1
            rel = R / F0
            if g > R:
                st["under"] += 1
            if rel > st["maxR"]:
                st["maxR"] = rel
                st["worst"] = (n, x)
            if g > 0:
                st["minratio"] = min(st["minratio"], R / g)
    print("build", "fused" if fused else "separate")
    for key in sorted(stats):
        st = stats[key]
        print("%-7s %-13s rows %5d under %d  maxR/F0 %.3e at %s  minR/g %.3f"
              % (key[0], key[1], st["rows"], st["under"], float(st["maxR"]),
                 st["worst"], float(st["minratio"])))


if __name__ == "__main__":
    main()
