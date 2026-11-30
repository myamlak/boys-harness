"""Which table do the cube's partition=narrow region-A values follow?

For every fp64, arguments-packed region-A cell labelled narrow, compute the
exact stored formula of the shipped piece and of the narrow piece, and report
which one the delivered double matches. The extended-band ladder rows are
shared by construction and are reported separately.
"""
import csv
import lzma
import sys

import mpmath as mp

sys.path.insert(0, r"C:\Users\myaml\dev\_d-apriori")
import region_a_g as ra

mp.mp.dps = 60


def main():
    root, cells = sys.argv[1], sys.argv[2]
    inc = root + "/include/boys/"
    text = open(inc + "boys_coefficients.hpp", encoding="utf-8", errors="replace").read()
    text_c = open(inc + "boys_coefficients_d_coarse_cheb.hpp", encoding="utf-8", errors="replace").read()
    text_m = open(inc + "boys_coefficients_d_coarse_mono.hpp", encoding="utf-8", errors="replace").read()
    text_nc = open(inc + "boys_coefficients_d_narrow_cheb.hpp", encoding="utf-8", errors="replace").read()
    text_nm = open(inc + "boys_coefficients_d_narrow_mono.hpp", encoding="utf-8", errors="replace").read()

    kx0 = ra.sb.parse_scalar(text, "kX0")
    thr = ra.parse_coeff(text, "kTierThresholds")
    thr0 = float(thr[0])
    pieces = ra.parse_pieces(text, "kPieces")
    nstarts = ra.parse_ints(text, "kNarrowAPieceStart")
    npieces = ra.parse_pieces(text, "kNarrowAPieces")
    c_ship = ra.parse_coeff(text_c, "kCoeffs")
    m_ship = ra.parse_coeff(text_m, "kMonoCoeffs")
    c_narrow = ra.parse_coeff(text_nc, "kNarrowACoeffs")
    m_narrow = ra.parse_coeff(text_nm, "kNarrowAMonoCoeffs")

    def shipped_fit(n, x, scheme):
        a, b, deg, off = ra.shipped_piece(pieces, n, x)
        c = c_ship[off:off + deg + 1] if scheme == "split-clenshaw" else m_ship[off:off + deg + 1]
        t = 2 * (mp.mpf(x) - mp.mpf(a)) / mp.mpf(b - a) - 1
        if scheme == "split-clenshaw":
            return ra.sb.exact_cheb(c, t), deg
        return ra.sb.exact_mono(c, t), deg

    def narrow_fit(n, x, scheme):
        a, b, deg, off = ra.narrow_piece(npieces, nstarts, n, x)
        c = c_narrow[off:off + deg + 1] if scheme == "split-clenshaw" else m_narrow[off:off + deg + 1]
        t = 2 * (mp.mpf(x) - mp.mpf(a)) / mp.mpf(b - a) - 1
        if scheme == "split-clenshaw":
            return ra.sb.exact_cheb(c, t), deg
        return ra.sb.exact_mono(c, t), deg

    counts = {}
    rows = 0
    with lzma.open(cells, "rt") as fh:
        for row in csv.DictReader(fh):
            if row["precision"] != "fp64" or row["pack"] != "arguments":
                continue
            if row["partition"] != "narrow":
                continue
            x = float(row["x"])
            if not (0.0 < x < kx0):
                continue
            n = int(row["n"])
            band = "tabulated" if x < thr0 else "extended"
            path = "ladder" if (band == "extended" and x >= thr[n]) else "fit"
            scheme = row["scheme"]
            v = mp.mpf(float(row["value"]))
            if path == "ladder":
                counts.setdefault((band, path, "shared"), 0)
                counts[(band, path, "shared")] += 1
                continue
            qs, ds = shipped_fit(n, x, scheme)
            qn, dn = narrow_fit(n, x, scheme)
            gs = abs(v - qs)
            gn = abs(v - qn)
            if gs == 0 and gn == 0:
                cls = "both"
            elif gn == 0:
                cls = "narrow"
            elif gs == 0:
                cls = "shipped"
            elif gn < gs:
                cls = "closer-narrow"
            elif gs < gn:
                cls = "closer-shipped"
            else:
                cls = "tie"
            key = (band, path, scheme, cls)
            counts[key] = counts.get(key, 0) + 1
            if cls in ("shipped", "closer-shipped"):
                print("SHIPPED-LIKE n=%2d x=%-10.6g deg_s=%d deg_n=%d gs=%.2e gn=%.2e"
                      % (n, x, ds, dn, float(gs), float(gn)))
            rows += 1

    print("fit rows:", rows)
    for k in sorted(counts, key=str):
        print(k, counts[k])


if __name__ == "__main__":
    main()
