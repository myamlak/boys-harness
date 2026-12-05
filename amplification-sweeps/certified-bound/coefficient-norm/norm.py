"""The largest piece 1-norm of the stored binary64 coefficient table.

The certified bound's evaluation argument uses sum_k |c_k| <= 1 for a fitted
piece (Section S18.5).  This script reads the stored coefficients from a boys
checkout, sums each piece exactly with mpmath, and prints the largest piece
1-norm to 17 significant figures together with the deviation from 1.

It also lists the cells with exactly zero rounding residual behind the
55,173 count, when given the certified cell table.

Usage:
    python -I norm.py --kernel PATH [--cells CELLS_CERT] [--out DIR]

Writes norm.txt and, with --cells, zero-residual.csv beside it.
"""
import argparse
import csv
import re
from pathlib import Path

from mpmath import mp, mpf

mp.dps = 90


def pieces(header):
    text = header.read_text(encoding="utf-8")
    rows = []
    for m in re.finditer(
            r"\{\s*([-+0-9.eE]+),\s*([-+0-9.eE]+),\s*(\d+),\s*(\d+)\}\s*,"
            r"\s*//\s*F(\d+)", text):
        a, b, deg, off, order = m.groups()
        rows.append(dict(a=float(a), b=float(b), deg=int(deg),
                         offset=int(off), order=int(order)))
    assert rows, "no piece table found in " + str(header)
    return rows


def coeffs(header):
    path = header.parent / "boys_coefficients_d_coarse_cheb.hpp"
    text = path.read_text(encoding="utf-8")
    nums = re.findall(r"[-+]?\d+\.\d+e[-+]?\d+", text)
    return [mpf(n) for n in nums]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--kernel", required=True)
    ap.add_argument("--cells")
    ap.add_argument("--out", default=".")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    header = Path(args.kernel) / "include" / "boys" / "boys_coefficients.hpp"
    table = coeffs(header)
    rows = pieces(header)
    worst = None
    lines = []
    for p in rows:
        c = table[p["offset"]:p["offset"] + p["deg"] + 1]
        s = sum(abs(v) for v in c)
        p["sum"] = s
        if worst is None or s > worst["sum"]:
            worst = p
    for p in rows:
        lines.append("F{} piece offset {:5d} degree {:2d} 1-norm {}".format(
            p["order"], p["offset"], p["deg"],
            mp.nstr(p["sum"], 17)))
    lines.append("")
    lines.append("largest piece: F{} offset {} degree {} 1-norm {}".format(
        worst["order"], worst["offset"], worst["deg"],
        mp.nstr(worst["sum"], 17)))
    lines.append("exact sum            {}".format(
        mp.nstr(worst["sum"], 25)))
    lines.append("1 - sum              {}".format(
        mp.nstr(1 - worst["sum"], 12)))

    if args.cells:
        zeros = []
        with open(args.cells, newline="") as h:
            for r in csv.DictReader(h):
                if float(r["r"]) == 0.0:
                    zeros.append(r)
        with open(out / "zero-residual.csv", "w", newline="") as h:
            w = csv.writer(h)
            w.writerow(["band", "x", "n", "method", "mode"])
            for r in zeros:
                w.writerow([r["band"], r["x"], r["n"], r["method"],
                            r["mode"]])
        lines.append("zero-residual cells  {}".format(len(zeros)))

    (out / "norm.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
