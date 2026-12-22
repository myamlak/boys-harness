"""Run Libint2's operations in double precision and compare with every value the
library returned on the comparison ranges, for the plain form and both fused
variants.  usage: check_libint2.py CELLS_CERT LIBINT_CELLS"""
import csv, lzma, sys
import sharp as S
import libemu

args = {float(r["x"]) for r in csv.DictReader(open(sys.argv[1], newline="")) if r["method"] == "product"}
vals = []
for ln in lzma.open(sys.argv[2], "rt"):
    if ln.startswith("libint2_chebyshev7 "):
        q = dict(p.split("=", 1) for p in ln.split()[1:])
        x, n = float(q["x"]), int(q["n"])
        if S.TH0 <= x < S.X0 and x in args and n <= 32:
            vals.append((x, n, float(q["value"])))
for name, mode in (("plain", None), ("fma(d_k, x^k, d_k+4 x^k+4)", "a"), ("fma(d_k+4, x^k+4, d_k x^k)", "b")):
    print(name, "mismatches", sum(libemu.eval_lib(x, n, mode) != v for x, n, v in vals), "of", len(vals))
