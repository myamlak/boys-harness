"""Libint2 2.13.1 FmEval_Chebyshev7 coefficient table (boys_cheb7_v2.h)."""
import re
NINT = 90; MMAX = 40; ORD = 8
def load(path=None, nint=NINT):
    import os
    path = path or os.environ.get("LIBINT_CHEB7", "boys_cheb7_v2.h")
    txt = open(path).read()
    i = txt.index("{{", txt.index("LIBINT2_CONSTEXPR_STATICS\n        {{") if "LIBINT2_CONSTEXPR_STATICS\n        {{" in txt else 0)
    body = txt[i:]
    body = re.sub(r"//[^\n]*", "", body)
    need = nint * (MMAX + 1) * ORD
    toks = re.findall(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?", body[:need * 60])
    vals = [float(t) for t in toks[:need]]
    assert len(vals) == need, len(vals)
    return [[vals[(iv * (MMAX + 1) + m) * ORD:(iv * (MMAX + 1) + m + 1) * ORD] for m in range(MMAX + 1)] for iv in range(nint)]
