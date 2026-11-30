"""Rigorous denominator margins for the rational tables at boys v5.0.0.

Each denominator is D(t) = 1 + q_1 t + ... + q_k t^k on t in [-1, 1].  Map
t = 2s - 1, expand in the Bernstein basis on [0, 1], and subdivide until every
leaf's Bernstein coefficients have one sign.  The convex-hull property then
gives |D| >= min |b_i| on that leaf; the global d_min is the minimum over the
leaves.  All arithmetic is exact (fractions of binary64 values), so the result
is a proof for the stored coefficients, not a sampling estimate.

Writes _rat_margin.json with exact numerators/denominators for the bound.
"""
import json
import math
import os
import re
import sys
from fractions import Fraction

ROOT = sys.argv[1] if len(sys.argv) > 1 else r"C:/Users/myaml/dev/_boys-v500"
INC = os.path.join(ROOT, "include", "boys")


def parse_coeff(text, name):
    m = re.search(
        r"inline constexpr (?:auto|std::array<double,\s*\d+>)\s+%s\s*=\s*"
        r"std::to_array<double>\(\s*\{(.*?)\}\s*\);" % re.escape(name),
        text, re.S)
    if not m:
        raise SystemExit("coefficient array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(1))
    return [Fraction(float(x)) for x in
            re.findall(r"[-+]?\d+\.\d+(?:e[-+]?\d+)?", body)]


def parse_ints(text, name):
    m = re.search(r"inline constexpr auto %s = std::to_array<int>\(\s*\{(.*?)\}\s*\);" % re.escape(name),
                  text, re.S)
    if not m:
        raise SystemExit("int array not found: " + name)
    body = re.sub(r"//[^\n]*", "", m.group(1))
    return [int(x) for x in re.findall(r"[-+]?\d+", body)]


def bernstein_from_monomial(a, k):
    b = []
    for i in range(k + 1):
        s = Fraction(0)
        for j in range(i + 1):
            s += a[j] * Fraction(math.comb(i, j), math.comb(k, j))
        b.append(s)
    return b


def margin_leaf(b, depth):
    mn, mx = min(b), max(b)
    if mn > 0 or mx < 0:
        return min(abs(x) for x in b), 1, depth
    if depth == 0:
        return None, 1, depth
    c = b[:]
    left = [c[0]]
    right = [c[-1]]
    for _ in range(1, len(b)):
        c = [(c[i] + c[i + 1]) / 2 for i in range(len(c) - 1)]
        left.append(c[0])
        right.append(c[-1])
    right.reverse()
    m1, n1, d1 = margin_leaf(left, depth - 1)
    m2, n2, d2 = margin_leaf(right, depth - 1)
    if m1 is None or m2 is None:
        return None, n1 + n2, max(d1, d2)
    return min(m1, m2), n1 + n2, max(d1, d2)


def denominator_margin(d):
    """d: D coefficients in t, d[0]=1.  Returns (d_min, sign, leaves, depth, pole)."""
    k = len(d) - 1
    if k == 0:
        return d[0], 1, 1, 0, False
    a = [Fraction(0)] * (k + 1)
    for j in range(k + 1):
        for i in range(j + 1):
            a[i] += d[j] * math.comb(j, i) * (2 ** i) * ((-1) ** (j - i))
    b = bernstein_from_monomial(a, k)
    mn, mx = min(b), max(b)
    if mn > 0:
        sign = 1
    elif mx < 0:
        sign = -1
    else:
        sign = 0
    m, leaves, depth = margin_leaf(b, 60)
    return m, sign, leaves, depth, m is None


def main():
    text = open(os.path.join(INC, "boys_coefficients.hpp"), encoding="utf-8", errors="replace").read()
    coarse = open(os.path.join(INC, "boys_coefficients_d_coarse_rat.hpp"), encoding="utf-8", errors="replace").read()
    narrow = open(os.path.join(INC, "boys_coefficients_d_narrow_rat.hpp"), encoding="utf-8", errors="replace").read()
    uniform = open(os.path.join(INC, "boys_coefficients_d_uniform_rat.hpp"), encoding="utf-8", errors="replace").read()

    c_a = parse_coeff(coarse, "kRatACoeffs")
    o_a = parse_ints(text, "kRatAOffset")
    m_a = parse_ints(text, "kRatANumDeg")
    k_a = parse_ints(text, "kRatADenDeg")

    c_na = parse_coeff(narrow, "kNarrowRatACoeffs")
    o_na = parse_ints(text, "kNarrowRatAOffset")
    m_na = parse_ints(text, "kNarrowRatANumDeg")
    k_na = parse_ints(text, "kNarrowRatADenDeg")

    bden = parse_coeff(text, "kRatBden")

    c_nb = parse_coeff(narrow, "kNarrowRatBCoeffs")
    o_nb = parse_ints(text, "kNarrowRatBOffset")
    m_nb = parse_ints(text, "kNarrowRatBNumDeg")
    k_nb = parse_ints(text, "kNarrowRatBDenDeg")

    c_u = parse_coeff(uniform, "kFlatRatCoeffs")
    o_u = parse_ints(text, "kFlatRatOffsets")
    m_u = parse_ints(text, "kFlatRatNumDeg")
    k_u = parse_ints(text, "kFlatRatDenDeg")
    s_u = parse_ints(text, "kFlatRatStored")
    n_iv = len(m_u)
    n_ord = 33

    out = {"A_shipped": [], "A_narrow": [], "B_shipped": [], "B_narrow": [], "U": []}
    summary = []

    def record(table, piece_label, d, store):
        dm, sign, leaves, depth, pole = denominator_margin(d)
        entry = {"piece": piece_label, "num": int(dm.numerator) if dm is not None else None,
                 "den": int(dm.denominator) if dm is not None else None,
                 "sign": sign, "leaves": leaves, "depth": depth, "pole": pole}
        store.append(entry)
        return entry

    for i in range(len(o_a)):
        m, k, off = m_a[i], k_a[i], o_a[i]
        d = [Fraction(1)] + [c_a[off + m + j] for j in range(1, k + 1)]
        record("A_shipped", i, d, out["A_shipped"])

    for i in range(len(o_na)):
        m, k, off = m_na[i], k_na[i], o_na[i]
        d = [Fraction(1)] + [c_na[off + m + j] for j in range(1, k + 1)]
        record("A_narrow", i, d, out["A_narrow"])

    d = [Fraction(1)] + list(bden)
    record("B_shipped", 0, d, out["B_shipped"])

    for i in range(len(o_nb)):
        m, k, off = m_nb[i], k_nb[i], o_nb[i]
        d = [Fraction(1)] + [c_nb[off + m + j] for j in range(1, k + 1)]
        record("B_narrow", i, d, out["B_narrow"])

    for iv in range(n_iv):
        m, k, off, stored = m_u[iv], k_u[iv], o_u[iv], s_u[iv]
        for l in range(n_ord):
            base = off + l * stored
            d = [Fraction(1)] + [c_u[base + m + j] for j in range(1, k + 1)]
            record("U", (iv, l), d, out["U"])

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "_rat_margin.json"),
              "w", encoding="utf-8") as fh:
        json.dump(out, fh)

    for table in ("A_shipped", "A_narrow", "B_shipped", "B_narrow", "U"):
        entries = out[table]
        poles = [e for e in entries if e["pole"] or e["num"] is None]
        if poles:
            print("%-10s POLES %d of %d" % (table, len(poles), len(entries)))
            for e in poles[:5]:
                print("   ", e["piece"])
        good = [e for e in entries if e["num"] is not None]
        if good:
            worst = min(good, key=lambda e: Fraction(e["num"], e["den"]))
            dm = Fraction(worst["num"], worst["den"])
            print("%-10s n=%6d min d_min %.6e at %s sign %d depth %d leaves %d"
                  % (table, len(entries), float(dm), worst["piece"], worst["sign"],
                     worst["depth"], worst["leaves"]))


if __name__ == "__main__":
    main()
