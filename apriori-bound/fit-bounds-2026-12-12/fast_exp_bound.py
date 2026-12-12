#!/usr/bin/env python3
"""A priori bound on the fast region-B exponential's approximation error.

Paper D's Task B1.  The member is `RegionBHalfExp<RegionBExp::kFast>` in
`boys/boys_impl.hpp` at v5.0.0.  Above `kRegionBExpCheapFrom` its seed is

    t = 0.5 * 2^-k * p(r),   x = k ln2 + r,  |r| <= ln2/2,

with p the degree-10 reduced-argument polynomial and ln2 split into a head and
a tail.  This script bounds, in arb arithmetic at 256 bits:

  * delta_poly, the supremum over |r| <= ln2/2 + 2^-40 of |p(r) e^r - 1|,
    by Taylor models over 256 pieces with a Lagrange remainder bound;
  * delta_red, the reduction constant's contribution, kd_max * |head + tail
    - ln2|, with kd_max certified over the member's domain;
  * tau_exp(n, x) = 2 T(n, x) t delta / F0(x) in coefficient units, with
    T the ladder sensitivity from the source comment.  All factors except
    1/F0 are decreasing in x, so each cell's supremum is evaluated at its
    left endpoint with F0 at its right endpoint; the cell width is 1e-3.

The script writes `fast_exp_bound.json` beside itself and prints the numbers.
Run with `python -I fast_exp_bound.py`; set BOYS_SOURCE to the v5.0.0 tree.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE = Path(os.environ.get("BOYS_SOURCE", r"C:/Users/myaml/dev/_boys-v500"))
HEADER = SOURCE / "include" / "boys" / "boys_impl.hpp"

PAD = 1.0 + 1e-12          # upward pad on every floating upper bound
TAYLOR_DEGREE = 30
PIECES = 256

MEASURED_POLY = 4.458e-16   # the source comment's measured maximum

ctx.prec = 256


def up(value: arb) -> float:
    """A floating upper bound of an arb ball, padded upwards."""
    bound = float(value.upper())
    return math.nextafter(math.nextafter(bound, math.inf), math.inf) * PAD


def down(value: arb) -> float:
    """A floating lower bound of an arb ball, padded downwards."""
    bound = float(value.lower())
    return math.nextafter(math.nextafter(bound, -math.inf), -math.inf) / PAD


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_constants():
    text = HEADER.read_text(encoding="utf-8")
    coefficient_text = (HEADER.parent / "boys_coefficients.hpp").read_text(
        encoding="utf-8")

    def scalar(name, source=None):
        match = re.search(
            rf"{name}\s*=\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*;",
            source if source is not None else text)
        if match is None:
            raise SystemExit(f"{name} not found")
        return float(match.group(1))

    block = re.search(
        r"kRegionBExpReduced\[11\]\s*=\s*\{(.*?)\};", text, re.S)
    if block is None:
        raise SystemExit("kRegionBExpReduced not found")
    values = re.findall(
        r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", block.group(1))
    coefficients = [float(v) for v in values]
    if len(coefficients) != 11:
        raise SystemExit(f"expected 11 coefficients, found {len(coefficients)}")
    return {
        "coefficients": coefficients,
        "ln2_head": scalar("kRegionBExpLn2Head"),
        "ln2_tail": scalar("kRegionBExpLn2Tail"),
        "cheap_from": scalar("kRegionBExpCheapFrom"),
        "x0": scalar("kX0", coefficient_text),
        "flat_hi": scalar("kFlatHi", coefficient_text),
        "k_max_order": 32,
    }


def fraction(value: float) -> Fraction:
    return Fraction(value)


def derivative_tables(coefficients):
    """dcoef[j][m]: the coefficient of r^m in p^(j)(r), exact."""
    tables = []
    for j in range(len(coefficients)):
        row = []
        for m in range(len(coefficients) - j):
            row.append(Fraction(coefficients[m + j])
                       * (math.factorial(m + j) // math.factorial(m)))
        tables.append(row)
    return tables


def poly_derivative(table, x: arb) -> arb:
    value = arb(0)
    for coefficient in reversed(table):
        value = value * x + arb(coefficient.numerator) / arb(
            coefficient.denominator)
    return value


def polynomial_error(coefficients):
    """delta_poly: sup |p(r) e^r - 1| over |r| <= ln2/2 + 2^-40."""
    radius = Fraction(math.log(2.0)) / 2 + Fraction(2) ** -40
    tables = derivative_tables(coefficients)
    degree = len(coefficients) - 1
    worst_upper = 0.0
    worst_lower = 0.0
    worst_at = 0.0
    pieces = []
    for index in range(PIECES):
        a = -radius + 2 * radius * index / PIECES
        b = -radius + 2 * radius * (index + 1) / PIECES
        centre = (a + b) / 2
        half = (b - a) / 2
        c = arb(centre.numerator) / arb(centre.denominator)
        h = arb(half.numerator) / arb(half.denominator)
        exponential = c.exp()
        p_der = [poly_derivative(table, c) for table in tables]
        coefficients_taylor = []
        for k in range(TAYLOR_DEGREE + 1):
            if k == 0:
                value = p_der[0] * exponential - 1
            else:
                value = arb(0)
                for j in range(min(k, degree) + 1):
                    value += math.comb(k, j) * p_der[j] * exponential
                value /= math.factorial(k)
            coefficients_taylor.append(value)
        size = arb(0)
        power = arb(1)
        for value in coefficients_taylor:
            size += abs(value) * power
            power *= h
        # Remainder: |f^(K+1)| <= sum_j C(K+1,j) |p^(j)| e^r over the piece.
        reach = max(abs(a), abs(b))
        exponential_up = max(up((arb(a.numerator) / arb(a.denominator)).exp()),
                             up((arb(b.numerator) / arb(b.denominator)).exp()))
        remainder = Fraction(0)
        for j in range(degree + 1):
            derivative_bound = Fraction(0)
            power = Fraction(1)
            for m, coefficient in enumerate(tables[j]):
                derivative_bound += abs(coefficient) * power
                power *= reach
            remainder += (math.comb(TAYLOR_DEGREE + 1, j)
                          * derivative_bound)
        remainder = (float(remainder) * exponential_up
                     * float(half ** (TAYLOR_DEGREE + 1))
                     / math.factorial(TAYLOR_DEGREE + 1))
        remainder = math.nextafter(remainder, math.inf) * PAD
        upper = up(size) + remainder
        lower = max(0.0, down(abs(coefficients_taylor[0])) - remainder)
        if upper > worst_upper:
            worst_upper = upper
            worst_at = float(centre)
        worst_lower = max(worst_lower, lower)
        pieces.append({"from": float(a), "to": float(b), "upper": upper,
                       "lower": lower})
    return {
        "delta_poly_upper": worst_upper,
        "sampled_lower": worst_lower,
        "upper_at_r": worst_at,
        "radius": float(radius),
        "pieces": PIECES,
        "taylor_degree": TAYLOR_DEGREE,
        "measured_reference": MEASURED_POLY,
        "at_least_measured": worst_upper >= MEASURED_POLY,
        "ratio_to_measured": worst_upper / MEASURED_POLY,
        "piece_table": pieces,
    }


def reduction_term(constants):
    """kd_max * |head + tail - ln2|, certified."""
    head = arb(constants["ln2_head"])
    tail = arb(constants["ln2_tail"])
    difference = abs(head + tail - arb(2).log())
    bound = up(difference)
    # kd = nearest integer to x*log2e; x < 31 gives kd <= ceil(31/ln2) = 45.
    kd_max = math.ceil(constants["flat_hi"] / math.log(2.0))
    delta_red = kd_max * bound
    return {
        "ln2_constant_error": bound,
        "stated_source_bound": 4.0e-26,
        "within_stated_bound": bound <= 4.0e-26,
        "kd_max": kd_max,
        "delta_red": delta_red,
    }


def ladder_T(n: int, x: float) -> float:
    """T(n, x) from the source comment, positive-term double evaluation."""
    if n == 0:
        return 0.0
    term = 1.0 / (2.0 * x)
    total = term
    for l in range(n - 2, -1, -1):
        term *= (2 * l + 3) / (2.0 * x)
        total += term
    return total


def f0_lower(x: Fraction) -> float:
    """Lower bound of F0(x) = 0.5 sqrt(pi/x) erf(sqrt x), x > 0."""
    argument = arb(x.numerator) / arb(x.denominator)
    value = 0.5 * (arb.pi() / argument).sqrt() * argument.sqrt().erf()
    return down(value)


def propagation(constants, delta):
    """tau_exp(n, x) = 2 T(n, x) t delta / F0(x), sup over region B.

    The kernel calls the fast member only for kX0 <= x < kFlatHi.  Below kX0
    every region-A body calls the accurate member, so kRegionBExpCheapFrom is
    not the start of the certificate's domain.
    """
    step = Fraction(1, 1000)
    start = fraction(constants["x0"])
    end = fraction(constants["flat_hi"])
    edges = []
    x = start
    while x < end:
        edges.append(x)
        x += step
    edges.append(end)
    per_order = {}
    for n in range(constants["k_max_order"] + 1):
        best = {"value": 0.0, "x": float(start)}
        for index in range(len(edges) - 1):
            a = edges[index]
            b = edges[index + 1]
            af = float(a)
            t_value = float((-arb(af)).exp())  # e^{-a}; 2*T*t = T*e^{-a}
            t_upper = math.nextafter(t_value, math.inf) * PAD
            T = ladder_T(n, af) * PAD
            tau = T * t_upper * delta / f0_lower(b)
            if tau > best["value"]:
                best = {"value": tau, "x": af}
        per_order[n] = best
    overall = max(per_order.items(), key=lambda item: item[1]["value"])
    return {
        "cell_width": 1e-3,
        "delta_used": delta,
        "per_order": {str(n): per_order[n] for n in per_order},
        "overall": {"value": overall[1]["value"], "n": overall[0],
                    "x": overall[1]["x"]},
    }


def main():
    constants = parse_constants()
    polynomial = polynomial_error(constants["coefficients"])
    reduction = reduction_term(constants)
    delta = polynomial["delta_poly_upper"] + reduction["delta_red"]
    tau = propagation(constants, delta)
    out = {
        "what": (
            "A priori bound on the fast region-B exponential's approximation "
            "error, in coefficient units, for boys v5.0.0"),
        "source": {
            "path": "include/boys/boys_impl.hpp",
            "sha256": sha256(HEADER),
            "constants": constants,
        },
        "delta_poly": polynomial,
        "reduction": reduction,
        "delta_total": delta,
        "tau_exp": tau,
        "fp32_note": (
            "The fast member at the single lane is the double arithmetic "
            "rounded once to float, so its fit-level term is this one; the "
            "narrowing's half ulp belongs to the rounding model, not here."),
        "environment": {
            "python_flint": __import__("flint").__version__,
            "precision_bits": 256,
        },
    }
    target = HERE / "fast_exp_bound.json"
    with open(target, "w", encoding="utf-8") as handle:
        json.dump(out, handle, indent=1)
    print(f"delta_poly  {polynomial['delta_poly_upper']:.6e} "
          f"(sampled lower {polynomial['sampled_lower']:.6e}, "
          f"measured {MEASURED_POLY:.3e}, ratio "
          f"{polynomial['ratio_to_measured']:.3f})")
    print(f"ln2 constant error {reduction['ln2_constant_error']:.3e} "
          f"(stated 4.0e-26: {reduction['within_stated_bound']}), "
          f"kd_max {reduction['kd_max']}, delta_red "
          f"{reduction['delta_red']:.3e}")
    print(f"delta total {delta:.6e}")
    print(f"tau_exp overall {tau['overall']['value']:.6e} at "
          f"n={tau['overall']['n']}, x={tau['overall']['x']:.6f}")
    for n in (0, 8, 16, 24, 32):
        row = tau["per_order"][str(n)]
        print(f"  n={n:2d}  tau {row['value']:.6e}  at x={row['x']:.6f}")
    print("wrote", target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
