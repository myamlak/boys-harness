#!/usr/bin/env python3
"""A priori bounds on the region-A stored-fit errors (Paper D, Task B2).

For every stored polynomial the Chebyshev route can evaluate in region A, this
script bounds

    eps_fit = sup over the piece of |P(x) - F_n(x)| / F0(x),

with P the exact-real evaluation of the stored formula (coefficients taken as
the exact binary64 values) and F_n the true Boys function in arb at 256 bits.
The method is the one in the task brief:

  * evaluate e = P - F_n at M = deg + 25 Chebyshev points of the piece;
  * P has degree < M, so the interpolant of e is P minus the interpolant of
    F_n, and sup |I_M e| <= sum of the absolute Chebyshev coefficients;
  * the interpolation remainder is bounded by
      2 ((b - a)/4)^M / M! * max |F_n^(M)|,
    with max |F_n^(M)| <= 1/(2n + 2M + 1);
  * eps_fit <= (sum |c_k| + remainder) / F0(b), F0 decreasing.

Formulas built from a fitted seed carry their seed's eps through the exact
recurrence sensitivity:

  * tabulated band, downward: seed = order-32 fit, factor prod_{l=n}^{31}
    x/(l + 1/2) at x = threshold0;
  * extended band, ladder: seed = the extended F0 fit, factor
    prod_{l=1}^{n} (l - 1/2)/x at x = threshold[n] (decreasing in x).

The script also reads the measured archive and reports the largest
|P_by-order - P_by-argument| / F0 in region A, the fit-level difference the
certified bounds must cover.  Run with `python -I fit_bounds.py`; set
BOYS_SOURCE to the v5.0.0 tree and CELLS to a cell archive (optional).
"""

from __future__ import annotations

import csv
import json
import lzma
import math
import os
import re
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import region_a_g as ra           # noqa: E402  (parse helpers, mpmath dps only)

SOURCE = Path(os.environ.get("BOYS_SOURCE", r"C:/Users/myaml/dev/_boys-v500"))
INCLUDE = SOURCE / "include" / "boys"
CELLS = os.environ.get("CELLS")
TAYLOR_PAD = 25

ctx.prec = 256


def up(value: arb) -> float:
    bound = float(value.upper())
    return math.nextafter(math.nextafter(bound, math.inf), math.inf)


def down(value: arb) -> float:
    bound = float(value.lower())
    return math.nextafter(math.nextafter(bound, -math.inf), -math.inf)


def boys(n: int, x):
    """F_n(x) = 0.5 x^-(n+1/2) gamma(n+1/2, x), in arb."""
    argument = arb(x)
    return 0.5 * argument ** (-(arb(n) + arb(1) / 2)) * arb.gamma_lower(
        argument, arb(n) + arb(1) / 2)


def clenshaw(coefficients, t):
    b1 = arb(0)
    b2 = arb(0)
    for coefficient in reversed(coefficients[1:]):
        b1, b2 = 2 * t * b1 - b2 + arb(coefficient), b1
    return t * b1 - b2 + arb(coefficients[0])


def fit_bound(n: int, a: float, b: float, coefficients, mapping=None):
    """Certified eps_fit of one stored Chebyshev piece.

    [a, b] is the interval the bound covers; mapping is the polynomial's own
    design interval (default [a, b]).  The two differ only when the extended
    seed, designed on [xext, kX0], is bounded on a sub-cell.
    """
    map_a, map_b = mapping if mapping is not None else (a, b)
    degree = len(coefficients) - 1
    M = degree + TAYLOR_PAD
    thetas = [arb.pi() * (j + arb(1) / 2) / M for j in range(M)]
    values = []
    for theta in thetas:
        t = theta.cos()
        x = arb(a) + (arb(b) - arb(a)) * (t + 1) / 2
        u = 2 * (x - arb(map_a)) / (arb(map_b) - arb(map_a)) - 1
        values.append(clenshaw(coefficients, u) - boys(n, x))
    chebyshev = [arb(0)] * M
    for j, theta in enumerate(thetas):
        c1 = theta.cos()
        previous = arb(1)      # cos(0 * theta)
        current = c1           # cos(1 * theta)
        for k in range(M):
            chebyshev[k] += values[j] * previous
            previous, current = current, 2 * c1 * current - previous
    chebyshev = [2 * value / M for value in chebyshev]
    size = sum(abs(value) for value in chebyshev)
    width = arb(b) - arb(a)
    remainder = (2 * (width / 4) ** M
                 / arb(math.factorial(M))
                 / (2 * n + 2 * M + 1))
    f0_low = down(boys(0, arb(b)))
    epsilon = float((size + remainder).upper()) / f0_low
    return {
        "n": n, "from": float(a), "to": float(b), "degree": degree,
        "points": M,
        "sum_chebyshev": float(size.upper()),
        "remainder": float(remainder.upper()),
        "epsilon": epsilon,
    }


def parse_uniform(text, text_c):
    kflat = float(ra.sb.parse_scalar(text, "kFlatHi"))
    width = float(ra.sb.parse_scalar(text, "kFlatWidth"))
    intervals = int(re.search(r"kFlatIntervals = (\d+);", text).group(1))
    degree = ra.parse_ints(text, "kFlatDegs")[0]
    offsets = ra.parse_ints(text, "kFlatOffsets")
    coefficients = ra.parse_coeff(text_c, "kFlatCoeffs")
    return {"hi": kflat, "width": width, "intervals": intervals,
            "degree": degree, "offsets": offsets,
            "coefficients": coefficients}


def narrow_ranges(starts, n):
    return range(starts[n], starts[n + 1])


def main():
    text = (INCLUDE / "boys_coefficients.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_ship = (INCLUDE / "boys_coefficients_d_coarse_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_narrow = (INCLUDE / "boys_coefficients_d_narrow_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")
    text_uniform = (INCLUDE / "boys_coefficients_d_uniform_cheb.hpp").read_text(
        encoding="utf-8", errors="replace")

    kx0 = float(ra.sb.parse_scalar(text, "kX0"))
    xext = float(ra.sb.parse_scalar(text, "kExtendedBX0"))
    thresholds = ra.parse_coeff(text, "kTierThresholds")
    thr0 = float(thresholds[0])
    pieces = ra.parse_pieces(text, "kPieces")
    starts = ra.parse_ints(text, "kNarrowAPieceStart")
    narrow = ra.parse_pieces(text, "kNarrowAPieces")
    ship_coeffs = ra.parse_coeff(text_ship, "kCoeffs")
    narrow_coeffs = ra.parse_coeff(text_narrow, "kNarrowACoeffs")
    extended_coeffs = ra.parse_coeff(text, "kExtendedBcoeffs")
    extended_deg = int(re.search(r"kExtendedBDeg = (\d+);", text).group(1))
    uniform = parse_uniform(text, text_uniform)
    max_order = 32

    out = {
        "meta": {
            "what": "a priori bounds on the region-A stored-fit errors",
            "source": str(SOURCE),
            "boundaries": {"kX0": kx0, "extended_from": xext,
                           "threshold0": thr0,
                           "thresholds": thresholds},
            "method": (
                "Chebyshev interpolation of e = P - F_n at deg+25 points, "
                "sum |c_k| + 2((b-a)/4)^M/M!/(2n+2M+1), divided by F0(b)"),
            "environment": {"python_flint": __import__("flint").__version__,
                            "precision_bits": 256},
        },
        "pieces": {"shipped": [], "narrow": [], "uniform": [],
                   "extended": []},
    }

    # Region-B seed fits (F0 on [kX0, kFlatHi)): shipped one polynomial,
    # narrow one per piece.  The ladder from this seed has the sensitivity
    # prod (l - 1/2)/x, largest at x = kX0.
    kflat = float(ra.sb.parse_scalar(text, "kFlatHi"))
    b_ship_coeffs = ra.parse_coeff(text, "kBcoeffs")
    b_deg = int(re.search(r"kBDeg = (\d+);", text).group(1))
    b_edges = ra.parse_coeff(text, "kNarrowBEdges")
    b_narrow_coeffs = ra.parse_coeff(text, "kNarrowBcoeffs")
    b_narrow_deg = int(re.search(r"kNarrowBDeg = (\d+);", text).group(1))
    region_b = {
        "shipped": [fit_bound(0, kx0, kflat,
                              b_ship_coeffs[:b_deg + 1])],
        "narrow": [
            fit_bound(0, a, b, b_narrow_coeffs[i * (b_narrow_deg + 1):
                                               (i + 1) * (b_narrow_deg + 1)])
            for i, (a, b) in enumerate(zip(b_edges[:-1], b_edges[1:]))
        ],
    }
    for partition, rows in region_b.items():
        for index, row in enumerate(rows):
            row["partition"] = "regionB-" + partition
            row["piece"] = index
    out["region_b_seed"] = region_b
    out["region_b_ladder"] = {}
    for n in range(max_order + 1):
        factor = 1.0
        for l in range(1, n + 1):
            factor *= (l - 0.5) / kx0
        factor *= 1.0 + 1e-12
        seed_max = max(max(row["epsilon"] for row in rows)
                       for rows in region_b.values())
        out["region_b_ladder"][str(n)] = {
            "factor": factor, "epsilon": seed_max * factor,
            "seed_epsilon": seed_max,
        }

    # Shipped pieces: two per order.
    for n in range(max_order + 1):
        for half in (0, 1):
            a, b, degree, offset = pieces[2 * n + half]
            bound = fit_bound(n, a, b,
                              ship_coeffs[offset:offset + degree + 1])
            bound["partition"], bound["piece"] = "shipped", half
            out["pieces"]["shipped"].append(bound)

    # Narrow pieces: the per-order ranges.
    for n in range(max_order + 1):
        for index in narrow_ranges(starts, n):
            a, b, degree, offset = narrow[index]
            bound = fit_bound(n, a, b,
                              narrow_coeffs[offset:offset + degree + 1])
            bound["partition"] = "narrow"
            bound["piece"] = int(index)
            out["pieces"]["narrow"].append(bound)

    # Uniform pieces: every order on every interval up to kFlatHi (the
    # uniform partition serves all orders by its own fit across the flat
    # range, so region B's uniform fits are option-dependent too).
    count = 0
    for iv in range(uniform["intervals"]):
        a = iv * uniform["width"]
        b = (iv + 1) * uniform["width"]
        if a >= kflat:
            break
        for n in range(max_order + 1):
            base = uniform["offsets"][iv] + n * (uniform["degree"] + 1)
            coefficients = uniform["coefficients"][
                base:base + uniform["degree"] + 1]
            bound = fit_bound(n, a, b, coefficients)
            bound["partition"], bound["piece"] = "uniform", iv
            out["pieces"]["uniform"].append(bound)
            count += 1
    print(f"uniform pieces below kFlatHi: {count}")

    # Extended seed fit on [xext, kX0).  The ladder is used at x >= thr[n],
    # so the seed error is bounded on sub-cells: a smaller piece gives a
    # tighter local error, and the ladder factor is evaluated at the cell's
    # left edge (it decreases in x).
    cell_edges = [xext, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0,
                  10.0, 11.0, kx0]
    extended_cells = []
    for a, b in zip(cell_edges[:-1], cell_edges[1:]):
        bound = fit_bound(0, a, b, extended_coeffs[:extended_deg + 1],
                          mapping=(xext, kx0))
        bound["partition"], bound["piece"] = "extended", len(extended_cells)
        extended_cells.append(bound)
    out["pieces"]["extended"] = extended_cells
    seed = max(extended_cells, key=lambda row: row["epsilon"])

    by = {}
    for partition in ("shipped", "narrow", "uniform"):
        rows = out["pieces"][partition]
        by[partition] = {}
        for row in rows:
            key = row["n"]
            current = by[partition].get(key)
            if current is None or row["epsilon"] > current["epsilon"]:
                by[partition][key] = row
    out["direct_max"] = {
        partition: max(rows.values(), key=lambda row: row["epsilon"])
        for partition, rows in by.items() if rows
    }

    # Downward formula: seed = order-32 shipped/narrow fit on the piece that
    # covers the tabulated band, propagated at x = threshold0.
    downward = {}
    for partition in ("shipped", "narrow"):
        seed_piece = min(
            (row for row in out["pieces"][partition]
             if row["n"] == max_order and row["from"] <= thr0 <= row["to"]),
            key=lambda row: abs(row["to"] - row["from"]))
        factors = {}
        for n in range(max_order + 1):
            product = 1.0
            for l in range(n, max_order):
                product *= thr0 / (l + 0.5)
            product *= 1.0 + 1e-12
            factors[str(n)] = product
            downward.setdefault(str(n), {})[partition] = {
                "factor": product,
                "epsilon": seed_piece["epsilon"] * product,
                "seed_piece": seed_piece["piece"],
                "seed_epsilon": seed_piece["epsilon"],
            }
    out["tabulated_downward"] = downward

    # Extended ladder: seed error on each extended cell, factor at the cell's
    # left edge (>= threshold[n]); the worst cell bounds the order.
    ladder = {}
    for n in range(max_order + 1):
        domain = max(float(thresholds[n]), thr0)
        best = None
        for cell in extended_cells:
            if cell["to"] <= domain:
                continue
            left = max(cell["from"], domain)
            product = 1.0
            for l in range(1, n + 1):
                product *= (l - 0.5) / left
            product *= 1.0 + 1e-12
            value = cell["epsilon"] * product
            if best is None or value > best["epsilon"]:
                best = {"factor": product, "epsilon": value,
                        "from_x": left, "cell_from": cell["from"],
                        "cell_to": cell["to"],
                        "cell_epsilon": cell["epsilon"]}
        ladder[str(n)] = {
            "factor": best["factor"], "epsilon": best["epsilon"],
            "from_x": best["from_x"], "cell": [best["cell_from"],
                                               best["cell_to"]],
            "cell_epsilon": best["cell_epsilon"],
            "served_in_region_a": domain < kx0,
        }
    out["extended_ladder"] = ladder

    # tau_pack: the largest fit-level error any region-A configuration of the
    # Chebyshev route can carry.
    candidates = []
    for partition, row in out["direct_max"].items():
        if partition == "uniform":
            # Uniform fits are used directly across region A, but the entry's
            # domain already lies in region A.
            pass
        candidates.append((row["epsilon"], "direct/" + partition, row))
    for n, row in downward.items():
        for partition, entry in row.items():
            candidates.append((entry["epsilon"],
                               f"downward/{partition}/n={n}", entry))
    for n, row in ladder.items():
        if row["served_in_region_a"]:
            candidates.append((row["epsilon"], f"ladder/n={n}", row))
    for partition, rows in region_b.items():
        best = max(rows, key=lambda row: row["epsilon"])
        candidates.append((best["epsilon"], "regionB-seed/" + partition,
                           best))
    for n, row in out["region_b_ladder"].items():
        candidates.append((row["epsilon"], f"regionB-ladder/n={n}", row))
    tau = max(candidates, key=lambda item: item[0])
    out["tau_pack"] = {"value": tau[0], "at": tau[1],
                       "candidates": sorted(
                           ((float(value), label) for value, label, _ in
                            candidates), reverse=True)[:10]}

    # Measured packing difference in region A, if a cell archive is given.
    measured = None
    if CELLS:
        measured = measured_packing_difference(CELLS, kx0)
    out["measured_packing_difference"] = measured

    target = HERE / "fit_bounds.json"
    with open(target, "w", encoding="utf-8") as handle:
        json.dump(out, handle, indent=1)
    print(f"tau_pack {tau[0]:.6e} at {tau[1]}")
    print("direct maxima:", {partition: row["epsilon"]
                             for partition, row in out["direct_max"].items()})
    print("downward n=0:", {p: round(e["epsilon"], 18)
                            for p, e in downward["0"].items()})
    print("downward n=32:", {p: round(e["epsilon"], 18)
                             for p, e in downward["32"].items()})
    print("ladder worst:",
          max((e["epsilon"], n) for n, e in ladder.items()))
    if measured:
        print("measured max |orders-arguments|/F0:", measured["max"])
    print("wrote", target)
    return 0


def measured_packing_difference(path, kx0):
    """Largest |P_by-order - P_by-argument| / F0 in region A, fp64."""
    values = {}
    f0 = {}
    with lzma.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["precision"] != "fp64" or row["route"] != "chebyshev":
                continue
            x = float(row["x"])
            if not (0.0 < x < kx0):
                continue
            key = (int(row["n"]), row["x_nominal"], row["partition"],
                   row["scheme"], row["form"], row["exp"])
            values.setdefault(key, {})[row["pack"]] = float(row["value"])
            if row["n"] == "0" and row["pack"] == "arguments":
                f0[key] = float(row["f0"])
    worst = {"ratio": 0.0}
    differences = []
    for key, pair in values.items():
        if "orders" not in pair or "arguments" not in pair:
            continue
        n, x, partition, scheme, form, exp = key
        base = float(f0.get(key, 0.0))
        if base <= 0.0:
            continue
        difference = abs(pair["orders"] - pair["arguments"]) / base
        differences.append((difference, n, x, partition))
        if difference > worst["ratio"]:
            worst = {"ratio": difference, "n": n, "x_nominal": x,
                     "partition": partition}
    differences.sort(reverse=True)
    return {
        "max": {"ratio": worst.get("ratio"), "n": worst.get("n"),
                "x_nominal": worst.get("x_nominal"),
                "partition": worst.get("partition")},
        "top": [{"ratio": d[0], "n": d[1], "x_nominal": d[2],
                 "partition": d[3]} for d in differences[:10]],
        "pairs": len(differences),
    }


if __name__ == "__main__":
    raise SystemExit(main())
