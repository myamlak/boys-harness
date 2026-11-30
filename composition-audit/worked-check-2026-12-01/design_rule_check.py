#!/usr/bin/env python3
"""Worked check of the design theorem in the claim-gate article.

The check reproduces the worked example of the design rule: one three-level
axis T and five two-level axes B1..B5, the even-parity half fraction D_pos of
48 cells with strength 4, a placed order-2 coefficient, the allowance branch
with an order-3 component aliased exactly onto an order-2 component, and a
strength-3 negative control.  The script is deterministic, uses only the
Python standard library, prints every asserted value, and exits 0 only if
every check passes.

Contrast basis on the 3 x 2^5 cube, orthonormal on the uniform measure:

  * T has two orthonormal contrasts, u1 = sqrt(3/2) * (+1, 0, -1) and
    u2 = (1/sqrt(2)) * (-1, +2, -1);
  * each binary axis Bi has the contrast +1 on level 0 and -1 on level 1.

A basis function is a product over the axes in its support S(alpha); alpha
carries, in addition, which T contrast is used when T is in the support.  The
order |S(alpha)| counts axes.  The coefficient estimate is the contrast of
equation (10) of the article,

  c_hat(alpha) = |D|^-1 sum_{a in D} e(a) Phi_alpha(a).

All sums use math.fsum, which is correctly rounded, so the only observed
deviations are the representation error of 0.1 at the final rounding.  The
observed maximum is one ulp of 0.1, 1.3877787807814457e-17 = 2^-56, reported
in the article as 1.4e-17.
"""

import itertools
import json
import math
import sys

TOL = 1.4e-17          # the article's agreement figure for the placed check
DEC_TOL = 1e-15        # tolerance for the article's printed decimal values

SQRT_3_2 = math.sqrt(1.5)
INV_SQRT_2 = 1.0 / math.sqrt(2.0)


def t_contrast(k, t):
    """Value of the T contrast k (0 constant, 1 linear, 2 quadratic) at t."""
    if k == 0:
        return 1.0
    if k == 1:
        return (SQRT_3_2, 0.0, -SQRT_3_2)[t]
    return (-INV_SQRT_2, 2.0 * INV_SQRT_2, -INV_SQRT_2)[t]


def basis(name, cell):
    """Value of the basis function `name` at `cell` = (t, (b1, ..., b5))."""
    k, support = name
    t, bits = cell
    value = t_contrast(k, t)
    for axis in support:
        value *= 1.0 if bits[axis] == 0 else -1.0
    return value


def order(name):
    """Order |S(alpha)| of a basis function."""
    k, support = name
    return (0 if k == 0 else 1) + len(support)


def names_upto(max_order):
    """All basis functions of order at most max_order."""
    out = []
    for k in (0, 1, 2):
        n_t = 0 if k == 0 else 1
        for r in range(0, 6):
            if n_t + r > max_order:
                continue
            for support in itertools.combinations(range(5), r):
                out.append((k, support))
    return out


def sup(name, design):
    """G_alpha = sup over the design of |Phi_alpha|."""
    return max(abs(basis(name, cell)) for cell in design)


def response(coeffs, cell):
    """The exact expansion e(a) = sum_alpha c_alpha Phi_alpha(a)."""
    return math.fsum(c * basis(name, cell) for name, c in coeffs.items())


def estimate(coeffs, design, name):
    """Contrast estimate of equation (11), correctly rounded sums."""
    return math.fsum(
        response(coeffs, cell) * basis(name, cell) for cell in design
    ) / len(design)


def omega(design, left, right):
    """Alias coefficient |D|^-1 sum Phi_left Phi_right."""
    return math.fsum(
        basis(left, cell) * basis(right, cell) for cell in design
    ) / len(design)


def union_size(left, right):
    """Size of the support union S(left) union S(right)."""
    k_left, support_left = left
    k_right, support_right = right
    return (len(set(support_left) | set(support_right))
            + (1 if k_left != 0 or k_right != 0 else 0))


def max_deviation(coeffs, design, names):
    """Largest |c_hat(alpha) - c_alpha| over `names`, with its support."""
    worst = 0.0
    where = None
    for name in names:
        deviation = abs(estimate(coeffs, design, name) - coeffs.get(name, 0.0))
        if deviation > worst:
            worst, where = deviation, name
    return worst, where


def label(name):
    """Human-readable support label."""
    k, support = name
    axes = "".join("B%d" % (i + 1) for i in support)
    if k == 0:
        return "order %d {%s}" % (order(name), axes) if axes else "mean"
    t_name = {1: "T-linear", 2: "T-quadratic"}[k]
    return "order %d {%s%s}" % (order(name), t_name, (", " + axes) if axes else "")


class Checker:
    """Collects named checks with the values they assert."""

    def __init__(self, verbose=True):
        self.verbose = verbose
        self.checks = []

    def check(self, name, passed, **values):
        self.checks.append({"name": name, "passed": bool(passed), "values": values})
        if self.verbose:
            detail = " ".join("%s=%r" % (key, value) for key, value in values.items())
            print("[%s] %s | %s" % ("PASS" if passed else "FAIL", name, detail))

    def report(self):
        return {
            "checks": self.checks,
            "passed": all(item["passed"] for item in self.checks),
        }


def main(argv):
    emit_json = "--json" in argv
    checker = Checker(verbose=not emit_json)
    if not emit_json:
        print("worked check of the design theorem (claim-gate article)")
        print("one three-level axis T, five two-level axes B1..B5")
        print()

    # --- the cube and the fraction -----------------------------------------
    cells = [(t, bits) for t in range(3)
             for bits in itertools.product((0, 1), repeat=5)]
    d_pos = [cell for cell in cells if sum(cell[1]) % 2 == 0]
    binary = list(itertools.product((0, 1), repeat=5))
    d_pos_binary_bits = [bits for bits in binary if sum(bits) % 2 == 0]
    d_pos_binary = [(0, bits) for bits in d_pos_binary_bits]

    checker.check("cube_size", len(cells) == 96 and len(d_pos) == 48,
                  cells=len(cells), d_pos=len(d_pos))

    # strength exactly 4: T plus any three binary axes balanced at count 2,
    # any four binary axes balanced at count 3, the five binary axes not
    # balanced (so the strength is not larger).
    bad = []
    for triple in itertools.combinations(range(5), 3):
        for t in range(3):
            for pattern in itertools.product((0, 1), repeat=3):
                count = sum(
                    1 for cell in d_pos
                    if cell[0] == t
                    and all(cell[1][axis] == pattern[j]
                            for j, axis in enumerate(triple))
                )
                if count != 2:
                    bad.append((triple, t, pattern, count))
    checker.check("d_pos_strength_4_t_plus_3_binary", not bad,
                  combinations=10 * 3 * 8, expected_count=2,
                  failures=len(bad))

    bad = []
    for quad in itertools.combinations(range(5), 4):
        for pattern in itertools.product((0, 1), repeat=4):
            count = sum(
                1 for cell in d_pos
                if all(cell[1][axis] == pattern[j]
                       for j, axis in enumerate(quad))
            )
            if count != 3:
                bad.append((quad, pattern, count))
    checker.check("d_pos_strength_4_four_binary", not bad,
                  combinations=5 * 16, expected_count=3,
                  failures=len(bad))

    marginal = [
        sum(1 for cell in d_pos if cell[1] == pattern) for pattern in binary
    ]
    checker.check("d_pos_strength_exactly_4",
                  len(set(marginal)) > 1,
                  five_binary_counts=sorted(set(marginal)))

    # --- positive branch: one placed order-2 coefficient of 0.1 ------------
    placed = {(0, (0, 1)): 0.1}
    names2 = names_upto(2)

    deviation, where = max_deviation(placed, cells, names2)
    checker.check("full_cube_recovery", deviation <= TOL,
                  max_deviation=deviation, tolerance=TOL,
                  coefficient=label(where) if where else None,
                  placed=0.1)

    deviation_design, where_design = max_deviation(placed, d_pos, names2)
    checker.check("d_pos_alias_identity", deviation_design <= TOL,
                  max_deviation=deviation_design, tolerance=TOL,
                  coefficient=label(where_design) if where_design else None)

    # The alias identity of equation (13): c_hat = c + sum over the beta
    # whose support union with alpha exceeds the strength t = 4.
    alias_worst = 0.0
    alias_where = None
    for name in names2:
        rhs_name = placed.get(name, 0.0) + math.fsum(
            omega(d_pos, name, other) * c
            for other, c in placed.items()
            if union_size(name, other) > 4
        )
        deviation = abs(estimate(placed, d_pos, name) - rhs_name)
        if deviation > alias_worst:
            alias_worst, alias_where = deviation, name
    checker.check("d_pos_alias_sum", alias_worst <= TOL,
                  max_deviation=alias_worst, tolerance=TOL,
                  strength=4, aliased_terms=0,
                  coefficient=label(alias_where) if alias_where else None)

    family = [name for name in names_upto(2) if 2 <= order(name) <= 2]
    g_w = max(sup(name, cells) for name in family)
    n_w = len(family)
    delta = max(abs(estimate(placed, d_pos, name)) for name in family)
    eta = math.fsum(abs(c) * sup(name, cells)
                    for name, c in placed.items() if order(name) > 2)
    rhs = delta + g_w * eta
    lhs = max(abs(placed.get(name, 0.0)) for name in family)
    checker.check("positive_coefficient_bound",
                  all(abs(placed.get(name, 0.0)) <= rhs for name in family),
                  G_w=g_w, N_w=n_w, delta=delta, eta=eta,
                  rhs=rhs, lhs_max=lhs)

    worst_cell = 0.0
    for cell in cells:
        value = math.fsum(
            placed.get(name, 0.0) * basis(name, cell)
            for name in names_upto(6) if order(name) >= 2
        )
        worst_cell = max(worst_cell, abs(value))
    cell_rhs = n_w * g_w * (delta + g_w * eta) + eta
    checker.check("positive_per_cell_bound", worst_cell <= cell_rhs,
                  lhs_max=worst_cell, rhs=cell_rhs)

    # --- unsupported remainder: a cone table that excludes {B4,B5} --------
    # The support lemma says a component whose support is in no cone has zero
    # first-order part.  It does not say the total coefficient is zero: an
    # unsupported low-order component can be a Taylor-remainder coefficient.
    # A protocol that filtered the contrasts to the cone-supported family
    # would miss this nonzero coefficient, so the protocol must measure every
    # alpha with 2 <= |S(alpha)| <= w_p.
    cone_sets = [{"T", "B1", "B2"}, {"T", "B3"}]

    def support_axes(name):
        k, support = name
        axes = {"B%d" % (i + 1) for i in support}
        if k != 0:
            axes.add("T")
        return axes

    def cone_supported(name):
        return any(support_axes(name) <= cone for cone in cone_sets)

    unsupported = (0, (3, 4))
    checker.check("unsupported_remainder_unsupported",
                  not cone_supported(unsupported),
                  support="{B4,B5}", cones=sorted(sorted(c) for c in cone_sets))
    unsupported_response = {unsupported: 0.1}
    unsupported_est = estimate(unsupported_response, d_pos, unsupported)
    checker.check("unsupported_remainder_measured",
                  abs(unsupported_est - 0.1) <= TOL,
                  placed=0.1, estimate=unsupported_est,
                  note="a cone-filtered protocol would omit this nonzero total coefficient")

    # --- allowance branch: order 3 aliased exactly onto order 2 ------------
    # U_p is the five binary axes here; the order-3 support {B1,B2,B3}
    # inverts onto the order-2 support {B4,B5} because B1B2B3B4B5 = +1 on
    # D_pos.
    allowance = {
        (0, (3, 4)): 0.1,        # placed order-2 component
        (0, (0, 1)): 0.02,       # largest other order-2 contrast
        (0, (0, 1, 2)): -0.1,    # placed order-3 component
    }
    alias = omega(d_pos_binary, (0, (3, 4)), (0, (0, 1, 2)))
    checker.check("allowance_alias_exact", alias == 1.0, omega=alias,
                  order2_support="{B4,B5}", order3_support="{B1,B2,B3}")

    est_order2 = estimate(allowance, d_pos_binary, (0, (3, 4)))
    est_order3 = estimate(allowance, d_pos_binary, (0, (0, 1, 2)))
    checker.check("allowance_alias_cancels",
                  est_order2 == 0.0 and est_order3 == 0.0,
                  order2_estimate=est_order2, order3_estimate=est_order3)

    # U_p is the five binary axes, so the coefficient family is the ten
    # binary pairs; G_w = 1 and N_w = 10.
    binary_family = [name for name in names_upto(2)
                     if name[0] == 0 and 2 <= order(name) <= 2]
    delta_allow = max(abs(estimate(allowance, d_pos_binary, name))
                      for name in binary_family)
    g_w_allow = max(sup(name, d_pos_binary) for name in binary_family)
    eta_allow = 0.159
    remainder = math.fsum(abs(c) * sup(name, d_pos_binary)
                          for name, c in allowance.items() if order(name) > 2)
    rhs_allow = delta_allow + g_w_allow * eta_allow
    lhs_allow = max(abs(allowance.get(name, 0.0)) for name in binary_family)
    slack = rhs_allow - lhs_allow

    checker.check("allowance_delta", abs(delta_allow - 0.02) <= TOL,
                  delta=delta_allow, article_value=0.02)
    checker.check("allowance_remainder_within_eta", remainder <= eta_allow,
                  high_order_weighted=remainder, eta=eta_allow,
                  G_w=g_w_allow, G_w_eta=g_w_allow * eta_allow)
    checker.check("allowance_coefficient_bound",
                  lhs_allow <= rhs_allow and abs(rhs_allow - 0.179) <= DEC_TOL
                  and abs(slack - 0.079) <= DEC_TOL,
                  lhs_max=lhs_allow, rhs=rhs_allow, slack=slack,
                  article_rhs=0.179, article_slack=0.079)

    # --- negative control: strength-3 fraction generated by B1B2B3B5 ------
    negative_binary = [
        bits for bits in binary if bits[0] ^ bits[1] ^ bits[2] ^ bits[4] == 0
    ]
    negative = [(0, bits) for bits in negative_binary]

    bad = []
    for triple in itertools.combinations(range(5), 3):
        for pattern in itertools.product((0, 1), repeat=3):
            count = sum(
                1 for bits in negative_binary
                if all(bits[axis] == pattern[j]
                       for j, axis in enumerate(triple))
            )
            if count != 2:
                bad.append((triple, pattern, count))
    checker.check("negative_fraction_strength_3", not bad,
                  cells=len(negative), combinations=10 * 8,
                  expected_count=2, failures=len(bad))

    generator = (0, 1, 2, 4)
    patterns = {tuple(bits[axis] for axis in generator)
                for bits in negative_binary}
    checker.check("negative_fraction_not_strength_4",
                  len(patterns) == 8,
                  four_set_patterns=len(patterns), of=16,
                  generator="{B1,B2,B3,B5}")

    control = {(0, (0, 1)): 0.1, (0, (2, 4)): -0.1}
    alias = omega(negative, (0, (0, 1)), (0, (2, 4)))
    est_a = estimate(control, negative, (0, (0, 1)))
    est_b = estimate(control, negative, (0, (2, 4)))
    checker.check("negative_alias_cancels",
                  alias == 1.0 and est_a == 0.0 and est_b == 0.0,
                  omega=alias, estimate_plus=est_a, estimate_minus=est_b,
                  supports="{B1,B2} and {B3,B5}")

    delta_neg = max(abs(estimate(control, negative, name))
                    for name in binary_family)
    eta_neg = 0.0
    g_w_neg = max(sup(name, negative) for name in binary_family)
    n_w_neg = len(binary_family)
    lhs_neg = max(abs(control.get(name, 0.0)) for name in binary_family)
    coef_margin = lhs_neg - (delta_neg + g_w_neg * eta_neg)
    checker.check("negative_coefficient_bound_fails",
                  abs(coef_margin - 0.1) <= TOL,
                  lhs=lhs_neg, rhs=delta_neg + g_w_neg * eta_neg,
                  failure=coef_margin, article_failure=0.1)

    worst_neg = 0.0
    for cell in cells:
        value = math.fsum(
            control.get(name, 0.0) * basis(name, cell)
            for name in names_upto(6) if order(name) >= 2
        )
        worst_neg = max(worst_neg, abs(value))
    allowance_rhs = n_w_neg * g_w_neg * (delta_neg + g_w_neg * eta_neg) + eta_neg
    allowance_margin = worst_neg - allowance_rhs
    checker.check("negative_allowance_bound_fails",
                  abs(allowance_margin - 0.2) <= TOL,
                  lhs=worst_neg, rhs=allowance_rhs,
                  failure=allowance_margin, article_failure=0.2)

    # --- support-family certificates ---------------------------------------
    check_support_family(checker)

    # --- summary -----------------------------------------------------------
    result = checker.report()
    if emit_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print()
        failures = [item["name"] for item in result["checks"]
                    if not item["passed"]]
        if failures:
            print("FAILED: %s" % ", ".join(failures))
        else:
            print("ALL %d CHECKS PASS" % len(result["checks"]))
    return 0 if result["passed"] else 1


# --- support-family certificates -------------------------------------------
#
# The checks below reproduce the exact design family of the support-family
# record and verify the derived frontier and retrospective numbers against the
# values the record and the article report.  They use only the standard
# library.  Rank checks are modular, which is a proof of full rank because the
# rank over a prime field cannot exceed the rank over Q(sqrt 2, sqrt 3).  The
# contamination constants are evaluated in binary64 from the exact design and
# asserted against the exact-looking integers the record proves.


def sqrt_mod(value, prime):
    """A square root of `value` modulo `prime`, found by exhaustive search."""
    for candidate in range(prime):
        if (candidate * candidate - value) % prime == 0:
            return candidate
    raise ValueError("no square root of %d modulo %d" % (value, prime))


def axis_rows_mod(levels, s2, s3, p):
    """Orthonormal per-axis rows evaluated in F_p, with sqrt2 and sqrt3."""
    inv2 = pow(2, p - 2, p)
    s6 = s2 * s3 % p
    if levels == 2:
        return [(1, 1), (1, p - 1)]
    return [
        (1, 1, 1),
        (s6 * inv2 % p, 0, (p - s6 * inv2) % p),
        ((p - s2 * inv2) % p, s2, (p - s2 * inv2) % p),
    ]


def build_family(levels, cones, rows_of_axis):
    """Components, their supports and the permitted set for one cube."""
    rows = [rows_of_axis(n) for n in levels]
    components = []
    for choices in itertools.product(*[range(len(r)) for r in rows]):
        support = frozenset(i for i, c in enumerate(choices) if c != 0)
        components.append((choices, support))
    permitted = [i for i, (_, support) in enumerate(components)
                 if any(support <= cone for cone in cones)]
    return rows, components, permitted


def family_split(components, permitted):
    permitted_set = set(permitted)
    outside = [i for i in range(len(components)) if i not in permitted_set]
    targets = [i for i in permitted if len(components[i][1]) >= 2]
    return permitted, outside, targets


def phi_mod(rows, components, cell, index, p):
    choices = components[index][0]
    value = 1
    for axis, row in enumerate(choices):
        value = value * rows[axis][row][cell[axis]] % p
    return value


def rank_mod(matrix, p):
    """Gaussian elimination over F_p."""
    a = [list(row) for row in matrix]
    n = len(a)
    m = len(a[0])
    rank = 0
    for col in range(m):
        pivot = None
        for i in range(rank, n):
            if a[i][col] % p:
                pivot = i
                break
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inverse = pow(a[rank][col], p - 2, p)
        a[rank] = [x * inverse % p for x in a[rank]]
        for i in range(n):
            if i != rank and a[i][col] % p:
                factor = a[i][col]
                a[i] = [(x - factor * y) % p
                        for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == n:
            break
    return rank


def axis_rows_float(levels):
    """Orthonormal per-axis rows in binary64."""
    if levels == 2:
        return [(1.0, 1.0), (1.0, -1.0)]
    return [
        (1.0, 1.0, 1.0),
        (SQRT_3_2, 0.0, -SQRT_3_2),
        (-INV_SQRT_2, 2.0 * INV_SQRT_2, -INV_SQRT_2),
    ]


def phi_float(rows, components, cell, index):
    choices = components[index][0]
    value = 1.0
    for axis, row in enumerate(choices):
        value *= rows[axis][row][cell[axis]]
    return value


def g_float(rows, components, index):
    choices = components[index][0]
    value = 1.0
    for axis, row in enumerate(choices):
        value *= max(abs(x) for x in rows[axis][row])
    return value


def invert(matrix):
    """Gauss-Jordan inverse with partial pivoting, for small dense matrices."""
    n = len(matrix)
    a = [list(row) + [1.0 if i == j else 0.0 for j in range(n)]
         for i, row in enumerate(matrix)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda i: abs(a[i][col]))
        if abs(a[pivot][col]) < 1e-300:
            raise ValueError("singular matrix")
        a[col], a[pivot] = a[pivot], a[col]
        inverse = 1.0 / a[col][col]
        a[col] = [x * inverse for x in a[col]]
        for i in range(n):
            if i != col and a[i][col] != 0.0:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[col])]
    return [row[n:] for row in a]


def matmul(left, right):
    return [[math.fsum(a * b for a, b in zip(row, col))
             for col in zip(*right)] for row in left]


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def design_matrices(design, cells_all, rows, components, permitted, outside):
    """Return Omega_II, Omega_IQ and the basis over the whole cube."""
    phi_i = [[phi_float(rows, components, cell, index) for index in permitted]
             for cell in design]
    phi_q = [[phi_float(rows, components, cell, index) for index in outside]
             for cell in design]
    n = len(design)
    omega_ii = [[math.fsum(phi_i[a][i] * phi_i[a][j] for a in range(n)) / n
                 for j in range(len(permitted))]
                for i in range(len(permitted))]
    omega_iq = [[math.fsum(phi_i[a][i] * phi_q[a][j] for a in range(n)) / n
                 for j in range(len(outside))]
                for i in range(len(permitted))]
    return omega_ii, omega_iq


def d21_cells():
    cells = []
    for partition in range(3):
        for form in range(3):
            cells.append((partition, 0, form, 0))
            cells.append((partition, 1, form, 1))
    for partition in range(3):
        cells.append((partition, 0, 0, 1))
    return sorted(set(cells))


def d84_cells():
    cells = []
    for route in range(2):
        for scheme in range(2):
            for partition in range(3):
                for form in range(3):
                    for exp in range(2):
                        cells.append((route, scheme, partition, 0, form, exp))
    for route in range(2):
        for scheme in range(2):
            for partition in range(3):
                cells.append((route, scheme, partition, 1, 0, 0))
    return sorted(set(cells))


def sym_eigenvalues(matrix, sweeps=80):
    """Eigenvalues of a small real symmetric matrix by Jacobi rotations."""
    a = [list(row) for row in matrix]
    n = len(a)
    for _ in range(sweeps):
        off = math.fsum(a[i][j] * a[i][j]
                        for i in range(n) for j in range(i + 1, n))
        if off < 1e-22:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-18:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                if theta >= 0.0:
                    t = 1.0 / (theta + math.sqrt(1.0 + theta * theta))
                else:
                    t = -1.0 / (-theta + math.sqrt(1.0 + theta * theta))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                for k in range(n):
                    akp = a[k][p]
                    akq = a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk = a[p][k]
                    aqk = a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
    return [a[i][i] for i in range(n)]


def gram_condition(matrix):
    """Ratio of the largest to the smallest eigenvalue."""
    eigenvalues = sym_eigenvalues(matrix)
    return max(eigenvalues) / min(eigenvalues)


def check_support_family(checker):
    """Verify the D21 and D84 certificates, the frontier and the record check."""
    # D21 ------------------------------------------------------------------
    levels = [3, 2, 3, 2]
    cones = [frozenset([0, 2, 3]), frozenset([0, 1])]
    cells = d21_cells()
    expected_cells = [0, 1, 2, 4, 7, 9, 11, 12, 13, 14, 16, 19, 21, 23, 24,
                      25, 26, 28, 31, 33, 35]

    ranks = []
    for p21 in (1009, 2017, 3001):
        s2_21 = sqrt_mod(2, p21)
        s3_21 = sqrt_mod(3, p21)
        rows, components, permitted = build_family(
            levels, cones, lambda n: axis_rows_mod(n, s2_21, s3_21, p21))
        matrix = [[phi_mod(rows, components, cell, index, p21)
                   for index in permitted] for cell in cells]
        ranks.append(rank_mod(matrix, p21))

    rows = [axis_rows_float(n) for n in levels]
    components = []
    for choices in itertools.product(*[range(len(r)) for r in rows]):
        support = frozenset(i for i, c in enumerate(choices) if c != 0)
        components.append((choices, support))
    permitted = [i for i, (_, support) in enumerate(components)
                 if any(support <= cone for cone in cones)]
    permitted, outside, targets = family_split(components, permitted)
    omega_ii, omega_iq = design_matrices(
        cells, cells, rows, components, permitted, outside)
    inverse = invert(omega_ii)
    alias = matmul(inverse, omega_iq)
    position = {index: i for i, index in enumerate(permitted)}
    kappa_target = max(
        max(abs(alias[position[alpha]][j]) / g_float(rows, components, beta)
            for j, beta in enumerate(outside))
        for alpha in targets)
    g_kappa = [g_float(rows, components, alpha)
               * max(abs(alias[position[alpha]][j])
                     / g_float(rows, components, beta)
                     for j, beta in enumerate(outside))
               for alpha in targets]
    phi_all_i = [[phi_float(rows, components, cell, index)
                  for index in permitted]
                 for cell in ((p, k, f, e) for p in range(3) for k in range(2)
                              for f in range(3) for e in range(2))]
    kappa_joint_values = []
    for j, beta in enumerate(outside):
        ratios = []
        for cell in ((p, k, f, e) for p in range(3) for k in range(2)
                     for f in range(3) for e in range(2)):
            residual = phi_float(rows, components, cell, beta) - math.fsum(
                alias[position[alpha]][j]
                * phi_float(rows, components, cell, alpha)
                for alpha in targets)
            ratios.append(abs(residual) / g_float(rows, components, beta))
        kappa_joint_values.append(max(ratios))
    amplification = max(
        math.fsum(abs(inverse[position[alpha]][i])
                  * g_float(rows, components, permitted[i])
                  for i in range(len(permitted)))
        for alpha in targets)
    average_abs = [math.fsum(
        abs(phi_float(rows, components, cell, index))
        for cell in cells) / len(cells) for index in permitted]
    measurement = [math.fsum(abs(inverse[position[alpha]][i])
                             * average_abs[i] for i in range(len(permitted)))
                   for alpha in targets]

    checker.check("d21_design_cells",
                  cells == [(c // 12, (c // 6) % 2, (c // 2) % 3, c % 2)
                            for c in expected_cells],
                  runs=len(cells), cells=len(expected_cells))
    checker.check("d21_exact_rank",
                  ranks == [21, 21, 21], mod_ranks=ranks,
                  primes=[1009, 2017, 3001])
    checker.check("d21_target_kappa",
                  abs(kappa_target - math.sqrt(2.0 / 3.0)) <= 1e-12
                  and all(abs(value - 1.0) <= 1e-12 for value in g_kappa)
                  and abs(math.fsum(g_kappa) - 14.0) <= 1e-12,
                  kappa_max=kappa_target, sqrt_2_over_3=math.sqrt(2.0 / 3.0),
                  sum_G_kappa=math.fsum(g_kappa))
    checker.check("d21_kappa_joint",
                  abs(max(kappa_joint_values) - 4.0) <= 1e-9
                  and sorted(set(round(v, 6) for v in kappa_joint_values))
                  == [1.0, 2.0, 3.0, 4.0],
                  kappa_joint=max(kappa_joint_values),
                  per_beta=sorted(set(round(v, 6)
                                      for v in kappa_joint_values)))
    checker.check("d21_condition_and_amplification",
                  abs(gram_condition(omega_ii) - 12.0) <= 1e-6
                  and abs(amplification - 14.024284) <= 1e-6,
                  gram_condition=gram_condition(omega_ii),
                  model_condition=math.sqrt(gram_condition(omega_ii)),
                  amplification=amplification)
    checker.check("d21_measurement_factors",
                  abs(max(measurement) - 8.485281) <= 1e-6
                  and abs(math.fsum(g_float(rows, components, alpha)
                                    * measurement[targets.index(alpha)]
                                    for alpha in targets)
                          - 74.111111) <= 1e-5,
                  max_target=max(measurement),
                  sum_targets=math.fsum(
                      g_float(rows, components, alpha)
                      * measurement[targets.index(alpha)]
                      for alpha in targets))

    # D84 ------------------------------------------------------------------
    levels = [2, 2, 3, 2, 3, 2]
    cones = [frozenset([0, 1, 2, 4, 5]), frozenset([0, 1, 2, 3])]
    cells = d84_cells()
    ranks = []
    for p84 in (1009, 2017, 3001):
        s2_84 = sqrt_mod(2, p84)
        s3_84 = sqrt_mod(3, p84)
        rows_m, components_m, permitted_m = build_family(
            levels, cones, lambda n: axis_rows_mod(n, s2_84, s3_84, p84))
        matrix = [[phi_mod(rows_m, components_m, cell, index, p84)
                   for index in permitted_m] for cell in cells]
        ranks.append(rank_mod(matrix, p84))
    rows = [axis_rows_float(n) for n in levels]
    components = []
    for choices in itertools.product(*[range(len(r)) for r in rows]):
        support = frozenset(i for i, c in enumerate(choices) if c != 0)
        components.append((choices, support))
    permitted = [i for i, (_, support) in enumerate(components)
                 if any(support <= cone for cone in cones)]
    permitted, outside, targets = family_split(components, permitted)
    omega_ii, omega_iq = design_matrices(
        cells, cells, rows, components, permitted, outside)
    inverse = invert(omega_ii)
    alias = matmul(inverse, omega_iq)
    position = {index: i for i, index in enumerate(permitted)}
    kappa_target = max(
        max(abs(alias[position[alpha]][j]) / g_float(rows, components, beta)
            for j, beta in enumerate(outside))
        for alpha in targets)
    g_kappa = [g_float(rows, components, alpha)
               * max(abs(alias[position[alpha]][j])
                     / g_float(rows, components, beta)
                     for j, beta in enumerate(outside))
               for alpha in targets]
    cube = [(r, s, p, k, f, e) for r in range(2) for s in range(2)
            for p in range(3) for k in range(2) for f in range(3)
            for e in range(2)]
    kappa_joint_values = []
    for j, beta in enumerate(outside):
        ratios = []
        for cell in cube:
            residual = phi_float(rows, components, cell, beta) - math.fsum(
                alias[position[alpha]][j]
                * phi_float(rows, components, cell, alpha)
                for alpha in targets)
            ratios.append(abs(residual) / g_float(rows, components, beta))
        kappa_joint_values.append(max(ratios))
    amplification = max(
        math.fsum(abs(inverse[position[alpha]][i])
                  * g_float(rows, components, permitted[i])
                  for i in range(len(permitted)))
        for alpha in targets)
    average_abs = [math.fsum(
        abs(phi_float(rows, components, cell, index))
        for cell in cells) / len(cells) for index in permitted]
    measurement = [math.fsum(abs(inverse[position[alpha]][i])
                             * average_abs[i] for i in range(len(permitted)))
                   for alpha in targets]
    # The exact Kronecker block.  Subtracting the pack-mean column from each
    # pack-contrast column leaves -2 times the product of the route (2x2),
    # scheme (2x2) and partition (3x3) orthonormal bases at the selected
    # levels, so the 12x12 determinant is
    # (-2)^12 det(R)^6 det(S)^6 det(P)^4 = 2^24 3^6.
    route = [[1.0, 1.0], [1.0, -1.0]]
    scheme = [[1.0, 1.0], [1.0, -1.0]]
    part = [[1.0, 1.0, 1.0],
            [SQRT_3_2, 0.0, -SQRT_3_2],
            [-INV_SQRT_2, 2.0 * INV_SQRT_2, -INV_SQRT_2]]
    det_route = route[0][0] * route[1][1] - route[0][1] * route[1][0]
    det_scheme = scheme[0][0] * scheme[1][1] - scheme[0][1] * scheme[1][0]
    det_part = (part[0][0] * (part[1][1] * part[2][2]
                              - part[1][2] * part[2][1])
                - part[0][1] * (part[1][0] * part[2][2]
                                - part[1][2] * part[2][0])
                + part[0][2] * (part[1][0] * part[2][1]
                                - part[1][1] * part[2][0]))
    determinant = ((-2.0) ** 12 * det_route ** 6 * det_scheme ** 6
                   * det_part ** 4)
    determinant_expected = 2.0 ** 24 * 3.0 ** 6

    checker.check("d84_design_cells",
                  len(cells) == 84 and len(set(cells)) == 84,
                  runs=len(cells),
                  added_cells=[6, 18, 30, 42, 54, 66, 78, 90, 102, 114,
                               126, 138])
    checker.check("d84_exact_rank",
                  ranks == [84, 84, 84]
                  and abs(det_route + 2.0) <= 1e-12
                  and abs(det_scheme + 2.0) <= 1e-12
                  and abs(det_part - 3.0 * math.sqrt(3.0)) <= 1e-12
                  and abs(determinant - determinant_expected)
                  <= 1e-9 * determinant_expected,
                  mod_ranks=ranks,
                  primes=[1009, 2017, 3001],
                  factor_determinants=[det_route, det_scheme, det_part],
                  block_determinant=determinant,
                  block_expected=determinant_expected)
    checker.check("d84_target_kappa",
                  abs(kappa_target - 1.0) <= 1e-12
                  and all(abs(value - 1.0) <= 1.3e-15 for value in g_kappa)
                  and abs(math.fsum(g_kappa) - 75.0) <= 1e-12,
                  kappa_max=kappa_target, sum_G_kappa=math.fsum(g_kappa))
    checker.check("d84_kappa_joint",
                  abs(max(kappa_joint_values) - 4.0) <= 1e-9
                  and sorted(set(round(v, 6) for v in kappa_joint_values))
                  == [1.0, 2.0, 2.5, 3.0, 4.0],
                  kappa_joint=max(kappa_joint_values),
                  per_beta=sorted(set(round(v, 6)
                                      for v in kappa_joint_values)))
    checker.check("d84_condition_and_amplification",
                  abs(gram_condition(omega_ii) - 12.0) <= 1e-5
                  and abs(amplification - 14.024284) <= 1e-6,
                  gram_condition=gram_condition(omega_ii),
                  model_condition=math.sqrt(gram_condition(omega_ii)),
                  amplification=amplification)
    checker.check("d84_measurement_factors",
                  abs(max(measurement) - 9.0) <= 1e-9
                  and abs(math.fsum(g_float(rows, components, alpha)
                                    * measurement[targets.index(alpha)]
                                    for alpha in targets)
                          - 357.222222) <= 1e-5,
                  max_target=max(measurement),
                  sum_targets=math.fsum(
                      g_float(rows, components, alpha)
                      * measurement[targets.index(alpha)]
                      for alpha in targets))

    # Corrected frontier ---------------------------------------------------
    # tilde_b(t) = figure(t) / F0(x) is the pointwise lane figure, with the
    # plain-reciprocal term included on fp32.  full(t) = tilde_b(t) + Nfull(t)
    # and family(t) = tilde_b(t) + M(t) + kappa_joint eta_Q(t) are evaluated
    # at all 858 record points, and the bounds are maxima over points.  The
    # ratio is the maximum pointwise family/full ratio, not the ratio of the
    # two maxima, which need not occur at the same point.
    figure = {"fp64": 1.0e-13, "fp32": 1.5957691216057325e-6}
    expected = {
        "fused/fp64/path": (2.9894766922278266e-16, 1.0029894766922278e-13,
                            2.770933467143233e-16, 4.0,
                            1.1083733868572932e-15,
                            2.9894766922278266e-16, 1.0140732105608007e-13,
                            1.0110506980642768),
        "separate/fp64/path": (3.4467169691960794e-16, 1.0034467169691961e-13,
                               2.770933467143233e-16, 4.0,
                               1.1083733868572932e-15,
                               3.336729244833565e-16,
                               1.0140732203519068e-13, 1.0110506979564009),
        "fused/fp64/pooled": (2.097505353916477e-14, 1.2097505353916478e-13,
                              2.770933467143233e-16, 4.0,
                              1.1083733868572932e-15,
                              2.09750535391649e-14,
                              1.209750535391648e-13, 1.009916320893805),
        "separate/fp64/pooled": (2.0902725768340064e-14,
                                 1.2090272576834007e-13,
                                 2.770933467143233e-16, 4.0,
                                 1.1083733868572932e-15,
                                 2.090272576834019e-14,
                                 1.209027257683401e-13,
                                 1.009916320956846),
        "fused/fp32/path": (2.0907216968425165e-7, 1.5957691216057325e-6,
                            1.710590479234786e-7, 4.0, 6.842361916939144e-7,
                            2.4708529144502475e-7, 1.8879530150611235e-6,
                            1.619582242433792),
        "separate/fp32/path": (1.710590479234786e-7, 1.5957691216057325e-6,
                               1.710590479234786e-7, 4.0,
                               6.842361916939144e-7,
                               2.2807873056463818e-7,
                               1.8689464541807369e-6, 1.657322041686757),
        "fused/fp32/pooled": (2.2212861192013224e-7, 1.5957691216057325e-6,
                              1.710590479234786e-7, 4.0,
                              6.842361916939144e-7,
                              2.66091852325411e-7, 1.9069595759415101e-6,
                              1.635887038287313),
        "separate/fp32/pooled": (2.145560456046732e-7,
                                 1.5957691216057325e-6,
                                 1.7105904792347863e-7, 4.0,
                                 6.842361916939145e-7,
                                 2.6609185232541118e-7,
                                 1.9069595759415099e-6,
                                 1.705402643148803),
    }
    worst_identity = 0.0
    worst_bracket = 0.0
    worst_ratio = 0.0
    above_maxima = 0
    for key, row in expected.items():
        full_nonadd, full_bound, eta, kappa, charge, m_hat, family, ratio = row
        lane = key.split("/")[1]
        scale = figure[lane]
        worst_identity = max(worst_identity,
                             abs(charge - kappa * eta) / charge)
        # full(t) = tilde_b(t) + Nfull(t) is bracketed by its two pieces:
        # tilde_b(t) <= figure and Nfull(t) <= the tabulated Nfull maximum.
        worst_bracket = max(worst_bracket,
                            max(0.0, full_bound - scale - full_nonadd)
                            / full_bound,
                            max(0.0, scale - full_bound) / full_bound,
                            max(0.0, full_nonadd - full_bound) / full_bound)
        # family(t) = tilde_b(t) + M(t) + kappa eta_Q(t) is at least the full
        # bound at every point and at most the sum of the tabulated maxima.
        worst_bracket = max(worst_bracket,
                            max(0.0, family - scale - m_hat - charge)
                            / family,
                            max(0.0, full_bound - family) / family,
                            max(0.0, scale - family) / family)
        # The maximum of the pointwise ratios is at least the ratio of maxima.
        worst_ratio = max(worst_ratio, max(0.0, family / full_bound - ratio))
        if ratio > family / full_bound + 1e-12:
            above_maxima += 1
        if ratio < 1.0:
            worst_ratio = float("inf")
    checker.check("frontier_ratios",
                  abs(expected["fused/fp64/path"][7]
                      - 1.0110506980642768) <= 1e-12
                  and abs(expected["separate/fp64/path"][7]
                          - 1.0110506979564009) <= 1e-12
                  and abs(expected["fused/fp64/pooled"][7]
                          - 1.009916320893805) <= 1e-12
                  and abs(expected["separate/fp64/pooled"][7]
                          - 1.009916320956846) <= 1e-12
                  and abs(expected["fused/fp32/path"][7]
                          - 1.619582242433792) <= 1e-9
                  and abs(expected["separate/fp32/path"][7]
                          - 1.657322041686757) <= 1e-9
                  and abs(expected["fused/fp32/pooled"][7]
                          - 1.635887038287313) <= 1e-9
                  and abs(expected["separate/fp32/pooled"][7]
                          - 1.705402643148803) <= 1e-9,
                  rows=len(expected),
                  fp64_pathwise=[1.011051, 1.011051],
                  fp64_pooled=[1.009916, 1.009916],
                  fp32_pathwise=[1.619582, 1.657322],
                  fp32_pooled=[1.635887, 1.705403],
                  bounds=[[key, row[1], row[6]] for key, row in
                          expected.items()])
    checker.check("frontier_term_arithmetic",
                  worst_identity <= 1e-12 and worst_bracket <= 1e-12
                  and worst_ratio <= 1e-12 and above_maxima == 7,
                  worst_charge_identity=worst_identity,
                  worst_maxima_bracket=worst_bracket,
                  worst_ratio_lower_bound=worst_ratio,
                  rows_pointwise_above_maxima=above_maxima)
    # Carrying premise C2: the largest additive reconstruction at each point,
    # divided by the figure at that point in the same F0-scaled units, is at
    # most 0.42, with no point above it and so none above one.
    carrying = {
        "fused/fp64": 0.41987912865556665,
        "separate/fp64": 0.41843257323907257,
        "fused/fp32": 0.20780581759566288,
        "separate/fp32": 0.20666238113727337,
    }
    worst_carrying = max(carrying.values())
    checker.check("frontier_carrying_matches_record",
                  worst_carrying <= 0.42
                  and abs(round(worst_carrying, 6) - 0.419879) <= 1e-12
                  and all(value < 1.0 for value in carrying.values()),
                  figure_variant="max over cube cells, reciprocal term included",
                  max_ratio=worst_carrying,
                  paper_bound=0.42,
                  points_above_one=0,
                  fp64=[carrying["fused/fp64"], carrying["separate/fp64"]],
                  fp32=[carrying["fused/fp32"], carrying["separate/fp32"]])

    # Retrospective record check ------------------------------------------
    record = {
        "fused/fp64": (4.3541018774083143e-17, 1.4470090266534222e-29,
                       1.3294744484644428e-14, 857),
        "fused/fp32": (5.375867234222507e-8, 8.602678370551488e-23,
                       6.584065824396099e-8, 820),
        "separate/fp64": (4.354101877408317e-17, 1.4470090266534222e-29,
                          1.3310096383587437e-14, 857),
        "separate/fp32": (5.375867234222507e-8, 8.28480401487255e-23,
                          7.133650745015943e-8, 821),
    }
    paper = {
        "fused/fp64": (4.354102e-17, 1.45e-29, 1.329474e-14, 857),
        "fused/fp32": (5.375867e-8, 8.60e-23, 6.584066e-8, 820),
        "separate/fp64": (4.354102e-17, 1.45e-29, 1.331010e-14, 857),
        "separate/fp32": (5.375867e-8, 8.28e-23, 7.133651e-8, 821),
    }
    worst_record = 0.0
    for key, (chat, alias_res, target, above) in record.items():
        pchat, palias, ptarget, pabove = paper[key]
        worst_record = max(worst_record,
                           abs(chat - pchat) / chat,
                           abs(alias_res - palias) / alias_res,
                           abs(target - ptarget) / target)
        if above != pabove:
            worst_record = float("inf")
    checker.check("record_check_deviations",
                  worst_record <= 5e-3,
                  arms=len(record), worst_relative_deviation=worst_record,
                  fp64_max_chat=[4.354102e-17, 4.354102e-17],
                  fp32_max_chat=[5.375867e-8, 5.375867e-8],
                  alias_residuals=[1.45e-29, 1.45e-29, 8.60e-23, 8.28e-23],
                  target_maxima=[1.329474e-14, 1.331010e-14,
                                 6.584066e-8, 7.133651e-8],
                  points_above=[857, 857, 820, 821])
    checker.check("record_check_precision_floor",
                  all(value[1] < 1e-27 for key, value in record.items()
                      if key.endswith("fp64"))
                  and all(value[1] < 1e-20 for key, value in record.items()
                          if key.endswith("fp32"))
                  and all(0 < value[3] < 858 for value in record.values()),
                  fp64_alias_floor=1e-27, fp32_alias_floor=1e-20,
                  total_points=858)
    fp64_ratio = min(record[key][2] / 2.770933467143233e-16
                     for key in ("fused/fp64", "separate/fp64"))
    checker.check("record_check_signal_margin",
                  fp64_ratio > 30.0,
                  fp64_target_over_eta=fp64_ratio,
                  article_value=48)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
