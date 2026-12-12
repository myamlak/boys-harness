# A priori bounds on the fit part of the seven-run certificate

Paper D's seven-run star certificate was retrospective because the fit part
\(T\) had no a priori bound. This deposit bounds, at every configuration of a
star path, the whole approximation error of the stored formula that
configuration evaluates, as an exact-real evaluation minus \(F_n\) in
coefficient units. The fit part then moves into the remainder and the
certificate becomes

    8 (rho_bar + tau_bar) + 7 epsilon,

from the stored coefficients alone. The deposit also re-evaluates the rounding
bound `rho_bar` off the measured grid on a step-1e-3 grid over `0 < x <= 40`,
for every order 0..32, and at the 26 fresh arguments of the transport test.

## Provenance

| item | value |
| --- | --- |
| kernel | boys tag `v5.0.0`, revision `482fd3388c276091834a6c12a642d9de2481c9f2` |
| stored tables | the headers under `include/boys/` at that revision |
| arithmetic | python-flint 0.9.0 `arb` at 256 bits for the fit bounds; mpmath 1.4.1 at 60 or 160 decimal digits for the recurrence bounds and the measured checks |
| measured archive | `composition-audit/records/cells/cells-msvc-fused.csv.xz` at harness tag `v1.0.42` (fp64 rows) |
| fresh arguments | copied from `composition-audit/fresh-grid-2026-12-07/arguments-plan.csv` (tag `fresh-grid-2026-12-07`), sha256 `63d52c16aa3c3500a7917a1d8b99e651c6483e3dacbb3aaeb4fb76947b636313` |

## Method

`fit_bounds.py` bounds one stored polynomial piece by Chebyshev interpolation
of `e = p - F_n` at `M = deg + 25` points, with the interpolation remainder
`2((b-a)/4)^M/M! / (2n+2M+1)` and division by `F0(b)`. A stored rational pair
`p/q` uses the same argument on `p - q F_n`, the Leibniz rule for the `M`-th
derivative of `q F_n`, and an exact lower bound on `|q|`. Wide pieces are split
into sub-cells of width at most 0.25 in `x`; each sub-cell carries its own
exact Bernstein margin on `|q|` (composed on the sub-interval and widened by
`2^-40`) and its own `F0` normalisation at its right edge.

Formulas built from a fitted seed carry the seed's error through the exact
recurrence sensitivity: the tabulated downward band multiplies the order-32
fit's error by `prod_{l=n}^{31} x/(l+1/2)` at `x = theta0`; the extended and
region-B upward ladders multiply by `prod_{l=1}^{n} (l-1/2)/x` at the cell's
left edge or at `x0 = 11.899848`. The region-B total adds the fast
exponential's approximation error from `fast_exp_bound.json`, because the seed
and the exponential enter the same formula.

The enumeration covers the shipped, narrow and uniform region-A fits in both
schemes, the tabulated and extended bands, the rational route's served pairs
and unserved Chebyshev fits, the region-B Chebyshev and rational seeds with
their ladders, and the uniform grid's Chebyshev, monomial and rational members.
The far body at `x > 31` is common to every configuration of a path (one
arithmetic, the division form inert, pack bit-identical), so its fit error is
the constant component of the additive span and the star reproduces it
exactly. At `x = 31` exactly the uniform packed arm reads the grid fit while
the other configurations read the far body, so the cancellation fails at that
single point. The same cancellation holds at `x = 0`.

`offgrid_sup.py` computes the off-grid rounding bound as a supremum, not a
grid maximum. It evaluates the same state recurrence with `x` as an `arb`
interval on every cell between consecutive selection edges: every piece edge,
every tier threshold, `x_ext`, `x0`, the uniform 0.0625 edges and the 26 fresh
arguments. Every term of the recurrence is a sum of products of nonnegative
quantities, so the upper end of an interval evaluation bounds the cell. Both
multiply-add builds are evaluated and the larger is taken. The domain is
`0 < x < 31`; the far body is outside it for the common-mode reason above.

`measure_fit_errors.py` measures the stored-formula fit error visible in the
archive, with the exact stored formula at 160 decimal digits (60 digits is not
enough at small `x` and high order for the upward recurrence from `F_0`), and
the largest region-A packing difference per route.

## Results

Certified fit-level maxima, in coefficient units:

| stored formula | Chebyshev | rational |
| --- | --- | --- |
| region A, shipped | 2.593e-16 | 9.312e-14 |
| region A, narrow | 5.041e-16 | 1.554e-13 |
| tabulated downward | 2.109e-16 | 2.109e-16 (Chebyshev lane) |
| extended ladder | 3.411e-15 | not used |
| uniform grid | 3.195e-15 | 2.002e-16 |
| region-B seed | 3.162e-15 | 1.316e-13 |
| region-B total (seed + fast exp) | 3.609e-15 | 1.320e-13 |

The Chebyshev column takes the worse of the split-Clenshaw and Horner schemes.
`tau_exp` at selected orders, all at `x = kX0 = 11.899848` in region B: n=8
1.099e-21, n=16 7.119e-21, n=24 4.879e-19, n=32 4.4668e-16. The assembled fit
bound is `tau_bar = 3.609e-15` on the Chebyshev route and `1.554e-13` on the
rational route.

Measured checks at the archive's grid points and on a dense sample, exact
stored formula against `F_n`:

| formula | measured `|P-F_n|/F0` |
| --- | --- |
| region A, Chebyshev direct | 3.42e-16 (narrow), 6.0e-17 (shipped) |
| extended ladder | 8.16e-16 dense worst (1.36e-16 on the archive grid) |
| rational region-A pair | 8.57e-14 dense worst (3.96e-14 on the archive grid) |
| region-B Chebyshev seed, narrow | 2.48e-15 |
| region-B rational seed, shipped | 6.55e-14 dense (6.27e-14 on the archive grid) |
| uniform grid | 2.85e-15 |

Every certified value exceeds the measured error, and the ratio at the worst
point is at most about five. The measured region-A packing difference is
3.7759e-16 (Chebyshev) and 2.4068e-16 (rational).

### Off-grid rounding bound and certificate

The interval supremum over `0 < x < 31`, every order and every stored formula:

| path | rho_bar | tau_bar | 8(rho_bar+tau_bar)+7 epsilon |
| --- | --- | --- | --- |
| Chebyshev, split Clenshaw | 2.2473e-13 | 3.6087e-15 | 1.827e-12 |
| Chebyshev, Horner | 2.1409e-13 | 3.5739e-15 | 1.741e-12 |
| rational, both schemes | 1.2494e-13 | 1.5537e-13 | 2.243e-12 |

The Chebyshev maxima are at `n = 32` in the cell `[10.783588, 10.784]`, where
the extended ladder first serves the top order, and the plain-reciprocal
division form sets them. The rational maximum is at `n = 0` in the cell
`[30.998, 30.999]` of the shipped rational seed. The measured grid does not
sample either cell, which is why its maxima are smaller, `3.04e-14` and
`1.038e-13`. Both route constants exceed the fp64 lane figure, `1e-13` in
coefficient units. The certificate is prospective from the stored coefficients
and the declared `1.5e-15` bound for the accurate exponential, not from the
stored coefficients alone.

## Commands

```
BOYS_SOURCE=<v5.0.0 tree> CELLS=<cells-msvc-fused.csv.xz> python -I fit_bounds.py
BOYS_SOURCE=<v5.0.0 tree> python -I offgrid_sup.py
BOYS_SOURCE=<v5.0.0 tree> python -I measure_fit_errors.py <cells-msvc-fused.csv.xz>
```

`fit_bounds.py` writes `fit_bounds.json`; `offgrid_sup.py` writes
`offgrid_rho.json`; `measure_fit_errors.py` prints its table. The logs of the
runs are `_fitbounds-2026-12-12.log` and `_offgrid-sup-2026-12-12.log`.

## Files

| path | what |
| --- | --- |
| `fit_bounds.py`, `fit_bounds.json` | the stored-formula fit bounds and their assembly |
| `fast_exp_bound.py`, `fast_exp_bound.json` | the fast exponential's approximation error and `tau_exp` |
| `offgrid_rho.py`, `offgrid_rho.json` | the off-grid rounding bound and its maxima |
| `measure_fit_errors.py` | the measured archive checks |
| `fresh-arguments.csv` | the 26 fresh arguments, copied from the tagged transport deposit |
| `_fitbounds-2026-12-12.log`, `_offgrid-2026-12-12.log` | run logs |

## Limits

- The fit bound covers the fp64 lane. The fp32 stored tables are separate and
  are not bounded here, because the paper's seven-run certificate is the fp64
  lane's.
- The off-grid rounding bound is an interval supremum on cells between
  selection edges, with ladder cells at width 1e-3 and region-A fit and pair
  cells at width 1e-2. It is a certified cell bound, not a continuum proof
  beyond the cell construction, and it uses the same declared UCRT hypothesis
  for the accurate exponential that the measured-grid bound uses.
- The rational route's fit bounds are the loosest part: about 1.8 times the
  measured region-A pair error and about 2.0 times the measured region-B seed
  error. They still make the certificate prospective, and they still exceed the
  fp64 lane figure.
- The far body's fit error cancels in the star reconstruction at every point,
  so it is stated rather than bounded.
