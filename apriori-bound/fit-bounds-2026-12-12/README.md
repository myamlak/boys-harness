# A priori bounds on the fit part of the seven-run certificate

Paper D's seven-run star certificate was retrospective because the fit part
\(T\) had no a priori bound. This deposit bounds, at every configuration of a
star path, the whole approximation error of the stored formula that
configuration evaluates, as an exact-real evaluation minus \(F_n\) in
coefficient units. The fit part then moves into the remainder and the
certificate becomes

    8 (rho_bar + tau_bar) + 7 epsilon,

from the stored coefficients alone. The deposit also re-evaluates the rounding
bound `rho_bar` off the measured grid on a cell grid over `0 < x < 31`,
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
exactly. At `x = 31` exactly every uniform configuration reads the grid fit,
because `kFlatHi` belongs to the uniform grid and its locator clamps the last
interval to its right end, while every shipped and narrow configuration reads
the far body, so the cancellation fails at that single point. The probe of all
144 fp64 configurations at `x = 31.0` is deposited here. It returns three values:
`0.15917105461020217` (the correctly rounded one) for the uniform Horner and
rational configurations, `0.1591710546102022` for the uniform Chebyshev
split-Clenshaw configurations, and `0.15917105461020276` for every shipped and
narrow configuration. The pack axis is inert there. The same cancellation holds
at `x = 0`.

`offgrid_sup.py` computes the off-grid rounding bound as a supremum, not a
grid maximum. It evaluates the same state recurrence with `x` as an `arb`
interval on every cell between consecutive selection edges: every shipped,
narrow, extended and region-B piece edge, every rational region-A piece edge
(shipped and narrow) and every rational serving threshold, every tier
threshold, `x_ext`, `x0`, the uniform 0.0625 edges and the 26 fresh arguments.
The cells tile `(0, 31)` without gaps, and the last cell is closed,
`[30.999, 31.000]`. Each nonnegative quantity enters at the upper end of its
ball; every signed state (`t`, the Clenshaw or Horner states, the seed value
and `p(r)`) is enclosed as a signed ball over the cell and replaced by
`max(|lo|,|hi|)`, then propagated by the nonnegative recurrence. Both
multiply-add builds are evaluated and the larger is taken. The domain is
`0 < x < 31`; the far body is outside it for the common-mode reason above.

`port_consistency.py` checks the port at zero cell width against the deposited
point bounds. At zero width the interval implementation reduces to the
magnitude recurrence, which bounds each signed state by the magnitude of its
ball instead of using it with its sign. The check covers 38 comparisons, the
extended seed, its ladder and the region-B rational seed, at the measured
grid's arguments and the two maximising cells, in both fused and separate
arithmetic. The interval bound is at least the deposited point bound at every
comparison: the smallest ratio is 1.000000 and the largest 1.070763, with zero
underbounds. The up-to-7 per cent excess is the cost of the magnitude
recurrence, and the difference is one-sided by construction.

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
The assembled bound is `tau_bar = 3.6087e-15` on the Chebyshev route and
`1.5537e-13` on the rational route. Its scope includes the uniform partition's
Chebyshev and monomial rows (largest 3.195e-15 and 3.124e-15), its rational
rows (largest 2.002e-16), and the rational route's per-order Chebyshev fits
(largest 4.681e-16 and 5.041e-16 for the two schemes), all below the printed
maxima. `tau_exp` at selected orders, all at `x = kX0 = 11.899848` in region B:
n=8 1.099e-21, n=16 7.119e-21, n=24 4.879e-19, n=32 4.4668e-16. The last is an
interval upper bound: the point gain there is 0.9999994, and the 0.004 per cent
excess over `delta = 4.4666e-16` is the interval enclosure of the gain. It
changes no total at the printed precision.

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
| rational, both schemes | 1.2495e-13 | 1.5537e-13 | 2.243e-12 |

The Chebyshev maxima are at `n = 32` in the cell
`[10.7835878589167624, 10.784]`, whose left edge is the exact threshold
`kTierThresholds[17]` at which orders 17 to 32 switch to the extended ladder,
and the plain-reciprocal division form sets them. The rational maximum is at
`n = 0` in the closed cell `[30.999, 31.000]` of the shipped rational seed.
The rational maximiser is a monomial evaluation, so both summation schemes
carry the same row; the rational route's only scheme-dependent stored pieces
are its per-order Chebyshev fits, whose maxima are 2.616e-15 (split Clenshaw)
and 2.121e-15 (Horner) at the shipped pieces and 5.455e-16 and 2.755e-16 at
the narrow pieces. The measured grid does not sample either maximising cell,
which is why its maxima are smaller, `3.04e-14` and `1.038e-13`.

The certificate is prospective on the fp64 lane for `0 < x < 31`, for the
all-orders entry at `n_max = 32` and the per-order entry: it follows from the
stored coefficients, the source's operation order under the pinned build flags,
and the declared `1.5e-15` bound for the library exponential. At 1.74 to
2.24e-12 it is 17 to 22 times the fp64 lane figure, `1e-13` in coefficient
units, so it certifies the seven-run reconstruction, not the published
accuracy. For `x > 31` every configuration returns the same value, so
`|e - e_hat| <= 7 epsilon` holds there trivially.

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
| `offgrid_sup.py`, `offgrid_rho.json` | the interval off-grid supremum and its per-family maxima |
| `port_consistency.py`, `port_consistency.json` | the zero-width port against the deposited point bounds |
| `measure_fit_errors.py` | the measured archive checks |
| `fresh-arguments.csv` | the 26 fresh arguments, copied from the tagged transport deposit |
| `grid.csv`, `arguments.csv`, `reference.csv` | the one-argument `x = 31` grid, its per-lane narrowing and the 60-digit reference |
| `cells-fused.csv`, `cells-separate.csv` | the 144-configuration `x = 31` probe on the two builds |
| `env-fused.txt`, `env-separate.txt` | the probe's canary, build and environment records |
| `_fitbounds-2026-12-12.log`, `_offgrid-sup-2026-12-12.log` | run logs |

## Limits

- The fit bound covers the fp64 lane. The fp32 stored tables are separate and
  are not bounded here, because the paper's seven-run certificate is the fp64
  lane's.
- The off-grid rounding bound is an interval supremum on cells between
  selection edges, with ladder cells at width 1e-3 and region-A fit and pair
  cells at width 1e-2. The cells tile `(0, 31)` without gaps and the last cell
  is closed. It is a certified cell bound, not a continuum proof beyond the
  cell construction, and it uses the same declared UCRT hypothesis for the
  accurate exponential that the measured-grid bound uses. The zero-width port
  comparison establishes that the interval implementation bounds the validated
  magnitude recurrence from above at every checked comparison; it is one-sided
  throughout, with the largest excess 7.1 per cent.
- The rounding model's containment is measured on the two validation grids
  (the paper's five-hypothesis test). It is not measured on a dense sample at
  the two maximising cells, which the bound evaluates but the archive does not
  sample, so a dense delivered-against-model check there remains recommended
  future work.
- The rational route's fit bounds are the loosest part: about 1.8 times the
  measured region-A pair error and about 2.0 times the measured region-B seed
  error. They still make the certificate prospective, and they still exceed the
  fp64 lane figure.
- The far body's fit error cancels in the star reconstruction at every point,
  so it is stated rather than bounded.
