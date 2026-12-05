# Comparison classification and tighter-radius rescoring

This record answers the paper's open question about the 51 comparisons whose
certified intervals overlap only because the certified radius is too wide. It
uses the deposited per-cell table (t, e, r, C, eps, F, mode) and the band
classification; it adds no measurement.

## Definitions

- Comparison set: measured arguments with x >= theta0 = 1.0855252345349333.
- Point interval: `[max(0, |t| - h), |t| + h]`.  The certified radius is
  `h = C + eps`.  The smallest radius whose *signed* interval contains `e` is
  the measured `|r|`.  The smallest radius whose *magnitude* interval contains
  `|e|`, which is the family the paper tests, is `||e| - |t||`; it never
  exceeds `|r|` and is smaller whenever r and t have opposite signs.  Both
  radii are reported.  The sign-aware endpoints are `[|t|, |t| + h]` when r and
  t have the same sign, and `[max(0, |t| - h), max(|t|, h - |t|)]` when they
  differ.
- Band interval: the maxima of the lower endpoints and of the upper endpoints,
  taken separately over the comparison set. The relative metric divides by F at
  each point before the maximum.
- Measured ordering: the evaluator with the smaller maximum measured error over
  the comparison set.
- Truncation class: reversal when the measured winner has the larger maximum
  truncation magnitude, tie when the two maxima are equal, agreeing otherwise.
- Hybrid statistic: at a comparison, the measured winner's certified band upper
  endpoint is compared with the other evaluator's maximum measured error. The
  hybrid separates when the winner's certified upper endpoint is below the
  loser's measured maximum. It combines a certified endpoint with a measured
  maximum, which is why it is called the hybrid; it is a diagnostic only, and it
  enters none of the paper's impossibility counts.

## Result

| Quantity | Count |
| --- | ---: |
| comparisons | 132 |
| measured ties | 6 |
| strict measured comparisons | 126 |
| truncation reversals | 24 |
| truncation ties | 34 |
| truncation agreeing | 68 |
| certified-radius separations | 0 of 126 |
| smallest signed-interval radius (measured \|r\|) separations | 46 of 126 |
| smallest magnitude-interval radius (\|\|e\|-\|t\|\|) separations | 48 of 126 |
| smallest magnitude-interval radius, wrong-direction separations | 0 |
| rule decisions | 65 |
| structural decisions (reversals + ties) | 14 |
| width-blocked decisions | 51 |
| measured \|r\| separations of the 51 | 35 |
| the 51 not separated even by measured \|r\| | 16 |
| magnitude-minimal radius separations of the 51 | 36 |
| the 51 not separated even by the magnitude-minimal radius | 15 |
| truncation ties that are same-fit at every comparison-set point | 29 |
| sign-aware separations of the 65 | 24 |
| hybrid separations of the 65 | 39 |
| hybrid separations of the 126 | 41 |
| loser lower endpoint zero of the 65 | 42 |
| measured baseline over the comparison set (product / recursed / tie) | 97 / 29 / 6 |

B1 orders 17--32, measured ordering over the comparison set: absolute 10
product / 3 recursed / 3 tie; relative 14 product / 2 recursed / 0 tie.

Of the 34 truncation ties, 29 have every comparison-set point on the shared-fit
path: both evaluators read the same coefficients there and differ only in the
summation order (split Clenshaw against a pairwise product). The other five
mix paths: B1 absolute orders 9 and 10, and B2 absolute orders 20, 21 and 22.

Shared-fit test points: 9,676; delivered values that differ between the two
evaluators: 7,006.

The separation margins of the 48 magnitude-minimal-radius separations are
recorded in `margins-2026-12-05/`: every margin is positive, and the smallest,
`2.0542106645413298e-20` at A2 absolute order 11, is 38.6 orders of magnitude
above the reference-and-route uncertainty.

## Inputs

| File | SHA-256 |
| --- | --- |
| `../results-underflow-fix/cells_cert.csv` | `8041c727ac90c6d0ff9bc5552738e91ca9fd7abe09973ea0fad43756ba62fa6a` |
| `../results-underflow-fix/band_cert.csv` | `1ecc53f44a18b1acf867812cf00bf74e0f4842abcbc2d925991d09a734d2e368` |

## Reproduction

From this directory:

```
python -I analysis.py --cert-dir ../results-underflow-fix --out summary.json
```

## Files

| File | Contents |
| --- | --- |
| `analysis.py` | the classification and rescoring |
| `summary.json` | the machine-readable result above |
