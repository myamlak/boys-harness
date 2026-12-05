# Clean-edge level comparison of the two-constant model

Data deposit, not a release. It evaluates the paper's two-constant model at the
clean edge `a = 62` and compares its admissible counts with the measured counts
already deposited at `clean-edge-2026-11-22` (the scan) and
`clean-edge-60dig-2026-11-24` (the 60-digit rational control). No new solves
were run; the whole record is arithmetic on those two deposits.

## Method

For each of the forty cases (five widths at the eight relative requirements
`1e-8` to `1e-15`), with `W` the width and `a = 62`:

```
kappa = (sqrt(a+W) - sqrt(a)) / (sqrt(a+W) + sqrt(a))
ell   = log(1/kappa)
mu    = (pi/2) K(kappa') / K(kappa)
L     = log(1/epsilon)

I_cheb = ceil(1 + (L + log C_c) / ell)
I_rat  = 2 ceil((1 + (L + log C_r) / mu - 1) / 2) + 1
```

with the paper's constants `C_c = 0.025` and `C_r = 4`. The measured side is
the scan's Chebyshev `stored` count and the control's `count60` rational count.
The statistic is the largest absolute deviation per family over the forty
cases; the paper's tolerance for a level claim is two coefficients.

## Result

- Chebyshev: largest deviation **2** coefficients, at width `2^5`, target
  `1e-8` (model 14, measured 16).
- Rational: largest deviation **2** coefficients, at width `paper`, target
  `1e-8` (model 9, measured 7).

Both families are within the two-coefficient tolerance. The comparison is
recorded because the paper's clean-edge level sentence cites it.

## Files

- `level_check.py` — the computation; reads the two deposits by relative path.
- `summary.json` — every row's model and measured counts, and the two maxima.

## Run

```
python -I level_check.py
```

Exit 0 on completion; `summary.json` is rewritten.
