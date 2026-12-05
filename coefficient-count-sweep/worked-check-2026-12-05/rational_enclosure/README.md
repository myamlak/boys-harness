# Uniform enclosure of the count-12 [5/6] fit

`rational_enclosure.py` proves, in fixed-point interval arithmetic with
outward rounding, that the count-12 `[5/6]` fit at the published case meets
the `5e-14` absolute requirement over the whole interval `[x0, x1]`. The
enclosed object is the polynomial whose coefficients are the stored values:
the stored 70-digit decimals, and the same values replaced by their binary64
coefficients. Both polynomials are evaluated exactly inside the enclosure.
The enclosure does not bound binary64 Horner evaluation, which rounds at every
step; that evaluation is measured on the grid instead. With the certificate's
lower bound on the count-11 types, this makes the rational minimum at the case
exactly 12.

## Input

`certificate_rational_paper_cell.json` at harness tag
`count-optimality-2026-11-20` (file
`coefficient-count-sweep/results-optimality/certificate_rational_paper_cell.json`,
sha256 `a637b30929623e4651910c0e397e6dc81d85b9c611732127a5a53bdf8629870e`).
Its `stored_candidate` and `stored_candidate_binary64` blocks carry the
coefficient strings and the cell.

The certificate records the width twice. `W_paper` is the exact rational
`17.089489586712256`; the sweep's width field is the binary64 value
`17.089489586712254`, one representable step below (0.49 ULP). The enclosure
uses the exact rational width; the grid check is run under both.

## Reproduce

```sh
git -C <harness-checkout> show \
  count-optimality-2026-11-20:coefficient-count-sweep/results-optimality/certificate_rational_paper_cell.json \
  > cert.json
python -I rational_enclosure.py --certificate cert.json \
  --n-sub 2000 --grid-check --out rational_enclosure_paper_cell.json
```

Exit status 0 means both coefficient sets meet the target.

## Result

| coefficients | uniform bound | grid, exact width | grid, binary64 width |
| --- | --- | --- | --- |
| stored 70-digit | 1.029541e-14 | 1.023324e-14 | 1.023297e-14 |
| binary64 values | 9.831008e-15 | 9.769346e-15 | 9.769074e-15 |

Both uniform bounds are below `5e-14`; the grid values are exact grid maxima.
The record's `widths` block carries the exact and binary64 widths and their
difference in ULP.

The machine Horner evaluation of the binary64 coefficients is a separate,
measured quantity: the certificate's record gives `9.936496e-15` on the test
grid, with a conservative few-ulp Horner budget below `1.1e-14`. Adding that
budget to the enclosed `9.831008e-15` keeps the evaluated bound below
`2.1e-14`, still under the requirement. This budget is a conservative
estimate, not an interval enclosure.

## Method

On each of 2,000 subintervals of `t = 2(x - x0)/W - 1`, expanded about the
left endpoint: a degree-5 Taylor polynomial whose coefficients subtract the
exact rational derivative of `P/Q` from the interval for
`(W/2)^k (-1)^k F_k`; the polynomial is sampled at 101 points, with a
between-sample derivative bound and a sixth-derivative Taylor remainder.
`(P/Q)^(k)` is written as `M_k / Q^(k+1)`, with `M_k` built by exact
polynomial arithmetic.  `F_k` is enclosed by the alternating series for `F_0`
and the Boys recurrence.  Every operation rounds outward at scale `1e-100`.
The trusted ingredients are the alternating-series remainder bound, the Boys
recurrence, the Taylor and mean-value inequalities, and directed rounding.
