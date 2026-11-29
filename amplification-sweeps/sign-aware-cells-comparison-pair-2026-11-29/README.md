# Sign-aware certificate at the two comparison-set reversal pairs

This record extends the two-cell certificate of
`sign-aware-cells-2026-11-24`. The A2 absolute order 23 pair is unchanged. The
A1 absolute order 2 pair is moved inside the comparison set: the chosen
product-form evaluator is at `x = 1.1796794087931795`, its measured maximum over
the comparison set, and the other, recursed evaluator is at
`x = 1.1679101370108986`, its measured maximum over the comparison set. The
earlier record used the product-form evaluator's whole-band worst argument,
`x = 8.254041852680183e-06`, which lies below `theta0` and outside the
comparison set.

The certificate is built from the stored binary64 coefficients, the arguments
and the delivered doubles, by the alternating-remainder theorem in exact
rational arithmetic. It does not use the 60-digit reference, and it does not
use the applied-hypothesis clauses H1--H3: those enter only the bit-for-bit
replay, which is a check on the deposited doubles.

## A1 absolute order 2, comparison-set pair

Chosen: product-form at `x = 1.1796794087931795`. Other: recursed at
`x = 1.1679101370108986`.

- Delivered errors: `e_c = -2.15167717000186313e-17` and
  `e_o = -7.80475982342778991e-17`, both negative.
- Certified difference: `e_c - e_o` lies in
  `[5.65308265342592678e-17, 5.65308265342592678e-17]`, so `|e_c| < |e_o|`.
- Certified rounding difference: `r_c - r_o` lies in
  `[5.72137956319045368e-17, 5.72137956319045368e-17]`, positive.
- Truncation difference: `t_c - t_o` lies in
  `[-6.82969097645268989e-19, -6.82969097645268989e-19]`, negative, so the
  truncation centre ranks the chosen evaluator as the less accurate. The
  rounding difference overturns that ranking.
- Certified interval width: `4.405e-65`.

## A2 absolute order 23

Chosen: product-form at `x = 6.3134226241640246`. Other: recursed at
`x = 10.865022762913437`. The values agree with the earlier record:
`e_c = 8.45416430564083437e-20`, `e_o = -5.53792911381801804e-19`,
`e_c + e_o` certified in `[-4.6925126832539346e-19, ...]`, interval width
`3.492e-64`.

## Checks

All 24 replay, containment and decomposition checks pass. The replay at the
kernel's `v5.3.2` coefficient header reproduces both delivered doubles bit for
bit at both pairs.

## Reproduction

From this directory, with a boys checkout at tag `v5.3.2`:

```
CERT_HARNESS_CELLS="$PWD/harness_cells_pair.csv" \
BOYS_ROOT=/path/to/boys-v5.3.2 \
python -I certify_cells.py
```

`harness_cells_pair.csv` is the deposited `harness_cells.csv` with the A1
absolute order 2 `x_prod` replaced by the comparison-set maximum. The script
writes `cell_certificate.csv` and `cell_certificate.json`.
