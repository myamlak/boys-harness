# The largest piece 1-norm and the three zero-residual cells

The certified bound's evaluation argument uses the piece 1-norm bound
`sum_k |c_k| <= 1` (Section S18.5 of Paper A). This record prints the exact
sum of the stored binary64 coefficients for every piece and the largest one,
and lists the cells with exactly zero rounding residual behind the paper's
55,173 count.

## Result

- The largest piece is the `F_0` degree-20 fit at offset 0 of
  `kCoeffs` (the coarse Chebyshev table). Its exact 1-norm is
  `0.9999999999999999927420307`, which is `1` to within `7.2579692518e-18`.
  The 17-significant-figure value is `0.99999999999999999`. The bound
  `sum |c_k| <= 1` therefore holds with margin.
- Exactly three evaluator cells have a zero rounding residual: the recursed
  evaluator's order-0 values at `x = 0`, `x = 5e-324` and `x = 1e-300`, on
  the exact and downward paths. The remaining `55,176 - 3 = 55,173` are the
  population of the median ratio quoted in Section 4 of the main text.

## Inputs

| Input | Path | SHA-256 |
| --- | --- | --- |
| Kernel coefficient table | boys v5.3.2, `include/boys/boys_coefficients_d_coarse_cheb.hpp` | header digest `d978d88bcfbb60727cab3eed32039c9d66ce917a14c7f5a199b6215db8f7ea00` |
| Piece table | `include/boys/boys_coefficients.hpp` | same kernel commit `6739447d8276` |
| Cell table | `../results-underflow-fix/cells_cert.csv` | `8041c727ac90c6d0ff9bc5552738e91ca9fd7abe09973ea0fad43756ba62fa6a` |

## Reproduction

```
python -I norm.py --kernel <v5.3.2 checkout> \
    --cells ../results-underflow-fix/cells_cert.csv --out .
```

## Files

| File | Contents |
| --- | --- |
| `norm.py` | reads the stored coefficients, sums every piece, lists the zero-residual cells |
| `norm.txt` | every piece's 1-norm, the largest piece, its exact sum and deviation from 1 |
| `zero-residual.csv` | the three zero-residual cells: band, x, order, evaluator, path |
