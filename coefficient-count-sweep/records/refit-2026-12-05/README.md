# The four numerator re-fits behind the reported-count rule

Paper C's reported-count rule has four steps. Step 2 is a numerator re-fit: at a
cell where the deposited witness misses, hold its denominator fixed and re-fit
the numerator by a linear minimax fit on the certifying grid. Four cells use
this step. This record deposits the re-fit results and the scripts that
produce them, so the reported split and total are public.

## Cells and results

| key | cell | nominal pair | nominal count | array count | minimax residual | meets |
| --- | --- | --- | --- | --- | --- | --- |
| case1 | W = 2^5, rel 1e-13 | [10/4] | 15 | 21 | 5.7219951707167215e-14 | yes |
| case2 | W = 2^4, rel 1e-14 | [3/10] | 14 | 21 | 6.8741763711253884e-15 | yes |
| case3 | published width, rel 1e-14 | [3/10] | 14 | 21 | 6.5244928989103839e-15 | yes |
| case4 | W = 2^5, rel 1e-14 | [14/3] | 18 | 29 | 4.9849390405414507e-15 | yes |

All four re-fits meet their targets in binary64 on the 2,001- and 4,001-node
grids, with the denominator guard above 1e-3. With these four cells at their
nominal counts the reported comparison is 42 smaller, 3 equal and 0 larger, and
the reported total is 361.

The deposited three-outcome rule at tag `count-audit-2026-11-16`
(`results-corrected/reported-counts.json`) charges these four cells at their
returned arrays and gives 39 smaller, 3 equal and 3 larger, with a total of
392. That record remains the audit baseline; the four re-fits are the
additional step Paper C states.

## Method

The denominator is the deposited nominal Q truncated to q1..qk, held fixed. The
numerator is re-fitted by a linear minimax program (scipy HiGHS) in the
Chebyshev basis on a 2,001-point grid, with the residual rescaled to unit size
and up to four passes. The binary64-rounded coefficients are then scored with
the harness's own checker: monomial Horner, separate and fused multiply-add
routes, on the 2,001- and 4,001-point grids, against the harness's 60-digit
reference. The JSON files' `method` and `provenance` blocks record the exact
commands, inputs and digests.

## Files

- `m2-refit-result.json` — case1 and case2 (the M2 re-fits).
- `m3-m4-result.json` — case3 and case4 (the M3 and M4 re-fits), with the
  clean-edge and deep-control verdicts.
- `refit_m2.py`, `refit_m3_m4.py` — the producing scripts, as run.
- `true_c1.py` — the deep-control C1 check.
- `MANIFEST.sha256` — digests of the files above.
