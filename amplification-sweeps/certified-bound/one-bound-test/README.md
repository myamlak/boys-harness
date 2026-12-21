# One-bound test (Paper A)

The one-bound test proves that evaluator X is more accurate than evaluator Y in a
comparison when the upper end of X's band interval over the comparison set,
max(|t| + C + eps), is below Y's largest measured error against the 60 digit
reference. `one_bound_test.py` applies it to every comparison of a test set,
sorts the comparisons into cases, and reports, for each unproved comparison,
the factor by which the winner's rounding bound would have to shrink.

| Test set | Input | Result |
| --- | --- | --- |
| main (836 arguments) | `../results-underflow-fix/cells_cert.csv` | `result-main.txt`: 41 of 97 proved |
| dense (9,353 arguments) | per-point dump written by `../first-grid/classification-9353/validate_first_grid_dump.py` | `result-dense.txt`: 46 of 99 proved |
| held-out (1,300 arguments) | per-point dump written by `heldout_dump.py` | `result-heldout.txt`: 42 of 98 proved |

`heldout_dump.py` is a copy of the deposited held-out containment test
(`../held-out-validation/heldout_containment.py`) with paths taken from the
command line, the held-out data root pointed at `held-out-v532`, and a
per-point dump written to `cells_cert_heldout.csv`. It reproduces the
deposited result (85,800 values, 0 violations, worst ratio 0.5689765).

## Reproduce

    python3 -I one_bound_test.py ../results-underflow-fix/cells_cert.csv
    python3 heldout_dump.py HARNESS_ROOT BOYS_V5.3.2_ROOT OUTDIR
    python3 -I one_bound_test.py OUTDIR/cells_cert_heldout.csv

`HARNESS_ROOT` is a checkout of this repository and `BOYS_V5.3.2_ROOT` a checkout
of the kernel at tag v5.3.2. Python 3 with mpmath.

## The one-bound test with a bound built in advance

`advance_one_bound.py` repeats the one-bound test with |t| replaced by a bound
on the approximation error built from the stored coefficients alone, with the
residual identity of `../../apriori-bound/bounds.py` (residual sampled at
1,600 points per fit with the largest change between samples added, and the
whole-interval Chebyshev coefficient bound). It also checks that the bound
contains |t| at every point of the comparison set. In the cell tables the
bands are named A1 and A2 (B1 and B2 in the paper) and the evaluators
`product` (direct) and `ship` (recurrence).

| Test set | Result |
| --- | --- |
| main | `result-advance-main.txt`: 29 of 97 proved (coefficient bound 28) |
| dense | `result-advance-dense.txt`: 34 of 99 (33) |
| held-out | `result-advance-heldout.txt`: 29 of 98 (28) |

    cd ../../apriori-bound
    PYTHONPATH=. BOYS_INCLUDE=BOYS_V5.3.2_ROOT/include/boys python3 ../certified-bound/one-bound-test/advance_one_bound.py CELLS_CSV

`coeffs_boys_include.py` is `apriori-bound/coeffs.py` with the header path
read from the `BOYS_INCLUDE` variable. Copy it over `coeffs.py` in a scratch
copy of `apriori-bound` before running (`PYTHONPATH=.` puts the directory
holding `bounds.py`, `core.py` and `coeffs.py` on the import path). The run
takes about 30 s on the main test set and 5 min on the dense test set.

`table_97.py` writes the LaTeX rows of the table of the 97 contested
comparisons on the main test set (`comparisons-main.tex`): the first seven
columns come from `one_bound_test.py`, and the last column records whether the
advance-bound test proves each comparison, read from the `proved:` list in
`result-advance-main.txt`.

    python3 -I table_97.py ../results-underflow-fix/cells_cert.csv > comparisons-main.tex

`exp_compare.py` compares Python's exponential on the machine that runs it
with the system values recorded at the held-out arguments
(`../held-out-validation/heldout-exp/exp_bits.txt`). Under Linux (glibc 2.39)
they differ by one unit in the last place at 5 of 1,300 arguments
(`result-exp-heldout.txt`).
