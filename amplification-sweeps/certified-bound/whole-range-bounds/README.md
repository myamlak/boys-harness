# Error bounds over whole argument ranges

Which of two Boys function evaluators has the smaller worst error over a whole
range of arguments? These scripts bound the error of one evaluator at every
real argument of the range and compare the bound with the largest measured
error of the other. If the bound is the smaller, the first evaluator is proved
to have the smaller worst error (the one-bound test).

The evaluators are the two of boys v5.3.2 (separate Chebyshev fits, and upward
recurrence) and `FmEval_Chebyshev7<double>` of Libint2 2.13.1. The ranges are
theta0 = 1.0855 to 5.9499 (B1) and 5.9499 to 11.8998 (B2), the orders 0 to 32.

The rounding bound follows every local rounding error with the signed weight
with which it reaches the result. The approximation error comes from the Taylor
series of F_n about the middle of each fit, with a proved remainder.

## Results

| file | what it shows |
| --- | --- |
| `result-16000.txt` | 16,000 subintervals per band. Proved over the whole range: 66 of 97 comparisons on the main test set, 77 of 99 on the dense and 68 of 98 on the held-out one |
| `result-4000.txt` | the same with 4,000 subintervals: 65, 77 and 68 |
| `result-all-sets.txt` | winners that differ between the test sets, and the test with the loser measured on all three sets: 77 of 99 proved |
| `result-check.txt` | the bound contains all 643,170 measured errors. Largest ratio 0.921 |
| `result-libint2.txt` | Libint2 against the separate fits: 86 of 132 proved over the whole range |
| `result-fptaylor.txt` | bounds from FPTaylor for shortened fits and for steps of the upward recurrence, for comparison with `sharp.py` |
| `result-parts.txt` | the recurrence evaluator's rounding error split by source |

In the result files case L means that the winner has the larger approximation
error, E that both are equal and S that the winner has the smaller one.

## Scripts

| file | what it does |
| --- | --- |
| `sharp.py` | the bounds of both boys evaluators, at single arguments or on subintervals |
| `range_sharp.py` | the one-bound and two-bound tests, at the tested arguments and over whole ranges |
| `check_sharp.py`, `check_heldout_paths.py` | the bounds against every measured error |
| `extras.py` | ratio of bound to actual error, factors missing in the comparisons not proved, ends of the plotted intervals |
| `lib_sharp.py` | the bound for Libint2 and its test |
| `check_libint2.py` | Libint2's operations, repeated in double precision, against its returned values |
| `parts.py` | splits the recurrence evaluator's rounding error by source |
| `all_sets.py` | winners and proofs with the three test sets taken together |
| `fptaylor_input.py`, `fptaylor_input_upward.py`, `fptaylor.cfg` | input for FPTaylor |
| `range_arb.py`, `range_proof.py`, `bounds.py`, `core.py`, `coeffs.py`, `lib_range.py`, `libemu.py`, `libtab.py` | helper modules |

## Run

Python 3.13 or later, from this folder:

    pip install python-flint mpmath numpy
    export BOYS_INCLUDE=<boys v5.3.2>/include/boys
    export LIBINT_CHEB7=<libint 2.13.1>/include/libint2/boys_cheb7_v2.h
    MAIN=../results-underflow-fix/cells_cert.csv
    LIB=../../../accuracy-claim-audit/a-libint2-cells-2026-12-05/cells.out.xz

    python3 range_sharp.py 16000 main=$MAIN dense=<dense.csv> heldout=<heldout.csv>
    python3 check_sharp.py $MAIN <dense.csv> <heldout.csv>
    python3 extras.py $MAIN
    python3 all_sets.py result-16000.txt $MAIN <dense.csv> <heldout.csv>
    python3 lib_sharp.py $MAIN $LIB 256 4000
    python3 check_libint2.py $MAIN $LIB

The dense table (108 MB) is written by
`../first-grid/classification-9353/validate_first_grid_dump.py`, the held-out table by `../one-bound-test/heldout_dump.py`. `parts.py` also needs `../code`
(set `CERT_CODE=../code`) and a built boys v5.3.2 checkout in `BOYS_ROOT`.

One case for FPTaylor (fit of order 2 in B1 cut to degree 10):

    D=10 python3 fptaylor_input.py 0 2 1.17 1.18 > in.txt
    fptaylor -c fptaylor.cfg in.txt
