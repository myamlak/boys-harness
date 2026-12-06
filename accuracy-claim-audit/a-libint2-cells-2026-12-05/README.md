# Libint2 per-cell Boys comparison against the product form

This record compares two Libint2 2.13.1 evaluators with the product-form Boys
evaluator measured in the paper, on the 646 arguments of the kernel's
accuracy-gate grid that lie inside the fitted bands. Those arguments are the
gate subset of the paper's 836-argument grid.

## Build and run

Host: WSL2 Linux x86-64, g++ 15.2.0, libint2 2.13.1.

```sh
g++ -std=c++20 -O2 -mavx2 -mfma -Wall -Wextra \
  -I /mnt/c/Users/myaml/dev/_boys-v532-wt/include \
  -I /mnt/c/Users/myaml/dev/libint-2.13.1/inst/include \
  probe_cells.cpp /mnt/c/Users/myaml/dev/libint-2.13.1/inst/lib/libint2.a \
  -o probe_cells
./probe_cells /mnt/c/Users/myaml/dev/_boys-v532-wt/tests/data/boys_accuracy_gate_reference.csv gate > cells.out
python join.py
```

The probe is the deposited `comparison-libint2` probe with two `PrintCell`
calls added for the `FmEval_Chebyshev7` and `FmEval_Reference2` evaluators. It
reads the 25-digit gate reference. `join.py` joins the per-cell values to the
paper's 836-grid delivered values and its 60-digit reference, and writes
`second-kernel.csv`.

## Results

The join covers 21,318 cells: 646 arguments at orders 0 to 32.

- The product form wins 13 of the 132 band-metric-order comparisons. Libint2
  Chebyshev7 wins 119, and none is a tie.
- Comparison-set maxima: the A1 maxima are taken over the arguments with
  x >= theta0, 222 of the 459 A1 gate arguments, and the A2 maxima over all of
  them. The product form's absolute error is smaller, with ratios 0.753 in A1
  and 0.780 in A2 against Libint2. Libint2's relative error is smaller, by
  factors 25.9 in A1 and 233.2 in A2.
- The product form's wins are A1 absolute orders 0, 2, 3, 17, 18 and 32, A2
  absolute orders 0, 1 and 2, A1 relative order 0, and A2 relative orders 0, 1
  and 2.

Over the whole A1 gate band, all 459 arguments, the absolute maxima are
1.6180e-16 for the product form at x = 0.152993489431098, order 0, and
2.0481e-16 for Libint2 at x = 1.085525234534933, order 0, a ratio of 0.790.
The whole-band per-order count is 16 product-form wins against 116 for
Libint2, with no ties. The B1 relative and both B2 rows coincide on either
basis. The earlier summary called the comparison-set maxima whole-band; they
are comparison-set maxima, as `join.py` defines them.

The comparison is delivered error only. No truncation estimate is derived for
Libint2, so it does not re-test the paper's enclosure.

## Exact recomputation

`libint_exact.py` recomputes each Libint2 error exactly, from the deposited
double value against the 60-digit reference, rather than from the probe's
extended-precision error against the 25-digit gate reference. It keeps all
132 winners, 13 product form and 119 Libint2 with no ties. The smallest
relative gap between the two maxima of a comparison is 2.73e-2, at A1
relative order 0, and the Libint2 comparison-set maxima move by at most two
units in the fifth significant figure. The script prints the largest relative difference between the probe's
extended-precision error and the exact error over cells where both are nonzero,
with the largest absolute difference (2.7e-20) and the counts of the cells
whose probe error underflows to zero, so the line is not read as a large error. `libint_check.py` re-runs the join and
prints both bases.

## Files

- `probe_cells.cpp`: the per-cell probe.
- `cells.out.xz`: the probe output, compressed.
- `join.py`: the join and per-order comparison.
- `second-kernel.csv`: the 132 per-order rows.
- `libint_check.py`: the independent join, over the comparison set and the
  whole band.
- `libint_exact.py`: the exact recomputation of the Libint2 errors.
- `libint_check.out`, `libint_exact.out`: their printed outputs.
- `MANIFEST.sha256`: the hashes of the files above.
