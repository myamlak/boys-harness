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
- Whole-band absolute error: the product form is smaller, with ratios 0.753 in
  A1 and 0.780 in A2 against Libint2.
- Whole-band relative error: Libint2 is smaller, by factors 25.9 in A1 and
  233.2 in A2.
- The product form's wins are A1 absolute orders 0, 2, 3, 17, 18 and 32, A2
  absolute orders 0, 1 and 2, A1 relative order 0, and A2 relative orders 0, 1
  and 2.

The comparison is delivered error only. No truncation estimate is derived for
Libint2, so it does not re-test the paper's enclosure.

## Files

- `probe_cells.cpp`: the per-cell probe.
- `cells.out.xz`: the probe output, compressed.
- `join.py`: the join and per-order comparison.
- `second-kernel.csv`: the 132 per-order rows.
