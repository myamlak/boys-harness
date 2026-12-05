# Boys against libint2 accuracy comparison at v5.3.5

This record re-runs the accuracy comparison of `compare_boys_accuracy.cpp`
against the v5.3.5 public headers, so that Paper B's libint2 comparison is
stated at the studied release.

The probe source is byte-identical to the one in
`accuracy-claim-audit/comparison-libint2/probe/`. Its output keys hardcode
`boys_v5.3.2` in the implementation label; that string is a label in the probe,
not a property of the headers. After normalising the label, the two grids in
this run are byte-identical to the v5.3.2 deposit: the two diff files here are
empty.

## Build and run

Host: WSL2 Linux x86-64, g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0, libint2 2.13.1.

```sh
g++ -std=c++20 -O2 -mavx2 -mfma -Wall -Wextra \
    -I /mnt/c/Users/myaml/dev/_boys-v535-wt/include \
    -I /mnt/c/Users/myaml/dev/libint-2.13.1/inst/include \
    .../comparison-libint2/probe/compare_boys_accuracy.cpp \
    /mnt/c/Users/myaml/dev/libint-2.13.1/inst/lib/libint2.a \
    -o compare_v535
compare_v535 boys_accuracy_gate_reference.csv boys_accuracy_gate_25digit > gate-grid.txt
compare_v535 boys_reference.csv boys_reference_45digit > 45digit-grid.txt
```

## Result

The gate grid has 59,301 cells (1,797 arguments x 33 orders); the 45-digit
grid has 2,904 cells. The Boys ladder and batch entries meet the contract on
all 55,524 contract cells of the gate grid and all 2,904 cells of the 45-digit
grid. The worst Boys errors are 4.58123210837777886e-15 (gate grid, n=32,
x=31.000000000000004) and 3.09707771581346769e-15 (45-digit grid, n=0,
x=0.0042169650342858229). The libint2 rows are identical to the v5.3.2
deposit. See `gate-grid.txt` and `45digit-grid.txt` for the four summary rows.

## Files

- `gate-grid.txt`, `45digit-grid.txt` — probe outputs.
- `diff-gate-vs-v532.txt`, `diff-45-vs-v532.txt` — empty, after the
  `boys_v5.3.2` label is normalised to `boys_vX`.
- `commands-and-output.txt` — the shell transcript of the run.
- `environment.txt` — tag identities, compiler, grid digests.
- `MANIFEST.sha256` — digests of the files above.
