# Release checks at boys v5.5.0, 2026-12-22

Checks at release v5.5.0: the accuracy gate, the full test suite including the
new integral-sum error test, the far-region scans, the arm values and cost of
a 33-order ladder, and the grid-wide worst errors. It follows the v5.4.0
release check; the default far representation changed at v5.5.0 from the bare
asymptotic ladder to the corrected seed, so the far-region scans now report
both the new default and the named bare ladder.

## Kernel and host

- Kernel: `boys` annotated tag `v5.5.0`, tag object
  `d2ce9cd7fec639ae0112cb50e6e6b86e50e78d07`, commit
  `f50e893beb20bf8fa3a439c51abc5455d768ad0a`, tree
  `224d965e198d587e1828be5fb527489e389ca9cc`. The tag was cut on the squash
  merge of PR #39; its tree equals the tested branch tree.
- Harness: `boys-harness` main commit
  `12600f48d795b260d652817da60b0cb61c96ef8d` plus this deposit.
- Host: Windows 11 x64, Intel Core i7-9850H @ 2.60 GHz (6 cores, 12 logical);
  MSVC 19.51.36260 (Visual Studio 18 2026), x64 Release; CMake 4.4.2; AVX2
  host. Host-only: no CUDA lane is measured.

## Build

Boys library, tests on, examples and benchmarks off, default fp16 seam on
and CUDA off, from the `v5.5.0` checkout:

    cmake -S boys -B build -DBOYS_BUILD_TESTS=ON -DBUILD_EXAMPLES=OFF -DBUILD_BENCHMARKS=OFF
    cmake --build build --config Release --parallel 8

The four C++ scripts in `scripts/` were compiled at Release with MSVC
`/O2 /EHsc /fp:precise /arch:AVX2`, `BoysFp16=1`, against the tag's
`include/` and linked with the tag's `boys.lib`. They are the v5.4.0 scripts
updated for the new default (`far_relerr.cpp` reports the default, the named
bare asymptotic ladder and the named corrected seed).

## Gate and test suite, clean tree

- `gate-clean.txt`: `boys-accuracy-gate --strict` exit 0; 38 judged rows of
  39, one not carried, PASS; version 5.5.0, inputs
  `src=b08ac615a9a6675e,include=9d845a83f4644132,gate=d9a56b9d1a48a563,grid=970db44ddb6a7da5,cmake=28ad032f9d4d515a`.
  The rebuilt host gate reads the same default rows; the recorded run in the
  boys repository is the CUDA gate run with 4 of 4 device lanes measured on
  a card.
- `ctest-clean.txt`: `ctest --test-dir build -C Release --output-on-failure --parallel 8`
  15 of 15 passed in 84.59 s, including `boys-tests` (84.58 s) and the gate
  (19.97 s). Clean exit 0.
- `integral-error.out`: `boys-tests --gtest_filter=BoysIntegralError.*` 3 of
  3 passed. Exact rounded cost ratio at most 0.92; the all-orders ladder and
  the order-by-order entries both peak at `E_L / (kappa_L 2^-53) = 208.54`
  at L = 16, against the test limit 500. The pre-change default read
  2.671e10 at L = 16 (the test failed).

## Far region and cost

The reference is the committed `tests/data/boys_far_gate_reference.csv`
(order, x, 25-digit value), restricted to x > 31 with a normal reference:
65,814 cells over orders 0..32.

`far_relerr.out` counts, per order and in total:

- Default at v5.5.0 (the corrected-seed far arm under the shipped
  all-orders row): relative error above 1e-13: **0**; above 1e-6: **0**;
  above 1 %: **0**; above 10 %: **0**; above 100 %: **0**. Worst relative
  error **9.007e-15** at n = 32, x = 31.03. (The named corrected-seed arm
  uses the build's default division form, refined reciprocal, and reads
  2.564e-15 at n = 32; the shipped all-orders row divides in the plain
  reciprocal, which accounts for the difference. Both are below the
  2^-45 = 2.84e-14 published relative figure.) The two agree bit for bit on
  25,570 of the 65,814 cells.
- Named bare asymptotic ladder: relative error above 1e-13: **23,184**;
  above 1e-6: **13,936**; above 1 %: **6,317**; above 10 %: **3,528**;
  above 100 %: **289**. Worst relative error **1.396** at n = 32, x = 31.
  These are the v5.4.0 default's own figures, now retired to the named arm.

`far_arms.out`: F32 values at x = 31, nextafter(31), 31.5, 35 and 50; at
`x = 31.000000000000004` the default reads 3.2822575294956349e-15, the bare
asymptotic arm 7.8634896378733907e-15, the named corrected seed
3.2822575294956156e-15, and `BoysSingle` the default value. Timings of the
n = 0..32 ladder over 200,000 arguments in (31, 200): bare asymptotic
23.7-27.7 ns, named corrected seed 189-210 ns, default `BoysAllOrders`
103-114 ns per argument.

`ladder_cost.out` (every output consumed): across the two reported
repetitions, region C (31, 200) default 124.1-187.2 ns, bare asymptotic
29.3-33.8 ns, named corrected seed 209.9-310.5 ns; below 31 ns per argument
default 36.0-72.5 ns.

`boys_grid_worst.out`: on the accuracy-gate grid (55,524 normal-reference
cells) and the 45-digit grid (2,904 cells), `BoysAllOrders` and `BoysAllN`
are bit-identical on every cell; no cell is over `1e-13 F_0(x)`; worst
absolute error 3.109e-15 at n = 0, x = 1e-12 and worst ratio 0.0311 at
n = 0, x = 0.0042169650342858229.

## Composition design

`composition-far-rows.out`: the deposited v5.3.3 composition design has
494,208 rows per route, of which 19,008 (4,752 per precision) are at x = 32.0
above `kFlatHi`; the fp64 rows above `kFlatHi` (4,752 per route) are the
design rows whose default far-arm values change at v5.5.0.

The composition factorial was re-run at v5.5.0 with the deposited
`composition-audit/records/arguments.csv` and `records/reference.csv`, both
multiply-add routes (two builds, `BOYS_MULADD_SEPARATE=OFF` and `ON`,
`BOYS_CANARY_HINT_ONLY=1`, one canary sample; the error rows are
deterministic). Each route printed `494208 rows, 0 refused cells-readings, 0
readings over the published figure` (`composition-run-fused.log`,
`composition-run-separate.log`, environments beside them).

`comp_compare_550.out` compares each route's cells with the deposited v5.3.3
cells (`composition-audit/v533-rerun/results-<route>/cells.csv.xz`):

- Returned values differing: **4,752** per route, all fp64, all at x = 32.0,
  1,584 in each division form. Every other returned value is identical.
- Published figure differing: 251,856 rows per route: the 247,104 half-lane
  rows changed at v5.4.0 (1.5e-7 to 1e-7 and 2.5e-7 to 2e-7 in the plain
  form), already recorded in the v5.4.0 release check, plus the 4,752 fp64
  rows.
- Worst figure ratio per lane: fp64 0.47303, fp32 0.819125, fp16 0.993809,
  bf16 0.998693; 0 rows over the published figure.

## Earlier records

The v5.4.0 release check and the v5.3.2 libint2 comparison describe the
default far arm as the bare asymptotic ladder. Their records remain valid for
the revisions they name; at v5.5.0 that arm is the named
`FarRepresentation::kAsymptoticRecurrence`, and the default is the corrected
seed recorded above.
