# Release checks at boys v5.4.0, 2026-12-12

Re-runs, at release v5.4.0, the measurements earlier records made at v5.3.3 and
v5.3.5: the gate run, the full test suite, the seeded half-precision defect, the
composition factorial and the exhaustive half sweep. It also adds three scans of
the far region (x > 31) and the cost of a 33-order ladder.

## Kernel and host

- Kernel: `boys` tag v5.4.0, tag object `0a07adaab7c780e70033acf222f198acca3544fe`,
  commit `0524a66df8f8d295aa059161b3e69c478ae24d8a`, tree
  `849c3b941c1855e75e5d4833de80f29ff98f4d4f`.
- Host: Linux x86-64 (kernel 6.18), Intel Xeon @ 2.10 GHz, 4 cores; g++ 13.3.0
  (Ubuntu 24.04); CMake 3.28.3.
- Configure: `cmake -S boys -B build540 -DCMAKE_BUILD_TYPE=Release -DBUILD_CUDA=OFF
  -DBOYS_BUILD_TESTS=ON -DBOYS_FP16_SEAM=ON -DBUILD_EXAMPLES=ON`; build with
  `cmake --build build540 -j4`. Host-only: no device lane is measured.

## Gate and test suite, clean tree

- `build540/boys-accuracy-gate`, exit 0, 9.35 s. Claim book: 38 of 38 judged rows
  met (28 evaluated Verified, 2 literal, 8 met over a stated domain, 1 not carried).
  Lines 1-420 equal the committed `tests/data/boys_accuracy_gate_run.txt` except
  the verdict-mode header line. CPU-only combination block: 96 of 192 certified.
  Output: `gate-clean.txt`.
- `ctest --test-dir build540 --output-on-failure`: 25 of 25 passed, 373.9 s.
  Output: `ctest-clean.txt`.

## Seeded defect

`mut1-v540.diff` is the `mut1-v535.diff` of `gate-mutation-runs-v535-2026-12-01/`
with its hunk moved to line 509: the 8-wide half-precision region-B kernel
multiplies by a rounded reciprocal instead of dividing. Applied with `git apply`,
reverted with `git apply -R`.

- Gate: exit 1; claim book 36 of 38 judged rows met, 2 exceeded; not met:
  `code.half_simd_cells`, `code.half_domain_stop`. Worst cell fp16 simd-half
  region B, n = 32, x = 11.944741727643702: error 1.53895e-07 against 1.29802e-07
  (ratio 1.186). The store-half rows print the same figures as the clean run.
  Output: `gate-mutated.txt`.
- Full CTest on the mutated tree: 24 of 25 passed, only `boys-accuracy-gate`
  failed; 445 s, CTest exit 8. Output: `ctest-mutated.txt`.
- The mutated kernel (`boys::detail::BoysRegionBSimdF16`) is internal: no public
  entry point calls it at v5.4.0; tests and the gate call it directly.

## Composition factorial

The composition driver at v5.4.0 was run for both multiply-add routes over the
deposited design. Every one of the 494,208 returned values per route equals the
v5.3.3 cells in `composition-audit/v533-rerun/results-*/cells.csv.xz` (harness
v1.0.50). Only the fp16/bf16 published figure changes (1.5e-7 to 1e-7, and
2.5e-7 to 2e-7 with the plain reciprocal). Largest figure ratio per lane against
the v5.4.0 bound: fp64 0.473030, fp32 0.819125, fp16 0.993809, bf16 0.998693;
no row over. Outputs: `comp_compare_540.out` (new run against deposit),
`comp_recheck_540.out` (deposit re-read against the v5.4.0 figure). The 160 MB
cell files are not deposited because they are value-identical to the v5.3.3
deposit.

## Half sweep

`scripts/half_sweep.cpp` (the sweep of `half-sweep-v500-2026-12-05/`) at v5.4.0: raw output
sha256 `6f0f4cc23cdede6f7a116e804d5fee9dce6dc3d887b280a10eec9d1fb53327a7`,
byte-identical to the v5.0.0, v5.3.3 and v5.3.5 sweeps, so their margins stand.

## Far region and cost

- `far_relerr.out` (`scripts/far_relerr.cpp`): default far ladder against
  `tests/data/boys_far_gate_reference.csv` for x > 31, per order. 65,814 cells with
  a normal reference; relative error above 1e-13 at 23,184, above 1e-6 at 13,936,
  above 1 % at 6,317, above 10 % at 3,528, above 100 % at 289; all cells above
  1 % at orders 19 and higher. The corrected seed's worst relative error over the
  same cells is 2.65e-15.
- `far_arms.out`: values of the default, asymptotic and corrected-seed arms at
  five arguments (order 32).
- `ladder_cost.out` (`scripts/ladder_cost.cpp`): ns per 33-order double ladder,
  every output consumed. Far region (31, 200): default 13.6-14.9, asymptotic
  12.2-15.5, corrected seed 120-131; below 31: 20-32.
- `boys_grid_worst.out`: worst double-lane error of `BoysAllOrders` and
  `BoysAllN` on the gate grid and the 45-digit grid.
- `scripts/consumer_snippet.cpp` and `scripts/transcript_values.cpp`: a minimal
  consumer call and the values of the consumer transcript, checked at v5.4.0.

`MANIFEST.sha256` lists every file.
