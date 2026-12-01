# Gate mutation runs at v5.3.5, 2026-12-01

A controlled comparison for Paper B: does the accuracy gate catch the historical
half-precision zero-return defect, and does the full default test suite catch
it? This record re-runs the 2026-11-28 comparison (harness tag v1.0.45, kernel
v5.3.4, a two-test filter) at the release the paper now studies, v5.3.5, with
the full default CTest configuration.

## Kernel and build

- Kernel: `boys` v5.3.5, annotated tag object
  `d9913f823dc8324fbca64ade0bcc6519b2bd0591`, commit
  `6234a5f1e45ec8cb68ffca7f0e4ab2f026ac3b3b`, tree
  `b0bce3735c20cc900976d8dd9e165c32e1fd22d7`.
- Host: Windows 11 Pro, version 10.0.26200, build 26200; Intel Core i7-9850H,
  6 cores / 12 threads, 32 GB RAM; MSVC 19.51.36260.0 (Visual Studio 18 2026,
  toolset 14.51.36231); CMake 4.4.2.
- Configure: `cmake -S . -B build-q669 -G "Visual Studio 18 2026" -A x64
  -DBUILD_CUDA=OFF -DBOYS_BUILD_TESTS=ON -DBOYS_FP16_SEAM=ON
  -DBUILD_EXAMPLES=ON`
- Build: `cmake --build build-q669 --config Release`
- The tree is a clean worktree at tag v5.3.5; the only change under test is
  `mut1-v535.diff`, applied with `git apply` and reverted with `git apply -R`.
  The build is host-only; no CUDA device lane is measured.
- The default option set (tests, examples, half seam, AVX2, no CUDA) registers
  24 CTest tests.

## Clean baseline

- Gate: `build-q669/Release/boys-accuracy-gate.exe --strict`, exit 0.
  Final claim-book line: `RESULT (the claim book): 38 of 38 judged rows met at
  this revision (29 verified outright, 9 met over a stated domain, 0 exceeded,
  0 vacuous only, 0 evidence absent, 1 not carried by this build, 0 recorded
  and not judged; none of the last five counted as met)`.
  Output: `gate-clean.txt`.
- Full CTest: `ctest --test-dir build-q669 -C Release --output-on-failure`,
  exit 0. `100% tests passed out of 24`; total 654.02 s. Output:
  `ctest-clean.txt`.

## Mutation: the historical reciprocal-form defect

The vector half routine in `src/boys_simd.cpp` multiplies by a rounded
reciprocal in the upward recurrence instead of dividing, the form the 2026-11-28
record called `mut1`. `mut1-v535.diff` is the same change regenerated against
v5.3.5; the diff does not move any registration anchor.

- Gate: exit 1. Claim book:
  `RESULT (the claim book): 36 of 38 judged rows met at this revision
  (27 verified outright, 9 met over a stated domain, 2 exceeded, ...)`.
  `NOT MET at this revision: code.half_simd_cells code.half_domain_stop`.
  Output: `gate-mutated.txt`.
- Full CTest on the same tree: `96% tests passed, 1 tests failed out of 24`.
  The only failure is `boys-accuracy-gate`; the other 23 tests pass. Total
  586.06 s. Output: `ctest-mutated.txt`.

The two direct SIMD tests in `boys-tests` sample order 8 only and draw
region-B arguments from 11.95 upward, while the defect is at order 32 and the
stored half argument is 11.9453125, one step below their range. The ordinary
suite therefore does not catch this defect; the registered gate rows do.

## Files

- `mut1-v535.diff` — the mutation against v5.3.5.
- `gate-clean.txt`, `ctest-clean.txt` — clean baseline transcripts.
- `gate-mutated.txt`, `ctest-mutated.txt` — mutated transcripts.
- `environment.txt` — the tag identities, host, compiler and commands.
- `MANIFEST.sha256` — every file except itself.

The 2026-11-28 comparison is a different record: kernel v5.3.4, tag v1.0.45,
a `ctest -R "^(boys-tests|boys-no-vector-fallback)$"` filter of two tests, clean
`38 of 39 judged rows met` and mutated `36 of 39`, in 77 s. It is not this
record and is not the v5.3.5 evidence.
