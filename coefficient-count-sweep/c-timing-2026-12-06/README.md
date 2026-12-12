# Paper C's evaluation-time check

This directory records what the counted fits cost to evaluate. For five cases
whose counts the paper compares, it evaluates each family's counted fit in
binary64 at the case's 2,001 certifying nodes, checks that the fit still meets
its requirement there, and times the two evaluations on one quiet machine.

## Cases and fits

| case | cell | Chebyshev count | rational count |
| --- | --- | --- | --- |
| `refit1` | `W = 2^5`, relative `1e-13` | 25 | 15 |
| `refit2` | `W = 2^4`, relative `1e-14` | 20 | 14 |
| `refit3` | published width, relative `1e-14` | 20 | 14 |
| `refit4` | `W = 2^5`, relative `1e-14`, the running example | 26 | 18 |
| `certified` | published width, absolute `5e-14`, the certified case | 19 | 12 |

The rational arrays are the counted fits of the four numerator re-fits
(`coefficient-count-sweep/records/refit-2026-12-05`, tag
`c-refit-2026-12-05`) and, for the certified case, the certificate's stored
candidate (`count-optimality-2026-11-20`). The Chebyshev arrays are
regenerated from the kernel's generator at the recorded count. Every fit is
re-checked against its requirement on the case's 2,001-node grid before it is
timed, and all ten evaluations meet.

The evaluation forms are the counted forms: the Chebyshev fit by split
Clenshaw, and the rational pair by monomial Horner of the numerator and the
denominator with one division, both with fused multiply-add.

## Timing method

Each pass evaluates 1,048,576 arguments through the fit. The `x -> t` map is a
common step and is excluded from the comparison. Five passes are taken and the
median is reported. The first run of `timing.exe` warms the process and the
caches and is kept as `results-warmup.txt`; the second run is the record,
`results.txt`.

| case | Chebyshev ns/argument | rational ns/argument | ratio |
| --- | --- | --- | --- |
| `refit1` | 15.988 | 4.405 | 0.276 |
| `refit2` | 12.206 | 4.320 | 0.354 |
| `refit3` | 11.116 | 3.918 | 0.352 |
| `refit4` | 16.146 | 5.381 | 0.333 |
| `certified` | 12.225 | 4.599 | 0.376 |

The rational evaluation takes between 0.276 and 0.376 of the Chebyshev
evaluation time on the same fits and the same nodes.

## Provenance

| item | value |
| --- | --- |
| kernel | boys tag `v5.3.2`, generator `tools/gen_boys_coefficients.py` at that tag |
| host | Intel Core i7-9850H, 6 cores and 12 logical processors, Windows 11 |
| compiler | MSVC 19.51.36260 for x64, `/O2 /fp:precise /arch:AVX2 /std:c++17` |
| run | 2026-12-12, quiet machine, warm-up then recorded run |

## Files

| File | Contents |
| --- | --- |
| `timing.cpp` | the evaluation and timing driver |
| `make_timing_data.py` | assembles the five cases from the deposited records |
| `cases.json` | the five cases' arrays and their accuracy checks, readable |
| `cases.inc` | the same arrays as the driver's C++ input |
| `build.bat`, `run.ps1` | the pinned build and the run, warm-up then record |
| `results-warmup.txt`, `results.txt` | the warm-up and the recorded run |
| `MANIFEST.sha256` | SHA-256 of every file in this directory except itself |

## Reproducing

```
.\run.ps1 -BoysRoot <boys checkout at v5.3.2>
```

`make_timing_data.py` needs `mpmath` and `numpy`; run it without `-I`, because
isolated mode hides the user-site packages. The record is a property of this
host and this build, so a re-run elsewhere records that machine.
