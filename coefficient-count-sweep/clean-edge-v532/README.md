# Clean-edge ladder re-measured at v5.3.2

This directory records the W1 re-measurement of the binary64 clean-edge
coefficient-count ladder at `a = 62`. The reference deposit is
`../clean-edge-2026-11-22/` (tag `clean-edge-2026-11-22-fix`), and the paper
marks its binary64 clean-edge counts for re-measurement with the routines of
the studied release, `v5.3.2`.

## Design

The design is the reference deposit's, unchanged: five widths (`2^-7`, `2^0`,
`2^5`, `ship`, `paper`) at eight relative targets from `1e-8` to `1e-15`, with
every width scaled by `a/x0 = 5.210150516837854` so that `W/a` matches the x0
ladder and the analytic transient lies below every target. The solver settings
are the reference's: a 2,001-node certifying grid, coarse stride 5, rational
scan 100 and refine 300 outer iterations, 60 Remez iterations, Chebyshev
degree mode `all`, and denominator degree cap `k <= 12`. `edge62_sweep.json`'s
`meta` cell records them.

One mechanical adjustment is needed at this release. The recorded harness
calls the generator's reference routine with its default cap of 300 terms,
which refuses arguments above about 145, and the `a = 62` widths reach
`x = 229`. The driver wraps that routine to allow 900 terms. The generator's
tail floor ends every sum that converges earlier, so every argument the default
cap carried evaluates unchanged.

## Result

The v5.3.2 re-measurement reproduces all 40 rational counts of the reference
deposit exactly: stored count, solver and delivered error. It returns 11 of the
40 Chebyshev counts one coefficient lower and leaves the other 29 unchanged.
The cause is the generator's split-Clenshaw odd seed, corrected between `v5.0.0`
and `v5.3.2` (commit `834bdbb`); the rational route is untouched.

| requirement | width | v5.0.0 | v5.3.2 | v5.3.2 delivered relative error |
| --- | --- | --- | --- | --- |
| 10^{-8} | published | 13 | 12 | 4.812e-9 |
| 10^{-9} | 2^0 | 7 | 6 | 3.091e-11 |
| 10^{-9} | shipped | 15 | 14 | 5.811e-10 |
| 10^{-10} | 2^0 | 7 | 6 | 3.091e-11 |
| 10^{-10} | shipped | 17 | 16 | 3.009e-11 |
| 10^{-11} | published | 17 | 16 | 9.650e-12 |
| 10^{-12} | published | 19 | 18 | 4.372e-13 |
| 10^{-13} | 2^0 | 9 | 8 | 1.108e-14 |
| 10^{-13} | shipped | 21 | 20 | 8.213e-14 |
| 10^{-14} | shipped | 23 | 22 | 4.432e-15 |
| 10^{-15} | shipped | 25 | 24 | 4.771e-16 |

`edge62_analysis.json` is the pre-registered analysis applied to this record.
The Chebyshev free-line residuals are 0.810, 0.417, 0.464, 0.464 and 0.500 at
the five widths, largest 0.810 at `2^-7`, with second differences 2, 1, 1, 1
and 1. The Chebyshev control holds at every width. The primary verdict stays
`mixed`, the rational family failing at `2^5` and the shipped width, and the
secondary verdict stays `transient-specific`, the rational family holding at
all five widths. The paper quotes these values, not the v5.0.0 record's.

`level_check_v532.json` applies the two-constant model's level comparison, from
tag `clean-edge-level-2026-12-05` and with the same rational side, to this
record. The largest deviation is two coefficients in each family, at the same
two cells as on the v5.0.0 record: `2^5` at 1e-8 for the Chebyshev counts and
the published width at 1e-8 for the rational counts.

No new pre-registration is needed. The protocol is the reference deposit's
pre-registered design and analysis. `analyze_edge62.py` is byte-identical to
the reference deposit's copy; it is included here so the record can be read on
its own.

## Provenance

| item | value |
| --- | --- |
| kernel | boys tag `v5.3.2`, revision `6739447d82765ae5f7f68351a99f418cd018dd9a` |
| generator | `tools/gen_boys_coefficients.py` at that revision, wrapped as described above |
| harness | the recorded harness `../count_sweep_recorded.py`, unchanged from the reference deposit |
| arithmetic | binary64 evaluation; mpmath reference at 60 digits with the generator's tail floor |
| run | completed 2026-12-07, `done: 40 rows`, console transcript in `run.log` |

## Files

| File | Contents |
| --- | --- |
| `edge62_sweep.py` | the sweep driver, with the reference-cap wrapper |
| `edge62_sweep.json` | the 40-row measurement record |
| `run.log` | the console transcript of the completing run |
| `analyze_edge62.py` | the reference deposit's analysis, unchanged |
| `edge62_analysis.json` | that analysis applied to this record |
| `level_check_v532.py`, `level_check_v532.json` | the level comparison applied to this record and its output |
| `MANIFEST.sha256` | SHA-256 of every file in this directory except itself |

## Reproducing and verifying

```sh
sha256sum -c MANIFEST.sha256
```

Regenerating the 40 rows needs a boys `v5.3.2` checkout for
`tools/gen_boys_coefficients.py`, the recorded harness
`../count_sweep_recorded.py`, and `mpmath`. The driver takes the kernel
directory and the harness directory as arguments and writes the record after
each row; run it without `-I`, because isolated mode hides the user-site
`mpmath`. The level check also needs `mpmath`, and likewise runs without `-I`.
