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

The 40 stored counts are identical, row for row, to the reference deposit's:
zero differences across the ladder. The binary64 clean-edge counts therefore
do not depend on the release between `v5.0.0` and `v5.3.2`, nor on the raised
reference cap. The paper's clean-edge table and fitted slopes stand as measured
at `v5.0.0`, and they are now measured at the studied release as well.

No new pre-registration is needed. The protocol is the reference deposit's
pre-registered design and analysis, and the comparison rule is exact equality
of the 40 stored counts. `analyze_edge62.py` is byte-identical to the reference
deposit's copy; it is included here so the record can be read on its own.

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
`mpmath`.
