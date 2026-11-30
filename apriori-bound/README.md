# apriori-bound — the a priori rounding bound for the Boys function

The a priori rounding bound reported in the composed-bounds paper, with its
validation against the measured composition cube, at the corrected revision of
2026-12-01. Two corrections to the earlier model, both from the source and the
pinned build flags: the upward ladder step rounds twice in both builds
(`UpwardStep` is bare and contraction is pinned off), and the fast exponential
is bare in both builds (its constant is the two-rounding `6.10u`). The by-order
packed lane is now covered by a per-order model.

## Provenance

| item | value |
| --- | --- |
| kernel | boys tag `v5.0.0`, revision `482fd3388c276091834a6c12a642d9de2481c9f2`, annotated tag object `39cf4a13` |
| cube | `composition-audit/records/cells/cells-{msvc,gcc}-{fused,separate}.csv.xz` in this repository; the MSVC and gcc archives are bit-identical pairwise |
| reference arithmetic | mpmath at 60 decimal digits |
| environment | Windows 11, Python 3.14, MSVC 19.51 and gcc 15.2 for the four builds |

## Contents

| file | what it is |
| --- | --- |
| `full_g.py` | region B, `[kX0, kFlatHi)`: the stored seed, the four division forms, the upward ladder (two-rounding step, both builds) |
| `region_a_g.py` | region A, all partitions: the tabulated band's downward recurrence and the extended band's fits and ladder |
| `rat_margin.py` | exact Bernstein margins of every stored rational denominator; writes `_rat_margin.json` |
| `rat_b_g.py` | the rational region-B seed, numerator/denominator bounds, margin, quotient and ladder |
| `rat_a_g.py` | the rational route's served lower-region pairs and the unserved Chebyshev fit |
| `uniform_g.py` | the uniform grid, Chebyshev member |
| `uniform_rat_g.py` | the uniform grid, rational member |
| `far_asym_g.py` | the far asymptotic body at `x >= kFlatHi` |
| `orders_g.py` | the by-order packed bodies, Chebyshev route: the per-order seed bound in region A |
| `orders_rat_g.py` | the by-order packed bodies, rational route: the stored pairs for the served orders and the per-order fit otherwise |
| `seed_bound.py` | the shared seed state recurrence (Clenshaw/Horner, fused/separate) |
| `_run_matrix.sh` | runs the eight scalar scripts over the four cell archives |
| `RESULTS-2026-12-01.md` | the corrected validation record |
| `RESULTS-2026-11-30.md` | the earlier record, kept for provenance |
| `_rat_margin.json` | the exact numerator and denominator of every certified margin |
| `_probe_allorders.cpp`, `_probe_allorders.bat` | the dispatch witness against the measured tree |
| `_probe_narrow_dispatch.py` | the diagnostic that classified the cube's narrow region-A rows |
| `_b_*.log`, `_a_*.log`, `_u_*.log`, `_u_rat_*.log`, `_rat_b_*.log`, `_rat_a_*.log`, `_f_*.log` | the four-build matrix logs |
| `orders_*.log`, `orders_rat_*.log` | the per-order packed checks |

## Commands

Set `BOYS_SOURCE` to a boys worktree at `482fd338` and `CELLS_DIR` to
`composition-audit/records/cells`, then `sh _run_matrix.sh` reproduces the
32 matrix logs. The per-order checks are run per archive:

```
python -I orders_g.py $CELLS_DIR/cells-msvc-fused.csv.xz
python -I orders_rat_g.py $CELLS_DIR/cells-msvc-fused.csv.xz
```

and `python -I rat_margin.py $BOYS_SOURCE` rewrites `_rat_margin.json` beside
the script.

## Results

No validated row underbounds on either distinct archive. The corrected worst
normalised bounds: Chebyshev region B 6.594e-15, extended lower-region ladder
3.039e-14, rational region-B seed 1.038e-13; the packed region A 1.67e-15
(Chebyshev) and 1.26e-14 (rational pair). The packed half's overall worst is
the shared rational region-B seed. `RESULTS-2026-12-01.md` carries the full
record, including the bit-identity facts by which the region-B/far and uniform
packed rows inherit the scalar and grid bounds.

## Integrity

`MANIFEST.sha256` hashes every file in this directory except itself.
