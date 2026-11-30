# apriori-bound-2026-11-30

The a priori rounding bound for the Boys function reported in the composed-bounds
paper, with its validation against the measured composition cube. The object is
the rounding part of the delivered value: the difference between the binary64
double the kernel returns and the exact-real evaluation of the same stored
formula at the same argument. The fit error is not part of it.

## Provenance

| item | value |
| --- | --- |
| kernel | boys tag `v5.0.0`, revision `482fd3388c276091834a6c12a642d9de2481c9f2`, annotated tag object `39cf4a13` |
| cube | `composition-audit/records/cells/cells-{msvc,gcc}-{fused,separate}.csv.xz` in this repository |
| harness tag the cube was recorded at | `v1.0.45` |
| reference arithmetic | mpmath at 60 decimal digits |
| environment | Windows 11, Python 3.14, MSVC 19.51 and gcc 15.2 for the four builds |

The MSVC and gcc archives are bit-identical pairwise, so the two compilers
deliver the same doubles on this cube:

```
4af5694810099d07ac9eee268f20073f08d63242731d08a06ebc3d1328c0638d  cells-gcc-fused.csv.xz
4af5694810099d07ac9eee268f20073f08d63242731d08a06ebc3d1328c0638d  cells-msvc-fused.csv.xz
f3493c4ca6aceaf642bcb8e5ef4b4d330c1214f64e467e284c7526ed1094b5bb  cells-gcc-separate.csv.xz
f3493c4ca6aceaf642bcb8e5ef4b4d330c1214f64e467e284c7526ed1094b5bb  cells-msvc-separate.csv.xz
```

## Contents

| file | what it is |
| --- | --- |
| `full_g.py` | region B, `[kX0, kFlatHi)`: the stored seed, the four division forms, the upward ladder |
| `region_a_g.py` | region A, all partitions: the tabulated band's downward recurrence (seeded by the policy partition's order-32 fit) and the extended band's per-order fits |
| `rat_margin.py` | exact Bernstein margins of every stored rational denominator; writes `_rat_margin.json` |
| `rat_b_g.py` | the rational region-B seed, numerator/denominator bounds, margin, quotient and ladder |
| `rat_a_g.py` | the rational route's served lower-region fits and the unserved Chebyshev fit |
| `uniform_g.py` | the uniform grid, Chebyshev member |
| `uniform_rat_g.py` | the uniform grid, rational member |
| `far_asym_g.py` | the far asymptotic body at `x >= kFlatHi` |
| `seed_bound.py` | the shared seed state recurrence (Clenshaw/Horner, fused/separate) |
| `_run_matrix.sh` | runs the eight scripts over the four cell archives |
| `RESULTS-2026-11-30.md` | the validation record: what passes, the per-path table, the resolved dispatch, limits |
| `_rat_margin.json` | the exact numerator and denominator of every certified margin |
| `_probe_allorders.cpp`, `_probe_allorders.bat` | the dispatch witness: compiled against the v5.0.0 tree, prints the narrow and shipped values at `(nmax=32, x=0.7)` |
| `_probe_narrow_dispatch.py` | the diagnostic that classified the cube's narrow region-A rows against the shipped and narrow stored formulas |
| `_b_*.log`, `_a_*.log`, `_u_*.log`, `_u_rat_*.log`, `_rat_b_*.log`, `_rat_a_*.log`, `_f_*.log` | the four-build matrix logs |

The cell archives themselves live at `composition-audit/records/cells/` in this
repository and are not copied here. The measured boys worktree is not part of
this repository; check out `v5.0.0` (`482fd338`).

## Commands

Set `BOYS_SOURCE` to a boys worktree at `482fd338` and `CELLS_DIR` to
`composition-audit/records/cells`, then

```
sh _run_matrix.sh
```

reproduces the 32 logs. A single script is run as, for example,

```
python -I full_g.py $CELLS_DIR/cells-msvc-fused.csv.xz \
    $BOYS_SOURCE/include/boys/boys_coefficients.hpp \
    $BOYS_SOURCE/include/boys/boys_impl.hpp shipped
python -I region_a_g.py $BOYS_SOURCE $CELLS_DIR/cells-msvc-fused.csv.xz
python -I rat_margin.py $BOYS_SOURCE
```

the last of which rewrites `_rat_margin.json` beside the script.

The witness is built with the measured tree and its library:

```
cl /std:c++latest /EHsc /O2 /DNDEBUG /I %BOYS_SOURCE%\include \
   _probe_allorders.cpp /link <boys-build>\Release\boys.lib
```

and prints, at `x = 0.7`, `out[32]` from the policy partition's fit and
`out[10]` from the reverse recurrence.

## Results

All 40 label rows of `region_a_g.py` per build report `under 0`. The fused MSVC
row is the one reported in the paper; the worst normalised bounds and tightest
bound-to-measured ratios across the certified paths are in
`RESULTS-2026-11-30.md` and in the paper's Table 6. The four builds agree on
every bound's order; the separate builds' tabulated worst is
`2.164e-15` against the fused `2.082e-15`, and the extended narrow fit is
`2.884e-17 / 3.903` against `2.765e-17 / 3.611`.

## Not claimed here

The scaled far table and the corrected-seed far representation are alternative
paths of the library, not the measured default: no cube row executes them, and
no bound is claimed for them. The by-order packed lane's scalar tier is the
certified scalar single lane; its vector bodies differ from the by-argument
lane by at most `2.7e-16` on the cube and are named, not re-derived.

## Integrity

`MANIFEST.sha256` hashes every file in this directory except itself.
