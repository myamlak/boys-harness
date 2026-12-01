# Pointwise a priori rounding bound, per measured point

This record answers one question about the a priori bound of
`apriori-bound/`: at how many of the 858 measured points of the fp64 lane is
the pointwise rounding constant \(8\bar\varrho(x,n)\) below the library's
published fp64 figure, \(10^{-13}\)?

The question is not the global constant's. The global \(\bar\varrho\) is set
by one row per route; Proposition 2 of the paper holds with
\(\bar\varrho(x,n)\), the bound of the row that serves the point, and the
per-point values are far below the global value at most points.

## Result

| route | points with \(8\bar\varrho(x,n) < 10^{-13}\) | exceptions |
| --- | --- | --- |
| Chebyshev | **853 of 858** | extended-ladder points \((n,x)=(4,1.125)\), \((8,2.7)\), \((31,11.5)\), \((32,11.5)\), \((32,11.7)\) |
| rational | **555 of 858** | the 297 shipped rational region-B seed points (nine arguments from 12.0 to 30.5 at every order) and six region-A points, \((0,4.0)\), \((4,1.125)\), \((8,2.7)\), \((31,11.5)\), \((32,11.5)\), \((32,11.7)\) |

`summary.json` carries the counts, the failing points with their values and the
grid.

The bound is the rounding part. The fit-level term \(\bar\tau\) of the paper is
additional and is not bounded here.

## Inputs

- boys source at tag `v5.0.0`, commit `482fd338`, a worktree at
  `BOYS_SOURCE`;
- `composition-audit/records/cells/cells-msvc-fused.csv.xz` in this
  repository (the fp64, fused, MSVC archive the paper's primary grid uses);
- Python 3.14.7 with mpmath 1.4.1, as run here.

## Method

The four validation scripts that own the rows whose per-row maximum is above
the pointwise threshold were copied from `apriori-bound/` unchanged except for
a per-point dump:

1. `DUMP = []` added after `mp.mp.dps = 60`;
2. `DUMP.append((n, x, float(rel)))` added immediately after each
   `rel = R / F0` (the scripts' own per-point relative bound);
3. at the end of `main()`, `DUMP` is written as JSON to `$PW_OUT`.

No arithmetic, input or model changed. `scripts/orders_rat_g.py` differs from
the deposit's copy in one further line: its boys root is read from
`BOYS_SOURCE` instead of a hardcoded path.

The rows without a per-point dump enter with their deposited per-row maxima,
read from this deposit's own logs and `RESULTS-2026-12-01.md`:
Chebyshev 6.594e-15 (middle shipped), 1.67e-15 (packed), 2.082e-15
(tabulated), 2.194e-16 (extended fit), 3.348e-16 (uniform), 3.331e-16 (far);
rational 7.469e-15 (middle narrow), 7.462e-16 (served narrow), 3.449e-16
(uniform), 3.331e-16 (far). All are below the pointwise threshold, so they
cannot change the counts.

The pointwise value at a point is the maximum over the bodies that can serve
it, which is a bound valid for every configuration of the star's path.

## Reproduce

```sh
BOYS_SOURCE=/path/to/boys-v5.0.0 \
CELLS=/path/to/composition-audit/records/cells/cells-msvc-fused.csv.xz \
sh run_pointwise.sh
```

`run_pointwise.sh` writes the four dumps and runs the summary step. The
summary step is the analysis above; its inputs are the four dumps and the
archive.
