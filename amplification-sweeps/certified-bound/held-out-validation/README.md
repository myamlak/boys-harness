# The enclosure containment test on the held-out grid

This record applies the Paper A per-cell enclosure containment test to the
held-out grid (`amplification-sweeps/held-out/`): the same test as
`../first-grid/validate_first_grid.py`, on arguments disjoint from both earlier
grids. It is the out-of-sample check of the bound: the radius was designed and
validated on the two earlier grids, so containment here is a test against new
arguments rather than a replay.

## Method

The test is the deposited one, unchanged in its arithmetic:
`inside = |e - t| <= eps + C`, with `e` the delivered error against the 60-digit
reference, `t` the exact-arithmetic route value, `C` the model's running-error
radius and `eps = 10^-45 + 2^-51|t|`. The script is a copy of the deposited
validator with one change: the deposited exp-bits table covers only the earlier
grids, so the delivered `exp(-x)` double is computed with `math.exp` for the
held-out arguments. The model's exponential term already carries a conservative
bound for a one-ulp exp error, and the worst observed ratio is far below one.

## Inputs

| Input | SHA-256 |
| --- | --- |
| `amplification-sweeps/held-out/data/reference.csv` | `cd8e16761db6e47563550d3f375d0747c1474d10d160ce77388656d097e7c09d` |
| `amplification-sweeps/held-out/results/cells.csv` | `252bd8df548fe118fcc04a805d20eae480ac032f521bcb694de1e5c4c5320d94` |

Kernel: boys v5.3.2. Python 3.14.7 with mpmath; Windows 11 (10.0.26200).

## Result

- 85,800 cells (1,300 arguments x 33 orders x 2 evaluators).
- Paths: 5,511 downward, 42,900 product, 1,133 seed, 17,688 recursed,
  18,568 shared-fit.
- **0 violations.**
- Worst `|r|/C` = 0.5689765 at A1, `x = 0.6809357553706522`, order 25, the
  recursed evaluator.
- Elapsed 14.7 s; `heldout-violations.csv` carries the header row only.

## Reproduce

    python heldout_containment.py

The script reads the paths at its top: the harness root (this deposit), the
held-out grid, the kernel checkout at v5.3.2 and the exp-bits file. It writes
`summary.json` and `heldout-violations.csv` beside itself.
