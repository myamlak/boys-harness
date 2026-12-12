# The stability pass's Chebyshev re-checks at boys v5.3.2

The 2026-10-22 stability pass (`coefficient-count-sweep/records/stability/pass_2026-10-22.json`)
records no generator. This deposit re-runs its Chebyshev doubled-grid checks with
the studied release: each of the thirty core rows (relative 1e-13 and absolute
5e-14, fifteen widths) is rebuilt on its 4,001-node doubled grid and its full
Chebyshev degree ladder, exactly as `stability_save_verify.py` prescribes.

## Identity and result

- Kernel tree: `boys` at tag `v5.3.2` (generator `1d8b88ac...`, header `d978d88b...`).
- The pass's recorded doubled counts are reproduced at twenty of the thirty rows.
- At the other ten rows the re-run returns one coefficient fewer: 2^-2, 2^0,
  2^3, 2^4 and ship at relative 1e-13, and 2^-2, 2^0, 2^3, 2^4 and 2^5 at
  absolute 5e-14. The drop is the split-Clenshaw repair's effect, the same
  repair that changes eleven of the forty clean-edge counts.
- The re-run's thirty counts equal the Chebyshev column of the stability table
  in the supplement exactly; the pass's own column is one higher at those ten
  rows. The pass's rational verdicts are untouched: the re-checks are
  Chebyshev-only, and the table's rational column is the pass's as measured.

## Run

    python stability_v532.py --boys-root <boys at v5.3.2> --out stability_v532.json

Needs mpmath and numpy. The output is deterministic.
