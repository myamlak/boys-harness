# Paper C's figure script and conditioning record

These are the two files Online Resource 1 cites as records, deposited unchanged
from the manuscript tree so a reader can reproduce the plotted data and the
conditioning table:

- `make_paper_figures.py` writes `figures/counts.csv`,
  `figures/residual.csv`, the supplement's copies of both, and the per-target
  residual files. It reads `records/chebyshev_recount.json`,
  `results-corrected/reported-counts.json` and
  `results-corrected/corrected-counts-60dig.json` through the number
  checker's roots. No plotted value is typed in by hand.
- `coefficient_conditioning.json` carries the rows of Table S-conditioning:
  the rational evaluation conditioning at the control and headline cases,
  recomputed from the deposited coefficients.

## Regeneration check

Run from the manuscript tree, with `--harness-root` pointing at a
`boys-harness` checkout carrying the count records:

    python tools/make_paper_figures.py --harness-root <boys-harness>

On 2026-12-06 this rewrote 15 count rows and 22 residual rows, and the four
CSV files were byte-identical to the manuscript's committed copies
(`figures/counts.csv` sha256 8f03cfb2d1d4a939e64afb44f9af6c34ce9a4ca4e9c562197ad49372c111dc97,
`figures/residual.csv` sha256 2d4ae68a8ea4f31d40c58c6ab804a9aee1fb070eec394627d20d88b63c59d05e).
