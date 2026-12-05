# First-grid enclosure validation

Paper A's conditional enclosure was validated on the 836-argument second grid
(55,176 entry-test points, zero violations). This record applies the same
per-cell test to the 9,353-argument first grid, which is the larger measurement
grid the paper's ordering results use.

## Result

- 617,298 delivered values (308,649 per entry), zero violations.
- Mode counts: 33 exact, 308,649 product, 43,296 downward, 8,040 seed,
  125,644 recursed, 131,636 shared-fit.
- Worst measured-to-certified ratio: 0.7187499999993462, at (A1, x = 0,
  order 24, recursed entry) — the same worst as the 836-grid validation.
- Runtime: about two minutes on the Windows machine named in `summary.json`.

The test is the archive's pointwise inequality
`|e - Delta| <= epsilon + C(x)`, with the 60-digit reference `F`, the exact-real
route value `R`, the measured delivered value `e_hat`, `e = e_hat - F`,
`Delta = R - F`, and `epsilon = 1e-45 + 2^-51 |Delta|`. The certificate code is
`../code` (`exactroute.py`, `model.py`); the reference and delivered cells are
the deposited first-sweep archive.

## Ordering census on this grid

The band-aggregation and disjointness census over the 132 comparisons is in
`census-9353/`. It certifies none of the 132 comparisons on this grid either:
all overlap, and the comparison closest to separation is A2 absolute order 17,
whose bands still overlap. `census-9353/README.md` gives the method, the
digests and the result.

## Inputs

| Input | Path | SHA-256 |
| --- | --- | --- |
| Kernel | `_a-exact-tag-replay-v532` (v5.3.2) | version.hpp declares 5.3.2 |
| Reference | `amplification-sweeps/product-amplification/first-sweep-9353/sweeps/product_amplification/data/reference.csv` | `c88a0af5bec51674fcbee78586911855299b1101f78c6fb8487e16fb39e5589b` |
| Delivered cells | `.../results/cells.csv` | `2a2c45d1d7f59b74f4d3aeca647b46e4e20e86c2fb1917767a21a725f86d7da6` |
| Exponential bits | `../exp/exp_bits.txt` (9,541 arguments, the union of both grids) | `493afdc2e62ac94c3a38cdf994bd3b587ffa649ac95c32eda90c60542febd95d` |

The delivered `cells.csv` is byte-identical to the v5.3.2 replay's
`run/cells-9353.csv` in `boys-crossover/exact-tag-replay-v5.3.2`, so the
validation is bound to the paper's release by execution as well as by the
deposited archive. The 60-digit reference is independently checked by the
MPFR/Arb record under `accuracy-claim-audit/mpfr-crosscheck/`: at all 33 orders
on this grid (308,649 cells) the largest relative difference is
`5.03e-60`, inside the enclosure's `5e-59` reference bound.

## Reproduction

From this directory:

```
python -I validate_first_grid.py --kernel <v5.3.2 checkout> --out .
```

`summary.json` records the counts, modes, worst ratio and input digests.
`first-grid-violations.csv` has no data rows when the validation passes.

## Files

| File | Contents |
| --- | --- |
| `validate_first_grid.py` | the check; reads the certificate model and the first-sweep archive |
| `summary.json` | counts, modes, worst ratio, input digests, environment |
| `first-grid-violations.csv` | one row per violation; header only here |
| `first-grid-validation.log` | the captured run |
