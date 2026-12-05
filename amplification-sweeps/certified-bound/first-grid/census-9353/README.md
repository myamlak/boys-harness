# Ordering census on the 9,353-argument grid

The paper's band-aggregation census was run on the 836-argument grid. This
record runs the same test on the 9,353-argument first grid, over all 132
comparisons and the comparison set `x >= theta0 = 1.0855252345349333`, so the
headline does not rest on one grid.

## Result

- 132 comparisons, 0 separated. All 132 band intervals overlap, and all 33
  comparisons in each of the four band/metric groups overlap.
- The comparison closest to separation is A2 absolute order 17. Its band gap
  is `-1.5683606030122943e-19` (a positive gap separates), and the smaller
  upper endpoint is 3.567 times the larger lower endpoint (a ratio below 1
  separates). The 836-argument grid gives the same closest comparison, with
  gap `-1.5721896734254246e-19` and ratio 3.590.

The per-cell enclosure test ran first and passed on this grid as well:
617,298 delivered values, zero violations, the same worst measured-to-certified
ratio 0.7187499999993462 as the 836-grid validation (this is the `../README.md`
record's result; it reads the same cell table).

## Method

The cell table is the one `code/certify.py` writes in its per-cell pass. On
this grid `certify.py` then stops at its model-cell stage: that stage looks up
the 836-grid model record's predicted band-max arguments, which are not
arguments of this grid. The band stage is therefore applied separately, by
`census_band.py`, with `certify.py`'s interval formulas unchanged:

    eps = 1e-45 + 2^-51 |t|
    lo  = max(0, |t| - eps - C)          hi = |t| + eps + C
    relative: lo / F(1+1e-55), hi / F(1-1e-55)

per cell, then the largest lower and the largest upper endpoint separately
over the comparison set, per band, metric, order and evaluator. The script was
validated by running it on the 836-grid cell table, where it reproduces the
record's 132/132 overlap.

The first-grid cell table was produced with the v5.3.2 kernel; its
`boys_coefficients.hpp` digest is identical to the one the 836-grid certified
bound records (the coefficient identity between the releases).

## Inputs

| Input | Path | SHA-256 |
| --- | --- | --- |
| Kernel | boys v5.3.2, commit `6739447d8276` | `include/boys/version.hpp` `e2a1a783…`; `boys_coefficients.hpp` `d978d88b…` |
| Sweep reference | `../../product-amplification/first-sweep-9353/sweeps/product_amplification/data/reference.csv` | `c88a0af5bec51674fcbee78586911855299b1101f78c6fb8487e16fb39e5589b` |
| Delivered cells | `.../results/cells.csv` | `2a2c45d1d7f59b74f4d3aeca647b46e4e20e86c2fb1917767a21a725f86d7da6` |
| Per-order table | `.../results/per_order.csv` | `09d2fe8ce891546f2305c129955377138fd7a1781daa7fd6ed4ffdd58c311d57` |
| Model record (loaded by `certify.py`, unused by the band stage) | `../../inputs/model-record/prediction_record.csv` | `d146ab20bfe0bbcded9f241129359dfd0414c022f437d164c59c05ed03c8b218` |
| Exponential bits | `../../exp/exp_bits.txt` | `493afdc2e62ac94c3a38cdf994bd3b587ffa649ac95c32eda90c60542febd95d` |
| Derived cell table | (regenerated; 617,298 rows) | `cells_cert.csv` `4cb454b6b664129aff98df62a346266d6494925ca8a2968aaeef10be03b115ff` |

## Reproduction

From `amplification-sweeps/certified-bound`:

```
python -I code/certify.py --kernel <v5.3.2 checkout> \
    --sweep ../product-amplification/first-sweep-9353/sweeps/product_amplification \
    --model-record inputs/model-record --exp-bits exp/exp_bits.txt --out <dir>
python -I first-grid/census-9353/census_band.py <dir>/cells_cert.csv <outdir>
```

The first command writes `cells_cert.csv` and then exits at the model-cell
stage, as described above; the second applies the band stage and writes
`band_cert.csv` and `summary.json`.

## Files

| File | Contents |
| --- | --- |
| `census_band.py` | the band-aggregation and disjointness census |
| `band_cert.csv` | 132 rows: band, metric, order, certificate, band endpoints, attaining arguments, separation gap, cross ratio |
| `summary.json` | counts per group and the closest-to-separation comparison |
