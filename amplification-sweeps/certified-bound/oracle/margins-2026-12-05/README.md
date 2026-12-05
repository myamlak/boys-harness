# Separation margins of the 48 oracle-separated comparisons

The oracle record classifies the 836-grid comparisons and reports that the
smallest magnitude-interval radius `h* = ||e| - |t||` separates 48 of the 126
strict comparisons in favour of the measured winner. This record measures how
far each of those 48 separations stands from contact: the band gap at `h*`.

## Result

- 48 of 126 strict comparisons separated, matching the oracle record's count.
- Every gap is positive. The smallest is `2.0542106645413298e-20`, at
  A2 absolute order 11, where the product-form evaluator separates.
- That margin is `38.61` orders of magnitude above the paper's
  reference-and-route uncertainty `5.066e-59`, so no oracle separation is
  reference-limited.

## Method

At `h*` the interval at a cell is `[max(0, |t|-h*), |t|+h*]`, with the
relative metric dividing by F at each point. The band interval takes the
maximum of the lower endpoints and the maximum of the upper endpoints
separately over the comparison set `x >= theta0`. The margin of a separated
comparison is

    max(lower_ship, lower_product) - min(upper_ship, upper_product),

positive exactly when the bands separate. `margins.py` recomputes the
measured ordering and the separation from the deposited cell table, so the
48-member set is re-derived rather than read off the oracle summary; the
count agrees.

## Inputs

| Input | Path | SHA-256 |
| --- | --- | --- |
| Cell table | `../../results-underflow-fix/cells_cert.csv` | `8041c727ac90c6d0ff9bc5552738e91ca9fd7abe09973ea0fad43756ba62fa6a` |
| Oracle summary (cross-check) | `../summary.json` | `86a474d24a74310cb0fce1fe4cf05987cdea7c04b27e573c899650474d68326d` |

## Reproduction

```
python -I margins.py ../../results-underflow-fix/cells_cert.csv <outdir>
```

## Files

| File | Contents |
| --- | --- |
| `margins.py` | the margin computation |
| `margins.csv` | 48 rows, ascending margin: band, metric, order, winner, margin, band endpoints |
| `summary.json` | the count, the smallest margin and its location, orders above the uncertainty |
