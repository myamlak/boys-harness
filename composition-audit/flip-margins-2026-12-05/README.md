# Margins at the D84 rejection-boundary flips

This record answers the review question W5 of 2026-12-05: the certified D84
count is below the observed-only count on the fp64 builds, and the paper
attributes the difference to the full-cube measurement and transform
allowance. This record reports the estimate-minus-threshold margin at every
point where the two diagnostics disagree and checks each margin against the
allowance that separates them.

## Definitions

For each fp64 point and each target component \(t\):

- observed-only diagnostic: `est_t > kappa_t * eta + delta_t`, with
  \(\eta=\eta_Q\) the observed outside-family total;
- certified diagnostic: `est_t > kappa_t * eta_plus + delta_t`, with
  \(\eta_Q^+=\eta+\epsilon\,\Sigma_Q G_\beta\,\mathrm{mean}_a|\varphi_\beta(a)|
  +\Delta_{\mathrm{transform}}\);
- margin at a flip: \(m=\max_t(\mathrm{est}_t-\kappa_t\eta-\delta_t)\), positive
  because the observed-only diagnostic rejects;
- allowance: \(a=\max_t \kappa_t(\eta_Q^+-\eta)\). The flip is within the
  allowance iff \(m\le a\).

`est`, `eta`, `delta`, `kappa` and `eta_plus` are computed exactly as in
`composition-audit/eta-plus-2026-12-01/eta_plus_counts.py` (longdouble,
80-bit extended precision on this host).

## Result

| build | observed-only | certified | flips | worst margin / allowance | all within |
| --- | --- | --- | --- | --- | --- |
| fused fp64 | 792 | 758 | 34 | 0.8431108851218928 | yes |
| separate fp64 | 790 | 757 | 33 | 0.9436275455938197 | yes |

Every flip margin is strictly below its allowance, so the count difference is
fully attributed to the measurement and transform allowance, not to a change
in the measured estimate. The per-point margins, allowances and ratios are in
`flip_margins.json`.

## Reproduction

Host: WSL2 Linux x86-64, Python 3.14.4, numpy 2.5.2 (longdouble 63-bit
mantissa).

```sh
cd composition-audit/flip-margins-2026-12-05
BOYS_HARNESS_REPO=<this checkout> python3 flip_margins.py
```

The script writes `w5_margins.json` beside itself (the deposited file is
`flip_margins.json`, the same bytes). It reads:

- `composition-audit/records/cells/cells-msvc-fused.csv.xz`,
  sha256 `4af5694810099d07ac9eee268f20073f08d63242731d08a06ebc3d1328c0638d`;
- `composition-audit/records/cells/cells-msvc-separate.csv.xz`,
  sha256 `f3493c4ca6aceaf642bcb8e5ef4b4d330c1214f64e467e284c7526ed1094b5bb`;
- the D84 fixture and the eta-plus modules at harness commit `7c47fda`
  (tag `eta-plus-2026-12-01-v2` names the referenced eta-plus record).
