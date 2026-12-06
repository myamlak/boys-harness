# Size of the full-cube allowance in eta_Q+ (2026-12-06)

The pointwise-comparison and prospective records (support-family-d84-evidence,
worked-check-2026-12-01) evaluate the outside-family term with the observed
total eta_Q-hat, not with eta_Q+ of `eta-plus-2026-12-01-v2`. This record
measures the difference eta_Q+ - eta_Q-hat, the full-cube measurement allowance
(epsilon times the basis factor) plus the 80-bit coefficient-transform bound,
exactly as `eta_plus_counts.py` defines them, at every measured point.

## Command

    BOYS_HARNESS_REPO=<checkout of this tag> python -I allowance_max.py > allowance.out

## Result (`allowance.out`)

| design | lane | largest eta_Q+ - eta_Q-hat (both builds) |
| --- | --- | --- |
| D84 pooled | fp64 | 1.54e-27 |
| D84 pooled | fp32 | 7.82e-21 (fused), 7.79e-21 (separate) |
| D21 pathwise | fp64 | 3.81e-28 |
| D21 pathwise | fp32 | 1.91e-21 |

Every value is below 1e-12 of the smallest bound it enters (1e-13 on fp64,
1.5e-7 on fp32, in coefficient units), so no printed ratio in the paper changes
when the allowance is included. The first line of `allowance.out`
("components 144, permitted 75, ...") is printed by the imported
`pooled_allowance` module before `pooled_d84_record_check.py` corrects the
packed cone; the calculation uses the corrected family (84 permitted, 60
outside), which the D21 factor check (170/9 = 18.888889) and the D84 factor
(680/9) confirm.

Python 3.13.18, numpy 2.5.3, Linux. `MANIFEST.sha256` hashes the files.
