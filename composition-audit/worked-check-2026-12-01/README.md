# Worked checks for the Paper D records, 2026-12-01

The scripts behind the per-interaction rejection counts, the pointwise
comparison tables and the cone-liveness table of the composed-bounds paper.
Each reads the deposited composition cube and the deposited design fixtures;
none writes into the harness.

## Inputs

| input | value |
| --- | --- |
| kernel | boys tag `v5.0.0`, revision `482fd3388c276091834a6c12a642d9de2481c9f2` |
| cube | `composition-audit/records/cells/cells-msvc-{fused,separate}.csv.xz` (the gcc archives are byte-identical pairwise) |
| design fixtures | tag `support-family-2026-11-22` (`corrected_frontier.py`, `instance.py`, `pooled_allowance.py`, `pooled_d75.py`) and tag `support-family-d84-2026-11-24` (`pooled_d84_record_check.py`) |
| environment | Python 3.14, numpy; Windows 11 |

Set `BOYS_HARNESS_REPO` to a checkout of this repository before running.

## Scripts

| file | computes | record |
| --- | --- | --- |
| `d84_measurement_check.py` | the D84 per-interaction rejection counts, alias-only and with the measurement term, at `epsilon = 2e-29` (fp64) and `1e-22` (fp32) and at the reference floor `1e-32` | `d84_measurement_check.json` |
| `d21_path_check.py` | the same criterion for D21 on each of the four 36-cell path cubes, both lanes and both builds | `d21_path_check.json` |
| `verify_frontier.py` | the pointwise family/full comparison: the eight frontier rows, the per-point distribution and the figure check | `results.json`, `frontier_rows.csv`, `distribution.csv`, `figures_per_point.csv`, `transport.csv` |
| `maxcell_scaled.py` | the rescaled maximum-cell check of the same comparison | `results_maxcell_scaled.json` |
| `design_rule_check.py` | the second-instance worked design check (S9.8) | `record.json` |
| `liveness_check.py` | the cone-liveness table (S7): for each option and region, the fraction of groups in which changing the option alone changes the delivered double, by packing level | printed table |

## Commands

```
set BOYS_HARNESS_REPO=<checkout of this repository>
python -I d84_measurement_check.py
python -I d21_path_check.py
python -I verify_frontier.py
python -I maxcell_scaled.py
python -I design_rule_check.py
python -I liveness_check.py composition-audit/records/cells/cells-msvc-fused.csv.xz
```

The first two write their JSON beside the script. `verify_frontier.py` takes
about twenty seconds. `liveness_check.py` filters the fp64 lane and reports
the exp and division-form axes; pass either fused archive (they agree).

## The counts and their sensitivity

The D84 fp64 counts are 792 (fused) and 790 (separate) with the measurement
term at `epsilon = 2e-29`, 857 alias-only, and 825 at the reference floor
`1e-32`. The count falls as `epsilon` grows: 755, 739, 724, 677 and 584 at
`2e-28`, `2e-27`, `1e-26`, `1e-24` and `1e-20` on the fused build. It is also
specific to the stated contrast basis for the three-level options.

## Integrity

`MANIFEST.sha256` hashes every file in this directory except itself.
