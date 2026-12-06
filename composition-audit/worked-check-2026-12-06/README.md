# Worked-check computations deposited for the Q-701 review

These are the four computations the Q-701 review of Paper D asked to deposit,
with their outputs. They read the composition audit's committed cell archives
and the `eta-plus-2026-12-01` module in this repository; none of them
regenerates the full cube.

Set `BOYS_HARNESS_REPO` to the root of this repository, then run:

```
python -I scale_check.py
python -I liveness_fp32.py composition-audit/records/cells/cells-msvc-fused.csv.xz
python -I obs_set.py
python -I reject_scale.py
```

## Outputs and the figures they establish

- `scale.out` — the largest coefficient on the support {pack, form} over the
  four paths and 858 points: 8.71e-17 on fp64, 5.38e-8 on fp32; and the largest
  permitted interaction coefficient on the two Chebyshev paths, 5.22e-8 on
  fp32. These are the figures the supplement's S7.2 paragraph states.
- `liveness.out` — the fp32 form axis is live at 2720 of 12672 region-A groups
  (21.5%) and 3716 of 7128 region-B groups (52.1%), counted with pack by
  argument; the fp32 exponential axis is dead in every region (0 of 12672,
  0 of 7128, 0 of 792 groups). A group is one measured point together with a
  setting of the other five options, as in the paper's Section 3.1. The
  script's docstring says "fp64 only", but the script reads the fp32 lane.
- `obs.out` — the fused build has 66 non-rejecting points, the separate build
  68; the separate build adds the two points x = 30.3 at n = 31 and 32.
- `rej.out` — of 792 rejecting points, 786 are at or below 64u of the absolute
  value, 550 at or below 64u of F_n/F_0, and 51 exceed 1e-15.

## Files

- `scale_check.py`, `liveness_fp32.py`, `obs_set.py`, `reject_scale.py` — the
  computations.
- `q701_design_check.py` — the independent design check `scale_check.py`
  imports for its basis.
- The four `.out` files — the printed results, made 2026-12-06 with Python
  3.14 and numpy 2.5.2.
- `MANIFEST.sha256` — the hashes of the files above.
