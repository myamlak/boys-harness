# Corrected outside-family bound η_Q⁺ and the rejection counts

## Correction, 2026-12-01

The `d84_counts` output metadata originally wrote the fp64 epsilon for the fp32
lanes. The calculation always used the lane-specific value (2e-29 in fp64,
1e-22 in fp32). The metadata now writes `float(eps)`, and the JSON reports
1e-22 for both fp32 lanes. The counts are unchanged. The corrected record is
the tag `eta-plus-2026-12-01-v2`; the original tag `eta-plus-2026-12-01`
remains for history.

Theorem 1 of the paper assumes a supplied η_Q⁺ ≥ η_Q, the true weighted total
of the outside-family coefficients. The composition calculations formed the
full-cube coefficients from the recorded response `y = e + ν` and used their
weighted absolute sum directly. That observed total is not an upper bound on
the true coefficients. This record supplies the correction and reruns the
counts.

## Definition

For a declared family with complement Q and basis φ:

    η_Q⁺(t) = Σ_{β∈Q} G_β |ĉ_β(y;t)|
            + ε Σ_{β∈Q} G_β (1/N) Σ_a |φ_β(a)|
            + Δ_transform(t)

where `ε` is the per-cell measurement bound (assumption (iii)), and
Δ_transform is the enclosure of the coefficient transform.

The measurement factors are computed from the design families and the
full-cube basis:

| design | complement Q | factor Σ_Q G_β mean_a|φ_β(a)| |
| --- | --- | --- |
| D84 (pooled, corrected packed cone) | 60 | 680/9 |
| D21 (pathwise) | 15 | 170/9 |

## Transform enclosure

The transform is computed in 80-bit extended precision (numpy `longdouble`,
63-bit mantissa, `u₈₀ = 2⁻⁶³`) with the basis constants built at that
precision. The enclosure is the standard summation bound for that precision,
with a factor two for the basis constants' own rounding:

    γ = 2(N+1)u₈₀ / (1 − 2(N+1)u₈₀),   Δ_transform(t) = γ Σ_Q G_β (1/N) Σ_a |φ_β(a) y_a(t)|.

At the measured scale this is ≤ 1.5e-27 for the dominant fp64 allowance, i.e.
the correction is far below the printed bound values.

## Result

The allowance is small in absolute terms but the rejection boundary is sharp:
the positive margins `max_α(|ĉ_α| − κ_α η_Q − δ_α)` go down to 7.5e-30, so a
1.5e-27 allowance flips the fp64 count even though the bound itself is
2.77e-16.

| check | alias-only (observed) | with measurement and corrected η_Q⁺ |
| --- | --- | --- |
| D84 fused fp64 | 857 | **758** |
| D84 separate fp64 | 857 | **757** |
| D84 fused fp32 | 823 | 659 |
| D84 separate fp32 | 821 | 627 |
| D21 fused fp64 (4 paths) | 805, 821, 777, 780 | **552, 582, 403, 410** |
| D21 separate fp64 (4 paths) | 805, 817, 776, 778 | **548, 572, 402, 407** |
| D21 fused fp32 (4 paths) | 780, 775, 823, 823 | 525, 522, 602, 602 |
| D21 separate fp32 (4 paths) | 782, 776, 824, 824 | 527, 485, 576, 576 |

The fp32 counts are unchanged by the allowance; the fp64 counts are not. The
observed-only values 792/790/659/627 are the diagnostic with η_Q observed and
are not theorem-certified.

## Reproduce

```sh
BOYS_HARNESS_REPO=<checkout of this repository> python3 eta_plus_counts.py
```

Requires a platform whose numpy `longdouble` is extended precision (Linux/WSL),
Python 3. The script reads `composition-audit/records/cells/cells-msvc-*.csv.xz`
and the D84/D21 family modules in this repository, and writes
`eta_plus_counts.json` beside itself.
