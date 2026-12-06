# Fresh-grid transport test of the frozen outside-family bound

Pre-registered test of the outside-family scalar frozen from the old archive,
measured on 26 arguments chosen and tagged before any cell was taken.

## Pre-registration

- Revision 1: tag `fresh-grid-prereg-2026-12-06`.
- Revision 2 (this deposit): tag `fresh-grid-prereg-2026-12-07`. Revision 1 was
  withdrawn before any measurement because two of its generic values narrow to
  the same bf16 value as other values (25.659 and 25.582 both to 25.625; 20.114
  and 20.12 both to 20.125), and the driver requires distinct per-lane
  arguments. Revision 2 keeps the seed, the region mix, the exact values, the
  frozen premises and the analysis script, and adds one rejection rule: a draw
  whose fp16 or bf16 narrowing coincides with an accepted value is redrawn.
  `protocol.md` records the amendment; `arguments_plan.py` generates the grid.

## Provenance

| item | value |
| --- | --- |
| kernel | boys v5.0.0, revision `482fd3388c276091834a6c12a642d9de2481c9f2`, clean tree |
| compiler | MSVC 19.51, Visual Studio 18 2026 generator, Release, AVX2 |
| routes | fused and separate, both measured |
| grid | `arguments-plan.csv`, sha256 `63d52c16aa3c3500a7917a1d8b99e651c6483e3dacbb3aaeb4fb76947b636313` |
| reference | 60-digit mpmath at each lane's exact narrowed input, 3,432 values |
| canaries (fused) | pre 4.44%, post 0.56% |
| canaries (separate) | pre 4.99%, post 2.30% |
| machine rule | quiet machine, alone; every wide canary refused before measuring |

The two routes were built with `BOYS_MULADD_SEPARATE=OFF` and `ON` from the
same source, after a cmake configure that reports the route in force. The
driver's environment file confirms `muladd_fp64`/`muladd_fp32` equal to the
requested route and records the canary readings.

Canary retries: the host showed intermittent ambient jitter (standalone reads
ranged 2.98% to 10.38%), so the runner was invoked repeatedly and every run
with a wide gate refused before measuring. The successful runs are the ones
recorded here; the fused cells come from the 16th attempt and the separate
cells from the 12th. No cell was measured under a wide gate.

## Files

| path | what |
| --- | --- |
| `cells/cells-msvc-fused.csv.xz` | the fused-route measurement, sha256 `b6efb6db95dc209034e0aaac3fcbf1234ecc8a2e1b3fdc5cc8efa566d13574c3` |
| `cells/cells-msvc-separate.csv.xz` | the separate-route measurement, sha256 `e19f6e19afd1b1f2bb7e49842c763f60298e60b5e93364807796611141179a3b` |
| `runs/msvc-fused/` | arguments, reference, environment, summary, manifest of the fused run |
| `runs/msvc-separate/` | the same for the separate run |
| `results.json` | the full analysis output, including the self-check and every row |
| `analyse_fresh.py` | the pre-registered analysis, unchanged from revision 1 |
| `frozen.json` | the frozen premises |
| `arguments-plan.json`, `arguments-plan.csv` | the revision-2 grid |
| `arguments_plan.py` | the grid generator |
| `protocol.md` | the pre-registered tests and the amendment |

The compressed cell files decompress to the measured `runs/*/cells.csv` byte
for byte (verified by sha256). The raw 171 MB files are not committed; each
run's `manifest.sha256` records their hashes. The runs' `compile_commands.json`
is absent because the Visual Studio generator does not write one.

## Commands

```
# fused
run_measurement.ps1 -QuietMachine -BoysSource <v5.0.0> `
  -Grid arguments-plan.csv -OutDir runs/msvc-fused -BuildDir <build-fused>
# separate (reuses the fused 60-digit reference)
run_measurement.ps1 -QuietMachine -BoysSource <v5.0.0> -MulAddRoute separate `
  -Reference runs/msvc-fused/reference.csv `
  -Grid arguments-plan.csv -OutDir runs/msvc-separate -BuildDir <build-separate>
# analysis (self-check on the old archive, then the fresh rows)
python -I analyse_fresh.py --cells fused=cells/cells-msvc-fused.csv.xz `
  --cells separate=cells/cells-msvc-separate.csv.xz --out results.json
```

## Self-check (must pass before fresh data)

On the old archive with the frozen scalars: zero coverage failures, fp64 path
ratio 1.0110507 (deposited 1.011051), worst fp32 ratio 1.7054026 (deposited
1.705403). All three checks pass in `results.json`.

## Results

Coverage test (pass = zero failing (point, configuration) pairs):

| arm | lane | design | failing pairs | largest ratio | at |
| --- | --- | --- | --- | --- | --- |
| fused | fp64 | D21 paths | 0 | 0.144240 | n=0, x=8.895 |
| fused | fp64 | D84 pooled | 0 | 0.922024 | n=2, x=10.141 |
| fused | fp32 | D21 paths | 0 | 0.192505 | n=0, x=9.444 |
| fused | fp32 | D84 pooled | 0 | 0.196672 | n=0, x=9.444 |
| separate | fp64 | D21 paths | 0 | 0.118772 | n=0, x=8.895 |
| separate | fp64 | D84 pooled | 0 | 0.922018 | n=2, x=10.141 |
| separate | fp32 | D21 paths | 0 | 0.192505 | n=0, x=9.444 |
| separate | fp32 | D84 pooled | 0 | 0.196672 | n=0, x=9.444 |

Premise check, max over the fresh grid of the observed outside-family total
divided by the frozen scalar:

| arm | lane | eta / eta_frozen | at |
| --- | --- | --- | --- |
| both | fp64 | 0.257570 | n=8, x=3.0 |
| both | fp32 | **1.510370** | n=0, x=9.444 |

**Finding: the frozen fp32 outside-family bound does not transport.** On the
fp32 lane the fresh archive's observed outside-family total reaches 1.51 times
the frozen scalar at n=0, x=9.444, so premise (ii) of the paper's Theorem 1
fails at that point. The fp64 lane stays at 0.258 of its frozen scalar. The
coverage inequality nevertheless held at every point and configuration,
including the point where the premise fails, because the other terms of the
bound left slack there (largest coverage ratio 0.193 on that row).

Pointwise family/full ratio (S9.5 formula, descriptive): fp64 D21 1.002852,
fp64 D84 1.002549, fp32 D21 2.010389, fp32 D84 2.019609, all four attained at
n=0, x=9.444 on fp32 and at the corresponding fp64 maxima reported in
`results.json`.

Rejection counts (Corollary 2 with eta_frozen in place of the measured eta plus):

| arm | lane | D21 (per path 00/01/10/11, all 0) | D84 |
| --- | --- | --- | --- |
| fused | fp64 | 0 | 108 |
| fused | fp32 | 0 | 1 |
| separate | fp64 | 0 | 107 |
| separate | fp32 | 0 | 1 |

## Compiler identity

The fresh grid was measured on MSVC only. The old archive's MSVC/gcc
byte-identity per route was not re-tested here, so no cross-compiler claim is
made for this grid.

## How the paper should use this

Under the paper's own decision rule this is the failure branch: one sentence in
the main text says the frozen bound did not transport on the fp32 lane, and the
supplement carries the eight-row table above. The coverage result remains true
on the fresh grid, and the fp64 premise holds, but the scalar cannot be
presented as a bound that travels to new arguments in fp32.
