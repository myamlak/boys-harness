# MPFR/Arb cross-check of the Boys reference values

This record independently recomputes the Boys function with MPFR and Arb and
compares the result with the high-precision values deposited for Papers A and
C. It is a check of the reference route, not a new accuracy claim. No paper,
harness script or deposited value was changed.

## Definition and method

The Boys function is

    F_n(x) = integral_0^1 t^(2n) exp(-x t^2) dt,   n >= 0, x >= 0.

The MPFR reference uses two mathematical routes, both written from the
definition and sharing no code with the deposited mpmath generators:

- **Series**, for `0 <= x <= 300`:

      F_n(x) = sum_{k>=0} (-x)^k / (k! (2n + 2k + 1)).

  The `(-x)^k / k!` factor is shared across orders. The alternating series is
  summed at a working precision raised by the measured cancellation (largest
  term over each result), so every value carries at least the requested number
  of significant digits. Working precisions in the comparisons were 120 to 284
  decimal digits.

- **Leading large-x asymptotic**, for `x > 300`:

      F_n(x) = (2n-1)!! sqrt(pi) / (2^(n+1) x^(n+1/2))
               * (1 + R_n(x)),

  with the omitted relative term bounded by

      |R_n(x)| <= exp(-x) (2x)^n / (2n-1)!!   for x > n.

  At the threshold `x = 300`, `n = 32`, the bound is `10^-85.63`, well beyond
  the 60-digit target and far beyond the 25-digit gate values. The bound was
  also measured against the series at `x = 300.5` and `x = 400`.

Validation routes, used only to witness the two comparison routes, are the
lower incomplete gamma form `F_n(x) = gamma(n+1/2, x) / (2 x^(n+1/2))` and, for
`n = 0`, the elementary `sqrt(pi) erf(sqrt x) / (2 sqrt x)`.

Every deposited grid writes a round-tripping decimal spelling of a binary64 and
evaluates its reference at that exact double; this check parses the same
double and evaluates there. The Paper C F0/F1 samples were evaluated at the
decimal text by their own validator, so those two cells are compared at the
decimal argument.

An `N`-significant-digit value rounded to nearest differs from the true value
by at most half a unit in the last written decimal place, a relative
`0.5 x 10^-(N-1)`. The tables report both that half-unit bound and the one-unit
bound `10^-(N-1)`. A cell within one unit but outside half a unit is still
correct to `N-1` digits but its last written digit is not the correctly rounded
one.

## Precision stack

| Item | Version / value |
| --- | --- |
| Python | 3.14.7 (MSC v.1944, 64-bit) |
| gmpy2 | 2.3.1 |
| MPFR | 4.2.2 |
| MPC | 1.4.0 |
| python-flint / Arb | 0.9.0 (cp314 win_amd64 wheel), Arb working precision 500 bits = 150.5 decimal digits |
| Platform | Windows 11 (10.0.26200) |

Arb was installed only into the scratch tree
`C:\Users\myaml\dev\_mpfr-crosscheck\arbenv` from the wheel saved in
`C:\Users\myaml\dev\_mpfr-crosscheck\wheelhouse`; the system Python was not
changed.

## Precision in bits, and what the Arb side is

The comparison routes were run at 120 to 284 decimal digits, about 399 to 944
bits; the per-row working precision was raised by the measured cancellation, so
every value carries at least the requested significant digits. Arb ran at 500
bits (150.5 decimal digits) with at least 147.5 digits of relative accuracy.

The Arb side compares **midpoints**, not ball radii: the two Arb routes
returned identical midpoints at 140 printed digits on all 246 cells where both
are defined. Arb's radius field is therefore not used as an enclosure, and the
comparison corroborates the reference at the stated scale rather than
independently certifying it. Arb is built on MPFR for scalar arithmetic, so the
two sides are not independent at the arithmetic layer; they are independent at
the algorithm layer (the Taylor/asymptotic code with MPFR elementary functions
on one side, FLINT's incomplete gamma and 1F1 on the other).

## Self-validation

The MPFR routes were checked against independent witnesses before any deposited
value was compared. All non-identity witnesses agree at 87 digits or better.

| Witness | Cells | Worst relative difference | Digits | Location |
| --- | ---: | ---: | ---: | --- |
| `x = 0` against the exact `1/(2n+1)` | 33 | 1.53e-90 | 89.8 | n = 0..32 |
| `n = 0` series against the erf closed form | 18 arguments | 8.35e-107 | 106.1 | x = 1e-8 |
| Gamma route against the series | 42 | 4.11e-100 | 99.4 | x = 30 |
| Leading asymptotic against the series | 14 | 8.48e-88 | 87.1 | x = 300.5, n = 32 |
| Three-term identity `(2n+1)F_n - 2xF_(n+1) = exp(-x)` | 8 x-values | 9.13e-18 | — | x = 300, n = 8 |

The identity residual is relative to `exp(-x)`, not to the values. At `x = 300`
the right-hand side is about `5e-131`, so a residual of `9.13e-18` is an
absolute consistency of about `5e-149`; the residual measures the cancellation
the identity imposes, not the accuracy of the values. At smaller arguments the
same residual is 87.5 to 107 digits.

The leading asymptotic was compared with the series at `x = 300.5` and
`x = 400`. At `x = 300.5` the two resolvable cells lie inside the proven
bounds by factors `10^1.44` and `10^1.46`; at `x = 400` the bound is below the
series' own accuracy, so that comparison measures the series, not the
asymptotic.

## Comparison with the deposited records

Each row is one deposited value at one order and one argument. The maximum is
over every checked cell.

| Record | Stated digits | Cells | Max relative difference | Cell (n, x) | Half-unit / one-unit bound | Over half / over one | Runtime |
| --- | ---: | ---: | ---: | --- | --- | ---: | ---: |
| Boys v5.3.1 accuracy gate | 25 | 12,579 | 4.939053e-25 | (20, 8384.6429163002886) | 5e-25 / 1e-24 | 0 / 0 | 3.6 s |
| Boys v5.3.1 far gate | 25 | 16,114 | 4.939053e-25 | (20, 8384.6429163002886) | 5e-25 / 1e-24 | 0 / 0 | 8.8 s |
| Boys v5.3.1 committed 45-digit grid | 45 | 2,904 | 4.650726e-45 | (8, 10.655106119385133) | 5e-45 / 1e-44 | 0 / 0 | 0.5 s |
| Paper A R4 subset of that grid | 45 | 2,409 | 4.650726e-45 | (8, 10.655106119385133) | 5e-45 / 1e-44 | 0 / 0 | 0.5 s |
| Paper A amplification-form 60-digit | 60 | 27,588 | 4.973022e-60 | (14, 8.924886114081364) | 5e-60 / 1e-59 | 0 / 0 | 5.1 s |
| Paper A published product 60-digit (9,353 arguments) | 60 | 308,649 | 5.025976e-60 | (31, 2.8495020539109395) | 5e-60 / 1e-59 | 3 / 0 | 53.7 s |
| Paper A held-out 60-digit | 60 | 42,900 | 4.923594e-60 | (21, 0.8754445580652725) | 5e-60 / 1e-59 | 0 / 0 | 8.5 s |
| Paper C F0/F1 validation samples | 25 | 20 | 2.908349e-25 | (1, 43.899848152108487) | 5e-25 / 1e-24 | 0 / 0 | < 0.1 s |

Total: 413,163 cells in 81.2 s.

The gate and far-gate maxima sit at `x = 8384.64`, where the leading route is
used; the difference is the 25-digit rounding, not the asymptotic, whose bound
there is many orders below the printed precision. The gate was checked at
orders 0, 1, 2, 5, 10, 20 and 32 on all 1,797 arguments; the 45-digit and
Paper A 60-digit grids were checked at all 33 orders.

### Full-order extension

The gate and far grids were also checked at all 33 orders on every argument,
with `--orders all`. The v5.3.4 files are byte-identical to the v5.3.1 blobs
checked here (gate `a2a667ce4d8bfdba12bd902d76e1e1bc1ee607965ca74d7da6a49aaf2ddcd678`,
far `3ab4f11ebb44f062b484ecd9e065ea4bdb1b20b7ee73bc6b14309f277f6469d7`).

| Record | Cells | Max relative difference | Cell (n, x) | Over half / over one | Runtime |
| --- | ---: | ---: | --- | ---: | ---: |
| Boys v5.3.4 accuracy gate, all orders | 59,301 | 4.944563e-25 | (16, 11.235743927045055) | 0 / 0 | 9.2 s |
| Boys v5.3.4 far gate, all orders | 75,966 | 4.976318e-25 | (7, 4.5982080672604793e22) | 0 / 0 | 23.6 s |

The two full-order results are under `results-fullorder/`; the command and
exit code are in `commands.txt` and `logs/comparison-fullorder.log`.

### The three product cells outside the half-unit bound

Paper A's published product record was generated at 60 working digits with no
guard digits, unlike the amplification-form and held-out records, which used
70 working digits. Three of its 308,649 cells have a last written digit that is
one unit away from the correctly rounded 60-digit value:

| n | x | Band | Deposited | MPFR | Relative | Digits |
| ---: | --- | --- | --- | --- | ---: | ---: |
| 25 | 0.7000882132372137 | A1 | 0.0100000332783341139234830373353100325256136252511725217090501 | 0.010000033278334113923483037335310032525613625251172521709050049848... | 5.015167e-60 | 59.30 |
| 31 | 2.8495020539109395 | A1 | 0.00100662904232619963433923053410616782115029535788190734048635 | 0.001006629042326199634339230534106167821150295357881907340486355059... | 5.025976e-60 | 59.30 |
| 17 | 11.094445155754963 | A2 | 0.00000100185639934319526822625092499728712385932989334504002966870 | 1.001856399343195268226250924997287123859329893345040029668694978...e-06 | 5.012426e-60 | 59.30 |

All three are within one unit in the last place (`1e-59`): they are correct to
59.3 significant digits, and the last of the 60 printed digits is not the
correctly rounded one. This is a last-digit effect of the record's
60-working-digit generation, not a disagreement beyond the stated precision;
the value is within one unit of the 60-digit representation, and nothing was
adjusted. The other 308,646 product cells, and every cell of the
70-digit-generated amplification-form and held-out records, are inside the
half-unit bound and correct to 60 digits.

## Arb cross-check

The same MPFR reference was compared with Arb on 279 unique cells: 25 arguments
spanning `x = 0`, subnormals, region A, region B's left edge, the far boundary,
`x = 300.5`, `10^3`, `10^6` and the binary32 maximum, at orders 0, 1, 2, 5, 10,
20 and 32, plus all 33 orders at four of those arguments (duplicate
argument-order pairs removed).

| Arb route | Cells | Agreement |
| --- | ---: | --- |
| `gamma_lower` against the MPFR series (`x <= 300`) | 251 | relative difference 0 at 140 printed digits |
| `hypgeom_1f1` against the MPFR series (`x <= 300`) | 251 | relative difference 0 at 140 printed digits |
| `gamma_lower` against the MPFR leading term (`x > 300`) | 28 | worst 8.484252e-88 at (n = 32, x = 300.5), inside the proven bound `10^-85.63`; two cells have a bound above the comparison floor of about `1e-110`, and neither exceeds it |

Arb's own relative accuracy was at least 147.5 decimal digits. Its two routes
returned identical midpoints at 140 digits on all 246 cells where both are
defined, so they act as one Arb route rather than two independent checks.

Arb is built on MPFR for scalar arithmetic, so the two sides are not fully
independent at the arithmetic layer. They are independent at the algorithm
layer: the Taylor/asymptotic code above and MPFR elementary functions on one
side, FLINT's incomplete gamma and 1F1 on the other. The two comparison routes
use no MPFR special function beyond `sqrt` and the constant `pi`; the
validation-only gamma and erf routes are not used for any deposited
comparison.

## Coverage and limitations

- The deposited 60-digit F_n grids cover `x` from 0 to the edge of region A at
  `kX0 = 11.899848152108484` (the largest stored argument is
  11.899848152108483), in bands A1 and A2 only. There are no deposited
  60-digit values in region B or region C. Far arguments are covered at lower
  stated precision: the 25-digit far gate spans 2,302 arguments from
  `kX1 = 28.98933773882074` to 3.4028234663852886e38, the 45-digit kernel grid
  reaches `x = 100`, and the Paper C F1 samples reach `x = 200` at 25 digits.
- Paper C deposits no 60-digit F_n grid. Its F0 reference is computed on demand
  by its generator at 60-70 decimal digits, and the 60-digit control uses a
  70-digit F0 reference. The only deposited Paper C F0/F1 values are the ten
  arguments at 25 significant digits checked above, so there is no deposited
  60-digit Paper C value to compare. This record does not run the Paper C
  generator.
- The accuracy-claim audit's 60-digit reference files are for Airy and sinh
  functions, not Boys, and are not applicable here. The Boys accuracy claims
  are registered against the gate grid, which is checked in full.
- The 9,352-argument compressed product reference is a strict subset of the
  published 9,353-argument record: one extra argument, `('A2',
  5.949924076054243)`, and no value mismatch on any shared argument. The
  seed-spliced reference is byte-identical to the amplification-form reference,
  and the held-out-v531 reference is byte-identical to the held-out reference.
  These copies are not independent corroboration; the six deposited 60-digit
  files reduce to three distinct value sets (836, 9,353 and 1,300 arguments).
- No deposited value beyond one unit in its last written decimal place was
  found. The three product cells above are within one unit but outside half a
  unit.

## Input revisions and digests

The three Boys input files are byte-identical to their counterparts at tag
`v5.3.1` (`d1e63f71c6f2501aecc6340e31216a42c2a390b9`), even though the local
checkout is at `dd8cd1a` (`v5.3.0-1-gdd8cd1a-dirty`; the dirty changes are
pre-existing and do not touch the reference files).

| Input | SHA-256 |
| --- | --- |
| `boys_reference.csv` | `e25cf343be108c21842f5590aa98cf73d32faa6bf772862cd8afcf39772f17e8` |
| `boys_accuracy_gate_reference.csv` | `a2a667ce4d8bfdba12bd902d76e1e1bc1ee607965ca74d7da6a49aaf2ddcd678` |
| `boys_far_gate_reference.csv` | `3ab4f11ebb44f062b484ecd9e065ea4bdb1b20b7ee73bc6b14309f277f6469d7` |
| amplification-form `reference.csv` | `514411570e902bc2320932a8ae6200d46e11d950471994c80c2775871f9a528d` |
| product 9,353 `reference.csv` | `c88a0af5bec51674fcbee78586911855299b1101f78c6fb8487e16fb39e5589b` |
| product 9,352 `reference.csv.xz` | `8eaff09875d7cc3b7e4ff4605a2260b21415c87af015c75f2f0b7935a7f1789e` |
| product 9,352, decompressed | `1e554a3540c6a15535b80f7f2597360bfc3a75919fa71d1496b284f348deb5b9` |
| held-out `reference.csv` | `cd8e16761db6e47563550d3f375d0747c1474d10d160ce77388656d097e7c09d` |
| R4 `r4-cells.csv` | `bb25a9941c2db265b2d3b4dd0bb71c25506fa0d66560a1e29239b6cb5fb3b596` |
| Paper C `f1_validation.json` | see `provenance.json` |

The Papers A and C input files are clean at harness HEAD `ce81388`
(`v1.0.35-1-gce81388-dirty`; the dirty state is pre-existing). The full
digests, commands, exit codes and revisions are in `provenance.json` and
`commands.txt`.

## Reproducing

From the scratch tree:

```bat
python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\boys_mpfr.py --validate --out C:\Users\myaml\dev\_mpfr-crosscheck\results\self_validation.json
python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\compare_references.py --sets gate,far,boys45,amplification,product,heldout,r4,paperc_f1 --outdir C:\Users\myaml\dev\_mpfr-crosscheck\results --summary C:\Users\myaml\dev\_mpfr-crosscheck\results\comparison_summary.json
python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\compare_arb.py --outdir C:\Users\myaml\dev\_mpfr-crosscheck\results --summary C:\Users\myaml\dev\_mpfr-crosscheck\results\arb_summary.json
python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\scan_inputs.py
python C:\Users\myaml\dev\_mpfr-crosscheck\scripts\check_duplicates.py
```

The Arb install used only the scratch tree:

```bat
python -m pip download python-flint --no-deps --only-binary=:all: -d C:\Users\myaml\dev\_mpfr-crosscheck\wheelhouse
python -m pip install --no-deps --target C:\Users\myaml\dev\_mpfr-crosscheck\arbenv C:\Users\myaml\dev\_mpfr-crosscheck\wheelhouse\python_flint-0.9.0-cp314-cp314-win_amd64.whl
```

Large comparison tables are stored xz-compressed. From `results/`, decompress
them in place before reading:

```sh
xz -dk results/product_comparisons.csv.xz results/heldout_comparisons.csv.xz \
      results/amplification_comparisons.csv.xz \
      results-fullorder/gate_comparisons.csv.xz results-fullorder/far_comparisons.csv.xz
```

## Files

- `scripts/` — the reference and comparison code. `boys_mpfr.py` is the MPFR
  reference and its self-validation; `compare_references.py` and
  `compare_arb.py` are the two comparison drivers.
- `results/comparison_summary.json` — every set, maximum, cell, per-band and
  per-domain maximum, route count and working-precision range.
- `results/self_validation.json` — the witness measurements.
- `results/arb_summary.json` — the Arb measurements.
- `results/*_comparisons.csv` and `*.csv.xz` — the per-cell tables.
- `logs/` — the captured runs.
- `provenance.json`, `commands.txt` — environment, digests, exact commands and
  exit codes.
