# The 576-call composition factorial at v5.3.5

This record re-measures the composition factorial at the studied release
`v5.3.5`, so that Paper B's composition archive, its gate mutations and its
half-lane sweep all describe one source revision.

## Result

Both multiply-add routes reproduce the `composition-v533-2026-11-22` archive
byte for byte. The 494,208 rows per route and their references are identical:

| route | rows | decompressed sha256 |
| --- | --- | --- |
| fused | 494,208 | `65c223da9eeb225ac4ba45ae713ef86e133af521af005b3cddd30257aafaa255` |
| separate | 494,208 | `7d1748cc97551e1528734960503ad821d100d17ab12c6e2d15f1c5417be4192a` |

The driver reports 0 refused cells and 0 readings over the published figure on
each route. Every number in the paper's composition section therefore stands at
v5.3.5.

## Build and run

Kernel: boys v5.3.5, annotated tag object
`d9913f823dc8324fbca64ade0bcc6519b2bd0591`, commit
`6234a5f1e45ec8cb68ffca7f0e4ab2f026ac3b3b`, tree
`b0bce3735c20cc900976d8dd9e165c32e1fd22d7`.
Harness: the composition-audit driver at `0b2fd29`.

MSVC 19.51.36260, Visual Studio 18 2026, CMake 4.4.2. Two builds, one per
multiply-add route:

```powershell
cmake -S composition-audit -B build-fused -G "Visual Studio 18 2026" -A x64 `
    -DBOYS_SOURCE_DIR=<boys-v5.3.5> -DBOYS_MULADD_SEPARATE=OFF
cmake --build build-fused --target measure-interaction --config Release
$env:BOYS_CANARY_HINT_ONLY = "1"
build-fused\Release\measure-interaction.exe `
    --arguments composition-audit\records\arguments.csv `
    --reference composition-audit\records\reference.csv `
    --out results-fused\cells.csv --env results-fused\environment.txt `
    --canary-samples 1
```

The separate route is the same with `-DBOYS_MULADD_SEPARATE=ON` and
`results-separate`. The fused run took 112.0 s and the separate 124.6 s.

The deposited arguments and reference are the v533 record's own:
`composition-audit/records/arguments.csv` (16 exact + 10 generic per lane;
working-tree sha256 `3ce404b5...`, the CRLF copy of the LF checkout
`04eb574b...`) and `records/reference.csv` (60-digit, sha256 `7aa5c584...`).

## Files

- `results-fused/cells.csv.xz`, `results-fused/environment.txt`
- `results-separate/cells.csv.xz`, `results-separate/environment.txt`
- `MANIFEST.sha256`
