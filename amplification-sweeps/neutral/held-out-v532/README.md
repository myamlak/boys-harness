# Held-out exact-tag replay: Paper A's held-out score at boys v5.3.2

The held-out sweep's deposited record in `../held-out/` is a v5.1.1
measurement. The v5.3.1 replay in `../held-out-v531/` bound it to that tag.
This directory replays the same sweep against the exact v5.3.2 tag tree, the
release the manuscript studies.

## What it establishes

1. The 1300-argument grid, regenerated from the tag tree's band edges, is
   byte-identical to `../held-out/data/grid.csv` (sha256 `22f95bfb75f3...`)
   and the disjointness check passes against the 9541 distinct earlier
   arguments.
2. The kernel tree is the tagged one by content: all 62 headers and 14 source
   files hash to the v5.3.1 column of the certified-bound `v531-check` record
   with the version header's digest replaced by the v5.3.2 header's, because
   v5.3.2 moves only `include/boys/version.hpp`; the three reference-chain
   files hash to the second sweep's record.
3. The sweep's outputs at the tag are byte-identical to the v5.1.1 record.
   `cells.csv` (sha256 `252bd8df548fe118fcc04a805d20eae480ac032f521bcb694de1e5c4c5320d94`)
   and `admission.csv` (`d3110a880d331408e578c850febfb78d15c9cf3b3e35c9cf27fb9f68861bb0ae`)
   compare equal, as do `prediction_heldout.csv`, `band_summary.csv` and
   `per_order.csv`; `summary.txt` differs only in its reference-path lines.
4. The analysis outputs are byte-identical to the deposit and the score is
   unchanged: 58 commitments, 58 right, 0 wrong, 74 abstentions; the frozen
   rule commits 65 and is right 65 on the second sweep's own cells. The
   held-out containment figures (85,800 values, 0 violations, worst 0.5689765
   at B1 x = 0.68094, order 25, recursed) are unchanged by the byte-identical
   cells.

## Identity

| Item | Value |
| --- | --- |
| boys tag | `v5.3.2` (annotated tag object `058f10f273f37ca3b5769e9f1173c218f38fce6c`) |
| commit | `6739447d82765ae5f7f68351a99f418cd018dd9a` |
| tree | `71be8196d53c31c8ec5d9be2c9fb48453b297c4e` |
| version header sha256 | `e2a1a783004191cd76bfc952f56d3a2bece49935722c54fb8aee64553c89b27e` |
| evaluated files | 76 (62 headers, 14 source); the v5.3.1 column with the version header replaced |
| reference chain | identical to the v5.1.1 record (3 files) |
| flags | `/nologo /std:c++latest /O2 /EHsc /fp:precise /arch:AVX2` |
| python, mpmath | 3.14.7, 1.4.1 |
| reference.csv sha256 | `cd8e16761db6e47563550d3f375d0747c1474d10d160ce77388656d097e7c09d` |

## Relation to ../held-out and ../held-out-v531

The analysis, grid, provenance, sweep and their data are byte-identical copies
of the v5.3.1 replay. `kernel_record_v532.py` writes the v5.3.2 record from
`data/digests-v532.txt`, the v5.3.1 digest column with the version header's
digest replaced. `run.ps1` rebuilds against the tag and compares every output
with `../held-out/results`.

## Files

- `sweep_heldout.cpp`, `build.bat`, `run.ps1`, `grid.py`, `analyze.py`,
  `provenance.py`, `kernel_record_v532.py`
- `data/grid.csv`, `data/reference.csv`, `data/reference_validation.txt`,
  `data/digests-v532.txt`
- `results/`: the sweep outputs, the analysis outputs, the provenance, the
  kernel record and `comparison.txt`
