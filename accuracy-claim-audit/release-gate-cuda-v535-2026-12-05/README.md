# Release accuracy gate on a CUDA build at v5.3.5

This record answers work item W4 of the 2026-12-05 review of Paper B: rerun the
shipped accuracy gate at the studied release on a CUDA build and deposit the
transcript, beside the host-only transcript already in the mutation record.

## Result

`boys-accuracy-gate --strict` exits 0. The claim book reports 38 of 38 judged
rows met (29 verified outright, 9 met over a stated domain, 0 exceeded, 1 not
carried by this build). The option space reports 192 of 192 members certified
and published, and all four device lanes measured on a card. The gate prints
its PASS line for the 38 rows it judges.

## Comparison with the committed archive

The committed `tests/data/boys_accuracy_gate_run.txt` at v5.3.5 is also a CUDA
build. Against it, every claim-book count and every option-space count in this
run is identical. A few device-diagnostic tallies differ:

| diagnostic | this run | committed archive |
| --- | --- | --- |
| split-clenshaw cells that differ (3230 cells) | 2015 | 2014 |
| fp64 values delivered in the two-member comparison | 346750 | 344490 |
| fp32 values delivered in the two-member comparison | 660 | 0 |
| fp64 arguments-axis tally (third column) | 886316 | 886550 |

These are device-level diagnostics outside the claim book; no judged row,
verdict or claim count changes. The committed archive was produced on a
different card. This host has a Quadro T1000 (4 GiB), driver 596.86.

## Files

- `gate-cuda.txt` — the full gate output, exit status 0.
- `environment.txt` — host, GPU, driver, CUDA, compiler, tag identities and
  commands.
- `MANIFEST.sha256` — digests of the files above.
