# Half-lane exhaustive sweep at v5.0.0

This record re-runs the exhaustive half-lane sweep at the measured tag
`v5.0.0`, so that Paper D's composition archive, dependency cones and
half-lane margins all describe one source revision.

The sweep harness and the 45-digit oracle are byte-copies of the
`half-sweep-v533` deposit. The binary16 and bfloat16 sweeps cover every
positive finite bit pattern at orders 0 to 32 (2,124,606 cells). The raw
sweep binary is byte-identical to the v5.3.3 and v5.1.1 sweeps:

    sha256 6f0f4cc23cdede6f7a116e804d5fee9dce6dc3d887b280a10eec9d1fb53327a7

The oracle reproduces the same worst cells and margins as the v5.3.3 record:
binary16 ratio 0.999299207482777 (margin 0.070079 per cent), bfloat16 ratio
0.9999150781501572 (margin 0.008492 per cent). Both are below the published
half-lane bound.

Files: `results-v500.json` (oracle output), `run-record.txt` (commands,
environment, exit codes and digests), `MANIFEST.sha256`.

**Metadata correction (2026-12-06).** The revision block of
`results-v500.json` named `v5.1.1` and its revision, a hardcoded field the
sweep driver does not set; the measured kernel is `v5.0.0` at commit
`482fd3388c276091834a6c12a642d9de2481c9f2`, as `run-record.txt` states. Only
those two identity fields changed: the result arrays, the 1,047,519 and
1,077,087 cell counts and the two worst ratios are unchanged. That correction was
tagged `half-sweep-v500-2026-12-05-fix1`; the current record is
`half-sweep-v500-2026-12-05-fix2` (below).

**Sources and replay (2026-12-06, fix2).** This directory now carries the
sweep's two sources, `half_sweep.cpp` and `half_sweep_oracle.py`, the
byte-copies this record's run used, so the sweep and the oracle are
reproducible from public files. The replay is the compile and oracle commands
in `run-record.txt`; it reproduces the raw sweep's sha256
`6f0f4cc2…` and the two worst ratios above.
