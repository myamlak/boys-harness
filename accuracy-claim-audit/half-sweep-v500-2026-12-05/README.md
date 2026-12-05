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
