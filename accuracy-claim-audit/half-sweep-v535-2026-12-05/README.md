# Half-lane exhaustive sweep at v5.3.5

This record re-runs the exhaustive half-lane sweep at the studied release
`v5.3.5`, so that Paper B's half-lane margin is stated at the release the
paper studies.

The harness and the 45-digit oracle are byte-copies of the `half-sweep-v533`
deposit. The sweep covers every positive finite bit pattern at orders 0 to 32
(2,124,606 cells: 1,047,519 binary16 and 1,077,087 bfloat16). The raw sweep
binary is byte-identical to the v5.0.0, v5.3.3 and v5.1.1 sweeps:

    sha256 6f0f4cc23cdede6f7a116e804d5fee9dce6dc3d887b280a10eec9d1fb53327a7

The oracle reproduces the same worst cells and margins: binary16 ratio
0.999299207482777 (margin 0.070079 per cent), bfloat16 ratio
0.9999150781501572 (margin 0.008492 per cent). Both are below the published
half-lane bound.

Files: `results-v535.json`, `run-record.txt`, `MANIFEST.sha256`.
