# The platform exponential at the 1,300 held-out arguments

Data deposit, not a release. It supplies the H3 probe of Paper A's held-out
grid, which the held-out containment record does not itself carry: the earlier
exponential probe covers the 9,541 arguments of the two main grids, and the
held-out arguments are disjoint from both by construction.

## Method

`exp_probe.cpp` in `../exp/` computes `std::exp(-x)` and `0.5 * std::exp(-x)`
at each argument and writes the bit patterns. The argument list
`xbits_in.txt` is the `x` column of `amplification-sweeps/held-out/data/grid.csv`
(1,300 arguments), each as its binary64 bit pattern.

The probe was compiled and run on Windows 11 with the Visual Studio 18
Community x64 toolchain (MSVC/UCRT; the platform of the primary record):

```
cl /nologo /O2 /std:c++17 exp_probe.cpp /Fe:exp_probe.exe
exp_probe.exe xbits_in.txt exp_bits.txt
```

`heldout_exp_check.py` compares each returned double with `mpmath.exp` at 100
decimal digits and reports the maximum relative departure in units of 2^-53.

## Result

- arguments: 1,300 (all read; one row each)
- worst `|E_hat / exp(-x) - 1|`: `1.08643124721e-16` at
  `x = 2.763409181989637`
- in units of 2^-53: `0.978570272015`
- arguments above `2^-52`: 0

The H3 premise is supported at every held-out argument. Both halves of the
probe are also recorded: `halfbits` equals `0.5 * expbits` at every row (the
probe writes both), and Python's `math.exp` matches the platform probe bit for
bit at the arguments the checker replays.

## Files

- `xbits_in.txt` — the 1,300 held-out arguments as binary64 bit patterns.
- `exp_bits.txt` — the probe's output, `xbits expbits halfbits` per line.
- `heldout_exp_check.py` — the 100-digit comparison.
- `summary.json` — the committed run's statistic and counts.

Run:

```
python -I heldout_exp_check.py
```

Exit 0 when the probe and grid agree in count and the statistic is computed.
