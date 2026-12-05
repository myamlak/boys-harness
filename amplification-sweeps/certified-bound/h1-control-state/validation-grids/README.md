# The H1 control state on the two validation grids

The parent record probes H1 on the held-out grid's 1,300 arguments. This
record extends the same probe to the two grids the paper's enclosure and
census results use: the 836-argument second grid and the 9,353-argument first
grid.

H1 assumes the default binary64 environment: round to nearest, FTZ and DAZ
clear, all exceptions masked, the x87 control word at its default, and no
kernel call changing any of these. The probe reads MXCSR and the x87 control
word before and after every kernel call of the sweep's evaluation, as in the
parent record: one batch `BoysRegionAProduct<ProductMode::kFp64>` call per band
and one `BoysAllOrders<PaperPolicy>` call per argument.

## Build

Kernel: boys v5.3.2 (`include/boys/version.hpp` spells 5.3.2, commit
`6739447d8276`). Built with MSVC from a Visual Studio developer shell, the same
command as the parent record:

```
cl /nologo /std:c++latest /O2 /EHsc /fp:precise /arch:AVX2 ^
   /I <boys-v5.3.2>/include ^
   /I <this-deposit>/amplification-sweeps/product-amplification/first-sweep-9353/sweeps/common ^
   mxcsr_probe.cpp /Fe:mxcsr_probe.exe
```

## Runs

```
mxcsr_probe.exe amplification-sweeps/amplification-form/data/grid.csv
mxcsr_probe.exe amplification-sweeps/product-amplification/first-sweep-9353/sweeps/product_amplification/data/grid.csv
```

| Grid | Arguments | Calls | Non-default control | Calls that changed control | Exit |
| --- | ---: | ---: | ---: | ---: | ---: |
| 836 | 836 | 838 | 0 | 0 | 0 |
| 9,353 | 9,353 | 9,355 | 0 | 0 | 0 |

Both runs record the control state `0x1F80` on every call, the x87 control
word `0x0008001F` constant, and only the sticky status flags moving (the
inexact and underflow flags, `0x32`, which are not part of the control state).
The logs are `mxcsr-836.log` and `mxcsr-9353.log`.

Together with the parent record's held-out run, the control state has been
probed on all three grids the paper reports: 11,495 kernel calls, none
non-default, none changing the control state.
