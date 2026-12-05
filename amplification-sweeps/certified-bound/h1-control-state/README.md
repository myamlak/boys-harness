# H1 probed: the floating-point control state at kernel entry

Paper A's hypothesis H1 assumes the default binary64 environment: round to
nearest, FTZ and DAZ clear, all exceptions masked, and the x87 control word at
its default. This record probes H1 rather than asserting it: a translation unit
built from the deposited harness policy (`PaperPolicy`, the same evaluation the
sweeps run) reads MXCSR and the x87 control word immediately before each kernel
call and again after it, over the held-out grid's 1,300 arguments. The calls
are the sweep's: one batch `BoysRegionAProduct<ProductMode::kFp64>` call per
band and one `BoysAllOrders<PaperPolicy>` call per argument.

## Build

Kernel: boys v5.3.2 (`include/boys/version.hpp` spells 5.3.2). Build with
MSVC, from a Visual Studio developer shell:

    cl /nologo /std:c++latest /O2 /EHsc /fp:precise /arch:AVX2 ^
       /I <boys-v5.3.2>/include ^
       /I <this-deposit>/amplification-sweeps/product-amplification/first-sweep-9353/sweeps/common ^
       mxcsr_probe.cpp /Fe:mxcsr_probe.exe

## Run and result

    mxcsr_probe.exe <this-deposit>/amplification-sweeps/held-out/data/grid.csv

Output (`mxcsr-run.log`):

    initial mxcsr=0x1F80 x87=0x0008001F arguments=1300
    final mxcsr=0x1FA0 x87=0x0008001F
    calls=1302 nondefault=0 changed_control_by_call=0
    distinct control: 0x1F80
    distinct status: 0x00 0x20
    distinct x87: 0x0008001F

The control state (bits 6-15: DAZ, exception masks, rounding control, FTZ) was
`0x1F80` on every one of the 1,302 calls, and no call changed it. The x87
control word was constant. The only bit movement is in the sticky exception
status flags (bits 0-5): the inexact flag `0x20` is raised by the arithmetic,
which is expected and is not part of the control state. The probe exits zero
when the control state is the default on every call and no call changes it.

## The validation grids (2026-12-05)

The same probe was run on the two validation grids' argument files:
`validation-grids/`. It records 838 calls on the 836-argument grid and 9,355
on the 9,353-argument grid, with the control state `0x1F80` on every call, no
call changing it and the x87 control word constant. With this record's 1,302
held-out calls, the three grids the paper reports total 11,495 probed calls,
none non-default.
