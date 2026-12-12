# The evaluation-time check, run on a quiet machine.
#
# The first run of timing.exe warms the process and the caches; results.txt is
# the second run and the record. Both are kept.
#
#   .\run.ps1 -BoysRoot <boys checkout at v5.3.2>
#
param(
    [Parameter(Mandatory = $true)][string]$BoysRoot,
    [string]$Harness = ""
)

$ErrorActionPreference = "Stop"
if ($Harness -eq "") {
    $Harness = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
}

Push-Location $PSScriptRoot
try {
    python make_timing_data.py --boys-root $BoysRoot --harness $Harness
    if ($LASTEXITCODE -ne 0) { throw "make_timing_data.py failed" }

    cmd /c "$PSScriptRoot\build.bat"
    if ($LASTEXITCODE -ne 0) { throw "build.bat failed" }

    & (Join-Path $PSScriptRoot 'timing.exe') | Tee-Object -FilePath results-warmup.txt
    if ($LASTEXITCODE -ne 0) { throw "the warm-up run failed its accuracy check" }

    & (Join-Path $PSScriptRoot 'timing.exe') | Tee-Object -FilePath results.txt
    if ($LASTEXITCODE -ne 0) { throw "the recorded run failed its accuracy check" }
}
finally {
    Pop-Location
}
