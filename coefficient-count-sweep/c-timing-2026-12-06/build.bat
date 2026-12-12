@echo off
rem Build the evaluation-time check with the probe's flags and the pinned toolchain.
pushd "%~dp0"
call "C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" >nul 2>nul
cl /nologo /O2 /fp:precise /arch:AVX2 /std:c++17 timing.cpp /Fe:timing.exe /Fo:timing.obj
set CL_EXIT=%ERRORLEVEL%
popd
exit /b %CL_EXIT%
