@echo off
call "C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" >nul || exit 1
cl /nologo /std:c++latest /EHsc /O2 /DNDEBUG ^
   /I C:\Users\myaml\dev\_q518-d-audit\boys-v500\include ^
   C:\Users\myaml\dev\_d-apriori\_probe_allorders.cpp ^
   /Fe:C:\Users\myaml\dev\_d-apriori\_probe_allorders.exe ^
   /link C:\Users\myaml\dev\_q518-d-audit\build-v500\boys-lib\Release\boys.lib
