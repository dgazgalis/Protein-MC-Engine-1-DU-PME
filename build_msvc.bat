@echo off
setlocal
set "HERE=%~dp0"
set "OUT=%HERE%build\bin"
if not exist "%OUT%" mkdir "%OUT%"
if not exist "%HERE%build\obj" mkdir "%HERE%build\obj"

set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
set "VSINSTALL="
if exist "%VSWHERE%" (
  for /f "usebackq tokens=*" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSINSTALL=%%i"
)
if defined VSINSTALL (
  set "VCVARS=%VSINSTALL%\VC\Auxiliary\Build\vcvars64.bat"
) else (
  set "VCVARS=%ProgramFiles%\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat"
)
if not exist "%VCVARS%" (
  echo ERROR: vcvars64.bat not found. Install Visual Studio Build Tools with C++ workload, or use CMake.
  exit /b 1
)
call "%VCVARS%" >nul

cl /nologo /std:c++17 /O2 /DNDEBUG /W4 /fp:precise /permissive- /EHsc /bigobj ^
  /D_CRT_SECURE_NO_WARNINGS /D_USE_MATH_DEFINES ^
  /DPOCKETFFT_NO_MULTITHREADING /DPOCKETFFT_CACHE_SIZE=16 ^
  /I"%HERE%src" /external:I"%HERE%third_party\pocketfft" /external:W0 ^
  /Fo"%HERE%build\obj\\" /Fe"%OUT%\dupme_gcmc.exe" ^
  "%HERE%src\main.cpp" ^
  "%HERE%src\config.cpp" ^
  "%HERE%src\pme.cpp" ^
  "%HERE%src\system.cpp" ^
  "%HERE%src\recip.cpp" ^
  "%HERE%src\engine.cpp" ^
  "%HERE%src\selftest.cpp" ^
  "%HERE%src\bench.cpp"

if errorlevel 1 exit /b %errorlevel%
echo Built "%OUT%\dupme_gcmc.exe"
