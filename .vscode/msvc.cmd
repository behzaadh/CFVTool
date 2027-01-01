@echo off
rem Runs a command with the Visual Studio C++ compiler (x64), for example: msvc.cmd cmake --build build
rem Uses the newest Visual Studio or Build Tools that is installed.
setlocal
set "PATH=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer;%PATH%"
set "VCVARS="
for /f "usebackq delims=" %%i in (`vswhere -sort -products * -find VC\Auxiliary\Build\vcvars64.bat 2^>nul`) do if not defined VCVARS set "VCVARS=%%i"
if not defined VCVARS goto :missing
call "%VCVARS%" >nul
where /q cl
if not errorlevel 1 goto :run
rem Newer Visual Studio versions can be installed with only the compiler of Visual Studio 2022.
call "%VCVARS%" -vcvars_ver=14.4 >nul
where /q cl
if errorlevel 1 goto :missing

:run
%*
exit /b %ERRORLEVEL%

:missing
echo Visual Studio with the C++ compiler was not found. Install the workload "Desktop development with C++".
exit /b 1
