@echo off
rem Run every case in cases.txt with imafft.exe and compare stdout, the
rem exit status and any .tree/.map file with expected\ (upstream MAFFT's
rem results on Linux x86-64).  Outputs go to out\, results to
rem out\results.txt.
rem
rem   run_tests.bat [PATTERN]     only cases whose name contains PATTERN
rem
rem Exit status 0: all identical.
setlocal
cd /d "%~dp0"
set "BIN=%~dp0imafft.exe"
if not exist "%BIN%" (echo no %BIN% & exit /b 2)
set "PATTERN=%~1"
rem byte comparison (IMAFFT_FC=fc for wine, whose fc has no /b)
if not defined IMAFFT_FC set "IMAFFT_FC=fc /b"
if exist out rmdir /s /q out
mkdir out
set /a pass=0, fail=0, total=0
echo Windows %PROCESSOR_ARCHITECTURE%: running cases.txt with %BIN%
for /f "usebackq tokens=1-4* delims=|" %%a in ("cases.txt") do (
	set "name=%%a"
	set "rc=%%b"
	set "tree=%%c"
	set "map=%%d"
	set "args=%%e"
	call :one
)
echo.
echo %pass% identical, %fail% different (details: out\results.txt)
if not %fail%==0 exit /b 1
if %pass%==0 exit /b 1
echo ALL IDENTICAL
exit /b 0

:one
if defined PATTERN (
	echo %name%| findstr /c:"%PATTERN%" >nul || exit /b 0
)
set /a total+=1
if not "%tree%"=="-" if exist "%tree%" del "%tree%"
if not "%map%"=="-" if exist "%map%" del "%map%"
"%BIN%" %args% >"out\%name%.out" 2>"out\%name%.err" <nul
set got=%ERRORLEVEL%
set "why="
if not "%got%"=="%rc%" set "why=%why% exit status %got% (expected %rc%);"
%IMAFFT_FC% "out\%name%.out" "expected\%name%.out" >nul 2>&1 || set "why=%why% stdout;"
if not "%tree%"=="-" call :side "%tree%" "expected\%name%.tree" "out\%name%.tree" tree
if not "%map%"=="-" call :side "%map%" "expected\%name%.map" "out\%name%.map" map
if not defined why (
	set /a pass+=1
	echo ok   %name%>>out\results.txt
) else (
	set /a fail+=1
	call :fail
)
set /a shown=total %% 100
if %shown%==0 echo %total% cases, %fail% different
exit /b 0

rem outside the if block: %why% may hold parentheses
:fail
echo FAIL %name%:%why%  imafft %args%>>out\results.txt
echo FAIL %name%:%why%
exit /b 0

rem :side PRODUCED EXPECTED KEEP EXT - the side file must exist iff expected, and match
:side
if not exist "%~2" goto noside
if not exist "%~1" (set "why=%why% no .%4;"& exit /b 0)
%IMAFFT_FC% "%~1" "%~2" >nul 2>&1 || set "why=%why% .%4;"
goto keep
:noside
if exist "%~1" set "why=%why% unexpected .%4;"
:keep
if exist "%~1" move /y "%~1" "%~3" >nul
exit /b 0
