@echo off
rem build.bat - builds the one-species shock program (teaching version) tasep1_shock.exe.
rem Usage: build.bat   (from any folder; works in the folder of this script)
rem The BKL core '..\2) One-Species BKL Monte Carlo\tasep1.c' is compiled into the program
rem unchanged (#include "tasep1.c" with the include path below). The tests also need
rem tasep1.exe: run build.bat in '..\2) One-Species BKL Monte Carlo' first.
setlocal
cd /d "%~dp0"
set FLAGS=-O2 -std=c11 -Wall -Wextra
set MT=..\Mersenne Twister
set CORE=..\2) One-Species BKL Monte Carlo

gcc %FLAGS% -c "%MT%\mt19937ar_lib.c" -o mt19937ar_lib.o || exit /b 1
gcc %FLAGS% "-DTASEP_CFLAGS=\"%FLAGS% -lm\"" -I"%MT%" -I"%CORE%" -o tasep1_shock.exe tasep1_shock.c mt19937ar_lib.o -lm || exit /b 1
if not exist "%CORE%\tasep1.exe" echo note: "%CORE%\tasep1.exe" missing, run its build.bat
echo build OK
