@echo off
rem build.bat - builds the one-species KMC (teaching version) and runs test K1 (RNG).
rem Usage: build.bat   (from any folder; works in the folder of this script)
rem The compile flags are passed into the program with -DTASEP_CFLAGS so that every
rem output header records the flags actually used (project rules section 3).
setlocal
cd /d "%~dp0"
set FLAGS=-O2 -std=c11 -Wall -Wextra
set MT=..\Mersenne Twister

rem Mersenne Twister: separate translation unit (mt19937ar.c defines the macros N and M)
gcc %FLAGS% -c "%MT%\mt19937ar_lib.c" -o mt19937ar_lib.o || exit /b 1

rem Test K1: the library must reproduce mt19937ar.out exactly
gcc %FLAGS% -I"%MT%" -o mt_test.exe "%MT%\mt_test.c" mt19937ar_lib.o -lm || exit /b 1
"%~dp0mt_test.exe" "%MT%\mt19937ar.out" || exit /b 1

rem The simulation
gcc %FLAGS% "-DTASEP_CFLAGS=\"%FLAGS% -lm\"" -I"%MT%" -o tasep1.exe tasep1.c mt19937ar_lib.o -lm || exit /b 1

rem The compact version (final folder), for the identity test K17
gcc %FLAGS% "-DTASEP_CFLAGS=\"%FLAGS% -lm\"" -I"%MT%" -o tasep1_plain.exe "..\-- Plain Codes\tasep1.c" mt19937ar_lib.o -lm || exit /b 1
echo build OK
