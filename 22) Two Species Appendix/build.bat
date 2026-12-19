@echo off
rem build.bat - stage 22 programs (APPENDIX_2SPECIES.md section 0). Run from any folder.
rem   tasep2_alt.exe : folder-6 tasep2.c (unchanged, by relative path) linked with rng_alt.c (xoshiro256**)
rem   rng_dump.exe   : rng_alt.c test helper (tests Z1, Z2)
rem   tasep2_lk.exe  : bridge model + Langmuir kinetics, Mersenne Twister
setlocal
cd /d "%~dp0"
set FLAGS=-O2 -std=c11 -Wall -Wextra
set MT=..\Mersenne Twister
set T2=..\6) Two-Species BKL Monte Carlo\tasep2.c

gcc %FLAGS% -c "%MT%\mt19937ar_lib.c" -o mt19937ar_lib.o || exit /b 1
gcc %FLAGS% "-DTASEP_CFLAGS=\"%FLAGS% -lm (rng_alt.c xoshiro256**)\"" -I"%MT%" -o tasep2_alt.exe "%T2%" rng_alt.c -lm || exit /b 1
gcc %FLAGS% -DRNG_ALT_DUMP -I"%MT%" -o rng_dump.exe rng_alt.c || exit /b 1
gcc %FLAGS% -I"%MT%" -o tasep2_lk.exe tasep2_lk.c mt19937ar_lib.o -lm || exit /b 1
echo build OK
