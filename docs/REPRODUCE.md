# How to reproduce the stages

**Status:** the full run of every stage below was *not re-verified for this release*. Re-run for this
release: compilation of the three Plain Codes C programs (no warnings), `tasep1_exact.py --test`
(28/28 passed) and `tasep2_exact.py --test` (38/38 passed). Everything else is taken from the usage
lines of the scripts and from the stage test reports. Commands were copied from the files; check the
docstring of a script before using options not listed here.

## Environment and build order

- Python 3.12 with `numpy`, `scipy`, `matplotlib` (`pip install -r requirements.txt`). Commands below use
  `py -3.12` (Windows launcher); `python` works the same where it is Python 3.12.
- gcc, flags `-O2 -std=c11 -Wall -Wextra`. Tested on Windows (WinLibs); Linux/macOS untested. The
  `build.bat` files are Windows batch files.
- Build order of the C programs: (1) Mersenne Twister object `mt19937ar_lib.o`; (2) `tasep1.c`
  (stage 2, `build.bat`); (3) `tasep1_shock.c` (stage 4, `build.bat`); (4) `tasep2.c` (stage 6,
  `build.bat`); (5) stage 22 programs (`build.bat`, uses stage 6's `tasep2.c` by relative path).
  Several later stages use the stage-6 `tasep2` build (see each spec). The compact versions in `-- Plain Codes/` have their
  gcc lines in their header comments.
- Generated `data/` CSV, pickle and run files are **not stored**; only `*_digitized.csv` (values read
  from the published figures) and `data/test_report*.md` are kept. Scripts regenerate the rest.
  Outputs go to the stage's `data/` and `figures/` (or `Ref Figures/` for stages 2, 6).
- Keep the folder tree intact: scripts find each other by relative paths.

## Stages

Run times are quoted only where a spec or test report states them; otherwise "not stated".

| Stage | Purpose | Files | Commands (from the stage folder) | Needs / outputs / time |
|---|---|---|---|---|
| 1) One-Species TASEP Exact | exact one-species solutions | `tasep1_exact.py`, `fig_validation_1species.py` | `python fig_validation_1species.py` | none; figures. time not stated |
| 2) One-Species BKL Monte Carlo | BKL kinetic MC, one species | `tasep1.c`, `build.bat`, `test_kmc_1species.py`, `fig_validation_kmc_1species.py` | `build.bat`; `python test_kmc_1species.py` (`--reuse`, `K5 K6`); `python fig_validation_kmc_1species.py` | needs build, `-- Plain Codes/tasep1_exact.py`; test report cites a full fresh run of 226 runs, see `data/test_report.md` |
| 3) Comparison of BKL and Exact | comparison PNGs (PC1, PC2, PK3, PK5) | PNGs only | produced by stage 2's `fig_validation_kmc_1species.py` | no scripts here |
| 4) One-Species Shock | shock velocity and diffusion | `tasep1_shock.c`, `build.bat`, `test_shock_1species.py`, `fig_shock_1species.py` | `build.bat`; `python test_shock_1species.py` (`--s1`); `python fig_shock_1species.py` | needs build; time not stated |
| 5) Two-Species TASEP Exact | exact two-species (bridge) solutions | `tasep2_exact.py`, `fig_validation_2species.py` | `python fig_validation_2species.py [--recompute] [--only F5 F6 ...]`; tests: `py -3.12 "-- Plain Codes/tasep2_exact.py" --test` | test report: 81.4 s (original run); re-run here 216–242 s |
| 6) Two-Species BKL Monte Carlo | BKL MC, two species | `tasep2.c`, `build.bat`, `test_kmc_2species.py`, `fig_validation_kmc_2species.py` | `build.bat`; `python test_kmc_2species.py` (`--reuse`, `B4 B10`); `python fig_validation_kmc_2species.py` | needs build, stage 5; test report: fresh full run 295 runs, 550 s wall |
| 7) Comparison of BKL and Exact (Two Species) | comparison PNGs (TC1–TC6) | PNGs only | produced by stage 6's `fig_validation_kmc_2species.py` | no scripts here |
| 8) Two Species Large N | static large-N runs | `largeN.py`, `test_largeN.py`, `fig_largeN.py`, `digitize_ref_figs.py` | `python test_largeN.py --quick`; `python fig_largeN.py` (`--captions`) | needs stage-6 build; `--quick` stated < 5 min |
| 9) Two Species Large N Driven | periodic drive at large N | `driven.py`, `test_driven.py`, `fig_driven.py`, `digitize_yy_driven.py` | `python test_driven.py` (`--step1`, `D2 D5`); `python fig_driven.py` (`TD4 TD7`) | see spec for dependencies; time not stated |
| 10) Two Species Pulse Response | response to a boundary pulse | `pulse.py`, `test_pulse.py`, `fig_pulse.py` | `python test_pulse.py` (`--stop1`, `P2 P6`, `--batch-check`); `python fig_pulse.py` | time not stated |
| 11) Two Species Mean Field | mean-field and domain-wall theory | `meanfield.py`, `test_meanfield.py`, `fig_meanfield.py` | `python test_meanfield.py` (`M9 M10`); `python fig_meanfield.py` | per-test times in `data/test_report_meanfield.md` |
| 12) Two Species Fokker-Planck | reduced Fokker–Planck model | `fokkerplanck.py`, `test_fokkerplanck.py`, `fig_fokkerplanck.py` | `python test_fokkerplanck.py --step 3` (`F4 F7`); `python fig_fokkerplanck.py` (`TF4 VF2`) | per-test times in report |
| 13) Two Species C Round | entry-rate drives, fluxes | `cround.py`, `test_cround.py`, `fig_cround.py` | `python test_cround.py` (`G2 G6`, `S`); `python fig_cround.py` | see spec for dependencies; time not stated |
| 14) Two Species Exact Small N | Floquet spread and spectrum, exact small N | `exactn.py`, `test_exactn.py`, `fig_exactn.py`, `report_exactn.py` | scans via `exactn.py`; `py -3.12 test_exactn.py`; `py -3.12 fig_exactn.py` (`XF1 XF5`) | test runs after the scans; time not stated |
| 15) Two Species Drive Amplitude | shock speed against drive amplitude | `protA.py`, `sdamp.py`, `an_protA.py`, `xcheck.py`, tests, figures | `py -3.12 test_protA.py [workers]`; `py -3.12 test_sdamp.py`; `py -3.12 fig_protA.py`; `py -3.12 fig_sdamp.py` | `test_sdamp.py` about 1 min (re-analysis) |
| 16) Two Species Drive Protocols B | order parameter, switching, ratchet | `protB.py`, `test_protB.py`, `fig_protB.py` | `py -3.12 test_protB.py [workers]`; `py -3.12 fig_protB.py [--anim]` | time not stated |
| 17) Two Species Existing Data | analyses of existing data | `existing.py`, `fcs_exact.py`, `test_existing.py`, `fig_existing.py` | `py -3.12 existing.py cache`, then `existing.py analyse`; `py -3.12 test_existing.py`; `py -3.12 fig_existing.py` | needs stage-8/9 run files (not stored) |
| 18) Two Species Error Budget | error budget, estimator systematics | `errbudget.py`, `synth.py`, `test_errbudget.py`, `fig_errbudget.py` | `py -3.12 test_errbudget.py`; `py -3.12 fig_errbudget.py` | time not stated |
| 19) Two Species Optional | crossover width vs N, one-species traffic light | `optional.py`, `test_optional.py`, `fig_optional.py` | `py -3.12 optional.py run26 \| run21 \| exact \| mf \| analyze`; then `test_optional.py` | uses stage-6 `tasep2`; 14 workers |
| 20) Two Species Physics Extensions | period doubling, bias field, large deviations | `physext.py`, `scgf_exact.py`, `test_physext.py`, `fig_physext.py` | `py -3.12 test_physext.py core` / `all`; `py -3.12 fig_physext.py` | core tests need `data/MF_ramp.csv` (U7/U8) |
| 21) Two Species New Ideas | telegraph drive, slow bond, tracking | `newideas.py`, `exact21.py`, `test_newideas.py`, `fig_newideas.py` | `py -3.12 test_newideas.py core` (a few minutes) / `report`; `py -3.12 fig_newideas.py` | report tests need family outputs |
| 22) Two Species Appendix | second RNG, BKL vs naive, Langmuir kinetics | `appendix.py`, `exact_lk.py`, `rng_alt.c`, `tasep2_lk.c`, `build.bat`, tests, figures | `build.bat`; `py -3.12 test_appendix.py [core]`; `fig_appendix.py` | `core` = Z1–Z5, no KMC data |
| 23) Two Species MUTACO | inverse problem | `mutaco23.py`, `test_mutaco.py`, `fig_mutaco.py` | `python test_mutaco.py`; `python fig_mutaco.py` | plain NumPy; any Python 3 with NumPy. The scripts name a local virtual environment that is not included |
| 24) Two Species Delta-beta Transition | where the shock-speed estimators split | `transition.py`, `test_transition.py`, `fig_transition.py` | `py -3.12 transition.py analyse`, `transition.py old`; `py -3.12 test_transition.py` (about 10 s); `py -3.12 fig_transition.py` | needs its own run files (see spec) |
| 25) Two Species MUTACO Hysteresis | MUTACO on hysteresis-loop areas (exact N = 5, KMC N = 100, drive design) | `mutaco25.py`, `analyze25.py`, `analyze25_p2b.py` | `mutaco25.py tests`, `mutaco25.py p1|p2|p2b|p3 <target>`, then `analyze25.py` (needs the MUTACO package in its own environment) | needs stage 6 `tasep2.exe` and stage 23 adapter |
| 26) Two Species MUTACO Extensions | Cramer-Rao information pilots and condition choice with MUTACO | `ext26.py`, `cond26.py` | `ext26.py` (uses stage 25 simulators) | needs the MUTACO package and stage 25 |

The specifications (`*_2SPECIES.md`, `*_FIGURES.md`) in each stage folder describe the runs and tests in
detail; `data/test_report*.md` records the original results. Full reruns take hours; check the
specification of a stage for its run lengths before starting.

## Things the specifications mention that are not in this repository

- The project-rules file and the `-- Plain Codes/txt/` plain-text copies of the
  programs are mentioned in several specs and code comments. They are not part of this repository; the
  `.py` and `.c` originals are.
- The development log is included as `AI_LOG.md` (repository root).
- Published PDFs (the paper and other references) are not included.
- Scripts that overlay results on figures of the published papers (for example in stages 2, 8, 9, 11)
  expect the reference images in `Ref Figures/`. Those publisher images are not included; only the
  digitised `*_digitized.csv` values are. Such comparison figures and tests that need the images cannot be
  regenerated from this repository alone.
- Stage 23 refers to a local Python virtual environment and a `mutaco_setup` folder. Neither is included;
  plain NumPy is enough.
- Compact versions in `-- Plain Codes/`: `tasep2.c` is version 1.3, `tasep2_exact.py` is version 1.1.
