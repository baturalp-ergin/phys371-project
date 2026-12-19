# Stage 24 test report: {'passed': 15, 'failed': 0, 'report': 19}

| id | test | expected | measured | verdict |
|---|---|---|---|---|
| D1 | W, N=200, Δβ=0.1 vs stage 18 | 0.2898 ± 0.0079, 3σ | 0.2972 ± 0.0030 (0.9σ) | passed |
| D1 | R, N=200, Δβ=0.1 vs stage 18 | 0.2350 ± 0.0048, 3σ | 0.2323 ± 0.0012 (0.5σ) | passed |
| D1 | F, N=200, Δβ=0.1 vs stage 18 | 0.2639 ± 0.0091, 3σ | 0.2666 ± 0.0043 (0.3σ) | passed |
| D1 | W, N=200, Δβ=0.05 vs stage 18 | 0.1260 ± 0.0079, 3σ | 0.1077 ± 0.0032 (2.1σ) | passed |
| D1 | R, N=200, Δβ=0.05 vs stage 18 | 0.1783 ± 0.0095, 3σ | 0.1783 ± 0.0026 (0.0σ) | passed |
| D1 | W, N=400, Δβ=0.1 vs stage 18 | 0.2970 ± 0.0042, 3σ | 0.2961 ± 0.0010 (0.2σ) | passed |
| D1 | R, N=400, Δβ=0.1 vs stage 18 | 0.2234 ± 0.0039, 3σ | 0.2300 ± 0.0011 (1.6σ) | passed |
| D1 | F, N=400, Δβ=0.1 vs stage 18 | 0.2560 ± 0.0056, 3σ | 0.2585 ± 0.0028 (0.4σ) | passed |
| D1 | W, N=400, Δβ=0.05 vs stage 18 | 0.1127 ± 0.0068, 3σ | 0.1190 ± 0.0025 (0.9σ) | passed |
| D1 | R, N=400, Δβ=0.05 vs stage 18 | 0.1539 ± 0.0075, 3σ | 0.1559 ± 0.0019 (0.3σ) | passed |
| D2 | S, N=200, Δβ=0.1 vs stage 21 | 0.2333 ± 0.0038, 3σ | 0.2298 ± 0.0019 (0.8σ) | passed |
| D2 | S, N=400, Δβ=0.1 vs stage 21 | 0.2432 ± 0.0008, 3σ | 0.2453 ± 0.0005 (2.3σ) | passed |
| D3 | synthetic, O | 0.25 within 3 % | 0.2495 | passed |
| D3 | synthetic, Nw | 0.25 within 3 % | 0.2496 | passed |
| D4 | synthetic, W (true speed of both walls 0.25) | report; H2: above 0.25 | 0.3114, majority flip in 0.48 of the fits | report |
| D5 | O, leg 1 vs leg 2, 16 points | all within 3σ | max 2.1σ at N=400, Δβ=0.06 | passed |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.05 | report | 32.34 ± 0.60 with, 3.43 ± 2.59 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.06 | report | 26.69 ± 0.85 with, 5.89 ± 1.38 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.07 | report | 24.28 ± 0.39 with, 12.63 ± 1.11 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.08 | report | 26.25 ± 0.41 with, 18.30 ± 0.83 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.09 | report | 32.03 ± 0.25 with, 27.81 ± 0.59 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.1 | report | 40.64 ± 0.16 with, 38.08 ± 0.51 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.11 | report | 49.23 ± 0.28 with, 47.67 ± 0.49 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=200, Δβ=0.12 | report | 57.52 ± 0.24 with, 55.91 ± 0.22 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.05 | report | 69.10 ± 0.99 with, 4.85 ± 2.70 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.06 | report | 55.90 ± 1.41 with, 11.28 ± 2.88 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.07 | report | 44.81 ± 0.56 with, 19.18 ± 1.35 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.08 | report | 45.63 ± 0.51 with, 34.10 ± 1.25 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.09 | report | 57.54 ± 0.28 with, 51.90 ± 0.92 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.1 | report | 76.88 ± 0.55 with, 75.53 ± 0.85 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.11 | report | 95.52 ± 0.42 with, 93.38 ± 0.60 without | report |
| D6 | tagged particle, leg-1 mean n1 − n2, N=400, Δβ=0.12 | report | 111.66 ± 0.34 with, 110.19 ± 0.56 without | report |
| D7 | N=200, Δβ=0.05: τ=8000 (stage 15) vs τ=5000 | report | W 0.1397 vs 0.1077; O 0.1423 vs 0.1219 | report |
| D7 | N=200, Δβ=0.1: τ=4000 (stage 15) vs τ=5000 | report | W 0.2889 vs 0.2972; O 0.2633 vs 0.2672 | report |
