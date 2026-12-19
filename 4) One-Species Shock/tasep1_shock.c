/* tasep1_shock.c - one-species TASEP: shock (domain wall) ensembles (teaching version)
 *
 * Specification: SHOCK_1SPECIES.md (Parts C-F, K), on top of KMC_1SPECIES.md and
 * BKL_METHOD.md. The BKL core (lattice, bond list, event selection, waiting times, the
 * time-weighted measurement code and the output of the steady state) is NOT rewritten:
 * '2) One-Species BKL Monte Carlo/tasep1.c' is compiled into this file unchanged, with its
 * main() renamed (the same trick as mt19937ar_lib.c). Test S1 checks that the core still
 * gives bit-identical results.
 *
 * Usage:
 *   ensemble mode (Part D):
 *     tasep1_shock N alpha beta T n_obs runs seed0 [--init wall|empty|bernoulli x0]
 *                  [--cond-window t_lo t_hi] [--dump-traj k] [--out file.csv]
 *     shock parameters only: alpha < 1/2 and beta < 1/2 (otherwise there is no shock and
 *     the program stops with "invalid parameters"); --steady below has no such check.
 *   steady mode (design choice, Part K): the unchanged tasep1 steady-state run, plus P(n)
 *   in M equal-time micro-blocks (section [P_n_blocks], for the T^2 test S2 and S3):
 *     tasep1_shock --steady M N alpha beta t_warm T seed [any tasep1 option]
 *   E3 check mode (unit tests U1-U3): E3 of one hand-built configuration tau_1..tau_N,
 *   written as a string of 0 and 1; prints x_s:
 *     tasep1_shock --e3 alpha beta 0011...
 *
 * Ensemble mode: run r = 0..runs-1 starts from the initial configuration with seed
 * seed0 + r (init_genrand). On the grid t_k = k T / n_obs, k = 0..n_obs, the INSTANTANEOUS
 * configuration is recorded: the configuration holding on [t, t + dt) is the one at every
 * grid time inside that interval (BKL_METHOD 6). After t_{n_obs} = T no further event.
 * Shock position: E2 x_s = (rho_R N - n)/drho, rho_R = 1 - beta, drho = 1 - alpha - beta;
 * E1 (calibrated, x_s(n) from a table) is applied in the analysis script to n(t_k) of the
 * [runs] section (fig_shock_1species.py, xs_converter); this program has no E1 columns.
 * E3 x_s = least-squares step of the configuration itself (no smoothing):
 *   x = argmax_x s(x), s(x) = sum_{i>x} (tau_i - c) = m(x) - c (N - x), m(x) = number of
 *   particles on sites x+1..N, c = (rho_L + rho_R)/2 = (alpha + 1 - beta)/2, x = 0..N
 *   (sites 1..x left of the wall); ties: mean of the first and last argmax. s(x) is
 *   evaluated directly from the integer m(x) (one rounding), and two values count as a
 *   tie when |s - best| < E3_TIE_TOL = 1e-9 (exact ties of the real numbers, e.g.
 *   c = 0.45 with m - 0.45 (N - x) equal for two x, can differ by one rounding unit in
 *   floating point; for c = p/q the distinct values of s differ by at least 1/q, 0.05 at
 *   the points S-a..S-d).
 * --init bernoulli x0 (design choice): sites 1..x0 occupied with probability alpha,
 *   sites x0+1..N with probability 1 - beta (product measure of the two plateaus), drawn
 *   with genrand_res53() right after init_genrand(seed0 + r), site 1 first.
 * --cond-window: the conditioned profiles rho_n(i) of the ensemble itself (time-weighted
 * over [t_lo, t_hi] of every run, measured with the core's code), in G = 8 groups of runs
 * (run r -> group r mod 8), for the in-ensemble E1 calibration and its error.
 */
#define main tasep1_core_main
#include "tasep1.c"          /* the core, unchanged (include path set in build.bat) */
#undef main

#define SHOCK_NAME "tasep1_shock.c (teaching version)"
#define SHOCK_VERSION "1.2"
#define N_GROUPS 8           /* groups of runs for the in-ensemble calibration error */
#define MAX_RUNS_TABLE 1000000L   /* store n(t_k) of every run if runs (n_obs+1) <= 1e6 */
#define E3_TIE_TOL 1e-9      /* E3: |s - best| below this is a tie (see the header)      */

/* ---------------------------------------------------------------- parameters ---------- */

typedef struct {
    Params core;          /* N, alpha, beta, init_wall; everything else unused here     */
    double T;             /* last grid time                                            */
    int n_obs;            /* grid t_k = k T / n_obs, k = 0..n_obs                       */
    long runs;            /* ensemble size M                                           */
    unsigned long seed0;  /* run r uses seed0 + r                                      */
    double t_lo, t_hi;    /* --cond-window, t_hi > t_lo > = 0 when on                  */
    int cond_window;
    int bernoulli, x0;    /* --init bernoulli x0                                       */
    long dump;            /* run whose full configuration is written, -1 = none        */
    const char *out;
} Shock;

static void shock_usage(void)
{
    fprintf(stderr,
            "usage: tasep1_shock N alpha beta T n_obs runs seed0\n"
            "                    [--init wall|empty|bernoulli x0]\n"
            "                    [--cond-window t_lo t_hi] [--dump-traj k] [--out file.csv]\n"
            "                    (alpha < 1/2, beta < 1/2: shock parameters only)\n"
            "       tasep1_shock --steady M N alpha beta t_warm T seed [tasep1 options]\n"
            "       tasep1_shock --e3 alpha beta tau_1..tau_N (string of 0 and 1)\n");
    exit(1);
}

static Shock parse_shock(int argc, char **argv)
{
    Shock S;
    memset(&S, 0, sizeof(S));
    if (argc < 8) shock_usage();
    S.core.N = atoi(argv[1]);
    S.core.alpha = atof(argv[2]);
    S.core.beta = atof(argv[3]);
    S.T = atof(argv[4]);
    S.n_obs = atoi(argv[5]);
    S.runs = atol(argv[6]);
    S.seed0 = strtoul(argv[7], NULL, 10);
    S.core.init_wall = 1;                 /* default initial condition: the sharp wall */
    S.dump = -1;
    for (int a = 8; a < argc; a++) {
        const char *s = argv[a];
        int more = argc - a - 1;
        if (!strcmp(s, "--init") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "wall")) S.core.init_wall = 1;
            else if (!strcmp(argv[a], "empty")) S.core.init_wall = 0;
            else if (!strcmp(argv[a], "bernoulli") && a + 1 < argc) {
                S.core.init_wall = 0;
                S.bernoulli = 1;
                S.x0 = atoi(argv[++a]);
            } else shock_usage();
        } else if (!strcmp(s, "--cond-window") && more >= 2) {
            S.cond_window = 1;
            S.t_lo = atof(argv[++a]);
            S.t_hi = atof(argv[++a]);
        } else if (!strcmp(s, "--dump-traj") && more >= 1) S.dump = atol(argv[++a]);
        else if (!strcmp(s, "--out") && more >= 1) S.out = argv[++a];
        else shock_usage();
    }
    int bad = S.core.N < 2 || !(S.core.alpha > 0.0) || !(S.core.beta > 0.0) || !(S.T > 0.0)
              || S.n_obs < 1 || S.runs < 2 || S.core.alpha + S.core.beta >= 1.0
              || !(S.core.alpha < 0.5) || !(S.core.beta < 0.5);   /* no shock otherwise */
    if (S.bernoulli) bad |= S.x0 < 0 || S.x0 > S.core.N;
    if (S.cond_window) bad |= !(S.t_lo >= 0.0) || !(S.t_hi > S.t_lo) || S.t_hi > S.T;
    if (bad) { fprintf(stderr, "invalid parameters\n"); shock_usage(); }
    S.core.B = 1;                         /* used only for the --cond-window measurement */
    return S;
}

/* ---------------------------------------------------------------- core helpers -------- */

/* The core allocates a Meas with meas_alloc() but never frees it (one run per program);
 * the ensemble needs one per run. */
static void meas_free(Meas *M)
{
    free(M->last); free(M->site_acc); free(M->rho_blk); free(M->hist_blk); free(M->cfg_blk);
    free(M->blen); free(M->entries_blk); free(M->exits_blk); free(M->hops_blk);
    free(M->cond_last); free(M->cond_acc); free(M->cond_blk); free(M->series_n);
    free(M->pb_last); free(M->pb_acc); free(M->pb_blk); free(M->pb_len);
}

/* ---------------------------------------------------------------- ensemble mode ------- */

typedef struct {
    int N, nk;            /* nk = n_obs + 1 grid times                                 */
    double *sum_n, *sum_n2;            /* over runs, per grid time                      */
    double *sum_e3, *sum_e3sq;         /* E3, least-squares step                        */
    double *e3_table;                  /* runs x nk, or NULL                            */
    double *sum_tau;                   /* nk x N: ensemble mean instantaneous profile  */
    int *n_table;                      /* runs x nk, or NULL                            */
    double *cond_g, *time_g;           /* G x (N+1) x N and G x (N+1)                   */
    int *traj;                         /* nk x N configuration of the dumped run        */
} Ens;

static void ens_alloc(Ens *E, const Shock *S)
{
    int N = S->core.N;
    memset(E, 0, sizeof(*E));
    E->N = N;
    E->nk = S->n_obs + 1;
    E->sum_n = xcalloc((size_t)E->nk, sizeof(double));
    E->sum_n2 = xcalloc((size_t)E->nk, sizeof(double));
    E->sum_e3 = xcalloc((size_t)E->nk, sizeof(double));
    E->sum_e3sq = xcalloc((size_t)E->nk, sizeof(double));
    E->sum_tau = xcalloc((size_t)E->nk * N, sizeof(double));
    if (S->runs * E->nk <= MAX_RUNS_TABLE)
    {
        E->n_table = xcalloc((size_t)S->runs * E->nk, sizeof(int));
        E->e3_table = xcalloc((size_t)S->runs * E->nk, sizeof(double));
    }
    if (S->cond_window) {
        E->cond_g = xcalloc((size_t)N_GROUPS * (N + 1) * N, sizeof(double));
        E->time_g = xcalloc((size_t)N_GROUPS * (N + 1), sizeof(double));
    }
    if (S->dump >= 0) E->traj = xcalloc((size_t)E->nk * N, sizeof(int));
}

/* E3: least-squares step position of one configuration (see the header comment). The
 * count m(x) of particles on sites x+1..N is built from x = N (m = 0, s = 0) down to
 * x = 0; s(x) = m(x) - c (N - x). first/last: smallest/largest argmax (ties within
 * E3_TIE_TOL). */
static double e3_position(const Lattice *L, double c)
{
    double best = 0.0;
    int m = 0, first = L->N, last = L->N;
    for (int x = L->N - 1; x >= 0; x--) {
        m += L->tau[x + 1];
        double s = m - c * (L->N - x);
        if (s > best + E3_TIE_TOL) { best = s; first = last = x; }
        else if (fabs(s - best) < E3_TIE_TOL) first = x;
    }
    return 0.5 * (first + last);
}

/* --init bernoulli x0: plateau densities alpha (sites 1..x0) and 1 - beta (x0+1..N). */
static void init_bernoulli(Lattice *L, const Shock *S)
{
    for (int i = 1; i <= L->N; i++) {
        double p = (i <= S->x0) ? S->core.alpha : 1.0 - S->core.beta;
        int full = genrand_res53() < p;
        set_site(L, i, full);
        L->n += full;
    }
    L->n_active = 0;                          /* rebuild the bond list as lattice_reset */
    for (int b = 0; b <= L->N + 1; b++) L->pos[b] = -1;
    for (int b = 1; b <= L->n_bonds; b++) update_bond(L, b);
}

/* Record the configuration at grid time k of run r. */
static void record(Ens *E, const Shock *S, const Lattice *L, long r, int k)
{
    int N = E->N, n = L->n;
    E->sum_n[k] += n;
    E->sum_n2[k] += (double)n * n;
    double x3 = e3_position(L, 0.5 * (S->core.alpha + 1.0 - S->core.beta));
    E->sum_e3[k] += x3;
    E->sum_e3sq[k] += x3 * x3;
    for (int i = 1; i <= N; i++) E->sum_tau[(size_t)k * N + (i - 1)] += L->tau[i];
    if (E->n_table) {
        E->n_table[(size_t)r * E->nk + k] = n;
        E->e3_table[(size_t)r * E->nk + k] = x3;
    }
    if (r == S->dump)
        for (int i = 1; i <= N; i++) E->traj[(size_t)k * N + (i - 1)] = L->tau[i];
}

/* One trajectory: draw dt, record every grid time in [t, t + dt) with the current
 * configuration, stop after the last grid time, otherwise apply one event. With
 * --cond-window, a core Meas (B = 1 block, t_warm = t_lo, T = t_hi - t_lo, cond = 1)
 * measures rho_n(i) over [t_lo, t_hi] with the core's lazy time-weighted code. */
static void run_one(Ens *E, const Shock *S, Lattice *L, Counters *C, long r)
{
    const Params *P = &S->core;
    Meas M, *Mp = NULL;
    if (S->cond_window) {
        Params Pc = *P;
        Pc.t_warm = S->t_lo;
        Pc.T = S->t_hi - S->t_lo;
        Pc.B = 1;
        Pc.cond = 1;
        Pc.K_series = 0;
        Pc.PB = 0;
        meas_alloc(&M, &Pc);
        Mp = &M;
    }
    init_genrand(S->seed0 + (unsigned long)r);
    lattice_reset(L, P);                     /* empty (or wall) */
    if (S->bernoulli) init_bernoulli(L, S);
    double t = 0.0;
    int k = 0;
    for (;;) {
        double t_next = t + draw_waiting_time(L, P);
        if (Mp) {                                     /* conditioned profiles */
            if (t_next >= Mp->t_end) {
                accumulate(Mp, L, t, Mp->t_end);
                close_block(Mp, L, Mp->t_end);
                int g = (int)(r % N_GROUPS), N = P->N;
                for (size_t j = 0; j < (size_t)(N + 1) * N; j++)
                    E->cond_g[(size_t)g * (N + 1) * N + j] += Mp->cond_blk[j];
                for (int n = 0; n <= N; n++)
                    E->time_g[(size_t)g * (N + 1) + n] += Mp->hist_blk[n];
                meas_free(Mp);
                Mp = NULL;                            /* no measurement after t_hi */
            } else {
                accumulate(Mp, L, t, t_next);
            }
        }
        while (k < E->nk && S->T * k / S->n_obs < t_next) record(E, S, L, r, k++);
        if (k == E->nk) break;                        /* t_{n_obs} = T recorded */
        t = t_next;
        perform_event(L, P, Mp, C, t);
    }
    if (Mp) meas_free(Mp);                            /* not reached: t_hi <= T */
}

static void write_shock_header(FILE *f, const Shock *S, int argc, char **argv, double cpu)
{
    const Params *P = &S->core;
    fprintf(f, "# program: %s, version %s (core: %s, version %s, unchanged)\n", SHOCK_NAME,
            SHOCK_VERSION, PROGRAM_NAME, PROGRAM_VERSION);
    fprintf(f, "# compiler: gcc %s\n# compile_flags: %s\n# command:", __VERSION__,
            TASEP_CFLAGS);
    for (int a = 0; a < argc; a++) fprintf(f, " %s", argv[a]);
    fprintf(f, "\n# mode = ensemble\n# N = %d\n# alpha = %.17g\n# beta = %.17g\n", P->N,
            P->alpha, P->beta);
    fprintf(f, "# T = %.17g\n# n_obs = %d\n# runs = %ld\n", S->T, S->n_obs, S->runs);
    fprintf(f, "# seed0 = %lu (run r: init_genrand(seed0 + r))\n", S->seed0);
    if (S->bernoulli)
        fprintf(f, "# init = bernoulli: sites 1..%d occupied with probability alpha, sites "
                   "%d..N with probability 1 - beta (design choice)\n", S->x0, S->x0 + 1);
    else
        fprintf(f, "# init = %s\n", P->init_wall ? "wall: sites N/2+1..N occupied" : "empty");
    fprintf(f, "# grid: t_k = k T/n_obs, k = 0..n_obs; INSTANTANEOUS configuration at t_k, "
               "ensemble average over runs; var = sample variance over runs (M - 1)\n");
    fprintf(f, "# estimator E2: x_s = (rho_R N - n)/drho, rho_R = 1 - beta, "
               "drho = 1 - alpha - beta\n");
    fprintf(f, "# estimator E3: least-squares step x = argmax_x sum_{i>x} (tau_i - c), "
               "c = (alpha + 1 - beta)/2, no smoothing; ties (|s - best| < %g): mean of first "
               "and last argmax\n", E3_TIE_TOL);
    fprintf(f, "# estimator E1: applied in the analysis to n(t_k) of [runs] (no columns here)\n");
    if (S->cond_window)
        fprintf(f, "# cond_window = %.17g %.17g (rho_n(i) time-weighted over this window of "
                   "every run, %d groups: run r -> group r mod %d)\n", S->t_lo, S->t_hi,
                N_GROUPS, N_GROUPS);
    fprintf(f, "# dump_traj = %ld\n", S->dump);
    fprintf(f, "# time unit: inverse bulk hop rate\n# run_time_cpu_seconds = %.6g\n", cpu);
}

static void write_ensemble(FILE *f, const Shock *S, const Ens *E)
{
    int N = E->N, nk = E->nk;
    double R = (double)S->runs, rhoR = 1.0 - S->core.beta;
    double drho = 1.0 - S->core.alpha - S->core.beta;
    fprintf(f, "# [grid]\nk,t,mean_n,var_n,mean_xs_E2,var_xs_E2,mean_xs_E3,var_xs_E3\n");
    for (int k = 0; k < nk; k++) {
        double m = E->sum_n[k] / R;
        double v = (E->sum_n2[k] - R * m * m) / (R - 1.0);
        double m3 = E->sum_e3[k] / R, v3 = (E->sum_e3sq[k] - R * m3 * m3) / (R - 1.0);
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", k, S->T * k / S->n_obs,
                m, v, (rhoR * N - m) / drho, v / (drho * drho), m3, v3);
    }
    fprintf(f, "# [profile_t] ensemble mean instantaneous rho_i(t_k)\nk,t");
    for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d", i);
    fprintf(f, "\n");
    for (int k = 0; k < nk; k++) {
        fprintf(f, "%d,%.17g", k, S->T * k / S->n_obs);
        for (int i = 1; i <= N; i++) fprintf(f, ",%.12g", E->sum_tau[(size_t)k * N + i - 1] / R);
        fprintf(f, "\n");
    }
    if (E->n_table) {
        fprintf(f, "# [runs] n(t_k) of every run\nrun");
        for (int k = 0; k < nk; k++) fprintf(f, ",n_%d", k);
        fprintf(f, "\n");
        for (long r = 0; r < S->runs; r++) {
            fprintf(f, "%ld", r);
            for (int k = 0; k < nk; k++) fprintf(f, ",%d", E->n_table[(size_t)r * nk + k]);
            fprintf(f, "\n");
        }
        fprintf(f, "# [runs_E3] x_s(t_k) of every run, estimator E3\nrun");
        for (int k = 0; k < nk; k++) fprintf(f, ",x_%d", k);
        fprintf(f, "\n");
        for (long r = 0; r < S->runs; r++) {
            fprintf(f, "%ld", r);
            for (int k = 0; k < nk; k++) fprintf(f, ",%.1f", E->e3_table[(size_t)r * nk + k]);
            fprintf(f, "\n");
        }
    }
    if (E->cond_g) {
        fprintf(f, "# [cond_groups] group g, n, time spent with n (summed over the runs of g),"
                   " rho_n(i); only n with nonzero time\ng,n,time");
        for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d", i);
        fprintf(f, "\n");
        for (int g = 0; g < N_GROUPS; g++)
            for (int n = 0; n <= N; n++) {
                double tn = E->time_g[(size_t)g * (N + 1) + n];
                if (tn <= 0.0) continue;
                fprintf(f, "%d,%d,%.17g", g, n, tn);
                for (int i = 1; i <= N; i++)
                    fprintf(f, ",%.9g", E->cond_g[((size_t)g * (N + 1) + n) * N + i - 1] / tn);
                fprintf(f, "\n");
            }
    }
    if (E->traj) {
        fprintf(f, "# [traj] full configuration of run %ld at every grid time\nrun,t,i,tau_i\n",
                S->dump);
        for (int k = 0; k < nk; k++)
            for (int i = 1; i <= N; i++)
                fprintf(f, "%ld,%.17g,%d,%d\n", S->dump, S->T * k / S->n_obs, i,
                        E->traj[(size_t)k * N + i - 1]);
    }
}

static int ensemble_main(int argc, char **argv)
{
    Shock S = parse_shock(argc, argv);
    Lattice L;
    Ens E;
    Counters C = {0, 0, 0};
    lattice_alloc(&L, S.core.N, 0);
    ens_alloc(&E, &S);
    clock_t c0 = clock();
    for (long r = 0; r < S.runs; r++) run_one(&E, &S, &L, &C, r);
    double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
    FILE *f = S.out ? fopen(S.out, "w") : stdout;
    if (f == NULL) { fprintf(stderr, "cannot open %s\n", S.out); return 2; }
    write_shock_header(f, &S, argc, argv, cpu);
    write_ensemble(f, &S, &E);
    write_stats(f, &C, S.core.N, S.T, cpu);
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep1_shock: %ld runs, %lld events, %.3g s CPU\n", S.runs, C.events, cpu);
    return 0;
}

/* ---------------------------------------------------------------- steady mode --------- */

/* P(n) in M equal-time micro-blocks of [t_warm, t_warm + T]; block k starts at
 * t_warm + T k / M (the same expression as the core's profile blocks, so that the two
 * block sets coincide when --profile-blocks M is given). */
typedef struct {
    int N, M, k;
    double t_warm, T, t_end;
    double *h;            /* M x (N+1) time with n particles */
} PnBlocks;

static double pn_start(const PnBlocks *Q, int k)
{
    return (k >= Q->M) ? Q->t_end : Q->t_warm + Q->T * k / Q->M;
}

/* Add the interval [t0, t1) with n particles (clipped to the measuring time). */
static void pn_add(PnBlocks *Q, int n, double t0, double t1)
{
    if (t0 < Q->t_warm) t0 = Q->t_warm;
    if (t1 > Q->t_end) t1 = Q->t_end;
    if (!(t1 > t0)) return;
    while (Q->k < Q->M - 1 && t1 >= pn_start(Q, Q->k + 1)) {
        double tb = pn_start(Q, Q->k + 1);
        Q->h[(size_t)Q->k * (Q->N + 1) + n] += tb - t0;
        t0 = tb;
        Q->k++;
    }
    Q->h[(size_t)Q->k * (Q->N + 1) + n] += t1 - t0;
}

/* The core's run_steady() loop, step for step, with pn_add() beside accumulate(). */
static double run_steady_pn(Lattice *L, const Params *P, Meas *S, Counters *C, PnBlocks *Q)
{
    double t = 0.0;
    lattice_reset(L, P);
    for (;;) {
        double t_next = t + draw_waiting_time(L, P);
        if (t_next >= S->t_end) {
            accumulate(S, L, t, S->t_end);
            pn_add(Q, L->n, t, S->t_end);
            close_block(S, L, S->t_end);
            if (S->PB) close_pblock(S, L, S->t_end);
            return S->t_end;
        }
        accumulate(S, L, t, t_next);
        pn_add(Q, L->n, t, t_next);
        t = t_next;
        perform_event(L, P, S, C, t);
    }
}

/* tasep1_shock --steady M <tasep1 arguments>: the core's own parse_args() and output. */
static int steady_main(int argc, char **argv)
{
    if (argc < 3) shock_usage();
    int Mb = atoi(argv[2]);
    if (Mb < 1) shock_usage();
    int cargc = argc - 2;
    char **cargv = argv + 2;                  /* cargv[0] = "M" plays the program name */
    Params P = parse_args(cargc, cargv);
    if (P.ring || P.tr_runs > 0) { fprintf(stderr, "--steady: open chain only\n"); return 1; }
    Lattice L;
    Counters C = {0, 0, 0};
    Meas S;
    PnBlocks Q = {P.N, Mb, 0, P.t_warm, P.T, P.t_warm + P.T, NULL};
    Q.h = xcalloc((size_t)Mb * (P.N + 1), sizeof(double));
    lattice_alloc(&L, P.N, 0);
    init_genrand(P.seed);
    clock_t c0 = clock();
    FILE *f = P.out ? fopen(P.out, "w") : stdout;
    if (f == NULL) { fprintf(stderr, "cannot open %s\n", P.out); return 2; }
    fprintf(f, "# driver: %s, version %s, --steady %d (the lines below up to [P_n_blocks] "
               "are the unchanged tasep1 output)\n", SHOCK_NAME, SHOCK_VERSION, Mb);
    write_header(f, &P, argc, argv);
    meas_alloc(&S, &P);
    double t_final = run_steady_pn(&L, &P, &S, &C, &Q);
    double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
    write_steady(f, &P, &S);
    write_stats(f, &C, P.N, t_final, cpu);
    fprintf(f, "# [P_n_blocks] %d equal-time micro-blocks\nk,length", Mb);
    for (int n = 0; n <= P.N; n++) fprintf(f, ",P_%d", n);
    fprintf(f, "\n");
    for (int k = 0; k < Mb; k++) {
        double len = pn_start(&Q, k + 1) - pn_start(&Q, k);
        fprintf(f, "%d,%.17g", k, len);
        for (int n = 0; n <= P.N; n++) fprintf(f, ",%.12g", Q.h[(size_t)k * (P.N + 1) + n] / len);
        fprintf(f, "\n");
    }
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep1_shock --steady: %lld events, %.3g s CPU\n", C.events, cpu);
    return 0;
}

/* ---------------------------------------------------------------- E3 check mode ------- */

/* tasep1_shock --e3 alpha beta 0011...: E3 of one configuration (unit tests U1-U3). */
static int e3_main(int argc, char **argv)
{
    if (argc != 5) shock_usage();
    double a = atof(argv[2]), b = atof(argv[3]);
    const char *cfg = argv[4];
    int N = (int)strlen(cfg);
    if (N < 1 || !(a > 0.0) || !(b > 0.0) || !(a < 0.5) || !(b < 0.5)) shock_usage();
    Lattice L;
    lattice_alloc(&L, N, 0);
    for (int i = 1; i <= N; i++) {
        if (cfg[i - 1] != '0' && cfg[i - 1] != '1') shock_usage();
        L.tau[i] = cfg[i - 1] - '0';
    }
    printf("%.1f\n", e3_position(&L, 0.5 * (a + 1.0 - b)));
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && !strcmp(argv[1], "--steady")) return steady_main(argc, argv);
    if (argc >= 2 && !strcmp(argv[1], "--e3")) return e3_main(argc, argv);
    return ensemble_main(argc, argv);
}
