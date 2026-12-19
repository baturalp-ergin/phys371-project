/* tasep1_shock.c - one-species TASEP: shock (domain wall) ensembles (compact version).
 * Same algorithm, interface and output as the teaching version
 * '4) One-Species Shock/tasep1_shock.c' (spec SHOCK_1SPECIES.md, Parts C-F, K); identical
 * results for the same input and seeds. The compact BKL core tasep1.c of this folder is
 * compiled in unchanged, with its main() renamed.
 *
 * Build (from this folder):
 *   gcc -O2 -std=c11 -Wall -Wextra -c "../Mersenne Twister/mt19937ar_lib.c" -o mt.o
 *   gcc -O2 -std=c11 -Wall -Wextra -I"../Mersenne Twister" -o tasep1_shock.exe
 *       tasep1_shock.c mt.o -lm
 * Usage:
 *   tasep1_shock N alpha beta T n_obs runs seed0 [--init wall|empty|bernoulli x0]
 *                [--cond-window t_lo t_hi] [--dump-traj k] [--out f]
 *                (alpha < 1/2, beta < 1/2: shock parameters only)
 *   tasep1_shock --steady M N alpha beta t_warm T seed [tasep1 options]
 *   tasep1_shock --e3 alpha beta 0011...      (E3 of one configuration)
 * Ensemble: run r starts with init_genrand(seed0 + r); the INSTANTANEOUS configuration is
 * recorded at t_k = k T/n_obs. E2 x_s = ((1-beta) N - n)/(1-alpha-beta); E1 is applied in
 * Python. E3 = argmax_x m(x) - c (N - x), m(x) = particles on x+1..N, c = (alpha+1-beta)/2,
 * ties (|s - best| < 1e-9): mean of first and last argmax.
 * --init bernoulli x0: sites 1..x0 with probability alpha, x0+1..N with 1-beta
 * (genrand_res53 after init_genrand). --cond-window: rho_n(i) over [t_lo, t_hi] with the
 * core's measurement (one block), in 8 groups of runs (r mod 8).
 */
#define main tasep1_core_main
#include "tasep1.c"
#undef main

#define G 8

static double ST, t_lo, t_hi;
static int n_obs, nk, bern, x0, cw;
static long R, dump = -1;
static unsigned long seed0;
static const char *sout;
static double *s_n, *s_n2, *s_e3, *s_e3q, *s_tau, *e3_tab, *cond_g, *time_g;
static int *n_tab, *traj;

static void susage(void)
{
    fprintf(stderr, "usage: tasep1_shock N alpha beta T n_obs runs seed0\n"
                    "                    [--init wall|empty|bernoulli x0]\n"
                    "                    [--cond-window t_lo t_hi] [--dump-traj k] [--out file.csv]\n"
                    "                    (alpha < 1/2, beta < 1/2: shock parameters only)\n"
                    "       tasep1_shock --steady M N alpha beta t_warm T seed [tasep1 options]\n"
                    "       tasep1_shock --e3 alpha beta tau_1..tau_N (string of 0 and 1)\n");
    exit(1);
}

static void sparse(int argc, char **argv)
{
    if (argc < 8) susage();
    N = atoi(argv[1]); alpha = atof(argv[2]); beta = atof(argv[3]); ST = atof(argv[4]);
    n_obs = atoi(argv[5]); R = atol(argv[6]); seed0 = strtoul(argv[7], NULL, 10);
    wall = 1;
    for (int a = 8; a < argc; a++) {
        const char *s = argv[a];
        int more = argc - a - 1;
        if (!strcmp(s, "--init") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "wall")) wall = 1;
            else if (!strcmp(argv[a], "empty")) wall = 0;
            else if (!strcmp(argv[a], "bernoulli") && a + 1 < argc) { wall = 0; bern = 1; x0 = atoi(argv[++a]); }
            else susage();
        } else if (!strcmp(s, "--cond-window") && more >= 2) { cw = 1; t_lo = atof(argv[++a]); t_hi = atof(argv[++a]); }
        else if (!strcmp(s, "--dump-traj") && more >= 1) dump = atol(argv[++a]);
        else if (!strcmp(s, "--out") && more >= 1) sout = argv[++a];
        else susage();
    }
    int bad = N < 2 || !(alpha > 0.0) || !(beta > 0.0) || !(ST > 0.0) || n_obs < 1 || R < 2
              || alpha + beta >= 1.0 || !(alpha < 0.5) || !(beta < 0.5);
    if (bern) bad |= x0 < 0 || x0 > N;
    if (cw) bad |= !(t_lo >= 0.0) || !(t_hi > t_lo) || t_hi > ST;
    if (bad) { fprintf(stderr, "invalid parameters\n"); susage(); }
}

static double e3_position(double c)       /* s(x) = m(x) - c (N - x), x = N (s = 0) .. 0 */
{
    double best = 0.0;
    int m = 0, first = N, lst = N;
    for (int x = N - 1; x >= 0; x--) {
        m += tau[x + 1];
        double s = m - c * (N - x);
        if (s > best + 1e-9) { best = s; first = lst = x; }
        else if (fabs(s - best) < 1e-9) first = x;
    }
    return 0.5 * (first + lst);
}

static void record(long r, int k)
{
    s_n[k] += n; s_n2[k] += (double)n * n;
    double x3 = e3_position(0.5 * (alpha + 1.0 - beta));
    s_e3[k] += x3; s_e3q[k] += x3 * x3;
    for (int i = 1; i <= N; i++) s_tau[(size_t)k * N + i - 1] += tau[i];
    if (n_tab) { n_tab[(size_t)r * nk + k] = n; e3_tab[(size_t)r * nk + k] = x3; }
    if (r == dump) for (int i = 1; i <= N; i++) traj[(size_t)k * N + i - 1] = tau[i];
}

static void run_one(long r)
{
    int meas = cw;
    if (cw) { on = 0; b = 0; k_next = 0; memset(hist_blk, 0, sizeof(double) * (N + 1)); }
    init_genrand(seed0 + (unsigned long)r);
    reset();
    if (bern) {
        for (int i = 1; i <= N; i++) {
            int full = genrand_res53() < (i <= x0 ? alpha : 1.0 - beta);
            set_site(i, full); n += full;
        }
        n_active = 0;
        for (int i = 0; i <= N + 1; i++) pos[i] = -1;
        for (int i = 1; i <= nbonds; i++) update_bond(i);
    }
    double t = 0.0;
    int k = 0;
    for (;;) {
        double tn = t + waiting_time();
        if (meas) {
            if (tn >= t_end) {
                accumulate(t, t_end); close_block(t_end);
                int g = (int)(r % G);
                for (size_t j = 0; j < (size_t)(N + 1) * N; j++) cond_g[(size_t)g * (N + 1) * N + j] += c_blk[j];
                for (int j = 0; j <= N; j++) time_g[(size_t)g * (N + 1) + j] += hist_blk[j];
                meas = 0;
            } else accumulate(t, tn);
        }
        while (k < nk && ST * k / n_obs < tn) record(r, k++);
        if (k == nk) break;
        t = tn;
        event(t, meas);
    }
}

static void write_ensemble(FILE *f, int argc, char **argv, double cpu)
{
    double Rd = (double)R, dr = 1.0 - alpha - beta;
    fprintf(f, "# program: tasep1_shock.c (compact version), version 1.2 (core: tasep1.c "
               "(compact version), version 1.1, unchanged)\n# compiler: gcc %s\n"
               "# compile_flags: %s\n# command:", __VERSION__, TASEP_CFLAGS);
    for (int a = 0; a < argc; a++) fprintf(f, " %s", argv[a]);
    fprintf(f, "\n# mode = ensemble\n# N = %d\n# alpha = %.17g\n# beta = %.17g\n# T = %.17g\n"
               "# n_obs = %d\n# runs = %ld\n# seed0 = %lu (run r: init_genrand(seed0 + r))\n",
            N, alpha, beta, ST, n_obs, R, seed0);
    if (bern)
        fprintf(f, "# init = bernoulli: sites 1..%d occupied with probability alpha, sites "
                   "%d..N with probability 1 - beta (design choice)\n", x0, x0 + 1);
    else fprintf(f, "# init = %s\n", wall ? "wall: sites N/2+1..N occupied" : "empty");
    fprintf(f, "# grid: t_k = k T/n_obs, k = 0..n_obs; INSTANTANEOUS configuration at t_k, "
               "ensemble average over runs; var = sample variance over runs (M - 1)\n"
               "# estimator E2: x_s = (rho_R N - n)/drho, rho_R = 1 - beta, drho = 1 - alpha - beta\n"
               "# estimator E3: least-squares step x = argmax_x sum_{i>x} (tau_i - c), "
               "c = (alpha + 1 - beta)/2, no smoothing; ties (|s - best| < 1e-09): mean of first "
               "and last argmax\n"
               "# estimator E1: applied in the analysis to n(t_k) of [runs] (no columns here)\n");
    if (cw)
        fprintf(f, "# cond_window = %.17g %.17g (rho_n(i) time-weighted over this window of "
                   "every run, %d groups: run r -> group r mod %d)\n", t_lo, t_hi, G, G);
    fprintf(f, "# dump_traj = %ld\n# time unit: inverse bulk hop rate\n"
               "# run_time_cpu_seconds = %.6g\n", dump, cpu);
    fprintf(f, "# [grid]\nk,t,mean_n,var_n,mean_xs_E2,var_xs_E2,mean_xs_E3,var_xs_E3\n");
    for (int k = 0; k < nk; k++) {
        double m = s_n[k] / Rd, v = (s_n2[k] - Rd * m * m) / (Rd - 1.0);
        double m3 = s_e3[k] / Rd, v3 = (s_e3q[k] - Rd * m3 * m3) / (Rd - 1.0);
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", k, ST * k / n_obs, m, v,
                ((1.0 - beta) * N - m) / dr, v / (dr * dr), m3, v3);
    }
    fprintf(f, "# [profile_t] ensemble mean instantaneous rho_i(t_k)\nk,t");
    for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d", i);
    fprintf(f, "\n");
    for (int k = 0; k < nk; k++) {
        fprintf(f, "%d,%.17g", k, ST * k / n_obs);
        for (int i = 1; i <= N; i++) fprintf(f, ",%.12g", s_tau[(size_t)k * N + i - 1] / Rd);
        fprintf(f, "\n");
    }
    if (n_tab) {
        fprintf(f, "# [runs] n(t_k) of every run\nrun");
        for (int k = 0; k < nk; k++) fprintf(f, ",n_%d", k);
        fprintf(f, "\n");
        for (long r = 0; r < R; r++) {
            fprintf(f, "%ld", r);
            for (int k = 0; k < nk; k++) fprintf(f, ",%d", n_tab[(size_t)r * nk + k]);
            fprintf(f, "\n");
        }
        fprintf(f, "# [runs_E3] x_s(t_k) of every run, estimator E3\nrun");
        for (int k = 0; k < nk; k++) fprintf(f, ",x_%d", k);
        fprintf(f, "\n");
        for (long r = 0; r < R; r++) {
            fprintf(f, "%ld", r);
            for (int k = 0; k < nk; k++) fprintf(f, ",%.1f", e3_tab[(size_t)r * nk + k]);
            fprintf(f, "\n");
        }
    }
    if (cw) {
        fprintf(f, "# [cond_groups] group g, n, time spent with n (summed over the runs of g),"
                   " rho_n(i); only n with nonzero time\ng,n,time");
        for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d", i);
        fprintf(f, "\n");
        for (int g = 0; g < G; g++)
            for (int j = 0; j <= N; j++) {
                double tj = time_g[(size_t)g * (N + 1) + j];
                if (tj <= 0.0) continue;
                fprintf(f, "%d,%d,%.17g", g, j, tj);
                for (int i = 1; i <= N; i++)
                    fprintf(f, ",%.9g", cond_g[((size_t)g * (N + 1) + j) * N + i - 1] / tj);
                fprintf(f, "\n");
            }
    }
    if (traj) {
        fprintf(f, "# [traj] full configuration of run %ld at every grid time\nrun,t,i,tau_i\n", dump);
        for (int k = 0; k < nk; k++)
            for (int i = 1; i <= N; i++)
                fprintf(f, "%ld,%.17g,%d,%d\n", dump, ST * k / n_obs, i, traj[(size_t)k * N + i - 1]);
    }
}

static void alloc_core(void)                  /* lattice and (B-block) measurement arrays */
{
    nbonds = N - 1;
    tau = xcalloc(N + 2, sizeof(int)); active = xcalloc(N + 1, sizeof(int));
    pos = xcalloc(N + 2, sizeof(int));
    mid = N >= 2 ? N / 2 : -1;
    last = xcalloc(N + 1, sizeof(double)); acc = xcalloc(N + 1, sizeof(double));
    rho_blk = xcalloc((size_t)B * N, sizeof(double));
    hist_blk = xcalloc((size_t)B * (N + 1), sizeof(double));
    blen = xcalloc(B, sizeof(double));
    n_in = xcalloc(B, sizeof(long long)); n_out = xcalloc(B, sizeof(long long));
    n_hop = xcalloc(B, sizeof(long long));
    if (cond) {
        c_last = xcalloc(N + 1, sizeof(double));
        c_acc = xcalloc((size_t)(N + 1) * N, sizeof(double));
        c_blk = xcalloc((size_t)B * (N + 1) * N, sizeof(double));
    }
}

static int ensemble_main(int argc, char **argv)
{
    sparse(argc, argv);
    nk = n_obs + 1;
    B = 1; K = 0; PB = 0; cond = cw;
    if (cw) { t_warm = t_lo; T = t_hi - t_lo; t_end = t_hi; }
    alloc_core();
    mid = 0;                                   /* the shock code counts no bond currents */
    s_n = xcalloc(nk, sizeof(double)); s_n2 = xcalloc(nk, sizeof(double));
    s_e3 = xcalloc(nk, sizeof(double)); s_e3q = xcalloc(nk, sizeof(double));
    s_tau = xcalloc((size_t)nk * N, sizeof(double));
    if (R * nk <= 1000000L) { n_tab = xcalloc((size_t)R * nk, sizeof(int)); e3_tab = xcalloc((size_t)R * nk, sizeof(double)); }
    if (cw) { cond_g = xcalloc((size_t)G * (N + 1) * N, sizeof(double)); time_g = xcalloc((size_t)G * (N + 1), sizeof(double)); }
    if (dump >= 0) traj = xcalloc((size_t)nk * N, sizeof(int));
    clock_t c0 = clock();
    for (long r = 0; r < R; r++) run_one(r);
    double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
    FILE *f = sout ? fopen(sout, "w") : stdout;
    if (!f) { fprintf(stderr, "cannot open %s\n", sout); return 2; }
    write_ensemble(f, argc, argv, cpu);
    stats(f, ST, cpu);
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep1_shock: %ld runs, %lld events, %.3g s CPU\n", R, events, cpu);
    return 0;
}

/* --steady M: the core's steady run, step for step, plus P(n) in M equal-time blocks */
static int steady_main(int argc, char **argv)
{
    if (argc < 3) susage();
    int Mb = atoi(argv[2]);
    if (Mb < 1) susage();
    parse(argc - 2, argv + 2);
    if (ring || runs > 0) { fprintf(stderr, "--steady: open chain only\n"); return 1; }
    t_end = t_warm + T;
    alloc_core();
    if (PB) {
        p_last = xcalloc(N + 1, sizeof(double)); p_acc = xcalloc(N + 1, sizeof(double));
        p_blk = xcalloc((size_t)PB * N, sizeof(double)); p_len = xcalloc(PB, sizeof(double));
    }
    if (N <= CFG_MAX_N) cfg_blk = xcalloc((size_t)B << N, sizeof(double));
    if (K > 0) series = xcalloc(K, sizeof(int));
    double *h = xcalloc((size_t)Mb * (N + 1), sizeof(double));
    int q = 0;
#define PST(k) ((k) >= Mb ? t_end : t_warm + T * (k) / Mb)
#define PN_ADD(t0_, t1_) do { double u0 = (t0_) < t_warm ? t_warm : (t0_), u1 = (t1_) > t_end ? t_end : (t1_); \
        if (u1 > u0) { while (q < Mb - 1 && u1 >= PST(q + 1)) { h[(size_t)q * (N + 1) + n] += PST(q + 1) - u0; u0 = PST(q + 1); q++; } \
                       h[(size_t)q * (N + 1) + n] += u1 - u0; } } while (0)
    init_genrand(seed);
    clock_t c0 = clock();
    FILE *f = outname ? fopen(outname, "w") : stdout;
    if (!f) { fprintf(stderr, "cannot open %s\n", outname); return 2; }
    fprintf(f, "# driver: tasep1_shock.c (compact version), version 1.2, --steady %d (the lines "
               "below up to [P_n_blocks] are the unchanged tasep1 output)\n", Mb);
    header(f, argc, argv);
    double t = 0.0;
    reset();
    for (;;) {
        double tn = t + waiting_time();
        if (tn >= t_end) {
            accumulate(t, t_end); PN_ADD(t, t_end); close_block(t_end);
            if (PB) close_pblock(t_end);
            break;
        }
        accumulate(t, tn); PN_ADD(t, tn);
        t = tn;
        event(t, 1);
    }
    double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
    write_steady(f);
    stats(f, t_end, cpu);
    fprintf(f, "# [P_n_blocks] %d equal-time micro-blocks\nk,length", Mb);
    for (int j = 0; j <= N; j++) fprintf(f, ",P_%d", j);
    fprintf(f, "\n");
    for (int k = 0; k < Mb; k++) {
        double len = PST(k + 1) - PST(k);
        fprintf(f, "%d,%.17g", k, len);
        for (int j = 0; j <= N; j++) fprintf(f, ",%.12g", h[(size_t)k * (N + 1) + j] / len);
        fprintf(f, "\n");
    }
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep1_shock --steady: %lld events, %.3g s CPU\n", events, cpu);
    return 0;
}

/* --e3 alpha beta 0011...: E3 of one configuration (unit tests U1-U3) */
static int e3_main(int argc, char **argv)
{
    if (argc != 5) susage();
    alpha = atof(argv[2]); beta = atof(argv[3]); N = (int)strlen(argv[4]);
    if (N < 1 || !(alpha > 0.0) || !(beta > 0.0) || !(alpha < 0.5) || !(beta < 0.5)) susage();
    tau = xcalloc((size_t)N + 2, sizeof(int));
    for (int i = 1; i <= N; i++) {
        if (argv[4][i - 1] != '0' && argv[4][i - 1] != '1') susage();
        tau[i] = argv[4][i - 1] - '0';
    }
    printf("%.1f\n", e3_position(0.5 * (alpha + 1.0 - beta)));
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && !strcmp(argv[1], "--steady")) return steady_main(argc, argv);
    if (argc >= 2 && !strcmp(argv[1], "--e3")) return e3_main(argc, argv);
    return ensemble_main(argc, argv);
}
