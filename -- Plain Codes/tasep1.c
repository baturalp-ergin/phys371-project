/* tasep1.c - one-species TASEP, rejection-free BKL kinetic Monte Carlo (compact version).
 * Same algorithm, interface and output as the teaching version
 * '2) One-Species BKL Monte Carlo/tasep1.c' (spec KMC_1SPECIES.md, BKL_METHOD.md); identical
 * results for the same input and seed.
 *
 * Build (from this folder):
 *   gcc -O2 -std=c11 -Wall -Wextra -c "../Mersenne Twister/mt19937ar_lib.c" -o mt.o
 *   gcc -O2 -std=c11 -Wall -Wextra -I"../Mersenne Twister" -o tasep1.exe tasep1.c mt.o -lm
 * Usage:
 *   tasep1 N alpha beta t_warm T seed [--ring M] [--blocks B] [--init empty|wall]
 *          [--method bkl|naive] [--series K] [--cond] [--profile-blocks K]
 *          [--transient runs t_max n_times] [--out file.csv]
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "mt19937ar.h"

#ifndef TASEP_CFLAGS
#define TASEP_CFLAGS "not recorded (build without build.bat)"
#endif
#define CFG_MAX_N 10
#define AT(a, row, ncol, col) ((a)[(size_t)(row) * (ncol) + (col)])

enum { ENTRY, EXIT, HOP };

/* parameters */
static int N, M, ring, B = 20, wall, naive, cond, PB, nt;
static double alpha, beta, t_warm, T, t_end, tmax;
static unsigned long seed;
static long K = 10000, runs;
static const char *outname;

/* lattice */
static int *tau, *active, *pos, n_active, n, nbonds;
static unsigned long cfg;

/* measurements */
static int on, b, pb, mid;
static double *last, *acc, *rho_blk, *hist_blk, *cfg_blk, *blen;
static double *c_last, *c_acc, *c_blk, *p_last, *p_acc, *p_blk, *p_len;
static long long *n_in, *n_out, *n_hop, events, attempts, rejected;
static long k_next;
static int *series;

static void *xcalloc(size_t c, size_t s)
{
    void *p = calloc(c, s);
    if (!p) { fprintf(stderr, "out of memory\n"); exit(2); }
    return p;
}

/* ---- lattice and events ---- */
static int right(int bd) { return (ring && bd == N) ? 1 : bd + 1; }
static int can_hop(int bd) { return tau[bd] == 1 && tau[right(bd)] == 0; }
static int can_enter(void) { return !ring && tau[1] == 0; }
static int can_exit(void) { return !ring && tau[N] == 1; }

static void update_bond(int bd)
{
    int should = can_hop(bd), is = pos[bd] >= 0;
    if (should && !is) { pos[bd] = n_active; active[n_active++] = bd; }
    else if (!should && is) {
        int lst = active[--n_active];
        active[pos[bd]] = lst; pos[lst] = pos[bd]; pos[bd] = -1;
    }
}

static void recheck(int i)
{
    int l = (i > 1) ? i - 1 : (ring ? N : 0), r = (i < N || ring) ? i : 0;
    if (l > 0) update_bond(l);
    if (r > 0 && r != l) update_bond(r);
}

static void reset(void)
{
    n = 0; cfg = 0;
    for (int i = 1; i <= N; i++) {
        int full = ring ? (i <= M) : (wall && i > N / 2);
        tau[i] = full; n += full;
        if (full && N <= CFG_MAX_N) cfg |= 1UL << (i - 1);
    }
    n_active = 0;
    for (int i = 0; i <= N + 1; i++) pos[i] = -1;
    for (int i = 1; i <= nbonds; i++) update_bond(i);
}

static double rate(void)
{
    return (can_enter() ? alpha : 0.0) + (can_exit() ? beta : 0.0) + (double)n_active;
}

static double rmax(void)
{
    double r = 1.0;
    if (!ring && alpha > r) r = alpha;
    if (!ring && beta > r) r = beta;
    return r;
}

static double step_rate(void) { return naive ? (ring ? N : N + 1) * rmax() : rate(); }

/* ---- measurements: lazy per-site accumulation with separate clocks ---- */
static double bstart(int k) { return k >= B ? t_end : t_warm + T * k / B; }
static double pstart(int k) { return k >= PB ? t_end : t_warm + T * k / PB; }
static void f_rho(int i, double t) { acc[i] += tau[i] * (t - last[i]); last[i] = t; }
static void f_cond(int i, double t) { AT(c_acc, n, N, i - 1) += tau[i] * (t - c_last[i]); c_last[i] = t; }
static void f_pb(int i, double t) { p_acc[i] += tau[i] * (t - p_last[i]); p_last[i] = t; }

static void close_block(double t)
{
    for (int i = 1; i <= N; i++) {
        f_rho(i, t);
        if (cond) f_cond(i, t);
        AT(rho_blk, b, N, i - 1) = acc[i]; acc[i] = 0.0;
    }
    if (cond) {
        memcpy(c_blk + (size_t)b * (N + 1) * N, c_acc, sizeof(double) * (size_t)(N + 1) * N);
        memset(c_acc, 0, sizeof(double) * (size_t)(N + 1) * N);
    }
    blen[b] = t - bstart(b);
    b++;
}

static void close_pblock(double t)
{
    for (int i = 1; i <= N; i++) { f_pb(i, t); AT(p_blk, pb, N, i - 1) = p_acc[i]; p_acc[i] = 0.0; }
    p_len[pb] = t - pstart(pb);
    pb++;
}

static void add_time(double dt)
{
    AT(hist_blk, b, N + 1, n) += dt;
    if (cfg_blk) cfg_blk[((size_t)b << N) + cfg] += dt;
}

static void accumulate(double t0, double t1)          /* configuration fixed on [t0, t1) */
{
    if (t1 <= t_warm) return;
    if (!on) {
        on = 1; t0 = t_warm;
        for (int i = 1; i <= N; i++) {
            last[i] = t0;
            if (cond) c_last[i] = t0;
            if (PB) p_last[i] = t0;
        }
    }
    while (PB && pb < PB - 1 && t1 >= pstart(pb + 1)) close_pblock(pstart(pb + 1));
    while (K > 0 && k_next < K && t_warm + T * k_next / K < t1) series[k_next++] = n;
    while (b < B - 1 && t1 >= bstart(b + 1)) {
        double tb = bstart(b + 1);
        add_time(tb - t0);
        close_block(tb);
        t0 = tb;
    }
    add_time(t1 - t0);
}

static void touch(int i, double t)                    /* site i changes at time t */
{
    if (!on) return;
    f_rho(i, t);
    if (cond) f_cond(i, t);
    if (PB) f_pb(i, t);
}

static void set_site(int i, int v)
{
    tau[i] = v;
    if (N <= CFG_MAX_N) { if (v) cfg |= 1UL << (i - 1); else cfg &= ~(1UL << (i - 1)); }
}

static void apply(int ev, int bd, double t, int measure)
{
    if (ev != HOP && measure && on && cond) for (int i = 1; i <= N; i++) f_cond(i, t);
    if (ev == ENTRY) {
        if (measure) touch(1, t);
        set_site(1, 1); n++; recheck(1);
        if (measure && on) n_in[b]++;
    } else if (ev == EXIT) {
        if (measure) touch(N, t);
        set_site(N, 0); n--; recheck(N);
        if (measure && on) n_out[b]++;
    } else {
        int j = right(bd);
        if (measure) { touch(bd, t); touch(j, t); }
        set_site(bd, 0); set_site(j, 1); recheck(bd); recheck(j);
        if (measure && on && (ring || bd == mid)) n_hop[b]++;
    }
    events++;
}

/* one event at time t: BKL selection or uniformization with acceptance r_e/r_max */
static void event(double t, int measure)
{
    int bd = 0, ev;
    double u = genrand_res53();
    if (!naive) {
        double x = u * rate();
        if (can_enter() && x < alpha) ev = ENTRY;
        else {
            if (can_enter()) x -= alpha;
            if (can_exit() && x < beta) ev = EXIT;
            else {
                if (can_exit()) x -= beta;
                if (n_active == 0) ev = can_exit() ? EXIT : ENTRY;
                else {
                    int k = (int)x;
                    if (k >= n_active) k = n_active - 1;
                    if (k < 0) k = 0;
                    bd = active[k]; ev = HOP;
                }
            }
        }
    } else {
        int Kc = ring ? N : N + 1, e = (int)(u * Kc);
        double re;
        if (e >= Kc) e = Kc - 1;
        if (ring) { bd = e + 1; ev = HOP; re = can_hop(bd); }
        else if (e == 0) { ev = ENTRY; re = can_enter() ? alpha : 0.0; }
        else if (e == N) { ev = EXIT; re = can_exit() ? beta : 0.0; }
        else { bd = e; ev = HOP; re = can_hop(bd); }
        double u3 = genrand_res53();
        attempts++;
        if (!(u3 * rmax() < re)) { rejected++; return; }
    }
    apply(ev, bd, t, measure);
}

static double waiting_time(void) { return -log(1.0 - genrand_res53()) / step_rate(); }

/* ---- runs ---- */
static void run_steady(void)
{
    double t = 0.0;
    reset();
    for (;;) {
        double tn = t + waiting_time();
        if (tn >= t_end) {
            accumulate(t, t_end); close_block(t_end);
            if (PB) close_pblock(t_end);
            return;
        }
        accumulate(t, tn);
        t = tn;
        event(t, 1);
    }
}

static void run_transient(double *st, double *sn, double *sn2)
{
    for (long r = 0; r < runs; r++) {
        double t = 0.0;
        int k = 0;
        reset();
        for (;;) {
            double tn = t + waiting_time();
            while (k < nt && (nt == 1 ? 0.0 : tmax * k / (nt - 1)) < tn) {
                for (int i = 1; i <= N; i++) AT(st, k, N, i - 1) += tau[i];
                sn[k] += n; sn2[k] += (double)n * n;
                k++;
            }
            if (k == nt) break;
            t = tn;
            event(t, 0);
        }
    }
}

/* ---- statistics and output ---- */
static void bstat(const double *x, int nb, double *m, double *e)
{
    double s = 0.0, s2 = 0.0;
    for (int i = 0; i < nb; i++) s += x[i];
    *m = s / nb;
    for (int i = 0; i < nb; i++) s2 += (x[i] - *m) * (x[i] - *m);
    *e = (nb > 1) ? sqrt(s2 / (nb - 1) / nb) : NAN;
}

static void rstat(const double *A, const double *tt, int nb, double *m, double *e)
{
    double sA = 0.0, st = 0.0, se2 = 0.0;
    for (int i = 0; i < nb; i++) { sA += A[i]; st += tt[i]; }
    *m = sA / st;
    for (int i = 0; i < nb; i++) se2 += (A[i] - *m * tt[i]) * (A[i] - *m * tt[i]);
    *e = (nb > 1) ? sqrt(se2 * nb / (nb - 1)) / st : NAN;
}

static void header(FILE *f, int argc, char **argv)
{
    fprintf(f, "# program: tasep1.c (compact version), version 1.1\n# compiler: gcc %s\n"
               "# compile_flags: %s\n# command:", __VERSION__, TASEP_CFLAGS);
    for (int a = 0; a < argc; a++) fprintf(f, " %s", argv[a]);
    fprintf(f, "\n# geometry: %s\n# N = %d\n", ring ? "ring" : "open", N);
    if (ring) fprintf(f, "# M = %d (alpha, beta unused)\n", M);
    fprintf(f, "# alpha = %.17g\n# beta = %.17g\n# seed = %lu (init_genrand)\n# method = %s\n"
               "# init = %s\n# time unit: inverse bulk hop rate; 1 MCS = N^2 events (article)\n",
            alpha, beta, seed, naive ? "naive (uniformization, BKL_METHOD 9)" : "bkl",
            ring ? "ring: sites 1..M occupied" : (wall ? "wall: sites N/2+1..N occupied" : "empty"));
    if (runs > 0)
        fprintf(f, "# mode = transient (t_warm, T, blocks, series, cond unused)\n# runs = %ld\n"
                   "# t_max = %.17g\n# n_times = %d\n# convention: rho_i(t_k) and n(t_k) are the "
                   "INSTANTANEOUS configuration at t_k = k t_max/(n_times-1), averaged over "
                   "independent runs (ensemble average); NOT a time-weighted average\n"
                   "# errors: standard error over runs\n", runs, tmax, nt);
    else
        fprintf(f, "# mode = steady state\n# t_warm = %.17g\n# T = %.17g\n# blocks = %d\n"
                   "# series_points = %ld\n# cond = %d\n# profile_blocks = %d\n# convention: "
                   "TIME-WEIGHTED averages over [t_warm, t_warm+T]; errors = std(block means)"
                   "/sqrt(blocks)\n", t_warm, T, B, K, cond, PB);
}

static void stats(FILE *f, double t_final, double cpu)
{
    fprintf(f, "# [stats]\nquantity,value\nevents,%lld\n", events);
    if (attempts > 0) fprintf(f, "attempts,%lld\nrejected,%lld\n", attempts, rejected);
    fprintf(f, "MCS,%.17g\nt_final,%.17g\ncpu_seconds,%.6g\nevents_per_cpu_second,%.6g\n",
            (double)events / ((double)N * N), t_final, cpu,
            cpu > 0 ? (double)(attempts > 0 ? attempts : events) / cpu : NAN);
}

static void write_steady(FILE *f)
{
    int lo = (N + 2) / 3, hi = 2 * N / 3;               /* bulk: middle third */
    if (hi < lo) { lo = 1; hi = N; }
    double *x = xcalloc(B, sizeof(double)), *jx = xcalloc(B, sizeof(double));
    double *je = xcalloc(B, sizeof(double)), *jh = xcalloc(B, sizeof(double));
    double *nb = xcalloc(B, sizeof(double)), *bk = xcalloc(B, sizeof(double)), m, e;
    for (int k = 0; k < B; k++) {
        double L = blen[k];
        jx[k] = n_out[k] / L; je[k] = n_in[k] / L; jh[k] = n_hop[k] / (ring ? N * L : L);
        for (int j = 0; j <= N; j++) nb[k] += j * AT(hist_blk, k, N + 1, j) / L;
        for (int i = lo; i <= hi; i++) bk[k] += AT(rho_blk, k, N, i - 1) / L;
        bk[k] /= (hi - lo + 1);
    }
    fprintf(f, "# [current]\nquantity,mean,error\n");
    if (!ring) {
        bstat(jx, B, &m, &e); fprintf(f, "J_exit,%.17g,%.17g\n", m, e);
        bstat(je, B, &m, &e); fprintf(f, "J_entry,%.17g,%.17g\n", m, e);
        if (mid > 0) { bstat(jh, B, &m, &e); fprintf(f, "J_mid (bond %d),%.17g,%.17g\n", mid, m, e); }
    } else {
        bstat(jh, B, &m, &e); fprintf(f, "J_ring (hops per bond),%.17g,%.17g\n", m, e);
    }
    bstat(nb, B, &m, &e); fprintf(f, "n_mean,%.17g,%.17g\n", m, e);
    bstat(bk, B, &m, &e); fprintf(f, "rho_bulk (sites %d..%d),%.17g,%.17g\n", lo, hi, m, e);
    fprintf(f, "# [profile]\ni,rho,error\n");
    for (int i = 1; i <= N; i++) {
        for (int k = 0; k < B; k++) x[k] = AT(rho_blk, k, N, i - 1) / blen[k];
        bstat(x, B, &m, &e); fprintf(f, "%d,%.17g,%.17g\n", i, m, e);
    }
    fprintf(f, "# [P_n]\nn,P,error\n");
    for (int j = 0; j <= N; j++) {
        for (int k = 0; k < B; k++) x[k] = AT(hist_blk, k, N + 1, j) / blen[k];
        bstat(x, B, &m, &e); fprintf(f, "%d,%.17g,%.17g\n", j, m, e);
    }
    if (cfg_blk) {
        fprintf(f, "# [config] c = sum_i tau_i 2^(i-1)\nc,P,error\n");
        for (unsigned long c = 0; c < (1UL << N); c++) {
            for (int k = 0; k < B; k++) x[k] = cfg_blk[((size_t)k << N) + c] / blen[k];
            bstat(x, B, &m, &e); fprintf(f, "%lu,%.17g,%.17g\n", c, m, e);
        }
    }
    if (cond) {
        fprintf(f, "# [cond] rho_n(i), only n with nonzero time\nn,i,rho,error\n");
        double *A = xcalloc(B, sizeof(double)), *tn = xcalloc(B, sizeof(double));
        for (int j = 0; j <= N; j++) {
            double tot = 0.0;
            for (int k = 0; k < B; k++) tot += (tn[k] = AT(hist_blk, k, N + 1, j));
            if (tot <= 0.0) continue;
            for (int i = 1; i <= N; i++) {
                for (int k = 0; k < B; k++) A[k] = c_blk[((size_t)k * (N + 1) + j) * N + (i - 1)];
                rstat(A, tn, B, &m, &e); fprintf(f, "%d,%d,%.17g,%.17g\n", j, i, m, e);
            }
        }
        free(A); free(tn);
    }
    fprintf(f, "# [blocks]\nb,t_start,length,J_exit,J_entry,J_hop,n_mean,rho_bulk\n");
    for (int k = 0; k < B; k++)
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", k, bstart(k), blen[k],
                jx[k], je[k], jh[k], nb[k], bk[k]);
    if (PB > 0) {
        fprintf(f, "# [profile_blocks] %d equal-time blocks\nk,length", PB);
        for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d", i);
        fprintf(f, "\n");
        for (int k = 0; k < PB; k++) {
            fprintf(f, "%d,%.17g", k, p_len[k]);
            for (int i = 1; i <= N; i++) fprintf(f, ",%.12g", AT(p_blk, k, N, i - 1) / p_len[k]);
            fprintf(f, "\n");
        }
    }
    if (K > 0) {
        fprintf(f, "# [series] instantaneous n at t_k = t_warm + k T/K\nt,n\n");
        for (long k = 0; k < K; k++) fprintf(f, "%.17g,%d\n", t_warm + T * k / K, series[k]);
    }
    free(x); free(jx); free(je); free(jh); free(nb); free(bk);
}

static void write_transient(FILE *f, const double *st, const double *sn, const double *sn2)
{
    double R = (double)runs;
    fprintf(f, "# [transient]\nt,n_mean,n_err");
    for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d,err_%d", i, i);
    fprintf(f, "\n");
    for (int k = 0; k < nt; k++) {
        double t = (nt == 1) ? 0.0 : tmax * k / (nt - 1);
        double nm = sn[k] / R, nv = (sn2[k] / R - nm * nm) * R / (R - 1);
        fprintf(f, "%.17g,%.17g,%.17g", t, nm, sqrt(fmax(nv, 0.0) / R));
        for (int i = 1; i <= N; i++) {
            double p = AT(st, k, N, i - 1) / R;
            fprintf(f, ",%.17g,%.17g", p, sqrt(p * (1.0 - p) / (R - 1)));
        }
        fprintf(f, "\n");
    }
}

static void usage(void)
{
    fprintf(stderr, "usage: tasep1 N alpha beta t_warm T seed [--ring M] [--blocks B]\n"
                    "              [--init empty|wall] [--method bkl|naive] [--series K] [--cond]\n"
                    "              [--profile-blocks K] [--transient runs t_max n_times]\n"
                    "              [--out file.csv]\n");
    exit(1);
}

static void parse(int argc, char **argv)
{
    if (argc < 7) usage();
    N = atoi(argv[1]); alpha = atof(argv[2]); beta = atof(argv[3]);
    t_warm = atof(argv[4]); T = atof(argv[5]); seed = strtoul(argv[6], NULL, 10);
    for (int a = 7; a < argc; a++) {
        const char *s = argv[a];
        int more = argc - a - 1;
        if (!strcmp(s, "--ring") && more >= 1) { ring = 1; M = atoi(argv[++a]); }
        else if (!strcmp(s, "--blocks") && more >= 1) B = atoi(argv[++a]);
        else if (!strcmp(s, "--init") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "wall")) wall = 1; else if (strcmp(argv[a], "empty")) usage();
        } else if (!strcmp(s, "--method") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "naive")) naive = 1; else if (strcmp(argv[a], "bkl")) usage();
        } else if (!strcmp(s, "--series") && more >= 1) K = atol(argv[++a]);
        else if (!strcmp(s, "--cond")) cond = 1;
        else if (!strcmp(s, "--profile-blocks") && more >= 1) PB = atoi(argv[++a]);
        else if (!strcmp(s, "--transient") && more >= 3) {
            runs = atol(argv[++a]); tmax = atof(argv[++a]); nt = atoi(argv[++a]);
        } else if (!strcmp(s, "--out") && more >= 1) outname = argv[++a];
        else usage();
    }
    int bad = N < 1 || B < 1 || K < 0 || t_warm < 0.0 || PB < 0;
    bad |= runs == 0 ? !(T > 0.0) : (runs < 2 || nt < 1 || tmax < 0.0);
    bad |= ring ? (N < 2 || M < 1 || M >= N || wall) : (!(alpha > 0.0) || !(beta > 0.0));
    if (bad) { fprintf(stderr, "invalid parameters\n"); usage(); }
}

int main(int argc, char **argv)
{
    parse(argc, argv);
    nbonds = ring ? N : N - 1;
    tau = xcalloc(N + 2, sizeof(int)); active = xcalloc(N + 1, sizeof(int));
    pos = xcalloc(N + 2, sizeof(int));
    init_genrand(seed);
    clock_t c0 = clock();
    FILE *f = outname ? fopen(outname, "w") : stdout;
    if (!f) { fprintf(stderr, "cannot open %s\n", outname); return 2; }
    header(f, argc, argv);
    if (runs > 0) {
        double *st = xcalloc((size_t)nt * N, sizeof(double));
        double *sn = xcalloc(nt, sizeof(double)), *sn2 = xcalloc(nt, sizeof(double));
        run_transient(st, sn, sn2);
        double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
        write_transient(f, st, sn, sn2);
        stats(f, tmax, cpu);
    } else {
        t_end = t_warm + T;
        mid = ring ? 0 : (N >= 2 ? N / 2 : -1);
        last = xcalloc(N + 1, sizeof(double)); acc = xcalloc(N + 1, sizeof(double));
        rho_blk = xcalloc((size_t)B * N, sizeof(double));
        hist_blk = xcalloc((size_t)B * (N + 1), sizeof(double));
        if (N <= CFG_MAX_N) cfg_blk = xcalloc((size_t)B << N, sizeof(double));
        blen = xcalloc(B, sizeof(double));
        n_in = xcalloc(B, sizeof(long long)); n_out = xcalloc(B, sizeof(long long));
        n_hop = xcalloc(B, sizeof(long long));
        if (cond) {
            c_last = xcalloc(N + 1, sizeof(double));
            c_acc = xcalloc((size_t)(N + 1) * N, sizeof(double));
            c_blk = xcalloc((size_t)B * (N + 1) * N, sizeof(double));
        }
        if (PB) {
            p_last = xcalloc(N + 1, sizeof(double)); p_acc = xcalloc(N + 1, sizeof(double));
            p_blk = xcalloc((size_t)PB * N, sizeof(double)); p_len = xcalloc(PB, sizeof(double));
        }
        if (K > 0) series = xcalloc(K, sizeof(int));
        run_steady();
        double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
        write_steady(f);
        stats(f, t_end, cpu);
    }
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep1: %lld events, %.3g s CPU\n", events,
            (double)(clock() - c0) / CLOCKS_PER_SEC);
    return 0;
}
