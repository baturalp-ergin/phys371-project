/* tasep1.c - one-species TASEP, rejection-free BKL kinetic Monte Carlo (teaching version)
 *
 * Specification: KMC_1SPECIES.md (model, events, measurements, interface) and
 * BKL_METHOD.md (algorithm, Secs. 2-4, 6-9). Random numbers: unmodified mt19937ar.c,
 * linked through mt19937ar_lib.c (see build.bat).
 *
 * Usage:
 *   tasep1 N alpha beta t_warm T seed [--ring M] [--blocks B] [--init empty|wall]
 *          [--method bkl|naive] [--series K] [--cond] [--profile-blocks K]
 *          [--transient runs t_max n_times] [--out file.csv]
 *
 * Conventions (written into every output header):
 *   - time t in units of the inverse bulk hop rate (hop rate = 1);
 *   - steady-state quantities are TIME-WEIGHTED averages over [t_warm, t_warm + T];
 *     errors = std(block means)/sqrt(B) over B equal blocks of the measuring time;
 *   - transient mode: rho_i(t_k) is the INSTANTANEOUS configuration at t_k averaged over
 *     independent runs (ensemble average), NOT a time-weighted average;
 *   - 1 MCS = N^2 events (article convention); events and elapsed t are both reported.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "mt19937ar.h"

#define PROGRAM_NAME "tasep1.c (teaching version)"
#define PROGRAM_VERSION "1.1"
#ifndef TASEP_CFLAGS
#define TASEP_CFLAGS "not recorded (build without build.bat)"
#endif
#define CFG_MAX_N 10            /* configuration histogram only for N <= 10 (test K4) */

enum { EV_ENTRY, EV_EXIT, EV_HOP };

/* ---------------------------------------------------------------- parameters ---------- */

typedef struct {
    int N;                /* number of sites                                          */
    double alpha, beta;   /* entry rate at site 1, exit rate at site N                */
    double t_warm, T;     /* discarded warm-up time, measuring time                   */
    unsigned long seed;   /* Mersenne Twister seed (init_genrand)                     */
    int ring, M;          /* ring mode (test K3) with M particles                     */
    int B;                /* number of blocks for the error estimate                  */
    int init_wall;        /* 0: empty lattice; 1: sites 1..N/2 empty, N/2+1..N full   */
    int naive;            /* 0: BKL; 1: rejection-based uniformization (BKL_METHOD 9) */
    long K_series;        /* number of points of the n(t) time series                 */
    int cond;             /* measure profiles conditioned on n, rho_n(i)              */
    int PB;               /* number of profile blocks written for the T^2 test (0=off) */
    long tr_runs;        /* transient mode: number of independent runs (0 = off)     */
    double tr_tmax;       /* transient mode: last recorded time                       */
    int tr_ntimes;        /* transient mode: number of recorded times in [0, t_max]   */
    const char *out;      /* output file (NULL = stdout)                              */
} Params;

/* ---------------------------------------------------------------- lattice ------------- */

typedef struct {
    int N, ring;
    int n_bonds;          /* open: bonds 1..N-1; ring: bonds 1..N, bond N = (N, 1)    */
    int *tau;             /* occupation tau[1..N]                                     */
    int *active;          /* list of active bonds (tau_i = 1, tau_{i+1} = 0)          */
    int *pos;             /* pos[b] = index of bond b in active[], or -1              */
    int n_active;         /* number of active bonds = total hop rate                  */
    int n;                /* particle number                                          */
    unsigned long cfg;    /* configuration index c = sum_i tau_i 2^(i-1), N <= 10     */
} Lattice;

static void *xcalloc(size_t count, size_t size)
{
    void *p = calloc(count, size);
    if (p == NULL) { fprintf(stderr, "out of memory\n"); exit(2); }
    return p;
}

static int right_site(const Lattice *L, int b)      /* bond b connects b and b+1 */
{
    return (L->ring && b == L->N) ? 1 : b + 1;
}

/* KMC_1SPECIES B: bond b is active if its left site is full and its right site empty. */
static int bond_should_be_active(const Lattice *L, int b)
{
    return L->tau[b] == 1 && L->tau[right_site(L, b)] == 0;
}

/* O(1) add/remove in the active list (remove = move the last element into the slot). */
static void update_bond(Lattice *L, int b)
{
    int should = bond_should_be_active(L, b), is = (L->pos[b] >= 0);
    if (should && !is) {
        L->pos[b] = L->n_active;
        L->active[L->n_active++] = b;
    } else if (!should && is) {
        int last = L->active[--L->n_active];
        L->active[L->pos[b]] = last;
        L->pos[last] = L->pos[b];
        L->pos[b] = -1;
    }
}

/* Local update: after site i changed, only bonds (i-1, i) and (i, i+1) can change. */
static void recheck_bonds_at_site(Lattice *L, int i)
{
    int left = (i > 1) ? i - 1 : (L->ring ? L->N : 0);   /* 0 = bond does not exist */
    int right = (i < L->N || L->ring) ? i : 0;
    if (left > 0) update_bond(L, left);
    if (right > 0 && right != left) update_bond(L, right);
}

static void lattice_alloc(Lattice *L, int N, int ring)
{
    L->N = N;
    L->ring = ring;
    L->n_bonds = ring ? N : N - 1;
    L->tau = xcalloc((size_t)N + 2, sizeof(int));
    L->active = xcalloc((size_t)N + 1, sizeof(int));
    L->pos = xcalloc((size_t)N + 2, sizeof(int));
}

/* Initial configuration (KMC_1SPECIES C, I): empty, wall, or ring with sites 1..M full. */
static void lattice_reset(Lattice *L, const Params *P)
{
    L->n = 0;
    L->cfg = 0;
    for (int i = 1; i <= L->N; i++) {
        int full = P->ring ? (i <= P->M) : (P->init_wall && i > L->N / 2);
        L->tau[i] = full;
        L->n += full;
        if (full && L->N <= CFG_MAX_N) L->cfg |= 1UL << (i - 1);
    }
    L->n_active = 0;
    for (int b = 0; b <= L->N + 1; b++) L->pos[b] = -1;
    for (int b = 1; b <= L->n_bonds; b++) update_bond(L, b);
}

static int entry_allowed(const Lattice *L) { return !L->ring && L->tau[1] == 0; }
static int exit_allowed(const Lattice *L) { return !L->ring && L->tau[L->N] == 1; }

/* KMC_1SPECIES B: R = alpha [tau_1 = 0] + beta [tau_N = 1] + n_active. */
static double total_rate(const Lattice *L, const Params *P)
{
    return (entry_allowed(L) ? P->alpha : 0.0) + (exit_allowed(L) ? P->beta : 0.0)
           + (double)L->n_active;
}

/* ---------------------------------------------------------------- measurements -------- */

typedef struct {
    int N, B, on;         /* on = 1 once t >= t_warm                                  */
    int b;                /* current block                                            */
    double t_warm, T, t_end;
    double *last;         /* lazy accumulation: time up to which site i is counted    */
    double *site_acc;     /* current block: integral of tau_i dt                      */
    double *rho_blk;      /* B x N block integrals of tau_i                           */
    double *hist_blk;     /* B x (N+1) time with n particles                          */
    double *cfg_blk;      /* B x 2^N time in each configuration (N <= 10), or NULL    */
    double *blen;         /* actual length of each block                              */
    long long *entries_blk, *exits_blk, *hops_blk;  /* event counts per block         */
    int mid_bond;         /* open chain: bond counted in hops_blk (N/2); ring: all    */
    int cond;             /* conditioned profiles rho_n(i)                            */
    double *cond_last, *cond_acc, *cond_blk;        /* (N+1) x N, B x (N+1) x N       */
    long K, k_next;       /* time series of n: K points t_k = t_warm + k T / K        */
    int *series_n;
    int PB, pb;           /* --profile-blocks: number of profile blocks, current one  */
    double *pb_last, *pb_acc, *pb_blk, *pb_len;     /* own lazy clock, PB x N, PB     */
} Meas;

static void meas_alloc(Meas *S, const Params *P)
{
    int N = P->N, B = P->B;
    memset(S, 0, sizeof(*S));
    S->N = N;
    S->B = B;
    S->t_warm = P->t_warm;
    S->T = P->T;
    S->t_end = P->t_warm + P->T;
    S->last = xcalloc((size_t)N + 1, sizeof(double));
    S->site_acc = xcalloc((size_t)N + 1, sizeof(double));
    S->rho_blk = xcalloc((size_t)B * N, sizeof(double));
    S->hist_blk = xcalloc((size_t)B * (N + 1), sizeof(double));
    if (N <= CFG_MAX_N) S->cfg_blk = xcalloc((size_t)B << N, sizeof(double));
    S->blen = xcalloc((size_t)B, sizeof(double));
    S->entries_blk = xcalloc((size_t)B, sizeof(long long));
    S->exits_blk = xcalloc((size_t)B, sizeof(long long));
    S->hops_blk = xcalloc((size_t)B, sizeof(long long));
    S->mid_bond = P->ring ? 0 : (N >= 2 ? N / 2 : -1);
    S->cond = P->cond;
    if (S->cond) {
        S->cond_last = xcalloc((size_t)N + 1, sizeof(double));
        S->cond_acc = xcalloc((size_t)(N + 1) * N, sizeof(double));
        S->cond_blk = xcalloc((size_t)B * (N + 1) * N, sizeof(double));
    }
    S->K = P->K_series;
    if (S->K > 0) S->series_n = xcalloc((size_t)S->K, sizeof(int));
    S->PB = P->PB;
    if (S->PB > 0) {
        S->pb_last = xcalloc((size_t)N + 1, sizeof(double));
        S->pb_acc = xcalloc((size_t)N + 1, sizeof(double));
        S->pb_blk = xcalloc((size_t)S->PB * N, sizeof(double));
        S->pb_len = xcalloc((size_t)S->PB, sizeof(double));
    }
}

/* Start of a block, counted from t_warm; the last block ends exactly at t_end. */
static double block_start(const Meas *S, int b)
{
    return (b >= S->B) ? S->t_end : S->t_warm + S->T * b / S->B;
}

/* Lazy per-site accumulation (BKL_METHOD 6): add tau_i * (t - last_i) when needed.
 * The density and the conditioned profiles keep separate clocks, so that --cond cannot
 * change the rounding of rho_i (test K15: bit-identical rho_i with and without --cond). */
static void flush_rho(Meas *S, const Lattice *L, int i, double t)
{
    S->site_acc[i] += L->tau[i] * (t - S->last[i]);
    S->last[i] = t;
}

static void flush_cond(Meas *S, const Lattice *L, int i, double t)  /* into rho_n, n = L->n */
{
    S->cond_acc[(size_t)L->n * S->N + (i - 1)] += L->tau[i] * (t - S->cond_last[i]);
    S->cond_last[i] = t;
}

/* --profile-blocks: the profile in PB equal-time blocks (KMC_1SPECIES E), for the T^2
 * test; separate from the B error blocks and with its own clock (K15). */
static double pblock_start(const Meas *S, int k)
{
    return (k >= S->PB) ? S->t_end : S->t_warm + S->T * k / S->PB;
}

static void flush_pb(Meas *S, const Lattice *L, int i, double t)
{
    S->pb_acc[i] += L->tau[i] * (t - S->pb_last[i]);
    S->pb_last[i] = t;
}

static void close_pblock(Meas *S, const Lattice *L, double t)
{
    for (int i = 1; i <= S->N; i++) {
        flush_pb(S, L, i, t);
        S->pb_blk[(size_t)S->pb * S->N + (i - 1)] = S->pb_acc[i];
        S->pb_acc[i] = 0.0;
    }
    S->pb_len[S->pb] = t - pblock_start(S, S->pb);
    S->pb++;
}

/* Close the current block at time t: flush every site and store the block integrals. */
static void close_block(Meas *S, const Lattice *L, double t)
{
    int N = S->N, b = S->b;
    for (int i = 1; i <= N; i++) {
        flush_rho(S, L, i, t);
        if (S->cond) flush_cond(S, L, i, t);
        S->rho_blk[(size_t)b * N + (i - 1)] = S->site_acc[i];
        S->site_acc[i] = 0.0;
    }
    if (S->cond) {
        memcpy(S->cond_blk + (size_t)b * (N + 1) * N, S->cond_acc,
               sizeof(double) * (size_t)(N + 1) * N);
        memset(S->cond_acc, 0, sizeof(double) * (size_t)(N + 1) * N);
    }
    S->blen[b] = t - block_start(S, b);
    S->b++;
}

/* Time-weighted accumulation of the configuration that holds on [t0, t1) (BKL_METHOD 6):
 * starts the measurement at t_warm, splits the interval at block boundaries, records the
 * n(t) series at its grid points. Called with t1 <= t_end. */
static void accumulate(Meas *S, const Lattice *L, double t0, double t1)
{
    if (t1 <= S->t_warm) return;                       /* still in the warm-up */
    if (!S->on) {                                      /* measurement starts at t_warm */
        S->on = 1;
        t0 = S->t_warm;
        for (int i = 1; i <= S->N; i++) {
            S->last[i] = t0;
            if (S->cond) S->cond_last[i] = t0;
            if (S->PB) S->pb_last[i] = t0;
        }
    }
    while (S->PB && S->pb < S->PB - 1 && t1 >= pblock_start(S, S->pb + 1))
        close_pblock(S, L, pblock_start(S, S->pb + 1));
    while (S->K > 0 && S->k_next < S->K
           && S->t_warm + S->T * S->k_next / S->K < t1)  /* series point in [t0, t1) */
        S->series_n[S->k_next++] = L->n;
    while (S->b < S->B - 1 && t1 >= block_start(S, S->b + 1)) {   /* crosses a boundary */
        double tb = block_start(S, S->b + 1);
        S->hist_blk[(size_t)S->b * (S->N + 1) + L->n] += tb - t0;
        if (S->cfg_blk) S->cfg_blk[((size_t)S->b << S->N) + L->cfg] += tb - t0;
        close_block(S, L, tb);
        t0 = tb;
    }
    S->hist_blk[(size_t)S->b * (S->N + 1) + L->n] += t1 - t0;
    if (S->cfg_blk) S->cfg_blk[((size_t)S->b << S->N) + L->cfg] += t1 - t0;
}

/* Hooks called just BEFORE the lattice changes at time t. */
static void before_site_change(Meas *S, const Lattice *L, int i, double t)
{
    if (S && S->on) {
        flush_rho(S, L, i, t);
        if (S->cond) flush_cond(S, L, i, t);
        if (S->PB) flush_pb(S, L, i, t);
    }
}

static void before_n_change(Meas *S, const Lattice *L, double t)
{
    if (S && S->on && S->cond)                  /* rho_n(i) switches to a new n: flush all */
        for (int i = 1; i <= S->N; i++) flush_cond(S, L, i, t);
}

/* ---------------------------------------------------------------- events -------------- */

static void set_site(Lattice *L, int i, int value)
{
    L->tau[i] = value;
    if (L->N <= CFG_MAX_N) {
        if (value) L->cfg |= 1UL << (i - 1);
        else L->cfg &= ~(1UL << (i - 1));
    }
}

/* Entry: 0 -> 1 at site 1, rate alpha. */
static void apply_entry(Lattice *L, Meas *S, double t)
{
    before_n_change(S, L, t);
    before_site_change(S, L, 1, t);
    set_site(L, 1, 1);
    L->n++;
    recheck_bonds_at_site(L, 1);
    if (S && S->on) S->entries_blk[S->b]++;
}

/* Exit: 1 -> 0 at site N, rate beta. */
static void apply_exit(Lattice *L, Meas *S, double t)
{
    int N = L->N;
    before_n_change(S, L, t);
    before_site_change(S, L, N, t);
    set_site(L, N, 0);
    L->n--;
    recheck_bonds_at_site(L, N);
    if (S && S->on) S->exits_blk[S->b]++;
}

/* Hop on bond b: 10 -> 01 on sites (b, b+1), rate 1; rechecks bonds b-1, b, b+1. */
static void apply_hop(Lattice *L, Meas *S, int b, double t)
{
    int j = right_site(L, b);
    before_site_change(S, L, b, t);
    before_site_change(S, L, j, t);
    set_site(L, b, 0);
    set_site(L, j, 1);
    recheck_bonds_at_site(L, b);
    recheck_bonds_at_site(L, j);
    if (S && S->on && (L->ring || b == S->mid_bond)) S->hops_blk[S->b]++;
}

/* BKL selection (KMC_1SPECIES B): x = u R; entry if x < alpha, else exit if x < beta,
 * else the active bond with index floor(x), uniform over the active bonds. */
static int choose_bkl_event(const Lattice *L, const Params *P, double u, int *bond)
{
    double x = u * total_rate(L, P);
    if (entry_allowed(L)) {
        if (x < P->alpha) return EV_ENTRY;
        x -= P->alpha;
    }
    if (exit_allowed(L)) {
        if (x < P->beta) return EV_EXIT;
        x -= P->beta;
    }
    if (L->n_active == 0) return exit_allowed(L) ? EV_EXIT : EV_ENTRY;  /* round-off guard */
    int k = (int)x;
    if (k >= L->n_active) k = L->n_active - 1;                          /* round-off guard */
    if (k < 0) k = 0;
    *bond = L->active[k];
    return EV_HOP;
}

/* ---------------------------------------------------------------- one step ------------ */

typedef struct {
    long long events, attempts, rejected;   /* applied events, naive attempts/rejections */
} Counters;

/* Uniformization (BKL_METHOD 9): K candidates (open: entry, bonds 1..N-1, exit; ring:
 * bonds 1..N), each firing at the constant rate r_max = max(1, alpha, beta). */
static int naive_n_candidates(const Lattice *L) { return L->ring ? L->N : L->N + 1; }

static double naive_rmax(const Params *P)
{
    double r = 1.0;
    if (!P->ring && P->alpha > r) r = P->alpha;
    if (!P->ring && P->beta > r) r = P->beta;
    return r;
}

/* Total rate used for the waiting time: R (BKL) or K r_max (naive). */
static double step_rate(const Lattice *L, const Params *P)
{
    return P->naive ? naive_n_candidates(L) * naive_rmax(P) : total_rate(L, P);
}

/* Choose and apply one event at time t (after the waiting time has been drawn). */
static void perform_event(Lattice *L, const Params *P, Meas *S, Counters *C, double t)
{
    int bond = 0, ev;
    double u2 = genrand_res53();                             /* u2 in [0,1) */
    if (!P->naive) {
        ev = choose_bkl_event(L, P, u2, &bond);
    } else {
        int K = naive_n_candidates(L);
        int e = (int)(u2 * K);                               /* uniform candidate */
        if (e >= K) e = K - 1;
        double r_e;                                          /* its rate, 0 if blocked */
        if (L->ring) { bond = e + 1; ev = EV_HOP; r_e = bond_should_be_active(L, bond); }
        else if (e == 0) { ev = EV_ENTRY; r_e = entry_allowed(L) ? P->alpha : 0.0; }
        else if (e == L->N) { ev = EV_EXIT; r_e = exit_allowed(L) ? P->beta : 0.0; }
        else { bond = e; ev = EV_HOP; r_e = bond_should_be_active(L, bond); }
        double u3 = genrand_res53();                         /* accept with r_e / r_max */
        C->attempts++;
        if (!(u3 * naive_rmax(P) < r_e)) { C->rejected++; return; }
    }
    if (ev == EV_ENTRY) apply_entry(L, S, t);
    else if (ev == EV_EXIT) apply_exit(L, S, t);
    else apply_hop(L, S, bond, t);
    C->events++;
}

/* Waiting time dt = -ln(u1)/R with u1 = 1 - genrand_res53() in (0,1] (BKL_METHOD 2, 8). */
static double draw_waiting_time(const Lattice *L, const Params *P)
{
    return -log(1.0 - genrand_res53()) / step_rate(L, P);
}

/* ---------------------------------------------------------------- steady-state run ---- */

/* BKL_METHOD 3: draw dt, accumulate the current configuration over [t, t+dt), advance t,
 * apply one event. The run stops exactly at t_end; the step that would pass it applies
 * no event (memoryless waiting time, as at the switch times of BKL_METHOD 5.1). */
static double run_steady(Lattice *L, const Params *P, Meas *S, Counters *C)
{
    double t = 0.0;
    lattice_reset(L, P);
    for (;;) {
        double t_next = t + draw_waiting_time(L, P);
        if (t_next >= S->t_end) {
            accumulate(S, L, t, S->t_end);
            close_block(S, L, S->t_end);
            if (S->PB) close_pblock(S, L, S->t_end);
            return S->t_end;
        }
        accumulate(S, L, t, t_next);
        t = t_next;
        perform_event(L, P, S, C, t);
    }
}

/* ---------------------------------------------------------------- transient mode ------ */

/* K13: ensemble of independent runs from the initial configuration; at t_k = k t_max /
 * (n_times - 1) record the INSTANTANEOUS tau_i(t_k) (the configuration holding on
 * [t, t + dt) contains t_k). Sums are over runs. */
static void run_transient(Lattice *L, const Params *P, Counters *C,
                          double *sum_tau, double *sum_n, double *sum_n2)
{
    int N = P->N, nt = P->tr_ntimes;
    for (long r = 0; r < P->tr_runs; r++) {
        double t = 0.0;
        int k = 0;
        lattice_reset(L, P);
        for (;;) {
            double t_next = t + draw_waiting_time(L, P);
            while (k < nt && (nt == 1 ? 0.0 : P->tr_tmax * k / (nt - 1)) < t_next) {
                for (int i = 1; i <= N; i++) sum_tau[(size_t)k * N + (i - 1)] += L->tau[i];
                sum_n[k] += L->n;
                sum_n2[k] += (double)L->n * L->n;
                k++;
            }
            if (k == nt) break;                 /* last time recorded: no further event */
            t = t_next;
            perform_event(L, P, NULL, C, t);
        }
    }
}

/* ---------------------------------------------------------------- statistics ---------- */

/* Mean and standard error of B block values x_b (BKL_METHOD 7). */
static void block_stats(const double *x, int B, double *mean, double *err)
{
    double s = 0.0, s2 = 0.0;
    for (int b = 0; b < B; b++) s += x[b];
    *mean = s / B;
    for (int b = 0; b < B; b++) s2 += (x[b] - *mean) * (x[b] - *mean);
    *err = (B > 1) ? sqrt(s2 / (B - 1) / B) : NAN;
}

/* Ratio estimator A/tau over blocks (conditioned profiles): delta-method error. */
static void ratio_stats(const double *A, const double *tau, int B, double *mean, double *err)
{
    double sA = 0.0, st = 0.0, se2 = 0.0;
    for (int b = 0; b < B; b++) { sA += A[b]; st += tau[b]; }
    *mean = sA / st;
    for (int b = 0; b < B; b++) se2 += (A[b] - *mean * tau[b]) * (A[b] - *mean * tau[b]);
    *err = (B > 1) ? sqrt(se2 * B / (B - 1)) / st : NAN;
}

/* ---------------------------------------------------------------- output -------------- */

static void write_header(FILE *f, const Params *P, int argc, char **argv)
{
    fprintf(f, "# program: %s, version %s\n", PROGRAM_NAME, PROGRAM_VERSION);
    fprintf(f, "# compiler: gcc %s\n", __VERSION__);
    fprintf(f, "# compile_flags: %s\n", TASEP_CFLAGS);
    fprintf(f, "# command:");
    for (int a = 0; a < argc; a++) fprintf(f, " %s", argv[a]);
    fprintf(f, "\n# geometry: %s\n", P->ring ? "ring" : "open");
    fprintf(f, "# N = %d\n", P->N);
    if (P->ring) fprintf(f, "# M = %d (alpha, beta unused)\n", P->M);
    fprintf(f, "# alpha = %.17g\n# beta = %.17g\n", P->alpha, P->beta);
    fprintf(f, "# seed = %lu (init_genrand)\n", P->seed);
    fprintf(f, "# method = %s\n", P->naive ? "naive (uniformization, BKL_METHOD 9)" : "bkl");
    fprintf(f, "# init = %s\n", P->ring ? "ring: sites 1..M occupied"
                                : (P->init_wall ? "wall: sites N/2+1..N occupied" : "empty"));
    fprintf(f, "# time unit: inverse bulk hop rate; 1 MCS = N^2 events (article)\n");
    if (P->tr_runs > 0) {
        fprintf(f, "# mode = transient (t_warm, T, blocks, series, cond unused)\n");
        fprintf(f, "# runs = %ld\n# t_max = %.17g\n# n_times = %d\n", P->tr_runs, P->tr_tmax,
                P->tr_ntimes);
        fprintf(f, "# convention: rho_i(t_k) and n(t_k) are the INSTANTANEOUS configuration "
                   "at t_k = k t_max/(n_times-1), averaged over independent runs (ensemble "
                   "average); NOT a time-weighted average\n");
        fprintf(f, "# errors: standard error over runs\n");
    } else {
        fprintf(f, "# mode = steady state\n");
        fprintf(f, "# t_warm = %.17g\n# T = %.17g\n# blocks = %d\n", P->t_warm, P->T, P->B);
        fprintf(f, "# series_points = %ld\n# cond = %d\n", P->K_series, P->cond);
        fprintf(f, "# profile_blocks = %d\n", P->PB);
        fprintf(f, "# convention: TIME-WEIGHTED averages over [t_warm, t_warm+T]; "
                   "errors = std(block means)/sqrt(blocks)\n");
    }
}

static void write_stats(FILE *f, const Counters *C, int N, double t_final, double cpu)
{
    fprintf(f, "# [stats]\nquantity,value\n");
    fprintf(f, "events,%lld\n", C->events);
    if (C->attempts > 0) fprintf(f, "attempts,%lld\nrejected,%lld\n", C->attempts, C->rejected);
    fprintf(f, "MCS,%.17g\n", (double)C->events / ((double)N * N));
    fprintf(f, "t_final,%.17g\n", t_final);
    fprintf(f, "cpu_seconds,%.6g\n", cpu);
    fprintf(f, "events_per_cpu_second,%.6g\n",
            cpu > 0 ? (double)(C->attempts > 0 ? C->attempts : C->events) / cpu : NAN);
}

/* Middle third of the lattice, sites ceil(N/3)..floor(2N/3); all sites if empty
 * (same definition as tasep1_exact.py, bulk_sites). */
static void bulk_range(int N, int *lo, int *hi)
{
    *lo = (N + 2) / 3;
    *hi = 2 * N / 3;
    if (*hi < *lo) { *lo = 1; *hi = N; }
}

static void write_steady(FILE *f, const Params *P, const Meas *S)
{
    int N = P->N, B = P->B, lo, hi;
    double *x = xcalloc((size_t)B, sizeof(double)), m, e;
    bulk_range(N, &lo, &hi);

    /* per-block summary values (also used for the block-length plateau, re-binned) */
    double *J_ex = xcalloc((size_t)B, sizeof(double)), *J_en = xcalloc((size_t)B, sizeof(double));
    double *J_h = xcalloc((size_t)B, sizeof(double)), *n_b = xcalloc((size_t)B, sizeof(double));
    double *bulk = xcalloc((size_t)B, sizeof(double));
    for (int b = 0; b < B; b++) {
        double L = S->blen[b];
        J_ex[b] = S->exits_blk[b] / L;
        J_en[b] = S->entries_blk[b] / L;
        J_h[b] = S->hops_blk[b] / (P->ring ? N * L : L);   /* ring: per bond */
        for (int n = 0; n <= N; n++) n_b[b] += n * S->hist_blk[(size_t)b * (N + 1) + n] / L;
        for (int i = lo; i <= hi; i++) bulk[b] += S->rho_blk[(size_t)b * N + (i - 1)] / L;
        bulk[b] /= (hi - lo + 1);
    }

    fprintf(f, "# [current]\nquantity,mean,error\n");
    if (!P->ring) {
        block_stats(J_ex, B, &m, &e); fprintf(f, "J_exit,%.17g,%.17g\n", m, e);
        block_stats(J_en, B, &m, &e); fprintf(f, "J_entry,%.17g,%.17g\n", m, e);
        if (S->mid_bond > 0) {
            block_stats(J_h, B, &m, &e);
            fprintf(f, "J_mid (bond %d),%.17g,%.17g\n", S->mid_bond, m, e);
        }
    } else {
        block_stats(J_h, B, &m, &e); fprintf(f, "J_ring (hops per bond),%.17g,%.17g\n", m, e);
    }
    block_stats(n_b, B, &m, &e); fprintf(f, "n_mean,%.17g,%.17g\n", m, e);
    block_stats(bulk, B, &m, &e);
    fprintf(f, "rho_bulk (sites %d..%d),%.17g,%.17g\n", lo, hi, m, e);

    fprintf(f, "# [profile]\ni,rho,error\n");
    for (int i = 1; i <= N; i++) {
        for (int b = 0; b < B; b++) x[b] = S->rho_blk[(size_t)b * N + (i - 1)] / S->blen[b];
        block_stats(x, B, &m, &e);
        fprintf(f, "%d,%.17g,%.17g\n", i, m, e);
    }

    fprintf(f, "# [P_n]\nn,P,error\n");
    for (int n = 0; n <= N; n++) {
        for (int b = 0; b < B; b++) x[b] = S->hist_blk[(size_t)b * (N + 1) + n] / S->blen[b];
        block_stats(x, B, &m, &e);
        fprintf(f, "%d,%.17g,%.17g\n", n, m, e);
    }

    if (S->cfg_blk) {
        fprintf(f, "# [config] c = sum_i tau_i 2^(i-1)\nc,P,error\n");
        for (unsigned long c = 0; c < (1UL << N); c++) {
            for (int b = 0; b < B; b++) x[b] = S->cfg_blk[((size_t)b << N) + c] / S->blen[b];
            block_stats(x, B, &m, &e);
            fprintf(f, "%lu,%.17g,%.17g\n", c, m, e);
        }
    }

    if (S->cond) {
        fprintf(f, "# [cond] rho_n(i), only n with nonzero time\nn,i,rho,error\n");
        double *A = xcalloc((size_t)B, sizeof(double)), *tn = xcalloc((size_t)B, sizeof(double));
        for (int n = 0; n <= N; n++) {
            double total = 0.0;
            for (int b = 0; b < B; b++) total += (tn[b] = S->hist_blk[(size_t)b * (N + 1) + n]);
            if (total <= 0.0) continue;
            for (int i = 1; i <= N; i++) {
                for (int b = 0; b < B; b++)
                    A[b] = S->cond_blk[((size_t)b * (N + 1) + n) * N + (i - 1)];
                ratio_stats(A, tn, B, &m, &e);
                fprintf(f, "%d,%d,%.17g,%.17g\n", n, i, m, e);
            }
        }
        free(A);
        free(tn);
    }

    fprintf(f, "# [blocks]\nb,t_start,length,J_exit,J_entry,J_hop,n_mean,rho_bulk\n");
    for (int b = 0; b < B; b++)
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", b, block_start(S, b),
                S->blen[b], J_ex[b], J_en[b], J_h[b], n_b[b], bulk[b]);

    if (S->PB > 0) {                 /* time-weighted profile of each profile block */
        fprintf(f, "# [profile_blocks] %d equal-time blocks\nk,length", S->PB);
        for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d", i);
        fprintf(f, "\n");
        for (int k = 0; k < S->PB; k++) {
            fprintf(f, "%d,%.17g", k, S->pb_len[k]);
            for (int i = 1; i <= N; i++)
                fprintf(f, ",%.12g", S->pb_blk[(size_t)k * N + (i - 1)] / S->pb_len[k]);
            fprintf(f, "\n");
        }
    }

    if (S->K > 0) {
        fprintf(f, "# [series] instantaneous n at t_k = t_warm + k T/K\nt,n\n");
        for (long k = 0; k < S->K; k++)
            fprintf(f, "%.17g,%d\n", P->t_warm + P->T * k / S->K, S->series_n[k]);
    }
    free(x); free(J_ex); free(J_en); free(J_h); free(n_b); free(bulk);
}

static void write_transient(FILE *f, const Params *P, const double *sum_tau,
                            const double *sum_n, const double *sum_n2)
{
    int N = P->N, nt = P->tr_ntimes;
    double R = (double)P->tr_runs;
    fprintf(f, "# [transient]\nt,n_mean,n_err");
    for (int i = 1; i <= N; i++) fprintf(f, ",rho_%d,err_%d", i, i);
    fprintf(f, "\n");
    for (int k = 0; k < nt; k++) {
        double t = (nt == 1) ? 0.0 : P->tr_tmax * k / (nt - 1);
        double nm = sum_n[k] / R, nvar = (sum_n2[k] / R - nm * nm) * R / (R - 1);
        fprintf(f, "%.17g,%.17g,%.17g", t, nm, sqrt(fmax(nvar, 0.0) / R));
        for (int i = 1; i <= N; i++) {
            double p = sum_tau[(size_t)k * N + (i - 1)] / R;   /* tau = 0/1: var = p(1-p) */
            fprintf(f, ",%.17g,%.17g", p, sqrt(p * (1.0 - p) / (R - 1)));
        }
        fprintf(f, "\n");
    }
}

/* ---------------------------------------------------------------- command line -------- */

static void usage(void)
{
    fprintf(stderr,
            "usage: tasep1 N alpha beta t_warm T seed [--ring M] [--blocks B]\n"
            "              [--init empty|wall] [--method bkl|naive] [--series K] [--cond]\n"
            "              [--profile-blocks K] [--transient runs t_max n_times]\n"
            "              [--out file.csv]\n");
    exit(1);
}

static Params parse_args(int argc, char **argv)
{
    Params P;
    memset(&P, 0, sizeof(P));
    if (argc < 7) usage();
    P.N = atoi(argv[1]);
    P.alpha = atof(argv[2]);
    P.beta = atof(argv[3]);
    P.t_warm = atof(argv[4]);
    P.T = atof(argv[5]);
    P.seed = strtoul(argv[6], NULL, 10);
    P.B = 20;
    P.K_series = 10000;
    for (int a = 7; a < argc; a++) {
        const char *s = argv[a];
        int more = argc - a - 1;
        if (!strcmp(s, "--ring") && more >= 1) { P.ring = 1; P.M = atoi(argv[++a]); }
        else if (!strcmp(s, "--blocks") && more >= 1) P.B = atoi(argv[++a]);
        else if (!strcmp(s, "--init") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "wall")) P.init_wall = 1;
            else if (strcmp(argv[a], "empty")) usage();
        } else if (!strcmp(s, "--method") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "naive")) P.naive = 1;
            else if (strcmp(argv[a], "bkl")) usage();
        } else if (!strcmp(s, "--series") && more >= 1) P.K_series = atol(argv[++a]);
        else if (!strcmp(s, "--cond")) P.cond = 1;
        else if (!strcmp(s, "--profile-blocks") && more >= 1) P.PB = atoi(argv[++a]);
        else if (!strcmp(s, "--transient") && more >= 3) {
            P.tr_runs = atol(argv[++a]);
            P.tr_tmax = atof(argv[++a]);
            P.tr_ntimes = atoi(argv[++a]);
        } else if (!strcmp(s, "--out") && more >= 1) P.out = argv[++a];
        else usage();
    }
    int bad = P.N < 1 || P.B < 1 || P.K_series < 0 || P.t_warm < 0.0 || P.PB < 0;
    if (P.tr_runs == 0) bad |= !(P.T > 0.0);
    else bad |= P.tr_runs < 2 || P.tr_ntimes < 1 || P.tr_tmax < 0.0;
    if (P.ring) bad |= P.N < 2 || P.M < 1 || P.M >= P.N || P.init_wall;
    else bad |= !(P.alpha > 0.0) || !(P.beta > 0.0);
    if (bad) { fprintf(stderr, "invalid parameters\n"); usage(); }
    return P;
}

int main(int argc, char **argv)
{
    Params P = parse_args(argc, argv);
    Lattice L;
    Counters C = {0, 0, 0};
    lattice_alloc(&L, P.N, P.ring);
    init_genrand(P.seed);
    clock_t c0 = clock();

    FILE *f = P.out ? fopen(P.out, "w") : stdout;
    if (f == NULL) { fprintf(stderr, "cannot open %s\n", P.out); return 2; }
    write_header(f, &P, argc, argv);

    if (P.tr_runs > 0) {
        size_t nt = (size_t)P.tr_ntimes;
        double *sum_tau = xcalloc(nt * P.N, sizeof(double));
        double *sum_n = xcalloc(nt, sizeof(double)), *sum_n2 = xcalloc(nt, sizeof(double));
        run_transient(&L, &P, &C, sum_tau, sum_n, sum_n2);
        double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
        write_transient(f, &P, sum_tau, sum_n, sum_n2);
        write_stats(f, &C, P.N, P.tr_tmax, cpu);
    } else {
        Meas S;
        meas_alloc(&S, &P);
        double t_final = run_steady(&L, &P, &S, &C);
        double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
        write_steady(f, &P, &S);
        write_stats(f, &C, P.N, t_final, cpu);
    }
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep1: %lld events, %.3g s CPU\n", C.events,
            (double)(clock() - c0) / CLOCKS_PER_SEC);
    return 0;
}
