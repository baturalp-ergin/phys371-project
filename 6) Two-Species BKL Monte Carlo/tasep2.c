/* tasep2.c - two-species TASEP (bridge model), rejection-free BKL kinetic Monte Carlo,
 * constant rates and a periodic drive of the exit rates (teaching version)
 *
 * Specification: KMC_2SPECIES.md (events, measurements, drive, interface) and
 * BKL_METHOD.md (algorithm). The model and its seven rates are defined ONCE, in
 * EXACT_2SPECIES.md Part 0; the rule letters (a)-(g) below refer to that table.
 * Version 1.1 adds the three options of DRIVEN_2SPECIES.md Part B: --strobe-times (B.1),
 * strobe-conditioned profiles with --cond (B.2) and --schedule (B.3). Without them the
 * output is bit-identical to version 1.0 (test D2).
 * Version 1.2 adds the four options of CROUND_2SPECIES.md Part B: entry rates per schedule
 * piece (B.1, 5 fields d:b1:b2:a1:a2), --snapshots K M (B.2), --phase-profile (B.3) and
 * --flux (B.4). Without them the output is bit-identical to version 1.1 (test G2).
 * Version 1.3 adds the three options of NEWIDEAS_2SPECIES.md Part 0: --telegraph (random
 * Poisson switching of the two drive states), --slow-bond (one bond at r times its rates)
 * and --second-class (one or two tagged second-class particles X1 = 3, X2 = 4). Without them
 * the output is bit-identical to version 1.2 apart from the program line (test Z1).
 * Random numbers: unmodified mt19937ar.c, linked through mt19937ar_lib.c (build.bat).
 *
 * Usage:
 *   tasep2 N alpha1 alpha2 beta1 beta2 delta t_warm T seed
 *          [--gamma1 g] [--gamma2 g] [--blocks B]
 *          [--drive beta0 dbeta tau | --schedule tau d1:b1:b2,d2:b1:b2,...]
 *          [--periods P] [--warm-periods W] [--phase-bins K] [--strobe-times t1,t2,...]
 *          [--init empty|all1|all2] [--method bkl|naive] [--series K]
 *          [--config-hist] [--cond] [--profile-blocks M] [--snapshots K M]
 *          [--phase-profile] [--flux] [--out file.csv]
 *          [--telegraph beta0 dbeta tau] [--slow-bond b r] [--second-class k x1 [x2]] [--sc-leg]
 *
 * Conventions (written into every output header):
 *   - time t in units of the inverse bulk hop rate; 1 MCS = N^2 events (article), and both
 *     the event count and the elapsed t are reported;
 *   - steady-state quantities are TIME-WEIGHTED averages over the measuring window;
 *     errors = std(block means)/sqrt(B) over B equal blocks;
 *   - with --drive, beta1(t) = beta0 - dbeta s(t), beta2(t) = beta0 + dbeta s(t),
 *     s = +1 in the first half of each period; the positional beta1, beta2, t_warm, T are
 *     not used: warm-up = W periods, measurement = P periods, every block = P/B whole periods;
 *   - --schedule generalises the drive to K pieces per period, piece k lasting d_k with exit
 *     rates (b1_k, b2_k); --drive is exactly the schedule (tau/2 : beta0-dbeta : beta0+dbeta,
 *     tau/2 : beta0+dbeta : beta0-dbeta); t = 0 at the start of the first piece;
 *   - phase-resolved averages, two estimators (KMC_2SPECIES D.1):
 *       STROBOSCOPIC: the instantaneous configuration at t_i = i tau/K (this is what the
 *                     exact Floquet P(t_i) is), used for spread and hysteresis area;
 *       BINNED:       time-weighted average over [t_i, t_{i+1}) (BKL_METHOD 6);
 *   - --schedule pieces have 3 fields d:b1:b2 (entry rates alpha1, alpha2 = the positional
 *     values) or 5 fields d:b1:b2:a1:a2 (entry rates of that piece; all pieces alike);
 *   - --strobe-times: joint histogram of the instantaneous (n1, n2) at the chosen instants
 *     t_j of every measured period (same code path as the stroboscopic points).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "mt19937ar.h"

#define PROGRAM_NAME "tasep2.c (teaching version)"
#define PROGRAM_VERSION "1.3"
#ifndef TASEP_CFLAGS
#define TASEP_CFLAGS "not recorded (build without build.bat)"
#endif
#define CFG_MAX_N 8       /* configuration histogram (3^N states) only for N <= 8      */
#define PB_HIST_MAX_N 8   /* p(n1,n2) of every profile block only for N <= 8 (test B4) */
#define TG_BINS 60        /* --telegraph: age bins of width tau/20 (plus one overflow bin) */

/* Bond states: the three bulk conditions on (tau_i, tau_i+1) are disjoint (spec B). */
enum { NONE = -1, HOP1 = 0, HOP2 = 1, SWAP = 2 };
/* Events: four boundary events, then the three bulk classes. */
enum { EV_IN1, EV_IN2, EV_OUT1, EV_OUT2, EV_HOP1, EV_HOP2, EV_SWAP };

/* ---------------------------------------------------------------- parameters ---------- */

typedef struct {
    double alpha1;   /* (a) species 1 enters at site 1, if empty                         */
    double alpha2;   /* (b) species 2 enters at site N, if empty                         */
    double beta1;    /* (c) species 1 leaves at site N                                   */
    double beta2;    /* (d) species 2 leaves at site 1                                   */
    double delta;    /* (e) 12 -> 21, opposite species swap                              */
    double gamma1;   /* (f) 10 -> 01, species 1 hops right                               */
    double gamma2;   /* (g) 02 -> 20, species 2 hops left                                */
} Rates;

typedef struct {
    int N;                /* number of sites                                          */
    Rates r;              /* the seven rates (beta1, beta2 overwritten under --drive) */
    double t_warm, T;     /* discarded warm-up time, measuring time (constant rates)  */
    unsigned long seed;   /* Mersenne Twister seed (init_genrand)                     */
    int B;                /* number of error blocks                                   */
    int init;             /* initial configuration: 0 empty, 1 all species 1, 2 all 2  */
    int naive;            /* 0: BKL; 1: rejection-based uniformization (BKL_METHOD 9) */
    long K_series;        /* points of the n1(t), n2(t) series                        */
    int cfg_hist;         /* time in each of the 3^N configurations (N <= 8)          */
    int cond;             /* conditioned profiles rho_{n1}(i), restricted to n1 > n2  */
    int PB;               /* number of profile blocks written for the T^2 tests       */
    int drive;            /* periodic drive of the exit rates (--drive or --schedule)  */
    int schedule;         /* 1: given as --schedule; 0: --drive square wave           */
    double beta0, dbeta;  /* --drive: mean exit rate and amplitude ([YY] Eq. 1)       */
    double tau;           /* drive period                                             */
    int n_pieces;         /* pieces of the schedule per period (square wave: 2)       */
    double *piece_d;      /* duration d_k of piece k                                  */
    double *piece_b1, *piece_b2;  /* exit rates beta1, beta2 during piece k           */
    double *piece_off;    /* start of piece k within the period, d_0 + ... + d_{k-1}  */
    int equal_pieces;     /* all d_k equal (the square wave): piece g starts at g d_0 */
    int has_alpha;        /* schedule pieces carry entry rates (5 fields, CROUND B.1)  */
    double *piece_a1, *piece_a2;  /* entry rates alpha1, alpha2 during piece k (has_alpha) */
    long snap_K, snap_M;  /* --snapshots K M (K = 0: off); drive: M periods, 0 = all    */
    int phase_profile;    /* --phase-profile: rho_1(i), rho_2(i) at the phase points    */
    int flux;             /* --flux: time and boundary-event counts per (n1, n2)        */
    int n_strobe;         /* --strobe-times: number of instants t_j                   */
    double *strobe_t;     /* the instants t_j within the period, 0 <= t_j < tau        */
    long periods, warm_periods;  /* measured and discarded whole periods              */
    int K_phase;          /* phase points per period (t_i = i tau/K), even            */
    int telegraph;        /* v1.3 --telegraph: Poisson switching, mean dwell tau/2    */
    int sb;               /* v1.3 --slow-bond: bond (sb, sb+1), 0 = off               */
    double sb_r;          /* its rate factor r (hop1, hop2 and swap across it)        */
    int sc_k, sc_x1, sc_x2;  /* v1.3 --second-class: number (1, 2), start sites        */
    int sc_leg;           /* v1.3 --sc-leg: X1 only during piece 0 of every period      */
    const char *out;      /* output file (NULL = stdout)                              */
} Params;

/* ---------------------------------------------------------------- lattice ------------- */

typedef struct {
    int N;
    int *tau;             /* occupation tau[1..N]: 0 empty, 1 species 1, 2 species 2   */
    int *kind;            /* kind[b] = NONE, HOP1, HOP2 or SWAP for bond b = (b, b+1) */
    int *pos;             /* pos[b] = index of bond b in list[kind[b]]                */
    int *list[3];         /* bonds of each class                                      */
    int cnt[3];           /* class sizes                                              */
    int n1, n2;           /* particle numbers                                         */
    unsigned long cfg;    /* configuration index c = sum_i tau_i 3^(i-1), N <= 8      */
    unsigned long *pow3;  /* pow3[i] = 3^(i-1)                                         */
    int sb;               /* v1.3 slow bond (kept out of the class lists), 0 = off     */
    double sb_r;          /* its rate factor                                          */
    int sc;               /* v1.3 second-class particles present (boundary cycling)    */
} Lattice;

static void *xcalloc(size_t count, size_t size)
{
    void *p = calloc(count ? count : 1, size);
    if (p == NULL) { fprintf(stderr, "out of memory\n"); exit(2); }
    return p;
}

/* Spec B: which (at most one) bulk event bond b allows. */
static int bond_kind(const Lattice *L, int b)
{
    int left = L->tau[b], right = L->tau[b + 1];
    if (left == 1 && right == 0) return HOP1;     /* (f) */
    if (left == 0 && right == 2) return HOP2;     /* (g) */
    if (left == 1 && right == 2) return SWAP;     /* (e) */
    /* v1.3 second-class particles X1 = 3, X2 = 4 (NEWIDEAS Part 0); every bulk event is
     * an exchange of the two sites, classified by its rate: gamma1, gamma2 or delta. */
    if ((left == 3 && right == 0) || (left == 1 && right == 3)) return HOP1;  /* X1 0, 1 X1 */
    if ((left == 0 && right == 4) || (left == 4 && right == 2)) return HOP2;  /* 0 X2, X2 2 */
    if ((left == 3 && right == 2) || (left == 1 && right == 4) || (left == 3 && right == 4))
        return SWAP;                                                         /* X1 2, 1 X2, X1 X2 */
    return NONE;
}

/* O(1) update of bond b: remove it from its old class (swap with the last element),
 * append it to its new class. */
static void update_bond(Lattice *L, int b)
{
    int old = L->kind[b], now = bond_kind(L, b);
    if (old == now) return;
    if (b == L->sb) { L->kind[b] = now; return; }  /* v1.3: slow bond has its own term */
    if (old != NONE) {
        int last = L->list[old][--L->cnt[old]];
        L->list[old][L->pos[b]] = last;
        L->pos[last] = L->pos[b];
    }
    if (now != NONE) {
        L->pos[b] = L->cnt[now];
        L->list[now][L->cnt[now]++] = b;
    }
    L->kind[b] = now;
}

/* Local update: after site i changed, only bonds (i-1, i) and (i, i+1) can change. */
static void recheck_bonds_at_site(Lattice *L, int i)
{
    if (i > 1) update_bond(L, i - 1);
    if (i < L->N) update_bond(L, i);
}

static void lattice_alloc(Lattice *L, int N)
{
    memset(L, 0, sizeof(*L));
    L->N = N;
    L->tau = xcalloc((size_t)N + 2, sizeof(int));
    L->kind = xcalloc((size_t)N + 1, sizeof(int));
    L->pos = xcalloc((size_t)N + 1, sizeof(int));
    for (int k = 0; k < 3; k++) L->list[k] = xcalloc((size_t)N, sizeof(int));
    L->pow3 = xcalloc((size_t)N + 1, sizeof(unsigned long));
    for (int i = 1; i <= N && i <= CFG_MAX_N; i++) L->pow3[i] = (i == 1) ? 1 : 3 * L->pow3[i - 1];
}

/* Initial configuration (spec C): empty, all species 1, or all species 2. */
static void lattice_reset(Lattice *L, int init)
{
    L->n1 = L->n2 = 0;
    L->cfg = 0;
    for (int i = 1; i <= L->N; i++) {
        L->tau[i] = init;
        L->n1 += (init == 1);
        L->n2 += (init == 2);
        if (L->N <= CFG_MAX_N) L->cfg += (unsigned long)init * L->pow3[i];
    }
    for (int k = 0; k < 3; k++) L->cnt[k] = 0;
    for (int b = 1; b < L->N; b++) { L->kind[b] = NONE; update_bond(L, b); }
}

/* v1.3: put the tagged second-class particles on the initial configuration (t = 0). */
static void place_second_class(Lattice *L, const Params *P);
static int find_value(const Lattice *L, int v);

/* Boundary events (spec B); for N = 1 site 1 is also site N. */
/* v1.3: a tagged particle X (3, 4) on an entry site is a hole for the entering species (bulk
 * rules 1 X1 -> X1 1, X1 2 -> 2 X1 and mirror): entry is allowed if the next site inward is
 * empty and pushes X there (NEWIDEAS Part 0), so X never blocks an entry for long. */
static int x_on(const Lattice *L, int i) { return L->sc && L->N > 1 && L->tau[i] >= 3; }
static int in1_allowed(const Lattice *L)                                   /* (a) */
{
    return L->tau[1] == 0 || (x_on(L, 1) && L->tau[2] == 0);
}
static int in2_allowed(const Lattice *L)                                   /* (b) */
{
    return L->tau[L->N] == 0 || (x_on(L, L->N) && L->tau[L->N - 1] == 0);
}
static int out1_allowed(const Lattice *L) { return L->tau[L->N] == 1; }   /* (c) */
static int out2_allowed(const Lattice *L) { return L->tau[1] == 2; }      /* (d) */

/* v1.3: rate of the slow bond (0 if off or blocked). */
static double slow_rate(const Lattice *L, const Rates *r)
{
    if (L->sb == 0 || L->kind[L->sb] == NONE) return 0.0;
    const double rate_c[3] = {r->gamma1, r->gamma2, r->delta};
    return L->sb_r * rate_c[L->kind[L->sb]];
}

/* Spec B: R = g1 n_hop1 + g2 n_hop2 + delta n_swap + boundary terms (R > 0 always). */
static double total_rate(const Lattice *L, const Rates *r)
{
    return r->gamma1 * L->cnt[HOP1] + r->gamma2 * L->cnt[HOP2] + r->delta * L->cnt[SWAP]
           + (in1_allowed(L) ? r->alpha1 : 0.0) + (in2_allowed(L) ? r->alpha2 : 0.0)
           + (out1_allowed(L) ? r->beta1 : 0.0) + (out2_allowed(L) ? r->beta2 : 0.0)
           + slow_rate(L, r);
}

/* ---------------------------------------------------------------- measurements -------- */

/* --snapshots (CROUND B.2): the full configuration at K instants. Steady mode: the series
 * grid t_k = t_warm + k T/K. Drive mode: t = j tau/K of the first M measured periods. */
typedef struct {
    int N, steady;
    long K, M;            /* instants per period (or in the window), periods (drive)  */
    long n, cap, k_next;  /* records made, capacity, next grid point (steady)         */
    double t_warm, T;     /* steady: the series-grid definition                       */
    double *t;
    int *n1, *n2;
    char *cfg;            /* cap strings of N characters '0' '1' '2'                  */
} Snap;

typedef struct {
    int N, B, on;         /* on = 1 once t >= t_warm                                  */
    int b;                /* current block                                            */
    int G;                /* (N+1)^2 cells of the p(n1, n2) grid                      */
    double t_warm, T, t_end;
    double *last;         /* lazy accumulation: time up to which site i is counted    */
    double *acc1, *acc2;  /* current block: integrals of [tau_i = 1], [tau_i = 2]     */
    double *rho1_blk, *rho2_blk;    /* B x N block integrals                          */
    double *hist_blk;     /* B x (N+1)^2: time with (n1, n2), index (N+1) n1 + n2     */
    double *cfg_blk;      /* B x 3^N time in each configuration, or NULL              */
    double *blen;         /* actual length of each block                              */
    long long *in1_blk, *in2_blk, *out1_blk, *out2_blk;   /* boundary events per block */
    long long *mid1_blk, *mid2_blk; /* crossings of the middle bond by species 1 and 2 */
    int mid_bond;         /* bond N/2 (0 if N = 1)                                    */
    int cond;             /* rho_{n1}(i) on n1 > n2 (own clock, test B16)             */
    double *cond_last, *cond_acc, *cond_blk;        /* (N+1) x N, B x (N+1) x N       */
    long K, k_next;       /* series: K points t_k = t_warm + k T / K                  */
    int *series_n1, *series_n2;
    int *series_x1, *series_x2;   /* v1.3 positions of X1, X2 (--second-class), or NULL */
    int PB, pb;           /* --profile-blocks: number of profile blocks, current one  */
    double *pb_last, *pb_acc1, *pb_acc2, *pb_blk1, *pb_blk2, *pb_len;  /* own clock   */
    double *pb_hist;      /* PB x (N+1)^2 joint histogram per profile block (N <= 8)  */
    double pb_t0;         /* start of the interval not yet added to pb_hist           */
    Snap *snap;           /* --snapshots in steady mode (grid in accumulate), or NULL */
    int flux;             /* --flux (CROUND B.4): index (N+1) n1 + n2                 */
    double *fl_time;      /* time in state (n1, n2) inside the measuring window       */
    long long *fl_cnt[4]; /* events in1, out1, in2, out2 that START from the state    */
} Meas;

static void meas_alloc(Meas *S, const Params *P, double t_warm, double T)
{
    int N = P->N, B = P->B;
    memset(S, 0, sizeof(*S));
    S->N = N;
    S->B = B;
    S->G = (N + 1) * (N + 1);
    S->t_warm = t_warm;
    S->T = T;
    S->t_end = t_warm + T;
    S->last = xcalloc((size_t)N + 1, sizeof(double));
    S->acc1 = xcalloc((size_t)N + 1, sizeof(double));
    S->acc2 = xcalloc((size_t)N + 1, sizeof(double));
    S->rho1_blk = xcalloc((size_t)B * N, sizeof(double));
    S->rho2_blk = xcalloc((size_t)B * N, sizeof(double));
    S->hist_blk = xcalloc((size_t)B * S->G, sizeof(double));
    if (P->cfg_hist) {
        size_t n_cfg = 1;
        for (int i = 0; i < N; i++) n_cfg *= 3;
        S->cfg_blk = xcalloc((size_t)B * n_cfg, sizeof(double));
    }
    S->blen = xcalloc((size_t)B, sizeof(double));
    S->in1_blk = xcalloc((size_t)B, sizeof(long long));
    S->in2_blk = xcalloc((size_t)B, sizeof(long long));
    S->out1_blk = xcalloc((size_t)B, sizeof(long long));
    S->out2_blk = xcalloc((size_t)B, sizeof(long long));
    S->mid1_blk = xcalloc((size_t)B, sizeof(long long));
    S->mid2_blk = xcalloc((size_t)B, sizeof(long long));
    S->mid_bond = N / 2;
    S->cond = P->cond;
    if (S->cond) {
        S->cond_last = xcalloc((size_t)N + 1, sizeof(double));
        S->cond_acc = xcalloc((size_t)(N + 1) * N, sizeof(double));
        S->cond_blk = xcalloc((size_t)B * (N + 1) * N, sizeof(double));
    }
    S->K = P->K_series;
    if (S->K > 0) {
        S->series_n1 = xcalloc((size_t)S->K, sizeof(int));
        S->series_n2 = xcalloc((size_t)S->K, sizeof(int));
        if (P->sc_k > 0) {                                 /* v1.3 */
            S->series_x1 = xcalloc((size_t)S->K, sizeof(int));
            S->series_x2 = xcalloc((size_t)S->K, sizeof(int));
        }
    }
    S->flux = P->flux;
    if (S->flux) {
        S->fl_time = xcalloc((size_t)S->G, sizeof(double));
        for (int k = 0; k < 4; k++) S->fl_cnt[k] = xcalloc((size_t)S->G, sizeof(long long));
    }
    S->PB = P->PB;
    if (S->PB > 0) {
        S->pb_last = xcalloc((size_t)N + 1, sizeof(double));
        S->pb_acc1 = xcalloc((size_t)N + 1, sizeof(double));
        S->pb_acc2 = xcalloc((size_t)N + 1, sizeof(double));
        S->pb_blk1 = xcalloc((size_t)S->PB * N, sizeof(double));
        S->pb_blk2 = xcalloc((size_t)S->PB * N, sizeof(double));
        S->pb_len = xcalloc((size_t)S->PB, sizeof(double));
        if (N <= PB_HIST_MAX_N) S->pb_hist = xcalloc((size_t)S->PB * S->G, sizeof(double));
    }
}

/* Start of block b, counted from t_warm; the last block ends exactly at t_end. */
static double block_start(const Meas *S, int b)
{
    return (b >= S->B) ? S->t_end : S->t_warm + S->T * b / S->B;
}

static double pblock_start(const Meas *S, int k)
{
    return (k >= S->PB) ? S->t_end : S->t_warm + S->T * k / S->PB;
}

/* Lazy per-site accumulation (BKL_METHOD 6). Densities, conditioned profiles and profile
 * blocks keep separate clocks, so that no flag can change the rounding of rho (test B16). */
static void flush_rho(Meas *S, const Lattice *L, int i, double t)
{
    double dt = t - S->last[i];
    if (L->tau[i] == 1) S->acc1[i] += dt;
    else if (L->tau[i] == 2) S->acc2[i] += dt;
    S->last[i] = t;
}

/* rho_{n1}(i): [tau_i = 1] integrated only while n1 > n2 (spec C, [YY] Fig. 2). */
static void flush_cond(Meas *S, const Lattice *L, int i, double t)
{
    if (L->n1 > L->n2 && L->tau[i] == 1)
        S->cond_acc[(size_t)L->n1 * S->N + (i - 1)] += t - S->cond_last[i];
    S->cond_last[i] = t;
}

static void flush_pb(Meas *S, const Lattice *L, int i, double t)
{
    double dt = t - S->pb_last[i];
    if (L->tau[i] == 1) S->pb_acc1[i] += dt;
    else if (L->tau[i] == 2) S->pb_acc2[i] += dt;
    S->pb_last[i] = t;
}

static void close_pblock(Meas *S, const Lattice *L, double t)
{
    for (int i = 1; i <= S->N; i++) {
        flush_pb(S, L, i, t);
        S->pb_blk1[(size_t)S->pb * S->N + (i - 1)] = S->pb_acc1[i];
        S->pb_blk2[(size_t)S->pb * S->N + (i - 1)] = S->pb_acc2[i];
        S->pb_acc1[i] = S->pb_acc2[i] = 0.0;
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
        S->rho1_blk[(size_t)b * N + (i - 1)] = S->acc1[i];
        S->rho2_blk[(size_t)b * N + (i - 1)] = S->acc2[i];
        S->acc1[i] = S->acc2[i] = 0.0;
    }
    if (S->cond) {
        memcpy(S->cond_blk + (size_t)b * (N + 1) * N, S->cond_acc,
               sizeof(double) * (size_t)(N + 1) * N);
        memset(S->cond_acc, 0, sizeof(double) * (size_t)(N + 1) * N);
    }
    S->blen[b] = t - block_start(S, b);
    S->b++;
}

static void snap_alloc(Snap *Sn, const Params *P, int steady)
{
    memset(Sn, 0, sizeof(*Sn));
    Sn->N = P->N;
    Sn->steady = steady;
    Sn->K = P->snap_K;
    Sn->M = steady ? 1 : (P->snap_M > 0 ? P->snap_M : P->periods);
    Sn->cap = Sn->K * Sn->M;
    Sn->t_warm = P->t_warm;
    Sn->T = steady ? P->T : P->tau;   /* drive: T holds the period tau */
    Sn->t = xcalloc((size_t)Sn->cap, sizeof(double));
    Sn->n1 = xcalloc((size_t)Sn->cap, sizeof(int));
    Sn->n2 = xcalloc((size_t)Sn->cap, sizeof(int));
    Sn->cfg = xcalloc((size_t)Sn->cap * P->N, sizeof(char));
}

/* One snapshot at time t: n1, n2 and the string tau_1 ... tau_N of the lattice L. */
static void snap_record(Snap *Sn, const Lattice *L, double t)
{
    if (Sn->n >= Sn->cap) return;
    Sn->t[Sn->n] = t;
    Sn->n1[Sn->n] = L->n1;
    Sn->n2[Sn->n] = L->n2;
    for (int i = 1; i <= Sn->N; i++) Sn->cfg[(size_t)Sn->n * Sn->N + (i - 1)] = (char)('0' + L->tau[i]);
    Sn->n++;
}

/* Add an interval of length dt with the current (n1, n2) to the histogram of block b. */
static void add_hist(Meas *S, const Lattice *L, int b, double dt)
{
    S->hist_blk[(size_t)b * S->G + (size_t)(S->N + 1) * L->n1 + L->n2] += dt;
}

/* Time-weighted accumulation of the configuration that holds on [t0, t1) (BKL_METHOD 6):
 * starts the measurement at t_warm, splits the interval at block boundaries, records the
 * series at its grid points. Called with t1 <= t_end. */
static void accumulate(Meas *S, const Lattice *L, double t0, double t1, size_t n_cfg)
{
    if (t1 <= S->t_warm) return;                       /* still in the warm-up */
    if (!S->on) {                                      /* measurement starts at t_warm */
        S->on = 1;
        t0 = S->t_warm;
        S->pb_t0 = t0;
        for (int i = 1; i <= S->N; i++) {
            S->last[i] = t0;
            if (S->cond) S->cond_last[i] = t0;
            if (S->PB) S->pb_last[i] = t0;
        }
    }
    if (S->flux)                                       /* B.4: time in state (n1, n2) */
        S->fl_time[(size_t)(S->N + 1) * L->n1 + L->n2] += t1 - t0;
    if (S->PB) {                                       /* profile blocks: own splitting */
        double a = S->pb_t0;
        while (S->pb < S->PB - 1 && t1 >= pblock_start(S, S->pb + 1)) {
            double tb = pblock_start(S, S->pb + 1);
            if (S->pb_hist)
                S->pb_hist[(size_t)S->pb * S->G + (size_t)(S->N + 1) * L->n1 + L->n2] += tb - a;
            close_pblock(S, L, tb);
            a = tb;
        }
        if (S->pb_hist)
            S->pb_hist[(size_t)S->pb * S->G + (size_t)(S->N + 1) * L->n1 + L->n2] += t1 - a;
        S->pb_t0 = t1;
    }
    while (S->K > 0 && S->k_next < S->K
           && S->t_warm + S->T * S->k_next / S->K < t1) {  /* series point in [t0, t1) */
        if (S->series_x1) {
            S->series_x1[S->k_next] = find_value(L, 3);
            S->series_x2[S->k_next] = find_value(L, 4);
        }
        S->series_n1[S->k_next] = L->n1;
        S->series_n2[S->k_next++] = L->n2;
    }
    if (S->snap)                                       /* B.2, same condition as the series */
        while (S->snap->k_next < S->snap->K
               && S->t_warm + S->T * S->snap->k_next / S->snap->K < t1) {
            snap_record(S->snap, L, S->t_warm + S->T * S->snap->k_next / S->snap->K);
            S->snap->k_next++;
        }
    while (S->b < S->B - 1 && t1 >= block_start(S, S->b + 1)) {   /* crosses a boundary */
        double tb = block_start(S, S->b + 1);
        add_hist(S, L, S->b, tb - t0);
        if (S->cfg_blk) S->cfg_blk[(size_t)S->b * n_cfg + L->cfg] += tb - t0;
        close_block(S, L, tb);
        t0 = tb;
    }
    add_hist(S, L, S->b, t1 - t0);
    if (S->cfg_blk) S->cfg_blk[(size_t)S->b * n_cfg + L->cfg] += t1 - t0;
}

/* Hooks called just BEFORE the lattice changes at time t. */
static void before_site_change(Meas *S, const Lattice *L, int i, double t)
{
    if (S->on) {
        flush_rho(S, L, i, t);
        if (S->cond) flush_cond(S, L, i, t);
        if (S->PB) flush_pb(S, L, i, t);
    }
}

static void before_n_change(Meas *S, const Lattice *L, double t)
{
    if (S->on && S->cond)       /* rho_{n1}(i) switches to a new (n1, n2): flush all */
        for (int i = 1; i <= S->N; i++) flush_cond(S, L, i, t);
}

/* ---------------------------------------------------------------- phase-resolved ------ */

/* --strobe-times (DRIVEN_2SPECIES B.1, B.2): at each instant t_j of every measured period,
 * the instantaneous (n1, n2) and, with --cond, the profile [tau_i = 1] when n1 > n2.
 * Blocks = the B blocks of whole periods; per cell only the count of the current block and
 * the sums over closed blocks of the count and its square are kept (memory independent of B). */
typedef struct {
    int J, N, G, cond;    /* strobe times, sites, (N+1)^2 cells, conditioned profiles  */
    const double *t;      /* the instants t_j                                         */
    int blk;              /* block now being filled                                   */
    double *cur, *sum, *sum2;    /* J x G: count of (n1, n2) at t_j in the current block;
                                    sums over closed blocks of the count and count^2  */
    double *ccur, *csum, *csum2; /* J x (N+1): samples with n1 > n2, same three sums   */
    double *acur, *asum, *asum2, *across;  /* J x (N+1) x N: among those samples, how many
                                    have tau_i = 1 (A); sums of A, A^2, A x samples    */
} Strobe;

static void strobe_alloc(Strobe *St, const Params *P)
{
    memset(St, 0, sizeof(*St));
    St->J = P->n_strobe;
    St->N = P->N;
    St->G = (P->N + 1) * (P->N + 1);
    St->cond = P->cond;
    St->t = P->strobe_t;
    size_t n = (size_t)St->J * St->G;
    St->cur = xcalloc(n, sizeof(double));
    St->sum = xcalloc(n, sizeof(double));
    St->sum2 = xcalloc(n, sizeof(double));
    if (St->cond) {
        size_t rows = (size_t)St->J * (P->N + 1), cells = rows * P->N;
        St->ccur = xcalloc(rows, sizeof(double));
        St->csum = xcalloc(rows, sizeof(double));
        St->csum2 = xcalloc(rows, sizeof(double));
        St->acur = xcalloc(cells, sizeof(double));
        St->asum = xcalloc(cells, sizeof(double));
        St->asum2 = xcalloc(cells, sizeof(double));
        St->across = xcalloc(cells, sizeof(double));
    }
}

/* End of a block: add its counts to the sums over blocks and start the next block. */
static void strobe_close_block(Strobe *St)
{
    size_t n = (size_t)St->J * St->G;
    for (size_t c = 0; c < n; c++) {
        St->sum[c] += St->cur[c];
        St->sum2[c] += St->cur[c] * St->cur[c];
        St->cur[c] = 0.0;
    }
    if (St->cond) {
        size_t rows = (size_t)St->J * (St->N + 1);
        for (size_t q = 0; q < rows; q++) {
            double c = St->ccur[q];
            for (int i = 0; i < St->N; i++) {
                size_t a = q * St->N + i;
                St->asum[a] += St->acur[a];
                St->asum2[a] += St->acur[a] * St->acur[a];
                St->across[a] += St->acur[a] * c;
                St->acur[a] = 0.0;
            }
            St->csum[q] += c;
            St->csum2[q] += c * c;
            St->ccur[q] = 0.0;
        }
    }
    St->blk++;
}

/* One sample at strobe time t_j, in block blk: the instantaneous configuration of L. */
static void strobe_record(Strobe *St, const Lattice *L, int j, int blk)
{
    while (St->blk < blk) strobe_close_block(St);
    St->cur[(size_t)j * St->G + (size_t)(St->N + 1) * L->n1 + L->n2] += 1.0;
    if (St->cond && L->n1 > L->n2) {                  /* B.2: one leg, n1 > n2 */
        size_t q = (size_t)j * (St->N + 1) + L->n1;
        St->ccur[q] += 1.0;
        for (int i = 1; i <= St->N; i++)
            if (L->tau[i] == 1) St->acur[q * St->N + (i - 1)] += 1.0;
    }
}

/* Under a drive: per block of whole periods, sums of n1, n2, n1^2, n2^2 at the K_phase
 * stroboscopic points, and their time integrals over the K_phase bins. The period is cut
 * into the pieces of the schedule; inside piece k all times u are measured from its start. */
typedef struct {
    int K, B;             /* phase points per period, blocks                          */
    long W, P, per_blk;   /* warm-up periods, measured periods, periods per block     */
    double w;             /* bin width tau/K                                          */
    int n_pieces;         /* pieces of the schedule per period                        */
    const double *d;      /* their durations                                          */
    int *first_pt;        /* phase index of the first point t_i in piece k (K at the end) */
    double *shift;        /* time u of that point in piece k; 0 if the piece starts on the
                             phase grid (both halves of the square wave)              */
    int *bin_lo, *bin_hi; /* first and last phase bin that overlap piece k            */
    int *n_inst;          /* instants in piece k: its phase points and strobe times   */
    double **inst_u;      /* their times u, ascending                                 */
    int **inst_id;        /* id >= 0: phase point i = id; id < 0: strobe time j = -1-id */
    int next;             /* next instant of the current piece                        */
    double *st;           /* B x K x 4 stroboscopic sums (n1, n2, n1^2, n2^2)         */
    double *bn;           /* B x K x 4 binned time integrals                          */
    double *bt;           /* B x K time in each bin                                   */
    Strobe *S;            /* --strobe-times, or NULL                                  */
    int N;                /* sites                                                    */
    double *pp1, *pp2;    /* --phase-profile: B x K x N counts of [tau_i = 1], [tau_i = 2]
                             at the stroboscopic points (NULL if off)                  */
    Snap *snap;           /* --snapshots in drive mode, or NULL                       */
    double *snap_t;       /* the snapshot instants j tau/K within the period          */
} Phase;

/* Instant ids: id >= 0 phase point i; SNAP_ID0 < id < 0 strobe time j = -1 - id;
 * id <= SNAP_ID0 snapshot j = SNAP_ID0 - id. */
#define SNAP_ID0 (-1000000000)

static void phase_alloc(Phase *F, const Params *P, Strobe *St)
{
    memset(F, 0, sizeof(*F));
    F->K = P->K_phase;
    F->B = P->B;
    F->W = P->warm_periods;
    F->P = P->periods;
    F->per_blk = P->periods / P->B;
    F->w = P->tau / P->K_phase;
    F->st = xcalloc((size_t)F->B * F->K * 4, sizeof(double));
    F->bn = xcalloc((size_t)F->B * F->K * 4, sizeof(double));
    F->bt = xcalloc((size_t)F->B * F->K, sizeof(double));
    F->S = St;

    int np = F->n_pieces = P->n_pieces;
    F->d = P->piece_d;
    F->first_pt = xcalloc((size_t)np + 1, sizeof(int));
    F->shift = xcalloc((size_t)np, sizeof(double));
    F->bin_lo = xcalloc((size_t)np, sizeof(int));
    F->bin_hi = xcalloc((size_t)np, sizeof(int));
    F->n_inst = xcalloc((size_t)np, sizeof(int));
    F->inst_u = xcalloc((size_t)np, sizeof(double *));
    F->inst_id = xcalloc((size_t)np, sizeof(int *));
    /* First phase point of piece k: i0 = ceil(off_k / w). A piece start that lies on the
     * grid to 1e-9 is snapped onto it (shift 0), so the square wave keeps the arithmetic of
     * version 1.0 exactly: u_i = (i - i0) w, bin edges (m + 1) w (test D2). */
    for (int k = 0; k < np; k++) {
        double q = P->piece_off[k] / F->w, n = floor(q + 0.5);
        if (fabs(q - n) <= 1e-9 * fmax(1.0, q)) {
            F->first_pt[k] = (int)n;
            F->shift[k] = 0.0;
        } else {
            F->first_pt[k] = (int)ceil(q);
            F->shift[k] = F->first_pt[k] * F->w - P->piece_off[k];
        }
        if (F->first_pt[k] > F->K) F->first_pt[k] = F->K;
    }
    F->first_pt[np] = F->K;
    for (int k = 0; k < np; k++) {
        int i0 = F->first_pt[k], i1 = F->first_pt[k + 1], n_pts = i1 - i0, n = 0;
        F->bin_lo[k] = (F->shift[k] > 0.0) ? i0 - 1 : i0;      /* partial bin before i0 */
        F->bin_hi[k] = (i1 - 1 > F->bin_lo[k]) ? i1 - 1 : F->bin_lo[k];
        int n_st = 0;
        for (int j = 0; j < P->n_strobe; j++) {
            double t = P->strobe_t[j];
            n_st += (t >= P->piece_off[k] && (k == np - 1 || t < P->piece_off[k + 1]));
        }
        for (long j = 0; j < P->snap_K; j++) {
            double t = (double)j * P->tau / (double)P->snap_K;
            n_st += (t >= P->piece_off[k] && (k == np - 1 || t < P->piece_off[k + 1]));
        }
        F->inst_u[k] = xcalloc((size_t)n_pts + n_st, sizeof(double));
        F->inst_id[k] = xcalloc((size_t)n_pts + n_st, sizeof(int));
        for (int m = 0; m < n_pts; m++, n++) {                 /* phase points i0 + m */
            F->inst_u[k][n] = m * F->w + F->shift[k];
            F->inst_id[k][n] = i0 + m;
        }
        for (int j = 0; j < P->n_strobe; j++) {               /* strobe times in piece k */
            double t = P->strobe_t[j];
            if (!(t >= P->piece_off[k] && (k == np - 1 || t < P->piece_off[k + 1]))) continue;
            double u = t - P->piece_off[k];
            if (!(u < F->d[k])) { fprintf(stderr, "strobe time %g outside the schedule\n", t); exit(1); }
            int a = n++;                                       /* insertion sort by u */
            while (a > 0 && F->inst_u[k][a - 1] > u) {
                F->inst_u[k][a] = F->inst_u[k][a - 1];
                F->inst_id[k][a] = F->inst_id[k][a - 1];
                a--;
            }
            F->inst_u[k][a] = u;
            F->inst_id[k][a] = -1 - j;
        }
        for (long j = 0; j < P->snap_K; j++) {                /* snapshot instants, B.2 */
            double t = (double)j * P->tau / (double)P->snap_K;
            if (!(t >= P->piece_off[k] && (k == np - 1 || t < P->piece_off[k + 1]))) continue;
            double u = t - P->piece_off[k];
            int a = n++;
            while (a > 0 && F->inst_u[k][a - 1] > u) {
                F->inst_u[k][a] = F->inst_u[k][a - 1];
                F->inst_id[k][a] = F->inst_id[k][a - 1];
                a--;
            }
            F->inst_u[k][a] = u;
            F->inst_id[k][a] = SNAP_ID0 - (int)j;
        }
        F->n_inst[k] = n;
    }
}

static void add4(double *s, int n1, int n2, double weight)
{
    s[0] += weight * n1;
    s[1] += weight * n2;
    s[2] += weight * n1 * n1;
    s[3] += weight * n2 * n2;
}

/* The configuration of L holds on [ua, ub) of piece number g (counted from the start of the
 * run; ua, ub measured from the start of that piece). */
static void phase_accumulate(Phase *F, const Lattice *L, long long g, double ua, double ub)
{
    long per = (long)(g / F->n_pieces);
    if (per < F->W) return;                                   /* warm-up periods */
    int k = (int)(g % F->n_pieces), blk = (int)((per - F->W) / F->per_blk);
    size_t base = (size_t)blk * F->K;
    /* stroboscopic points and strobe times: the instantaneous configuration at every
     * instant u in [ua, ub) (one code path for both, DRIVEN_2SPECIES B.1) */
    while (F->next < F->n_inst[k] && F->inst_u[k][F->next] < ub) {
        int id = F->inst_id[k][F->next++];
        if (id >= 0) {
            add4(F->st + 4 * (base + id), L->n1, L->n2, 1.0);
            if (F->pp1)                                       /* B.3: profiles at the same instant */
                for (int i = 1; i <= F->N; i++) {
                    size_t c = (base + id) * F->N + (i - 1);
                    if (L->tau[i] == 1) F->pp1[c] += 1.0;
                    else if (L->tau[i] == 2) F->pp2[c] += 1.0;
                }
        } else if (id > SNAP_ID0) {
            strobe_record(F->S, L, -1 - id, blk);
        } else if (per - F->W < F->snap->M) {                 /* B.2: first M measured periods */
            long j = SNAP_ID0 - id;
            snap_record(F->snap, L, (double)per * F->snap->T + (double)j * F->snap->T / (double)F->snap->K);
        }
    }
    /* binned: split [ua, ub) at the bin edges (m + 1) tau/K + shift, bin index i0 + m */
    int i0 = F->first_pt[k], m_lo = F->bin_lo[k] - i0, m_hi = F->bin_hi[k] - i0;
    int m = (int)floor((ua - F->shift[k]) / F->w);
    if (m > m_hi) m = m_hi;
    if (m < m_lo) m = m_lo;
    while (ua < ub) {
        double edge = (m == m_hi) ? ub : fmin(ub, (m + 1) * F->w + F->shift[k]);
        add4(F->bn + 4 * (base + i0 + m), L->n1, L->n2, edge - ua);
        F->bt[base + i0 + m] += edge - ua;
        ua = edge;
        m++;
    }
}

/* End of the run: close the strobe blocks that are still open. */
static void phase_finish(Phase *F)
{
    if (F->S)
        while (F->S->blk < F->B) strobe_close_block(F->S);
}

/* ---------------------------------------------------------------- events -------------- */

typedef struct {
    long long events, attempts, rejected;   /* applied events, naive attempts/rejections */
    long long switches;                     /* drive: rate switches                      */
} Counters;

/* Set site i to value v, keeping n1, n2 and the configuration index c up to date. */
static void set_site(Lattice *L, int i, int v)
{
    int old = L->tau[i];
    L->n1 += (v == 1) - (old == 1);
    L->n2 += (v == 2) - (old == 2);
    if (L->N <= CFG_MAX_N) L->cfg += ((long)v - old) * (long)L->pow3[i];
    L->tau[i] = v;
}

/* Boundary event at site i (1 or N) setting it to v; counted in *counter. */
static void apply_boundary(Lattice *L, Meas *S, int i, int v, long long *counter, double t)
{
    if (v != 0 && L->tau[i] >= 3) {                  /* v1.3: entry pushes X inward */
        int j = (i == 1) ? 2 : L->N - 1;
        before_site_change(S, L, j, t);
        set_site(L, j, L->tau[i]);
        recheck_bonds_at_site(L, j);
    }
    before_n_change(S, L, t);
    before_site_change(S, L, i, t);
    set_site(L, i, v);
    recheck_bonds_at_site(L, i);
    if (S->on) counter[S->b]++;
}

/* Bulk event on bond b = (b, b+1): (1,0)->(0,1), (0,2)->(2,0) or (1,2)->(2,1).
 * Only bonds b-1, b, b+1 can change. n1, n2 are unchanged. */
static void apply_bulk(Lattice *L, Meas *S, int b, int kind, double t)
{
    (void)kind;                     /* v1.3: every bulk event exchanges the two sites */
    int left = L->tau[b], right = L->tau[b + 1];
    before_site_change(S, L, b, t);
    before_site_change(S, L, b + 1, t);
    set_site(L, b, right);
    set_site(L, b + 1, left);
    recheck_bonds_at_site(L, b);
    recheck_bonds_at_site(L, b + 1);
    if (S->on && b == S->mid_bond) {
        if (left == 1) S->mid1_blk[S->b]++;      /* species 1 crosses: hop1 or swap */
        if (right == 2) S->mid2_blk[S->b]++;     /* species 2 crosses: hop2 or swap */
    }
}

static void apply_event(Lattice *L, Meas *S, int ev, int bond, double t)
{
    /* B.4: boundary events are counted by the state they START from (before the change) */
    if (S->flux && S->on && ev <= EV_OUT2) {
        static const int slot[4] = {0, 2, 1, 3};          /* EV_IN1, EV_IN2, EV_OUT1, EV_OUT2 */
        S->fl_cnt[slot[ev]][(size_t)(S->N + 1) * L->n1 + L->n2]++;
    }
    switch (ev) {
    case EV_IN1: apply_boundary(L, S, 1, 1, S->in1_blk, t); break;       /* (a) */
    case EV_IN2: apply_boundary(L, S, L->N, 2, S->in2_blk, t); break;    /* (b) */
    case EV_OUT1: apply_boundary(L, S, L->N, 0, S->out1_blk, t); break;  /* (c) */
    case EV_OUT2: apply_boundary(L, S, 1, 0, S->out2_blk, t); break;     /* (d) */
    default: apply_bulk(L, S, bond, ev - EV_HOP1, t);                    /* (f) (g) (e) */
    }
}

/* BKL selection (spec B): x = u R; walk the four boundary events, then the three classes;
 * inside a class take list[(int)(x/rate)], uniform over the class. Round-off guards: the
 * index is capped at the class size, and if x runs past the end the last available event
 * is taken. Classes are kept separate even when all rates are 1 (tests B6-B8). */
static int choose_bkl_event(const Lattice *L, const Rates *r, double u, int *bond)
{
    double x = u * total_rate(L, r);
    const int allowed[4] = {in1_allowed(L), in2_allowed(L), out1_allowed(L), out2_allowed(L)};
    const double rate_b[4] = {r->alpha1, r->alpha2, r->beta1, r->beta2};
    const double rate_c[3] = {r->gamma1, r->gamma2, r->delta};
    int last = -1, last_bond = 0;
    for (int e = 0; e < 4; e++) {                    /* boundary events (a)-(d) */
        if (!allowed[e] || rate_b[e] <= 0.0) continue;
        if (x < rate_b[e]) return e;
        x -= rate_b[e];
        last = e;
    }
    for (int k = 0; k < 3; k++) {                    /* classes hop1, hop2, swap */
        if (L->cnt[k] == 0 || rate_c[k] <= 0.0) continue;
        double block = rate_c[k] * L->cnt[k];
        if (x < block) {
            int m = (int)(x / rate_c[k]);
            if (m >= L->cnt[k]) m = L->cnt[k] - 1;
            *bond = L->list[k][m];
            return EV_HOP1 + k;
        }
        x -= block;
        last = EV_HOP1 + k;
        last_bond = L->list[k][L->cnt[k] - 1];
    }
    if (L->sb && L->kind[L->sb] != NONE) {            /* v1.3: the slow bond, last */
        *bond = L->sb;
        return EV_HOP1 + L->kind[L->sb];
    }
    *bond = last_bond;
    return last;
}

/* Uniformization (BKL_METHOD 9): K = N + 3 candidates (4 boundary events, bonds 1..N-1),
 * each at the constant rate r_max = max of the seven current rates. */
static double naive_rmax(const Rates *r)
{
    double v[7] = {r->alpha1, r->alpha2, r->beta1, r->beta2, r->delta, r->gamma1, r->gamma2};
    double m = 0.0;
    for (int k = 0; k < 7; k++) m = fmax(m, v[k]);
    return m;
}

static double step_rate(const Lattice *L, const Params *P, const Rates *r)
{
    return P->naive ? (L->N + 3) * naive_rmax(r) : total_rate(L, r);
}

/* Waiting time dt = -ln(u1)/R with u1 = 1 - genrand_res53() in (0,1] (BKL_METHOD 2, 8). */
static double draw_waiting_time(const Lattice *L, const Params *P, const Rates *r)
{
    double u = genrand_res53(), R = step_rate(L, P, r);
    if (R <= 0.0) return INFINITY;      /* closed bridge (alpha = 0 pieces, B.1): no event */
    return -log(1.0 - u) / R;
}

/* Choose and apply one event at time t (after the waiting time has been drawn). */
static void perform_event(Lattice *L, const Params *P, const Rates *r, Meas *S, Counters *C,
                          double t)
{
    int bond = 0, ev;
    double u2 = genrand_res53();                             /* u2 in [0,1) */
    if (!P->naive) {
        ev = choose_bkl_event(L, r, u2, &bond);
    } else {
        int K = L->N + 3;
        int e = (int)(u2 * K);                               /* uniform candidate */
        if (e >= K) e = K - 1;
        double r_e;                                          /* its rate, 0 if blocked */
        if (e < 4) {
            const int ok[4] = {in1_allowed(L), in2_allowed(L), out1_allowed(L), out2_allowed(L)};
            const double rate[4] = {r->alpha1, r->alpha2, r->beta1, r->beta2};
            ev = e;
            r_e = ok[e] ? rate[e] : 0.0;
        } else {
            const double rate_c[3] = {r->gamma1, r->gamma2, r->delta};
            bond = e - 3;                                    /* bonds 1..N-1 */
            int k = bond_kind(L, bond);
            ev = (k == NONE) ? -1 : EV_HOP1 + k;
            r_e = (k == NONE) ? 0.0 : rate_c[k];
            if (bond == L->sb) r_e *= L->sb_r;               /* v1.3 slow bond (r <= 1) */
        }
        double u3 = genrand_res53();                         /* accept with r_e / r_max */
        C->attempts++;
        if (!(u3 * naive_rmax(r) < r_e)) { C->rejected++; return; }
    }
    apply_event(L, S, ev, bond, t);
    C->events++;
}

/* ---------------------------------------------------------------- runs ---------------- */

static size_t n_configs(int N)
{
    size_t n = 1;
    for (int i = 0; i < N && N <= CFG_MAX_N; i++) n *= 3;
    return n;
}

/* Flush everything at the end of the measuring window t_end. */
static void finish(Meas *S, const Lattice *L)
{
    close_block(S, L, S->t_end);
    if (S->PB) close_pblock(S, L, S->t_end);
}

static void place_second_class(Lattice *L, const Params *P)
{
    if (P->sc_k >= 1) { set_site(L, P->sc_x1, 3); recheck_bonds_at_site(L, P->sc_x1); }
    if (P->sc_k == 2) { set_site(L, P->sc_x2, 4); recheck_bonds_at_site(L, P->sc_x2); }
}

/* v1.3: position of the tagged particle with value v (0 if absent). */
static int find_value(const Lattice *L, int v)
{
    for (int i = 1; i <= L->N; i++) if (L->tau[i] == v) return i;
    return 0;
}

/* Constant rates, BKL_METHOD 3: draw dt, accumulate the current configuration over
 * [t, t+dt), advance t, apply one event. The step that would pass t_end applies no event
 * (memoryless waiting time). */
static double run_steady(Lattice *L, const Params *P, Meas *S, Counters *C)
{
    double t = 0.0;
    size_t nc = n_configs(P->N);
    lattice_reset(L, P->init);
    place_second_class(L, P);
    for (;;) {
        double t_next = t + draw_waiting_time(L, P, &P->r);
        if (t_next >= S->t_end) {
            accumulate(S, L, t, S->t_end, nc);
            finish(S, L);
            return S->t_end;
        }
        accumulate(S, L, t, t_next, nc);
        t = t_next;
        perform_event(L, P, &P->r, S, C, t);
    }
}

/* v1.3 --telegraph (NEWIDEAS A.1): two drive states, state 0: beta1 = beta0 - dbeta,
 * beta2 = beta0 + dbeta (s = +1, as the first half-period of --drive); state 1 the reverse.
 * Dwell times are exponential with mean tau/2, drawn from the same MT stream at each switch;
 * the switch-time rule of run_drive (no event at a switch, fresh dt) keeps BKL exact. */
typedef struct {
    double tau, t_warm;
    int state;                    /* current drive state                              */
    double t_start;               /* start of the current dwell                       */
    double i1, i2;                /* integrals of n1, n2 over the current dwell        */
    double bin_t[2][TG_BINS + 1], bin_n1[2][TG_BINS + 1], bin_n2[2][TG_BINS + 1];
    long n, cap;                  /* completed dwells stored                          */
    double *d_t0, *d_len, *d_i1, *d_i2;
    int *d_state, *d_n1, *d_n2;
} Tele;

static void tele_alloc(Tele *Tg, const Params *P)
{
    memset(Tg, 0, sizeof(*Tg));
    Tg->tau = P->tau;
    Tg->t_warm = P->t_warm;
    Tg->cap = 1024;
    Tg->d_t0 = xcalloc((size_t)Tg->cap, sizeof(double));
    Tg->d_len = xcalloc((size_t)Tg->cap, sizeof(double));
    Tg->d_i1 = xcalloc((size_t)Tg->cap, sizeof(double));
    Tg->d_i2 = xcalloc((size_t)Tg->cap, sizeof(double));
    Tg->d_state = xcalloc((size_t)Tg->cap, sizeof(int));
    Tg->d_n1 = xcalloc((size_t)Tg->cap, sizeof(int));
    Tg->d_n2 = xcalloc((size_t)Tg->cap, sizeof(int));
}

static void tele_rates(Rates *r, const Params *P, int state)
{
    double s = state == 0 ? 1.0 : -1.0;
    r->beta1 = P->beta0 - P->dbeta * s;
    r->beta2 = P->beta0 + P->dbeta * s;
}

/* Dwell time -(tau/2) ln(1 - u), u = genrand_res53() in [0, 1). */
static double tele_dwell(const Params *P)
{
    return -0.5 * P->tau * log(1.0 - genrand_res53());
}

/* Configuration constant on [t0, t1): dwell integrals and the age-binned averages
 * (bin j = ages [j, j+1) tau/20, bin TG_BINS = overflow), measured only after t_warm. */
static void tele_accumulate(Tele *Tg, const Lattice *L, double t0, double t1)
{
    Tg->i1 += L->n1 * (t1 - t0);
    Tg->i2 += L->n2 * (t1 - t0);
    if (t1 <= Tg->t_warm) return;
    if (t0 < Tg->t_warm) t0 = Tg->t_warm;
    double w = Tg->tau / 20.0, a = t0 - Tg->t_start, a_end = t1 - Tg->t_start;
    while (a < a_end) {
        int j = (int)(a / w);
        double b_end;
        if (j >= TG_BINS) { j = TG_BINS; b_end = a_end; }
        else b_end = fmin((j + 1) * w, a_end);
        if (b_end <= a) b_end = fmin(a_end, nextafter(a, INFINITY)); /* round-off guard */
        Tg->bin_t[Tg->state][j] += b_end - a;
        Tg->bin_n1[Tg->state][j] += L->n1 * (b_end - a);
        Tg->bin_n2[Tg->state][j] += L->n2 * (b_end - a);
        a = b_end;
    }
}

static void tele_close_dwell(Tele *Tg, const Lattice *L, double t)
{
    if (t > Tg->t_warm) {
        if (Tg->n == Tg->cap) {
            Tg->cap *= 2;
            size_t c = (size_t)Tg->cap;
            Tg->d_t0 = realloc(Tg->d_t0, c * sizeof(double));
            Tg->d_len = realloc(Tg->d_len, c * sizeof(double));
            Tg->d_i1 = realloc(Tg->d_i1, c * sizeof(double));
            Tg->d_i2 = realloc(Tg->d_i2, c * sizeof(double));
            Tg->d_state = realloc(Tg->d_state, c * sizeof(int));
            Tg->d_n1 = realloc(Tg->d_n1, c * sizeof(int));
            Tg->d_n2 = realloc(Tg->d_n2, c * sizeof(int));
            if (!Tg->d_t0 || !Tg->d_len || !Tg->d_i1 || !Tg->d_i2 || !Tg->d_state || !Tg->d_n1
                || !Tg->d_n2) { fprintf(stderr, "out of memory\n"); exit(2); }
        }
        long k = Tg->n++;
        Tg->d_t0[k] = Tg->t_start;
        Tg->d_len[k] = t - Tg->t_start;
        Tg->d_i1[k] = Tg->i1;
        Tg->d_i2[k] = Tg->i2;
        Tg->d_state[k] = Tg->state;
        Tg->d_n1[k] = L->n1;
        Tg->d_n2[k] = L->n2;
    }
    Tg->state ^= 1;
    Tg->t_start = t;
    Tg->i1 = Tg->i2 = 0.0;
}

static double run_telegraph(Lattice *L, const Params *P, Meas *S, Tele *Tg, Counters *C)
{
    double t = 0.0;
    size_t nc = n_configs(P->N);
    Rates r = P->r;
    lattice_reset(L, P->init);
    place_second_class(L, P);
    tele_rates(&r, P, 0);
    double t_sw = tele_dwell(P);
    for (;;) {
        double t_next = t + draw_waiting_time(L, P, &r);
        double t_stop = fmin(t_sw, S->t_end);
        if (t_next >= t_stop) {                       /* reaches a switch or the end */
            accumulate(S, L, t, t_stop, nc);
            tele_accumulate(Tg, L, t, t_stop);
            t = t_stop;
            if (t >= S->t_end) { finish(S, L); return S->t_end; }
            tele_close_dwell(Tg, L, t);               /* switch, no event applied */
            tele_rates(&r, P, Tg->state);
            C->switches++;
            t_sw = t + tele_dwell(P);
            continue;
        }
        accumulate(S, L, t, t_next, nc);
        tele_accumulate(Tg, L, t, t_next);
        t = t_next;
        perform_event(L, P, &r, S, C, t);
    }
}

static void write_telegraph(FILE *f, const Tele *Tg)
{
    fprintf(f, "# [telegraph_age] time-weighted means by drive state and age a since the last "
               "switch; bin j = [j, j+1) tau/20, bin %d = overflow; after t_warm\n"
               "state,bin,a_mid,time,n1_mean,n2_mean\n", TG_BINS);
    for (int st = 0; st < 2; st++)
        for (int j = 0; j <= TG_BINS; j++) {
            double tt = Tg->bin_t[st][j];
            fprintf(f, "%d,%d,%.10g,%.17g,%.17g,%.17g\n", st, j, (j + 0.5) * Tg->tau / 20.0, tt,
                    tt > 0 ? Tg->bin_n1[st][j] / tt : NAN, tt > 0 ? Tg->bin_n2[st][j] / tt : NAN);
        }
    fprintf(f, "# [dwells] completed dwells ending after t_warm (integrals over the whole dwell)\n"
               "t_start,duration,state,int_n1,int_n2,n1_end,n2_end\n");
    for (long k = 0; k < Tg->n; k++)
        fprintf(f, "%.17g,%.17g,%d,%.17g,%.17g,%d,%d\n", Tg->d_t0[k], Tg->d_len[k], Tg->d_state[k],
                Tg->d_i1[k], Tg->d_i2[k], Tg->d_n1[k], Tg->d_n2[k]);
}

/* v1.3 --sc-leg (NEWIDEAS A.2): X1 is put on the rightmost empty site at the start of
 * piece 0 of every period (when the species-1 shock forms at site N) and removed (site
 * emptied) at the start of piece 1, so it never sits at a boundary for long. */
static void sc_leg_switch(Lattice *L, Meas *S, long long g, int n_pieces, double t)
{
    int i;
    if (g % n_pieces == 0) {
        for (i = L->N; i >= 1 && L->tau[i] != 0; i--) {}
        if (i < 1) return;                           /* full lattice: no tracker this period */
        before_site_change(S, L, i, t);
        set_site(L, i, 3);
        recheck_bonds_at_site(L, i);
    } else if (g % n_pieces == 1 && (i = find_value(L, 3)) > 0) {
        before_site_change(S, L, i, t);
        set_site(L, i, 0);
        recheck_bonds_at_site(L, i);
    }
}

/* Exit rates of piece g: for --drive, [YY] Eq. 1 with s = +1 in the first half-period
 * (beta1 = beta0 - dbeta, beta2 = beta0 + dbeta) and s = -1 in the second. */
static void set_piece_rates(Rates *r, const Params *P, long long g)
{
    r->beta1 = P->piece_b1[g % P->n_pieces];
    r->beta2 = P->piece_b2[g % P->n_pieces];
    if (P->has_alpha) {                              /* B.1: entry rates of the piece */
        r->alpha1 = P->piece_a1[g % P->n_pieces];
        r->alpha2 = P->piece_a2[g % P->n_pieces];
    }
}

/* Start time of piece g. Equal pieces (the square wave): g d_0, a single rounding, the same
 * number as version 1.0's half tau/2. Otherwise whole periods plus the offset of the piece. */
static double piece_start(const Params *P, long long g)
{
    if (P->equal_pieces) return g * P->piece_d[0];
    return (double)(g / P->n_pieces) * P->tau + P->piece_off[g % P->n_pieces];
}

/* Periodic drive (spec D, BKL_METHOD 5.1; DRIVEN_2SPECIES B.3). Switch times = the ends of
 * the pieces of the schedule (square wave: t_s = k tau/2). Time is kept as an integer piece
 * counter g plus the time u within the current piece (BKL_METHOD 10), and
 * t = piece_start(g) + u is formed fresh for the measurements.
 * If a drawn dt would pass the switch: accumulate up to the switch, apply NO event, switch
 * the rates and draw a fresh dt. This is EXACT, not an approximation: the exponential
 * waiting time is memoryless, so the time still to wait after t_s does not depend on the
 * time already waited, and discarding the pending draw changes nothing in distribution. */
static double run_drive(Lattice *L, const Params *P, Meas *S, Phase *F, Counters *C)
{
    const long long n_total = (long long)P->n_pieces * (P->warm_periods + P->periods);
    size_t nc = n_configs(P->N);
    Rates r = P->r;
    long long g = 0;                                 /* piece counter                 */
    double u = 0.0;
    lattice_reset(L, P->init);
    if (P->sc_leg) sc_leg_switch(L, S, 0, P->n_pieces, 0.0);
    else place_second_class(L, P);
    set_piece_rates(&r, P, g);
    F->next = 0;
    for (;;) {
        double dt = draw_waiting_time(L, P, &r);
        double d = P->piece_d[g % P->n_pieces];      /* length of the current piece   */
        if (u + dt >= d) {                           /* the draw passes the switch     */
            double t0 = piece_start(P, g) + u, t1 = piece_start(P, g + 1);
            accumulate(S, L, t0, fmin(t1, S->t_end), nc);
            phase_accumulate(F, L, g, u, d);
            g++;
            u = 0.0;
            F->next = 0;
            if (g == n_total) { phase_finish(F); finish(S, L); return S->t_end; }
            set_piece_rates(&r, P, g);               /* switch, no event applied       */
            if (P->sc_leg) sc_leg_switch(L, S, g, P->n_pieces, piece_start(P, g));
            C->switches++;
            continue;                                /* fresh dt with the new R        */
        }
        double t0 = piece_start(P, g) + u;
        phase_accumulate(F, L, g, u, u + dt);
        u += dt;
        double t1 = piece_start(P, g) + u;
        accumulate(S, L, t0, t1, nc);
        perform_event(L, P, &r, S, C, t1);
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

/* Hysteresis area of the two lobes of the closed curve (x_i, y_i), EXACT_2SPECIES E.3:
 * the lobes are separated by the two sign changes of x - y (self-intersections on the
 * diagonal), found cyclically and interpolated linearly; each arc is closed with its two
 * crossing points and its signed area taken by the shoelace formula. Returns the number
 * of crossings found; areas are NaN unless it is exactly 2. Same rule as tasep2_exact.py. */
static int lobe_areas(const double *x, const double *y, int n, double *A1, double *A2,
                      int *c1, int *c2)
{
    int idx[2] = {0, 0}, nc = 0;
    double cx[2] = {0, 0}, cy[2] = {0, 0};
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double di = x[i] - y[i], dj = x[j] - y[j];
        if (di == 0.0 || di * dj < 0.0) {
            if (nc < 2) {
                double f = di / (di - dj);
                idx[nc] = i;
                cx[nc] = x[i] + f * (x[j] - x[i]);
                cy[nc] = y[i] + f * (y[j] - y[i]);
            }
            nc++;
        }
    }
    *A1 = *A2 = NAN;
    *c1 = idx[0];
    *c2 = idx[1];
    if (nc != 2) return nc;
    for (int lobe = 0; lobe < 2; lobe++) {        /* arc from crossing a to crossing b */
        int a = lobe, b = 1 - lobe;
        double px = cx[a], py = cy[a], area = 0.0;
        int i = (idx[a] + 1) % n;
        for (;;) {                                 /* shoelace over the closed polygon */
            area += px * y[i] - x[i] * py;
            px = x[i];
            py = y[i];
            if (i == idx[b]) break;
            i = (i + 1) % n;
        }
        area += px * cy[b] - cx[b] * py;
        area += cx[b] * cy[a] - cx[a] * cy[b];     /* back to the first crossing */
        *(lobe == 0 ? A1 : A2) = 0.5 * area;
    }
    return 2;
}

/* Phase-resolved means and variances from per-block sums, with block b left out
 * (skip = b) or all blocks (skip = -1). kind 0: stroboscopic, 1: binned. */
static void phase_means(const Phase *F, int kind, int skip, double *m1, double *m2,
                        double *v1, double *v2)
{
    for (int i = 0; i < F->K; i++) {
        double s[4] = {0, 0, 0, 0}, w = 0.0;
        for (int b = 0; b < F->B; b++) {
            if (b == skip) continue;
            const double *x = (kind == 0 ? F->st : F->bn) + 4 * ((size_t)b * F->K + i);
            for (int q = 0; q < 4; q++) s[q] += x[q];
            w += (kind == 0) ? (double)F->per_blk : F->bt[(size_t)b * F->K + i];
        }
        m1[i] = s[0] / w;
        m2[i] = s[1] / w;
        v1[i] = s[2] / w - m1[i] * m1[i];          /* Delta_1^2(t_i) */
        v2[i] = s[3] / w - m2[i] * m2[i];          /* Delta_2^2(t_i) */
    }
}

/* Spread Delta-bar = sqrt( sum_i [Delta_1^2 + Delta_2^2] / K ) and the two lobe areas. */
static void phase_summary(const Phase *F, int kind, int skip, double *spread, double *A1,
                          double *A2, int *nc, int *c1, int *c2)
{
    int K = F->K;
    double *m1 = xcalloc(K, sizeof(double)), *m2 = xcalloc(K, sizeof(double));
    double *v1 = xcalloc(K, sizeof(double)), *v2 = xcalloc(K, sizeof(double)), s = 0.0;
    phase_means(F, kind, skip, m1, m2, v1, v2);
    for (int i = 0; i < K; i++) s += v1[i] + v2[i];
    *spread = sqrt(s / K);
    *nc = lobe_areas(m1, m2, K, A1, A2, c1, c2);
    free(m1); free(m2); free(v1); free(v2);
}

/* Jackknife error over the B blocks: sqrt((B-1)/B sum_b (x_(-b) - mean x_(-))^2). */
static double jackknife(const double *x, int B)
{
    double m = 0.0, s = 0.0;
    for (int b = 0; b < B; b++) m += x[b];
    m /= B;
    for (int b = 0; b < B; b++) s += (x[b] - m) * (x[b] - m);
    return sqrt(s * (B - 1) / B);
}

/* ---------------------------------------------------------------- output -------------- */

static void write_header(FILE *f, const Params *P, int argc, char **argv)
{
    const char *init[3] = {"empty", "all1 (every site species 1)", "all2 (every site species 2)"};
    fprintf(f, "# program: %s, version %s\n", PROGRAM_NAME, PROGRAM_VERSION);
    fprintf(f, "# compiler: gcc %s\n", __VERSION__);
    fprintf(f, "# compile_flags: %s\n", TASEP_CFLAGS);
    fprintf(f, "# command:");
    for (int a = 0; a < argc; a++) fprintf(f, " %s", argv[a]);
    fprintf(f, "\n# model: two-species TASEP (bridge model), rules (a)-(g) of EXACT_2SPECIES.md Part 0\n");
    fprintf(f, "# N = %d\n", P->N);
    if (P->has_alpha) fprintf(f, "# alpha1, alpha2 = per schedule piece (positional values unused)\n");
    else fprintf(f, "# alpha1 = %.17g\n# alpha2 = %.17g\n", P->r.alpha1, P->r.alpha2);
    if (P->drive) fprintf(f, "# beta1, beta2 = driven (positional values unused)\n");
    else fprintf(f, "# beta1 = %.17g\n# beta2 = %.17g\n", P->r.beta1, P->r.beta2);
    fprintf(f, "# delta = %.17g\n# gamma1 = %.17g\n# gamma2 = %.17g\n", P->r.delta,
            P->r.gamma1, P->r.gamma2);
    fprintf(f, "# seed = %lu (init_genrand)\n", P->seed);
    fprintf(f, "# method = %s\n", P->naive ? "naive (uniformization, BKL_METHOD 9)" : "bkl");
    fprintf(f, "# init = %s\n", init[P->init]);
    fprintf(f, "# time unit: inverse bulk hop rate; 1 MCS = N^2 events (article)\n");
    fprintf(f, "# blocks = %d\n# series_points = %ld\n# cond = %d\n# config_hist = %d\n",
            P->B, P->K_series, P->cond, P->cfg_hist);
    fprintf(f, "# profile_blocks = %d\n", P->PB);
    if (P->sb)                                       /* v1.3 */
        fprintf(f, "# slow_bond = %d (bond %d-%d), rate factor r = %.17g on hop1, hop2, swap\n",
                P->sb, P->sb, P->sb + 1, P->sb_r);
    if (P->sc_leg)
        fprintf(f, "# sc_leg = 1: X1 put on the rightmost empty site at the start of piece 0 of every period, "
                   "removed at the start of piece 1 (x1 = 0 while absent)\n");
    else if (P->sc_k)
        fprintf(f, "# second_class = %d, X1 (value 3) at site %d%s%d at t = 0; rules NEWIDEAS "
                   "Part 0 (X1 0, 1 X1: gamma1; X1 2: delta; 0 X2, X2 2: gamma2; 1 X2, X1 X2: delta)\n",
                P->sc_k, P->sc_x1, P->sc_k == 2 ? ", X2 (value 4) at site " : "",
                P->sc_k == 2 ? P->sc_x2 : 0);
    if (P->drive && P->schedule) {
        fprintf(f, "# mode = piecewise-constant drive schedule (--schedule): piece k lasts d_k "
                   "with exit rates beta1_k, beta2_k; t = 0 at the start of piece 1\n");
        fprintf(f, "# tau = %.17g\n# schedule_pieces = %d\n# schedule (%s) = ",
                P->tau, P->n_pieces, P->has_alpha ? "d:beta1:beta2:alpha1:alpha2" : "d:beta1:beta2");
        for (int k = 0; k < P->n_pieces; k++) {
            fprintf(f, "%s%.17g:%.17g:%.17g", k ? "," : "", P->piece_d[k], P->piece_b1[k],
                    P->piece_b2[k]);
            if (P->has_alpha) fprintf(f, ":%.17g:%.17g", P->piece_a1[k], P->piece_a2[k]);
        }
        fprintf(f, "\n");
    } else if (P->telegraph) {                       /* v1.3 */
        fprintf(f, "# mode = telegraph drive (--telegraph): beta1 = beta0 - dbeta s, beta2 = beta0 "
                   "+ dbeta s, s = +-1 switched at Poisson times, mean dwell tau/2, s = +1 at t = 0; "
                   "positional beta1, beta2 unused\n");
        fprintf(f, "# beta0 = %.17g\n# dbeta = %.17g\n# tau = %.17g\n", P->beta0, P->dbeta,
                P->tau);
    } else if (P->drive) {
        fprintf(f, "# mode = square-wave drive: beta1 = beta0 - dbeta s(t), beta2 = beta0 + "
                   "dbeta s(t), s = +1 in the first half-period\n");
        fprintf(f, "# beta0 = %.17g\n# dbeta = %.17g\n# tau = %.17g\n", P->beta0, P->dbeta,
                P->tau);
    }
    if (P->drive) {
        fprintf(f, "# warm_periods = %ld\n# periods = %ld\n# periods_per_block = %ld\n",
                P->warm_periods, P->periods, P->periods / P->B);
        fprintf(f, "# t_warm = %.17g (= warm_periods tau)\n# T = %.17g (= periods tau)\n",
                P->warm_periods * P->tau, P->periods * P->tau);
        fprintf(f, "# phase_points = %d (t_i = i tau/%d, i = 0..%d)\n", P->K_phase,
                P->K_phase, P->K_phase - 1);
        fprintf(f, "# phase estimator (columns n1, n2, var1, var2; spread; areas) = "
                   "STROBOSCOPIC: instantaneous configuration at t_i, averaged over periods "
                   "(matches the exact Floquet P(t_i))\n");
        fprintf(f, "# phase estimator (columns *_bin) = BINNED: time-weighted average over "
                   "[t_i, t_i + tau/%d) (BKL_METHOD 6)\n", P->K_phase);
        fprintf(f, "# phase errors: std over blocks of whole periods / sqrt(blocks); spread "
                   "and areas: jackknife over blocks\n");
        if (P->n_strobe > 0) {
            fprintf(f, "# strobe_times = ");
            for (int j = 0; j < P->n_strobe; j++)
                fprintf(f, "%s%.17g", j ? "," : "", P->strobe_t[j]);
            fprintf(f, " (instants within the period)\n# strobe estimator ([strobe_p]%s) = "
                       "instantaneous configuration at t_j of every measured period; errors: "
                       "blocks of whole periods\n", P->cond ? ", [strobe_cond]" : "");
        }
    } else {
        fprintf(f, "# mode = constant rates\n");
        fprintf(f, "# t_warm = %.17g\n# T = %.17g\n", P->t_warm, P->T);
    }
    fprintf(f, "# convention: TIME-WEIGHTED averages over [t_warm, t_warm+T]; "
               "errors = std(block means)/sqrt(blocks)\n");
    if (P->snap_K > 0)
        fprintf(f, "# snapshots = %ld x %ld (%s)\n", P->snap_K, P->snap_M,
                P->drive ? "drive: t = j tau/K of the first M measured periods, M = 0 all"
                         : "steady: the series grid t_k = t_warm + k T/K, M unused");
    if (P->phase_profile)
        fprintf(f, "# phase_profile = 1 (rho_1(i), rho_2(i) at the stroboscopic points; "
                   "errors: blocks of whole periods)\n");
    if (P->flux) fprintf(f, "# flux = 1 (time and in1/out1/in2/out2 counts per state (n1, n2))\n");
}

/* [snapshots] (CROUND B.2): t, n1, n2 and the configuration string tau_1 ... tau_N. */
static void write_snapshots(FILE *f, const Snap *Sn)
{
    fprintf(f, "# [snapshots] full configuration (species 0/1/2 on sites 1..N)\nt,n1,n2,config\n");
    for (long k = 0; k < Sn->n; k++) {
        fprintf(f, "%.17g,%d,%d,", Sn->t[k], Sn->n1[k], Sn->n2[k]);
        fwrite(Sn->cfg + (size_t)k * Sn->N, 1, (size_t)Sn->N, f);
        fputc('\n', f);
    }
}

/* [phase_profile] (CROUND B.3): rho_s(i, t_j) = mean over periods of [tau_i = s] at the
 * stroboscopic point t_j; error = std over the B blocks of whole periods / sqrt(B). */
static void write_phase_profile(FILE *f, const Params *P, const Phase *F)
{
    int K = F->K, B = F->B, N = F->N;
    double *x = xcalloc((size_t)B, sizeof(double)), m1, e1, m2, e2;
    fprintf(f, "# [phase_profile] j,t,i: density of species 1 and 2 at site i at t_j = j tau/%d "
               "(STROBOSCOPIC)\nj,t,i,rho1,err1,rho2,err2\n", K);
    for (int j = 0; j < K; j++)
        for (int i = 1; i <= N; i++) {
            for (int b = 0; b < B; b++) x[b] = F->pp1[((size_t)b * K + j) * N + (i - 1)] / (double)F->per_blk;
            block_stats(x, B, &m1, &e1);
            for (int b = 0; b < B; b++) x[b] = F->pp2[((size_t)b * K + j) * N + (i - 1)] / (double)F->per_blk;
            block_stats(x, B, &m2, &e2);
            fprintf(f, "%d,%.17g,%d,%.17g,%.17g,%.17g,%.17g\n", j, P->tau * j / K, i, m1, e1, m2, e2);
        }
    free(x);
}

/* [flux] (CROUND B.4): per state (n1, n2) with time > 0, the time spent and the counts of the
 * boundary events that start from it, over the measuring window (drive: all phases). */
static void write_flux(FILE *f, const Meas *S)
{
    int N = S->N;
    fprintf(f, "# [flux] time in (n1, n2) and counts of events starting there; "
               "rates = count / time, currents = sum count / T\nn1,n2,time,in1,out1,in2,out2\n");
    for (int n1 = 0; n1 <= N; n1++)
        for (int n2 = 0; n1 + n2 <= N; n2++) {
            size_t c = (size_t)(N + 1) * n1 + n2;
            if (!(S->fl_time[c] > 0.0)) continue;
            fprintf(f, "%d,%d,%.17g,%lld,%lld,%lld,%lld\n", n1, n2, S->fl_time[c],
                    S->fl_cnt[0][c], S->fl_cnt[1][c], S->fl_cnt[2][c], S->fl_cnt[3][c]);
        }
}

static void write_stats(FILE *f, const Counters *C, int N, double t_final, double cpu)
{
    fprintf(f, "# [stats]\nquantity,value\n");
    fprintf(f, "events,%lld\n", C->events);
    if (C->attempts > 0) fprintf(f, "attempts,%lld\nrejected,%lld\n", C->attempts, C->rejected);
    if (C->switches > 0) fprintf(f, "switches,%lld\n", C->switches);
    fprintf(f, "MCS,%.17g\n", (double)C->events / ((double)N * N));
    fprintf(f, "t_final,%.17g\n", t_final);
    fprintf(f, "cpu_seconds,%.6g\n", cpu);
    fprintf(f, "events_per_cpu_second,%.6g\n",
            cpu > 0 ? (double)(C->attempts > 0 ? C->attempts : C->events) / cpu : NAN);
}

static void write_steady(FILE *f, const Params *P, const Meas *S)
{
    int N = P->N, B = P->B, G = S->G;
    double *x = xcalloc((size_t)B, sizeof(double)), m, e;
    double *q[8];                  /* per-block J1 out/in, J2 out/in, J1/J2 mid, n1, n2 */
    for (int k = 0; k < 8; k++) q[k] = xcalloc((size_t)B, sizeof(double));
    for (int b = 0; b < B; b++) {
        double L = S->blen[b];
        q[0][b] = S->out1_blk[b] / L;
        q[1][b] = S->in1_blk[b] / L;
        q[2][b] = S->out2_blk[b] / L;
        q[3][b] = S->in2_blk[b] / L;
        q[4][b] = S->mid1_blk[b] / L;
        q[5][b] = S->mid2_blk[b] / L;
        for (int n1 = 0; n1 <= N; n1++)
            for (int n2 = 0; n1 + n2 <= N; n2++) {
                double p = S->hist_blk[(size_t)b * G + (size_t)(N + 1) * n1 + n2] / L;
                q[6][b] += n1 * p;
                q[7][b] += n2 * p;
            }
    }
    const char *names[8] = {"J1_exit", "J1_entry", "J2_exit", "J2_entry", "J1_mid", "J2_mid",
                            "n1_mean", "n2_mean"};
    fprintf(f, "# [current] J = events / time; mid = bond %d\nquantity,mean,error\n", S->mid_bond);
    for (int k = 0; k < 8; k++) {
        if ((k == 4 || k == 5) && S->mid_bond == 0) continue;
        block_stats(q[k], B, &m, &e);
        fprintf(f, "%s,%.17g,%.17g\n", names[k], m, e);
    }
    for (int b = 0; b < B; b++) x[b] = q[6][b] - q[7][b];
    block_stats(x, B, &m, &e);
    fprintf(f, "n1_minus_n2,%.17g,%.17g\n", m, e);

    fprintf(f, "# [profile]\ni,rho1,err1,rho2,err2\n");
    for (int i = 1; i <= N; i++) {
        double m1, e1;
        for (int b = 0; b < B; b++) x[b] = S->rho1_blk[(size_t)b * N + (i - 1)] / S->blen[b];
        block_stats(x, B, &m1, &e1);
        for (int b = 0; b < B; b++) x[b] = S->rho2_blk[(size_t)b * N + (i - 1)] / S->blen[b];
        block_stats(x, B, &m, &e);
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g\n", i, m1, e1, m, e);
    }

    fprintf(f, "# [p_joint] time-weighted p(n1,n2), reachable cells n1 + n2 <= N\n"
               "n1,n2,P,error\n");
    for (int n1 = 0; n1 <= N; n1++)
        for (int n2 = 0; n1 + n2 <= N; n2++) {
            for (int b = 0; b < B; b++)
                x[b] = S->hist_blk[(size_t)b * G + (size_t)(N + 1) * n1 + n2] / S->blen[b];
            block_stats(x, B, &m, &e);
            fprintf(f, "%d,%d,%.17g,%.17g\n", n1, n2, m, e);
        }

    fprintf(f, "# [p_folded] [p(n1,n2) + p(n2,n1)] / 2 (CP-symmetrised, normalised)\n"
               "n1,n2,P,error\n");
    for (int n1 = 0; n1 <= N; n1++)
        for (int n2 = 0; n1 + n2 <= N; n2++) {
            for (int b = 0; b < B; b++)
                x[b] = 0.5 * (S->hist_blk[(size_t)b * G + (size_t)(N + 1) * n1 + n2]
                              + S->hist_blk[(size_t)b * G + (size_t)(N + 1) * n2 + n1])
                       / S->blen[b];
            block_stats(x, B, &m, &e);
            fprintf(f, "%d,%d,%.17g,%.17g\n", n1, n2, m, e);
        }

    if (S->cfg_blk) {
        size_t nc = n_configs(N);
        fprintf(f, "# [config] c = sum_i tau_i 3^(i-1)\nc,P,error\n");
        for (size_t c = 0; c < nc; c++) {
            for (int b = 0; b < B; b++) x[b] = S->cfg_blk[(size_t)b * nc + c] / S->blen[b];
            block_stats(x, B, &m, &e);
            fprintf(f, "%zu,%.17g,%.17g\n", c, m, e);
        }
    }

    if (S->cond) {
        fprintf(f, "# [cond] rho_{n1}(i) = <[tau_i = 1] | n1, n1 > n2>, only n1 with nonzero "
                   "time\nn1,i,rho,error\n");
        double *A = xcalloc((size_t)B, sizeof(double)), *tn = xcalloc((size_t)B, sizeof(double));
        for (int n1 = 0; n1 <= N; n1++) {
            double total = 0.0;
            for (int b = 0; b < B; b++) {
                tn[b] = 0.0;
                for (int n2 = 0; n2 < n1 && n1 + n2 <= N; n2++)
                    tn[b] += S->hist_blk[(size_t)b * G + (size_t)(N + 1) * n1 + n2];
                total += tn[b];
            }
            if (total <= 0.0) continue;
            for (int i = 1; i <= N; i++) {
                for (int b = 0; b < B; b++)
                    A[b] = S->cond_blk[((size_t)b * (N + 1) + n1) * N + (i - 1)];
                ratio_stats(A, tn, B, &m, &e);
                fprintf(f, "%d,%d,%.17g,%.17g\n", n1, i, m, e);
            }
        }
        free(A);
        free(tn);
    }

    fprintf(f, "# [blocks]\nb,t_start,length,J1_exit,J1_entry,J2_exit,J2_entry,n1_mean,n2_mean\n");
    for (int b = 0; b < B; b++)
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", b, block_start(S, b),
                S->blen[b], q[0][b], q[1][b], q[2][b], q[3][b], q[6][b], q[7][b]);

    if (S->PB > 0) {             /* time-weighted profiles (and p(n1,n2)) of each block */
        fprintf(f, "# [profile_blocks] %d equal-time blocks\nk,length", S->PB);
        for (int i = 1; i <= N; i++) fprintf(f, ",rho1_%d", i);
        for (int i = 1; i <= N; i++) fprintf(f, ",rho2_%d", i);
        if (S->pb_hist)
            for (int n1 = 0; n1 <= N; n1++)
                for (int n2 = 0; n1 + n2 <= N; n2++) fprintf(f, ",p_%d_%d", n1, n2);
        fprintf(f, "\n");
        for (int k = 0; k < S->PB; k++) {
            double L = S->pb_len[k];
            fprintf(f, "%d,%.17g", k, L);
            for (int i = 1; i <= N; i++) fprintf(f, ",%.12g", S->pb_blk1[(size_t)k * N + i - 1] / L);
            for (int i = 1; i <= N; i++) fprintf(f, ",%.12g", S->pb_blk2[(size_t)k * N + i - 1] / L);
            if (S->pb_hist)
                for (int n1 = 0; n1 <= N; n1++)
                    for (int n2 = 0; n1 + n2 <= N; n2++)
                        fprintf(f, ",%.12g", S->pb_hist[(size_t)k * G + (size_t)(N + 1) * n1 + n2] / L);
            fprintf(f, "\n");
        }
    }

    if (S->K > 0) {
        if (S->series_x1) {                                /* v1.3: X1, X2 positions */
            fprintf(f, "# [series] instantaneous n1, n2 and second-class positions x1, x2 "
                       "(0 = absent) at t_k = t_warm + k T/K\nt,n1,n2,x1,x2\n");
            for (long k = 0; k < S->K; k++)
                fprintf(f, "%.17g,%d,%d,%d,%d\n", S->t_warm + S->T * k / S->K, S->series_n1[k],
                        S->series_n2[k], S->series_x1[k], S->series_x2[k]);
        } else {
        fprintf(f, "# [series] instantaneous n1, n2 at t_k = t_warm + k T/K\nt,n1,n2\n");
        for (long k = 0; k < S->K; k++)
            fprintf(f, "%.17g,%d,%d\n", S->t_warm + S->T * k / S->K, S->series_n1[k],
                    S->series_n2[k]);
        }
    }
    free(x);
    for (int k = 0; k < 8; k++) free(q[k]);
}

static void write_phase(FILE *f, const Params *P, const Phase *F)
{
    int K = F->K, B = F->B;
    double *m[2][4], *x = xcalloc((size_t)B, sizeof(double)), mm, ee;
    for (int k = 0; k < 2; k++)
        for (int q = 0; q < 4; q++) m[k][q] = xcalloc((size_t)K, sizeof(double));
    for (int k = 0; k < 2; k++) phase_means(F, k, -1, m[k][0], m[k][1], m[k][2], m[k][3]);

    /* jackknife over blocks for the variances, the spread and the lobe areas */
    double *jv = xcalloc((size_t)2 * 4 * K * B, sizeof(double));
    double *jm[4];
    for (int q = 0; q < 4; q++) jm[q] = xcalloc((size_t)K, sizeof(double));
    for (int k = 0; k < 2; k++)
        for (int b = 0; b < B; b++) {
            phase_means(F, k, b, jm[0], jm[1], jm[2], jm[3]);
            for (int q = 0; q < 4; q++)
                for (int i = 0; i < K; i++) jv[(((size_t)k * 4 + q) * K + i) * B + b] = jm[q][i];
        }

    fprintf(f, "# [phase] t_i = i tau/%d; n1, n2, var1, var2: STROBOSCOPIC; *_bin: BINNED\n"
               "i,t,n1,n1_err,n2,n2_err,var1,var1_err,var2,var2_err,"
               "n1_bin,n1_bin_err,n2_bin,n2_bin_err,var1_bin,var2_bin\n", K);
    for (int i = 0; i < K; i++) {
        double err[2][4];
        for (int k = 0; k < 2; k++)
            for (int q = 0; q < 4; q++) {
                if (q < 2) {                       /* means: block standard error */
                    for (int b = 0; b < B; b++) {
                        const double *s = (k == 0 ? F->st : F->bn) + 4 * ((size_t)b * K + i);
                        double w = (k == 0) ? (double)F->per_blk : F->bt[(size_t)b * K + i];
                        x[b] = s[q] / w;
                    }
                    block_stats(x, B, &mm, &ee);
                    err[k][q] = ee;
                } else {                           /* variances: jackknife */
                    err[k][q] = jackknife(jv + (((size_t)k * 4 + q) * K + i) * B, B);
                }
            }
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,"
                   "%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                i, P->tau * i / K, m[0][0][i], err[0][0], m[0][1][i], err[0][1], m[0][2][i],
                err[0][2], m[0][3][i], err[0][3], m[1][0][i], err[1][0], m[1][1][i], err[1][1],
                m[1][2][i], m[1][3][i]);
    }

    fprintf(f, "# [phase_summary] spread = sqrt(sum_i [var1 + var2] / %d); A1, A2 = signed "
               "lobe areas (EXACT_2SPECIES E.3); errors: jackknife over blocks\n"
               "estimator,spread,spread_err,A1,A1_err,A2,A2_err,crossings,cross_i1,cross_i2\n", K);
    const char *est[2] = {"stroboscopic", "binned"};
    double *js = xcalloc((size_t)B, sizeof(double)), *ja1 = xcalloc((size_t)B, sizeof(double));
    double *ja2 = xcalloc((size_t)B, sizeof(double));
    for (int k = 0; k < 2; k++) {
        double sp, A1, A2;
        int nc, c1, c2, ok = 1;
        phase_summary(F, k, -1, &sp, &A1, &A2, &nc, &c1, &c2);
        for (int b = 0; b < B; b++) {
            int nb, d1, d2;
            phase_summary(F, k, b, &js[b], &ja1[b], &ja2[b], &nb, &d1, &d2);
            (void)d1; (void)d2;
            ok &= (nb == 2);                    /* two lobes in every jackknife sample */
        }
        fprintf(f, "%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%d\n", est[k], sp,
                jackknife(js, B), A1, ok ? jackknife(ja1, B) : NAN, A2,
                ok ? jackknife(ja2, B) : NAN, nc, c1, c2);
    }

    fprintf(f, "# [phase_blocks] stroboscopic block means of n1, n2 at every t_i\nb");
    for (int i = 0; i < K; i++) fprintf(f, ",n1_%d", i);
    for (int i = 0; i < K; i++) fprintf(f, ",n2_%d", i);
    fprintf(f, "\n");
    for (int b = 0; b < B; b++) {
        fprintf(f, "%d", b);
        for (int q = 0; q < 2; q++)
            for (int i = 0; i < K; i++)
                fprintf(f, ",%.12g", F->st[4 * ((size_t)b * K + i) + q] / (double)F->per_blk);
        fprintf(f, "\n");
    }
    free(x); free(jv); free(js); free(ja1); free(ja2);
    for (int q = 0; q < 4; q++) free(jm[q]);
    for (int k = 0; k < 2; k++)
        for (int q = 0; q < 4; q++) free(m[k][q]);
}

/* [strobe_p] and [strobe_cond] (DRIVEN_2SPECIES B.1, B.2). Block value of a probability:
 * count / periods per block; error = std over the B blocks / sqrt(B), from the sums of the
 * block counts and their squares. Conditioned profiles: ratio of block sums, delta-method
 * error as [cond] (ratio_stats), sum_b (A_b - rho c_b)^2 expanded into the kept sums. */
static void write_strobe(FILE *f, const Phase *F)
{
    const Strobe *St = F->S;
    int N = St->N, B = F->B;
    double pb = (double)F->per_blk;
    fprintf(f, "# [strobe_p] instantaneous (n1, n2) at the strobe time t_j of every measured "
               "period; P = count / periods; cells with count 0 omitted\n"
               "j,t,n1,n2,count,P,error\n");
    for (int j = 0; j < St->J; j++)
        for (int n1 = 0; n1 <= N; n1++)
            for (int n2 = 0; n1 + n2 <= N; n2++) {
                size_t c = (size_t)j * St->G + (size_t)(N + 1) * n1 + n2;
                double s = St->sum[c], var;
                if (s <= 0.0) continue;
                var = (St->sum2[c] - s * s / B) / (B - 1) / (pb * pb);   /* of block p */
                fprintf(f, "%d,%.17g,%d,%d,%.0f,%.17g,%.17g\n", j, St->t[j], n1, n2, s,
                        s / (B * pb), (B > 1) ? sqrt(fmax(var, 0.0) / B) : NAN);
            }
    if (!St->cond) return;
    fprintf(f, "# [strobe_cond] rho_{n1}(i, t_j) = <[tau_i = 1] | n1, n1 > n2> at the instant "
               "t_j (instantaneous, not time-weighted); only n1 with samples\n"
               "j,t,n1,i,rho,error\n");
    for (int j = 0; j < St->J; j++)
        for (int n1 = 0; n1 <= N; n1++) {
            size_t q = (size_t)j * (N + 1) + n1;
            double cs = St->csum[q];
            if (cs <= 0.0) continue;
            for (int i = 1; i <= N; i++) {
                size_t a = q * N + (i - 1);
                double rho = St->asum[a] / cs;
                double se2 = St->asum2[a] - 2.0 * rho * St->across[a] + rho * rho * St->csum2[q];
                fprintf(f, "%d,%.17g,%d,%d,%.17g,%.17g\n", j, St->t[j], n1, i, rho,
                        (B > 1) ? sqrt(fmax(se2, 0.0) * B / (B - 1)) / cs : NAN);
            }
        }
}

/* ---------------------------------------------------------------- command line -------- */

static void usage(void)
{
    fprintf(stderr,
            "usage: tasep2 N alpha1 alpha2 beta1 beta2 delta t_warm T seed\n"
            "              [--gamma1 g] [--gamma2 g] [--blocks B]\n"
            "              [--drive beta0 dbeta tau | --schedule tau d1:b1:b2,d2:b1:b2,...]\n"
            "              [--periods P] [--warm-periods W] [--phase-bins K]\n"
            "              [--strobe-times t1,t2,...] [--init empty|all1|all2]\n"
            "              [--method bkl|naive] [--series K] [--config-hist] [--cond]\n"
            "              [--profile-blocks M] [--snapshots K M] [--phase-profile] [--flux]\n"
            "              [--out file.csv]\n"
            "       schedule pieces: d:b1:b2 or d:b1:b2:a1:a2 (entry rates per piece)\n"
            "       v1.3: [--telegraph beta0 dbeta tau] [--slow-bond b r] [--second-class k x1 [x2]] [--sc-leg]\n");
    exit(1);
}

/* Comma-separated numbers "x1,x2,..." into a new array; returns the count, 0 on an error. */
static int parse_list(const char *s, double **out)
{
    int n = 1;
    for (const char *c = s; *c; c++) n += (*c == ',');
    *out = xcalloc((size_t)n, sizeof(double));
    for (int k = 0; k < n; k++) {
        char *e;
        (*out)[k] = strtod(s, &e);
        if (e == s || *e != (k < n - 1 ? ',' : '\0')) return 0;
        s = e + 1;
    }
    return n;
}

/* --schedule tau d1:b1:b2,d2:b1:b2,... (DRIVEN_2SPECIES B.3); returns 0 on a syntax error. */
static int parse_schedule(Params *P, const char *s)
{
    int n = 1, nf = 3;
    for (const char *c = s; *c; c++) n += (*c == ',');
    {                                   /* fields per piece from the first piece: 2 or 4 colons */
        int colons = 0;
        for (const char *c = s; *c && *c != ','; c++) colons += (*c == ':');
        if (colons == 4) nf = 5;
    }
    P->n_pieces = n;
    P->piece_d = xcalloc((size_t)n, sizeof(double));
    P->piece_b1 = xcalloc((size_t)n, sizeof(double));
    P->piece_b2 = xcalloc((size_t)n, sizeof(double));
    if (nf == 5) {                      /* B.1: entry rates per piece */
        P->has_alpha = 1;
        P->piece_a1 = xcalloc((size_t)n, sizeof(double));
        P->piece_a2 = xcalloc((size_t)n, sizeof(double));
    }
    for (int k = 0; k < n; k++) {
        double *dst[5] = {&P->piece_d[k], &P->piece_b1[k], &P->piece_b2[k], NULL, NULL};
        if (nf == 5) { dst[3] = &P->piece_a1[k]; dst[4] = &P->piece_a2[k]; }
        for (int q = 0; q < nf; q++) {
            char *e;
            *dst[q] = strtod(s, &e);
            if (e == s || *e != (q < nf - 1 ? ':' : (k < n - 1 ? ',' : '\0'))) return 0;
            s = e + 1;
        }
    }
    return 1;
}

/* [YY] Eq. 1: beta1 = beta0 - dbeta s, beta2 = beta0 + dbeta s, with s = +1 in the first
 * half of every period (half-period counter even) and s = -1 in the second. Kept as in
 * version 1.0 (same doubles; the scratch builds of test S in test_kmc_2species.py patch it). */
static void set_drive_rates(Rates *r, const Params *P, long long half)
{
    double s = (half % 2 == 0) ? 1.0 : -1.0;
    r->beta1 = P->beta0 - P->dbeta * s;
    r->beta2 = P->beta0 + P->dbeta * s;
}

/* --drive beta0 dbeta tau = the two-piece schedule of half-periods tau/2 with the rates of
 * set_drive_rates for half = 0 and 1. */
static void square_wave_schedule(Params *P)
{
    P->n_pieces = 2;
    P->piece_d = xcalloc(2, sizeof(double));
    P->piece_b1 = xcalloc(2, sizeof(double));
    P->piece_b2 = xcalloc(2, sizeof(double));
    for (int k = 0; k < 2; k++) {
        Rates r = P->r;
        set_drive_rates(&r, P, k);
        P->piece_d[k] = P->tau / 2.0;
        P->piece_b1[k] = r.beta1;
        P->piece_b2[k] = r.beta2;
    }
}

/* Offsets of the pieces within the period, and whether all pieces have the same length.
 * Returns 0 if a piece is not positive, a rate is negative, or sum d_k != tau (1e-12). */
static int finish_schedule(Params *P)
{
    int ok = P->n_pieces >= 1;
    double off = 0.0;
    P->piece_off = xcalloc((size_t)P->n_pieces, sizeof(double));
    P->equal_pieces = 1;
    for (int k = 0; k < P->n_pieces; k++) {
        P->piece_off[k] = off;
        off += P->piece_d[k];
        ok &= P->piece_d[k] > 0.0 && P->piece_b1[k] >= 0.0 && P->piece_b2[k] >= 0.0;
        if (P->has_alpha) ok &= P->piece_a1[k] >= 0.0 && P->piece_a2[k] >= 0.0;
        P->equal_pieces &= (P->piece_d[k] == P->piece_d[0]);
    }
    ok &= fabs(off - P->tau) <= 1e-12 * P->tau;
    for (int j = 0; j < P->n_strobe; j++)
        ok &= P->strobe_t[j] >= 0.0 && P->strobe_t[j] < P->tau;
    return ok;
}

static Params parse_args(int argc, char **argv)
{
    Params P;
    memset(&P, 0, sizeof(P));
    if (argc < 10) usage();
    P.N = atoi(argv[1]);
    P.r.alpha1 = atof(argv[2]);
    P.r.alpha2 = atof(argv[3]);
    P.r.beta1 = atof(argv[4]);
    P.r.beta2 = atof(argv[5]);
    P.r.delta = atof(argv[6]);
    P.r.gamma1 = P.r.gamma2 = 1.0;
    P.t_warm = atof(argv[7]);
    P.T = atof(argv[8]);
    P.seed = strtoul(argv[9], NULL, 10);
    P.B = 20;
    P.K_series = 10000;
    P.warm_periods = 20;
    P.K_phase = 100;
    for (int a = 10; a < argc; a++) {
        const char *s = argv[a];
        int more = argc - a - 1;
        if (!strcmp(s, "--gamma1") && more >= 1) P.r.gamma1 = atof(argv[++a]);
        else if (!strcmp(s, "--gamma2") && more >= 1) P.r.gamma2 = atof(argv[++a]);
        else if (!strcmp(s, "--blocks") && more >= 1) P.B = atoi(argv[++a]);
        else if (!strcmp(s, "--drive") && more >= 3 && !P.drive) {
            P.drive = 1;
            P.beta0 = atof(argv[++a]);
            P.dbeta = atof(argv[++a]);
            P.tau = atof(argv[++a]);
        } else if (!strcmp(s, "--schedule") && more >= 2 && !P.drive) {
            P.drive = P.schedule = 1;
            P.tau = atof(argv[++a]);
            if (!parse_schedule(&P, argv[++a])) usage();
        } else if (!strcmp(s, "--strobe-times") && more >= 1) {
            P.n_strobe = parse_list(argv[++a], &P.strobe_t);
            if (P.n_strobe == 0) usage();
        } else if (!strcmp(s, "--periods") && more >= 1) P.periods = atol(argv[++a]);
        else if (!strcmp(s, "--warm-periods") && more >= 1) P.warm_periods = atol(argv[++a]);
        else if (!strcmp(s, "--phase-bins") && more >= 1) P.K_phase = atoi(argv[++a]);
        else if (!strcmp(s, "--init") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "empty")) P.init = 0;
            else if (!strcmp(argv[a], "all1")) P.init = 1;
            else if (!strcmp(argv[a], "all2")) P.init = 2;
            else usage();
        } else if (!strcmp(s, "--method") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "naive")) P.naive = 1;
            else if (strcmp(argv[a], "bkl")) usage();
        } else if (!strcmp(s, "--series") && more >= 1) P.K_series = atol(argv[++a]);
        else if (!strcmp(s, "--config-hist")) P.cfg_hist = 1;
        else if (!strcmp(s, "--cond")) P.cond = 1;
        else if (!strcmp(s, "--profile-blocks") && more >= 1) P.PB = atoi(argv[++a]);
        else if (!strcmp(s, "--snapshots") && more >= 2) {
            P.snap_K = atol(argv[++a]);
            P.snap_M = atol(argv[++a]);
        } else if (!strcmp(s, "--phase-profile")) P.phase_profile = 1;
        else if (!strcmp(s, "--flux")) P.flux = 1;
        else if (!strcmp(s, "--out") && more >= 1) P.out = argv[++a];
        else if (!strcmp(s, "--telegraph") && more >= 3 && !P.drive) {   /* v1.3 */
            P.telegraph = 1;
            P.beta0 = atof(argv[++a]);
            P.dbeta = atof(argv[++a]);
            P.tau = atof(argv[++a]);
        } else if (!strcmp(s, "--slow-bond") && more >= 2) {
            P.sb = atoi(argv[++a]);
            P.sb_r = atof(argv[++a]);
        } else if (!strcmp(s, "--sc-leg")) {
            P.sc_leg = 1;
            P.sc_k = 1;
            P.sc_x1 = 1;                                   /* placeholder; position set per leg */
        } else if (!strcmp(s, "--second-class") && more >= 2) {
            P.sc_k = atoi(argv[++a]);
            P.sc_x1 = atoi(argv[++a]);
            if (P.sc_k == 2) {
                if (more < 3) usage();
                P.sc_x2 = atoi(argv[++a]);
            }
        }
        else usage();
    }
    const Rates *r = &P.r;
    int bad = P.N < 1 || P.B < 1 || P.K_series < 0 || P.PB < 0;
    bad |= r->alpha1 < 0 || r->alpha2 < 0 || r->delta < 0 || r->gamma1 < 0 || r->gamma2 < 0;
    bad |= !(r->alpha1 + r->alpha2 > 0.0);                 /* R > 0 on the empty lattice */
    if (P.drive) {
        bad |= !(P.tau > 0.0) || P.periods < 1 || P.warm_periods < 0 || P.periods % P.B != 0;
        bad |= P.K_phase < 2 || P.K_phase % 2 != 0;
        if (!P.schedule) {
            bad |= !(P.beta0 - fabs(P.dbeta) >= 0.0);
            square_wave_schedule(&P);
        }
        bad |= !finish_schedule(&P);
    } else {
        bad |= !(P.T > 0.0) || P.t_warm < 0.0 || r->beta1 < 0 || r->beta2 < 0;
        bad |= P.n_strobe > 0;                         /* strobe times need a drive */
    }
    if (P.cfg_hist && P.N > CFG_MAX_N) bad = 1;
    if (P.telegraph)                                       /* v1.3 checks */
        bad |= P.drive || !(P.tau > 0.0) || !(P.beta0 - fabs(P.dbeta) >= 0.0);
    if (P.sb) bad |= P.sb < 1 || P.sb >= P.N || !(P.sb_r > 0.0) || (P.naive && P.sb_r > 1.0);
    if (P.sb && P.sb_r == 1.0) P.sb = 0;                   /* r = 1: option off (Z9) */
    if (P.sc_k) {
        bad |= P.sc_k < 1 || P.sc_k > 2 || P.cfg_hist || P.sc_x1 < 1 || P.sc_x1 > P.N || P.naive;
        bad |= P.sc_leg && (!P.drive || P.sc_k != 1);
        if (P.sc_k == 2) bad |= P.sc_x2 < 1 || P.sc_x2 > P.N || P.sc_x2 == P.sc_x1;
    }
    bad |= P.snap_K < 0 || P.snap_M < 0;
    bad |= P.phase_profile && !P.drive;                    /* needs the stroboscopic points */
    if (P.snap_K > 0 && !bad) {                            /* B.2: refuse K M N > 4e8 */
        double m = P.drive ? (P.snap_M > 0 ? (double)P.snap_M : (double)P.periods) : 1.0;
        if ((double)P.snap_K * m * P.N > 4e8) {
            fprintf(stderr, "snapshots: K*M*N = %.3g exceeds 4e8 characters\n",
                    (double)P.snap_K * m * P.N);
            exit(1);
        }
    }
    if (bad) {
        fprintf(stderr, "invalid parameters (drive: periods must be a multiple of blocks; "
                        "schedule: pieces > 0 summing to tau; strobe times in [0, tau) and "
                        "only with a drive; config-hist: N <= %d)\n", CFG_MAX_N);
        usage();
    }
    return P;
}

int main(int argc, char **argv)
{
    Params P = parse_args(argc, argv);
    Lattice L;
    Meas S;
    Phase F;
    Strobe St;
    Snap Sn;
    Counters C = {0, 0, 0, 0};
    lattice_alloc(&L, P.N);
    L.sb = P.sb;                                           /* v1.3 slow bond */
    L.sb_r = P.sb_r;
    L.sc = P.sc_k > 0;
    init_genrand(P.seed);
    Tele Tg;
    clock_t c0 = clock();

    FILE *f = P.out ? fopen(P.out, "w") : stdout;
    if (f == NULL) { fprintf(stderr, "cannot open %s\n", P.out); return 2; }
    write_header(f, &P, argc, argv);
    double t_final;
    if (P.drive) {
        meas_alloc(&S, &P, P.warm_periods * P.tau, P.periods * P.tau);
        if (P.n_strobe > 0) strobe_alloc(&St, &P);
        phase_alloc(&F, &P, P.n_strobe > 0 ? &St : NULL);
        F.N = P.N;
        if (P.phase_profile) {
            size_t n = (size_t)P.B * P.K_phase * P.N;
            F.pp1 = xcalloc(n, sizeof(double));
            F.pp2 = xcalloc(n, sizeof(double));
        }
        if (P.snap_K > 0) { snap_alloc(&Sn, &P, 0); F.snap = &Sn; }
        t_final = run_drive(&L, &P, &S, &F, &C);
    } else {
        meas_alloc(&S, &P, P.t_warm, P.T);
        if (P.snap_K > 0) { snap_alloc(&Sn, &P, 1); S.snap = &Sn; }
        if (P.telegraph) { tele_alloc(&Tg, &P); t_final = run_telegraph(&L, &P, &S, &Tg, &C); }
        else t_final = run_steady(&L, &P, &S, &C);
    }
    double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
    write_steady(f, &P, &S);
    if (P.drive) write_phase(f, &P, &F);
    if (P.drive && F.S) write_strobe(f, &F);
    if (P.snap_K > 0) write_snapshots(f, &Sn);
    if (P.phase_profile) write_phase_profile(f, &P, &F);
    if (P.flux) write_flux(f, &S);
    if (P.telegraph) write_telegraph(f, &Tg);
    write_stats(f, &C, P.N, t_final, cpu);
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep2: %lld events, %.3g s CPU\n", C.events, cpu);
    return 0;
}
