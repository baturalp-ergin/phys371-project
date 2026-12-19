/* tasep2.c - two-species TASEP (bridge model), rejection-free BKL kinetic Monte Carlo with an
 * optional periodic drive of the exit rates (compact version 1.3).
 * Same algorithm, interface and output as the teaching version
 * '6) Two-Species BKL Monte Carlo/tasep2.c' (spec KMC_2SPECIES.md, BKL_METHOD.md, model in
 * EXACT_2SPECIES.md Part 0; drive schedule and strobe times DRIVEN_2SPECIES.md Part B);
 * identical results for the same input and seed.
 * Version 1.2 adds (CROUND_2SPECIES.md Part B): entry rates per schedule piece (5 fields
 * d:b1:b2:a1:a2), --snapshots K M, --phase-profile and --flux; without them the output is
 * bit-identical to version 1.1.
 * Version 1.3 adds (NEWIDEAS_2SPECIES.md Part 0): --telegraph (random Poisson switching of
 * the two drive states), --slow-bond (one bond at r times its rates) and --second-class
 * (one or two tagged second-class particles X1 = 3, X2 = 4), --sc-leg; without them the
 * output is bit-identical to version 1.2 apart from the program line.
 *
 * Build (from this folder):
 *   gcc -O2 -std=c11 -Wall -Wextra -c "../Mersenne Twister/mt19937ar_lib.c" -o mt.o
 *   gcc -O2 -std=c11 -Wall -Wextra -I"../Mersenne Twister" -o tasep2.exe tasep2.c mt.o -lm
 * Usage:
 *   tasep2 N alpha1 alpha2 beta1 beta2 delta t_warm T seed
 *          [--gamma1 g] [--gamma2 g] [--blocks B]
 *          [--drive beta0 dbeta tau | --schedule tau d1:b1:b2,d2:b1:b2,...]
 *          [--periods P] [--warm-periods W] [--phase-bins K] [--strobe-times t1,t2,...]
 *          [--init empty|all1|all2] [--method bkl|naive] [--series K]
 *          [--config-hist] [--cond] [--profile-blocks M] [--snapshots K M]
 *          [--phase-profile] [--flux] [--out file.csv]
 *          [--telegraph beta0 dbeta tau] [--slow-bond b r] [--second-class k x1 [x2]] [--sc-leg]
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
#define CFG_MAX_N 8
#define TG_BINS 60        /* --telegraph: age bins of width tau/20 (plus one overflow bin) */
#define NONE (-1)
#define HIST(a, blk, n1, n2) ((a)[(size_t)(blk) * G + (size_t)(N + 1) * (n1) + (n2)])

enum { IN1, IN2, OUT1, OUT2, HOP1 };    /* bulk events: HOP1 + class (hop1, hop2, swap) */

/* parameters: rates a1 a2 b1 b2 d g1 g2 (b1, b2 change under the drive) */
static int N, B = 20, init, naive, cfg_on, cond, PB, drive, KP = 100;
static double r[7], t_warm, T, t_end, beta0, dbeta, tau_p;
static unsigned long seed;
static long K = 10000, periods, wperiods = 20, snK, snM;
static const char *outname;
/* v1.3 options: telegraph drive, slow bond (bond sb, sb+1; rate factor sb_r), second-class
 * particles X1 = 3, X2 = 4 (sc_k of them at sc_x1, sc_x2), X1 leg by leg (sc_leg) */
static int telegraph, sb, sc_k, sc_x1, sc_x2, sc_leg, sc_on;
static double sb_r;
enum { A1, A2, B1, B2, D, G1, G2 };

/* lattice */
static int *tau, *kind, *pos, *list[3], cnt[3], n1, n2;
static unsigned long cfg, pow3[CFG_MAX_N + 1];
static size_t ncfg = 1;
static int G;

/* measurements */
static int on, b, pb, mid;
static double *last, *acc1, *acc2, *rho1_blk, *rho2_blk, *hist_blk, *cfg_blk, *blen;
static double *c_last, *c_acc, *c_blk;
static double *p_last, *p_acc1, *p_acc2, *p_blk1, *p_blk2, *p_len, *p_hist, p_t0;
static long long *cnt_blk[6];           /* in1, in2, out1, out2, mid1, mid2 per block */
static long long events, attempts, rejected, switches;
static long k_next, snM_eff;
static int *ser1, *ser2, *ser_x1, *ser_x2;   /* ser_x*: positions of X1, X2 (--second-class) */

/* drive schedule: npc pieces per period, duration, exit rates, offset in the period;
 * has_a: pieces carry entry rates pc_a1, pc_a2 (CROUND B.1) */
static int sched, npc, eqp, nst, has_a;
static double *pc_d, *pc_b1, *pc_b2, *pc_off, *sto_t, *pc_a1, *pc_a2;   /* sto_t: strobe times */

/* new options (CROUND B.2-B.4): snapshots (snK instants, snM periods; steady: series grid),
 * phase profiles (B x KP x N counts), flux (time and boundary-event counts per (n1, n2)) */
static int pprof, flux_on, *sn_n1, *sn_n2;
static char *sn_cfg;
static long sn_n, sn_cap, sn_next;
static double *sn_t, sn_T, *pp1, *pp2, *fl_time;
static long long *fl_cnt[4];
#define SNAP_ID0 (-1000000000)   /* instant ids: >= 0 phase point; SNAP_ID0 < id < 0 strobe time
                                    -1 - id; id <= SNAP_ID0 snapshot SNAP_ID0 - id */

/* phase-resolved sums (drive): B x KP x 4 (n1, n2, n1^2, n2^2); per piece: first phase
 * point, its time in the piece, bins overlapped, and the instants (phase points, strobes) */
static double *st, *bn, *bt, w_bin, *f_shift, **inst_u;
static long per_blk;
static int nxt, *f_first, *bin_lo, *bin_hi, *n_inst, **inst_id;

/* strobe sums: J x G counts (current block, sum, sum of squares); --cond: J x (N+1) samples
 * with n1 > n2 and J x (N+1) x N samples with tau_i = 1 (current, sum, square, cross) */
static double *sc, *ss, *ss2, *cc, *cs, *cs2, *ac, *as, *as2, *ax;
static int sblk;

static void *xcalloc(size_t c, size_t s)
{
    void *p = calloc(c ? c : 1, s);
    if (!p) { fprintf(stderr, "out of memory\n"); exit(2); }
    return p;
}

/* ---- lattice ---- */
static int bond_kind(int bd)
{
    int l = tau[bd], rr = tau[bd + 1];
    if (l == 1 && rr == 0) return 0;
    if (l == 0 && rr == 2) return 1;
    if (l == 1 && rr == 2) return 2;
    /* v1.3 second-class particles X1 = 3, X2 = 4: every bulk event exchanges the two sites,
     * classified by its rate: gamma1, gamma2 or delta */
    if ((l == 3 && rr == 0) || (l == 1 && rr == 3)) return 0;
    if ((l == 0 && rr == 4) || (l == 4 && rr == 2)) return 1;
    if ((l == 3 && rr == 2) || (l == 1 && rr == 4) || (l == 3 && rr == 4)) return 2;
    return NONE;
}

static void update_bond(int bd)
{
    int old = kind[bd], now = bond_kind(bd);
    if (old == now) return;
    if (bd == sb) { kind[bd] = now; return; }   /* v1.3: the slow bond has its own term */
    if (old != NONE) {
        int lastb = list[old][--cnt[old]];
        list[old][pos[bd]] = lastb;
        pos[lastb] = pos[bd];
    }
    if (now != NONE) { pos[bd] = cnt[now]; list[now][cnt[now]++] = bd; }
    kind[bd] = now;
}

static void recheck(int i)
{
    if (i > 1) update_bond(i - 1);
    if (i < N) update_bond(i);
}

static void reset_lattice(void)
{
    n1 = n2 = 0;
    cfg = 0;
    for (int i = 1; i <= N; i++) {
        tau[i] = init;
        n1 += (init == 1);
        n2 += (init == 2);
        if (N <= CFG_MAX_N) cfg += (unsigned long)init * pow3[i];
    }
    cnt[0] = cnt[1] = cnt[2] = 0;
    for (int bd = 1; bd < N; bd++) { kind[bd] = NONE; update_bond(bd); }
}

/* v1.3: a tagged particle X (3, 4) on an entry site is a hole for the entering species:
 * entry is allowed if the next site inward is empty and pushes X there */
static int x_on(int i) { return sc_on && N > 1 && tau[i] >= 3; }

static int allowed(int e)
{
    return e == IN1 ? tau[1] == 0 || (x_on(1) && tau[2] == 0)
         : e == IN2 ? tau[N] == 0 || (x_on(N) && tau[N - 1] == 0)
         : e == OUT1 ? tau[N] == 1 : tau[1] == 2;
}

/* v1.3: rate of the slow bond (0 if off or blocked) */
static double slow_rate(void)
{
    if (sb == 0 || kind[sb] == NONE) return 0.0;
    const double rc[3] = {r[G1], r[G2], r[D]};
    return sb_r * rc[kind[sb]];
}

static double total_rate(void)
{
    return r[G1] * cnt[0] + r[G2] * cnt[1] + r[D] * cnt[2] + (allowed(IN1) ? r[A1] : 0.0)
           + (allowed(IN2) ? r[A2] : 0.0) + (allowed(OUT1) ? r[B1] : 0.0)
           + (allowed(OUT2) ? r[B2] : 0.0) + slow_rate();
}

/* ---- measurements (time-weighted, lazy per-site accumulation, separate clocks) ---- */
static double bstart(int k) { return k >= B ? t_end : t_warm + T * k / B; }
static double pbstart(int k) { return k >= PB ? t_end : t_warm + T * k / PB; }

static void flush_rho(int i, double t)
{
    double dt = t - last[i];
    if (tau[i] == 1) acc1[i] += dt;
    else if (tau[i] == 2) acc2[i] += dt;
    last[i] = t;
}

static void flush_cond(int i, double t)
{
    if (n1 > n2 && tau[i] == 1) c_acc[(size_t)n1 * N + (i - 1)] += t - c_last[i];
    c_last[i] = t;
}

static void flush_pb(int i, double t)
{
    double dt = t - p_last[i];
    if (tau[i] == 1) p_acc1[i] += dt;
    else if (tau[i] == 2) p_acc2[i] += dt;
    p_last[i] = t;
}

static void close_pblock(double t)
{
    for (int i = 1; i <= N; i++) {
        flush_pb(i, t);
        p_blk1[(size_t)pb * N + (i - 1)] = p_acc1[i];
        p_blk2[(size_t)pb * N + (i - 1)] = p_acc2[i];
        p_acc1[i] = p_acc2[i] = 0.0;
    }
    p_len[pb] = t - pbstart(pb);
    pb++;
}

static void close_block(double t)
{
    for (int i = 1; i <= N; i++) {
        flush_rho(i, t);
        if (cond) flush_cond(i, t);
        rho1_blk[(size_t)b * N + (i - 1)] = acc1[i];
        rho2_blk[(size_t)b * N + (i - 1)] = acc2[i];
        acc1[i] = acc2[i] = 0.0;
    }
    if (cond) {
        memcpy(c_blk + (size_t)b * (N + 1) * N, c_acc, sizeof(double) * (size_t)(N + 1) * N);
        memset(c_acc, 0, sizeof(double) * (size_t)(N + 1) * N);
    }
    blen[b] = t - bstart(b);
    b++;
}

static void snap_rec(double t)
{
    if (sn_n >= sn_cap) return;
    sn_t[sn_n] = t;
    sn_n1[sn_n] = n1;
    sn_n2[sn_n] = n2;
    for (int i = 1; i <= N; i++) sn_cfg[(size_t)sn_n * N + (i - 1)] = (char)('0' + tau[i]);
    sn_n++;
}

static int find_value(int v);   /* v1.3 */

static void accumulate(double t0, double t1)
{
    if (t1 <= t_warm) return;
    if (!on) {
        on = 1;
        t0 = p_t0 = t_warm;
        for (int i = 1; i <= N; i++) {
            last[i] = t0;
            if (cond) c_last[i] = t0;
            if (PB) p_last[i] = t0;
        }
    }
    if (flux_on) fl_time[(size_t)(N + 1) * n1 + n2] += t1 - t0;
    if (PB) {
        double a = p_t0;
        while (pb < PB - 1 && t1 >= pbstart(pb + 1)) {
            double tb = pbstart(pb + 1);
            if (p_hist) HIST(p_hist, pb, n1, n2) += tb - a;
            close_pblock(tb);
            a = tb;
        }
        if (p_hist) HIST(p_hist, pb, n1, n2) += t1 - a;
        p_t0 = t1;
    }
    while (K > 0 && k_next < K && t_warm + T * k_next / K < t1) {
        if (ser_x1) { ser_x1[k_next] = find_value(3); ser_x2[k_next] = find_value(4); }
        ser1[k_next] = n1;
        ser2[k_next++] = n2;
    }
    if (snK > 0 && !drive)
        while (sn_next < snK && t_warm + T * sn_next / snK < t1) {
            snap_rec(t_warm + T * sn_next / snK);
            sn_next++;
        }
    while (b < B - 1 && t1 >= bstart(b + 1)) {
        double tb = bstart(b + 1);
        HIST(hist_blk, b, n1, n2) += tb - t0;
        if (cfg_blk) cfg_blk[(size_t)b * ncfg + cfg] += tb - t0;
        close_block(tb);
        t0 = tb;
    }
    HIST(hist_blk, b, n1, n2) += t1 - t0;
    if (cfg_blk) cfg_blk[(size_t)b * ncfg + cfg] += t1 - t0;
}

static void before_site(int i, double t)
{
    if (!on) return;
    flush_rho(i, t);
    if (cond) flush_cond(i, t);
    if (PB) flush_pb(i, t);
}

static void add4(double *s, double w)
{
    s[0] += w * n1;
    s[1] += w * n2;
    s[2] += w * n1 * n1;
    s[3] += w * n2 * n2;
}

static void strobe_close(void)
{
    for (size_t c = 0; c < (size_t)nst * G; c++) {
        ss[c] += sc[c];
        ss2[c] += sc[c] * sc[c];
        sc[c] = 0.0;
    }
    if (cond)
        for (size_t q = 0; q < (size_t)nst * (N + 1); q++) {
            for (int i = 0; i < N; i++) {
                size_t a = q * N + i;
                as[a] += ac[a];
                as2[a] += ac[a] * ac[a];
                ax[a] += ac[a] * cc[q];
                ac[a] = 0.0;
            }
            cs[q] += cc[q];
            cs2[q] += cc[q] * cc[q];
            cc[q] = 0.0;
        }
    sblk++;
}

static void strobe_rec(int j, int blk)
{
    while (sblk < blk) strobe_close();
    sc[(size_t)j * G + (size_t)(N + 1) * n1 + n2] += 1.0;
    if (cond && n1 > n2) {
        size_t q = (size_t)j * (N + 1) + n1;
        cc[q] += 1.0;
        for (int i = 1; i <= N; i++)
            if (tau[i] == 1) ac[q * N + (i - 1)] += 1.0;
    }
}

/* configuration holds on [ua, ub) of piece g (times from the start of the piece):
 * stroboscopic points and strobe times (one code path), binned sums */
static void phase_acc(long long g, double ua, double ub)
{
    long per = (long)(g / npc);
    if (per < wperiods) return;
    int k = (int)(g % npc), blk = (int)((per - wperiods) / per_blk);
    size_t base = (size_t)blk * KP;
    while (nxt < n_inst[k] && inst_u[k][nxt] < ub) {
        int id = inst_id[k][nxt++];
        if (id >= 0) {
            add4(st + 4 * (base + id), 1.0);
            if (pprof)
                for (int i = 1; i <= N; i++) {
                    size_t c = (base + id) * N + (i - 1);
                    if (tau[i] == 1) pp1[c] += 1.0;
                    else if (tau[i] == 2) pp2[c] += 1.0;
                }
        } else if (id > SNAP_ID0) {
            strobe_rec(-1 - id, blk);
        } else if (per - wperiods < snM_eff) {
            long j = SNAP_ID0 - id;
            snap_rec((double)per * sn_T + (double)j * sn_T / (double)snK);
        }
    }
    int i0 = f_first[k], lo = bin_lo[k] - i0, hi = bin_hi[k] - i0;
    int j = (int)floor((ua - f_shift[k]) / w_bin);
    if (j > hi) j = hi;
    if (j < lo) j = lo;
    while (ua < ub) {
        double edge = (j == hi) ? ub : fmin(ub, (j + 1) * w_bin + f_shift[k]);
        add4(bn + 4 * (base + i0 + j), edge - ua);
        bt[base + i0 + j] += edge - ua;
        ua = edge;
        j++;
    }
}

/* ---- events ---- */
static void set_site(int i, int v)
{
    int old = tau[i];
    n1 += (v == 1) - (old == 1);
    n2 += (v == 2) - (old == 2);
    if (N <= CFG_MAX_N) cfg += ((long)v - old) * (long)pow3[i];
    tau[i] = v;
}

static void apply(int ev, int bd, double t)
{
    static const int site_v[4][2] = {{1, 1}, {0, 2}, {0, 0}, {1, 0}};   /* IN1 IN2 OUT1 OUT2 */
    if (ev < HOP1) {
        int i = site_v[ev][0] ? 1 : N;
        if (flux_on && on) {            /* B.4: counted by the state the event starts from */
            static const int slot[4] = {0, 2, 1, 3};          /* IN1 IN2 OUT1 OUT2 */
            fl_cnt[slot[ev]][(size_t)(N + 1) * n1 + n2]++;
        }
        if (site_v[ev][1] != 0 && tau[i] >= 3) {       /* v1.3: an entry pushes X inward */
            int j = (i == 1) ? 2 : N - 1;
            before_site(j, t);
            set_site(j, tau[i]);
            recheck(j);
        }
        if (on && cond) for (int k = 1; k <= N; k++) flush_cond(k, t);
        before_site(i, t);
        set_site(i, site_v[ev][1]);
        recheck(i);
        if (on) cnt_blk[ev][b]++;
        return;
    }
    int left = tau[bd], right = tau[bd + 1];       /* v1.3: every bulk event exchanges the sites */
    before_site(bd, t);
    before_site(bd + 1, t);
    set_site(bd, right);
    set_site(bd + 1, left);
    recheck(bd);
    recheck(bd + 1);
    if (on && bd == mid) {
        if (left == 1) cnt_blk[4][b]++;               /* species 1 crosses: hop1 or swap */
        if (right == 2) cnt_blk[5][b]++;              /* species 2 crosses: hop2 or swap */
    }
}

static int choose(double u, int *bd)
{
    double x = u * total_rate();
    const double rb[4] = {r[A1], r[A2], r[B1], r[B2]}, rc[3] = {r[G1], r[G2], r[D]};
    int lastev = -1, lastb = 0;
    for (int e = 0; e < 4; e++) {
        if (!allowed(e) || rb[e] <= 0.0) continue;
        if (x < rb[e]) return e;
        x -= rb[e];
        lastev = e;
    }
    for (int k = 0; k < 3; k++) {
        if (cnt[k] == 0 || rc[k] <= 0.0) continue;
        double blk = rc[k] * cnt[k];
        if (x < blk) {
            int m = (int)(x / rc[k]);
            if (m >= cnt[k]) m = cnt[k] - 1;
            *bd = list[k][m];
            return HOP1 + k;
        }
        x -= blk;
        lastev = HOP1 + k;
        lastb = list[k][cnt[k] - 1];
    }
    if (sb && kind[sb] != NONE) {                    /* v1.3: the slow bond, last */
        *bd = sb;
        return HOP1 + kind[sb];
    }
    *bd = lastb;
    return lastev;
}

static double rmax(void)
{
    double m = 0.0;
    for (int k = 0; k < 7; k++) m = fmax(m, r[(int[]){A1, A2, B1, B2, D, G1, G2}[k]]);
    return m;
}

static double draw_dt(void)
{
    double u = genrand_res53(), R = naive ? (N + 3) * rmax() : total_rate();
    if (R <= 0.0) return INFINITY;      /* closed bridge (alpha = 0 pieces): no event */
    return -log(1.0 - u) / R;
}

static void step(double t)
{
    int bd = 0, ev;
    double u2 = genrand_res53();
    if (!naive) {
        ev = choose(u2, &bd);
    } else {
        int e = (int)(u2 * (N + 3)), k;
        double re;
        if (e >= N + 3) e = N + 2;
        if (e < 4) {
            const double rb[4] = {r[A1], r[A2], r[B1], r[B2]};
            ev = e;
            re = allowed(e) ? rb[e] : 0.0;
        } else {
            const double rc[3] = {r[G1], r[G2], r[D]};
            bd = e - 3;
            k = bond_kind(bd);
            ev = (k == NONE) ? -1 : HOP1 + k;
            re = (k == NONE) ? 0.0 : rc[k];
            if (bd == sb) re *= sb_r;                /* v1.3 slow bond (r <= 1) */
        }
        double u3 = genrand_res53();
        attempts++;
        if (!(u3 * rmax() < re)) { rejected++; return; }
    }
    apply(ev, bd, t);
    events++;
}

static void finish(void)
{
    close_block(t_end);
    if (PB) close_pblock(t_end);
}

/* v1.3: position of the tagged particle with value v (0 if absent) */
static int find_value(int v)
{
    for (int i = 1; i <= N; i++) if (tau[i] == v) return i;
    return 0;
}

/* v1.3: put the tagged second-class particles on the initial configuration (t = 0) */
static void place_second_class(void)
{
    if (sc_k >= 1) { set_site(sc_x1, 3); recheck(sc_x1); }
    if (sc_k == 2) { set_site(sc_x2, 4); recheck(sc_x2); }
}

static void run_steady(void)
{
    double t = 0.0;
    reset_lattice();
    place_second_class();
    for (;;) {
        double tn = t + draw_dt();
        if (tn >= t_end) { accumulate(t, t_end); finish(); return; }
        accumulate(t, tn);
        t = tn;
        step(t);
    }
}

/* v1.3 --telegraph (NEWIDEAS A.1): two drive states, state 0: beta1 = beta0 - dbeta,
 * beta2 = beta0 + dbeta (s = +1, as the first half-period of --drive); state 1 the reverse.
 * Dwell times are exponential with mean tau/2, drawn from the same MT stream at each switch;
 * the switch-time rule of run_drive (no event at a switch, fresh dt) keeps BKL exact. */
static struct {
    int state;                    /* current drive state                              */
    double t_start;               /* start of the current dwell                       */
    double i1, i2;                /* integrals of n1, n2 over the current dwell        */
    double bin_t[2][TG_BINS + 1], bin_n1[2][TG_BINS + 1], bin_n2[2][TG_BINS + 1];
    long n, cap;                  /* completed dwells stored                          */
    double *d_t0, *d_len, *d_i1, *d_i2;
    int *d_state, *d_n1, *d_n2;
} Tg;

static void tele_alloc(void)
{
    Tg.cap = 1024;
    Tg.d_t0 = xcalloc((size_t)Tg.cap, sizeof(double));
    Tg.d_len = xcalloc((size_t)Tg.cap, sizeof(double));
    Tg.d_i1 = xcalloc((size_t)Tg.cap, sizeof(double));
    Tg.d_i2 = xcalloc((size_t)Tg.cap, sizeof(double));
    Tg.d_state = xcalloc((size_t)Tg.cap, sizeof(int));
    Tg.d_n1 = xcalloc((size_t)Tg.cap, sizeof(int));
    Tg.d_n2 = xcalloc((size_t)Tg.cap, sizeof(int));
}

static void tele_rates(int state)
{
    double s = state == 0 ? 1.0 : -1.0;
    r[B1] = beta0 - dbeta * s;
    r[B2] = beta0 + dbeta * s;
}

/* Dwell time -(tau/2) ln(1 - u), u = genrand_res53() in [0, 1) */
static double tele_dwell(void)
{
    return -0.5 * tau_p * log(1.0 - genrand_res53());
}

/* Configuration constant on [t0, t1): dwell integrals and the age-binned averages
 * (bin j = ages [j, j+1) tau/20, bin TG_BINS = overflow), measured only after t_warm */
static void tele_accumulate(double t0, double t1)
{
    Tg.i1 += n1 * (t1 - t0);
    Tg.i2 += n2 * (t1 - t0);
    if (t1 <= t_warm) return;
    if (t0 < t_warm) t0 = t_warm;
    double w = tau_p / 20.0, a = t0 - Tg.t_start, a_end = t1 - Tg.t_start;
    while (a < a_end) {
        int j = (int)(a / w);
        double b_end;
        if (j >= TG_BINS) { j = TG_BINS; b_end = a_end; }
        else b_end = fmin((j + 1) * w, a_end);
        if (b_end <= a) b_end = fmin(a_end, nextafter(a, INFINITY)); /* round-off guard */
        Tg.bin_t[Tg.state][j] += b_end - a;
        Tg.bin_n1[Tg.state][j] += n1 * (b_end - a);
        Tg.bin_n2[Tg.state][j] += n2 * (b_end - a);
        a = b_end;
    }
}

static void tele_close_dwell(double t)
{
    if (t > t_warm) {
        if (Tg.n == Tg.cap) {
            Tg.cap *= 2;
            size_t c = (size_t)Tg.cap;
            Tg.d_t0 = realloc(Tg.d_t0, c * sizeof(double));
            Tg.d_len = realloc(Tg.d_len, c * sizeof(double));
            Tg.d_i1 = realloc(Tg.d_i1, c * sizeof(double));
            Tg.d_i2 = realloc(Tg.d_i2, c * sizeof(double));
            Tg.d_state = realloc(Tg.d_state, c * sizeof(int));
            Tg.d_n1 = realloc(Tg.d_n1, c * sizeof(int));
            Tg.d_n2 = realloc(Tg.d_n2, c * sizeof(int));
            if (!Tg.d_t0 || !Tg.d_len || !Tg.d_i1 || !Tg.d_i2 || !Tg.d_state || !Tg.d_n1
                || !Tg.d_n2) { fprintf(stderr, "out of memory\n"); exit(2); }
        }
        long k = Tg.n++;
        Tg.d_t0[k] = Tg.t_start;
        Tg.d_len[k] = t - Tg.t_start;
        Tg.d_i1[k] = Tg.i1;
        Tg.d_i2[k] = Tg.i2;
        Tg.d_state[k] = Tg.state;
        Tg.d_n1[k] = n1;
        Tg.d_n2[k] = n2;
    }
    Tg.state ^= 1;
    Tg.t_start = t;
    Tg.i1 = Tg.i2 = 0.0;
}

static void run_telegraph(void)
{
    double t = 0.0;
    reset_lattice();
    place_second_class();
    tele_rates(0);
    double t_sw = tele_dwell();
    for (;;) {
        double t_next = t + draw_dt();
        double t_stop = fmin(t_sw, t_end);
        if (t_next >= t_stop) {                       /* reaches a switch or the end */
            accumulate(t, t_stop);
            tele_accumulate(t, t_stop);
            t = t_stop;
            if (t >= t_end) { finish(); return; }
            tele_close_dwell(t);                      /* switch, no event applied */
            tele_rates(Tg.state);
            switches++;
            t_sw = t + tele_dwell();
            continue;
        }
        accumulate(t, t_next);
        tele_accumulate(t, t_next);
        t = t_next;
        step(t);
    }
}

/* v1.3 --sc-leg (NEWIDEAS A.2): X1 is put on the rightmost empty site at the start of
 * piece 0 of every period (when the species-1 shock forms at site N) and removed (site
 * emptied) at the start of piece 1, so it never sits at a boundary for long */
static void sc_leg_switch(long long g, double t)
{
    int i;
    if (g % npc == 0) {
        for (i = N; i >= 1 && tau[i] != 0; i--) {}
        if (i < 1) return;                           /* full lattice: no tracker this period */
        before_site(i, t);
        set_site(i, 3);
        recheck(i);
    } else if (g % npc == 1 && (i = find_value(3)) > 0) {
        before_site(i, t);
        set_site(i, 0);
        recheck(i);
    }
}

/* start of piece g: g d_0 for equal pieces (square wave), else periods + offset */
static double pstart(long long g)
{
    return eqp ? g * pc_d[0] : (double)(g / npc) * tau_p + pc_off[g % npc];
}

static void set_rates(long long g)
{
    r[B1] = pc_b1[g % npc];
    r[B2] = pc_b2[g % npc];
    if (has_a) { r[A1] = pc_a1[g % npc]; r[A2] = pc_a2[g % npc]; }
}

/* Switch at the end of every piece: if dt passes it, accumulate to the switch, apply no
 * event, switch the rates and draw a fresh dt. Exact by the memorylessness of the waiting time. */
static void run_drive(void)
{
    const long long ng = (long long)npc * (wperiods + periods);
    long long g = 0;
    double u = 0.0;
    reset_lattice();
    if (sc_leg) sc_leg_switch(0, 0.0);
    else place_second_class();
    set_rates(g);
    nxt = 0;
    for (;;) {
        double dt = draw_dt(), d = pc_d[g % npc];
        if (u + dt >= d) {
            accumulate(pstart(g) + u, fmin(pstart(g + 1), t_end));
            phase_acc(g, u, d);
            g++;
            u = 0.0;
            nxt = 0;
            if (g == ng) {
                while (nst && sblk < B) strobe_close();
                finish();
                return;
            }
            set_rates(g);
            if (sc_leg) sc_leg_switch(g, pstart(g));
            switches++;
            continue;
        }
        double t0 = pstart(g) + u;
        phase_acc(g, u, u + dt);
        u += dt;
        double t1 = pstart(g) + u;
        accumulate(t0, t1);
        step(t1);
    }
}

/* ---- statistics ---- */
static void bstats(const double *x, int n, double *m, double *e)
{
    double s = 0.0, s2 = 0.0;
    for (int k = 0; k < n; k++) s += x[k];
    *m = s / n;
    for (int k = 0; k < n; k++) s2 += (x[k] - *m) * (x[k] - *m);
    *e = (n > 1) ? sqrt(s2 / (n - 1) / n) : NAN;
}

static void rstats(const double *A, const double *w, int n, double *m, double *e)
{
    double sA = 0.0, sw = 0.0, se2 = 0.0;
    for (int k = 0; k < n; k++) { sA += A[k]; sw += w[k]; }
    *m = sA / sw;
    for (int k = 0; k < n; k++) se2 += (A[k] - *m * w[k]) * (A[k] - *m * w[k]);
    *e = (n > 1) ? sqrt(se2 * n / (n - 1)) / sw : NAN;
}

static double jack(const double *x, int n)
{
    double m = 0.0, s = 0.0;
    for (int k = 0; k < n; k++) m += x[k];
    m /= n;
    for (int k = 0; k < n; k++) s += (x[k] - m) * (x[k] - m);
    return sqrt(s * (n - 1) / n);
}

/* lobe areas of the closed curve (x_i, y_i): EXACT_2SPECIES E.3 */
static int lobes(const double *x, const double *y, int n, double *A, int *ci)
{
    int nc = 0;
    double cx[2] = {0, 0}, cy[2] = {0, 0};
    ci[0] = ci[1] = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double di = x[i] - y[i], dj = x[j] - y[j];
        if (di == 0.0 || di * dj < 0.0) {
            if (nc < 2) {
                double f = di / (di - dj);
                ci[nc] = i;
                cx[nc] = x[i] + f * (x[j] - x[i]);
                cy[nc] = y[i] + f * (y[j] - y[i]);
            }
            nc++;
        }
    }
    A[0] = A[1] = NAN;
    if (nc != 2) return nc;
    for (int l = 0; l < 2; l++) {
        int a = l, e = 1 - l, i = (ci[a] + 1) % n;
        double px = cx[a], py = cy[a], area = 0.0;
        for (;;) {
            area += px * y[i] - x[i] * py;
            px = x[i];
            py = y[i];
            if (i == ci[e]) break;
            i = (i + 1) % n;
        }
        area += px * cy[e] - cx[e] * py;
        area += cx[e] * cy[a] - cx[a] * cy[e];
        A[l] = 0.5 * area;
    }
    return 2;
}

/* phase means and variances, block `skip` left out; kind 0 stroboscopic, 1 binned */
static void pmeans(int kd, int skip, double *m[4])
{
    for (int i = 0; i < KP; i++) {
        double s[4] = {0, 0, 0, 0}, w = 0.0;
        for (int k = 0; k < B; k++) {
            if (k == skip) continue;
            const double *x = (kd == 0 ? st : bn) + 4 * ((size_t)k * KP + i);
            for (int q = 0; q < 4; q++) s[q] += x[q];
            w += (kd == 0) ? (double)per_blk : bt[(size_t)k * KP + i];
        }
        m[0][i] = s[0] / w;
        m[1][i] = s[1] / w;
        m[2][i] = s[2] / w - m[0][i] * m[0][i];
        m[3][i] = s[3] / w - m[1][i] * m[1][i];
    }
}

static int psummary(int kd, int skip, double *sp, double *A, int *ci)
{
    double *m[4], s = 0.0;
    for (int q = 0; q < 4; q++) m[q] = xcalloc(KP, sizeof(double));
    pmeans(kd, skip, m);
    for (int i = 0; i < KP; i++) s += m[2][i] + m[3][i];
    *sp = sqrt(s / KP);
    int nc = lobes(m[0], m[1], KP, A, ci);
    for (int q = 0; q < 4; q++) free(m[q]);
    return nc;
}

/* ---- output ---- */
static void header(FILE *f, int argc, char **argv)
{
    const char *in[3] = {"empty", "all1 (every site species 1)", "all2 (every site species 2)"};
    fprintf(f, "# program: tasep2.c (compact version), version 1.3\n# compiler: gcc %s\n"
               "# compile_flags: %s\n# command:", __VERSION__, TASEP_CFLAGS);
    for (int a = 0; a < argc; a++) fprintf(f, " %s", argv[a]);
    fprintf(f, "\n# model: two-species TASEP (bridge model), rules (a)-(g) of EXACT_2SPECIES.md Part 0\n");
    fprintf(f, "# N = %d\n", N);
    if (has_a) fprintf(f, "# alpha1, alpha2 = per schedule piece (positional values unused)\n");
    else fprintf(f, "# alpha1 = %.17g\n# alpha2 = %.17g\n", r[A1], r[A2]);
    if (drive) fprintf(f, "# beta1, beta2 = driven (positional values unused)\n");
    else fprintf(f, "# beta1 = %.17g\n# beta2 = %.17g\n", r[B1], r[B2]);
    fprintf(f, "# delta = %.17g\n# gamma1 = %.17g\n# gamma2 = %.17g\n", r[D], r[G1], r[G2]);
    fprintf(f, "# seed = %lu (init_genrand)\n# method = %s\n# init = %s\n", seed,
            naive ? "naive (uniformization, BKL_METHOD 9)" : "bkl", in[init]);
    fprintf(f, "# time unit: inverse bulk hop rate; 1 MCS = N^2 events (article)\n");
    fprintf(f, "# blocks = %d\n# series_points = %ld\n# cond = %d\n# config_hist = %d\n"
               "# profile_blocks = %d\n", B, K, cond, cfg_on, PB);
    if (sb)                                          /* v1.3 */
        fprintf(f, "# slow_bond = %d (bond %d-%d), rate factor r = %.17g on hop1, hop2, swap\n",
                sb, sb, sb + 1, sb_r);
    if (sc_leg)
        fprintf(f, "# sc_leg = 1: X1 put on the rightmost empty site at the start of piece 0 of every period, "
                   "removed at the start of piece 1 (x1 = 0 while absent)\n");
    else if (sc_k)
        fprintf(f, "# second_class = %d, X1 (value 3) at site %d%s%d at t = 0; rules NEWIDEAS "
                   "Part 0 (X1 0, 1 X1: gamma1; X1 2: delta; 0 X2, X2 2: gamma2; 1 X2, X1 X2: delta)\n",
                sc_k, sc_x1, sc_k == 2 ? ", X2 (value 4) at site " : "", sc_k == 2 ? sc_x2 : 0);
    if (drive && sched) {
        fprintf(f, "# mode = piecewise-constant drive schedule (--schedule): piece k lasts d_k "
                   "with exit rates beta1_k, beta2_k; t = 0 at the start of piece 1\n");
        fprintf(f, "# tau = %.17g\n# schedule_pieces = %d\n# schedule (%s) = ", tau_p, npc,
                has_a ? "d:beta1:beta2:alpha1:alpha2" : "d:beta1:beta2");
        for (int k = 0; k < npc; k++) {
            fprintf(f, "%s%.17g:%.17g:%.17g", k ? "," : "", pc_d[k], pc_b1[k], pc_b2[k]);
            if (has_a) fprintf(f, ":%.17g:%.17g", pc_a1[k], pc_a2[k]);
        }
        fprintf(f, "\n");
    } else if (telegraph) {                          /* v1.3 */
        fprintf(f, "# mode = telegraph drive (--telegraph): beta1 = beta0 - dbeta s, beta2 = beta0 "
                   "+ dbeta s, s = +-1 switched at Poisson times, mean dwell tau/2, s = +1 at t = 0; "
                   "positional beta1, beta2 unused\n");
        fprintf(f, "# beta0 = %.17g\n# dbeta = %.17g\n# tau = %.17g\n", beta0, dbeta, tau_p);
    } else if (drive) {
        fprintf(f, "# mode = square-wave drive: beta1 = beta0 - dbeta s(t), beta2 = beta0 + "
                   "dbeta s(t), s = +1 in the first half-period\n");
        fprintf(f, "# beta0 = %.17g\n# dbeta = %.17g\n# tau = %.17g\n", beta0, dbeta, tau_p);
    }
    if (drive) {
        fprintf(f, "# warm_periods = %ld\n# periods = %ld\n# periods_per_block = %ld\n",
                wperiods, periods, periods / B);
        fprintf(f, "# t_warm = %.17g (= warm_periods tau)\n# T = %.17g (= periods tau)\n",
                wperiods * tau_p, periods * tau_p);
        fprintf(f, "# phase_points = %d (t_i = i tau/%d, i = 0..%d)\n", KP, KP, KP - 1);
        fprintf(f, "# phase estimator (columns n1, n2, var1, var2; spread; areas) = "
                   "STROBOSCOPIC: instantaneous configuration at t_i, averaged over periods "
                   "(matches the exact Floquet P(t_i))\n");
        fprintf(f, "# phase estimator (columns *_bin) = BINNED: time-weighted average over "
                   "[t_i, t_i + tau/%d) (BKL_METHOD 6)\n", KP);
        fprintf(f, "# phase errors: std over blocks of whole periods / sqrt(blocks); spread "
                   "and areas: jackknife over blocks\n");
        if (nst > 0) {
            fprintf(f, "# strobe_times = ");
            for (int j = 0; j < nst; j++) fprintf(f, "%s%.17g", j ? "," : "", sto_t[j]);
            fprintf(f, " (instants within the period)\n# strobe estimator ([strobe_p]%s) = "
                       "instantaneous configuration at t_j of every measured period; errors: "
                       "blocks of whole periods\n", cond ? ", [strobe_cond]" : "");
        }
    } else {
        fprintf(f, "# mode = constant rates\n# t_warm = %.17g\n# T = %.17g\n", t_warm, T);
    }
    fprintf(f, "# convention: TIME-WEIGHTED averages over [t_warm, t_warm+T]; "
               "errors = std(block means)/sqrt(blocks)\n");
    if (snK > 0)
        fprintf(f, "# snapshots = %ld x %ld (%s)\n", snK, snM,
                drive ? "drive: t = j tau/K of the first M measured periods, M = 0 all"
                      : "steady: the series grid t_k = t_warm + k T/K, M unused");
    if (pprof)
        fprintf(f, "# phase_profile = 1 (rho_1(i), rho_2(i) at the stroboscopic points; "
                   "errors: blocks of whole periods)\n");
    if (flux_on) fprintf(f, "# flux = 1 (time and in1/out1/in2/out2 counts per state (n1, n2))\n");
}

static void write_steady(FILE *f)
{
    double *x = xcalloc(B, sizeof(double)), m, e, *q[8];
    for (int k = 0; k < 8; k++) q[k] = xcalloc(B, sizeof(double));
    for (int k = 0; k < B; k++) {
        double L = blen[k];
        q[0][k] = cnt_blk[OUT1][k] / L;
        q[1][k] = cnt_blk[IN1][k] / L;
        q[2][k] = cnt_blk[OUT2][k] / L;
        q[3][k] = cnt_blk[IN2][k] / L;
        q[4][k] = cnt_blk[4][k] / L;
        q[5][k] = cnt_blk[5][k] / L;
        for (int a = 0; a <= N; a++)
            for (int c = 0; a + c <= N; c++) {
                double p = HIST(hist_blk, k, a, c) / L;
                q[6][k] += a * p;
                q[7][k] += c * p;
            }
    }
    const char *nm[8] = {"J1_exit", "J1_entry", "J2_exit", "J2_entry", "J1_mid", "J2_mid",
                         "n1_mean", "n2_mean"};
    fprintf(f, "# [current] J = events / time; mid = bond %d\nquantity,mean,error\n", mid);
    for (int k = 0; k < 8; k++) {
        if ((k == 4 || k == 5) && mid == 0) continue;
        bstats(q[k], B, &m, &e);
        fprintf(f, "%s,%.17g,%.17g\n", nm[k], m, e);
    }
    for (int k = 0; k < B; k++) x[k] = q[6][k] - q[7][k];
    bstats(x, B, &m, &e);
    fprintf(f, "n1_minus_n2,%.17g,%.17g\n", m, e);

    fprintf(f, "# [profile]\ni,rho1,err1,rho2,err2\n");
    for (int i = 1; i <= N; i++) {
        double m1, e1;
        for (int k = 0; k < B; k++) x[k] = rho1_blk[(size_t)k * N + (i - 1)] / blen[k];
        bstats(x, B, &m1, &e1);
        for (int k = 0; k < B; k++) x[k] = rho2_blk[(size_t)k * N + (i - 1)] / blen[k];
        bstats(x, B, &m, &e);
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g\n", i, m1, e1, m, e);
    }
    for (int fold = 0; fold < 2; fold++) {
        fprintf(f, fold ? "# [p_folded] [p(n1,n2) + p(n2,n1)] / 2 (CP-symmetrised, normalised)\n"
                          "n1,n2,P,error\n"
                        : "# [p_joint] time-weighted p(n1,n2), reachable cells n1 + n2 <= N\n"
                          "n1,n2,P,error\n");
        for (int a = 0; a <= N; a++)
            for (int c = 0; a + c <= N; c++) {
                for (int k = 0; k < B; k++)
                    x[k] = fold ? 0.5 * (HIST(hist_blk, k, a, c) + HIST(hist_blk, k, c, a)) / blen[k]
                                : HIST(hist_blk, k, a, c) / blen[k];
                bstats(x, B, &m, &e);
                fprintf(f, "%d,%d,%.17g,%.17g\n", a, c, m, e);
            }
    }
    if (cfg_blk) {
        fprintf(f, "# [config] c = sum_i tau_i 3^(i-1)\nc,P,error\n");
        for (size_t c = 0; c < ncfg; c++) {
            for (int k = 0; k < B; k++) x[k] = cfg_blk[(size_t)k * ncfg + c] / blen[k];
            bstats(x, B, &m, &e);
            fprintf(f, "%zu,%.17g,%.17g\n", c, m, e);
        }
    }
    if (cond) {
        fprintf(f, "# [cond] rho_{n1}(i) = <[tau_i = 1] | n1, n1 > n2>, only n1 with nonzero "
                   "time\nn1,i,rho,error\n");
        double *A = xcalloc(B, sizeof(double)), *tn = xcalloc(B, sizeof(double));
        for (int a = 0; a <= N; a++) {
            double tot = 0.0;
            for (int k = 0; k < B; k++) {
                tn[k] = 0.0;
                for (int c = 0; c < a && a + c <= N; c++) tn[k] += HIST(hist_blk, k, a, c);
                tot += tn[k];
            }
            if (tot <= 0.0) continue;
            for (int i = 1; i <= N; i++) {
                for (int k = 0; k < B; k++) A[k] = c_blk[((size_t)k * (N + 1) + a) * N + (i - 1)];
                rstats(A, tn, B, &m, &e);
                fprintf(f, "%d,%d,%.17g,%.17g\n", a, i, m, e);
            }
        }
        free(A);
        free(tn);
    }
    fprintf(f, "# [blocks]\nb,t_start,length,J1_exit,J1_entry,J2_exit,J2_entry,n1_mean,n2_mean\n");
    for (int k = 0; k < B; k++)
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", k, bstart(k), blen[k],
                q[0][k], q[1][k], q[2][k], q[3][k], q[6][k], q[7][k]);
    if (PB > 0) {
        fprintf(f, "# [profile_blocks] %d equal-time blocks\nk,length", PB);
        for (int s = 1; s <= 2; s++)
            for (int i = 1; i <= N; i++) fprintf(f, ",rho%d_%d", s, i);
        if (p_hist)
            for (int a = 0; a <= N; a++)
                for (int c = 0; a + c <= N; c++) fprintf(f, ",p_%d_%d", a, c);
        fprintf(f, "\n");
        for (int k = 0; k < PB; k++) {
            double L = p_len[k];
            fprintf(f, "%d,%.17g", k, L);
            for (int i = 1; i <= N; i++) fprintf(f, ",%.12g", p_blk1[(size_t)k * N + i - 1] / L);
            for (int i = 1; i <= N; i++) fprintf(f, ",%.12g", p_blk2[(size_t)k * N + i - 1] / L);
            if (p_hist)
                for (int a = 0; a <= N; a++)
                    for (int c = 0; a + c <= N; c++) fprintf(f, ",%.12g", HIST(p_hist, k, a, c) / L);
            fprintf(f, "\n");
        }
    }
    if (K > 0 && ser_x1) {                           /* v1.3: X1, X2 positions */
        fprintf(f, "# [series] instantaneous n1, n2 and second-class positions x1, x2 "
                   "(0 = absent) at t_k = t_warm + k T/K\nt,n1,n2,x1,x2\n");
        for (long k = 0; k < K; k++)
            fprintf(f, "%.17g,%d,%d,%d,%d\n", t_warm + T * k / K, ser1[k], ser2[k], ser_x1[k], ser_x2[k]);
    } else if (K > 0) {
        fprintf(f, "# [series] instantaneous n1, n2 at t_k = t_warm + k T/K\nt,n1,n2\n");
        for (long k = 0; k < K; k++)
            fprintf(f, "%.17g,%d,%d\n", t_warm + T * k / K, ser1[k], ser2[k]);
    }
    free(x);
    for (int k = 0; k < 8; k++) free(q[k]);
}

static void write_phase(FILE *f)
{
    double *m[2][4], *jm[4], *x = xcalloc(B, sizeof(double)), mm, ee;
    double *jv = xcalloc((size_t)8 * KP * B, sizeof(double));
    for (int q = 0; q < 4; q++) {
        jm[q] = xcalloc(KP, sizeof(double));
        for (int k = 0; k < 2; k++) m[k][q] = xcalloc(KP, sizeof(double));
    }
    for (int k = 0; k < 2; k++) {
        pmeans(k, -1, m[k]);
        for (int s = 0; s < B; s++) {
            pmeans(k, s, jm);
            for (int q = 0; q < 4; q++)
                for (int i = 0; i < KP; i++) jv[(((size_t)k * 4 + q) * KP + i) * B + s] = jm[q][i];
        }
    }
    fprintf(f, "# [phase] t_i = i tau/%d; n1, n2, var1, var2: STROBOSCOPIC; *_bin: BINNED\n"
               "i,t,n1,n1_err,n2,n2_err,var1,var1_err,var2,var2_err,"
               "n1_bin,n1_bin_err,n2_bin,n2_bin_err,var1_bin,var2_bin\n", KP);
    for (int i = 0; i < KP; i++) {
        double err[2][4];
        for (int k = 0; k < 2; k++)
            for (int q = 0; q < 4; q++) {
                if (q < 2) {
                    for (int s = 0; s < B; s++)
                        x[s] = (k == 0 ? st : bn)[4 * ((size_t)s * KP + i) + q]
                               / (k == 0 ? (double)per_blk : bt[(size_t)s * KP + i]);
                    bstats(x, B, &mm, &ee);
                    err[k][q] = ee;
                } else {
                    err[k][q] = jack(jv + (((size_t)k * 4 + q) * KP + i) * B, B);
                }
            }
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,"
                   "%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                i, tau_p * i / KP, m[0][0][i], err[0][0], m[0][1][i], err[0][1], m[0][2][i],
                err[0][2], m[0][3][i], err[0][3], m[1][0][i], err[1][0], m[1][1][i], err[1][1],
                m[1][2][i], m[1][3][i]);
    }
    fprintf(f, "# [phase_summary] spread = sqrt(sum_i [var1 + var2] / %d); A1, A2 = signed "
               "lobe areas (EXACT_2SPECIES E.3); errors: jackknife over blocks\n"
               "estimator,spread,spread_err,A1,A1_err,A2,A2_err,crossings,cross_i1,cross_i2\n", KP);
    double *js = xcalloc(B, sizeof(double)), *ja1 = xcalloc(B, sizeof(double));
    double *ja2 = xcalloc(B, sizeof(double));
    for (int k = 0; k < 2; k++) {
        double sp, A[2], Aj[2];
        int ci[2], cj[2], ok = 1, nc = psummary(k, -1, &sp, A, ci);
        for (int s = 0; s < B; s++) {
            ok &= (psummary(k, s, &js[s], Aj, cj) == 2);
            ja1[s] = Aj[0];
            ja2[s] = Aj[1];
        }
        fprintf(f, "%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%d\n",
                k ? "binned" : "stroboscopic", sp, jack(js, B), A[0], ok ? jack(ja1, B) : NAN,
                A[1], ok ? jack(ja2, B) : NAN, nc, ci[0], ci[1]);
    }
    fprintf(f, "# [phase_blocks] stroboscopic block means of n1, n2 at every t_i\nb");
    for (int q = 1; q <= 2; q++)
        for (int i = 0; i < KP; i++) fprintf(f, ",n%d_%d", q, i);
    fprintf(f, "\n");
    for (int s = 0; s < B; s++) {
        fprintf(f, "%d", s);
        for (int q = 0; q < 2; q++)
            for (int i = 0; i < KP; i++)
                fprintf(f, ",%.12g", st[4 * ((size_t)s * KP + i) + q] / (double)per_blk);
        fprintf(f, "\n");
    }
    free(x); free(jv); free(js); free(ja1); free(ja2);
    for (int q = 0; q < 4; q++) {
        free(jm[q]);
        for (int k = 0; k < 2; k++) free(m[k][q]);
    }
}

/* strobe sections: block p = count / per_blk, error std/sqrt(B) from the kept sums;
 * conditioned profiles: ratio of sums, delta-method error as rstats */
static void write_strobe(FILE *f)
{
    double pbk = (double)per_blk;
    fprintf(f, "# [strobe_p] instantaneous (n1, n2) at the strobe time t_j of every measured "
               "period; P = count / periods; cells with count 0 omitted\n"
               "j,t,n1,n2,count,P,error\n");
    for (int j = 0; j < nst; j++)
        for (int a = 0; a <= N; a++)
            for (int c = 0; a + c <= N; c++) {
                size_t q = (size_t)j * G + (size_t)(N + 1) * a + c;
                double s = ss[q], var;
                if (s <= 0.0) continue;
                var = (ss2[q] - s * s / B) / (B - 1) / (pbk * pbk);
                fprintf(f, "%d,%.17g,%d,%d,%.0f,%.17g,%.17g\n", j, sto_t[j], a, c, s,
                        s / (B * pbk), (B > 1) ? sqrt(fmax(var, 0.0) / B) : NAN);
            }
    if (!cond) return;
    fprintf(f, "# [strobe_cond] rho_{n1}(i, t_j) = <[tau_i = 1] | n1, n1 > n2> at the instant "
               "t_j (instantaneous, not time-weighted); only n1 with samples\n"
               "j,t,n1,i,rho,error\n");
    for (int j = 0; j < nst; j++)
        for (int a = 0; a <= N; a++) {
            size_t q = (size_t)j * (N + 1) + a;
            if (cs[q] <= 0.0) continue;
            for (int i = 1; i <= N; i++) {
                size_t x = q * N + (i - 1);
                double rho = as[x] / cs[q];
                double se2 = as2[x] - 2.0 * rho * ax[x] + rho * rho * cs2[q];
                fprintf(f, "%d,%.17g,%d,%d,%.17g,%.17g\n", j, sto_t[j], a, i, rho,
                        (B > 1) ? sqrt(fmax(se2, 0.0) * B / (B - 1)) / cs[q] : NAN);
            }
        }
}

/* [snapshots]: t, n1, n2 and the configuration string tau_1 ... tau_N */
static void write_snapshots(FILE *f)
{
    fprintf(f, "# [snapshots] full configuration (species 0/1/2 on sites 1..N)\nt,n1,n2,config\n");
    for (long k = 0; k < sn_n; k++) {
        fprintf(f, "%.17g,%d,%d,", sn_t[k], sn_n1[k], sn_n2[k]);
        fwrite(sn_cfg + (size_t)k * N, 1, (size_t)N, f);
        fputc('\n', f);
    }
}

/* [phase_profile]: rho_s(i, t_j) at the stroboscopic points; error over the B blocks */
static void write_phase_profile(FILE *f)
{
    double *x = xcalloc(B, sizeof(double)), m1, e1, m2, e2;
    fprintf(f, "# [phase_profile] j,t,i: density of species 1 and 2 at site i at t_j = j tau/%d "
               "(STROBOSCOPIC)\nj,t,i,rho1,err1,rho2,err2\n", KP);
    for (int j = 0; j < KP; j++)
        for (int i = 1; i <= N; i++) {
            for (int bk = 0; bk < B; bk++) x[bk] = pp1[((size_t)bk * KP + j) * N + (i - 1)] / (double)per_blk;
            bstats(x, B, &m1, &e1);
            for (int bk = 0; bk < B; bk++) x[bk] = pp2[((size_t)bk * KP + j) * N + (i - 1)] / (double)per_blk;
            bstats(x, B, &m2, &e2);
            fprintf(f, "%d,%.17g,%d,%.17g,%.17g,%.17g,%.17g\n", j, tau_p * j / KP, i, m1, e1, m2, e2);
        }
    free(x);
}

/* [flux]: per state (n1, n2) with time > 0, the time and the counts of boundary events that
 * start from it, over the measuring window (drive: all phases) */
static void write_flux(FILE *f)
{
    fprintf(f, "# [flux] time in (n1, n2) and counts of events starting there; "
               "rates = count / time, currents = sum count / T\nn1,n2,time,in1,out1,in2,out2\n");
    for (int a = 0; a <= N; a++)
        for (int c = 0; a + c <= N; c++) {
            size_t q = (size_t)(N + 1) * a + c;
            if (!(fl_time[q] > 0.0)) continue;
            fprintf(f, "%d,%d,%.17g,%lld,%lld,%lld,%lld\n", a, c, fl_time[q], fl_cnt[0][q],
                    fl_cnt[1][q], fl_cnt[2][q], fl_cnt[3][q]);
        }
}

static void write_telegraph(FILE *f)
{
    fprintf(f, "# [telegraph_age] time-weighted means by drive state and age a since the last "
               "switch; bin j = [j, j+1) tau/20, bin %d = overflow; after t_warm\n"
               "state,bin,a_mid,time,n1_mean,n2_mean\n", TG_BINS);
    for (int s_ = 0; s_ < 2; s_++)
        for (int j = 0; j <= TG_BINS; j++) {
            double tt = Tg.bin_t[s_][j];
            fprintf(f, "%d,%d,%.10g,%.17g,%.17g,%.17g\n", s_, j, (j + 0.5) * tau_p / 20.0, tt,
                    tt > 0 ? Tg.bin_n1[s_][j] / tt : NAN, tt > 0 ? Tg.bin_n2[s_][j] / tt : NAN);
        }
    fprintf(f, "# [dwells] completed dwells ending after t_warm (integrals over the whole dwell)\n"
               "t_start,duration,state,int_n1,int_n2,n1_end,n2_end\n");
    for (long k = 0; k < Tg.n; k++)
        fprintf(f, "%.17g,%.17g,%d,%.17g,%.17g,%d,%d\n", Tg.d_t0[k], Tg.d_len[k], Tg.d_state[k],
                Tg.d_i1[k], Tg.d_i2[k], Tg.d_n1[k], Tg.d_n2[k]);
}

static void write_stats(FILE *f, double tf, double cpu)
{
    fprintf(f, "# [stats]\nquantity,value\nevents,%lld\n", events);
    if (attempts > 0) fprintf(f, "attempts,%lld\nrejected,%lld\n", attempts, rejected);
    if (switches > 0) fprintf(f, "switches,%lld\n", switches);
    fprintf(f, "MCS,%.17g\nt_final,%.17g\ncpu_seconds,%.6g\nevents_per_cpu_second,%.6g\n",
            (double)events / ((double)N * N), tf, cpu,
            cpu > 0 ? (double)(attempts > 0 ? attempts : events) / cpu : NAN);
}

/* ---- command line ---- */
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

/* numbers separated by `sep` (one separator per element, `last` after the final one);
 * returns the end of the parsed text, NULL on a syntax error */
static const char *numbers(const char *s, double *out, int n, char sep, char last)
{
    for (int k = 0; k < n; k++) {
        char *e;
        out[k] = strtod(s, &e);
        if (e == s || *e != (k < n - 1 ? sep : last)) return NULL;
        s = e + 1;
    }
    return s;
}

static int count_items(const char *s)
{
    int n = 1;
    for (; *s; s++) n += (*s == ',');
    return n;
}

/* --schedule spec "d:b1:b2,..." or "d:b1:b2:a1:a2,...": npc pieces (all pieces alike) */
static int parse_schedule(const char *s)
{
    int nf = 3, colons = 0;
    for (const char *c = s; *c && *c != ','; c++) colons += (*c == ':');
    if (colons == 4) nf = 5;
    npc = count_items(s);
    pc_d = xcalloc(npc, sizeof(double));
    pc_b1 = xcalloc(npc, sizeof(double));
    pc_b2 = xcalloc(npc, sizeof(double));
    if (nf == 5) {
        has_a = 1;
        pc_a1 = xcalloc(npc, sizeof(double));
        pc_a2 = xcalloc(npc, sizeof(double));
    }
    for (int k = 0; k < npc; k++) {
        double v[5];
        if (!(s = numbers(s, v, nf, ':', k < npc - 1 ? ',' : '\0'))) return 0;
        pc_d[k] = v[0];
        pc_b1[k] = v[1];
        pc_b2[k] = v[2];
        if (nf == 5) { pc_a1[k] = v[3]; pc_a2[k] = v[4]; }
    }
    return 1;
}

/* --drive = two pieces of tau/2 with s = +1, -1 ([YY] Eq. 1); offsets; validity */
static int make_schedule(void)
{
    if (!sched) {
        npc = 2;
        pc_d = xcalloc(2, sizeof(double));
        pc_b1 = xcalloc(2, sizeof(double));
        pc_b2 = xcalloc(2, sizeof(double));
        for (int k = 0; k < 2; k++) {
            double s = (k == 0) ? 1.0 : -1.0;
            pc_d[k] = tau_p / 2.0;
            pc_b1[k] = beta0 - dbeta * s;
            pc_b2[k] = beta0 + dbeta * s;
        }
    }
    int ok = npc >= 1;
    double off = 0.0;
    pc_off = xcalloc(npc, sizeof(double));
    eqp = 1;
    for (int k = 0; k < npc; k++) {
        pc_off[k] = off;
        off += pc_d[k];
        ok &= pc_d[k] > 0.0 && pc_b1[k] >= 0.0 && pc_b2[k] >= 0.0;
        if (has_a) ok &= pc_a1[k] >= 0.0 && pc_a2[k] >= 0.0;
        eqp &= (pc_d[k] == pc_d[0]);
    }
    ok &= fabs(off - tau_p) <= 1e-12 * tau_p;
    for (int j = 0; j < nst; j++) ok &= sto_t[j] >= 0.0 && sto_t[j] < tau_p;
    return ok;
}

static void parse(int argc, char **argv)
{
    if (argc < 10) usage();
    N = atoi(argv[1]);
    for (int k = 0; k < 5; k++) r[k] = atof(argv[2 + k]);   /* a1 a2 b1 b2 d */
    r[G1] = r[G2] = 1.0;
    t_warm = atof(argv[7]);
    T = atof(argv[8]);
    seed = strtoul(argv[9], NULL, 10);
    for (int a = 10; a < argc; a++) {
        const char *s = argv[a];
        int more = argc - a - 1;
        if (!strcmp(s, "--gamma1") && more >= 1) r[G1] = atof(argv[++a]);
        else if (!strcmp(s, "--gamma2") && more >= 1) r[G2] = atof(argv[++a]);
        else if (!strcmp(s, "--blocks") && more >= 1) B = atoi(argv[++a]);
        else if (!strcmp(s, "--drive") && more >= 3 && !drive) {
            drive = 1;
            beta0 = atof(argv[++a]);
            dbeta = atof(argv[++a]);
            tau_p = atof(argv[++a]);
        } else if (!strcmp(s, "--schedule") && more >= 2 && !drive) {
            drive = sched = 1;
            tau_p = atof(argv[++a]);
            if (!parse_schedule(argv[++a])) usage();
        } else if (!strcmp(s, "--strobe-times") && more >= 1) {
            nst = count_items(argv[++a]);
            sto_t = xcalloc(nst, sizeof(double));
            if (!numbers(argv[a], sto_t, nst, ',', '\0')) usage();
        } else if (!strcmp(s, "--periods") && more >= 1) periods = atol(argv[++a]);
        else if (!strcmp(s, "--warm-periods") && more >= 1) wperiods = atol(argv[++a]);
        else if (!strcmp(s, "--phase-bins") && more >= 1) KP = atoi(argv[++a]);
        else if (!strcmp(s, "--init") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "empty")) init = 0;
            else if (!strcmp(argv[a], "all1")) init = 1;
            else if (!strcmp(argv[a], "all2")) init = 2;
            else usage();
        } else if (!strcmp(s, "--method") && more >= 1) {
            a++;
            if (!strcmp(argv[a], "naive")) naive = 1;
            else if (strcmp(argv[a], "bkl")) usage();
        } else if (!strcmp(s, "--series") && more >= 1) K = atol(argv[++a]);
        else if (!strcmp(s, "--config-hist")) cfg_on = 1;
        else if (!strcmp(s, "--cond")) cond = 1;
        else if (!strcmp(s, "--profile-blocks") && more >= 1) PB = atoi(argv[++a]);
        else if (!strcmp(s, "--snapshots") && more >= 2) { snK = atol(argv[a + 1]); snM = atol(argv[a + 2]); a += 2; }
        else if (!strcmp(s, "--phase-profile")) pprof = 1;
        else if (!strcmp(s, "--flux")) flux_on = 1;
        else if (!strcmp(s, "--out") && more >= 1) outname = argv[++a];
        else if (!strcmp(s, "--telegraph") && more >= 3 && !drive) {      /* v1.3 */
            telegraph = 1;
            beta0 = atof(argv[++a]);
            dbeta = atof(argv[++a]);
            tau_p = atof(argv[++a]);
        } else if (!strcmp(s, "--slow-bond") && more >= 2) {
            sb = atoi(argv[++a]);
            sb_r = atof(argv[++a]);
        } else if (!strcmp(s, "--sc-leg")) {
            sc_leg = 1;
            sc_k = 1;
            sc_x1 = 1;                                  /* placeholder; position set per leg */
        } else if (!strcmp(s, "--second-class") && more >= 2) {
            sc_k = atoi(argv[++a]);
            sc_x1 = atoi(argv[++a]);
            if (sc_k == 2) {
                if (more < 3) usage();
                sc_x2 = atoi(argv[++a]);
            }
        }
        else usage();
    }
    int bad = N < 1 || B < 1 || K < 0 || PB < 0 || !(r[A1] + r[A2] > 0.0);
    bad |= r[A1] < 0 || r[A2] < 0 || r[D] < 0 || r[G1] < 0 || r[G2] < 0;
    if (drive)
        bad |= !(tau_p > 0.0) || periods < 1 || wperiods < 0 || periods % B != 0 || KP < 2
               || KP % 2 != 0 || (!sched && !(beta0 - fabs(dbeta) >= 0.0)) || !make_schedule();
    else
        bad |= !(T > 0.0) || t_warm < 0.0 || r[B1] < 0 || r[B2] < 0 || nst > 0;
    if (telegraph)                                      /* v1.3 checks */
        bad |= drive || !(tau_p > 0.0) || !(beta0 - fabs(dbeta) >= 0.0);
    if (sb) bad |= sb < 1 || sb >= N || !(sb_r > 0.0) || (naive && sb_r > 1.0);
    if (sb && sb_r == 1.0) sb = 0;                      /* r = 1: option off */
    if (sc_k) {
        bad |= sc_k < 1 || sc_k > 2 || cfg_on || sc_x1 < 1 || sc_x1 > N || naive;
        bad |= sc_leg && (!drive || sc_k != 1);
        if (sc_k == 2) bad |= sc_x2 < 1 || sc_x2 > N || sc_x2 == sc_x1;
    }
    sc_on = sc_k > 0;
    bad |= snK < 0 || snM < 0 || (pprof && !drive);
    if (snK > 0 && !bad) {              /* B.2: refuse K M N > 4e8 characters */
        double m = drive ? (snM > 0 ? (double)snM : (double)periods) : 1.0;
        if ((double)snK * m * N > 4e8) {
            fprintf(stderr, "snapshots: K*M*N = %.3g exceeds 4e8 characters\n", (double)snK * m * N);
            exit(1);
        }
    }
    if ((cfg_on && N > CFG_MAX_N) || bad) {
        fprintf(stderr, "invalid parameters (drive: periods must be a multiple of blocks; "
                        "schedule: pieces > 0 summing to tau; strobe times in [0, tau) and "
                        "only with a drive; config-hist: N <= %d)\n", CFG_MAX_N);
        usage();
    }
}

/* per piece k: first phase point i0 = ceil(off_k / w) (snapped to the grid within 1e-9, so
 * the square wave keeps u_i = (i - i0) w), overlapped bins, and its instants sorted by time */
static void make_instants(void)
{
    f_first = xcalloc(npc + 1, sizeof(int));
    f_shift = xcalloc(npc, sizeof(double));
    bin_lo = xcalloc(npc, sizeof(int));
    bin_hi = xcalloc(npc, sizeof(int));
    n_inst = xcalloc(npc, sizeof(int));
    inst_u = xcalloc(npc, sizeof(double *));
    inst_id = xcalloc(npc, sizeof(int *));
    for (int k = 0; k < npc; k++) {
        double q = pc_off[k] / w_bin, n = floor(q + 0.5);
        if (fabs(q - n) <= 1e-9 * fmax(1.0, q)) f_first[k] = (int)n;
        else {
            f_first[k] = (int)ceil(q);
            f_shift[k] = f_first[k] * w_bin - pc_off[k];
        }
        if (f_first[k] > KP) f_first[k] = KP;
    }
    f_first[npc] = KP;
    for (int k = 0; k < npc; k++) {
        int i0 = f_first[k], i1 = f_first[k + 1], n = 0;
        bin_lo[k] = (f_shift[k] > 0.0) ? i0 - 1 : i0;
        bin_hi[k] = (i1 - 1 > bin_lo[k]) ? i1 - 1 : bin_lo[k];
        int n_sn = 0;
        for (long j = 0; j < snK; j++) {
            double t = (double)j * tau_p / (double)snK;
            n_sn += (t >= pc_off[k] && (k == npc - 1 || t < pc_off[k + 1]));
        }
        inst_u[k] = xcalloc((size_t)(i1 - i0) + nst + n_sn, sizeof(double));
        inst_id[k] = xcalloc((size_t)(i1 - i0) + nst + n_sn, sizeof(int));
        for (int m = 0; m < i1 - i0; m++, n++) {
            inst_u[k][n] = m * w_bin + f_shift[k];
            inst_id[k][n] = i0 + m;
        }
        for (int j = 0; j < nst; j++) {
            double t = sto_t[j], u = t - pc_off[k];
            if (!(t >= pc_off[k] && (k == npc - 1 || t < pc_off[k + 1]))) continue;
            if (!(u < pc_d[k])) { fprintf(stderr, "strobe time %g outside the schedule\n", t); exit(1); }
            int a = n++;
            for (; a > 0 && inst_u[k][a - 1] > u; a--) {
                inst_u[k][a] = inst_u[k][a - 1];
                inst_id[k][a] = inst_id[k][a - 1];
            }
            inst_u[k][a] = u;
            inst_id[k][a] = -1 - j;
        }
        for (long j = 0; j < snK; j++) {                      /* snapshot instants, B.2 */
            double t = (double)j * tau_p / (double)snK, u = t - pc_off[k];
            if (!(t >= pc_off[k] && (k == npc - 1 || t < pc_off[k + 1]))) continue;
            int a = n++;
            for (; a > 0 && inst_u[k][a - 1] > u; a--) {
                inst_u[k][a] = inst_u[k][a - 1];
                inst_id[k][a] = inst_id[k][a - 1];
            }
            inst_u[k][a] = u;
            inst_id[k][a] = SNAP_ID0 - (int)j;
        }
        n_inst[k] = n;
    }
}

static void allocate(void)
{
    G = (N + 1) * (N + 1);
    tau = xcalloc((size_t)N + 2, sizeof(int));
    kind = xcalloc((size_t)N + 1, sizeof(int));
    pos = xcalloc((size_t)N + 1, sizeof(int));
    for (int k = 0; k < 3; k++) list[k] = xcalloc(N, sizeof(int));
    for (int i = 1; i <= N && i <= CFG_MAX_N; i++) pow3[i] = (i == 1) ? 1 : 3 * pow3[i - 1];
    if (drive) { t_warm = wperiods * tau_p; T = periods * tau_p; }
    t_end = t_warm + T;
    last = xcalloc((size_t)N + 1, sizeof(double));
    acc1 = xcalloc((size_t)N + 1, sizeof(double));
    acc2 = xcalloc((size_t)N + 1, sizeof(double));
    rho1_blk = xcalloc((size_t)B * N, sizeof(double));
    rho2_blk = xcalloc((size_t)B * N, sizeof(double));
    hist_blk = xcalloc((size_t)B * G, sizeof(double));
    if (N <= CFG_MAX_N)
        for (int i = 0; i < N; i++) ncfg *= 3;
    if (cfg_on) cfg_blk = xcalloc((size_t)B * ncfg, sizeof(double));
    blen = xcalloc(B, sizeof(double));
    for (int k = 0; k < 6; k++) cnt_blk[k] = xcalloc(B, sizeof(long long));
    mid = N / 2;
    if (cond) {
        c_last = xcalloc((size_t)N + 1, sizeof(double));
        c_acc = xcalloc((size_t)(N + 1) * N, sizeof(double));
        c_blk = xcalloc((size_t)B * (N + 1) * N, sizeof(double));
    }
    if (K > 0) {
        ser1 = xcalloc(K, sizeof(int));
        ser2 = xcalloc(K, sizeof(int));
        if (sc_k > 0) { ser_x1 = xcalloc(K, sizeof(int)); ser_x2 = xcalloc(K, sizeof(int)); }
    }
    if (PB > 0) {
        p_last = xcalloc((size_t)N + 1, sizeof(double));
        p_acc1 = xcalloc((size_t)N + 1, sizeof(double));
        p_acc2 = xcalloc((size_t)N + 1, sizeof(double));
        p_blk1 = xcalloc((size_t)PB * N, sizeof(double));
        p_blk2 = xcalloc((size_t)PB * N, sizeof(double));
        p_len = xcalloc(PB, sizeof(double));
        if (N <= 8) p_hist = xcalloc((size_t)PB * G, sizeof(double));
    }
    if (flux_on) {
        fl_time = xcalloc(G, sizeof(double));
        for (int k = 0; k < 4; k++) fl_cnt[k] = xcalloc(G, sizeof(long long));
    }
    if (snK > 0) {
        sn_T = drive ? tau_p : T;
        snM_eff = drive ? (snM > 0 ? snM : periods) : 1;
        sn_cap = snK * snM_eff;
        sn_t = xcalloc(sn_cap, sizeof(double));
        sn_n1 = xcalloc(sn_cap, sizeof(int));
        sn_n2 = xcalloc(sn_cap, sizeof(int));
        sn_cfg = xcalloc((size_t)sn_cap * N, sizeof(char));
    }
    if (drive && pprof) {
        pp1 = xcalloc((size_t)B * KP * N, sizeof(double));
        pp2 = xcalloc((size_t)B * KP * N, sizeof(double));
    }
    if (drive) {
        per_blk = periods / B;
        w_bin = tau_p / KP;
        st = xcalloc((size_t)B * KP * 4, sizeof(double));
        bn = xcalloc((size_t)B * KP * 4, sizeof(double));
        bt = xcalloc((size_t)B * KP, sizeof(double));
        make_instants();
        if (nst) {
            size_t n = (size_t)nst * G, rows = (size_t)nst * (N + 1);
            sc = xcalloc(n, sizeof(double));
            ss = xcalloc(n, sizeof(double));
            ss2 = xcalloc(n, sizeof(double));
            if (cond) {
                cc = xcalloc(rows, sizeof(double));
                cs = xcalloc(rows, sizeof(double));
                cs2 = xcalloc(rows, sizeof(double));
                ac = xcalloc(rows * N, sizeof(double));
                as = xcalloc(rows * N, sizeof(double));
                as2 = xcalloc(rows * N, sizeof(double));
                ax = xcalloc(rows * N, sizeof(double));
            }
        }
    }
}

int main(int argc, char **argv)
{
    parse(argc, argv);
    allocate();
    init_genrand(seed);
    clock_t c0 = clock();
    FILE *f = outname ? fopen(outname, "w") : stdout;
    if (!f) { fprintf(stderr, "cannot open %s\n", outname); return 2; }
    header(f, argc, argv);
    if (drive) run_drive();
    else if (telegraph) { tele_alloc(); run_telegraph(); }
    else run_steady();
    double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
    write_steady(f);
    if (drive) write_phase(f);
    if (drive && nst) write_strobe(f);
    if (snK > 0) write_snapshots(f);
    if (pprof) write_phase_profile(f);
    if (flux_on) write_flux(f);
    if (telegraph) write_telegraph(f);
    write_stats(f, t_end, cpu);
    if (f != stdout) fclose(f);
    fprintf(stderr, "tasep2: %lld events, %.3g s CPU\n", events, cpu);
    return 0;
}
