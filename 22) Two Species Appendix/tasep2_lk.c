/* tasep2_lk.c - two-species TASEP (bridge model) with Langmuir kinetics and a square-wave
 * exit-rate drive; rejection-free BKL kinetic Monte Carlo. Stage 22, item 27
 * (APPENDIX_2SPECIES.md A.3, B.3). Version 1.0.
 *
 * Usage:
 *   tasep2_lk N alpha1 alpha2 beta0 dbeta tau delta omegaA omegaD W P B seed out.csv
 *     tau > 0 : drive beta1 = beta0 - dbeta s(t), beta2 = beta0 + dbeta s(t), s = +1 in the
 *               first half-period; W warm periods, P measured periods in B blocks (P % B == 0)
 *     tau = 0 : static (beta1 = beta2 = beta0); W = warm-up time, P = measuring time, B blocks
 *
 * Model (rules (a)-(g) of EXACT_2SPECIES.md Part 0, gamma1 = gamma2 = 1, plus Langmuir):
 *   (a) 0 -> 1 at site 1, rate alpha1      (b) 0 -> 2 at site N, rate alpha2
 *   (c) 1 -> 0 at site N, rate beta1       (d) 2 -> 0 at site 1, rate beta2
 *   (e) 12 -> 21, rate delta   (f) 10 -> 01, rate 1   (g) 02 -> 20, rate 1
 *   (h) attachment  0 -> 1 and 0 -> 2 at every site, rate omegaA each
 *   (i) detachment  1 -> 0 and 2 -> 0 at every site, rate omegaD
 *   Mesoscopic scaling is done by the caller: omega = Omega / N.
 * Time unit: inverse bulk hop rate. Switch rule (project rules section 3): if t + dt passes the
 * next switch, apply no event, set t to the switch and draw a new dt.
 * Random numbers: Mersenne Twister mt19937ar (genrand_res53), never rand().
 *
 * Output (CSV, '#' header with all parameters):
 *   [current]      J1_exit, J2_exit, J1_entry, J2_entry, n1, n2 (time-weighted), mean and error
 *   [profile]      time-weighted rho1(i), rho2(i) with errors
 *   [phase_blocks] (driven) per block: stroboscopic means of n1, n2, n1^2, n2^2 at t_i = i tau/100
 *   [stats]        events, attachments, detachments, switches, CPU time
 * Errors: std(block means)/sqrt(B).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "mt19937ar.h"

#define VERSION "1.0"
#define K 100                               /* phase points t_i = i tau / K */

/* ---------- index sets with O(1) insert/remove (swap with the last element) ---------- */
typedef struct { int *item, *pos, n; } Set;  /* pos[x] = index of x in item[], -1 if absent */

static void set_init(Set *s, int size)
{
    s->item = malloc(size * sizeof(int));
    s->pos = malloc(size * sizeof(int));
    s->n = 0;
    for (int i = 0; i < size; i++) s->pos[i] = -1;
}
static void set_add(Set *s, int x)
{
    if (s->pos[x] >= 0) return;
    s->pos[x] = s->n;
    s->item[s->n++] = x;
}
static void set_del(Set *s, int x)
{
    int p = s->pos[x];
    if (p < 0) return;
    int last = s->item[--s->n];
    s->item[p] = last;
    s->pos[last] = p;
    s->pos[x] = -1;
}

/* ---------- lattice ---------- */
enum { B_HOP1, B_HOP2, B_SWAP, NB };         /* bond classes (f), (g), (e) */
enum { S_EMPTY, S_ONE, S_TWO, NS };          /* site classes = site content */

typedef struct {
    int N;
    int *c;                                  /* c[i] = 0, 1, 2 for site i = 0..N-1 */
    Set bond[NB];                            /* bond b = (b, b+1), b = 0..N-2 */
    Set site[NS];
} Lattice;

static int bond_kind(const Lattice *L, int b)
{
    int l = L->c[b], r = L->c[b + 1];
    if (l == 1 && r == 0) return B_HOP1;
    if (l == 0 && r == 2) return B_HOP2;
    if (l == 1 && r == 2) return B_SWAP;
    return -1;
}

static void update_bond(Lattice *L, int b)   /* re-file bond b after a change */
{
    if (b < 0 || b > L->N - 2) return;
    for (int k = 0; k < NB; k++) set_del(&L->bond[k], b);
    int k = bond_kind(L, b);
    if (k >= 0) set_add(&L->bond[k], b);
}

static void set_site(Lattice *L, int i, int v)   /* change site i and its two bonds */
{
    set_del(&L->site[L->c[i]], i);
    L->c[i] = v;
    set_add(&L->site[v], i);
    update_bond(L, i - 1);
    update_bond(L, i);
}

/* ---------- rates ---------- */
typedef struct { double a1, a2, b1, b2, delta, wA, wD; } Rates;

/* channel rates: 0..2 bond classes, 3 attach, 4 detach-1, 5 detach-2, 6..9 boundaries (a)-(d) */
#define NCH 10
static double channels(const Lattice *L, const Rates *r, double *w)
{
    int N = L->N;
    w[0] = L->bond[B_HOP1].n;                /* gamma1 = 1 */
    w[1] = L->bond[B_HOP2].n;                /* gamma2 = 1 */
    w[2] = r->delta * L->bond[B_SWAP].n;
    w[3] = 2.0 * r->wA * L->site[S_EMPTY].n; /* (h): either species */
    w[4] = r->wD * L->site[S_ONE].n;         /* (i) */
    w[5] = r->wD * L->site[S_TWO].n;
    w[6] = L->c[0] == 0 ? r->a1 : 0.0;       /* (a) */
    w[7] = L->c[N - 1] == 0 ? r->a2 : 0.0;   /* (b) */
    w[8] = L->c[N - 1] == 1 ? r->b1 : 0.0;   /* (c) */
    w[9] = L->c[0] == 2 ? r->b2 : 0.0;       /* (d) */
    double R = 0.0;
    for (int k = 0; k < NCH; k++) R += w[k];
    return R;
}

static int pick(const Set *s)                /* uniform element of a non-empty set */
{
    int j = (int)(genrand_res53() * s->n);
    return s->item[j < s->n ? j : s->n - 1];
}

/* apply one event of channel k; counts exits/entries; returns nothing */
typedef struct { long long ev, att, det, sw, out1, out2, in1, in2; } Counts;

static void apply(Lattice *L, int k, Counts *C)
{
    int N = L->N, b, i;
    switch (k) {
    case 0: b = pick(&L->bond[B_HOP1]); set_site(L, b, 0); set_site(L, b + 1, 1); break;
    case 1: b = pick(&L->bond[B_HOP2]); set_site(L, b + 1, 0); set_site(L, b, 2); break;
    case 2: b = pick(&L->bond[B_SWAP]); set_site(L, b, 2); set_site(L, b + 1, 1); break;
    case 3: i = pick(&L->site[S_EMPTY]); set_site(L, i, genrand_res53() < 0.5 ? 1 : 2); C->att++; break;
    case 4: i = pick(&L->site[S_ONE]); set_site(L, i, 0); C->det++; break;
    case 5: i = pick(&L->site[S_TWO]); set_site(L, i, 0); C->det++; break;
    case 6: set_site(L, 0, 1); C->in1++; break;
    case 7: set_site(L, N - 1, 2); C->in2++; break;
    case 8: set_site(L, N - 1, 0); C->out1++; break;
    case 9: set_site(L, 0, 0); C->out2++; break;
    }
    C->ev++;
}

/* ---------- block accumulators ---------- */
typedef struct {
    double time, out1, out2, in1, in2, n1t, n2t;   /* time integrals and counts */
    double *rho1, *rho2;                            /* time-integrated occupations */
    double s1[K], s2[K], q1[K], q2[K];              /* stroboscopic sums */
    long nper;                                      /* periods sampled */
} Block;

static void accumulate(Block *bk, const Lattice *L, double dt)   /* old configuration for dt */
{
    int n1 = L->site[S_ONE].n, n2 = L->site[S_TWO].n;
    bk->time += dt;
    bk->n1t += n1 * dt;
    bk->n2t += n2 * dt;
    for (int i = 0; i < L->N; i++) {
        if (L->c[i] == 1) bk->rho1[i] += dt;
        else if (L->c[i] == 2) bk->rho2[i] += dt;
    }
}

static void mean_err(const double *x, int B, double *m, double *e)
{
    double s = 0, q = 0;
    for (int b = 0; b < B; b++) s += x[b];
    *m = s / B;
    for (int b = 0; b < B; b++) q += (x[b] - *m) * (x[b] - *m);
    *e = B > 1 ? sqrt(q / (B - 1) / B) : 0.0;
}

int main(int argc, char **argv)
{
    if (argc != 15) {
        fprintf(stderr, "usage: tasep2_lk N alpha1 alpha2 beta0 dbeta tau delta omegaA omegaD W P B seed out.csv\n");
        return 1;
    }
    int N = atoi(argv[1]);
    Rates r = {atof(argv[2]), atof(argv[3]), 0, 0, atof(argv[7]), atof(argv[8]), atof(argv[9])};
    double beta0 = atof(argv[4]), dbeta = atof(argv[5]), tau = atof(argv[6]);
    double W = atof(argv[10]), P = atof(argv[11]);
    int B = atoi(argv[12]);
    unsigned long seed = strtoul(argv[13], NULL, 10);
    const char *out = argv[14];
    int driven = tau > 0.0;
    long Pp = (long)P;
    if (N < 2 || B < 2 || (driven && (Pp % B != 0 || Pp <= 0))) {
        fprintf(stderr, "tasep2_lk: need N >= 2, B >= 2 and (driven) P a positive multiple of B\n");
        return 1;
    }
    init_genrand(seed);
    clock_t c0 = clock();

    /* lattice: empty initial configuration */
    Lattice L;
    L.N = N;
    L.c = calloc(N, sizeof(int));
    for (int k = 0; k < NB; k++) set_init(&L.bond[k], N);
    for (int k = 0; k < NS; k++) set_init(&L.site[k], N);
    for (int i = 0; i < N; i++) set_add(&L.site[S_EMPTY], i);

    Block *blk = calloc(B, sizeof(Block));
    for (int b = 0; b < B; b++) {
        blk[b].rho1 = calloc(N, sizeof(double));
        blk[b].rho2 = calloc(N, sizeof(double));
    }
    Counts C = {0};

    /* time line: warm-up [0, t_meas), measurement [t_meas, t_end) */
    double t_meas = driven ? W * tau : W;
    double t_end = t_meas + (driven ? Pp * tau : P);
    double blen = (t_end - t_meas) / B;
    double t = 0.0, w[NCH];
    long next_sample = 0;                        /* global index k*K + i of the next phase point */
    double next_switch = driven ? 0.5 * tau : INFINITY;
    int sgn = 1;                                 /* s(t) */
    r.b1 = driven ? beta0 - dbeta : beta0;
    r.b2 = driven ? beta0 + dbeta : beta0;

    while (t < t_end) {
        double R = channels(&L, &r, w);
        double dt = -log(1.0 - genrand_res53()) / R;   /* u in (0,1]  (BKL_METHOD 2) */
        int at_switch = t + dt > next_switch;
        double t_new = at_switch ? next_switch : t + dt;
        if (t_new > t_end) t_new = t_end;
        /* stroboscopic samples in [t, t_new): configuration = current one */
        if (driven) {
            for (;;) {
                double ts = (double)next_sample * tau / K;
                if (ts >= t_new) break;
                if (ts >= t_meas) {
                    int b = (int)((ts - t_meas) / blen);
                    if (b >= B) b = B - 1;
                    int i = (int)(next_sample % K);
                    double n1 = L.site[S_ONE].n, n2 = L.site[S_TWO].n;
                    blk[b].s1[i] += n1; blk[b].s2[i] += n2;
                    blk[b].q1[i] += n1 * n1; blk[b].q2[i] += n2 * n2;
                    if (i == 0) blk[b].nper++;
                }
                next_sample++;
            }
        }
        /* time-weighted accumulation over the measured part of [t, t_new) */
        double a = t, e = t_new;
        while (a < e) {
            if (a < t_meas) { a = t_meas < e ? t_meas : e; continue; }
            int b = (int)((a - t_meas) / blen);
            if (b >= B) b = B - 1;
            double bend = b == B - 1 ? t_end : t_meas + (b + 1) * blen;
            double seg = (e < bend ? e : bend) - a;
            accumulate(&blk[b], &L, seg);
            a += seg;
        }
        if (t_new >= t_end) { t = t_end; break; }
        t = t_new;
        if (at_switch) {                         /* no event at the switch */
            sgn = -sgn;
            r.b1 = beta0 - dbeta * sgn;
            r.b2 = beta0 + dbeta * sgn;
            next_switch += 0.5 * tau;
            C.sw++;
            continue;
        }
        /* choose the channel, then apply */
        double u = genrand_res53() * R, acc = 0.0;
        int k = 0;
        for (; k < NCH - 1; k++) { acc += w[k]; if (u < acc) break; }
        while (w[k] == 0.0) k--;                 /* guard against round-off at the end */
        Counts before = C;
        apply(&L, k, &C);
        if (t >= t_meas) {
            int b = (int)((t - t_meas) / blen);
            if (b >= B) b = B - 1;
            blk[b].out1 += C.out1 - before.out1; blk[b].out2 += C.out2 - before.out2;
            blk[b].in1 += C.in1 - before.in1;    blk[b].in2 += C.in2 - before.in2;
        }
    }
    double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;

    /* ---------- output ---------- */
    FILE *f = fopen(out, "w");
    if (!f) { perror(out); return 1; }
    fprintf(f, "# program: tasep2_lk.c, version %s\n# command:", VERSION);
    for (int i = 0; i < argc; i++) fprintf(f, " %s", argv[i]);
    fprintf(f, "\n# model: bridge model rules (a)-(g) + Langmuir attach omegaA (each species), detach omegaD\n");
    fprintf(f, "# N = %d\n# alpha1 = %.17g\n# alpha2 = %.17g\n# beta0 = %.17g\n# dbeta = %.17g\n"
               "# tau = %.17g\n# delta = %.17g\n# omegaA = %.17g\n# omegaD = %.17g\n# gamma1 = gamma2 = 1\n",
            N, r.a1, r.a2, beta0, dbeta, tau, r.delta, r.wA, r.wD);
    fprintf(f, "# mode = %s\n# warm = %.17g %s\n# measure = %.17g %s\n# blocks = %d\n",
            driven ? "square-wave drive" : "static", W, driven ? "periods" : "time",
            P, driven ? "periods" : "time", B);
    fprintf(f, "# seed = %lu (init_genrand, mt19937ar)\n# init = empty\n# errors = std(block means)/sqrt(blocks)\n", seed);
    fprintf(f, "# phase points = %d (t_i = i tau/%d, stroboscopic)\n", K, K);

    double *x = malloc(B * sizeof(double)), m, er;
    fprintf(f, "# [current]\nquantity,mean,error\n");
    const char *nm[6] = {"J1_exit", "J2_exit", "J1_entry", "J2_entry", "n1", "n2"};
    for (int q = 0; q < 6; q++) {
        for (int b = 0; b < B; b++) {
            double v[6] = {blk[b].out1, blk[b].out2, blk[b].in1, blk[b].in2, blk[b].n1t, blk[b].n2t};
            x[b] = v[q] / blk[b].time;
        }
        mean_err(x, B, &m, &er);
        fprintf(f, "%s,%.17g,%.17g\n", nm[q], m, er);
    }
    fprintf(f, "# [profile]\ni,rho1,err1,rho2,err2\n");
    for (int i = 0; i < N; i++) {
        double m2, e2;
        for (int b = 0; b < B; b++) x[b] = blk[b].rho1[i] / blk[b].time;
        mean_err(x, B, &m, &er);
        for (int b = 0; b < B; b++) x[b] = blk[b].rho2[i] / blk[b].time;
        mean_err(x, B, &m2, &e2);
        fprintf(f, "%d,%.17g,%.17g,%.17g,%.17g\n", i + 1, m, er, m2, e2);
    }
    if (driven) {
        fprintf(f, "# [phase_blocks] per block: periods, then means of n1, n2, n1^2, n2^2 at t_i\nb,periods");
        const char *pre[4] = {"n1", "n2", "q1", "q2"};
        for (int q = 0; q < 4; q++) for (int i = 0; i < K; i++) fprintf(f, ",%s_%d", pre[q], i);
        fprintf(f, "\n");
        for (int b = 0; b < B; b++) {
            double np = (double)blk[b].nper;
            fprintf(f, "%d,%ld", b, blk[b].nper);
            double *arr[4] = {blk[b].s1, blk[b].s2, blk[b].q1, blk[b].q2};
            for (int q = 0; q < 4; q++) for (int i = 0; i < K; i++) fprintf(f, ",%.10g", arr[q][i] / np);
            fprintf(f, "\n");
        }
    }
    fprintf(f, "# [stats]\nquantity,value\nevents,%lld\nattachments,%lld\ndetachments,%lld\nswitches,%lld\n"
               "t_final,%.17g\ncpu_seconds,%g\n", C.ev, C.att, C.det, C.sw, t, cpu);
    fclose(f);
    printf("tasep2_lk: %lld events, %.3f s CPU\n", C.ev, cpu);
    return 0;
}
