/* Apples-to-apples C11 baseline for bench/stoch (exact SplitMix64, Xoshiro256**, 256-layer 53-bit Ziggurat,
 * 4-D correlated GBM/OU Milstein, Gibson-Bruck O(log M) 200-reaction sparse cascade, and OU first-passage MC).
 * Compile: gcc -O3 -march=native -ffp-contract=off -Wall -Wextra -Werror -std=c11 baseline.c -lm -lpthread -o c_arm
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static int64_t quant(double x, double scale) {
    double y = x * scale;
    return (int64_t)(y < 0.0 ? y - 0.5 : y + 0.5);
}

static inline uint64_t sm64_mix(uint64_t z) {
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct {
    uint64_t s[4];
} Rng;

static inline void rng_seed(Rng *r, int64_t seed, int64_t stream) {
    const uint64_t gamma = 0x9E3779B97F4A7C15ULL;
    uint64_t m0 = sm64_mix((uint64_t)seed + gamma);
    uint64_t st = sm64_mix(m0 ^ ((uint64_t)stream + gamma));
    for (int i = 0; i < 4; i++) {
        st += gamma;
        r->s[i] = sm64_mix(st);
    }
    if ((r->s[0] | r->s[1] | r->s[2] | r->s[3]) == 0ULL) {
        r->s[0] = 1ULL;
    }
}

static inline uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_next(Rng *r) {
    uint64_t res = rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = rotl64(r->s[3], 45);
    return res;
}

static inline double u01(uint64_t w) {
    return (double)(w >> 11) * 1.1102230246251565e-16;
}

static inline double u01_pos(uint64_t w) {
    return (double)((w >> 11) + 1ULL) * 1.1102230246251565e-16;
}

typedef struct {
    uint64_t ki[256];
    double wi[256];
    double fi[257];
} ZigTables;

static void zig_init(ZigTables *zt) {
    const double r_cut = 3.6541528853610092;
    const double v_area = 0.0049286732339746484;
    double xs[257];
    double fr = exp(-0.5 * r_cut * r_cut);
    xs[0] = v_area / fr;
    xs[1] = r_cut;
    zt->fi[0] = 0.0;
    zt->fi[1] = fr;
    for (int i = 2; i < 256; i++) {
        double fn = zt->fi[i - 1] + v_area / xs[i - 1];
        xs[i] = fn >= 1.0 ? 0.0 : sqrt(-2.0 * log(fn));
        zt->fi[i] = exp(-0.5 * xs[i] * xs[i]);
    }
    xs[256] = 0.0;
    zt->fi[256] = 1.0;
    for (int i = 0; i < 256; i++) {
        double xnext = (i == 0) ? r_cut : xs[i + 1];
        double ratio = (xnext / xs[i]) * 9007199254740992.0;
        zt->ki[i] = (ratio > 0.0 && ratio < 9007199254740992.0) ? (uint64_t)ratio : 0ULL;
        zt->wi[i] = xs[i] * 1.1102230246251565e-16;
    }
}

static double zig_slow(const ZigTables *zt, Rng *r, int i, int neg, uint64_t u53) {
    int tries = 0;
    for (;;) {
        if (i == 0) {
            for (int t = 0;; t++) {
                double u1 = u01_pos(rng_next(r));
                double u2 = u01_pos(rng_next(r));
                double tx = -log(u1) / 3.6541528853610092;
                double ty = -log(u2);
                if (2.0 * ty >= tx * tx || t >= 64) {
                    double mag = 3.6541528853610092 + tx;
                    return neg ? -mag : mag;
                }
            }
        }
        double x = (double)u53 * zt->wi[i];
        double u = u01(rng_next(r));
        double y0 = zt->fi[i];
        double y1 = zt->fi[i + 1];
        if (y0 + u * (y1 - y0) < exp(-0.5 * x * x) || tries >= 64) {
            return neg ? -x : x;
        }
        uint64_t w = rng_next(r);
        u53 = w >> 11;
        i = (int)(w & 255ULL);
        neg = (int)((w >> 8) & 1ULL);
        if (u53 < zt->ki[i]) {
            double mag = (double)u53 * zt->wi[i];
            return neg ? -mag : mag;
        }
        tries++;
    }
}

static inline double zig_normal(const ZigTables *zt, Rng *r) {
    uint64_t w = rng_next(r);
    uint64_t u53 = w >> 11;
    int i = (int)(w & 255ULL);
    int neg = (int)((w >> 8) & 1ULL);
    if (__builtin_expect(u53 < zt->ki[i], 1)) {
        double mag = (double)u53 * zt->wi[i];
        return neg ? -mag : mag;
    }
    return zig_slow(zt, r, i, neg, u53);
}

/* ---------- Workload 1: 32,768 Correlated 4-D GBM/OU Milstein x 200 steps ---------- */

typedef struct {
    const ZigTables *zt;
    double ldt[16];
    double dt;
    int lo;
    int hi;
    double *term;
} Sde4dTask;

static void *sde4d_worker(void *arg) {
    Sde4dTask *t = (Sde4dTask *)arg;
    const double dt = t->dt;
    const double *l = t->ldt;
    const double p1[4] = {0.05, 0.03, 1.8, 1.2};
    const double p2[4] = {0.0, 0.0, 0.2, -0.1};
    const double sig[4] = {0.22, 0.28, 0.45, 0.40};
    for (int p = t->lo; p < t->hi; p++) {
        Rng r;
        rng_seed(&r, 20261206LL, (int64_t)p);
        double x0 = 1.0, x1 = 1.0, x2 = 0.5, x3 = -0.5;
        for (int k = 0; k < 200; k++) {
            double z0 = zig_normal(t->zt, &r);
            double z1 = zig_normal(t->zt, &r);
            double z2 = zig_normal(t->zt, &r);
            double z3 = zig_normal(t->zt, &r);
            double dw0 = l[0] * z0;
            double dw1 = l[4] * z0 + l[5] * z1;
            double dw2 = (l[8] * z0 + l[9] * z1) + l[10] * z2;
            double dw3 = ((l[12] * z0 + l[13] * z1) + l[14] * z2) + l[15] * z3;
            x0 = (x0 + (p1[0] * x0) * dt) + (sig[0] * x0) * dw0 + (0.5 * (sig[0] * sig[0])) * x0 * (dw0 * dw0 - dt);
            x1 = (x1 + (p1[1] * x1) * dt) + (sig[1] * x1) * dw1 + (0.5 * (sig[1] * sig[1])) * x1 * (dw1 * dw1 - dt);
            x2 = (x2 + (p1[2] * (p2[2] - x2)) * dt) + sig[2] * dw2;
            x3 = (x3 + (p1[3] * (p2[3] - x3)) * dt) + sig[3] * dw3;
        }
        t->term[4 * p + 0] = x0;
        t->term[4 * p + 1] = x1;
        t->term[4 * p + 2] = x2;
        t->term[4 * p + 3] = x3;
    }
    return NULL;
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static double sorted_q(const double *s, int n, double q) {
    if (n <= 1) return s[0];
    double pos = q * (double)(n - 1);
    int lo = (int)pos;
    int hi = (lo + 1 < n) ? (lo + 1) : lo;
    double frac = pos - (double)lo;
    return s[lo] + frac * (s[hi] - s[lo]);
}

static void run_sde4d(int threads, char *out, size_t out_sz) {
    const int N = 32768;
    const double dt = 0.005;
    const double sdt = sqrt(dt);
    const double corr[16] = {
        1.0, 0.65, -0.25, 0.15,
        0.65, 1.0, -0.15, 0.35,
        -0.25, -0.15, 1.0, -0.55,
        0.15, 0.35, -0.55, 1.0
    };
    double chol[16] = {0};
    for (int j = 0; j < 4; j++) {
        double sum = 0.0;
        for (int k = 0; k < j; k++) sum += chol[j * 4 + k] * chol[j * 4 + k];
        chol[j * 4 + j] = sqrt(corr[j * 4 + j] - sum);
        for (int i = j + 1; i < 4; i++) {
            double s = 0.0;
            for (int k = 0; k < j; k++) s += chol[i * 4 + k] * chol[j * 4 + k];
            chol[i * 4 + j] = (corr[i * 4 + j] - s) / chol[j * 4 + j];
        }
    }
    double ldt[16];
    for (int i = 0; i < 16; i++) ldt[i] = chol[i] * sdt;

    ZigTables zt;
    zig_init(&zt);
    double *term = (double *)malloc((size_t)N * 4 * sizeof(double));
    double *col = (double *)malloc((size_t)N * sizeof(double));
    if (!term || !col) abort();

    if (threads <= 1) {
        Sde4dTask task = {&zt, {0}, dt, 0, N, term};
        memcpy(task.ldt, ldt, sizeof(ldt));
        sde4d_worker(&task);
    } else {
        if (threads > 64) threads = 64;
        pthread_t ths[64];
        Sde4dTask tasks[64];
        for (int c = 0; c < threads; c++) {
            tasks[c].zt = &zt;
            memcpy(tasks[c].ldt, ldt, sizeof(ldt));
            tasks[c].dt = dt;
            tasks[c].lo = (N * c) / threads;
            tasks[c].hi = (N * (c + 1)) / threads;
            tasks[c].term = term;
            pthread_create(&ths[c], NULL, sde4d_worker, &tasks[c]);
        }
        for (int c = 0; c < threads; c++) pthread_join(ths[c], NULL);
    }

    double means[4] = {0}, vars[4] = {0}, q50[4] = {0};
    for (int d = 0; d < 4; d++) {
        double s = 0.0;
        for (int p = 0; p < N; p++) {
            double v = term[4 * p + d];
            col[p] = v;
            s += v;
        }
        means[d] = s / (double)N;
        double sq = 0.0;
        for (int p = 0; p < N; p++) {
            double e = col[p] - means[d];
            sq += e * e;
        }
        vars[d] = sq / (double)(N - 1);
        qsort(col, (size_t)N, sizeof(double), cmp_double);
        q50[d] = sorted_q(col, N, 0.5);
    }
    free(col);
    free(term);
    snprintf(out, out_sz, "%lld:%lld:%lld:%lld:%lld:%lld:%lld:%lld:%lld:%lld:%lld:%lld",
             (long long)quant(means[0], 1e6), (long long)quant(vars[0], 1e6), (long long)quant(q50[0], 1e6),
             (long long)quant(means[1], 1e6), (long long)quant(vars[1], 1e6), (long long)quant(q50[1], 1e6),
             (long long)quant(means[2], 1e6), (long long)quant(vars[2], 1e6), (long long)quant(q50[2], 1e6),
             (long long)quant(means[3], 1e6), (long long)quant(vars[3], 1e6), (long long)quant(q50[3], 1e6));
}

/* ---------- Workload 2: Gibson-Bruck Next-Reaction SSA (200 rxns, 250,000 events) ---------- */

static inline int gb_less(double ta, int ra, double tb, int rb) {
    return (ta < tb) || (ta == tb && ra < rb);
}

static inline void gb_swap(int *hr, int *rp, int p1, int p2) {
    int r1 = hr[p1], r2 = hr[p2];
    hr[p1] = r2;
    hr[p2] = r1;
    rp[r2] = p1;
    rp[r1] = p2;
}

static void gb_sift_down(int *hr, int *rp, const double *tau, int pos, int m) {
    for (;;) {
        int l = (pos << 1) + 1;
        if (l >= m) return;
        int r = l + 1;
        int best = l;
        if (r < m && gb_less(tau[hr[r]], hr[r], tau[hr[l]], hr[l])) best = r;
        if (gb_less(tau[hr[best]], hr[best], tau[hr[pos]], hr[pos])) {
            gb_swap(hr, rp, pos, best);
            pos = best;
        } else {
            return;
        }
    }
}

static void gb_sift_up(int *hr, int *rp, const double *tau, int pos) {
    while (pos > 0) {
        int par = (pos - 1) >> 1;
        if (gb_less(tau[hr[pos]], hr[pos], tau[hr[par]], hr[par])) {
            gb_swap(hr, rp, pos, par);
            pos = par;
        } else {
            return;
        }
    }
}

static void run_ssa200(char *out, size_t out_sz) {
    const int NS = 100, M = 200, MAX_EV = 250000;
    int pop[100];
    int r_kind[200], r_s1[200], stoich_sp[200], stoich_dv[200];
    double rate[200], prop[200], tau[200];
    int dep_off[201], dep_rxn[400];
    int hr[200], rp[200];

    for (int s = 0; s < NS; s++) {
        pop[s] = 10;
        int r0 = 2 * s;
        int r1 = 2 * s + 1;
        r_kind[r0] = (s == 0) ? 0 : 1;
        r_s1[r0] = (s == 0) ? -1 : (s - 1);
        rate[r0] = (s == 0) ? 12.0 : 1.0;
        stoich_sp[r0] = s;
        stoich_dv[r0] = 1;
        r_kind[r1] = 1;
        r_s1[r1] = s;
        rate[r1] = 1.0;
        stoich_sp[r1] = s;
        stoich_dv[r1] = -1;
    }

    int dp = 0;
    for (int j = 0; j < M; j++) {
        dep_off[j] = dp;
        int s = stoich_sp[j];
        int deg_rxn = 2 * s + 1;
        if (deg_rxn != j) dep_rxn[dp++] = deg_rxn;
        if (s + 1 < NS) {
            int act_rxn = 2 * (s + 1);
            if (act_rxn != j) dep_rxn[dp++] = act_rxn;
        }
    }
    dep_off[M] = dp;

    Rng rng;
    rng_seed(&rng, 20261206LL, 0LL);
    for (int r = 0; r < M; r++) {
        double a = (r_kind[r] == 0) ? rate[r] : (pop[r_s1[r]] > 0 ? rate[r] * (double)pop[r_s1[r]] : 0.0);
        prop[r] = a;
        tau[r] = (a > 0.0) ? (-log(u01_pos(rng_next(&rng))) / a) : INFINITY;
        hr[r] = r;
        rp[r] = r;
    }
    for (int i = (M >> 1) - 1; i >= 0; i--) gb_sift_down(hr, rp, tau, i, M);

    double t_cur = 0.0;
    int events = 0;
    while (events < MAX_EV) {
        int mu = hr[0];
        double t_next = tau[mu];
        if (!isfinite(t_next) || t_next > 1.0e9) break;
        t_cur = t_next;
        events++;
        pop[stoich_sp[mu]] += stoich_dv[mu];
        double anew = (r_kind[mu] == 0) ? rate[mu] : (pop[r_s1[mu]] > 0 ? rate[mu] * (double)pop[r_s1[mu]] : 0.0);
        prop[mu] = anew;
        tau[mu] = (anew > 0.0) ? (t_cur + (-log(u01_pos(rng_next(&rng))) / anew)) : INFINITY;
        gb_sift_down(hr, rp, tau, 0, M);
        for (int d = dep_off[mu]; d < dep_off[mu + 1]; d++) {
            int r = dep_rxn[d];
            double aold = prop[r];
            double an = (r_kind[r] == 0) ? rate[r] : (pop[r_s1[r]] > 0 ? rate[r] * (double)pop[r_s1[r]] : 0.0);
            if (an == aold) continue;
            double told = tau[r];
            prop[r] = an;
            double tf;
            if (an <= 0.0) {
                tf = INFINITY;
            } else if (aold > 0.0 && isfinite(told)) {
                double rem = told - t_cur;
                if (rem < 0.0) rem = 0.0;
                tf = t_cur + (aold / an) * rem;
                if (!isfinite(tf)) tf = INFINITY;
            } else {
                tf = t_cur + (-log(u01_pos(rng_next(&rng))) / an);
            }
            tau[r] = tf;
            if (tf < told) gb_sift_up(hr, rp, tau, rp[r]);
            else gb_sift_down(hr, rp, tau, rp[r], M);
        }
    }
    int64_t sum_pop = 0;
    for (int s = 0; s < NS; s++) sum_pop += pop[s];
    snprintf(out, out_sz, "%d:%lld:%d:%d:%d:%d:%d:%lld",
             events, (long long)sum_pop, pop[0], pop[25], pop[50], pop[75], pop[99],
             (long long)quant(t_cur, 1e4));
}

/* ---------- Workload 3: 65,536-Path OU First-Passage Monte Carlo ---------- */

typedef struct {
    const ZigTables *zt;
    int lo;
    int hi;
    double *fpts;
    int hits;
} OuFptTask;

static void *oufpt_worker(void *arg) {
    OuFptTask *t = (OuFptTask *)arg;
    const double theta = 1.5, mu = 0.0, dt = 0.005, sig_sdt = sqrt(dt), bar = 1.0;
    int hits = 0;
    for (int p = t->lo; p < t->hi; p++) {
        Rng r;
        rng_seed(&r, 20261206LL, (int64_t)p);
        double x = 0.0;
        double fpt = -1.0;
        for (int k = 0;; k++) {
            if (x >= bar) {
                fpt = (double)k * dt;
                hits++;
                break;
            }
            if (k == 400) break;
            double z = zig_normal(t->zt, &r);
            x = (x + (theta * (mu - x)) * dt) + sig_sdt * z;
        }
        t->fpts[p] = fpt;
    }
    t->hits = hits;
    return NULL;
}

static void run_oufpt(int threads, char *out, size_t out_sz) {
    const int N = 65536;
    const double t_max = 400.0 * 0.005;
    ZigTables zt;
    zig_init(&zt);
    double *fpts = (double *)malloc((size_t)N * sizeof(double));
    if (!fpts) abort();
    int hits = 0;

    if (threads <= 1) {
        OuFptTask task = {&zt, 0, N, fpts, 0};
        oufpt_worker(&task);
        hits = task.hits;
    } else {
        if (threads > 64) threads = 64;
        pthread_t ths[64];
        OuFptTask tasks[64];
        for (int c = 0; c < threads; c++) {
            tasks[c].zt = &zt;
            tasks[c].lo = (N * c) / threads;
            tasks[c].hi = (N * (c + 1)) / threads;
            tasks[c].fpts = fpts;
            tasks[c].hits = 0;
            pthread_create(&ths[c], NULL, oufpt_worker, &tasks[c]);
        }
        for (int c = 0; c < threads; c++) {
            pthread_join(ths[c], NULL);
            hits += tasks[c].hits;
        }
    }

    double sum_h = 0.0, sum_c = 0.0;
    for (int p = 0; p < N; p++) {
        if (fpts[p] >= 0.0) {
            sum_h += fpts[p];
            sum_c += fpts[p];
        } else {
            sum_c += t_max;
        }
    }
    double hprob = (double)hits / (double)N;
    double mfpt = hits > 0 ? sum_h / (double)hits : 0.0;
    double sq = 0.0;
    for (int p = 0; p < N; p++) {
        if (fpts[p] >= 0.0) {
            double e = fpts[p] - mfpt;
            sq += e * e;
        }
    }
    double vfpt = hits > 1 ? sq / (double)(hits - 1) : 0.0;
    double mcens = sum_c / (double)N;
    double *hbuf = (double *)malloc((size_t)(hits > 0 ? hits : 1) * sizeof(double));
    if (!hbuf) abort();
    int hi_idx = 0;
    for (int p = 0; p < N; p++) {
        if (fpts[p] >= 0.0) hbuf[hi_idx++] = fpts[p];
    }
    double q50 = t_max;
    if (hits > 0) {
        qsort(hbuf, (size_t)hits, sizeof(double), cmp_double);
        q50 = sorted_q(hbuf, hits, 0.5);
    }
    free(hbuf);
    free(fpts);
    snprintf(out, out_sz, "%d:%lld:%lld:%lld:%lld:%lld",
             hits, (long long)quant(hprob, 1e6), (long long)quant(mfpt, 1e6),
             (long long)quant(vfpt, 1e6), (long long)quant(mcens, 1e6), (long long)quant(q50, 1e6));
}

static void dispatch(const char *work, int threads, char *out, size_t out_sz) {
    if (strcmp(work, "sde4d") == 0) run_sde4d(threads, out, out_sz);
    else if (strcmp(work, "ssa200") == 0) run_ssa200(out, out_sz);
    else if (strcmp(work, "oufpt") == 0) run_oufpt(threads, out, out_sz);
    else { fprintf(stderr, "unknown workload: %s\n", work); exit(1); }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s <work> <threads> <reps>\n", argv[0]); return 1; }
    const char *work = argv[1];
    int threads = atoi(argv[2]);
    int reps = atoi(argv[3]);
    char chk[256], cur[256];
    dispatch(work, threads, chk, sizeof(chk));
    double best = -1.0;
    for (int i = 0; i < reps; i++) {
        double t0 = now_ms();
        dispatch(work, threads, cur, sizeof(cur));
        double dt = now_ms() - t0;
        if (strcmp(cur, chk) != 0) { fprintf(stderr, "checksum drift\n"); return 2; }
        if (best < 0.0 || dt < best) best = dt;
    }
    printf("%.3f %s\n", best, chk);
    return 0;
}
