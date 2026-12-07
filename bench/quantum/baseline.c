#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const double PI = 3.141592653589793;
static const double INV_SQRT2 = 0.7071067811865476;

static int64_t now_ns(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (int64_t)ts.tv_sec * 1000000000LL + (int64_t)ts.tv_nsec;
}

static long long q6(double x) {
  return (long long)(x < 0.0 ? x * 1.0e6 - 0.5 : x * 1.0e6 + 0.5);
}

static inline uint32_t prng_step(uint32_t s) { return s + 2654435769U; }

static inline uint32_t mix32(uint32_t a) {
  a = (a ^ (a >> 16)) * 2246822519U;
  a = (a ^ (a >> 13)) * 3266489917U;
  return a ^ (a >> 16);
}

static int cmp_i64(const void *a, const void *b) {
  int64_t x = *(const int64_t *)a, y = *(const int64_t *)b;
  return (x > y) - (x < y);
}

/* ---------------- 1. 18-Qubit Statevector QFT + Entangling ---------------- */

typedef enum { G_H, G_RY, G_RZ, G_CNOT, G_CP, G_SWAP } GateKind;
typedef struct { GateKind kind; int q0, q1; double a0; } Gate;

static int build_sv_circuit(Gate *gs) {
  int n = 18, m = 0;
  for (int q = 0; q < n; q++) gs[m++] = (Gate){G_RY, q, 0, 0.13 * (q + 1)};
  for (int q = 0; q < n - 1; q++) gs[m++] = (Gate){G_CNOT, q, q + 1, 0.0};
  gs[m++] = (Gate){G_RZ, 0, 0, 0.37};
  for (int j = n - 1; j >= 0; j--) {
    gs[m++] = (Gate){G_H, j, 0, 0.0};
    double ang = 0.5 * PI;
    for (int k = j - 1; k >= 0; k--) {
      gs[m++] = (Gate){G_CP, k, j, ang};
      ang *= 0.5;
    }
  }
  for (int j = 0; j < n / 2; j++) gs[m++] = (Gate){G_SWAP, j, n - 1 - j, 0.0};
  for (int q = 0; q < n; q++) gs[m++] = (Gate){G_RZ, q, 0, 0.07 * (q + 1)};
  for (int q = 0; q < n; q++) gs[m++] = (Gate){G_CNOT, q, (q + 1) % n, 0.0};
  return m;
}

static void sv_exec_range(double *re, double *im, int dim, int local_n, int blk_id,
                          const Gate *gs, int g0, int g1) {
  for (int gi = g0; gi < g1; gi++) {
    Gate g = gs[gi];
    if (g.kind == G_H) {
      int s = 1 << g.q0, step = s << 1;
      for (int base = 0; base < dim; base += step) {
        for (int i0 = base; i0 < base + s; i0++) {
          int i1 = i0 + s;
          double ar = re[i0], br = re[i1], ai = im[i0], bi = im[i1];
          re[i0] = (ar + br) * INV_SQRT2; re[i1] = (ar - br) * INV_SQRT2;
          im[i0] = (ai + bi) * INV_SQRT2; im[i1] = (ai - bi) * INV_SQRT2;
        }
      }
    } else if (g.kind == G_RY) {
      double h = 0.5 * g.a0, c = cos(h), sn = sin(h);
      int s = 1 << g.q0, step = s << 1;
      for (int base = 0; base < dim; base += step) {
        for (int i0 = base; i0 < base + s; i0++) {
          int i1 = i0 + s;
          double ar = re[i0], br = re[i1], ai = im[i0], bi = im[i1];
          re[i0] = c * ar - sn * br; re[i1] = sn * ar + c * br;
          im[i0] = c * ai - sn * bi; im[i1] = sn * ai + c * bi;
        }
      }
    } else if (g.kind == G_RZ) {
      double h = 0.5 * g.a0, c = cos(h), sn = sin(h);
      if (g.q0 >= local_n) {
        int on = (blk_id >> (g.q0 - local_n)) & 1;
        double ss = on ? sn : -sn;
        for (int i = 0; i < dim; i++) {
          double r0 = re[i], x0 = im[i];
          re[i] = c * r0 - ss * x0; im[i] = ss * r0 + c * x0;
        }
      } else {
        int s = 1 << g.q0, step = s << 1;
        for (int base = 0; base < dim; base += step) {
          for (int i0 = base; i0 < base + s; i0++) {
            int i1 = i0 + s;
            double r0 = re[i0], x0 = im[i0], r1 = re[i1], x1 = im[i1];
            re[i0] = c * r0 + sn * x0; im[i0] = c * x0 - sn * r0;
            re[i1] = c * r1 - sn * x1; im[i1] = sn * r1 + c * x1;
          }
        }
      }
    } else if (g.kind == G_CNOT) {
      if (g.q0 >= local_n) {
        if ((blk_id >> (g.q0 - local_n)) & 1) {
          int s = 1 << g.q1, step = s << 1;
          for (int base = 0; base < dim; base += step) {
            for (int i0 = base; i0 < base + s; i0++) {
              int i1 = i0 + s;
              double tr = re[i0]; re[i0] = re[i1]; re[i1] = tr;
              double ti = im[i0]; im[i0] = im[i1]; im[i1] = ti;
            }
          }
        }
      } else {
        int hi = g.q0 > g.q1 ? g.q0 : g.q1, lo = g.q0 > g.q1 ? g.q1 : g.q0;
        int shi = 1 << hi, slo = 1 << lo, st = 1 << g.q1;
        int off_hi = (g.q0 == hi) ? shi : 0, off_lo = (g.q0 == lo) ? slo : 0;
        for (int bhi = off_hi; bhi < dim; bhi += (shi << 1)) {
          for (int blo = bhi + off_lo; blo < bhi + shi; blo += (slo << 1)) {
            for (int i = blo; i < blo + slo; i++) {
              int j = i + st;
              double tr = re[i]; re[i] = re[j]; re[j] = tr;
              double ti = im[i]; im[i] = im[j]; im[j] = ti;
            }
          }
        }
      }
    } else if (g.kind == G_SWAP) {
      int hi = g.q0 > g.q1 ? g.q0 : g.q1, lo = g.q0 > g.q1 ? g.q1 : g.q0;
      int shi = 1 << hi, slo = 1 << lo, delta = shi - slo;
      for (int bhi = 0; bhi < dim; bhi += (shi << 1)) {
        for (int blo = bhi + slo; blo < bhi + shi; blo += (slo << 1)) {
          for (int i = blo; i < blo + slo; i++) {
            int j = i + delta;
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
          }
        }
      }
    } else if (g.kind == G_CP) {
      double c = cos(g.a0), sn = sin(g.a0);
      if (g.q0 >= local_n && g.q1 >= local_n) {
        if (((blk_id >> (g.q0 - local_n)) & 1) && ((blk_id >> (g.q1 - local_n)) & 1)) {
          for (int i = 0; i < dim; i++) {
            double r0 = re[i], x0 = im[i];
            re[i] = c * r0 - sn * x0; im[i] = sn * r0 + c * x0;
          }
        }
      } else if (g.q0 >= local_n || g.q1 >= local_n) {
        int hiq = g.q0 >= local_n ? g.q0 : g.q1;
        int loq = g.q0 >= local_n ? g.q1 : g.q0;
        if ((blk_id >> (hiq - local_n)) & 1) {
          int s = 1 << loq, step = s << 1;
          for (int base = 0; base < dim; base += step) {
            for (int i = base + s; i < base + step; i++) {
              double r0 = re[i], x0 = im[i];
              re[i] = c * r0 - sn * x0; im[i] = sn * r0 + c * x0;
            }
          }
        }
      } else {
        int hi = g.q0 > g.q1 ? g.q0 : g.q1, lo = g.q0 > g.q1 ? g.q1 : g.q0;
        int shi = 1 << hi, slo = 1 << lo;
        for (int bhi = shi; bhi < dim; bhi += (shi << 1)) {
          for (int blo = bhi + slo; blo < bhi + shi; blo += (slo << 1)) {
            for (int i = blo; i < blo + slo; i++) {
              double r0 = re[i], x0 = im[i];
              re[i] = c * r0 - sn * x0; im[i] = sn * r0 + c * x0;
            }
          }
        }
      }
    }
  }
}

static int gate_block_local(Gate g, int local_n) {
  if (g.kind == G_RZ || g.kind == G_CP) return 1;
  if (g.kind == G_H || g.kind == G_RY) return g.q0 < local_n;
  if (g.kind == G_CNOT) return g.q1 < local_n;
  if (g.kind == G_SWAP) return g.q0 < local_n && g.q1 < local_n;
  return 0;
}

typedef struct {
  int b, blk, local_n, g0, g1, is_local;
  const Gate *gs;
  double *in_re[8], *in_im[8], *out_re[8], *out_im[8];
} SvTask;

static void *sv_worker(void *arg) {
  SvTask *t = (SvTask *)arg;
  int b = t->b, blk = t->blk, local_n = t->local_n;
  if (t->is_local) {
    sv_exec_range(t->in_re[b], t->in_im[b], blk, local_n, b, t->gs, t->g0, t->g1);
    return NULL;
  }
  Gate g = t->gs[t->g0];
  double *ore = t->out_re[b], *oim = t->out_im[b];
  if (g.kind == G_H || g.kind == G_RY) {
    int hi_bit = 1 << (g.q0 - local_n);
    int hi = (b & hi_bit) != 0;
    int b0 = b & ~hi_bit, b1 = b | hi_bit;
    const double *r0 = t->in_re[b0], *x0 = t->in_im[b0], *r1 = t->in_re[b1], *x1 = t->in_im[b1];
    if (g.kind == G_H) {
      if (!hi) {
        for (int i = 0; i < blk; i++) {
          ore[i] = (r0[i] + r1[i]) * INV_SQRT2; oim[i] = (x0[i] + x1[i]) * INV_SQRT2;
        }
      } else {
        for (int i = 0; i < blk; i++) {
          ore[i] = (r0[i] - r1[i]) * INV_SQRT2; oim[i] = (x0[i] - x1[i]) * INV_SQRT2;
        }
      }
    } else {
      double h = 0.5 * g.a0, c = cos(h), sn = sin(h);
      double ca = hi ? sn : c, cb = hi ? c : -sn;
      for (int i = 0; i < blk; i++) {
        ore[i] = ca * r0[i] + cb * r1[i]; oim[i] = ca * x0[i] + cb * x1[i];
      }
    }
  } else if (g.kind == G_CNOT) {
    int part = b ^ (1 << (g.q1 - local_n));
    if (g.q0 >= local_n) {
      int src = ((b >> (g.q0 - local_n)) & 1) ? part : b;
      memcpy(ore, t->in_re[src], (size_t)blk * sizeof(double));
      memcpy(oim, t->in_im[src], (size_t)blk * sizeof(double));
    } else {
      int cm = 1 << g.q0;
      const double *sr = t->in_re[b], *si = t->in_im[b], *pr = t->in_re[part], *pi = t->in_im[part];
      for (int i = 0; i < blk; i++) {
        if (i & cm) { ore[i] = pr[i]; oim[i] = pi[i]; }
        else { ore[i] = sr[i]; oim[i] = si[i]; }
      }
    }
  } else if (g.kind == G_SWAP) {
    if (g.q0 >= local_n && g.q1 >= local_n) {
      int b0 = (b >> (g.q0 - local_n)) & 1, b1 = (b >> (g.q1 - local_n)) & 1;
      int src = (b0 == b1) ? b : (b ^ (1 << (g.q0 - local_n)) ^ (1 << (g.q1 - local_n)));
      memcpy(ore, t->in_re[src], (size_t)blk * sizeof(double));
      memcpy(oim, t->in_im[src], (size_t)blk * sizeof(double));
    } else {
      int hiq = g.q0 >= local_n ? g.q0 : g.q1, loq = g.q0 >= local_n ? g.q1 : g.q0;
      int part = b ^ (1 << (hiq - local_n));
      int hi_on = (b >> (hiq - local_n)) & 1, lbit = 1 << loq;
      const double *sr = t->in_re[b], *si = t->in_im[b], *pr = t->in_re[part], *pi = t->in_im[part];
      for (int i = 0; i < blk; i++) {
        int lon = (i & lbit) != 0;
        if (!hi_on && lon) { ore[i] = pr[i - lbit]; oim[i] = pi[i - lbit]; }
        else if (hi_on && !lon) { ore[i] = pr[i + lbit]; oim[i] = pi[i + lbit]; }
        else { ore[i] = sr[i]; oim[i] = si[i]; }
      }
    }
  }
  return NULL;
}

static void sv_run_par8(double *re, double *im, int n, const Gate *gs, int ng) {
  int dim = 1 << n, local_n = n - 3, blk = dim >> 3;
  double *bre[8], *bim[8], *tre[8], *tim[8];
  for (int b = 0; b < 8; b++) {
    bre[b] = (double *)malloc((size_t)blk * sizeof(double));
    bim[b] = (double *)malloc((size_t)blk * sizeof(double));
    tre[b] = (double *)malloc((size_t)blk * sizeof(double));
    tim[b] = (double *)malloc((size_t)blk * sizeof(double));
    memcpy(bre[b], re + (size_t)b * (size_t)blk, (size_t)blk * sizeof(double));
    memcpy(bim[b], im + (size_t)b * (size_t)blk, (size_t)blk * sizeof(double));
  }
  pthread_t th[8];
  SvTask tasks[8];
  int gi = 0;
  while (gi < ng) {
    int run_end = gi;
    while (run_end < ng && gate_block_local(gs[run_end], local_n)) run_end++;
    int is_loc = run_end > gi;
    int g1 = is_loc ? run_end : gi + 1;
    for (int b = 0; b < 8; b++) {
      tasks[b] = (SvTask){b, blk, local_n, gi, g1, is_loc, gs, {0}, {0}, {0}, {0}};
      for (int k = 0; k < 8; k++) {
        tasks[b].in_re[k] = bre[k]; tasks[b].in_im[k] = bim[k];
        tasks[b].out_re[k] = tre[k]; tasks[b].out_im[k] = tim[k];
      }
      pthread_create(&th[b], NULL, sv_worker, &tasks[b]);
    }
    for (int b = 0; b < 8; b++) pthread_join(th[b], NULL);
    if (!is_loc) {
      for (int b = 0; b < 8; b++) {
        double *tmp = bre[b]; bre[b] = tre[b]; tre[b] = tmp;
        tmp = bim[b]; bim[b] = tim[b]; tim[b] = tmp;
      }
    }
    gi = g1;
  }
  for (int b = 0; b < 8; b++) {
    memcpy(re + (size_t)b * (size_t)blk, bre[b], (size_t)blk * sizeof(double));
    memcpy(im + (size_t)b * (size_t)blk, bim[b], (size_t)blk * sizeof(double));
    free(bre[b]); free(bim[b]); free(tre[b]); free(tim[b]);
  }
}

static void run_sv_bench(const char *wl, int par, int reps) {
  int n = 18, dim = 1 << n;
  Gate gs[512];
  int ng = build_sv_circuit(gs);
  double *re = (double *)calloc((size_t)dim, sizeof(double));
  double *im = (double *)calloc((size_t)dim, sizeof(double));
  int64_t *ts = (int64_t *)malloc((size_t)reps * sizeof(int64_t));
  re[0] = 1.0;
  if (par) sv_run_par8(re, im, n, gs, ng); else sv_exec_range(re, im, dim, n, 0, gs, 0, ng);
  double n2 = 0.0, sr = 0.0, si = 0.0, plo = 0.0;
  for (int rep = 0; rep < reps; rep++) {
    memset(re, 0, (size_t)dim * sizeof(double));
    memset(im, 0, (size_t)dim * sizeof(double));
    re[0] = 1.0;
    int64_t t0 = now_ns();
    if (par) sv_run_par8(re, im, n, gs, ng); else sv_exec_range(re, im, dim, n, 0, gs, 0, ng);
    ts[rep] = now_ns() - t0;
    if (rep == 0) {
      for (int i = 0; i < dim; i++) {
        double p = re[i] * re[i] + im[i] * im[i];
        n2 += p;
        sr += re[i] * (double)((i % 7) - 3);
        si += im[i] * (double)((i % 11) - 5);
        if (i < 4096) plo += p;
      }
    }
  }
  qsort(ts, (size_t)reps, sizeof(int64_t), cmp_i64);
  printf("RESULT %s %.6f %lld:%lld:%lld:%lld\n", wl, (double)ts[reps / 2] / 1.0e6,
         q6(n2), q6(sr), q6(si), q6(plo));
  free(re); free(im); free(ts);
}

/* ---------------- 2. 512-Qubit Bit-Packed Stabilizer ---------------- */

typedef struct { int kind, q0, q1; } CliffOp;

static inline uint64_t prefix_xor64(uint64_t zw) {
  uint64_t p = zw << 1;
  p ^= p << 1; p ^= p << 2; p ^= p << 4; p ^= p << 8; p ^= p << 16; p ^= p << 32;
  return p;
}

static void run_stab_once(const CliffOp *ops, int nops, int n, uint32_t seed, int *outs) {
  int hw = n / 64, rw = hw * 2;
  uint64_t *xc = (uint64_t *)calloc((size_t)(n * rw), sizeof(uint64_t));
  uint64_t *zc = (uint64_t *)calloc((size_t)(n * rw), sizeof(uint64_t));
  uint64_t *rv = (uint64_t *)calloc((size_t)rw, sizeof(uint64_t));
  int *c_xy = (int *)malloc((size_t)n * sizeof(int));
  int *c_x = (int *)malloc((size_t)n * sizeof(int));
  int *c_z = (int *)malloc((size_t)n * sizeof(int));
  for (int q = 0; q < n; q++) {
    int qw = q >> 6, qb = q & 63;
    xc[q * rw + qw] = 1ULL << qb;
    zc[q * rw + hw + qw] = 1ULL << qb;
  }
  int out_idx = 0;
  uint32_t rng = seed;
  for (int oi = 0; oi < nops; oi++) {
    CliffOp op = ops[oi];
    if (op.kind == 0) {
      uint64_t *x = xc + op.q0 * rw, *z = zc + op.q0 * rw;
      for (int w = 0; w < rw; w++) {
        uint64_t xv = x[w], zv = z[w];
        rv[w] ^= xv & zv; x[w] = zv; z[w] = xv;
      }
    } else if (op.kind == 1) {
      uint64_t *x = xc + op.q0 * rw, *z = zc + op.q0 * rw;
      for (int w = 0; w < rw; w++) {
        uint64_t xv = x[w], zv = z[w];
        rv[w] ^= xv & zv; z[w] = zv ^ xv;
      }
    } else if (op.kind == 2) {
      uint64_t *xa = xc + op.q0 * rw, *za = zc + op.q0 * rw;
      uint64_t *xb = xc + op.q1 * rw, *zb = zc + op.q1 * rw;
      for (int w = 0; w < rw; w++) {
        uint64_t a = xa[w], b = za[w], c = xb[w], d = zb[w];
        rv[w] ^= a & d & ~(c ^ b);
        xb[w] = c ^ a; za[w] = b ^ d;
      }
    } else {
      int a = op.q0;
      uint64_t *xa = xc + a * rw;
      int kw = -1, pb = 0;
      for (int w = 0; w < hw; w++) {
        if (xa[hw + w]) { kw = w; pb = __builtin_ctzll(xa[hw + w]); break; }
      }
      if (kw < 0) {
        int rpar = 0, cpar = 0, ycnt = 0;
        for (int w = 0; w < hw; w++) rpar ^= __builtin_parityll(xa[w] & rv[hw + w]);
        for (int j = 0; j < n; j++) {
          int zpref = 0;
          const uint64_t *xj = xc + j * rw + hw, *zj = zc + j * rw + hw;
          for (int w = 0; w < hw; w++) {
            uint64_t sw = xa[w];
            if (!sw) continue;
            uint64_t xw = sw & xj[w], zw = sw & zj[w];
            ycnt += __builtin_popcountll(xw & zw);
            int xp = __builtin_parityll(xw), zp = __builtin_parityll(zw);
            if (zpref) cpar ^= xp;
            cpar ^= __builtin_parityll(prefix_xor64(zw) & xw);
            zpref ^= zp;
          }
        }
        outs[out_idx++] = (rpar ^ cpar ^ (ycnt >> 1)) & 1;
      } else {
        uint64_t pbit = 1ULL << pb;
        int nxy = 0, nx = 0, nz = 0;
        for (int j = 0; j < n; j++) {
          int bj = j * rw;
          int xp = (int)((xc[bj + hw + kw] >> pb) & 1ULL);
          int zp = (int)((zc[bj + hw + kw] >> pb) & 1ULL);
          if (xp && zp) c_xy[nxy++] = bj;
          else if (xp) c_x[nx++] = bj;
          else if (zp) c_z[nz++] = bj;
        }
        uint64_t rp = (rv[hw + kw] >> pb) & 1ULL;
        uint64_t rpm = rp ? ~0ULL : 0ULL;
        for (int w = 0; w < rw; w++) {
          uint64_t mw = xa[w];
          if (w == kw || w == hw + kw) mw &= ~pbit;
          if (!mw) continue;
          uint64_t lv = 0, hv = 0;
          for (int k = 0; k < nxy; k++) {
            int ix = c_xy[k] + w;
            uint64_t xi = xc[ix], zi = zc[ix];
            uint64_t pos = ~xi & zi, neg = xi & ~zi;
            hv ^= (lv & pos) ^ (~lv & neg);
            lv ^= pos | neg;
            xc[ix] = xi ^ mw; zc[ix] = zi ^ mw;
          }
          for (int k = 0; k < nx; k++) {
            int ix = c_x[k] + w;
            uint64_t xi = xc[ix], zi = zc[ix];
            uint64_t pos = xi & zi, neg = ~xi & zi;
            hv ^= (lv & pos) ^ (~lv & neg);
            lv ^= pos | neg;
            xc[ix] = xi ^ mw;
          }
          for (int k = 0; k < nz; k++) {
            int ix = c_z[k] + w;
            uint64_t xi = xc[ix], zi = zc[ix];
            uint64_t pos = xi & ~zi, neg = xi & zi;
            hv ^= (lv & pos) ^ (~lv & neg);
            lv ^= pos | neg;
            zc[ix] = zi ^ mw;
          }
          rv[w] ^= mw & (hv ^ rpm);
        }
        rng = prng_step(rng);
        int outcome = (int)(mix32(rng) & 1U);
        rv[kw] = (rv[kw] & ~pbit) | (rp ? pbit : 0ULL);
        rv[hw + kw] = (rv[hw + kw] & ~pbit) | (outcome ? pbit : 0ULL);
        for (int j = 0; j < n; j++) {
          uint64_t *xj = xc + j * rw, *zj = zc + j * rw;
          uint64_t sx = xj[hw + kw] & pbit, sz = zj[hw + kw] & pbit;
          xj[kw] = (xj[kw] & ~pbit) | sx; xj[hw + kw] &= ~pbit;
          zj[kw] = (zj[kw] & ~pbit) | sz;
          zj[hw + kw] = (j == a) ? (zj[hw + kw] | pbit) : (zj[hw + kw] & ~pbit);
        }
        outs[out_idx++] = outcome;
      }
    }
  }
  free(c_xy); free(c_x); free(c_z);
  free(xc); free(zc); free(rv);
}

static void run_stab_bench(int reps) {
  int n = 512, ng = 5000, nops = ng + n;
  CliffOp *ops = (CliffOp *)malloc((size_t)nops * sizeof(CliffOp));
  uint32_t rng = 20261206U;
  for (int i = 0; i < ng; i++) {
    uint32_t r1 = prng_step(rng), m1 = mix32(r1);
    uint32_t r2 = prng_step(r1), m2 = mix32(r2);
    uint32_t r3 = prng_step(r2), m3 = mix32(r3);
    int k = (int)(m1 % 3U), q0 = (int)(m2 % (uint32_t)n);
    int q10 = (int)(m3 % (uint32_t)(n - 1)), q1 = q10 >= q0 ? q10 + 1 : q10;
    ops[i] = (CliffOp){k, q0, q1};
    rng = r3;
  }
  for (int q = 0; q < n; q++) ops[ng + q] = (CliffOp){3, q, 0};
  int outs[512];
  run_stab_once(ops, nops, n, 1234567U, outs);
  int64_t *ts = (int64_t *)malloc((size_t)reps * sizeof(int64_t));
  uint32_t h = 2166136261U; int ones = 0;
  for (int rep = 0; rep < reps; rep++) {
    int64_t t0 = now_ns();
    run_stab_once(ops, nops, n, 1234567U, outs);
    ts[rep] = now_ns() - t0;
    if (rep == 0) {
      for (int i = 0; i < n; i++) { h = (h ^ (uint32_t)outs[i]) * 16777619U; ones += outs[i]; }
    }
  }
  qsort(ts, (size_t)reps, sizeof(int64_t), cmp_i64);
  printf("RESULT stab_512 %.6f %d:%u\n", (double)ts[reps / 2] / 1.0e6, ones, h);
  free(ops); free(ts);
}

/* ---------------- 3. 6-Qubit Noisy Density Matrix (64x64, 30 layers) ---------------- */

static void dm_apply_1q(double *re, double *im, int d, int q,
                        double u00r, double u00i, double u01r, double u01i,
                        double u10r, double u10i, double u11r, double u11i) {
  int s = 1 << q, step = s << 1;
  for (int base = 0; base < d; base += step) {
    for (int j = 0; j < s; j++) {
      int o0 = (base + j) * d, o1 = (base + j + s) * d;
      for (int c = 0; c < d; c++) {
        int i0 = o0 + c, i1 = o1 + c;
        double r0 = re[i0], x0 = im[i0], r1 = re[i1], x1 = im[i1];
        re[i0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1);
        im[i0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1);
        re[i1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1);
        im[i1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1);
      }
    }
  }
  u00i = -u00i; u01i = -u01i; u10i = -u10i; u11i = -u11i;
  for (int r = 0; r < d; r++) {
    int rd = r * d;
    for (int base = 0; base < d; base += step) {
      for (int j = 0; j < s; j++) {
        int i0 = rd + base + j, i1 = i0 + s;
        double r0 = re[i0], x0 = im[i0], r1 = re[i1], x1 = im[i1];
        re[i0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1);
        im[i0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1);
        re[i1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1);
        im[i1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1);
      }
    }
  }
}

static void dm_apply_cnot(double *re, double *im, int d, int ctrl, int targ) {
  int cb = 1 << ctrl, tb = 1 << targ;
  for (int i = 0; i < d; i++) {
    if ((i & cb) && !(i & tb)) {
      int o0 = i * d, o1 = (i ^ tb) * d;
      for (int c = 0; c < d; c++) {
        double tr = re[o0 + c]; re[o0 + c] = re[o1 + c]; re[o1 + c] = tr;
        double ti = im[o0 + c]; im[o0 + c] = im[o1 + c]; im[o1 + c] = ti;
      }
    }
  }
  for (int i = 0; i < d; i++) {
    if ((i & cb) && !(i & tb)) {
      int j = i ^ tb;
      for (int r = 0; r < d; r++) {
        int rd = r * d;
        double tr = re[rd + i]; re[rd + i] = re[rd + j]; re[rd + j] = tr;
        double ti = im[rd + i]; im[rd + i] = im[rd + j]; im[rd + j] = ti;
      }
    }
  }
}

static void dm_apply_depol(double *re, double *im, int d, int q, double p) {
  int s = 1 << q, step = s << 1;
  double a = 1.0 - 0.5 * p, b = 0.5 * p, f = 1.0 - p;
  for (int rb = 0; rb < d; rb += step) {
    for (int rj = 0; rj < s; rj++) {
      int r0d = (rb + rj) * d, r1d = (rb + rj + s) * d;
      for (int cb = 0; cb < d; cb += step) {
        for (int cj = 0; cj < s; cj++) {
          int c0 = cb + cj, c1 = c0 + s;
          int i00 = r0d + c0, i01 = r0d + c1, i10 = r1d + c0, i11 = r1d + c1;
          double r00 = re[i00], r11 = re[i11];
          re[i00] = a * r00 + b * r11; re[i11] = b * r00 + a * r11;
          re[i01] *= f; re[i10] *= f;
          double x00 = im[i00], x11 = im[i11];
          im[i00] = a * x00 + b * x11; im[i11] = b * x00 + a * x11;
          im[i01] *= f; im[i10] *= f;
        }
      }
    }
  }
}

static void dm_apply_amp_damp(double *re, double *im, int d, int q, double g) {
  int s = 1 << q, step = s << 1;
  double om = 1.0 - g, sg = sqrt(om);
  for (int rb = 0; rb < d; rb += step) {
    for (int rj = 0; rj < s; rj++) {
      int r0d = (rb + rj) * d, r1d = (rb + rj + s) * d;
      for (int cb = 0; cb < d; cb += step) {
        for (int cj = 0; cj < s; cj++) {
          int c0 = cb + cj, c1 = c0 + s;
          int i00 = r0d + c0, i01 = r0d + c1, i10 = r1d + c0, i11 = r1d + c1;
          re[i00] += g * re[i11]; re[i11] *= om; re[i01] *= sg; re[i10] *= sg;
          im[i00] += g * im[i11]; im[i11] *= om; im[i01] *= sg; im[i10] *= sg;
        }
      }
    }
  }
}

static void run_dm_once(double *re, double *im) {
  const int n = 6, d = 64, d2 = 4096;
  memset(re, 0, (size_t)d2 * sizeof(double));
  memset(im, 0, (size_t)d2 * sizeof(double));
  re[0] = 1.0;
  for (int l = 0; l < 30; l++) {
    for (int q = 0; q < n; q++) {
      double th = 0.11 * (l + 1) + 0.17 * q, c = cos(0.5 * th), sn = sin(0.5 * th);
      dm_apply_1q(re, im, d, q, c, 0.0, -sn, 0.0, sn, 0.0, c, 0.0);
    }
    for (int q = 0; q < n; q++) {
      double th = 0.09 * (l + 1) - 0.13 * q, c = cos(0.5 * th), sn = sin(0.5 * th);
      dm_apply_1q(re, im, d, q, c, -sn, 0.0, 0.0, 0.0, 0.0, c, sn);
    }
    for (int q = 0; q < n; q++) dm_apply_cnot(re, im, d, q, (q + 1) % n);
    for (int q = 0; q < n; q++) dm_apply_depol(re, im, d, q, 0.015);
    for (int q = 0; q < n; q++) dm_apply_amp_damp(re, im, d, q, 0.010);
  }
}

static void run_dm_bench(int reps) {
  double *re = (double *)malloc(4096 * sizeof(double));
  double *im = (double *)malloc(4096 * sizeof(double));
  int64_t *ts = (int64_t *)malloc((size_t)reps * sizeof(int64_t));
  run_dm_once(re, im);
  double tr = 0.0, pur = 0.0, sr = 0.0, si = 0.0;
  for (int rep = 0; rep < reps; rep++) {
    int64_t t0 = now_ns();
    run_dm_once(re, im);
    ts[rep] = now_ns() - t0;
    if (rep == 0) {
      for (int i = 0; i < 64; i++) tr += re[i * 64 + i];
      for (int r = 0; r < 64; r++)
        for (int c = 0; c < 64; c++)
          pur += re[r * 64 + c] * re[c * 64 + r] - im[r * 64 + c] * im[c * 64 + r];
      for (int i = 0; i < 4096; i++) {
        sr += re[i] * (double)((i % 7) - 3);
        si += im[i] * (double)((i % 11) - 5);
      }
    }
  }
  qsort(ts, (size_t)reps, sizeof(int64_t), cmp_i64);
  printf("RESULT dm_noisy6 %.6f %lld:%lld:%lld:%lld\n", (double)ts[reps / 2] / 1.0e6,
         q6(tr), q6(pur), q6(sr), q6(si));
  free(re); free(im); free(ts);
}

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: %s <wl> <reps>\n", argv[0]); return 2; }
  const char *wl = argv[1];
  int reps = atoi(argv[2]);
  if (reps < 1) reps = 1;
  if (strcmp(wl, "sv_qft18") == 0) run_sv_bench(wl, 0, reps);
  else if (strcmp(wl, "sv_qft18_8c") == 0) run_sv_bench(wl, 1, reps);
  else if (strcmp(wl, "stab_512") == 0) run_stab_bench(reps);
  else if (strcmp(wl, "dm_noisy6") == 0) run_dm_bench(reps);
  else { fprintf(stderr, "unknown workload %s\n", wl); return 2; }
  return 0;
}
