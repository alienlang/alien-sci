/* bench/wavelet/baseline.c -- C11 (-O3 -march=native) reference arm for the 6-language wavelet benchmark.
 * Workloads: dwt1d (6-level db4 DWT+IDWT on 1,048,576), cdf97_2d & cdf97_2d_8c (4-level CDF 9/7 on 1024x1024),
 * cwt_morlet & cwt_morlet_8c (64-scale Morlet CWT on 16,384). Sanitizer clean (ASan + UBSan + LSan). */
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

static int cmp_dbl(const void *a, const void *b) {
  double da = *(const double *)a, db = *(const double *)b;
  return (da < db) ? -1 : (da > db ? 1 : 0);
}

static double *read_bin(const char *dir, const char *name, size_t *out_n) {
  char path[1024];
  snprintf(path, sizeof(path), "%s/%s", dir, name);
  FILE *f = fopen(path, "rb");
  if (!f) { perror(path); exit(1); }
  fseek(f, 0, SEEK_END);
  long sz = ftell(f);
  fseek(f, 0, SEEK_SET);
  if (sz < 0) { fclose(f); exit(1); }
  size_t n = (size_t)sz / sizeof(double);
  double *buf = (double *)malloc(n * sizeof(double));
  if (!buf || fread(buf, sizeof(double), n, f) != n) { free(buf); fclose(f); exit(1); }
  fclose(f);
  *out_n = n;
  return buf;
}

static void write_bin(const char *dir, const char *wl, const double *buf, size_t n) {
  char path[1024];
  snprintf(path, sizeof(path), "%s/out_c_%s.bin", dir, wl);
  FILE *f = fopen(path, "wb");
  if (!f) { perror(path); exit(1); }
  if (fwrite(buf, sizeof(double), n, f) != n) { fclose(f); exit(1); }
  fclose(f);
}

static int64_t qcheck(const double *v, size_t n) {
  double acc = 0.0;
  for (size_t i = 0; i < n; i++) acc += (double)((i % 97) + 1) * v[i];
  double x = (acc / (double)n) * 1e6;
  return (x < 0.0) ? (int64_t)(x - 0.5) : (int64_t)(x + 0.5);
}

/* --- 1. 1D 6-Level db4 DWT + IDWT (symmetric) --- */
static const double DB4_HD[8] = {
  -0.010597401785069032, 0.032883011666885197, 0.030841381835560764, -0.18703481171909309,
  -0.027983769416859854, 0.63088076792985892, 0.71484657055291567, 0.23037781330889651
};
static const double DB4_GD[8] = {
  -0.23037781330889651, 0.71484657055291567, -0.63088076792985892, -0.027983769416859854,
   0.18703481171909309, 0.030841381835560764, -0.032883011666885197, -0.010597401785069032
};
static const double DB4_HR[8] = {
   0.23037781330889651, 0.71484657055291567, 0.63088076792985892, -0.027983769416859854,
  -0.18703481171909309, 0.030841381835560764, 0.032883011666885197, -0.010597401785069032
};
static const double DB4_GR[8] = {
  -0.010597401785069032, -0.032883011666885197, 0.030841381835560764, 0.18703481171909309,
  -0.027983769416859854, -0.63088076792985892, 0.71484657055291567, -0.23037781330889651
};

static inline double sym_at(const double *x, int64_t i, int64_t n) {
  if (i >= 0 && i < n) return x[i];
  int64_t p = 2 * n;
  int64_t r = i % p;
  if (r < 0) r += p;
  return (r < n) ? x[r] : x[p - 1 - r];
}

static void dwt1d_db4(const double *x, int64_t n, double *ca, double *cd) {
  int64_t m_len = (n + 7) / 2;
  int64_t m_left = (3 < m_len) ? 3 : m_len;
  int64_t m_right = n / 2;
  if (m_right < m_left) m_right = m_left;
  if (m_right > m_len) m_right = m_len;
  for (int64_t m = 0; m < m_left; m++) {
    double sa = 0.0, sd = 0.0;
    int64_t p = 2 * m + 1;
    for (int k = 0; k < 8; k++) {
      double v = sym_at(x, p - k, n);
      sa += DB4_HD[k] * v;
      sd += DB4_GD[k] * v;
    }
    ca[m] = sa; cd[m] = sd;
  }
  for (int64_t m = m_left; m < m_right; m++) {
    const double *xp = x + (2 * m + 1);
    double s7 = xp[0], s6 = xp[-1], s5 = xp[-2], s4 = xp[-3];
    double s3 = xp[-4], s2 = xp[-5], s1 = xp[-6], s0 = xp[-7];
    ca[m] = ((DB4_HD[0]*s7 + DB4_HD[1]*s6) + (DB4_HD[2]*s5 + DB4_HD[3]*s4))
          + ((DB4_HD[4]*s3 + DB4_HD[5]*s2) + (DB4_HD[6]*s1 + DB4_HD[7]*s0));
    cd[m] = ((DB4_GD[0]*s7 + DB4_GD[1]*s6) + (DB4_GD[2]*s5 + DB4_GD[3]*s4))
          + ((DB4_GD[4]*s3 + DB4_GD[5]*s2) + (DB4_GD[6]*s1 + DB4_GD[7]*s0));
  }
  for (int64_t m = m_right; m < m_len; m++) {
    double sa = 0.0, sd = 0.0;
    int64_t p = 2 * m + 1;
    for (int k = 0; k < 8; k++) {
      double v = sym_at(x, p - k, n);
      sa += DB4_HD[k] * v;
      sd += DB4_GD[k] * v;
    }
    ca[m] = sa; cd[m] = sd;
  }
}

static void idwt1d_db4(const double *ca, const double *cd, int64_t out_n, double *y) {
  int64_t pairs = out_n / 2;
  for (int64_t r = 0; r < pairs; r++) {
    double a0 = ca[r+3], a1 = ca[r+2], a2 = ca[r+1], a3 = ca[r];
    double d0 = cd[r+3], d1 = cd[r+2], d2 = cd[r+1], d3 = cd[r];
    y[2*r]   = ((a0*DB4_HR[0] + d0*DB4_GR[0]) + (a1*DB4_HR[2] + d1*DB4_GR[2]))
             + ((a2*DB4_HR[4] + d2*DB4_GR[4]) + (a3*DB4_HR[6] + d3*DB4_GR[6]));
    y[2*r+1] = ((a0*DB4_HR[1] + d0*DB4_GR[1]) + (a1*DB4_HR[3] + d1*DB4_GR[3]))
             + ((a2*DB4_HR[5] + d2*DB4_GR[5]) + (a3*DB4_HR[7] + d3*DB4_GR[7]));
  }
  if (out_n & 1) {
    int64_t r = pairs;
    double a0 = ca[r+3], a1 = ca[r+2], a2 = ca[r+1], a3 = ca[r];
    double d0 = cd[r+3], d1 = cd[r+2], d2 = cd[r+1], d3 = cd[r];
    y[2*r] = ((a0*DB4_HR[0] + d0*DB4_GR[0]) + (a1*DB4_HR[2] + d1*DB4_GR[2]))
           + ((a2*DB4_HR[4] + d2*DB4_GR[4]) + (a3*DB4_HR[6] + d3*DB4_GR[6]));
  }
}

static void run_dwt1d(const double *x, int64_t n, double *out) {
  double *cd[6];
  int64_t lens[6];
  double *cur = (double *)malloc((size_t)n * sizeof(double));
  memcpy(cur, x, (size_t)n * sizeof(double));
  int64_t cn = n;
  for (int lv = 0; lv < 6; lv++) {
    lens[lv] = cn;
    int64_t m = (cn + 7) / 2;
    double *ca = (double *)malloc((size_t)m * sizeof(double));
    cd[lv] = (double *)malloc((size_t)m * sizeof(double));
    dwt1d_db4(cur, cn, ca, cd[lv]);
    free(cur);
    cur = ca;
    cn = m;
  }
  double *ca6 = (double *)malloc((size_t)cn * sizeof(double));
  memcpy(ca6, cur, (size_t)cn * sizeof(double));
  int64_t ca6_n = cn;
  for (int lv = 5; lv >= 0; lv--) {
    int64_t tn = lens[lv];
    double *nxt = (double *)malloc((size_t)tn * sizeof(double));
    idwt1d_db4(cur, cd[lv], tn, nxt);
    free(cur);
    free(cd[lv]);
    cur = nxt;
  }
  memcpy(out, cur, (size_t)n * sizeof(double));
  for (int64_t i = 0; i < ca6_n; i++) out[i] += 0.5 * ca6[i];
  free(ca6);
  free(cur);
}

/* --- 2. 2D 4-Level CDF 9/7 Lifting (Serial & 8-thread pthreads) --- */
static const double C97_A  = -1.5861343420599237;
static const double C97_B  = -0.052980118572961414;
static const double C97_G  =  0.88291107553093329;
static const double C97_D  =  0.44350685204397117;
static const double C97_K  =  1.1496043988602411;
static const double C97_IK =  0.86986445162478132;

static void cdf97_1d_fwd(double *x, int n, double *tmp) {
  if (n <= 1) return;
  int ns = (n + 1) / 2, nd = n / 2;
  double *s = tmp, *d = tmp + ns;
  for (int k = 0; k < nd; k++) { s[k] = x[2*k]; d[k] = x[2*k+1]; }
  if (ns > nd) s[nd] = x[2*nd];
  for (int k = 0; k < nd; k++) d[k] += C97_A * (s[k] + s[(k+1 < ns) ? k+1 : ns-1]);
  for (int k = 0; k < ns; k++) s[k] += C97_B * (d[(k > 0) ? k-1 : 0] + d[(k < nd) ? k : nd-1]);
  for (int k = 0; k < nd; k++) d[k] += C97_G * (s[k] + s[(k+1 < ns) ? k+1 : ns-1]);
  for (int k = 0; k < ns; k++) s[k] += C97_D * (d[(k > 0) ? k-1 : 0] + d[(k < nd) ? k : nd-1]);
  for (int k = 0; k < ns; k++) x[k] = s[k] * C97_K;
  for (int k = 0; k < nd; k++) x[ns + k] = d[k] * C97_IK;
}

static void cdf97_1d_inv(double *x, int n, double *tmp) {
  if (n <= 1) return;
  int ns = (n + 1) / 2, nd = n / 2;
  double *s = tmp, *d = tmp + ns;
  for (int k = 0; k < ns; k++) s[k] = x[k] * C97_IK;
  for (int k = 0; k < nd; k++) d[k] = x[ns + k] * C97_K;
  for (int k = 0; k < ns; k++) s[k] -= C97_D * (d[(k > 0) ? k-1 : 0] + d[(k < nd) ? k : nd-1]);
  for (int k = 0; k < nd; k++) d[k] -= C97_G * (s[k] + s[(k+1 < ns) ? k+1 : ns-1]);
  for (int k = 0; k < ns; k++) s[k] -= C97_B * (d[(k > 0) ? k-1 : 0] + d[(k < nd) ? k : nd-1]);
  for (int k = 0; k < nd; k++) d[k] -= C97_A * (s[k] + s[(k+1 < ns) ? k+1 : ns-1]);
  for (int k = 0; k < nd; k++) { x[2*k] = s[k]; x[2*k+1] = d[k]; }
  if (ns > nd) x[2*nd] = s[nd];
}

typedef struct {
  double *mat;
  int stride, ah, aw, start, end, inv;
} Lift2dTask;

static void *row_worker(void *arg) {
  Lift2dTask *t = (Lift2dTask *)arg;
  double *tmp = (double *)malloc((size_t)t->aw * sizeof(double));
  for (int r = t->start; r < t->end; r++) {
    double *row = t->mat + (size_t)r * (size_t)t->stride;
    if (t->inv) cdf97_1d_inv(row, t->aw, tmp);
    else cdf97_1d_fwd(row, t->aw, tmp);
  }
  free(tmp);
  return NULL;
}

static void lift_col_strip(double *mat, int stride, int ah, int c0, int c1, int inv) {
  int sw = c1 - c0;
  if (ah <= 1 || sw <= 0) return;
  int ns = (ah + 1) / 2, nd = ah / 2;
  double *sbuf = (double *)malloc((size_t)ah * (size_t)sw * sizeof(double));
  double *s = sbuf, *d = sbuf + (size_t)ns * (size_t)sw;
  if (!inv) {
    for (int r = 0; r < nd; r++) {
      memcpy(s + (size_t)r * sw, mat + (size_t)(2*r) * stride + c0, (size_t)sw * sizeof(double));
      memcpy(d + (size_t)r * sw, mat + (size_t)(2*r+1) * stride + c0, (size_t)sw * sizeof(double));
    }
    if (ns > nd) memcpy(s + (size_t)nd * sw, mat + (size_t)(2*nd) * stride + c0, (size_t)sw * sizeof(double));
    for (int r = 0; r < nd; r++) {
      const double *a = s + (size_t)r * sw, *b = s + (size_t)((r+1 < ns) ? r+1 : ns-1) * sw;
      double *o = d + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] += C97_A * (a[c] + b[c]);
    }
    for (int r = 0; r < ns; r++) {
      const double *a = d + (size_t)((r > 0) ? r-1 : 0) * sw, *b = d + (size_t)((r < nd) ? r : nd-1) * sw;
      double *o = s + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] += C97_B * (a[c] + b[c]);
    }
    for (int r = 0; r < nd; r++) {
      const double *a = s + (size_t)r * sw, *b = s + (size_t)((r+1 < ns) ? r+1 : ns-1) * sw;
      double *o = d + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] += C97_G * (a[c] + b[c]);
    }
    for (int r = 0; r < ns; r++) {
      const double *a = d + (size_t)((r > 0) ? r-1 : 0) * sw, *b = d + (size_t)((r < nd) ? r : nd-1) * sw;
      double *o = s + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] += C97_D * (a[c] + b[c]);
    }
    for (size_t i = 0; i < (size_t)ns * sw; i++) s[i] *= C97_K;
    for (size_t i = 0; i < (size_t)nd * sw; i++) d[i] *= C97_IK;
    for (int r = 0; r < ah; r++) {
      memcpy(mat + (size_t)r * stride + c0, sbuf + (size_t)r * sw, (size_t)sw * sizeof(double));
    }
  } else {
    for (int r = 0; r < ah; r++) {
      memcpy(sbuf + (size_t)r * sw, mat + (size_t)r * stride + c0, (size_t)sw * sizeof(double));
    }
    for (size_t i = 0; i < (size_t)ns * sw; i++) s[i] *= C97_IK;
    for (size_t i = 0; i < (size_t)nd * sw; i++) d[i] *= C97_K;
    for (int r = 0; r < ns; r++) {
      const double *a = d + (size_t)((r > 0) ? r-1 : 0) * sw, *b = d + (size_t)((r < nd) ? r : nd-1) * sw;
      double *o = s + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] -= C97_D * (a[c] + b[c]);
    }
    for (int r = 0; r < nd; r++) {
      const double *a = s + (size_t)r * sw, *b = s + (size_t)((r+1 < ns) ? r+1 : ns-1) * sw;
      double *o = d + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] -= C97_G * (a[c] + b[c]);
    }
    for (int r = 0; r < ns; r++) {
      const double *a = d + (size_t)((r > 0) ? r-1 : 0) * sw, *b = d + (size_t)((r < nd) ? r : nd-1) * sw;
      double *o = s + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] -= C97_B * (a[c] + b[c]);
    }
    for (int r = 0; r < nd; r++) {
      const double *a = s + (size_t)r * sw, *b = s + (size_t)((r+1 < ns) ? r+1 : ns-1) * sw;
      double *o = d + (size_t)r * sw;
      for (int c = 0; c < sw; c++) o[c] -= C97_A * (a[c] + b[c]);
    }
    for (int r = 0; r < nd; r++) {
      memcpy(mat + (size_t)(2*r) * stride + c0, s + (size_t)r * sw, (size_t)sw * sizeof(double));
      memcpy(mat + (size_t)(2*r+1) * stride + c0, d + (size_t)r * sw, (size_t)sw * sizeof(double));
    }
    if (ns > nd) memcpy(mat + (size_t)(2*nd) * stride + c0, s + (size_t)nd * sw, (size_t)sw * sizeof(double));
  }
  free(sbuf);
}

static void *col_worker(void *arg) {
  Lift2dTask *t = (Lift2dTask *)arg;
  int step = 64;
  for (int c = t->start; c < t->end; c += step) {
    int c1 = (c + step < t->end) ? c + step : t->end;
    lift_col_strip(t->mat, t->stride, t->ah, c, c1, t->inv);
  }
  return NULL;
}

static void run_pass(double *mat, int stride, int ah, int aw, int inv, int is_col, int nthreads) {
  int total = is_col ? aw : ah;
  if (nthreads <= 1 || total < 16) {
    Lift2dTask t = { mat, stride, ah, aw, 0, total, inv };
    if (is_col) col_worker(&t); else row_worker(&t);
    return;
  }
  pthread_t th[8];
  Lift2dTask ts[8];
  int nt = (nthreads > 8) ? 8 : nthreads;
  for (int i = 0; i < nt; i++) {
    ts[i] = (Lift2dTask){ mat, stride, ah, aw, (i * total) / nt, ((i + 1) * total) / nt, inv };
    pthread_create(&th[i], NULL, is_col ? col_worker : row_worker, &ts[i]);
  }
  for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
}

static void run_cdf97_2d(const double *img, int h, int w, int levels, int nthreads, double *out) {
  size_t n = (size_t)h * (size_t)w;
  double *fwd = (double *)malloc(n * sizeof(double));
  memcpy(fwd, img, n * sizeof(double));
  int ah = h, aw = w;
  for (int lv = 0; lv < levels; lv++) {
    run_pass(fwd, w, ah, aw, 0, 0, nthreads);
    run_pass(fwd, w, ah, aw, 0, 1, nthreads);
    ah = (ah + 1) / 2; aw = (aw + 1) / 2;
  }
  double *inv = (double *)malloc(n * sizeof(double));
  memcpy(inv, fwd, n * sizeof(double));
  for (int lv = levels - 1; lv >= 0; lv--) {
    int lh = h, lw = w;
    for (int k = 0; k < lv; k++) { lh = (lh + 1) / 2; lw = (lw + 1) / 2; }
    run_pass(inv, w, lh, lw, 1, 1, nthreads);
    run_pass(inv, w, lh, lw, 1, 0, nthreads);
  }
  for (size_t i = 0; i < n; i++) out[i] = fwd[i] + 0.5 * inv[i];
  free(fwd);
  free(inv);
}

/* --- 3. 64-Scale Morlet CWT via Apples-to-Apples Analytic-Spectrum Radix-4 IFFT + Refreshed Recurrence --- */
static void fft_radix2_fwd(double *re, double *im, int n, const double *tw_re, const double *tw_im) {
  for (int i = 1, j = 0; i < n; i++) {
    int bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      double tr = re[i]; re[i] = re[j]; re[j] = tr;
      double ti = im[i]; im[i] = im[j]; im[j] = ti;
    }
  }
  for (int len = 2; len <= n; len <<= 1) {
    int half = len >> 1;
    int step = n / len;
    for (int i = 0; i < n; i += len) {
      for (int j = 0; j < half; j++) {
        int ti = j * step;
        double wr = tw_re[ti], wi = -tw_im[ti];
        int u = i + j, v = u + half;
        double vr = re[v] * wr - im[v] * wi;
        double vi = re[v] * wi + im[v] * wr;
        re[v] = re[u] - vr; im[v] = im[u] - vi;
        re[u] += vr; im[u] += vi;
      }
    }
  }
}

static void gauss_band_fwd(double *psi, int k_start, int k_end, double step, double center, double scale, double q) {
  double g = 0.0, r = 0.0;
  int cnt = 0;
  for (int k = k_start; k <= k_end; k++) {
    if (cnt == 0) {
      double du = (double)k * step - center;
      double du2 = du * du;
      g = (du2 < 90.0) ? scale * exp(-0.5 * du2) : 0.0;
      r = exp(-step * du - 0.5 * step * step);
      cnt = 31;
    } else {
      cnt--;
    }
    psi[k] += g;
    g *= r;
    r *= q;
  }
}

static void gauss_band_bwd(double *psi, int k_start, int k_lo, double step, double center, double scale, double q) {
  double g = 0.0, r = 0.0;
  int cnt = 0;
  for (int k = k_start; k >= k_lo; k--) {
    if (cnt == 0) {
      double du = center - (double)k * step;
      double du2 = du * du;
      g = (du2 < 90.0) ? scale * exp(-0.5 * du2) : 0.0;
      r = exp(-step * du - 0.5 * step * step);
      cnt = 31;
    } else {
      cnt--;
    }
    psi[k] += g;
    g *= r;
    r *= q;
  }
}

static void cwt_r4_ifft(const double *sre, const double *sim, const int *br,
                        const double *wre, const double *wim, double *re, double *im, int n) {
  int half = n >> 1, q4 = n >> 2;
  {
    double r0 = sre[0], x0 = sim[0], r1 = sre[q4], x1 = sim[q4], r2 = sre[half], x2 = sim[half];
    double t0r = r0 + r2, t0i = x0 + x2, t1r = r0 - r2, t1i = x0 - x2;
    re[0] = t0r + r1; re[1] = t1r - x1; re[2] = t0r - r1; re[3] = t1r + x1;
    im[0] = t0i + x1; im[1] = t1i + r1; im[2] = t0i - x1; im[3] = t1i - r1;
  }
  for (int i = 4; i < n; i += 4) {
    int b0 = br[i], b1 = br[i + 2];
    double r0 = sre[b0], x0 = sim[b0], r1 = sre[b1], x1 = sim[b1];
    re[i] = r0 + r1; re[i + 1] = r0 - x1; re[i + 2] = r0 - r1; re[i + 3] = r0 + x1;
    im[i] = x0 + x1; im[i + 1] = x0 + r1; im[i + 2] = x0 - x1; im[i + 3] = x0 - r1;
  }
  for (int q = 4, step = n >> 4; q < n; q <<= 2, step >>= 2) {
    int q4s = q << 2;
    for (int base = 0; base < n; base += q4s) {
      int i1 = base + q, i2 = i1 + q, i3 = i2 + q;
      double a0r = re[base], a0i = im[base], a1r = re[i2], a1i = im[i2];
      double a2r = re[i1], a2i = im[i1], a3r = re[i3], a3i = im[i3];
      double t0r = a0r + a2r, t0i = a0i + a2i, t1r = a0r - a2r, t1i = a0i - a2i;
      double t2r = a1r + a3r, t2i = a1i + a3i, t3r = a1r - a3r, t3i = a1i - a3i;
      re[base] = t0r + t2r; re[i1] = t1r - t3i; re[i2] = t0r - t2r; re[i3] = t1r + t3i;
      im[base] = t0i + t2i; im[i1] = t1i + t3r; im[i2] = t0i - t2i; im[i3] = t1i - t3r;
      for (int j = 1; j < q; j++) {
        int j0 = base + j, j1 = j0 + q, j2 = j1 + q, j3 = j2 + q;
        int k1 = j * step, k2 = k1 << 1, k3 = k2 + k1;
        double w1r = wre[k1], w1i = wim[k1], w2r = wre[k2], w2i = wim[k2], w3r = wre[k3], w3i = wim[k3];
        double b0r = re[j0], b0i = im[j0], x1r = re[j2], x1i = im[j2];
        double x2r = re[j1], x2i = im[j1], x3r = re[j3], x3i = im[j3];
        double b1r = x1r * w1r - x1i * w1i, b1i = x1r * w1i + x1i * w1r;
        double b2r = x2r * w2r - x2i * w2i, b2i = x2r * w2i + x2i * w2r;
        double b3r = x3r * w3r - x3i * w3i, b3i = x3r * w3i + x3i * w3r;
        double u0r = b0r + b2r, u0i = b0i + b2i, u1r = b0r - b2r, u1i = b0i - b2i;
        double u2r = b1r + b3r, u2i = b1i + b3i, u3r = b1r - b3r, u3i = b1i - b3i;
        re[j0] = u0r + u2r; re[j1] = u1r - u3i; re[j2] = u0r - u2r; re[j3] = u1r + u3i;
        im[j0] = u0i + u2i; im[j1] = u1i + u3r; im[j2] = u0i - u2i; im[j3] = u1i - u3r;
      }
    }
  }
}

typedef struct {
  const double *xre, *xim, *scales, *tw_re, *tw_im_inv;
  const int *br;
  double *out;
  int n, s0, s1;
} CwtTask;

static void *cwt_worker(void *arg) {
  CwtTask *t = (CwtTask *)arg;
  int n = t->n, half = n >> 1;
  double *psi = (double *)malloc((size_t)(half + 1) * sizeof(double));
  double *sre = (double *)malloc((size_t)(half + 1) * sizeof(double));
  double *sim = (double *)malloc((size_t)(half + 1) * sizeof(double));
  double *wre = (double *)malloc((size_t)n * sizeof(double));
  double *wim = (double *)malloc((size_t)n * sizeof(double));
  const double dw = 6.283185307179586 / (double)n;
  const double inv_n = 1.0 / (double)n;
  const double w0 = 6.0;
  const double adm = exp(-0.5 * w0 * w0);
  const double norm0 = 1.8827925275534299;
  for (int si = t->s0; si < t->s1; si++) {
    double a = t->scales[si];
    double step = a * dw;
    double cs = norm0 * sqrt(a) * inv_n;
    int k_lo_m = (int)((w0 - 9.5) / step); if (k_lo_m < 1) k_lo_m = 1;
    int k_hi_m = (int)((w0 + 9.5) / step) + 1; if (k_hi_m > half) k_hi_m = half;
    int k_hi_a = (int)(9.5 / step) + 1; if (k_hi_a > half) k_hi_a = half;
    int k_hi = (k_hi_m > k_hi_a) ? k_hi_m : k_hi_a;
    int k_lo = (k_hi_a > 0) ? 1 : k_lo_m;
    int k_pk = (int)(w0 / step);
    if (k_pk < k_lo_m) k_pk = k_lo_m;
    if (k_pk > k_hi_m) k_pk = k_hi_m;
    double s2 = step * step;
    double q = (s2 < 90.0) ? exp(-s2) : 0.0;
    memset(psi, 0, (size_t)(k_hi + 1) * sizeof(double));
    if (k_lo_m <= k_hi_m) {
      gauss_band_fwd(psi, k_pk, k_hi_m, step, w0, cs, q);
      if (k_pk > k_lo_m) gauss_band_bwd(psi, k_pk - 1, k_lo_m, step, w0, cs, q);
    }
    if (k_hi_a > 0) gauss_band_fwd(psi, 1, k_hi_a, step, 0.0, -cs * adm, q);
    memset(sre, 0, (size_t)(half + 1) * sizeof(double));
    memset(sim, 0, (size_t)(half + 1) * sizeof(double));
    for (int k = k_lo; k <= k_hi; k++) {
      double p = psi[k];
      sre[k] = t->xre[k] * p;
      sim[k] = t->xim[k] * p;
    }
    cwt_r4_ifft(sre, sim, t->br, t->tw_re, t->tw_im_inv, wre, wim, n);
    double *dst = t->out + (size_t)si * (size_t)n;
    for (int k = 0; k < n; k++) dst[k] = wre[k] + 0.5 * wim[k];
  }
  free(psi); free(sre); free(sim); free(wre); free(wim);
  return NULL;
}

static void run_cwt_morlet(const double *x, int n, const double *scales, int ns, int nthreads, double *out) {
  double *tw_re = (double *)malloc((size_t)n * sizeof(double));
  double *tw_im_inv = (double *)malloc((size_t)n * sizeof(double));
  int *br = (int *)malloc((size_t)n * sizeof(int));
  for (int k = 0; k < n; k++) {
    double ang = 6.283185307179586 * (double)k / (double)n;
    tw_re[k] = cos(ang); tw_im_inv[k] = sin(ang);
  }
  int logn = 0;
  for (int v = n; v > 1; v >>= 1) logn++;
  for (int i = 0; i < n; i++) {
    int r = 0, x0 = i;
    for (int b = 0; b < logn; b++) { r = (r << 1) | (x0 & 1); x0 >>= 1; }
    br[i] = r;
  }
  double *xre = (double *)malloc((size_t)n * sizeof(double));
  double *xim = (double *)calloc((size_t)n, sizeof(double));
  memcpy(xre, x, (size_t)n * sizeof(double));
  fft_radix2_fwd(xre, xim, n, tw_re, tw_im_inv);
  if (nthreads <= 1) {
    CwtTask t = { xre, xim, scales, tw_re, tw_im_inv, br, out, n, 0, ns };
    cwt_worker(&t);
  } else {
    pthread_t th[8];
    CwtTask ts[8];
    int nt = (nthreads > 8) ? 8 : nthreads;
    for (int i = 0; i < nt; i++) {
      ts[i] = (CwtTask){ xre, xim, scales, tw_re, tw_im_inv, br, out, n, (i * ns) / nt, ((i + 1) * ns) / nt };
      pthread_create(&th[i], NULL, cwt_worker, &ts[i]);
    }
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
  }
  free(xre); free(xim); free(tw_re); free(tw_im_inv); free(br);
}

int main(int argc, char **argv) {
  if (argc < 4) return 2;
  const char *wl = argv[1], *dir = argv[2];
  int reps = atoi(argv[3]);
  if (reps < 1) reps = 1;
  double *times = (double *)malloc((size_t)reps * sizeof(double));
  double *out = NULL;
  size_t out_n = 0;

  if (strcmp(wl, "dwt1d") == 0) {
    size_t n = 0;
    double *x = read_bin(dir, "x1d.bin", &n);
    out_n = n; out = (double *)malloc(n * sizeof(double));
    run_dwt1d(x, (int64_t)n, out);
    for (int r = 0; r < reps; r++) {
      double t0 = now_ms(); run_dwt1d(x, (int64_t)n, out); times[r] = now_ms() - t0;
    }
    free(x);
  } else if (strcmp(wl, "cdf97_2d") == 0 || strcmp(wl, "cdf97_2d_8c") == 0) {
    size_t n = 0;
    double *img = read_bin(dir, "img2d.bin", &n);
    int nt = (strcmp(wl, "cdf97_2d_8c") == 0) ? 8 : 1;
    out_n = n; out = (double *)malloc(n * sizeof(double));
    run_cdf97_2d(img, 1024, 1024, 4, nt, out);
    for (int r = 0; r < reps; r++) {
      double t0 = now_ms(); run_cdf97_2d(img, 1024, 1024, 4, nt, out); times[r] = now_ms() - t0;
    }
    free(img);
  } else if (strcmp(wl, "cwt_morlet") == 0 || strcmp(wl, "cwt_morlet_8c") == 0) {
    size_t n = 0, ns = 0;
    double *x = read_bin(dir, "xcwt.bin", &n);
    double *sc = read_bin(dir, "scales.bin", &ns);
    int nt = (strcmp(wl, "cwt_morlet_8c") == 0) ? 8 : 1;
    out_n = n * ns; out = (double *)malloc(out_n * sizeof(double));
    run_cwt_morlet(x, (int)n, sc, (int)ns, nt, out);
    for (int r = 0; r < reps; r++) {
      double t0 = now_ms(); run_cwt_morlet(x, (int)n, sc, (int)ns, nt, out); times[r] = now_ms() - t0;
    }
    free(x); free(sc);
  } else {
    free(times); return 2;
  }

  qsort(times, (size_t)reps, sizeof(double), cmp_dbl);
  double med = times[reps / 2];
  write_bin(dir, wl, out, out_n);
  printf("RESULT %s %.6f %lld\n", wl, med, (long long)qcheck(out, out_n));
  free(out); free(times);
  return 0;
}
