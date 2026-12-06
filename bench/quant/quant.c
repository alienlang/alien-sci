/* bench/quant/quant.c: C arm of bench/quant, a line-by-line port of the exp.sobol, exp.pde_fd and exp.quant
 * algorithms (fdlibm exp/log/erfc kernels, Acklam plus Halley inverse normal, Joe-Kuo Sobol with Gray-code stepping,
 * Brownian bridge, Crank-Nicolson PSOR, Halley/Brent implied volatility) with the same operation order, so every
 * checksum matches the Alien arm bit for bit. Build with -ffp-contract=off. Usage: quant asian|psor|iv [threads]. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double max_f(double x, double y) { return x > y ? x : y; }
static double min_f(double x, double y) { return x < y ? x : y; }
static double abs_f(double x) { return x < 0.0 ? 0.0 - x : x; }
static int finite_f(double x) { return x - x == 0.0; }

/* ---- exp / log (fdlibm) ---- */
static double pow2(int64_t n) {
  double acc = 1.0;
  for (;;) {
    if (n > 59) { acc = acc * 5.764607523034235e+17; n -= 59; }
    else if (n < -59) { acc = acc * 1.734723475976807e-18; n += 59; }
    else if (n >= 0) return acc * (double)((int64_t)1 << n);
    else return acc / (double)((int64_t)1 << (-n));
  }
}
static double scale2(double y, int64_t k) {
  if (y == 0.0 || !(y - y == 0.0)) return y;
  for (int left = 2;; left--) {
    if (k > 1023 && left > 0) { y = y * 8.98846567431158e+307; k -= 1023; }
    else if (k < -1022 && left > 0) { y = y * 2.004168360008973e-292; k += 969; }
    else if (k > 1023) return y * pow2(1023);
    else if (k < -1022) return y * pow2(-1022);
    else return y * pow2(k);
  }
}
static double exp_kernel(double hi, double lo) {
  double r = hi - lo;
  double t2 = r * r;
  double p = (1.66666666666666019037e-01 + (t2 * (-2.77777777770155933842e-03 + (t2 * (6.61375632143793436117e-05 + (t2 * (-1.65339022054652515390e-06 + (t2 * 4.13813679705723846039e-08))))))));
  double c = r - t2 * p;
  return 1.0 - ((lo - (r * c) / (2.0 - c)) - hi);
}
static double exp_reduced(double x) {
  if (!(x == x)) return x;
  if (x > 7.09782712893383973096e+02) return INFINITY;
  if (x < -7.45133219101941108420e+02) return 0.0;
  double u = x * 1.4426950408889634;
  int64_t k = x < 0.0 ? (int64_t)(u - 0.5) : (int64_t)(u + 0.5);
  double dk = (double)k;
  return scale2(exp_kernel(x - dk * 6.93147180369123816490e-01, dk * 1.90821492927058770002e-10), k);
}
static double qexp(double x) {
  double a = abs_f(x);
  if (!(a < 0.3465)) return exp_reduced(x);
  if (a < 3.725290298461914e-09) return 1.0 + x;
  return exp_kernel(x, 0.0);
}
static double log_poly(double m, double dk) {
  double f = m - 1.0;
  double s = f / (2.0 + f);
  double s2 = s * s;
  double s4 = s2 * s2;
  double t1 = s2 * (6.666666666666735130e-01 + s4 * (2.857142874366239149e-01 + s4 * (1.818357216161805012e-01 + s4 * 1.479819860511658591e-01)));
  double t2 = s4 * (3.999999999940941908e-01 + s4 * (2.222219843214978396e-01 + s4 * 1.531383769920937332e-01));
  double hfsq = (0.5 * f) * f;
  return dk * 6.93147180369123816490e-01 - ((hfsq - (s * (hfsq + (t1 + t2)) + dk * 1.90821492927058770002e-10)) - f);
}
static double log_scale(double m, double dk) {
  for (;;) {
    if (!(m < 4294967296.0)) { m = m * 2.3283064365386963e-10; dk = dk + 32.0; }
    else if (m < 2.3283064365386963e-10) { m = m * 4294967296.0; dk = dk - 32.0; }
    else if (!(m < 256.0)) { m = m * 0.00390625; dk = dk + 8.0; }
    else if (m < 0.00390625) { m = m * 256.0; dk = dk - 8.0; }
    else if (!(m < 2.0)) { m = m * 0.5; dk = dk + 1.0; }
    else if (m < 1.0) { m = m * 2.0; dk = dk - 1.0; }
    else if (!(m < 1.4142135623730951)) return log_poly(m * 0.5, dk + 1.0);
    else return log_poly(m, dk);
  }
}
static double qlog(double x) {
  if (!(x > 0.0)) return x == 0.0 ? -INFINITY : NAN;
  if (x > 1.7976931348623157e+308) return x;
  if (x == 1.0) return 0.0;
  return log_scale(x, 0.0);
}
static double vhi(double x) { double c = 134217729.0 * x; return c - (c - x); }

/* ---- normal distribution (fdlibm erf/erfc tails, Acklam + Halley) ---- */
static double erf_small_ratio(double z) { return ((1.28379167095512558561e-01 + (z * (-3.25042107247001499370e-01 + (z * (-2.84817495755985104766e-02 + (z * (-5.77027029648944159157e-03 + (z * -2.37630166566501626084e-05)))))))) / (1.0 + (z * (3.97917223959155352819e-01 + (z * (6.50222499887672944485e-02 + (z * (5.08130628187576562776e-03 + (z * (1.32494738004321644526e-04 + (z * -3.96022827877536812320e-06))))))))))); }
static double erf_mid_ratio(double s) { return ((-2.36211856075265944077e-03 + (s * (4.14856118683748331666e-01 + (s * (-3.72207876035701323847e-01 + (s * (3.18346619901161753674e-01 + (s * (-1.10894694282396677476e-01 + (s * (3.54783043256182359371e-02 + (s * -2.16637559486879084300e-03)))))))))))) / (1.0 + (s * (1.06420880400844228286e-01 + (s * (5.40397917702171048937e-01 + (s * (7.18286544141962662868e-02 + (s * (1.26171219808761642112e-01 + (s * (1.36370839120290507362e-02 + (s * 1.19844998467991074170e-02))))))))))))); }
static double erfc_near_ratio(double s) { return ((-9.86494403484714822705e-03 + (s * (-6.93858572707181764372e-01 + (s * (-1.05586262253232909814e+01 + (s * (-6.23753324503260060396e+01 + (s * (-1.62396669462573470355e+02 + (s * (-1.84605092906711035994e+02 + (s * (-8.12874355063065934246e+01 + (s * -9.81432934416914548592e+00)))))))))))))) / (1.0 + (s * (1.96512716674392571292e+01 + (s * (1.37657754143519042600e+02 + (s * (4.34565877475229228821e+02 + (s * (6.45387271733267880336e+02 + (s * (4.29008140027567833386e+02 + (s * (1.08635005541779435134e+02 + (s * (6.57024977031928170135e+00 + (s * -6.04244152148580987438e-02))))))))))))))))); }
static double erfc_far_ratio(double s) { return ((-9.86494292470009928597e-03 + (s * (-7.99283237680523006574e-01 + (s * (-1.77579549177547519889e+01 + (s * (-1.60636384855821916062e+02 + (s * (-6.37566443368389627722e+02 + (s * (-1.02509513161107724954e+03 + (s * -4.83519191608651397019e+02)))))))))))) / (1.0 + (s * (3.03380607434824582924e+01 + (s * (3.25792512996573918826e+02 + (s * (1.53672958608443695994e+03 + (s * (3.19985821950859553908e+03 + (s * (2.55305040643316442583e+03 + (s * (4.74528541206955367215e+02 + (s * -2.24409524465858183362e+01))))))))))))))); }
static double erf_small(double t) { return t + t * erf_small_ratio(t * t); }
static double erfc_small(double x) {
  if (x < 1.3877787807814457e-17) return 1.0 - x;
  if (x < 0.25) return 1.0 - erf_small(x);
  if (x < 0.84375) return 0.5 - (x * erf_small_ratio(x * x) + (x - 0.5));
  return (1.0 - 8.45062911510467529297e-01) - erf_mid_ratio(x - 1.0);
}
static double tail_ratio(double a) {
  double s = 2.0 / (a * a);
  return a < 4.040610178208843 ? erfc_near_ratio(s) : erfc_far_ratio(s);
}
static double lower_tail_far(double a) {
  double ah = vhi(a);
  double al = a - ah;
  double b = 0.0 - al * (ah + 0.5 * al);
  double e1 = qexp((-0.5 * ah) * ah - 0.5625);
  double e2 = qexp(tail_ratio(a) + b);
  return ((0.7071067811865476 / a) * e1) * e2;
}
static double lower_tail(double a) {
  if (!(a < 1.7677669529663689)) return a > 38.5 ? 0.0 : lower_tail_far(a);
  return 0.5 * erfc_small(a * 0.7071067811865476);
}
static double norm_pdf(double x) {
  double a = abs_f(x);
  if (!(x == x)) return x;
  if (a > 40.0) return 0.0;
  if (a < 1.0) return 0.3989422804014327 * qexp((-0.5 * a) * a);
  double ah = vhi(a);
  double al = a - ah;
  double b = 0.0 - al * (ah + 0.5 * al);
  double eb = 1.0 + b * (1.0 + b * (0.5 + b * 0.16666666666666666));
  return (0.3989422804014327 * qexp((-0.5 * ah) * ah)) * eb;
}
static double norm_cdf(double x) {
  if (!(x == x)) return x;
  if (x < 0.0) return lower_tail(0.0 - x);
  return 1.0 - lower_tail(x);
}
static double acklam_center(double q) {
  double u = q - 0.5;
  double r = u * u;
  return (((2.506628277459239e+00 + (r * (-3.066479806614716e+01 + (r * (1.383577518672690e+02 + (r * (-2.759285104469687e+02 + (r * (2.209460984245205e+02 + (r * -3.969683028665376e+01)))))))))) * u) / (1.0 + (r * (-1.328068155288572e+01 + (r * (6.680131188771972e+01 + (r * (-1.556989798598866e+02 + (r * (1.615858368580409e+02 + (r * -5.447609879822406e+01)))))))))));
}
static double acklam_tail(double r) { return ((2.938163982698783e+00 + (r * (4.374664141464968e+00 + (r * (-2.549732539343734e+00 + (r * (-2.400758277161838e+00 + (r * (-3.223964580411365e-01 + (r * -7.784894002430293e-03)))))))))) / (1.0 + (r * (3.754408661907416e+00 + (r * (2.445134137142996e+00 + (r * (3.224671290700398e-01 + (r * 7.784695709041462e-03))))))))); }
static double halley_tail(double x, double lq) {
  double a = 0.0 - x;
  double ah = vhi(a);
  double al = a - ah;
  double b = 0.0 - al * (ah + 0.5 * al);
  double pre = 0.7071067811865476 / a;
  double rs = tail_ratio(a);
  double lphi = (-0.5 * ah) * ah + ((qlog(pre) - 0.5625) + (rs + b));
  double g = lphi - lq;
  double m = (pre / 0.3989422804014327) * qexp(rs - 0.5625);
  return x - (g * m) / (1.0 + (g * (x * m + 1.0)) * 0.5);
}
static double halley_center(double x, double q) {
  double e = q < 0.25 ? lower_tail(0.0 - x) - q : -0.5 * erf_small((0.0 - x) * 0.7071067811865476) - (q - 0.5);
  double u = e / norm_pdf(x);
  return x - u / (1.0 + (x * u) * 0.5);
}
static double lower_quantile(double q) {
  if (q < 0.02425) {
    double lq = qlog(q);
    return halley_tail(acklam_tail(sqrt(-2.0 * lq)), lq);
  }
  return halley_center(acklam_center(q), q);
}
static double norm_inv_cdf(double p) {
  if (!(p > 0.0 && p < 1.0)) return p == 0.0 ? -INFINITY : (p == 1.0 ? INFINITY : NAN);
  if (!(p > 0.5)) return lower_quantile(p);
  return 0.0 - lower_quantile(1.0 - p);
}

/* ---- Sobol (Joe-Kuo new-joe-kuo-6.21201, 32-bit) ---- */
static const int64_t JK[] = {1, 0, 1, 2, 1, 1, 3, 3, 1, 1, 3, 1, 3, 2, 1, 1, 1, 4, 1, 1, 1, 3, 3, 4, 4, 1, 3, 5, 13,
  5, 2, 1, 1, 5, 5, 17, 5, 4, 1, 1, 5, 5, 5, 5, 7, 1, 1, 7, 11, 19, 5, 11, 1, 1, 5, 1, 1, 5, 13, 1, 1, 1, 3, 11,
  5, 14, 1, 3, 5, 5, 31, 6, 1, 1, 3, 3, 9, 7, 49, 6, 13, 1, 1, 1, 15, 21, 21, 6, 16, 1, 3, 1, 13, 27, 49,
  6, 19, 1, 1, 1, 15, 7, 5, 6, 22, 1, 3, 1, 15, 13, 25, 6, 25, 1, 1, 5, 5, 19, 61, 7, 1, 1, 3, 7, 11, 23, 15, 103,
  7, 4, 1, 3, 7, 13, 13, 15, 69};
static void sobol_dirs(int dim, int64_t *v) {
  for (int k = 1; k <= 32; k++) v[k - 1] = (int64_t)1 << (32 - k);
  int off = 0;
  for (int j = 1; j < dim; j++) {
    int64_t s = JK[off], a = JK[off + 1];
    int base = j * 32;
    for (int k = 1; k <= 32; k++) {
      if (k <= s) { v[base + k - 1] = JK[off + 2 + k - 1] << (32 - k); continue; }
      int64_t w = v[base + (k - s) - 1];
      int64_t acc = w ^ (w >> s);
      for (int64_t i = 1; i < s; i++)
        if (((a >> ((s - 1) - i)) & 1) == 1) acc ^= v[base + k - (i + 1)];
      v[base + k - 1] = acc;
    }
    off += 2 + (int)s;
  }
}
static int gray_bit(int64_t n) { int c = 0; while ((n & 1) == 1) { n >>= 1; c++; } return c; }
static void state_at(const int64_t *dirs, int dim, int64_t index, int64_t *x) {
  int64_t g = index ^ (index >> 1);
  for (int j = 0; j < dim; j++) {
    int64_t acc = 0, gg = g;
    for (int k = 0; gg != 0; k++, gg >>= 1) if ((gg & 1) == 1) acc ^= dirs[j * 32 + k];
    x[j] = acc;
  }
}

/* ---- slices ---- */
static int64_t slice_start(int64_t c, int64_t nc, int64_t n) { return (n / nc) * c + ((n % nc) * c) / nc; }
typedef void (*SliceFn)(void *ctx, int64_t a, int64_t b, double *sum, double *sq);
typedef struct { SliceFn fn; void *ctx; int64_t n, nc; int tid, threads; double *s, *s2; } Job;
static void *job_run(void *p) {
  Job *j = (Job *)p;
  for (int64_t c = j->tid; c < j->nc; c += j->threads)
    j->fn(j->ctx, slice_start(c, j->nc, j->n), slice_start(c + 1, j->nc, j->n), &j->s[c], &j->s2[c]);
  return NULL;
}
static void run_slices(SliceFn fn, void *ctx, int64_t n, int64_t nc, int threads, double *sum, double *sq) {
  double *s = calloc((size_t)nc, sizeof(double)), *s2 = calloc((size_t)nc, sizeof(double));
  pthread_t th[64];
  Job jobs[64];
  if (threads < 1) threads = 1;
  if (threads > 64) threads = 64;
  for (int t = 0; t < threads; t++) {
    jobs[t] = (Job){fn, ctx, n, nc, t, threads, s, s2};
    if (threads > 1) pthread_create(&th[t], NULL, job_run, &jobs[t]); else job_run(&jobs[t]);
  }
  if (threads > 1) for (int t = 0; t < threads; t++) pthread_join(th[t], NULL);
  double a = 0.0, b = 0.0;
  for (int64_t c = 0; c < nc; c++) { a = a + s[c]; b = b + s2[c]; }
  *sum = a; *sq = b;
  free(s); free(s2);
}

/* ---- Asian (arithmetic average, Brownian bridge, centred Sobol points) ---- */
typedef struct { int n; int64_t ints[63]; double reals[63]; int64_t dirs[21 * 32]; double s, k, mdt, vdt; int64_t half; } Asian;
static void bridge_plan(Asian *A) {
  int n = A->n;
  int64_t mp[21] = {0};
  mp[n - 1] = 1;
  memset(A->ints, 0, sizeof A->ints); memset(A->reals, 0, sizeof A->reals);
  A->ints[0] = n - 1;
  A->reals[2] = sqrt((double)n);
  int64_t j0 = 0;
  for (int i = 1; i < n; i++) {
    int64_t j = j0; while (mp[j] != 0) j++;
    int64_t k = j; while (mp[k] == 0) k++;
    int64_t l = j + (((k - 1) - j) >> 1);
    double tl = (double)(l + 1), tk = (double)(k + 1), tj = (double)j;
    double lw = (tk - tl) / (tk - tj), rw = (tl - tj) / (tk - tj), sd = sqrt(((tl - tj) * (tk - tl)) / (tk - tj));
    j0 = (k + 1 >= n) ? 0 : k + 1;
    mp[l] = i;
    A->ints[3 * i] = l; A->ints[3 * i + 1] = j; A->ints[3 * i + 2] = k;
    A->reals[3 * i] = lw; A->reals[3 * i + 1] = rw; A->reals[3 * i + 2] = sd;
  }
}
static void asian_slice(void *ctx, int64_t a, int64_t b, double *sum, double *sq) {
  const Asian *A = (const Asian *)ctx;
  int n = A->n;
  int64_t st[21];
  double ws[42];
  double s1 = 0.0, s2 = 0.0;
  if (a >= b) { *sum = 0.0; *sq = 0.0; return; }
  state_at(A->dirs, n, a, st);
  for (int64_t idx = a; idx < b; idx++) {
    for (int j = 0; j < n; j++) ws[j] = norm_inv_cdf((double)(st[j] + A->half) * 2.3283064365386963e-10);
    for (int i = 0; i < n; i++) {
      int64_t l = A->ints[3 * i], j = A->ints[3 * i + 1], k = A->ints[3 * i + 2];
      double zi = A->reals[3 * i + 2] * ws[i];
      double w = i == 0 ? zi : (j == 0 ? A->reals[3 * i + 1] * ws[n + k] + zi
                                       : (A->reals[3 * i] * ws[n + (j - 1)] + A->reals[3 * i + 1] * ws[n + k]) + zi);
      ws[n + l] = w;
    }
    double x = A->s, ax = 0.0, wprev = 0.0;
    for (int j = 0; j < n; j++) {
      double w = ws[n + j];
      double dw = A->vdt * (w - wprev);
      x = x * qexp(A->mdt + dw);
      ax = ax + x;
      wprev = w;
    }
    double val = max_f(ax / (double)n - A->k, 0.0);
    s1 = s1 + val; s2 = s2 + val * val;
    if (idx + 1 < b) { int c = gray_bit(idx); for (int j = 0; j < n; j++) st[j] ^= A->dirs[j * 32 + c]; }
  }
  *sum = s1; *sq = s2;
}
static double asian(int threads) {
  static Asian A;
  double s = 100.0, k = 100.0, tau = 1.0, r = 0.05, q = 0.02, sigma = 0.2;
  int steps = 12;
  int64_t paths = 524288;
  A.n = steps; A.s = s; A.k = k;
  double dt = tau / (double)steps;
  A.mdt = ((r - q) - 0.5 * (sigma * sigma)) * dt;
  A.vdt = sigma * sqrt(dt);
  int64_t m = 0, p = 1; while (p < paths) { m++; p *= 2; }
  A.half = (int64_t)1 << (31 - m);
  sobol_dirs(steps, A.dirs);
  bridge_plan(&A);
  double sum, sq;
  run_slices(asian_slice, &A, paths, paths < 64 ? paths : 64, threads, &sum, &sq);
  double mean = sum / (double)paths;
  return qexp(0.0 - r * tau) * mean;
}

/* ---- Crank-Nicolson PSOR American put ---- */
static double psor(void) {
  double s = 100.0, k = 100.0, tau = 1.0, r = 0.05, q = 0.02, sigma = 0.2;
  int space = 200, steps = 2000;
  int m = space + space % 2, i0 = m / 2;
  double sdv = sigma * sqrt(tau);
  double drift = abs_f(((r - q) - 0.5 * (sigma * sigma)) * tau);
  double z = max_f(max_f(5.0 * sdv, abs_f(qlog(k / s)) + 3.0 * sdv), drift + 4.0 * sdv);
  double dx = (2.0 * z) / (double)m, xmin = qlog(s) - z;
  double nu = 0.5 * (sigma * sigma), mu = (r - q) - nu;
  double half_mu = 0.5 * (abs_f(mu) * dx), nf = nu;
  if (half_mu > nu) { double e = qexp((-2.0 * half_mu) / nu); nf = half_mu * ((1.0 + e) / (1.0 - e)); }
  int fit = nf > nu;
  double lo = nf / (dx * dx) - mu / (2.0 * dx), up = nf / (dx * dx) + mu / (2.0 * dx);
  double di = fit ? (0.0 - (lo + up)) - r : (-2.0 * nu) / (dx * dx) - r;
  double tol = 1e-12 * max_f(1.0, k), dt = tau / (double)steps, theta = fit ? 1.0 : 0.5;
  if (!((theta * dt) * (0.0 - r) < 1.0)) { fprintf(stderr, "pde: time step too large for the negative rate\n"); exit(2); }
  double *v = calloc((size_t)(m + 1), sizeof(double)), *ob = calloc((size_t)(m + 1), sizeof(double));
  double *wk = calloc((size_t)(m + 1), sizeof(double)), *sv = calloc((size_t)(m + 1), sizeof(double));
  double eh = qexp(0.5 * dx), lk = qlog(k);
  for (int i = 0; i <= m; i++) sv[i] = s * qexp((double)(i - i0) * dx);
  for (int i = 0; i <= m; i++) {
    double si = sv[i], x = xmin + (double)i * dx, xl = x - 0.5 * dx, xr = x + 0.5 * dx, sl = si / eh, sr = si * eh, c;
    if (!(xl < lk)) c = 0.0; else if (!(xr > lk)) c = k - (sr - sl) / dx; else c = ((k * (lk - xl)) - (k - sl)) / dx;
    v[i] = c;
    ob[i] = max_f(k - si, 0.0);
  }
  double s0 = sv[0];
  double thetas[2] = {theta, 1.0}, hs[2] = {dt, 0.5 * dt}, sub[2], dia[2], sup[2], w[2], om[2];
  for (int t = 0; t < 2; t++) {
    double th = thetas[t], h = hs[t];
    sub[t] = 0.0 - (th * h) * lo; dia[t] = 1.0 - (th * h) * di; sup[t] = 0.0 - (th * h) * up;
    double rho = sub[t] * sup[t] > 0.0 ? (2.0 * sqrt(sub[t] * sup[t])) / dia[t] : 0.0;
    om[t] = (rho > 0.0 && rho < 1.0) ? 2.0 / (1.0 + sqrt(1.0 - rho * rho)) : 1.0;
    w[t] = (1.0 - th) * h;
  }
  int64_t sweeps = 0;
  for (int n = 0; n < steps; n++) {
    int64_t cap = 64 * (int64_t)steps + 1000, lim = 268435456 / m;
    int64_t budget = (cap < lim ? cap : lim) - sweeps;
    double taun = (double)(n + 1) * dt, half = taun - 0.5 * dt;
    int parts = n < 2 ? 2 : 1, t = n < 2 ? 1 : 0;
    double used = 0.0;
    for (int ph = 0; ph < parts; ph++) {
      double tt = parts == 2 ? (ph == 0 ? half : taun) : taun;
      for (int i = 1; i < m; i++) wk[i] = v[i] + w[t] * ((lo * v[i - 1] + di * v[i]) + up * v[i + 1]);
      double fwd = max_f(k * qexp(0.0 - r * tt) - s0 * qexp(0.0 - q * tt), 0.0);
      v[0] = max_f(fwd, k - s0);
      v[m] = 0.0;
      int64_t it = 0;
      double u;
      for (;;) {
        double err = 0.0;
        for (int i = 1; i < m; i++) {
          double vi = v[i];
          double gs = ((wk[i] - sub[t] * v[i - 1]) - sup[t] * v[i + 1]) / dia[t];
          double vn = max_f(ob[i], vi + om[t] * (gs - vi));
          double d = abs_f(vn - vi);
          v[i] = vn;
          err = (d > err || !(d == d)) ? d : err;
        }
        if (!(err == err)) { u = -1.0; break; }
        if (!(err > tol)) { u = (double)(it + 1); break; }
        if (it + 1 >= budget || it >= 1000) { u = -1.0; break; }
        it++;
      }
      if (u < 0.0) { fprintf(stderr, "PSOR budget exhausted\n"); exit(2); }
      used = used + u;
    }
    sweeps += (int64_t)used;
  }
  double price = max_f(v[i0], 0.0);
  free(v); free(ob); free(wk); free(sv);
  return price;
}

/* ---- implied volatility ---- */
typedef struct { int call; double a, b, lnfk, rt, target; } Iv;
static double log_ratio(double a, double b) {
  double x = a / b;
  return (x > 2.2250738585072014e-308 && x < 1.7976931348623157e+308) ? qlog(x) : qlog(a) - qlog(b);
}
/* erf for |x| < 0.84375 (the only range black reaches: |d| < 0.25, so |d / sqrt 2| < 0.18). */
static double erf_q(double x) { return erf_small(x); }
static double otm_call(double a, double b, double d1, double d2) { return max_f(a * norm_cdf(d1) - b * norm_cdf(d2), 0.0); }
static double otm_put(double a, double b, double d1, double d2) { return max_f(b * norm_cdf(0.0 - d2) - a * norm_cdf(0.0 - d1), 0.0); }
static double atm_call(double a, double b, double d1, double d2) {
  return 0.5 * (a - b) + 0.5 * (a * erf_q(d1 * 0.7071067811865476) - b * erf_q(d2 * 0.7071067811865476));
}
static double black(int call, double a, double b, double lnfk, double sd) {
  double d1 = lnfk / sd + 0.5 * sd, d2 = d1 - sd;
  if (abs_f(d1) < 0.25 && abs_f(d2) < 0.25) {
    double c = atm_call(a, b, d1, d2);
    return call ? max_f(c, max_f(a - b, 0.0)) : max_f(c - (a - b), max_f(b - a, 0.0));
  }
  if (a > b) return call ? (a - b) + otm_put(a, b, d1, d2) : otm_put(a, b, d1, d2);
  if (call) return otm_call(a, b, d1, d2);
  return (b - a) + otm_call(a, b, d1, d2);
}
static double black_scale(double a, double b, double lnfk, double sd) {
  double d1 = lnfk / sd + 0.5 * sd, d2 = d1 - sd;
  if (abs_f(d1) < 0.25 && abs_f(d2) < 0.25)
    return 0.5 * abs_f(a - b) + 0.5 * (abs_f(a * erf_q(d1 * 0.7071067811865476)) + abs_f(b * erf_q(d2 * 0.7071067811865476)));
  if (a > b) return (a - b) + (b * norm_cdf(0.0 - d2) + a * norm_cdf(0.0 - d1));
  return (b - a) + (a * norm_cdf(d1) + b * norm_cdf(d2));
}
static double residual(const Iv *p, double sigma) {
  double sd = sigma * p->rt;
  double v = sd > 0.0 ? black(p->call, p->a, p->b, p->lnfk, sd) : (p->call ? max_f(p->a - p->b, 0.0) : max_f(p->b - p->a, 0.0));
  return v - p->target;
}
static double brent(const Iv *p, double a, double fa, double b, double fb, double c, double fc, double d, double e) {
  for (int64_t n = 0;; n++) {
    if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) { c = a; fc = fa; d = b - a; e = b - a; }
    if (abs_f(fc) < abs_f(fb)) { a = b; fa = fb; b = c; fb = fc; c = a; fc = fa; }
    double tol1 = 4.440892098500626e-16 * abs_f(b) + 1e-320, xm = 0.5 * (c - b);
    if (!(abs_f(xm) > tol1) || fb == 0.0 || n >= 200) return b;
    int interp = !(abs_f(e) < tol1) && abs_f(fa) > abs_f(fb);
    double pp = 0.0, qq = 1.0;
    if (interp) {
      double s = fb / fa;
      if (a == c) { pp = (2.0 * xm) * s; qq = 1.0 - s; }
      else {
        double qf = fa / fc, rf = fb / fc;
        pp = s * (((2.0 * xm) * qf) * (qf - rf) - (b - a) * (rf - 1.0));
        qq = ((qf - 1.0) * (rf - 1.0)) * (s - 1.0);
      }
    }
    double q0 = pp > 0.0 ? 0.0 - qq : qq, p0 = abs_f(pp);
    int accept = interp && (2.0 * p0 < min_f((3.0 * xm) * q0 - abs_f(tol1 * q0), abs_f(e * q0)));
    double d2 = accept ? p0 / q0 : xm, e2 = accept ? d : xm;
    double bn = b + (abs_f(d2) > tol1 ? d2 : (xm < 0.0 ? 0.0 - tol1 : tol1));
    a = b; fa = fb; b = bn; fb = residual(p, bn); d = d2; e = e2;
  }
}
static double halley(const Iv *p, double sigma, double lo, double hi) {
  for (int64_t n = 0;; n++) {
    double sd = sigma * p->rt;
    double d1 = p->lnfk / sd + 0.5 * sd, d2 = d1 - sd;
    double f = residual(p, sigma);
    double vega = (p->a * norm_pdf(d1)) * p->rt;
    double lo2 = f < 0.0 ? sigma : lo, hi2 = f > 0.0 ? sigma : hi;
    double dn = f / vega;
    double corr = 1.0 - (0.5 * dn) * ((d1 * d2) / sigma);
    double step = (corr > 0.5 && corr < 2.0) ? dn / corr : dn;
    double cand = sigma - step;
    double next = (cand > lo2 && cand < hi2) ? cand : 0.5 * (lo2 + hi2);
    if (f == 0.0) return sigma;
    if (!(abs_f(next - sigma) > 1e-15 * next)) return next;
    if (n >= 60) {
      double flo = residual(p, lo2), fhi = residual(p, hi2);
      return brent(p, lo2, flo, hi2, fhi, lo2, flo, hi2 - lo2, hi2 - lo2);
    }
    sigma = next; lo = lo2; hi = hi2;
  }
}
static double implied_vol(int call, double s, double k, double tau, double r, double q, double price) {
  double a = s * qexp(0.0 - q * tau), b = k * qexp(0.0 - r * tau);
  double lower = call ? max_f(a - b, 0.0) : max_f(b - a, 0.0), upper = call ? a : b;
  if (!(finite_f(a) && finite_f(b) && a > 0.0 && b > 0.0)) return 0.0;
  if (price < lower) return 0.0;
  if (!(price < upper)) return 0.0;
  if (price == lower) return 0.0;
  Iv p = {call, a, b, log_ratio(a, b), sqrt(tau), price};
  double x = abs_f(p.lnfk);
  double g0 = x > 1e-12 ? sqrt((2.0 * x) / tau) : p.target / ((0.3989422804014327 * p.a) * p.rt);
  double g = !(g0 > 1e-300) ? 1e-300 : (g0 > 10.0 ? 10.0 : g0);
  double lo, hi;
  if (residual(&p, g) > 0.0) { lo = 0.0; hi = g; }
  else { lo = g; hi = 2.0 * g; while (!(residual(&p, hi) > 0.0 || hi > 16384.0)) { lo = hi; hi = 2.0 * hi; } }
  if (!(residual(&p, hi) > 0.0)) return 0.0;
  double sigma = halley(&p, (!(g < lo) && !(g > hi)) ? g : 0.5 * (lo + hi), lo, hi);
  if (!(finite_f(sigma) && sigma > 0.0)) return 0.0;
  double res = residual(&p, sigma);
  if (abs_f(res) > 1e-9 * p.target + 1.4210854715202004e-14 * black_scale(p.a, p.b, p.lnfk, sigma * p.rt)) return 0.0;
  return sigma;
}
static double bs_value(int call, double s, double k, double tau, double r, double q, double sigma) {
  double a = s * qexp(0.0 - q * tau), b = k * qexp(0.0 - r * tau), sd = sigma * sqrt(tau);
  if (!(tau > 0.0)) return call ? max_f(s - k, 0.0) : max_f(k - s, 0.0);
  if (!(sd > 0.0) || a == 0.0 || b == 0.0) return call ? max_f(a - b, 0.0) : max_f(b - a, 0.0);
  return black(call, a, b, log_ratio(a, b), sd);
}
static double iv_case(int64_t i) {
  double u = ((double)((i * 7919) % 100000) + 0.5) / 100000.0;
  double v = ((double)((i * 104729) % 99991) + 0.5) / 99991.0;
  double w = ((double)((i * 15485863) % 99989) + 0.5) / 99989.0;
  int call = i % 2 == 0;
  double k = 100.0 * qexp(0.8 * u - 0.4), tau = 0.25 + 1.75 * v, sig = 0.1 + 0.5 * w;
  double price = bs_value(call, 100.0, k, tau, 0.03, 0.01, sig);
  if (!finite_f(price)) price = 0.0;
  return implied_vol(call, 100.0, k, tau, 0.03, 0.01, price);
}
static void iv_slice(void *ctx, int64_t a, int64_t b, double *sum, double *sq) {
  (void)ctx;
  double acc = 0.0;
  for (int64_t i = a; i < b; i++) acc = acc + iv_case(i);
  *sum = acc; *sq = 0.0;
}
static double iv(int threads) {
  double sum, sq;
  run_slices(iv_slice, NULL, 100000, 64, threads, &sum, &sq);
  return sum;
}

int main(int argc, char **argv) {
  const char *wl = argc > 1 ? argv[1] : "asian";
  int threads = argc > 2 ? atoi(argv[2]) : 1;
  struct timespec t0, t1;
  clock_gettime(CLOCK_MONOTONIC, &t0);
  double x = strcmp(wl, "psor") == 0 ? psor() : (strcmp(wl, "iv") == 0 ? iv(threads) : asian(threads));
  clock_gettime(CLOCK_MONOTONIC, &t1);
  double ms = (double)(t1.tv_sec - t0.tv_sec) * 1000.0 + (double)(t1.tv_nsec - t0.tv_nsec) / 1e6;
  uint64_t bits;
  memcpy(&bits, &x, sizeof bits);
  long rss = 0;
  char line[256];
  FILE *f = fopen("/proc/self/status", "r");
  while (f && fgets(line, sizeof line, f))
    if (strncmp(line, "VmHWM:", 6) == 0) rss = strtol(line + 6, NULL, 10);
  if (f) fclose(f);
  printf("ms=%.3f sum=%016llx value=%.17g rss_kb=%ld\n", ms, (unsigned long long)bits, x, rss);
  return 0;
}
