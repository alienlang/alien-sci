/* bench/quad_nd/baseline.c -- C11 arm for 6-language QAGS / QAWO / HCubature benchmark. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const double EPS_F64 = 2.220446049250313e-16;
static const double UFLOW_F64 = 2.2250738585072014e-308;
static const double OFLOW_F64 = 1.7976931348623157e308;
static const double GM_L2 = 0.3585685828003181;
static const double GM_L4 = 0.9486832980505138;
static const double GM_L5 = 0.6882472016116853;

typedef double (*fn1d_t)(double x, const double *p);
typedef double (*fnnd_t)(const double *x, int d, const double *p);

static int64_t now_ns(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (int64_t)ts.tv_sec * 1000000000LL + (int64_t)ts.tv_nsec;
}

static uint32_t fnv_vec(const double *v, int n) {
  uint32_t h = 2166136261u;
  for (int i = 0; i < n; i++) {
    double s = v[i] * 1048576.0;
    int64_t q = (int64_t)(s < 0.0 ? s - 0.5 : s + 0.5);
    h = (h ^ (uint32_t)((uint64_t)q & 0xffffffffu)) * 16777619u;
  }
  return h;
}

static double qk_error(double err0, double resasc, double resabs) {
  double e1 = err0;
  if (resasc != 0.0 && err0 != 0.0) {
    double q = (200.0 * err0) / resasc;
    e1 = resasc * (q < 1.0 ? q * sqrt(q) : 1.0);
  }
  double fl = 50.0 * EPS_F64 * resabs;
  if (resabs > UFLOW_F64 / (50.0 * EPS_F64) && fl > e1) e1 = fl;
  return e1;
}

static void gk15_raw(fn1d_t f, const double *p, double a, double b,
                     double *out_val, double *out_err, double *out_rabs, double *out_rasc) {
  static const double xg[7] = {
    0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245
  };
  static const double wk[7] = {
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649
  };
  static const double wg[4] = {
    0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327
  };
  double c = 0.5 * a + 0.5 * b, h = 0.5 * b - 0.5 * a, dh = fabs(h);
  double fc = f(c, p), fv1[7], fv2[7];
  double resk = fc * 0.209482141084727828012999174891714;
  double resg = fc * wg[3];
  double rabs = fabs(fc) * 0.209482141084727828012999174891714;
  for (int j = 0; j < 7; j++) {
    double u = h * xg[j];
    fv1[j] = f(c - u, p); fv2[j] = f(c + u, p);
    double s = fv1[j] + fv2[j];
    resk += wk[j] * s;
    rabs += wk[j] * (fabs(fv1[j]) + fabs(fv2[j]));
    if (j & 1) resg += wg[j >> 1] * s;
  }
  double mean = 0.5 * resk;
  double rasc = 0.209482141084727828012999174891714 * fabs(fc - mean);
  for (int j = 0; j < 7; j++) rasc += wk[j] * (fabs(fv1[j] - mean) + fabs(fv2[j] - mean));
  rabs *= dh; rasc *= dh;
  *out_val = resk * h;
  *out_err = qk_error(fabs((resk - resg) * h), rasc, rabs);
  *out_rabs = rabs; *out_rasc = rasc;
}

static void gk21_raw(fn1d_t f, const double *p, double a, double b,
                     double *out_val, double *out_err, double *out_rabs, double *out_rasc) {
  static const double xg[10] = {
    0.995657163025808080735527280689003, 0.973906528517171720077964012084452,
    0.930157491355708226001207180059508, 0.865063366688984510732096688423493,
    0.780817726586416897063717578345042, 0.679409568299024406234327365114874,
    0.562757134668604683339000099272694, 0.433395394129247190799265943165784,
    0.294392862701460198131126603103866, 0.148874338981631210884826001129720
  };
  static const double wk[10] = {
    0.011694638867371874278064396062192, 0.032558162307964727478818972459390,
    0.054755896574351996031381300244580, 0.075039674810919952767043140916190,
    0.093125454583697605535065465083366, 0.109387158802297641899210590325805,
    0.123491976262065851077958109831074, 0.134709217311473325928054001771707,
    0.142775938577060080797094273138717, 0.147739104901338491374841515972068
  };
  static const double wg[5] = {
    0.066671344308688137593568809893332, 0.149451349150580593145776339657697,
    0.219086362515982043995534934228163, 0.269266719309996355091226921569469,
    0.295524224714752870173892994651338
  };
  double c = 0.5 * a + 0.5 * b, h = 0.5 * b - 0.5 * a, dh = fabs(h);
  double fc = f(c, p), fv1[10], fv2[10];
  double resk = fc * 0.149445554002916905664936468389821;
  double resg = 0.0;
  double rabs = fabs(fc) * 0.149445554002916905664936468389821;
  for (int j = 0; j < 10; j++) {
    double u = h * xg[j];
    fv1[j] = f(c - u, p); fv2[j] = f(c + u, p);
    double s = fv1[j] + fv2[j];
    resk += wk[j] * s;
    rabs += wk[j] * (fabs(fv1[j]) + fabs(fv2[j]));
    if (j & 1) resg += wg[j >> 1] * s;
  }
  double mean = 0.5 * resk;
  double rasc = 0.149445554002916905664936468389821 * fabs(fc - mean);
  for (int j = 0; j < 10; j++) rasc += wk[j] * (fabs(fv1[j] - mean) + fabs(fv2[j] - mean));
  rabs *= dh; rasc *= dh;
  *out_val = resk * h;
  *out_err = qk_error(fabs((resk - resg) * h), rasc, rabs);
  *out_rabs = rabs; *out_rasc = rasc;
}

static void wynn_step(double *ep, double *r3, int *pn, int *pnres, double *out_res, double *out_err) {
  int n = *pn;
  double cur = ep[n - 1];
  if (n < 3) { *out_res = cur; *out_err = OFLOW_F64; return; }
  (*pnres)++;
  int newelm = (n - 1) / 2;
  ep[n + 1] = cur; ep[n - 1] = OFLOW_F64;
  int num = n, k1 = n - 1;
  double best_r = cur, best_e = OFLOW_F64;
  int early = 0;
  for (int i = 1; i <= newelm; i++) {
    int k2 = k1 - 1, k3 = k1 - 2;
    double res = ep[k1 + 2], e0 = ep[k3], e1 = ep[k2], e2 = res;
    double e1abs = fabs(e1);
    double d2 = e2 - e1, err2 = fabs(d2), tol2 = fmax(fabs(e2), e1abs) * EPS_F64;
    double d3 = e1 - e0, err3 = fabs(d3), tol3 = fmax(e1abs, fabs(e0)) * EPS_F64;
    if (err2 <= tol2 && err3 <= tol3) { best_r = res; best_e = err2 + err3; early = 1; break; }
    double e3 = ep[k1]; ep[k1] = e1;
    double d1 = e1 - e3, err1 = fabs(d1), tol1 = fmax(e1abs, fabs(e3)) * EPS_F64;
    if (err1 <= tol1 || err2 <= tol2 || err3 <= tol3) { n = i + i - 1; break; }
    double ss = 1.0 / d1 + 1.0 / d2 - 1.0 / d3;
    if (!isfinite(ss) || fabs(ss * e1) <= 1.0e-4) { n = i + i - 1; break; }
    double rn = e1 + 1.0 / ss;
    ep[k1] = rn; k1 -= 2;
    double er = err2 + fabs(rn - e2) + err3;
    if (er <= best_e) { best_e = er; best_r = rn; }
  }
  if (early) { *pn = n; *out_res = best_r; *out_err = fmax(best_e, 5.0 * EPS_F64 * fabs(best_r)); return; }
  if (n == 50) n = 49;
  int ib = (num & 1) == 0 ? 1 : 0;
  int ie = newelm + 1;
  for (int i = 1; i <= ie; i++) { ep[ib] = ep[ib + 2]; ib += 2; }
  if (num != n) { int off = num - n; for (int i = 0; i < n; i++) ep[i] = ep[off + i]; }
  double e0;
  if (*pnres < 4) { r3[*pnres - 1] = best_r; e0 = OFLOW_F64; }
  else {
    e0 = fabs(best_r - r3[2]) + fabs(best_r - r3[1]) + fabs(best_r - r3[0]);
    r3[0] = r3[1]; r3[1] = r3[2]; r3[2] = best_r;
  }
  *pn = n; *out_res = best_r; *out_err = fmax(e0, 5.0 * EPS_F64 * fabs(best_r));
}

static void heap_push4(double *buf, int sz, double a, double b, double v, double e) {
  int pos = sz;
  buf[4 * pos] = a; buf[4 * pos + 1] = b; buf[4 * pos + 2] = v; buf[4 * pos + 3] = e;
  while (pos > 0) {
    int par = (pos - 1) / 2;
    if (buf[4 * pos + 3] > buf[4 * par + 3]) {
      for (int k = 0; k < 4; k++) { double t = buf[4 * pos + k]; buf[4 * pos + k] = buf[4 * par + k]; buf[4 * par + k] = t; }
      pos = par;
    } else break;
  }
}

static void heap_pop4(double *buf, int *psz, double *a, double *b, double *v, double *e) {
  *a = buf[0]; *b = buf[1]; *v = buf[2]; *e = buf[3];
  int nsz = --(*psz);
  if (nsz == 0) return;
  for (int k = 0; k < 4; k++) buf[k] = buf[4 * nsz + k];
  int pos = 0;
  for (;;) {
    int l = 2 * pos + 1, r = l + 1;
    if (l >= nsz) break;
    int best = (r < nsz && buf[4 * r + 3] > buf[4 * l + 3]) ? r : l;
    if (buf[4 * best + 3] > buf[4 * pos + 3]) {
      for (int k = 0; k < 4; k++) { double t = buf[4 * pos + k]; buf[4 * pos + k] = buf[4 * best + k]; buf[4 * best + k] = t; }
      pos = best;
    } else break;
  }
}

static double quad_qags(fn1d_t f, const double *p, double a, double b, double atol, double rtol, int cap) {
  double v0, e0, rabs0, rasc0;
  gk21_raw(f, p, a, b, &v0, &e0, &rabs0, &rasc0);
  double ebnd = fmax(atol, rtol * fabs(v0));
  if (e0 <= ebnd || cap <= 1) return v0;
  double *buf = (double *)calloc((size_t)cap * 4u, sizeof(double));
  double ep[52] = {0}, r3[3] = {0};
  buf[0] = a; buf[1] = b; buf[2] = v0; buf[3] = e0;
  ep[0] = v0;
  double area = v0, errsum = e0, res_best = v0, err_best = OFLOW_F64;
  double erlarg = e0, ertest = ebnd, small = fabs(b - a) * 0.375;
  int n = 1, hsz = 1, dsz = 0, ep_n = 1, nres = 0, ktmin = 0, ir1 = 0, ir2 = 0, ir3 = 0, ierro = 0;
  int extrap = 0, noext = 0;
  for (;;) {
    double a1, b2, r_old, e_old;
    if (!noext && extrap) {
      int do_ext = (ierro >= 3 || erlarg <= ertest);
      if (!do_ext) {
        int found = 0;
        while (hsz > 0) {
          heap_pop4(buf, &hsz, &a1, &b2, &r_old, &e_old);
          if (fabs(b2 - a1) > small) { found = 1; break; }
          int dst = cap - dsz - 1;
          buf[4 * dst] = a1; buf[4 * dst + 1] = b2; buf[4 * dst + 2] = r_old; buf[4 * dst + 3] = e_old;
          dsz++;
        }
        if (!found) do_ext = 1;
      }
      if (do_ext) {
        ep[ep_n++] = area;
        double reseps, abseps;
        wynn_step(ep, r3, &ep_n, &nres, &reseps, &abseps);
        ktmin++;
        if (ktmin > 5 && err_best < 1.0e-3 * errsum) break;
        if (isfinite(reseps) && isfinite(abseps) && abseps < err_best) {
          ktmin = 0; res_best = reseps; err_best = abseps;
          ertest = fmax(atol, rtol * fabs(reseps));
          if (err_best <= ertest) { free(buf); return res_best; }
        }
        if (ep_n == 1) noext = 1;
        while (dsz > 0) {
          int src = cap - dsz;
          heap_push4(buf, hsz++, buf[4 * src], buf[4 * src + 1], buf[4 * src + 2], buf[4 * src + 3]);
          dsz--;
        }
        small *= 0.5; erlarg = errsum; extrap = 0;
        continue;
      }
    } else {
      if (hsz == 0) break;
      heap_pop4(buf, &hsz, &a1, &b2, &r_old, &e_old);
      if (!noext && n > 1 && fabs(b2 - a1) <= small) {
        int dst = cap - dsz - 1;
        buf[4 * dst] = a1; buf[4 * dst + 1] = b2; buf[4 * dst + 2] = r_old; buf[4 * dst + 3] = e_old;
        dsz++; extrap = 1; continue;
      }
    }
    double mid = 0.5 * a1 + 0.5 * b2;
    if (mid == a1 || mid == b2 || fabs(b2 - a1) <= 100.0 * EPS_F64 * (fabs(a1) + fabs(b2)) + 1000.0 * UFLOW_F64) {
      heap_push4(buf, hsz++, a1, b2, r_old, e_old); break;
    }
    double v1, e1, ra1, sc1, v2, e2, ra2, sc2;
    gk21_raw(f, p, a1, mid, &v1, &e1, &ra1, &sc1);
    gk21_raw(f, p, mid, b2, &v2, &e2, &ra2, &sc2);
    double a12 = v1 + v2, e12 = e1 + e2;
    area += a12 - r_old; errsum = fmax(0.0, errsum + e12 - e_old);
    if (sc1 != e1 && sc2 != e2 && fabs(r_old - a12) <= 1.0e-5 * fabs(a12) && e12 >= 0.99 * e_old) {
      if (extrap) ir2++; else ir1++;
    }
    if (n > 10 && e12 > e_old) ir3++;
    if (ir2 >= 5) ierro = 3;
    ebnd = fmax(atol, rtol * fabs(area)); ertest = ebnd;
    erlarg = fmax(0.0, erlarg - e_old);
    if (fabs(mid - a1) > small) erlarg += e12;
    heap_push4(buf, hsz++, a1, mid, v1, e1);
    heap_push4(buf, hsz++, mid, b2, v2, e2);
    n++;
    if (errsum <= ebnd || ir1 + ir2 >= 10 || ir3 >= 20 || n >= cap) break;
  }
  double sv = 0.0, se = 0.0;
  for (int i = 0; i < hsz; i++) { sv += buf[4 * i + 2]; se += buf[4 * i + 3]; }
  for (int i = cap - dsz; i < cap; i++) { sv += buf[4 * i + 2]; se += buf[4 * i + 3]; }
  free(buf);
  return (isfinite(res_best) && isfinite(err_best) && err_best < se) ? res_best : sv;
}

static double qagi_both_wrap(double t, const double *p) {
  double u = (1.0 - t) / t;
  double aa = p[0], bb = p[1];
  double fx = 2.0 * exp(-aa * u * u) * cos(bb * u);
  return fx == 0.0 ? 0.0 : (fx / t) / t;
}

/* ---- Workload 2: QAWO ---- */
static const double COS24[13] = {
  1.0, 0.9914448613738104, 0.9659258262890683, 0.9238795325112867,
  0.8660254037844387, 0.7933533402912352, 0.7071067811865476, 0.6087614290087207,
  0.5, 0.38268343236508984, 0.25881904510252074, 0.13052619222005157, 0.0
};

static double cos24_at(int idx) {
  int r = idx % 48;
  if (r <= 12) return COS24[r];
  if (r <= 24) return -COS24[24 - r];
  if (r <= 36) return -COS24[r - 24];
  return COS24[48 - r];
}

static double solve_tri_anchor(double ap, double p2, double sp, double cp, double m1, double m2,
                               int start_m, double *vout) {
  int sz = 49 - start_m;
  double asub[48], d0[48], u1[48], u2[48], rhs[48];
  for (int idx = 0; idx < sz; idx++) {
    int m = idx + start_m;
    double k = (double)(2 * m);
    u2[idx] = 0.0;
    if (m == 1) {
      asub[idx] = 0.0; d0[idx] = 2.0 - p2 / 12.0; u1[idx] = p2 / 24.0;
      rhs[idx] = -4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0;
    } else {
      asub[idx] = p2 / (2.0 * (k - 1.0) * (k - 2.0));
      d0[idx] = 2.0 - p2 / (k * k - 1.0);
      u1[idx] = p2 / (2.0 * (k + 1.0) * (k + 2.0));
      rhs[idx] = -4.0 * cp / (k * k - 1.0)
        - 2.0 * ap * sp / ((k + 1.0) * ((k + 1.0) * (k + 1.0) - 1.0))
        + 2.0 * ap * sp / ((k - 1.0) * ((k - 1.0) * (k - 1.0) - 1.0));
    }
  }
  if (start_m == 2) rhs[0] -= asub[0] * m2;
  double vend = -2.0 * cp / (98.0 * 98.0 - 1.0);
  rhs[sz - 1] -= u1[sz - 1] * vend;
  double mpiv = OFLOW_F64;
  for (int i = 0; i < sz - 1; i++) {
    if (fabs(asub[i + 1]) > fabs(d0[i])) {
      double t;
      t = d0[i]; d0[i] = asub[i + 1]; asub[i + 1] = t;
      t = u1[i]; u1[i] = d0[i + 1]; d0[i + 1] = t;
      t = u2[i]; u2[i] = u1[i + 1]; u1[i + 1] = t;
      t = rhs[i]; rhs[i] = rhs[i + 1]; rhs[i + 1] = t;
    }
    if (fabs(d0[i]) < mpiv) mpiv = fabs(d0[i]);
    double fac = d0[i] == 0.0 ? 0.0 : asub[i + 1] / d0[i];
    d0[i + 1] -= fac * u1[i]; u1[i + 1] -= fac * u2[i]; rhs[i + 1] -= fac * rhs[i];
  }
  if (fabs(d0[sz - 1]) < mpiv) mpiv = fabs(d0[sz - 1]);
  vout[sz - 1] = rhs[sz - 1] / d0[sz - 1];
  vout[sz - 2] = (rhs[sz - 2] - u1[sz - 2] * vout[sz - 1]) / d0[sz - 2];
  for (int i = sz - 3; i >= 0; i--) {
    vout[i] = (rhs[i] - u1[i] * vout[i + 1] - u2[i] * vout[i + 2]) / d0[i];
  }
  return mpiv;
}

static void qawo_moments(double p, double *M) {
  double ap = fabs(p), sp = sin(ap), cp = cos(ap), p2 = ap * ap;
  double m0 = 2.0 * sp / ap;
  double m1 = 2.0 * (sp - ap * cp) / p2;
  double m2 = (2.0 * (p2 - 4.0) * sp + 8.0 * ap * cp) / (p2 * ap);
  M[0] = m0; M[1] = m1; M[2] = m2;
  if (ap > 24.0) {
    for (int k = 2; k < 24; k++) {
      double kf = (double)k, k2m1 = kf * kf - 1.0;
      if (k & 1) M[k + 1] = (kf + 1.0) * (M[k - 1] / (kf - 1.0) - (2.0 * M[k] + 4.0 * sp / k2m1) / ap);
      else M[k + 1] = (kf + 1.0) * (M[k - 1] / (kf - 1.0) + (2.0 * M[k] + 4.0 * cp / k2m1) / ap);
    }
  } else {
    double v2[48], v1[48];
    double piv2 = solve_tri_anchor(ap, p2, sp, cp, m1, m2, 2, v2);
    double lhs1 = (2.0 - p2 / 12.0) * m2 + (p2 / 24.0) * v2[0];
    double rhs1 = -4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0;
    double res2 = fabs(lhs1 - rhs1);
    const double *vsel = v2;
    int sm = 2;
    if (!(res2 <= 1.0e-10 && piv2 >= 1.0e-3)) {
      solve_tri_anchor(ap, p2, sp, cp, m1, m2, 1, v1);
      if (fabs(v1[0] - m2) <= res2) { vsel = v1; sm = 1; }
    }
    for (int m = 1; m <= 12; m++) M[2 * m] = (m == 1 && sm == 2) ? m2 : vsel[m - sm];
    for (int m = 1; m < 12; m++) {
      double k = (double)(2 * m + 1);
      M[2 * m + 1] = -2.0 * sp / (k * k - 1.0) - 0.5 * ap * (M[2 * m + 2] / (k + 1.0) - M[2 * m] / (k - 1.0));
    }
  }
  if (p < 0.0) for (int k = 1; k < 25; k += 2) M[k] = -M[k];
}

static double qawo_integrand_w(double x, const double *p) {
  double d = x - 0.6;
  double fv = exp(-p[0] * x) / (1.0 + p[1] * d * d);
  return p[3] > 0.5 ? fv * cos(p[2] * x) : fv * sin(p[2] * x);
}

static void qawo_panel(double a, double b, const double *p, double *out_v, double *out_e) {
  double c = 0.5 * a + 0.5 * b, h = 0.5 * b - 0.5 * a;
  double omega = p[2], pp = omega * h, ap = fabs(pp);
  int is_cos = p[3] > 0.5;
  if (ap <= 4.0) {
    double ra, sc;
    gk15_raw(qawo_integrand_w, p, a, b, out_v, out_e, &ra, &sc);
    return;
  }
  double fe[13], fo[12];
  for (int j = 0; j < 12; j++) {
    double d = h * COS24[j];
    double xp = c + d, xm = c - d;
    double dp = xp - 0.6, dm = xm - 0.6;
    double fp = exp(-p[0] * xp) / (1.0 + p[1] * dp * dp);
    double fm = exp(-p[0] * xm) / (1.0 + p[1] * dm * dm);
    fe[j] = 0.5 * (fp + fm); fo[j] = 0.5 * (fp - fm);
  }
  double dc = c - 0.6;
  fe[12] = exp(-p[0] * c) / (1.0 + p[1] * dc * dc);
  double c24[25], c12[13], ms[25];
  for (int k = 0; k <= 24; k++) {
    if ((k & 1) == 0) {
      int r = k >> 1;
      double s = 0.5 * fe[0] + ((r & 1) ? -0.5 : 0.5) * fe[12];
      for (int j = 1; j < 12; j++) s += fe[j] * cos24_at(k * j);
      double v = s * (2.0 / 12.0);
      c24[k] = (k == 0 || k == 24) ? 0.5 * v : v;
    } else {
      double s = 0.5 * fo[0];
      for (int j = 1; j < 12; j++) s += fo[j] * cos24_at(k * j);
      c24[k] = s * (2.0 / 12.0);
    }
  }
  for (int k = 0; k <= 12; k++) {
    if ((k & 1) == 0) {
      int r = k >> 1;
      double s = 0.5 * fe[0] + ((r & 1) ? -0.5 : 0.5) * fe[12];
      for (int j = 1; j < 6; j++) s += fe[2 * j] * cos24_at(k * j * 2);
      double v = s * (2.0 / 6.0);
      c12[k] = (k == 0 || k == 12) ? 0.5 * v : v;
    } else {
      double s = 0.5 * fo[0];
      for (int j = 1; j < 6; j++) s += fo[2 * j] * cos24_at(k * j * 2);
      c12[k] = s * (2.0 / 6.0);
    }
  }
  qawo_moments(pp, ms);
  double ev24 = 0.0, od24 = 0.0, ev12 = 0.0, od12 = 0.0;
  for (int k = 0; k <= 24; k += 2) ev24 += c24[k] * ms[k];
  for (int k = 1; k < 24; k += 2) od24 += c24[k] * ms[k];
  for (int k = 0; k <= 12; k += 2) ev12 += c12[k] * ms[k];
  for (int k = 1; k < 12; k += 2) od12 += c12[k] * ms[k];
  double co = cos(omega * c), si = sin(omega * c);
  double v24 = h * (is_cos ? (co * ev24 - si * od24) : (si * ev24 + co * od24));
  double v12 = h * (is_cos ? (co * ev12 - si * od12) : (si * ev12 + co * od12));
  double tail = fabs(c24[22]) + fabs(c24[23]) + fabs(c24[24]);
  *out_v = v24;
  *out_e = fmax(fmax(fabs(v24 - v12), fabs(h) * tail * (2.0 / ap)), 50.0 * EPS_F64 * fabs(v24));
}

static double quad_qawo(double a, double b, const double *p, double atol, double rtol, int cap) {
  double v0, e0;
  qawo_panel(a, b, p, &v0, &e0);
  if (e0 <= fmax(atol, rtol * fabs(v0)) || cap <= 1) return v0;
  double *buf = (double *)calloc((size_t)cap * 4u, sizeof(double));
  buf[0] = a; buf[1] = b; buf[2] = v0; buf[3] = e0;
  int n = 1, hsz = 1, stall = 0;
  double area = v0, errsum = e0;
  for (;;) {
    double a1, b2, r0, e_old;
    heap_pop4(buf, &hsz, &a1, &b2, &r0, &e_old);
    double mid = 0.5 * a1 + 0.5 * b2;
    if (mid == a1 || mid == b2) { heap_push4(buf, hsz++, a1, b2, r0, e_old); break; }
    double v1, e1, v2, e2;
    qawo_panel(a1, mid, p, &v1, &e1);
    qawo_panel(mid, b2, p, &v2, &e2);
    double a12 = v1 + v2, e12 = e1 + e2;
    area += a12 - r0; errsum = fmax(0.0, errsum + e12 - e_old);
    if (fabs(r0 - a12) <= 1.0e-5 * fabs(a12) && e12 >= 0.99 * e_old) stall++;
    heap_push4(buf, hsz++, a1, mid, v1, e1);
    heap_push4(buf, hsz++, mid, b2, v2, e2);
    n++;
    if (errsum <= fmax(atol, rtol * fabs(area)) || stall >= 15 || n >= cap) break;
  }
  double sv = 0.0;
  for (int i = 0; i < hsz; i++) sv += buf[4 * i + 2];
  free(buf);
  return sv;
}

/* ---- Workload 3: Genz-Malik HCubature ---- */
static void gm7_eval(fnnd_t f, const double *p, const double *c, const double *h, int d,
                     double *out_val, double *out_err, int *out_ax) {
  double pt[12];
  memcpy(pt, c, (size_t)d * sizeof(double));
  double s1 = f(pt, d, p), s2 = 0.0, s3 = 0.0;
  int best_ax = -1; double best_d4 = -1.0, best_hw = -1.0;
  for (int i = 0; i < d; i++) {
    double ci = c[i], hi = h[i], ahi = fabs(hi);
    double d2 = GM_L2 * hi, d3 = GM_L4 * hi;
    pt[i] = ci + d2; double f2p = f(pt, d, p);
    pt[i] = ci - d2; double f2m = f(pt, d, p);
    pt[i] = ci + d3; double f3p = f(pt, d, p);
    pt[i] = ci - d3; double f3m = f(pt, d, p);
    pt[i] = ci;
    double v2 = f2p + f2m, v3 = f3p + f3m;
    s2 += v2; s3 += v3;
    double d4 = fabs((v3 - 2.0 * s1) - 7.0 * (v2 - 2.0 * s1));
    int can = (ahi > 100.0 * EPS_F64 * (fabs(ci) + ahi) + 1000.0 * UFLOW_F64 &&
               ci - 0.5 * ahi != ci && ci + 0.5 * ahi != ci);
    if (can && (best_ax < 0 || d4 > 1.1 * best_d4 || (d4 >= 0.9 * best_d4 && ahi > best_hw))) {
      best_ax = i; best_d4 = d4; best_hw = ahi;
    }
  }
  double s4 = 0.0;
  for (int i = 0; i < d - 1; i++) {
    double ci = c[i], di = GM_L4 * h[i];
    for (int j = i + 1; j < d; j++) {
      double cj = c[j], dj = GM_L4 * h[j];
      pt[i] = ci + di; pt[j] = cj + dj; s4 += f(pt, d, p);
      pt[j] = cj - dj; s4 += f(pt, d, p);
      pt[i] = ci - di; pt[j] = cj + dj; s4 += f(pt, d, p);
      pt[j] = cj - dj; s4 += f(pt, d, p);
      pt[j] = cj;
    }
    pt[i] = ci;
  }
  for (int i = 0; i < d; i++) pt[i] = c[i] - GM_L5 * h[i];
  double s5 = 0.0;
  int ncorn = 1 << d, gcur = 0;
  for (int step = 0; step < ncorn; step++) {
    s5 += f(pt, d, p);
    int nxt = step + 1;
    if (nxt < ncorn) {
      int gnxt = nxt ^ (nxt >> 1), diff = gcur ^ gnxt;
      int bit = __builtin_ctz((unsigned)diff);
      pt[bit] = (gnxt & diff) ? (c[bit] + GM_L5 * h[bit]) : (c[bit] - GM_L5 * h[bit]);
      gcur = gnxt;
    }
  }
  double vol = 1.0;
  for (int i = 0; i < d; i++) vol *= 2.0 * h[i];
  double df = (double)d;
  double w1 = (12824.0 - 9120.0 * df + 400.0 * df * df) / 19683.0;
  double w2 = 980.0 / 6561.0, w3 = (1820.0 - 400.0 * df) / 19683.0;
  double w4 = 200.0 / 19683.0, w5 = 6859.0 / (19683.0 * (double)ncorn);
  double wp1 = (729.0 - 950.0 * df + 50.0 * df * df) / 729.0;
  double wp2 = 245.0 / 486.0, wp3 = (265.0 - 100.0 * df) / 1458.0, wp4 = 25.0 / 729.0;
  double i7 = vol * (w1 * s1 + w2 * s2 + w3 * s3 + w4 * s4 + w5 * s5);
  double i5 = vol * (wp1 * s1 + wp2 * s2 + wp3 * s3 + wp4 * s4);
  *out_val = i7; *out_err = fabs(i7 - i5); *out_ax = best_ax;
}

static void bheap_push(double *buf, int sz, int d, int stride,
                       const double *c, const double *h, double val, double err, int ax) {
  int pos = sz, eoff = 2 * d + 1;
  double *dst = buf + (size_t)pos * (size_t)stride;
  memcpy(dst, c, (size_t)d * sizeof(double));
  memcpy(dst + d, h, (size_t)d * sizeof(double));
  dst[2 * d] = val; dst[eoff] = err; dst[2 * d + 2] = (double)ax;
  while (pos > 0) {
    int par = (pos - 1) / 2;
    double *pcur = buf + (size_t)pos * (size_t)stride;
    double *ppar = buf + (size_t)par * (size_t)stride;
    if (pcur[eoff] > ppar[eoff]) {
      for (int k = 0; k < stride; k++) { double t = pcur[k]; pcur[k] = ppar[k]; ppar[k] = t; }
      pos = par;
    } else break;
  }
}

static void bheap_drop(double *buf, int *psz, int d, int stride) {
  int nsz = --(*psz), eoff = 2 * d + 1;
  if (nsz == 0) return;
  memcpy(buf, buf + (size_t)nsz * (size_t)stride, (size_t)stride * sizeof(double));
  int pos = 0;
  for (;;) {
    int l = 2 * pos + 1, r = l + 1;
    if (l >= nsz) break;
    int best = (r < nsz && buf[(size_t)r * (size_t)stride + eoff] > buf[(size_t)l * (size_t)stride + eoff]) ? r : l;
    double *ppos = buf + (size_t)pos * (size_t)stride;
    double *pbest = buf + (size_t)best * (size_t)stride;
    if (pbest[eoff] > ppos[eoff]) {
      for (int k = 0; k < stride; k++) { double t = ppos[k]; ppos[k] = pbest[k]; pbest[k] = t; }
      pos = best;
    } else break;
  }
}

static double quad_hcubature(fnnd_t f, const double *p, int d, double atol, double rtol, int cap) {
  double c0[12], h0[12];
  for (int i = 0; i < d; i++) { c0[i] = 0.5; h0[i] = 0.5; }
  double v0, e0; int ax0;
  gm7_eval(f, p, c0, h0, d, &v0, &e0, &ax0);
  if (e0 <= fmax(atol, rtol * fabs(v0)) || cap <= 1) return v0;
  int stride = 2 * d + 3;
  double *buf = (double *)calloc((size_t)cap * (size_t)stride, sizeof(double));
  bheap_push(buf, 0, d, stride, c0, h0, v0, e0, ax0);
  int n = 1; double area = v0, errsum = e0;
  for (;;) {
    int ax = (int)buf[2 * d + 2];
    if (ax < 0) break;
    double cc[12], hh[12];
    memcpy(cc, buf, (size_t)d * sizeof(double));
    memcpy(hh, buf + d, (size_t)d * sizeof(double));
    double vo = buf[2 * d], eo = buf[2 * d + 1];
    bheap_drop(buf, &n, d, stride);
    double hhalf = 0.5 * hh[ax], ca = cc[ax];
    hh[ax] = hhalf;
    double cl[12], cr[12];
    memcpy(cl, cc, (size_t)d * sizeof(double)); memcpy(cr, cc, (size_t)d * sizeof(double));
    cl[ax] = ca - hhalf; cr[ax] = ca + hhalf;
    double vl, el, vr, er; int axl, axr;
    gm7_eval(f, p, cl, hh, d, &vl, &el, &axl);
    gm7_eval(f, p, cr, hh, d, &vr, &er, &axr);
    area += (vl + vr) - vo; errsum = fmax(0.0, errsum + (el + er) - eo);
    bheap_push(buf, n++, d, stride, cl, hh, vl, el, axl);
    bheap_push(buf, n++, d, stride, cr, hh, vr, er, axr);
    if (errsum <= fmax(atol, rtol * fabs(area))) {
      double sv = 0.0, se = 0.0;
      for (int i = 0; i < n; i++) { sv += buf[(size_t)i * (size_t)stride + 2 * d]; se += buf[(size_t)i * (size_t)stride + 2 * d + 1]; }
      if (se <= fmax(atol, rtol * fabs(sv)) || n >= cap) { free(buf); return sv; }
      area = sv; errsum = se;
    } else if (n >= cap) break;
  }
  double sv = 0.0;
  for (int i = 0; i < n; i++) sv += buf[(size_t)i * (size_t)stride + 2 * d];
  free(buf);
  return sv;
}

static double f_qags_0(double x, const double *p) { return pow(x, -p[0]) * exp(-p[1] * x); }
static double f_qags_1(double x, const double *p) { double d = x - p[2]; return cos(p[0] * x) / (1.0 + p[1] * d * d); }
static double f_pp3(const double *x, int d, const double *p) {
  (void)d; (void)p;
  double d0 = x[0] - 0.35, d1 = x[1] - 0.52, d2 = x[2] - 0.68;
  return 1.0 / ((0.25 + d0 * d0) * (0.25 + d1 * d1) * (0.25 + d2 * d2));
}
static double f_cp3(const double *x, int d, const double *p) {
  (void)d; (void)p;
  double s = 1.0 + 0.6 * x[0] + 0.5 * x[1] + 0.4 * x[2], s2 = s * s;
  return 1.0 / (s2 * s2);
}
static double f_g3(const double *x, int d, const double *p) {
  (void)d; (void)p;
  return exp(-(1.5 * x[0] * x[0] + 2.5 * x[1] * x[1] + 3.5 * x[2] * x[2]));
}
static double f_pp4(const double *x, int d, const double *p) {
  (void)d; (void)p;
  double d0 = x[0] - 0.3, d1 = x[1] - 0.45, d2 = x[2] - 0.55, d3 = x[3] - 0.7;
  return 1.0 / ((0.36 + d0 * d0) * (0.36 + d1 * d1) * (0.36 + d2 * d2) * (0.36 + d3 * d3));
}
static double f_cp4(const double *x, int d, const double *p) {
  (void)d; (void)p;
  double s = 1.0 + 0.35 * x[0] + 0.3 * x[1] + 0.25 * x[2] + 0.2 * x[3], s2 = s * s;
  return 1.0 / (s2 * s2 * s);
}
static double f_g4(const double *x, int d, const double *p) {
  (void)d; (void)p;
  return exp(-(0.5 * x[0] * x[0] + x[1] * x[1] + 1.5 * x[2] * x[2] + 2.0 * x[3] * x[3]));
}

int main(void) {
  double out1[500], out2[200], out3[6];
  int64_t t0 = now_ns();
  for (int i = 0; i < 500; i++) {
    int kind = i % 3;
    if (kind == 0) {
      double p[2] = { 0.2 + 0.72 * ((double)(i / 3) / 167.0), 0.25 + 0.01 * (double)(i % 29) };
      out1[i] = quad_qags(f_qags_0, p, 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
    } else if (kind == 1) {
      double p[3] = { 6.0 + (double)(i % 25), 20.0 + 2.0 * (double)(i % 31), 0.2 + 0.6 * ((double)(i % 17) / 17.0) };
      out1[i] = quad_qags(f_qags_1, p, 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
    } else {
      double p[2] = { 0.5 + 0.02 * (double)(i % 41), 0.5 + 0.1 * (double)(i % 19) };
      out1[i] = quad_qags(qagi_both_wrap, p, 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
    }
  }
  int64_t t1 = now_ns();
  for (int i = 0; i < 200; i++) {
    double p[4] = {
      0.3 + 0.02 * (double)(i % 37),
      10.0 + 1.5 * (double)(i % 23),
      100.0 + 49900.0 * ((double)i / 199.0),
      (i & 1) == 0 ? 1.0 : 0.0
    };
    out2[i] = quad_qawo(0.0, 1.5, p, 1.0e-11, 1.0e-11, 200);
  }
  int64_t t2 = now_ns();
  out3[0] = quad_hcubature(f_pp3, NULL, 3, 1.0e-8, 1.0e-8, 4000);
  out3[1] = quad_hcubature(f_cp3, NULL, 3, 1.0e-8, 1.0e-8, 4000);
  out3[2] = quad_hcubature(f_g3,  NULL, 3, 1.0e-8, 1.0e-8, 4000);
  out3[3] = quad_hcubature(f_pp4, NULL, 4, 1.0e-8, 1.0e-8, 6000);
  out3[4] = quad_hcubature(f_cp4, NULL, 4, 1.0e-8, 1.0e-8, 6000);
  out3[5] = quad_hcubature(f_g4,  NULL, 4, 1.0e-8, 1.0e-8, 6000);
  int64_t t3 = now_ns();
  printf("%lld %lld %lld %u %u %u\n",
         (long long)(t1 - t0), (long long)(t2 - t1), (long long)(t3 - t2),
         fnv_vec(out1, 500), fnv_vec(out2, 200), fnv_vec(out3, 6));
  return 0;
}
