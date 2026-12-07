/* Reference arm: dense GGA, subdivided GL8, and modified Picard/Thomas in
 * double. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void require(int ok) {
  if (!ok) {
    fputs("hydrology reference did not converge\n", stderr);
    exit(1);
  }
}

static int64_t mix(int64_t h, double x) {
  return (((h * 65599) + ((int64_t)(0.5 + (1000000.0 * (x + 1000.0))))) %
          1000000007);
}

static int64_t lanes(int64_t h, const double *a, int64_t n) {
  int64_t v = h;
  for (int64_t i = 0; i < n; ++i) {
    v = mix(v, a[i]);
  }
  return v;
}

static void nodes(double *d, int64_t step) {
  int64_t hour = step;
  if (step >= 25) {
    hour = (49 - step);
  }
  for (int64_t i = 1; i < 63; ++i) {
    d[i] = ((0.001 + (2e-05 * ((double)(i % 9)))) *
            (0.85 + (0.02 * ((double)hour))));
  }
}

static void edge_setup(int64_t *ends, double *geom) {
  int64_t k = 0;
  for (int64_t i = 0; i < 64; ++i) {
    if ((i % 8) < 7) {
      ends[(2 * k)] = i;
      ends[((2 * k) + 1)] = (i + 1);
      geom[(2 * k)] = 150.0;
      geom[((2 * k) + 1)] = 0.2;
      k = (k + 1);
    }
    if (i < 56) {
      ends[(2 * k)] = i;
      ends[((2 * k) + 1)] = (i + 8);
      geom[(2 * k)] = 180.0;
      geom[((2 * k) + 1)] = 0.18;
      k = (k + 1);
    }
  }
}

static double hazen_g(const double *geom, int64_t k, double q) {
  return (((10.67 * geom[(2 * k)]) /
           (pow(130.0, 1.852) * pow(geom[((2 * k) + 1)], 4.871))) *
          pow(fabs(q), 0.852));
}

static void audit(const int64_t *ends, const double *geom, const double *demand,
                  const double *h, const double *q, double *err) {
  double accum[64] = {0};
  err[0] = 0.0;
  err[1] = 0.0;
  for (int64_t k = 0; k < 112; ++k) {
    int64_t i = ends[(2 * k)];
    int64_t j = ends[((2 * k) + 1)];
    double flow = q[k];
    double e = fabs(((hazen_g(geom, k, flow) * flow) - (h[i] - h[j])));
    require(isfinite(e));
    if (e > err[1]) {
      err[1] = e;
    }
    accum[i] = (accum[i] + flow);
    accum[j] = (accum[j] - flow);
  }
  for (int64_t i = 1; i < 63; ++i) {
    double e = fabs((accum[i] + demand[i]));
    require(isfinite(e));
    if (e > err[0]) {
      err[0] = e;
    }
  }
}

static int64_t root(const int64_t *parent, int64_t start) {
  int64_t i = start;
  while (parent[i] != i) {
    i = parent[i];
  }
  return i;
}

static void certify(const int64_t *ends) {
  int64_t parent[65] = {0};
  for (int64_t i = 1; i < 63; ++i) {
    parent[i] = i;
  }
  parent[0] = 64;
  parent[63] = 64;
  parent[64] = 64;
  for (int64_t k = 0; k < 112; ++k) {
    int64_t a = root(parent, ends[(2 * k)]);
    int64_t b = root(parent, ends[((2 * k) + 1)]);
    if (a < b) {
      parent[a] = b;
    } else {
      parent[b] = a;
    }
  }
  for (int64_t i = 0; i < 64; ++i) {
    require((root(parent, i) == 64));
  }
}

static void stamp(const int64_t *ends, const double *geom, const double *demand,
                  const double *h, const double *q, double *a) {
  a[0] = 1.0;
  a[((63 * 65) + 63)] = 1.0;
  for (int64_t i = 1; i < 63; ++i) {
    a[((i * 65) + 64)] = (-demand[i]);
  }
  for (int64_t k = 0; k < 112; ++k) {
    int64_t i = ends[(2 * k)];
    int64_t j = ends[((2 * k) + 1)];
    double flow = q[k];
    double g = hazen_g(geom, k, flow);
    double slope = (1.852 * g);
    if (slope < 1e-10) {
      slope = 1e-10;
    }
    double w = (1.0 / slope);
    double v = (flow - (w * ((g * flow) - (h[i] - h[j]))));
    a[(4160 + (2 * k))] = w;
    a[(4161 + (2 * k))] = v;
    if ((i != 0) && (i != 63)) {
      a[((i * 65) + i)] = (a[((i * 65) + i)] + w);
      a[((i * 65) + 64)] = (a[((i * 65) + 64)] - v);
    }
    if ((j != 0) && (j != 63)) {
      a[((j * 65) + j)] = (a[((j * 65) + j)] + w);
      a[((j * 65) + 64)] = (a[((j * 65) + 64)] + v);
    }
    if ((i != 0) && (i != 63) && (j != 0) && (j != 63)) {
      a[((i * 65) + j)] = (a[((i * 65) + j)] - w);
      a[((j * 65) + i)] = (a[((j * 65) + i)] - w);
    }
  }
}

static void subrow(double *a, int64_t dst, int64_t src, int64_t n, double f) {
  for (int64_t i = 0; i < n; ++i)
    a[dst + i] -= f * a[src + i];
}

static void schur(double *a, double *dh) {
  for (int64_t k = 0; k < 64; ++k) {
    int64_t off = ((k * 65) + k);
    double p = a[off];
    require(((p > 0.0) && isfinite(p)));
    for (int64_t row = (k + 1); row < 64; ++row) {
      int64_t dst = ((row * 65) + k);
      double f = (a[dst] / p);
      if (f != 0.0) {
        subrow(a, (dst + 1), (off + 1), (64 - k), f);
      }
    }
  }
  int64_t i = 63;
  while (i >= 0) {
    int64_t off = (i * 65);
    double v = a[(off + 64)];
    for (int64_t j = (i + 1); j < 64; ++j) {
      v = (v - (a[(off + j)] * dh[j]));
    }
    dh[i] = (v / a[(off + i)]);
    i = (i - 1);
  }
}

static void pipe_step(const int64_t *ends, const double *geom, const double *d,
                      double *h, double *q) {
  double nh[64] = {0};
  double nq[112] = {0};
  double err[2] = {0};
  for (int64_t i = 0; i < 64; ++i) {
    h[i] = 60.0;
  }
  h[0] = 61.0;
  h[63] = 58.0;
  for (int64_t k = 0; k < 112; ++k) {
    q[k] = 0.001;
  }
  audit(ends, geom, d, h, q, err);
  for (int64_t it = 0; it < 201; ++it) {
    double a[4384] = {0};
    stamp(ends, geom, d, h, q, a);
    certify(ends);
    if ((err[0] < 2e-13) && (err[1] < 2e-13)) {
      return;
    }
    require((it < 200));
    double dh[64] = {0};
    schur(a, dh);
    double scale = 1.0;
    double prev = (err[0] + err[1]);
    for (int64_t trial = 0; trial < 25; ++trial) {
      require((trial < 24));
      for (int64_t i = 0; i < 64; ++i) {
        nh[i] = (h[i] + (scale * dh[i]));
      }
      for (int64_t k = 0; k < 112; ++k) {
        int64_t i = ends[(2 * k)];
        int64_t j = ends[((2 * k) + 1)];
        double fresh =
            (a[(4161 + (2 * k))] + (a[(4160 + (2 * k))] * (dh[i] - dh[j])));
        nq[k] = (q[k] + (scale * (fresh - q[k])));
      }
      audit(ends, geom, d, nh, nq, err);
      if ((err[0] + err[1]) < prev) {
        for (int64_t i = 0; i < 64; ++i) {
          h[i] = nh[i];
        }
        for (int64_t k = 0; k < 112; ++k) {
          q[k] = nq[k];
        }
        break;
      }
      scale = (scale * 0.5);
    }
  }
  require(0);
}

static int64_t pipe(void) {
  int64_t ends[224] = {0};
  double geom[224] = {0};
  edge_setup(ends, geom);
  double a[64] = {0};
  double b[112] = {0};
  double d[64] = {0};
  int64_t ck = 0;
  for (int64_t i = 0; i < 50; ++i) {
    nodes(d, i);
    pipe_step(ends, geom, d, a, b);
    ck = lanes(lanes(ck, a, 64), b, 112);
  }
  return ck;
}

static double exp_offset(double s) {
  if (fabs(s) < 0.015625) {
    return (
        s *
        (1.0 +
         (s * (0.5 +
               (s * (0.16666666666666666 +
                     (s * (0.041666666666666664 +
                           (s * (0.008333333333333333 +
                                 (s * (0.001388888888888889 +
                                       (s * 0.0001984126984126984)))))))))))));
  }
  return (exp(s) - 1.0);
}

static double density(const double *g, double s) {
  double delta = 0.0;
  if (fabs(s) < 1.0) {
    double v = exp_offset(s);
    delta = (v * ((g[0] - g[1]) + (g[1] * (v / (1.0 + v)))));
  } else {
    delta = ((exp((g[2] + s)) + exp((g[3] - s))) - g[4]);
  }
  return exp((-delta));
}

static double quad_pair(const double *g, double c, double h, double x,
                        double w) {
  double d = (h * x);
  return (w * (density(g, (c - d)) + density(g, (c + d))));
}

static double gauss8(const double *g, double a, double b) {
  double c = (0.5 * (a + b));
  double v = (0.5 * (b - a));
  return (v * (((quad_pair(g, c, v, 0.1834346424956498, 0.362683783378362) +
                 quad_pair(g, c, v, 0.525532409916329, 0.3137066458778873)) +
                quad_pair(g, c, v, 0.7966664774136267, 0.2223810344533745)) +
               quad_pair(g, c, v, 0.9602898564975363, 0.1012285362903763)));
}

static double adaptive(const double *g, double lo, double hi, double whole,
                       double tol, int64_t depth) {
  double mid = (0.5 * (lo + hi));
  double p = gauss8(g, lo, mid);
  double q = gauss8(g, mid, hi);
  double two = (p + q);
  if (fabs((two - whole)) <= (tol + (4e-15 * fabs(two)))) {
    return two;
  }
  require((depth > 0));
  return (adaptive(g, lo, mid, p, (0.5 * tol), (depth - 1)) +
          adaptive(g, mid, hi, q, (0.5 * tol), (depth - 1)));
}

static double hantush(double u, double rho) {
  double half = (rho * 0.5);
  double a = half;
  double b = half;
  if (u > half) {
    a = u;
    b = (half * (half / a));
  }
  double peak = (a + b);
  if (peak > 745.1332191019412) {
    return 0.0;
  }
  double lh = (log(rho) - 0.6931471805599453);
  double la = lh;
  double lb = lh;
  if (u > half) {
    la = log(u);
    lb = ((2.0 * lh) - la);
  }
  double g[5] = {a, b, la, lb, peak};
  double cut = (peak + 42.0);
  double lhi = log((0.5 * (cut + sqrt(((cut - rho) * (cut + rho))))));
  double lo = (lb - lhi);
  double hi = (lhi - la);
  if (u > 0.0) {
    double start = (log(u) - la);
    if (start > lo) {
      lo = start;
    }
  }
  double acc = 0.0;
  double err = 0.0;
  while (lo < hi) {
    double right = (lo + 2.0);
    if (right > hi) {
      right = hi;
    }
    double y = (adaptive(g, lo, right, gauss8(g, lo, right), 2e-17, 14) - err);
    double sum_next = (acc + y);
    err = ((sum_next - acc) - y);
    acc = sum_next;
    lo = right;
  }
  if (peak > 700.0) {
    return exp((log(acc) - peak));
  }
  return (exp((-peak)) * acc);
}

static int64_t well(void) {
  double rows[12] = {55.0,  130.0, 0.004, 0.0,   (-80.0), (-30.0),
                     0.006, 15.0,  110.0, 220.0, 0.005,   30.0};
  int64_t ck = 0;
  for (int64_t i = 0; i < 5000; ++i) {
    double x = (0.25 + (2.0 * ((double)(i % 100))));
    double y = (0.75 + (2.0 * ((double)(i / 100))));
    double total = 0.0;
    double err = 0.0;
    for (int64_t j = 0; j < 3; ++j) {
      int64_t off = (4 * j);
      double dx = (x - rows[off]);
      double dy = (y - rows[(off + 1)]);
      double d2 = ((dx * dx) + (dy * dy));
      double u = ((d2 / (1200.0 - rows[(off + 3)])) * ((0.25 * 0.0015) / 0.02));
      double v = ((((rows[(off + 2)] / 0.02) * 0.07957747154594767) *
                   hantush(u, (0.007 * sqrt(d2)))) -
                  err);
      double nxt = (total + v);
      err = ((nxt - total) - v);
      total = nxt;
    }
    ck = mix(ck, total);
  }
  return ck;
}

static double log1p_small(double x) {
  double y = (1.0 + x);
  if (y == 1.0) {
    return x;
  }
  return (log(y) * (x / (y - 1.0)));
}

static double minus_exp(double x) {
  if (x < 0.001) {
    return (x *
            (1.0 -
             (x * (0.5 - (x * (0.16666666666666666 -
                               (x * (0.041666666666666664 -
                                     (x * (0.008333333333333333 -
                                           (x * 0.001388888888888889)))))))))));
  }
  return (1.0 - exp((-x)));
}

static void retention(double psi, double *p, int64_t i) {
  if (psi >= 0.0) {
    p[i] = 0.41;
    p[(i + 1)] = 1e-05;
    p[(i + 2)] = 0.0;
    return;
  }
  double n = 2.2;
  double m = ((n - 1.0) / n);
  double lp = log((-psi));
  double u = (n * (log(2.4) + lp));
  double z = log1p_small(exp((-fabs(u))));
  double wet = z;
  double dry = z;
  if (u > 0.0) {
    wet = (u + z);
  }
  if (u < 0.0) {
    dry = (z - u);
  }
  double lse = ((-m) * wet);
  double se = exp(lse);
  double d = (0.41 - 0.065);
  double shape = minus_exp((m * dry));
  p[i] = (0.065 + (d * se));
  p[(i + 1)] = ((1e-05 * sqrt(se)) * (shape * shape));
  p[(i + 2)] = (d * exp(((log((n - 1.0)) + lse) - (dry + lp))));
}

static void face(double ka, double kb, double a, double b, double dz, double *f,
                 int64_t i) {
  double g = (((0.5 * ka) + (0.5 * kb)) / dz);
  f[i] = ((-g) * ((b - a) + dz));
  f[(i + 1)] = g;
}

static void richards_step(double *x, double *flux) {
  double base[300] = {0};
  double prop[300] = {0};
  double f[202] = {0};
  double tri[200] = {0};
  double boundary[3] = {0};
  for (int64_t k = 0; k < 100; ++k) {
    retention(x[k], base, (k * 3));
  }
  for (int64_t it = 0; it < 201; ++it) {
    for (int64_t k = 0; k < 100; ++k) {
      retention(x[k], prop, (k * 3));
    }
    for (int64_t i = 1; i < 100; ++i) {
      face(prop[((3 * i) - 2)], prop[((3 * i) + 1)], x[(i - 1)], x[i], 0.02, f,
           (2 * i));
    }
    retention((-0.2), boundary, 0);
    face(prop[298], boundary[1], x[99], (-0.2), 0.01, f, 200);
    double stored = 0.0;
    double err = 0.0;
    double local = 0.0;
    for (int64_t i = 0; i < 100; ++i) {
      double dv = ((prop[(3 * i)] - base[(3 * i)]) * 0.02);
      double e = fabs((dv - (2.0 * (f[(2 * i)] - f[((2 * i) + 2)]))));
      if (e > local) {
        local = e;
      }
      double y = (dv - err);
      double nxt = (stored + y);
      err = ((nxt - stored) - y);
      stored = nxt;
    }
    if ((fabs((stored - (2.0 * (f[0] - f[200])))) < 1e-13) && (local < 1e-13)) {
      for (int64_t i = 0; i < 101; ++i) {
        flux[i] = f[(2 * i)];
      }
      return;
    }
    require((it < 200));
    double prev_g = 0.0;
    double prev_x = 0.0;
    for (int64_t i = 0; i < 100; ++i) {
      int64_t j = (2 * i);
      int64_t k = (3 * i);
      double gl = f[(j + 1)];
      double gu = f[(j + 3)];
      double rhs = ((f[j] - f[(j + 2)]) - (0.01 * (prop[k] - base[k])));
      double diag = (((0.01 * prop[(k + 2)]) + gu) + (gl * (1.0 - prev_g)));
      require(((diag > 0.0) && isfinite(diag)));
      prev_x = ((rhs + (gl * prev_x)) / diag);
      prev_g = (gu / diag);
      if (i == 99) {
        prev_g = 0.0;
      }
      tri[j] = prev_g;
      tri[(j + 1)] = prev_x;
    }
    int64_t i = 99;
    double nxt = 0.0;
    while (i >= 0) {
      nxt = (tri[((2 * i) + 1)] + (tri[(2 * i)] * nxt));
      x[i] = (x[i] + nxt);
      i = (i - 1);
    }
  }
  require(0);
}

static int64_t richards(void) {
  double p[100] = {0};
  double q[101] = {0};
  for (int64_t i = 0; i < 100; ++i) {
    p[i] = (-0.5);
  }
  int64_t ck = 0;
  for (int64_t _i = 0; _i < 500; ++_i) {
    richards_step(p, q);
    ck = lanes(lanes(ck, p, 100), q, 101);
  }
  return ck;
}

static int64_t now_ns(void) {
  struct timespec ts;
  require(clock_gettime(CLOCK_MONOTONIC, &ts) == 0);
  return (int64_t)ts.tv_sec * INT64_C(1000000000) + ts.tv_nsec;
}

int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  const char *name = argv[1];
  int64_t (*work)(void) = NULL;
  if (strcmp(name, "pipe") == 0)
    work = pipe;
  else if (strcmp(name, "well") == 0)
    work = well;
  else if (strcmp(name, "richards") == 0)
    work = richards;
  if (work == NULL)
    return 2;
  int64_t warm = work();
  int64_t start = now_ns();
  int64_t check = work();
  int64_t elapsed = now_ns() - start;
  require(check == warm);
  printf("%s %" PRId64 " %" PRId64 "\n", name, elapsed, check);
  return 0;
}
