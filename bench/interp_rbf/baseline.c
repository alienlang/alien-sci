/* Contiguous scalar reference arm. See README.md for the matched task contract. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double *new_vec(size_t n) {
    double *p = calloc(n, sizeof(*p));
    if (!p) abort();
    return p;
}

static uint64_t clock_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return (uint64_t)t.tv_sec * 1000000000 + (uint64_t)t.tv_nsec;
}

static void axis(double *x, int n) {
    for (int i = 0; i < n; ++i) x[i] = (i + (i % 7) / 16.0) / (n - 1);
}

static void secants(const double *x, const double *y, int n, double *h, double *s) {
    for (int i = 0; i < n - 1; ++i) {
        h[i] = x[i + 1] - x[i];
        s[i] = (y[i + 1] - y[i]) / h[i];
    }
}

static int sign(double x) { return (x > 0) - (x < 0); }

static double pchip_end(double h, double k, double m, double n) {
    double d = ((2 * h + k) * m - h * n) / (h + k);
    if (sign(d) != sign(m)) return 0;
    return sign(m) != sign(n) && fabs(d) > 3 * fabs(m) ? 3 * m : d;
}

static void pchip_slopes(const double *h, const double *s, int n, double *d) {
    d[0] = pchip_end(h[0], h[1], s[0], s[1]);
    d[n - 1] = pchip_end(h[n - 2], h[n - 3], s[n - 2], s[n - 3]);
    for (int i = 1; i < n - 1; ++i) {
        const double a = s[i - 1], b = s[i];
        const double w1 = 2 * h[i] + h[i - 1], w2 = h[i] + 2 * h[i - 1];
        d[i] = a && b && sign(a) == sign(b) ? 1 / ((w1 / a + w2 / b) / (w1 + w2)) : 0;
    }
}

static void cubic_slopes(const double *x, const double *h, const double *s, int n, double *d) {
    double *buf = new_vec((size_t)3 * n);
    double *lo = buf, *diag = lo + n, *hi = diag + n;
    for (int i = 1; i < n - 1; ++i) {
        lo[i] = h[i];
        hi[i] = h[i - 1];
        diag[i] = 2 * (h[i - 1] + h[i]);
        d[i] = 3 * (h[i] * s[i - 1] + h[i - 1] * s[i]);
    }
    hi[0] = x[2] - x[0];
    diag[0] = h[1];
    d[0] = ((h[0] + 2 * hi[0]) / hi[0] * h[1]) * s[0] + (h[0] / hi[0] * h[0]) * s[1];
    lo[n - 1] = x[n - 1] - x[n - 3];
    diag[n - 1] = h[n - 3];
    const double a = h[n - 2], b = h[n - 3], v = lo[n - 1];
    d[n - 1] = (a / v * a) * s[n - 3] + ((2 * v + a) / v * b) * s[n - 2];
    for (int i = 1; i < n; ++i) {
        const double w = lo[i] / diag[i - 1];
        diag[i] -= w * hi[i - 1];
        d[i] -= w * d[i - 1];
    }
    d[n - 1] /= diag[n - 1];
    for (int i = n - 2; i >= 0; --i) d[i] = (d[i] - hi[i] * d[i + 1]) / diag[i];
    free(buf);
}

static void slopes(const double *x, const double *y, int n, int pchip, double *d) {
    double *hs = new_vec((size_t)2 * (n - 1));
    double *s = hs + n - 1;
    secants(x, y, n, hs, s);
    if (pchip) pchip_slopes(hs, s, n, d);
    else cubic_slopes(x, hs, s, n, d);
    free(hs);
}

static void spline_coef(const double *x, const double *y, int n, int pchip, double *c) {
    double *d = new_vec(n), *h = new_vec((size_t)2 * (n - 1)), *s = h + n - 1;
    slopes(x, y, n, pchip, d);
    secants(x, y, n, h, s);
    for (int i = 0; i < n - 1; ++i) {
        double t = (d[i] + d[i + 1] - 2 * s[i]) / h[i];
        c[4 * i] = t / h[i];
        c[4 * i + 1] = (s[i] - d[i]) / h[i] - t;
        c[4 * i + 2] = d[i];
        c[4 * i + 3] = y[i];
    }
    free(h);
    free(d);
}

static int bracket(const double *x, int n, double v, int hint) {
    if (v < x[hint + 1] && v >= x[hint]) return hint;
    if (hint < n - 2 && v >= x[hint + 1] && v < x[hint + 2]) return hint + 1;
    int lo = 0, hi = n - 2;
    while (lo < hi) {
        int m = lo + (hi - lo + 1) / 2;
        if (x[m] > v) hi = m - 1;
        else lo = m;
    }
    return lo;
}

static void spline_eval(const double *x, int n, const double *coef, const double *q, int m, double *out) {
    int k = 0;
    for (int j = 0; j < m; ++j) {
        k = bracket(x, n, q[j], k);
        const double z = q[j] - x[k], *c = coef + 4 * k;
        out[j] = ((c[0] * z + c[1]) * z + c[2]) * z + c[3];
    }
}

static void axis_fields(const double *x, const double *f, int n, int stride, double *out) {
    double *line = new_vec((size_t)2 * n), *d = line + n;
    for (int i = 0; i < n; ++i) {
        int base = (i / stride) * n * stride + i % stride;
        for (int j = 0; j < n; ++j) line[j] = f[base + j * stride];
        slopes(x, line, n, 0, d);
        for (int j = 0; j < n; ++j) out[base + j * stride] = d[j];
    }
    free(line);
}

static void grid_weights(const double *x, int i, double q, double w[4], double d[4]) {
    const double h = x[i + 1] - x[i], t = (q - x[i]) / h, u = 1 - t, tt = t * t, uu = u * u;
    const double v = 6 * (t * u) / h;
    w[0] = (1 + 2 * t) * uu;
    w[1] = h * (t * uu);
    w[2] = tt * (3 - 2 * t);
    w[3] = h * (tt * (t - 1));
    d[0] = -v;
    d[1] = u * (1 - 3 * t);
    d[2] = v;
    d[3] = t * (3 * t - 2);
}

static double mix(const double *w, double a, double b, double c, double d) {
    return (w[0] * a + w[2] * c) + (w[1] * b + w[3] * d);
}

static double grid_y(const double *f, int m, int i, int n2, const double *w) {
    const double *a = f + m * n2, *b = a + 2 * n2;
    return mix(w, a[i], b[i], a[i + 1], b[i + 1]);
}

static void grid_eval(const double *x, const double *f, int n, const double *q, int nq, double *out) {
    const int n2 = n * n;
    for (int k = 0; k < nq; ++k) {
        const double a = q[2 * k], b = q[2 * k + 1];
        const int x0 = bracket(x, n, a, 0), y0 = bracket(x, n, b, 0);
        const int i = x0 * n + y0, j = i + n;
        double u[4], v[4], du[4], dv[4];
        grid_weights(x, x0, a, u, du);
        grid_weights(x, y0, b, v, dv);
        const double a0 = grid_y(f, 0, i, n2, v), a1 = grid_y(f, 1, i, n2, v);
        const double b0 = grid_y(f, 0, j, n2, v), b1 = grid_y(f, 1, j, n2, v);
        const double c0 = grid_y(f, 0, i, n2, dv), c1 = grid_y(f, 1, i, n2, dv);
        const double d0 = grid_y(f, 0, j, n2, dv), d1 = grid_y(f, 1, j, n2, dv);
        out[4 * k] = mix(u, a0, a1, b0, b1);
        out[4 * k + 1] = mix(du, a0, a1, b0, b1);
        out[4 * k + 2] = mix(u, c0, c1, d0, d1);
        out[4 * k + 3] = mix(du, c0, c1, d0, d1);
    }
}

static double radial(const double *a, const double *b, int cubic) {
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    const double q = (x * x + y * y) + z * z;
    if (q == 0) return 0;
    return cubic ? q * sqrt(q) : (0.5 * q) * log(q);
}

static void lu(double *a, double *x, int m) {
    const int w = m + 1;
    for (int i = 0; i < m; ++i) {
        double *row = a + i * w, p = 0;
        for (int j = 0; j < m; ++j) p = fmax(p, fabs(row[j]));
        for (int j = 0; j <= m; ++j) row[j] /= p;
    }
    for (int j = 0; j < m; ++j) {
        int p = j;
        for (int i = j + 1; i < m; ++i)
            if (fabs(a[i * w + j]) > fabs(a[p * w + j])) p = i;
        double *row = a + j * w, *pivot = a + p * w;
        if (!(fabs(pivot[j]) > 1.4210854715202004e-14)) abort();
        if (p != j) for (int k = j; k <= m; ++k) {
            const double t = row[k]; row[k] = pivot[k]; pivot[k] = t;
        }
        for (int i = j + 1; i < m; ++i) {
            double *r = a + i * w;
            const double f = r[j] / row[j];
            if (f != 0) for (int k = j + 1; k <= m; ++k) r[k] -= f * row[k];
        }
    }
    for (int i = m - 1; i >= 0; --i) {
        const double *r = a + i * w;
        double v = r[m];
        for (int j = i + 1; j < m; ++j) v -= r[j] * x[j];
        x[i] = v / r[i];
    }
}

static double mono(const double *x, const double *frame, int j) {
    if (j == 0) return 1;
    const int k = 3 - j;
    return (x[k] - frame[k]) / frame[k + 3];
}

static void rbf_fit(const double *x, const double *y, int n, int cubic, double *frame, double *weight) {
    for (int j = 0; j < 3; ++j) {
        double lo = x[j], hi = x[j];
        for (int i = 1; i < n; ++i) {
            lo = fmin(lo, x[3 * i + j]);
            hi = fmax(hi, x[3 * i + j]);
        }
        frame[j] = 0.5 * lo + 0.5 * hi;
        frame[j + 3] = fmax(frame[j] - lo, hi - frame[j]);
    }
    const int m = n + 4, w = m + 1;
    double *a = new_vec((size_t)m * w);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) a[i * w + j] = radial(x + 3 * i, x + 3 * j, cubic) + (i == j ? 0.001 : 0);
        for (int j = 0; j < 4; ++j) a[i * w + n + j] = a[(n + j) * w + i] = mono(x + 3 * i, frame, j);
        a[i * w + m] = y[i];
    }
    double scale = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) scale = fmax(scale, fabs(a[i * w + j]));
    if (scale == 0) scale = 1;
    if (scale != 1)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) a[i * w + j] /= scale;
    lu(a, weight, m);
    if (scale != 1) for (int i = 0; i < n; ++i) weight[i] /= scale;
    free(a);
}

static void rbf_eval(const double *x, const double *q, int n, int nq, int cubic,
                     const double *frame, const double *c, double *out) {
    for (int i = 0; i < nq; ++i) {
        double v = 0;
        for (int j = 0; j < n; ++j) v += radial(x + 3 * j, q + 3 * i, cubic) * c[j];
        for (int j = 0; j < 4; ++j) v += mono(q + 3 * i, frame, j) * c[n + j];
        out[i] = v;
    }
}

static void cloud(double *x, int n, int bias) {
    for (int i = 0; i < n; ++i) {
        int j = i + bias;
        x[3 * i] = ((313 * j) % 1021) / 1024.0;
        x[3 * i + 1] = ((593 * j) % 1023) / 1024.0;
        x[3 * i + 2] = ((479 * j) % 1019) / 1024.0;
    }
}

static uint32_t hash(const double *x, int n, uint32_t h) {
    for (int i = 0; i < n; ++i) {
        if (!isfinite(x[i])) abort();
        int32_t q = (int32_t)round(1000 * x[i]);
        h = (h * 65599 + (uint32_t)q) & UINT32_C(2147483647);
    }
    return h;
}

int main(void) {
    enum {N = 10000, Q = 200000, G = 128, GQ = 100000, R = 400, RQ = 20000};
    double *x = new_vec(N), *y = new_vec(N), *q = new_vec(Q);
    axis(x, N);
    for (int i = 0; i < N; ++i) y[i] = ((i * 29) % 101 - 50) / 64.0;
    for (int i = 0; i < Q; ++i) q[i] = (i + 0.25) / Q;
    uint64_t start = clock_ns();
    double *cn = new_vec(4 * (N - 1)), *cp = new_vec(4 * (N - 1));
    double *p = new_vec(Q), *c = new_vec(Q);
    spline_coef(x, y, N, 0, cn);
    spline_coef(x, y, N, 1, cp);
    spline_eval(x, N, cn, q, Q, c);
    spline_eval(x, N, cp, q, Q, p);
    const uint64_t t1 = clock_ns() - start;
    const uint32_t h1 = hash(p, Q, hash(c, Q, 1729));
    free(cp); free(cn); free(p); free(c); free(q); free(y); free(x);

    double *ax = new_vec(G), *z = new_vec(G * G), *uv = new_vec(2 * GQ);
    axis(ax, G);
    for (int i = 0; i < G; ++i) for (int j = 0; j < G; ++j)
        z[i * G + j] = ((i * (i + 29) + j * (3 * j + 7 * i + 11)) % 997 - 498) / 512.0;
    for (int i = 0; i < GQ; ++i) {
        uv[2 * i] = (((int64_t)i * 38137) % 131071 + 0.25) / 131071;
        uv[2 * i + 1] = (((int64_t)i * 19843) % 131071 + 0.5) / 131071;
    }
    start = clock_ns();
    double *f = new_vec(4 * G * G), *out = new_vec(4 * GQ);
    memcpy(f, z, G * G * sizeof(*f));
    axis_fields(ax, f, G, G, f + G * G);
    axis_fields(ax, f, G, 1, f + 2 * G * G);
    axis_fields(ax, f + G * G, G, 1, f + 3 * G * G);
    grid_eval(ax, f, G, uv, GQ, out);
    const uint64_t t2 = clock_ns() - start;
    const uint32_t h2 = hash(out, 4 * GQ, 1729);
    free(f); free(out); free(uv); free(z); free(ax);

    double *pts = new_vec(3 * R), *ys = new_vec(R), *qs = new_vec(3 * RQ);
    double f0[6], f1[6], w0[R + 4], w1[R + 4];
    cloud(pts, R, 0); cloud(qs, RQ, 751);
    for (int i = 0; i < R; ++i) {
        double a = pts[3 * i], b = pts[3 * i + 1], c0 = pts[3 * i + 2];
        ys[i] = a * b + c0 * (c0 * 0.25 - b * 0.75);
    }
    start = clock_ns();
    double *r0 = new_vec(RQ), *r1 = new_vec(RQ);
    rbf_fit(pts, ys, R, 0, f0, w0); rbf_fit(pts, ys, R, 1, f1, w1);
    rbf_eval(pts, qs, R, RQ, 0, f0, w0, r0); rbf_eval(pts, qs, R, RQ, 1, f1, w1, r1);
    const uint64_t t3 = clock_ns() - start;
    const uint32_t h3 = hash(r1, RQ, hash(r0, RQ, 1729));
    free(r1); free(r0); free(qs); free(ys); free(pts);
    printf("%llu %llu %llu %u %u %u\n", (unsigned long long)t1, (unsigned long long)t2,
           (unsigned long long)t3, h1, h2, h3);
    return 0;
}
