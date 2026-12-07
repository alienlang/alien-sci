/* Matched scalar C baseline for the three heat-transfer fixtures. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#define N 64
#define S 32
static const double sigma = 5.670374419e-8;
static const uint64_t modulus = 1000000007;

static uint64_t mix(uint64_t h, double x) {
    return (65599 * h + (uint64_t)(0.5 + 1e6 * (x + 10000.0))) % modulus;
}

static void sweep(const double *u, double *out, const double *inv, const double *up, double r) {
    for (int row = 0; row < N; ++row) {
        double p = 0.0;
        for (int i = 0; i < N; ++i) {
            int j = row * N + i;
            double x = u[j], a = row ? u[j - N] : 0.0, b = row + 1 < N ? u[j + N] : 0.0;
            p = inv[i] * ((x + r * ((a - x) + (b - x))) + r * p);
            out[i * N + row] = p;
        }
        p = 0.0;
        for (int i = N - 1; i >= 0; --i) {
            int j = i * N + row;
            p = out[j] + up[i] * p;
            out[j] = p;
        }
    }
}

static uint64_t adi(void) {
    double u[N * N], v[N * N], inv[N], up[N];
    double dx = 1.0 / (N + 1), r = (0.5 * 0.000035 / dx) / dx, p = 0.0;
    for (int i = 0; i < N; ++i) {
        inv[i] = 1.0 / (1.0 + r * (2.0 - p));
        p = up[i] = r * inv[i];
    }
    for (int i = 0; i < N * N; ++i) u[i] = (double)(i % 97 + 1) / 97.0;
    for (int step = 0; step < 200; ++step) {
        sweep(u, v, inv, up, r);
        sweep(v, u, inv, up, r);
    }
    uint64_t h = 0;
    for (int i = 0; i < N * N; ++i) h = mix(h, u[i]);
    return h;
}

static uint64_t enclosure(int k, uint64_t h) {
    double w[S][S + 1], j[S], q[S], t[S], eps[S];
    const double f = 1.0 / (S - 1);
    for (int i = 0; i < S; ++i) {
        int fixed = i % 5 != 0;
        t[i] = 285.0 + (i * 17 + k * 7) % 43;
        eps[i] = 0.55 + 0.025 * (i % 11);
        double e = fixed ? eps[i] : 0.0, s = 0.0;
        for (int a = 0; a < S; ++a) {
            if (i != a) s += f;
            w[i][a] = -(1.0 - e) * f;
        }
        w[i][i] = e + (1.0 - e) * s;
        double z = t[i] * t[i];
        w[i][S] = fixed ? e * ((sigma * z) * z) : 0.5 * ((i + k) % 13 - 6);
    }
    for (int a = 0; a < S; ++a) {
        for (int i = a + 1; i < S; ++i) {
            double factor = w[i][a] / w[a][a];
            if (factor != 0.0) for (int b = a + 1; b <= S; ++b) w[i][b] -= factor * w[a][b];
        }
    }
    for (int i = S - 1; i >= 0; --i) {
        double v = w[i][S];
        for (int a = i + 1; a < S; ++a) v -= w[i][a] * j[a];
        j[i] = v / w[i][i];
    }
    for (int i = 0; i < S; ++i) {
        double v = 0.0;
        for (int a = 0; a < S; ++a) if (i != a) v += f * (j[i] - j[a]);
        q[i] = v;
        if (i % 5 == 0) t[i] = sqrt(sqrt(j[i] + (1.0 - eps[i]) * ((0.5 * ((i + k) % 13 - 6)) / eps[i]))) / 0.015431314912411889;
    }
    for (int i = 0; i < S; ++i) h = mix(h, j[i]);
    for (int i = 0; i < S; ++i) h = mix(h, q[i]);
    for (int i = 0; i < S; ++i) h = mix(h, t[i]);
    return h;
}

static double cross(double a, double b) {
    if (b == 0.0) return -expm1(-a);
    double ea = exp(-a), eb = exp(-b), pa = a * ea, pb = eb;
    double ca = -expm1(-a), cb = -expm1(-b) / b, s = 0.0, c = 0.0;
    int end = (int)(18.0 + (b + 12.0 * sqrt(b + 1.0)));
    for (int i = 0; i < end && ca > 0.0 && cb > 0.0; ++i) {
        double d = ca * cb - c, v = s + d;
        c = (v - s) - d;
        s = v;
        ca -= pa;
        cb -= pb;
        pa *= a / (i + 2.0);
        pb *= b / (i + 2.0);
    }
    return s;
}

static double effectiveness(int kind, double n, double c) {
    if (c == 0.0) return -expm1(-n);
    switch (kind) {
    case 0: {
        double d = 1.0 - c;
        if (d == 0.0) return n / (1.0 + n);
        double z = -expm1(-n * d) / d;
        return z / (1.0 + c * z);
    }
    case 1: return -expm1(-n * (1.0 + c)) / (1.0 + c);
    case 2: {
        double d = sqrt(1.0 + c * c), z = -expm1(-n * d);
        return 2.0 * z / ((1.0 + c) * z + d * (2.0 - z));
    }
    case 3: return cross(n, n * c);
    case 4: return -expm1(c * expm1(-n)) / c;
    default: return -expm1(expm1(-c * n) / c);
    }
}

static double cross_inverse(double e, double c) {
    double lo = 0.0, hi = 2.0 * e, y;
    while ((y = cross(hi, hi * c)) < e && hi < 512.0) {
        lo = hi;
        hi = fmin(512.0, 2.0 * hi);
    }
    if (y == e) return hi;
    if (y < e) return -1.0;
    for (int ell = 60; ; --ell) {
        double x = 0.5 * (lo + hi);
        y = cross(x, x * c);
        if (ell == 0 || x == lo || x == hi || y == e) return x;
        if (y < e) lo = x; else hi = x;
    }
}

static double inverse(int kind, double e, double c) {
    if (c == 0.0) return -log1p(-e);
    switch (kind) {
    case 0: {
        double a = e / (1.0 - c * e), d = 1.0 - c;
        return d == 0.0 ? a : -log1p(-a * d) / d;
    }
    case 1: return -log1p(-e * (1.0 + c)) / (1.0 + c);
    case 2: {
        double d = sqrt(1.0 + c * c), z = 2.0 - e * ((1.0 + c) - d);
        return -log1p(-(2.0 * (e * d)) / z) / d;
    }
    case 3: return cross_inverse(e, c);
    case 4: return -log1p(log1p(-c * e) / c);
    default: return -log1p(c * log1p(-e)) / c;
    }
}

static double planck(double lt) {
    double x = 14387.768775039337 / lt, scale = 0.15398973382026504;
    if (x <= 1.0) {
        double z = x * x;
        double b = -1.784042261222412e-14 + z * 4.088600979179926e-16;
        double c = -3.522793425791662e-11 + z * (7.872080312167458e-13 + z * b);
        double d = -7.515632515632516e-8 + z * (1.6059043836821615e-9 + z * c);
        double e = -0.0001984126984126984 + z * (3.6743092298647854e-6 + z * d);
        return 1.0 - scale * ((z * x) * ((0.3333333333333333 - 0.125 * x) + z * (0.016666666666666666 + z * e)));
    }
    double e = exp(-x), en = e, s = 0.0, c = 0.0;
    for (int n = 1; n <= 64; ++n) {
        double f = n, ff = f * f, z = x * f, p = 6.0 + z * (6.0 + z * (3.0 + z));
        double v = en * p / (ff * ff), d = v - c, w = s + d;
        c = (w - s) - d;
        s = w;
        if (v < 2.0e-18) break;
        en *= e;
    }
    return scale * s;
}

static uint64_t rating(int i, uint64_t h) {
    const double ratios[] = {0.0, 0.25, 0.5, 0.999999, 1.0};
    int kind = i % 6;
    double c = ratios[i % 5], n = (double)(i % 471 + 1) / 400.0;
    double e = effectiveness(kind, n, c), a = inverse(kind, e, c);
    return mix(mix(mix(h, e), a), planck(1900.0 + (i * 17) % 21000));
}

static uint64_t work(const char *kind) {
    uint64_t h = 0;
    if (strcmp(kind, "adi") == 0) return adi();
    if (strcmp(kind, "radiosity") == 0) for (int i = 0; i < 100; ++i) h = enclosure(i, h);
    if (strcmp(kind, "rating") == 0) for (int i = 0; i < 20000; ++i) h = rating(i, h);
    return h;
}

static uint64_t ticks(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return UINT64_C(1000000000) * (uint64_t)t.tv_sec + (uint64_t)t.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc != 2 || (strcmp(argv[1], "adi") && strcmp(argv[1], "radiosity") && strcmp(argv[1], "rating"))) return 2;
    uint64_t warm = work(argv[1]), start = ticks(), check = work(argv[1]), end = ticks();
    if (check != warm) return 3;
    printf("%s %" PRIu64 " %" PRIu64 "\n", argv[1], end - start, check);
    return 0;
}
