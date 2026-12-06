/* Scalar reference for the rational CAD benchmark. Keep float contraction disabled. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { N = 4096, GRID = 128, EVALS = 16384, PROJECTIONS = 1000 };
static const double bezier[8] = {0, 0, 0, 0, 1, 1, 1, 1};

static double term(double x, double a, double d) {
    return d == 0 || a == 0 ? 0 : (x / d) * a;
}

/* Descending derivative rows and ascending support slots permit in-place updates. */
static int basis(const double *k, int n, double u, int order, double *out) {
    int l = 3, r = n;
    while (r - l > 1) {
        int mid = (l + r) / 2;
        if (u == k[n] ? k[mid] < u : k[mid] <= u) l = mid;
        else r = mid;
    }
    int first = l - 3;
    for (int i = 0; i < 4 * (order + 1); ++i) out[i] = 0;
    out[3] = 1;
    for (int d = 1; d <= 3; ++d) {
        for (int j = d < order ? d : order; j >= 0; --j) {
            int src = 4 * (j == 0 ? 0 : j - 1);
            for (int t = 3 - d; t < 4; ++t) {
                int i = first + t;
                double left = t == 3 - d ? 0 : out[src + t];
                double right = t == 3 ? 0 : out[src + t + 1];
                double x = k[i], y = k[i + 1], a = k[i + d], z = k[i + d + 1];
                double val = j == 0 ? term(u - x, left, a - x) + term(z - u, right, z - y)
                                    : term(d, left, a - x) - term(d, right, z - y);
                out[4 * j + t] = val;
            }
        }
    }
    return first;
}

static double contract(const double *b, const double *h, int row, int lane, int step) {
    double x = h[lane];
    if (row && x == h[lane + step] && x == h[lane + 2 * step] && x == h[lane + 3 * step]) return 0;
    double sum = 0;
    for (int i = 0; i < 4; ++i) {
        double a = b[4 * row + i];
        if (a != 0) sum += a * h[lane + i * step];
    }
    return sum;
}

/* Separable homogeneous tensor jet followed by the Cartesian quotient rule. */
static void surface(const double *h, double u, double v, int order, double *d) {
    static const int iu[] = {0, 1, 0, 2, 1, 0}, iv[] = {0, 0, 1, 0, 1, 2};
    double bu[12], bv[12], mid[48], jet[24];
    basis(bezier, 4, u, order, bu);
    basis(bezier, 4, v, order, bv);
    for (int b = 0; b <= order; ++b)
        for (int j = 0; j < 16; ++j) mid[16 * b + j] = contract(bv, h, b, 16 * (j / 4) + j % 4, 4);
    int blocks = order == 0 ? 1 : 6;
    for (int i = 0; i < blocks; ++i)
        for (int c = 0; c < 4; ++c) jet[4 * i + c] = contract(bu, mid, iu[i], 16 * iv[i] + c, 4);
    for (int i = 0; i < blocks; ++i) {
        for (int c = 0; c < 3; ++c) {
            double a = jet[4 * i + c];
            if (i > 0) a -= jet[4 * i + 3] * d[c];
            if (i == 3) a -= (2 * jet[7]) * d[3 + c];
            if (i == 4) { a -= jet[7] * d[6 + c]; a -= jet[11] * d[3 + c]; }
            if (i == 5) a -= (2 * jet[11]) * d[6 + c];
            d[3 * i + c] = a / jet[3];
        }
    }
}

static double dot(double x, double y, double z, const double *v, int i) {
    return (x * v[i] + y * v[i + 1]) + z * v[i + 2];
}

static double jetdot(const double *d, int i, int j) {
    return dot(d[i], d[i + 1], d[i + 2], d, j);
}

static double norm(double x, double y, double z) {
    return sqrt((x * x + y * y) + z * z);
}

static double distance(const double *p, const double *q) {
    return norm(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
}

static void forms(const double *d, double *o) {
    double lu = norm(d[3], d[4], d[5]), lv = norm(d[6], d[7], d[8]);
    double x = d[3] / lu, y = d[4] / lu, z = d[5] / lu;
    double a = d[6] / lv, b = d[7] / lv, c = d[8] / lv;
    double nx = y * c - z * b, ny = z * a - x * c, nz = x * b - y * a;
    double n = norm(nx, ny, nz);
    nx /= n; ny /= n; nz /= n;
    o[0] = nx; o[1] = ny; o[2] = nz;
    o[3] = jetdot(d, 3, 3); o[4] = jetdot(d, 3, 6); o[5] = jetdot(d, 6, 6);
    o[6] = 0.0 - dot(nx, ny, nz, d, 9); o[7] = 0.0 - dot(nx, ny, nz, d, 12); o[8] = 0.0 - dot(nx, ny, nz, d, 15);
    double aa = (o[6] / lu) / lu, bb = (o[7] / lu) / lv, cc = (o[8] / lv) / lv;
    double co = (o[4] / lu) / lv, den = n * n;
    o[9] = (aa * cc - bb * bb) / den;
    o[10] = (0.5 * ((aa + cc) - 2 * (bb * co))) / den;
}

static double clamp(double x) { return x < 0 ? 0 : (x > 1 ? 1 : x); }
static int locked(double x, double g) { return (x == 0 && g > 0) || (x == 1 && g < 0); }

/* Constrained Newton/LM with roundoff-aware backtracking from one seed. */
static void project_local(const double *h, const double *q, int i, double best, double *out) {
    double u = (i / 5) / 4.0, v = (i % 5) / 4.0, p[3];
    for (int it = 0; it < 32; ++it) {
        double d[18];
        surface(h, u, v, 2, d);
        double x = d[0] - q[0], y = d[1] - q[1], z = d[2] - q[2];
        double gu = dot(x, y, z, d, 3), gv = dot(x, y, z, d, 6);
        double e = jetdot(d, 3, 3), f = jetdot(d, 3, 6), g = jetdot(d, 6, 6);
        double h0 = e + dot(x, y, z, d, 9), h1 = f + dot(x, y, z, d, 12), h2 = g + dot(x, y, z, d, 15);
        int a = locked(u, gu), b = locked(v, gv);
        int good = h0 > 0 && h2 > 0 && h0 * h2 - h1 * h1 > 0;
        double damp = 1e-8 * (e + g);
        double aa = good ? h0 : e + damp, bb = good ? h1 : f, cc = good ? h2 : g + damp;
        double det = aa * cc - bb * bb;
        double du = a ? 0 : (b ? gu / aa : (cc * gu - bb * gv) / det);
        double dv = b ? 0 : (a ? gv / cc : (aa * gv - bb * gu) / det);
        if (!isfinite(du) || !isfinite(dv) || (fabs(du) <= 8.881784197001252e-16 && fabs(dv) <= 8.881784197001252e-16)) break;
        int moved = 0;
        for (int j = 0; j < 16; ++j) {
            double nu = clamp(u - du), nv = clamp(v - dv);
            if (nu == u && nv == v) break;
            surface(h, nu, nv, 0, p);
            double err = distance(p, q);
            if (isfinite(err) && err - best <= 8.881784197001252e-16 * best) { best = err; u = nu; v = nv; moved = 1; break; }
            du *= 0.5; dv *= 0.5;
        }
        if (!moved) break;
    }
    out[0] = u; out[1] = v;
    surface(h, u, v, 0, &out[2]);
    out[5] = best;
}

static int in_region(int i, int group) {
    int u = i / 5, v = i % 5;
    switch (group) {
        case 1: return u > 0 && u < 4 && v > 0 && v < 4;
        case 2: return u == 0;
        case 3: return u == 4;
        case 4: return v == 0;
        default: return v == 4;
    }
}

static void refine(const double *h, const double *q, int i, double d, double *out, double *scratch) {
    project_local(h, q, i, d, scratch);
    if (scratch[5] < out[5]) {
        for (int j = 0; j < 6; ++j) out[j] = scratch[j];
    }
}

/* Refine each distinct interior/edge champion and every tied global grid minimum. */
static void project(const double *h, const double *q, double *out) {
    double distances[25], p[3], scratch[6], scale = 1.0e100;
    int seen[25] = {0};
    for (int i = 0; i < 25; ++i) {
        double u = (i / 5) / 4.0, v = (i % 5) / 4.0;
        surface(h, u, v, 0, p);
        double d = distance(p, q);
        distances[i] = d;
        if (d < scale) scale = d;
    }
    out[5] = 1.0e100;
    for (int group = 1; group <= 5; ++group) {
        int chosen = -1;
        double lowest = 1.0e100;
        for (int i = 0; i < 25; ++i) {
            if (in_region(i, group) && distances[i] < lowest) {
                lowest = distances[i];
                chosen = i;
            }
        }
        if (chosen >= 0 && !seen[chosen]) {
            seen[chosen] = 1;
            refine(h, q, chosen, lowest, out, scratch);
        }
    }
    for (int i = 0; i < 25; ++i) {
        if (!seen[i] && distances[i] - scale <= 8.881784197001252e-16 * scale) {
            refine(h, q, i, distances[i], out, scratch);
        }
    }
}

static int slot(int row, int col) { return 7 * row + (col - row + 3); }

/* Chord sites, open knots, and Gaussian elimination of the two degree-wide bands. */
static void interpolate(const double *points, double *knots, double *out) {
    double *sites = calloc(N, sizeof(double)), *a = calloc(7 * N, sizeof(double));
    double *rhs = malloc(3 * N * sizeof(double));
    assert(sites && a && rhs);
    for (int i = 1; i < N; ++i) sites[i] = sites[i - 1] + distance(&points[3 * i], &points[3 * (i - 1)]);
    double total = sites[N - 1];
    for (int i = 1; i < N; ++i) sites[i] /= total;
    for (int i = 0; i < N + 4; ++i) {
        knots[i] = i < 4 ? 0 : (i >= N ? 1 : ((sites[i - 3] + sites[i - 2]) + sites[i - 1]) / 3);
    }
    for (int i = 0; i < N; ++i) {
        double v[4];
        int first = basis(knots, N, sites[i], 0, v);
        assert(first >= i - 3 && first <= i);
        for (int j = 0; j < 4; ++j) a[slot(i, first + j)] = v[j];
        for (int c = 0; c < 3; ++c) rhs[3 * i + c] = points[3 * i + c];
    }
    for (int k = 0; k < N; ++k) {
        double pivot = a[slot(k, k)];
        assert(isfinite(pivot) && pivot != 0);
        for (int i = k + 1; i < N && i <= k + 3; ++i) {
            double m = a[slot(i, k)] / pivot;
            for (int j = k + 1; j < N && j <= k + 3; ++j) a[slot(i, j)] -= m * a[slot(k, j)];
            for (int c = 0; c < 3; ++c) rhs[3 * i + c] -= m * rhs[3 * k + c];
        }
    }
    for (int k = N - 1; k >= 0; --k) {
        for (int c = 0; c < 3; ++c) rhs[3 * k + c] /= a[slot(k, k)];
        for (int i = k - 1; i >= 0 && i >= k - 3; --i)
            for (int c = 0; c < 3; ++c) rhs[3 * i + c] -= a[slot(i, k)] * rhs[3 * k + c];
        for (int c = 0; c < 3; ++c) out[4 * k + c] = rhs[3 * k + c];
        out[4 * k + 3] = 1;
    }
    free(rhs); free(sites); free(a);
}

static uint32_t quant(uint32_t h, double x) {
    assert(isfinite(x) && fabs(x) < 1000);
    return 65599u * h + (uint32_t)(int32_t)floor(0.5 + 100000 * x);
}

static uint32_t digest(uint32_t h, const double *v, int n) {
    for (int i = 0; i < n; ++i) h = quant(h, v[i]);
    return h;
}

static uint32_t eval_grid(const double *patch) {
    uint32_t sum = 2166136261u;
    for (int i = 0; i < GRID; ++i) for (int j = 0; j < GRID; ++j) {
        double u = i / 127.0, v = j / 127.0, p[3], d[18], f[11];
        surface(patch, u, v, 0, p);
        surface(patch, u, v, 2, d);
        forms(d, f);
        sum = digest(digest(digest(sum, p, 3), f, 3), &f[9], 2);
    }
    return sum;
}

static uint32_t interpolate_grid(const double *points) {
    uint32_t sum = 2166136261u;
    double knots[N + 4], h[4 * N];
    interpolate(points, knots, h);
    for (int i = 0; i < EVALS; ++i) {
        double b[4], d[3];
        int j = 4 * basis(knots, N, i / 16383.0, 0, b);
        double w = contract(b, h, 0, j + 3, 4);
        for (int c = 0; c < 3; ++c) d[c] = contract(b, h, 0, j + c, 4) / w;
        sum = digest(sum, d, 3);
    }
    return sum;
}

static uint32_t project_grid(const double *h) {
    uint32_t sum = 2166136261u;
    for (int i = 0; i < PROJECTIONS; ++i) {
        double q[] = {0.15 + 0.7 * ((i % 997) / 997.0), 0.15 + 0.7 * (((i * 67) % 991) / 991.0), 0.55};
        double d[6] = {0};
        project(h, q, d);
        sum = digest(sum, d, 6);
    }
    return sum;
}

static uint64_t now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec;
}

int main(void) {
    double patch[64], points[3 * N];
    for (int i = 0; i < 16; ++i) {
        double x = (i / 4) / 3.0, y = (i % 4) / 3.0, z = 0.2 * (x * x + y * y), w = 1 + 0.05 * (i % 5);
        patch[4 * i] = w * x; patch[4 * i + 1] = w * y; patch[4 * i + 2] = w * z; patch[4 * i + 3] = w;
    }
    for (int i = 0; i < N; ++i) {
        double x = i / 4095.0, y = x * x;
        points[3 * i] = x; points[3 * i + 1] = y; points[3 * i + 2] = x * y;
    }
    uint64_t t0 = now(); uint32_t a = eval_grid(patch);
    uint64_t t1 = now(); uint32_t b = interpolate_grid(points);
    uint64_t t2 = now(); uint32_t c = project_grid(patch);
    uint64_t t3 = now();
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n", t1 - t0, t2 - t1, t3 - t2, a, b, c);
    return 0;
}
