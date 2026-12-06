/* Independent C11 reference for the four time-series workloads. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void *workspace(size_t n, size_t size) {
    void *p = calloc(n, size);
    if (!p) abort();
    return p;
}

static int64_t tick(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return t.tv_sec * INT64_C(1000000000) + t.tv_nsec;
}

static int64_t mix(int64_t h, double x) {
    if (!isfinite(x) || fabs(x) > 1e12) abort();
    const int64_t m = 2147483647;
    const int64_t v = (1009 * h + llround(x * 1e5)) % m;
    return v < 0 ? v + m : v;
}

static int64_t lanes(int64_t h, const double *a, int n) {
    for (int i = 0; i < n; ++i) h = mix(h, a[i]);
    return h;
}

static double signal(const char *kind, int i) {
    int z = 13 * i + 7;
    if (!strcmp(kind, "pelt")) return (i / 1819) * 8 + (z % 31 - 15) / 64.0;
    if (!strcmp(kind, "seasonal")) return (20.0 + i / 256.0) + ((i % 24 - 12) / 8.0 + (z % 19 - 9) / 256.0);
    return (z % 113 - 56) / 16.0;
}

typedef struct { double a[36]; } Mat;
typedef struct { Mat x, p; } State;
typedef struct { State pr, po, sm; } Row;

static Mat product(Mat a, Mat b, int n, int k, int m, bool tr) {
    Mat c = {0};
    for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) {
        double s = 0;
        for (int t = 0; t < k; ++t) s += a.a[i*k+t] * b.a[tr ? j*k+t : t*m+j];
        c.a[i*m+j] = s;
    }
    return c;
}

static Mat add(Mat a, Mat b, int n, bool sub) {
    for (int j = 0; j < n; ++j) a.a[j] = sub ? a.a[j] - b.a[j] : a.a[j] + b.a[j];
    return a;
}

static Mat sym(Mat p, int n) {
    for (int i = 0; i < n; ++i) for (int j = 0; j < i; ++j)
        p.a[i*n+j] = p.a[j*n+i] = 0.5*p.a[i*n+j] + 0.5*p.a[j*n+i];
    return p;
}

static Mat chol(Mat s, int n) {
    Mat l = {0};
    for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) {
        double d = s.a[i*n+j];
        for (int k = 0; k < j; ++k) d -= l.a[i*n+k] * l.a[j*n+k];
        if (i == j && !(d > 0)) abort();
        l.a[i*n+j] = i == j ? sqrt(d) : d / l.a[j*n+j];
    }
    return l;
}

static Mat solve(Mat a, Mat l, int rows, int m) {
    for (int i = 0; i < rows; ++i) {
        double *v = a.a + i*m;
        for (int j = 0; j < m; ++j) {
            for (int k = 0; k < j; ++k) v[j] -= l.a[j*m+k] * v[k];
            v[j] /= l.a[j*m+j];
        }
        for (int j = m-1; j >= 0; --j) {
            for (int k = m-1; k > j; --k) v[j] -= l.a[k*m+j] * v[k];
            v[j] /= l.a[j*m+j];
        }
    }
    return a;
}

static Mat congruence(Mat a, Mat p, int n, int m) {
    return product(product(a, p, n, m, m, false), a, n, m, n, true);
}

static State filter_row(State pred, Mat h, Mat r, Mat y, double *ll) {
    Mat cross = product(pred.p, h, 6, 6, 3, true);
    Mat l = chol(sym(add(product(h, cross, 3, 6, 3, false), r, 9, false), 3), 3);
    Mat g = solve(cross, l, 6, 3), v = add(y, product(h, pred.x, 3, 6, 1, false), 3, true);
    Mat a = product(g, h, 6, 3, 6, false), wh = solve(v, l, 1, 3);
    double q = 0, logdet = 0;
    for (int i = 0; i < 36; ++i) a.a[i] = (i % 7 == 0 ? 1 : 0) - a.a[i];
    for (int i = 0; i < 3; ++i) { q += v.a[i] * wh.a[i]; logdet += log(l.a[i*4]); }
    *ll += -0.5 * (3 * 1.8378770664093454836 + (2 * logdet + q));
    return (State){ add(pred.x, product(g, v, 6, 3, 1, false), 6, false),
                    sym(add(congruence(a, pred.p, 6, 6), congruence(g, r, 6, 3), 36, false), 6) };
}

static int64_t kalman(const double *y, int64_t *ns) {
    const int n = 20000;
    Mat f = {0}, h = {0}, q = {0}, r = {0};
    State pos = {0};
    for (int i = 0; i < 6; ++i) {
        f.a[i*7] = pos.p.a[i*7] = 1;
        q.a[i*7] = i < 3 ? 0.125 : 0.0625;
        if (i < 3) {
            f.a[i*7+3] = 0.125; h.a[i*7] = 1;
            q.a[i*7+3] = q.a[(i+3)*6+i] = 0.015625;
        }
    }
    for (int j = 0; j < 9; ++j) r.a[j] = j % 4 ? 0.0625 : 0.75;
    int64_t start = tick();
    Row *rows = workspace(n, sizeof(*rows));
    double ll = 0;
    for (int i = 0; i < n; ++i) {
        State p = {product(f, pos.x, 6, 6, 1, false), sym(add(congruence(f, pos.p, 6, 6), q, 36, false), 6)};
        rows[i].pr = p;
        Mat v = {{y[3*i], y[3*i+1], y[3*i+2]}};
        rows[i].po = pos = filter_row(p, h, r, v, &ll);
    }
    rows[n-1].sm = pos;
    for (int i = n-2; i >= 0; --i) {
        State a = rows[i].po, b = rows[i+1].pr, c = rows[i+1].sm;
        Mat g = solve(product(a.p, f, 6, 6, 6, true), chol(b.p, 6), 6, 6);
        rows[i].sm = (State){add(a.x, product(g, add(c.x, b.x, 6, true), 6, 6, 1, false), 6, false),
            sym(add(a.p, congruence(g, add(c.p, b.p, 36, true), 6, 6), 36, false), 6)};
    }
    *ns = tick() - start;
    int64_t hs = mix(0, ll);
    for (int i = 0; i < n; ++i) {
        const State states[] = {rows[i].pr, rows[i].po, rows[i].sm};
        for (int j = 0; j < 3; ++j) hs = lanes(lanes(hs, states[j].x.a, 6), states[j].p.a, 36);
    }
    free(rows);
    return hs;
}

static int64_t pelt(const double *x, int n, int64_t *ns) {
    int64_t start = tick();
    double *s = workspace(n+1, sizeof(*s)), *q = workspace(n+1, sizeof(*q)), *d = workspace(n+1, sizeof(*d));
    int *p = workspace(n+1, sizeof(*p)), *active = workspace(n+1, sizeof(*active));
    for (int j = 0; j < n; ++j) { double z = x[j]-x[0]; s[j+1] = s[j] + z; q[j+1] = q[j] + z*z; }
    d[0] = -16;
    double *raws = workspace(n+1, sizeof(*raws));
    double slack = 1e-12 * (n + fmax(1.0, q[n]) + 16*n);
    for (int b = 1, count = 1; b <= n; ++b) {
        double best = INFINITY;
        int k = 0, at = 0;
        for (int j = 0; j < count; ++j) {
            int a = active[j];
            double z = s[b]-s[a], sse = b-a == 1 ? 0 : fmax(0.0, q[b]-q[a] - (z/(b-a))*z);
            double raw = d[a]+sse, cost = raw+16;
            if (cost < best) { best = cost; at = a; }
            raws[j] = raw;
        }
        double threshold = best+slack;
        for (int j = 0; j < count; ++j) if (raws[j] <= threshold) active[k++] = active[j];
        active[k++] = b; count = k;
        d[b] = best; p[b] = at;
    }
    int cuts[10], k = 10;
    for (int a = p[n]; a > 0; a = p[a]) { if (k == 0) abort(); cuts[--k] = a; }
    if (k != 0) abort();
    *ns = tick()-start;
    int64_t hash = mix(0, d[n]);
    for (int i = 0; i < 10; ++i) hash = mix(hash, cuts[i]);
    free(s); free(q); free(d); free(p); free(active); free(raws);
    return hash;
}

static void rolling(const double *x, int n, int w, double *mean, double *std) {
    double mu = 0, m2 = 0;
    for (int i = 0; i <= n-w; ++i) {
        if (i % w == 0) {
            mu = x[i]; m2 = 0;
            for (int j = 1; j < w; ++j) {
                double z = x[i+j]-mu; mu += z/(j+1); if (std) m2 += z*(x[i+j]-mu);
            }
        } else {
            double a = x[i-1], b = x[i+w-1], d = b-a, m = mu+d/w;
            if (std) m2 += d*((b-m)+(a-mu));
            mu = m;
        }
        mean[i] = mu;
        if (std) std[i] = sqrt(fmax(0.0, m2)/(w-1));
    }
}

static double center(const double *ma, int p, int i) {
    int j = i-p/2;
    return p % 2 ? ma[j] : ma[j] + 0.5*(ma[j+1]-ma[j]);
}

static void lowpass(const double *x, int n, int p, double *out) {
    double *ma = workspace(n-p+1, sizeof(*ma));
    rolling(x, n, p, ma, NULL);
    int lo = p/2, hi = n-1-lo;
    double a = center(ma, p, lo), b = center(ma, p, hi);
    double ld = center(ma, p, lo+1)-a, rd = b-center(ma, p, hi-1);
    for (int i = 0; i < n; ++i) out[i] = i < lo ? a+(i-lo)*ld : i > hi ? b+(i-hi)*rd : center(ma, p, i);
    free(ma);
}

static void loess(const double *x, int n, int step, int span, double *out) {
    for (int i = 0; i < n; ++i) {
        int phase = i%step, at = i/step, count = 1+(n-1-phase)/step, w = count < span ? count : span;
        int lo = at-w/2;
        if (lo < 0) lo = 0;
        if (lo > count-w) lo = count-w;
        double radius = 1+fmax(at-lo, lo+w-1-at), y0 = x[i];
        double s = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (int j = lo; j < lo+w; ++j) {
            double u = (j-at)/radius, a = fabs(u), t = 1-a*(a*a), wt = t*(t*t), y = x[phase+j*step]-y0;
            s += wt; sx += wt*u; sy += wt*y; sxx += wt*(u*u); sxy += wt*u*y;
        }
        double det = s*sxx-sx*sx;
        out[i] = y0 + (det > 1e-14*(s*sxx) ? (sxx*sy-sx*sxy)/det : s > 0 ? sy/s : 0);
    }
}

static double hw(const double *x, int n, double *mid, double *lo, double *hi) {
    double c0 = 0, c1 = 0, season[24];
    for (int i = 1; i < 24; ++i) { c0 += (x[i]-x[0]-c0)/(i+1); c1 += (x[i+24]-x[24]-c1)/(i+1); }
    c0 += x[0]; c1 += x[24];
    double b = (c1-c0)/24, base = c0-11.5*b, level = base-b, sse = 0;
    for (int i = 0; i < 24; ++i) season[i] = x[i]-(base+b*i);
    for (int i = 0; i < n; ++i) {
        int j = i%24;
        double y = level+b, e = x[i]-(y+season[j]), delta = 0.25*e;
        level = y+delta; b += 0.125*delta; sse += e*e; season[j] += 0.375*(e-delta);
    }
    double sigma = sqrt(sse/n), var = 1;
    for (int i = 0; i < 48; ++i) {
        int h = i+1;
        double y = (level+h*b)+season[(n+i)%24], rad = 1.96*(sqrt(var)*sigma);
        mid[i] = y; lo[i] = y-rad; hi[i] = y+rad;
        double a = 0.25*(1+0.125*h)+(h%24 ? 0 : 0.28125);
        var += a*a;
    }
    return sigma;
}

static int64_t seasonal(const double *x, int n, int64_t *ns) {
    int64_t start = tick();
    double *season = workspace(n, sizeof(*season)), *trend = workspace(n, sizeof(*trend));
    double *raw = workspace(n, sizeof(*raw)), *d = workspace(n, sizeof(*d));
    double mid[48], lo[48], hi[48];
    lowpass(x, n, 24, trend);
    for (int i = 0; i < n; ++i) d[i] = x[i]-trend[i];
    loess(d, n, 24, 7, raw);
    lowpass(raw, n, 24, trend);
    for (int i = 0; i < n; ++i) { season[i] = raw[i]-trend[i]; d[i] = x[i]-season[i]; }
    loess(d, n, 1, 35, trend);
    for (int i = 0; i < n; ++i) d[i] -= trend[i];
    double sigma = hw(x, n, mid, lo, hi);
    *ns = tick()-start;
    int64_t h = lanes(lanes(lanes(0, trend, n), season, n), d, n);
    h = mix(lanes(lanes(lanes(h, mid, 48), lo, 48), hi, 48), sigma);
    free(season); free(trend); free(raw); free(d);
    return h;
}

static int64_t windows(const double *x, int n, int64_t *ns) {
    int64_t start = tick();
    int w = 63, k = n-w+1;
    double *mean = workspace(k, sizeof(*mean)), *std = workspace(k, sizeof(*std)), *z = workspace(n, sizeof(*z));
    double acf[65] = {1}, mu = 0, sum = 0;
    rolling(x, n, w, mean, std);
    for (int i = 1; i < n; ++i) mu += (x[i]-x[0]-mu)/(i+1);
    for (int i = 0; i < n; ++i) { z[i] = x[i]-x[0]-mu; sum += z[i]*z[i]; }
    for (int j = 1; j <= 64; ++j) {
        double d = 0;
        for (int i = 0; i < n-j; ++i) d += z[i]*z[i+j];
        acf[j] = d/sum;
    }
    *ns = tick()-start;
    int64_t h = lanes(lanes(lanes(0, mean, k), std, k), acf, 65);
    free(mean); free(std); free(z);
    return h;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    const char *w = argv[1];
    int n = !strcmp(w, "kalman") ? 60000 : !strcmp(w, "rolling") ? 100000 : 20000;
    double *x = workspace(n, sizeof(*x));
    for (int i = 0; i < n; ++i) x[i] = signal(w, i);
    int64_t ns = 0, h = 0;
    if (!strcmp(w, "kalman")) h = kalman(x, &ns);
    else if (!strcmp(w, "pelt")) h = pelt(x, n, &ns);
    else if (!strcmp(w, "seasonal")) h = seasonal(x, n, &ns);
    else if (!strcmp(w, "rolling")) h = windows(x, n, &ns);
    else { free(x); return 2; }
    free(x);
    printf("%" PRId64 " %" PRId64 "\n", h, ns);
    return 0;
}
