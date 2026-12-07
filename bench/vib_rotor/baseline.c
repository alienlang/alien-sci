/* Matched binary64 kernels: Householder/Francis, complex elimination and Smallwood. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static double maxf(double a, double b) { return a > b ? a : b; }
static double minf(double a, double b) { return a < b ? a : b; }
static double absf(double a) { return fabs(a); }
static int maxi(int a, int b) { return a > b ? a : b; }
static int mini(int a, int b) { return a < b ? a : b; }

static void bad_pivot(void) { exit(3); }

static void hessenberg(double *h, int n) {
    double v[n];
    for (int k = 0; k < (n - 2); ++k) {
        int k1 = (k + 1);
        double sc = 0.0;
        for (int i = k1; i < n; ++i) {
            sc = maxf(sc, absf(h[((i * n) + k)]));
        }
        if (sc == 0.0) {
            continue;
        }
        double acc = 0.0;
        for (int i = k1; i < n; ++i) {
            v[i] = (h[((i * n) + k)] / sc);
            acc = (acc + (v[i] * v[i]));
        }
        double norm = sqrt(acc);
        double x0 = v[k1];
        double v0 = (x0 - ((x0 < 0.0) ? norm : -(norm)));
        double iv = (1.0 / sqrt(((v0 * v0) + maxf(0.0, ((norm * norm) - (x0 * x0))))));
        v[k1] = v0;
        for (int i = k1; i < n; ++i) {
            v[i] = (v[i] * iv);
        }
        for (int j = k; j < n; ++j) {
            double s = 0.0;
            for (int i = k1; i < n; ++i) {
                s = (s + (v[i] * h[((i * n) + j)]));
            }
            s = (2.0 * s);
            for (int i = k1; i < n; ++i) {
                h[((i * n) + j)] = (h[((i * n) + j)] - (s * v[i]));
            }
        }
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (int j = k1; j < n; ++j) {
                s = (s + (h[((i * n) + j)] * v[j]));
            }
            s = (2.0 * s);
            for (int j = k1; j < n; ++j) {
                h[((i * n) + j)] = (h[((i * n) + j)] - (s * v[j]));
            }
        }
    }
}

static void chase(double *h, int n, int lo, int hi, double x0, double y0, double z0) {
    double x = x0;
    double y = y0;
    double z = z0;
    for (int k = (lo - 1); k < (hi - 1); ++k) {
        int r = (k + 1);
        bool two = ((k + 3) > hi);
        if (two) {
            z = 0.0;
        }
        double sc = maxf(absf(x), maxf(absf(y), absf(z)));
        if (sc > 0.0) {
            double a = (x / sc);
            double b = (y / sc);
            double c = (z / sc);
            double norm = sqrt(((a * a) + ((b * b) + (c * c))));
            a = (a - ((a < 0.0) ? norm : -(norm)));
            double iv = (1.0 / sqrt(((a * a) + ((b * b) + (c * c)))));
            a = (a * iv);
            b = (b * iv);
            c = (c * iv);
            for (int j = maxi(lo, k); j < (hi + 1); ++j) {
                int p = ((r * n) + j);
                double third = (two ? 0.0 : h[(p + (2 * n))]);
                double s = (2.0 * ((a * h[p]) + ((b * h[(p + n)]) + (c * third))));
                h[p] = (h[p] - (s * a));
                h[(p + n)] = (h[(p + n)] - (s * b));
                if (!(two)) {
                    h[(p + (2 * n))] = (third - (s * c));
                }
            }
            for (int i = lo; i < (mini((k + 4), hi) + 1); ++i) {
                int p = ((i * n) + r);
                double third = (two ? 0.0 : h[(p + 2)]);
                double s = (2.0 * ((a * h[p]) + ((b * h[(p + 1)]) + (c * third))));
                h[p] = (h[p] - (s * a));
                h[(p + 1)] = (h[(p + 1)] - (s * b));
                if (!(two)) {
                    h[(p + 2)] = (third - (s * c));
                }
            }
            if (k >= lo) {
                h[(((r + 1) * n) + k)] = 0.0;
                if (!(two)) {
                    h[(((r + 2) * n) + k)] = 0.0;
                }
            }
        }
        if ((k + 1) < (hi - 1)) {
            x = h[(((r + 1) * n) + r)];
            y = h[(((r + 2) * n) + r)];
            z = (((r + 3) <= hi) ? h[(((r + 3) * n) + r)] : 0.0);
        }
    }
}

static int roots(double *h, double *im, int n) {
    hessenberg(h, n);
    int hi = (n - 1);
    int itr = 0;
    int steps = 0;
    int count = 0;
    while (hi >= 0) {
        int lo = hi;
        while (lo > 0) {
            double sub = absf(h[(((lo * n) + lo) - 1)]);
            if (sub <= 1e-290) {
                break;
            }
            double a = h[((((lo - 1) * n) + lo) - 1)];
            double b = h[((lo * n) + lo)];
            double sup = absf(h[(((lo - 1) * n) + lo)]);
            double sc = (absf(a) + absf(b));
            if (sc == 0.0) {
                double prev = ((lo > 1) ? absf(h[((((lo - 1) * n) + lo) - 2)]) : 0.0);
                double nxt = ((lo < hi) ? absf(h[(((lo + 1) * n) + lo)]) : 0.0);
                sc = (prev + nxt);
                if (sc == 0.0) {
                    sc = sup;
                }
            }
            if ((sc > 0.0) && (sub <= (2.220446049250313e-16 * sc))) {
                double ab = maxf(sub, sup);
                double ba = minf(sub, sup);
                double aa = maxf(absf(b), absf((a - b)));
                double bb = minf(absf(b), absf((a - b)));
                double s = (aa + ab);
                if ((itr >= 20) || (s == 0.0) ||
                    ((ba * (ab / s)) <= maxf(1e-290, (2.220446049250313e-16 * (bb * (aa / s)))))) {
                    break;
                }
            }
            lo = (lo - 1);
        }
        if (lo == hi) {
            hi = (hi - 1);
            itr = 0;
            continue;
        }
        int m = (hi - 1);
        double a = h[((m * n) + m)];
        double b = h[((m * n) + hi)];
        double c = h[((hi * n) + m)];
        double d = h[((hi * n) + hi)];
        if (lo == m) {
            double sc = maxf(maxf(absf(a), absf(b)), maxf(absf(c), absf(d)));
            if (sc > 0.0) {
                double hd = ((0.5 * (a - d)) / sc);
                double disc = ((hd * hd) + ((b / sc) * (c / sc)));
                if (disc < 0.0) {
                    im[count] = (sc * sqrt(-(disc)));
                    count = (count + 1);
                }
            }
            hi = (hi - 2);
            itr = 0;
            continue;
        }
        double tr = (a + d);
        double det = ((a * d) - (b * c));
        if ((itr > 0) && ((itr % 10) == 0)) {
            double ex = (absf(c) + absf(h[((m * n) + (m - 1))]));
            double p = (d + ((((itr % 20) == 0) ? -(0.75) : 0.75) * ex));
            tr = (2.0 * p);
            det = ((p * p) + (0.4375 * (ex * ex)));
        }
        double h0 = h[((lo * n) + lo)];
        double h1 = h[(((lo + 1) * n) + lo)];
        chase(h, n, lo, hi, (((h0 * (h0 - tr)) + det) + (h[(((lo * n) + lo) + 1)] * h1)),
              (h1 * ((h0 + h[((((lo + 1) * n) + lo) + 1)]) - tr)), (h1 * h[((((lo + 2) * n) + lo) + 1)]));
        itr = (itr + 1);
        steps = (steps + 1);
        if (steps >= (40 * n)) {
            return -(1);
        }
    }
    return count;
}

static double companion(const double *fx, double *h, int n, double w) {
    int nn = (n * n);
    int sx = (2 * n);
    double dm = 0.0;
    double km = 0.0;
    for (int i = 0; i < nn; ++i) {
        dm = maxf(dm, absf((fx[((4 * nn) + i)] + (w * fx[((6 * nn) + i)]))));
        km = maxf(km, absf(fx[((5 * nn) + i)]));
    }
    double s = maxf(dm, sqrt(km));
    for (int i = 0; i < (sx * sx); ++i) {
        h[i] = 0.0;
    }
    for (int i = 0; i < n; ++i) {
        h[(((i * sx) + n) + i)] = 1.0;
        for (int j = 0; j < n; ++j) {
            int p = ((i * n) + j);
            int q = (((i + n) * sx) + j);
            h[q] = ((-(fx[((5 * nn) + p)]) / s) / s);
            h[(q + n)] = (-((fx[((4 * nn) + p)] + (w * fx[((6 * nn) + p)]))) / s);
        }
    }
    return s;
}

static void response(const double *fx, double *x, double *a, int n, double w) {
    int nn = (n * n);
    int st = (2 * (n + 1));
    double ww = (w * w);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int p = ((i * n) + j);
            int q = ((i * st) + (2 * j));
            a[q] = (fx[((2 * nn) + p)] - (ww * fx[p]));
            a[(q + 1)] = (w * (fx[(nn + p)] + (w * fx[((3 * nn) + p)])));
        }
        a[((i * st) + (2 * n))] = ((i == 8) ? (0.0001 * ww) : 0.0);
        a[(((i * st) + (2 * n)) + 1)] = ((i == 9) ? (-(0.0001) * ww) : 0.0);
    }
    double scales[n];
    for (int i = 0; i < n; ++i) {
        double row = 0.0;
        for (int j = 0; j < n; ++j) {
            int p = ((i * st) + (2 * j));
            row = maxf(row, maxf(absf(a[p]), absf(a[(p + 1)])));
        }
        scales[i] = row;
    }
    for (int k = 0; k < n; ++k) {
        int ip = k;
        double sc = 0.0;
        for (int i = k; i < n; ++i) {
            int p = ((i * st) + (2 * k));
            double size = maxf(absf(a[p]), absf(a[(p + 1)]));
            if ((size > sc) && (scales[i] > 0.0) && ((size / scales[i]) > 1e-13)) {
                ip = i;
                sc = size;
            }
        }
        if (sc == 0.0) {
            bad_pivot();
        }
        if (ip != k) {
            double row = scales[k];
            scales[k] = scales[ip];
            scales[ip] = row;
            for (int j = 0; j < st; ++j) {
                double b = a[((k * st) + j)];
                a[((k * st) + j)] = a[((ip * st) + j)];
                a[((ip * st) + j)] = b;
            }
        }
        int q = ((k * st) + (2 * k));
        double u = (a[q] / sc);
        double v = (a[(q + 1)] / sc);
        double d = ((u * u) + (v * v));
        u = (u / d);
        v = (v / d);
        for (int i = (k + 1); i < n; ++i) {
            int p = ((i * st) + (2 * k));
            double ar = (a[p] / sc);
            double ai = (a[(p + 1)] / sc);
            double xr = ((ar * u) + (ai * v));
            double xi = ((ai * u) - (ar * v));
            for (int j = (k + 1); j < (n + 1); ++j) {
                p = ((i * st) + (2 * j));
                int t = ((k * st) + (2 * j));
                a[p] = (a[p] - ((xr * a[t]) - (xi * a[(t + 1)])));
                a[(p + 1)] = (a[(p + 1)] - ((xr * a[(t + 1)]) + (xi * a[t])));
            }
        }
    }
    for (int k = 0; k < n; ++k) {
        int i = ((n - 1) - k);
        double rr = a[((i * st) + (2 * n))];
        double ii = a[(((i * st) + (2 * n)) + 1)];
        for (int j = (i + 1); j < n; ++j) {
            int p = ((i * st) + (2 * j));
            rr = (rr - ((a[p] * x[(2 * j)]) - (a[(p + 1)] * x[((2 * j) + 1)])));
            ii = (ii - ((a[p] * x[((2 * j) + 1)]) + (a[(p + 1)] * x[(2 * j)])));
        }
        int p = ((i * st) + (2 * i));
        double sc = maxf(absf(a[p]), absf(a[(p + 1)]));
        double u = (a[p] / sc);
        double v = (a[(p + 1)] / sc);
        double d = ((u * u) + (v * v));
        double r0 = (rr / sc);
        double i0 = (ii / sc);
        x[(2 * i)] = (((r0 * u) + (i0 * v)) / d);
        x[((2 * i) + 1)] = (((i0 * u) - (r0 * v)) / d);
    }
}

static void shock(const double *samples, double *out, int n, double hz) {
    double x0 = (6.283185307179586 * (0.00048828125 * hz));
    double a = (x0 * 0.05);
    double b = (x0 * sqrt(((1.0 - 0.05) * (1.0 + 0.05))));
    double e = exp(-(a));
    double l = (1.0 - e);
    double si = (sin(b) / b);
    double om = (1.0 - si);
    double sc = (si - cos(b));
    double h = sin((0.5 * b));
    double dc = ((l * l) + ((4.0 * e) * (h * h)));
    double b0 = (l + (e * om));
    double b1 = ((2.0 * e) * sc);
    double b2 = (e * (om - l));
    double a1 = 0.0;
    double a2 = 0.0;
    double y = 0.0;
    double dy = 0.0;
    double pos = 0.0;
    double neg = 0.0;
    for (int i = 0; i < n; ++i) {
        double x = samples[i];
        double u = ((b0 * x) + ((b1 * a1) + (b2 * a2)));
        dy = ((((e * e) * dy) - (dc * y)) + u);
        y = (y + dy);
        pos = maxf(pos, y);
        neg = maxf(neg, -(y));
        a2 = a1;
        a1 = x;
    }
    out[0] = maxf(pos, neg);
    out[1] = pos;
    out[2] = neg;
}

static uint32_t hash(uint32_t h, const double *a, int n, double scale) {
    for (int i = 0; i < n; i++) {
        const double q = a[i] * scale + 0.25;
        if (!isfinite(q) || q < -2147483648.0 || q > 2147483647.0)
            exit(2);
        h = (h ^ (uint32_t)(int32_t)q) * UINT32_C(16777619);
    }
    return h;
}
static int compare(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}
static double millis(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0)
        exit(2);
    return t.tv_sec * 1000.0 + t.tv_nsec * 1e-6;
}
int main(int argc, char **argv) {
    if (argc != 3)
        return 2;
    double fx[4032], a[2304], x[48], samples[4096];
    FILE *fp = fopen(argv[2], "r");
    if (!fp)
        return 2;
    for (int i = 0; i < 4032; i++) {
        if (fscanf(fp, "%lf", &fx[i]) != 1 || !isfinite(fx[i])) {
            fclose(fp);
            return 2;
        }
    }
    if (fclose(fp) != 0)
        return 2;
    for (int i = 0; i < 4096; i++)
        samples[i] = (i % 257 - 128) / 128.0;
    uint32_t h = UINT32_C(2166136261);
    const double t = millis();
    if (!strcmp(argv[1], "campbell")) {
        for (int i = 0; i < 40; i++) {
            double s = companion(fx, a, 24, (60.0 + 60.0 * i) * 0.10471975511965977);
            int n = roots(a, x, 48);
            if (n != 24)
                return 3;
            for (int j = 0; j < n; j++)
                x[j] *= s;
            qsort(x, (size_t)n, sizeof(*x), compare);
            h = hash(h, x, n, 1000.0);
        }
    } else if (!strcmp(argv[1], "frf")) {
        for (int i = 0; i < 2000; i++) {
            response(fx, x, a, 24, 10.0 + 0.5 * i);
            h = hash(h, x, 48, 100000.0);
        }
    } else if (!strcmp(argv[1], "srs")) {
        for (int i = 0; i < 100; i++) {
            shock(samples, x, 4096, 10.0 + 4.0 * i);
            h = hash(h, x, 3, 1000000.0);
        }
    } else
        return 2;
    printf("%.9f %u\n", millis() - t, (unsigned)h);
    return 0;
}
