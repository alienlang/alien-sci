/* Matched scalar FLRW, TOV and Voigt baselines. All numerical state is binary64. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <stdbool.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef struct { double x0, x1; } Pair;
typedef struct { double x0, x1, x2; } Triple;
static _Noreturn void fail(void) { fputs("stellar integration budget exceeded\n", stderr); abort(); }

static const double NODES[4] = {
    0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975363,
};
static const double WEIGHTS[4] = {
    0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
};
static const double COEF[48] = {
    -3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17, 4.336469876763116e-17,
    2.10357809007448e-17, 7.068313479639792e-20, 3.859105048166247e-16, 7.253797548522926e-16,
    -1.8792328220691556e-15, -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14, 2.2154187772000165e-12,
    3.4253340904418414e-12, -1.1935451266839411e-11, -4.386586767527037e-11, 2.162200234796574e-11,
    3.8794220773032034e-10, 5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07, 1.949433746724146e-07,
    -1.9445657790098968e-06, -9.475638240450828e-06, -1.905446161911202e-05, 1.7506316371117585e-05,
    0.0003078691364088904, 0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
    0.03586136998337668, 0.07895589553470005, 0.1578633044338047, 0.2897998907960481,
    0.49225702391399057, 0.7780624191484228, 1.149220464539778, 1.5913084691178003,
    2.0707599716742915, 2.5370484874446904, 2.9304498956237564, 3.194064589395071,
};

static double lost(double s) {
    if (s < 0.001) {
        return (s * (1.0 + (s * ((-0.5) + (s * (0.16666666666666666 + (s * ((-0.041666666666666664) + (s * 0.008333333333333333)))))))));
    }
    return (1.0 - exp((-s)));
}

static double inv_e2(double s) {
    double od = (1.0 - ((0.31 + 9e-05) + 0.04));
    double p = (1.0 + (3.0 * ((-0.88) + 0.23)));
    return (1.0 / sqrt(((((0.31 * exp(s)) + (9e-05 * exp((2.0 * s)))) + 0.04) + (od * exp(((p * s) - ((3.0 * 0.23) * lost(s))))))));
}

static Pair gauss(double lo, double hi) {
    double h = (0.5 * (hi - lo));
    double mid = (lo + h);
    double dc = 0.0;
    double tl = 0.0;
    int64_t j = 0;
    while (j < 4) {
        double d = (h * NODES[j]);
        double l = (mid - d);
        double u = (mid + d);
        double a = inv_e2(l);
        double b = inv_e2(u);
        dc = (dc + (WEIGHTS[j] * (a + b)));
        tl = (tl + (WEIGHTS[j] * ((a * exp((-l))) + (b * exp((-u))))));
        j = (j + 1);
    }
    return (Pair){(h * dc), (h * tl)};
}

static Pair integrate(double lo, double hi, double d0, double t0) {
    double mid = (lo + (0.5 * (hi - lo)));
    Pair a = gauss(lo, mid);
    Pair b = gauss(mid, hi);
    double dc = (a.x0 + b.x0);
    double tl = (a.x1 + b.x1);
    if ((fabs((d0 - dc)) <= (3e-15 * dc)) && (fabs((t0 - tl)) <= (3e-15 * tl))) {
        return (Pair){dc, tl};
    }
    Pair l = integrate(lo, mid, a.x0, a.x1);
    Pair r = integrate(mid, hi, b.x0, b.x1);
    return (Pair){(l.x0 + r.x0), (l.x1 + r.x1)};
}

static int64_t hash_lane(int64_t h, double v, double scale) {
    int64_t q = ((int64_t)(((v * scale) + 0.25)));
    return (((h ^ q) * 16777619) & 4294967295);
}

static int64_t catalog_row(int64_t i, int64_t h) {
    double z = (0.01 + (((double)(i)) / 3072.0));
    double a = (1.0 + z);
    double end = (log(a) * (z / (a - 1.0)));
    Pair p = gauss(0.0, end);
    Pair q = integrate(0.0, end, p.x0, p.x1);
    double chi = q.x0;
    double u = (chi * (0.04 * chi));
    double x = sqrt(u);
    double trans = 0.0;
    double shape = 0.0;
    if (u < 0.01) {
        trans = (chi * (1.0 + (u * (0.16666666666666666 + (u * (0.008333333333333333 + (u * (0.0001984126984126984 + (u * 2.7557319223985893e-06)))))))));
    } else {
        double em = exp(x);
        trans = ((0.5 * (em - (1.0 / em))) / sqrt(0.04));
    }
    if (x < 0.1) {
        shape = (0.3333333333333333 + (u * (0.06666666666666667 + (u * (0.006349206349206349 + (u * (0.0003527336860670194 + (u * 1.282667949334616e-05))))))));
    } else {
        double ev = exp((2.0 * x));
        shape = (((0.5 * (ev - (1.0 / ev))) - (2.0 * x)) / (4.0 * (x * u)));
    }
    double dh = (299792.458 / 67.66);
    double dc = (dh * chi);
    double dm = (dh * trans);
    double dl = (a * dm);
    double vol = ((12.566370614359172 * (dc * (dc * dc))) * shape);
    double mag = (25.0 + (2.171472409516259 * log(dl)));
    double t = (q.x1 * (977.7922216807892 / 67.66));
    h = hash_lane(h, dc, 1000.0);
    h = hash_lane(h, dm, 1000.0);
    h = hash_lane(h, dl, 1000.0);
    h = hash_lane(h, (dm / a), 1000.0);
    h = hash_lane(h, mag, 1000000.0);
    h = hash_lane(h, vol, 1e-05);
    return hash_lane(h, t, 1000000.0);
}

static Pair radial(double r, double th, double v, double sigma) {
    double u = fmax(0.0, th);
    double sn = (2.0 * sigma);
    double r2 = (r * r);
    double dv = (r2 * (u * (1.0 + (sigma * u))));
    double den = (r2 * (1.0 - ((2.0 * sn) * (v / r))));
    double num = ((1.0 + (sn * u)) * (v + ((sigma * u) * (r2 * (r * u)))));
    return (Pair){((-num) / den), dv};
}

static Pair deriv(double x, double y, double v, double sigma, double theta0) {
    if (theta0 == 0.0) {
        return radial(x, y, v, sigma);
    }
    double s2 = (x * x);
    Pair p = radial(y, (theta0 * (s2 * s2)), v, sigma);
    double dr = (((4.0 * theta0) * (x * s2)) / p.x0);
    return (Pair){dr, (dr * p.x1)};
}

static Pair rk4(double x, double y, double v, double h, double sigma, double s) {
    double half = (0.5 * h);
    double mid = (x + half);
    Pair a = deriv(x, y, v, sigma, s);
    Pair b = deriv(mid, (y + (half * a.x0)), (v + (half * a.x1)), sigma, s);
    Pair c = deriv(mid, (y + (half * b.x0)), (v + (half * b.x1)), sigma, s);
    Pair d = deriv((x + h), (y + (h * c.x0)), (v + (h * c.x1)), sigma, s);
    return (Pair){(y + ((h / 6.0) * ((a.x0 + d.x0) + (2.0 * (b.x0 + c.x0))))), (v + ((h / 6.0) * ((a.x1 + d.x1) + (2.0 * (b.x1 + c.x1)))))};
}

static Triple rk_pair(double x, double y, double v, double h, double sigma, double s) {
    double half = (0.5 * h);
    Pair a = rk4(x, y, v, h, sigma, s);
    Pair b = rk4(x, y, v, half, sigma, s);
    Pair c = rk4((x + half), b.x0, b.x1, half, sigma, s);
    double dy = (c.x0 - a.x0);
    double dv = (c.x1 - a.x1);
    double e = fmax((fabs(dy) / (1e-300 + fabs(c.x0))), (fabs(dv) / (1e-300 + fabs(c.x1))));
    return (Triple){(c.x0 + (dy / 15.0)), (c.x1 + (dv / 15.0)), e};
}

static int64_t star_row(int64_t i, int64_t h0) {
    double pc = (0.0001 + (((double)(i)) / 2048.0));
    double rho = exp((log(pc) / 2.0));
    double sigma = (pc / rho);
    double sn = (2.0 * sigma);
    double v3 = ((1.0 + sigma) / 3.0);
    double t2 = ((-0.5) * ((1.0 + sn) * (v3 + sigma)));
    double x = (0.0001 / sqrt((1.0 - t2)));
    double x2 = (x * x);
    double y = (1.0 + (t2 * x2));
    double v = ((x * x2) * (v3 + (x2 * ((0.2 * t2) * (1.0 + sn)))));
    double h = (0.25 * x);
    int64_t left = 65536;
    while ((y >= 0.125) && (left > 0)) {
        double hd = fmin(h, (20.0 - x));
        Triple p = rk_pair(x, y, v, hd, sigma, 0.0);
        if ((p.x2 > 4e-13) || (p.x0 <= 0.0) || (p.x0 > y) || (p.x1 < v)) {
            h = (0.5 * hd);
        } else {
            x = (x + hd);
            y = p.x0;
            v = p.x1;
            h = ((p.x2 < 1.25e-14) ? (2.0 * hd) : hd);
        }
        left = (left - 1);
    }
    double z = 1.0;
    h = 0.0625;
    while ((z > 0.0) && (left > 0)) {
        double d = fmin(h, z);
        Triple q = rk_pair(z, x, v, (-d), sigma, y);
        if ((q.x2 > 4e-13) || (q.x0 < x) || (q.x1 < v)) {
            h = (0.5 * d);
        } else {
            z = (z - d);
            x = q.x0;
            v = q.x1;
            h = ((q.x2 < 1.25e-14) ? (2.0 * d) : d);
        }
        left = (left - 1);
    }
    if ((left == 0) || (x > 20.0)) {
        fail();
    }
    double a = (0.28209479177387814 * (sqrt(sn) / sqrt(rho)));
    h0 = hash_lane(h0, (a * x), 1000000.0);
    h0 = hash_lane(h0, (a * (sn * v)), 1000000.0);
    h0 = hash_lane(h0, ((2.0 * sn) * (v / x)), 1000000.0);
    h0 = hash_lane(h0, x, 1000000.0);
    return hash_lane(h0, v, 1000000.0);
}

static double core(double a, double x) {
    double dr = (5.825901260487881 + a);
    bool sw = (dr < x);
    double r = (sw ? ((-dr) / x) : ((-x) / dr));
    double u0 = (sw ? ((-1.0) / x) : (1.0 / dr));
    double den = (1.0 + (r * r));
    double ar = (sw ? ((u0 * r) / den) : (u0 / den));
    double ai = (sw ? ((-u0) / den) : (((-u0) * r) / den));
    double u = ((11.651802520975762 * ar) - 1.0);
    double v = (11.651802520975762 * ai);
    double p = 0.0;
    double q = 0.0;
    int64_t i = 0;
    while (i < 48) {
        double s = ((v * p) + (u * q));
        p = (((u * p) - (v * q)) + COEF[i]);
        q = s;
        i = (i + 1);
    }
    double wr = ((p * ((ar * ar) - (ai * ai))) - (q * (2.0 * (ar * ai))));
    return fmax(0.0, (0.5641895835477563 * (ar + (3.544907701811032 * wr))));
}

static double wing(double a, double u) {
    double s = fmax(a, u);
    double x = (u / s);
    double y = (a / s);
    double d = ((x * x) + (y * y));
    double b = ((x / d) / s);
    double a0 = ((y / d) / s);
    double w = (0.5 * ((b * b) - (a0 * a0)));
    double w0 = (-(a0 * (a0 * b)));
    double re = 1.0;
    double im = 0.0;
    double total = 1.0;
    int64_t i = 1;
    while (i < 13) {
        double mul = ((double)(((2 * i) - 1)));
        double p = (mul * ((re * w) - (im * w0)));
        double q = (mul * ((im * w) - (re * b)));
        re = p;
        im = q;
        total = (total + (p - (b * q)));
        i = (i + 1);
    }
    return (a0 * (0.5641895835477563 * total));
}

static int64_t spectrum_row(int64_t i, int64_t h) {
    int64_t k = (1 + (i / 1000));
    double a = (((k % 8) != 0) ? (((double)(k)) / 256.0) : ((double)(k)));
    double x = (((i % 2) == 0) ? (((double)((i % 1000))) / 80.0) : ((double)((i % 1000))));
    double p = ((fmax(a, x) > 12.0) ? wing(a, x) : core(a, x));
    return hash_lane(h, p, 10000000.0);
}

static int64_t catalog(void) {
    int64_t h = 2166136261;
    int64_t i = 0;
    while (i < 25000) {
        h = catalog_row(i, h);
        i = (i + 1);
    }
    return h;
}

static int64_t stars(void) {
    int64_t h = 2166136261;
    int64_t i = 0;
    while (i < 200) {
        h = star_row(i, h);
        i = (i + 1);
    }
    return h;
}

static int64_t spectrum(void) {
    int64_t h = 2166136261;
    int64_t i = 0;
    while (i < 100000) {
        h = spectrum_row(i, h);
        i = (i + 1);
    }
    return h;
}

static double now_ms(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
    return 1000.0 * (double)t.tv_sec + 1e-6 * (double)t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    int64_t (*work)(void);
    if (strcmp(argv[1], "catalog") == 0) work = catalog;
    else if (strcmp(argv[1], "stars") == 0) work = stars;
    else if (strcmp(argv[1], "spectrum") == 0) work = spectrum;
    else return 2;
    const double start = now_ms();
    const int64_t digest = work();
    printf("%.9f %" PRIi64 "\n", now_ms() - start, digest);
    return 0;
}
