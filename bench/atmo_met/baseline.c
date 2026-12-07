// Scalar binary64 atmospheric comparison arm. See baseline.py for the common algorithm.
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <stdbool.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

typedef struct { double x0, x1; } P2;
typedef struct { double x0, x1, x2, x3, x4, x5; } P6;
typedef struct { double x0, x1, x2, x3, x4, x5, x6; } P7;

static const double E[14] = {2.6264836340240917e-11, 1.8232522867668653e-08, 3.0290772846152594e-06, 0.0001835837919508657, 0.005316161392268461, 0.0881144041618458, 0.9423699642551805, 6.965760091147332, 37.666998017875926, 159.95360331809957, 561.9822563330814, 1689.4688985265, 4458.44710914939, 10545.480905921286};
static const double K[14] = {-1.004399951265423, -0.5554980596814857, -0.28801300488756165, -0.13430897486099905, -0.05376054445420236, -0.02089051273796311, -0.019170950383433413, -0.03758806693420663, -0.06864517791747653, -0.10715447892169788, -0.149481027111531, -0.19305588246110725, -0.23605471404782422, -0.2771810191012113};

static P2 sat(double temp) {
    int64_t i = (((int64_t)((temp * 0.0625))) - 7);
    double base = ((double)((112 + (16 * i))));
    double d = (temp - base);
    double v = (d / (base * temp));
    double z = ((d / base) / (2.0 + (d / base)));
    double z2 = (z * z);
    double l = ((2.0 * z) * (1.0 + (z2 * (0.3333333333333333 + (z2 * (0.2 + (z2 * (0.14285714285714285 + (z2 * (0.1111111111111111 + (z2 * (0.09090909090909091 + (z2 / 13)))))))))))));
    double h0 = tanh((0.0415 * (base - 218.8)));
    double hd = tanh((0.0415 * d));
    double dh = ((hd * ((1.0 - h0) * (1.0 + h0))) / (1.0 + (h0 * hd)));
    double h = (h0 + dh);
    double db = (((1331.22 * v) - (9.44523 * l)) + (0.014025 * d));
    double da = (((6763.22 * v) - (4.21 * l)) + (0.000367 * d));
    double inv = (1.0 / temp);
    double inv2 = (inv * inv);
    double ap = (((6763.22 * inv2) - (4.21 * inv)) + 0.000367);
    double bp = (((1331.22 * inv2) - (9.44523 * inv)) + 0.014025);
    double hp = (0.0415 * ((1.0 - h) * (1.0 + h)));
    double e = ((temp == 273.16) ? 611.657 : (E[i] * exp((da + ((dh * K[i]) + (h * db))))));
    return (P2){e, (e * (ap + ((h * bp) + (hp * (K[i] + db)))))};
}

static double press(double t0) {
    P2 p_1 = sat(t0);
    double e = p_1.x0;
    return e;
}

static double ratio(double p, double e) {
    return (0.621945 * (e / (p - e)));
}

static P2 residual(double x, int64_t kind, double temp, double p, double e0, double w) {
    P2 p_2 = sat(x);
    double e = p_2.x0;
    double de = p_2.x1;
    if (kind == 0) {
        return (P2){(e - e0), de};
    }
    if (kind == 1) {
        double ep = (e0 * pow((x / temp), 3.497648493293851));
        return (P2){(e - ep), (de - (ep * (3.497648493293851 / x)))};
    }
    double c = (1004.0 + (1860.0 * w));
    double latent = (2501000.0 - (2326.0 * (x - 273.15)));
    double gap = (p - e);
    double dw = (0.621945 * (((p / (p - e0)) * (e - e0)) / gap));
    double der = ((0.621945 / gap) * ((p / gap) * de));
    return (P2){((x - temp) + (dw * (latent / c))), (1.0 + (((latent * der) - (2326.0 * dw)) / c))};
}

static double root(int64_t kind, double temp, double p, double e, double w) {
    double lo = 123.0;
    double hi = temp;
    P2 p_3 = residual(lo, kind, temp, p, e, w);
    double fl = p_3.x0;
    P2 p_4 = residual(hi, kind, temp, p, e, w);
    double fh = p_4.x0;
    if (fl == 0.0) {
        return lo;
    }
    if (fh == 0.0) {
        return hi;
    }
    assert(((fl < 0.0) && (fh > 0.0)));
    double x = (0.5 * (lo + hi));
    for (int64_t i = 0; i < 81; ++i) {
        P2 p_5 = residual(x, kind, temp, p, e, w);
        double f = p_5.x0;
        double df = p_5.x1;
        if (f == 0.0) {
            return x;
        }
        if (f < 0.0) {
            lo = x;
        } else {
            hi = x;
        }
        double mid = (lo + (0.5 * (hi - lo)));
        double y = (x - (f / df));
        if ((mid == lo) || (mid == hi) || (i == 80)) {
            P2 p_6 = residual(lo, kind, temp, p, e, w);
            fl = p_6.x0;
            P2 p_7 = residual(hi, kind, temp, p, e, w);
            fh = p_7.x0;
            return (((-fl) < fh) ? lo : hi);
        }
        x = (((lo < y) && (y < hi)) ? y : mid);
    }
    return x;
}

static double psychro_cell(int64_t i) {
    double temp = (268.0 + (0.067 * ((double)((i % 811)))));
    double p = (70000.0 + (137.0 * ((double)((i % 251)))));
    double rh = (0.15 + (0.001 * ((double)((i % 850)))));
    double es = press(temp);
    assert(((p > es) && (0.0 <= rh) && (rh <= 1.0)));
    double e = (rh * es);
    double w = ratio(p, e);
    double tw = root(2, temp, p, e, w);
    double tl = root(1, temp, p, e, 0.0);
    double pl = (p * pow((tl / temp), 3.497648493293851));
    double td = root(0, temp, p, e, 0.0);
    double bl = (56.0 + (1.0 / ((1.0 / (td - 56.0)) + (log((temp / td)) / 800.0))));
    double th = (temp * pow((100000.0 / (p - e)), 0.2854));
    double x = (((0.28 * w) * log((temp / bl))) + ((((3036.0 / bl) - 1.78) * w) * (1.0 + (0.448 * w))));
    return (((0.001 * es) + tw) + ((0.001 * pl) + (tl + (th * exp(x)))));
}

static double logdepth(double p, double q) {
    double x = ((p - q) / q);
    double z = (1.0 + x);
    if (z == 1.0) {
        return x;
    }
    return ((x < 0.5) ? (log(z) * (x / (z - 1.0))) : log((p / q)));
}

static double slope(double temp, double p) {
    double e = press(temp);
    assert(((0.0 < e) && (e < p)));
    double wt = (0.621945 * (e / p));
    double dt = ((p - e) / p);
    return ((((287.05 * temp) * dt) + (2500000.0 * wt)) / ((1004.0 * dt) + ((13541739244.03414 / (temp * temp)) * wt)));
}

static double rk4(double x, double p, double pm, double pe, double h) {
    double half = (0.5 * h);
    double k1 = slope(x, p);
    double k2 = slope((x + (half * k1)), pm);
    double k3 = slope((x + (half * k2)), pm);
    double k4 = slope((x + (h * k3)), pe);
    return (x + ((h / 6.0) * ((k1 + k4) + (2.0 * (k2 + k3)))));
}

static double advance(double temp, double p, double q, double h) {
    double h2 = (0.5 * h);
    double h4 = (0.25 * h);
    double e8 = exp((0.125 * h));
    double p1 = (p * e8);
    double p2 = (p1 * e8);
    double p3 = (p2 * e8);
    double p4 = (p3 * e8);
    double p5 = (p4 * e8);
    double p6 = (p5 * e8);
    double p7 = (p6 * e8);
    double v1 = rk4(temp, p, p4, q, h);
    double v2 = rk4(rk4(temp, p, p2, p4, h2), p4, p6, q, h2);
    double v3 = rk4(rk4(rk4(rk4(temp, p, p1, p2, h4), p2, p3, p4, h4), p4, p5, p6, h4), p6, p7, q, h4);
    double a = ((v2 - v1) / 15.0);
    double b = ((v3 - v2) / 15.0);
    return (v3 + (((47.0 * b) - a) / 31.0));
}

static double moist(double temp, double p, double q) {
    double d = logdepth(p, q);
    int64_t n = (1 + ((int64_t)((64.0 * d))));
    double h = ((-d) / ((double)(n)));
    for (int64_t i = 0; i < n; ++i) {
        double x = ((i == 0) ? p : (p * exp((((double)(i)) * h))));
        double y = (((i + 1) == n) ? q : (p * exp((((double)((i + 1))) * h))));
        temp = advance(temp, x, y, h);
    }
    return temp;
}

static double virtual_temp(double temp, double p, double e) {
    return (temp / (1.0 - (0.378055 * (e / p))));
}

static double split(double a, double b) {
    double aa = fabs(a);
    double bb = fabs(b);
    if (aa > bb) {
        return (1.0 / (1.0 + (bb / aa)));
    }
    double u = (aa / bb);
    return (u / (1.0 + u));
}

static P2 areas(double a, double b, double d) {
    double half = (143.525 * d);
    bool pa = (a > 0.0);
    bool pb = (b > 0.0);
    if (pa == pb) {
        double v = ((half * a) + (half * b));
        if (pa) {
            return (P2){v, 0.0};
        }
        return (P2){0.0, v};
    }
    double x = split(a, b);
    double lo = (half * (x * a));
    double hi = (half * ((1.0 - x) * b));
    if (pa) {
        return (P2){lo, hi};
    }
    return (P2){hi, lo};
}

static double sounding_cell(int64_t i) {
    double p0 = (100000.0 + (9.0 * ((double)((i % 71)))));
    double src = (302.0 + (0.012 * ((double)((i % 73)))));
    double p[40] = {0};
    double ts[40] = {0};
    double rh[40] = {0};
    double tv[40] = {0};
    double parcel[40] = {0};
    for (int64_t k = 0; k < 40; ++k) {
        p[k] = (p0 - (2300.0 * ((double)(k))));
        ts[k] = ((k < 3) ? (src + (0.3 * ((double)(k)))) : ((src - (2.78 * ((double)(k)))) + ((0.55 * ((double)(((k % 7) - 3)))) + ((k >= 35) ? 13.0 : 0.0))));
        rh[k] = ((k == 0) ? 1.0 : (0.4 + (0.05 * ((double)((k % 6))))));
        assert(((p[k] > press(ts[k])) && (0.0 <= rh[k]) && (rh[k] <= 1.0)));
    }
    parcel[0] = src;
    tv[0] = virtual_temp(src, p0, press(src));
    for (int64_t k = 1; k < 40; ++k) {
        parcel[k] = moist(parcel[(k - 1)], p[(k - 1)], p[k]);
        tv[k] = virtual_temp(parcel[k], p[k], press(parcel[k]));
    }
    double a = 0.0;
    double cape = 0.0;
    double cin = 0.0;
    double lfc = 0.0;
    double el = 0.0;
    for (int64_t k = 1; k < 40; ++k) {
        double b = (tv[k] - virtual_temp(ts[k], p[k], (rh[k] * press(ts[k]))));
        double d = logdepth(p[(k - 1)], p[k]);
        bool pa = (a > 0.0);
        bool pb = (b > 0.0);
        double cross = ((pa != pb) ? (p[(k - 1)] * exp(((-d) * split(a, b)))) : 0.0);
        P2 p_8 = areas(a, b, d);
        double pos = p_8.x0;
        double neg = p_8.x1;
        cape += pos;
        if (lfc == 0.0) {
            cin += (pa ? 0.0 : neg);
            if (pa || pb) {
                lfc = (pa ? p[(k - 1)] : cross);
            }
        }
        if (pb) {
            el = 0.0;
        } else {
            if (pa) {
                el = cross;
            }
        }
        a = b;
    }
    return ((lfc > 0.0) ? ((0.001 * (cape - cin)) + (0.0001 * (lfc + el))) : 0.0);
}

static double extinct(double y) {
    if (y < 0.01) {
        return (y * (1.0 + (y * ((-0.5) + (y * (0.16666666666666666 + (y * ((-1.0 / 24.0) + (y * (0.008333333333333333 + (y * ((-1.0 / 720.0) + (y / 5040)))))))))))));
    }
    return (1.0 - exp((-y)));
}

static P6 thin(double x, double y, double loss, double back, double up, double down) {
    double l = (x * loss);
    double b = (x * back);
    double a = (l + b);
    double k2 = (l * (a + b));
    double s = (1.0 + (k2 * (0.16666666666666666 + (k2 * (0.008333333333333333 + (k2 / 5040))))));
    double c1 = (0.5 + (k2 * (0.041666666666666664 + (k2 * (0.001388888888888889 + (k2 / 40320))))));
    double cm = (k2 * c1);
    double tr = (1.0 / (1.0 + (cm + (a * s))));
    double re = (tr * (b * s));
    double ab = (tr * (cm + (l * s)));
    double d = (y * down);
    double u = (y * up);
    double cx = d;
    double cy = (-u);
    double cb = (-y);
    double sd = cx;
    double su = cy;
    double integral = (0.5 * (d - u));
    for (int64_t n = 2; n < 11; ++n) {
        double ni = (1.0 / ((double)(n)));
        double nx = (ni * (((b * cy) - (a * cx)) + (d * cb)));
        double ny = (ni * (((a * cy) - (b * cx)) - (u * cb)));
        cb = (ni * ((-y) * cb));
        sd += nx;
        su += ny;
        integral += ((nx + ny) / ((double)((n + 1))));
        cx = nx;
        cy = ny;
    }
    double ur = ((-su) * tr);
    double path = ((ur * (s + ((a + b) * c1))) + integral);
    double ad = (((0.5 * loss) * extinct(y)) + (l * path));
    return (P6){re, tr, ab, ur, (sd + (re * (-su))), ad};
}

static P6 scaled(double x, double y, double loss, double back, double up, double down) {
    if ((x <= 0.015625) && (y <= 0.03125)) {
        return thin(x, y, loss, back, up, down);
    }
    P6 p_9 = scaled((0.5 * x), (0.5 * y), loss, back, up, down);
    double r = p_9.x0;
    double t = p_9.x1;
    double a = p_9.x2;
    double br = p_9.x3;
    double bd = p_9.x4;
    double ad = p_9.x5;
    double b = exp(((-0.5) * y));
    double s = (t + a);
    double v = ((t / s) / (1.0 + r));
    double t2 = (t * v);
    double rb = (br * b);
    double ad2 = ((ad * (1.0 + b)) + ((a / s) * (bd + rb)));
    return (P6){(r + (t2 * r)), t2, (a * (1.0 + (t / s))), (br + (v * ((r * bd) + rb))), ((b * bd) + (v * (bd + (r * rb)))), ad2};
}

static P7 response(double tau, double w, double g, double mu) {
    assert(((tau > 0.0) && (w > 0.0) && (w <= 1.0) && (g > 0.0) && (g < 1.0)));
    double df = ((1.0 - g) * (1.0 + g));
    double gt = (g / (1.0 + g));
    double ow = (w * df);
    double los = (1.0 - w);
    double s = (ow + los);
    double v = (ow / s);
    double l = (los / s);
    double b = ((0.75 * (v * (1.0 - gt))) - (0.25 * l));
    double f = (0.5 - (0.75 * (gt * mu)));
    double x = (tau * s);
    double y = (x / mu);
    P6 p_10 = scaled(x, y, (2.0 * l), ((b > 0.0) ? b : 0.0), (v * f), (v * (1.0 - f)));
    double rr = p_10.x0;
    double tt = p_10.x1;
    double aa = p_10.x2;
    double rd = p_10.x3;
    double td = p_10.x4;
    double ad = p_10.x5;
    return (P7){rr, tt, aa, rd, td, ad, exp((-y))};
}

static double radiation_cell(int64_t i, int64_t band) {
    double mu = (0.47 + (0.004 * ((double)((i % 19)))));
    double albedo = (0.08 + (0.02 * ((double)((i % 13)))));
    double rho[61] = {0};
    double lose[61] = {0};
    double beta[61] = {0};
    double tab[360] = {0};
    double up[61] = {0};
    double down[61] = {0};
    double beam[61] = {0};
    double absorp[60] = {0};
    rho[60] = albedo;
    lose[60] = (1.0 - albedo);
    beta[60] = albedo;
    for (int64_t j0 = 0; j0 < 60; ++j0) {
        int64_t j = (59 - j0);
        double x = (0.02 + (0.008 * ((double)((((j + i) + (3 * band)) % 40)))));
        double w = (0.72 + (0.045 * ((double)((j % 6)))));
        double g = (0.49 + (0.045 * ((double)(((j + band) % 7)))));
        P7 p_11 = response(x, w, g, mu);
        double rr = p_11.x0;
        double tt = p_11.x1;
        double aa = p_11.x2;
        double rd = p_11.x3;
        double td = p_11.x4;
        double ad = p_11.x5;
        double b = p_11.x6;
        double rb = rho[(j + 1)];
        double lb = lose[(j + 1)];
        double bb = beta[(j + 1)];
        double den = ((tt + aa) + (rr * lb));
        double v = (tt / den);
        rho[j] = (rr + ((tt * rb) * v));
        lose[j] = (aa + (v * (lb + (rb * aa))));
        beta[j] = (rd + (v * ((rb * td) + (bb * b))));
        int64_t k = (6 * j);
        tab[k] = rr;
        tab[(k + 1)] = tt;
        tab[(k + 2)] = aa;
        tab[(k + 3)] = td;
        tab[(k + 4)] = b;
        tab[(k + 5)] = ad;
    }
    beam[0] = 1.0;
    for (int64_t j = 0; j < 61; ++j) {
        up[j] = ((rho[j] * down[j]) + (beta[j] * beam[j]));
        if (j < 60) {
            int64_t k = (6 * j);
            beam[(j + 1)] = (beam[j] * tab[(k + 4)]);
            double bs = (beta[(j + 1)] * beam[(j + 1)]);
            double aa = tab[(k + 2)];
            double den = ((tab[(k + 1)] + aa) + (tab[k] * lose[(j + 1)]));
            double d = (((tab[(k + 1)] * down[j]) + ((tab[(k + 3)] * beam[j]) + (tab[k] * bs))) / den);
            double u = ((rho[(j + 1)] * d) + bs);
            absorp[j] = ((tab[(k + 5)] * beam[j]) + ((aa * down[j]) + (aa * u)));
            down[(j + 1)] = d;
        }
    }
    double total = 0.0;
    for (int64_t j = 0; j < 61; ++j) {
        double ab = ((j < 60) ? absorp[j] : 0.0);
        total += (up[j] + ((0.5 * (down[j] + beam[j])) + (2.0 * ab)));
    }
    return total;
}

static int64_t work(int64_t mode) {
    double total = 0.0;
    if (mode == 0) {
        for (int64_t i = 0; i < 25000; ++i) {
            total += psychro_cell(i);
        }
    } else {
        if (mode == 1) {
            for (int64_t i = 0; i < 2000; ++i) {
                total += sounding_cell(i);
            }
        } else {
            for (int64_t i = 0; i < 500; ++i) {
                for (int64_t band = 0; band < 3; ++band) {
                    total += radiation_cell(i, band);
                }
            }
        }
    }
    return ((int64_t)((0.5 + (1000.0 * total))));
}

static int64_t ns(void) {
    struct timespec ts;
    assert(clock_gettime(CLOCK_MONOTONIC, &ts) == 0);
    return (int64_t)ts.tv_sec * INT64_C(1000000000) + ts.tv_nsec;
}
int main(int argc, char **argv) {
    assert(argc == 2);
    int mode = strcmp(argv[1], "psychro") == 0 ? 0 : strcmp(argv[1], "sounding") == 0 ? 1 : 2;
    assert(mode != 2 || strcmp(argv[1], "radiation") == 0);
    int64_t warm = work(mode);
    int64_t start = ns();
    int64_t result = work(mode);
    int64_t elapsed = ns() - start;
    assert(warm == result);
    printf("%s %" PRId64 " %" PRId64 "\n", argv[1], elapsed, result);
    return 0;
}
