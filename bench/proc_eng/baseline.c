/* Scalar reference. Keep numerical kernels in sync with baseline.py. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static int64_t reference(double x, int64_t h) {
    return (((h * 127) + (int64_t)((x * 100000.0) + 0.5)) % 2147483647);
}

static double kval(int a, double temp, const double * prop) {
    return exp(((2.302585092994046 * prop[a]) - ((2.302585092994046 * prop[(a + 1)]) / (temp + prop[(a + 2)]))));
}

static double bubble(const double * x, int row, double temp, const double * prop) {
    double lo = 320.0;
    double hi = (1600.0 / 4.2);
    for (int it = 0; it < 65; ++it) {
        double val = 0.0;
        double deriv = 0.0;
        for (int i = 0; i < 5; ++i) {
            int a = (i * 5);
            double den = (temp + prop[(a + 2)]);
            double y = (x[(row + i)] * kval(a, temp, prop));
            val = (val + y);
            deriv = (deriv + (y * (((2.302585092994046 * prop[(a + 1)]) / den) / den)));
        }
        double f = (val - 1.0);
        if (((fabs(f) < 4e-16) || (lo == hi) || (it == 64))) {
            return temp;
        }
        if ((f < 0.0)) {
            lo = temp;
        }
        if ((f > 0.0)) {
            hi = temp;
        }
        double z = (temp - (f / deriv));
        if (!((z > lo) && (z < hi))) {
            z = (lo + (0.5 * (hi - lo)));
        }
        if (z == temp) {
            return temp;
        }
        temp = z;
    }
    return temp;
}

static int64_t certified(const double * x, const double * y, const double * ls, const double * vs, const double * feed) {
    double err = 0.0;
    for (int j = 0; j < 20; ++j) {
        double sx = 0.0;
        double sy = 0.0;
        for (int i = 0; i < 5; ++i) {
            int n = ((j * 5) + i);
            double inflow = 0.0;
            double outflow = (vs[1] * x[n]);
            double vf = 0.0;
            double vfout = 0.0;
            double f = 0.0;
            if ((j < 19)) {
                vf = (vs[(j + 1)] * y[(n + 5)]);
            }
            if ((j > 0)) {
                inflow = (ls[(j - 1)] * x[(n - 5)]);
                outflow = (ls[j] * x[n]);
                vfout = (vs[j] * y[n]);
            }
            if (j == 9) {
                f = feed[i];
            }
            err = fmax(err, fabs(((inflow - outflow) + ((vf - vfout) + f))));
            sx = (sx + x[n]);
            sy = (sy + y[n]);
        }
        if (!((fabs((sx - 1.0)) < 5e-14) && (fabs((sy - 1.0)) < 5e-14))) {
            return 0;
        }
    }
    for (int i = 0; i < 5; ++i) {
        err = fmax(err, fabs(((feed[i] - (0.43 * x[i])) - ((1.0 - 0.43) * x[(95 + i)]))));
    }
    if ((err < 8e-14)) {
        return 1;
    }
    return 0;
}

static int64_t column(int index, int64_t h, const double * prop) {
    double feed[5] = {0};
    double dz = ((double)(index % 17) / 1000.0);
    feed[0] = (0.23 + dz);
    feed[1] = (0.18 - dz);
    feed[2] = 0.31;
    feed[3] = 0.19;
    feed[4] = 0.09;
    double xd = 0.43;
    double rr = (2.4 + ((double)(index % 23) / 40.0));
    double x[100] = {0};
    double k[100] = {0};
    double y[100] = {0};
    double nx[100] = {0};
    double ts[20];
    for (int lane = 0; lane < 20; ++lane) ts[lane] = (320.0 + (0.5 * ((1600.0 / 4.2) - 320.0)));
    double hl[20] = {0};
    double hv[20] = {0};
    double ls[20] = {0};
    double vs[20] = {0};
    double cs[20] = {0};
    double ds[20] = {0};
    for (int i = 0; i < 100; ++i) {
        x[i] = feed[(i % 5)];
    }
    for (int it = 0; it < 4096; ++it) {
        for (int j = 0; j < 20; ++j) {
            int row = (j * 5);
            ts[j] = bubble(x, row, ts[j], prop);
            hl[j] = 0.0;
            hv[j] = 0.0;
            for (int i = 0; i < 5; ++i) {
                int n = (row + i);
                int a = (i * 5);
                k[n] = kval(a, ts[j], prop);
                y[n] = (x[n] * k[n]);
                double s = (prop[(a + 3)] * (ts[j] - 298.15));
                hl[j] = (hl[j] + (x[n] * s));
                hv[j] = (hv[j] + (y[n] * (s + prop[(a + 4)])));
            }
        }
        ls[0] = (xd * rr);
        vs[1] = (ls[0] + xd);
        for (int j = 1; j < 19; ++j) {
            double f = 0.0;
            double hf = 0.0;
            if ((j >= 9)) {
                f = 1.0;
            }
            if (j == 9) {
                hf = 0.095;
            }
            double off = (f - xd);
            vs[(j + 1)] = ((((vs[j] * hv[j]) - (ls[(j - 1)] * hl[(j - 1)])) + ((off * hl[j]) - hf)) / (hv[(j + 1)] - hl[j]));
            ls[j] = (vs[(j + 1)] + off);
        }
        ls[19] = (1.0 - xd);
        for (int i = 0; i < 5; ++i) {
            cs[0] = -k[(5 + i)];
            ds[0] = 0.0;
            for (int j = 1; j < 20; ++j) {
                int n = ((j * 5) + i);
                double low = -ls[(j - 1)];
                double up = 0.0;
                double source = 0.0;
                if ((j < 19)) {
                    up = -(vs[(j + 1)] * k[(n + 5)]);
                }
                if (j == 9) {
                    source = feed[i];
                }
                double den = ((ls[j] + (vs[j] * k[n])) - (low * cs[(j - 1)]));
                cs[j] = (up / den);
                ds[j] = ((source - (low * ds[(j - 1)])) / den);
            }
            double nxt = 0.0;
            for (int j = 19; j > -1; --j) {
                nxt = (ds[j] - (cs[j] * nxt));
                nx[((j * 5) + i)] = nxt;
            }
        }
        double defect = 0.0;
        for (int j = 0; j < 20; ++j) {
            double total = 0.0;
            int row = (j * 5);
            for (int i = 0; i < 5; ++i) {
                total = (total + nx[(row + i)]);
            }
            defect = fmax(defect, fabs((total - 1.0)));
            for (int i = 0; i < 5; ++i) {
                int n = (row + i);
                nx[n] = (nx[n] / total);
            }
        }
        if (((defect < 2e-14) && (certified(x, y, ls, vs, feed) != 0))) {
            for (int i = 0; i < 100; ++i) {
                h = reference(x[i], h);
                h = reference(y[i], h);
            }
            for (int j = 0; j < 20; ++j) {
                h = reference((ts[j] / 1000.0), h);
                h = reference(ls[j], h);
                h = reference(vs[j], h);
            }
            h = reference((vs[1] * (hv[1] - hl[0])), h);
            h = reference((((ls[19] * hl[19]) - (ls[18] * hl[18])) + (vs[19] * hv[19])), h);
            return h;
        }
        for (int i = 0; i < 100; ++i) {
            x[i] = nx[i];
        }
    }
    return -1;
}

static double ergun(double eps, double dp, double rho, double mu, double u, double length) {
    double solid = (1.0 - eps);
    double geom = ((solid / dp) / (eps * (eps * eps)));
    double a = (((150.0 * mu) / dp) * (solid * geom));
    double b = ((1.75 * rho) * geom);
    return (length * (u * (a + (b * u))));
}

static void rates(int order, double t0, double rise, double cool, double logda, double drop, double x, double u, double p2, double * d, int off) {
    double temp = ((t0 + (rise * x)) + u);
    double tr = (temp / t0);
    double c = ((1.0 - x) * (sqrt(p2) / tr));
    if (order == 2) {
        c = (c * c);
    }
    d[off] = (exp((logda - (620.0 / temp))) * c);
    d[(off + 1)] = (cool * (295.0 - temp));
    d[(off + 2)] = (drop * tr);
}

static int64_t reactor(int i, int64_t h) {
    double t0 = (310.0 + (double)(i % 7));
    double rise = (120.0 + (double)(i % 31));
    double a = (2.0 + ((double)(i % 23) * 0.07));
    double tau = (1.2 + ((double)(i % 13) * 0.04));
    double u0 = (0.12 + ((double)(i % 17) * 0.004));
    int order = ((i % 2) + 1);
    double cool = (tau * 0.08);
    double logda = (log(tau) + log(a));
    double drop = (-2.0 * (3.0 * (ergun(0.4, 0.004, 3.0, 1.8e-05, u0, 1.0) / 480000.0)));
    double x = 0.0;
    double u = 0.0;
    double p = 1.0;
    double dt = (1.0 / 500.0);
    double hh = (dt * 0.5);
    double dd = (dt / 6.0);
    double d[12] = {0};
    for (int it = 0; it < 500; ++it) {
        rates(order, t0, rise, cool, logda, drop, x, u, p, d, 0);
        rates(order, t0, rise, cool, logda, drop, (x + (hh * d[0])), (u + (hh * d[1])), (p + (hh * d[2])), d, 3);
        rates(order, t0, rise, cool, logda, drop, (x + (hh * d[3])), (u + (hh * d[4])), (p + (hh * d[5])), d, 6);
        rates(order, t0, rise, cool, logda, drop, (x + (dt * d[6])), (u + (dt * d[7])), (p + (dt * d[8])), d, 9);
        x = (x + (dd * ((d[0] + d[9]) + (2.0 * (d[3] + d[6])))));
        u = (u + (dd * ((d[1] + d[10]) + (2.0 * (d[4] + d[7])))));
        p = (p + (dd * ((d[2] + d[11]) + (2.0 * (d[5] + d[8])))));
    }
    return reference(sqrt(p), reference((((t0 + (rise * x)) + u) / 1000.0), reference(x, h)));
}

static double decay(double x) {
    if ((x < 0.0001)) {
        return (x * (1.0 + (x * (-0.5 + (x * (0.16666666666666666 + (x * -0.041666666666666664)))))));
    }
    return (1.0 - exp(-x));
}

static int64_t packed(int i, int64_t h) {
    double eps = (0.36 + ((double)(i % 61) * 0.001));
    double dp = (0.002 + ((double)(i % 79) * 5e-05));
    double rho = (1.1 + ((double)(i % 41) * 0.025));
    double mu = (1.8e-05 + ((double)(i % 23) * 5e-08));
    double u = (0.05 + ((double)(i % 97) * 0.002));
    double loss = ergun(eps, dp, rho, mu, u, 2.5);
    double ar = ((((((9.81 * dp) * dp) * dp) * rho) * (2400.0 - rho)) / (mu * mu));
    double w = (0.0408 * ar);
    double re = (w / (33.7 + sqrt((1135.69 + w))));
    double a = (0.6 + ((double)(i % 81) * 0.01));
    double n = (double)(2 + (i % 17));
    double frac = (n / (n + 1.0));
    if ((a != 1.0)) {
        double lh = fabs(log1p((a - 1.0)));
        frac = (decay((n * lh)) / decay(((n + 1.0) * lh)));
        if ((a < 1.0)) {
            frac = (frac * a);
        }
    }
    return reference(frac, reference((re / 100.0), reference((loss / 10000.0), h)));
}

static int64_t now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (int64_t)ts.tv_sec * INT64_C(1000000000) + ts.tv_nsec;
}

int main(int argc, char **argv) {
    const double prop[] = {5.0, 1600.0, 0.0, 0.002, 1.0, 4.8, 1600.0, 0.0, 0.0021, 1.05, 4.6, 1600.0, 0.0, 0.0022, 1.1, 4.4, 1600.0, 0.0, 0.0023, 1.15, 4.2, 1600.0, 0.0, 0.0024, 1.2};
    if (argc != 2) return 2;
    const char *work = argv[1];
    int64_t h = 1;
    int64_t begin = now();
    if (!strcmp(work, "mesh")) {
        for (int i = 0; i < 100; ++i) {
            h = column(i, h, prop);
            if (h < 0) return 3;
        }
    } else if (!strcmp(work, "pbr")) {
        for (int i = 0; i < 100; ++i) h = reactor(i, h);
    } else if (!strcmp(work, "packed")) {
        for (int i = 0; i < 50000; ++i) h = packed(i, h);
    } else return 2;
    printf("%s %" PRId64 " %" PRId64 "\n", work, now() - begin, h);
    return 0;
}
