/* Binary64 reference kernels for the matched electrochemistry benchmark. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static int64_t tick(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (int64_t)t.tv_sec * 1000000000 + t.tv_nsec;
}

static int64_t quant(int64_t h, int64_t i, double x) {
    return ((h + ((1 + (i % 1021)) * ((int64_t) floor(((x * 100000.0) + 0.5))))) & 4294967295);
}

static int64_t checksum(int64_t h, const double * data, int64_t n) {
    for (int64_t i = 0; i < n; ++i) {
        h = quant(h, i, data[i]);
    }
    return h;
}

static double objective(const double * x, const double * freq, const double * obs, int64_t n, double * residual, double * jac) {
    // Five-coordinate analytic Randles Jacobian and modulus-weighted residuals.
    double rs = exp(x[0]);
    double rct = exp(x[1]);
    double q = exp(x[2]);
    double alpha = x[3];
    double aw = exp(x[4]);
    double ca = cos((1.5707963267948966 * alpha));
    double sa = sin((1.5707963267948966 * alpha));
    double cost = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        double w = (6.283185307179586 * freq[i]);
        double lw = log(w);
        double yp = (q * exp((alpha * lw)));
        double yr = (yp * ca);
        double yi = (yp * sa);
        double wr = ((0.7071067811865476 * aw) / sqrt(w));
        double wi = -(wr);
        double fr = (rct + wr);
        double fi = wi;
        double dr = (1.0 + ((yr * fr) - (yi * fi)));
        double di = ((yr * fi) + (yi * fr));
        double k = fmax(fabs(dr), fabs(di));
        double u = (dr / k);
        double v = (di / k);
        double ds = ((u * u) + (v * v));
        double ir = ((u / k) / ds);
        double ii = (-((v / k)) / ds);
        double zr = ((fr * ir) - (fi * ii));
        double zi = ((fr * ii) + (fi * ir));
        double ur = ((ir * ir) - (ii * ii));
        double ui = ((ir * ii) + (ii * ir));
        double qr = ((zr * zr) - (zi * zi));
        double qi = ((zr * zi) + (zi * zr));
        double cr = -(((qr * yr) - (qi * yi)));
        double ci = -(((qr * yi) + (qi * yr)));
        double ar = ((cr * lw) - (ci * 1.5707963267948966));
        double ai = ((cr * 1.5707963267948966) + (ci * lw));
        double er = ((ur * wr) - (ui * wi));
        double ei = ((ur * wi) + (ui * wr));
        int64_t j = (2 * i);
        double m = fmax(1e-100, fmax(fabs(obs[j]), fabs(obs[(j + 1)])));
        double orr = (obs[j] / m);
        double oii = (obs[(j + 1)] / m);
        double weight = ((1.0 / m) / fmax(1.0, sqrt(((orr * orr) + (oii * oii)))));
        double xr = (weight * ((rs + zr) - obs[j]));
        double xi = (weight * (zi - obs[(j + 1)]));
        residual[j] = xr;
        residual[(j + 1)] = xi;
        cost += ((xr * xr) + (xi * xi));
        int64_t off = (10 * i);
        jac[off] = (weight * rs);
        jac[(off + 1)] = (weight * (rct * ur));
        jac[(off + 2)] = (weight * cr);
        jac[(off + 3)] = (weight * ar);
        jac[(off + 4)] = (weight * er);
        jac[(off + 5)] = 0.0;
        jac[(off + 6)] = (weight * (rct * ui));
        jac[(off + 7)] = (weight * ci);
        jac[(off + 8)] = (weight * ai);
        jac[(off + 9)] = (weight * ei);
    }
    return cost;
}

static void gram(const double * jac, const double * residual, int64_t rows, double * a, double * g) {
    // Compute J'J and J'r using the same row order as the production solver.
    for (int64_t i = 0; i < 5; ++i) {
        double gs = 0.0;
        for (int64_t k = 0; k < rows; ++k) {
            gs += (jac[((5 * k) + i)] * residual[k]);
        }
        g[i] = gs;
        for (int64_t j = i; j < 5; ++j) {
            double s = 0.0;
            for (int64_t k = 0; k < rows; ++k) {
                s += (jac[((5 * k) + i)] * jac[((5 * k) + j)]);
            }
            a[((5 * i) + j)] = s;
            a[((5 * j) + i)] = s;
        }
    }
}

static bool damped_step(const double * a, const double * g, double mu, double * out) {
    // Solves the damped five-dimensional normal equations by Cholesky.
    double l[25]; memset(l, 0, sizeof(l));
    for (int64_t i = 0; i < 5; ++i) {
        for (int64_t j = 0; j < (i + 1); ++j) {
            double s = 0.0;
            for (int64_t k = 0; k < j; ++k) {
                s += (l[((5 * i) + k)] * l[((5 * j) + k)]);
            }
            double d = a[((5 * i) + j)];
            if (i == j) {
                d += (mu * ((d > 0.0) ? d : 1.0));
                if ((d <= s)) {
                    return false;
                }
                l[((5 * i) + j)] = sqrt((d - s));
            } else {
                l[((5 * i) + j)] = ((d - s) / l[((5 * j) + j)]);
            }
        }
    }
    for (int64_t i = 0; i < 5; ++i) {
        double s = 0.0;
        for (int64_t j = 0; j < i; ++j) {
            s += (l[((5 * i) + j)] * out[j]);
        }
        out[i] = ((-(g[i]) - s) / l[((5 * i) + i)]);
    }
    for (int64_t v = 0; v < 5; ++v) {
        int64_t i = (4 - v);
        double s = 0.0;
        for (int64_t j = (i + 1); j < 5; ++j) {
            s += (l[((5 * j) + i)] * out[j]);
        }
        out[i] = ((out[i] - s) / l[((5 * i) + i)]);
    }
    return true;
}

static void cnls(const double * freq, const double * data, int64_t n, double * p) {
    // LM with log-positive parameters, direct alpha, and a decrease-only damping schedule.
    p[0] = log(1.2);
    p[1] = log(3.0);
    p[2] = log(0.05);
    p[3] = 0.71;
    p[4] = log(0.8);
    double residual[(2 * n)]; memset(residual, 0, sizeof(residual));
    double jac[(10 * n)]; memset(jac, 0, sizeof(jac));
    double trial_residual[(2 * n)]; memset(trial_residual, 0, sizeof(trial_residual));
    double trial_jac[(10 * n)]; memset(trial_jac, 0, sizeof(trial_jac));
    double a[25]; memset(a, 0, sizeof(a));
    double g[5]; memset(g, 0, sizeof(g));
    double d[5]; memset(d, 0, sizeof(d));
    double y[5]; memset(y, 0, sizeof(y));
    double cost = objective(p, freq, data, n, residual, jac);
    double mu = 0.001;
    bool refresh = true;
    for (int64_t attempt = 0; attempt < 80; ++attempt) {
        if ((cost < 1e-30)) {
            break;
        }
        if (refresh) {
            gram(jac, residual, (2 * n), a, g);
            refresh = false;
        }
        if (!(damped_step(a, g, mu, d))) {
            mu *= 10.0;
            continue;
        }
        double step = 0.0;
        bool valid = true;
        for (int64_t j = 0; j < 5; ++j) {
            step = fmax(step, fabs(d[j]));
            y[j] = (p[j] + d[j]);
            if (j == 3) {
                valid = (valid && (y[j] > 0.0) && (y[j] < 1.0));
            } else {
                valid = (valid && (fabs(y[j]) < 75.0));
            }
        }
        if (!(valid)) {
            mu *= 10.0;
            continue;
        }
        double new_cost = objective(y, freq, data, n, trial_residual, trial_jac);
        if ((new_cost < cost)) {
            for (int64_t j = 0; j < 5; ++j) {
                p[j] = y[j];
            }
            if (((new_cost < 1e-30) || (step < 2e-14) || ((step < 1e-09) && ((cost - new_cost) <= (2e-14 * cost))))) {
                break;
            }
            for (int64_t j = 0; j < (2 * n); ++j) {
                residual[j] = trial_residual[j];
            }
            for (int64_t j = 0; j < (10 * n); ++j) {
                jac[j] = trial_jac[j];
            }
            cost = new_cost;
            mu = fmax(1e-15, (0.2 * mu));
            refresh = true;
        } else {
            if (((mu < 0.1) && (step < 2e-12))) {
                break;
            }
            mu *= 10.0;
        }
    }
    for (int64_t i = 0; i < 5; ++i) {
        if ((i != 3)) {
            p[i] = exp(p[i]);
        }
    }
}

static void eis_fixture(double * freq, double * data, int64_t n, int64_t count) {
    // Shared geometric frequency window and independent synthetic Randles spectra.
    for (int64_t i = 0; i < n; ++i) {
        freq[i] = exp((-(5.0) + (13.0 * (((double) i) / ((double) (n - 1))))));
    }
    for (int64_t rep = 0; rep < count; ++rep) {
        double rs = (0.8 + (0.002 * ((double) rep)));
        double rct = (4.1 + (0.01 * ((double) rep)));
        double q = (0.032 + (3e-05 * ((double) rep)));
        double alpha = (0.84 - (0.0002 * ((double) rep)));
        double aw = (0.6 + (0.003 * ((double) rep)));
        for (int64_t i = 0; i < n; ++i) {
            double w = (6.283185307179586 * freq[i]);
            double w0 = ((0.7071067811865476 * aw) / sqrt(w));
            double angle = (1.5707963267948966 * alpha);
            double yp = (q * exp((alpha * log(w))));
            double yr = (yp * cos(angle));
            double yi = (yp * sin(angle));
            double fr = (rct + w0);
            double fi = -(w0);
            double dr = (1.0 + ((yr * fr) - (yi * fi)));
            double di = ((yr * fi) + (yi * fr));
            double ds = ((dr * dr) + (di * di));
            int64_t j = (2 * ((rep * n) + i));
            data[j] = (rs + (((fr * dr) + (fi * di)) / ds));
            data[(j + 1)] = (((fi * dr) - (fr * di)) / ds);
        }
    }
}

static int64_t eis(int64_t count, int64_t n, const double * freq, const double * data) {
    int64_t h = 0;
    double p[5]; memset(p, 0, sizeof(p));
    double obs[(2 * n)]; memset(obs, 0, sizeof(obs));
    for (int64_t rep = 0; rep < count; ++rep) {
        for (int64_t i = 0; i < (2 * n); ++i) {
            obs[i] = data[(((rep * 2) * n) + i)];
        }
        cnls(freq, obs, n, p);
        h = checksum(h, p, 5);
    }
    return h;
}

static double volume(int64_t i) {
    double x = ((double) i);
    return (1.0 + (3.0 * (x * (x + 1.0))));
}

static void factor(double * a, double * impulse, int64_t n, double dt, double sign) {
    // Conservative volume weights and a precomputed Thomas factor/flux response.
    double rate = (1e-13 / (1e-05 * 1e-05));
    double x = ((double) n);
    double k = (1.5 * ((x * x) * (rate * dt)));
    double upper = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        double f = ((double) i);
        double norm = (k / volume(i));
        double l = (norm * (f * f));
        double r = (((i + 1) < n) ? (norm * ((f + 1.0) * (f + 1.0))) : 0.0);
        double d = (1.0 / (1.0 + ((l * (1.0 - upper)) + r)));
        upper = (r * d);
        a[(4 * i)] = l;
        a[((4 * i) + 1)] = r;
        a[((4 * i) + 2)] = d;
        a[((4 * i) + 3)] = upper;
    }
    double rhs = (((sign / 18000.0) * dt) * ((x * (x * x)) / volume((n - 1))));
    impulse[(n - 1)] = (rhs * a[((4 * (n - 1)) + 2)]);
    for (int64_t t = 0; t < (n - 1); ++t) {
        int64_t i = ((n - 2) - t);
        impulse[i] = (impulse[(i + 1)] * a[((4 * i) + 3)]);
    }
}

static double solve_shells(const double * a, const double * impulse, double * x, double * d, int64_t n, double current) {
    // Advances the zero-flux system, adds the affine flux response, and returns volume average.
    double prev = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        double y = x[i];
        double l = ((i > 0) ? x[(i - 1)] : y);
        double r = (((i + 1) < n) ? x[(i + 1)] : y);
        double b = (y + ((a[(4 * i)] * (l - y)) + (a[((4 * i) + 1)] * (r - y))));
        prev = (a[((4 * i) + 2)] * (b + (a[(4 * i)] * prev)));
        d[i] = prev;
    }
    prev = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        int64_t i = ((n - 1) - j);
        prev = (d[i] + (prev * a[((4 * i) + 3)]));
        d[i] = prev;
    }
    double s = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        double y = (d[i] + (current * impulse[i]));
        x[i] = y;
        s += (y * volume(i));
    }
    double f = ((double) n);
    return (s / (f * (f * f)));
}

static double moment(double h, double x, double y, double z, double d, double e) {
    return ((x + (h * ((-(2.0) * y) + (h * z)))) / (1.0 + (h * ((-(2.0) * d) + (h * e)))));
}

static int64_t spm(int64_t cells, int64_t n, int64_t steps) {
    int64_t h = 0;
    double hs = (1.0 / ((double) n));
    double m1 = moment(hs, 0.5, 0.3333333333333333, 0.25, 0.5, 0.3333333333333333);
    double m2 = moment(hs, 1.5, 2.3333333333333335, 3.75, 1.5, 2.3333333333333335);
    double n1 = moment(hs, 0.3333333333333333, 0.25, 0.2, 0.5, 0.3333333333333333);
    double n2 = moment(hs, 2.3333333333333335, 3.75, 6.2, 1.5, 2.3333333333333335);
    double sb = (n1 / (n2 - n1));
    double sa = (hs * (m1 - (sb * (m2 - m1))));
    double grad = ((1.0 / 18000.0) / (3.0 * (1e-13 / (1e-05 * 1e-05))));
    double dt = 3.6;
    for (int64_t rep = 0; rep < cells; ++rep) {
        double i = (1.0 + (0.02 * ((double) rep)));
        double ap[(4 * n)]; memset(ap, 0, sizeof(ap));
        double an[(4 * n)]; memset(an, 0, sizeof(an));
        double bp[n]; memset(bp, 0, sizeof(bp));
        double bn[n]; memset(bn, 0, sizeof(bn));
        double p[n]; memset(p, 0, sizeof(p));
        double q[n]; memset(q, 0, sizeof(q));
        double dp[n]; memset(dp, 0, sizeof(dp));
        double dn[n]; memset(dn, 0, sizeof(dn));
        double trace[(9 * steps)]; memset(trace, 0, sizeof(trace));
        factor(ap, bp, n, dt, 1.0);
        factor(an, bn, n, dt, -(1.0));
        for (int64_t j = 0; j < n; ++j) {
            p[j] = 0.2;
            q[j] = 0.8;
        }
        double temp = 298.15;
        for (int64_t j = 0; j < steps; ++j) {
            double mp = solve_shells(ap, bp, p, dp, n, i);
            double mn = solve_shells(an, bn, q, dn, n, i);
            double sp = (p[(n - 1)] + ((sb * (p[(n - 1)] - p[(n - 2)])) + (sa * (i * grad))));
            double sn = (q[(n - 1)] + ((sb * (q[(n - 1)] - q[(n - 2)])) + (sa * (i * -(grad)))));
            double yn = (1.0 - sn);
            double up = (4.35 - (sp * (0.6 + (sp * 0.35))));
            double un = (0.06 + (yn * (0.1 + (0.2 * yn))));
            double ocv = (up - un);
            double ip = (8.0 * (2.0 * sqrt((sp * (1.0 - sp)))));
            double inn = (8.0 * (2.0 * sqrt((sn * (1.0 - sn)))));
            double vt = (8.617333262145179e-05 * temp);
            double vp = (vt * (2.0 * asinh((0.5 * (i / ip)))));
            double vn = (vt * (2.0 * asinh((0.5 * (i / inn)))));
            double volt = (ocv - ((vp + vn) + (i * 0.025)));
            double k = (dt * (1.0 / 170.0));
            double b = (0.5 * (k * 0.25));
            temp += (((k * (i * (ocv - volt))) - ((2.0 * b) * (temp - 298.15))) / (1.0 + b));
            int64_t off = (9 * j);
            trace[off] = (((double) (j + 1)) * dt);
            trace[(off + 1)] = i;
            trace[(off + 2)] = volt;
            trace[(off + 3)] = ocv;
            trace[(off + 4)] = temp;
            trace[(off + 5)] = sp;
            trace[(off + 6)] = sn;
            trace[(off + 7)] = mp;
            trace[(off + 8)] = mn;
        }
        h = checksum(h, trace, (9 * steps));
    }
    return h;
}

static double mesh(int64_t i, int64_t n, double end) {
    double x = (((double) i) / ((double) n));
    return (end * (x * (0.075 + (0.925 * x))));
}

static int64_t cv(int64_t count, int64_t n, int64_t half) {
    int64_t h = 0;
    double span = 48.0;
    double vt = (8.617333262145179e-05 * 298.15);
    double dt = ((2.0 * span) / ((double) half));
    double end = (18.0 * sqrt(span));
    double hh = mesh(1, n, end);
    double xx = mesh(2, n, end);
    double d0 = (xx / (hh * (xx - hh)));
    double d1 = (hh / (xx * (xx - hh)));
    double far = (1.0 / (1.0 + exp(span)));
    for (int64_t rep = 0; rep < count; ++rep) {
        double scan = (0.025 + (0.01 * ((double) rep)));
        double amp = (96485.33212331001 * (0.0001 * (10.0 * (sqrt(1e-09) * sqrt((scan / vt))))));
        double a[(4 * n)]; memset(a, 0, sizeof(a));
        double old[(n + 1)]; memset(old, 0, sizeof(old));
        double w[(n + 1)]; memset(w, 0, sizeof(w));
        double trace[((4 * half) + 2)]; memset(trace, 0, sizeof(trace));
        double prev = 0.0;
        for (int64_t i = 1; i < n; ++i) {
            double x = mesh(i, n, end);
            double h0 = (x - mesh((i - 1), n, end));
            double h1 = (mesh((i + 1), n, end) - x);
            double l = (dt / (h0 * (h0 + h1)));
            double r = (dt / (h1 * (h0 + h1)));
            double d = (1.0 / (1.0 + ((l * (1.0 - prev)) + r)));
            prev = (r * d);
            a[(4 * i)] = l;
            a[((4 * i) + 1)] = r;
            a[((4 * i) + 2)] = d;
            a[((4 * i) + 3)] = prev;
        }
        for (int64_t j = 0; j < (n + 1); ++j) {
            old[j] = far;
        }
        trace[0] = (-(span) * vt);
        for (int64_t j = 1; j < ((2 * half) + 1); ++j) {
            int64_t p = ((j <= half) ? j : ((2 * half) - j));
            double e = (span * ((((double) (2 * p)) / ((double) half)) - 1.0));
            double s = (1.0 / (1.0 + exp(-(e))));
            prev = s;
            for (int64_t i = 1; i < n; ++i) {
                double x = old[i];
                double b = (x + ((a[(4 * i)] * (old[(i - 1)] - x)) + (a[((4 * i) + 1)] * (old[(i + 1)] - x))));
                prev = (a[((4 * i) + 2)] * (b + (a[(4 * i)] * prev)));
                w[i] = prev;
            }
            w[(n - 1)] += (far * a[((4 * (n - 1)) + 3)]);
            prev = 0.0;
            for (int64_t t = 0; t < (n - 1); ++t) {
                int64_t i = ((n - 1) - t);
                prev = (w[i] + (prev * a[((4 * i) + 3)]));
                old[i] = prev;
            }
            old[0] = s;
            trace[(2 * j)] = (e * vt);
            trace[((2 * j) + 1)] = ((((s - old[1]) * d0) - ((s - old[2]) * d1)) * amp);
        }
        h = checksum(h, trace, ((4 * half) + 2));
    }
    return h;
}

int main(void) {
    double freq[60], data[100 * 120];
    eis_fixture(freq, data, 60, 100);
    const int64_t warm_a = eis(100, 60, freq, data);
    const int64_t warm_b = spm(20, 40, 1000);
    const int64_t warm_c = cv(10, 128, 400);
    const int64_t start = tick();
    const int64_t a = eis(100, 60, freq, data);
    const int64_t middle = tick();
    const int64_t b = spm(20, 40, 1000);
    const int64_t last = tick();
    const int64_t c = cv(10, 128, 400);
    const int64_t end = tick();
    if (warm_a != a || warm_b != b || warm_c != c) return 1;
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",
           middle - start, last - middle, end - last, a, b, c);
    return 0;
}
