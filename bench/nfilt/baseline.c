/* Scalar packed baseline: Householder SR-UKF/URTS, bootstrap PF and Joseph EKF IMM. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void require(int ok) { if (!ok) abort(); }
static uint64_t advance_rng(uint64_t z) { return z + UINT64_C(0x9e3779b97f4a7c15); }
static double uniform(uint64_t z) {
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return (double)((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
}

static void copy_span(const double *a, int i, double *b, int j, int n) {
    for (int k = 0; k < n; k++) {
        b[(j + k)] = a[(i + k)];
    }
}

static void mm(const double *a, const double *b, double *out, int m, int n, int p, int transpose) {
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < p; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) {
                int index = ((k * p) + j);
                if (transpose == 1) {
                    index = ((j * n) + k);
                }
                s += (a[((i * n) + k)] * b[index]);
            }
            out[((i * p) + j)] = s;
        }
    }
}

static void ident(double *out, int n, double variance) {
    for (int i = 0; i < n; i++) {
        out[(i * (n + 1))] = variance;
    }
}

static void sym(double *a, int n) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) {
            double v = ((0.5 * a[((i * n) + j)]) + (0.5 * a[((j * n) + i)]));
            a[((i * n) + j)] = v;
            a[((j * n) + i)] = v;
        }
    }
}

static void chol(const double *a, double *l, int n) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < (i + 1); j++) {
            double v = a[((i * n) + j)];
            for (int k = 0; k < j; k++) {
                v -= (l[((i * n) + k)] * l[((j * n) + k)]);
            }
            if (i == j) {
                require(v > 0.0);
                l[((i * n) + j)] = sqrt(v);
            } else {
                l[((i * n) + j)] = (v / l[((j * n) + j)]);
            }
        }
    }
}

static void solve(const double *b, const double *l, double *x, int rows, int n) {
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < n; j++) {
            double v = b[((i * n) + j)];
            for (int k = 0; k < j; k++) {
                v -= (l[((j * n) + k)] * x[((i * n) + k)]);
            }
            x[((i * n) + j)] = (v / l[((j * n) + j)]);
        }
        for (int z = 0; z < n; z++) {
            int j = ((n - 1) - z);
            double v = x[((i * n) + j)];
            for (int k = (j + 1); k < n; k++) {
                v -= (l[((k * n) + j)] * x[((i * n) + k)]);
            }
            x[((i * n) + j)] = (v / l[((j * n) + j)]);
        }
    }
}

static double likelihood(const double *d, const double *l, int n) {
    double u[n]; memset(u, 0, sizeof u);
    double ds = 0.0;
    double s = 0.0;
    for (int i = 0; i < n; i++) {
        double v = d[i];
        for (int j = 0; j < i; j++) {
            v -= (l[((i * n) + j)] * u[j]);
        }
        u[i] = (v / l[((i * n) + i)]);
        ds += (u[i] * u[i]);
        s += log(l[((i * n) + i)]);
    }
    return ((-0.5) * ((((double)n) * 1.8378770664093453) + ((2.0 * s) + ds)));
}

static double noise(int t, int j) {
    return (((double)(((73 * t) + (j * 31)) % 91)) - 45.0);
}

static double wrap(double x) {
    if (x >= 3.141592653589793) {
        return (x - 6.283185307179586);
    }
    if (x < (-3.141592653589793)) {
        return (x + 6.283185307179586);
    }
    return x;
}

static void radar_f(const double *x, double *y) {
    y[0] = (((0.997 * x[0]) + (0.1 * x[3])) + 0.12);
    y[1] = (((0.997 * x[1]) + (0.1 * x[4])) + 0.04);
    y[2] = (((0.997 * x[2]) + (0.1 * x[5])) + 0.025);
    for (int i = 3; i < 6; i++) {
        y[i] = (0.96 * x[i]);
    }
}

static void radar_h(const double *x, double *y) {
    double xy = ((x[0] * x[0]) + (x[1] * x[1]));
    y[0] = sqrt((xy + (x[2] * x[2])));
    y[1] = atan2(x[1], x[0]);
    y[2] = atan2(x[2], sqrt(xy));
}

static void radar_fixture(double *ys) {
    double x[] = {30.0, 11.0, 7.0, 0.28, (-0.12), 0.06};
    double tmp[6]; memset(tmp, 0, sizeof tmp);
    double obs[3]; memset(obs, 0, sizeof obs);
    for (int t = 0; t < 2000; t++) {
        radar_f(x, tmp);
        copy_span(tmp, 0, x, 0, 6);
        radar_h(x, obs);
        ys[(3 * t)] = (obs[0] + (0.001 * noise(t, 0)));
        ys[((3 * t) + 1)] = (obs[1] + (6e-05 * noise(t, 1)));
        ys[((3 * t) + 2)] = (obs[2] + (6e-05 * noise(t, 2)));
    }
}

static void rank(double *l, double *x, int n, double sign) {
    for (int j = 0; j < n; j++) {
        double a = x[j];
        if (a != 0.0) {
            double d = l[((j * n) + j)];
            double q = hypot(d, a);
            if (sign < 0.0) {
                double mag = fabs(a);
                require(mag < d);
                q = (sqrt((d - mag)) * (sqrt(d) * sqrt((1.0 + (mag / d)))));
            }
            double c = (d / q);
            double s = (a / q);
            l[((j * n) + j)] = q;
            for (int i = (j + 1); i < n; i++) {
                double e = l[((i * n) + j)];
                l[((i * n) + j)] = ((c * e) + ((sign * s) * x[i]));
                x[i] = ((c * x[i]) - (s * e));
            }
        }
    }
}

static void qr(const double *d, const double *rn, double *l, int n, int p, double w, double w0) {
    int rows = (p + (2 * n));
    double a[(rows * p)]; memset(a, 0, sizeof a);
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++) {
            a[((i * p) + j)] = rn[((j * p) + i)];
        }
    }
    double wt = sqrt(w);
    for (int i = 0; i < ((2 * n) * p); i++) {
        a[((p * p) + i)] = (wt * d[(p + i)]);
    }
    double v[rows]; memset(v, 0, sizeof v);
    for (int j = 0; j < p; j++) {
        double h = 0.0;
        for (int i = j; i < rows; i++) {
            h = hypot(h, a[((i * p) + j)]);
        }
        double s = 1.0;
        double u = a[((j * p) + j)];
        if (u < 0.0) {
            s = (-1.0);
        }
        for (int i = j; i < rows; i++) {
            v[i] = (a[((i * p) + j)] / h);
        }
        v[j] += s;
        double tau = (1.0 / (1.0 + (fabs(u) / h)));
        for (int k = (j + 1); k < p; k++) {
            double dot = 0.0;
            for (int i = j; i < rows; i++) {
                dot += (a[((i * p) + k)] * v[i]);
            }
            for (int i = j; i < rows; i++) {
                a[((i * p) + k)] -= ((tau * dot) * v[i]);
            }
        }
        a[((j * p) + j)] = ((-s) * h);
    }
    double cv[p]; memset(cv, 0, sizeof cv);
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < (i + 1); j++) {
            double sign = 1.0;
            if (a[((j * p) + j)] < 0.0) {
                sign = (-1.0);
            }
            l[((i * p) + j)] = (sign * a[((j * p) + i)]);
        }
        cv[i] = (sqrt(fabs(w0)) * d[i]);
    }
    double sign0 = 1.0;
    if (w0 < 0.0) {
        sign0 = (-1.0);
    }
    rank(l, cv, p, sign0);
}

static double udiff(double a, double b, int mode, int j) {
    double d = (a - b);
    if (mode == 1 && j > 0) {
        return wrap(d);
    }
    return d;
}

static void transform(int mode, const double *x, const double *l, const double *rn, double *mean, double *root, double *cross, int n, int p) {
    double scale = (0.25 * ((double)n));
    double gamma = sqrt(scale);
    double w = (0.5 / scale);
    double w0 = (-0.25);
    double a[(((2 * n) + 1) * n)]; memset(a, 0, sizeof a);
    double b[(((2 * n) + 1) * p)]; memset(b, 0, sizeof b);
    double cur[n]; memset(cur, 0, sizeof cur);
    double cy[p]; memset(cy, 0, sizeof cy);
    for (int i = 0; i < ((2 * n) + 1); i++) {
        if (i == 0) {
            copy_span(x, 0, cur, 0, n);
        } else {
            double sign = gamma;
            if ((i % 2) == 0) {
                sign = (-gamma);
            }
            for (int j = 0; j < n; j++) {
                cur[j] = (x[j] + (sign * l[((j * n) + ((i - 1) / 2))]));
            }
        }
        if (mode == 0) {
            radar_f(cur, cy);
        } else {
            radar_h(cur, cy);
        }
        for (int j = 0; j < n; j++) {
            a[((i * n) + j)] = (cur[j] - x[j]);
        }
        copy_span(cy, 0, b, (i * p), p);
    }
    for (int j = 0; j < p; j++) {
        double z = 0.0;
        for (int k = 0; k < n; k++) {
            int i = (1 + (2 * k));
            z += (udiff(b[((i * p) + j)], b[j], mode, j) + udiff(b[(((i + 1) * p) + j)], b[j], mode, j));
        }
        mean[j] = (b[j] + (w * z));
    }
    for (int i = 0; i < ((2 * n) + 1); i++) {
        for (int j = 0; j < p; j++) {
            b[((i * p) + j)] = udiff(b[((i * p) + j)], mean[j], mode, j);
        }
    }
    qr(b, rn, root, n, p, w, w0);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < p; j++) {
            double s = 0.0;
            for (int k = 1; k < ((2 * n) + 1); k++) {
                s += (a[((k * n) + i)] * b[((k * p) + j)]);
            }
            cross[((i * p) + j)] = ((w * s) + (w0 * (a[i] * b[j])));
        }
    }
}

static void radar_work(const double *ys, double *out) {
    double x[] = {30.25, 11.0, 7.0, 0.28, (-0.12), 0.06};
    double l[36]; memset(l, 0, sizeof l);
    ident(l, 6, sqrt(0.2));
    double q[36]; memset(q, 0, sizeof q);
    double r[9]; memset(r, 0, sizeof r);
    ident(q, 6, 0.02);
    r[0] = 0.125;
    r[4] = 0.005;
    r[8] = 0.005;
    double tx[(2000 * 6)]; memset(tx, 0, sizeof tx);
    double tl[(2000 * 36)]; memset(tl, 0, sizeof tl);
    double tp[(2000 * 6)]; memset(tp, 0, sizeof tp);
    double tr[(2000 * 36)]; memset(tr, 0, sizeof tr);
    double tc[(2000 * 36)]; memset(tc, 0, sizeof tc);
    double ll = 0.0;
    double c = 0.0;
    for (int t = 0; t < 2000; t++) {
        double xp[6]; memset(xp, 0, sizeof xp);
        double lp[36]; memset(lp, 0, sizeof lp);
        double cp[36]; memset(cp, 0, sizeof cp);
        double y[3]; memset(y, 0, sizeof y);
        double sy[9]; memset(sy, 0, sizeof sy);
        double cross[18]; memset(cross, 0, sizeof cross);
        double d[3]; memset(d, 0, sizeof d);
        double gain[18]; memset(gain, 0, sizeof gain);
        double u[18]; memset(u, 0, sizeof u);
        double col[6]; memset(col, 0, sizeof col);
        double shift[6]; memset(shift, 0, sizeof shift);
        transform(0, x, l, q, xp, lp, cp, 6, 6);
        transform(1, xp, lp, r, y, sy, cross, 6, 3);
        for (int j = 0; j < 3; j++) {
            d[j] = udiff(ys[((3 * t) + j)], y[j], 1, j);
        }
        solve(cross, sy, gain, 6, 3);
        mm(gain, d, shift, 6, 3, 1, 0);
        mm(gain, sy, u, 6, 3, 3, 0);
        for (int i = 0; i < 6; i++) {
            x[i] = (xp[i] + shift[i]);
        }
        copy_span(lp, 0, l, 0, 36);
        for (int j = 0; j < 3; j++) {
            for (int i = 0; i < 6; i++) {
                col[i] = u[((i * 3) + j)];
            }
            rank(l, col, 6, (-1.0));
        }
        copy_span(xp, 0, tp, (6 * t), 6);
        copy_span(lp, 0, tr, (36 * t), 36);
        copy_span(cp, 0, tc, (36 * t), 36);
        copy_span(x, 0, tx, (6 * t), 6);
        copy_span(l, 0, tl, (36 * t), 36);
        double llinc = (likelihood(d, sy, 3) - c);
        double s = (ll + llinc);
        c = ((s - ll) - llinc);
        ll = s;
        out[0] += x[0];
        out[1] += (l[0] * l[0]);
    }
    out[2] = ll;
    double smooth[(2000 * 6)]; memset(smooth, 0, sizeof smooth);
    copy_span(x, 0, smooth, (1999 * 6), 6);
    for (int i = 0; i < 1999; i++) {
        int t = (1998 - i);
        double xp[6]; memset(xp, 0, sizeof xp);
        double lp[36]; memset(lp, 0, sizeof lp);
        double cp[36]; memset(cp, 0, sizeof cp);
        double lf[36]; memset(lf, 0, sizeof lf);
        double dx[6]; memset(dx, 0, sizeof dx);
        double shift[6]; memset(shift, 0, sizeof shift);
        double gain[36]; memset(gain, 0, sizeof gain);
        double pp[36]; memset(pp, 0, sizeof pp);
        double ps[36]; memset(ps, 0, sizeof ps);
        double pf[36]; memset(pf, 0, sizeof pf);
        double tmp[36]; memset(tmp, 0, sizeof tmp);
        double nc[36]; memset(nc, 0, sizeof nc);
        copy_span(tp, ((t + 1) * 6), xp, 0, 6);
        copy_span(tr, ((t + 1) * 36), lp, 0, 36);
        copy_span(tc, ((t + 1) * 36), cp, 0, 36);
        copy_span(tl, (t * 36), lf, 0, 36);
        for (int j = 0; j < 6; j++) {
            dx[j] = (x[j] - xp[j]);
        }
        solve(cp, lp, gain, 6, 6);
        mm(gain, dx, shift, 6, 6, 1, 0);
        mm(lp, lp, pp, 6, 6, 6, 1);
        mm(l, l, ps, 6, 6, 6, 1);
        mm(lf, lf, pf, 6, 6, 6, 1);
        for (int j = 0; j < 36; j++) {
            ps[j] -= pp[j];
        }
        mm(gain, ps, tmp, 6, 6, 6, 0);
        mm(tmp, gain, nc, 6, 6, 6, 1);
        for (int j = 0; j < 36; j++) {
            nc[j] += pf[j];
        }
        sym(nc, 6);
        chol(nc, l, 6);
        for (int j = 0; j < 6; j++) {
            x[j] = (tx[((t * 6) + j)] + shift[j]);
        }
        copy_span(x, 0, smooth, (t * 6), 6);
    }
    for (int t = 0; t < 2000; t++) {
        out[3] += smooth[((t * 6) + 2)];
    }
}

static void pf_f(const double *x, const double *z, double *dst) {
    dst[0] = ((x[0] + (0.25 * x[2])) + (0.045 * z[0]));
    dst[1] = ((x[1] + (0.25 * x[3])) + (0.045 * z[1]));
    dst[2] = ((0.98 * x[2]) + (0.025 * z[2]));
    dst[3] = ((0.98 * x[3]) + (0.025 * z[3]));
}

static void pf_h(const double *x, double *y) {
    y[0] = atan2(x[1], x[0]);
    y[1] = atan2((x[1] - 3.0), (x[0] - 24.0));
}

static void pf_fixture(double *ys, double *flat) {
    double x[] = {12.0, (-4.0), 0.12, 0.18};
    for (int i = 0; i < 8000; i++) {
        for (int j = 0; j < 4; j++) {
            flat[((4 * i) + j)] = (x[j] + (0.01 * (((double)(((29 * i) + (31 * j)) % 101)) - 50.0)));
        }
    }
    double z[4]; memset(z, 0, sizeof z);
    double next[4]; memset(next, 0, sizeof next);
    double out[2]; memset(out, 0, sizeof out);
    for (int t = 0; t < 100; t++) {
        pf_f(x, z, next);
        copy_span(next, 0, x, 0, 4);
        pf_h(x, out);
        for (int j = 0; j < 2; j++) {
            ys[((t * 2) + j)] = (out[j] + (0.0005 * noise(t, j)));
        }
    }
}

static void pf_work(const double *ys, const double *flat, double *out) {
    int n = 8000;
    double bank[(n * 4)]; memset(bank, 0, sizeof bank);
    double nxt[(n * 4)]; memset(nxt, 0, sizeof nxt);
    double lw[n]; memset(lw, 0, sizeof lw);
    double w[n]; memset(w, 0, sizeof w);
    double obs_log[n]; memset(obs_log, 0, sizeof obs_log);
    double z[4]; memset(z, 0, sizeof z);
    double x[4]; memset(x, 0, sizeof x);
    double y[2]; memset(y, 0, sizeof y);
    double dst[4]; memset(dst, 0, sizeof dst);
    uint64_t state = 7654;
    double uni = (-log(((double)n)));
    copy_span(flat, 0, bank, 0, (n * 4));
    for (int i = 0; i < n; i++) {
        lw[i] = uni;
    }
    for (int t = 0; t < 100; t++) {
        double peak = (-1e+300);
        double anchor = (-1e+300);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < 4; j++) {
                state = advance_rng(state);
                double u = (1.0 - uniform(state));
                state = advance_rng(state);
                double v = (1.0 - uniform(state));
                z[j] = (sqrt(((-2.0) * log(u))) * cos((6.283185307179586 * v)));
            }
            copy_span(bank, (i * 4), x, 0, 4);
            pf_f(x, z, dst);
            copy_span(dst, 0, nxt, (4 * i), 4);
            pf_h(dst, y);
            double e0 = wrap((ys[(2 * t)] - y[0]));
            double e1 = wrap((ys[((2 * t) + 1)] - y[1]));
            double d = (4.153587480698636 - (200.0 * ((e0 * e0) + (e1 * e1))));
            obs_log[i] = d;
            if (d > anchor) {
                anchor = d;
            }
        }
        for (int i = 0; i < n; i++) {
            lw[i] += (obs_log[i] - anchor);
            if (lw[i] > peak) {
                peak = lw[i];
            }
        }
        double total = 0.0;
        double ss = 0.0;
        double c = 0.0;
        double cc = 0.0;
        for (int j = 0; j < n; j++) {
            int i = ((n - 1) - j);
            double d = exp((lw[i] - peak));
            double a = (d - c);
            double aa = ((d * d) - cc);
            double v = (total + a);
            double vv = (ss + aa);
            c = ((v - total) - a);
            cc = ((vv - ss) - aa);
            total = v;
            ss = vv;
        }
        double lm = log(total);
        double ess = ((total * total) / ss);
        double mean[4]; memset(mean, 0, sizeof mean);
        double cov[16]; memset(cov, 0, sizeof cov);
        double mass = 0.0;
        double cm = 0.0;
        for (int i = 0; i < n; i++) {
            lw[i] = ((lw[i] - peak) - lm);
            double v = exp(lw[i]);
            w[i] = v;
            double a = (v - cm);
            double s = (mass + a);
            cm = ((s - mass) - a);
            mass = s;
            for (int j = 0; j < 4; j++) {
                mean[j] += (v * nxt[((4 * i) + j)]);
            }
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < 4; j++) {
                double u = (w[i] * (nxt[((4 * i) + j)] - mean[j]));
                for (int k = 0; k < (j + 1); k++) {
                    cov[((j * 4) + k)] += (u * (nxt[((4 * i) + k)] - mean[k]));
                    cov[((k * 4) + j)] = cov[((j * 4) + k)];
                }
            }
        }
        out[0] += mean[0];
        out[1] += cov[0];
        out[2] += (anchor + (peak + lm));
        out[3] += (ess / ((double)n));
        if (ess < (0.65 * ((double)n))) {
            state = advance_rng(state);
            double u = uniform(state);
            int pick = 0;
            double edge = w[0];
            for (int i = 0; i < n; i++) {
                double pos = (mass * ((((double)i) + u) / ((double)n)));
                while ((pick + 1) < n && pos >= edge) {
                    pick += 1;
                    edge += w[pick];
                }
                copy_span(nxt, (4 * pick), bank, (4 * i), 4);
                lw[i] = uni;
            }
        } else {
            copy_span(nxt, 0, bank, 0, (n * 4));
        }
    }
}

static void imm_matrix(int kind, double *f) {
    for (int i = 0; i < 25; i++) {
        f[i] = 0.0;
    }
    double a = 0.25;
    double b = 0.0;
    double s = 0.0;
    double c = 1.0;
    if (kind == 2) {
        s = sin(0.045);
        c = cos(0.045);
        a = (s / 0.18);
        b = ((1.0 - c) / 0.18);
    }
    f[0] = 1.0;
    f[6] = 1.0;
    f[2] = a;
    f[3] = (-b);
    f[7] = b;
    f[8] = a;
    f[12] = c;
    f[13] = (-s);
    f[17] = s;
    f[18] = c;
    f[24] = 0.98;
    if (kind == 1) {
        f[4] = 0.03125;
        f[9] = 0.015625;
        f[14] = 0.25;
        f[19] = 0.125;
        f[24] = 0.998;
    }
}

static void imm_fixture(double *ys, double *mats) {
    double f[25]; memset(f, 0, sizeof f);
    for (int i = 0; i < 3; i++) {
        imm_matrix(i, f);
        copy_span(f, 0, mats, (i * 25), 25);
    }
    double x[] = {12.0, (-4.0), 0.8, 0.35, 0.08};
    double q[5]; memset(q, 0, sizeof q);
    for (int t = 0; t < 2000; t++) {
        int j = ((t % 180) / 60);
        copy_span(mats, (j * 25), f, 0, 25);
        mm(f, x, q, 5, 5, 1, 0);
        copy_span(q, 0, x, 0, 5);
        for (int i = 0; i < 2; i++) {
            ys[((2 * t) + i)] = (x[i] + (0.002 * noise(t, i)));
        }
    }
}

static void ekf(const double *f, const double *x, const double *p, double *ll, const double *y, double *post, double *cov) {
    double xp[5]; memset(xp, 0, sizeof xp);
    double w[25]; memset(w, 0, sizeof w);
    double pp[25]; memset(pp, 0, sizeof pp);
    double cm[10]; memset(cm, 0, sizeof cm);
    double s[4]; memset(s, 0, sizeof s);
    double sl[4]; memset(sl, 0, sizeof sl);
    double j[10]; memset(j, 0, sizeof j);
    double d[2]; memset(d, 0, sizeof d);
    double v[5]; memset(v, 0, sizeof v);
    double a[25]; memset(a, 0, sizeof a);
    mm(f, x, xp, 5, 5, 1, 0);
    mm(f, p, w, 5, 5, 5, 0);
    mm(w, f, pp, 5, 5, 5, 1);
    for (int i = 0; i < 5; i++) {
        pp[(i * 6)] += 0.0004;
    }
    sym(pp, 5);
    for (int i = 0; i < 5; i++) {
        for (int k = 0; k < 2; k++) {
            cm[((i * 2) + k)] = pp[((i * 5) + k)];
        }
    }
    s[0] = (pp[0] + 0.04);
    s[1] = pp[1];
    s[2] = pp[5];
    s[3] = (pp[6] + 0.04);
    chol(s, sl, 2);
    d[0] = (y[0] - xp[0]);
    d[1] = (y[1] - xp[1]);
    solve(cm, sl, j, 5, 2);
    mm(j, d, v, 5, 2, 1, 0);
    for (int i = 0; i < 5; i++) {
        post[i] = (xp[i] + v[i]);
        a[(i * 5)] = (-j[(i * 2)]);
        a[((i * 5) + 1)] = (-j[((i * 2) + 1)]);
        a[(i * 6)] += 1.0;
        cm[(i * 2)] = (j[(i * 2)] * 0.04);
        cm[((i * 2) + 1)] = (j[((i * 2) + 1)] * 0.04);
    }
    mm(a, pp, w, 5, 5, 5, 0);
    mm(w, a, cov, 5, 5, 5, 1);
    mm(cm, j, w, 5, 2, 5, 1);
    for (int i = 0; i < 25; i++) {
        cov[i] += w[i];
    }
    sym(cov, 5);
    ll[0] = likelihood(d, sl, 2);
}

static void mix(const double *xs, const double *ps, const double *w, double *x, double *p) {
    for (int j = 0; j < 5; j++) {
        double s = 0.0;
        for (int i = 0; i < 3; i++) {
            s += (w[i] * xs[((i * 5) + j)]);
        }
        x[j] = s;
    }
    for (int j = 0; j < 5; j++) {
        for (int k = 0; k < (j + 1); k++) {
            double v = 0.0;
            for (int i = 0; i < 3; i++) {
                double dx = (xs[((i * 5) + j)] - x[j]);
                double dy = (xs[((i * 5) + k)] - x[k]);
                v += ((w[i] * ps[(((i * 25) + (j * 5)) + k)]) + ((w[i] * dx) * dy));
            }
            p[((j * 5) + k)] = v;
            p[((k * 5) + j)] = v;
        }
    }
}

static double lse(const double *a, double *out, int n) {
    double peak = a[0];
    for (int i = 1; i < n; i++) {
        if (a[i] > peak) {
            peak = a[i];
        }
    }
    double s = 0.0;
    for (int i = 0; i < n; i++) {
        s += exp((a[i] - peak));
    }
    double z = log(s);
    for (int i = 0; i < n; i++) {
        out[i] = ((a[i] - peak) - z);
    }
    return (peak + z);
}

static void imm_work(const double *ys, const double *mats, double *out) {
    double x[] = {12.0, (-4.0), 0.8, 0.35, 0.08};
    double states[15]; memset(states, 0, sizeof states);
    double covs[75]; memset(covs, 0, sizeof covs);
    double logmu[3]; memset(logmu, 0, sizeof logmu);
    double markov[9]; memset(markov, 0, sizeof markov);
    for (int i = 0; i < 3; i++) {
        copy_span(x, 0, states, (5 * i), 5);
        logmu[i] = log((1.0 / 3.0));
        for (int j = 0; j < 5; j++) {
            covs[((25 * i) + (6 * j))] = 0.1;
        }
        for (int j = 0; j < 3; j++) {
            double v = 0.004;
            if (i == j) {
                v = 0.992;
            }
            markov[((i * 3) + j)] = log(v);
        }
    }
    for (int t = 0; t < 2000; t++) {
        double projected[3]; memset(projected, 0, sizeof projected);
        double ll[3]; memset(ll, 0, sizeof ll);
        double post[15]; memset(post, 0, sizeof post);
        double cv[75]; memset(cv, 0, sizeof cv);
        double input[3]; memset(input, 0, sizeof input);
        double ln[3]; memset(ln, 0, sizeof ln);
        double w[3]; memset(w, 0, sizeof w);
        double f[25]; memset(f, 0, sizeof f);
        double y[2]; memset(y, 0, sizeof y);
        double pm[25]; memset(pm, 0, sizeof pm);
        double px[5]; memset(px, 0, sizeof px);
        double upd[5]; memset(upd, 0, sizeof upd);
        double pc[25]; memset(pc, 0, sizeof pc);
        double one[1]; memset(one, 0, sizeof one);
        copy_span(ys, (2 * t), y, 0, 2);
        double top = (-1e+300);
        for (int k = 0; k < 3; k++) {
            for (int j = 0; j < 3; j++) {
                input[j] = (logmu[j] + markov[((j * 3) + k)]);
            }
            projected[k] = lse(input, ln, 3);
            for (int j = 0; j < 3; j++) {
                w[j] = exp(ln[j]);
            }
            mix(states, covs, w, px, pm);
            copy_span(mats, (25 * k), f, 0, 25);
            ekf(f, px, pm, one, y, upd, pc);
            copy_span(upd, 0, post, (5 * k), 5);
            copy_span(pc, 0, cv, (25 * k), 25);
            ll[k] = one[0];
            if (ll[k] > top) {
                top = ll[k];
            }
        }
        for (int i = 0; i < 3; i++) {
            input[i] = (projected[i] + (ll[i] - top));
        }
        out[2] += (top + lse(input, logmu, 3));
        for (int i = 0; i < 3; i++) {
            w[i] = exp(logmu[i]);
        }
        mix(post, cv, w, px, pm);
        copy_span(post, 0, states, 0, 15);
        copy_span(cv, 0, covs, 0, 75);
        out[0] += px[0];
        out[1] += pm[0];
        out[3] += w[2];
    }
}

static double now(void) {
    struct timespec t;
    require(clock_gettime(CLOCK_MONOTONIC, &t) == 0);
    return (double)t.tv_sec * 1000.0 + (double)t.tv_nsec * 1e-6;
}
int main(int argc, char **argv) {
    require(argc == 2);
    double data[6000], config[32000], warm[4] = {0}, result[4] = {0}, start;
    if (!strcmp(argv[1], "ukf")) {
        radar_fixture(data); radar_work(data, warm);
        start = now(); radar_work(data, result);
    } else if (!strcmp(argv[1], "pf")) {
        pf_fixture(data, config); pf_work(data, config, warm);
        start = now(); pf_work(data, config, result);
    } else {
        require(!strcmp(argv[1], "imm"));
        imm_fixture(data, config); imm_work(data, config, warm);
        start = now(); imm_work(data, config, result);
    }
    double elapsed = now() - start;
    long long q[4];
    for (int i = 0; i < 4; i++) {
        q[i] = llround(result[i] * 100000.0);
        require(q[i] == llround(warm[i] * 100000.0));
    }
    printf("CHECK %lld:%lld:%lld:%lld %.9f\n", q[0], q[1], q[2], q[3], elapsed);
    return 0;
}
