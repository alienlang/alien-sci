#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static uint64_t mono_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

static uint32_t mix32(uint32_t h, int64_t q) {
    return (h ^ (uint32_t)q) * 16777619u;
}

static uint32_t hash_vec(const double *v, size_t n, double sc, uint32_t h) {
    for (size_t i = 0; i < n; ++i) {
        double x = v[i] * sc;
        int64_t q = (int64_t)(x + (x < 0.0 ? -0.5 : 0.5));
        h = mix32(h, q);
    }
    return h;
}

static double tri_wave(int p) {
    if (p < 10) return 0.1 * (double)p;
    if (p < 30) return 0.1 * (double)(20 - p);
    return 0.1 * (double)(p - 40);
}

static double expm1_k(double x) {
    if (fabs(x) < 0.02) {
        return x * (1.0 + x * (0.5 + x * (0.16666666666666666 +
            x * (0.041666666666666664 + x * (0.008333333333333333 +
            x * (0.001388888888888889 + x * 0.0001984126984126984))))));
    }
    return exp(x) - 1.0;
}

static double log1p_k(double x) {
    double u = 1.0 + x;
    if (u == 1.0) return x;
    if (fabs(x) < 0.5) return log(u) - ((u - 1.0) - x) / u;
    return log(u);
}

static int sym_slot(int i, int j) {
    if (i == j) return i;
    int s = i + j;
    return (s == 1) ? 3 : ((s == 2) ? 5 : 4);
}

static void sym3_eigen(double a[6], double q[9]) {
    q[0] = 1.0; q[1] = 0.0; q[2] = 0.0;
    q[3] = 0.0; q[4] = 1.0; q[5] = 0.0;
    q[6] = 0.0; q[7] = 0.0; q[8] = 1.0;
    for (int iter = 0; iter < 36; ++iter) {
        double xy = fabs(a[3]), yz = fabs(a[4]), xz = fabs(a[5]);
        double sc = fabs(a[0]) + fabs(a[1]) + fabs(a[2]) + xy + yz + xz;
        double tol = 1e-16 * sc;
        if (xy <= tol && yz <= tol && xz <= tol) break;
        int i, j, k, p;
        if (yz <= xy && xz <= xy) { i = 0; j = 1; k = 2; p = 3; }
        else if (xz <= yz)        { i = 1; j = 2; k = 0; p = 4; }
        else                      { i = 0; j = 2; k = 1; p = 5; }
        double off = a[p], ai = a[i], aj = a[j];
        double dif = 0.5 * (aj - ai);
        double ad = fabs(dif), ao = fabs(off);
        double m = ad > ao ? ad : ao;
        double uu = off / m, dd = dif / m;
        double t0;
        if (dif == 0.0) {
            t0 = 1.0;
        } else {
            double h = sqrt(dd * dd + uu * uu);
            t0 = uu / (dd + (dd < 0.0 ? -h : h));
        }
        double cs = 1.0 / sqrt(1.0 + t0 * t0);
        double sn = t0 * cs;
        int ik = sym_slot(i, k), jk = sym_slot(j, k);
        double aik = a[ik], ajk = a[jk], del = t0 * off;
        a[i] = ai - del; a[j] = aj + del; a[p] = 0.0;
        a[ik] = cs * aik - sn * ajk;
        a[jk] = sn * aik + cs * ajk;
        for (int r = 0; r < 3; ++r) {
            double u = q[3 * r + i], v = q[3 * r + j];
            q[3 * r + i] = cs * u - sn * v;
            q[3 * r + j] = sn * u + cs * v;
        }
    }
    int ord[3][2] = {{0, 1}, {1, 2}, {0, 1}};
    for (int s = 0; s < 3; ++s) {
        int i = ord[s][0], j = ord[s][1];
        if (a[i] < a[j]) {
            double tmp = a[i]; a[i] = a[j]; a[j] = tmp;
            for (int r = 0; r < 3; ++r) {
                tmp = q[3 * r + i]; q[3 * r + i] = q[3 * r + j]; q[3 * r + j] = tmp;
            }
        }
    }
}

static double ogden_gab(const double *mus, const double *als, int nt,
                        double lama, double lamb, double lba,
                        double sa, double sb, double tvma) {
    double diff = lamb - lama;
    double sc = lama > lamb ? lama : lamb;
    if (fabs(diff) >= 1e-2 * sc) {
        return 2.0 * (sa - sb) / (lama - lamb);
    }
    double u = diff / lama;
    double s0 = 0.0;
    for (int p = 0; p < nt; ++p) {
        double q = 0.5 * als[p] - 1.0;
        double dd = (u == 0.0) ? q : expm1_k(q * log1p_k(u)) / u;
        s0 += mus[p] * exp(als[p] * lba) * dd;
    }
    return 2.0 * (s0 / (lama * lama) - tvma / (lama * lamb));
}

static uint32_t bench_ogden(void) {
    const int N = 5000;
    const double mus[3] = {0.63, 0.012, -0.01};
    const double als[3] = {1.3, 5.0, -2.0};
    const double kp = 12.0;

    double *fs = (double *)calloc((size_t)N * 9, sizeof(double));
    double *psis = (double *)calloc((size_t)N, sizeof(double));
    double *pk2s = (double *)calloc((size_t)N * 6, sizeof(double));
    double *caus = (double *)calloc((size_t)N * 6, sizeof(double));
    double *tans = (double *)calloc((size_t)N * 36, sizeof(double));
    if (!fs || !psis || !pk2s || !caus || !tans) exit(1);

    for (int g = 0; g < N; ++g) {
        double *f = fs + g * 9;
        if (g % 50 == 0) {
            double lam = 1.25 + 0.001 * (double)(g % 37);
            f[0] = lam; f[4] = lam; f[8] = 0.85;
        } else {
            double u = 0.008 * (double)((g % 97) - 48);
            double v = 0.006 * (double)(((g * 13) % 89) - 44);
            double w = 0.005 * (double)(((g * 29) % 83) - 41);
            f[0] = 1.0 + u;       f[1] = 0.4 * v;  f[2] = -0.3 * w;
            f[3] = -0.25 * v;     f[4] = 1.0 + 0.3 * w - 0.5 * u; f[5] = 0.35 * u;
            f[6] = 0.2 * w;       f[7] = -0.3 * v; f[8] = 1.0 + 0.4 * v - 0.2 * u;
        }
    }

    for (int g = 0; g < N; ++g) {
        const double *f = fs + g * 9;
        double f00 = f[0], f01 = f[1], f02 = f[2];
        double f10 = f[3], f11 = f[4], f12 = f[5];
        double f20 = f[6], f21 = f[7], f22 = f[8];
        double j = f00 * (f11 * f22 - f12 * f21)
                 + f02 * (f10 * f21 - f11 * f20)
                 - f01 * (f10 * f22 - f12 * f20);
        double a[6] = {
            f00*f00 + f10*f10 + f20*f20,
            f01*f01 + f11*f11 + f21*f21,
            f02*f02 + f12*f12 + f22*f22,
            f00*f01 + f10*f11 + f20*f21,
            f01*f02 + f11*f12 + f21*f22,
            f00*f02 + f10*f12 + f20*f22
        };
        double q[9];
        sym3_eigen(a, q);
        double l0 = a[0], l1 = a[1], l2 = a[2];
        double ln0 = 0.5 * log(l0), ln1 = 0.5 * log(l1), ln2 = 0.5 * log(l2);
        double lnj = ln0 + ln1 + ln2;
        double mean = lnj / 3.0;
        double lb0 = ln0 - mean, lb1 = ln1 - mean;
        double psi_iso = 0.0, a0 = 0.0, a1 = 0.0, a2 = 0.0, b0 = 0.0, b1 = 0.0, b2 = 0.0;
        for (int p = 0; p < 3; ++p) {
            double mu = mus[p], al = als[p], ma = mu * al;
            double e0 = exp(al * lb0), e1 = exp(al * lb1), e2 = 1.0 / (e0 * e1);
            psi_iso += (mu / al) * (e0 + e1 + e2 - 3.0);
            a0 += mu * e0; a1 += mu * e1; a2 += mu * e2;
            b0 += ma * e0; b1 += ma * e1; b2 += ma * e2;
        }
        double abar = (a0 + a1 + a2) / 3.0, bbar = (b0 + b1 + b2) / 3.0;
        double j2 = j * j;
        double tv = 0.5 * kp * (j2 - 1.0), tvma = tv - abar;
        double t0 = (a0 - abar) + tv, t1 = (a1 - abar) + tv, t2 = (a2 - abar) + tv;
        double s0 = t0 / l0, s1 = t1 / l1, s2 = t2 / l2;
        double kv = bbar / 3.0 + kp * j2;
        double c00 = b0 / 3.0 + kv, c11 = b1 / 3.0 + kv, c22 = b2 / 3.0 + kv;
        double c01 = kv - (b0 + b1) / 3.0, c12 = kv - (b1 + b2) / 3.0, c02 = kv - (b0 + b2) / 3.0;
        double G[9] = {
            (c00 - 2.0 * t0) / (l0 * l0), c01 / (l0 * l1), c02 / (l0 * l2),
            c01 / (l1 * l0), (c11 - 2.0 * t1) / (l1 * l1), c12 / (l1 * l2),
            c02 / (l2 * l0), c12 / (l2 * l1), (c22 - 2.0 * t2) / (l2 * l2)
        };
        double M[3][6];
        for (int c = 0; c < 3; ++c) {
            double n0 = q[c], n1 = q[3 + c], n2 = q[6 + c];
            M[c][0] = n0*n0; M[c][1] = n1*n1; M[c][2] = n2*n2;
            M[c][3] = n0*n1; M[c][4] = n1*n2; M[c][5] = n0*n2;
        }
        double E[3][6];
        int pairs[3][2] = {{0, 1}, {1, 2}, {0, 2}};
        for (int c = 0; c < 3; ++c) {
            int ca = pairs[c][0], cb = pairs[c][1];
            double ax = q[ca], ay = q[3 + ca], az = q[6 + ca];
            double bx = q[cb], by = q[3 + cb], bz = q[6 + cb];
            E[c][0] = 2.0 * ax * bx; E[c][1] = 2.0 * ay * by; E[c][2] = 2.0 * az * bz;
            E[c][3] = ax * by + ay * bx; E[c][4] = ay * bz + az * by; E[c][5] = ax * bz + az * bx;
        }
        double *pk = pk2s + g * 6;
        for (int k = 0; k < 6; ++k) pk[k] = s0 * M[0][k] + s1 * M[1][k] + s2 * M[2][k];
        double g01 = ogden_gab(mus, als, 3, l0, l1, lb0, s0, s1, tvma);
        double g12 = ogden_gab(mus, als, 3, l1, l2, lb1, s1, s2, tvma);
        double g02 = ogden_gab(mus, als, 3, l0, l2, lb0, s0, s2, tvma);
        double *tn = tans + g * 36;
        for (int i = 0; i < 6; ++i) {
            for (int r = 0; r < 6; ++r) {
                double p0 = G[0] * M[0][r] + G[1] * M[1][r] + G[2] * M[2][r];
                double p1 = G[3] * M[0][r] + G[4] * M[1][r] + G[5] * M[2][r];
                double p2 = G[6] * M[0][r] + G[7] * M[1][r] + G[8] * M[2][r];
                double diag = M[0][i] * p0 + M[1][i] * p1 + M[2][i] * p2;
                double sh = 0.5 * (g01 * E[0][i] * E[0][r] + g12 * E[1][i] * E[1][r] + g02 * E[2][i] * E[2][r]);
                tn[i * 6 + r] = diag + sh;
            }
        }
        psis[g] = psi_iso + 0.25 * kp * (j2 - 1.0 - 2.0 * lnj);
        double s00 = pk[0], s11 = pk[1], s22 = pk[2], s01 = pk[3], s12 = pk[4], s02 = pk[5];
        double p00 = f00*s00 + f01*s01 + f02*s02, p01 = f00*s01 + f01*s11 + f02*s12, p02 = f00*s02 + f01*s12 + f02*s22;
        double p10 = f10*s00 + f11*s01 + f12*s02, p11 = f10*s01 + f11*s11 + f12*s12, p12 = f10*s02 + f11*s12 + f12*s22;
        double p20 = f20*s00 + f21*s01 + f22*s02, p21 = f20*s01 + f21*s11 + f22*s12, p22 = f20*s02 + f21*s12 + f22*s22;
        double ij = 1.0 / j;
        double *ca = caus + g * 6;
        ca[0] = ij * (p00*f00 + p01*f01 + p02*f02);
        ca[1] = ij * (p10*f10 + p11*f11 + p12*f12);
        ca[2] = ij * (p20*f20 + p21*f21 + p22*f22);
        ca[3] = ij * (p00*f10 + p01*f11 + p02*f12);
        ca[4] = ij * (p10*f20 + p11*f21 + p12*f22);
        ca[5] = ij * (p00*f20 + p01*f21 + p02*f22);
    }

    uint32_t h = 2166136261u;
    h = hash_vec(psis, (size_t)N, 100000.0, h);
    h = hash_vec(pk2s, (size_t)N * 6, 100000.0, h);
    h = hash_vec(caus, (size_t)N * 6, 100000.0, h);
    h = hash_vec(tans, (size_t)N * 36, 100000.0, h);
    free(fs); free(psis); free(pk2s); free(caus); free(tans);
    return h;
}

static uint32_t bench_j2(void) {
    const double E = 210000.0, nu = 0.3, sy0 = 250.0, H = 1500.0, Q = 180.0, del = 15.0, ck = 12000.0, gk = 60.0;
    const double K = E / (3.0 * (1.0 - 2.0 * nu)), G = E / (2.0 * (1.0 + nu));
    const double s15 = 1.224744871391589, s6 = 2.449489742783178, s23 = 0.816496580927726;
    const int NG = 50, NT = 200;
    double *eps = (double *)malloc((size_t)NT * 6 * sizeof(double));
    double *sigs = (double *)malloc((size_t)NT * 6 * sizeof(double));
    double *tans = (double *)malloc((size_t)NT * 36 * sizeof(double));
    double *eqs = (double *)malloc((size_t)NT * sizeof(double));
    double *diss = (double *)malloc((size_t)NT * sizeof(double));
    if (!eps || !sigs || !tans || !eqs || !diss) exit(1);

    uint32_t h = 2166136261u;
    for (int g = 0; g < NG; ++g) {
        double a = 0.004 + 0.00015 * (double)(g % 25);
        for (int t = 0; t < NT; ++t) {
            double w1 = tri_wave((t + (g * 7) % 40) % 40);
            double w2 = tri_wave((t + 10 + (g * 11) % 40) % 40);
            double *e = eps + t * 6;
            e[0] = a * w1;
            e[1] = a * (-0.35 * w1 + 0.3 * w2);
            e[2] = a * (-0.35 * w1 - 0.3 * w2);
            e[3] = 0.7 * a * w2;
            e[4] = 0.25 * a * w1;
            e[5] = -0.2 * a * w2;
        }
        double ep[6] = {0}, al[6] = {0}, eqp = 0.0;
        for (int t = 0; t < NT; ++t) {
            const double *e = eps + t * 6;
            double et[6];
            for (int k = 0; k < 6; ++k) et[k] = e[k] - ep[k];
            double ev = et[0] + et[1] + et[2], em = ev / 3.0, p = K * ev;
            double d0 = et[0] - em, d1 = et[1] - em, d2 = -(d0 + d1);
            double str[6] = {2.0*G*d0, 2.0*G*d1, 2.0*G*d2, G*et[3], G*et[4], G*et[5]};
            double ss = str[0]*str[0] + str[1]*str[1] + str[2]*str[2] + 2.0*(str[3]*str[3] + str[4]*str[4] + str[5]*str[5]);
            double sa = str[0]*al[0] + str[1]*al[1] + str[2]*al[2] + 2.0*(str[3]*al[3] + str[4]*al[4] + str[5]*al[5]);
            double aa = al[0]*al[0] + al[1]*al[1] + al[2]*al[2] + 2.0*(al[3]*al[3] + al[4]*al[4] + al[5]*al[5]);
            double et2 = ss + aa - 2.0 * sa;
            double qtr = sqrt(1.5 * (et2 > 0.0 ? et2 : 0.0));
            double om0 = -expm1_k(-del * eqp);
            double sy_cur = sy0 + H * eqp + Q * om0;
            double syp0 = H + Q * del * (1.0 - om0);
            double ftr = qtr - sy_cur;
            double *sg = sigs + t * 6;
            double *tn = tans + t * 36;
            if (ftr <= 0.0) {
                sg[0] = p + str[0]; sg[1] = p + str[1]; sg[2] = p + str[2];
                sg[3] = str[3]; sg[4] = str[4]; sg[5] = str[5];
                memset(tn, 0, 36 * sizeof(double));
                double diag = K + (4.0 / 3.0) * G, off = K - (2.0 / 3.0) * G;
                tn[0] = diag; tn[1] = off; tn[2] = off;
                tn[6] = off; tn[7] = diag; tn[8] = off;
                tn[12] = off; tn[13] = off; tn[14] = diag;
                tn[21] = G; tn[28] = G; tn[35] = G;
                eqs[t] = eqp; diss[t] = 0.0;
            } else {
                double sc = qtr > sy0 ? qtr : sy0, tol = 1e-15 * sc;
                double lo = 0.0, hi = s15 * (sqrt(ss) + sqrt(aa)) / (3.0 * G);
                double dg = ftr / (3.0 * G + ck + syp0);
                if (!(dg > lo && dg < hi)) dg = 0.5 * hi;
                for (int it = 0; it < 64; ++it) {
                    double th = 1.0 / (1.0 + gk * dg), th2 = th * th;
                    double xi2 = ss + th2 * aa - 2.0 * th * sa;
                    double xi = xi2 > 0.0 ? sqrt(xi2) : 0.0;
                    double ep1 = eqp + dg;
                    double om = -expm1_k(-del * ep1);
                    double sy = sy0 + H * ep1 + Q * om;
                    double syp = H + Q * del * (1.0 - om);
                    double res = s15 * xi - (3.0 * G + ck * th) * dg - sy;
                    if (fabs(res) <= tol || (hi - lo) <= 1e-15 * (1.0 + dg)) break;
                    if (res > 0.0) lo = dg; else hi = dg;
                    double xia = sa - th * aa;
                    double dxi = xi > 0.0 ? s15 * gk * th2 * xia / xi : 0.0;
                    double dres = dxi - (3.0 * G + ck * th2 + syp);
                    double cand = dres < -1e-30 ? dg - res / dres : 0.5 * (lo + hi);
                    dg = (cand > lo && cand < hi) ? cand : 0.5 * (lo + hi);
                }
                double th = 1.0 / (1.0 + gk * dg), th2 = th * th;
                double x[6];
                x[0] = str[0] - th * al[0]; x[1] = str[1] - th * al[1]; x[2] = -(x[0] + x[1]);
                x[3] = str[3] - th * al[3]; x[4] = str[4] - th * al[4]; x[5] = str[5] - th * al[5];
                double xi = sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2] + 2.0*(x[3]*x[3] + x[4]*x[4] + x[5]*x[5]));
                double ixi = 1.0 / xi, n[6];
                for (int k = 0; k < 6; ++k) n[k] = x[k] * ixi;
                double na = n[0]*al[0] + n[1]*al[1] + n[2]*al[2] + 2.0*(n[3]*al[3] + n[4]*al[4] + n[5]*al[5]);
                double ap[6];
                for (int k = 0; k < 6; ++k) ap[k] = al[k] - na * n[k];
                double ep1 = eqp + dg;
                double om1 = -expm1_k(-del * ep1);
                double sy1 = sy0 + H * ep1 + Q * om1;
                double syp1 = H + Q * del * (1.0 - om1);
                double den = 3.0 * G + ck * th2 + syp1 - s15 * gk * th2 * na;
                double fac = s6 * G * dg / xi;
                double b1 = 2.0 * G * (1.0 - fac);
                double b2 = 2.0 * G * (fac - 3.0 * G / den);
                double b3 = -6.0 * G * G * dg * gk * th2 / (xi * den);
                for (int i = 0; i < 6; ++i) {
                    for (int j = 0; j < 6; ++j) {
                        double base = 0.0;
                        if (i < 3 && j < 3) base = K + b1 * (i == j ? 0.6666666666666666 : -0.3333333333333333);
                        else if (i == j) base = 0.5 * b1;
                        tn[i * 6 + j] = base + b2 * n[i] * n[j] + b3 * ap[i] * n[j];
                    }
                }
                double c15 = s15 * dg, c6 = s6 * dg;
                ep[0] += c15 * n[0]; ep[1] += c15 * n[1]; ep[2] = -(ep[0] + ep[1]);
                ep[3] += c6 * n[3]; ep[4] += c6 * n[4]; ep[5] += c6 * n[5];
                double ckd = s23 * ck * dg;
                al[0] = th * (al[0] + ckd * n[0]); al[1] = th * (al[1] + ckd * n[1]); al[2] = -(al[0] + al[1]);
                al[3] = th * (al[3] + ckd * n[3]); al[4] = th * (al[4] + ckd * n[4]); al[5] = th * (al[5] + ckd * n[5]);
                eqp = ep1;
                double ds = s6 * G * dg;
                sg[0] = p + str[0] - ds * n[0]; sg[1] = p + str[1] - ds * n[1]; sg[2] = p + str[2] - ds * n[2];
                sg[3] = str[3] - ds * n[3]; sg[4] = str[4] - ds * n[4]; sg[5] = str[5] - ds * n[5];
                double aln2 = al[0]*al[0] + al[1]*al[1] + al[2]*al[2] + 2.0*(al[3]*al[3] + al[4]*al[4] + al[5]*al[5]);
                eqs[t] = eqp;
                diss[t] = dg * (sy1 + 1.5 * gk * aln2 / ck);
            }
        }
        h = hash_vec(sigs, (size_t)NT * 6, 1000.0, h);
        h = hash_vec(tans, (size_t)NT * 36, 10.0, h);
        h = hash_vec(eqs, (size_t)NT, 10000000.0, h);
        h = hash_vec(diss, (size_t)NT, 1000.0, h);
    }
    free(eps); free(sigs); free(tans); free(eqs); free(diss);
    return h;
}

static double diss_cbb(double x, double e1) {
    if (x == 0.0) return 0.0;
    if (x < 0.05) {
        return x * (0.3333333333333333 + x * (-0.25 + x * (0.11666666666666667 +
            x * (-0.041666666666666664 + x * (0.012301587301587301 + x * (-0.003125 +
            x * (0.0006999559082892416 + x * -0.00014054232804232805)))))));
    }
    return (x - e1 - 0.5 * e1 * e1) / (x * x);
}

static uint32_t bench_visco(void) {
    const double G0 = 1000.0, K0 = 2500.0, gi = 0.27;
    const double ws[6] = {0.18, 0.16, 0.14, 0.11, 0.08, 0.06};
    const double ts[6] = {0.005, 0.02, 0.08, 0.35, 1.5, 6.0};
    const int NG = 100, NT = 500;
    double *eps = (double *)malloc((size_t)NT * 6 * sizeof(double));
    double *dts = (double *)malloc((size_t)NT * sizeof(double));
    double *sigs = (double *)malloc((size_t)NT * 6 * sizeof(double));
    double *tans = (double *)calloc((size_t)NT * 36, sizeof(double));
    double *diss = (double *)malloc((size_t)NT * sizeof(double));
    if (!eps || !dts || !sigs || !tans || !diss) exit(1);

    uint32_t h = 2166136261u;
    for (int g = 0; g < NG; ++g) {
        double a = 0.005 + 0.0002 * (double)(g % 20);
        for (int t = 0; t < NT; ++t) {
            double w1 = tri_wave((t + (g * 5) % 40) % 40);
            double w2 = tri_wave((t + 13 + (g * 9) % 40) % 40);
            double *e = eps + t * 6;
            e[0] = a * w1; e[1] = -0.4 * a * w1; e[2] = 0.25 * a * w2;
            e[3] = 0.8 * a * w2; e[4] = -0.35 * a * w1; e[5] = 0.45 * a * w2;
            dts[t] = 0.004 + 0.001 * (double)((t + g) % 7);
        }
        double s0_prev[6] = {0}, hb[36] = {0};
        memset(tans, 0, (size_t)NT * 36 * sizeof(double));
        for (int t = 0; t < NT; ++t) {
            const double *e = eps + t * 6;
            double dt = dts[t];
            double ev = e[0] + e[1] + e[2], em = ev / 3.0, p = K0 * ev;
            double d0 = e[0] - em, d1 = e[1] - em, d2 = -(d0 + d1);
            double ns[6] = {2.0*G0*d0, 2.0*G0*d1, 2.0*G0*d2, G0*e[3], G0*e[4], G0*e[5]};
            double ds[6];
            for (int k = 0; k < 6; ++k) { ds[k] = ns[k] - s0_prev[k]; s0_prev[k] = ns[k]; }
            double sg[6] = {p + gi*ns[0], p + gi*ns[1], p + gi*ns[2], gi*ns[3], gi*ns[4], gi*ns[5]};
            double geff = G0 * gi, dstep = 0.0;
            double dsd = ds[0]*ds[0] + ds[1]*ds[1] + ds[2]*ds[2] + 2.0*(ds[3]*ds[3] + ds[4]*ds[4] + ds[5]*ds[5]);
            for (int m = 0; m < 6; ++m) {
                double gm = ws[m], x = dt / ts[m];
                double e1 = -expm1_k(-x), al = 1.0 - e1, bt = e1 / x, gb = gm * bt;
                double *hm = hb + m * 6;
                double h0 = hm[0], h1 = hm[1], h2 = hm[2], h3 = hm[3], h4 = hm[4], h5 = hm[5];
                double aa = h0*h0 + h1*h1 + h2*h2 + 2.0*(h3*h3 + h4*h4 + h5*h5);
                double ab = gm * (h0*ds[0] + h1*ds[1] + h2*ds[2] + 2.0*(h3*ds[3] + h4*ds[4] + h5*ds[5]));
                double bb = gm * gm * dsd;
                double caa = 0.5 * e1 * (2.0 - e1);
                double cab = (e1 * e1) / (2.0 * x);
                double cbb = diss_cbb(x, e1);
                double dm = (caa * aa + 2.0 * cab * ab + cbb * bb) / (2.0 * G0 * gm);
                if (dm > 0.0) dstep += dm;
                hm[0] = al * h0 + gb * ds[0];
                hm[1] = al * h1 + gb * ds[1];
                hm[2] = -(hm[0] + hm[1]);
                hm[3] = al * h3 + gb * ds[3];
                hm[4] = al * h4 + gb * ds[4];
                hm[5] = al * h5 + gb * ds[5];
                for (int k = 0; k < 6; ++k) sg[k] += hm[k];
                geff += G0 * gb;
            }
            memcpy(sigs + t * 6, sg, 6 * sizeof(double));
            double *tn = tans + t * 36;
            double diag = K0 + 1.3333333333333333 * geff, off = K0 - 0.6666666666666666 * geff;
            tn[0] = diag; tn[1] = off; tn[2] = off;
            tn[6] = off; tn[7] = diag; tn[8] = off;
            tn[12] = off; tn[13] = off; tn[14] = diag;
            tn[21] = geff; tn[28] = geff; tn[35] = geff;
            diss[t] = dstep;
        }
        h = hash_vec(sigs, (size_t)NT * 6, 10000.0, h);
        h = hash_vec(tans, (size_t)NT * 36, 100.0, h);
        h = hash_vec(diss, (size_t)NT, 100000.0, h);
    }
    free(eps); free(dts); free(sigs); free(tans); free(diss);
    return h;
}

int main(void) {
    volatile uint32_t warm = bench_ogden() ^ bench_j2() ^ bench_visco();
    (void)warm;
    uint64_t t0 = mono_ns();
    uint32_t h1 = bench_ogden();
    uint64_t t1 = mono_ns();
    uint32_t h2 = bench_j2();
    uint64_t t2 = mono_ns();
    uint32_t h3 = bench_visco();
    uint64_t t3 = mono_ns();
    printf("%llu %llu %llu %u %u %u\n",
           (unsigned long long)(t1 - t0),
           (unsigned long long)(t2 - t1),
           (unsigned long long)(t3 - t2),
           h1, h2, h3);
    return 0;
}
