/* Independent C11 reference for the six-language Control Theory, DARE/LQR & ADMM MPC benchmark. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t fold_q(uint32_t h, double x, double scale) {
    double v = x * scale;
    int64_t q = (int64_t)(v + (v < 0.0 ? -0.5 : 0.5));
    return (uint32_t)(((uint64_t)h * UINT64_C(65599) + (uint64_t)q) & UINT64_C(2147483647));
}

static uint32_t fold_vec(uint32_t h, const double *v, int n, double scale) {
    for (int i = 0; i < n; ++i) h = fold_q(h, v[i], scale);
    return h;
}

static void mat_mul(const double *a, const double *b, double *c, int r, int k, int cols) {
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < cols; ++j) {
            double s = 0.0;
            for (int t = 0; t < k; ++t) s += a[i * k + t] * b[t * cols + j];
            c[i * cols + j] = s;
        }
    }
}

static void mat_mul_t(const double *a, const double *b, double *c, int r, int k, int cols) {
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < cols; ++j) {
            double s = 0.0;
            for (int t = 0; t < k; ++t) s += a[i * k + t] * b[j * k + t];
            c[i * cols + j] = s;
        }
    }
}

static void mat_t_mul(const double *a, const double *b, double *c, int r, int k, int cols) {
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < cols; ++j) {
            double s = 0.0;
            for (int t = 0; t < k; ++t) s += a[t * r + i] * b[t * cols + j];
            c[i * cols + j] = s;
        }
    }
}

static void mat_vec(const double *a, const double *x, double *y, int r, int c) {
    for (int i = 0; i < r; ++i) {
        double s = 0.0;
        for (int j = 0; j < c; ++j) s += a[i * c + j] * x[j];
        y[i] = s;
    }
}

static void mat_t_vec(const double *a, const double *x, double *y, int r, int c) {
    for (int j = 0; j < c; ++j) {
        double s = 0.0;
        for (int i = 0; i < r; ++i) s += a[i * c + j] * x[i];
        y[j] = s;
    }
}

static void symmetrize(double *a, int n) {
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j) {
            double v = 0.5 * a[i * n + j] + 0.5 * a[j * n + i];
            a[i * n + j] = v;
            a[j * n + i] = v;
        }
}

static double norm_inf(const double *a, int r, int c) {
    double mx = 0.0;
    for (int i = 0; i < r; ++i) {
        double s = 0.0;
        for (int j = 0; j < c; ++j) s += fabs(a[i * c + j]);
        if (s > mx) mx = s;
    }
    return mx;
}

static double norm_1(const double *a, int r, int c) {
    double mx = 0.0;
    for (int j = 0; j < c; ++j) {
        double s = 0.0;
        for (int i = 0; i < r; ++i) s += fabs(a[i * c + j]);
        if (s > mx) mx = s;
    }
    return mx;
}

static void chol_factor(const double *a, double *l, int n) {
    memset(l, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = a[i * n + j];
            for (int t = 0; t < j; ++t) s -= l[i * n + t] * l[j * n + t];
            if (i == j) {
                if (!(s > 0.0)) abort();
                l[i * n + j] = sqrt(s);
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
}

static void chol_solve_vec(const double *l, const double *b, double *x, int n) {
    for (int i = 0; i < n; ++i) {
        double s = b[i];
        for (int j = 0; j < i; ++j) s -= l[i * n + j] * x[j];
        x[i] = s / l[i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (int j = i + 1; j < n; ++j) s -= l[j * n + i] * x[j];
        x[i] = s / l[i * n + i];
    }
}

static void chol_solve_mat(const double *l, const double *b, double *x, int n, int k) {
    double *bc = malloc((size_t)n * sizeof(double));
    double *xc = malloc((size_t)n * sizeof(double));
    if (!bc || !xc) abort();
    for (int c = 0; c < k; ++c) {
        for (int i = 0; i < n; ++i) bc[i] = b[i * k + c];
        chol_solve_vec(l, bc, xc, n);
        for (int i = 0; i < n; ++i) x[i * k + c] = xc[i];
    }
    free(bc);
    free(xc);
}

static void lu_solve_mat(const double *a, const double *b, double *x, int n, int k) {
    int s = n + k;
    double *aug = malloc((size_t)n * (size_t)s * sizeof(double));
    double *sc = malloc((size_t)n * sizeof(double));
    if (!aug || !sc) abort();
    for (int r = 0; r < n; ++r) {
        double mx = 0.0;
        for (int c = 0; c < n; ++c) {
            double v = a[r * n + c];
            aug[r * s + c] = v;
            if (fabs(v) > mx) mx = fabs(v);
        }
        if (!(mx > 0.0)) abort();
        sc[r] = mx;
        for (int c = 0; c < k; ++c) aug[r * s + n + c] = b[r * k + c];
    }
    for (int p0 = 0; p0 < n; ++p0) {
        int piv = p0;
        double best = -1.0;
        for (int i = p0; i < n; ++i) {
            double v = fabs(aug[i * s + p0]) / sc[i];
            if (v > best) { best = v; piv = i; }
        }
        if (piv != p0) {
            for (int j = p0; j < s; ++j) {
                double t = aug[p0 * s + j]; aug[p0 * s + j] = aug[piv * s + j]; aug[piv * s + j] = t;
            }
            double t = sc[p0]; sc[p0] = sc[piv]; sc[piv] = t;
        }
        double pv = aug[p0 * s + p0];
        if (fabs(pv) <= 1e-13 * sc[p0]) abort();
        for (int i = p0 + 1; i < n; ++i) {
            double f = aug[i * s + p0];
            if (f == 0.0) continue;
            double q = f / pv;
            for (int j = p0 + 1; j < s; ++j) aug[i * s + j] -= q * aug[p0 * s + j];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        for (int c = 0; c < k; ++c) {
            double v = aug[i * s + n + c];
            for (int j = i + 1; j < n; ++j) v -= aug[i * s + j] * x[j * k + c];
            x[i * k + c] = v / aug[i * s + i];
        }
    }
    free(aug);
    free(sc);
}

static void solve_dare(const double *a, const double *b, const double *q, const double *r,
                       int n, int m, double *p_out, double *k_out) {
    int nn = n * n, n2 = 2 * n;
    double *lr = malloc((size_t)(m * m) * sizeof(double));
    double *bt = malloc((size_t)(m * n) * sizeof(double));
    double *rbt = malloc((size_t)(m * n) * sizeof(double));
    double *ak = malloc((size_t)nn * sizeof(double));
    double *gk = malloc((size_t)nn * sizeof(double));
    double *hk = malloc((size_t)nn * sizeof(double));
    double *wk = malloc((size_t)nn * sizeof(double));
    double *rhs = malloc((size_t)(n * n2) * sizeof(double));
    double *x12 = malloc((size_t)(n * n2) * sizeof(double));
    double *x1 = malloc((size_t)nn * sizeof(double));
    double *x2 = malloc((size_t)nn * sizeof(double));
    double *t1 = malloc((size_t)nn * sizeof(double));
    double *t2 = malloc((size_t)nn * sizeof(double));
    double *an = malloc((size_t)nn * sizeof(double));
    double *gn = malloc((size_t)nn * sizeof(double));
    double *hn = malloc((size_t)nn * sizeof(double));
    if (!lr || !bt || !rbt || !ak || !gk || !hk || !wk || !rhs || !x12 || !x1 || !x2 || !t1 || !t2 || !an || !gn || !hn) abort();

    chol_factor(r, lr, m);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j) bt[j * n + i] = b[i * m + j];
    chol_solve_mat(lr, bt, rbt, m, n);
    mat_mul(b, rbt, gk, n, m, n);
    symmetrize(gk, n);
    memcpy(ak, a, (size_t)nn * sizeof(double));
    memcpy(hk, q, (size_t)nn * sizeof(double));

    for (int it = 0; it < 60; ++it) {
        mat_mul(gk, hk, wk, n, n, n);
        for (int i = 0; i < n; ++i) wk[i * n + i] += 1.0;
        for (int i = 0; i < n; ++i) {
            memcpy(rhs + i * n2, ak + i * n, (size_t)n * sizeof(double));
            memcpy(rhs + i * n2 + n, gk + i * n, (size_t)n * sizeof(double));
        }
        lu_solve_mat(wk, rhs, x12, n, n2);
        for (int i = 0; i < n; ++i) {
            memcpy(x1 + i * n, x12 + i * n2, (size_t)n * sizeof(double));
            memcpy(x2 + i * n, x12 + i * n2 + n, (size_t)n * sizeof(double));
        }
        mat_mul(ak, x1, an, n, n, n);
        mat_mul_t(x2, ak, t1, n, n, n);
        mat_mul(ak, t1, t2, n, n, n);
        for (int i = 0; i < nn; ++i) gn[i] = gk[i] + t2[i];
        symmetrize(gn, n);
        mat_mul(hk, x1, t1, n, n, n);
        mat_t_mul(ak, t1, t2, n, n, n);
        for (int i = 0; i < nn; ++i) hn[i] = hk[i] + t2[i];
        symmetrize(hn, n);

        for (int i = 0; i < nn; ++i) t1[i] = hn[i] - hk[i];
        double diff = norm_inf(t1, n, n);
        double hnorm = fmax(1.0, norm_inf(hn, n, n));
        double anorm = norm_inf(an, n, n);
        memcpy(ak, an, (size_t)nn * sizeof(double));
        memcpy(gk, gn, (size_t)nn * sizeof(double));
        memcpy(hk, hn, (size_t)nn * sizeof(double));
        if (diff <= 1e-13 * hnorm && (anorm < 1e-10 || (it >= 4 && diff == 0.0))) break;
    }
    memcpy(p_out, hk, (size_t)nn * sizeof(double));
    double *pb = malloc((size_t)(n * m) * sizeof(double));
    double *smat = malloc((size_t)(m * m) * sizeof(double));
    double *ls = malloc((size_t)(m * m) * sizeof(double));
    double *pa = malloc((size_t)nn * sizeof(double));
    double *btpa = malloc((size_t)(m * n) * sizeof(double));
    if (!pb || !smat || !ls || !pa || !btpa) abort();
    mat_mul(hk, b, pb, n, n, m);
    mat_t_mul(b, pb, smat, m, n, m);
    for (int i = 0; i < m * m; ++i) smat[i] += r[i];
    symmetrize(smat, m);
    chol_factor(smat, ls, m);
    mat_mul(hk, a, pa, n, n, n);
    mat_t_mul(b, pa, btpa, m, n, n);
    chol_solve_mat(ls, btpa, k_out, m, n);

    free(lr); free(bt); free(rbt); free(ak); free(gk); free(hk); free(wk);
    free(rhs); free(x12); free(x1); free(x2); free(t1); free(t2); free(an); free(gn); free(hn);
    free(pb); free(smat); free(ls); free(pa); free(btpa);
}

static void expm_pade6(const double *a, double *out, int n) {
    int nn = n * n;
    double n1 = norm_1(a, n, n);
    if (n1 == 0.0) {
        memset(out, 0, (size_t)nn * sizeof(double));
        for (int i = 0; i < n; ++i) out[i * n + i] = 1.0;
        return;
    }
    int s = 0;
    double pow2 = 1.0;
    while (n1 > 0.25 * pow2 && s < 60) { ++s; pow2 *= 2.0; }
    double *x = malloc((size_t)nn * sizeof(double));
    double *x2 = malloc((size_t)nn * sizeof(double));
    double *x4 = malloc((size_t)nn * sizeof(double));
    double *x6 = malloc((size_t)nn * sizeof(double));
    double *tm = malloc((size_t)nn * sizeof(double));
    double *u = malloc((size_t)nn * sizeof(double));
    double *v = malloc((size_t)nn * sizeof(double));
    double *d6 = malloc((size_t)nn * sizeof(double));
    double *u2 = malloc((size_t)nn * sizeof(double));
    double *rd = malloc((size_t)nn * sizeof(double));
    if (!x || !x2 || !x4 || !x6 || !tm || !u || !v || !d6 || !u2 || !rd) abort();

    for (int i = 0; i < nn; ++i) x[i] = a[i] / pow2;
    mat_mul(x, x, x2, n, n, n);
    mat_mul(x2, x2, x4, n, n, n);
    mat_mul(x2, x4, x6, n, n, n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int idx = i * n + j;
            tm[idx] = (i == j ? 332640.0 : 0.0) + 10080.0 * x2[idx] + 42.0 * x4[idx];
            v[idx] = (i == j ? 665280.0 : 0.0) + 75600.0 * x2[idx] + 840.0 * x4[idx] + x6[idx];
        }
    }
    mat_mul(x, tm, u, n, n, n);
    for (int i = 0; i < nn; ++i) { d6[i] = v[i] - u[i]; u2[i] = 2.0 * u[i]; }
    lu_solve_mat(d6, u2, rd, n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) out[i * n + j] = (i == j ? 1.0 : 0.0) + rd[i * n + j];
    for (int k = 0; k < s; ++k) {
        mat_mul(out, out, x, n, n, n);
        memcpy(out, x, (size_t)nn * sizeof(double));
    }
    free(x); free(x2); free(x4); free(x6); free(tm); free(u); free(v); free(d6); free(u2); free(rd);
}

static void c2d_zoh(const double *a, const double *b, int n, int m, double dt, double *ad, double *bd) {
    int q = n + m;
    double *mat = calloc((size_t)(q * q), sizeof(double));
    double *em = malloc((size_t)(q * q) * sizeof(double));
    if (!mat || !em) abort();
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) mat[r * q + c] = a[r * n + c] * dt;
        for (int c = 0; c < m; ++c) mat[r * q + n + c] = b[r * m + c] * dt;
    }
    expm_pade6(mat, em, q);
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) ad[r * n + c] = em[r * q + c];
        for (int c = 0; c < m; ++c) bd[r * m + c] = em[r * q + n + c];
    }
    free(mat); free(em);
}

static uint32_t run_dare(void) {
    double a[64], b[24], q[64], r[9], p[64], k[24];
    uint32_t h = 0;
    for (int t = 0; t < 100; ++t) {
        memset(a, 0, sizeof(a)); memset(b, 0, sizeof(b));
        memset(q, 0, sizeof(q)); memset(r, 0, sizeof(r));
        double s = 0.002 * t;
        for (int j = 0; j < 4; ++j) {
            int r0 = j * 2, r1 = r0 + 1;
            double ang = 0.12 + 0.05 * j + s;
            double rad = (j == 0) ? (1.03 + 0.0004 * t) : (0.96 - 0.02 * j);
            double ca = rad * cos(ang), sa = rad * sin(ang);
            a[r0 * 8 + r0] = ca; a[r0 * 8 + r1] = sa;
            a[r1 * 8 + r0] = -sa; a[r1 * 8 + r1] = ca;
            if (j < 3) a[r0 * 8 + (j + 1) * 2] = 0.04 + 0.0005 * t;
            int c0 = j % 3, c1 = (j + 1) % 3;
            double g = 0.20 + 0.001 * t;
            b[r0 * 3 + c0] = 0.25 * g;
            b[r1 * 3 + c0] = g;
            b[r1 * 3 + c1] = 0.35 * g;
        }
        for (int i = 0; i < 8; ++i) q[i * 8 + i] = 1.0 + 0.25 * i + 0.01 * t;
        r[0] = 0.20 + s; r[4] = 0.30 + s; r[8] = 0.25 + s;
        solve_dare(a, b, q, r, 8, 3, p, k);
        h = fold_vec(h, k, 24, 1e6);
    }
    return h;
}

static double clamp_box(double x, double lo, double hi) {
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

static uint32_t run_mpc(void) {
    enum { n = 4, m = 1, N = 15, nu = 15, nx = 60, nc = 45 };
    double ac[16] = {0,1,0,0, 0,-0.1,-0.981,0, 0,0,0,1, 0,0.2,21.582,0};
    double bc[4] = {0,1,0,-2};
    double ad[16], bd[4];
    c2d_zoh(ac, bc, n, m, 0.05, ad, bd);
    double Q[16] = {2,0,0,0, 0,0.2,0,0, 0,0,15,0, 0,0,0,0.5};
    double R[1] = {0.05};
    double PN[16], Kinf[4];
    solve_dare(ad, bd, Q, R, n, m, PN, Kinf);

    double acl[16];
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
            acl[r * n + c] = ad[r * n + c] - bd[r] * Kinf[c];

    double Sx[nx * n], Sv[nx * nu];
    memset(Sx, 0, sizeof(Sx)); memset(Sv, 0, sizeof(Sv));
    double apow[16] = {1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1};
    double apb[N][4];
    for (int k = 0; k < N; ++k) {
        mat_mul(apow, bd, apb[k], n, n, m);
        double an[16];
        mat_mul(apow, acl, an, n, n, n);
        memcpy(apow, an, sizeof(apow));
        memcpy(Sx + k * 16, apow, sizeof(apow));
    }
    for (int k = 0; k < N; ++k)
        for (int j = 0; j <= k; ++j)
            for (int r = 0; r < n; ++r) Sv[(k * n + r) * nu + j] = apb[k - j][r];

    double Ux[nu * n], Uv[nu * nu];
    memset(Ux, 0, sizeof(Ux)); memset(Uv, 0, sizeof(Uv));
    for (int j = 0; j < nu; ++j) Uv[j * nu + j] = 1.0;
    for (int c = 0; c < n; ++c) Ux[c] = -Kinf[c];
    for (int k = 1; k < N; ++k) {
        for (int c = 0; c < n; ++c) {
            double s = 0.0;
            for (int r = 0; r < n; ++r) s += Kinf[r] * Sx[((k - 1) * n + r) * n + c];
            Ux[k * n + c] = -s;
        }
        for (int j = 0; j < nu; ++j) {
            double s = 0.0;
            for (int r = 0; r < n; ++r) s += Kinf[r] * Sv[((k - 1) * n + r) * nu + j];
            Uv[k * nu + j] -= s;
        }
    }

    double Hs[nu * nu];
    memset(Hs, 0, sizeof(Hs));
    for (int k = 0; k < nu; ++k) Hs[k * nu + k] = 1.0;

    double Ac[nc * nu], Off[nc * n], scales[nc], clo[nc], chi[nc];
    int smap[nc];
    memset(Ac, 0, sizeof(Ac)); memset(Off, 0, sizeof(Off));
    for (int k = 0; k < N; ++k) {
        double s2 = 0.0;
        for (int j = 0; j < nu; ++j) s2 += Uv[k * nu + j] * Uv[k * nu + j];
        double sc = 1.0 / sqrt(s2);
        for (int j = 0; j < nu; ++j) Ac[k * nu + j] = Uv[k * nu + j] * sc;
        for (int c = 0; c < n; ++c) Off[k * n + c] = Ux[k * n + c];
        scales[k] = sc; clo[k] = -4.5; chi[k] = 4.5;
        smap[k] = (k + 1 < N) ? (k + 1) : k;
    }
    int row = N;
    for (int k = 0; k < N; ++k) {
        int coords[2] = {0, 2};
        double bnds[2] = {0.6, 0.30};
        for (int t = 0; t < 2; ++t) {
            int q = k * n + coords[t];
            double s2 = 0.0;
            for (int j = 0; j < nu; ++j) s2 += Sv[q * nu + j] * Sv[q * nu + j];
            double sc = 1.0 / sqrt(s2);
            for (int j = 0; j < nu; ++j) Ac[row * nu + j] = Sv[q * nu + j] * sc;
            for (int c = 0; c < n; ++c) Off[row * n + c] = Sx[q * n + c];
            scales[row] = sc; clo[row] = -bnds[t]; chi[row] = bnds[t];
            smap[row] = (k + 1 < N) ? (row + 2) : row;
            ++row;
        }
    }
    double gram[nu * nu], Mmat[nu * nu], LM0[nu * nu];
    mat_t_mul(Ac, Ac, gram, nu, nc, nu);
    symmetrize(gram, nu);
    double rho0 = clamp_box((double)nu / (double)nc, 0.05, 1e4);
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nu; ++j)
            Mmat[i * nu + j] = Hs[i * nu + j] + (i == j ? 1e-6 : 0.0) + rho0 * gram[i * nu + j];
    chol_factor(Mmat, LM0, nu);

    double x[4] = {-0.15, 0.0, 0.06, 0.0};
    double vw[nu] = {0}, zw[nc] = {0}, yw[nc] = {0};
    int has_warm = 0;
    uint32_t h = 0;
    for (int step = 0; step < 400; ++step) {
        if (step % 40 == 0) {
            double sgn = ((step / 40) & 1) == 0 ? 1.0 : -1.0;
            x[1] += sgn * 0.12; x[2] += sgn * 0.14; x[3] += sgn * 0.18;
        }
        double off[nc], lsc[nc], hsc[nc], av[nc];
        mat_vec(Off, x, off, nc, n);
        double v_unc = 0.0;
        for (int i = 0; i < nc; ++i) {
            lsc[i] = scales[i] * (clo[i] - off[i]);
            hsc[i] = scales[i] * (chi[i] - off[i]);
            double pv = clamp_box(0.0, lsc[i], hsc[i]);
            double err = fabs(pv) / scales[i];
            if (err > v_unc) v_unc = err;
        }
        double v[nu], z[nc], y[nc];
        if (v_unc == 0.0) {
            memset(v, 0, sizeof(v)); memset(z, 0, sizeof(z)); memset(y, 0, sizeof(y));
        } else {
            if (has_warm) {
                memcpy(v, vw, sizeof(v)); memcpy(z, zw, sizeof(z)); memcpy(y, yw, sizeof(y));
            } else {
                memset(v, 0, sizeof(v));
                for (int i = 0; i < nc; ++i) { z[i] = clamp_box(0.0, lsc[i], hsc[i]); y[i] = 0.0; }
            }
            double rho = rho0, inv_rho = 1.0 / rho0;
            double LM[nu * nu];
            memcpy(LM, LM0, sizeof(LM));
            int adapts = 0;
            for (int it = 1; it <= 10000; ++it) {
                double w[nc], atw[nu], rhs[nu], vt[nu], avt[nc];
                for (int i = 0; i < nc; ++i) w[i] = rho * z[i] - y[i];
                mat_t_vec(Ac, w, atw, nc, nu);
                for (int i = 0; i < nu; ++i) rhs[i] = 1e-6 * v[i] + atw[i];
                chol_solve_vec(LM, rhs, vt, nu);
                for (int i = 0; i < nu; ++i) v[i] = 1.6 * vt[i] - 0.6 * v[i];
                mat_vec(Ac, vt, avt, nc, nu);
                for (int i = 0; i < nc; ++i) {
                    double zhat = 1.6 * avt[i] - 0.6 * z[i];
                    double znew = clamp_box(zhat + inv_rho * y[i], lsc[i], hsc[i]);
                    y[i] += rho * (zhat - znew);
                    z[i] = znew;
                }
                if (it <= 3 || it % 5 == 0 || it == 10000) {
                    double hv[nu], aty[nu];
                    mat_vec(Ac, v, av, nc, nu);
                    double rp = 0.0, ps = 1.0;
                    for (int i = 0; i < nc; ++i) {
                        double pv = clamp_box(av[i], lsc[i], hsc[i]);
                        double e1 = fabs(av[i] - pv) / scales[i];
                        double e2 = fabs(av[i] - z[i]) / scales[i];
                        double s1 = fmax(fabs(av[i]), fabs(z[i])) / scales[i];
                        if (e1 > rp) rp = e1;
                        if (e2 > rp) rp = e2;
                        if (s1 > ps) ps = s1;
                    }
                    mat_vec(Hs, v, hv, nu, nu);
                    mat_t_vec(Ac, y, aty, nc, nu);
                    double rd = 0.0, ds = 1.0;
                    for (int i = 0; i < nu; ++i) {
                        double e = fabs(hv[i] + aty[i]);
                        double d1 = fmax(fabs(hv[i]), fabs(aty[i]));
                        if (e > rd) rd = e;
                        if (d1 > ds) ds = d1;
                    }
                    double rpn = rp / ps, rdn = rd / ds;
                    if (rpn <= 1e-8 && rdn <= 1e-8) break;
                    if (it >= 50 && it % 50 == 0 && adapts < 40) {
                        double ratio = sqrt(fmax(rpn, 1e-15) / fmax(rdn, 1e-15));
                        double cand = clamp_box(rho * ratio, 1e-6, 1e6);
                        if (cand > 2.5 * rho || cand < 0.4 * rho) {
                            rho = cand; inv_rho = 1.0 / rho;
                            for (int i = 0; i < nu; ++i)
                                for (int j = 0; j < nu; ++j)
                                    Mmat[i * nu + j] = Hs[i * nu + j] + (i == j ? 1e-6 : 0.0) + rho * gram[i * nu + j];
                            chol_factor(Mmat, LM, nu);
                        }
                        ++adapts;
                    }
                }
            }
        }
        double u0 = 0.0;
        for (int c = 0; c < n; ++c) u0 += Ux[c] * x[c];
        for (int j = 0; j < nu; ++j) u0 += Uv[j] * v[j];
        for (int k = 0; k < N - 1; ++k) vw[k] = v[k + 1];
        vw[N - 1] = 0.0;
        for (int i = 0; i < nc; ++i) {
            int j = smap[i];
            zw[i] = z[j] * (scales[i] / scales[j]);
            yw[i] = y[j] * (scales[j] / scales[i]);
        }
        has_warm = 1;
        double xn[4];
        for (int r = 0; r < 4; ++r) {
            double s = bd[r] * u0;
            for (int c = 0; c < 4; ++c) s += ad[r * 4 + c] * x[c];
            xn[r] = s;
        }
        memcpy(x, xn, sizeof(x));
        h = fold_q(h, u0, 1e5);
        h = fold_vec(h, x, 4, 1e5);
    }
    return h;
}

static void cdiv(double ar, double ai, double br, double bi, double *qr, double *qi) {
    if (fabs(br) >= fabs(bi)) {
        double q = bi / br, d = br + bi * q;
        *qr = (ar + ai * q) / d; *qi = (ai - ar * q) / d;
    } else {
        double q = br / bi, d = bi + br * q;
        *qr = (ar * q + ai) / d; *qi = (ai * q - ar) / d;
    }
}

static uint32_t run_bode(void) {
    enum { n = 8, m = 3, p = 3, s = 11 };
    double a[64] = {0}, b[24] = {0}, c[24] = {0};
    double d[9] = {0.05,0,0, 0,0.05,0, 0,0,0.05};
    for (int k = 0; k < 4; ++k) {
        int r0 = k * 2, r1 = r0 + 1;
        double wn = 1.5 + 2.2 * k, zeta = 0.18 + 0.06 * k;
        a[r0 * 8 + r1] = 1.0;
        a[r1 * 8 + r0] = -wn * wn;
        a[r1 * 8 + r1] = -2.0 * zeta * wn;
        if (k < 3) a[r1 * 8 + (k + 1) * 2] = 0.6;
        b[r1 * 3 + (k % 3)] = 1.0;
        b[r1 * 3 + ((k + 1) % 3)] = 0.3;
    }
    for (int i = 0; i < 3; ++i) {
        c[i * 8 + i * 2] = 1.0;
        c[i * 8 + i * 2 + 2] = 0.4;
    }
    uint32_t h = 0;
    double ad[64], bd[24];
    for (int i = 0; i < 10; ++i) {
        c2d_zoh(a, b, n, m, 0.01 * (i + 1), ad, bd);
        h = fold_vec(h, ad, 64, 1e6);
        h = fold_vec(h, bd, 24, 1e6);
    }
    double lw0 = log(0.1), dlw = (log(1000.0) - lw0) / 999.0;
    double aug[2 * n * s], xr[n * m], xi[n * m], gre[p * m], gim[p * m];
    for (int f = 0; f < 1000; ++f) {
        double w = exp(lw0 + f * dlw);
        memset(aug, 0, sizeof(aug));
        for (int r = 0; r < n; ++r) {
            for (int col = 0; col < n; ++col) {
                int idx = 2 * (r * s + col);
                aug[idx] = -a[r * n + col];
                if (r == col) aug[idx + 1] = w;
            }
            for (int col = 0; col < m; ++col) aug[2 * (r * s + n + col)] = b[r * m + col];
        }
        for (int k = 0; k < n; ++k) {
            int piv = k; double best = -1.0;
            for (int i = k; i < n; ++i) {
                int idx = 2 * (i * s + k);
                double mag = hypot(aug[idx], aug[idx + 1]);
                if (mag > best) { best = mag; piv = i; }
            }
            if (piv != k) {
                for (int j = k; j < s; ++j) {
                    int i1 = 2 * (k * s + j), i2 = 2 * (piv * s + j);
                    double tr = aug[i1], ti = aug[i1 + 1];
                    aug[i1] = aug[i2]; aug[i1 + 1] = aug[i2 + 1];
                    aug[i2] = tr; aug[i2 + 1] = ti;
                }
            }
            double pr = aug[2 * (k * s + k)], pi = aug[2 * (k * s + k) + 1];
            for (int i = k + 1; i < n; ++i) {
                int ik = 2 * (i * s + k);
                double ar = aug[ik], ai = aug[ik + 1];
                if (ar == 0.0 && ai == 0.0) continue;
                double qr, qi; cdiv(ar, ai, pr, pi, &qr, &qi);
                for (int j = k + 1; j < s; ++j) {
                    int ij = 2 * (i * s + j), kj = 2 * (k * s + j);
                    double kr = aug[kj], ki = aug[kj + 1];
                    aug[ij] -= qr * kr - qi * ki;
                    aug[ij + 1] -= qr * ki + qi * kr;
                }
            }
        }
        for (int i = n - 1; i >= 0; --i) {
            double dr = aug[2 * (i * s + i)], di = aug[2 * (i * s + i) + 1];
            for (int col = 0; col < m; ++col) {
                double sr = 0.0, si = 0.0;
                for (int j = i + 1; j < n; ++j) {
                    int ij = 2 * (i * s + j);
                    double ar = aug[ij], ai = aug[ij + 1];
                    double br = xr[j * m + col], bi = xi[j * m + col];
                    sr += ar * br - ai * bi; si += ar * bi + ai * br;
                }
                int rb = 2 * (i * s + n + col);
                cdiv(aug[rb] - sr, aug[rb + 1] - si, dr, di, &xr[i * m + col], &xi[i * m + col]);
            }
        }
        mat_mul(c, xr, gre, p, n, m);
        for (int i = 0; i < p * m; ++i) gre[i] += d[i];
        mat_mul(c, xi, gim, p, n, m);
        h = fold_vec(h, gre, 9, 1e6);
        h = fold_vec(h, gim, 9, 1e6);
    }
    return h;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    uint32_t h;
    if (!strcmp(argv[1], "dare")) h = run_dare();
    else if (!strcmp(argv[1], "mpc")) h = run_mpc();
    else if (!strcmp(argv[1], "bode")) h = run_bode();
    else return 2;
    printf("CHECK %u\n", (unsigned)h);
    return 0;
}
