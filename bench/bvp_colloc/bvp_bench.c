/* Exact apples-to-apples C11 baseline for the six-language BVP collocation benchmark. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define PI_VAL 3.141592653589793
#define FD_EPS 1.4901161193847656e-8
#define LOB_T1 0.17267316464601143
#define LOB_T3 0.8273268353539886

static int64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (int64_t)ts.tv_sec * 1000000000LL + (int64_t)ts.tv_nsec;
}

static uint32_t digest_vec(const double *v, int n) {
    uint32_t h = 2166136261u;
    for (int i = 0; i < n; i++) {
        double x = v[i] * 1.0e5;
        int64_t q = (x < 0.0) ? (int64_t)(x - 0.5) : (int64_t)(x + 0.5);
        uint64_t u = (uint64_t)q;
        for (int b = 0; b < 4; b++) {
            h = (h ^ (uint32_t)(u & 0xffu)) * 16777619u;
            u >>= 8;
        }
    }
    return h;
}

static int64_t lcg_next(int64_t s) {
    return (s * 1664525LL + 1013904223LL) % 2147483648LL;
}

static int64_t fill_rand(double *v, int n, int64_t s) {
    for (int i = 0; i < n; i++) {
        s = lcg_next(s);
        v[i] = (double)(s % 20001LL) / 10000.0 - 1.0;
    }
    return s;
}

static double pow2_inv_scale(double amax) {
    if (!(amax > 0.0) || !isfinite(amax)) return 0.0;
    int exp = 0;
    frexp(amax, &exp);
    int e = 1 - exp;
    if (e > 1020) e = 1020;
    if (e < -1020) e = -1020;
    return ldexp(1.0, e);
}

/* -------------------- Pivoted Equilibrated In-Place ABD Solver -------------------- */
typedef struct {
    int m, n, k;
    double *u;
    double *l;
    double *fin;
    int *piv;
    double *d_row;
    double *d_col;
} AbdFactor;

static void abd_free(AbdFactor *f) {
    free(f->u);
    free(f->l);
    free(f->fin);
    free(f->piv);
    free(f->d_row);
    free(f->d_col);
    f->u = f->l = f->fin = f->d_row = f->d_col = NULL;
    f->piv = NULL;
}

static int abd_factor(const double *a, const double *b, const double *c,
                      const double *ga, const double *gb, const double *gp,
                      int m, int n, int k, AbdFactor *out) {
    int nk = n + k;
    int rp = n + nk;
    int cp = n + rp;
    int m1 = m - 1;
    int nvars = (m + 1) * n + k;
    int u_rows = (m == 1) ? 0 : (m1 * n + rp);
    double *u = u_rows ? (double *)calloc((size_t)u_rows * (size_t)cp, sizeof(double)) : NULL;
    double *l = (m1 > 0) ? (double *)calloc((size_t)m1 * (size_t)n * (size_t)nk, sizeof(double)) : NULL;
    double *fin = (double *)calloc((size_t)rp * (size_t)rp, sizeof(double));
    int *piv = (int *)calloc((size_t)(m1 * n + rp), sizeof(int));
    double *d_row = (double *)calloc((size_t)nvars, sizeof(double));
    double *d_col = (double *)calloc((size_t)nvars, sizeof(double));
    double *r_norm = (double *)calloc((size_t)nvars, sizeof(double));
    double *rs = (double *)calloc((size_t)rp, sizeof(double));
    if (!fin || !piv || !d_row || !d_col || !r_norm || !rs || (u_rows && !u) || (m1 > 0 && !l)) {
        free(u); free(l); free(fin); free(piv); free(d_row); free(d_col); free(r_norm); free(rs);
        return 0;
    }

    for (int blk = 0; blk < m; blk++) {
        for (int r = 0; r < n; r++) {
            int ab_off = blk * n * n + r * n, c_off = blk * n * k + r * k;
            double s = 0.0;
            for (int j = 0; j < n; j++) {
                double v1 = fabs(a[ab_off + j]), v2 = fabs(b[ab_off + j]);
                if (v1 > s) s = v1;
                if (v2 > s) s = v2;
            }
            for (int j = 0; j < k; j++) { double v = fabs(c[c_off + j]); if (v > s) s = v; }
            double dr = pow2_inv_scale(s);
            if (dr == 0.0) { free(u); free(l); free(fin); free(piv); free(d_row); free(d_col); free(r_norm); free(rs); return 0; }
            int idx = blk * n + r;
            d_row[idx] = dr;
            double rn = dr * s;
            r_norm[idx] = (rn < 1.0) ? rn : 1.0;
        }
    }
    for (int r = 0; r < nk; r++) {
        double s = 0.0;
        for (int j = 0; j < n; j++) {
            double v1 = fabs(ga[r * n + j]), v2 = fabs(gb[r * n + j]);
            if (v1 > s) s = v1;
            if (v2 > s) s = v2;
        }
        for (int j = 0; j < k; j++) { double v = fabs(gp[r * k + j]); if (v > s) s = v; }
        double dr = pow2_inv_scale(s);
        if (dr == 0.0) { free(u); free(l); free(fin); free(piv); free(d_row); free(d_col); free(r_norm); free(rs); return 0; }
        int idx = m * n + r;
        d_row[idx] = dr;
        double rn = dr * s;
        r_norm[idx] = (rn < 1.0) ? rn : 1.0;
    }
    int p_col0 = (m + 1) * n;
    for (int blk = 0; blk < m; blk++) {
        int c0 = blk * n;
        for (int r = 0; r < n; r++) {
            double dr = d_row[c0 + r];
            int ab_off = blk * n * n + r * n, c_off = blk * n * k + r * k;
            for (int j = 0; j < n; j++) {
                double va = fabs(dr * a[ab_off + j]), vb = fabs(dr * b[ab_off + j]);
                if (va > d_col[c0 + j]) d_col[c0 + j] = va;
                if (vb > d_col[c0 + n + j]) d_col[c0 + n + j] = vb;
            }
            for (int j = 0; j < k; j++) {
                double vc = fabs(dr * c[c_off + j]);
                if (vc > d_col[p_col0 + j]) d_col[p_col0 + j] = vc;
            }
        }
    }
    for (int r = 0; r < nk; r++) {
        double dr = d_row[m * n + r];
        for (int j = 0; j < n; j++) {
            double va = fabs(dr * ga[r * n + j]), vb = fabs(dr * gb[r * n + j]);
            if (va > d_col[j]) d_col[j] = va;
            if (vb > d_col[m * n + j]) d_col[m * n + j] = vb;
        }
        for (int j = 0; j < k; j++) {
            double vc = fabs(dr * gp[r * k + j]);
            if (vc > d_col[p_col0 + j]) d_col[p_col0 + j] = vc;
        }
    }
    for (int j = 0; j < nvars; j++) {
        double dc = pow2_inv_scale(d_col[j]);
        if (dc == 0.0) { free(u); free(l); free(fin); free(piv); free(d_row); free(d_col); free(r_norm); free(rs); return 0; }
        d_col[j] = dc;
    }

    memcpy(rs, &r_norm[m * n], (size_t)nk * sizeof(double));

    if (m == 1) {
        for (int r = 0; r < nk; r++) {
            double dr = d_row[n + r];
            for (int j = 0; j < n; j++) {
                fin[r * rp + j] = (dr * ga[r * n + j]) * d_col[j];
                fin[r * rp + n + j] = (dr * gb[r * n + j]) * d_col[n + j];
            }
            for (int j = 0; j < k; j++) fin[r * rp + 2 * n + j] = (dr * gp[r * k + j]) * d_col[2 * n + j];
        }
        for (int r = 0; r < n; r++) {
            int row = nk + r;
            double dr = d_row[r];
            for (int j = 0; j < n; j++) {
                fin[row * rp + j] = (dr * a[r * n + j]) * d_col[j];
                fin[row * rp + n + j] = (dr * b[r * n + j]) * d_col[n + j];
            }
            for (int j = 0; j < k; j++) fin[row * rp + 2 * n + j] = (dr * c[r * k + j]) * d_col[2 * n + j];
            rs[row] = r_norm[r];
        }
    } else {
        for (int r = 0; r < nk; r++) {
            double dr = d_row[m * n + r];
            for (int j = 0; j < n; j++) {
                u[r * cp + j] = (dr * ga[r * n + j]) * d_col[j];
                u[r * cp + 2 * n + j] = (dr * gb[r * n + j]) * d_col[m * n + j];
            }
            for (int j = 0; j < k; j++) u[r * cp + 3 * n + j] = (dr * gp[r * k + j]) * d_col[p_col0 + j];
        }
        for (int blk = 0; blk < m1; blk++) {
            int base = blk * n;
            for (int r = 0; r < n; r++) {
                int row = base + nk + r;
                int ab_off = blk * n * n + r * n;
                int c_off = blk * n * k + r * k;
                double dr = d_row[base + r];
                for (int j = 0; j < n; j++) {
                    u[row * cp + j] = (dr * a[ab_off + j]) * d_col[base + j];
                    u[row * cp + n + j] = (dr * b[ab_off + j]) * d_col[base + n + j];
                }
                for (int j = 0; j < k; j++) u[row * cp + 3 * n + j] = (dr * c[c_off + j]) * d_col[p_col0 + j];
                rs[nk + r] = r_norm[base + r];
            }
            for (int col = 0; col < n; col++) {
                int pr = col;
                double best = -1.0;
                for (int r = col; r < rp; r++) {
                    double v = fabs(u[(base + r) * cp + col]);
                    if (v > best) { best = v; pr = r; }
                }
                double pval = u[(base + pr) * cp + col];
                double pmag = fabs(pval);
                double scale = rs[pr];
                if (!isfinite(pval) || pmag == 0.0 || pmag <= 1.0e-14 * scale) {
                    free(u); free(l); free(fin); free(piv); free(d_row); free(d_col); free(r_norm); free(rs);
                    return 0;
                }
                if (pr != col) {
                    double *r1 = &u[(base + col) * cp];
                    double *r2 = &u[(base + pr) * cp];
                    for (int j = col; j < cp; j++) {
                        double tmp = r1[j]; r1[j] = r2[j]; r2[j] = tmp;
                    }
                    double ts = rs[col]; rs[col] = rs[pr]; rs[pr] = ts;
                }
                piv[base + col] = pr;
                double *rc = &u[(base + col) * cp];
                for (int r = col + 1; r < rp; r++) {
                    double *rj = &u[(base + r) * cp];
                    double a_jc = rj[col];
                    if (a_jc == 0.0) continue;
                    double mult = a_jc / pval;
                    rj[col] = mult;
                    for (int j = col + 1; j < cp; j++) {
                        rj[j] -= mult * rc[j];
                    }
                }
            }
            for (int col = 0; col < n; col++) {
                double *lcol = &l[(base + col) * nk];
                for (int s = 0; s < nk; s++) {
                    lcol[s] = u[(base + n + s) * cp + col];
                }
            }
            for (int s = 0; s < nk; s++) rs[s] = rs[n + s];
            if (blk + 1 < m1) {
                int nb = (blk + 1) * n;
                for (int r = 0; r < nk; r++) {
                    double *row = &u[(nb + r) * cp];
                    memcpy(row, row + n, (size_t)n * sizeof(double));
                    memset(row + n, 0, (size_t)n * sizeof(double));
                }
            }
        }
        int nb = m1 * n;
        for (int r = 0; r < nk; r++) {
            memcpy(&fin[r * rp], &u[(nb + r) * cp + n], (size_t)rp * sizeof(double));
        }
        for (int r = 0; r < n; r++) {
            int ab_off = m1 * n * n + r * n;
            int c_off = m1 * n * k + r * k;
            double dr = d_row[nb + r];
            double *row = &fin[(nk + r) * rp];
            for (int j = 0; j < n; j++) {
                row[j] = (dr * a[ab_off + j]) * d_col[nb + j];
                row[n + j] = (dr * b[ab_off + j]) * d_col[nb + n + j];
            }
            for (int j = 0; j < k; j++) row[2 * n + j] = (dr * c[c_off + j]) * d_col[p_col0 + j];
            rs[nk + r] = r_norm[nb + r];
        }
    }

    int piv_off = m1 * n;
    for (int col = 0; col < rp; col++) {
        int pr = col;
        double best = -1.0;
        for (int r = col; r < rp; r++) {
            double v = fabs(fin[r * rp + col]);
            if (v > best) { best = v; pr = r; }
        }
        double pval = fin[pr * rp + col];
        double pmag = fabs(pval);
        double scale = rs[pr];
        if (!isfinite(pval) || pmag == 0.0 || pmag <= 1.0e-14 * scale) {
            free(u); free(l); free(fin); free(piv); free(d_row); free(d_col); free(r_norm); free(rs);
            return 0;
        }
        if (pr != col) {
            double *r1 = &fin[col * rp];
            double *r2 = &fin[pr * rp];
            for (int j = col; j < rp; j++) {
                double tmp = r1[j]; r1[j] = r2[j]; r2[j] = tmp;
            }
            double ts = rs[col]; rs[col] = rs[pr]; rs[pr] = ts;
        }
        piv[piv_off + col] = pr;
        double *rc = &fin[col * rp];
        for (int r = col + 1; r < rp; r++) {
            double *rj = &fin[r * rp];
            double a_jc = rj[col];
            if (a_jc == 0.0) continue;
            double mult = a_jc / pval;
            rj[col] = mult;
            for (int j = col + 1; j < rp; j++) {
                rj[j] -= mult * rc[j];
            }
        }
    }

    free(r_norm); free(rs);
    out->m = m; out->n = n; out->k = k;
    out->u = u; out->l = l; out->fin = fin; out->piv = piv;
    out->d_row = d_row; out->d_col = d_col;
    return 1;
}

static int abd_solve(const AbdFactor *fac, const double *rhs, double *z) {
    int m = fac->m, n = fac->n, k = fac->k;
    int nk = n + k, rp = n + nk, cp = n + rp, m1 = m - 1, nvars = (m + 1) * n + k;
    double *srhs = (double *)malloc((size_t)nvars * sizeof(double));
    double *prhs = (double *)malloc((size_t)rp * sizeof(double));
    double *rhs_u = (m1 > 0) ? (double *)malloc((size_t)m1 * (size_t)n * sizeof(double)) : NULL;
    if (!srhs || !prhs || (m1 > 0 && !rhs_u)) { free(srhs); free(prhs); free(rhs_u); return 0; }
    for (int i = 0; i < nvars; i++) srhs[i] = rhs[i] * fac->d_row[i];

    memcpy(prhs, &srhs[m * n], (size_t)nk * sizeof(double));
    for (int blk = 0; blk < m1; blk++) {
        int base = blk * n;
        memcpy(&prhs[nk], &srhs[base], (size_t)n * sizeof(double));
        for (int c = 0; c < n; c++) {
            int pr = fac->piv[base + c];
            if (pr != c) {
                double tmp = prhs[c]; prhs[c] = prhs[pr]; prhs[pr] = tmp;
            }
            double pc = prhs[c];
            for (int j = c + 1; j < n; j++) {
                double mult = fac->u[(base + j) * cp + c];
                if (mult != 0.0) prhs[j] -= mult * pc;
            }
            const double *lcol = &fac->l[(base + c) * nk];
            for (int s = 0; s < nk; s++) {
                double mult = lcol[s];
                if (mult != 0.0) prhs[n + s] -= mult * pc;
            }
        }
        memcpy(&rhs_u[base], prhs, (size_t)n * sizeof(double));
        memmove(prhs, prhs + n, (size_t)nk * sizeof(double));
    }

    int piv_off = m1 * n;
    memcpy(&prhs[nk], &srhs[piv_off], (size_t)n * sizeof(double));
    for (int c = 0; c < rp; c++) {
        int pr = fac->piv[piv_off + c];
        if (pr != c) {
            double tmp = prhs[c]; prhs[c] = prhs[pr]; prhs[pr] = tmp;
        }
        double pc = prhs[c];
        for (int j = c + 1; j < rp; j++) {
            double mult = fac->fin[j * rp + c];
            if (mult != 0.0) prhs[j] -= mult * pc;
        }
    }
    for (int r = rp - 1; r >= 0; r--) {
        double sum = 0.0;
        const double *row = &fac->fin[r * rp];
        for (int j = r + 1; j < rp; j++) sum += row[j] * prhs[j];
        prhs[r] = (prhs[r] - sum) / row[r];
    }
    memcpy(&z[piv_off], prhs, (size_t)rp * sizeof(double));

    int zm_off = m * n, p_off = (m + 1) * n;
    for (int blk = m - 2; blk >= 0; blk--) {
        int base = blk * n;
        for (int r = n - 1; r >= 0; r--) {
            const double *urow = &fac->u[(base + r) * cp];
            double sum = 0.0;
            for (int j = r + 1; j < 2 * n; j++) sum += urow[j] * z[base + j];
            for (int j = 0; j < n; j++) sum += urow[2 * n + j] * z[zm_off + j];
            for (int j = 0; j < k; j++) sum += urow[3 * n + j] * z[p_off + j];
            z[base + r] = (rhs_u[base + r] - sum) / urow[r];
        }
    }
    for (int i = 0; i < nvars; i++) z[i] *= fac->d_col[i];
    free(srhs);
    free(prhs);
    free(rhs_u);
    return 1;
}

/* -------------------- 4th-Order Lobatto IIIA BVP Solver -------------------- */
typedef void (*OdeFn)(double x, const double *y, const double *p, double *out);
typedef void (*BcFn)(const double *ya, const double *yb, const double *p, double *out);

static double fd_perturb(double v) {
    double d = FD_EPS * (1.0 + fabs(v));
    double vp = v + d;
    return (isfinite(vp) && (vp - v) != 0.0) ? vp : (v - d);
}

static void hermite_eval_point(const double *x, const double *y, const double *f,
                               int nx, int n, double xq, double *s_out, double *sp_out) {
    int lo = 0, hi = nx - 1;
    while (hi - lo > 1) {
        int mid = lo + ((hi - lo) >> 1);
        if (xq < x[mid]) hi = mid; else lo = mid;
    }
    double h = x[lo + 1] - x[lo];
    double inv_h = 1.0 / h;
    double tv = (xq - x[lo]) * inv_h;
    int o0 = lo * n, o1 = (lo + 1) * n;
    for (int j = 0; j < n; j++) {
        double y0 = y[o0 + j], y1 = y[o1 + j];
        double f0 = f[o0 + j], f1 = f[o1 + j];
        double dy = y1 - y0;
        double a1 = h * f0;
        double a2 = 3.0 * dy - h * (2.0 * f0 + f1);
        double a3 = h * (f0 + f1) - 2.0 * dy;
        s_out[j] = y0 + tv * (a1 + tv * (a2 + tv * a3));
        if (sp_out) sp_out[j] = inv_h * (a1 + tv * (2.0 * a2 + 3.0 * tv * a3));
    }
}

static double vec_norm2(const double *v, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) { double a = fabs(v[i]); if (a > s) s = a; }
    if (s == 0.0) return 0.0;
    double inv = 1.0 / s, acc = 0.0;
    for (int i = 0; i < n; i++) { double q = v[i] * inv; acc += q * q; }
    return s * sqrt(acc);
}

static int colloc_residual(OdeFn fun, BcFn bc, const double *x, const double *y, const double *p,
                           int m, int n, int k, double *res, double *fn, double *ym, double *fm) {
    int nx = m + 1;
    for (int i = 0; i < nx; i++) {
        fun(x[i], &y[i * n], p, &fn[i * n]);
        for (int j = 0; j < n; j++) if (!isfinite(fn[i * n + j])) return 0;
    }
    for (int i = 0; i < m; i++) {
        double h = x[i + 1] - x[i], xm = x[i] + 0.5 * h, h8 = 0.125 * h, h6 = h / 6.0;
        int o0 = i * n, o1 = (i + 1) * n;
        for (int j = 0; j < n; j++) {
            ym[o0 + j] = 0.5 * (y[o0 + j] + y[o1 + j]) + h8 * (fn[o0 + j] - fn[o1 + j]);
        }
        fun(xm, &ym[o0], p, &fm[o0]);
        for (int j = 0; j < n; j++) {
            if (!isfinite(fm[o0 + j])) return 0;
            res[o0 + j] = (y[o1 + j] - y[o0 + j]) - h6 * (fn[o0 + j] + 4.0 * fm[o0 + j] + fn[o1 + j]);
            if (!isfinite(res[o0 + j])) return 0;
        }
    }
    bc(y, &y[m * n], p, &res[m * n]);
    for (int j = 0; j < n + k; j++) if (!isfinite(res[m * n + j])) return 0;
    return 1;
}

static void fd_point_jac(OdeFn fun, double x, const double *y, const double *p, const double *f0,
                         int n, int k, double *jy, double *jp) {
    double yp[8], pp[8], f1[8];
    memcpy(yp, y, (size_t)n * sizeof(double));
    for (int col = 0; col < n; col++) {
        double vj = y[col], vp = fd_perturb(vj), inv_d = 1.0 / (vp - vj);
        yp[col] = vp;
        fun(x, yp, p, f1);
        yp[col] = vj;
        for (int r = 0; r < n; r++) jy[r * n + col] = (f1[r] - f0[r]) * inv_d;
    }
    if (k > 0) {
        memcpy(pp, p, (size_t)k * sizeof(double));
        for (int col = 0; col < k; col++) {
            double vj = p[col], vp = fd_perturb(vj), inv_d = 1.0 / (vp - vj);
            pp[col] = vp;
            fun(x, y, pp, f1);
            pp[col] = vj;
            for (int r = 0; r < n; r++) jp[r * k + col] = (f1[r] - f0[r]) * inv_d;
        }
    }
}

static void colloc_jacobian(OdeFn fun, BcFn bc, const double *x, const double *y, const double *p,
                            const double *res, const double *fn, const double *ym, const double *fm,
                            int m, int n, int k, double *a, double *b, double *c,
                            double *ga, double *gb, double *gp) {
    int nk = n + k;
    const double *ya = y, *yb = &y[m * n], *g0 = &res[m * n];
    double tmp[8], g1[16];
    memcpy(tmp, ya, (size_t)n * sizeof(double));
    for (int col = 0; col < n; col++) {
        double vj = ya[col], vp = fd_perturb(vj), inv_d = 1.0 / (vp - vj);
        tmp[col] = vp; bc(tmp, yb, p, g1); tmp[col] = vj;
        for (int r = 0; r < nk; r++) ga[r * n + col] = (g1[r] - g0[r]) * inv_d;
    }
    memcpy(tmp, yb, (size_t)n * sizeof(double));
    for (int col = 0; col < n; col++) {
        double vj = yb[col], vp = fd_perturb(vj), inv_d = 1.0 / (vp - vj);
        tmp[col] = vp; bc(ya, tmp, p, g1); tmp[col] = vj;
        for (int r = 0; r < nk; r++) gb[r * n + col] = (g1[r] - g0[r]) * inv_d;
    }
    if (k > 0) {
        memcpy(tmp, p, (size_t)k * sizeof(double));
        for (int col = 0; col < k; col++) {
            double vj = p[col], vp = fd_perturb(vj), inv_d = 1.0 / (vp - vj);
            tmp[col] = vp; bc(ya, yb, tmp, g1); tmp[col] = vj;
            for (int r = 0; r < nk; r++) gp[r * k + col] = (g1[r] - g0[r]) * inv_d;
        }
    }
    double j0[64], j1[64], jm[64], p0[32], p1[32], pm[32];
    fd_point_jac(fun, x[0], y, p, fn, n, k, j0, p0);
    for (int i = 0; i < m; i++) {
        double h = x[i + 1] - x[i], xm = x[i] + 0.5 * h, h6 = h / 6.0, h2_12 = (h * h) / 12.0;
        int o0 = i * n, o1 = (i + 1) * n;
        fd_point_jac(fun, x[i + 1], &y[o1], p, &fn[o1], n, k, j1, p1);
        fd_point_jac(fun, xm, &ym[o0], p, &fm[o0], n, k, jm, pm);
        double *ai = &a[i * n * n], *bi = &b[i * n * n], *ci = &c[i * n * k];
        for (int r = 0; r < n; r++) {
            for (int col = 0; col < n; col++) {
                double jmj0 = 0.0, jmj1 = 0.0;
                for (int t = 0; t < n; t++) {
                    jmj0 += jm[r * n + t] * j0[t * n + col];
                    jmj1 += jm[r * n + t] * j1[t * n + col];
                }
                double diag = (r == col) ? 1.0 : 0.0;
                ai[r * n + col] = -diag - h6 * (j0[r * n + col] + 2.0 * jm[r * n + col]) - h2_12 * jmj0;
                bi[r * n + col] =  diag - h6 * (j1[r * n + col] + 2.0 * jm[r * n + col]) + h2_12 * jmj1;
            }
            for (int col = 0; col < k; col++) {
                double jmdp = 0.0;
                for (int t = 0; t < n; t++) jmdp += jm[r * n + t] * (p0[t * k + col] - p1[t * k + col]);
                ci[r * k + col] = -h6 * (p0[r * k + col] + 4.0 * pm[r * k + col] + p1[r * k + col]) - h2_12 * jmdp;
            }
        }
        memcpy(j0, j1, (size_t)(n * n) * sizeof(double));
        if (k > 0) memcpy(p0, p1, (size_t)(n * k) * sizeof(double));
    }
}

static int newton_converged(const double *x, const double *res, const double *fm,
                            int m, int n, int k, double col_tol, double bc_tol) {
    double ce = 0.0;
    for (int i = 0; i < m; i++) {
        double h = x[i + 1] - x[i];
        int o0 = i * n;
        for (int j = 0; j < n; j++) {
            double err = fabs(1.5 * res[o0 + j]) / (h * (1.0 + fabs(fm[o0 + j])));
            if (err > ce) ce = err;
        }
    }
    double be = 0.0;
    for (int r = 0; r < n + k; r++) {
        double e = fabs(res[m * n + r]);
        if (e > be) be = e;
    }
    return (ce <= col_tol && be <= bc_tol);
}

static void lobatto_rms(OdeFn fun, const double *x, const double *y, const double *p,
                        const double *fn, const double *fm, const double *res,
                        int m, int n, double *rms) {
    double s1[8], s3[8], f1[8], f3[8];
    double w1 = 49.0 / 180.0, w2 = 16.0 / 45.0;
    for (int i = 0; i < m; i++) {
        double x0 = x[i], h = x[i + 1] - x0, inv_h = 1.0 / h;
        int o0 = i * n, o1 = (i + 1) * n;
        for (int j = 0; j < n; j++) {
            double y0 = y[o0 + j], y1 = y[o1 + j], f0 = fn[o0 + j], fn1 = fn[o1 + j];
            double dy = y1 - y0, a1 = h * f0;
            double a2 = 3.0 * dy - h * (2.0 * f0 + fn1);
            double a3 = h * (f0 + fn1) - 2.0 * dy;
            s1[j] = y0 + LOB_T1 * (a1 + LOB_T1 * (a2 + LOB_T1 * a3));
            s3[j] = y0 + LOB_T3 * (a1 + LOB_T3 * (a2 + LOB_T3 * a3));
        }
        fun(x0 + LOB_T1 * h, s1, p, f1);
        fun(x0 + LOB_T3 * h, s3, p, f3);
        double q1 = 0.0, q2 = 0.0, q3 = 0.0;
        for (int j = 0; j < n; j++) {
            double y0 = y[o0 + j], y1 = y[o1 + j], f0 = fn[o0 + j], fn1 = fn[o1 + j];
            double dy = y1 - y0, a1 = h * f0;
            double a2 = 3.0 * dy - h * (2.0 * f0 + fn1);
            double a3 = h * (f0 + fn1) - 2.0 * dy;
            double sp1 = inv_h * (a1 + LOB_T1 * (2.0 * a2 + 3.0 * LOB_T1 * a3));
            double sp3 = inv_h * (a1 + LOB_T3 * (2.0 * a2 + 3.0 * LOB_T3 * a3));
            double r1 = (sp1 - f1[j]) / (1.0 + fabs(f1[j]));
            double r2 = (1.5 * res[o0 + j]) / (h * (1.0 + fabs(fm[o0 + j])));
            double r3 = (sp3 - f3[j]) / (1.0 + fabs(f3[j]));
            q1 += r1 * r1; q2 += r2 * r2; q3 += r3 * r3;
        }
        double integ = w1 * (q1 + q3) + w2 * q2;
        rms[i] = sqrt(integ > 0.0 ? integ : 0.0);
    }
}

typedef struct {
    int nx, n, k, converged;
    double *x, *y, *f, *p;
} BvpSol;

static void bvp_sol_free(BvpSol *s) {
    free(s->x); free(s->y); free(s->f); free(s->p);
    s->x = s->y = s->f = s->p = NULL;
}

static int bvp_solve_c(OdeFn fun, BcFn bc, const double *x0, const double *y0, const double *p0,
                       int nx0, int n, int k, double tol, int max_nodes, BvpSol *out) {
    int nx = nx0;
    double *x = (double *)malloc((size_t)nx * sizeof(double));
    double *y = (double *)malloc((size_t)nx * (size_t)n * sizeof(double));
    double *p = (k > 0) ? (double *)malloc((size_t)k * sizeof(double)) : NULL;
    memcpy(x, x0, (size_t)nx * sizeof(double));
    memcpy(y, y0, (size_t)nx * (size_t)n * sizeof(double));
    if (k > 0) memcpy(p, p0, (size_t)k * sizeof(double));
    double col_tol = 0.05 * tol;
    if (col_tol > 1.0e-4) col_tol = 1.0e-4;
    if (col_tol < 1.0e-13) col_tol = 1.0e-13;

    double *fn = NULL;
    int converged = 0;
    for (int mesh_it = 0; mesh_it <= 40; mesh_it++) {
        int m = nx - 1, nk = n + k, nvars = nx * n + k;
        double *res = (double *)malloc((size_t)nvars * sizeof(double));
        double *res2 = (double *)malloc((size_t)nvars * sizeof(double));
        double *neg_r = (double *)malloc((size_t)nvars * sizeof(double));
        free(fn);
        fn = (double *)malloc((size_t)nx * (size_t)n * sizeof(double));
        double *fn2 = (double *)malloc((size_t)nx * (size_t)n * sizeof(double));
        double *ym = (double *)malloc((size_t)m * (size_t)n * sizeof(double));
        double *ym2 = (double *)malloc((size_t)m * (size_t)n * sizeof(double));
        double *fm = (double *)malloc((size_t)m * (size_t)n * sizeof(double));
        double *fm2 = (double *)malloc((size_t)m * (size_t)n * sizeof(double));
        double *dz = (double *)malloc((size_t)nvars * sizeof(double));
        double *dz_sim = (double *)malloc((size_t)nvars * sizeof(double));
        double *y_try = (double *)malloc((size_t)nx * (size_t)n * sizeof(double));
        double *p_try = (k > 0) ? (double *)malloc((size_t)k * sizeof(double)) : NULL;
        double *a = (double *)malloc((size_t)m * (size_t)n * (size_t)n * sizeof(double));
        double *b = (double *)malloc((size_t)m * (size_t)n * (size_t)n * sizeof(double));
        double *c = (k > 0) ? (double *)malloc((size_t)m * (size_t)n * (size_t)k * sizeof(double)) : NULL;
        double *ga = (double *)malloc((size_t)nk * (size_t)n * sizeof(double));
        double *gb = (double *)malloc((size_t)nk * (size_t)n * sizeof(double));
        double *gp = (k > 0) ? (double *)malloc((size_t)nk * (size_t)k * sizeof(double)) : NULL;
        double *rms = (double *)malloc((size_t)m * sizeof(double));

        colloc_residual(fun, bc, x, y, p, m, n, k, res, fn, ym, fm);
        AbdFactor fac = {0};
        int has_fac = 0, jac_fresh = 0, reuse_cnt = 0, n_conv = 0;

        for (int it = 0; it < 30; it++) {
            if (!has_fac) {
                abd_free(&fac);
                colloc_jacobian(fun, bc, x, y, p, res, fn, ym, fm, m, n, k, a, b, c, ga, gb, gp);
                if (!abd_factor(a, b, c, ga, gb, gp, m, n, k, &fac)) { break; }
                for (int i = 0; i < nvars; i++) neg_r[i] = -res[i];
                abd_solve(&fac, neg_r, dz);
                has_fac = 1; jac_fresh = 1; reuse_cnt = 0;
            }
            double cost0 = vec_norm2(dz, nvars);
            if (cost0 == 0.0) {
                if (newton_converged(x, res, fm, m, n, k, col_tol, tol)) { n_conv = 1; break; }
                if (!jac_fresh) { has_fac = 0; continue; } else break;
            }

            double alpha = 1.0;
            int accepted = 0;
            for (int tr = 0; tr < 8; tr++) {
                for (int i = 0; i < nx * n; i++) y_try[i] = y[i] + alpha * dz[i];
                for (int i = 0; i < k; i++) p_try[i] = p[i] + alpha * dz[nx * n + i];
                if (!colloc_residual(fun, bc, x, y_try, p_try, m, n, k, res2, fn2, ym2, fm2)) {
                    alpha *= 0.5; continue;
                }
                for (int i = 0; i < nvars; i++) neg_r[i] = -res2[i];
                abd_solve(&fac, neg_r, dz_sim);
                double cost1 = vec_norm2(dz_sim, nvars);
                double sn_new = vec_norm2(y_try, nx * n);
                if (k > 0) { double sp = vec_norm2(p_try, k); if (sp > sn_new) sn_new = sp; }
                double step_lim = tol * sn_new;
                if (step_lim < 1.0e-30) step_lim = 1.0e-30;
                double ro_base = (sn_new > 1.0e-30) ? sn_new : 1.0e-30;
                int conv_ok = (newton_converged(x, res2, fm2, m, n, k, col_tol, tol) && cost1 <= step_lim);
                int ro_ok = (alpha == 1.0 && cost1 <= 1.0e-13 * ro_base &&
                             newton_converged(x, res2, fm2, m, n, k, tol, tol));
                if (conv_ok || ro_ok || cost1 < (1.0 - 0.1 * alpha) * cost0) {
                    memcpy(y, y_try, (size_t)nx * (size_t)n * sizeof(double));
                    if (k > 0) memcpy(p, p_try, (size_t)k * sizeof(double));
                    memcpy(res, res2, (size_t)nvars * sizeof(double));
                    memcpy(fn, fn2, (size_t)nx * (size_t)n * sizeof(double));
                    memcpy(ym, ym2, (size_t)m * (size_t)n * sizeof(double));
                    memcpy(fm, fm2, (size_t)m * (size_t)n * sizeof(double));
                    accepted = 1;
                    if (conv_ok || ro_ok) { n_conv = 1; break; }
                    if (alpha == 1.0 && cost1 <= 0.5 * cost0 && reuse_cnt < 4) {
                        memcpy(dz, dz_sim, (size_t)nvars * sizeof(double));
                        jac_fresh = 0; reuse_cnt++;
                    } else {
                        has_fac = 0; jac_fresh = 0; reuse_cnt = 0;
                    }
                    break;
                }
                alpha *= 0.5;
            }
            if (n_conv) break;
            if (!accepted) {
                if (!jac_fresh) { has_fac = 0; continue; }
                break;
            }
        }
        abd_free(&fac);
        lobatto_rms(fun, x, y, p, fn, fm, res, m, n, rms);
        double mres = 0.0;
        for (int i = 0; i < m; i++) if (rms[i] > mres) mres = rms[i];
        double bce = 0.0;
        for (int r = 0; r < nk; r++) { double e = fabs(res[m * n + r]); if (e > bce) bce = e; }

        int done = 0;
        if (n_conv && bce <= tol && mres <= tol) { converged = 1; done = 1; }
        else if (!n_conv || mesh_it == 40) { done = 1; }
        else {
            int *ins = (int *)calloc((size_t)m, sizeof(int));
            int tot = 0;
            for (int i = 0; i < m; i++) {
                double x0i = x[i], x1i = x[i + 1], h = x1i - x0i;
                if (rms[i] <= tol) ins[i] = 0;
                else if (rms[i] > 100.0 * tol) {
                    double xa = x0i + h / 3.0, xb = x0i + 2.0 * (h / 3.0);
                    ins[i] = (x0i < xa && xa < xb && xb < x1i) ? 2 : ((x0i < x0i + 0.5 * h && x0i + 0.5 * h < x1i) ? 1 : 0);
                } else {
                    double xm = x0i + 0.5 * h;
                    ins[i] = (x0i < xm && xm < x1i) ? 1 : 0;
                }
                tot += ins[i];
            }
            if (tot == 0 || nx + tot > max_nodes) { free(ins); done = 1; }
            else {
                int nx_new = nx + tot;
                double *xn = (double *)malloc((size_t)nx_new * sizeof(double));
                double *yn = (double *)malloc((size_t)nx_new * (size_t)n * sizeof(double));
                int dst = 0;
                for (int i = 0; i < m; i++) {
                    double x0i = x[i], h = x[i + 1] - x0i;
                    xn[dst] = x0i;
                    memcpy(&yn[dst * n], &y[i * n], (size_t)n * sizeof(double));
                    dst++;
                    if (ins[i] == 1) {
                        xn[dst] = x0i + 0.5 * h;
                        hermite_eval_point(x, y, fn, nx, n, xn[dst], &yn[dst * n], NULL);
                        dst++;
                    } else if (ins[i] == 2) {
                        double h3 = h / 3.0;
                        xn[dst] = x0i + h3;
                        hermite_eval_point(x, y, fn, nx, n, xn[dst], &yn[dst * n], NULL);
                        dst++;
                        xn[dst] = x0i + 2.0 * h3;
                        hermite_eval_point(x, y, fn, nx, n, xn[dst], &yn[dst * n], NULL);
                        dst++;
                    }
                }
                xn[dst] = x[m];
                memcpy(&yn[dst * n], &y[m * n], (size_t)n * sizeof(double));
                free(ins); free(x); free(y);
                x = xn; y = yn; nx = nx_new;
            }
        }
        free(res); free(res2); free(neg_r); free(fn2); free(ym); free(ym2); free(fm); free(fm2);
        free(dz); free(dz_sim); free(y_try); free(p_try);
        free(a); free(b); free(c); free(ga); free(gb); free(gp); free(rms);
        if (done) break;
    }
    out->nx = nx; out->n = n; out->k = k; out->converged = converged;
    out->x = x; out->y = y; out->f = fn; out->p = p;
    return converged;
}

/* -------------------- Benchmark Problems -------------------- */
static void bratu_ode(double x, const double *y, const double *p, double *out) {
    (void)x; (void)p;
    out[0] = y[1];
    out[1] = -exp(y[0]);
}
static void bratu_bc(const double *ya, const double *yb, const double *p, double *out) {
    (void)p;
    out[0] = ya[0]; out[1] = yb[0];
}
static void mathieu_ode(double x, const double *y, const double *p, double *out) {
    out[0] = y[1];
    out[1] = -(p[0] - 10.0 * cos(2.0 * x)) * y[0];
}
static void mathieu_bc(const double *ya, const double *yb, const double *p, double *out) {
    (void)p;
    out[0] = ya[1]; out[1] = yb[1]; out[2] = ya[0] - 1.0;
}
static void blasius_ode(double x, const double *y, const double *p, double *out) {
    (void)x; (void)p;
    out[0] = y[1]; out[1] = y[2]; out[2] = -0.5 * y[0] * y[2];
}
static void blasius_bc(const double *ya, const double *yb, const double *p, double *out) {
    (void)p;
    out[0] = ya[0]; out[1] = ya[1]; out[2] = yb[1] - 1.0;
}
static void layer_ode(double x, const double *y, const double *p, double *out) {
    (void)p;
    double eps = 1.0e-3;
    double rhs = -eps * PI_VAL * PI_VAL * cos(PI_VAL * x) - PI_VAL * x * sin(PI_VAL * x);
    out[0] = y[1];
    out[1] = (rhs - x * y[1]) / eps;
}
static void layer_bc(const double *ya, const double *yb, const double *p, double *out) {
    (void)p;
    out[0] = ya[0] + 2.0; out[1] = yb[0];
}

static void fill_linspace(double *x, double a, double b, int n) {
    for (int i = 0; i < n; i++) x[i] = (i == n - 1) ? b : a + (b - a) * ((double)i / (double)(n - 1));
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    const char *work = argv[1];
    if (strcmp(work, "suite20") == 0) {
        double xb[11], yb[22] = {0}, xm[21], ym[42], pm[1] = {7.0}, xbl[13], ybl[39];
        fill_linspace(xb, 0.0, 1.0, 11);
        fill_linspace(xm, 0.0, PI_VAL, 21);
        for (int i = 0; i < 21; i++) { ym[2*i] = cos(2.0 * xm[i]); ym[2*i+1] = -2.0 * sin(2.0 * xm[i]); }
        fill_linspace(xbl, 0.0, 12.0, 13);
        for (int i = 0; i < 13; i++) { ybl[3*i] = xbl[i]; ybl[3*i+1] = 1.0; ybl[3*i+2] = 0.0; }
        BvpSol s1 = {0}, s2 = {0}, s3 = {0};
        int64_t t0 = now_ns();
        for (int r = 0; r < 20; r++) {
            bvp_sol_free(&s1); bvp_sol_free(&s2); bvp_sol_free(&s3);
            bvp_solve_c(bratu_ode, bratu_bc, xb, yb, NULL, 11, 2, 0, 1.0e-6, 15000, &s1);
            bvp_solve_c(mathieu_ode, mathieu_bc, xm, ym, pm, 21, 2, 1, 1.0e-6, 15000, &s2);
            bvp_solve_c(blasius_ode, blasius_bc, xbl, ybl, NULL, 13, 3, 0, 1.0e-6, 15000, &s3);
        }
        int64_t ns = now_ns() - t0;
        double e1a[2], e1b[2], e2[2], e3a[3], e3b[3];
        hermite_eval_point(s1.x, s1.y, s1.f, s1.nx, 2, 0.5, e1a, NULL);
        hermite_eval_point(s1.x, s1.y, s1.f, s1.nx, 2, 0.0, e1b, NULL);
        hermite_eval_point(s2.x, s2.y, s2.f, s2.nx, 2, PI_VAL, e2, NULL);
        hermite_eval_point(s3.x, s3.y, s3.f, s3.nx, 3, 0.0, e3a, NULL);
        hermite_eval_point(s3.x, s3.y, s3.f, s3.nx, 3, 12.0, e3b, NULL);
        double vals[6] = {e1a[0], e1b[1], s2.p[0], e2[0], e3a[2], e3b[0]};
        printf("CHECK %u %d %lld\n", digest_vec(vals, 6), s1.nx + s2.nx + s3.nx, (long long)ns);
        bvp_sol_free(&s1); bvp_sol_free(&s2); bvp_sol_free(&s3);
        return 0;
    } else if (strcmp(work, "layer") == 0) {
        double xl[21], yl[42];
        fill_linspace(xl, -1.0, 1.0, 21);
        for (int i = 0; i < 21; i++) {
            yl[2*i] = cos(PI_VAL * xl[i]) + xl[i];
            yl[2*i+1] = -PI_VAL * sin(PI_VAL * xl[i]) + 1.0;
        }
        BvpSol s = {0};
        int64_t t0 = now_ns();
        bvp_solve_c(layer_ode, layer_bc, xl, yl, NULL, 21, 2, 0, 1.0e-8, 15000, &s);
        int64_t ns = now_ns() - t0;
        double xqs[7] = {-0.5, -0.05, -0.02, 0.0, 0.02, 0.05, 0.5};
        double ys[14];
        for (int i = 0; i < 7; i++) hermite_eval_point(s.x, s.y, s.f, s.nx, 2, xqs[i], &ys[2*i], NULL);
        printf("CHECK %u %d %lld\n", digest_vec(ys, 14), s.nx, (long long)ns);
        bvp_sol_free(&s);
        return 0;
    } else if (strcmp(work, "abd50") == 0) {
        int m = 500, n = 4, k = 2, nk = 6, dim = (m + 1) * n + k;
        double *a = (double *)malloc((size_t)(m * n * n) * sizeof(double));
        double *b = (double *)malloc((size_t)(m * n * n) * sizeof(double));
        double *c = (double *)malloc((size_t)(m * n * k) * sizeof(double));
        double *ga = (double *)malloc((size_t)(nk * n) * sizeof(double));
        double *gb = (double *)malloc((size_t)(nk * n) * sizeof(double));
        double *gp = (double *)malloc((size_t)(nk * k) * sizeof(double));
        double *rhs = (double *)malloc((size_t)dim * sizeof(double));
        double *z = (double *)malloc((size_t)dim * sizeof(double));
        int64_t s = 12345;
        s = fill_rand(a, m * n * n, s);
        s = fill_rand(b, m * n * n, s);
        s = fill_rand(c, m * n * k, s);
        s = fill_rand(ga, nk * n, s);
        s = fill_rand(gb, nk * n, s);
        s = fill_rand(gp, nk * k, s);
        s = fill_rand(rhs, dim, s);
        for (int i = 0; i < m; i++) {
            for (int r = 0; r < n; r++) {
                a[i * n * n + r * n + r] -= 4.0;
                b[i * n * n + r * n + r] += 4.0;
            }
        }
        int64_t t0 = now_ns();
        for (int rep = 0; rep < 50; rep++) {
            AbdFactor fac = {0};
            if (!abd_factor(a, b, c, ga, gb, gp, m, n, k, &fac)) return 2;
            abd_solve(&fac, rhs, z);
            abd_free(&fac);
        }
        int64_t ns = now_ns() - t0;
        printf("CHECK %u 50 %lld\n", digest_vec(z, dim), (long long)ns);
        free(a); free(b); free(c); free(ga); free(gb); free(gp); free(rhs); free(z);
        return 0;
    }
    return 1;
}
