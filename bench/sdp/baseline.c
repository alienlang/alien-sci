/* C11 arm for the 6-language SDP benchmark (identical algorithms, ASan+UBSan+LSan clean). */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const double SDP_EPS = 2.220446049250313e-16;
static const double SQRT2 = 1.4142135623730951;
static const double INV_SQRT2 = 0.7071067811865475;

static int64_t mix_val(int64_t h, double x, double scale) {
    double v = scale * x;
    int64_t q = (int64_t)(v + (v < 0.0 ? -0.5 : 0.5));
    return (h * 65599 + q) & 2147483647LL;
}

static double dot_n(const double *a, const double *b, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

static double norm2_n(const double *a, int n) {
    return sqrt(dot_n(a, a, n));
}

static double norm_inf_n(const double *a, int n) {
    double m = 0.0;
    for (int i = 0; i < n; i++) {
        double v = fabs(a[i]);
        if (v > m) m = v;
    }
    return m;
}

static double hypot_safe(double a, double b) {
    double aa = fabs(a), bb = fabs(b);
    double hi = aa > bb ? aa : bb;
    double lo = aa > bb ? bb : aa;
    if (hi == 0.0) return 0.0;
    double r = lo / hi;
    return hi * sqrt(1.0 + r * r);
}

static void sym_mat(double *dst, int n, int64_t seed) {
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            int64_t k = (int64_t)i * 131 + (int64_t)j * 17 + seed;
            int64_t h = ((k ^ (k >> 7)) * 2654435761LL) & 2147483647LL;
            double v = (double)(h % 20001) / 10000.0 - 1.0;
            if (i == j) dst[i * n + i] = 2.0 * v;
            else { dst[i * n + j] = v; dst[j * n + i] = v; }
        }
    }
}

static void svec(const double *mat, double *out, int n) {
    int k = 0;
    for (int i = 0; i < n; i++) {
        out[k++] = mat[i * n + i];
        for (int j = i + 1; j < n; j++) {
            out[k++] = SQRT2 * 0.5 * (mat[i * n + j] + mat[j * n + i]);
        }
    }
}

static void smat(const double *v, double *out, int n) {
    int k = 0;
    for (int i = 0; i < n; i++) {
        out[i * n + i] = v[k++];
        for (int j = i + 1; j < n; j++) {
            double val = INV_SQRT2 * v[k++];
            out[i * n + j] = val;
            out[j * n + i] = val;
        }
    }
}

/* Exact TRED2 + TQL2 returning ascending eigenvalues d[0..n-1] and Q^T (row r = eigenvector r). */
static void sym_eig_qt(const double *mat, double *d, double *qt, int n) {
    int nn = n * n;
    double *z = (double *)malloc((size_t)nn * sizeof(double));
    double *e = (double *)calloc((size_t)n, sizeof(double));
    double *hs = (double *)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++) {
        z[i * n + i] = mat[i * n + i];
        for (int j = i + 1; j < n; j++) {
            double avg = 0.5 * (mat[i * n + j] + mat[j * n + i]);
            z[i * n + j] = avg;
            z[j * n + i] = avg;
        }
    }
    for (int i = n - 1; i >= 1; i--) {
        int l = i - 1;
        if (l == 0) { e[1] = z[n]; hs[1] = 0.0; continue; }
        double sc = 0.0;
        for (int k = 0; k <= l; k++) sc += fabs(z[i * n + k]);
        if (!(sc > 1e-300)) { e[i] = 0.0; hs[i] = 0.0; continue; }
        double h0 = 0.0;
        for (int k = 0; k <= l; k++) {
            double v = z[i * n + k] / sc;
            z[i * n + k] = v;
            h0 += v * v;
        }
        double f = z[i * n + l];
        double g = f < 0.0 ? sqrt(h0) : -sqrt(h0);
        e[i] = sc * g;
        double h = h0 - f * g;
        z[i * n + l] = f - g;
        for (int k = 0; k <= l; k++) e[k] = 0.0;
        for (int j = 0; j <= l; j++) {
            double uj = z[i * n + j];
            double s = z[j * n + j] * uj;
            for (int k = 0; k < j; k++) {
                double ajk = z[j * n + k];
                s += ajk * z[i * n + k];
                e[k] += ajk * uj;
            }
            e[j] += s;
        }
        double inv_h = 1.0 / h;
        double fdot = 0.0;
        for (int k = 0; k <= l; k++) {
            e[k] *= inv_h;
            fdot += z[i * n + k] * e[k];
        }
        double hh = fdot / (2.0 * h);
        for (int k = 0; k <= l; k++) e[k] -= hh * z[i * n + k];
        for (int j = 0; j <= l; j++) {
            double fj = z[i * n + j], gj = e[j];
            for (int k = 0; k <= j; k++) {
                z[j * n + k] -= fj * e[k] + gj * z[i * n + k];
            }
        }
        hs[i] = h;
    }
    for (int k = 0; k < n; k++) d[k] = z[k * n + k];
    for (int k = 0; k < n - 1; k++) e[k] = e[k + 1];
    e[n - 1] = 0.0;
    memset(qt, 0, (size_t)nn * sizeof(double));
    for (int i = 0; i < n; i++) qt[i * n + i] = 1.0;
    for (int i = 2; i < n; i++) {
        if (hs[i] == 0.0) continue;
        double inv_h = 1.0 / hs[i];
        const double *ui = z + i * n;
        for (int j = 0; j < i; j++) {
            double *qj = qt + j * n;
            double g = 0.0;
            for (int k = 0; k < i; k++) g += qj[k] * ui[k];
            double fac = g * inv_h;
            for (int k = 0; k < i; k++) qj[k] -= fac * ui[k];
        }
    }
    for (int l = 0; l < n; l++) {
        for (int iter = 0; iter < 80; iter++) {
            int m = l;
            while (m < n - 1) {
                double dd = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) <= SDP_EPS * dd) break;
                m++;
            }
            if (m == l) break;
            double g0 = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r0 = hypot_safe(g0, 1.0);
            double g = d[m] - d[l] + e[l] / (g0 + (g0 < 0.0 ? -r0 : r0));
            double s = 1.0, c = 1.0, p = 0.0;
            int broke = 0;
            for (int i = m - 1; i >= l; i--) {
                double f = s * e[i];
                double b = c * e[i];
                double r = hypot_safe(f, g);
                e[i + 1] = r;
                if (r == 0.0) {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    broke = 1;
                    break;
                }
                s = f / r;
                c = g / r;
                double g1 = d[i + 1] - p;
                double r2 = (d[i] - g1) * s + 2.0 * c * b;
                p = s * r2;
                d[i + 1] = g1 + p;
                g = c * r2 - b;
                double *qi = qt + i * n;
                double *qi1 = qt + (i + 1) * n;
                for (int k = 0; k < n; k++) {
                    double q0 = qi[k], q1 = qi1[k];
                    qi[k] = c * q0 - s * q1;
                    qi1[k] = s * q0 + c * q1;
                }
            }
            if (!broke) {
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        }
    }
    for (int i = 0; i < n - 1; i++) {
        int best = i;
        for (int j = i + 1; j < n; j++) if (d[j] < d[best]) best = j;
        if (best != i) {
            double td = d[i]; d[i] = d[best]; d[best] = td;
            double *qi = qt + i * n, *qb = qt + best * n;
            for (int k = 0; k < n; k++) { double t = qi[k]; qi[k] = qb[k]; qb[k] = t; }
        }
    }
    free(z); free(e); free(hs);
}

static void project_psd_mat(const double *mat, double *pos, int n) {
    int nn = n * n;
    double *d = (double *)malloc((size_t)n * sizeof(double));
    double *qt = (double *)malloc((size_t)nn * sizeof(double));
    sym_eig_qt(mat, d, qt, n);
    int npos = 0;
    for (int r = 0; r < n; r++) if (d[r] > 0.0) npos++;
    if (npos == 0) {
        memset(pos, 0, (size_t)nn * sizeof(double));
    } else if (npos == n) {
        memcpy(pos, mat, (size_t)nn * sizeof(double));
    } else if (npos * 2 <= n) {
        memset(pos, 0, (size_t)nn * sizeof(double));
        for (int r = 0; r < n; r++) {
            if (d[r] <= 0.0) continue;
            const double *qr = qt + r * n;
            for (int i = 0; i < n; i++) {
                double w = d[r] * qr[i];
                for (int j = i; j < n; j++) pos[i * n + j] += w * qr[j];
            }
        }
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) pos[j * n + i] = pos[i * n + j];
    } else {
        memcpy(pos, mat, (size_t)nn * sizeof(double));
        for (int r = 0; r < n; r++) {
            if (d[r] >= 0.0) continue;
            double lam = -d[r];
            const double *qr = qt + r * n;
            for (int i = 0; i < n; i++) {
                double w = lam * qr[i];
                for (int j = i; j < n; j++) pos[i * n + j] += w * qr[j];
            }
        }
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) pos[j * n + i] = pos[i * n + j];
    }
    free(d); free(qt);
}

static void project_psd_svec(const double *v, double *out, int n, double *mat_buf, double *d_buf, double *qt_buf) {
    int p = n * (n + 1) / 2;
    smat(v, mat_buf, n);
    sym_eig_qt(mat_buf, d_buf, qt_buf, n);
    int npos = 0;
    for (int r = 0; r < n; r++) if (d_buf[r] > 0.0) npos++;
    if (npos == 0) {
        memset(out, 0, (size_t)p * sizeof(double));
    } else if (npos == n) {
        memcpy(out, v, (size_t)p * sizeof(double));
    } else if (npos * 2 <= n) {
        memset(out, 0, (size_t)p * sizeof(double));
        for (int r = 0; r < n; r++) {
            if (d_buf[r] <= 0.0) continue;
            const double *qr = qt_buf + r * n;
            int k = 0;
            for (int i = 0; i < n; i++) {
                double w = d_buf[r] * qr[i];
                double w2 = SQRT2 * w;
                out[k++] += w * qr[i];
                for (int j = i + 1; j < n; j++) out[k++] += w2 * qr[j];
            }
        }
    } else {
        memcpy(out, v, (size_t)p * sizeof(double));
        for (int r = 0; r < n; r++) {
            if (d_buf[r] >= 0.0) continue;
            double lam = -d_buf[r];
            const double *qr = qt_buf + r * n;
            int k = 0;
            for (int i = 0; i < n; i++) {
                double w = lam * qr[i];
                double w2 = SQRT2 * w;
                out[k++] += w * qr[i];
                for (int j = i + 1; j < n; j++) out[k++] += w2 * qr[j];
            }
        }
    }
}

static int chol_factor(const double *a, double *l, int n) {
    memset(l, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) {
            double s = a[i * n + j];
            for (int k = 0; k < j; k++) s -= l[i * n + k] * l[j * n + k];
            l[i * n + j] = s / l[j * n + j];
        }
        double d = a[i * n + i];
        for (int k = 0; k < i; k++) d -= l[i * n + k] * l[i * n + k];
        if (!(d > 0.0)) return 0;
        l[i * n + i] = sqrt(d);
    }
    return 1;
}

static void chol_solve(const double *l, const double *rhs, double *x, int n) {
    memcpy(x, rhs, (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        double s = x[i];
        for (int k = 0; k < i; k++) s -= l[i * n + k] * x[k];
        x[i] = s / l[i * n + i];
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = x[i];
        for (int k = i + 1; k < n; k++) s -= l[k * n + i] * x[k];
        x[i] = s / l[i * n + i];
    }
}

static void chol_inv(const double *l, double *inv, int n) {
    double *ej = (double *)malloc((size_t)n * sizeof(double));
    double *col = (double *)malloc((size_t)n * sizeof(double));
    for (int j = 0; j < n; j++) {
        memset(ej, 0, (size_t)n * sizeof(double));
        ej[j] = 1.0;
        chol_solve(l, ej, col, n);
        for (int i = 0; i < n; i++) inv[i * n + j] = col[i];
    }
    free(ej); free(col);
}

static void solve_l_mat(const double *l, const double *b, double *y, int n) {
    memcpy(y, b, (size_t)n * (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < i; k++) {
            double lik = l[i * n + k];
            if (lik == 0.0) continue;
            for (int j = 0; j < n; j++) y[i * n + j] -= lik * y[k * n + j];
        }
        double invd = 1.0 / l[i * n + i];
        for (int j = 0; j < n; j++) y[i * n + j] *= invd;
    }
}

static double step_max_cong(const double *l, const double *dm, int n) {
    int nn = n * n;
    double *y = (double *)malloc((size_t)nn * sizeof(double));
    double *yt = (double *)malloc((size_t)nn * sizeof(double));
    double *g = (double *)malloc((size_t)nn * sizeof(double));
    double *d = (double *)malloc((size_t)n * sizeof(double));
    double *qt = (double *)malloc((size_t)nn * sizeof(double));
    solve_l_mat(l, dm, y, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) yt[j * n + i] = y[i * n + j];
    solve_l_mat(l, yt, g, n);
    sym_eig_qt(g, d, qt, n);
    double lmin = d[0];
    free(y); free(yt); free(g); free(d); free(qt);
    if (lmin < 0.0) {
        double a = -1.0 / lmin;
        return a < 1.0 ? a : 1.0;
    }
    return 1.0;
}

static void matmul_sym_r(const double *a, const double *bsym, double *dst, int n) {
    for (int i = 0; i < n; i++) {
        const double *ai = a + i * n;
        for (int j = 0; j < n; j++) {
            dst[i * n + j] = dot_n(ai, bsym + j * n, n);
        }
    }
}

/* Workload 1: HSDE-ADMM Max-Cut SDP (n=48, m=48, p=1176) with Ruiz + CSR Cholesky + alpha=1.5 + AA-II. */
typedef struct {
    int n, m, p, nnz;
    int *rptr;
    int *cols;
    double *vals;
    double *c_sv;
    double *b_vec;
} AdmmProb;

static int64_t run_admm48(const AdmmProb *pr) {
    int n = pr->n, m = pr->m, p = pr->p, nnz = pr->nnz;
    double *a_eq = (double *)malloc((size_t)nnz * sizeof(double));
    memcpy(a_eq, pr->vals, (size_t)nnz * sizeof(double));
    double *d_row = (double *)malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++) d_row[i] = 1.0;
    double e_cone = 1.0;
    for (int sw = 0; sw < 5; sw++) {
        for (int i = 0; i < m; i++) {
            double ss = 0.0;
            for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) ss += a_eq[k] * a_eq[k];
            double rn = sqrt(ss);
            if (rn > 1e-8) {
                double sc = 1.0 / sqrt(rn);
                if (sc < 1e-4) sc = 1e-4; else if (sc > 1e4) sc = 1e4;
                for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) a_eq[k] *= sc;
                d_row[i] *= sc;
            }
        }
        double crms = norm2_n(a_eq, nnz) / sqrt((double)p);
        if (crms > 1e-8) {
            double es = 1.0 / sqrt(crms);
            if (es < 1e-4) es = 1e-4; else if (es > 1e4) es = 1e4;
            for (int k = 0; k < nnz; k++) a_eq[k] *= es;
            e_cone *= es;
        }
    }
    double *b_eq = (double *)malloc((size_t)m * sizeof(double));
    double *c_eq = (double *)malloc((size_t)p * sizeof(double));
    for (int i = 0; i < m; i++) b_eq[i] = d_row[i] * pr->b_vec[i];
    double nb = norm2_n(b_eq, m);
    double sig_b = nb > 1e-8 ? fmin(1e4, fmax(1e-4, 1.0 / nb)) : 1.0;
    for (int i = 0; i < m; i++) b_eq[i] *= sig_b;
    for (int i = 0; i < p; i++) c_eq[i] = pr->c_sv[i] * e_cone;
    double nc = norm2_n(c_eq, p);
    double sig_c = nc > 1e-8 ? fmin(1e4, fmax(1e-4, 1.0 / nc)) : 1.0;
    for (int i = 0; i < p; i++) c_eq[i] *= sig_c;

    double *kmat = (double *)calloc((size_t)m * (size_t)m, sizeof(double));
    for (int i = 0; i < m; i++) {
        for (int j = i; j < m; j++) {
            int ka = pr->rptr[i], ha = pr->rptr[i + 1];
            int kb = pr->rptr[j], hb = pr->rptr[j + 1];
            double s = 0.0;
            while (ka < ha && kb < hb) {
                int ca = pr->cols[ka], cb = pr->cols[kb];
                if (ca == cb) { s += a_eq[ka] * a_eq[kb]; ka++; kb++; }
                else if (ca < cb) ka++;
                else kb++;
            }
            if (i == j) kmat[i * m + i] = 1.0 + s;
            else { kmat[i * m + j] = s; kmat[j * m + i] = s; }
        }
    }
    double *lk = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    chol_factor(kmat, lk, m);
    free(kmat);

    double *gy = (double *)malloc((size_t)m * sizeof(double));
    double *gx = (double *)malloc((size_t)p * sizeof(double));
    double *rhs_y = (double *)malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++) {
        double d = 0.0;
        for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) d += a_eq[k] * c_eq[pr->cols[k]];
        rhs_y[i] = -b_eq[i] - d;
    }
    chol_solve(lk, rhs_y, gy, m);
    memcpy(gx, c_eq, (size_t)p * sizeof(double));
    for (int i = 0; i < m; i++) {
        double yi = gy[i];
        for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) gx[pr->cols[k]] += yi * a_eq[k];
    }
    double gam = 1.0 - dot_n(b_eq, gy, m) + dot_n(c_eq, gx, p);
    double bnorm = norm_inf_n(pr->b_vec, m);
    double cnorm = norm2_n(pr->c_sv, p);

    int nv = m + p + 1;
    double *z = (double *)calloc((size_t)nv, sizeof(double));
    z[m + p] = 1.0;
    double *z_prev = (double *)malloc((size_t)nv * sizeof(double));
    memcpy(z_prev, z, (size_t)nv * sizeof(double));
    double *g_prev = (double *)calloc((size_t)nv, sizeof(double));
    double *tz_safe = (double *)malloc((size_t)nv * sizeof(double));
    memcpy(tz_safe, z, (size_t)nv * sizeof(double));
    double gn_safe = 1.0;
    double *tz = (double *)malloc((size_t)nv * sizeof(double));
    double *g = (double *)malloc((size_t)nv * sizeof(double));
    double *x = (double *)malloc((size_t)p * sizeof(double));
    double *s = (double *)malloc((size_t)p * sizeof(double));
    double *wx = (double *)malloc((size_t)p * sizeof(double));
    double *qy = (double *)malloc((size_t)m * sizeof(double));
    double *qx = (double *)malloc((size_t)p * sizeof(double));
    double *mat_buf = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    double *d_buf = (double *)malloc((size_t)n * sizeof(double));
    double *qt_buf = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    double *dz_h[8], *dg_h[8];
    for (int i = 0; i < 8; i++) {
        dz_h[i] = (double *)malloc((size_t)nv * sizeof(double));
        dg_h[i] = (double *)malloc((size_t)nv * sizeof(double));
    }
    int hist_k = 0;
    int tried_aa = 0;
    int64_t checksum = 0;

    for (int it = 0; it <= 5000; it++) {
        const double *y = z;
        const double *zx = z + m;
        double zt = z[m + p];
        project_psd_svec(zx, x, n, mat_buf, d_buf, qt_buf);
        for (int i = 0; i < p; i++) { s[i] = x[i] - zx[i]; wx[i] = x[i] + s[i]; }
        double tau = zt > 0.0 ? zt : 0.0;
        double kap = tau - zt;
        for (int i = 0; i < m; i++) {
            double d = 0.0;
            for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) d += a_eq[k] * wx[pr->cols[k]];
            rhs_y[i] = y[i] - d;
        }
        chol_solve(lk, rhs_y, qy, m);
        memcpy(qx, wx, (size_t)p * sizeof(double));
        for (int i = 0; i < m; i++) {
            double yi = qy[i];
            for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) qx[pr->cols[k]] += yi * a_eq[k];
        }
        double tt = (tau + kap - dot_n(b_eq, qy, m) + dot_n(c_eq, qx, p)) / gam;
        for (int i = 0; i < m; i++) tz[i] = 1.5 * (qy[i] - tt * gy[i]) - 0.5 * y[i];
        for (int i = 0; i < p; i++) tz[m + i] = zx[i] + 1.5 * ((qx[i] - tt * gx[i]) - x[i]);
        tz[m + p] = zt + 1.5 * (tt - tau);
        for (int i = 0; i < nv; i++) g[i] = tz[i] - z[i];
        double gn = norm2_n(g, nv);
        if (tried_aa && gn > 1.2 * gn_safe) {
            memcpy(z, tz_safe, (size_t)nv * sizeof(double));
            hist_k = 0;
            tried_aa = 0;
            it--;
            continue;
        }
        if (it == 5000 || (it > 0 && (it % 25) == 0)) {
            if (tau > 1e-6 * fmax(1.0, kap)) {
                double sx = e_cone / (sig_b * tau);
                double sy = 1.0 / (sig_c * tau);
                double ss = 1.0 / (sig_c * e_cone * tau);
                double rp_max = 0.0;
                for (int i = 0; i < m; i++) {
                    double d = 0.0;
                    for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) d += pr->vals[k] * (x[pr->cols[k]] * sx);
                    double r = fabs(d - pr->b_vec[i]);
                    if (r > rp_max) rp_max = r;
                }
                double *rdv = qx;
                for (int i = 0; i < p; i++) rdv[i] = s[i] * ss - pr->c_sv[i];
                for (int i = 0; i < m; i++) {
                    double yi = d_row[i] * y[i] * sy;
                    for (int k = pr->rptr[i]; k < pr->rptr[i + 1]; k++) rdv[pr->cols[k]] += yi * pr->vals[k];
                }
                double rel_p = rp_max / (1.0 + bnorm);
                double rel_d = norm2_n(rdv, p) / (1.0 + cnorm);
                double pobj = dot_n(pr->c_sv, x, p) * sx;
                double dobj = 0.0;
                double ysum = 0.0;
                for (int i = 0; i < m; i++) {
                    double yi = d_row[i] * y[i] * sy;
                    dobj += pr->b_vec[i] * yi;
                    ysum += yi;
                }
                double rel_g = fabs(pobj - dobj) / (1.0 + fabs(pobj) + fabs(dobj));
                if (rel_p <= 1e-6 && rel_d <= 1e-6 && rel_g <= 1e-6) {
                    double tr_x = 0.0;
                    int idx = 0;
                    for (int i = 0; i < n; i++) {
                        tr_x += x[idx] * sx;
                        idx += (n - i);
                    }
                    int64_t h = mix_val(19, pobj, 1e3);
                    h = mix_val(h, dobj, 1e3);
                    h = mix_val(h, tr_x, 1e3);
                    checksum = mix_val(h, ysum, 1e3);
                    break;
                }
            }
        }
        if (it > 0) {
            if (hist_k < 8) hist_k++;
            double *ldz = dz_h[hist_k - 1], *ldg = dg_h[hist_k - 1];
            for (int j = hist_k - 1; j > 0; j--) { dz_h[j] = dz_h[j - 1]; dg_h[j] = dg_h[j - 1]; }
            dz_h[0] = ldz; dg_h[0] = ldg;
            for (int i = 0; i < nv; i++) { dz_h[0][i] = z[i] - z_prev[i]; dg_h[0][i] = g[i] - g_prev[i]; }
        }
        memcpy(z_prev, z, (size_t)nv * sizeof(double));
        memcpy(g_prev, g, (size_t)nv * sizeof(double));
        memcpy(tz_safe, tz, (size_t)nv * sizeof(double));
        gn_safe = gn;
        tried_aa = 0;
        if (hist_k > 0) {
            double gm[64], gl[64], rhs_aa[8], gam_aa[8];
            double tr = 0.0;
            for (int i = 0; i < hist_k; i++) {
                rhs_aa[i] = dot_n(dg_h[i], g, nv);
                for (int j = i; j < hist_k; j++) {
                    double d = dot_n(dg_h[i], dg_h[j], nv);
                    gm[i * hist_k + j] = d;
                    gm[j * hist_k + i] = d;
                }
                tr += gm[i * hist_k + i];
            }
            double reg = 1e-12 * (tr + 1e-16);
            for (int i = 0; i < hist_k; i++) gm[i * hist_k + i] += reg;
            if (chol_factor(gm, gl, hist_k)) {
                chol_solve(gl, rhs_aa, gam_aa, hist_k);
                memcpy(z, tz, (size_t)nv * sizeof(double));
                for (int j = 0; j < hist_k; j++) {
                    double gj = gam_aa[j];
                    for (int i = 0; i < nv; i++) z[i] -= gj * (dz_h[j][i] + dg_h[j][i]);
                }
                tried_aa = 1;
            } else {
                memcpy(z, tz, (size_t)nv * sizeof(double));
                hist_k = 0;
            }
        } else {
            memcpy(z, tz, (size_t)nv * sizeof(double));
        }
        double unorm = norm2_n(z, nv);
        if (unorm > 1e3 || (unorm > 0.0 && unorm < 1e-3)) {
            double sc_u = 10.0 / unorm;
            for (int i = 0; i < nv; i++) { z[i] *= sc_u; z_prev[i] *= sc_u; g_prev[i] *= sc_u; tz_safe[i] *= sc_u; }
            gn_safe *= sc_u;
            for (int j = 0; j < hist_k; j++)
                for (int i = 0; i < nv; i++) { dz_h[j][i] *= sc_u; dg_h[j][i] *= sc_u; }
        }
    }
    for (int i = 0; i < 8; i++) { free(dz_h[i]); free(dg_h[i]); }
    free(a_eq); free(d_row); free(b_eq); free(c_eq); free(lk); free(gy); free(gx); free(rhs_y);
    free(z); free(z_prev); free(g_prev); free(tz_safe); free(tz); free(g);
    free(x); free(s); free(wx); free(qy); free(qx); free(mat_buf); free(d_buf); free(qt_buf);
    return checksum;
}

/* Workload 2: HKM Mehrotra IPM Dense SDP (n=20, m=24 to 1e-10 duality gap). */
static int64_t run_ipm20(const double *c_mat, const double *amats, const double *b_vec, int n, int m) {
    int nn = n * n;
    double bnorm = norm_inf_n(b_vec, m);
    double cnorm = norm2_n(c_mat, nn);
    double amax = 0.0, bp0 = 1.0;
    for (int i = 0; i < m; i++) {
        double an = norm2_n(amats + (size_t)i * (size_t)nn, nn);
        if (an > amax) amax = an;
        double rat = (1.0 + fabs(b_vec[i])) / (1.0 + an);
        if (rat > bp0) bp0 = rat;
    }
    double bp = fmax(1.0, sqrt((double)n) * bp0);
    double bd = fmax(1.0, fmax(cnorm, amax));
    double *x = (double *)calloc((size_t)nn, sizeof(double));
    double *s = (double *)calloc((size_t)nn, sizeof(double));
    double *y = (double *)calloc((size_t)m, sizeof(double));
    for (int i = 0; i < n; i++) { x[i * n + i] = bp; s[i * n + i] = bd; }

    double *rp = (double *)malloc((size_t)m * sizeof(double));
    double *rd = (double *)malloc((size_t)nn * sizeof(double));
    double *lx = (double *)malloc((size_t)nn * sizeof(double));
    double *lxt = (double *)malloc((size_t)nn * sizeof(double));
    double *ls = (double *)malloc((size_t)nn * sizeof(double));
    double *sinv = (double *)malloc((size_t)nn * sizeof(double));
    double *bmats = (double *)malloc((size_t)m * (size_t)nn * sizeof(double));
    double *tj = (double *)malloc((size_t)nn * sizeof(double));
    double *mmat = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    double *lm = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    double *xrd = (double *)malloc((size_t)nn * sizeof(double));
    double *tmp = (double *)malloc((size_t)nn * sizeof(double));
    double *wbuf = (double *)malloc((size_t)nn * sizeof(double));
    double *hvec = (double *)malloc((size_t)m * sizeof(double));
    double *dy_a = (double *)malloc((size_t)m * sizeof(double));
    double *ds_a = (double *)malloc((size_t)nn * sizeof(double));
    double *dx_a = (double *)malloc((size_t)nn * sizeof(double));
    double *dxds = (double *)malloc((size_t)nn * sizeof(double));
    double *dy = (double *)malloc((size_t)m * sizeof(double));
    double *ds = (double *)malloc((size_t)nn * sizeof(double));
    double *dx = (double *)malloc((size_t)nn * sizeof(double));
    int64_t checksum = 0;

    for (int it = 0; it <= 80; it++) {
        for (int i = 0; i < m; i++) rp[i] = b_vec[i] - dot_n(amats + (size_t)i * (size_t)nn, x, nn);
        for (int k = 0; k < nn; k++) rd[k] = c_mat[k] - s[k];
        for (int i = 0; i < m; i++) {
            double yi = y[i];
            if (yi == 0.0) continue;
            const double *ai = amats + (size_t)i * (size_t)nn;
            for (int k = 0; k < nn; k++) rd[k] -= yi * ai[k];
        }
        double pobj = dot_n(c_mat, x, nn);
        double dobj = dot_n(b_vec, y, m);
        double comp = dot_n(x, s, nn);
        double mu = (comp > 0.0 ? comp : 0.0) / (double)n;
        double rel_p = norm_inf_n(rp, m) / (1.0 + bnorm);
        double rel_d = norm2_n(rd, nn) / (1.0 + cnorm);
        double obj_sc = fmax(1.0, 0.05 * (fabs(pobj) + fabs(dobj)));
        double rel_g = fabs(pobj - dobj) / obj_sc;
        double rel_c = fabs(comp) / obj_sc;
        if (rel_p <= 1e-10 && rel_d <= 1e-10 && rel_g <= 1e-10 && rel_c <= 2e-10) {
            int64_t h = mix_val(19, pobj, 1e8);
            h = mix_val(h, dobj, 1e8);
            for (int i = 0; i < m; i++) h = mix_val(h, y[i], 1e4);
            for (int i = 0; i < n; i++) h = mix_val(h, x[i * n + i], 1e4);
            checksum = h;
            break;
        }
        chol_factor(x, lx, n);
        chol_factor(s, ls, n);
        chol_inv(ls, sinv, n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) lxt[j * n + i] = lx[i * n + j];
        for (int j = 0; j < m; j++) {
            solve_l_mat(ls, amats + (size_t)j * (size_t)nn, tj, n);
            double *bj = bmats + (size_t)j * (size_t)nn;
            for (int r = 0; r < n; r++) {
                for (int c = 0; c < n; c++) {
                    double acc = 0.0;
                    for (int k = c; k < n; k++) acc += tj[r * n + k] * lxt[c * n + k];
                    bj[r * n + c] = acc;
                }
            }
        }
        for (int i = 0; i < m; i++) {
            for (int j = i; j < m; j++) {
                double d = dot_n(bmats + (size_t)i * (size_t)nn, bmats + (size_t)j * (size_t)nn, nn);
                mmat[i * m + j] = d;
                mmat[j * m + i] = d;
            }
        }
        chol_factor(mmat, lm, m);

        matmul_sym_r(x, rd, xrd, n);
        matmul_sym_r(xrd, sinv, tmp, n);
        for (int k = 0; k < nn; k++) wbuf[k] = -x[k] - tmp[k];
        for (int i = 0; i < m; i++) hvec[i] = rp[i] - dot_n(amats + (size_t)i * (size_t)nn, wbuf, nn);
        chol_solve(lm, hvec, dy_a, m);
        memcpy(ds_a, rd, (size_t)nn * sizeof(double));
        for (int i = 0; i < m; i++) {
            const double *ai = amats + (size_t)i * (size_t)nn;
            double yi = dy_a[i];
            for (int k = 0; k < nn; k++) ds_a[k] -= yi * ai[k];
        }
        matmul_sym_r(x, ds_a, wbuf, n);
        matmul_sym_r(wbuf, sinv, tmp, n);
        for (int k = 0; k < nn; k++) wbuf[k] = -x[k] - tmp[k];
        for (int i = 0; i < n; i++) {
            dx_a[i * n + i] = wbuf[i * n + i];
            for (int j = i + 1; j < n; j++) {
                double avg = 0.5 * (wbuf[i * n + j] + wbuf[j * n + i]);
                dx_a[i * n + j] = avg; dx_a[j * n + i] = avg;
            }
        }
        double ap_a = step_max_cong(lx, dx_a, n);
        double ad_a = step_max_cong(ls, ds_a, n);
        double mu_a = 0.0;
        for (int k = 0; k < nn; k++) mu_a += (x[k] + ap_a * dx_a[k]) * (s[k] + ad_a * ds_a[k]);
        mu_a = (mu_a > 0.0 ? mu_a : 0.0) / (double)n;
        double rat = mu > 0.0 ? fmin(1.0, mu_a / mu) : 0.0;
        double sig0 = fmin(0.8, rat * rat * rat);
        double amin = fmin(ap_a, ad_a);
        double sigma = amin < 0.1 ? fmax(sig0, 0.25) : sig0;
        double eta = amin < 0.1 ? ap_a * ad_a : 1.0;

        matmul_sym_r(dx_a, ds_a, dxds, n);
        for (int k = 0; k < nn; k++) wbuf[k] = xrd[k] + eta * dxds[k];
        matmul_sym_r(wbuf, sinv, tmp, n);
        double smu = sigma * mu;
        for (int k = 0; k < nn; k++) wbuf[k] = smu * sinv[k] - x[k] - tmp[k];
        for (int i = 0; i < m; i++) hvec[i] = rp[i] - dot_n(amats + (size_t)i * (size_t)nn, wbuf, nn);
        chol_solve(lm, hvec, dy, m);
        memcpy(ds, rd, (size_t)nn * sizeof(double));
        for (int i = 0; i < m; i++) {
            const double *ai = amats + (size_t)i * (size_t)nn;
            double yi = dy[i];
            for (int k = 0; k < nn; k++) ds[k] -= yi * ai[k];
        }
        matmul_sym_r(x, ds, wbuf, n);
        for (int k = 0; k < nn; k++) wbuf[k] += eta * dxds[k];
        matmul_sym_r(wbuf, sinv, tmp, n);
        for (int k = 0; k < nn; k++) wbuf[k] = smu * sinv[k] - x[k] - tmp[k];
        for (int i = 0; i < n; i++) {
            dx[i * n + i] = wbuf[i * n + i];
            for (int j = i + 1; j < n; j++) {
                double avg = 0.5 * (wbuf[i * n + j] + wbuf[j * n + i]);
                dx[i * n + j] = avg; dx[j * n + i] = avg;
            }
        }
        double ap_m = step_max_cong(lx, dx, n);
        double ad_m = step_max_cong(ls, ds, n);
        double gam = fmin(ap_m, ad_m) > 0.5 ? 0.99 : 0.98;
        double ap = fmin(1.0, gam * ap_m);
        double ad = fmin(1.0, gam * ad_m);
        for (int k = 0; k < nn; k++) { x[k] += ap * dx[k]; s[k] += ad * ds[k]; }
        for (int i = 0; i < m; i++) y[i] += ad * dy[i];
    }

    free(x); free(s); free(y); free(rp); free(rd); free(lx); free(lxt); free(ls); free(sinv);
    free(bmats); free(tj); free(mmat); free(lm); free(xrd); free(tmp); free(wbuf); free(hvec);
    free(dy_a); free(ds_a); free(dx_a); free(dxds); free(dy); free(ds); free(dx);
    return checksum;
}

static int64_t run_psd_batch(const double *mats, int cnt, int n) {
    int nn = n * n;
    double *pos = (double *)malloc((size_t)nn * sizeof(double));
    int64_t h = 19;
    for (int b = 0; b < cnt; b++) {
        project_psd_mat(mats + (size_t)b * (size_t)nn, pos, n);
        double tr = 0.0;
        for (int i = 0; i < n; i++) tr += pos[i * n + i];
        double fn = norm2_n(pos, nn);
        h = mix_val(mix_val(h, tr, 1e6), fn, 1e6);
    }
    free(pos);
    return h;
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    const char *job = argv[1];
    int reps = atoi(argv[2]);
    int warm = atoi(argv[3]);
    if (reps <= 0 || warm < 0) return 2;

    /* Setup W1: 48-node weighted Max-Cut */
    int n48 = 48, m48 = 48, p48 = 48 * 49 / 2;
    double *c48 = (double *)calloc((size_t)n48 * (size_t)n48, sizeof(double));
    for (int i = 0; i < n48; i++) {
        int v1 = (i + 1) % n48, v2 = (i + 3) % n48;
        int v3 = (i * 7 + 17) % n48;
        if (v3 == i) v3 = (i + 2) % n48;
        double ws[3] = {
            1.0 + 0.25 * (double)((i + 17) % 5),
            0.5 + 0.3 * (double)((i * 3 + 1) % 7),
            0.75 + 0.2 * (double)((i * 5 + 2) % 6)
        };
        int vs[3] = { v1, v2, v3 };
        for (int e = 0; e < 3; e++) {
            double q = 0.25 * ws[e];
            int v = vs[e];
            c48[i * n48 + i] -= q;
            c48[v * n48 + v] -= q;
            c48[i * n48 + v] += q;
            c48[v * n48 + i] += q;
        }
    }
    AdmmProb pr48;
    pr48.n = n48; pr48.m = m48; pr48.p = p48; pr48.nnz = m48;
    pr48.rptr = (int *)malloc((size_t)(m48 + 1) * sizeof(int));
    pr48.cols = (int *)malloc((size_t)m48 * sizeof(int));
    pr48.vals = (double *)malloc((size_t)m48 * sizeof(double));
    pr48.c_sv = (double *)malloc((size_t)p48 * sizeof(double));
    pr48.b_vec = (double *)malloc((size_t)m48 * sizeof(double));
    svec(c48, pr48.c_sv, n48);
    int diag_k = 0;
    for (int i = 0; i < m48; i++) {
        pr48.rptr[i] = i;
        pr48.cols[i] = diag_k;
        pr48.vals[i] = 1.0;
        pr48.b_vec[i] = 1.0;
        diag_k += (n48 - i);
    }
    pr48.rptr[m48] = m48;
    free(c48);

    /* Setup W2: 20x20, m=24 dense SDP */
    int n20 = 20, m24 = 24, nn20 = 400;
    double *a24 = (double *)malloc((size_t)m24 * (size_t)nn20 * sizeof(double));
    for (int i = 0; i < m24; i++) sym_mat(a24 + (size_t)i * (size_t)nn20, n20, 100 + (int64_t)i * 37);
    double *xt = (double *)malloc((size_t)nn20 * sizeof(double));
    double *st = (double *)malloc((size_t)nn20 * sizeof(double));
    sym_mat(xt, n20, 7);
    sym_mat(st, n20, 13);
    for (int k = 0; k < nn20; k++) { xt[k] *= 0.05; st[k] *= 0.05; }
    for (int i = 0; i < n20; i++) { xt[i * n20 + i] += 1.5; st[i * n20 + i] += 1.5; }
    double *b24 = (double *)malloc((size_t)m24 * sizeof(double));
    double *c20 = (double *)malloc((size_t)nn20 * sizeof(double));
    memcpy(c20, st, (size_t)nn20 * sizeof(double));
    for (int i = 0; i < m24; i++) {
        const double *ai = a24 + (size_t)i * (size_t)nn20;
        b24[i] = dot_n(ai, xt, nn20);
        double yi = (double)((i * 13 + 7) % 19) / 10.0 - 0.9;
        for (int k = 0; k < nn20; k++) c20[k] += yi * ai[k];
    }
    free(xt); free(st);

    /* Setup W3: 200 x 32x32 symmetric matrices */
    double *batch32 = (double *)malloc(200 * 1024 * sizeof(double));
    for (int i = 0; i < 200; i++) sym_mat(batch32 + (size_t)i * 1024, 32, 500 + (int64_t)i * 19);

    int64_t ck = 0;
    for (int r = 0; r < warm; r++) {
        if (strcmp(job, "admm_maxcut48") == 0) ck = run_admm48(&pr48);
        else if (strcmp(job, "ipm_dense20") == 0) ck = run_ipm20(c20, a24, b24, n20, m24);
        else if (strcmp(job, "psd_proj32") == 0) ck = run_psd_batch(batch32, 200, 32);
        else return 2;
    }
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    for (int r = 0; r < reps; r++) {
        if (strcmp(job, "admm_maxcut48") == 0) ck = run_admm48(&pr48);
        else if (strcmp(job, "ipm_dense20") == 0) ck = run_ipm20(c20, a24, b24, n20, m24);
        else if (strcmp(job, "psd_proj32") == 0) ck = run_psd_batch(batch32, 200, 32);
    }
    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double ms = ((double)(ts1.tv_sec - ts0.tv_sec) * 1e3 + (double)(ts1.tv_nsec - ts0.tv_nsec) * 1e-6) / (double)reps;
    printf("WORKLOAD %s MS %.6f CHECKSUM %lld\n", job, ms, (long long)ck);

    free(pr48.rptr); free(pr48.cols); free(pr48.vals); free(pr48.c_sv); free(pr48.b_vec);
    free(a24); free(b24); free(c20); free(batch32);
    return 0;
}
