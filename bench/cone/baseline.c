/* Dense cone projection ADMM reference. All workspace is owned by the current solve. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

struct problem {
    int n, m, ne, nl, nc, repeats;
    int soc[416];
    double p[64 * 64], a[832 * 64], q[64], b[832];
};
struct answer { double obj, x[64]; };

static int read_vec(FILE *f, double *v, int n) {
    for (int i = 0; i < n; i++)
        if (fscanf(f, "%lf", &v[i]) != 1 || !isfinite(v[i])) return 0;
    return 1;
}

static int fixture(FILE *f, struct problem *p) {
    if (fscanf(f, "%d%d%d%d%d%d", &p->n, &p->m, &p->ne, &p->nl, &p->nc, &p->repeats) != 6 ||
        p->n < 1 || p->n > 64 || p->m < 1 || p->m > 832 || p->ne < 0 || p->ne > p->m ||
        p->nl < 0 || p->nl > p->m - p->ne || p->nc < 0 || p->nc > 416 || p->repeats < 1 || p->repeats > 20)
        return 0;
    int left = p->m - p->ne - p->nl;
    for (int j = 0; j < p->nc; j++) {
        if (fscanf(f, "%d", &p->soc[j]) != 1 || p->soc[j] < 2 || p->soc[j] > left) return 0;
        left -= p->soc[j];
    }
    return left == 0 && read_vec(f, p->p, p->n * p->n) && read_vec(f, p->q, p->n) &&
           read_vec(f, p->a, p->m * p->n) && read_vec(f, p->b, p->m);
}

static double dot(const double *x, const double *y, int n) {
    double s = 0;
    for (int i = 0; i < n; i++) s += x[i] * y[i];
    return s;
}

static void project(const struct problem *p, double *s) {
    for (int i = 0; i < p->ne; i++) s[i] = 0;
    int off = p->ne + p->nl;
    for (int i = p->ne; i < off; i++) s[i] = fmax(0, s[i]);
    for (int j = 0; j < p->nc; j++) {
        const int w = p->soc[j];
        const double norm = sqrt(dot(s + off + 1, s + off + 1, w - 1)), h = s[off];
        if (norm <= -h) memset(s + off, 0, (size_t)w * sizeof(double));
        else if (norm > h) {
            const double v = 0.5 * (norm + h), frac = v / norm;
            s[off] = v;
            for (int k = 1; k < w; k++) s[off + k] *= frac;
        }
        off += w;
    }
}

/* Cholesky of P+A'A+sigma*I, independently rebuilt by every solve. */
static int factor(const struct problem *p, double *l) {
    const int n = p->n, m = p->m;
    for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
        double v = p->p[i * n + j] + (i == j ? 1e-8 : 0);
        for (int k = 0; k < m; k++) v += p->a[k * n + i] * p->a[k * n + j];
        v -= dot(l + i * n, l + j * n, j);
        if (i == j && (!(v > 0) || !isfinite(v))) return 0;
        l[i * n + j] = i == j ? sqrt(v) : v / l[j * n + j];
    }
    return 1;
}

static void triangular(const double *l, double *x, int n) {
    for (int i = 0; i < n; i++) x[i] = (x[i] - dot(l + i * n, x, i)) / l[i * n + i];
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++) x[i] -= l[j * n + i] * x[j];
        x[i] /= l[i * n + i];
    }
}

static int kkt(const struct problem *p, struct answer *r, const double *s, const double *z, const double *ax) {
    const int n = p->n, m = p->m;
    double xx = 0;
    for (int i = 0; i < m; i++) if (!(fabs(ax[i] + s[i] - p->b[i]) <= 2e-10)) return 0;
    for (int j = 0; j < n; j++) {
        const double v = dot(p->p + j * n, r->x, n);
        xx += r->x[j] * v;
        double d = v + p->q[j];
        for (int i = 0; i < m; i++) d += p->a[i * n + j] * z[i];
        if (!(fabs(d) <= 2e-10)) return 0;
    }
    const double qx = dot(p->q, r->x, n);
    r->obj = 0.5 * xx + qx;
    return fabs(xx + qx + dot(p->b, z, m)) <= 2e-10 && fabs(dot(s, z, m)) <= 2e-10;
}

static int solve(const struct problem *p, struct answer *r) {
    const int n = p->n, m = p->m;
    double l[64 * 64] = {0}, s[832] = {0}, z[832] = {0}, ax[832], t[832];
    memset(r, 0, sizeof(*r));
    if (!factor(p, l)) return 0;
    for (int it = 1; it <= 20000; it++) {
        for (int i = 0; i < m; i++) t[i] = p->b[i] - s[i] - z[i];
        for (int j = 0; j < n; j++) r->x[j] = 1e-8 * r->x[j] - p->q[j];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < n; j++) r->x[j] += p->a[i * n + j] * t[i];
        triangular(l, r->x, n);
        for (int i = 0; i < m; i++) {
            ax[i] = dot(p->a + i * n, r->x, n);
            t[i] = 1.6 * ax[i] - 0.6 * (p->b[i] - s[i]) - p->b[i] + z[i];
            s[i] = -t[i];
        }
        project(p, s);
        for (int i = 0; i < m; i++) z[i] = t[i] + s[i];
        if (it % 5 == 0 && kkt(p, r, s, z, ax)) return 1;
    }
    return 0;
}

static double now_ms(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return (double)t.tv_sec * 1000 + (double)t.tv_nsec * 1e-6;
}

static long long quant(double x) { return llround(x * 1e7); }

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    struct problem *p = calloc(1, sizeof(*p));
    if (!p) return 2;
    FILE *f = fopen(argv[1], "r");
    int ok = f && fixture(f, p);
    if (f) fclose(f);
    struct answer r[20];
    if (!ok || !solve(p, r)) { free(p); return 1; }
    const double start = now_ms();
    for (int k = 0; k < p->repeats; k++)
        if (!solve(p, r + k)) { free(p); return 1; }
    const double dt = now_ms() - start;
    for (int k = 1; k < p->repeats; k++) {
        if (quant(r[k].obj) != quant(r[0].obj)) { free(p); return 1; }
        for (int j = 0; j < p->n; j++)
            if (quant(r[k].x[j]) != quant(r[0].x[j])) { free(p); return 1; }
    }
    printf("%.9f %lld", dt, quant(r[0].obj));
    for (int j = 0; j < p->n; j++) printf(":%lld", quant(r[0].x[j]));
    puts("");
    free(p);
    return 0;
}
