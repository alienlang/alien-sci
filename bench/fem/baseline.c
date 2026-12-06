/* P1 triangular FEM reference: compact structured CSR, analytic local forms,
 * symmetric zero-Dirichlet elimination, and diagonally preconditioned CG. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    int nx, ny, d, n, nnz;
    double hx, hy;
    int *p, *j;
    double *a, *b;
} Grid;
typedef struct {
    double *u, *s, residual;
    int n, ns;
} Answer;

static void *zero(size_t n, size_t width) {
    void *p = calloc(n ? n : 1, width);
    if (!p)
        abort();
    return p;
}

static Grid grid(int nx, int ny, int d, double hx, double hy) {
    Grid g = {nx, ny, d, (nx + 1) * (ny + 1) * d, 0, hx, hy, NULL, NULL, NULL, NULL};
    g.p = zero(g.n + 1, sizeof(int));
    g.j = zero(g.n * 7 * d, sizeof(int));
    const int dx[] = {-1, 0, -1, 0, 1, 0, 1}, dy[] = {-1, -1, 0, 0, 0, 1, 1};
    for (int y = 0, row = 0; y <= ny; ++y)
        for (int x = 0; x <= nx; ++x)
            for (int c = 0; c < d; ++c, ++row) {
                for (int k = 0; k < 7; ++k) {
                    int a = x + dx[k], b = y + dy[k];
                    if (0 <= a && a <= nx && 0 <= b && b <= ny)
                        for (int z = 0; z < d; ++z)
                            g.j[g.nnz++] = (b * (nx + 1) + a) * d + z;
                }
                g.p[row + 1] = g.nnz;
            }
    g.a = zero(g.nnz, sizeof(double));
    g.b = zero(g.nnz, sizeof(double));
    return g;
}

static int fixed(const Grid *g, int dof) {
    int x = dof / g->d % (g->nx + 1), y = dof / g->d / (g->nx + 1);
    return x == 0 || (g->d == 1 && (y == 0 || x == g->nx || y == g->ny));
}

static void triangle(const Grid *g, int x, int y, int half, int v[3], double dx[3], double dy[3]) {
    int w = g->nx + 1, p = y * w + x;
    v[0] = p;
    v[1] = p + (half ? w + 1 : 1);
    v[2] = p + w + (half ? 0 : 1);
    dx[0] = half ? 0 : -1 / g->hx;
    dx[1] = 1 / g->hx;
    dx[2] = half ? -1 / g->hx : 0;
    dy[0] = half ? -1 / g->hy : 0;
    dy[1] = half ? 0 : -1 / g->hy;
    dy[2] = 1 / g->hy;
}

static void assemble(Grid *g, double *rhs, int heat) {
    const double area = g->hx * g->hy * 0.5, d11 = 1000.0 / (1 - 0.3 * 0.3), d12 = 0.3 * d11,
                 mu = 500.0 / 1.3;
    for (int y = 0; y < g->ny; ++y)
        for (int x = 0; x < g->nx; ++x)
            for (int h = 0; h < 2; ++h) {
                int v[3];
                double dx[3], dy[3];
                triangle(g, x, y, h, v, dx, dy);
                for (int i = 0; i < 3 * g->d; ++i) {
                    int u = i / g->d, a = i % g->d, row = v[u] * g->d + a;
                    if (!heat && g->d == 1)
                        rhs[row] += area / 3;
                    for (int j = 0; j < 3 * g->d; ++j) {
                        int v0 = j / g->d, b = j % g->d, col = v[v0] * g->d + b, k = g->p[row];
                        while (k < g->p[row + 1] && g->j[k] != col)
                            ++k;
                        if (k == g->p[row + 1])
                            abort();
                        double k0;
                        if (g->d == 1)
                            k0 = area * (dx[u] * dx[v0] + dy[u] * dy[v0]);
                        else {
                            double p = a ? dy[u] : dx[u], q = b ? dy[v0] : dx[v0];
                            double s = a ? dx[u] : dy[u], t = b ? dx[v0] : dy[v0];
                            k0 = area * ((a == b ? d11 : d12) * p * q + mu * s * t);
                        }
                        double mass = area * (i == j ? 1.0 / 6 : 1.0 / 12);
                        g->a[k] += heat ? mass + 0.0005 * k0 : k0;
                        if (heat)
                            g->b[k] += mass - 0.0005 * k0;
                    }
                }
            }
    if (g->d == 2)
        for (int y = 0; y < g->ny; ++y) {
            const double q[] = {0.11270166537925831, 0.5, 0.88729833462074169},
                         w[] = {5.0 / 18, 4.0 / 9, 5.0 / 18};
            int j = 2 * (y * (g->nx + 1) + g->nx) + 1;
            for (int i = 0; i < 3; ++i) {
                double s = q[i], p = -0.5 + (y + s) * g->hy, f = -6 * (0.25 - p * p) * w[i] * g->hy;
                rhs[j] += (1 - s) * f;
                rhs[j + 2 * (g->nx + 1)] += s * f;
            }
        }
    for (int i = 0; i < g->n; ++i) {
        if (fixed(g, i))
            rhs[i] = 0;
        for (int k = g->p[i]; k < g->p[i + 1]; ++k)
            if (fixed(g, i) || fixed(g, g->j[k]))
                g->a[k] = (i == g->j[k] ? 1 : 0);
    }
}

static void mv(const Grid *g, const double *a, const double *x, double *y) {
    for (int i = 0; i < g->n; ++i) {
        double s = 0;
        for (int k = g->p[i]; k < g->p[i + 1]; ++k)
            s += a[k] * x[g->j[k]];
        y[i] = s;
    }
}

static double pcg(const Grid *g, const double *b, double *x) {
    int n = g->n;
    double *mem = zero(4 * n, sizeof(double)), *r = mem, *p = r + n, *q = p + n, *d = q + n;
    mv(g, g->a, x, q);
    double rho = 0, b2 = 0, r2 = 0;
    for (int i = 0; i < n; ++i) {
        for (int k = g->p[i]; k < g->p[i + 1]; ++k)
            if (g->j[k] == i)
                d[i] = 1 / g->a[k];
        r[i] = b[i] - q[i];
        p[i] = d[i] * r[i];
        rho += r[i] * p[i];
        r2 += r[i] * r[i];
        b2 += b[i] * b[i];
    }
    for (int it = 0; r2 > 1e-20 * b2; ++it) {
        if (it == 20000)
            abort();
        mv(g, g->a, p, q);
        double pq = 0;
        for (int i = 0; i < n; ++i)
            pq += p[i] * q[i];
        double alpha = rho / pq, next = 0;
        r2 = 0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * q[i];
            r2 += r[i] * r[i];
            next += d[i] * r[i] * r[i];
        }
        double beta = next / rho;
        rho = next;
        for (int i = 0; i < n; ++i)
            p[i] = d[i] * r[i] + beta * p[i];
    }
    mv(g, g->a, x, q);
    r2 = 0;
    for (int i = 0; i < n; ++i) {
        double t = b[i] - q[i];
        r2 += t * t;
    }
    if (!(r2 <= (g->d == 2 ? 1e-16 : 1.21e-20) * b2)) {
        fprintf(stderr, "PCG true relative residual %.17g\n", sqrt(r2 / b2));
        abort();
    }
    free(mem);
    return sqrt(r2);
}

static void recover(const Grid *g, const double *u, double *s) {
    const double a = 1000.0 / (1 - 0.3 * 0.3), b = 0.3 * a, mu = 500.0 / 1.3;
    for (int y = 0, k = 0; y < g->ny; ++y)
        for (int x = 0; x < g->nx; ++x)
            for (int h = 0; h < 2; ++h) {
                double dx[3], dy[3], ex = 0, ey = 0, t = 0;
                int v[3];
                triangle(g, x, y, h, v, dx, dy);
                for (int i = 0; i < 3; ++i) {
                    double ux = u[2 * v[i]], uy = u[2 * v[i] + 1];
                    ex += dx[i] * ux;
                    ey += dy[i] * uy;
                    t += dy[i] * ux + dx[i] * uy;
                }
                double xx = a * ex + b * ey, yy = b * ex + a * ey, xy = mu * t;
                s[k++] = xx;
                s[k++] = yy;
                s[k++] = xy;
                s[k++] = sqrt(xx * xx - xx * yy + yy * yy + 3 * xy * xy);
            }
}

static Answer solve(const char *name) {
    int heat = !strcmp(name, "heat"), elastic = !strcmp(name, "elastic");
    if (!heat && !elastic && strcmp(name, "poisson"))
        abort();
    int nx = elastic ? 80 : heat ? 60 : 120, ny = elastic ? 20 : nx;
    Grid g = grid(nx, ny, elastic ? 2 : 1, (elastic ? 8.0 : 1.0) / nx, 1.0 / ny);
    Answer v = {zero(g.n, sizeof(double)), NULL, 0, g.n, elastic ? 8 * nx * ny : 0};
    double *rhs = zero(g.n, sizeof(double));
    assemble(&g, rhs, heat);
    if (heat) {
        for (int i = 0; i < g.n; ++i) {
            double x = (i % (nx + 1)) * g.hx, y = (i / (nx + 1)) * g.hy;
            v.u[i] = x * (1 - x) * y * (1 - y);
        }
        for (int j = 0; j < 50; ++j) {
            mv(&g, g.b, v.u, rhs);
            for (int i = 0; i < g.n; ++i)
                if (fixed(&g, i))
                    rhs[i] = 0;
            v.residual = pcg(&g, rhs, v.u);
        }
    } else
        v.residual = pcg(&g, rhs, v.u);
    if (elastic) {
        v.s = zero(v.ns, sizeof(double));
        recover(&g, v.u, v.s);
    }
    free(g.p);
    free(g.j);
    free(g.a);
    free(g.b);
    free(rhs);
    return v;
}

static void checksum(const double *v, int n) {
    double a = 0, b = 0, c = 0;
    for (int i = 0; i < n; ++i) {
        double x = v[i];
        a += x;
        b += x * (i % 101 + 1);
        c += x * x;
    }
    double scale = 1e5 / (n ? n : 1);
    printf("%lld:%lld:%lld", llround(a * scale), llround(b * scale), llround(c * scale));
}

static double ticks(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t))
        abort();
    return 1000.0 * t.tv_sec + 1e-6 * t.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc != 2)
        return 2;
    Answer warm = solve(argv[1]);
    free(warm.u);
    free(warm.s);
    double t = ticks();
    Answer v = solve(argv[1]);
    t = ticks() - t;
    printf("%.6f ", t);
    checksum(v.u, v.n);
    putchar(':');
    checksum(v.s, v.ns);
    printf(" %.17g\n", v.residual);
    free(v.u);
    free(v.s);
    return 0;
}
