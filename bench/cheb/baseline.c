/* Native reference: bracketed scalar zeros, simultaneous Aberth, nodal collocation. */
#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double pi = 3.14159265358979323846;
static int64_t bin(double x) { return (int64_t)round(x * 100000000.0); }
static double f(double x) { return sin(100*x) + .3*cos(37*x) - .1*x; }

static int64_t real_roots(void) {
    double a = -1., v = f(a);
    int n = 0;
    int64_t s = 0;
    for (int i = 1; i <= 512; ++i) {
        double b = i / 256. - 1., w = f(b);
        if ((v < 0.) != (w < 0.)) {
            double lo = a, hi = b;
            for (int j = 0; j < 48; ++j) {
                double m = (lo + hi) * .5;
                if ((f(m) < 0.) == (v < 0.)) lo = m; else hi = m;
            }
            s += ++n * bin((lo + hi) * .5);
        }
        a = b;
        v = w;
    }
    if (n != 63) abort();
    return s;
}

static int cmp(const void *p, const void *q) {
    double complex a = *(const double complex *)p, b = *(const double complex *)q;
    if (creal(a) != creal(b)) return creal(a) < creal(b) ? -1 : 1;
    return (cimag(a) > cimag(b)) - (cimag(a) < cimag(b));
}

static int64_t complex_roots(void) {
    enum { N = 64 };
    double complex c[N+1] = {0}, z[N], next[N];
    c[0] = -.8-.3*I; c[17] = .05+.04*I; c[N] = 1.;
    double rho = pow(cabs(c[0]), 1./N);
    for (int j = 0; j < N; ++j) {
        double t = .89 + 2.*pi*j/N;
        z[j] = rho*(cos(t) + I*sin(t));
    }
    for (int k = 0; k < 40; ++k) {
        double max = 0.;
        for (int j = 0; j < N; ++j) {
            double complex x = z[j], p = 1., d = 0., a = 0.;
            for (int m = N - 1; m >= 0; --m) { d = d*x + p; p = p*x + c[m]; }
            for (int i = 0; i < N; ++i) if (i != j) a += 1./(x-z[i]);
            double complex delta = p/(d - p*a);
            next[j] = x - delta;
            max = fmax(max, cabs(delta));
        }
        memcpy(z, next, sizeof(z));
        if (max < 2e-15) break;
    }
    qsort(z, N, sizeof(*z), cmp);
    int64_t s = 0;
    for (int j = 0; j < N; ++j) {
        double complex p = 1.;
        for (int k = N - 1; k >= 0; --k) p = p*z[j] + c[k];
        if (!(cabs(p) < 1e-12)) abort();
        s += (j+1)*(2*bin(creal(z[j]))+3*bin(cimag(z[j])));
    }
    return s;
}

static int64_t collocation(void) {
    enum { N = 96, M = N + 1 };
    double x[M], d[M][M] = {{0}}, a[M][M+1] = {{0}}, u[M];
    for (int i = 0; i < M; ++i) x[i] = cos(pi*i/N);
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j < M; ++j) if (j != i) {
            double ci = (i == 0 || i == N) ? 2. : 1., cj = (j == 0 || j == N) ? 2. : 1.;
            d[i][j] = (((i+j)&1) ? -ci : ci) / cj / (x[i]-x[j]);
            d[i][i] -= d[i][j];
        }
    }
    a[0][0] = 1.; a[N][N] = 1.; a[0][M] = exp(1.); a[N][M] = exp(-1.);
    for (int i = 1; i < N; ++i) {
        double v = x[i], accum = 0.;
        for (int j = 0; j < M; ++j) if (j != i) {
            double d2 = 2.*d[i][j]*(d[i][i]-1./(v-x[j]));
            accum -= d2;
            a[i][j] = (1.+v*v)*d2 + 2.*v*d[i][j];
        }
        a[i][i] = (1.+v*v)*accum + 2.*v*d[i][i] - 1.;
        a[i][M] = (v*v+2.*v)*exp(v);
    }
    for (int k = 0; k < M; ++k) {
        int pivot = k;
        for (int j = k+1; j < M; ++j) if (fabs(a[j][k]) > fabs(a[pivot][k])) pivot = j;
        for (int j = k; j <= M; ++j) { double temp = a[k][j]; a[k][j] = a[pivot][j]; a[pivot][j] = temp; }
        if (a[k][k] == 0.) abort();
        for (int j = k+1; j < M; ++j) {
            double s = a[j][k]/a[k][k];
            for (int m = k+1; m <= M; ++m) a[j][m] -= s*a[k][m];
        }
    }
    int64_t s = 0;
    for (int i = M-1; i >= 0; --i) {
        double t = a[i][M];
        for (int j = i+1; j < M; ++j) t -= a[i][j]*u[j];
        u[i] = t/a[i][i];
        if (!(fabs(u[i]-exp(x[i])) < 1e-8)) abort();
        s += (i+1)*bin(u[i]);
    }
    return s;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    int64_t (*solve)(void) = NULL;
    int reps = 50;
    if (!strcmp(argv[1], "real")) { reps = 10; solve = real_roots; }
    else if (!strcmp(argv[1], "complex")) solve = complex_roots;
    else if (!strcmp(argv[1], "bvp")) solve = collocation;
    else return 2;
    int64_t s = 0;
    for (int i = 0; i < reps; ++i) s += solve();
    printf("CHECK %lld\n", (long long)s);
    return 0;
}
