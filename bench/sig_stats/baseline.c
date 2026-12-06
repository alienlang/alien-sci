/* Independent scalar signal-processing comparison. All matrices and FFT buffers are double precision. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#define N 65536
#define S 1024
#define K 7
#define P 32
#define M 8192
#define C 8
static const double pi = 3.141592653589793;

static double now(void) {
    struct timespec t;
    assert(clock_gettime(CLOCK_MONOTONIC, &t) == 0);
    return 1e3 * t.tv_sec + 1e-6 * t.tv_nsec;
}

static uint32_t step(uint32_t *s) {
    return *s = *s * 1664525u + 1013904223u;
}

static double uniform(uint32_t s) {
    return (s >> 16) / 32768.0 - 1.0;
}

static void samples(double *x) {
    uint32_t r = 141087;
    for (int i = 0; i < N; i++) x[i] = uniform(step(&r)) + ((i & 63) < 32 ? 0.5 : -0.5);
}

static double marginal(double u, int j) {
    switch (j & 3) {
    case 0: return u;
    case 1: return u * (u * u);
    case 2: return u < 0.1 ? -0.9 : 1.1;
    default: return u < -0.8 ? -1.4 : u > 0.8 ? 1.4 : 0.1 * u;
    }
}

static void mixtures(double *x) {
    uint32_t r = 731128;
    for (int i = 0; i < M; i++) {
        double v[C], sum = 0;
        for (int j = 0; j < C; j++) { v[j] = marginal(uniform(step(&r)), j); sum += v[j]; }
        for (int j = 0; j < C; j++) x[i*C+j] = v[j] + (0.1 + 0.0078125 * j) * sum;
    }
}

static uint32_t fold(uint32_t h, double x, double scale) {
    assert(isfinite(x));
    return h * 1664525u ^ (uint32_t)llround(x * scale);
}

static uint32_t hash(uint32_t h, const double *x, int n, double scale) {
    for (int i = 0; i < n; i++) h = fold(h, x[i], scale);
    return h;
}

static double dot(const double *a, const double *b, int n) {
    double s = 0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

static double maxabs(const double *x, int n) {
    double m = 0;
    for (int i = 0; i < n; i++) m = fmax(m, fabs(x[i]));
    return m;
}

/* One radix-2 plan with natural-order output; reuses twiddles across frames. */
static void twiddles(double *c, double *s, int n) {
    for (int i = 0; i < n/2; i++) { c[i] = cos(2*pi*i/n); s[i] = sin(2*pi*i/n); }
}

static void fft(double *r, double *u, const double *c, const double *s, int n, int inv) {
    for (int i = 1, j = 0; i < n; i++) {
        int b = n/2;
        while (j & b) { j ^= b; b >>= 1; }
        j ^= b;
        if (i < j) { double q = r[i]; r[i] = r[j]; r[j] = q; q = u[i]; u[i] = u[j]; u[j] = q; }
    }
    for (int k = 1; k < n; k *= 2) {
        for (int i = 0; i < n; i += 2*k) for (int j = 0; j < k; j++) {
            int t = j*n/(2*k), a = i+j, b = a+k;
            double si = inv ? s[t] : -s[t], re = c[t]*r[b]-si*u[b], im = c[t]*u[b]+si*r[b];
            r[b] = r[a]-re; u[b] = u[a]-im;
            r[a] += re; u[a] += im;
        }
    }
}

static void welch(const double *x, double *p) {
    double w[S], r[S], u[S], c[S/2], s[S/2], scale = maxabs(x,N);
    twiddles(c,s,S);
    for (int i = 0; i < S; i++) w[i] = 0.5 - 0.5*cos(2*pi*i/S);
    const double norm = (N/(S/2)-1) * dot(w,w,S);
    for (int k = 0; k + S <= N; k += S/2) {
        double mean = 0;
        for (int j = 0; j < S; j++) mean += x[k+j] / scale;
        mean /= S;
        for (int j = 0; j < S; j++) { r[j] = w[j]*(x[k+j]/scale-mean); u[j] = 0; }
        fft(r,u,c,s,S,0);
        for (int j = 0; j <= S/2; j++) p[j] += r[j]*r[j]+u[j]*u[j];
    }
    for (int j = 0; j <= S/2; j++) p[j] = scale * ((p[j] * (j && j != S/2 ? 2 : 1) / norm)*scale);
}

static double bisect(const double *d, const double *e, int rank) {
    double lo = -0.5, hi = 0.5;
    for (int b = 0; b < 62; b++) {
        double mid = (lo + hi) * 0.5, q = 1;
        if (mid == lo || mid == hi) return mid;
        int count = 0;
        for (int j = 0; j < S; j++) {
            q = d[j] - mid - (j ? (e[j-1]*e[j-1])/q : 0);
            if (fabs(q) < 1e-100) q = -1e-100;
            count += q < 0;
        }
        if (count > rank) hi = mid; else lo = mid;
    }
    return (lo + hi)*0.5;
}

/* Tridiagonal eigenvalues and parity-constrained inverse iterations, then the sinc quadratic form. */
static void dpss(double *ratios) {
    double d[S], e[S-1], kernel[S], v[K][S];
    for (int i = 0; i < S; i++) {
        double z = (S-1-2*i)/(double)S, p = pi*i;
        d[i] = (z*z)*(0.25*cos(8*pi/S));
        if (i + 1 < S) e[i] = 0.5*((i+1)*(S-1-i)/(double)(S*S));
        kernel[i] = i ? 2*sin(p*(8.0/S))/p : 8.0/S;
    }
    for (int k = 0; k < K; k++) {
        double ld[S], y[S], *x = v[k], mu = bisect(d,e,S-1-k)+2e-15;
        for (int i = 0; i < S; i++) {
            double q = d[i] - mu - (i ? (e[i-1]*e[i-1])/ld[i-1] : 0);
            ld[i] = fabs(q) < 1e-30 ? (q < 0 ? -1e-30 : 1e-30) : q;
            x[i] = ((i+1)*(k+257)%1009)/504.0 - 1.0;
        }
        for (int t = 0; t < 5; t++) {
            for (int i = 0; i < S; i++) y[i] = x[i] - (i ? e[i-1]*(y[i-1]/ld[i-1]) : 0);
            for (int i = S-1; i >= 0; i--) x[i] = (y[i] - (i+1 < S ? e[i]*x[i+1] : 0))/ld[i];
            for (int i = 0; i < S/2; i++) {
                int j = S-1-i;
                x[i] = 0.5 * (x[i] + ((k&1) ? -x[j] : x[j]));
                x[j] = (k&1) ? -x[i] : x[i];
            }
            for (int pass = 0; pass < 2; pass++) for (int j = k&1; j < k; j += 2) {
                double q = dot(x,v[j],S);
                for (int i = 0; i < S; i++) x[i] -= q*v[j][i];
            }
            double ns = 1/sqrt(dot(x,x,S));
            for (int i = 0; i < S; i++) x[i] *= ns;
        }
        double sum = 0, c = 0;
        for (int i = 0; i < S; i++) {
            double q = kernel[i]*dot(x,x+i,S-i)-c, a = sum+q;
            c = (a-sum)-q; sum = a;
        }
        ratios[k] = fmin(sum, 0.9999999999999999);
    }
}

static double burg(const double *x, double *co) {
    double f[N], b[N], t[P], scale = maxabs(x,N), mean = 0;
    for (int i = 0; i < N; i++) mean += x[i]/scale;
    mean /= N;
    for (int i = 0; i < N; i++) f[i] = b[i] = x[i]/scale-mean;
    double v = dot(f,f,N)/N;
    for (int m = 0; m < P; m++) {
        double cross = 0, energy = 0;
        for (int i = m+1; i < N; i++) { cross += f[i]*b[i-1]; energy += f[i]*f[i]+b[i-1]*b[i-1]; }
        double k = -2*cross/energy;
        v = (v*(1-k))*(1+k);
        for (int i = 0; i < m; i++) t[i] = co[i]+k*co[m-1-i];
        memcpy(co,t,m*sizeof(double)); co[m] = k;
        if (m + 1 < P) for (int i = N-1; i > m; i--) {
            double q = f[i], z = b[i-1]; f[i] = q+k*z; b[i] = z+k*q;
        }
    }
    return scale*(v*scale);
}

static void envelope(const double *x, double *r) {
    double im[N] = {0}, c[N/2], s[N/2];
    twiddles(c,s,N);
    memcpy(r,x,N*sizeof(double));
    fft(r,im,c,s,N,0);
    for (int i = 1; i < N/2; i++) { r[i] *= 2; im[i] *= 2; }
    for (int i = N/2+1; i < N; i++) r[i] = im[i] = 0;
    fft(r,im,c,s,N,1);
    for (int i = 0; i < N; i++) r[i] = hypot(r[i]/N,im[i]/N);
}

/* One-sided Jacobi thin SVD: updates matrix columns and the right orthogonal basis. */
static void jacobi(double *a, double *v, double *s, int n) {
    memset(v,0,C*C*sizeof(double));
    for (int i = 0; i < C; i++) v[i*C+i] = 1;
    for (int pass = 0; pass < 60; pass++) {
        int changed = 0;
        for (int i = 0; i < C; i++) for (int j = i+1; j < C; j++) {
            double aa = 0, bb = 0, ab = 0;
            for (int k = 0; k < n*C; k += C) { double x=a[k+i],y=a[k+j]; aa+=x*x;bb+=y*y;ab+=x*y; }
            if (fabs(ab) <= 1e-15*sqrt(aa*bb)) continue;
            double tau = (bb-aa)/(2*ab), t = copysign(1/(fabs(tau)+hypot(1,tau)),tau);
            double c = 1/sqrt(1+t*t), s0 = t*c;
            for (int k = 0; k < n*C; k += C) { double x=a[k+i], y=a[k+j]; a[k+i]=c*x-s0*y; a[k+j]=s0*x+c*y; }
            for (int k = 0; k < C*C; k += C) { double x=v[k+i], y=v[k+j]; v[k+i]=c*x-s0*y; v[k+j]=s0*x+c*y; }
            changed = 1;
        }
        if (!changed) break;
    }
    for (int j = 0; j < C; j++) {
        double z = 0;
        for (int i = 0; i < n*C; i += C) z += a[i+j]*a[i+j];
        s[j] = sqrt(z);
    }
}

static void pca(double *x, double *k) {
    double v[C*C], s[C], scale = maxabs(x,M*C), mean[C] = {0};
    for (int i = 0; i < M*C; i++) mean[i%C] += x[i]/scale;
    for (int j = 0; j < C; j++) mean[j] /= M;
    for (int i = 0; i < M*C; i++) x[i] = x[i]/scale - mean[i%C];
    jacobi(x,v,s,M);
    for (int j = 0; j < C; j++) {
        int p = j;
        for (int i = j+1; i < C; i++) if (s[i] > s[p]) p = i;
        double q = s[p]; s[p] = s[j]; s[j] = q;
        assert(q > 0);
        double h = sqrt(M)/q;
        for (int i = 0; i < M*C; i += C) { q=x[i+p];x[i+p]=x[i+j];x[i+j]=q*h; }
        for (int i = 0; i < C; i++) { q=v[i*C+p];v[i*C+p]=v[i*C+j];v[i*C+j]=q;k[j*C+i]=(q*h)/scale; }
    }
}

static void polar(double *u, double *w) {
    double v[C*C], s[C];
    jacobi(u,v,s,C);
    for (int i = 0; i < C; i++) for (int j = 0; j < C; j++) {
        double sum = 0;
        for (int k = 0; k < C; k++) { assert(s[k] > 0); sum += (u[i*C+k]/s[k])*v[j*C+k]; }
        w[i*C+j] = sum;
    }
}

static void ica(double *z, double *u, double *y) {
    double w[C*C], k[C*C], update[C*C];
    pca(z,k);
    for (int i = 0; i < C; i++) for (int j = 0; j < C; j++) w[i*C+j] = i ? sqrt(2.0/C)*cos(pi*i*(j+0.5)/C) : sqrt(1.0/C);
    for (int iter = 0; iter < 25; iter++) {
        for (int i = 0; i < C; i++) {
            double h[C] = {0}, d = 0;
            for (int j = 0; j < M*C; j += C) {
                double g = tanh(dot(w+i*C,z+j,C));
                d += 1-g*g;
                for (int q = 0; q < C; q++) h[q] += g*z[j+q];
            }
            for (int j = 0; j < C; j++) update[i*C+j] = h[j]/M-(d/M)*w[i*C+j];
        }
        polar(update,w);
    }
    for (int i = 0; i < C; i++) for (int j = 0; j < C; j++) {
        double sum = 0;
        for (int q = 0; q < C; q++) sum += w[i*C+q]*k[q*C+j];
        u[i*C+j] = sum;
    }
    for (int i = 0; i < M*C; i += C) for (int j = 0; j < C; j++) y[i+j] = dot(w+j*C,z+i,C);
}

static double amari(double *g) {
    for (int i = 0; i < C; i++) {
        double sum = 0;
        for (int j = 0; j < C; j++) sum += g[i*C+j]*(0.1+0.0078125*j);
        for (int j = 0; j < C; j++) g[i*C+j] = fabs(g[i*C+j]+sum);
    }
    double a = 0;
    for (int i = 0; i < C; i++) {
        double row = 0, col = 0, rs = 0, cs = 0;
        for (int j = 0; j < C; j++) { row = fmax(row,g[i*C+j]); col = fmax(col,g[j*C+i]); }
        for (int j = 0; j < C; j++) { rs += g[i*C+j]/row; cs += g[j*C+i]/col; }
        a += (rs-1)+(cs-1);
    }
    return a/(2*C*(C-1));
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    double x[N], y[N], a[P], t, stop, v;
    uint32_t h;
    if (strcmp(argv[1],"spectral") == 0) {
        double p[S/2+1] = {0}, d[K]; samples(x); t=now();
        dpss(d); welch(x,p); stop=now();
        h = hash(hash(1,d,K,1e6),p,S/2+1,1e6);
    } else if (strcmp(argv[1],"ar") == 0) {
        samples(x); t=now(); v=burg(x,a); envelope(x,y); stop=now();
        h = hash(hash(fold(1,v,1e6),a,P,1e6),y,N,1e5);
    } else if (strcmp(argv[1],"ica") == 0) {
        double u[C*C]; mixtures(x); t=now(); ica(x,u,y); stop=now();
        if (!isfinite(y[N-1])) return 3;
        h = fold(1,amari(u),1e5);
    } else return 2;
    printf("CHECK %u %.6f\n", h, stop-t);
    return 0;
}
