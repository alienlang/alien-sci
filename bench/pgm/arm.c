#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double *buffer(size_t n) {
    double *x = calloc(n, sizeof(*x));
    if (!x) abort();
    return x;
}
static uint32_t mix(uint32_t z, double x) {
    return (z ^ (uint32_t)(int64_t)round(x * 1000000.0)) * UINT32_C(16777619);
}
static uint32_t packed(uint32_t z, const double *x, int n) {
    for (int i = 0; i < n; ++i) z = mix(z, x[i]);
    return z;
}
static double normalize(double *x, int n, int linear) {
    double peak = -INFINITY, sum = 0;
    for (int i = 0; i < n; ++i) if (x[i] > peak) peak = x[i];
    for (int i = 0; i < n; ++i) {
        double v = exp(x[i] - peak);
        sum += v;
        if (linear) x[i] = v;
    }
    double norm = log(sum);
    for (int i = 0; i < n; ++i) x[i] = linear ? x[i] / sum : (x[i] - peak) - norm;
    return peak + norm;
}
static double link_sum(const double *v, const double *a, int stride, int k) {
    double peak = -INFINITY, sum = 0;
    for (int i = 0; i < k; ++i) if (v[i] + a[i * stride] > peak) peak = v[i] + a[i * stride];
    if (peak == -INFINITY) return peak;
    for (int i = 0; i < k; ++i) sum += exp(v[i] + a[i * stride] - peak);
    return peak + log(sum);
}
static double smooth(int n, int k, const double *s, const double *a, const double *e, double *g, double *x) {
    double *f = buffer((size_t)n * k), *b = buffer((size_t)n * k), *rhs = buffer(k);
    double total = 0, err = 0;
    for (int j = 0; j < k; ++j) f[j] = s[j] + e[j];
    for (int t = 0; t < n; ++t) {
        double *row = f + t * k;
        if (t) for (int j = 0; j < k; ++j) row[j] = link_sum(row - k, a + j, k, k) + e[t * k + j];
        double y = normalize(row, k, 0) - err, next = total + y;
        err = (next - total) - y;
        total = next;
    }
    for (int t = n - 2; t >= 0; --t) {
        double *row = b + t * k;
        for (int j = 0; j < k; ++j) rhs[j] = e[(t + 1) * k + j] + row[k + j];
        for (int i = 0; i < k; ++i) row[i] = link_sum(rhs, a + i * k, 1, k);
        normalize(row, k, 0);
    }
    for (int t = 0; t < n; ++t) {
        for (int i = 0; i < k; ++i) g[t * k + i] = f[t * k + i] + b[t * k + i];
        normalize(g + t * k, k, 1);
        if (t + 1 == n) continue;
        double *row = x + t * k * k;
        for (int j = 0; j < k; ++j) rhs[j] = e[(t + 1) * k + j] + b[(t + 1) * k + j];
        for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j)
            row[i * k + j] = (f[t * k + i] + a[i * k + j]) + rhs[j];
        normalize(row, k * k, 1);
    }
    free(rhs); free(b); free(f);
    return total;
}
static double viterbi(int n, int k, const double *a, const double *e, int *path) {
    double *x = buffer(k), *y = buffer(k);
    int *prev = malloc((size_t)n * k * sizeof(*prev));
    if (!prev) abort();
    for (int j = 0; j < k; ++j) x[j] = e[j];
    for (int t = 1; t < n; ++t) {
        for (int j = 0; j < k; ++j) {
            double peak = -INFINITY;
            int who = 0;
            for (int i = 0; i < k; ++i) {
                double v = x[i] + a[i * k + j];
                if (v > peak) { peak = v; who = i; }
            }
            y[j] = peak + e[t * k + j];
            prev[t * k + j] = who;
        }
        double *tmp = x; x = y; y = tmp;
    }
    int best = 0;
    for (int j = 1; j < k; ++j) if (x[j] > x[best]) best = j;
    double val = x[best];
    for (int t = n - 1; t >= 0; --t) { path[t] = best; if (t) best = prev[t * k + best]; }
    free(prev); free(y); free(x);
    return val;
}
static void stochastic(double *x, int n, int d) {
    for (int i = 0; i < n; ++i) {
        double z = 0;
        for (int j = 0; j < d; ++j) z += x[i * d + j];
        for (int j = 0; j < d; ++j) x[i * d + j] /= z;
    }
}
static uint32_t hmm(void) {
    enum { N = 10000, K = 16, D = 8 };
    int ids[N];
    double pi[K], a[K*K], b[K*D], hist[11], lp[K], la[K*K], lb[K*D];
    double *e = buffer(N*K), *g = buffer(N*K), *x = buffer((N-1)*K*K);
    for (int t = 0; t < N; ++t) ids[t] = (5*t + t/13 + t/41) % D;
    for (int i = 0; i < K; ++i) {
        pi[i] = 1 + (7*i + 3) % 17;
        for (int j = 0; j < K; ++j) a[i*K+j] = 1 + (5*i+3*j+i*j) % 17;
        for (int j = 0; j < D; ++j) b[i*D+j] = 1 + (5*i+7*j+i*j) % 11;
    }
    stochastic(pi,1,K); stochastic(a,K,K); stochastic(b,K,D);
    for (int q = 0; q <= 10; ++q) {
        for (int i = 0; i < K; ++i) lp[i] = log(pi[i]);
        for (int i = 0; i < K*K; ++i) la[i] = log(a[i]);
        for (int i = 0; i < K*D; ++i) lb[i] = log(b[i]);
        for (int t = 0; t < N; ++t) for (int j = 0; j < K; ++j) e[t*K+j] = lb[j*D+ids[t]];
        hist[q] = smooth(N,K,lp,la,e,g,x);
        if (q && hist[q] < hist[q-1]) abort();
        if (q == 10) break;
        for (int i = 0; i < K; ++i) pi[i] = g[i];
        for (int j = 0; j < K*K; ++j) a[j] = 0;
        for (int t = 0; t < N-1; ++t) for (int j = 0; j < K*K; ++j) a[j] += x[t*K*K+j];
        for (int j = 0; j < K*D; ++j) b[j] = 0;
        for (int t = 0; t < N; ++t) for (int j = 0; j < K; ++j) b[j*D+ids[t]] += g[t*K+j];
        stochastic(pi,1,K); stochastic(a,K,K); stochastic(b,K,D);
    }
    free(x); free(g); free(e);
    uint32_t z = packed(UINT32_C(2166136261),hist,11);
    return packed(packed(packed(z,pi,K),a,K*K),b,K*D);
}
static uint32_t crf(void) {
    enum { N = 64, K = 12 };
    double s[K] = {0}, a[K*K], e[N*K], g[N*K], x[(N-1)*K*K];
    int path[N];
    uint32_t z = UINT32_C(2166136261);
    for (int i = 0; i < K; ++i) for (int j = 0; j < K; ++j) a[i*K+j] = ((7*i+5*j+i*j)%19-9)/17.0;
    for (int q = 0; q < 200; ++q) {
        for (int t = 0; t < N; ++t) for (int j = 0; j < K; ++j) e[t*K+j] = ((7*q+3*t+13*j)%29-14)/13.0;
        z = mix(z,smooth(N,K,s,a,e,g,x)); z = mix(z,viterbi(N,K,a,e,path));
        z = mix(z,g[(q*53)%(N*K)]); z = mix(z,x[(q*137)%((N-1)*K*K)]);
        for (int t = 0; t < N; ++t) z = mix(z,path[t]);
    }
    return z;
}

enum { V = 256, A = 1216 };
typedef struct { int v, sibling; double h; } Arc;
typedef struct { Arc arcs[A]; int adj[V][5], degree[V], n; } Grid;
static void arc(Grid *g, int v, int sibling, double h) {
    g->adj[v][g->degree[v]++] = g->n;
    g->arcs[g->n++] = (Arc){v,sibling,h};
}
static double ladd(double a, double b) {
    double hi = fmax(a,b), lo = fmin(a,b);
    return hi + log1p(exp(lo-hi));
}
static void damp(double *x, const double *old) {
    normalize(x,2,0);
    for (int j = 0; j < 2; ++j) x[j] = ladd(log(0.35)+old[j],log(0.65)+x[j]);
}
static void variable(const Grid *g, const double *fv, int v, int skip, double *row) {
    row[0]=0.0; row[1]=0.0;
    for (int i = g->degree[v]-1; i >= 0; --i) {
        int q = g->adj[v][i];
        if (q != skip) { row[0] += fv[2*q]; row[1] += fv[2*q+1]; }
    }
}
static uint32_t ising(void) {
    Grid g = {0};
    double fv[2*A], vf[2*A];
    for (int i = 0; i < V; ++i) {
        double h = ((i*7)%19-9)/90.0, j = (12+i%5)/50.0;
        arc(&g,i,-1,h);
        if (i%16 != 15) { int n=g.n; arc(&g,i,n+1,j); arc(&g,i+1,n,j); }
        if (i < 240) { int n=g.n; arc(&g,i,n+1,j); arc(&g,i+16,n,j); }
    }
    for (int i = 0; i < 2*A; ++i) fv[i]=vf[i]=-log(2.0);
    for (int t = 0; t < 25; ++t) {
        for (int i = 0; i < A; ++i) {
            double row[2]; variable(&g,fv,g.arcs[i].v,i,row); damp(row,vf+2*i);
            vf[2*i]=row[0]; vf[2*i+1]=row[1];
        }
        for (int i = 0; i < A; ++i) {
            Arc a=g.arcs[i]; double row[2]={a.h,-a.h};
            if (a.sibling >= 0) {
                const double *other=vf+2*a.sibling;
                row[0]=ladd(a.h+other[0],-a.h+other[1]);
                row[1]=ladd(-a.h+other[0],a.h+other[1]);
            }
            damp(row,fv+2*i); fv[2*i]=row[0]; fv[2*i+1]=row[1];
        }
    }
    uint32_t z=UINT32_C(2166136261);
    for (int i=0;i<V;++i) { double row[2]; variable(&g,fv,i,-1,row); normalize(row,2,1); z=packed(z,row,2); }
    return z;
}
static uint64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) abort();
    return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec;
}
int main(void) {
    uint64_t a=ns(); uint32_t h=hmm(); uint64_t b=ns(); uint32_t c=crf(); uint64_t d=ns(); uint32_t i=ising(); uint64_t e=ns();
    printf("%llu %llu %llu %u %u %u\n",(unsigned long long)(b-a),(unsigned long long)(d-b),(unsigned long long)(e-d),h,c,i);
    return 0;
}
