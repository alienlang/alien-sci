// Scalar reference for the Alien OT workloads. All solvers include output validation.
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { S = 256, E = 96, G = 64, Z = G * G, K = 4 };
static double a[S], b[S], c[S*S], images[K][Z];
static void check(int ok) { if (!ok) abort(); }
static double *buffer(size_t n) { double *x = calloc(n, sizeof(*x)); check(x != NULL); return x; }
static double mass(const double *v, int n) {
    double s = 0, err = 0;
    for (int i = 0; i < n; ++i) {
        double y = v[i] - err, next = s + y;
        err = (next - s) - y; s = next;
    }
    return s;
}
static void initialize(int mode) {
    if (mode == 0) for (int i = 0; i < S; ++i) {
        a[i] = b[i] = 1.0/S;
        for (int j = 0; j < S; ++j) c[i*S+j] = ((i-j)*(i-j) + (17*i+13*j)%29)/65536.0;
    }
    if (mode == 1) for (int i = 0; i < E; ++i) {
        a[i] = (i+1)/4656.0; b[i] = (1+(13*(i+83))%96)/4656.0;
        for (int j = 0; j < E; ++j) c[i*E+j] = abs(j-(37*i+13)%96) + ((11*i+7*j)%31)/256.0;
    }
    if (mode == 2) {
        const int cx[K] = {19,39,27,46}, cy[K] = {22,25,43,40};
        for (int k = 0; k < K; ++k) {
            for (int i = 0; i < Z; ++i) {
                int x = i%G-cx[k], y = i/G-cy[k];
                images[k][i] = exp(-(x*x+y*y)/24.0);
            }
            double inv = 1.0/mass(images[k], Z);
            for (int i = 0; i < Z; ++i) images[k][i] *= inv;
        }
    }
}
static void update(const double *mat, const double *w, const double *op, double *out) {
    for (int i = 0; i < S; ++i) {
        const double *row = mat + i*S;
        double peak = -INFINITY, sum = 0;
        for (int j = 0; j < S; ++j) { double d = op[j]-row[j]; if (d > peak) peak = d; }
        for (int j = 0; j < S; ++j) sum += exp(((op[j]-row[j])-peak)/0.05);
        out[i] = 0.05*log(w[i]) - (peak + 0.05*log(sum));
    }
}
static double *sinkhorn(double *cost) {
    double *ct = buffer(S*S), *p = buffer(S*S), f[S] = {0}, g[S] = {0}, cols[S] = {0};
    for (int i = 0; i < S; ++i) for (int j = 0; j < S; ++j) ct[j*S+i] = c[i*S+j];
    for (int it = 0; it < 100; ++it) { update(c,a,g,f); update(ct,b,f,g); }
    double ent = 0, er = 0, ec = 0;
    for (int i = 0; i < S; ++i) {
        double row = 0;
        for (int j = 0; j < S; ++j) {
            int k = i*S+j;
            double z = ((f[i]-c[k])+g[j])/0.05, v = exp(z);
            p[k] = v; row += v; cols[j] += v; *cost += v*c[k];
            if (v != 0) ent += v*(z-1.0);
        }
        er += fabs(row-a[i]);
    }
    for (int j = 0; j < S; ++j) ec += fabs(cols[j]-b[j]);
    check(isfinite(*cost+0.05*ent) && isfinite(er) && isfinite(ec));
    free(ct); return p;
}
static void ascend(int *v, int sign, const int *par, const int *slots,
                   const int *ids, const double *flow, int *leave, double *step, int *path, int *np) {
    int k = slots[*v];
    path[(*np)++] = sign*(k+1);
    if (sign < 0 && (*leave < 0 || flow[k] < *step || (flow[k] == *step && ids[k] < ids[*leave]))) {
        *leave = k; *step = flow[k];
    }
    *v = par[*v];
}
static double *emd(const double *matrix, double *cost) {
    double scale = 0, c[E*E];
    for (int k = 0; k < E*E; ++k) scale = fmax(scale, fabs(matrix[k]));
    for (int k = 0; k < E*E; ++k) c[k] = scale > 0 ? matrix[k] / scale : matrix[k];
    enum { V = 2*E, L = V-1 };
    int ids[L], parent[V], depth[V], slots[V], head[V], next[2*L], queue[V], path[V];
    double flow[L], dual[V], rem_a = a[0], rem_b = b[0];
    for (int k = 0, i = 0, j = 0; k < L; ++k) {
        double v = fmin(rem_a, rem_b);
        ids[k] = i*E+j; flow[k] = v;
        if (k+1 == L) break;
        if (i+1 < E && (j+1 == E || rem_a <= rem_b)) { rem_a = a[++i]; rem_b -= v; }
        else { rem_a -= v; rem_b = b[++j]; }
    }
    int bland = 0;
    for (int it = 0; ; ++it) {
        for (int i = 0; i < V; ++i) head[i] = -1;
        for (int k = 0; k < L; ++k) {
            int i = ids[k]/E, j = E+ids[k]%E;
            next[2*k] = head[i]; head[i] = 2*k;
            next[2*k+1] = head[j]; head[j] = 2*k+1;
        }
        parent[0] = -1; depth[0] = queue[0] = 0; dual[0] = 0;
        for (int h = 0, tail = 1; h < tail; ++h) {
            int v = queue[h];
            for (int arc = head[v]; arc >= 0; arc = next[arc]) {
                int k = arc/2, edge = ids[k], w = v < E ? E+edge%E : edge/E;
                if (w == parent[v]) continue;
                parent[w] = v; slots[w] = k; depth[w] = depth[v]+1;
                dual[w] = c[edge]-dual[v]; queue[tail++] = w;
            }
        }
        int entering = -1;
        double best = -2.5e-14;
        for (int i = 0; i < E && !(bland && entering >= 0); ++i) for (int j = 0; j < E; ++j) {
            int k = i*E+j, v = E+j;
            double rc = c[k]-(dual[i]+dual[v]);
            if (rc < best && parent[i] != v && parent[v] != i) {
                entering = k; best = rc; if (bland) break;
            }
        }
        if (entering < 0) break;
        check(it < 20000);
        int i = entering/E, j = E+entering%E, leave = -1, np = 0;
        double step = 0;
        while (i != j) {
            if (depth[i] >= depth[j]) ascend(&i, i < E ? -1 : 1, parent, slots, ids, flow, &leave, &step, path, &np);
            else ascend(&j, j >= E ? -1 : 1, parent, slots, ids, flow, &leave, &step, path, &np);
        }
        for (int k = 0; k < np; ++k) {
            int x = path[k];
            if (x < 0) flow[-x-1] -= step; else flow[x-1] += step;
        }
        ids[leave] = entering; flow[leave] = step; bland = step < 1e-16;
    }
    double *p = buffer(E*E), sums[V] = {0}, terms[L], du[E], dv[E], er = 0, ec = 0;
    for (int k = 0; k < L; ++k) {
        int e = ids[k];
        p[e] = flow[k]; sums[e/E] += flow[k]; sums[E+e%E] += flow[k]; terms[k] = flow[k]*c[e];
    }
    for (int i = 0; i < E; ++i) {
        er += fabs(sums[i]-a[i]); ec += fabs(sums[E+i]-b[i]); du[i] = a[i]*dual[i]; dv[i] = b[i]*dual[E+i];
        for (int j = 0; j < E; ++j) check(dual[i]+dual[E+j]-c[i*E+j] < 1e-12);
    }
    *cost = mass(terms,L);
    check(er < 1e-12 && ec < 1e-12 && fabs(*cost-(mass(du,E)+mass(dv,E))) < 1e-11);
    *cost *= scale;
    return p;
}
static void filter(const double *k, const double *v, double *scratch, double *out) {
    for (int y = 0; y < G; ++y) for (int x = 0; x < G; ++x) {
        double s = 0;
        for (int i = 0; i < G; ++i) s += k[abs(i-x)]*v[y*G+i];
        scratch[y*G+x] = s;
    }
    for (int y = 0; y < G; ++y) for (int x = 0; x < G; ++x) {
        double s = 0;
        for (int i = 0; i < G; ++i) s += k[abs(i-y)]*scratch[i*G+x];
        out[y*G+x] = s;
    }
}
static double *barycenter(void) {
    double *v = buffer(K*Z), *z = buffer(K*Z), *u = buffer(Z), *tmp = buffer(Z), *q = buffer(Z), k[G];
    for (int i = 0; i < G; ++i) k[i] = exp(-(i*i)/48.0);
    for (int i = 0; i < K*Z; ++i) v[i] = 1.0;
    for (int it = 0; it < 40; ++it) {
        memset(q,0,Z*sizeof(*q));
        for (int j = 0; j < K; ++j) {
            filter(k,v+j*Z,tmp,u);
            for (int i = 0; i < Z; ++i) u[i] = images[j][i]/u[i];
            filter(k,u,tmp,z+j*Z);
            for (int i = 0; i < Z; ++i) q[i] += 0.25*log(z[j*Z+i]);
        }
        for (int i = 0; i < Z; ++i) q[i] = exp(q[i]);
        double s = mass(q,Z);
        check(isfinite(s) && s > 0);
        if (it == 39) {
            for (int i = 0; i < Z; ++i) q[i] *= 1.0/s;
            check(fabs(mass(q,Z)-1.0) < 5e-14);
        } else {
            for (int j = 0; j < K; ++j) for (int i = 0; i < Z; ++i) v[j*Z+i] = q[i]/z[j*Z+i];
        }
    }
    free(v); free(z); free(u); free(tmp); return q;
}
static uint64_t now(void) {
    struct timespec ts;
    check(clock_gettime(CLOCK_MONOTONIC, &ts) == 0);
    return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + (uint64_t)ts.tv_nsec;
}
static uint32_t mix(uint32_t h, double x) { return (h^(uint32_t)(uint64_t)(x*1e9+0.5))*UINT32_C(16777619); }
int main(int argc, char **argv) {
    check(argc == 2);
    int mode = !strcmp(argv[1],"sinkhorn") ? 0 : !strcmp(argv[1],"emd") ? 1 : 2;
    check(mode != 2 || !strcmp(argv[1],"barycenter")); initialize(mode);
    uint64_t best = UINT64_MAX; uint32_t want = 0;
    for (int k = 0; k < 4; ++k) {
        double cost = 0;
        uint64_t t = now();
        double *p = mode == 0 ? sinkhorn(&cost) : mode == 1 ? emd(c,&cost) : barycenter();
        uint64_t ns = now()-t;
        uint32_t h = UINT32_C(2166136261);
        int n = mode == 0 ? S*S : mode == 1 ? E*E : Z;
        for (int i = 0; i < n; ++i) h = mix(h,p[i]);
        if (mode != 2) h = mix(h,cost);
        free(p);
        if (!k) want = h; else { check(h == want); if (ns < best) best = ns; }
    }
    printf("CHECK %u %llu\n", (unsigned)want, (unsigned long long)best);
    return 0;
}
