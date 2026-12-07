/* Independent scalar Bayesian kernels for the benchmark fixtures. */
#define _POSIX_C_SOURCE 200809L
#include <time.h>
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define D 16
#define OBS 24
#define NP 2048
#define SAMPLES 1000
#define WARMUP 500
#define PARAMS (D + D*(D+1)/2)
#define BASE UINT32_C(2166136261)
#define GAMMA UINT64_C(0x9e3779b97f4a7c15)

typedef struct { int n; bool logistic; double features[D*OBS]; } Model;
typedef struct { double q[D], p[D], g[D], lp; } Phase;
typedef struct {
    Phase lo, hi, pick; double rho[D], peak, sum, alpha; int steps; bool valid;
} Tree;
typedef struct { const Model *m; double v[D], lp, kinetic; } Orbit;
typedef struct { const Model *m; int id; double draws[8*SAMPLES], metric[8], final_step; } Chain;
typedef struct { double q[4], prior, ll; } Particle;
typedef struct { double beta, sum, ss; } Weights;

static uint64_t mix64(uint64_t s) {
    s = (s ^ (s >> 30))*UINT64_C(0xbf58476d1ce4e5b9);
    s = (s ^ (s >> 27))*UINT64_C(0x94d049bb133111eb);
    return s ^ (s >> 31);
}
static double unit(uint64_t *s) {
    *s += GAMMA;
    return (double)(mix64(*s) >> 11)*0x1p-53;
}
static double normal(uint64_t *s) {
    double radius = sqrt(-2.0*log(1.0-unit(s)));
    return radius*cos(6.283185307179586*(1.0-unit(s)));
}
static uint32_t quant(double x, uint32_t h) {
    if (!isfinite(x) || fabs(x) > 1e12) abort();
    return (h ^ (uint32_t)(int64_t)(x*100000.0))*UINT32_C(16777619);
}
static uint32_t hash(const double *x, int n, uint32_t h) {
    for (int i = 0; i < n; ++i) h = quant(x[i], h);
    return h;
}
static Model model(int n, bool logistic) {
    Model m = {.n = n, .logistic = logistic};
    for (int j = 0; j < OBS; ++j)
        for (int i = 0; i < n; ++i)
            m.features[j*n+i] = 0.125*((((j+1)*(i+1) + 3*(j%7))%17)-8);
    return m;
}
static double eval(const Model *m, const double *q, double *g) {
    int n = m->n;
    double s = 0.0, lp = 0.0;
    for (int i = 0; i < n; ++i) s += q[i];
    double mu = (0.6/(0.4 + 0.6*n))*s;
    for (int i = 0; i < n; ++i) {
        g[i] = 2.5*(mu-q[i]);
        lp += (0.5*q[i])*g[i];
    }
    for (int j = 0; m->logistic && j < OBS; ++j) {
        const double *x = &m->features[j*n];
        double y = j*5%11 < 6 ? 1.0 : -1.0, z = 0.0;
        for (int i = 0; i < n; ++i) z += x[i]*q[i];
        z *= y;
        double u = exp(z < 0.0 ? z : -z);
        lp += (z < 0.0 ? z : 0.0) - log(1.0+u);
        double a = y*((z < 0.0 ? 1.0 : u)/(1.0+u));
        for (int i = 0; i < n; ++i) g[i] += a*x[i];
    }
    return lp;
}
static double metric_dot(const double *r, const double *p, const Orbit *o) {
    double a = 0.0;
    for (int i = 0; i < o->m->n; ++i) a += r[i]*(p[i]*o->v[i]);
    return a;
}
static bool forward(const Phase *x, const Phase *y, const double *rho, const Orbit *o) {
    double a = metric_dot(rho, x->p, o), b = metric_dot(rho, y->p, o);
    return isfinite(a) && isfinite(b) && a > 0 && b > 0;
}
static Tree leaf(Phase x, const Orbit *o, double eps) {
    int n = o->m->n;
    double h = 0.5*eps;
    bool finite = true;
    for (int i = 0; i < n; ++i) {
        x.p[i] += h*x.g[i];
        x.q[i] += eps*(o->v[i]*x.p[i]);
        finite = finite && isfinite(x.q[i]) && isfinite(x.p[i]);
    }
    if (finite) x.lp = eval(o->m, x.q, x.g);
    else x.lp = NAN;
    for (int i = 0; i < n; ++i) x.p[i] += h*x.g[i];
    double w = (x.lp-o->lp) + (o->kinetic - 0.5*metric_dot(x.p, x.p, o));
    Tree t = {.lo=x, .hi=x, .pick=x, .peak=w, .sum=1.0, .steps=1};
    memcpy(t.rho, x.p, (size_t)n*sizeof(double));
    t.alpha = !isfinite(w) ? 0.0 : (w >= 0.0 ? 1.0 : exp(w));
    t.valid = isfinite(w) && w >= -1000.0;
    return t;
}
static Tree reject(Tree a, Tree b) {
    a.alpha += b.alpha;
    a.steps += b.steps;
    a.valid = false;
    return a;
}
static Tree merge(const Tree *a, const Tree *b, const Orbit *o, uint64_t *s, bool back, bool outer) {
    const Tree *l = back ? b : a, *r = back ? a : b;
    double peak = fmax(a->peak, b->peak);
    double u = a->sum*exp(a->peak-peak), w = b->sum*exp(b->peak-peak), total = u+w;
    double den = outer ? u : total, t = 1.0-unit(s);
    Tree x = {.lo=l->lo, .hi=r->hi, .pick=(w >= den || t*den < w ? b->pick : a->pick),
        .peak=peak, .sum=total, .alpha=a->alpha+b->alpha, .steps=a->steps+b->steps};
    double ra[D], rb[D];
    for (int i = 0; i < o->m->n; ++i) {
        x.rho[i] = l->rho[i]+r->rho[i];
        ra[i] = l->rho[i]+r->lo.p[i];
        rb[i] = l->hi.p[i]+r->rho[i];
    }
    x.valid = forward(&l->lo, &r->hi, x.rho, o) && forward(&l->lo, &r->lo, ra, o) && forward(&l->hi, &r->hi, rb, o);
    return x;
}
static Tree build(Phase p, const Orbit *o, double eps, int depth, uint64_t *s, bool back) {
    if (!depth) return leaf(p, o, eps);
    Tree a = build(p, o, eps, depth-1, s, back);
    if (!a.valid) return a;
    Tree b = build(back ? a.lo : a.hi, o, eps, depth-1, s, back);
    if (!b.valid) return reject(a,b);
    return merge(&a, &b, o, s, back, false);
}
static Tree update(Phase x, Orbit *o, double eps, uint64_t *s) {
    for (int i = 0; i < o->m->n; ++i) x.p[i] = normal(s)/sqrt(o->v[i]);
    o->lp = x.lp;
    o->kinetic = 0.5*metric_dot(x.p,x.p,o);
    Tree a = {.lo=x, .hi=x, .pick=x, .sum=1.0, .valid=true};
    memcpy(a.rho, x.p, (size_t)o->m->n*sizeof(double));
    for (int j = 0; j < 8 && a.valid; ++j) {
        bool back = 1.0-unit(s) < 0.5;
        Tree b = build(back ? a.lo : a.hi, o, back ? -eps : eps, j, s, back);
        a = b.valid ? merge(&a, &b, o, s, back, true) : reject(a,b);
    }
    return a;
}
static double clamp(double x, double lo, double hi) { return x < lo ? lo : x > hi ? hi : x; }
static void *chain(void *raw) {
    Chain *c = raw;
    uint64_t s = mix64(UINT64_C(1234) + GAMMA*(uint64_t)(c->id+1));
    double x0[] = {-0.6,-0.2,0.2,0.6}, mean[8] = {0}, m2[8] = {0};
    Phase x = {0};
    Orbit o = {.m=c->m};
    for (int i = 0; i < 8; ++i) { x.q[i] = x0[c->id]; o.v[i] = 1.0; }
    x.lp = eval(c->m,x.q,x.g);
    double eps = 0.08, avg = log(eps), center = avg+2.302585092994046, err = 0.0;
    int lo = 75, hi = 100, stop = WARMUP-50, count = 0, da = 0;
    for (int j = 0; j < WARMUP+SAMPLES; ++j) {
        Tree tr = update(x,&o,eps,&s);
        x = tr.pick;
        if (j >= WARMUP) { memcpy(&c->draws[(j-WARMUP)*8],x.q,8*sizeof(double)); continue; }
        double i = ++da, eta = 1.0/(i+10.0);
        err = (1.0-eta)*err + eta*(0.8-tr.alpha/tr.steps);
        double z = clamp(center - (sqrt(i)/0.05)*err,-20.0,8.0);
        double w = 1.0/sqrt(i*sqrt(i));
        avg = w*z + (1.0-w)*avg;
        eps = exp(j+1 == WARMUP ? avg : z);
        if (j >= lo && j < hi) {
            ++count;
            for (int k = 0; k < 8; ++k) {
                double delta = x.q[k]-mean[k];
                mean[k] += delta/count;
                m2[k] += delta*(x.q[k]-mean[k]);
            }
            if (j+1 == hi) {
                for (int k = 0; k < 8; ++k) {
                    double var = m2[k]/(count-1), den = count+5.0;
                    double v = (count/den)*var + 0.005/den;
                    if (isfinite(v) && v > 0) o.v[k] = clamp(v,1e-8,1e8);
                    mean[k] = m2[k] = 0.0;
                }
                eps = exp(avg);
                avg = clamp(log(eps),-20.0,8.0);
                center = avg+2.302585092994046;
                err = 0.0;
                count = da = 0;
                int span = 2*(hi-lo);
                lo = hi;
                hi = lo+3*span >= stop ? stop : lo+span;
            }
        }
    }
    memcpy(c->metric,o.v,8*sizeof(double)); c->final_step = eps;
    return NULL;
}
static uint32_t nuts_summary(const Chain *c) {
    uint32_t h = BASE;
    /* Dynamic trajectories can branch differently in libm/FMA environments.
       Quantize pooled first and second moments, rather than comparing draw order. */
    for (int d = 0; d < 8; ++d) {
        double m = 0.0, ss = 0.0;
        for (int j = 0; j < 4; ++j) for (int i = 0; i < SAMPLES; ++i) {
            double x = c[j].draws[8*i+d]; m += x; ss += x*x;
        }
        m /= 4000.0;
        double sd = sqrt(ss/4000.0-m*m);
        h = quant(floor(4.0*m+0.5),h);
        h = quant(floor(4.0*sd+0.5),h);
    }
    return h;
}
static uint32_t nuts(bool logistic, bool parallel, uint32_t *full) {
    Model m = model(8,logistic);
    Chain *c = calloc(4,sizeof(*c));
    if (!c) abort();
    pthread_t threads[4];
    for (int i = 0; i < 4; ++i) {
        c[i].m = &m; c[i].id = i;
        if (parallel) { if (pthread_create(&threads[i],NULL,chain,&c[i])) abort(); }
        else chain(&c[i]);
    }
    if (parallel) for (int i = 0; i < 4; ++i) if (pthread_join(threads[i],NULL)) abort();
    uint32_t h = BASE;
    for (int i = 0; i < 4; ++i) h = quant(c[i].final_step,hash(c[i].metric,8,hash(c[i].draws,8*SAMPLES,h)));
    *full = h;
    h = nuts_summary(c);
    free(c);
    return h;
}
static int row_base(int i) { return D+i*(i+1)/2; }
static uint32_t advi(void) {
    Model m = model(D,true);
    uint64_t s = 671;
    double x[PARAMS] = {0}, m1[PARAMS] = {0}, m2[PARAMS] = {0}, hist[600], diag[D], cov[D*D];
    for (int i = 0; i < D; ++i) x[row_base(i)+i] = log(0.8);
    double b1 = 1.0, b2 = 1.0;
    for (int k = 0; k < 600; ++k) {
        double grad[PARAMS] = {0}, eps[D], elbo = 0.0;
        for (int i = 0; i < D; ++i) diag[i] = exp(x[row_base(i)+i]);
        for (int sample = 0; sample < 8; ++sample) {
            bool pos = (sample%2 == 0);
            double sign = pos ? 1.0 : -1.0, q[D], g[D];
            if (pos) for (int i = 0; i < D; ++i) eps[i] = normal(&s);
            for (int i = 0; i < D; ++i) {
                int base = row_base(i);
                double z = diag[i]*eps[i];
                for (int j = 0; j < i; ++j) z += x[base+j]*eps[j];
                q[i] = x[i]+sign*z;
            }
            elbo += 0.125*eval(&m,q,g);
            for (int i = 0; i < D; ++i) {
                int base = row_base(i);
                double a = 0.125*g[i], z = sign*a;
                grad[i] += a;
                grad[base+i] += (z*eps[i])*diag[i];
                for (int j = 0; j < i; ++j) grad[base+j] += z*eps[j];
            }
        }
        elbo += 1.4189385332046727*D;
        for (int i = 0; i < D; ++i) { int j = row_base(i)+i; elbo += x[j]; grad[j] += 1.0; }
        hist[k] = elbo;
        b1 *= 0.9; b2 *= 0.999;
        for (int i = 0, row = 0; i < PARAMS; ++i) {
            double a = grad[i];
            m1[i] = 0.9*m1[i]+0.1*a;
            m2[i] = 0.999*m2[i]+((1.0-0.999)*a)*a;
            x[i] += 0.01*((m1[i]/(1.0-b1))/(sqrt(m2[i]/(1.0-b2))+1e-8));
            if (row < D && i == row_base(row)+row) { x[i] = clamp(x[i],-30.0,30.0); ++row; }
        }
    }
    for (int i = 0; i < D; ++i) diag[i] = exp(x[row_base(i)+i]);
    for (int i = 0; i < D; ++i) for (int j = 0; j < D; ++j) {
        double a = 0.0;
        for (int k = 0; k <= (i < j ? i : j); ++k)
            a += (k == i ? diag[i] : x[row_base(i)+k])*(k == j ? diag[j] : x[row_base(j)+k]);
        cov[i*D+j] = a;
    }
    for (int i = 0; i < D; ++i) diag[i] = sqrt(cov[i*D+i]);
    return hash(hist,600,hash(cov,D*D,hash(diag,D,hash(x,D,BASE))));
}
static double quad(double x) { return (-0.5*x)*x; }
static void densities(Particle *p) {
    double x = p->q[0], y = quad(x*0.25);
    p->prior = ((y+quad(p->q[1]))+quad(p->q[2]))+quad(p->q[3]);
    double a = quad(x+4.0), b = quad(x-4.0), hi = fmax(a,b), lo = fmin(a,b);
    p->ll = (hi-0.5568528194400547)+log(1.0+exp(lo-hi))-y;
}
static Weights moments(const Particle *x, double beta, double prev, double peak) {
    Weights r = {.beta=beta};
    double delta = beta-prev;
    for (int i = 0; i < NP; ++i) {
        double w = exp(delta*(x[i].ll-peak)); r.sum += w; r.ss += w*w;
    }
    return r;
}
static double ess(Weights w) { return w.sum*w.sum/w.ss; }
static uint32_t smc(void) {
    Particle *x = calloc(NP,sizeof(*x)), *y = calloc(NP,sizeof(*y));
    if (!x || !y) abort();
    uint64_t s = 229;
    double beta = 0.0, z = 0.0, path[17] = {0}, hist[16];
    for (int i = 0; i < NP; ++i) {
        for (int j = 0; j < 4; ++j) x[i].q[j] = (j == 0 ? 4.0 : 1.0)*normal(&s);
        densities(&x[i]);
    }
    s = 224;
    int i = 0;
    for (; i < 16 && beta < 1.0; ++i) {
        double peak = -INFINITY;
        for (int j = 0; j < NP; ++j) peak = fmax(peak,x[j].ll);
        Weights w = moments(x,1.0,beta,peak);
        if (ess(w) < 0.8*NP) {
            w = (Weights){.beta=beta,.sum=NP,.ss=NP};
            double hi = 1.0;
            for (int j = 0; j < 40; ++j) {
                double mid = 0.5*(w.beta+hi);
                if (mid == w.beta || mid == hi) break;
                Weights q = moments(x,mid,beta,peak);
                if (ess(q) >= 0.8*NP) w = q; else hi = mid;
            }
        }
        double delta = w.beta-beta, space = w.sum/NP;
        if (!(delta > 0.0)) abort();
        z += delta*peak+log(space);
        beta = w.beta; path[i+1] = beta; hist[i] = ess(w);
        double u = unit(&s), cdf = exp(delta*(x[0].ll-peak));
        for (int j = 0,k = 0; j < NP; ++j) {
            while (k+1 < NP && cdf < w.sum && (j+u)*space >= cdf) cdf += exp(delta*(x[++k].ll-peak));
            y[j] = x[k];
        }
        for (int j = 0; j < NP; ++j) for (int k = 0; k < 3; ++k) {
            Particle p = y[j];
            for (int d = 0; d < 4; ++d) p.q[d] += 1.35*normal(&s);
            densities(&p);
            double ratio = (p.prior-y[j].prior)+beta*(p.ll-y[j].ll);
            if (ratio > log(1.0-unit(&s))) y[j] = p;
        }
        Particle *swap = x; x = y; y = swap;
    }
    if (beta != 1.0) abort();
    uint32_t h = BASE;
    for (int j = 0; j < NP; ++j) h = hash(x[j].q,4,h);
    free(x); free(y);
    return hash(hist,i,hash(path,i+1,quant(z,h)));
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    const char *w = argv[1]; uint32_t result, full = 0;
    struct timespec a, b;
    if (clock_gettime(CLOCK_MONOTONIC,&a)) abort();
    if (strcmp(w,"gauss1") == 0) result = nuts(false,false,&full);
    else if (strcmp(w,"gauss4") == 0) result = nuts(false,true,&full);
    else if (strcmp(w,"logit1") == 0) result = nuts(true,false,&full);
    else if (strcmp(w,"logit4") == 0) result = nuts(true,true,&full);
    else if (strcmp(w,"advi") == 0) full = result = advi();
    else if (strcmp(w,"smc") == 0) full = result = smc();
    else return 2;
    if (clock_gettime(CLOCK_MONOTONIC,&b)) abort();
    long long elapsed = (b.tv_sec-a.tv_sec)*1000000000LL + (b.tv_nsec-a.tv_nsec);
    printf("CHECK %u %u NS %lld\n",(unsigned)result,(unsigned)full,elapsed);
    return 0;
}
