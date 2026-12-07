/* C reference arm: contiguous doubles, thin Householder QR and Cholesky. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 100000
#define K 10
#define L 14

typedef struct { int rows, cols; double *v; } Mat;
typedef struct { Mat q, r; } QR;
typedef struct { Mat beta, influence; } Fit;
typedef struct { Mat x, y, z, t, m0, m1; } Data;
#define AT(a,i,j) ((a).v[(size_t)(i) * (a).cols + (j)])

static Mat mat(int rows, int cols) {
    Mat a = {rows, cols, calloc((size_t)rows * cols, sizeof(double))};
    if (!a.v) abort();
    return a;
}
static void drop(Mat a) { free(a.v); }
static Mat ident(int n) {
    Mat a = mat(n, n);
    for (int i = 0; i < n; ++i) AT(a,i,i) = 1;
    return a;
}
static Mat trans(Mat a) {
    Mat b = mat(a.cols, a.rows);
    for (int i = 0; i < a.rows; ++i)
        for (int j = 0; j < a.cols; ++j) AT(b,j,i) = AT(a,i,j);
    return b;
}
static Mat mul(Mat a, Mat b) {
    if (a.cols != b.rows) abort();
    Mat c = mat(a.rows, b.cols);
    for (int i = 0; i < a.rows; ++i)
        for (int k = 0; k < a.cols; ++k) {
            double v = AT(a,i,k);
            for (int j = 0; j < b.cols; ++j) AT(c,i,j) += v * AT(b,k,j);
        }
    return c;
}
/* Multiply A^T B directly, without allocating another copy of the tall design. */
static Mat tmul(Mat a, Mat b) {
    if (a.rows != b.rows) abort();
    Mat c = mat(a.cols, b.cols);
    for (int i = 0; i < a.rows; ++i)
        for (int h = 0; h < a.cols; ++h) {
            double v = AT(a,i,h);
            for (int j = 0; j < b.cols; ++j) AT(c,h,j) += v * AT(b,i,j);
        }
    return c;
}
/* Compute and mirror the upper triangle, using contiguous rows. */
static Mat cross_sym(Mat s) {
    Mat v = mat(s.cols, s.cols);
    for (int i = 0; i < s.rows; ++i)
        for (int h = 0; h < s.cols; ++h) {
            double x = AT(s,i,h);
            for (int j = h; j < s.cols; ++j) AT(v,h,j) += x * AT(s,i,j);
        }
    for (int h = 0; h < s.cols; ++h)
        for (int j = h + 1; j < s.cols; ++j) AT(v,j,h) = AT(v,h,j);
    return v;
}
static Mat sub(Mat a, Mat b) {
    Mat c = mat(a.rows, a.cols);
    for (int i = 0; i < a.rows * a.cols; ++i) c.v[i] = a.v[i] - b.v[i];
    return c;
}
static Mat residual(Mat x, Mat y, Mat beta) {
    Mat p = mul(x, beta), u = sub(y, p);
    drop(p); return u;
}
static Mat weighted(Mat x, Mat w) {
    Mat wx = mat(x.rows, x.cols);
    for (int i = 0; i < x.rows; ++i)
        for (int j = 0; j < x.cols; ++j) AT(wx,i,j) = AT(x,i,j) * w.v[i];
    return wx;
}
static double dot(const double *x, const double *y, int n) {
    double acc = 0;
    for (int i = 0; i < n; ++i) acc += x[i] * y[i];
    return acc;
}

/* Pack columns so Householder inner products use contiguous lanes. */
static void reflect(const double *v, double *x, int n, double tau) {
    double h = tau * dot(v, x, n);
    for (int i = 0; i < n; ++i) x[i] -= h * v[i];
}
static QR qr(Mat x) {
    const int n = x.rows, k = x.cols;
    Mat w = trans(x), r = mat(k,k), qt = mat(k,n);
    double tau[L] = {0};
    if (k > L || n < k) abort();
    for (int j = 0; j < k; ++j) {
        double *v = &AT(w,j,j);
        double norm = sqrt(dot(v,v,n-j)), head = *v;
        if (!(norm > 0)) abort();
        double d = head < 0 ? norm : -norm;
        tau[j] = 1 - head / d;
        for (int i = 1; i < n-j; ++i) v[i] /= head - d;
        *v = 1;
        AT(r,j,j) = d;
        for (int c = j + 1; c < k; ++c) {
            reflect(v, &AT(w,c,j), n-j, tau[j]);
            AT(r,j,c) = AT(w,c,j);
        }
    }
    for (int j = 0; j < k; ++j) {
        AT(qt,j,j) = 1;
        for (int c = j; c >= 0; --c) reflect(&AT(w,c,c), &AT(qt,j,c), n-c, tau[c]);
    }
    Mat q = trans(qt); drop(w); drop(qt);
    return (QR){q, r};
}
static Mat chol(Mat a) {
    Mat c = mat(a.rows, a.cols);
    for (int i = 0; i < a.rows; ++i)
        for (int j = 0; j <= i; ++j) {
            double v = AT(a,i,j) - dot(&AT(c,i,0), &AT(c,j,0), j);
            if (i == j && !(v > 0)) abort();
            AT(c,i,j) = i == j ? sqrt(v) : v / AT(c,j,j);
        }
    return c;
}
static Mat solve(Mat a, Mat y, int upper) {
    Mat x = mat(y.rows, y.cols);
    for (int i0 = 0; i0 < a.rows; ++i0) {
        int i = upper ? a.rows - i0 - 1 : i0;
        for (int j = 0; j < y.cols; ++j) {
            double v = AT(y,i,j);
            for (int k = upper ? i + 1 : 0; k < (upper ? a.rows : i); ++k)
                v -= AT(a,i,k) * AT(x,k,j);
            AT(x,i,j) = v / AT(a,i,i);
        }
    }
    return x;
}
static Mat inverse_tri(Mat a, int upper) {
    Mat eye = ident(a.rows), ai = solve(a, eye, upper);
    drop(eye); return ai;
}
static Fit fit(Mat x, Mat y, const Mat *basis) {
    QR f = qr(x);
    Mat ri = inverse_tri(f.r, 1), rit = trans(ri), qy = tmul(f.q, y);
    Mat beta = mul(ri, qy), a = mul(f.q, rit);
    if (basis) { Mat next = mul(*basis, a); drop(a); a = next; }
    drop(f.q); drop(f.r); drop(ri); drop(rit); drop(qy);
    return (Fit){beta, a};
}
static double draw(int i, int j) {
    uint64_t k = i * 32 + j + 1;
    uint64_t a = ((k ^ (k >> 16)) * 83492791) & 0x7fffffff;
    uint64_t b = ((a ^ (a >> 13)) * 742193) & 0x7fffffff;
    return (double)(b ^ (b >> 16)) / 1073741824.0 - 1.0;
}
static Data fixture(int job) {
    Data d = {mat(N,K), mat(N,1), {0}, mat(N,1), mat(N,1), mat(N,1)};
    if (job == 1) d.z = mat(N,L);
    for (int i = 0; i < N; ++i) {
        double noise = draw(i,15);
        for (int j = 0; j < K; ++j)
            AT(d.x,i,j) = job && j == 0 ? 1 : job == 1 ? draw(i,j) + .2 * draw(i,j+4) + .35 * noise : draw(i,j);
        if (job == 0) {
            double u = i/200, t = i%200;
            d.y.v[i] = (1 + .0001*u)*AT(d.x,i,0) - .4*AT(d.x,i,1) + .005*u + .005*t + .5*draw(i,14);
        } else if (job == 1) {
            for (int j = 0; j < L; ++j) AT(d.z,i,j) = j == 0 ? 1 : draw(i,j);
            d.y.v[i] = 1.5*AT(d.x,i,1) - .75*AT(d.x,i,2) + .25*AT(d.x,i,9) + noise*(1+.1*draw(i,1)) + .4*draw(i,16);
        } else {
            d.t.v[i] = draw(i,16) < .4*AT(d.x,i,1) - .2*AT(d.x,i,2);
            d.m0.v[i] = .3 + .8*AT(d.x,i,1);
            d.m1.v[i] = d.m0.v[i] + (1.3 + .3*AT(d.x,i,3));
            d.y.v[i] = (d.t.v[i] ? d.m1.v[i] : d.m0.v[i]) + .4*noise;
        }
    }
    return d;
}
static uint32_t mix(uint32_t h, double x, double scale) {
    if (!isfinite(x) || fabs(x * scale) > 9e18) abort();
    int64_t q = (int64_t)(x * scale + (x < 0 ? -.5 : .5));
    return (uint32_t)(((uint64_t)h * 65599 + (uint64_t)q) & 0x7fffffff);
}
static uint32_t hash(uint32_t h, Mat x, double scale) {
    for (int i = 0; i < x.rows * x.cols; ++i) h = mix(h, x.v[i], scale);
    return h;
}
static Mat scores_gram(Mat a, Mat u) {
    Mat s = weighted(a, u), v = cross_sym(s);
    drop(s); return v;
}

static int group(int i, int side) { return side ? i % 200 : i / 200; }
static double project(Mat xy, int side) {
    int g = side ? 200 : 500;
    Mat s = mat(g, xy.cols);
    int n[500] = {0};
    for (int i = 0; i < N; ++i) {
        int j = group(i, side); ++n[j];
        for (int c = 0; c < xy.cols; ++c) AT(s,j,c) += AT(xy,i,c);
    }
    double peak = 0;
    for (int j = 0; j < g; ++j)
        for (int c = 0; c < xy.cols; ++c) {
            AT(s,j,c) /= n[j];
            peak = fmax(peak, fabs(AT(s,j,c)));
        }
    for (int i = 0; i < N; ++i)
        for (int c = 0; c < xy.cols; ++c) AT(xy,i,c) -= AT(s,group(i,side),c);
    drop(s); return peak;
}
static void within(Mat a) {
    /* Each lane uses the same relative threshold as the production estimator. */
    for (int c = 0; c < a.cols; ++c) {
        Mat v = mat(N,1);
        double peak = 0;
        for (int i = 0; i < N; ++i) { v.v[i] = AT(a,i,c); peak = fmax(peak, fabs(v.v[i])); }
        int j;
        for (j = 0; j < 500; ++j) {
            double pa = project(v,0), pb = project(v,1);
            if (fmax(pa,pb) <= peak * 2e-15) break;
        }
        if (j == 500) abort();
        for (int i = 0; i < N; ++i) AT(a,i,c) = v.v[i];
        drop(v);
    }
}
static Mat copy(Mat x) {
    Mat w = mat(x.rows,x.cols);
    memcpy(w.v,x.v,(size_t)x.rows * x.cols * sizeof(double));
    return w;
}
static uint32_t panel(Data d) {
    Mat x = copy(d.x), y = copy(d.y);
    within(x); within(y);
    Fit f = fit(x,y,NULL);
    Mat u = residual(x,y,f.beta), s = mat(500,K);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < K; ++j) AT(s,i/200,j) += AT(f.influence,i,j) * u.v[i];
    Mat v = cross_sym(s);
    double scale = (500.0/499.0)*((N-1.0)/(N-K-699.0));
    for (int i = 0; i < K*K; ++i) v.v[i] *= scale;
    uint32_t h = hash(hash(19, f.beta, 1e7), v, 1e9);
    drop(x); drop(y); drop(f.beta); drop(f.influence); drop(u); drop(s); drop(v);
    return h;
}
static uint32_t iv(Data d) {
    QR z = qr(d.z);
    Mat dx = tmul(z.q,d.x), dy = tmul(z.q,d.y), px = mul(z.q,dx), mx = sub(d.x,px);
    Fit f = fit(dx,dy,&z.q);
    Mat u = residual(d.x,d.y,f.beta), s = scores_gram(z.q,u), ch = chol(s), w = inverse_tri(ch,0);
    Mat wx = mul(w,dx), wy = mul(w,dy), wt = trans(w), basis = mul(z.q,wt);
    Fit g = fit(wx,wy,&basis);
    Mat v = residual(d.x,d.y,g.beta), qa = tmul(z.q,u), qg = tmul(z.q,v), wg = mul(w,qg);
    Mat cf = scores_gram(f.influence,u), cg = scores_gram(g.influence,v);
    uint32_t h = hash(hash(hash(hash(19,f.beta,1e7),cf,1e9),g.beta,1e7),cg,1e9);
    h = mix(mix(h,dot(wg.v,wg.v,L),1e7),N*dot(qa.v,qa.v,L)/dot(u.v,u.v,N),1e7);
    for (int k = 1; k < K; ++k) {
        double explained = 0, rss = 0;
        for (int i = 1; i < L; ++i) explained += AT(dx,i,k)*AT(dx,i,k);
        for (int i = 0; i < N; ++i) rss += AT(mx,i,k)*AT(mx,i,k);
        h = mix(h, explained/rss*((N-L)/(double)(L-1)), 1e5);
    }
    Mat all[] = {z.q,z.r,dx,dy,px,mx,f.beta,f.influence,u,s,ch,w,wx,wy,wt,basis,g.beta,g.influence,v,qa,qg,wg,cf,cg};
    for (size_t i = 0; i < sizeof(all)/sizeof(all[0]); ++i) drop(all[i]);
    return h;
}

static double logit_state(Mat x, Mat t, Mat b, Mat p, Mat g, Mat w) {
    Mat e = mul(x,b);
    double loss = .25*dot(b.v,b.v,K);
    for (int i = 0; i < N; ++i) {
        double a = e.v[i], z = exp(-fabs(a)), d = 1 + z;
        p.v[i] = (a < 0 ? z : 1)/d;
        g.v[i] = (t.v[i] ? (a < 0 ? 1 : z) : -(a < 0 ? z : 1))/d;
        w.v[i] = sqrt(z)/d;
        loss += fmax(0,t.v[i] ? -a : a) + log1p(z);
    }
    drop(e); return loss;
}
static int irls_step(Data d, Mat b, Mat p, Mat g, Mat w, Mat delta, double *loss) {
    Mat score = tmul(d.x,g), gram = scores_gram(d.x,w);
    for (int j = 0; j < K; ++j) { score.v[j] -= .5*b.v[j]; AT(gram,j,j) += .5; }
    Mat ch = chol(gram), ct = trans(ch), mid = solve(ch,score,0), dv = solve(ct,mid,1);
    double dec = dot(dv.v,score.v,K), step = 0, peak = 0;
    for (int j = 0; j < K; ++j) {
        step = fmax(step, fabs(dv.v[j]));
        peak = fmax(peak, fabs(b.v[j]));
    }
    int converged = dec <= 1e-14*N && step <= 1e-7*(1+peak);
    memcpy(delta.v,dv.v,sizeof(double)*K);
    if (!converged) {
        Mat candidate = mat(K,1);
        double a = 1;
        int it;
        for (it = 0; it < 40; ++it, a *= .5) {
            for (int j = 0; j < K; ++j) candidate.v[j] = b.v[j] + a*delta.v[j];
            double next = logit_state(d.x,d.t,candidate,p,g,w);
            if (next <= *loss + 8e-16*(*loss)) { *loss = next; memcpy(b.v,candidate.v,sizeof(double)*K); break; }
        }
        drop(candidate);
        if (it == 40) abort();
    }
    drop(score); drop(gram); drop(ch); drop(ct); drop(mid); drop(dv);
    return converged;
}
static uint32_t aipw(Data d) {
    Mat b = mat(K,1), p = mat(N,1), g = mat(N,1), w = mat(N,1), delta = mat(K,1);
    double loss = logit_state(d.x,d.t,b,p,g,w);
    int it;
    for (it = 0; it <= 50; ++it) if (irls_step(d,b,p,g,w,delta,&loss)) break;
    if (it > 50) abort();
    double mean = 0, ss = 0;
    for (int i = 0; i < N; ++i) {
        double pi = fmax(.01,fmin(.99,p.v[i]));
        double v = d.m1.v[i]-d.m0.v[i] + (d.t.v[i] ? (d.y.v[i]-d.m1.v[i])/pi : (d.m0.v[i]-d.y.v[i])/(1-pi));
        double diff = v-mean; mean += diff/(i+1); ss += diff*(v-mean);
    }
    uint32_t h = mix(mix(hash(19,b,1e7),mean,1e7),sqrt(ss/(N-1)/N),1e9);
    drop(b); drop(p); drop(g); drop(w); drop(delta);
    return h;
}
static double now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) abort();
    return t.tv_sec + t.tv_nsec * 1e-9;
}
int main(int argc, char **argv) {
    if (argc != 4) return 2;
    int job = !strcmp(argv[1],"panel") ? 0 : !strcmp(argv[1],"iv") ? 1 : !strcmp(argv[1],"aipw") ? 2 : -1;
    int reps = atoi(argv[2]), warm = atoi(argv[3]);
    if (job < 0 || reps < 1 || warm < 0) return 2;
    Data d = fixture(job);
    uint32_t (*run[])(Data) = {panel,iv,aipw};
    uint32_t ck = 0;
    for (int i = 0; i < warm; ++i) ck = run[job](d);
    double start = now();
    for (int i = 0; i < reps; ++i) ck = run[job](d);
    printf("WORKLOAD %s MS %.9f CHECKSUM %u\n",argv[1],(now()-start)*1000/reps,ck);
    drop(d.x); drop(d.y); drop(d.z); drop(d.t); drop(d.m0); drop(d.m1);
    return 0;
}
