/* Native binary64 reference for the second-order indexed FMM, FSM and HJ-WENO workloads. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const double inf = 1e100;
static double sq(double a) { return a*a; }
static double min(double a, double b) { return a < b ? a : b; }
static double max(double a, double b) { return a > b ? a : b; }
static void *alloc(size_t n, size_t size) {
    void *p = calloc(n, size);
    if (!p) { perror("calloc"); exit(1); }
    return p;
}

/* Keep the obstacle and velocity fixtures independent of the timed solver. */
static double *fixture(int w, bool level) {
    double *f = alloc((size_t)w*w, sizeof *f);
    for (int i = 0; i < w*w; ++i) {
        int x = i%w, y = i/w;
        if (level) f[i] = sq(1.0 - sq((x - 64)*0.015625))*sq(1.0 - sq((y - 64)*0.015625)) - 0.25;
        else f[i] = x > 0 && x%37 == 0 && y%56 < 40 ? 0.0 : 1.0 + 0.125*((13*x + 7*y)&7);
    }
    return f;
}

static int near(int w, int i, int ax, int d) {
    int k = (ax ? i/w : i%w) + d;
    return k >= 0 && k < w ? i + d*(ax ? w : 1) : -1;
}

static double accepted(const double *t, const int32_t *p, int i) {
    return i < 0 || (p && p[i] != -2) ? inf : t[i];
}

/* Add the larger neighbor only if the one-axis solution reaches it. */
static double update(const double *t, const int32_t *p, int w, int i, double f, bool second) {
    double a[2], wa[2];
    for (int ax = 0; ax < 2; ++ax) {
        double l = accepted(t,p,near(w,i,ax,-1)), r = accepted(t,p,near(w,i,ax,1));
        int d = l <= r ? -1 : 1;
        a[ax] = d < 0 ? l : r;
        double b = second ? accepted(t,p,near(w,i,ax,2*d)) : inf;
        wa[ax] = 1.0;
        if (second && b < a[ax] && a[ax] < inf) { a[ax] += (a[ax]-b)/3.0; wa[ax] = 2.25; }
    }
    if (a[0] == inf && a[1] == inf) return inf;
    int k = a[0] <= a[1] ? 0 : 1, j = 1-k;
    double x = a[k], y = a[j], wx = wa[k], wy = wa[j];
    double s = (1.0/w)/f, d = y-x, c = sq(s)-wx*sq(d);
    if (c <= 0.0) return x+s/sqrt(wx);
    double b = wx*d;
    return y+c/(b+sqrt(sq(b)+(wx+wy)*c));
}

/* Maintain an indexed min-heap and deterministic equal-key ordering. */
static bool prior(const double *v, int i, int j) { return v[i] < v[j] || (v[i] == v[j] && i < j); }
static void place(int32_t *h, int32_t *p, int k, int i) { h[k]=i; p[i]=k; }
static void up(const double *v, int32_t *h, int32_t *p, int k, int i) {
    while (k > 0) {
        int j=(k-1)/2, a=h[j];
        if (!prior(v,i,a)) break;
        place(h,p,k,a); k=j;
    }
    place(h,p,k,i);
}
static void down(const double *v, int32_t *h, int32_t *p, int n, int k, int i) {
    for (int l=2*k+1; l<n; l=2*k+1) {
        int j=l+1<n && prior(v,h[l+1],h[l]) ? l+1 : l, a=h[j];
        if (!prior(v,a,i)) break;
        place(h,p,k,a); k=j;
    }
    place(h,p,k,i);
}

static double *march(const double *f, int w) {
    int n=w*w, size=1;
    double *v=alloc((size_t)n,sizeof *v);
    int32_t *h=alloc((size_t)n,sizeof *h), *p=alloc((size_t)n,sizeof *p);
    for (int i=1;i<n;++i) { p[i]=-1; v[i]=inf; }
    while (size) {
        int i=h[0], last=h[--size];
        p[i]=-2;
        if (size) down(v,h,p,size,0,last);
        for (int k=0;k<4;++k) {
            int j=near(w,i,k/2,k%2 ? 1 : -1);
            if (j<0 || p[j]==-2 || f[j]==0.0) continue;
            double a=update(v,p,w,j,f[j],true), old=v[j];
            int pos=p[j];
            if (a==old) continue;
            v[j]=a;
            if (pos==-1) up(v,h,p,size++,j);
            else if (a<old) up(v,h,p,pos,j);
            else down(v,h,p,size,pos,j);
        }
    }
    free(p); free(h);
    return v;
}

/* Use one full cycle of four sweeps per iteration, with bitwise convergence exit. */
static double *sweep(const double *f, int w) {
    int n=w*w;
    double *v=alloc((size_t)n,sizeof *v);
    for (int i=1;i<n;++i) v[i]=inf;
    for (int pass=0;pass<2;++pass) {
        bool changed=false;
        for (int dir=0;dir<4;++dir) for (int k=0;k<n;++k) {
            int x=k%w,y=k/w,i=(dir&2?w-1-y:y)*w+(dir&1?w-1-x:x);
            if (i==0 || f[i]==0.0) continue;
            double a=update(v,NULL,w,i,f[i],false);
            if (a<v[i]) { v[i]=a; changed=true; }
        }
        if (!changed) break;
    }
    return v;
}

/* Jiang-Shu smoothness, Jiang-Peng scale-invariant regularization and overflow-safe weight normalization. */
static double weno(double a,double b,double c,double d,double e) {
    double eps=1e-99+1e-6*max(max(max(sq(a),sq(b)),max(sq(c),sq(d))),sq(e));
    double s0=eps+(1.0833333333333333*sq((a-2*b)+c)+0.25*sq((a-4*b)+3*c));
    double s1=eps+(1.0833333333333333*sq((b-2*c)+d)+0.25*sq(b-d));
    double s2=eps+(1.0833333333333333*sq((c-2*d)+e)+0.25*sq((3*c-4*d)+e));
    double m=min(min(s0,s1),s2), w0=0.1*sq(m/s0),w1=0.6*sq(m/s1),w2=0.3*sq(m/s2);
    double p0=(2*a-7*b)+11*c,p1=(-b+5*c)+2*d,p2=(2*c+5*d)-e;
    return ((w0*p0+w1*p1)+w2*p2)/(6.0*((w0+w1)+w2));
}

static double sample(const double *u,int i,int j,int s,int w,int d) {
    int k=j+d;
    return u[i+s*(k<0?d+w:k>=w?d-w:d)];
}
static double flux(const double *u,int i,int j,int s,int w,double speed) {
    int d=speed>0.0?1:-1;
    double m=(double)(d*w),a=sample(u,i,j,s,w,-3*d),b=sample(u,i,j,s,w,-2*d),c=sample(u,i,j,s,w,-d);
    double z=u[i],p=sample(u,i,j,s,w,d),q=sample(u,i,j,s,w,2*d);
    return speed*weno(m*(b-a),m*(c-b),m*(z-c),m*(p-z),m*(q-p));
}

static void stage(const double *b,const double *u,double *v,int w,double mix) {
    for (int i=0;i<w*w;++i) {
        double f=0.0-(flux(u,i,i%w,1,w,0.625)+flux(u,i,i/w,w,w,-0.375));
        v[i]=b[i]+mix*((u[i]-b[i])+0.00390625*f);
    }
}
static double *advect(const double *u, int w) {
    int n=w*w;
    const double *v=u;
    for (int j=0;j<40;++j) {
        double *a=alloc((size_t)n,sizeof *a),*b=alloc((size_t)n,sizeof *b),*c=alloc((size_t)n,sizeof *c);
        stage(v,v,a,w,1.0); stage(v,a,b,w,0.25); stage(v,b,c,w,0.6666666666666666);
        free(a); free(b);
        if (v!=u) free((void *)v);
        v=c;
    }
    return (double *)v;
}

/* Check every output lane outside the timed section. */
static uint32_t checksum(const double *v,int n) {
    uint32_t h=2166136261u;
    for (int i=0;i<n;++i) {
        if (!isfinite(v[i])) { fputs("nonfinite output\n",stderr); exit(1); }
        int32_t q=v[i]==inf ? INT32_MIN : (int32_t)floor(1000000.0*v[i]+0.5);
        h=(h^(uint32_t)q)*16777619u;
    }
    return h;
}

static double now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) { perror("clock_gettime"); exit(1); }
    return (double)t.tv_sec*1e3+(double)t.tv_nsec*1e-6;
}

int main(int argc,char **argv) {
    if (argc!=2) return 2;
    const char *job=argv[1];
    bool level=strcmp(job,"weno")==0, fmm=strcmp(job,"fmm")==0;
    if (!level && !fmm && strcmp(job,"fsm")!=0) return 2;
    int w=level?128:256;
    double *(*solve)(const double *,int)=level?advect:fmm?march:sweep;
    double *f=fixture(w,level),*warm=solve(f,w);
    uint32_t h=checksum(warm,w*w);
    free(warm);
    double start=now(),*v=solve(f,w),end=now();
    uint32_t k=checksum(v,w*w);
    free(v); free(f);
    if (h!=k) return 1;
    printf("%s %.9f %u\n",job,end-start,k);
    return 0;
}
