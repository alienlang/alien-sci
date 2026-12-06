#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* The five comparison arms use the same fixtures, scalar algorithms and FNV-1a checks. */
enum { W=256, H=256, PIX=W*H, M=256, K=128, N=262144 };
static const double tau=0.35, lam=0.13, shrink=0.9999999999999991;
static double *buf(size_t n) { double *p=calloc(n,sizeof *p); if (!p) abort(); return p; }
static uint64_t ns(void) { struct timespec t; if (clock_gettime(CLOCK_MONOTONIC,&t)) abort(); return (uint64_t)t.tv_sec*1000000000u+t.tv_nsec; }
static double draw(uint64_t *s) { *s=(*s*48271+1)%2147483647; return ((int)(*s%2048)-1024)/2048.0; }
static uint32_t check(const double *a,int n,uint32_t h) {
    for (int i=0;i<n;++i) {
        if (!isfinite(a[i]) || fabs(a[i])>2000) abort();
        int32_t q=(int32_t)(fabs(a[i])*1000000.0+0.5);
        h=(h^(uint32_t)(a[i]<0.0?-q:q))*UINT32_C(16777619);
    }
    return h;
}
static double norm(double x,double y) {
    double a=fabs(x),b=fabs(y),m=fmax(a,b);
    if (m==0.0) return 0.0;
    double q=fmin(a,b)/m;
    return m*sqrt(1.0+q*q);
}
static double adj(const double *p,int i,int col) {
    return ((col==0?0.0:p[i-1])+(i<W?0.0:p[PIX+i-W]))-(p[i]+p[PIX+i]);
}
static uint32_t rof(void) {
    double *y=buf(PIX),*u=buf(PIX),*bar=buf(PIX),*p=buf(2*PIX);
    uint64_t seed=501;
    for (int i=0;i<PIX;++i) y[i]=u[i]=bar[i]=0.5*draw(&seed)+(i%W>=128?1.0:0.0);
    for (int step=0;step<80;++step) {
        for (int i=0;i<PIX;++i) {
            double a=i%W==W-1?0.0:p[i]+tau*(bar[i+1]-bar[i]);
            double b=i+W>=PIX?0.0:p[PIX+i]+tau*(bar[i+W]-bar[i]);
            double r2=a*a+b*b, rad=shrink*lam, k=r2>rad*rad?rad/sqrt(r2):1.0;
            p[i]=k*a; p[PIX+i]=k*b;
        }
        for (int i=0;i<PIX;++i) {
            double old=u[i], x=old+(tau/1.35)*((y[i]-old)-adj(p,i,i%W));
            u[i]=x; bar[i]=x+(x-old);
        }
    }
    double gap=0.0,c=0.0;
    for (int i=0;i<PIX;++i) {
        double a=i%W==W-1?0.0:u[i+1]-u[i], b=i+W>=PIX?0.0:u[i+W]-u[i];
        double term=lam*norm(a,b), dot=a*p[i]+b*p[PIX+i], e=(u[i]-y[i])+adj(p,i,i%W);
        double v=(0.5*(e*e)+(fmax(0.0,term-dot)+3.552713678800501e-15*term))-c, s=gap+v;
        c=(s-gap)-v; gap=s;
    }
    if (!isfinite(gap)) abort();
    uint32_t h=check(u,PIX,UINT32_C(2166136261));
    free(y); free(u); free(bar); free(p);
    return h;
}
static double dot(const double *a,const double *b,int n) {
    double s=0.0;
    for (int i=0;i<n;++i) s+=a[i]*b[i];
    return s;
}
static double soft(double z,double t) { double v=fmax(0.0,fabs(z)-t); return z<0.0?-v:v; }
static void grad(const double *a,const double *at,const double *x,const double *b,double *g) {
    double err[M];
    for (int i=0;i<M;++i) err[i]=dot(a+i*K,x,K)-b[i];
    for (int j=0;j<K;++j) g[j]=dot(at+j*M,err,M);
}
static uint32_t lasso(void) {
    double a[M*K],at[K*M],b[M],x[K]={0},y[K]={0},g[K],z[K],d[K],ad[M];
    double step=0.0,scale=0.01,theta=1.0;
    uint64_t seed=313;
    for (int i=0;i<M;++i) {
        for (int j=0;j<K;++j) a[i*K+j]=at[j*M+i]=draw(&seed)/16.0+(i==j?0.25+(double)(j%16)/8.0:0.0);
    }
    for (int i=0;i<M;++i) b[i]=draw(&seed);
    double divisor=0.0;
    for (int i=0;i<M*K;++i) divisor=fmax(divisor,fabs(a[i]));
    for (int i=0;i<M*K;++i) { a[i]/=divisor; at[i]/=divisor; }
    for (int i=0;i<M;++i) b[i]/=divisor;
    double penalty=(0.01/divisor)/divisor; scale=penalty;
    grad(a,at,x,b,g);
    for (int j=0;j<K;++j) { step=fmax(step,dot(at+j*M,at+j*M,M)); scale=fmax(scale,fabs(g[j])); }
    step=1.0/step;
    for (int k=0;k<120;++k) {
        grad(a,at,y,b,g);
        for (;;) {
            for (int j=0;j<K;++j) { z[j]=soft(y[j]-step*g[j],step*penalty); d[j]=z[j]-y[j]; }
            for (int i=0;i<M;++i) ad[i]=dot(a+i*K,d,K);
            if (step*dot(ad,ad,M)<=1.000000000000002*dot(d,d,K)) break;
            step*=0.5;
        }
        double rst=0.0;
        for (int j=0;j<K;++j) rst+=(y[j]-z[j])*(z[j]-x[j]);
        double next=rst>0.0?1.0:0.5*(1.0+sqrt(1.0+4.0*(theta*theta)));
        double beta=rst>0.0?0.0:(theta-1.0)/next;
        for (int j=0;j<K;++j) { y[j]=z[j]+beta*(z[j]-x[j]); x[j]=z[j]; }
        theta=next;
    }
    grad(a,at,x,b,g);
    double r=0.0;
    for (int j=0;j<K;++j) r=fmax(r,fabs(x[j]-soft(x[j]-step*g[j],step*penalty)));
    if (!isfinite(r/step/scale)) abort();
    return check(x,K,UINT32_C(2166136261));
}
static void tv(const double *y,double *x,int n,double l) {
    int start=0,k=0,km=0,kp=0;
    double lo=y[0]-l,hi=y[0]+l,um=l,up=-l;
    for (;;) {
        int take=0;
        if (k==n-1) {
            if (um<0.0) take=-1;
            else if (up>0.0) take=1;
            else { double v=lo+um/(k-start+1); for (int i=start;i<=k;++i) x[i]=v; return; }
        } else {
            double a=um+(y[k+1]-lo),b=up+(y[k+1]-hi);
            if (a< -l) take=-1;
            else if (b>l) take=1;
            else {
                ++k; um=a; up=b;
                if (a>=l) { km=k; lo+=(a-l)/(k-start+1); um=l; }
                if (b<=-l) { kp=k; hi+=(b+l)/(k-start+1); up=-l; }
            }
        }
        if (take) {
            int end=take<0?km:kp; double v=take<0?lo:hi;
            for (int i=start;i<=end;++i) x[i]=v;
            k=km=kp=start=end+1;
            lo=take<0?y[k]:y[k]-(l+l); hi=take<0?y[k]+(l+l):y[k]; um=l; up=-l;
        }
    }
}
static void sift(double *a,int i,int n,double v) {
    for (int l=2*i+1;l<n;l=2*i+1) {
        int j=l+1<n && a[l+1]>a[l]?l+1:l;
        if (a[j]<=v) break;
        a[i]=a[j]; i=j;
    }
    a[i]=v;
}
static void simplex(const double *y,double *x,int n,double radius) {
    double top=y[0];
    for (int i=1;i<n;++i) top=fmax(top,y[i]);
    for (int i=0;i<n;++i) x[i]=fmin(radius,top-y[i])/radius;
    for (int i=n/2-1;i>=0;--i) sift(x,i,n,x[i]);
    for (int i=n-1;i>0;--i) { double v=x[i]; x[i]=x[0]; sift(x,0,i,v); }
    double prev=0.0,spent=0.0,c=0.0,delta=0.0;
    for (int i=1;i<=n;++i) {
        delta=((1.0-spent)+c)/i;
        if (i==n || x[i]-prev>=delta) break;
        double v=i*(x[i]-prev)-c,s=spent+v;
        c=(s-spent)-v; spent=s; prev=x[i];
    }
    for (int pass=0;pass<2;++pass) {
        double sum=0.0;
        int active=0;
        c=0.0;
        for (int i=0;i<n;++i) {
            x[i]=radius*fmax(0.0,(prev-(top-y[i])/radius)+delta);
            active+=x[i]>0.0;
            double v=x[i]/radius-c,s=sum+v; c=(s-sum)-v; sum=s;
        }
        double residual=(1.0-sum)+c;
        if (pass==0 && active>0 && fabs(residual)>1e-14) delta+=residual/active;
        else { if (!(fabs(residual)<1e-13)) abort(); break; }
    }
}
static uint32_t chains(void) {
    double *y=buf(N),*x=buf(N); uint64_t seed=711;
    for (int i=0;i<N;++i) y[i]=draw(&seed)+(i%1024>=512?0.5:0.0);
    tv(y,x,N,0.09); uint32_t h=check(x,N,UINT32_C(2166136261));
    simplex(y,x,N,32768.0); h=check(x,N,h); free(y); free(x); return h;
}
int main(void) {
    uint64_t t0=ns(); uint32_t a=rof(); uint64_t t1=ns();
    uint32_t b=lasso(); uint64_t t2=ns(); uint32_t c=chains(); uint64_t t3=ns();
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n", t1-t0,t2-t1,t3-t2,a,b,c);
    return 0;
}
