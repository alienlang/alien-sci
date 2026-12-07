#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define WIDTH 12
#define R 8.31446261815324
#define LN_P0 11.512925464970229
static const int atoms[4][8] = {{1,0,1,0,1,0,0,0}, {0,2,0,2,4,0,0,3}, {1,1,2,0,0,2,0,0}, {0,0,0,0,0,0,2,1}};
static const double feed[8] = {1,.5,0,0,.25,.2,.5,0};
static const double g0[8] = {-2,-3,-4,0,-2.8,-.1,.1,-1.2};

typedef struct { int lhs[WIDTH], rhs[WIDTH], reversible; double a, beta, ea; } Reaction;
static Reaction rx[24];
static const Reaction wgs[] = {{{1,1,0,0}, {0,0,1,1}, 1, 8,0,0}};
static const Reaction rob[] = {{{1,0,0}, {0,1,0}, 0,.04,0,0}, {{0,1,1}, {1,0,1}, 0,1e4,0,0}, {{0,2,0}, {0,1,1}, 0,3e7,0,0}};

/* Partial pivoting for both the KKT and implicit stage solves. */
static void solve(int n, double *a, double *b) {
    for (int k=0;k<n;k++) {
        int p=k;
        for (int i=k+1;i<n;i++) if (fabs(a[i*n+k])>fabs(a[p*n+k])) p=i;
        if (!isfinite(a[p*n+k]) || a[p*n+k]==0) abort();
        for (int j=k;j<n;j++) { double t=a[k*n+j]; a[k*n+j]=a[p*n+j]; a[p*n+j]=t; }
        double z=b[p]; b[p]=b[k]; b[k]=z;
        for (int i=k+1;i<n;i++) {
            double m=a[i*n+k]/a[k*n+k];
            for (int j=k+1;j<n;j++) a[i*n+j]-=m*a[k*n+j];
            b[i]-=m*b[k];
        }
    }
    for (int i=n-1;i>=0;i--) {
        for (int j=i+1;j<n;j++) b[i]-=a[i*n+j]*b[j];
        b[i]/=a[i*n+i];
    }
}

static double residual(const double *g, const double *b, double logp, const double *z, double *x, double *r, double *s) {
    *s=0;
    for (int j=0;j<8;j++) {
        if (!(z[j]>-690 && z[j]<30)) return INFINITY;
        x[j]=exp(z[j]); *s+=x[j];
    }
    double lp=logp-log(*s), norm=0;
    for (int j=0;j<8;j++) {
        r[j]=g[j]+(z[j]+lp);
        for (int k=0;k<4;k++) r[j]+=z[8+k]*atoms[k][j];
    }
    for (int k=0;k<4;k++) {
        double v=0;
        for (int j=0;j<8;j++) v+=atoms[k][j]*x[j];
        r[8+k]=(v-b[k])/b[k];
    }
    for (int j=0;j<12;j++) { if (!isfinite(r[j])) return INFINITY; norm=fmax(norm,fabs(r[j])); }
    return norm;
}

static void equilibrium(int i, double *out) {
    double sum=0, s, x[8], g[8], b[4]={0}, z[12]={0}, f[12], a[144];
    for (int j=0;j<8;j++) sum+=feed[j];
    double t=650+(13*i)%501, lp=log(90000+1000*(i%97))-LN_P0;
    for (int j=0;j<8;j++) {
        double y=feed[j]/sum; z[j]=log(fmax(y,.125/8)); g[j]=g0[j]+.0005*(t-900)*(j-3);
        for (int k=0;k<4;k++) b[k]+=atoms[k][j]*y;
    }
    for (int it=0;it<=180;it++) {
        double err=residual(g,b,lp,z,x,f,&s);
        if (err<2e-13) { for (int j=0;j<8;j++) out[j]=x[j]*sum; return; }
        for (int u=0;u<12;u++) for (int v=0;v<12;v++) {
            a[12*u+v]=u<8 ? (v<8 ? (u==v)-x[v]/s : atoms[v-8][u]) : (v<8 ? atoms[u-8][v]*x[v]/b[u-8] : 0);
        }
        for (int j=0;j<12;j++) f[j]=-f[j];
        solve(12,a,f);
        int accepted=0;
        for (int back=0;back<48;back++) {
            double next[12], w[12], h=ldexp(1,-back);
            for (int j=0;j<12;j++) next[j]=z[j]+h*f[j];
            if (residual(g,b,lp,next,x,w,&s)<err) { memcpy(z,next,sizeof z); accepted=1; break; }
        }
        if (!accepted) abort();
    }
    abort();
}

/* Integer exponents and omitted zero-order derivative terms match the core API. */
static double mono(int n, const double *x, const int *a, int d, double p) {
    for (int j=0;j<n;j++) {
        int e=a[j];
        if (j==d) { if (!e) return 0.; p*=e--; }
        for (int k=0;k<e;k++) p*=x[j];
    }
    return p;
}

static void kinetics(int n, int m, const Reaction *reactions, double t, const double *g,
                     const double *x, double *progress, double *f, double *jac) {
    memset(f,0,(size_t)n*sizeof *f); memset(jac,0,(size_t)(n*n)*sizeof *jac);
    const double lt=log(t), rt=R*t;
    for (int i=0;i<m;i++) {
        const Reaction *r=&reactions[i];
        double k=(r->beta==0 && r->ea==0) ? r->a : exp(log(r->a)+(r->beta*lt-r->ea/rt));
        double dg=0, rev=0; int dn=0;
        if (r->reversible) {
            for (int j=0;j<n;j++) { int nu=r->rhs[j]-r->lhs[j]; dg+=nu*g[j]; dn+=nu; }
            rev=exp(dg-dn*(LN_P0-log(rt)));
        }
        double omega=k*(mono(n,x,r->lhs,-1,1)-(rev!=0 ? mono(n,x,r->rhs,-1,rev) : 0));
        progress[i]=omega;
        for (int j=0;j<n;j++) f[j]+=(r->rhs[j]-r->lhs[j])*omega;
        for (int c=0;c<n;c++) {
            double d=k*(mono(n,x,r->lhs,c,1)-(rev!=0 ? mono(n,x,r->rhs,c,rev) : 0));
            for (int j=0;j<n;j++) jac[n*j+c]+=(r->rhs[j]-r->lhs[j])*d;
        }
    }
}

static void rates(int i, double *out) {
    double x[12], g[12];
    for (int j=0;j<12;j++) { x[j]=.125+((3*i+5*j)%64)*.015625; g[j]=(j-5)*.03125; }
    kinetics(12,24,rx,500+(11*i)%400,g,x,out,out+24,out+36);
}

static void reactor(int i, double *out) {
    int even=(i%2)==0, n=even?4:3; double h=.00001, y[4]={1+(i%7)*.03125,even?.75:0,0,0};
    const double g[4]={even?.2:0,even?-.1:0,even?-.4:0,even?.3:0};
    for (int step=0;step<56;step++,h*=1.22) {
        double progress[3], f[4], a[16];
        kinetics(n,even?1:3,even?wgs:rob,even?900:300,g,y,progress,f,a);
        for (int j=0;j<n;j++) { f[j]*=h; for (int k=0;k<n;k++) a[j*n+k]=(j==k)-h*a[j*n+k]; }
        solve(n,a,f);
        for (int j=0;j<n;j++) y[j]+=f[j];
    }
    memcpy(out,y,sizeof y);
}

static uint64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)!=0) abort();
    return (uint64_t)t.tv_sec*UINT64_C(1000000000)+(uint64_t)t.tv_nsec;
}

static uint32_t digest(const double *a, size_t n) {
    uint32_t h=UINT32_C(2166136261);
    for (size_t i=0;i<n;i++) {
        double v=a[i];
        if (!(fabs(v)<1e8)) abort();
        uint32_t q=(uint32_t)(int64_t)(100000*v+(v<0?-.5:.5));
        h=(h^q)*UINT32_C(16777619);
    }
    return h;
}

int main(void) {
    for (int i=0;i<24;i++) {
        Reaction *r=&rx[i];
        r->lhs[i%12]=r->rhs[(i+1)%12]=1;
        if (i%4) r->lhs[(i+3)%12]=r->rhs[(i+7)%12]=1;
        r->a=.25+.0625*(i+1); r->beta=i%3?0:.125; r->ea=50*(i+1); r->reversible=i%2;
    }
    double a[4000], d[200], *b=calloc(900000,sizeof *b);
    if (!b) return 1;
    equilibrium(0,a); rates(0,b); reactor(0,d); reactor(1,d);
    uint64_t t0=ns();
    for (int i=0;i<500;i++) equilibrium(i,a+8*i);
    uint64_t t1=ns();
    for (int i=0;i<5000;i++) rates(i,b+180*i);
    uint64_t t2=ns();
    for (int i=0;i<50;i++) reactor(i,d+4*i);
    uint64_t t3=ns();
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n",
           t1-t0,t2-t1,t3-t2,digest(a,4000),digest(b,900000),digest(d,200));
    free(b);
    return 0;
}
