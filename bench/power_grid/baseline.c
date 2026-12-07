/* ISO C reference for the three binary64 power-grid benchmark workloads. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { N = 64, M = 100, NR = N - 1, MAXD = 2 * NR };
#define SEED UINT32_C(2166136261)
typedef struct { int f, t; double r, x, bc, tap, shift; } Branch;
typedef struct { double x, y; } Z;

static Z zadd(Z a, Z b) { return (Z){a.x + b.x, a.y + b.y}; }
static Z zsub(Z a, Z b) { return (Z){a.x - b.x, a.y - b.y}; }
static Z zscale(Z a, double k) { return (Z){a.x * k, a.y * k}; }
static Z zmul(Z a, Z b) { return (Z){a.x*b.x-a.y*b.y, a.x*b.y+a.y*b.x}; }
static double zabs(Z z) { return fmax(fabs(z.x), fabs(z.y)); }
static Z zdiv(Z a, Z b) {
    double s = zabs(b), u = b.x/s, v = b.y/s, d = u*u+v*v, x = a.x/s, y = a.y/s;
    return (Z){(x*u+y*v)/d, (y*u-x*v)/d};
}

static uint64_t now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
    return (uint64_t)t.tv_sec * 1000000000u + (uint64_t)t.tv_nsec;
}
static uint32_t mix(uint32_t h, uint32_t x) { return (h ^ x) * UINT32_C(16777619); }
static uint32_t hash1(uint32_t h, double x) {
    double q = x * 10000000.0;
    return mix(h, (uint32_t)(int64_t)(q + (q < 0.0 ? -0.5 : 0.5)));
}
static uint32_t hashv(uint32_t h, const double *x, int n) {
    for (int i=0;i<n;++i) h=hash1(h,x[i]);
    return h;
}
static uint32_t hashz(uint32_t h, const Z *v, int n) {
    for (int i=0;i<n;++i) { h=hash1(h,v[i].x); h=hash1(h,v[i].y); }
    return h;
}

static int fixture(Branch *b, int omit) {
    int m=0;
    for (int i=0;i<M;++i) if (i!=omit) {
        int f=i<N ? i : (i*7)%N;
        b[m++]=(Branch){f,(f+(i<N ? 1 : 13+i%7))%N,
            .01+.001*(i%5),.11+.01*(i%7),.001*(1+i%4),i%19==0?1.02:1.,i%23==0?.015:0.};
    }
    return m;
}

static void ybus(const Branch *b, int m, int grounded, Z *y) {
    for (int i=0;i<N;++i) y[i*N+i]=(Z){grounded?.2:0.,grounded?-.8:0.};
    for (int i=0;i<m;++i) {
        Branch a=b[i];
        double s=fmax(fabs(a.r),fabs(a.x)), u=a.r/s, v=a.x/s, d=u*u+v*v;
        double g=(u/d)/s, q=(-v/d)/s, bt=q+.5*a.bc, cs=cos(a.shift)/a.tap, sn=sin(a.shift)/a.tap;
        double gc=g*cs, bc=q*cs, gs=g*sn, bs=q*sn;
        int ff=a.f*N+a.f, ft=a.f*N+a.t, tf=a.t*N+a.f, tt=a.t*N+a.t;
        y[ff]=zadd(y[ff],(Z){(g/a.tap)/a.tap,(bt/a.tap)/a.tap});
        y[ft]=zadd(y[ft],(Z){bs-gc,-(bc+gs)});
        y[tf]=zadd(y[tf],(Z){-(gc+bs),gs-bc});
        y[tt]=zadd(y[tt],(Z){g,bt});
    }
}

/* Partial-pivot Gaussian elimination of [A | B], shared by NR and PTDF. */
static void solve(const double *a, const double *b, int n, int m, double *x) {
    int w=n+m;
    double *u=malloc((size_t)n*(size_t)w*sizeof(*u));
    if (!u) abort();
    for (int i=0;i<n;++i) for (int j=0;j<w;++j)
        u[i*w+j]=j<n?a[i*n+j]:b?b[i*m+j-n]:(double)(j-n==i);
    for (int k=0;k<n;++k) {
        int p=k;
        double scale=0.;
        for (int i=0;i<n;++i) scale=fmax(scale,fabs(a[i*n+k]));
        for (int i=k+1;i<n;++i) if (fabs(u[i*w+k])>fabs(u[p*w+k])) p=i;
        double den=u[p*w+k];
        if (!isfinite(den) || fabs(den)<=1e-15*scale) abort();
        if (p!=k) for (int j=k;j<w;++j) {
            double t=u[k*w+j]; u[k*w+j]=u[p*w+j]; u[p*w+j]=t;
        }
        for (int i=k+1;i<n;++i) {
            double s=u[i*w+k]/den;
            if (s!=0.) for (int j=k+1;j<w;++j) u[i*w+j]-=s*u[k*w+j];
        }
    }
    for (int i=n-1;i>=0;--i) for (int j=0;j<m;++j) {
        double s=u[i*w+n+j];
        for (int k=i+1;k<n;++k) s-=u[i*w+k]*x[k*m+j];
        x[i*m+j]=s/u[i*w+i];
    }
    free(u);
}

static void powers(const Z *y, const double *v, Z *z, double *s) {
    for (int i=0;i<N;++i) z[i]=(Z){v[N+i]*cos(v[i]),v[N+i]*sin(v[i])};
    for (int i=0;i<N;++i) {
        Z c={0.,0.};
        for (int j=0;j<N;++j) if (y[i*N+j].x!=0. || y[i*N+j].y!=0.) c=zadd(c,zmul(y[i*N+j],z[j]));
        s[i]=z[i].x*c.x+z[i].y*c.y;
        s[N+i]=z[i].y*c.x-z[i].x*c.y;
    }
}
static double mismatch(const double *target, const double *s, const int *idx, int d, double *err) {
    double m=0.;
    for (int i=0;i<d;++i) {
        err[i]=target[idx[i]]-s[idx[i]];
        if (!isfinite(err[i])) abort();
        m=fmax(m,fabs(err[i]));
    }
    return m;
}
static double jac_lane(Z adm, const Z *z, const double *v, const double *s, int i, int j, int qr, int qc) {
    double g=adm.x, b=adm.y, m=v[N+i];
    if (i==j) {
        if (qr&&qc) return s[N+i]/m-b*m;
        if (qr) return s[i]-g*(m*m);
        if (qc) return s[i]/m+g*m;
        return -s[N+i]-b*(m*m);
    }
    if (g==0. && b==0.) return 0.;
    double a=z[i].x*z[j].x+z[i].y*z[j].y, w=z[i].y*z[j].x-z[i].x*z[j].y;
    double p=a*g+w*b, q=w*g-a*b;
    if (qr&&qc) return q/v[N+j];
    if (qr) return -p;
    if (qc) return p/v[N+j];
    return q;
}
static uint32_t nr_case(uint32_t h, int scenario) {
    Branch b[M]; Z y[N*N]={{0.,0.}}, z[N];
    double v[2*N]={0}, target[2*N]={0}, s[2*N], err[MAXD], a[MAXD*MAXD], delta[MAXD], next[2*N];
    int idx[MAXD], d=NR, m=fixture(b,N+scenario);
    ybus(b,m,0,y);
    for (int i=0;i<N;++i) {
        double p=.006*(1+(i*7+scenario*3)%13);
        v[N+i]=i==0?1.03:i%13==0?1.01:1.;
        target[i]=i==0?0.:i%13==0?.08:-p;
        target[N+i]=i%13==0?0.:-.35*p;
        if (i>0) idx[i-1]=i;
        if (i%13!=0) idx[d++]=N+i;
    }
    for (int step=0;step<=24;++step) {
        powers(y,v,z,s);
        double old=mismatch(target,s,idx,d,err);
        if (old<=7e-13) return hashv(hashv(h,v,2*N),s,2*N);
        for (int r=0;r<d;++r) for (int q=0;q<d;++q) {
            int i=idx[r]%N,j=idx[q]%N;
            a[r*d+q]=jac_lane(y[i*N+j],z,v,s,i,j,r>=NR,q>=NR);
        }
        solve(a,err,d,1,delta);
        double step_size=1.; int accepted=0;
        for (int t=0;t<14;++t,step_size*=.5) {
            for (int j=0;j<2*N;++j) next[j]=v[j];
            for (int j=0;j<d;++j) next[idx[j]]+=step_size*delta[j];
            int physical=1;
            for (int j=N;j<2*N;++j) if (!(next[j]>1e-8)) physical=0;
            if (!physical) continue;
            powers(y,next,z,s);
            if (mismatch(target,s,idx,d,err)<old) {
                for (int j=0;j<2*N;++j) v[j]=next[j];
                accepted=1; break;
            }
        }
        if (!accepted) abort();
    }
    abort();
}
static uint32_t ac_run(void) {
    uint32_t h=SEED;
    for (int i=0;i<20;++i) h=nr_case(h,i);
    return h;
}

static int root(const int *p, int i) { while (p[i]!=i) i=p[i]; return i; }
static int connected(const Branch *b,int skip) {
    int p[N], left=N;
    for (int i=0;i<N;++i) p[i]=i;
    for (int i=0;i<M&&left>1;++i) if (i!=skip) {
        int a=root(p,b[i].f), t=root(p,b[i].t);
        if (a!=t) { if (a<t) p[t]=a; else p[a]=t; --left; }
    }
    return left==1;
}
static double sens(const double *inv,int i,int j) { return i&&j ? inv[(i-1)*NR+j-1] : 0.; }
static void stamp(double *a,int i,int j,double x) { if (i&&j) a[(i-1)*NR+j-1]+=x; }
static uint32_t dc_run(void) {
    Branch b[M]; fixture(b,-1);
    double a[NR*NR]={0}, inv[NR*NR], k[M], h[M*N], l[M*M]={0};
    int bridge[M];
    for (int i=0;i<M;++i) {
        int f=b[i].f,t=b[i].t; k[i]=(1./b[i].x)/b[i].tap;
        stamp(a,f,f,k[i]); stamp(a,t,t,k[i]); stamp(a,f,t,-k[i]); stamp(a,t,f,-k[i]);
    }
    solve(a,NULL,NR,NR,inv);
    for (int i=0;i<M;++i) for (int j=0;j<N;++j) h[i*N+j]=k[i]*(sens(inv,b[i].f,j)-sens(inv,b[i].t,j));
    for (int j=0;j<M;++j) {
        int f=b[j].f,t=b[j].t;
        bridge[j]=!connected(b,j);
        if (bridge[j]) continue;
        double d=1.-(h[j*N+f]-h[j*N+t]);
        if (fabs(d)<=1e-14) abort();
        for (int i=0;i<M;++i) l[i*M+j]=i==j?-1.:(h[i*N+f]-h[i*N+t])/d;
    }
    uint32_t out=hashv(hashv(SEED,h,M*N),l,M*M);
    for (int j=0;j<M;++j) out=mix(out,(uint32_t)bridge[j]);
    return out;
}

/* Complex Gauss-Jordan with the same pivot norm and row update as the Alien solver. */
static void inverse_z(const Z *a,double scale,Z *out) {
    enum { W=2*N };
    Z u[N*W];
    for (int i=0;i<N;++i) for(int j=0;j<W;++j)
        u[i*W+j]=j<N?zscale(a[i*N+j],scale):(Z){(double)(i==j-N),0.};
    for (int k=0;k<N;++k) {
        int p=k; double mx=0.;
        for (int i=0;i<N;++i) mx=fmax(mx,zabs(zscale(a[i*N+k],scale)));
        for (int i=k+1;i<N;++i) if (zabs(u[i*W+k])>zabs(u[p*W+k])) p=i;
        Z den=u[p*W+k]; double s=zabs(den);
        if (!(s>1e-15*mx) || !isfinite(s)) abort();
        if (p!=k) for (int j=k;j<W;++j) { Z tmp=u[k*W+j];u[k*W+j]=u[p*W+j];u[p*W+j]=tmp; }
        for (int j=k+1;j<W;++j) u[k*W+j]=zdiv(u[k*W+j],den);
        for (int i=0;i<N;++i) if (i!=k) {
            Z z=u[i*W+k];
            if (z.x!=0. || z.y!=0.) for (int j=k+1;j<W;++j) u[i*W+j]=zsub(u[i*W+j],zmul(z,u[k*W+j]));
        }
    }
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) out[i*N+j]=u[i*W+N+j];
}
static void phase(Z a,Z b,Z c,Z *out) {
    Z bc=zadd(b,c), d=zsub(b,c), h=zsub(a,zscale(bc,.5));
    double s=-.86602540378443864676;
    Z j={-s*d.y,s*d.x};
    out[0]=zadd(a,bc); out[1]=zadd(h,j); out[2]=zsub(h,j);
}
static uint32_t fault(uint32_t h,const Z *z0,const Z *z1,const Z *z2,const Z *p,int k,int slg) {
    int j=k*N+k;
    Z zf={.015,.02}, zero={0.,0.}, v[3*N], current[3];
    Z i1=zdiv(p[k],slg?zadd(zadd(z0[j],z1[j]),zadd(z2[j],zscale(zf,3.))):zadd(z1[j],zf));
    Z i0=slg?i1:zero, i2=i0;
    phase(i0,i1,i2,current);
    for (int i=0;i<N;++i) {
        int q=i*N+k;
        phase(zmul(z0[q],zscale(i0,-1.)),zsub(p[i],zmul(z1[q],i1)),zmul(z2[q],zscale(i2,-1.)),v+i*3);
    }
    return hashz(hashz(h,current,3),v,3*N);
}
static uint32_t sc_run(void) {
    Branch b[M]; fixture(b,-1);
    Z y[N*N]={{0.,0.}}, z0[N*N], z1[N*N], z2[N*N], p[N];
    ybus(b,M,1,y);
    inverse_z(y,.68,z0); inverse_z(y,1.,z1); inverse_z(y,.88,z2);
    for (int i=0;i<N;++i) p[i]=(Z){1.+.0005*(i%9),.003*(i%5)-.005};
    uint32_t h=hashz(hashz(hashz(SEED,z0,N*N),z1,N*N),z2,N*N);
    for (int k=0;k<N;++k) { h=fault(h,z0,z1,z2,p,k,1); h=fault(h,z0,z1,z2,p,k,0); }
    return h;
}

int main(void) {
    volatile uint32_t warm=ac_run()^dc_run()^sc_run(); (void)warm;
    uint64_t t0=now(); uint32_t a=ac_run(); uint64_t t1=now();
    uint32_t b=dc_run(); uint64_t t2=now(); uint32_t c=sc_run(); uint64_t t3=now();
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n",
        t1-t0,t2-t1,t3-t2,a,b,c);
    return 0;
}
