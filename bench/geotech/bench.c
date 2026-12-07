/* Independent binary64 reference for the geotech benchmark, C11. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define SLICES 30
#define CELLS 128

typedef struct { double s,c,w,u,cl,t,d; } Slice;
typedef struct { double f,m; } Pair;
static volatile uint32_t keep;

static double sq(double x) { return x*x; }
static double ground(double x) { return x<=0 ? 10 : x>=20 ? 0 : 10-0.5*x; }
static double bed(double x,double x0,double y0,double cx,double r,double u0,double c0) {
    double d=x-x0,u=(d-cx)/r;
    return y0+d*((u0+u)/(c0+sqrt((1-u)*(1+u))));
}
static int build(Slice a[SLICES],double x0,double x1,double sag) {
    double y0=ground(x0),dx=x1-x0,dy=ground(x1)-y0;
    double len=dx*sqrt(1+sq(dy/dx)),t=sag/len,h=0.125/t-0.5*t,rr=h+t,r=len*rr;
    double ux=dx/len,uy=dy/len,c0=(h*ux+0.5*uy)/rr,c1=(h*ux-0.5*uy)/rr;
    double cx=0.5*dx-h*dy,u0=-cx/r,w=dx/SLICES,phi=tan(0.4487989505128276);
    if (!(c0>1e-8 && c1>1e-8 && fabs(u0)<1 && ground(0)>bed(0,x0,y0,cx,r,u0,c0)
          && ground(20)>bed(20,x0,y0,cx,r,u0,c0))) return 0;
    for (int i=0;i<SLICES;i++) {
        double x=x0+w*(i+0.5),u=((x-x0)-cx)/r,c=sqrt((1-u)*(1+u));
        double ht=ground(x)-bed(x,x0,y0,cx,r,u0,c0),weight=(20*ht)*w;
        if (!(c>0 && weight>0)) return 0;
        a[i]=(Slice){-u,c,weight,0.15*(weight/c),10*(w/c),phi,c-(0.5*ht)/r};
    }
    return 1;
}
static Pair scalar(const Slice a[SLICES],double f) {
    Pair q={0,0};
    for (int i=0;i<SLICES;i++) {
        Slice x=a[i]; double b=f*x.c+x.t*x.s;
        if (!(b>f*1e-14)) return (Pair){NAN,NAN};
        double net=x.w-x.u*x.c;
        int active=f*net-x.cl*x.s>0;
        double z=active?(x.cl*x.c+net*x.t)/b:x.cl/f;
        q.f+=z; q.m+=z*(active?x.c/b:1/f);
    }
    return q;
}
static double bishop(const Slice a[SLICES],double kh,double *w) {
    double d=0,ord=0,pole=0; *w=0;
    for (int i=0;i<SLICES;i++) {
        Slice x=a[i]; double h=kh*x.w;
        *w+=x.w; d+=x.w*x.s+h*x.d; ord+=x.cl+x.t*fmax(0,(x.w*x.c-h*x.s)-x.u);
        pole=fmax(pole,(-x.t*x.s)/(x.c-1e-13));
    }
    if (!(d>0)) return 0;
    double seed=ord/d,lo=fmax(1e-65,pole),hi=fmax(1,fmax(2*lo,seed));
    if (!(scalar(a,lo).f>d)) return 0;
    for (int i=0; scalar(a,hi).f>d && i<64; i++) hi*=2;
    double x=(seed>lo && seed<hi)?seed:lo+0.5*(hi-lo);
    for (int i=0;i<=72;i++) {
        Pair q=scalar(a,x); double f=d-q.f;
        if (fabs(f)<=d*2e-15) return x;
        if (f<0) lo=x; else hi=x;
        double y=x-f/q.m;
        if (!(q.m>0 && y>lo && y<hi)) y=lo+0.5*(hi-lo);
        if (y==x) break;
        x=y;
    }
    return 0;
}
static Pair sweep(const Slice a[SLICES],double kh,double f,double l,double w) {
    if (!(f>0 && isfinite(f) && fabs(l)<=4)) return (Pair){NAN,NAN};
    double e=0,m=0;
    for (int i=0;i<SLICES;i++) {
        Slice x=a[i]; double hf=kh*x.w;
        double contact=(x.w+l*hf)-(x.u*(x.c-l*x.s)+(x.cl/f)*(x.s+l*x.c));
        double tp=contact>0?x.t/f:0,k=(contact>0?x.cl-x.u*x.t:x.cl)/f;
        double aa=x.s-tp*x.c,b=x.c+tp*x.s,den=b-aa*l;
        if (!(den>1e-14 && b>1e-14)) return (Pair){NAN,NAN};
        double en=((e*den+(b*hf+aa*x.w))-k)/den;
        double n=((x.w-k*x.s)-e*l+en*l)/b;
        m+=(k+tp*n)-(x.w*x.s+hf*x.d); e=en;
    }
    return (Pair){e/w,m/w};
}
static double norm(Pair p) { return isnan(p.f) ? INFINITY : fmax(fabs(p.f),fabs(p.m)); }
static double mp(const Slice a[SLICES],double kh,double f,double w) {
    double l=0; Pair r=sweep(a,kh,f,l,w);
    for (int i=0;i<=36;i++) {
        double err=norm(r);
        if (err<=2e-14) return f;
        double hf=1e-5*f,hl=l>=0?-1e-5:1e-5;
        Pair s=sweep(a,kh,f+hf,l,w),t=sweep(a,kh,f,l+hl,w);
        double a0=(s.f-r.f)/hf,b=(t.f-r.f)/hl,c=(s.m-r.m)/hf,d=(t.m-r.m)/hl;
        double det=a0*d-b*c,df=(b*r.m-d*r.f)/det,dl=(c*r.f-a0*r.m)/det;
        int moved=0;
        for (double step=1;step>=0x1p-14;step*=0.5) {
            double x=f+step*df,y=l+step*dl; Pair q=sweep(a,kh,x,y,w);
            if (norm(q)<err) {f=x; l=y; r=q; moved=1; break;}
        }
        if (!moved) break;
    }
    return 0;
}
static uint32_t hash(uint32_t h,double x,double scale) { return h*257u+(uint32_t)(x*scale+0.5); }
static uint32_t slope(void) {
    double best[2]={INFINITY,INFINITY};
    for (int method=0;method<2;method++) for (int i=0;i<500;i++) {
        double s=(i%10)/9.0,t=((i/10)%10)/9.0,u=(i/100)/4.0;
        Slice a[SLICES]; double w;
        if (!build(a,(1-s)*-6+s*-2,(1-t)*22+t*26,(1-u)*4+u*6)) continue;
        double f=bishop(a,0.025,&w);
        if (method && f>0) f=mp(a,0.025,f,w);
        if (f>0 && f<best[method]) best[method]=f;
    }
    if (!isfinite(best[0]) || !isfinite(best[1])) abort();
    return hash(hash(0,best[0],1e8),best[1],1e8);
}
static double corner(double a,double b,double z) {
    if (a==0 || b==0) return 0;
    double hi=fmax(a,b),lo=fmin(a,b),s=fmax(hi,z),x=hi/s,y=lo/s,w=z/s;
    double r=sqrt(sq(x)+(sq(y)+sq(w))),d=x/r,e=y/r;
    double sl=fmax(lo,z),pl=lo/sl,ql=z/sl,sh=fmax(hi,z),ph=hi/sh,qh=z/sh;
    double t1=d*((pl*ql)/(sq(pl)+sq(ql))),t2=e*((ph*qh)/(sq(ph)+sq(qh)));
    return 0.15915494309189535*(atan2(d*pl,ql)+(t1+t2));
}
static double orient(double x,double y) { double k=corner(fabs(x),fabs(y),2.5); return (x<0)==(y<0)?k:-k; }
static uint32_t stress(void) {
    uint32_t h=0;
    for (int i=0;i<4096;i++) {
        double x=-2+(i%64)*0.15625,y=-2+(i/64)*0.15625,sum=0;
        for (int j=0;j<16;j++) {
            double a=1.75*(j%4)-x,b=1.5*(j/4)-y,c=a+1.25,d=b+0.875;
            sum+=(40+j)*((orient(c,d)-orient(c,b))-(orient(a,d)-orient(a,b)));
        }
        h=hash(h,sum,1e5);
    }
    return h;
}
static double load(int i) { return 1+0.001*(i<=250?i:500-i); }
static double harmonic(double a,double b) { double l=fmin(a,b),h=fmax(a,b); return l/(0.5+0.5*(l/h)); }
static uint32_t column(void) {
    double q[CELLS]={0},g[CELLS+1],p[CELLS],k[CELLS],m[CELLS],z[CELLS],w[CELLS];
    double a=-1,dt=0.000125,dz=0.0078125,fac=0.5*((dt/dz)/dz);
    for (int i=0;i<CELLS;i++) {p[i]=i<48?1:i<96?1.5:0.75; k[i]=i<48?0.5:i<96?0.875:0.25;}
    g[0]=fac*(2*k[0]); g[CELLS]=0;
    for (int i=1;i<CELLS;i++) g[i]=fac*harmonic(k[i-1],k[i]);
    for (int t=1;t<=500;t++) {
        double src=(load(t-1)+a)-(load(t)-a),margin=1,last=0;
        for (int i=0;i<CELLS;i++) {
            double l=g[i]/p[i],r=g[i+1]/p[i],base=1+l*margin,den=base+r;
            last=((src+2*q[i])+l*last)/den;
            margin=base/den; z[i]=last; m[i]=r/den;
        }
        last=0;
        for (int i=CELLS-1;i>=0;i--) {last=z[i]+m[i]*last; w[i]=last;}
        double accum=0,correction=0,flux=-g[0]*w[0];
        for (int i=0;i<CELLS;i++) {
            double y=p[i]*(w[i]-(src+2*q[i]))-correction,s=accum+y;
            correction=(s-accum)-y; accum=s; q[i]=w[i]-q[i];
        }
        if (fabs(accum-flux)>1e-9*fmax(1,fmax(fabs(accum),fabs(flux)))) abort();
        a=-a;
    }
    uint32_t h=0;
    for (int i=0;i<CELLS;i++) h=hash(h,(load(500)+a)+q[i],1e8);
    return h;
}
static uint64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) abort();
    return (uint64_t)t.tv_sec*UINT64_C(1000000000)+(uint64_t)t.tv_nsec;
}
int main(int argc,char **argv) {
    if (argc!=2) return 2;
    uint32_t (*fn)(void); unsigned count,loops;
    if (strcmp(argv[1],"slope")==0) { fn=slope; count=15000; loops=10; }
    else if (strcmp(argv[1],"stress")==0) { fn=stress; count=65536; loops=10; }
    else if (strcmp(argv[1],"column")==0) { fn=column; count=64000; loops=20; }
    else return 2;
    const uint32_t h=fn(); keep=h;
    const uint64_t start=ns();
    for (unsigned i=0;i<loops;i++) { uint32_t x=fn(); if (x!=h) abort(); keep=x; }
    uint64_t elapsed=ns()-start;
    printf("CHECK %" PRIu32 " %u %" PRIu64 "\n",h,count,elapsed/loops);
    return 0;
}
