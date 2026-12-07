#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Binary64 scalar reference for the particular material fixtures in this benchmark. */
typedef struct { double x, y, z, s; } State;
typedef struct { double a, b; } Pair;

static double langevin(double z) {
    if (z < 0.6) {
        double q = z*z;
        double u = -2.3411706819824882e-12 + q*2.3721017400233653e-13;
        double v = -2.2805151204592183e-10 + q*(2.3106432599002624e-11 + q*u);
        double a = -2.2214608789979678e-8 + q*(2.2507846516808994e-9 + q*v);
        double b = -0.0000021644042808063972 + q*(0.00000021925947851873778 + q*a);
        double c = -0.00021164021164021165 + q*(0.000021377799155576934 + q*b);
        double d = -0.022222222222222223 + q*(0.0021164021164021165 + q*c);
        return z*(0.33333333333333333 + q*d);
    }
    if (z < 2.0) {
        double q = z*z, den = 25.0;
        for (int i=0; i<11; ++i) den = (23-2*i) + q/den;
        return z/den;
    }
    if (z >= 22.0) return 1.0 - 1.0/z;
    double x = -2.0*z, e = exp(x);
    return (1.0 - 1.0/z) + 2.0*e/(-expm1(x));
}

static double inverse(double r) {
    double gap = 1.0-r, lo = 3.0*r;
    if (r < 1e-8) return lo;
    if (r >= 0.9545454545454546) return 1.0/gap;
    double hi = lo/gap, z = r*(3.0-r*r)/(gap*(1.0+r));
    for (int i = 0; i <= 80; ++i) {
        double err = langevin(z)-r;
        if (err == 0.0 || i == 80) return z;
        if (err < 0.0) lo = z; else hi = z;
        double q=z*z, d;
        if (z < 0.6) d = 0.33333333333333333 + q*(-0.06666666666666667 + q*0.010582010582010582);
        else { double e=exp(-2.0*z), v=1.0-e; d=1.0/q-4.0*e/(v*v); }
        double p=z-err/d;
        double n=p>lo && p<hi ? p : lo+0.5*(hi-lo);
        if (p==z || n==lo || n==hi) return z;
        z=n;
    }
    abort();
}

static Pair saos(double w, int tube) {
    double g=0.0, l=0.0;
    for (int p=128; p>0; --p) {
        double j=tube ? 2*p-1 : p;
        double q=j*j, tau=tube ? 1.4/q : 1.1/(9.869604401089358*q);
        double weight=tube ? (0.8105694691387022*2.3)/q : 1.5;
        double x=w*tau, z=x<=1.0 ? x : 1.0/x, den=1.0+z*z;
        g+=weight*((x<=1.0 ? z*z : 1.0)/den);
        l+=weight*(z/den);
    }
    return (Pair){g,l};
}

static double chains(int count) {
    double sum=0.0;
    for (int i=0; i<count; ++i) {
        double w=0.05+0.00390625*((i*37)&1023), r=0.01+0.000953125*((i*11)&1023);
        Pair a=saos(w,0), b=saos(w,1);
        sum+=((inverse(r)+a.a)+3.0*a.b)+(5.0*b.a+7.0*b.b);
    }
    return sum;
}

/* Carreau-Yasuda with a=2 and n=1/2. The stress derivative is analytical. */
static Pair law(double q) {
    double y=0.9*q, d=1.0+y*y, e=(8.0-0.7)/sqrt(sqrt(d));
    return (Pair){q*(0.7+e), 0.7+e*(0.5+0.5/d)};
}

static double gamma_wall(double target) {
    double q=target/8.0, lo=0.0, hi=0.0;
    for (int i=0; i<96; ++i) {
        Pair v=law(q);
        double e=v.a-target;
        if (fabs(e)<=2e-15*target) return q;
        if (e<0.0) lo=q; else hi=q;
        double p=q-e/v.b;
        q=p>lo && (hi==0.0 || p<hi) ? p : (hi==0.0 ? lo*4.0 : lo+0.5*(hi-lo));
    }
    abort();
}

static double integrand(double s, double w, double tau) {
    Pair v=law(s*w);
    double u=v.a/tau;
    return (s*(u*u))*(v.b*(w/tau));
}

static double node(double w, double tau, double mid, double half, double x, double weight) {
    double d=half*x;
    return weight*(integrand(mid-d,w,tau)+integrand(mid+d,w,tau));
}

static double gauss(double w, double tau, double a, double b) {
    double h=0.5*(b-a), m=a+h;
    double p=node(w,tau,m,h,0.1834346424956498,0.3626837833783620);
    double q=node(w,tau,m,h,0.5255324099163290,0.3137066458778873);
    double s=node(w,tau,m,h,0.7966664774136267,0.2223810344533745);
    double u=node(w,tau,m,h,0.9602898564975363,0.1012285362903763);
    return h*((p+q)+(s+u));
}

static double quad(double w, double tau, double a, double b, double old, double tol, int depth) {
    double mid=0.5*(a+b), u=gauss(w,tau,a,mid), v=gauss(w,tau,mid,b), sum=u+v;
    if (fabs(sum-old)<=tol) return sum;
    if (depth==0) abort();
    return quad(w,tau,a,mid,u,0.5*tol,depth-1)+quad(w,tau,mid,b,v,0.5*tol,depth-1);
}

/* Resolve the smooth-law knee on geometric panels only when it is narrow. */
static double cy_integral(double w, double tw) {
    double knee=(1.0/0.9)/w, rel=1.5e-14, g=gauss(w,tw,0.0,1.0);
    if (!(knee>0.0 && knee<0.015625)) return quad(w,tw,0.0,1.0,g,rel*g,16);
    double a=0.0, sum=0.0, floor=(rel*0.0009765625)*g;
    for (int j=0; j<384; ++j) {
        if (a>=1.0) return sum;
        double next=a<knee ? knee : 8.0*a, b=next<1.0 ? next : 1.0;
        double q=gauss(w,tw,a,b), tol=rel*q;
        sum+=quad(w,tw,a,b,q,tol>floor ? tol : floor,16);
        a=b;
    }
    abort();
}

static Pair flux(double tw, int hb) {
    if (hb) {
        if (tw<=0.7) return (Pair){0.0,0.0};
        double x=(tw-0.7)/1.1, w=x*x, a=0.7/tw, d=(tw-0.7)/tw;
        double v=d*((a*a/3.0+(2.0*a)*(d/4.0))+d*d/5.0);
        return (Pair){w,w*v};
    }
    double w=gamma_wall(tw);
    return (Pair){w,w*cy_integral(w,tw)};
}

static double pressure(double goal, int hb) {
    double y=hb ? 0.7 : 0.0, w=goal*4.0, x=hb ? 1.1*sqrt(w) : 8.0*w;
    double lo=0.0, hi=0.0;
    if (hb) {
        /* Exact successor of 0.7 in binary64, the fixed yield stress of this fixture. */
        double first=0.7000000000000001;
        if (flux(first,hb).b>=goal) return first;
        lo=first-y;
        if (x<lo) x=lo;
    }
    if (!hb && (!isfinite(x) || x<=0.0)) {
        double alt=(0.7*goal)*4.0;
        x=isfinite(alt) && alt>0.0 ? alt : 1.1235582092889473e307;
    }
    for (int i=0; i<96; ++i) {
        double tw=x+y;
        Pair v=flux(tw,hb);
        double e=v.b-goal;
        if (fabs(e)<=4e-15*goal) return tw;
        if (e<0.0) lo=x; else hi=x;
        double den=v.a-3.0*v.b;
        double p=x-tw*(e/den);
        double u=p>lo && (hi==0.0 || p<hi) ? p : (hi==0.0 ? x*4.0 : lo+0.5*(hi-lo));
        if (u==lo || u==hi || u+y==tw) { if (den>0.0 && fabs(e)<=2e-15*den) return tw; abort(); }
        x=u;
    }
    abort();
}

static double flows(int count) {
    double sum=0.0;
    for (int i=0; i<count; ++i) {
        int hb=i&1;
        double r=0.33+0.001953125*(i&31), dp=10.0+0.0625*((i*13)&1023);
        double rad=0.5*r, geom=3.141592653589793*((r*r)*r);
        double q=geom*flux(rad*dp,hb).b;
        sum+=pressure(q/geom,hb)/rad+9.0*q;
    }
    return sum;
}

static double extra(State v) {
    double t=(v.x+v.y)+v.z;
    return t/(45.0-t);
}

static bool admissible(State v, int fene) {
    double ax=1.0+v.x, ay=1.0+v.y, az=1.0+v.z;
    return isfinite(ax) && isfinite(ay) && isfinite(az) && ax>0.0 && ay>0.0 && az>0.0
        && v.s*(v.s/ax)<ay && (!fene || ((v.x+v.y)+v.z<45.0 && (ax+ay)+az<48.0));
}

static State rhs(State v, double w, int fene, bool ext) {
    double ax=1.0+v.x, ay=1.0+v.y, az=1.0+v.z;
    double dx=ext ? (2.0*w)*ax : (2.0*w)*v.s;
    double dy=ext ? -w*ay : 0.0, dz=ext ? -w*az : 0.0, ds=ext ? (0.5*w)*v.s : w*ay;
    if (fene) {
        double f=extra(v);
        return (State){dx-v.x-f*ax,dy-v.y-f*ay,dz-v.z-f*az,ds-v.s-f*v.s};
    }
    double a=0.275, ss=v.s*v.s;
    return (State){dx-v.x-a*(ss+v.x*v.x),dy-v.y-a*(ss+v.y*v.y),dz-v.z-a*(v.z*v.z),ds-v.s-a*(v.s*(v.x+v.y))};
}

static State axpy(State v, double s, State a) {
    return (State){v.x+s*a.x,v.y+s*a.y,v.z+s*a.z,v.s+s*a.s};
}

static State rk4(State v, double w, int fene, bool ext, double h) {
    if (!admissible(v,fene)) abort();
    State a=rhs(v,w,fene,ext), p=axpy(v,0.5*h,a);
    if (!admissible(p,fene)) abort();
    State b=rhs(p,w,fene,ext), q=axpy(v,0.5*h,b);
    if (!admissible(q,fene)) abort();
    State c=rhs(q,w,fene,ext), z=axpy(v,h,c);
    if (!admissible(z,fene)) abort();
    State k=rhs(z,w,fene,ext), sum=axpy(axpy(a,1.0,k),2.0,axpy(b,1.0,c));
    State result=axpy(v,h/6.0,sum);
    if (!admissible(result,fene)) abort();
    return result;
}

static double startups(int count) {
    double sum=0.0;
    for (int i=0; i<count; ++i) {
        int fene=i&1;
        bool ext=(i&2)!=0;
        double w=0.2+0.00390625*((i*7)&255), t=0.9+0.00390625*((i*23)&127);
        double h=t/200.0;
        State v={0.0,0.0,0.0,0.0};
        for (int j=0; j<200; ++j) v=rk4(v,w,fene,ext,h);
        double g=1.4*(1.0+(fene ? extra(v) : 0.0));
        double eta=ext ? 0.0 : 0.2+g*(v.s/w), ee=ext ? 3.0*0.2+g*((v.x-v.y)/w) : 0.0;
        double shear=ext ? 0.0 : 0.2*w+g*v.s, n1=ext ? w*ee : g*(v.x-v.y), n2=g*(v.y-v.z);
        sum+=(shear+3.0*n1)+(5.0*n2+(7.0*eta+11.0*ee));
    }
    return sum;
}

static uint64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)!=0) abort();
    return (uint64_t)t.tv_sec*UINT64_C(1000000000)+(uint64_t)t.tv_nsec;
}

static int64_t quantize(double v) {
    return (int64_t)(0.5+10000.0*v);
}

int main(void) {
    if (!(chains(640)>0.0 && flows(640)>0.0 && startups(640)>0.0)) abort();
    uint64_t t=ns();
    int64_t a=quantize(chains(50000));
    uint64_t t1=ns();
    int64_t b=quantize(flows(10000));
    uint64_t t2=ns();
    int64_t c=quantize(startups(500));
    uint64_t t3=ns();
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",t1-t,t2-t1,t3-t2,a,b,c);
    return 0;
}
