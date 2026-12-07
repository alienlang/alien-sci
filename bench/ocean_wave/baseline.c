/* Matched binary64 benchmark kernels. See README.md for workload and checksum conventions. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static const double tau = 6.283185307179586;
static const double cuts[] = {0,.25,.5,.75,.875,1,1.125,1.25,1.5,1.75,2,2.4,2.8,3.2};
static const double depths[] = {.25,2,12,80,1600,100000};
typedef struct { double k, c, cg, q, om; } Wave;
typedef struct { double x[16], w[16]; } Rule;

static Rule gauss(int n) {
    Rule r = {0};
    for (int j = 0; j < n/2; ++j) {
        double x = cos(.5*tau*(j+.75)/(n+.5)), d = 0;
        for (int i = 0; i < 8; ++i) {
            double a = 1, b = x;
            for (int k = 2; k <= n; ++k) {
                double c = ((2*k-1)*x*b-(k-1)*a)/k; a = b; b = c;
            }
            d = n*(a-x*b)/(1-x*x); x -= b/d;
        }
        r.x[n/2-j-1] = x; r.w[n/2-j-1] = 2/((1-x*x)*d*d);
    }
    return r;
}

static double solve(double b) {
    if (b >= 20) return b;
    double s = sqrt(b), q = fmax(s,b), l = q, h = s+b;
    for (int i = 0; i < 60; ++i) {
        double u = -expm1(-2*q), t = u/(2-u), f = q*t-b;
        if (fabs(f) <= 5e-16*b) break;
        if (f < 0) l = q; else h = q;
        double x = q-f/(t+q*((1-t)*(1+t)));
        q = x > l && x < h ? x : .5*(l+h);
    }
    return q;
}

static Wave wave(double period, double d) {
    double om = tau/period, q = solve(om*((om/9.81)*d)), k = q/d, c = om/k;
    double x = 2*q, g = q > 24 ? 0 : (2*x)*exp(-x)/(-expm1(-2*x));
    return (Wave){k,c,c*(.5*(1+g)),q,om};
}

static uint64_t mix(uint64_t h, double v) {
    return (h*UINT64_C(65599)+(uint64_t)(10000*(v+100)+.5)) % UINT64_C(1000000007);
}

static uint64_t rays(void) {
    uint64_t h = 0;
    for (int i = 0; i < 50000; ++i) {
        double t = 4+.009*(i%947), d = depths[i%6]*(1+.00025*(i%277)), a = -.55+.002*(i%550);
        Wave x = wave(t,200+i%67), y = wave(t,d);
        double s = (sin(a)/x.c)*y.c, ct = sqrt((1-s)*(1+s));
        double height = 2.4*(sqrt(x.cg/y.cg)*sqrt(cos(a)/ct));
        h = mix(mix(mix(mix(h,y.k),y.cg),height),atan2(s,ct));
    }
    return h;
}

static double shape(double u, double lg) {
    if (u > 3.2) return 0;
    double w = u*u, en = 1;
    if (lg != 0 && u > .25) {
        double x = (1-u)/(u*(u > 1 ? .07 : .09)); en = exp(lg*exp(-.5*(x*x)));
    }
    return exp(-1.25*(w*w))*en;
}
static double norm_node(double u,double lg) { return (u*(u*u))*shape(u,lg); }

static double area(const Rule *gl, double lg) {
    if (lg == 0) return .2;
    double sum = 0;
    for (size_t k = 1; k < sizeof(cuts)/sizeof(cuts[0]); ++k) {
        double a = cuts[k-1], half = .5*(cuts[k]-a), mid = a+half, local = 0;
        for (int j = 0; j < 8; ++j) {
            double x = half*gl->x[j]; local += gl->w[j]*(norm_node(mid-x,lg)+norm_node(mid+x,lg));
        }
        sum += half*local;
    }
    return sum;
}

static void mom_node(double out[4],double l,double lg) {
    double u = exp(l), u2 = u*u, z = shape(u,lg), z2 = z*u2;
    out[0]=z2*u2; out[1]=z2*u; out[2]=z2; out[3]=z;
}

static uint64_t moments(const Rule *gl, double wp, double lg, double scale, uint64_t h) {
    const double edge[] = {log(wp)-log(7), -1.3862943611198906, 0, log(wp)-log(.35)};
    double m[4] = {0};
    for (int p = 0; p < 3; ++p) {
        double a = edge[p], step = (edge[p+1]-a)/8, half = .5*step;
        for (int i = 0; i < 8; ++i) {
            double mid = a+(i+.5)*step, sum[4] = {0};
            for (int j = 0; j < 8; ++j) {
                double x = half*gl->x[j], v[4], w[4];
                mom_node(v,mid-x,lg); mom_node(w,mid+x,lg);
                for (int k = 0; k < 4; ++k) sum[k] += gl->w[j]*(v[k]+w[k]);
            }
            for (int k = 0; k < 4; ++k) m[k] += half*sum[k];
        }
    }
    const int exponents[4] = {0,1,2,4};
    for (int k = 0; k < 4; ++k) {
        double x = scale*m[k]; for (int j = 0; j < exponents[k]; ++j) x *= wp;
        h = mix(h,x);
    }
    return h;
}

static uint64_t seas(const Rule *gl) {
    uint64_t h = 0;
    for (int i = 0; i < 200; ++i) {
        double hs = 1.5+.013*i, wp = .75+.0025*(i%71), lg = log(1+.025*(i%101));
        double a0 = .25*hs, scale = (a0*a0)/area(gl,lg), step = (7-.35)/256;
        double a[256], om[256], k[256], phi[256]; uint32_t rng = 77u+(uint32_t)i;
        h = moments(gl,wp,lg,scale,h);
        for (int j = 0; j < 256; ++j) {
            om[j] = .35+step*(j+.5); k[j] = wave(tau/om[j],17).k;
            double u = wp/om[j], u2 = u*u, s = (scale/wp)*((u*(u2*u2))*shape(u,lg));
            a[j] = sqrt(2*(step*s)); rng = rng*UINT32_C(1664525)+UINT32_C(1013904223);
            phi[j] = 1.4629180792671596e-9*rng;
        }
        for (int t = 0; t < 128; ++t) {
            double y = 0;
            for (int j = 0; j < 256; ++j) y += a[j]*cos((om[j]*(t*.125)-k[j]*.75)+phi[j]);
            h = mix(h,y);
        }
    }
    return h;
}

static double force(double s, Wave y, double den, double speed, double fi, double fd) {
    double ch = exp(-y.q*s)*(den*(1+exp((-2*(1-s))*y.q))), u = speed*ch;
    return fd*(u*fabs(u))+fi*ch;
}

static uint64_t pile(const Rule *gl) {
    uint64_t h = 0; Wave y = wave(7.2,12);
    double den = .5*(1+(9.81/y.c)/y.om), u = 1.1*y.om;
    double cd = ((.5*1025)*1.2)*1.4, mass = (((.7853981633974483*1025)*1.9)*1.4)*1.4;
    for (int i = 0; i < 5000; ++i) {
        double phase = tau*(i/5000.0), speed = u*cos(phase), fi = mass*((u*y.om)*sin(phase));
        double f = 0, m = 0;
        for (int j = 0; j < 16; ++j) {
            double x = .5*gl->x[j], s = .5-x, t = .5+x;
            double a = force(s,y,den,speed,fi,cd), b = force(t,y,den,speed,fi,cd);
            f += gl->w[j]*(a+b); m += gl->w[j]*((1-s)*a+(1-t)*b);
        }
        h = mix(mix(h,1e-5*((.5*f)*12)),1e-5*(((.5*m)*12)*12));
    }
    return h;
}

static uint64_t now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t) != 0) return 0;
    return (uint64_t)t.tv_sec*UINT64_C(1000000000)+(uint64_t)t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    Rule gl = gauss(strcmp(argv[1],"pile") == 0 ? 32 : 16);
    uint64_t (*f)(const Rule *) = strcmp(argv[1],"seas") == 0 ? seas : strcmp(argv[1],"pile") == 0 ? pile : NULL;
    if (!f && strcmp(argv[1],"rays") != 0) return 2;
    volatile uint64_t warm = f ? f(&gl) : rays();
    uint64_t start = now(), h = f ? f(&gl) : rays(), ns = now()-start;
    if (h != warm) return 1;
    printf("%s %llu %llu\n",argv[1],(unsigned long long)ns,(unsigned long long)h);
    return 0;
}
