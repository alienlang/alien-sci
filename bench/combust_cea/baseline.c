/* Matched scalar NASA-7 and HP equilibrium benchmark. All setup is untimed. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double data[12][17];
static const double R = 8.31446261815324;
static const double P0 = 101325.0;

typedef struct { double y[12], oxygen, derivative; } State;
typedef struct { double c, h, o, n, p, energy; } Feed;

static void load(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) exit(2);
    for (int i = 0; i < 12; ++i) for (int j = 0; j < 17; ++j)
        if (fscanf(fp, "%lf", &data[i][j]) != 1) exit(2);
    if (fclose(fp) != 0) exit(2);
}

static double poly(double t, double a, double b, double c, double d, double e) {
    return a + t * (b + t * (c + t * (d + t * e)));
}
static double hr(const double *a, double t) {
    return a[5] + t * poly(t, a[0], a[1]*.5, a[2]/3, a[3]*.25, a[4]*.2);
}
static double sr(const double *a, double t, double lt) {
    return poly(t, a[6] + a[0]*lt, a[1], a[2]*.5, a[3]/3, a[4]*.25);
}
static double cp(const double *a, double t) { return poly(t, a[0], a[1], a[2], a[3], a[4]); }

static void aggregate(const double *x, double sum, int off, double *a) {
    for (int k = 0; k < 7; ++k) {
        double z = 0;
        for (int i = 0; i < 12; ++i) z += x[i]*data[i][off+k];
        a[k] = z / sum;
    }
}
static double hinv(const double *a, double goal, double lo, double hi) {
    double l = R*hr(a,lo), h = R*hr(a,hi);
    if (goal < l || goal > h) return -1;
    if (goal == l) return lo;
    if (goal == h) return hi;
    double t = lo+(hi-lo)*((goal-l)/(h-l));
    for (int i = 0; i <= 64; ++i) {
        double f = R*hr(a,t)-goal;
        if (f == 0 || i == 64) return t;
        if (f < 0) lo = t; else hi = t;
        double mid = .5*(lo+hi), next = t-f/(R*cp(a,t));
        if (mid == lo || mid == hi) {
            double other = t == lo ? hi : lo;
            return fabs(R*hr(a,other)-goal) < fabs(f) ? other : t;
        }
        t = next > lo && next < hi ? next : mid;
    }
    abort();
}
static int64_t mix_one(int j) {
    double t = 300+(j%257)*(4699.0/256), p = 100000+(j%9)*20000;
    double x[12], sum = 0, a[7], b[7], mass = 0, mix = 0;
    for (int i = 0; i < 12; ++i) {
        x[i] = (i == j%12 ? 1.73 : i == (j+1)%12 ? 0 : .125) / 1.73;
        sum += x[i];
    }
    aggregate(x,sum,t > 1000 ? 10 : 3,a);
    double c = cp(a,t), h = R*hr(a,t), u = R*(hr(a,t)-t), gamma = c/(c-1);
    for (int i = 0; i < 12; ++i) {
        const double y = x[i]/sum;
        if (y > 0) mix -= y*log(y);
        mass += x[i]*data[i][2];
    }
    mass /= sum;
    double entropy = R*(sr(a,t,log(t))+(mix-(log(p)-11.52608845149651)));
    double sound = sqrt((R*(gamma*t))/mass);
    aggregate(x,sum,3,b);
    double back = hinv(b,h,200,1000);
    if (back < 0) {
        aggregate(x,sum,10,b);
        back = hinv(b,h,1000.0000000000001,5000);
    }
    if (back < 0) abort();
    return (int64_t)(.5 + 1000*(back+sound+R*c+.1*entropy+.0001*(h+u)+10*gamma+100*mass));
}

static double positive(double a, double b, double c) {
    return 2*c/(b+sqrt(b*b+4*(a*c)));
}
static State at_oxygen(Feed f, const double *g, double x, double q, double factor) {
    double base = .5*g[1], half = .5*g[0];
    double z = x+(base+(g[4]-g[5])), cr = exp(-fabs(z));
    double ratio = z > 0 ? cr/factor : factor*cr;
    double big = f.c/(1+ratio), small = ratio*big;
    double co = z > 0 ? small : big, co2 = z > 0 ? big : small;
    double rw = factor*exp(x+(base+(g[0]-g[3]))), rh = exp(half-g[9]);
    double roh = factor*exp(x+(base+(half-g[8])));
    double hy = positive(2*(1+rw),rh+roh,q*f.h);
    double h2 = hy*hy/q, w = rw*h2, h = rh*(hy/q), oh = roh*(hy/q);
    double hd = (4*h2*(w+oh)+(w*(h+oh)+h*oh))/(4*(h2+w)+(h+oh));
    double rn = factor*exp(x+(base+(.5*g[2]-g[11])));
    double ny = positive(2,rn,q*f.n);
    double n2 = ny*ny/q, no = rn*(ny/q), nd = (4*n2/(4*n2+no))*no;
    double o2 = (factor*factor)*exp(2*x)/q, o = factor*exp(x+(base-g[10]))/q;
    double cd = f.c > 0 ? (co/f.c)*co2 : 0;
    State result = {{h2,o2,n2,w,co,co2,0,0,oh,h,o,no},0,0};
    result.oxygen = (2*o2+o)+((co+2*co2)+((w+oh)+no));
    result.derivative = ((4*o2+o)+cd)+(hd+nd);
    return result;
}
static State oxygen_root(Feed f, const double *g, double q) {
    double hi0 = .5*log(.5*(q*f.o)), lo = hi0-300, hi = hi0+.001, x = hi0-3;
    double factor = 1;
    int refine = 0;
    for (int j = 0; j < 96; ++j) {
        State s = at_oxygen(f,g,x,q,factor);
        double residual = s.oxygen-f.o, delta = residual/s.derivative;
        if (fabs(residual) < 1.2e-15*f.o) return s;
        if (residual < 0) lo = x; else hi = x;
        double mid = .5*(lo+hi), trial = x-delta;
        if (mid == lo || mid == hi || refine) {
            if (!(fabs(delta) < 1e-8)) abort();
            refine = 1;
            factor *= exp(-delta);
        } else x = trial > lo && trial < hi ? trial : mid;
    }
    abort();
}
static double thermal(Feed f, double t, State *s) {
    double h[12], g[12], lt = log(t);
    for (int i = 0; i < 12; ++i) {
        const double *a = data[i] + (t > 1000 ? 10 : 3);
        h[i] = hr(a,t);
        g[i] = h[i]/t-sr(a,t,lt);
    }
    double q = f.p / (f.c+.5*(f.o+(f.h+f.n)));
    for (int j = 0; j < 96; ++j) {
        *s = oxygen_root(f,g,q);
        double n = 0;
        for (int i = 0; i < 12; ++i) n += s->y[i];
        double next = f.p/n;
        if (fabs(q-next) < 2e-15*next) {
            double total = 0;
            for (int i = 0; i < 12; ++i) total += h[i]*s->y[i];
            return total-f.energy;
        }
        q = next;
    }
    abort();
}
static int64_t flame_one(int i) {
    int fuel = i%3 == 0 ? 6 : i%3 == 1 ? 0 : 7;
    double c = fuel == 6 ? 1 : fuel == 7 ? 3 : 0, h = fuel == 6 ? 4 : fuel == 7 ? 8 : 2;
    double t0 = 298.15+.9375*(i%129), p = (100000+1250*(i%121))/P0;
    double phi = .70+(i%111)*.005, o2 = (c+.25*h)/phi, n2 = o2*3.76;
    double initial = (o2*hr(data[1]+3,t0)+n2*hr(data[2]+3,t0))+hr(data[fuel]+3,t0);
    Feed f = {c,h,2*o2,2*n2,p,initial};
    State s;
    double lo = t0, hi = 3500, fl = thermal(f,lo,&s), fh = thermal(f,hi,&s);
    double basis = p / (p / ((1+(o2+n2))*t0));
    double tol = 4e-14*fmax(fabs(initial),basis);
    int prev = 0;
    for (int j = 0; j < 96; ++j) {
        double t = lo+(hi-lo)*(fl/(fl-fh));
        if (!(t > lo && t < hi)) t = .5*(lo+hi);
        double residual = thermal(f,t,&s);
        if (fabs(residual) < tol) {
            double checksum = t;
            for (int k = 0; k < 12; ++k) checksum += (k+1)*s.y[k];
            return (int64_t)(.5+1000*checksum);
        }
        if (residual < 0) { lo = t; fl = residual; if (prev == -1) fh *= .5; prev = -1; }
        else { hi = t; fh = residual; if (prev == 1) fl *= .5; prev = 1; }
    }
    abort();
}
static int64_t now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) abort();
    return INT64_C(1000000000)*t.tv_sec+t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    load(argv[1]);
    volatile int64_t warm = 0;
    for (int i = 0; i < 500; ++i) { warm += mix_one(i); warm += flame_one(i); }
    int64_t m = 0, f = 0, start = now();
    for (int i = 0; i < 25000; ++i) m += mix_one(i);
    int64_t a = now(), b = now();
    for (int i = 0; i < 2000; ++i) f += flame_one(i);
    int64_t finish = now();
    printf("%lld %lld %lld %lld\n", (long long)(a-start), (long long)(finish-b), (long long)m, (long long)f);
    return warm == 0;
}
