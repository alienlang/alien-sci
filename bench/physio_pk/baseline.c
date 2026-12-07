/* Scalar C11 baselines. See README.md for the workload contract. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int64_t quant(double x) { return (int64_t)floor(x * 10000.0 + 0.5); }

static int64_t pk(void) {
    const double d[4] = {10, 12, 9, 11};
    int64_t sum = 0;
    for (int i = 0; i < 2000; ++i) {
        double v1 = 6.0 + .05 * (i % 31), v2 = 12.0 + .1 * (i % 37);
        double cl = .9 + .025 * (i % 19), q = 1.6 + .03 * (i % 23);
        double k = cl / v1, u = q / v1, v = q / v2;
        double scale = fmax(k, fmax(u, v)), x = k/scale;
        u /= scale; v /= scale;
        double y = x + u - v, r = sqrt(u)*sqrt(v), d2 = 2*r;
        double gap = sqrt(y*y + d2*d2), ar = (x + u + v + gap)*.5;
        double a = scale*ar, b = k*(v/ar), small = (d2/gap)*(r/(gap+fabs(y)));
        double w = y < 0 ? small : 1-small, w2 = y < 0 ? 1-small : small;
        for (int j = 0; j < 64; ++j) {
            double c = 0;
            for (int z = 0; z < 4 && 16*z <= j; ++z) {
                double t = .25*j - 4*z;
                c += d[z]/v1*(w*exp(-a*t)+w2*exp(-b*t));
            }
            int above = c >= .7;
            double ratio = above ? .7/c : c/.7, e = ratio*ratio;
            sum += quant(c + (above ? 1/(1+e) : e/(1+e)));
        }
    }
    return sum;
}

static double flow(int j) {
    return .07 + (j < 128 ? j : j < 256 ? 256-j : 0) / 128.0;
}

static int64_t wind(void) {
    const double dt = 1.0/512;
    int64_t sum = 0;
    for (int i = 0; i < 500; ++i) {
        double rd = 1.8+.002*(i%65), c = .75+.005*(i%57), rp = .15+.002*(i%17);
        double d = expm1(-(dt/c)/rd), p = 0;
        for (int j = 0; j < 512; ++j) p += d*(p-rd*flow(j));
        p /= -expm1(-(1/c)/rd);
        double avg = 0, carry = 0;
        for (int j = 0; j < 512; ++j) {
            double q = flow(j), add = q/512 - carry, next = avg + add;
            carry = (next - avg) - add;
            avg = next;
            sum += quant(p + rp*q);
            p += d*(p-rd*q);
        }
        sum += quant(p + rp*flow(0)) + quant((rp+rd)*avg);
    }
    return sum;
}

static double trap(double x) { return x == 0 ? 1.0 : x / -expm1(-x); }
static double gate(double x, double a, double b) {
    double k = a+b;
    return x - expm1(-.005*k)*(a/k-x);
}

typedef struct { double v, m, h, n; } State;

static State half_gates(State s) {
    double v = s.v;
    s.m = gate(s.m, trap(.1*(v+40)), 4*exp((-65-v)/18));
    s.h = gate(s.h, .07*exp(.05*(-65-v)), 1/(1+exp(.1*(-35-v))));
    s.n = gate(s.n, .1*trap(.1*(v+55)), .125*exp(.0125*(-65-v)));
    return s;
}

static int64_t hh(void) {
    int64_t sum = 0;
    for (int i = 0; i < 40; ++i) {
        double injected = .5*i;
        State s = {-64.99637933119206, .052955086813008125, .5959941247398638, .31773239976086576};
        sum += quant(s.v + 100);
        for (int j = 0; j < 4000; ++j) {
            double prev = s.v;
            s = half_gates(s);
            double na = 120 * s.h * (s.m * (s.m*s.m)), n2 = s.n*s.n, k = 36*n2*n2;
            double ion = (na*(s.v-50) + k*(s.v+77)) + .3*(s.v+54.387);
            s.v += (injected-ion)/(100 + .5*(na+k+.3));
            s = half_gates(s);
            sum += quant(s.v + 100) + (prev < 0 && s.v >= 0 ? 10000000 : 0);
        }
    }
    return sum;
}

static double now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) exit(2);
    return (double)t.tv_sec * 1000 + (double)t.tv_nsec * 1e-6;
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    int64_t (*fn)(void) = !strcmp(argv[1], "pk") ? pk : !strcmp(argv[1], "wind") ? wind : !strcmp(argv[1], "hh") ? hh : NULL;
    int reps = atoi(argv[2]), warm = atoi(argv[3]);
    if (!fn || reps <= 0 || warm < 0) return 2;
    volatile int64_t sum = 0;
    for (int i = 0; i < warm; ++i) sum = fn();
    double start = now();
    for (int i = 0; i < reps; ++i) sum = fn();
    double ms = (now()-start)/reps;
    printf("WORKLOAD %s MS %.9f CHECKSUM %" PRId64 "\n", argv[1], ms, sum);
    return 0;
}
