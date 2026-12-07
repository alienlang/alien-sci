#define _POSIX_C_SOURCE 200809L
/* Fixed-size scalar reference kernels, shared algorithm with baseline.py. */
#include <stdbool.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static void b_require(bool x) { if (!x) abort(); }
static double b_clamp(double x, double l, double h) { return fmax(l, fmin(h, x)); }

static double b_wrap(double x) {
    if (((0.0 <= x) && (x < 11.0))) {
        return x;
    }
    double y = (x - (11.0 * floor((x / 11.0))));
    if ((y < 0.0)) {
        double r = (y + 11.0);
        if ((r < 11.0)) {
            return r;
        }
        return 0.0;
    }
    if ((y >= 11.0)) {
        return 0.0;
    }
    return y;
}

static double b_image(double d) {
    if ((d > 5.5)) {
        return (d - 11.0);
    }
    if ((d < (-5.5))) {
        return (d + 11.0);
    }
    return d;
}

static int64_t b_center(const double * q, int64_t o) {
    int64_t x = ((3 < ((int64_t)(((q[o] / 11.0) * 4.0)))) ? 3 : ((int64_t)(((q[o] / 11.0) * 4.0))));
    int64_t y = ((3 < ((int64_t)(((q[(o + 1)] / 11.0) * 4.0)))) ? 3 : ((int64_t)(((q[(o + 1)] / 11.0) * 4.0))));
    int64_t z = ((3 < ((int64_t)(((q[(o + 2)] / 11.0) * 4.0)))) ? 3 : ((int64_t)(((q[(o + 2)] / 11.0) * 4.0))));
    return (x + (4 * (y + (4 * z))));
}

static int64_t b_neighbor(int64_t c, int64_t d) {
    if (d == 0) {
        return c;
    }
    if (d == 1) {
        return ((c + 1) & 3);
    }
    return ((c + 3) & 3);
}

static void b_accum(double * out, int64_t i, double x) {
    double y = (x - out[(i + 10)]);
    double old = out[i];
    double s = (old + y);
    out[i] = s;
    out[(i + 10)] = ((s - old) - y);
}

static void b_pair(const double * q, int64_t i, int64_t j, double wc, double fc, double * out) {
    double x = b_image((q[i] - q[j]));
    double y = b_image((q[(i + 1)] - q[(j + 1)]));
    double z = b_image((q[(i + 2)] - q[(j + 2)]));
    double d2 = (((x * x) + (y * y)) + (z * z));
    if ((d2 >= 6.25)) {
        return;
    }
    double rr = sqrt(d2);
    double ir = (1.0 / rr);
    double p = (1.0 / d2);
    double s = ((p * p) * p);
    double d = ((24.0 * ir) * (s * ((2.0 * s) - 1.0)));
    double a = (ir * (d - fc));
    double fx = (a * x);
    double fy = (a * y);
    double fz = (a * z);
    out[i] += fx;
    out[(i + 1)] += fy;
    out[(i + 2)] += fz;
    out[j] -= fx;
    out[(j + 1)] -= fy;
    out[(j + 2)] -= fz;
    b_accum(out, 1500, ((((4.0 * s) * (s - 1.0)) - wc) + ((rr - 2.5) * fc)));
    b_accum(out, 1501, (x * fx));
    b_accum(out, 1502, (x * fy));
    b_accum(out, 1503, (x * fz));
    b_accum(out, 1504, (y * fx));
    b_accum(out, 1505, (y * fy));
    b_accum(out, 1506, (y * fz));
    b_accum(out, 1507, (z * fx));
    b_accum(out, 1508, (z * fy));
    b_accum(out, 1509, (z * fz));
}

static void b_forces(const double * q, double * w, int32_t * links, double * out) {
    for (int64_t i = 0; i < 1520; ++i) {
        out[i] = 0.0;
    }
    for (int64_t i = 0; i < 64; ++i) {
        links[i] = (-1);
    }
    for (int64_t i = 0; i < 1500; ++i) {
        w[i] = b_wrap(q[i]);
    }
    for (int64_t i = 0; i < 500; ++i) {
        int64_t a = (499 - i);
        int64_t cell = b_center(w, (3 * a));
        links[(64 + a)] = links[cell];
        links[cell] = a;
    }
    double sc = ((0.16 * 0.16) * 0.16);
    double wc = ((4.0 * sc) * (sc - 1.0));
    double fc = ((24.0 * 0.4) * (sc * ((2.0 * sc) - 1.0)));
    for (int64_t i = 0; i < 500; ++i) {
        int64_t home = b_center(w, (3 * i));
        for (int64_t dz = 0; dz < 3; ++dz) {
            int64_t cz = b_neighbor((home / 16), dz);
            for (int64_t dy = 0; dy < 3; ++dy) {
                int64_t cy = b_neighbor(((home / 4) & 3), dy);
                for (int64_t dx = 0; dx < 3; ++dx) {
                    int64_t cx = b_neighbor((home & 3), dx);
                    int64_t j = links[(cx + (4 * (cy + (4 * cz))))];
                    while ((j >= 0)) {
                        if ((i < j)) {
                            b_pair(w, (3 * i), (3 * j), wc, fc, out);
                        }
                        j = links[(64 + j)];
                    }
                }
            }
        }
    }
}

static int64_t b_next_seed(int64_t seed) {
    return ((48271 * seed) % 2147483647);
}

static double b_kinetic(const double * v) {
    double k = 0.0;
    for (int64_t i = 0; i < 500; ++i) {
        int64_t o = (3 * i);
        k += (((v[o] * v[o]) + (v[(o + 1)] * v[(o + 1)])) + (v[(o + 2)] * v[(o + 2)]));
    }
    return (0.5 * k);
}

static void b_trajectory(const double * q0, const double * v0, int64_t steps, bool stochastic, double * out) {
    double q[1500] = {0};
    double v[1500] = {0};
    double w[1500] = {0};
    double f[1520] = {0};
    int32_t links[564] = {0};
    for (int64_t i = 0; i < 1500; ++i) {
        q[i] = q0[i];
        v[i] = v0[i];
    }
    int64_t seed = 16271;
    double dt = 0.002;
    double h = 0.001;
    double decay = exp(((-0.8) * dt));
    double sd = sqrt((0.7 * (1.0 - exp(((-1.6) * dt)))));
    b_forces(q, w, links, f);
    double e0 = (b_kinetic(v) + f[1500]);
    double drift = 0.0;
    double km = 0.0;
    double um = 0.0;
    for (int64_t step = 0; step < steps; ++step) {
        for (int64_t i = 0; i < 1500; ++i) {
            v[i] += (h * f[i]);
        }
        if (stochastic) {
            for (int64_t i = 0; i < 1500; ++i) {
                q[i] += (h * v[i]);
            }
            for (int64_t i = 0; i < 750; ++i) {
                seed = b_next_seed(seed);
                double rr = sqrt(((-2.0) * log((((double)(seed)) * 4.656612875245797e-10))));
                seed = b_next_seed(seed);
                double a = (((double)(seed)) * 2.9258361598967697e-09);
                v[(2 * i)] = ((decay * v[(2 * i)]) + (sd * (rr * cos(a))));
                v[((2 * i) + 1)] = ((decay * v[((2 * i) + 1)]) + (sd * (rr * sin(a))));
            }
            for (int64_t i = 0; i < 1500; ++i) {
                q[i] += (h * v[i]);
            }
        } else {
            for (int64_t i = 0; i < 1500; ++i) {
                q[i] += (dt * v[i]);
            }
        }
        b_forces(q, w, links, f);
        for (int64_t i = 0; i < 1500; ++i) {
            v[i] += (h * f[i]);
        }
        double ke = b_kinetic(v);
        double u = f[1500];
        drift = fmax(drift, fabs(((ke + u) - e0)));
        km += ((ke - km) / ((double)((step + 1))));
        um += ((u - um) / ((double)((step + 1))));
    }
    out[4510] = e0;
    out[4511] = drift;
    out[4512] = km;
    out[4513] = um;
    for (int64_t i = 0; i < 1500; ++i) {
        out[i] = q[i];
        out[(1500 + i)] = v[i];
    }
    for (int64_t i = 0; i < 1510; ++i) {
        out[(3000 + i)] = f[i];
    }
}

static double b_row(const double * dot, const double * x, int64_t o) {
    double r = 0.0;
    for (int64_t j = 0; j < 6; ++j) {
        r += (dot[(o + j)] * x[j]);
    }
    return r;
}

static double b_polynomial(double z, double b, double c, double d) {
    return ((z * ((z * (z + b)) + c)) + d);
}

static double b_polish(double z0, double b, double c, double d) {
    double z = z0;
    for (int64_t i = 0; i < 3; ++i) {
        double der = ((z * ((3.0 * z) + (2.0 * b))) + c);
        if ((der != 0.0)) {
            double step = (b_polynomial(z, b, c, d) / der);
            if ((fabs(step) < (1e-08 + (0.25 * fabs(z))))) {
                z -= step;
            }
        }
    }
    return z;
}

static double b_cbrt(double x) {
    if (x == 0.0) {
        return 0.0;
    }
    double a = fabs(x);
    double y = exp((log(a) / 3.0));
    double u = (((2.0 * y) + (a / (y * y))) / 3.0);
    if ((x < 0.0)) {
        return (-u);
    }
    return u;
}

static double b_attraction(double a, double b, double z) {
    double den = (z - (0.41421356237309503 * b));
    double x = ((2.82842712474619 * b) / den);
    if ((x < 1e-08)) {
        return ((a / den) * (1.0 - (0.5 * x)));
    }
    return ((a / den) * (log1p(x) / x));
}

static double b_gibbs(double a, double b, double z) {
    return (((z - 1.0) - log((z - b))) - b_attraction(a, b, z));
}

static double b_eos_root(double a, double b, int64_t phase) {
    double c2 = ((2.0 * b) - (1.0 + b));
    double c1 = (a + ((-(b * b)) - ((2.0 * b) * (1.0 + b))));
    double c0 = (-(((-(b * b)) * (1.0 + b)) + (a * b)));
    double t = (c2 / 3.0);
    double p = ((c1 - (c2 * t)) / 3.0);
    double q = ((-0.5) * (c0 + (t * ((2.0 * (t * t)) - c1))));
    double disc = ((q * q) + (p * (p * p)));
    if (((p < 0.0) && (disc <= 0.0))) {
        double rad = (2.0 * sqrt((-p)));
        double t0 = (atan2(sqrt(fmax(0.0, (-disc))), q) / 3.0);
        double z0 = b_polish(((rad * cos((t0 + 2.0943951023931957))) - t), c2, c1, c0);
        double z1 = b_polish(((rad * cos((t0 - 2.0943951023931957))) - t), c2, c1, c0);
        double z2 = b_polish(((rad * cos(t0)) - t), c2, c1, c0);
        double l = z0;
        if ((l <= b)) {
            l = z1;
        }
        if ((l <= b)) {
            l = z2;
        }
        if ((phase < 0)) {
            return l;
        }
        if ((phase == 0) && (b_gibbs(a, b, l) < b_gibbs(a, b, z2))) {
            return l;
        }
        return z2;
    }
    double s = sqrt(fmax(0.0, disc));
    if ((q < 0.0)) {
        s = (-s);
    }
    double u = b_cbrt((q + s));
    double v = 0.0;
    if ((u != 0.0)) {
        v = ((-p) / u);
    }
    return b_polish(((u + v) - t), c2, c1, c0);
}

static double b_phase_state(const double * aa, const double * bb, const double * dd, double rt, const double * x, int64_t phase, double * phi) {
    double ab[6] = {0};
    double a = 0.0;
    double b = 0.0;
    double d = 0.0;
    for (int64_t i = 0; i < 6; ++i) {
        ab[i] = b_row(aa, x, (6 * i));
        a += (x[i] * ab[i]);
        b += (x[i] * bb[i]);
        d += (x[i] * b_row(dd, x, (6 * i)));
    }
    double z = b_eos_root(a, b, phase);
    b_require((z > b));
    double lg = log((z - b));
    double l = b_attraction(a, b, z);
    for (int64_t i = 0; i < 6; ++i) {
        double bi = (bb[i] / b);
        phi[i] = (((bi * (z - 1.0)) - lg) - (l * ((2.0 * (ab[i] / a)) - bi)));
    }
    double dl = ((d / a) * l);
    phi[6] = (rt * (((z - 1.0) - l) + dl));
    phi[7] = (8.31446261815324 * (lg + dl));
    return z;
}

static void b_weights(const double * z, const double * w, const double * f, double sign, double * out) {
    double s = 0.0;
    for (int64_t i = 0; i < 6; ++i) {
        out[i] = (z[i] * exp(b_clamp((sign * (w[i] - f[i])), (-500.0), 500.0)));
        s += out[i];
    }
    for (int64_t i = 0; i < 6; ++i) {
        out[i] /= s;
    }
}

static double b_tangent_gap(const double * z, const double * trial, const double * lf, const double * phi) {
    double tpd = 0.0;
    for (int64_t i = 0; i < 6; ++i) {
        tpd += (trial[i] * ((log(trial[i]) - log(z[i])) + (phi[i] - lf[i])));
    }
    return tpd;
}

static bool b_unstable(const double * aa, const double * bb, const double * dd, double rt, const double * z, const double * lf, const double * wilson, int64_t phase) {
    double old[6] = {0};
    double new[6] = {0};
    double phi[8] = {0};
    double zero[6] = {0};
    b_weights(z, wilson, zero, ((double)(phase)), old);
    for (int64_t k = 0; k < 140; ++k) {
        b_phase_state(aa, bb, dd, rt, old, 0, phi);
        if ((b_tangent_gap(z, old, lf, phi) < (-1e-10))) {
            return true;
        }
        b_weights(z, lf, phi, 1.0, new);
        double d = 0.0;
        double dz = 0.0;
        for (int64_t i = 0; i < 6; ++i) {
            d = fmax(d, fabs((old[i] - new[i])));
            dz = fmax(dz, fabs((z[i] - new[i])));
            old[i] = new[i];
        }
        if (((d < 1e-09) || (dz < 1e-09))) {
            return false;
        }
    }
    b_require(false);
    return false;
}

static double b_rr(const double * z, const double * k, double b) {
    double f = 0.0;
    for (int64_t i = 0; i < 6; ++i) {
        f += (z[i] * ((k[i] - 1.0) / ((1.0 - b) + (b * k[i]))));
    }
    return f;
}

static double b_rr_beta(const double * z, const double * k) {
    double l = 0.0;
    double h = 1.0;
    double b = 0.5;
    for (int64_t step = 0; step < 80; ++step) {
        double f = 0.0;
        double d = 0.0;
        for (int64_t i = 0; i < 6; ++i) {
            double r = ((k[i] - 1.0) / ((1.0 - b) + (b * k[i])));
            double v = (z[i] * r);
            f += v;
            d -= (v * r);
        }
        if ((fabs(f) < 1e-16)) {
            return b;
        }
        if ((f > 0.0)) {
            l = b;
        }
        if ((f < 0.0)) {
            h = b;
        }
        double mid = (0.5 * (l + h));
        if ((mid == l) || (mid == h)) {
            return mid;
        }
        double v0 = (b - (f / d));
        b = mid;
        if (((v0 > l) && (v0 < h))) {
            b = v0;
        }
    }
    return b;
}

static void b_flash(const double * c, const double * z, double temp, double pres, int64_t o, double * out) {
    double a[6] = {0};
    double bb[6] = {0};
    double aa[36] = {0};
    double dd[36] = {0};
    double slope[6] = {0};
    double rt = (8.31446261815324 * temp);
    double w[6] = {0};
    double k[6] = {0};
    double x[6] = {0};
    double y[6] = {0};
    double l[8] = {0};
    double v[8] = {0};
    for (int64_t i = 0; i < 6; ++i) {
        double tr = (temp / c[(3 * i)]);
        double pc = c[((3 * i) + 1)];
        double om = c[((3 * i) + 2)];
        double kap = (0.37464 + (om * (1.54226 - (0.26992 * om))));
        double s = (1.0 + (kap * (1.0 - sqrt(tr))));
        double p = (pres / pc);
        double base = (sqrt((0.4572355289213822 * p)) / tr);
        a[i] = (base * fabs(s));
        double sign = (-0.5);
        if ((s < 0.0)) {
            sign = 0.5;
        }
        slope[i] = (sign * (base * (kap * sqrt(tr))));
        bb[i] = (0.07779607390388846 * (p / tr));
        w[i] = b_clamp(((log(pc) - log(pres)) + ((5.373 * (1.0 + om)) * (1.0 - (c[(3 * i)] / temp)))), (-40.0), 40.0);
    }
    for (int64_t i = 0; i < 6; ++i) {
        for (int64_t j = 0; j < 6; ++j) {
            aa[((6 * i) + j)] = (a[i] * a[j]);
            dd[((6 * i) + j)] = ((a[i] * slope[j]) + (a[j] * slope[i]));
        }
    }
    double lf[8] = {0};
    b_phase_state(aa, bb, dd, rt, z, 0, lf);
    bool uv = b_unstable(aa, bb, dd, rt, z, lf, w, 1);
    if ((!uv)) {
        uv = b_unstable(aa, bb, dd, rt, z, lf, w, (-1));
    }
    b_require(uv);
    for (int64_t t = 0; t < 140; ++t) {
        for (int64_t i = 0; i < 6; ++i) {
            k[i] = exp(b_clamp(w[i], (-60.0), 60.0));
        }
        b_require(((b_rr(z, k, 0.0) > 0.0) && (b_rr(z, k, 1.0) < 0.0)));
        double beta = b_rr_beta(z, k);
        for (int64_t i = 0; i < 6; ++i) {
            x[i] = (z[i] / ((1.0 - beta) + (beta * k[i])));
            y[i] = (k[i] * x[i]);
        }
        double lz = b_phase_state(aa, bb, dd, rt, x, 0, l);
        double vz = b_phase_state(aa, bb, dd, rt, y, 0, v);
        double err = 0.0;
        double sep = 0.0;
        for (int64_t i = 0; i < 6; ++i) {
            double eq = (l[i] - v[i]);
            err = fmax(err, fabs((w[i] - eq)));
            sep = fmax(sep, fabs((x[i] - y[i])));
            w[i] = eq;
        }
        b_require((sep >= 1e-08));
        if ((err < 2e-12)) {
            double dg = (((1.0 - beta) * b_tangent_gap(z, x, lf, l)) + (beta * b_tangent_gap(z, y, lf, v)));
            b_require(((dg < 0.0) && (lz <= vz)));
            out[o] = beta;
            out[(o + 1)] = lz;
            out[(o + 2)] = vz;
            for (int64_t i = 0; i < 6; ++i) {
                out[((o + 3) + i)] = x[i];
                out[((o + 9) + i)] = y[i];
            }
            out[(o + 15)] = l[6];
            out[(o + 16)] = l[7];
            out[(o + 17)] = v[6];
            out[(o + 18)] = v[7];
            return;
        }
    }
    b_require(false);
}

static void b_flash_batch(const double * c, const double * z, int64_t n, double * out) {
    for (int64_t i = 0; i < n; ++i) {
        double temp = (276.0 + (((double)((i % 32))) * 0.25));
        double press = (1590000.0 + (((double)(((i / 32) % 64))) * 5000.0));
        b_flash(c, z, temp, press, (19 * i), out);
    }
}

static int64_t b_digest(const double * a, int64_t n, double scale) {
    int64_t h = 2166136261;
    for (int64_t i = 0; i < n; ++i) {
        int64_t q = ((int64_t)((a[i] * scale)));
        h = (((h ^ (q & 4294967295)) * 16777619) & 4294967295);
    }
    return h;
}

static int64_t ns(struct timespec a, struct timespec b) {
    return INT64_C(1000000000)*(b.tv_sec-a.tv_sec)+b.tv_nsec-a.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    FILE *file = fopen(argv[1], "rb");
    if (!file) return 2;
    double data[3024];
    size_t n = fread(data, sizeof(double), 3024, file);
    const int extra = fgetc(file);
    if (fclose(file) != 0 || n != 3024 || extra != EOF) return 2;
    for (size_t i=0; i<3024; i++) if (!isfinite(data[i])) return 2;
    const double *q=data, *v=data+1500, *c=data+3000, *z=data+3018;
    double a[4514], b[4514], batch[38000];
    struct timespec t0,t1,t2,t3;
    b_trajectory(q,v,1,false,a); b_trajectory(q,v,1,true,b); b_flash_batch(c,z,1,batch);
    clock_gettime(CLOCK_MONOTONIC, &t0); b_trajectory(q,v,100,false,a);
    clock_gettime(CLOCK_MONOTONIC, &t1); b_trajectory(q,v,80,true,b);
    clock_gettime(CLOCK_MONOTONIC, &t2); b_flash_batch(c,z,2000,batch);
    clock_gettime(CLOCK_MONOTONIC, &t3);
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",
        ns(t0,t1),ns(t1,t2),ns(t2,t3),b_digest(a,4514,1e5),b_digest(b,4514,1e5),b_digest(batch,38000,1e6));
    return 0;
}
