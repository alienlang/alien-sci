/* Scalar C11 algorithms matched to baseline.py. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double sumv(const double *v_v, size_t n_i) {
    double total = 0.0;
    for (size_t i_i = 0; i_i < n_i; ++i_i) {
        total += v_v[i_i];
    }
    return total;
}

static double force(const double *matrix_v, const double *state_v, size_t row_i, size_t n_i) {
    double s = 0.0;
    double c = 0.0;
    for (size_t j_i = 0; j_i < n_i; ++j_i) {
        double u = ((matrix_v[((row_i * n_i) + j_i)] * state_v[j_i]) - c);
        double z = (s + u);
        c = ((z - s) - u);
        s = z;
    }
    return s;
}

static void seirs_rhs(const double *y_v, double b, double *k_o, size_t i_i) {
    double infection = (b * (y_v[0] * y_v[2]));
    double reach = (0.35 * y_v[1]);
    double back = (0.05 * y_v[3]);
    double recover = (0.17 * y_v[2]);
    k_o[i_i] = (back - infection);
    k_o[(i_i + 1)] = (infection - reach);
    k_o[(i_i + 2)] = (reach - recover);
    k_o[(i_i + 3)] = (recover - back);
}

static double seirs(double beta, double seed) {
    double tableau_v[42] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, (1.0 / 5.0), 0.0, 0.0, 0.0, 0.0, 0.0, (3.0 / 40.0), (9.0 / 40.0), 0.0, 0.0, 0.0, 0.0, (44.0 / 45.0), ((-56.0) / 15.0), (32.0 / 9.0), 0.0, 0.0, 0.0, (19372.0 / 6561.0), ((-25360.0) / 2187.0), (64448.0 / 6561.0), ((-212.0) / 729.0), 0.0, 0.0, (9017.0 / 3168.0), ((-355.0) / 33.0), (46732.0 / 5247.0), (49.0 / 176.0), ((-5103.0) / 18656.0), 0.0, (35.0 / 384.0), 0.0, (500.0 / 1113.0), (125.0 / 192.0), ((-2187.0) / 6784.0), (11.0 / 84.0)};
    double err_v[7] = {((-71.0) / 57600.0), 0.0, (71.0 / 16695.0), ((-71.0) / 1920.0), (17253.0 / 339200.0), ((-22.0) / 525.0), (1.0 / 40.0)};
    double y_v[4] = {(1.0 - seed), 0.0, seed, 0.0};
    double k_v[28] = {0};
    double tmp_v[4] = {0};
    double scale_v[4] = {0};
    seirs_rhs(y_v, beta, k_v, 0);
    double d0 = 0.0;
    double d1 = 0.0;
    for (size_t j_i = 0; j_i < 4; ++j_i) {
        scale_v[j_i] = (2e-16 + (4e-14 * y_v[j_i]));
        double q = (y_v[j_i] / scale_v[j_i]);
        double r = (k_v[j_i] / scale_v[j_i]);
        d0 += (q * q);
        d1 += (r * r);
    }
    d0 = sqrt((d0 * 0.25));
    d1 = sqrt((d1 * 0.25));
    double h = fmin(24.0, ((0.01 * d0) / d1));
    for (size_t j_i = 0; j_i < 4; ++j_i) {
        tmp_v[j_i] = (y_v[j_i] + (h * k_v[j_i]));
    }
    seirs_rhs(tmp_v, beta, k_v, 4);
    double d2 = 0.0;
    for (size_t j_i = 0; j_i < 4; ++j_i) {
        double q = ((k_v[(4 + j_i)] - k_v[j_i]) / scale_v[j_i]);
        d2 += (q * q);
    }
    d2 = (sqrt((d2 * 0.25)) / h);
    h = fmin(fmin((100.0 * h), pow((0.01 / fmax(d1, d2)), 0.2)), 24.0);
    double t = 0.0;
    size_t rejected_i = 0;
    while (t < 24.0) {
        double tn = fmin((t + h), 24.0);
        h = (tn - t);
        for (size_t i_i = 1; i_i < 7; ++i_i) {
            for (size_t j_i = 0; j_i < 4; ++j_i) {
                double s = 0.0;
                for (size_t k_i = 0; k_i < i_i; ++k_i) {
                    s += (tableau_v[((i_i * 6) + k_i)] * k_v[((k_i * 4) + j_i)]);
                }
                tmp_v[j_i] = (y_v[j_i] + (h * s));
            }
            seirs_rhs(tmp_v, beta, k_v, (i_i * 4));
        }
        double error = 0.0;
        for (size_t j_i = 0; j_i < 4; ++j_i) {
            double term = 0.0;
            for (size_t k_i = 0; k_i < 7; ++k_i) {
                term += (err_v[k_i] * k_v[((k_i * 4) + j_i)]);
            }
            double q = ((h * term) / (2e-16 + (4e-14 * fmax(fabs(y_v[j_i]), fabs(tmp_v[j_i])))));
            error += (q * q);
        }
        error = sqrt((error * 0.25));
        double fac = 10.0;
        if (error > 0.0) {
            fac = (0.9 * pow(error, (-0.2)));
        }
        if (error < 1.0) {
            t = tn;
            fac = fmin(10.0, fac);
            if (rejected_i != 0) {
                fac = fmin(1.0, fac);
            }
            rejected_i = 0;
            for (size_t j_i = 0; j_i < 4; ++j_i) {
                y_v[j_i] = tmp_v[j_i];
                k_v[j_i] = k_v[(24 + j_i)];
            }
        } else {
            rejected_i = 1;
            fac = fmax(0.2, fac);
        }
        h *= fac;
    }
    return ((((y_v[0] + (y_v[1] * 0.5)) + (y_v[2] * 0.25)) + (y_v[3] * 0.125)) / sumv(y_v, 4));
}

static double ngm(size_t id_i) {
    double a_v[256] = {0};
    double v_v[16] = {0};
    double w_v[16] = {0};
    double attack_v[16] = {0};
    double amax = 0.0;
    for (size_t i_i = 0; i_i < 16; ++i_i) {
        for (size_t j_i = 0; j_i < 16; ++j_i) {
            double entry = (((double)(14 + ((((19 * i_i) + (13 * j_i)) + id_i) % 17))) / 128.0);
            a_v[((16 * i_i) + j_i)] = entry;
            amax = fmax(amax, entry);
        }
        v_v[i_i] = 0.0625;
    }
    double scale_v[256] = {0};
    for (size_t j_i = 0; j_i < 256; ++j_i) {
        scale_v[j_i] = (a_v[j_i] / amax);
    }
    double rho = 0.0;
    for (size_t it_i = 0; it_i < 512; ++it_i) {
        for (size_t i_i = 0; i_i < 16; ++i_i) {
            w_v[i_i] = force(scale_v, v_v, i_i, 16);
        }
        rho = sumv(w_v, 16);
        double res = 0.0;
        for (size_t i_i = 0; i_i < 16; ++i_i) {
            res = fmax(res, fabs((w_v[i_i] - (rho * v_v[i_i]))));
        }
        if (res <= (5e-16 * rho)) {
            break;
        }
        double den = (sumv(v_v, 16) + rho);
        for (size_t i_i = 0; i_i < 16; ++i_i) {
            v_v[i_i] = ((v_v[i_i] + w_v[i_i]) / den);
        }
    }
    for (size_t i_i = 0; i_i < 16; ++i_i) {
        v_v[i_i] = 0.0;
    }
    for (size_t it2_i = 0; it2_i < 512; ++it2_i) {
        for (size_t i_i = 0; i_i < 16; ++i_i) {
            double seed = (((double)(8 + (i_i % 3))) / 1024.0);
            attack_v[i_i] = (seed + ((1.0 - seed) * (-expm1((-v_v[i_i])))));
        }
        size_t changed_i = 0;
        for (size_t i_i = 0; i_i < 16; ++i_i) {
            w_v[i_i] = force(a_v, attack_v, i_i, 16);
            double old = (-expm1((-v_v[i_i])));
            double new = (-expm1((-w_v[i_i])));
            if (fabs((old - new)) > (4e-16 * new)) {
                changed_i = 1;
            }
            v_v[i_i] = w_v[i_i];
        }
        if (changed_i == 0) {
            break;
        }
    }
    double size = 0.0;
    for (size_t i_i = 0; i_i < 16; ++i_i) {
        size += ((1.0 - (((double)(8 + (i_i % 3))) / 1024.0)) * exp((-v_v[i_i])));
    }
    return (((rho * amax) + size) + seirs((0.45 + (((double)(id_i % 31)) / 128.0)), (((double)(8 + (id_i % 7))) / 1024.0)));
}

static double birthsum(const double *w_v, double x) {
    double s = 0.0;
    double c = 0.0;
    for (size_t j_i = 0; j_i < 32; ++j_i) {
        double v = (exp((w_v[j_i] - (((double)(j_i + 1)) * x))) - c);
        double z = (s + v);
        c = ((z - s) - v);
        s = z;
    }
    return s;
}

static double leslie(size_t id_i) {
    double f_v[32] = {0};
    double surv_v[31] = {0};
    double birth_v[32] = {0};
    double left_v[32] = {0};
    double wl_v[32] = {0};
    double stable_v[32] = {0};
    double right_v[32] = {0};
    double sens_v[1024] = {0};
    double elast_v[1024] = {0};
    double rows_v[3232] = {0};
    double loglife = 0.0;
    double life = 1.0;
    double net = 0.0;
    double correction = 0.0;
    double lo = (-1e+300);
    for (size_t j_i = 0; j_i < 32; ++j_i) {
        f_v[j_i] = (((double)(1 + (((j_i * 7) + (id_i % 31)) % 13))) / 64.0);
        right_v[j_i] = loglife;
        birth_v[j_i] = (log(f_v[j_i]) + loglife);
        lo = fmax(lo, (birth_v[j_i] / ((double)(j_i + 1))));
        double a = ((life * f_v[j_i]) - correction);
        double sn = (net + a);
        correction = ((sn - net) - a);
        net = sn;
        if (j_i < 31) {
            surv_v[j_i] = (((double)(102 + ((j_i + id_i) % 15))) / 128.0);
            loglife += log(surv_v[j_i]);
            life *= surv_v[j_i];
        }
        rows_v[j_i] = (((double)(1 + ((id_i + j_i) % 31))) / 16.0);
    }
    double hi = (lo + log(32.0));
    double x = 0.0;
    for (size_t k_i = 0; k_i < 110; ++k_i) {
        x = (lo + (0.5 * (hi - lo)));
        double y = birthsum(birth_v, x);
        if ((x == lo) || (x == hi) || (y == 1.0)) {
            break;
        }
        if (y > 1.0) {
            lo = x;
        } else {
            hi = x;
        }
    }
    double lam = exp(x);
    double ws = (-1e+300);
    double ls = (-1e+300);
    double last = (-1e+300);
    double mass = 0.0;
    double den = 0.0;
    for (size_t j_i = 0; j_i < 32; ++j_i) {
        size_t i_i = (31 - j_i);
        double y = log(f_v[i_i]);
        if (i_i < 31) {
            double z = (log(surv_v[i_i]) + last);
            double mx = fmax(y, z);
            y = (mx + log((1.0 + exp((fmin(y, z) - mx)))));
        }
        last = (y - x);
        left_v[i_i] = last;
        ls = fmax(ls, last);
        right_v[j_i] -= (((double)j_i) * x);
        ws = fmax(ws, right_v[j_i]);
        double w = exp((birth_v[j_i] - (((double)(j_i + 1)) * x)));
        mass += w;
        den += (((double)(j_i + 1)) * w);
    }
    double scaled_v[32] = {0};
    double age = 0.0;
    for (size_t j_i = 0; j_i < 32; ++j_i) {
        scaled_v[j_i] = exp((right_v[j_i] - ws));
        age += scaled_v[j_i];
        wl_v[j_i] = exp((left_v[j_i] - ls));
    }
    double h = 0.0;
    double a = (ws + log(age));
    double pairing = 0.0;
    correction = 0.0;
    for (size_t j_i = 0; j_i < 32; ++j_i) {
        double term = ((wl_v[j_i] * scaled_v[j_i]) - correction);
        double nxt = (pairing + term);
        correction = ((nxt - pairing) - term);
        pairing = nxt;
    }
    for (size_t j_i = 0; j_i < 32; ++j_i) {
        stable_v[j_i] = exp((right_v[j_i] - a));
        size_t i_i = (31 - j_i);
        double f = (exp((birth_v[i_i] - (((double)(i_i + 1)) * x))) / den);
        elast_v[i_i] = f;
        if (i_i < 31) {
            elast_v[(((i_i + 1) * 32) + i_i)] = h;
        }
        h += f;
        double factor = (wl_v[j_i] / pairing);
        for (size_t z_i = 0; z_i < 32; ++z_i) {
            sens_v[((j_i * 32) + z_i)] = (factor * scaled_v[z_i]);
        }
    }
    for (size_t i_i = 0; i_i < 100; ++i_i) {
        double s = 0.0;
        double c = 0.0;
        for (size_t j_i = 0; j_i < 32; ++j_i) {
            double v = ((f_v[j_i] * rows_v[((i_i * 32) + j_i)]) - c);
            double z = (s + v);
            c = ((z - s) - v);
            s = z;
            if (j_i < 31) {
                rows_v[((((i_i + 1) * 32) + j_i) + 1)] = (rows_v[((i_i * 32) + j_i)] * surv_v[j_i]);
            }
        }
        rows_v[((i_i + 1) * 32)] = s;
    }
    return (((((((lam + net) + (den / mass)) + sumv(stable_v, 32)) + (sumv(wl_v, 32) / 32.0)) + (sumv(sens_v, 1024) / 1024.0)) + sumv(elast_v, 1024)) + (sumv(rows_v, 3232) / 3232.0));
}

static double gamma_tail(double a, double x, size_t high_i) {
    double shift = (x - a);
    double delta = (shift / a);
    double dev = ((a * log1p(delta)) - shift);
    double u = (1.0 / a);
    double v = (u * u);
    double rem = (u * ((1.0 / 12.0) + (v * (((-1.0) / 360.0) + (v * ((1.0 / 1260.0) + (v * (((-1.0) / 1680.0) + (v * ((1.0 / 1188.0) + (v * (((-691.0) / 360360.0) + (v * ((1.0 / 156.0) - ((v * 3617.0) / 122400.0)))))))))))))));
    if (x < (a + 1.0)) {
        double s = 1.0;
        double term = 1.0;
        for (size_t k_i = 1; k_i < 20000; ++k_i) {
            term *= (x / (a + ((double)k_i)));
            s += term;
            if (term <= (s * 2.2e-16)) {
                break;
            }
        }
        double p = fmin(1.0, exp((((dev - (0.5 * log(a))) - (0.9189385332046728 + rem)) + log(s))));
        if (high_i != 0) {
            return (1.0 - p);
        }
        return p;
    }
    double b = (shift + 1.0);
    double c = 1e+300;
    double d = (1.0 / b);
    double h = d;
    for (size_t k_i = 1; k_i < 20000; ++k_i) {
        double k = ((double)k_i);
        double an = (k * (a - k));
        b += 2.0;
        d = (1.0 / (b + (an * d)));
        c = (b + (an / c));
        double f = (c * d);
        h *= f;
        if (fabs((f - 1.0)) < 8e-16) {
            break;
        }
    }
    double q = fmin(1.0, exp((((dev + (0.5 * log(a))) - (0.9189385332046728 + rem)) + log(h))));
    if (high_i != 0) {
        return q;
    }
    return (1.0 - q);
}

static double qgamma(double a, double p, size_t high_i) {
    double lo = 0.0;
    double hi = a;
    while ((gamma_tail(a, hi, high_i) < p) == (high_i == 0)) {
        lo = hi;
        hi *= 2.0;
    }
    double x = 0.0;
    for (size_t j_i = 0; j_i < 1100; ++j_i) {
        x = (lo + (0.5 * (hi - lo)));
        double fx = gamma_tail(a, x, high_i);
        if ((x == lo) || (x == hi) || (fx == p)) {
            break;
        }
        if ((fx < p) == (high_i == 0)) {
            lo = x;
        } else {
            hi = x;
        }
    }
    return x;
}

static double renew(size_t id_i) {
    double inc_v[365] = {0};
    double lam_v[365] = {0};
    double weights_v[4] = {0.125, 0.25, 0.5, 0.125};
    for (size_t j_i = 0; j_i < 365; ++j_i) {
        inc_v[j_i] = (((double)(1 + (((13 * j_i) + (id_i * 7)) % 37))) / 16.0);
        double s = 0.0;
        double c = 0.0;
        for (size_t k_i = 0; k_i < (size_t)fmin(j_i, 4); ++k_i) {
            double y = ((inc_v[(j_i - (k_i + 1))] * weights_v[k_i]) - c);
            double z = (s + y);
            c = ((z - s) - y);
            s = z;
        }
        lam_v[j_i] = s;
    }
    double total = 0.0;
    for (size_t j_i = 1; j_i < 16; ++j_i) {
        double a = 2.0;
        double b = 1.0;
        double ac = 0.0;
        double bc = 0.0;
        for (size_t k_i = j_i; k_i < (j_i + 350); ++k_i) {
            double u = (inc_v[k_i] - ac);
            double v = (lam_v[k_i] - bc);
            double sa = (a + u);
            double sb = (b + v);
            ac = ((sa - a) - u);
            bc = ((sb - b) - v);
            a = sa;
            b = sb;
        }
        total += ((((((a + b) + (a / b)) + (sqrt(a) / b)) + (qgamma(a, 0.025, 0) / b)) + (qgamma(a, 0.5, 0) / b)) + (qgamma(a, (1.0 - 0.975), 1) / b));
    }
    return (total / 10000.0);
}

static double extinct(size_t id_i) {
    double mean = (1.5 + (((double)(id_i % 71)) / 16.0));
    double k = (0.25 + (((double)(id_i % 33)) / 8.0));
    if (k == 1.0) {
        return (1.0 / mean);
    }
    double lo = 0.0;
    double hi = 1.0;
    double u = 0.5;
    double dep = 0.0;
    for (size_t j_i = 0; j_i < 1150; ++j_i) {
        u = (lo + (0.5 * (hi - lo)));
        dep = (k * log1p(((mean * u) / k)));
        if ((u == lo) || (u == hi)) {
            break;
        }
        if (dep > (-log1p((-u)))) {
            lo = u;
        } else {
            hi = u;
        }
    }
    return exp((-dep));
}

static uint64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
    return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec;
}

int main(void) {
    double warm = 0.0, a = 0.0, b = 0.0, c = 0.0;
    for (size_t i = 0; i < 500; ++i) warm += ngm(i) + leslie(i) + renew(i) + extinct(i);
    if (!(warm > 0.0)) abort();
    uint64_t t = ns();
    for (size_t i = 0; i < 500; ++i) a += ngm(i);
    uint64_t ta = ns() - t;
    t = ns();
    for (size_t i = 0; i < 5000; ++i) b += leslie(i);
    uint64_t tb = ns() - t;
    t = ns();
    for (size_t i = 0; i < 1000; ++i) c += renew(i);
    for (size_t i = 0; i < 20000; ++i) c += extinct(i);
    uint64_t tc = ns() - t;
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           ta, tb, tc, (uint64_t)(a * 1e6 + 0.5), (uint64_t)(b * 1e6 + 0.5), (uint64_t)(c * 1e6 + 0.5));
    return 0;
}
