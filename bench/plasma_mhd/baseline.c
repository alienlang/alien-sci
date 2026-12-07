/* Scalar binary64 comparison arm for the plasma workloads. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef struct {
    double v[7];
} Row;
typedef struct {
    double v[6];
} State;
typedef struct {
    double v[2];
} Cx;
typedef struct {
    double v[4];
} Jet;
typedef Row Grid[401];
static int64_t hash_value(int64_t h, double x) {
    return ((h ^ (int64_t)(x * 1000000.0 + 0.25)) * INT64_C(16777619)) & INT64_C(4294967295);
}
static void fail(void) {
    fputs("nonphysical benchmark state or unconverged root\n", stderr);
    exit(1);
}

static const double COEFF[48] = {
    -3.700743415417188e-17,  3.908097080905041e-17,   8.913045359641251e-17,  4.336469876763116e-17,
    2.10357809007448e-17,    7.068313479639792e-20,   3.859105048166247e-16,  7.253797548522926e-16,
    -1.8792328220691556e-15, -5.239158595095343e-15,  9.527536360754516e-15,  4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13,  -9.65501738984251e-14,  2.2154187772000165e-12,
    3.4253340904418414e-12,  -1.1935451266839411e-11, -4.386586767527037e-11, 2.162200234796574e-11,
    3.8794220773032034e-10,  5.775289855479109e-10,   -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08,   2.654949200687094e-07,  1.949433746724146e-07,
    -1.9445657790098968e-06, -9.475638240450828e-06,  -1.905446161911202e-05, 1.7506316371117585e-05,
    0.0003078691364088904,   0.0014864991251956183,   0.005125813548225686,   0.014546837792237402,
    0.03586136998337668,     0.07895589553470005,     0.1578633044338047,     0.2897998907960481,
    0.49225702391399057,     0.7780624191484228,      1.149220464539778,      1.5913084691178003,
    2.0707599716742915,      2.5370484874446904,      2.9304498956237564,     3.194064589395071};

static Row zero_row(void);
static double dot(double x, double y, double z, double a, double b, double c);
static Row encode(Row q);
static Row decode(Row q);
static double fast(Row q);
static double pt(Row q);
static Row flux(Row q, Row c, double p);
static Row star(Row q, double e, double p, double s, double rm, double sm, double ps);
static Row inner(Row l, Row r, bool left, double a, double b);
static Row fan_con(Row q);
static Row jump(Row f, Row a, Row q, double s);
static bool same_row(Row a, Row b);
static Row hlld(Row l, Row r);
static double limited(double l, double c, double r, double sign);
static int64_t clamp_cell(int64_t i);
static Row recon(const Grid g, int64_t i, double sign);
static void prepare(const Grid u, Grid out);
static void faces(const Grid q, Grid out);
static int64_t brio(void);
static double cross(double a, double b, double y, double z);
static State vay(State s);
static State particle(int64_t i);
static int64_t ensemble(void);
static Cx cdiv(double x, double y, double a, double b);
static Cx upper(double x, double y);
static Cx zeta(double x, double y);
static Jet jet(double x, double y);
static Cx root(double k);
static int64_t dispersion(void);

static Row zero_row(void) { return (Row){{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}}; }

static double dot(double x, double y, double z, double a, double b, double c) {
    return (((x * a) + (y * b)) + (z * c));
}

static Row encode(Row q) {
    double d = q.v[0];
    double e = ((q.v[6] + ((0.5 * d) * dot(q.v[1], q.v[2], q.v[3], q.v[1], q.v[2], q.v[3]))) +
                (0.5 * dot(0.75, q.v[4], q.v[5], 0.75, q.v[4], q.v[5])));
    return (Row){{d, (d * q.v[1]), (d * q.v[2]), (d * q.v[3]), q.v[4], q.v[5], e}};
}

static Row decode(Row q) {
    double d = q.v[0];
    double u = (q.v[1] / d);
    double v = (q.v[2] / d);
    double w = (q.v[3] / d);
    double p = ((q.v[6] - (0.5 * dot(u, v, w, q.v[1], q.v[2], q.v[3]))) -
                (0.5 * dot(0.75, q.v[4], q.v[5], 0.75, q.v[4], q.v[5])));
    if ((!((d > 0.0) && (p > 0.0) && isfinite(p)))) {
        fail();
    }
    return (Row){{d, u, v, w, q.v[4], q.v[5], p}};
}

static double fast(Row q) {
    double d = sqrt(q.v[0]);
    double x = (0.75 / d);
    double y = (q.v[4] / d);
    double z = (q.v[5] / d);
    double aa = (2.0 * (q.v[6] / q.v[0]));
    double bt = ((y * y) + (z * z));
    double bb = ((x * x) + bt);
    double scale = fmax(aa, bb);
    double a = (aa / scale);
    double b = (bb / scale);
    double diff = (a - b);
    double disc = sqrt(((diff * diff) + (4.0 * (a * (bt / scale)))));
    return fmax(fabs(x), (sqrt(scale) * sqrt((0.5 * ((a + b) + disc)))));
}

static double pt(Row q) { return (q.v[6] + (0.5 * dot(0.75, q.v[4], q.v[5], 0.75, q.v[4], q.v[5]))); }

static Row flux(Row q, Row c, double p) {
    double u = q.v[1];
    return (Row){{c.v[1], ((u * c.v[1]) + (p - 0.5625)), ((u * c.v[2]) - (0.75 * q.v[4])),
                  ((u * c.v[3]) - (0.75 * q.v[5])), ((u * q.v[4]) - (0.75 * q.v[2])),
                  ((u * q.v[5]) - (0.75 * q.v[3])),
                  ((u * (c.v[6] + p)) - (0.75 * dot(u, q.v[2], q.v[3], 0.75, q.v[4], q.v[5])))}};
}

static Row star(Row q, double e, double p, double s, double rm, double sm, double ps) {
    double u = q.v[1];
    double gap = (s - sm);
    double d = (rm / gap);
    double mg = (rm * gap);
    double den = (mg - 0.5625);
    double fv = 0.0;
    double fb = 1.0;
    if (((den != 0.0) && (fabs(den) >= (1e-12 * fmax(fabs(mg), 0.5625))))) {
        fv = ((0.75 * (sm - u)) / den);
        fb = (1.0 + ((rm * (sm - u)) / den));
    }
    double v = (q.v[2] - (q.v[4] * fv));
    double w = (q.v[3] - (q.v[5] * fv));
    double y = (q.v[4] * fb);
    double z = (q.v[5] * fb);
    double es = ((((((s - u) * e) - (p * u)) + (ps * sm)) +
                  (0.75 * (dot(u, q.v[2], q.v[3], 0.75, q.v[4], q.v[5]) - dot(sm, v, w, 0.75, y, z)))) /
                 gap);
    return (Row){{d, sm, v, w, y, z, es}};
}

static Row inner(Row l, Row r, bool left, double a, double b) {
    double sm = l.v[1];
    Row q = (left ? l : r);
    double m = (left ? a : (-b));
    double den = (a + b);
    double v = ((((a * l.v[2]) + (b * r.v[2])) + (r.v[4] - l.v[4])) / den);
    double w = ((((a * l.v[3]) + (b * r.v[3])) + (r.v[5] - l.v[5])) / den);
    double y = ((((a * r.v[4]) + (b * l.v[4])) + ((a * b) * (r.v[2] - l.v[2]))) / den);
    double z = ((((a * r.v[5]) + (b * l.v[5])) + ((a * b) * (r.v[3] - l.v[3]))) / den);
    double e = (q.v[6] - (m * (dot(sm, q.v[2], q.v[3], 0.75, q.v[4], q.v[5]) - dot(sm, v, w, 0.75, y, z))));
    double d = q.v[0];
    return (Row){{d, (d * sm), (d * v), (d * w), y, z, e}};
}

static Row fan_con(Row q) {
    double d = q.v[0];
    return (Row){{d, (d * q.v[1]), (d * q.v[2]), (d * q.v[3]), q.v[4], q.v[5], q.v[6]}};
}

static Row jump(Row f, Row a, Row q, double s) {
    Row out = zero_row();
    for (int64_t j = 0; j < 7; ++j) {
        out.v[j] = (f.v[j] + (s * (q.v[j] - a.v[j])));
    }
    return out;
}

static bool same_row(Row a, Row b) {
    for (int64_t j = 0; j < 7; ++j) {
        if (a.v[j] != b.v[j]) {
            return false;
        }
    }
    return true;
}

static Row hlld(Row l, Row r) {
    Row ul = encode(l);
    double p0 = pt(l);
    double p1 = pt(r);
    if (same_row(l, r)) {
        return flux(l, ul, p0);
    }
    Row ur = encode(r);
    double c = fmax(fast(l), fast(r));
    double u = l.v[1];
    double v = r.v[1];
    double sl = (fmin(u, v) - c);
    double sr = (fmax(u, v) + c);
    Row fl = flux(l, ul, p0);
    Row fr = flux(r, ur, p1);
    if (sl >= 0.0) {
        return fl;
    }
    if (sr <= 0.0) {
        return fr;
    }
    double ml = (l.v[0] * (sl - u));
    double mr = (r.v[0] * (sr - v));
    double sm = ((((mr * v) - (ml * u)) + (p0 - p1)) / (mr - ml));
    double ps = (p0 + (ml * (sm - u)));
    Row ql = star(l, ul.v[6], p0, sl, ml, sm, ps);
    Row qr = star(r, ur.v[6], p1, sr, mr, sm, ps);
    if ((!((ql.v[0] > 0.0) && (qr.v[0] > 0.0)))) {
        Row out = zero_row();
        double sa = (sr / (sr - sl));
        double sb = (sl / (sr - sl));
        for (int64_t j = 0; j < 7; ++j) {
            out.v[j] = (((sa * fl.v[j]) - (sb * fr.v[j])) + ((sa * sl) * (ur.v[j] - ul.v[j])));
        }
        return out;
    }
    double a = sqrt(ql.v[0]);
    double b = sqrt(qr.v[0]);
    bool left = (sm >= 0.0);
    double si = (left ? (sm - (0.75 / a)) : (sm + (0.75 / b)));
    Row q = fan_con((left ? ql : qr));
    Row f1 = jump((left ? fl : fr), (left ? ul : ur), q, (left ? sl : sr));
    if (((left && (si >= 0.0)) || ((!left) && (si <= 0.0)))) {
        return f1;
    }
    return jump(f1, q, inner(ql, qr, left, a, b), si);
}

static double limited(double l, double c, double r, double sign) {
    double a = (c - l);
    double b = (r - c);
    if (((a > 0.0) && (b > 0.0))) {
        return (c + (sign * fmin(fmin(a, b), (0.25 * (a + b)))));
    }
    if (((a < 0.0) && (b < 0.0))) {
        return (c + (sign * fmax(fmax(a, b), (0.25 * (a + b)))));
    }
    return (c + 0.0);
}

static int64_t clamp_cell(int64_t i) {
    if (i < 0) {
        return 0;
    }
    if (i >= 400) {
        return 399;
    }
    return i;
}

static Row recon(const Grid g, int64_t i, double sign) {
    int64_t j = clamp_cell(i);
    int64_t a = clamp_cell((i - 1));
    int64_t b = clamp_cell((i + 1));
    Row q = zero_row();
    for (int64_t k = 0; k < 7; ++k) {
        q.v[k] = limited(g[a].v[k], g[j].v[k], g[b].v[k], sign);
    }
    if (((q.v[0] <= 0.0) || (q.v[6] <= 0.0))) {
        return g[j];
    }
    return q;
}

static void prepare(const Grid u, Grid out) {
    for (int64_t i = 0; i < 400; ++i) {
        out[i] = decode(u[i]);
    }
}

static void faces(const Grid q, Grid out) {
    for (int64_t i = 0; i < 401; ++i) {
        out[i] = hlld(recon(q, (i - 1), 1.0), recon(q, i, (-1.0)));
    }
}

static int64_t brio(void) {
    Grid u = {0};
    Grid q = {0};
    Grid mid = {0};
    Grid f = {0};
    Row l = (Row){{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0}};
    Row r = (Row){{0.125, 0.0, 0.0, 0.0, (-1.0), 0.0, 0.1}};
    for (int64_t i = 0; i < 400; ++i) {
        u[i] = encode(((i < 200) ? l : r));
    }
    double lam = (0.00025 / 0.0025);
    for (int64_t _step = 0; _step < 250; ++_step) {
        prepare(u, q);
        faces(q, f);
        for (int64_t i = 0; i < 400; ++i) {
            for (int64_t j = 0; j < 7; ++j) {
                mid[i].v[j] = (u[i].v[j] + (lam * (f[i].v[j] - f[(i + 1)].v[j])));
            }
        }
        prepare(mid, q);
        faces(q, f);
        for (int64_t i = 0; i < 400; ++i) {
            for (int64_t j = 0; j < 7; ++j) {
                double e = (mid[i].v[j] + (lam * (f[i].v[j] - f[(i + 1)].v[j])));
                u[i].v[j] = ((0.5 * u[i].v[j]) + (0.5 * e));
            }
            decode(u[i]);
        }
    }
    int64_t s = 2166136261;
    for (int64_t i = 0; i < 400; ++i) {
        for (int64_t j = 0; j < 7; ++j) {
            s = hash_value(s, u[i].v[j]);
        }
    }
    return s;
}

static double cross(double a, double b, double y, double z) { return ((a * z) - (b * y)); }

static State vay(State s) {
    double x = s.v[3];
    double y = s.v[4];
    double z = s.v[5];
    double g = sqrt((1.0 + dot(x, y, z, x, y, z)));
    double vx = (x / g);
    double vy = (y / g);
    double vz = (z / g);
    double grad = (0.015 * s.v[2]);
    double bx = (s.v[0] * (-grad));
    double by = (s.v[1] * (-grad));
    double bz = (1.0 + (grad * s.v[2]));
    double ax = cross(vy, vz, by, bz);
    double ay = cross(vz, vx, bz, bx);
    double az = cross(vx, vy, bx, by);
    double k = 0.00625;
    ax = (x + (k * (0.012 + (0.012 + ax))));
    ay = (y + (k * ((-0.008) + ((-0.008) + ay))));
    az = (z + (k * (0.005 + (0.005 + az))));
    double a = (k * bx);
    double b = (k * by);
    double c = (k * bz);
    double b2 = dot(a, b, c, a, b, c);
    double sigma = (0.5 * ((1.0 + dot(ax, ay, az, ax, ay, az)) - b2));
    double d = dot(ax, ay, az, a, b, c);
    double det = (b2 + (d * d));
    double root = sqrt(((sigma * sigma) + det));
    g = sqrt(((sigma < 0.0) ? (det / (root - sigma)) : (root + sigma)));
    a = (a / g);
    b = (b / g);
    c = (c / g);
    d = dot(ax, ay, az, a, b, c);
    double scale = (1.0 / (1.0 + dot(a, b, c, a, b, c)));
    x = (scale * ((ax + cross(ay, az, b, c)) + (a * d)));
    y = (scale * ((ay + cross(az, ax, c, a)) + (b * d)));
    z = (scale * ((az + cross(ax, ay, a, b)) + (c * d)));
    g = (1.0 / sqrt((1.0 + dot(x, y, z, x, y, z))));
    return (State){{(s.v[0] + (0.0125 * (x * g))), (s.v[1] + (0.0125 * (y * g))),
                    (s.v[2] + (0.0125 * (z * g))), x, y, z}};
}

static State particle(int64_t i) {
    return (State){{(((double)((i % 17) - 8)) / 32.0), (((double)((i % 19) - 9)) / 32.0),
                    (((double)((i % 23) - 11)) / 16.0), (0.2 + (((double)(i % 31)) / 32.0)),
                    (((double)((i % 29) - 14)) / 32.0), (0.3 + (((double)(i % 37)) / 32.0))}};
}

static int64_t ensemble(void) {
    int64_t h = 2166136261;
    for (int64_t i = 0; i < 1000; ++i) {
        State s = particle(i);
        for (int64_t _step = 0; _step < 500; ++_step) {
            s = vay(s);
        }
        for (int64_t j = 0; j < 6; ++j) {
            h = hash_value(h, s.v[j]);
        }
    }
    return h;
}

static Cx cdiv(double x, double y, double a, double b) {
    if ((fabs(a) < fabs(b))) {
        double r = (a / b);
        double u = (x / b);
        double v = (y / b);
        double s = (1.0 + (r * r));
        return (Cx){{(((u * r) + v) / s), (((v * r) - u) / s)}};
    }
    double r0 = (b / a);
    double u0 = (x / a);
    double v0 = (y / a);
    double s0 = (1.0 + (r0 * r0));
    return (Cx){{((u0 + (v0 * r0)) / s0), ((v0 - (u0 * r0)) / s0)}};
}

static Cx upper(double x, double y) {
    Cx d = cdiv(1.0, 0.0, (5.825901260487881 + y), (-x));
    double a = d.v[0];
    double b = d.v[1];
    double u = ((11.651802520975762 * a) - 1.0);
    double v = (11.651802520975762 * b);
    double p = 0.0;
    double q = 0.0;
    for (int64_t i = 0; i < 48; ++i) {
        double nr = (((u * p) - (v * q)) + COEFF[i]);
        q = ((v * p) + (u * q));
        p = nr;
    }
    double s = ((a * a) - (b * b));
    double t = (2.0 * (a * b));
    double wr = ((p * s) - (q * t));
    double wi = ((p * t) + (q * s));
    return (Cx){{((-b) - (3.544907701811032 * wi)), (a + (3.544907701811032 * wr))}};
}

static Cx zeta(double x, double y) {
    if (((fabs(x) < 8.0) && (fabs(y) < 0.00390625))) {
        double a = upper(x, 0.0).v[0];
        double b = (1.772453850905516 * exp(((-x) * x)));
        double tr = ((2.0 * y) * (x * b));
        double ti = (((-2.0) * y) * (1.0 + (x * a)));
        double sr = (a + tr);
        double si = (b + ti);
        double pr = a;
        double pi = b;
        for (int64_t n = 1; n < 11; ++n) {
            double scale = ((2.0 * y) / ((double)(n + 1)));
            double ar = (scale * ((x * ti) + (y * pr)));
            double ai = (scale * ((y * pi) - (x * tr)));
            pr = tr;
            pi = ti;
            tr = ar;
            ti = ai;
            sr = (sr + ar);
            si = (si + ai);
        }
        return (Cx){{sr, si}};
    }
    Cx d = upper(x, fabs(y));
    if (y == 0.0) {
        return (Cx){{d.v[0], (1.772453850905516 * exp(((-x) * x)))}};
    }
    if (y < 0.0) {
        double ex = ((fabs(y) - fabs(x)) * (fabs(y) + fabs(x)));
        double angle = ((-2.0) * (x * y));
        double amp = (3.544907701811032 * exp(ex));
        return (Cx){{(d.v[0] + (amp * (-sin(angle)))), ((amp * cos(angle)) - d.v[1])}};
    }
    return d;
}

static Jet jet(double x, double y) {
    Cx z = zeta(x, y);
    double r = (1.0 + ((x * z.v[0]) - (y * z.v[1])));
    double i = ((x * z.v[1]) + (y * z.v[0]));
    return (Jet){{r, i, (z.v[0] - (2.0 * ((x * r) - (y * i)))), (z.v[1] - (2.0 * ((x * i) + (y * r))))}};
}

static Cx root(double k) {
    double k2 = (k * k);
    double a = (0.7071067811865475 / k);
    double x = sqrt((1.0 + (3.0 * k2)));
    double y = ((-0.85) * k2);
    for (int64_t _step = 0; _step < 49; ++_step) {
        Jet f = jet((x * a), (y * a));
        double r = (k2 + f.v[0]);
        double i = f.v[1];
        Cx dx = cdiv(r, i, (a * f.v[2]), (a * f.v[3]));
        if (((y <= 0.0) && ((fabs(r) + fabs(i)) < (9e-14 * k2)) && (fabs(dx.v[0]) < (x * 2e-13)))) {
            if (((dx.v[1] == 0.0) || (fabs(dx.v[1]) < (1e-09 * fabs(y))) ||
                 ((y < (-1e-12)) && (fabs(dx.v[1]) < 1e-15)))) {
                return (Cx){{x, y}};
            }
        }
        double drift = (fabs(dx.v[0]) + fabs(dx.v[1]));
        double radius = (0.5 * x);
        double s = ((drift > radius) ? (radius / drift) : 1.0);
        x = (x - (dx.v[0] * s));
        y = (y - (dx.v[1] * s));
    }
    fail();
    return (Cx){{0.0, 0.0}};
}

static int64_t dispersion(void) {
    int64_t h = 2166136261;
    for (int64_t i = 0; i < 20000; ++i) {
        double x = (((double)((i % 257) - 128)) / 32.0);
        double y = (((double)(((i / 257) % 47) - 20)) / 10.0);
        Cx z = zeta(x, y);
        h = hash_value(hash_value(h, z.v[0]), z.v[1]);
    }
    for (int64_t i = 0; i < 200; ++i) {
        Cx w = root((0.16 + (((double)i) * 0.004)));
        h = hash_value(hash_value(h, w.v[0]), w.v[1]);
    }
    return h;
}

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}
int main(int argc, char **argv) {
    if (argc != 2)
        return 2;
    int64_t (*work)(void) = NULL;
    if (!strcmp(argv[1], "brio"))
        work = brio;
    else if (!strcmp(argv[1], "vay"))
        work = ensemble;
    else if (!strcmp(argv[1], "disp"))
        work = dispersion;
    if (!work)
        return 2;
    double start = now();
    int64_t digest = work();
    double elapsed = now() - start;
    printf("%.9f %" PRId64 "\n", 1000.0 * elapsed, digest);
}
