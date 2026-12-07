/* Native binary64 baseline: exact panel kernels, certified ACA, and column LU. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef int64_t I;
typedef struct { double *p; I n; } Vec;
typedef struct { I *p; } Idx;
typedef struct { I r0, c0, nr, nc, rank; Vec uv; } Block;
typedef struct { Block *p; I n, cap; } Blocks;
typedef struct { double val, gx, gy; } Triple;
static I absi(I x) { return x < 0 ? -x : x; }
/* Match the scaled fallback and ordinary-range square root in the Alien panel kernel. */
static double fast_hypot(double x, double y) {
    double ss = x * x + y * y;
    return ss > 1e-290 && ss < 1e290 ? sqrt(ss) : hypot(x, y);
}
static double absd(double x) { return fabs(x); }
static I mini(I x, I y) { return x < y ? x : y; }
static I maxi(I x, I y) { return x > y ? x : y; }
static Vec newv(I n) {
    Vec v = {calloc((size_t)(n ? n : 1), sizeof(double)), n};
    if (!v.p) abort();
    return v;
}
static Idx newi(I n) {
    Idx v = {calloc((size_t)n, sizeof(I))};
    if (!v.p) abort();
    return v;
}
static void dropv(Vec v) { free(v.p); }
static void dropi(Idx v) { free(v.p); }
static Vec trim(Vec x, I n) {
    Vec y = newv(n);
    memcpy(y.p, x.p, (size_t)n * sizeof(double));
    return y;
}
static void addblock(Blocks *h, I r0, I c0, I nr, I nc, I rank, Vec uv) {
    if (h->n == h->cap) {
        h->cap = h->cap ? 2 * h->cap : 64;
        Block *p = realloc(h->p, (size_t)h->cap * sizeof(*p));
        if (!p) abort();
        h->p = p;
    }
    h->p[h->n++] = (Block){r0,c0,nr,nc,rank,uv};
}
static double dotat(Vec a, I ai, Vec b, I bi, I n) {
    double s = 0.0;
    for (I i = 0; i < n; ++i) s += a.p[ai+i] * b.p[bi+i];
    return s;
}
static void axpyat(Vec y, I yi, Vec a, I ai, I n, double c) {
    for (I i = 0; i < n; ++i) y.p[yi+i] += c * a.p[ai+i];
}
static Triple make3(double a, double b, double c) { return (Triple){a,b,c}; }

static Vec kernel_row(I n);
static double factor(Vec uv, I nr, I nc, I i, I j, I rank);
static bool certificate(Vec row, Vec uv, I r0, I c0, I nr, I nc, I rank);
static Vec aca(Vec row, I r0, I c0, I nr, I nc, I cap);
static void tree(Vec row, Blocks * out, I r0, I c0, I nr, I nc);
static Vec multiply(const Blocks * h, Vec x, I n);
static Triple panel(Vec a, I j, double x, double y, bool selfp);
static Vec lu(Vec a, Vec rhs, I n);
static Vec solve(Vec a);
static Vec square(void);
static Vec signal(I n);

// Exact analytic single-layer kernel at dyadic on-line panel centers.
static Vec kernel_row(I n) {
    Vec row = newv(n);
    double h = (1.0 / (double)(n));
    for (I i = 0; i < n; i++) {
        double x = ((double)(i) * h);
        double u = (x + (0.5 * h));
        double v = (x - (0.5 * h));
        row.p[i] = ((-0.15915494309189535) * (((u * log(absd(u))) - (v * log(absd(v)))) - h));
    }
    return row;
}

// One output of the rank-major [column factor, row factor] product.
static double factor(Vec uv, I nr, I nc, I i, I j, I rank) {
    double s = 0.0;
    for (I k = 0; k < rank; k++) {
        I off = (k * (nr + nc));
        s += (uv.p[(off + i)] * uv.p[((off + nr) + j)]);
    }
    return s;
}

// Verifies the relative Frobenius error using a scaled sum of squares.
static bool certificate(Vec row, Vec uv, I r0, I c0, I nr, I nc, I rank) {
    double a = 0.0;
    double a2 = 0.0;
    double b = 0.0;
    double b2 = 0.0;
    for (I i = 0; i < nr; i++) {
        for (I j = 0; j < nc; j++) {
            double v = row.p[absi(((r0 + i) - (c0 + j)))];
            double av = absd(v);
            double bv = absd((v - factor(uv, nr, nc, i, j, rank)));
            if (av > a) {
                double ua = (a / av);
                a2 = (1.0 + (a2 * (ua * ua)));
                a = av;
            } else if (av != 0.0) {
                double fa = (av / a);
                a2 += (fa * fa);
            }
            if (bv > b) {
                double ub = (b / bv);
                b2 = (1.0 + (b2 * (ub * ub)));
                b = bv;
            } else if (bv != 0.0) {
                double fb = (bv / b);
                b2 += (fb * fb);
            }
        }
    }
    return ((b == 0.0) || ((a > 0.0) && (((b / a) * sqrt((b2 / a2))) <= 1e-08)));
}

// Partially pivoted cross; zero rank or failed norm test requests dense storage.
static Vec aca(Vec row, I r0, I c0, I nr, I nc, I cap) {
    I stride = (nr + nc);
    Vec uv = newv((stride * cap));
    Idx used = newi(nr);
    I rank = 0;
    I i = 0;
    double first = 0.0;
    I keep = 0;
    while (rank < cap) {
        I off = (stride * rank);
        I jmax = 0;
        double mag = 0.0;
        for (I j = 0; j < nc; j++) {
            double v = (row.p[absi(((r0 + i) - (c0 + j)))] - factor(uv, nr, nc, i, j, rank));
            uv.p[((off + nr) + j)] = v;
            if (absd(v) > mag) {
                mag = absd(v);
                jmax = j;
            }
        }
        if (mag == 0.0) {
            if ((rank > 0) && certificate(row, uv, r0, c0, nr, nc, rank)) {
                keep = rank;
            }
            break;
        }
        double pivot = uv.p[((off + nr) + jmax)];
        used.p[i] = 1;
        I next_i = (-1);
        double nextmag = 0.0;
        for (I q = 0; q < nr; q++) {
            double w = (row.p[absi(((r0 + q) - (c0 + jmax)))] - factor(uv, nr, nc, q, jmax, rank));
            uv.p[(off + q)] = w;
            if ((used.p[q] == 0) && (absd(w) > nextmag)) {
                nextmag = absd(w);
                next_i = q;
            }
        }
        for (I j = 0; j < nc; j++) {
            uv.p[((off + nr) + j)] /= pivot;
        }
        rank += 1;
        if (rank == 1) {
            first = mag;
        }
        bool stop = ((rank == cap) || (next_i < 0));
        if ((stop || ((mag / first) < 8e-08)) && certificate(row, uv, r0, c0, nr, nc, rank)) {
            keep = rank;
            break;
        }
        if (stop) {
            break;
        }
        i = next_i;
    }
    Vec result = trim(uv, (keep * stride));
    dropv(uv);
    dropi(used);
    return result;
}

// Geometric split; dyadic points are already in their spatial-median order.
static void tree(Vec row, Blocks * out, I r0, I c0, I nr, I nc) {
    I gap = maxi(0, maxi((c0 - ((r0 + nr) - 1)), (r0 - ((c0 + nc) - 1))));
    bool far = ((gap > 0) && (mini((nr - 1), (nc - 1)) <= gap));
    if (far || ((nr <= 16) && (nc <= 16))) {
        I cap = mini(32, (((nr * nc) - 1) / (nr + nc)));
        if (far && (cap > 0)) {
            Vec uv = aca(row, r0, c0, nr, nc, cap);
            if (uv.n != 0) {
                addblock(out, r0, c0, nr, nc, (uv.n / (nr + nc)), uv);
                return;
            }
            dropv(uv);
        }
        Vec dense = newv((nr * nc));
        for (I i = 0; i < nr; i++) {
            for (I j = 0; j < nc; j++) {
                dense.p[((i * nc) + j)] = row.p[absi(((r0 + i) - (c0 + j)))];
            }
        }
        addblock(out, r0, c0, nr, nc, (-1), dense);
    } else if ((nr > 16) && ((nc <= 16) || (nr >= nc))) {
        I a = (nr / 2);
        addblock(out, r0, c0, nr, nc, (-2), newv(0));
        tree(row, out, r0, c0, a, nc);
        tree(row, out, (r0 + a), c0, (nr - a), nc);
    } else {
        I b = (nc / 2);
        addblock(out, r0, c0, nr, nc, (-3), newv(0));
        tree(row, out, r0, c0, nr, b);
        tree(row, out, r0, (c0 + b), nr, (nc - b));
    }
}

// Applies dense leaves with contiguous dots and ACA leaves as UV, never expanding them.
static Vec multiply(const Blocks * h, Vec x, I n) {
    Vec out = newv(n);
    for (I k = 0; k < h->n; k++) {
        Block b = h->p[k];
        if (b.rank == (-1)) {
            for (I i = 0; i < b.nr; i++) {
                out.p[(b.r0 + i)] += dotat(b.uv, (i * b.nc), x, b.c0, b.nc);
            }
        } else if (b.rank > 0) {
            for (I j = 0; j < b.rank; j++) {
                I base = (j * (b.nr + b.nc));
                double z = dotat(b.uv, (base + b.nr), x, b.c0, b.nc);
                axpyat(out, b.r0, b.uv, base, b.nr, z);
            }
        }
    }
    return out;
}

// Constant-panel exact double layer and Cartesian target derivatives.
static Triple panel(Vec a, I j, double x, double y, bool selfp) {
    I q = (2 * j);
    I b = (2 * ((j + 1) % 256));
    double dx = (a.p[b] - a.p[q]);
    double dy = (a.p[(b + 1)] - a.p[(q + 1)]);
    double ell = fast_hypot(dx, dy);
    double tx = (dx / ell);
    double ty = (dy / ell);
    double px = (x - a.p[q]);
    double py = (y - a.p[(q + 1)]);
    double h = (selfp ? 0.0 : (((px * dy) - (py * dx)) / ell));
    double u = ((px * tx) + (py * ty));
    double v = (((x - a.p[b]) * tx) + ((y - a.p[(b + 1)]) * ty));
    double p = fast_hypot(u, h);
    double qd = fast_hypot(v, h);
    double d = ((h == 0.0) ? 0.0 : (0.15915494309189535 * atan2((h * ell), ((h * h) + (u * v)))));
    double scale = (0.15915494309189535 * ((ell / p) / qd));
    double ua = (u / p);
    double vb = (v / qd);
    double ha = (h / p);
    double hb = (h / qd);
    double dt = ((-scale) * ((ua * hb) + (ha * vb)));
    double dn = (scale * ((ua * vb) - (ha * hb)));
    return make3(d, ((tx * dt) + (ty * dn)), ((ty * dt) - (tx * dn)));
}

// Left-looking partial-pivot LU, with columns indexed in original row order.
static Vec lu(Vec a, Vec rhs, I n) {
    Vec lm = newv((n * n));
    Vec um = newv((n * n));
    Idx piv = newi(n);
    Idx used = newi(n);
    Vec col = newv(n);
    Vec x = newv(n);
    for (I j = 0; j < n; j++) {
        for (I i = 0; i < n; i++) {
            col.p[i] = a.p[((i * n) + j)];
        }
        for (I k = 0; k < j; k++) {
            double b = col.p[piv.p[k]];
            if (b != 0.0) {
                axpyat(col, 0, lm, (k * n), n, (-b));
            }
        }
        I p = (-1);
        double best = 0.0;
        for (I i = 0; i < n; i++) {
            double c = absd(col.p[i]);
            if ((used.p[i] == 0) && ((p < 0) || (c > best))) {
                p = i;
                best = c;
            }
        }
        piv.p[j] = p;
        used.p[p] = 1;
        for (I i = 0; i < (j + 1); i++) {
            I r = piv.p[i];
            um.p[((j * n) + i)] = col.p[r];
            col.p[r] = 0.0;
        }
        double inv = (1.0 / um.p[((j * n) + j)]);
        for (I i = 0; i < n; i++) {
            lm.p[((j * n) + i)] = (col.p[i] * inv);
        }
    }
    for (I k = 0; k < n; k++) {
        double s = rhs.p[piv.p[k]];
        x.p[k] = s;
        axpyat(rhs, 0, lm, (k * n), n, (-s));
    }
    for (I j = (n - 1); j > (-1); j--) {
        double d = (x.p[j] / um.p[((j * n) + j)]);
        x.p[j] = d;
        axpyat(x, 0, um, (j * n), j, (-d));
    }
    dropv(lm);
    dropv(um);
    dropv(col);
    dropi(piv);
    dropi(used);
    return x;
}

// Computes the complete direct double-layer assembly, solve and target evaluations.
static Vec solve(Vec a) {
    I n = 256;
    Vec mat = newv((n * n));
    Vec rhs = newv(n);
    for (I i = 0; i < n; i++) {
        I b = (2 * ((i + 1) % n));
        double x = (0.5 * (a.p[(2 * i)] + a.p[b]));
        double y = (0.5 * (a.p[((2 * i) + 1)] + a.p[(b + 1)]));
        rhs.p[i] = ((1.0 + x) + (0.5 * ((x * x) - (y * y))));
        for (I j = 0; j < n; j++) {
            Triple ent = panel(a, j, x, y, (i == j));
            mat.p[((i * n) + j)] = (ent.val - ((i == j) ? 0.5 : 0.0));
        }
    }
    Vec density = lu(mat, rhs, n);
    Vec out = newv(600);
    for (I i = 0; i < 200; i++) {
        double tx = ((-0.59375) + (0.0625 * (double)((i % 20))));
        double ty = ((-0.5625) + (0.125 * (double)((i / 20))));
        for (I j = 0; j < n; j++) {
            Triple d = panel(a, j, tx, ty, false);
            double v = density.p[j];
            out.p[(3 * i)] += (v * d.val);
            out.p[((3 * i) + 1)] += (v * d.gx);
            out.p[((3 * i) + 2)] += (v * d.gy);
        }
    }
    dropv(density);
    dropv(mat);
    dropv(rhs);
    return out;
}

// Generates the same exactly representable geometry as the Alien fixture.
static Vec square(void) {
    Vec a = newv(512);
    for (I i = 0; i < 256; i++) {
        I side = (i / 64);
        double v = (((double)((i % 64)) * 0.03125) - 1.0);
        if (side == 0) {
            a.p[(2 * i)] = v;
            a.p[((2 * i) + 1)] = (-1.0);
        } else if (side == 1) {
            a.p[(2 * i)] = 1.0;
            a.p[((2 * i) + 1)] = v;
        } else if (side == 2) {
            a.p[(2 * i)] = (-v);
            a.p[((2 * i) + 1)] = 1.0;
        } else {
            a.p[(2 * i)] = (-1.0);
            a.p[((2 * i) + 1)] = (-v);
        }
    }
    return a;
}

// Fixed signal avoids arithmetic library dependencies in the input itself.
static Vec signal(I n) {
    Vec a = newv(n);
    for (I i = 0; i < n; i++) {
        a.p[i] = ((double)((1 + ((i * 37) % 101))) * 0.03125);
    }
    return a;
}

static Blocks build(Vec row) {
    Blocks h = {0};
    tree(row, &h, 0, 0, row.n, row.n);
    return h;
}
static void droph(Blocks h) {
    for (I i = 0; i < h.n; ++i) dropv(h.p[i].uv);
    free(h.p);
}
static Vec mv50(const Blocks *h, Vec x, I count) {
    Vec out = {0};
    for (I i = 0; i < count; ++i) {
        x.p[0] = (double)i * 0.03125;
        dropv(out);
        out = multiply(h, x, x.n);
    }
    return out;
}
static double millis(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
    return (double)t.tv_sec * 1000.0 + (double)t.tv_nsec * 1e-6;
}
static long long quant(double x, I n) {
    double z = x * 1e7 / (double)n;
    return (long long)(z + (z < 0 ? -0.5 : 0.5));
}
static void report(double elapsed, Vec v) {
    double a = 0.0, b = 0.0, c = 0.0;
    for (I i = 0; i < v.n; ++i) {
        double d = v.p[i];
        if (!isfinite(d)) abort();
        a += d;
        b += d * (double)(1 + i % 101);
        c += d * d;
    }
    printf("%.9f %lld:%lld:%lld\n", elapsed, quant(a,v.n), quant(b,v.n), quant(c,v.n));
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    const char *which = argv[1];
    Vec out;
    double t0, elapsed;
    if (strcmp(which, "solve") == 0) {
        Vec a = square();
        dropv(solve(a));
        dropv(solve(a));
        t0 = millis();
        out = solve(a);
        elapsed = millis() - t0;
        dropv(a);
    } else if (strcmp(which, "build") == 0 || strcmp(which, "matvec") == 0) {
        Vec row = kernel_row(1024), x = signal(1024);
        if (strcmp(which, "build") == 0) {
            droph(build(row));
            droph(build(row));
            t0 = millis();
            Blocks h = build(row);
            elapsed = millis() - t0;
            out = multiply(&h, x, x.n);
            droph(h);
        } else {
            Blocks h = build(row);
            dropv(mv50(&h, x, 20));
            t0 = millis();
            out = mv50(&h, x, 50);
            elapsed = millis() - t0;
            droph(h);
        }
        dropv(row);
        dropv(x);
    } else return 2;
    report(elapsed, out);
    dropv(out);
    return 0;
}
