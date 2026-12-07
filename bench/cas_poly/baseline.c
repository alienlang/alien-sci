#define _POSIX_C_SOURCE 200809L
#include "bigint.h"
#include <inttypes.h>
#include <stdio.h>
#include <time.h>

/* Benchmark allocations persist only through one input system/pair. */
typedef struct Block {
    struct Block *prev;
    max_align_t alignment;
} Block;
static Block *heap;
static void *alloc(size_t n, size_t size) {
    if (size && n > (SIZE_MAX - sizeof(Block)) / size)
        abort();
    Block *b = malloc(sizeof(*b) + n * size);
    if (!b)
        abort();
    b->prev = heap;
    heap = b;
    return b + 1;
}
static void clear_allocations(void) {
    while (heap) {
        Block *b = heap;
        heap = b->prev;
        free(b);
    }
}
#define MOD INT64_C(2147483647)
static int64_t mix(int64_t h, int64_t n) { return (h * 1009 + n + MOD) % MOD; }
static int64_t dz(int64_t h, const Z *a) {
    uint64_t r = 0;
    /* 2^64 = 4 mod (2^31 - 1), so no complete quotient is needed. */
    for (size_t i = a->n; i--;)
        r = (4 * r + a->w[i] % MOD) % MOD;
    return mix(h, a->sign * (int64_t)r);
}
static int64_t dq(int64_t h, const Q *q) { return dz(dz(h, &q->n), &q->d); }
static Q qi(int64_t n) { return qz((const Z[]){z(n)}); }

typedef struct {
    size_t n;
    Z *a;
} P;
static P poly(size_t n) { return (P){n, alloc(n, sizeof(Z))}; }
static P trim_poly(P a) {
    while (a.n && !a.a[0].n) {
        a.a++;
        a.n--;
    }
    return a;
}
static P scalar(P a, const Z *c, bool divide) {
    P r = poly(a.n);
    for (size_t i = 0; i < a.n; i++)
        r.a[i] = divide ? zd(&a.a[i], c) : mul(&a.a[i], c);
    return r;
}
static P primitive(P a) {
    Z g = z(0);
    for (size_t i = 0; i < a.n; i++) {
        g = gcdz(&g, &(a.a[i]));
        if (one(&g))
            return a;
    }
    return g.n ? scalar(a, &g, true) : a;
}
static P prem(P a, P b, bool signed_primitive) {
    if (!b.n || a.n < b.n)
        abort();
    size_t left = a.n - b.n + 1;
    while (a.n >= b.n) {
        Z u = b.a[0], v = a.a[0];
        if (signed_primitive) {
            Z d = gcdz(&u, &v);
            v = zd((const Z[]){u.sign < 0 ? neg(&v) : v}, &d);
            u = zd((const Z[]){absz(&u)}, &d);
        }
        P r = poly(a.n - 1);
        for (size_t i = 1; i < a.n; i++)
            r.a[i - 1] =
                sub((const Z[]){mul(&u, &(a.a[i]))}, (const Z[]){i < b.n ? mul(&v, &(b.a[i])) : z(0)});
        a = trim_poly(r);
        if (signed_primitive)
            a = primitive(a);
        left--;
    }
    return !signed_primitive && a.n && left ? scalar(a, (const Z[]){power(&(b.a[0]), left)}, false) : a;
}
static P gcd_poly(P a, P b) {
    a = primitive(a);
    b = primitive(b);
    if (a.n < b.n) {
        P t = a;
        a = b;
        b = t;
    }
    if (!b.n)
        return a;
    P one_poly = poly(1);
    one_poly.a[0] = z(1);
    if (b.n == 1)
        return one_poly;
    size_t gap = a.n - b.n;
    P r = prem(a, b, false);
    if (!(gap & 1u))
        r = scalar(r, (const Z[]){z(-1)}, false);
    Z lc = b.a[0], psi = neg((const Z[]){power(&lc, gap)});
    a = b;
    b = r;
    while (b.n) {
        if (b.n == 1)
            return one_poly;
        gap = a.n - b.n;
        r = prem(a, b, false);
        if (!r.n)
            return primitive(b);
        Z beta = mul((const Z[]){neg(&lc)}, (const Z[]){power(&psi, gap)});
        lc = b.a[0];
        psi = zd((const Z[]){power((const Z[]){neg(&lc)}, gap)}, (const Z[]){power(&psi, gap - 1)});
        a = b;
        b = scalar(r, &beta, true);
    }
    return primitive(a);
}
static Z sylvester(P a, P b) {
    size_t m = a.n - 1, n = b.n - 1, k = m + n;
    Z **rows = alloc(k, sizeof(*rows));
    for (size_t i = 0; i < k; i++) {
        rows[i] = alloc(k, sizeof(Z));
        for (size_t j = 0; j < k; j++)
            rows[i][j] = z(0);
        P v = i < n ? a : b;
        size_t d = i < n ? i : i - n;
        memcpy(rows[i] + d, v.a, v.n * sizeof(Z));
    }
    Z prev = z(1);
    bool sign = false;
    for (size_t i = 0; i + 1 < k; i++) {
        if (!rows[i][i].n) {
            size_t j = i + 1;
            while (j < k && !rows[j][i].n)
                j++;
            if (j == k)
                return z(0);
            Z *t = rows[i];
            rows[i] = rows[j];
            rows[j] = t;
            sign = !sign;
        }
        const Z *p = &rows[i][i];
        Z left, right, numerator;
        for (size_t j = i + 1; j < k; j++) {
            for (size_t l = i + 1; l < k; l++) {
                mul_into(&left, p, &rows[j][l]);
                mul_into(&right, &rows[j][i], &rows[i][l]);
                add_sign(&numerator, &left, &right, -right.sign);
                zd_into(&rows[j][l], &numerator, &prev);
            }
        }
        zset(&prev, p);
    }
    return !k ? z(1) : sign ? neg(&(rows[k - 1][k - 1])) : rows[k - 1][k - 1];
}
static P derivative(P a) {
    P b = poly(a.n - 1);
    for (size_t i = 0; i < b.n; i++)
        b.a[i] = mul(&(a.a[i]), (const Z[]){z((int64_t)(b.n - i))});
    return b;
}
static P exact_quotient(P a, P b) {
    Q *r = alloc(a.n, sizeof(*r)), *q = alloc(a.n - b.n + 1, sizeof(*q));
    for (size_t i = 0; i < a.n; i++)
        r[i] = qz(&(a.a[i]));
    P out = poly(a.n - b.n + 1);
    Z d = z(1);
    for (size_t i = 0; i < out.n; i++) {
        q[i] = qdiv(&(r[i]), (const Q[]){qz(&(b.a[0]))});
        d = lcmz(&d, &(q[i].d));
        for (size_t j = 1; j < b.n; j++)
            r[i + j] = qsub(&(r[i + j]), (const Q[]){qmul(&(q[i]), (const Q[]){qz(&(b.a[j]))})});
    }
    for (size_t i = 0; i < out.n; i++)
        out.a[i] = mul(&(q[i].n), (const Z[]){zd(&d, &(q[i].d))});
    return primitive(out);
}
typedef struct {
    size_t n;
    P *p;
} Chain;
static Chain sturm_chain(P f) {
    P a = exact_quotient(f, gcd_poly(f, derivative(f))), b = primitive(derivative(a));
    Chain out = {0, alloc(f.n, sizeof(P))};
    out.p[out.n++] = a;
    while (b.n) {
        if (out.n == f.n)
            abort();
        out.p[out.n++] = b;
        P c = scalar(prem(a, b, true), (const Z[]){z(-1)}, false);
        a = b;
        b = c;
    }
    return out;
}
typedef struct {
    int n;
    bool root;
} Sample;
static Sample sample(Chain c, Q x) {
    Sample s = {0, false};
    int prev = 0;
    for (size_t i = 0; i < c.n; i++) {
        P p = c.p[i];
        Z a = p.a[0], d = x.d;
        for (size_t j = 1; j < p.n; j++) {
            a = add((const Z[]){mul(&a, &(x.n))}, (const Z[]){mul(&(p.a[j]), &d)});
            if (j + 1 < p.n)
                d = mul(&d, &(x.d));
        }
        if (!i)
            s.root = !a.n;
        if (a.sign) {
            if (prev && prev != a.sign)
                s.n++;
            prev = a.sign;
        }
    }
    return s;
}
static int count(Sample a, Sample b) { return a.n - b.n - b.root; }
static Q mid(Q a, Q b) { return qdiv((const Q[]){qadd(&a, &b)}, (const Q[]){qi(2)}); }
typedef struct {
    Q lo, hi;
} Interval;
typedef struct {
    Interval iv;
    Sample a, b;
    bool left, right;
} Cell;
static void push(Cell *todo, size_t *n, size_t cap, Cell x) {
    if (*n >= cap)
        abort();
    todo[(*n)++] = x;
}
static Sample infinity(Chain seq, bool negative) {
    int prev = 0;
    Sample out = {0, false};
    for (size_t i = 0; i < seq.n; i++) {
        P p = seq.p[i];
        int s = p.a[0].sign;
        if (negative && ((p.n - 1) & 1u))
            s = -s;
        if (prev && prev != s)
            out.n++;
        prev = s;
    }
    return out;
}
static size_t isolate(P f, Interval *out) {
    Chain c = sturm_chain(f);
    P a = c.p[0];
    Z bound = z(0), lead = absz(&(a.a[0]));
    for (size_t i = 1; i < a.n; i++) {
        Z q = zd((const Z[]){absz(&(a.a[i]))}, &lead);
        if (cmp(&q, &bound) > 0)
            bound = q;
    }
    bound = add(&bound, (const Z[]){z(2)});
    Q lo = qz((const Z[]){neg(&bound)}), hi = qz(&bound);
    size_t left = 0, n = 0;
    Cell *todo = alloc(f.n, sizeof(*todo));
    push(todo, &left, f.n, (Cell){{lo, hi}, infinity(c, true), infinity(c, false), true, true});
    while (left) {
        Cell x = todo[--left];
        int k = count(x.a, x.b);
        if (x.left && x.right && (k == 1 || k == -1)) {
            if (n >= f.n)
                abort();
            out[n++] = x.iv;
        } else if (k > 0) {
            Q l = x.iv.lo, r = x.iv.hi, m = mid(l, r);
            Sample s = sample(c, m);
            bool one_root = k == 1;
            if (count(s, x.b) > 0)
                push(todo, &left, f.n, (Cell){{m, r}, s, x.b, one_root, x.right});
            if (s.root)
                push(todo, &left, f.n, (Cell){{m, m}, s, s, true, true});
            if (count(x.a, s) > 0)
                push(todo, &left, f.n, (Cell){{l, m}, x.a, s, x.left, one_root});
        }
    }
    return n;
}
static Interval refine(P f, Interval x) {
    Chain c = sturm_chain(f);
    Sample a = sample(c, x.lo), b = sample(c, x.hi);
    if (a.n - b.n + a.root != 1)
        abort();
    if (a.root)
        return (Interval){x.lo, x.lo};
    if (b.root)
        return (Interval){x.hi, x.hi};
    Q limit = qm((const Z[]){z(1)}, (const Z[]){power((const Z[]){z(2)}, 64)});
    while (qcmp((const Q[]){qsub(&(x.hi), &(x.lo))}, &limit) > 0) {
        Q m = mid(x.lo, x.hi);
        Sample s = sample(c, m);
        if (s.root)
            return (Interval){m, m};
        if (count(a, s) == 1)
            x.hi = m;
        else {
            x.lo = m;
            a = s;
        }
    }
    return x;
}
static int64_t sturm(void) {
    P f = poly(1);
    f.a[0] = z(1);
    for (int64_t n = 20; n > 0; n--) {
        P g = poly(f.n + 1);
        g.a[0] = f.a[0];
        for (size_t i = 1; i < g.n; i++)
            g.a[i] =
                sub((const Z[]){i < f.n ? f.a[i] : z(0)}, (const Z[]){mul((const Z[]){z(n)}, &(f.a[i - 1]))});
        f = g;
    }
    const int64_t cs[] = {1, 0, 0, 0, 0, 0, 0, 0, -10000, 200, -1};
    P g = poly(sizeof(cs) / sizeof(cs[0]));
    for (size_t i = 0; i < g.n; i++)
        g.a[i] = z(cs[i]);
    P fs[] = {f, g};
    int64_t h = 17;
    for (size_t i = 0; i < 2; i++) {
        Interval *ivs = alloc(fs[i].n, sizeof(*ivs));
        size_t n = isolate(fs[i], ivs);
        h = mix(h, (int64_t)n);
        for (size_t j = 0; j < n; j++) {
            Interval u = refine(fs[i], ivs[j]);
            h = dq(dq(h, &(u.lo)), &(u.hi));
        }
    }
    clear_allocations();
    return h;
}
static P coeffs(int64_t s) {
    P a = poly(21);
    for (size_t i = 0; i < a.n; i++) {
        s = (s * 48271 + 19) % MOD;
        int64_t x = s % 19 - 9;
        a.a[i] = z(!i && !x ? 1 : x);
    }
    return a;
}
static int64_t gcd_resultant(void) {
    int64_t h = 17;
    for (int64_t i = 0; i < 100; i++) {
        P a = coeffs(i + 1), b = coeffs(i + 200), g = gcd_poly(a, b);
        h = mix(h, (int64_t)g.n);
        for (size_t j = g.n; j--;)
            h = dq(h, (const Q[]){qm(&(g.a[j]), &(g.a[0]))});
        h = dq(h, (const Q[]){qz((const Z[]){sylvester(a, b)})});
        clear_allocations();
    }
    return h;
}

typedef struct {
    int v[4];
} Mono;
typedef struct {
    Mono m;
    Q q;
} Term;
typedef struct {
    size_t n;
    Term *t;
} MP;
typedef struct {
    MP p;
    int sugar;
} Entry;
typedef struct {
    size_t i, j;
    int sugar;
    Mono m;
} Job;
static bool lex;
static int max(int a, int b) { return a > b ? a : b; }
static int degree(Mono a) { return a.v[0] + a.v[1] + a.v[2] + a.v[3]; }
static int order(Mono a, Mono b) {
    if (lex) {
        for (size_t i = 0; i < 4; i++)
            if (a.v[i] != b.v[i])
                return a.v[i] - b.v[i];
    } else {
        int d = degree(a) - degree(b);
        if (d)
            return d;
        for (size_t i = 4; i--;)
            if (a.v[i] != b.v[i])
                return b.v[i] - a.v[i];
    }
    return 0;
}
static bool divides(Mono a, Mono b) {
    for (size_t i = 0; i < 4; i++)
        if (a.v[i] > b.v[i])
            return false;
    return true;
}
static Mono mono(Mono a, Mono b, int op) {
    Mono m;
    for (size_t i = 0; i < 4; i++)
        m.v[i] = op == 0 ? a.v[i] + b.v[i] : op == 1 ? a.v[i] - b.v[i] : max(a.v[i], b.v[i]);
    return m;
}
static MP mp(size_t cap) { return (MP){0, alloc(cap, sizeof(Term))}; }
static MP tail(MP a) { return (MP){a.n - 1, a.t + 1}; }
static MP merge(MP a, MP b) {
    MP r = mp(a.n + b.n);
    size_t i = 0, j = 0;
    while (i < a.n && j < b.n) {
        int d = order(a.t[i].m, b.t[j].m);
        if (d > 0)
            r.t[r.n++] = a.t[i++];
        else if (d < 0)
            r.t[r.n++] = b.t[j++];
        else {
            Q q = qadd(&(a.t[i].q), &(b.t[j].q));
            if (q.n.n)
                r.t[r.n++] = (Term){a.t[i].m, q};
            i++;
            j++;
        }
    }
    while (i < a.n)
        r.t[r.n++] = a.t[i++];
    while (j < b.n)
        r.t[r.n++] = b.t[j++];
    return r;
}
static MP shift(MP p, Mono m, Q c) {
    MP r = mp(p.n);
    for (size_t i = 0; i < p.n; i++)
        r.t[r.n++] = (Term){mono(p.t[i].m, m, 0), qmul(&(p.t[i].q), &c)};
    return r;
}
static MP prim_mp(MP a) {
    if (!a.n)
        return a;
    Z d = z(1);
    for (size_t i = 0; i < a.n; i++)
        d = lcmz(&d, &(a.t[i].q.d));
    P v = poly(a.n);
    for (size_t i = 0; i < a.n; i++)
        v.a[i] = mul(&(a.t[i].q.n), (const Z[]){zd(&d, &(a.t[i].q.d))});
    v = primitive(v);
    MP r = mp(a.n);
    for (size_t i = 0; i < a.n; i++)
        r.t[r.n++] = (Term){a.t[i].m, qz(&(v.a[i]))};
    return r;
}
#define TERM_CAP 256
static Entry normal(MP p, const Entry *bs, size_t n, size_t skip, int sugar) {
    MP r = mp(TERM_CAP);
    while (p.n) {
        Term a = p.t[0];
        p = tail(p);
        size_t i = 0;
        while (i < n && (i == skip || !divides(bs[i].p.t[0].m, a.m)))
            i++;
        if (i == n) {
            if (r.n == TERM_CAP)
                abort();
            r.t[r.n++] = a;
        } else {
            MP b = bs[i].p;
            Term x = b.t[0];
            Mono m = mono(a.m, x.m, 1);
            sugar = max(sugar, bs[i].sugar + degree(m));
            p = merge(p, shift(tail(b), m, qneg((const Q[]){qdiv(&(a.q), &(x.q))})));
        }
    }
    return (Entry){r, sugar};
}
#define ROW_CAP 128
#define JOB_CAP 4096
typedef struct {
    size_t rows, pending;
    Entry bs[ROW_CAP];
    Job qs[JOB_CAP];
    bool done[ROW_CAP][ROW_CAP];
} State;
static void install(State *s, MP p, int sugar) {
    size_t j = s->rows;
    if (j == ROW_CAP || s->pending + j > JOB_CAP)
        abort();
    s->bs[s->rows++] = (Entry){prim_mp(p), sugar};
    Mono b = p.t[0].m;
    for (size_t i = 0; i < j; i++) {
        Mono a = s->bs[i].p.t[0].m, m = mono(a, b, 2);
        int h = degree(m) + max(s->bs[i].sugar - degree(a), sugar - degree(b));
        size_t k = s->pending;
        while (k && s->qs[k - 1].sugar > h) {
            s->qs[k] = s->qs[k - 1];
            k--;
        }
        s->qs[k] = (Job){i, j, h, m};
        s->pending++;
    }
}
static bool criterion(const State *s, Job j, Mono a, Mono b) {
    if (degree(a) + degree(b) == degree(j.m))
        return true;
    for (size_t k = 0; k < s->rows; k++)
        if (k != j.i && k != j.j && s->done[k][j.i] && s->done[k][j.j] && divides(s->bs[k].p.t[0].m, j.m))
            return true;
    return false;
}
static MP spoly(MP x, MP y, Mono m) {
    Term a = x.t[0], b = y.t[0];
    Z d = gcdz(&(a.q.n), &(b.q.n));
    return prim_mp(
        merge(shift(tail(x), mono(m, a.m, 1), qz((const Z[]){zd(&(b.q.n), &d)})),
              shift(tail(y), mono(m, b.m, 1), qz((const Z[]){zd((const Z[]){neg(&(a.q.n))}, &d)}))));
}
static int term_cmp(const void *a, const void *b) {
    return order(((const Term *)b)->m, ((const Term *)a)->m);
}
static int poly_cmp(const void *a, const void *b) { return term_cmp(((const MP *)a)->t, ((const MP *)b)->t); }
static bool subsumed(const State *s, size_t i) {
    Mono a = s->bs[i].p.t[0].m;
    for (size_t j = 0; j < s->rows; j++) {
        Mono b = s->bs[j].p.t[0].m;
        if (j != i && divides(b, a) && (j < i || order(a, b) != 0))
            return true;
    }
    return false;
}
static size_t interreduce(const State *s, MP *out) {
    Entry *ms = alloc(s->rows, sizeof(*ms));
    size_t n = 0;
    for (size_t i = 0; i < s->rows; i++)
        if (!subsumed(s, i))
            ms[n++] = s->bs[i];
    for (size_t i = 0; i < n; i++) {
        MP p = normal(ms[i].p, ms, n, i, ms[i].sugar).p;
        Q c = p.t[0].q;
        for (size_t j = 0; j < p.n; j++)
            p.t[j].q = qdiv(&(p.t[j].q), &c);
        out[i] = p;
    }
    qsort(out, n, sizeof(*out), poly_cmp);
    return n;
}
static size_t basis(MP *gs, size_t n, MP *out) {
    State *s = alloc(1, sizeof(*s));
    memset(s, 0, sizeof(*s));
    for (size_t i = 0; i < n; i++) {
        MP f = gs[i];
        qsort(f.t, f.n, sizeof(Term), term_cmp);
        int sugar = 0;
        for (size_t k = 0; k < f.n; k++)
            sugar = max(sugar, degree(f.t[k].m));
        install(s, f, sugar);
    }
    while (s->pending) {
        Job j = s->qs[0];
        s->pending--;
        memmove(s->qs, s->qs + 1, s->pending * sizeof(Job));
        MP x = s->bs[j.i].p, y = s->bs[j.j].p;
        bool skip = criterion(s, j, x.t[0].m, y.t[0].m);
        s->done[j.i][j.j] = true;
        s->done[j.j][j.i] = true;
        if (skip)
            continue;
        Entry r = normal(spoly(x, y, j.m), s->bs, s->rows, SIZE_MAX, j.sugar);
        if (!r.p.n)
            continue;
        if (!degree(r.p.t[0].m)) {
            r.p.t[0].q = qi(1);
            out[0] = r.p;
            return 1;
        }
        install(s, r.p, r.sugar);
    }
    return interreduce(s, out);
}
static MP row(const char *s, size_t n) {
    MP p = mp(8);
    while (*s) {
        if (p.n == 8)
            abort();
        Mono m = {{0, 0, 0, 0}};
        for (size_t i = 0; i < n; i++) {
            if (*s < '0' || *s > '9')
                abort();
            m.v[i] = *s++ - '0';
        }
        if (*s++ != ':')
            abort();
        char *end;
        int64_t c = strtoll(s, &end, 10);
        p.t[p.n++] = (Term){m, qi(c)};
        s = *end == ' ' ? end + 1 : end;
    }
    return p;
}
static int64_t groebner(void) {
    const char *fx[3][4] = {
        {"1000:1 0100:1 0010:1 0001:1", "1100:1 0110:1 1001:1 0011:1", "1110:1 1101:1 1011:1 0111:1",
         "1111:1 0000:-1"},
        {"1000:1 0100:2 0010:2 0001:2 0000:-1", "2000:1 0200:2 0020:2 0002:2 1000:-1",
         "1100:2 0110:2 0011:2 0100:-1", "0200:1 1010:2 0101:2 0010:-1"},
        {"20:1 02:1 00:-1", "20:2 11:1 02:3 00:-2", NULL, NULL},
    };
    int64_t h = 17;
    for (size_t k = 0; k < 3; k++) {
        lex = k == 2;
        size_t d = lex ? 2 : 4;
        MP gs[4], bs[ROW_CAP];
        for (size_t i = 0; i < d; i++)
            gs[i] = row(fx[k][i], d);
        size_t n = basis(gs, d, bs);
        h = mix(h, (int64_t)n);
        for (size_t i = 0; i < n; i++) {
            MP p = bs[i];
            h = mix(h, (int64_t)p.n);
            for (size_t j = 0; j < p.n; j++) {
                for (size_t q = 0; q < d; q++)
                    h = mix(h, p.t[j].m.v[q]);
                h = dq(h, &(p.t[j].q));
            }
        }
        clear_allocations();
    }
    return h;
}
static int64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t))
        abort();
    return (int64_t)t.tv_sec * INT64_C(1000000000) + t.tv_nsec;
}
int main(void) {
    int64_t t0 = ns(), a = sturm(), t1 = ns(), b = gcd_resultant(), t2 = ns(), c = groebner(), t3 = ns();
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n", t1 - t0, t2 - t1,
           t3 - t2, a, b, c);
    return 0;
}
