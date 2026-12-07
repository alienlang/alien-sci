/* Self-contained signed BigInt for the fixed exact-CAS benchmark corpus.
 * Base 2^64, with a 128-bit intermediate and a checked 4096-bit ceiling.
 * Only the n active lanes are read, published, or initialized by arithmetic.
 */
#ifndef CAS_BENCH_BIGINT_H
#define CAS_BENCH_BIGINT_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define NL 64
#define BASE (((D)1) << 64)
typedef __uint128_t D;
typedef struct {
    uint64_t w[NL];
    size_t n;
    int sign;
} Z;
typedef struct {
    Z n, d;
} Q;

static Z z(int64_t i) {
    Z r;
    if (i)
        r.w[0] = i < 0 ? -(uint64_t)i : (uint64_t)i;
    r.n = i != 0;
    r.sign = (i > 0) - (i < 0);
    return r;
}
static void zset(Z *out, const Z *a) {
    if (out == a)
        return;
    out->n = a->n;
    out->sign = a->sign;
    memcpy(out->w, a->w, a->n * sizeof(a->w[0]));
}
static Z zcopy(const Z *a) {
    Z r;
    zset(&r, a);
    return r;
}
static void trim(Z *a, int s) {
    while (a->n && !a->w[a->n - 1])
        a->n--;
    a->sign = a->n ? s : 0;
}
static Z neg(const Z *a) {
    Z r = zcopy(a);
    r.sign = -a->sign;
    return r;
}
static Z absz(const Z *a) {
    Z r = zcopy(a);
    r.sign = a->n != 0;
    return r;
}
static int magcmp(const Z *a, const Z *b) {
    if (a->n != b->n)
        return a->n > b->n ? 1 : -1;
    for (size_t i = a->n; i--;)
        if (a->w[i] != b->w[i])
            return a->w[i] > b->w[i] ? 1 : -1;
    return 0;
}
static int cmp(const Z *a, const Z *b) {
    return a->sign == b->sign ? a->sign * magcmp(a, b) : a->sign - b->sign;
}
static void magadd(Z *out, const Z *a, const Z *b) {
    D carry = 0;
    size_t n = a->n > b->n ? a->n : b->n;
    for (size_t i = 0; i < n; i++) {
        D s = carry + (i < a->n ? a->w[i] : 0) + (i < b->n ? b->w[i] : 0);
        out->w[i] = (uint64_t)s;
        carry = s >> 64;
    }
    if (carry) {
        if (n == NL)
            abort();
        out->w[n++] = (uint64_t)carry;
    }
    out->n = n;
    trim(out, a->sign);
}
/* Requires |a| >= |b|, with a separate output. Borrow arithmetic is unsigned. */
static void magsub(Z *out, const Z *a, const Z *b, int sign) {
    D borrow = 0;
    for (size_t i = 0; i < a->n; i++) {
        D rhs = (D)(i < b->n ? b->w[i] : 0) + borrow;
        out->w[i] = (uint64_t)(a->w[i] - rhs);
        borrow = a->w[i] < rhs;
    }
    if (borrow)
        abort();
    out->n = a->n;
    trim(out, sign);
}
static void add_sign(Z *out, const Z *a, const Z *b, int bs) {
    if (!a->sign) {
        zset(out, b);
        out->sign = bs;
    } else if (!bs)
        zset(out, a);
    else if (a->sign == bs)
        magadd(out, a, b);
    else if (magcmp(a, b) >= 0)
        magsub(out, a, b, a->sign);
    else
        magsub(out, b, a, bs);
}
static Z add(const Z *a, const Z *b) {
    Z r;
    add_sign(&r, a, b, b->sign);
    return r;
}
static Z sub(const Z *a, const Z *b) {
    Z r;
    add_sign(&r, a, b, -b->sign);
    return r;
}
static bool one(const Z *a) { return a->sign == 1 && a->n == 1 && a->w[0] == 1; }
static void mul_into(Z *out, const Z *a, const Z *b) {
    if (!a->n || !b->n) {
        out->n = 0;
        out->sign = 0;
        return;
    }
    if (one(a)) {
        zset(out, b);
        return;
    }
    if (one(b)) {
        zset(out, a);
        return;
    }
    size_t len = a->n + b->n;
    if (len > NL)
        abort();
    memset(out->w, 0, b->n * sizeof(out->w[0]));
    for (size_t i = 0; i < a->n; i++) {
        D carry = 0;
        for (size_t j = 0; j < b->n; j++) {
            D v = (D)a->w[i] * b->w[j] + out->w[i + j] + carry;
            out->w[i + j] = (uint64_t)v;
            carry = v >> 64;
        }
        out->w[i + b->n] = (uint64_t)carry;
    }
    out->n = len;
    trim(out, a->sign * b->sign);
}
static Z mul(const Z *a, const Z *b) {
    Z r;
    mul_into(&r, a, b);
    return r;
}

/* Normalized Knuth division: one 64-bit quotient digit per iteration. */
static void divrem_into(Z *q, const Z *a, const Z *b, Z *remainder) {
    if (!b->n)
        abort();
    if (magcmp(a, b) < 0) {
        if (remainder)
            zset(remainder, a);
        q->n = 0;
        q->sign = 0;
        return;
    }
    if (b->n == 1) {
        uint64_t r = 0, v = b->w[0];
        for (size_t i = a->n; i--;) {
            if (!r) {
                q->w[i] = a->w[i] / v;
                r = a->w[i] % v;
            } else {
                D h = ((D)r << 64) | a->w[i];
                q->w[i] = (uint64_t)(h / v);
                r = (uint64_t)(h % v);
            }
        }
        q->n = a->n;
        if (remainder) {
            if (r)
                remainder->w[0] = r;
            remainder->n = r != 0;
            remainder->sign = r ? a->sign : 0;
        }
        trim(q, a->sign * b->sign);
        return;
    }
    uint64_t u[NL + 1], v[NL];
    size_t n = b->n;
    unsigned shift = (unsigned)__builtin_clzll(b->w[n - 1]);
    D carry = 0;
    for (size_t i = 0; i < a->n; i++) {
        D w = ((D)a->w[i] << shift) | carry;
        u[i] = (uint64_t)w;
        carry = w >> 64;
    }
    u[a->n] = (uint64_t)carry;
    carry = 0;
    for (size_t i = 0; i < n; i++) {
        D w = ((D)b->w[i] << shift) | carry;
        v[i] = (uint64_t)w;
        carry = w >> 64;
    }
    q->n = a->n - n + 1;
    for (size_t j = q->n; j--;) {
        uint64_t top = v[n - 1];
        D h = ((D)u[j + n] << 64) | u[j + n - 1];
        uint64_t digit = u[j + n] >= top ? UINT64_MAX : (uint64_t)(h / top);
        D rem = h - (D)digit * top;
        while (rem < BASE && (D)digit * v[n - 2] > ((rem << 64) | u[j + n - 2])) {
            digit--;
            rem += top;
        }
        D borrow = 0;
        carry = 0;
        for (size_t i = 0; i < n; i++) {
            D p = (D)digit * v[i] + carry;
            D rhs = (D)(uint64_t)p + borrow;
            uint64_t old = u[j + i];
            u[j + i] = (uint64_t)(old - rhs);
            borrow = old < rhs;
            carry = p >> 64;
        }
        D rhs = carry + borrow;
        bool negative = u[j + n] < rhs;
        u[j + n] = (uint64_t)(u[j + n] - rhs);
        if (negative) {
            digit--;
            carry = 0;
            for (size_t i = 0; i < n; i++) {
                carry += (D)u[j + i] + v[i];
                u[j + i] = (uint64_t)carry;
                carry >>= 64;
            }
            u[j + n] += (uint64_t)carry;
        }
        q->w[j] = digit;
    }
    if (remainder) {
        remainder->n = n;
        for (size_t i = 0; i < n; i++)
            remainder->w[i] = (uint64_t)((((D)u[i + 1] << 64) | u[i]) >> shift);
        trim(remainder, a->sign);
    }
    trim(q, a->sign * b->sign);
}
static void zd_into(Z *out, const Z *a, const Z *b) {
    if (one(b))
        zset(out, a);
    else
        divrem_into(out, a, b, NULL);
}
static Z zd(const Z *a, const Z *b) {
    Z r;
    zd_into(&r, a, b);
    return r;
}
static Z gcdz(const Z *a, const Z *b) {
    Z u = absz(a), v = absz(b), r, q;
    while (v.n) {
        if (one(&v))
            return v;
        divrem_into(&q, &u, &v, &r);
        zset(&u, &v);
        zset(&v, &r);
    }
    return u;
}
static Z power(const Z *base, size_t e) {
    Z a = zcopy(base), r = z(1);
    while (e) {
        if (e & 1u)
            r = mul(&r, &a);
        e >>= 1;
        if (e)
            a = mul(&a, &a);
    }
    return r;
}
static Z lcmz(const Z *a, const Z *b) {
    Z g = gcdz(a, b), u = zd(a, &g);
    return mul(&u, b);
}
static Q qz(const Z *n) { return (Q){zcopy(n), z(1)}; }
static Q qm(const Z *n, const Z *d) {
    if (!d->n)
        abort();
    if (one(d) || !n->n)
        return qz(n);
    Z g = gcdz(n, d), a = zd(n, &g), b = zd(d, &g);
    if (b.sign < 0) {
        a.sign = -a.sign;
        b.sign = -b.sign;
    }
    return (Q){a, b};
}
static Q qneg(const Q *a) { return (Q){neg(&a->n), zcopy(&a->d)}; }
static Q qadd(const Q *a, const Q *b) {
    Z g = gcdz(&a->d, &b->d), u = zd(&a->d, &g), v = zd(&b->d, &g);
    Z x = mul(&a->n, &v), y = mul(&b->n, &u), n = add(&x, &y), d = mul(&u, &b->d);
    return qm(&n, &d);
}
static Q qsub(const Q *a, const Q *b) {
    Q n = qneg(b);
    return qadd(a, &n);
}
static Q qmul(const Q *a, const Q *b) {
    Z g = gcdz(&a->n, &b->d), h = gcdz(&b->n, &a->d);
    Z n1 = zd(&a->n, &g), n2 = zd(&b->n, &h), d1 = zd(&a->d, &h), d2 = zd(&b->d, &g);
    return (Q){mul(&n1, &n2), mul(&d1, &d2)};
}
static Q qdiv(const Q *a, const Q *b) {
    if (!b->n.n)
        abort();
    Q inv = {zcopy(&b->d), zcopy(&b->n)};
    if (inv.d.sign < 0) {
        inv.n.sign = -inv.n.sign;
        inv.d.sign = -inv.d.sign;
    }
    return qmul(a, &inv);
}
static int qcmp(const Q *a, const Q *b) {
    Z x = mul(&a->n, &b->d), y = mul(&b->n, &a->d);
    return cmp(&x, &y);
}
#endif
