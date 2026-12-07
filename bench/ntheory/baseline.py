"""Matched wheel, Lehmer and Brent reference using native CPython integers."""
import math
import sys
from array import array
from time import perf_counter_ns

WHEEL = (1, 7, 11, 13, 17, 19, 23, 29)
MASK = tuple((1 << WHEEL.index(r)) if r in WHEEL else 0 for r in range(30))
BOUND, PERIOD = 500_000, 30_030


def base_primes(n):
    odd = bytearray(n // 2 + 1)
    for p in range(3, math.isqrt(n) + 1, 2):
        if not odd[p // 2]:
            start = p * p // 2
            odd[start::p] = b"\1" * ((len(odd) - 1 - start) // p + 1)
    count = 1 + odd[:(n + 1) // 2].count(0) - 1
    primes = array('i', [2]) * count
    k = 1
    for i in range(1, (n + 1) // 2):
        if not odd[i]:
            primes[k] = 2 * i + 1
            k += 1
    return primes


def sieve_pass(n, ps, out):
    pos, end = 3, n // 30 + 1
    if out is not None:
        out[:3] = array('i', (2, 3, 5))
    for base in range(0, end, 4096):
        v = bytearray(min(4096, end - base))
        for p in ps[3:]:
            first = max(p, (base * 30 + p - 1) // p)
            for r in WHEEL:
                k = p * (first + (r - first) % 30)
                mask = MASK[k % 30]
                for j in range(k // 30 - base, len(v), p):
                    v[j] |= mask
        if base == 0:
            v[0] |= 1
        if base + len(v) == end:
            for k, r in enumerate(WHEEL):
                if (end - 1) * 30 + r > n:
                    v[-1] |= 1 << k
        if out is None:
            pos += sum(8 - x.bit_count() for x in v)
        else:
            for i, x in enumerate(v):
                if x != 255:
                    for k, r in enumerate(WHEEL):
                        if not x & (1 << k):
                            out[pos] = (base + i) * 30 + r
                            pos += 1
    return pos


def sieve(n):
    ps = base_primes(math.isqrt(n))
    out = array('i', [0]) * sieve_pass(n, ps, None)
    assert sieve_pass(n, ps, out) == len(out)
    return out


def cube(x):
    r = 1 << ((x.bit_length() + 2) // 3)
    while True:
        y = (2 * r + x // (r * r)) // 3
        if y >= r:
            return r
        r = y


def prime_pi(n):
    ps = base_primes(BOUND)
    pi = array('i', [0]) * (BOUND + 1)
    pos = 0
    next_p = ps[0]
    for k in range(2, BOUND + 1):
        if k == next_p:
            pos += 1
            next_p = ps[pos] if pos < len(ps) else -1
        pi[k] = pos
    ph = array('i', range(PERIOD)) + array('i', [0]) * (6 * PERIOD)
    for a in range(1, 7):
        b, p = (a - 1) * PERIOD, ps[a - 1]
        for x in range(PERIOD):
            ph[b + PERIOD + x] = ph[b + x] - ph[b + x // p]

    def phi(x, a):
        if x <= 1 or a == 0:
            return x
        if a <= 6:
            b = a * PERIOD
            d, r = divmod(x, PERIOD)
            return d * ph[b + PERIOD - 1] + ph[b + r]
        p = ps[a - 1]
        if x <= p:
            return 1
        if x <= BOUND and x < p * p:
            return pi[x] - a + 1
        return phi(x, a - 1) - phi(x // p, a - 1)

    def lehmer(x):
        if x <= BOUND:
            return pi[x]
        r = math.isqrt(x)
        a, b, c = pi[math.isqrt(r)], pi[r], pi[cube(x)]
        out = phi(x, a) + (b + a - 2) * (b - a + 1) // 2
        for i in range(a, b):
            w = x // ps[i]
            out -= lehmer(w)
            if i < c:
                for j in range(i, pi[math.isqrt(w)]):
                    out -= lehmer(w // ps[j]) - j
        return out

    return lehmer(n)


def rho(n, seed):
    y, c, span, fuel = (seed + 1) % n, (2 * seed + 1) % n, 1, 131072
    while span < fuel:
        x = y
        for _ in range(span):
            y = (y*y+c) % n
        fuel -= span
        left = span
        while left and fuel:
            k = min(left, fuel, 64)
            saved, q = y, 1
            for _ in range(k):
                y = (y*y+c) % n
                q = q * abs(x-y) % n
            fuel -= k
            left -= k
            d = math.gcd(q, n)
            if d == n:
                for _ in range(min(k, fuel)):
                    saved = (saved*saved+c) % n
                    d = math.gcd(x-saved, n)
                    if d == n:
                        return 0
                    if d > 1:
                        return d
                return 0
            if d > 1:
                return d
        span *= 2
    return 0


def factors(n, leaves):
    if n > 1 and n in leaves:
        return n
    for seed in range(1, 17):
        d = rho(n, seed)
        if 1 < d < n and n % d == 0:
            return factors(d, leaves) + factors(n // d, leaves)
    raise ValueError(f'unsplit composite {n}')


def main(path):
    with open(path, encoding='ascii') as stream:
        rows = [tuple(map(int, s.split())) for s in stream]
    assert len(rows) == 200 and all(n == a*b*c for n, a, b, c in rows)
    t = perf_counter_ns()
    ps = sieve(10_000_000)
    a = perf_counter_ns() - t
    check = f'{len(ps)}:{sum(ps)}'
    t = perf_counter_ns()
    pi = prime_pi(10**9)
    b = perf_counter_ns() - t
    t = perf_counter_ns()
    out = sum(factors(n, (p, q, r)) for n, p, q, r in rows)
    c = perf_counter_ns() - t
    print(a, b, c, check, pi, out)


if __name__ == '__main__':
    main(sys.argv[1])
