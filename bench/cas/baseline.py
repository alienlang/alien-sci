"""bench/cas/baseline.py -- Python arm of the exact-arithmetic and CAS benchmark (decimal, fractions, sympy).

Usage: python3 baseline.py <w1|w2|w3|w4> [reps]
Mirrors bench/cas/bench_cas.aln operation for operation and prints the same result lines and kernel_ns=<best>.
w4 needs sympy (prints SKIP without it).
"""
import sys
import time
from decimal import Context, Decimal, ROUND_HALF_EVEN, localcontext
from fractions import Fraction

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def price_text(i):
    cents = (i * 31) % 100
    return "%d.%02d" % ((i * 7919) % 100000, cents)


def w1():
    c = Context(prec=28, rounding=ROUND_HALF_EVEN)
    rate, cent, three = Decimal("0.0825"), Decimal("0.01"), Decimal(3)
    total = Decimal(0)
    share = Decimal(0)
    for i in range(71429):
        price = c.create_decimal(price_text(i))
        qty = Decimal(i % 50 + 1)
        line = c.multiply(price, qty)
        tax = c.quantize(c.multiply(line, rate), cent)
        share = c.divide(c.add(line, tax), three)
        total = c.add(total, c.quantize(share, cent))
    return "W1 total=%s last=%s" % (total, share)


def w2():
    c = Context(prec=50, rounding=ROUND_HALF_EVEN)
    den = Decimal(997)
    acc = Decimal(0)
    for k in range(1, 3335):
        x = c.divide(Decimal(k), den)
        acc = c.add(acc, c.sqrt(x))
        acc = c.add(acc, c.exp(x))
        acc = c.add(acc, c.ln(x))
    return "W2 total=%s" % acc


def solve(a, b):
    n = len(a)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for col in range(n):
        p = next(r for r in range(col, n) if m[r][col] != 0)
        m[col], m[p] = m[p], m[col]
        piv = m[col][col]
        m[col] = [v / piv for v in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0:
                f = m[r][col]
                m[r] = [m[r][k] - f * m[col][k] for k in range(n + 1)]
    return [m[i][n] for i in range(n)]


def det(a):
    n = len(a)
    m = [row[:] for row in a]
    d = Fraction(1)
    for col in range(n):
        p = next(r for r in range(col, n) if m[r][col] != 0)
        if p != col:
            m[col], m[p] = m[p], m[col]
            d = -d
        d *= m[col][col]
        for r in range(col + 1, n):
            f = m[r][col] / m[col][col]
            m[r] = [m[r][k] - f * m[col][k] for k in range(n)]
    return d


def w3():
    h = [[Fraction(1, i + j + 1) for j in range(12)] for i in range(12)]
    xs = [Fraction(k) for k in range(1, 13)]
    b = [sum(h[i][j] * xs[j] for j in range(12)) for i in range(12)]
    sol = None
    for _ in range(20):
        sol = solve(h, b)
    dh = det(h)
    sn = sd = 0
    base, scale = 31415926535897932384626433832795, 10 ** 31
    for i in range(1, 10001):
        g = Fraction(base + i * 1000003, scale + i).limit_denominator(1000000 + i)
        sn += g.numerator
        sd += g.denominator
    return "W3 x=%s det=%s ld-num=%d ld-den=%d" % (" ".join(str(v) for v in sol), dh, sn, sd)


def w4():
    try:
        import sympy as sp
    except ImportError:
        return None
    sp.core.cache.clear_cache()  # every repetition starts cold, like the other arms
    x = sp.Symbol("x")
    c10 = Context(prec=10, rounding=ROUND_HALF_EVEN)
    items = []
    for k in range(1, 9):
        f = (x ** 2 + k * x + 1) ** 3 * sp.sin(k * x) + sp.exp(x) / (x + k)
        d6 = sp.expand(sp.diff(f, x, 6))
        val = Decimal(str(sp.N(d6.subs(x, sp.Rational(1, 2)), 30)))
        g = sp.gcd(sp.expand((x + k) ** 5 * (x - 1) ** 3), sp.expand((x + k) ** 2 * (x + 2) ** 4))
        coeffs = list(reversed(sp.Poly(sp.monic(g, x), x).all_coeffs()))
        items.append("k=%d d6(1/2)=%s gcd=%s" % (k, c10.create_decimal(val), " ".join(str(v) for v in coeffs)))
    return "W4 " + "; ".join(items)


def main():
    w = sys.argv[1] if len(sys.argv) > 1 else "w1"
    reps = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    fn = {"w1": w1, "w2": w2, "w3": w3, "w4": w4}[w]
    best, out = None, None
    for _ in range(reps):
        t0 = time.perf_counter_ns()
        out = fn()
        dt = time.perf_counter_ns() - t0
        best = dt if best is None or dt < best else best
    if out is None:
        print("SKIP sympy not available")
        return
    print(out)
    print("kernel_ns=%d" % best)


if __name__ == "__main__":
    main()
