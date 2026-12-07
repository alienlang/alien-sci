"""Independent exact benchmark reference. All arithmetic uses Python int/Fraction."""
from fractions import Fraction as Q
from math import gcd, lcm
from time import perf_counter_ns

MOD = 2147483647


def mix(h, n):
    return (h * 1009 + n) % MOD


def digest_rat(h, q):
    return mix(mix(h, q.numerator), q.denominator)


def primitive(a):
    content = gcd(*a)
    return [x // content for x in a] if content > 1 else a


def strip(a):
    i = 0
    while i < len(a) and a[i] == 0:
        i += 1
    return a[i:]


def prem(a, b, signed_primitive=False):
    power = len(a) - len(b) + 1
    while a and len(a) >= len(b):
        u, v = b[0], a[0]
        if signed_primitive:
            g = gcd(u, v)
            u, v = abs(u) // g, (v if u > 0 else -v) // g
        row = [u * x - (v * b[i] if i < len(b) else 0) for i, x in enumerate(a) if i]
        a = strip(row)
        if signed_primitive:
            a = primitive(a)
        power -= 1
    if a and not signed_primitive:
        a = [x * b[0] ** power for x in a]
    return a


def subres_gcd(a, b):
    a, b = primitive(a), primitive(b)
    if len(a) < len(b):
        a, b = b, a
    if not b:
        return a
    if len(b) == 1:
        return [1]
    jump = len(a) - len(b)
    h = prem(a, b)
    if jump % 2 == 0:
        h = [-x for x in h]
    a, b, lc, psi = b, h, b[0], -b[0] ** jump
    while b:
        if len(b) == 1:
            return [1]
        jump = len(a) - len(b)
        h = prem(a, b)
        if not h:
            return primitive(b)
        beta = -lc * psi ** jump
        h = [x // beta for x in h]
        lc = b[0]
        psi = (-lc) ** jump // psi ** (jump - 1)
        a, b = b, h
    return primitive(a)


def sylvester(a, b):
    m, n = len(a) - 1, len(b) - 1
    k = m + n
    rows = [[0] * i + a + [0] * (n - i - 1) for i in range(n)]
    rows += [[0] * i + b + [0] * (m - i - 1) for i in range(m)]
    prev, sign = 1, 1
    for i in range(k - 1):
        if rows[i][i] == 0:
            pivot = next((j for j in range(i + 1, k) if rows[j][i] != 0), None)
            if pivot is None:
                return 0
            rows[i], rows[pivot] = rows[pivot], rows[i]
            sign = -sign
        for j in range(i + 1, k):
            for l in range(i + 1, k):
                rows[j][l] = (rows[i][i] * rows[j][l] - rows[j][i] * rows[i][l]) // prev
        prev = rows[i][i]
    return sign * rows[-1][-1] if k else 1


def derivative(a):
    return [x * (len(a) - i - 1) for i, x in enumerate(a[:-1])]


def quotient(a, b):
    a = list(a)
    out = []
    for i in range(len(a) - len(b) + 1):
        x = Q(a[i], b[0])
        out.append(x)
        for j in range(1, len(b)):
            a[i + j] -= x * b[j]
    scale = lcm(*(x.denominator for x in out))
    return primitive([x.numerator * (scale // x.denominator) for x in out])


def chain(f):
    g = subres_gcd(f, derivative(f))
    a = quotient(f, g)
    b = primitive(derivative(a))
    out = [a, b]
    while b:
        c = [-x for x in prem(a, b, True)]
        if not c:
            break
        out.append(c)
        a, b = b, c
    return out


def sample(seq, x):
    n, d = x.numerator, x.denominator
    prev = changes = 0
    root = False
    for i, poly in enumerate(seq):
        acc, dp = poly[0], d
        for c in poly[1:]:
            acc = acc * n + c * dp
            dp *= d
        s = (acc > 0) - (acc < 0)
        if i == 0:
            root = s == 0
        if s:
            changes += prev != 0 and s != prev
            prev = s
    return changes, root


def open_count(a, b):
    return a[0] - b[0] - int(b[1])


def sample_infinity(seq, negative):
    prev = changes = 0
    for p in seq:
        s = 1 if p[0] > 0 else -1
        if negative and (len(p) - 1) % 2:
            s = -s
        changes += prev != 0 and s != prev
        prev = s
    return changes, False


def isolate(f):
    seq = chain(f)
    head = seq[0]
    bound = 2 + max(abs(x) // abs(head[0]) for x in head[1:])
    lo, hi = Q(-bound), Q(bound)
    todo = [(lo, hi, sample_infinity(seq, True), sample_infinity(seq, False), True, True)]
    out = []
    while todo:
        lo, hi, a, b, trim_lo, trim_hi = todo.pop()
        count = open_count(a, b)
        if trim_lo and trim_hi and count in (1, -1):
            out.append((lo, hi))
        elif count > 0:
            mid = (lo + hi) / 2
            s = sample(seq, mid)
            one = count == 1
            if open_count(s, b) > 0:
                todo.append((mid, hi, s, b, one, trim_hi))
            if s[1]:
                todo.append((mid, mid, s, s, True, True))
            if open_count(a, s) > 0:
                todo.append((lo, mid, a, s, trim_lo, one))
    return out


def refine(f, lo, hi):
    seq = chain(f)
    a, b = sample(seq, lo), sample(seq, hi)
    assert a[0] - b[0] + int(a[1]) == 1
    if a[1]:
        return lo, lo
    if b[1]:
        return hi, hi
    target = Q(1, 1 << 64)
    while hi - lo > target:
        mid = (lo + hi) / 2
        s = sample(seq, mid)
        if s[1]:
            return mid, mid
        if open_count(a, s) == 1:
            hi = mid
        else:
            lo, a = mid, s
    return lo, hi


def sturm():
    wilkinson = [1]
    for n in range(20, 0, -1):
        wilkinson = [a - n * b for a, b in zip(wilkinson + [0], [0] + wilkinson)]
    h = 17
    for f in (wilkinson, [1, 0, 0, 0, 0, 0, 0, 0, -10000, 200, -1]):
        ivs = isolate(f)
        h = mix(h, len(ivs))
        for lo, hi in ivs:
            a, b = refine(f, lo, hi)
            h = digest_rat(digest_rat(h, a), b)
    return h


def coeffs(seed):
    a = []
    for i in range(21):
        seed = (seed * 48271 + 19) % MOD
        c = seed % 19 - 9
        a.append(1 if i == 0 and c == 0 else c)
    return a


def gcd_resultant():
    h = 17
    for i in range(100):
        a, b = coeffs(i + 1), coeffs(i + 200)
        c = subres_gcd(a, b)
        h = mix(h, len(c))
        for x in reversed(c):
            h = digest_rat(h, Q(x, c[0]))
        h = digest_rat(h, sylvester(a, b))
    return h


def mono_key(a, lex):
    return a if lex else (sum(a),) + tuple(-x for x in reversed(a))


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def merge(a, b, lex):
    out = []
    i = j = 0
    while i < len(a) and j < len(b):
        x, y = a[i], b[j]
        if x[0] == y[0]:
            c = x[1] + y[1]
            if c:
                out.append((x[0], c))
            i += 1
            j += 1
        elif mono_key(x[0], lex) > mono_key(y[0], lex):
            out.append(x)
            i += 1
        else:
            out.append(y)
            j += 1
    return out + a[i:] + b[j:]


def translate(a, m, c):
    return [(tuple(x + y for x, y in zip(n, m)), c * q) for n, q in a]


def primitive_mp(a):
    if not a:
        return a
    scale = lcm(*(q.denominator for _, q in a))
    zs = primitive([q.numerator * (scale // q.denominator) for _, q in a])
    return [(m, Q(z)) for (m, _), z in zip(a, zs)]


def normal(a, rows, lex, sugar, skip=-1):
    rem = []
    while a:
        (m, c), a = a[0], a[1:]
        for i, (b, s) in enumerate(rows):
            n, d = b[0]
            if i != skip and divides(n, m):
                delta = tuple(x - y for x, y in zip(m, n))
                sugar = max(sugar, s + sum(delta))
                a = merge(a, translate(b[1:], delta, -c / d), lex)
                break
        else:
            rem.append((m, c))
    return rem, sugar


def basis(gens, lex):
    rows, jobs, done = [], [], set()

    def install(a, sugar):
        j = len(rows)
        rows.append((primitive_mp(a), sugar))
        y = a[0][0]
        for i, (b, s) in enumerate(rows[:-1]):
            x = b[0][0]
            m = tuple(max(a, b) for a, b in zip(x, y))
            h = max(s + sum(m) - sum(x), sugar + sum(m) - sum(y))
            at = next((k for k, job in enumerate(jobs) if job[0] > h), len(jobs))
            jobs.insert(at, (h, i, j, m))

    for a in gens:
        f = sorted(((m, Q(c)) for m, c in a), key=lambda t: mono_key(t[0], lex), reverse=True)
        install(f, max(sum(m) for m, _ in f))
    while jobs:
        sug, i, j, m = jobs.pop(0)
        x, y = rows[i][0], rows[j][0]
        a, u = x[0]
        b, v = y[0]
        product = sum(a) + sum(b) == sum(m)
        chain_ok = any(k != i and k != j and tuple(sorted((i, k))) in done and tuple(sorted((j, k))) in done
                       and divides(f[0][0], m) for k, (f, _) in enumerate(rows))
        done.add((i, j))
        if product or chain_ok:
            continue
        d = gcd(u.numerator, v.numerator)
        alpha = tuple(x - y for x, y in zip(m, a))
        beta = tuple(x - y for x, y in zip(m, b))
        sp = merge(translate(x[1:], alpha, Q(v.numerator // d)), translate(y[1:], beta, Q(-u.numerator // d)), lex)
        rem, sugar = normal(primitive_mp(sp), rows, lex, sug)
        if rem:
            if sum(rem[0][0]) == 0:
                return [[(rem[0][0], Q(1))]]
            install(rem, sugar)
    minimal = []
    for i, (a, s) in enumerate(rows):
        m = a[0][0]
        if not any(j != i and divides(b[0][0], m) and (j < i or b[0][0] != m) for j, (b, _) in enumerate(rows)):
            minimal.append((a, s))
    out = []
    for i, (a, s) in enumerate(minimal):
        rem, _ = normal(a, minimal, lex, s, i)
        out.append([(m, c / rem[0][1]) for m, c in rem])
    return sorted(out, key=lambda f: mono_key(f[0][0], lex), reverse=True)


def fixtures():
    def row(s):
        return [(tuple(map(int, m)), int(c)) for term in s.split() for m, c in (term.split(':'),)]
    return (
        ([row(s) for s in ('1000:1 0100:1 0010:1 0001:1', '1100:1 0110:1 1001:1 0011:1',
                           '1110:1 1101:1 1011:1 0111:1', '1111:1 0000:-1')], False),
        ([row(s) for s in ('1000:1 0100:2 0010:2 0001:2 0000:-1', '2000:1 0200:2 0020:2 0002:2 1000:-1',
                           '1100:2 0110:2 0011:2 0100:-1', '0200:1 1010:2 0101:2 0010:-1')], False),
        ([row(s) for s in ('20:1 02:1 00:-1', '20:2 11:1 02:3 00:-2')], True),
    )


def groebner():
    h = 17
    for gens, lex in fixtures():
        bs = basis(gens, lex)
        h = mix(h, len(bs))
        for terms in bs:
            h = mix(h, len(terms))
            for m, q in terms:
                for e in m:
                    h = mix(h, e)
                h = digest_rat(h, q)
    return h


if __name__ == '__main__':
    times, sums = [], []
    for f in (sturm, gcd_resultant, groebner):
        start = perf_counter_ns()
        sums.append(f())
        times.append(perf_counter_ns() - start)
    print(*times, *sums)
