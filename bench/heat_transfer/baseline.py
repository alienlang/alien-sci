"""NumPy sweeps and elimination with the same algorithm as the scalar thermal arms."""
import math
import sys
from time import perf_counter_ns

import numpy as np

N, S = 64, 32


def mix(h, x):
    return (65599 * h + int(0.5 + 1e6 * (x + 10000.0))) % 1000000007


def sweep(u, out, rhs, inv, up, r, prev):
    # Batch independent lines, with identical forward/backward tridiagonal factors.
    rhs[:, :] = u
    rhs[0, :] += r * ((0.0 - u[0, :]) + (u[1, :] - u[0, :]))
    rhs[-1, :] += r * ((u[-2, :] - u[-1, :]) + (0.0 - u[-1, :]))
    rhs[1:-1, :] += r * ((u[:-2, :] - u[1:-1, :]) + (u[2:, :] - u[1:-1, :]))
    prev.fill(0.0)
    for i in range(N):
        out[i, :] = inv[i] * (rhs[:, i] + r * prev)
        prev = out[i, :]
    prev = np.zeros(N, dtype=np.float64)
    for i in range(N - 1, -1, -1):
        out[i, :] += up[i] * prev
        prev = out[i, :]


def adi():
    u = ((np.arange(N * N, dtype=np.int64) % 97 + 1) / 97.0).reshape(N, N)
    v, rhs = np.empty_like(u), np.empty_like(u)
    scratch = np.empty(N, dtype=np.float64)
    inv, up = np.empty(N, dtype=np.float64), np.empty(N, dtype=np.float64)
    dx = 1.0 / (N + 1)
    r, p = (0.5 * 0.000035 / dx) / dx, 0.0
    for i in range(N):
        inv[i] = 1.0 / (1.0 + r * (2.0 - p))
        p = up[i] = r * inv[i]
    for _ in range(200):
        sweep(u, v, rhs, inv, up, r, scratch)
        sweep(v, u, rhs, inv, up, r, scratch)
    h = 0
    for x in u.ravel():
        h = mix(h, x)
    return h


def enclosure(k, h):
    f = 1.0 / (S - 1)
    off = 0.0
    for _ in range(S - 1):
        off += f
    ids = np.arange(S, dtype=np.int64)
    fixed = (ids % 5) != 0
    t = 285.0 + (ids * 17 + k * 7) % 43
    eps = 0.55 + 0.025 * (ids % 11)
    z = t * t
    e = np.where(fixed, eps, 0.0)
    w = np.empty((S, S + 1), dtype=np.float64)
    w[:, :S] = (-(1.0 - e) * f)[:, None]
    w[ids, ids] = e + (1.0 - e) * off
    watts = 0.5 * ((ids + k) % 13 - 6)
    w[:, S] = np.where(fixed, e * ((5.670374419e-8 * z) * z), watts)
    for a in range(S):
        factor = w[a + 1:, a] / w[a, a]
        w[a + 1:, a + 1:] -= factor[:, None] * w[a, a + 1:]
    j = np.empty(S, dtype=np.float64)
    for i in range(S - 1, -1, -1):
        v = float(w[i, S])
        for a in range(i + 1, S):
            v -= float(w[i, a]) * float(j[a])
        j[i] = v / w[i, i]
    q = (f * (j[:, None] - j[None, :])).sum(axis=1)
    t[~fixed] = np.sqrt(np.sqrt(j[~fixed] + (1.0 - eps[~fixed]) * (watts[~fixed] / eps[~fixed]))) / 0.015431314912411889
    for vec in (j, q, t):
        for x in vec:
            h = mix(h, x)
    return h


def em(x):
    return -math.expm1(-x)


def loss(x):
    return -math.log1p(-x)


def cross(a, b):
    if b == 0.0:
        return em(a)
    pa, pb = a * math.exp(-a), math.exp(-b)
    ca, cb, total, corr = em(a), em(b) / b, 0.0, 0.0
    end = int(18.0 + (b + 12.0 * math.sqrt(b + 1.0)))
    for i in range(end):
        if ca <= 0.0 or cb <= 0.0:
            break
        d = ca * cb - corr
        v = total + d
        corr = (v - total) - d
        total = v
        ca -= pa
        cb -= pb
        pa *= a / (i + 2.0)
        pb *= b / (i + 2.0)
    return total


def effectiveness(kind, n, c):
    if c == 0.0:
        return em(n)
    if kind == 0:
        d = 1.0 - c
        if d == 0.0:
            return n / (1.0 + n)
        z = em(n * d) / d
        return z / (1.0 + c * z)
    if kind == 1:
        return em(n * (1.0 + c)) / (1.0 + c)
    if kind == 2:
        d = math.sqrt(1.0 + c * c)
        z = em(n * d)
        return 2.0 * z / ((1.0 + c) * z + d * (2.0 - z))
    if kind == 3:
        return cross(n, n * c)
    if kind == 4:
        return em(c * em(n)) / c
    return em(em(c * n) / c)


def cross_inverse(e, c):
    lo, hi = 0.0, 2.0 * e
    while True:
        y = cross(hi, hi * c)
        if y == e:
            return hi
        if y > e:
            break
        if hi == 512.0:
            return -1.0
        lo, hi = hi, min(512.0, 2.0 * hi)
    for left in range(60, -1, -1):
        x = 0.5 * (lo + hi)
        y = cross(x, x * c)
        if left == 0 or x == lo or x == hi or y == e:
            return x
        if y < e:
            lo = x
        else:
            hi = x
    raise AssertionError("unreachable")


def inverse(kind, e, c):
    if c == 0.0:
        return loss(e)
    if kind == 0:
        a, d = e / (1.0 - c * e), 1.0 - c
        return a if d == 0.0 else loss(a * d) / d
    if kind == 1:
        return loss(e * (1.0 + c)) / (1.0 + c)
    if kind == 2:
        d = math.sqrt(1.0 + c * c)
        z = 2.0 - e * ((1.0 + c) - d)
        return loss((2.0 * (e * d)) / z) / d
    if kind == 3:
        return cross_inverse(e, c)
    if kind == 4:
        return loss(loss(c * e) / c)
    return loss(c * loss(e)) / c


def planck(lt):
    x, scale = 14387.768775039337 / lt, 0.15398973382026504
    if x <= 1.0:
        z = x * x
        b = -1.784042261222412e-14 + z * 4.088600979179926e-16
        c = -3.522793425791662e-11 + z * (7.872080312167458e-13 + z * b)
        d = -7.515632515632516e-8 + z * (1.6059043836821615e-9 + z * c)
        e = -0.0001984126984126984 + z * (3.6743092298647854e-6 + z * d)
        return 1.0 - scale * ((z * x) * ((0.3333333333333333 - 0.125 * x) + z * (0.016666666666666666 + z * e)))
    e = math.exp(-x)
    en, total, corr = e, 0.0, 0.0
    for i in range(1, 65):
        f = float(i)
        ff, z = f * f, x * f
        p = 6.0 + z * (6.0 + z * (3.0 + z))
        v = en * p / (ff * ff)
        d = v - corr
        w = total + d
        corr = (w - total) - d
        total = w
        if v < 2.0e-18:
            break
        en *= e
    return scale * total


def rating(i, h):
    kind, c = i % 6, (0.0, 0.25, 0.5, 0.999999, 1.0)[i % 5]
    n = (i % 471 + 1) / 400.0
    e = effectiveness(kind, n, c)
    return mix(mix(mix(h, e), inverse(kind, e, c)), planck(1900.0 + i * 17 % 21000))


def work(w):
    if w == 'adi':
        return adi()
    h = 0
    if w == 'radiosity':
        for i in range(100):
            h = enclosure(i, h)
    elif w == 'rating':
        for i in range(20000):
            h = rating(i, h)
    else:
        raise ValueError('unknown workload')
    return h


if __name__ == '__main__':
    w = sys.argv[1]
    warm = work(w)
    start = perf_counter_ns()
    check = work(w)
    elapsed = perf_counter_ns() - start
    if warm != check:
        raise AssertionError('checksum changed after warmup')
    print(w, elapsed, check)
