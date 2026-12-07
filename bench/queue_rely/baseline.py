"""Matched binary64 recurrences batched across independent cases with NumPy."""
import math
import sys
from time import perf_counter_ns

import numpy as np
from scipy.special import erfc


def add(x, total, correction):
    y = x - correction
    z = total + y
    return z, (z - total) - y


def erlang(c, a):
    b = np.ones_like(a)
    for j in range(1, int(c.max()) + 1):
        u = a * b
        b = np.where(j <= c, u / (j + u), b)
    return b


def staff(a):
    b = np.ones_like(a)
    out = np.zeros_like(a)
    for j in range(1, 202):
        pending = out == 0
        if not np.any(pending):
            return out
        u = a * b
        b = np.where(pending, u / (j + u), b)
        hit = (a < j) & pending
        # Evaluate Erlang-C only on stable, unfinished candidates.
        out[hit] = np.where(1 - j * b[hit] / ((j - a[hit]) + a[hit] * b[hit]) >= .8, j, 0)
    raise RuntimeError('staff budget exhausted')


def markov():
    i = np.arange(10000)
    c = 1 + i % 200
    k = c + 1 + i % 27
    a = (c - .25) * .75
    lam, mu = c * (.4 + (i % 7) * .27), 1.25
    lo, hi = np.zeros_like(k), k.copy()
    while np.any(lo < hi):
        mid = (lo + hi) // 2
        right = (lo < hi) & (lam > mu * np.minimum(mid + 1, c))
        hi = np.where(right, hi, mid)
        lo = np.where(right, mid + 1, lo)
    pi = np.zeros((int(k.max()) + 1, i.size))
    pi[lo, i] = 1
    for h in range(int(lo.max())):
        mask = (lo > h) & (pi[np.maximum(lo - h, 0), i] != 0)
        j = lo[mask] - h
        pi[j - 1, i[mask]] = pi[j, i[mask]] * (mu * np.minimum(j, c[mask]) / lam[mask])
    for h in range(int((k - lo).max())):
        mask = (lo + h < k) & (pi[np.minimum(lo + h, k), i] != 0)
        j = lo[mask] + h
        pi[j + 1, i[mask]] = pi[j, i[mask]] * (lam[mask] / (mu * np.minimum(j + 1, c[mask])))
    z = ez = l = el = lq = eq = busy = eb = t = et = np.zeros(i.size)
    for j, w in enumerate(pi):
        nz, ne = add(w, z, ez)
        z, ez = np.where(j <= k, nz, z), np.where(j <= k, ne, ez)
    pi /= z[None, :]
    for j, p in enumerate(pi):
        nl, ne = add(j * p, l, el)
        l, el = np.where(j <= k, nl, l), np.where(j <= k, ne, el)
        below, above = j < c, (j >= c) & (j <= k)
        nb, ne = add(j * p, busy, eb)
        busy, eb = np.where(below, nb, busy), np.where(below, ne, eb)
        nq, ne = add((j - c) * p, lq, eq)
        lq, eq = np.where(above, nq, lq), np.where(above, ne, eq)
        nt, ne = add(p, t, et)
        t, et = np.where(above, nt, t), np.where(above, ne, et)
    x = mu * (busy + c * t)
    b = erlang(c, a)
    delay = c * b / ((c - a) + a * b)
    return sum(erlang(c, a * .875) + delay + staff(a) + pi[k, i] + l + lq + l / x + lq / x + x)


def network():
    i, j = np.arange(200), np.arange(16)[:, None]
    s = .6 + ((i * 17 + j * 13) % 64) / 64
    d = s * (1 + (j % 3) * .25)
    scale = d.max(axis=0)
    d /= scale
    q = np.zeros_like(d)
    for pop in range(1, 201):
        factor = np.where(j % 5 == 0, 1., 1 + q)
        demand = d * factor
        total = error = np.zeros(i.size)
        for row in demand:
            total, error = add(row, total, error)
        x = pop / total
        q = x * demand
    r = s * factor
    return sum(x / scale + q[i % 16, i] + r[i % 16, i])


def mass(dest, v, p):
    dest[1:] = p * v[1:] + (1 - p) * v[:-1]
    dest[0] = p * v[0]


def reliability():
    i, j = np.arange(2000), np.arange(48)[:, None]
    p = .5 + ((i * 13 + j * 17) % 32) / 64
    prefix = np.empty((49, 18, i.size))
    prefix[0].fill(0)
    prefix[0, 0] = 1
    for j, pj in enumerate(p):
        mass(prefix[j + 1], prefix[j], pj)
    v = prefix[0].copy()
    for pj in p:
        mass(v, v, pj)
    out = v.sum(axis=0)
    np.copyto(v, prefix[0])
    for j in range(47, -1, -1):
        out += (j + 1) * (prefix[j] * v[::-1]).sum(axis=0)
        mass(v, v, p[j])
    return sum(out)


def loss(z, p):
    density = .39894228040143267794 * np.exp(-.5 * z * z)
    out = density - z * p
    far = z >= 8
    if np.any(far):
        t = z[far]
        u = np.zeros_like(t)
        for k in range(32, 0, -1):
            u = k / (t + u)
        out[far] = density[far] * (u / (t + u))
    return out


def inventory(reliability_sum):
    i = np.arange(10000)
    d, order, h, penalty = 800 + i % 600, 25 + i % 31, 2 + (i % 4) * .25, 12 + i % 13
    mean, sig = 100 + i % 40, 12 + (i % 19) * .5
    c = (penalty / h) * d
    b = 2 * (sig / c)
    sa, sb = np.sqrt(((2 * order) * h) / d) / penalty, np.sqrt(b)
    lo, hi = -np.sqrt(2 * (math.log(.7978845608028654) - np.log(b))), np.full(i.size, 40.)
    for tick in range(65):
        z = .5 * (lo + hi)
        pending = (z != lo) & (z != hi)
        if tick == 64 or not pending.any():
            break
        t = .5 * erfc(z * .7071067811865475244)
        term = sb * np.sqrt(np.maximum(0, loss(z, t)))
        top = np.maximum(sa, term)
        ratio = np.minimum(sa, term) / top
        larger = t > top * np.sqrt(1 + ratio * ratio)
        lo = np.where(pending & larger, z, lo)
        hi = np.where(pending & ~larger, z, hi)
    t = .5 * erfc(z * .7071067811865475244)
    shortage = sig * loss(z, t)
    series = np.sqrt((2*d/h) * (order + penalty * shortage)) + (mean + sig*z) + shortage + t
    return sum(series, reliability_sum)


def main():
    workload = sys.argv[1]
    start = perf_counter_ns()
    if workload == 'design':
        result = inventory(reliability())
    else:
        result = {'markov': markov, 'network': network}[workload]()
    elapsed = perf_counter_ns() - start
    print('CHECK', int(result * 10000 + .5), elapsed)


if __name__ == '__main__':
    main()
