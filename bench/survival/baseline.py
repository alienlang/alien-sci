"""Python/NumPy arm: the same risk-set sweeps, with packed NumPy row updates."""
from math import erfc, exp, floor, isfinite, log, sqrt
from time import perf_counter_ns

import numpy as np


def hash32(i, salt):
    x = i*1664525 + np.uint32(salt*1013904223 & 0xffffffff)
    x = (x ^ (x >> 16))*1664525
    return x ^ (x >> 13)


def fixture(n, p, kind):
    i = np.arange(n, dtype=np.uint32)
    t = (1 + (hash32(i, 7) % 10000)/1000 if kind == 2
         else (1 + hash32(i, 1) % (32768 if kind == 0 else 6250)).astype(np.float64))
    e = (hash32(i, 2) % 5 < 3).astype(np.int64)
    g = (hash32(i, 3) % 2).astype(np.int64)
    x = ((hash32(np.arange(n*p, dtype=np.uint32), 4) % 2048).astype(np.float64) - 1024)/1024
    return t, e, g, x.reshape(n, p)


def order(t):
    n = len(t)
    a, b = np.arange(n, dtype=np.int64), np.empty(n, dtype=np.int64)
    w = 1
    while w < n:
        for k in range(0, n, 2*w):
            mid, end = min(k+w, n), min(k+2*w, n)
            i, j = k, mid
            for u in range(k, end):
                if i < mid and (j == end or t[a[i]] <= t[a[j]]):
                    b[u] = a[i]
                    i += 1
                else:
                    b[u] = a[j]
                    j += 1
        a, b = b, a
        w *= 2
    return a


def blocks(t, o, reverse=False):
    """Yield stable half-open tie blocks, optionally in descending time order."""
    n = len(t)
    if reverse:
        end = n
        while end:
            beg = end-1
            key = t[o[beg]]
            while beg and t[o[beg-1]] == key:
                beg -= 1
            yield beg, end
            end = beg
    else:
        i = 0
        while i < n:
            end, key = i+1, t[o[i]]
            while end < n and t[o[end]] == key:
                end += 1
            yield i, end
            i = end


def curve(d):
    t, e, _, _ = d
    o = order(t)
    s, v, row = 1., 0., 0
    nr = sum(any(e[z] for z in o[i:end]) for i, end in blocks(t, o))
    table = np.empty((nr, 7))
    for i, end in blocks(t, o):
        de = sum(int(e[z]) for z in o[i:end])
        if de:
            n = len(t)-i
            f = de/n
            s *= 1-f
            v = 0. if de == n else v+f/(n-de)
            lo = hi = s
            if 0 < s < 1:
                ls = -log(s)
                z, w = log(ls), 1.959963984540054*sqrt(v)/ls
                lo, hi = exp(-exp(z+w)), exp(-exp(z-w))
            table[row, :] = t[o[i]], n, de, s, s*s*v, lo, hi
            row += 1
    return sum(v[3]+v[4]+v[5]+v[6] for v in table)/nr


def logrank(d):
    t, e, g, _ = d
    o = order(t)
    r, u, v = len(t)-int(g.sum()), 0., 0.
    for i, end in blocks(t, o):
        de = d0 = r0 = 0
        for z in o[i:end]:
            a = 1-int(g[z])
            de += int(e[z])
            d0 += int(e[z])*a
            r0 += a
        n = len(t)-i
        if 0 < de < n:
            f = r/n
            u += d0-f*de
            v += (de*((n-de)/(n-1)))*(f*(1-f))
        r -= r0
    stat = u*u/v
    return stat+erfc(sqrt(stat*0.5))


def step(b, g, h):
    p = b.size
    l, u, v = np.zeros((p, p)), np.zeros(p), np.zeros(p)
    for i in range(p):
        for j in range(i+1):
            s = h[i, j]
            for k in range(j):
                s -= l[i, k]*l[j, k]
            l[i, j] = sqrt(s) if i == j else s/l[j, j]
    for i in range(p):
        z = g[i]
        for j in range(i):
            z -= l[i, j]*u[j]
        u[i] = z/l[i, i]
    for i in range(p-1, -1, -1):
        z = u[i]
        for j in range(i+1, p):
            z -= l[j, i]*v[j]
        v[i] = z/l[i, i]
        b[i] += v[i]


def dot(x, b, acc):
    # A column-wise loop preserves each row's left-to-right floating-point order.
    out = np.full(x.shape[0], acc)
    for j in range(x.shape[1]):
        out += x[:, j]*b[j]
    return out


def coef_sum(b, a=0.):
    for i, v in enumerate(b):
        a += (i+1)*v
    return a


def cox(d):
    t, e, _, x = d
    p, o = x.shape[1], order(t)
    ii, jj = np.tril_indices(p)
    k = 1+p+ii.size
    b = np.zeros(p)
    death = np.zeros(k)
    # Tie spans do not depend on beta. This is equivalent to visiting them in each sweep.
    spans = tuple(blocks(t, o, True))
    for _ in range(10):
        g, h, risk, ll = np.zeros(p), np.zeros((p, p)), np.zeros(k), 0.
        eta = dot(x, b, 0.)
        shift = eta[o[-1]]
        for beg, end in spans:
            rows = o[beg:end]
            s = max(shift, max(eta[z] for z in rows))
            if s != shift:
                risk *= exp(shift-s)
                shift = s
            death.fill(0.)
            de = 0
            for i in rows:
                row = x[i]
                if e[i]:
                    a = death
                    de += 1
                    ll += eta[i]-s
                    g += row
                else:
                    a = risk
                w = exp(eta[i]-s)
                zx = w*row
                a[0] += w
                a[1:1+p] += zx
                a[1+p:] += zx[ii]*row[jj]
            for j in range(de):
                f = (de-j)/de
                a = risk + f*death
                den = a[0]
                ll -= log(den)
                mu = a[1:1+p]/den
                g -= mu
                h[ii, jj] += a[1+p:]/den - mu[ii]*mu[jj]
            risk += death
        for j in range(p):
            ll -= 0.25*b[j]*b[j]
            g[j] -= 0.5*b[j]
            h[j, j] += 0.5
        assert isfinite(ll)
        step(b, g, h)
    return coef_sum(b)


def insert(f, k):
    while k < f.size:
        f[k] += 1
        k += k & -k


def count(f, k):
    a = 0
    while k:
        a += int(f[k])
        k &= k-1
    return a


def concordance(d, s):
    t, e, _, _ = d
    o = order(s)
    r = np.zeros(t.size, dtype=np.int64)
    k = 0
    for i, z in enumerate(o):
        if not i or s[z] != s[o[i-1]]:
            k += 1
        r[z] = k
    o = order(t)
    f = np.zeros(k+1, dtype=np.int64)
    y = a = later = 0
    for beg, end in blocks(t, o, True):
        de = 0
        for z in o[beg:end]:
            if not e[z]:
                insert(f, int(r[z]))
                later += 1
        for z in o[beg:end]:
            if e[z]:
                k = int(r[z])
                y += count(f, k)+count(f, k-1)
                de += 1
        a += de*later
        later += de
        for z in o[beg:end]:
            if e[z]:
                insert(f, int(r[z]))
    return y/(2*a)


def aft(d):
    t, e, _, x = d
    q = x.shape[1]+2
    y = np.log(t)
    b = np.zeros(q)
    mu = sum(y)/y.size
    v = sum((z-mu)**2 for z in y)/y.size
    b[0], b[-1] = mu+0.4, log(max(.25, sqrt(v)))
    p = q-1
    design = np.empty((y.size, p))
    design[:, 0] = 1.
    design[:, 1:] = x
    for _ in range(10):
        r = exp(-b[-1])
        z = (y-dot(x, b[1:], b[0]))*r
        w = np.exp(z)
        u = e-w
        a = u-w*z
        mm, ml, ss = r*w*r, -r*a, -z*a
        ll = np.sum(e*z-w-e*(b[-1]+y))
        assert isfinite(ll)
        # Same per-observation contributions, processed as packed column updates.
        g, h = np.zeros(q), np.zeros((q, q))
        for i in range(p):
            xi = design[:, i]
            g[i] = np.sum((-r*u)*xi)
            for j in range(i+1):
                h[i, j] = np.sum(mm*(xi*design[:, j]))
            h[-1, i] = np.sum(ml*xi)
        g[-1], h[-1, -1] = np.sum(-z*u-e), np.sum(ss)
        step(b, g, h)
    return coef_sum(b, concordance(d, -dot(x, b[1:], b[0])))


def main():
    a, b, c = fixture(200000, 0, 0), fixture(50000, 12, 1), fixture(50000, 8, 2)
    t = perf_counter_ns()
    v = curve(a) + logrank(a)
    k = perf_counter_ns()
    u = cox(b)
    x = perf_counter_ns()
    z = aft(c)
    y = perf_counter_ns()
    print(k-t, x-k, y-x, *(floor(1e8*out+0.5) for out in (v, u, z)))


if __name__ == '__main__':
    main()
