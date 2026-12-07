"""Packed Python heap/FSM and NumPy implementation of the same HJ-WENO stages."""
from array import array
import math
import sys
import time

import numpy as np

INF = 1e100


def fixture(w, level):
    y, x = np.indices((w, w), dtype=np.int32)
    if level:
        a = 1.0 - np.square((x - 64) * 0.015625)
        b = 1.0 - np.square((y - 64) * 0.015625)
        return np.square(a) * np.square(b) - 0.25
    f = 1.0 + 0.125 * ((13*x + 7*y) & 7)
    f[(x > 0) & (x % 37 == 0) & (y % 56 < 40)] = 0.0
    return array('d', f.ravel())


def near(w, i, ax, step):
    c = (i // w if ax else i % w) + step
    return i + step * (w if ax else 1) if 0 <= c < w else -1


def accepted(v, p, i):
    return INF if i < 0 or (p is not None and p[i] != -2) else v[i]


def axis(v, p, w, i, ax, second):
    a = accepted(v, p, near(w, i, ax, -1))
    b = accepted(v, p, near(w, i, ax, 1))
    z, d = (a, -2) if a <= b else (b, 2)
    if second:
        tail = accepted(v, p, near(w, i, ax, d))
        if tail < z < INF:
            return z + (z - tail) / 3.0, 2.25
    return z, 1.0


def update(v, p, w, i, f, second):
    a, wa = axis(v, p, w, i, 0, second)
    b, wb = axis(v, p, w, i, 1, second)
    if b < a:
        a, b, wa, wb = b, a, wb, wa
    if a == INF:
        return INF
    s, d = (1.0 / w) / f, b - a
    c = s*s - wa*(d*d)
    if c <= 0.0:
        return a + s / math.sqrt(wa)
    z = wa*d
    return b + c / (z + math.sqrt(z*z + (wa+wb)*c))


def prior(v, i, j):
    return v[i] < v[j] or (v[i] == v[j] and i < j)


def up(v, h, p, k, i):
    while k:
        j = (k-1) // 2
        a = h[j]
        if not prior(v, i, a):
            break
        h[k], p[a] = a, k
        k = j
    h[k], p[i] = i, k


def down(v, h, p, n, k, i):
    while 2*k+1 < n:
        l = 2*k+1
        j = l+1 if l+1 < n and prior(v, h[l+1], h[l]) else l
        a = h[j]
        if not prior(v, a, i):
            break
        h[k], p[a] = a, k
        k = j
    h[k], p[i] = i, k


def march(f, w):
    n = len(f)
    v, h, p = array('d', [INF])*n, array('i', [0])*n, array('i', [-1])*n
    v[0], p[0] = 0.0, 0
    size = 1
    while size:
        i = h[0]
        size -= 1
        p[i] = -2
        if size:
            down(v, h, p, size, 0, h[size])
        for k in range(4):
            j = near(w, i, k//2, 1 if k & 1 else -1)
            if j < 0 or p[j] == -2 or f[j] == 0.0:
                continue
            a, old, pos = update(v, p, w, j, f[j], True), v[j], p[j]
            if a == old:
                continue
            v[j] = a
            if pos == -1:
                up(v, h, p, size, j)
                size += 1
            elif a < old:
                up(v, h, p, pos, j)
            else:
                down(v, h, p, size, pos, j)
    return v


def sweep(f, w):
    v = array('d', [INF])*len(f)
    v[0] = 0.0
    for _ in range(2):
        changed = False
        for d in range(4):
            for k in range(len(v)):
                y, x = divmod(k, w)
                i = (w-1-y if d & 2 else y)*w + (w-1-x if d & 1 else x)
                if i == 0 or f[i] == 0.0:
                    continue
                a = update(v, None, w, i, f[i], False)
                if a < v[i]:
                    v[i], changed = a, True
        if not changed:
            break
    return v


def weno(a, b, c, d, e):
    sq = np.square
    eps = 1e-99 + 1e-6*np.maximum(np.maximum(np.maximum(sq(a), sq(b)), np.maximum(sq(c), sq(d))), sq(e))
    s0 = eps + (1.0833333333333333*sq((a-2*b)+c) + 0.25*sq((a-4*b)+3*c))
    s1 = eps + (1.0833333333333333*sq((b-2*c)+d) + 0.25*sq(b-d))
    s2 = eps + (1.0833333333333333*sq((c-2*d)+e) + 0.25*sq((3*c-4*d)+e))
    m = np.minimum(np.minimum(s0, s1), s2)
    w0, w1, w2 = 0.1*sq(m/s0), 0.6*sq(m/s1), 0.3*sq(m/s2)
    p0, p1, p2 = (2*a-7*b)+11*c, (-b+5*c)+2*d, (2*c+5*d)-e
    return ((w0*p0+w1*p1)+w2*p2)/(6*((w0+w1)+w2))


def flux(u, ax, speed, w):
    d = 1 if speed > 0 else -1
    a, b, c, p, q = (np.roll(u, shift*d, axis=ax) for shift in (3, 2, 1, -1, -2))
    m = d*w
    return speed*weno(m*(b-a), m*(c-b), m*(u-c), m*(p-u), m*(q-p))


def stage(b, u, w, mix):
    f = 0.0 - (flux(u, 1, 0.625, w) + flux(u, 0, -0.375, w))
    return b + mix*((u-b)+0.00390625*f)


def advect(v, w):
    for _ in range(40):
        a = stage(v, v, w, 1.0)
        b = stage(v, a, w, 0.25)
        v = stage(v, b, w, 0.6666666666666666)
    return v.ravel()


def checksum(v):
    h = 2166136261
    for x in v:
        assert math.isfinite(x)
        q = -2147483648 if x == INF else math.floor(1e6*x+0.5)
        h = ((h ^ (q & 0xffffffff))*16777619) & 0xffffffff
    return h


def main(job):
    w = 128 if job == 'weno' else 256
    solve = {'fmm': march, 'fsm': sweep, 'weno': advect}[job]
    f = fixture(w, w == 128)
    expected = checksum(solve(f, w))
    start = time.perf_counter()
    v = solve(f, w)
    ms = 1e3*(time.perf_counter()-start)
    got = checksum(v)
    assert got == expected
    print(f'{job} {ms:.9f} {got}')


if __name__ == '__main__':
    main(sys.argv[1])
