"""Matched scalar workload, using a packed NumPy binary64 buffer for stage rows."""
from math import exp, isfinite, log, sqrt
from time import perf_counter

import numpy as np

G, R = 1.4, 287.05


def sq(x):
    return x * x


def delta(x):
    return (x - 1) * (x + 1)


def fan(i):
    pa, ta, fpr, lhv = 37_000, 240, 1.52, 43_000_000
    mach, opr = .55 + (i * 37 % 997) * .0003, 24 + (i * 73 % 991) * .012
    bpr, t4 = 5 + (i * 107 % 983) * .006, 1550 + (i * 151 % 977) * .25
    a = (G - 1) / G
    cp, v0 = R / a, mach * sqrt(G * (R * ta))
    th = 1 + .5 * (G - 1) * sq(mach)
    t2, p2 = ta * th, .99 * th ** (1 / a)
    t13, p13 = t2 * fpr ** (a / .91), p2 * fpr
    t3, p3 = t13 * (opr / fpr) ** (a / .90), p2 * opr
    p4 = p3 * .95
    wc, wf = cp * (t3 - t13), cp * (t13 - t2)
    f = cp * (t4 - t3) / (lhv - cp * t4)
    wt = (wc + (1 + bpr) * wf) / (1 + f)
    t5 = t4 - wt / cp
    p5 = p4 * (t5 / t4) ** (1 / (a * .92))
    j9, j19 = cp * (t5 * (1 - p5 ** (-a))), cp * (t13 * (1 - p13 ** (-a)))
    v9, v19 = sqrt(2 * j9), sqrt(2 * j19)
    t9, t19 = t5 - j9 / cp, t13 - j19 / cp
    force = ((1 + f) * v9 + bpr * v19) - (1 + bpr) * v0
    heat, useful = f * lhv, force * v0
    jet = useful + .5 * ((1 + f) * sq(v9 - v0) + bpr * sq(v19 - v0))
    tsfc, eth, ep, eo = f / force, jet / heat, useful / jet, useful / heat
    assert isfinite(force) and force > 0 and eth > 0 and ep > 0 and eo > 0
    return (force + 1e6 * tsfc + 100 * f + 100 * (eth + ep + eo)
            + (t2 + t3 + t4 + t5 + t13 + t9 + t19) / 32
            + (pa * p2 + pa * p3 + pa * p4 + pa * p5 + pa * p13) / 1e5
            + (v0 + v9 + v19) / 16 + (wc + wf + wt) / 1e3)


def stage(i):
    t00 = 290.0
    u, cx = 220 + (i * 13 % 997) * .04, 158 + (i * 11 % 997) * .026
    ct1, ct2 = .28 * u, .72 * u
    turn, cx2 = ct2 - ct1, sq(cx)
    work = u * turn
    w1, w2 = sqrt(cx2 + sq(ct1 - u)), sqrt(cx2 + sq(ct2 - u))
    ke1, ke2 = .5 * (cx2 + sq(ct1)), .5 * (cx2 + sq(ct2))
    df = (1 - w2 / w1) + .5 * ((turn / w1) / 1.2)
    e = G / (G - 1)
    cp, gr = e * R, G * R
    dt, p, t0 = work / cp, 1.0, t00
    rows = memoryview(np.empty(48, dtype=np.float64))
    for j in range(12):
        t = t00 + (j + 1) * dt
        pi = (1 + dt / t0) ** (e * .91)
        r1, r2 = w1 / sqrt(gr * (t0 - ke1 / cp)), w2 / sqrt(gr * (t - ke2 / cp))
        k = 4 * j
        rows[k], rows[k + 1], rows[k + 2], rows[k + 3] = t, pi, r1, r2
        assert t > 0 and isfinite(pi) and isfinite(r1) and isfinite(r2)
        p *= pi
        t0 = t
    frac, x = 12 * dt / t00, ((G - 1) / G) * log(p)
    dis = exp_one(x) if abs(x) < .0001 else exp(x) - 1
    acc = 0.0
    for k in range(0, 48, 4):
        acc += rows[k] / 64 + 8 * rows[k + 1] + rows[k + 2] + rows[k + 3]
    return acc + 12 * work / 1e3 + 4 * p + 64 * (dis / frac) + 32 * df


def log_one(x):
    u = 1 + x
    return x if u == 1 else log(u) - ((u - 1) - x) / u


def exp_one(x):
    return x * (1 + x * (.5 + x * (1 / 6 + x / 24))) if x < .0001 else exp(x) - 1


def theta(m):
    return 1 + .5 * (G - 1) * sq(m)


def pressure(m):
    return exp(-G * (log_one((G - 1) * (.5 * sq(m))) / (G - 1)))


def sonic():
    return pressure(1) * sqrt(theta(1))


def log_area(m):
    d, k = delta(m), (G - 1) / (G + 1)
    if abs(d) >= .125:
        return .5 * (log_one(k * d) / k) - log(m)
    s, kp, term = 0.0, k, sq(d)
    for j in range(2, 19):
        s += term * ((1 - kp) / j)
        kp *= k
        term *= -d
    return .5 * s


def invert(target, sup, sf):
    if target <= 0:
        return 1.0
    step = sqrt(target * (.5 * (G + 1)))
    lo, hi = (1.0, 10_000.0) if sup else (1e-12, 1.0)
    m = 1 + step if sup else max(lo, 1 - step if step < .4 else sf * exp(-target))
    for j in range(80, -1, -1):
        err = log_area(m) - target
        if err == 0:
            return m
        y = m - (err * m * theta(m)) / delta(m)
        if (err < 0) if sup else (err > 0):
            lo = m
        else:
            hi = m
        mid = lo + .5 * (hi - lo)
        if not j or m == y or mid == lo or mid == hi:
            return m
        m = y if lo < y < hi else mid
    raise AssertionError('area budget')


def shock_log(m):
    d, a = delta(m), .5 * (G - 1)
    k = a / (1 + a)
    b = 1 + k
    if d < .1:
        s, kp, v, powers, term = 0.0, sq(k), sq(b), 1 + b + sq(b), d * sq(d)
        for j in range(3, 19):
            c = 1 - .5 * ((1 + k) * kp + (1 - k) * powers)
            s += term * (c / j)
            v *= 1 + k
            kp *= k
            powers += v
            term *= -d
        return s
    v = sq(m)
    dm2 = (-d) * (1 + G * v) / (G * v - a)
    return log_one(b * d) + (G / (G - 1)) * log_one((a * dm2) / theta(m))


def shock_root(hi, goal):
    lo = 1.0
    for j in range(60, -1, -1):
        m = lo + .5 * (hi - lo)
        if not j or m == lo or m == hi:
            return m
        z, d = shock_log(m), ((m - 1) / m) * (m + 1)
        slope = (-2 * G) * sq(d) / ((theta(m) / m) * (2 * G * sq(m) - (G - 1)))
        candidate = m - (z - goal) / slope
        if z > goal:
            lo = m
        else:
            hi = m
        if z == goal:
            return m
        if lo < candidate < hi:
            y = shock_log(candidate)
            if y == goal or sq(y - goal) < 2.5e-31:
                return candidate
            if y > goal:
                lo = candidate
            else:
                hi = candidate
    raise AssertionError('shock budget')


def nozzle(i):
    tf, area = 450, .8
    ar, pb = 1 + (i * 91 % 4093) * .0015, .025 + (i * 157 % 4091) * .000236
    sc, sf, la = area * (sqrt(G) / (sqrt(R) * sqrt(tf))), sonic(), log(ar)
    onset = pressure(invert(la, False, sf))
    pe, flow, total, mt, ms, area_s = pb, sc * sf, 1.0, 1.0, 0.0, 0.0
    if pb >= onset:
        kind = 1
        me = sqrt(2 * (exp_one((-(G - 1) / G) * log(pb)) / (G - 1)))
        if pb != onset:
            mt = invert(log_area(me) - la, False, sf)
            flow = sc * ((ar * pb) * (me * sqrt(theta(me))))
    else:
        me = invert(la, True, sf)
        pe = pressure(me)
        shock_exit = pe * (1 + (2 * G / (G + 1)) * delta(me))
        if pb >= shock_exit:
            kind = 2
            x2 = sq((sf / ar) / pb)
            mex = sqrt((2 * x2) / (1 + sqrt(1 + 2 * (G - 1) * x2)))
            pp = pressure(mex)
            ms = shock_root(me, log(pb / pp))
            total, area_s = exp(shock_log(ms)), exp(log_area(ms))
            me, pe = mex, total * pp
        else:
            kind = 3 if pb > pe else 5 if pb < pe else 4
    te = tf / theta(me)
    assert pe > 0 and mt > 0 and me > 0 and te > 0 and isfinite(flow)
    return kind + 2 * mt + 4 * me + 8 * pe + te / 64 + 100 * flow + area_s / 8 + 4 * ms + 16 * total


def sweep(kernel, count):
    h = 1
    for i in range(count):
        h = (h * 1_664_525 + int(1000 * kernel(i) + .5)) & 0xFFFF_FFFF
    return h


def main():
    assert sweep(fan, 512) ^ sweep(stage, 512) ^ sweep(nozzle, 512)
    output = []
    for kernel, count in ((fan, 25000), (stage, 5000), (nozzle, 20000)):
        t = perf_counter()
        digest = sweep(kernel, count)
        output.extend((f'{1000 * (perf_counter() - t):.9f}', str(digest)))
    print(' '.join(output))


if __name__ == '__main__':
    main()
