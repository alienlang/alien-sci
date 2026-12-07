"""Reference arm: dense GGA, subdivided GL8, and modified Picard/Thomas in float64."""
from __future__ import annotations

from math import exp, isfinite, log, pow, sqrt
from time import perf_counter_ns
import sys

import numpy as np

F = float
I = int
V = R = IV = IR = np.ndarray
N = None


def zero(n):
    return np.zeros(n, dtype=np.float64)


def izero(n):
    return np.zeros(n, dtype=np.int64)


def require(condition):
    if not condition:
        raise RuntimeError("hydrology reference did not converge")


def mix(h: I, x: F) -> I:
    return (h * 65599 + int(0.5 + 1000000.0 * (x + 1000.0))) % 1000000007


def lanes(h: I, a: R, n: I) -> I:
    v: I = h
    for i in range(0, n):
        v = mix(v, a[i])
    return v


def nodes(d: V, step: I) -> N:
    hour: I = step
    if step >= 25:
        hour = 49 - step
    for i in range(1, 63):
        d[i] = (0.001 + 0.00002 * float(i % 9)) * (0.85 + 0.02 * float(hour))


def edge_setup(ends: IV, geom: V) -> N:
    k: I = 0
    for i in range(0, 64):
        if i % 8 < 7:
            ends[2 * k] = i
            ends[2 * k + 1] = i + 1
            geom[2 * k] = 150.0
            geom[2 * k + 1] = 0.20
            k = k + 1
        if i < 56:
            ends[2 * k] = i
            ends[2 * k + 1] = i + 8
            geom[2 * k] = 180.0
            geom[2 * k + 1] = 0.18
            k = k + 1


def hazen_g(geom: R, k: I, q: F) -> F:
    return (10.67 * geom[2 * k] / (pow(130.0, 1.852) * pow(geom[2 * k + 1], 4.871))) * pow(abs(q), 0.852)


def audit(ends: IR, geom: R, demand: R, h: R, q: R, err: V) -> N:
    accum: V = zero(64)
    err[0] = 0.0
    err[1] = 0.0
    for k in range(0, 112):
        i: I = ends[2 * k]
        j: I = ends[2 * k + 1]
        flow: F = q[k]
        e: F = abs(hazen_g(geom, k, flow) * flow - (h[i] - h[j]))
        require(isfinite(e))
        if e > err[1]:
            err[1] = e
        accum[i] = accum[i] + flow
        accum[j] = accum[j] - flow
    for i in range(1, 63):
        e: F = abs(accum[i] + demand[i])
        require(isfinite(e))
        if e > err[0]:
            err[0] = e


def root(parent: IR, start: I) -> I:
    i: I = start
    while parent[i] != i:
        i = parent[i]
    return i


def certify(ends: IR) -> N:
    parent: IV = izero(65)
    for i in range(1, 63):
        parent[i] = i
    parent[0] = 64
    parent[63] = 64
    parent[64] = 64
    for k in range(0, 112):
        a: I = root(parent, ends[2 * k])
        b: I = root(parent, ends[2 * k + 1])
        if a < b:
            parent[a] = b
        else:
            parent[b] = a
    for i in range(0, 64):
        require(root(parent, i) == 64)


def stamp(ends: IR, geom: R, demand: R, h: R, q: R, a: V) -> N:
    a[0] = 1.0
    a[63 * 65 + 63] = 1.0
    for i in range(1, 63):
        a[i * 65 + 64] = -demand[i]
    for k in range(0, 112):
        i: I = ends[2 * k]
        j: I = ends[2 * k + 1]
        flow: F = q[k]
        g: F = hazen_g(geom, k, flow)
        slope: F = 1.852 * g
        if slope < 1e-10:
            slope = 1e-10
        w: F = 1.0 / slope
        v: F = flow - w * (g * flow - (h[i] - h[j]))
        a[4160 + 2 * k] = w
        a[4161 + 2 * k] = v
        if i != 0 and i != 63:
            a[i * 65 + i] = a[i * 65 + i] + w
            a[i * 65 + 64] = a[i * 65 + 64] - v
        if j != 0 and j != 63:
            a[j * 65 + j] = a[j * 65 + j] + w
            a[j * 65 + 64] = a[j * 65 + 64] + v
        if i != 0 and i != 63 and j != 0 and j != 63:
            a[i * 65 + j] = a[i * 65 + j] - w
            a[j * 65 + i] = a[j * 65 + i] - w


def subrow(a: V, dst: I, src: I, n: I, f: F) -> N:
    a[dst:dst + n] -= f * a[src:src + n]


def schur(a: V, dh: V) -> N:
    for k in range(0, 64):
        off: I = k * 65 + k
        p: F = a[off]
        require(p > 0.0 and isfinite(p))
        for row in range(k + 1, 64):
            dst: I = row * 65 + k
            f: F = a[dst] / p
            if f != 0.0:
                subrow(a, dst + 1, off + 1, 64 - k, f)
    i: I = 63
    while i >= 0:
        off: I = i * 65
        v: F = a[off + 64]
        for j in range(i + 1, 64):
            v = v - a[off + j] * dh[j]
        dh[i] = v / a[off + i]
        i = i - 1


def pipe_step(ends: IR, geom: R, d: R, h: V, q: V) -> N:
    nh: V = zero(64)
    nq: V = zero(112)
    err: V = zero(2)
    for i in range(0, 64):
        h[i] = 60.0
    h[0] = 61.0
    h[63] = 58.0
    for k in range(0, 112):
        q[k] = 0.001
    audit(ends, geom, d, h, q, err)
    for it in range(0, 201):
        a: V = zero(4384)
        stamp(ends, geom, d, h, q, a)
        certify(ends)
        if err[0] < 2e-13 and err[1] < 2e-13:
            return
        require(it < 200)
        dh: V = zero(64)
        schur(a, dh)
        scale: F = 1.0
        prev: F = err[0] + err[1]
        for trial in range(0, 25):
            require(trial < 24)
            for i in range(0, 64):
                nh[i] = h[i] + scale * dh[i]
            for k in range(0, 112):
                i: I = ends[2 * k]
                j: I = ends[2 * k + 1]
                fresh: F = a[4161 + 2 * k] + a[4160 + 2 * k] * (dh[i] - dh[j])
                nq[k] = q[k] + scale * (fresh - q[k])
            audit(ends, geom, d, nh, nq, err)
            if err[0] + err[1] < prev:
                for i in range(0, 64):
                    h[i] = nh[i]
                for k in range(0, 112):
                    q[k] = nq[k]
                break
            scale = scale * 0.5
    require(False)


def pipe() -> I:
    ends: IV = izero(224)
    geom: V = zero(224)
    edge_setup(ends, geom)
    a: V = zero(64)
    b: V = zero(112)
    d: V = zero(64)
    ck: I = 0
    for i in range(0, 50):
        nodes(d, i)
        pipe_step(ends, geom, d, a, b)
        ck = lanes(lanes(ck, a, 64), b, 112)
    return ck


def exp_offset(s: F) -> F:
    if abs(s) < 0.015625:
        return s * (1.0 + s * (0.5 + s * (0.16666666666666666 + s * (0.041666666666666664 + s * (0.008333333333333333 + s * (0.001388888888888889 + s * 0.0001984126984126984))))))
    return exp(s) - 1.0


def density(g: R, s: F) -> F:
    delta: F = 0.0
    if abs(s) < 1.0:
        v: F = exp_offset(s)
        delta = v * ((g[0] - g[1]) + g[1] * (v / (1.0 + v)))
    else:
        delta = (exp(g[2] + s) + exp(g[3] - s)) - g[4]
    return exp(-delta)


def quad_pair(g: R, c: F, h: F, x: F, w: F) -> F:
    d: F = h * x
    return w * (density(g, c - d) + density(g, c + d))


def gauss8(g: R, a: F, b: F) -> F:
    c: F = 0.5 * (a + b)
    v: F = 0.5 * (b - a)
    return v * (quad_pair(g, c, v, 0.1834346424956498, 0.3626837833783620)
                + quad_pair(g, c, v, 0.5255324099163290, 0.3137066458778873)
                + quad_pair(g, c, v, 0.7966664774136267, 0.2223810344533745)
                + quad_pair(g, c, v, 0.9602898564975363, 0.1012285362903763))


def adaptive(g: R, lo: F, hi: F, whole: F, tol: F, depth: I) -> F:
    mid: F = 0.5 * (lo + hi)
    p: F = gauss8(g, lo, mid)
    q: F = gauss8(g, mid, hi)
    two: F = p + q
    if abs(two - whole) <= tol + 4e-15 * abs(two):
        return two
    require(depth > 0)
    return adaptive(g, lo, mid, p, 0.5 * tol, depth - 1) + adaptive(g, mid, hi, q, 0.5 * tol, depth - 1)


def hantush(u: F, rho: F) -> F:
    half: F = rho * 0.5
    a: F = half
    b: F = half
    if u > half:
        a = u
        b = half * (half / a)
    peak: F = a + b
    if peak > 745.1332191019412:
        return 0.0
    lh: F = log(rho) - 0.6931471805599453
    la: F = lh
    lb: F = lh
    if u > half:
        la = log(u)
        lb = 2.0 * lh - la
    g: V = arrayf(a, b, la, lb, peak)
    cut: F = peak + 42.0
    lhi: F = log(0.5 * (cut + sqrt((cut - rho) * (cut + rho))))
    lo: F = lb - lhi
    hi: F = lhi - la
    if u > 0.0:
        start: F = log(u) - la
        if start > lo:
            lo = start
    acc: F = 0.0
    err: F = 0.0
    while lo < hi:
        right: F = lo + 2.0
        if right > hi:
            right = hi
        y: F = adaptive(g, lo, right, gauss8(g, lo, right), 2e-17, 14) - err
        sum_next: F = acc + y
        err = (sum_next - acc) - y
        acc = sum_next
        lo = right
    if peak > 700.0:
        return exp(log(acc) - peak)
    return exp(-peak) * acc


def well() -> I:
    rows: V = arrayf(55.0, 130.0, 0.004, 0.0, -80.0, -30.0, 0.006, 15.0, 110.0, 220.0, 0.005, 30.0)
    ck: I = 0
    for i in range(0, 5000):
        x: F = 0.25 + 2.0 * float(i % 100)
        y: F = 0.75 + 2.0 * float(i // 100)
        total: F = 0.0
        err: F = 0.0
        for j in range(0, 3):
            off: I = 4 * j
            dx: F = x - rows[off]
            dy: F = y - rows[off + 1]
            d2: F = dx * dx + dy * dy
            u: F = (d2 / (1200.0 - rows[off + 3])) * ((0.25 * 0.0015) / 0.02)
            v: F = ((rows[off + 2] / 0.02) * 0.07957747154594767) * hantush(u, 0.007 * sqrt(d2)) - err
            nxt: F = total + v
            err = (nxt - total) - v
            total = nxt
        ck = mix(ck, total)
    return ck


def log1p_small(x: F) -> F:
    y: F = 1.0 + x
    if y == 1.0:
        return x
    return log(y) * (x / (y - 1.0))


def minus_exp(x: F) -> F:
    if x < 0.001:
        return x * (1.0 - x * (0.5 - x * (0.16666666666666666 - x * (0.041666666666666664 - x * (0.008333333333333333 - x * 0.001388888888888889)))))
    return 1.0 - exp(-x)


def retention(psi: F, p: V, i: I) -> N:
    if psi >= 0.0:
        p[i] = 0.41
        p[i + 1] = 0.00001
        p[i + 2] = 0.0
        return
    n: F = 2.2
    m: F = (n - 1.0) / n
    lp: F = log(-psi)
    u: F = n * (log(2.4) + lp)
    z: F = log1p_small(exp(-abs(u)))
    wet: F = z
    dry: F = z
    if u > 0.0:
        wet = u + z
    if u < 0.0:
        dry = z - u
    lse: F = -m * wet
    se: F = exp(lse)
    d: F = 0.41 - 0.065
    shape: F = minus_exp(m * dry)
    p[i] = 0.065 + d * se
    p[i + 1] = (0.00001 * sqrt(se)) * (shape * shape)
    p[i + 2] = d * exp((log(n - 1.0) + lse) - (dry + lp))


def face(ka: F, kb: F, a: F, b: F, dz: F, f: V, i: I) -> N:
    g: F = (0.5 * ka + 0.5 * kb) / dz
    f[i] = -g * ((b - a) + dz)
    f[i + 1] = g


def richards_step(x: V, flux: V) -> N:
    base: V = zero(300)
    prop: V = zero(300)
    f: V = zero(202)
    tri: V = zero(200)
    boundary: V = zero(3)
    for k in range(0, 100):
        retention(x[k], base, k * 3)
    for it in range(0, 201):
        for k in range(0, 100):
            retention(x[k], prop, k * 3)
        for i in range(1, 100):
            face(prop[3 * i - 2], prop[3 * i + 1], x[i - 1], x[i], 0.02, f, 2 * i)
        retention(-0.2, boundary, 0)
        face(prop[298], boundary[1], x[99], -0.2, 0.01, f, 200)
        stored: F = 0.0
        err: F = 0.0
        local: F = 0.0
        for i in range(0, 100):
            dv: F = (prop[3 * i] - base[3 * i]) * 0.02
            e: F = abs(dv - 2.0 * (f[2 * i] - f[2 * i + 2]))
            if e > local:
                local = e
            y: F = dv - err
            nxt: F = stored + y
            err = (nxt - stored) - y
            stored = nxt
        if abs(stored - 2.0 * (f[0] - f[200])) < 1e-13 and local < 1e-13:
            for i in range(0, 101):
                flux[i] = f[2 * i]
            return
        require(it < 200)
        prev_g: F = 0.0
        prev_x: F = 0.0
        for i in range(0, 100):
            j: I = 2 * i
            k: I = 3 * i
            gl: F = f[j + 1]
            gu: F = f[j + 3]
            rhs: F = f[j] - f[j + 2] - 0.01 * (prop[k] - base[k])
            diag: F = (0.01 * prop[k + 2] + gu) + gl * (1.0 - prev_g)
            require(diag > 0.0 and isfinite(diag))
            prev_x = (rhs + gl * prev_x) / diag
            prev_g = gu / diag
            if i == 99:
                prev_g = 0.0
            tri[j] = prev_g
            tri[j + 1] = prev_x
        i: I = 99
        nxt: F = 0.0
        while i >= 0:
            nxt = tri[2 * i + 1] + tri[2 * i] * nxt
            x[i] = x[i] + nxt
            i = i - 1
    require(False)


def richards() -> I:
    p: V = zero(100)
    q: V = zero(101)
    for i in range(0, 100):
        p[i] = -0.5
    ck: I = 0
    for _i in range(0, 500):
        richards_step(p, q)
        ck = lanes(lanes(ck, p, 100), q, 101)
    return ck


def arrayf(*values):
    return np.array(values, dtype=np.float64)


if __name__ == "__main__":
    name = sys.argv[1]
    work = {"pipe": pipe, "well": well, "richards": richards}[name]
    warm = work()
    start = perf_counter_ns()
    check = work()
    duration = perf_counter_ns() - start
    require(check == warm)
    print(name, duration, check)
