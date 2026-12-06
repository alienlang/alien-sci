"""Reference algorithms for the six-arm GP comparison.

The flat, annotated scalar functions are also emitted as native C, Rust, Go and
V8 by emit_refs.py. Python uses NumPy storage and vectorizes dense primitives
below the implemented algorithms. No reference arm calls the Alien program.
"""
from __future__ import annotations

import sys
import time
from math import cos, erf, exp, isfinite, log, sin, sqrt

import numpy as np

R = W = np.ndarray


def alloc(n: int) -> W:
    return np.zeros(n, dtype=np.float64)


def release(a: W) -> None:
    # The emitter translates this to free in C.
    pass


def dot(a: R, b: R, i: int, j: int, n: int) -> float:
    s: float = 0.0
    for q in range(0, n):
        s += a[i + q] * b[j + q]
    return s


def data(n: int, seed: int, out: W) -> None:
    s: int = seed
    for i in range(0, n):
        s = (s * 1664525 + 1013904223) % 4294967296
        out[i] = float(s) * 2.3283064365386963e-10


def observations(x: R, n: int, d: int, out: W) -> None:
    for i in range(0, n):
        j: int = i * d
        out[i] = (sin(6.0 * x[j]) + 0.3 * cos(4.0 * x[j + 1])) + 0.1 * (x[j + d - 1] - 0.5)


def exact_targets(x: R, n: int, out: W) -> None:
    noise: W = alloc(n)
    data(n, 131, noise)
    for i in range(0, n):
        signal: float = out[i]
        for j in range(2, 8):
            w: float = 0.15 + 0.015 * float(j)
            signal += w * sin(6.0 * x[i * 8 + j])
        out[i] = signal + 0.35 * (noise[i] - 0.5)
    release(noise)


def inverses(params: R, d: int, out: W) -> None:
    for i in range(0, d):
        out[i] = exp(-params[i + 1])


def kernel(x: R, y: R, i: int, j: int, d: int, inv: R, variance: float, p: int) -> float:
    s: float = 0.0
    w: float = 0.0
    for q in range(0, d):
        u: float = inv[q] * (x[i + q] - y[j + q])
        e: float = u * u
        s += e
        if q + 1 == p:
            w = e
    r: float = sqrt(5.0 * s)
    h: float = 1.0 + r
    v: float = variance * exp(-r)
    if p <= 0:
        return v * (h + 1.6666666666666667 * s)
    return v * (h * (1.6666666666666667 * w))


def gram(x: R, y: R, n: int, m: int, d: int, inv: R, variance: float, p: int, out: W) -> None:
    for i in range(0, n):
        for j in range(0, m):
            out[i * m + j] = kernel(x, y, i * d, j * d, d, inv, variance, p)


def gram_self(x: R, n: int, d: int, inv: R, variance: float, p: int, out: W) -> None:
    for i in range(0, n):
        for j in range(0, i + 1):
            v: float = kernel(x, x, i * d, j * d, d, inv, variance, p)
            out[i * n + j] = v
            out[j * n + i] = v


def chol(a: R, n: int, shift: float, l: W) -> bool:
    for i in range(0, n):
        for j in range(0, i + 1):
            v: float = a[i * n + j]
            s: float = dot(l, l, i * n, j * n, j)
            if i == j:
                v += shift
                p: float = v - s
                if not isfinite(p) or p <= 4.440892098500626e-16 * v:
                    return False
                l[i * n + i] = sqrt(p)
            else:
                l[i * n + j] = (v - s) / l[j * n + j]
    return True


def forward(l: R, n: int, b: R, bo: int, out: W, oo: int, start: int) -> None:
    for i in range(start, n):
        out[oo + i] = (b[bo + i] - dot(l, out, i * n, oo, i)) / l[i * n + i]


def backward(l: R, n: int, out: W) -> None:
    i: int = n - 1
    while i >= 0:
        s: float = 0.0
        for j in range(i + 1, n):
            s += l[j * n + i] * out[j]
        out[i] = (out[i] - s) / l[i * n + i]
        i -= 1


def logdiag(l: R, n: int) -> float:
    s: float = 0.0
    for i in range(0, n):
        s += log(l[i * (n + 1)])
    return s


def exact_fit(x: R, y: R, n: int, d: int, inv: R, variance: float, noise: float, l: W, alpha: W) -> bool:
    a: W = alloc(n * n)
    gram_self(x, n, d, inv, variance, -1, a)
    ok: bool = chol(a, n, noise, l)
    release(a)
    if ok:
        forward(l, n, y, 0, alpha, 0, 0)
        backward(l, n, alpha)
    return ok


def weights(l: R, alpha: R, n: int, out: W) -> None:
    e: W = alloc(n)
    c: W = alloc(n)
    for i in range(0, n):
        e[i] = 1.0
        for j in range(0, i):
            c[j] = 0.0
        forward(l, n, e, 0, c, 0, i)
        backward(l, n, c)
        e[i] = 0.0
        for j in range(0, n):
            out[i * n + j] = alpha[i] * alpha[j] - c[j]
    release(c)
    release(e)


def exact_eval(t: R, x: R, y: R, n: int, d: int, g: W) -> float:
    for p in range(0, d + 2):
        if not isfinite(t[p]) or t[p] < -24.0 or t[p] > 24.0:
            return -1.0e300
    inv: W = alloc(d)
    inverses(t, d, inv)
    v: float = exp(t[0])
    noise: float = exp(t[d + 1])
    l: W = alloc(n * n)
    alpha: W = alloc(n)
    if not exact_fit(x, y, n, d, inv, v, noise + 1.0e-10, l, alpha):
        release(alpha)
        release(l)
        release(inv)
        return -1.0e300
    value: float = -0.5 * dot(y, alpha, 0, 0, n) - (logdiag(l, n) + float(n) * 0.9189385332046727)
    w: W = alloc(n * n)
    a: W = alloc(n * n)
    weights(l, alpha, n, w)
    for p in range(0, d + 1):
        gram_self(x, n, d, inv, v, p, a)
        g[p] = 0.5 * dot(a, w, 0, 0, n * n)
    tr: float = 0.0
    for i in range(0, n):
        tr += w[i * (n + 1)]
    g[d + 1] = (0.5 * noise) * tr
    release(a)
    release(w)
    release(alpha)
    release(l)
    release(inv)
    return value


def direction(g: R, p: int, s: R, y: R, rho: R, mem: int, scale: float, out: W, alpha: W) -> None:
    for j in range(0, p):
        out[j] = g[j]
    for i in range(0, mem):
        a: float = rho[i] * dot(s, out, i * p, 0, p)
        alpha[i] = a
        for j in range(0, p):
            out[j] -= a * y[i * p + j]
    for j in range(0, p):
        out[j] *= scale
    i: int = mem - 1
    while i >= 0:
        b: float = rho[i] * dot(y, out, i * p, 0, p)
        for j in range(0, p):
            out[j] += (alpha[i] - b) * s[i * p + j]
        i -= 1


def steepest(g: R, p: int, out: W) -> None:
    peak: float = 1.0
    for j in range(0, p):
        v: float = g[j] if g[j] >= 0.0 else -g[j]
        if v > peak:
            peak = v
    inv: float = 1.0 / peak
    for j in range(0, p):
        out[j] = g[j] * inv


def line_search(t: R, x: R, y: R, n: int, d: int, v: float, dir: R, slope: float,
                u: W, g: W, best_u: W, best_g: W) -> float:
    lo: float = 0.0
    hi: float = -1.0
    step: float = 1.0
    best: float = v
    for i in range(0, 28):
        if step == lo or step == hi:
            break
        for j in range(0, d + 2):
            u[j] = step * dir[j] + t[j]
        val: float = exact_eval(u, x, y, n, d, g)
        slope2: float = dot(dir, g, 0, 0, d + 2)
        target: float = v + 0.0001 * (step * slope)
        if val == -1.0e300 or not isfinite(slope2) or val < target or val < v:
            hi = step
            step = (lo + step) * 0.5
        else:
            bound: float = 0.9 * slope
            if slope2 >= -bound and slope2 <= bound:
                return val
            if val > best:
                best = val
                for j in range(0, d + 2):
                    best_u[j] = u[j]
                    best_g[j] = g[j]
            if slope2 < 0.0:
                hi = step
                step = (lo + step) * 0.5
            else:
                lo = step
                step = (2.0 * step) if hi < 0.0 else (step + hi) * 0.5
    if best > v:
        for j in range(0, d + 2):
            u[j] = best_u[j]
            g[j] = best_g[j]
        return best
    return -1.0e300


def checksum(a: R, n: int) -> float:
    z: float = 0.0
    for i in range(0, n):
        z += float(i + 1) * a[i]
    return z


def exact(out: W) -> None:
    n: int = 256
    d: int = 8
    p: int = 10
    x: W = alloc(n * d)
    y: W = alloc(n)
    data(n * d, 11, x)
    observations(x, n, d, y)
    exact_targets(x, n, y)
    t: W = alloc(p)
    u: W = alloc(p)
    g: W = alloc(p)
    ng: W = alloc(p)
    best_u: W = alloc(p)
    best_g: W = alloc(p)
    dir: W = alloc(p)
    sh: W = alloc(p * 6)
    yh: W = alloc(p * 6)
    rho: W = alloc(6)
    alpha: W = alloc(6)
    for j in range(1, d + 1):
        t[j] = -0.6 - 0.05 * float(j)
    t[d + 1] = log(0.15)
    v: float = exact_eval(t, x, y, n, d, g)
    mem: int = 0
    accepted: int = 0
    scale: float = 1.0
    while accepted < 15:
        gg: float = dot(g, g, 0, 0, p)
        if sqrt(gg) <= 1.0e-10:
            break
        if mem == 0:
            steepest(g, p, dir)
        else:
            direction(g, p, sh, yh, rho, mem, scale, dir, alpha)
        slope: float = dot(dir, g, 0, 0, p)
        if not isfinite(slope) or slope <= 0.0:
            steepest(g, p, dir)
            slope = dot(dir, g, 0, 0, p)
        if not isfinite(slope) or slope <= 0.0:
            break
        val: float = line_search(t, x, y, n, d, v, dir, slope, u, ng, best_u, best_g)
        if val == -1.0e300:
            if mem == 0:
                break
            mem = 0
            scale = 1.0
        else:
            sy: float = 0.0
            yy: float = 0.0
            for j in range(0, p):
                a: float = u[j] - t[j]
                z: float = g[j] - ng[j]
                sy += a * z
                yy += z * z
            if sy > 0.0 and yy > 0.0 and isfinite(1.0 / sy) and isfinite(sy / yy) and sy / yy > 0.0:
                if mem < 6:
                    mem += 1
                i: int = mem - 1
                while i > 0:
                    rho[i] = rho[i - 1]
                    for j in range(0, p):
                        sh[i * p + j] = sh[(i - 1) * p + j]
                        yh[i * p + j] = yh[(i - 1) * p + j]
                    i -= 1
                rho[0] = 1.0 / sy
                scale = sy / yy
                for j in range(0, p):
                    sh[j] = u[j] - t[j]
                    yh[j] = g[j] - ng[j]
            for j in range(0, p):
                t[j] = u[j]
                g[j] = ng[j]
            v = val
            accepted += 1
    out[0] = v
    out[1] = checksum(g, p)
    out[2] = float(accepted)
    release(alpha)
    release(rho)
    release(yh)
    release(sh)
    release(dir)
    release(best_g)
    release(best_u)
    release(ng)
    release(g)
    release(u)
    release(t)
    release(y)
    release(x)


def transpose(a: R, n: int, m: int, out: W) -> None:
    for i in range(0, n):
        for j in range(0, m):
            out[j * n + i] = a[i * m + j]


def forward_rows(l: R, n: int, m: int, x: R, out: W) -> None:
    for i in range(0, n):
        forward(l, m, x, i * m, out, i * m, 0)


def b_matrix(ft: R, n: int, m: int, noise: float, out: W) -> None:
    for i in range(0, m):
        for j in range(0, i + 1):
            p: float = dot(ft, ft, i * n, j * n, n) / noise
            out[i * m + j] = (1.0 + p) if i == j else p


def sparse(out: W) -> None:
    n: int = 4096
    m: int = 64
    d: int = 4
    size: int = n * m
    noise: float = 0.04 + 1.0e-10
    x: W = alloc(n * d)
    z: W = alloc(m * d)
    y: W = alloc(n)
    inv: W = alloc(d)
    data(n * d, 11, x)
    observations(x, n, d, y)
    for i in range(0, m):
        for j in range(0, d):
            z[i * d + j] = x[i * 64 * d + j]
    for j in range(0, d):
        inv[j] = exp(-(-0.6 - 0.05 * float(j + 1)))
    ku: W = alloc(m * m)
    lu: W = alloc(m * m)
    gram_self(z, m, d, inv, 1.0, -1, ku)
    good_u: bool = chol(ku, m, 0.0, lu)
    c: W = alloc(size)
    f: W = alloc(size)
    ft: W = alloc(size)
    gram(x, z, n, m, d, inv, 1.0, -1, c)
    forward_rows(lu, n, m, c, f)
    transpose(f, n, m, ft)
    b: W = alloc(m * m)
    lb: W = alloc(m * m)
    b_matrix(ft, n, m, noise, b)
    good_b: bool = chol(b, m, 0.0, lb)
    rhs: W = alloc(m)
    w: W = alloc(m)
    for i in range(0, m):
        rhs[i] = dot(ft, y, i * n, 0, n) / noise
    forward(lb, m, rhs, 0, w, 0, 0)
    backward(lb, m, w)
    loss: float = 0.0
    for i in range(0, n):
        off: int = i * m
        e: float = y[i] - dot(f, w, off, 0, m)
        tr: float = 1.0 - dot(f, f, off, off, m)
        loss += e * e + (0.0 if tr < 0.0 else tr)
    quad: float = loss / noise + dot(w, w, 0, 0, m)
    norm: float = float(n) * (0.9189385332046727 + 0.5 * log(noise))
    e: float = -0.5 * quad - (norm + logdiag(lb, m))
    star: W = alloc(64)
    data(64, 127, star)
    cross: W = alloc(16 * m)
    pf: W = alloc(16 * m)
    pb: W = alloc(16 * m)
    gram(star, z, 16, m, d, inv, 1.0, -1, cross)
    forward_rows(lu, 16, m, cross, pf)
    forward_rows(lb, 16, m, pf, pb)
    mu: float = 0.0
    va: float = 0.0
    for i in range(0, 16):
        off: int = i * m
        mu += float(i + 1) * dot(pf, w, off, 0, m)
        v: float = (1.0 - dot(pf, pf, off, off, m)) + dot(pb, pb, off, off, m)
        va += float(i + 1) * (0.0 if v < 0.0 else v)
    out[0] = e if good_u and good_b else -1.0e300
    out[1] = mu
    out[2] = va
    release(pb)
    release(pf)
    release(cross)
    release(star)
    release(w)
    release(rhs)
    release(lb)
    release(b)
    release(ft)
    release(f)
    release(c)
    release(lu)
    release(ku)
    release(inv)
    release(y)
    release(z)
    release(x)


def zlogei(mu: float, sd: float, best: float) -> float:
    delta: float = mu - best
    if sd == 0.0:
        return log(delta) if delta > 0.0 else -1.0e300
    z: float = delta / sd
    if z > 8.0:
        return log(delta)
    lp: float = (-0.5 * z) * z - 0.9189385332046727
    if z < -3.0:
        x: float = -z
        a: float = 0.0
        j: int = 48
        while j > 0:
            a = float(j) / (x + a)
            j -= 1
        return (log(sd) + lp) + (log(a) - log(x + a))
    cdf: float = 0.5 * (1.0 + erf(z * 0.7071067811865475244))
    return log(sd) + log(exp(lp) + z * cdf)


def clip(x: float, lo: float, hi: float) -> float:
    return lo if x < lo else (hi if x > hi else x)


def halton(i: int, base: int) -> float:
    q: int = i
    w: float = 1.0 / float(base)
    acc: float = 0.0
    while q > 0:
        acc += w * float(q % base)
        q = q // base
        w = w / float(base)
    return acc


def score(a: float, b: float, x: R, n: int, inv: R, l: R, alpha: R, best: float, u: W, c: W, s: W) -> float:
    for i in range(0, n):
        if a == x[2 * i] and b == x[2 * i + 1]:
            return -1.0e300
    u[0] = a
    u[1] = b
    gram(u, x, 1, n, 2, inv, 1.0, -1, c)
    forward(l, n, c, 0, s, 0, 0)
    v: float = 1.0 - dot(s, s, 0, 0, n)
    mu: float = dot(c, alpha, 0, 0, n)
    return zlogei(-mu, sqrt(0.0 if v < 0.0 else v), -best)


def suggest(x: R, n: int, inv: R, l: R, alpha: R, best: float, a: float, b: float, c: float, d: float, out: W) -> None:
    u: W = alloc(2)
    v: W = alloc(n)
    s: W = alloc(n)
    start: int = 1 + 17 * n
    top: float = -1.0e300
    for group in range(0, 4):
        x0: float = a
        x1: float = b
        val: float = -1.0e300
        off: int = start + group * 10
        for i in range(off, off + 10):
            q: float = a + halton(i, 2) * (c - a)
            r: float = b + halton(i, 3) * (d - b)
            trial: float = score(q, r, x, n, inv, l, alpha, best, u, v, s)
            if trial > val:
                x0 = q
                x1 = r
                val = trial
        step: float = 0.125
        for j in range(0, 20):
            if step < 1.0e-8:
                break
            old: float = val
            base: float = x0
            for sign in range(0, 2):
                h: float = step if sign == 0 else -step
                q: float = clip(base + h * (c - a), a, c)
                if q != base:
                    trial: float = score(q, x1, x, n, inv, l, alpha, best, u, v, s)
                    if trial > val:
                        x0 = q
                        val = trial
            base = x1
            for sign in range(0, 2):
                h: float = step if sign == 0 else -step
                q: float = clip(base + h * (d - b), b, d)
                if q != base:
                    trial: float = score(x0, q, x, n, inv, l, alpha, best, u, v, s)
                    if trial > val:
                        x1 = q
                        val = trial
            if val == old:
                step *= 0.5
        if val > top:
            out[0] = x0
            out[1] = x1
            top = val
    release(s)
    release(v)
    release(u)


def branin(x: float, y: float) -> float:
    h: float = (y + 1.5915494309189535 * x) - (6.0 + 0.12918450914398066 * (x * x))
    return (10.0 + h * h) + 9.602112642270262 * cos(x)


def bayes(out: W) -> None:
    x: W = alloc(35 * 2)
    y: W = alloc(35)
    z: W = alloc(35)
    u: W = alloc(2)
    inv: W = alloc(2)
    inv[0] = 2.0
    inv[1] = 2.0
    best: int = 0
    for n in range(0, 35):
        if n < 7:
            u[0] = halton(n + 1, 2)
            u[1] = halton(n + 1, 3)
        else:
            center: float = 0.0
            for j in range(0, n):
                center += y[j]
            center = center / float(n)
            ss: float = 0.0
            for j in range(0, n):
                q: float = y[j] - center
                ss += q * q
            scale: float = sqrt(ss / float(n))
            if scale == 0.0:
                scale = 1.0
            for j in range(0, n):
                z[j] = (y[j] - center) / scale
            l: W = alloc(n * n)
            alpha: W = alloc(n)
            valid: bool = exact_fit(x, z, n, 2, inv, 1.0, 1.0e-10 + 1.0e-12, l, alpha)
            if not valid:
                release(alpha)
                release(l)
                release(inv)
                release(u)
                release(z)
                release(y)
                release(x)
                out[0] = -1.0e300
                return
            lo0: float = 0.0
            lo1: float = 0.0
            hi0: float = 1.0
            hi1: float = 1.0
            if n >= 15 and n % 3 != 0:
                radius: float = 0.15 / (1.0 + 0.25 * float(n - 15))
                lo0 = clip(x[2 * best] - radius, 0.0, 1.0)
                lo1 = clip(x[2 * best + 1] - radius, 0.0, 1.0)
                hi0 = clip(x[2 * best] + radius, 0.0, 1.0)
                hi1 = clip(x[2 * best + 1] + radius, 0.0, 1.0)
            suggest(x, n, inv, l, alpha, (y[best] - center) / scale, lo0, lo1, hi0, hi1, u)
            release(alpha)
            release(l)
        x[2 * n] = u[0]
        x[2 * n + 1] = u[1]
        y[n] = branin(-5.0 + 15.0 * u[0], 15.0 * u[1])
        if y[n] < y[best]:
            best = n
    out[0] = y[best]
    out[1] = 35.0
    release(inv)
    release(u)
    release(z)
    release(y)
    release(x)


def _main():
    # This sentinel separates shared scalar code from NumPy-specific adapters.
    work = sys.argv[1]
    f = {"exact": exact, "sparse": sparse, "branin": bayes}[work]
    out = alloc(3)
    start = time.perf_counter_ns()
    f(out)
    elapsed = (time.perf_counter_ns() - start) / 1e6
    scale = {"exact": 100.0, "sparse": 1e6, "branin": 1e5}[work]
    q = lambda v: int(v * scale + (-0.5 if v < 0 else 0.5))
    if work == "exact":
        stamp = f"{q(out[0])}:{q(out[1])}:{int(out[2])}"
    elif work == "sparse":
        stamp = f"{q(out[0])}:{q(out[1])}:{q(out[2])}"
    else:
        stamp = f"{q(out[0])}:{int(out[1])}"
    print(f"{work} {elapsed:.6f} {stamp}")


# Dense primitives for the NumPy arm. Lower-triangle Cholesky and triangular
# substitutions implement the same formulas; no general LU inverse or solver.
def np_gram(x, y, n, m, d, inv, variance, p, out):
    diff = (x[: n * d].reshape(n, 1, d) - y[: m * d].reshape(1, m, d)) * inv
    q = diff * diff
    s = q.sum(axis=2)
    v = np.sqrt(5.0 * s)
    h = 1.0 + v
    a = variance * np.exp(-v)
    out[:] = (a * (h + 1.6666666666666667 * s) if p <= 0 else a * (h * (1.6666666666666667 * q[:, :, p - 1]))).ravel()


def np_chol(a, n, shift, l):
    copy = a.reshape(n, n).copy()
    copy.ravel()[:: n + 1] += shift
    try:
        l[:] = np.linalg.cholesky(copy).ravel()
    except np.linalg.LinAlgError:
        return False
    return bool(np.all(l[:: n + 1] ** 2 > 4.440892098500626e-16 * copy.ravel()[:: n + 1]))


def np_solve(l, rhs, transpose=False):
    n = l.shape[0]
    x = rhs.copy()
    for j in (range(n - 1, -1, -1) if transpose else range(n)):
        x[j] /= l[j, j]
        if transpose:
            x[:j] -= l[j, :j, None] * x[j]
        else:
            x[j + 1 :] -= l[j + 1 :, j, None] * x[j]
    return x


def np_weights(l, alpha, n, out):
    ll = l.reshape(n, n)
    inv = np_solve(ll, np_solve(ll, np.eye(n)), True)
    out[:] = (alpha[:, None] * alpha - inv.T).ravel()


def np_forward_rows(l, n, m, x, out):
    out[:] = np_solve(l.reshape(m, m), x.reshape(n, m).T).T.ravel()


def np_transpose(a, n, m, out):
    out[:] = a.reshape(n, m).T.ravel()


def np_b_matrix(ft, n, m, noise, out):
    f = ft.reshape(m, n)
    out[:] = (f @ f.T / noise).ravel()
    out[:: m + 1] += 1.0


if __name__ == "__main__":
    dot = lambda a, b, i, j, n: float(a[i : i + n] @ b[j : j + n])
    gram, chol, weights = np_gram, np_chol, np_weights
    gram_self = lambda x, n, d, inv, v, p, out: np_gram(x, x, n, n, d, inv, v, p, out)
    forward_rows, transpose, b_matrix = np_forward_rows, np_transpose, np_b_matrix
    _main()
