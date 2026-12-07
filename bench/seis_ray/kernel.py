"""Scalar, typed foreign arms for the computational seismology benchmark.

The Python arm uses native binary64 scalar math on NumPy-owned buffers. The
other arms use the same loops with their native scalar math libraries.
"""
from math import cos, exp, floor, sin, sqrt
from time import perf_counter_ns as clock
import numpy as np

Array = Buffer = memoryview


def alloc(n: int) -> Buffer:
    return memoryview(np.zeros(n, dtype=np.float64))


def drop(a: Buffer) -> None:
    pass  # Corresponds to free in the C arm.


def require(ok: bool) -> None:
    if not ok:
        raise ValueError('invalid benchmark result')


def mark(h: int, x: int) -> int:
    return ((h ^ x) * 65599) & 0xFFFFFFFF


# Typed numeric kernel.
def digest(v: Array, n: int, seed: int) -> int:
    h = seed
    for i in range(n):
        require(abs(v[i]) < 1e10)
        h = mark(h, int(floor(0.5 + v[i] * 100000.0)))
    return h


def maximum(a: float, b: float) -> float:
    if a > b:
        return a
    return b


def minimum(a: float, b: float) -> float:
    if a < b:
        return a
    return b


def normal2(c: float, v: float) -> float:
    return ((v - c) / v) * (1.0 + c / v)


def block(w: float, kh: float, o: int, b: Buffer) -> None:
    if w == 0.0:
        b[o] = 1.0
        b[o + 1] = -kh
        b[o + 2] = 1.0
        return
    if w < 0.0:
        q = sqrt(-w)
        u = q * kh
        b[o] = cos(u)
        b[o + 1] = -sin(u) / q
        b[o + 2] = 1.0
        return
    q = sqrt(w)
    u = q * kh
    e = exp(-u)
    e2 = e * e
    g = 0.0
    if u < 1e-4:
        g = kh * (1.0 + u * (-1.0 + u * (0.6666666666666666 + u * -0.3333333333333333)))
    else:
        g = (0.5 * (1.0 - e2)) / q
    b[o] = 0.5 * (1.0 + e2)
    b[o + 1] = -g
    b[o + 2] = e


def secular(m: Array, f: float, c: float, bfr: Buffer) -> float:
    k = (6.283185307179586 * f) / c
    rho = m[23]
    vs = m[22]
    q = rho * (c * c)
    a = 2.0 * (rho * (vs * vs))
    b = a - q
    p = sqrt(normal2(c, m[21]))
    s = sqrt(normal2(c, vs))
    ps = p * s
    x = 1.0 - ps
    y = b - a * ps
    z = -q * s
    v = q * p
    w = (a * a) * ps - b * b
    for layer in range(5):
        j = (4 - layer) * 4
        vs = m[j + 2]
        rho = m[j + 3]
        q = rho * (c * c)
        a = 2.0 * (rho * (vs * vs))
        b = a - q
        ab = a * b
        a2 = a * a
        b2 = b * b
        apb = a + b
        wp = normal2(c, m[j + 1])
        ws = normal2(c, vs)
        kh = k * m[j]
        pp = (apb * y - ab * x) + w
        ps00 = (a2 * x - (2.0 * a) * y) - w
        ps01 = q * z
        ps10 = -(q * v)
        ps11 = ((2.0 * b) * y - b2 * x) + w
        block(wp, kh, 0, bfr)
        block(ws, kh, 3, bfr)
        cp = bfr[0]
        sp = bfr[1]
        cs = bfr[3]
        ss = bfr[4]
        sp1 = wp * sp
        ss1 = ws * ss
        u00 = cp * ps00 + sp * ps10
        u01 = cp * ps01 + sp * ps11
        u10 = sp1 * ps00 + cp * ps10
        u11 = sp1 * ps01 + cp * ps11
        p0 = (bfr[2] * bfr[5]) * pp
        p1 = cs * u00 + ss * u01
        p2 = ss1 * u00 + cs * u01
        p3 = cs * u10 + ss * u11
        p4 = ss1 * u10 + cs * u11
        xx = 2.0 * p0 + (p1 - p4)
        yy = apb * p0 + (b * p1 - a * p4)
        zz = q * p2
        vv = -(q * p3)
        ww = a2 * p4 - ((2.0 * ab) * p0 + b2 * p1)
        s = maximum(maximum(maximum(abs(xx), abs(yy)), maximum(abs(zz), abs(vv))), abs(ww))
        require(s > 0.0)
        x = xx / s
        y = yy / s
        z = zz / s
        v = vv / s
        w = ww / s
    return w


def interpolation(a: float, b: float, c: float, fa: float, fb: float, fc: float) -> float:
    if fa == fc or fb == fc or fa == fb:
        return b - fb * ((b - a) / (fb - fa))
    return (a * ((fb / (fa - fb)) * (fc / (fa - fc))) + b * ((fa / (fb - fa)) * (fc / (fb - fc)))) + c * ((fa / (fc - fa)) * (fb / (fc - fb)))


def between(x: float, a: float, b: float) -> bool:
    return (a < x and x < b) or (b < x and x < a)


def opposite(a: float, b: float) -> bool:
    return (a < 0.0) != (b < 0.0)


def brent(m: Array, f: float, left: float, right: float, fl: float, fr: float, v: Buffer) -> float:
    a = left
    b = right
    fa = fl
    fb = fr
    if abs(fa) < abs(fb):
        a = right
        b = left
        fa = fr
        fb = fl
    c = a
    fc = fa
    d = c
    bisected = True
    for it in range(128):
        tol = 3e-16 * b
        if fb == 0.0 or abs(b - a) < tol:
            return b
        z = interpolation(a, b, c, fa, fb, fc)
        span = abs(c - d)
        if bisected:
            span = abs(b - c)
        fallback = not between(z, a + 0.25 * (b - a), b) or not (abs(z - b) < 0.5 * span) or span < tol
        s = z
        if fallback:
            s = a + 0.5 * (b - a)
        fs = secular(m, f, s, v)
        if fs == 0.0:
            return s
        if s == a or s == b:
            return b
        d = c
        c = b
        fc = fb
        bisected = fallback
        if opposite(fa, fs):
            b = s
            fb = fs
        else:
            a = s
            fa = fs
        if abs(fa) < abs(fb):
            z = a
            a = b
            b = z
            z = fa
            fa = fb
            fb = z
    require(False)
    return 0.0


def phase(m: Array, f: float, v: Buffer) -> float:
    lo = 0.5 * m[2]
    hi = m[22]
    a = lo
    fa = secular(m, f, a, v)
    for i in range(1, 97):
        b = hi
        if i < 96:
            step = float(i) / 96.0
            if step < 0.5:
                b = lo + (2.0 * step) * lo
            else:
                x = 2.0 * step - 1.0
                b = m[2] / sqrt(1.0 - (x * x) * normal2(m[2], hi))
        fb = secular(m, f, b, v)
        if fa != 0.0 and ((fb == 0.0 and i < 96) or (fb != 0.0 and opposite(fa, fb))):
            return brent(m, f, a, b, fa, fb, v)
        a = b
        fa = fb
    require(False)
    return 0.0


def nearby(m: Array, f: float, c: float, tmp: Buffer) -> float:
    lo = 0.5 * m[2]
    hi = m[22]
    width = 2e-8 * c
    for i in range(7):
        a = maximum(lo, c - width)
        b = c + width
        if b >= hi:
            b = hi - 2e-16 * hi
        require(a < b)
        fa = secular(m, f, a, tmp)
        fb = secular(m, f, b, tmp)
        if fa == 0.0:
            return a
        if fb == 0.0:
            return b
        if opposite(fa, fb):
            return brent(m, f, a, b, fa, fb, tmp)
        width = width * 4.0
    require(False)
    return 0.0


def dispersion(m: Array, fs: Array) -> int:
    tmp = alloc(6)
    v = alloc(400)
    for i in range(200):
        f = fs[i]
        c = phase(m, f, tmp)
        df = 4e-6 * f
        up = f + df
        down = f - df
        a = nearby(m, up, c, tmp)
        b = nearby(m, down, c, tmp)
        v[2 * i] = c
        v[2 * i + 1] = c / (1.0 - (f / c) * ((a - b) / (up - down)))
    hsh = digest(v, 400, 1)
    drop(v)
    drop(tmp)
    return hsh


def qlane(p: float, v: float, out: Buffer, i: int) -> None:
    u = p * v
    d = (v * (1.0 / v - p)) * (1.0 + u)
    out[i] = 0.0
    out[i + 1] = 0.0
    if d < 0.0:
        out[i + 1] = sqrt(-d) / v
    else:
        out[i] = sqrt(d) / v


def abs2(a: Array, i: int) -> float:
    return a[i] * a[i] + a[i + 1] * a[i + 1]


def zoep(v1: float, w1: float, r1: float, v2: float, w2: float, r2: float, angle: float, out: Buffer, vertical: Buffer) -> None:
    p = sin(angle) / v1
    q = cos(angle) / v1
    qlane(p, v2, vertical, 0)
    qlane(p, w1, vertical, 2)
    qlane(p, w2, vertical, 4)
    p2r = vertical[0]
    p2i = vertical[1]
    s1r = vertical[2]
    s1i = vertical[3]
    s2r = vertical[4]
    s2i = vertical[5]
    pp = p * p
    u1 = p * w1
    u2 = p * w2
    d = 2.0 * (r2 * (w2 * w2) - r1 * (w1 * w1))
    de = 2.0 * (r2 * (u2 * u2) - r1 * (u1 * u1))
    a = (r2 - r1) - de
    b = r2 - de
    c = r1 + de
    bp = b * q
    cpr = c * p2r
    cpi = c * p2i
    lr = bp + cpr
    li = cpi
    fr = b * s1r + c * s2r
    fi = b * s1i + c * s2i
    g0r = d * (q * s2r)
    g0i = d * (q * s2i)
    gr = a - g0r
    gi = -g0i
    hr = a + (-d) * (p2r * s1r - p2i * s1i)
    hi = (-d) * (p2r * s1i + p2i * s1r)
    dr = (lr * fr - li * fi) + pp * (gr * hr - gi * hi)
    di = (lr * fi + li * fr) + pp * (gr * hi + gi * hr)
    d2 = dr * dr + di * di
    ir = dr / d2
    ii = -di / d2
    pr = ((bp - cpr) * fr + cpi * fi) - pp * ((a + g0r) * hr - g0i * hi)
    pi = ((bp - cpr) * fi - cpi * fr) - pp * ((a + g0r) * hi + g0i * hr)
    amp = 2.0 * (q * v1)
    x = (-amp * p) / w1
    sr = x * (a * b + (c * d) * (p2r * s2r - p2i * s2i))
    si = x * ((c * d) * (p2r * s2i + p2i * s2r))
    x = (amp * r1) / v2
    tr = x * fr
    ti = x * fi
    x = (-amp * (r1 * p)) / w2
    ur = x * hr
    ui = x * hi
    out[0] = ir * pr - ii * pi
    out[1] = ir * pi + ii * pr
    out[2] = ir * sr - ii * si
    out[3] = ir * si + ii * sr
    out[4] = ir * tr - ii * ti
    out[5] = ir * ti + ii * tr
    out[6] = ir * ur - ii * ui
    out[7] = ir * ui + ii * ur
    den = ((r1 * v1) * v1) * q
    out[8] = abs2(out, 0)
    out[9] = (((r1 * w1) * w1) * (s1r * abs2(out, 2))) / den
    out[10] = (((r2 * v2) * v2) * (p2r * abs2(out, 4))) / den
    out[11] = (((r2 * w2) * w2) * (s2r * abs2(out, 6))) / den


def scattering() -> int:
    out = alloc(12)
    vert = alloc(6)
    h = 1
    for i in range(20000):
        a = 1.5707 * (float(i) / 19999.0)
        j = i % 3
        if j == 0:
            zoep(6.0, 3.2, 2.6, 9.0, 6.5, 3.1, a, out, vert)
        elif j == 1:
            zoep(9.0, 6.5, 3.1, 6.0, 3.2, 2.6, a, out, vert)
        else:
            zoep(6.0, 3.2, 2.6, 8.0, 4.5, 3.1, a, out, vert)
        h = digest(out, 12, h)
    drop(vert)
    drop(out)
    return h


def hpart(a: float, b: float, lo: float, hi: float) -> float:
    return maximum(0.0, minimum(b, hi) - maximum(a, lo))


def rayint(m: Array, a: float, b: float, j: int, vmax: float, u: float, den: float, tau: bool) -> float:
    lo = 0.0
    acc = 0.0
    for i in range(6):
        k = 4 * i
        hi = lo + m[k]
        if i == 5:
            hi = b
        h = hpart(a, b, lo, hi)
        if h > 0.0:
            v = m[k + j]
            s = v / vmax
            w = sqrt(1.0 + (u * u) * ((1.0 - s) * (1.0 + s)))
            if tau:
                acc = acc + (h * (w / den)) / v
            else:
                acc = acc + (h * (u * s)) / w
        lo = hi
    return acc


def range_slope(m: Array, a: float, b: float, j: int, vmax: float, u: float, out: Buffer) -> None:
    lo = 0.0
    xx = 0.0
    slope = 0.0
    for i in range(6):
        if b <= lo:
            break
        k = 4 * i
        hi = lo + m[k]
        if i == 5:
            hi = b
        h = hpart(a, b, lo, hi)
        if h > 0.0:
            s = m[k + j] / vmax
            w2 = 1.0 + (u * u) * ((1.0 - s) * (1.0 + s))
            v = (h * s) / sqrt(w2)
            xx = xx + u * v
            slope = slope + v / w2
        lo = hi
    out[0] = xx
    out[1] = slope


def trace(m: Array, s: int, x: float, source: float, rec: float, out: Buffer) -> None:
    a = minimum(source, rec)
    b = maximum(source, rec)
    down = source < rec
    vmax = 0.0
    hmax = 0.0
    vsrc = m[20 + s]
    lo = 0.0
    looking = True
    for i in range(6):
        j = 4 * i
        hi = lo + m[j]
        if i == 5:
            hi = b
        v = m[j + s]
        if looking and (i == 5 or source < hi or (not down and source == hi)):
            vsrc = v
            looking = False
        h = hpart(a, b, lo, hi)
        if h > 0.0:
            if v > vmax:
                vmax = v
                hmax = h
            elif v == vmax:
                hmax = hmax + h
        lo = hi
    if hmax == 0.0:
        out[0] = x / vsrc
        out[1] = 0.0
        if x != 0.0:
            out[1] = 1.0 / vsrc
        out[2] = 0.0
        return
    lo = 0.0
    hi = minimum(x / hmax, 1e60)
    u = hi
    start = x / (b - a)
    if b - a != hmax and start <= hi and x != 0.0:
        u = start
        for it in range(256):
            range_slope(m, a, b, s, vmax, u, out)
            e = x - out[0]
            tol = 2e-16 * x
            if e == 0.0 or (e < tol and e > -tol):
                break
            if e > 0.0:
                lo = u
            else:
                hi = u
            raw = u + e / out[1]
            step = raw
            if not (lo < raw and raw < hi):
                step = 0.5 * (lo + hi)
            if raw == u or step == lo or step == hi:
                break
            u = step
    den = sqrt(1.0 + u * u)
    p = (u / den) / vmax
    ratio = vsrc / vmax
    q = 0.0
    if ratio <= 1.0:
        q = (sqrt(1.0 + (u * u) * ((1.0 - ratio) * (1.0 + ratio))) / den) / vsrc
    if down:
        q = -q
    out[0] = p * x + rayint(m, a, b, s, vmax, u, den, True)
    out[1] = p
    out[2] = q


def product(row: Array, e: float, out: Buffer) -> None:
    for i in range(4):
        for k in range(i, 4):
            j = 4 * i + k
            out[j] = out[j] + row[i] * row[k]
        out[16 + i] = out[16 + i] + row[i] * e
    out[20] = out[20] + e * e


def normal(m: Array, s: Array, g: Array, geom: bool, out: Buffer, row: Buffer, tmp: Buffer) -> None:
    for j in range(21):
        out[j] = 0.0
    for i in range(12):
        j = i * 5
        e = 0.0
        if geom:
            row[0] = s[j] - s[0]
            row[1] = s[j + 1] - s[1]
            row[2] = s[j + 2] - s[2]
        else:
            x = g[0] - s[j]
            y = g[1] - s[j + 1]
            d = sqrt(x * x + y * y)
            k = 1 + int(s[j + 4])
            trace(m, k, d, g[2], s[j + 2], tmp)
            q = 0.0
            if d > 0.0:
                q = tmp[1] / d
            row[0] = q * x
            row[1] = q * y
            row[2] = tmp[2]
            e = (s[j + 3] - g[3]) - tmp[0]
        row[3] = 1.0
        product(row, e, out)


def factor(a: Array, damp: float, active: bool, l: Buffer) -> None:
    for i in range(4):
        ri = 4 * i
        diag = a[ri + i]
        for j in range(i + 1):
            if active and (i == 2 or j == 2):
                l[ri + j] = 0.0
                if i == j:
                    l[ri + j] = 1.0
            else:
                rj = 4 * j
                u = 0.0
                for k in range(j):
                    u = u + l[ri + k] * l[rj + k]
                v = a[rj + i] - u
                if i == j:
                    q = v + damp * diag
                    require(q > 0.0 and q > 1e-14 * diag)
                    l[ri + j] = sqrt(q)
                else:
                    l[ri + j] = v / l[rj + j]


def substitute(l: Array, v: Buffer) -> None:
    for i in range(4):
        u = 0.0
        for j in range(i):
            u = u + l[4 * i + j] * v[j]
        v[i] = (v[i] - u) / l[5 * i]
    for j in range(4):
        i = 3 - j
        u = 0.0
        for k in range(j):
            t = 3 - k
            u = u + l[4 * t + i] * v[t]
        v[i] = (v[i] - u) / l[5 * i]


def stationary(a: Array, b: Array) -> bool:
    for i in range(4):
        if not (abs(a[i] - b[i]) < 8e-15 * (1.0 + abs(a[i]))):
            return False
    return True


def active_depth(a: Array, g: Array) -> bool:
    return g[2] == 0.0 and a[18] < 0.0


def converged(a: Array, g: Array, tol: float) -> bool:
    active = active_depth(a, g)
    scale = tol * sqrt(maximum(1.0, a[20]))
    for i in range(4):
        if not (abs(a[16 + i]) <= scale * sqrt(a[5 * i]) or (i == 2 and active)):
            return False
    return True


def stalled(a: Array, b: Array, g: Array) -> bool:
    return abs(a[20] - b[20]) <= 8e-15 * a[20] and converged(a, g, 1e-8)


def locate(m: Array, s: Array, g: Buffer, out: Buffer, a: Buffer, b: Buffer, l: Buffer, row: Buffer, tmp: Buffer, p: Buffer) -> None:
    normal(m, s, g, True, a, row, tmp)
    factor(a, 0.0, False, l)
    normal(m, s, g, False, a, row, tmp)
    d = 1e-3
    done = False
    for it in range(65):
        if a[20] < 1e-30 or converged(a, g, 1e-12):
            done = True
            break
        require(it < 64 and d <= 1e16)
        active = active_depth(a, g)
        factor(a, d, active, l)
        for i in range(4):
            row[i] = a[16 + i]
        if active:
            row[2] = 0.0
        substitute(l, row)
        for i in range(4):
            p[i] = g[i] + row[i]
        p[2] = maximum(0.0, p[2])
        normal(m, s, p, False, b, row, tmp)
        if b[20] < a[20]:
            small = stalled(b, a, p) or (stationary(g, p) and converged(b, p, 1e-9))
            for i in range(4):
                g[i] = p[i]
            for i in range(21):
                a[i] = b[i]
            if small:
                done = True
                break
            if d >= 1e-15:
                d = d * 0.25
        elif stalled(a, b, g):
            done = True
            break
        else:
            d = d * 8.0
    require(done)
    active = active_depth(a, g)
    factor(a, 0.0, active, l)
    for i in range(4):
        out[i] = g[i]
    out[4] = sqrt(a[20] / 12.0)
    variance = a[20] / 8.0
    if active:
        variance = a[20] / 9.0
    for j in range(4):
        for k in range(4):
            row[k] = 0.0
        if not (active and j == 2):
            row[j] = 1.0
            substitute(l, row)
        for k in range(4):
            out[5 + 4 * k + j] = variance * row[k]


def locations(m: Array) -> int:
    s = alloc(60)
    g = alloc(4)
    out = alloc(21)
    a = alloc(21)
    b = alloc(21)
    l = alloc(16)
    row = alloc(4)
    tmp = alloc(3)
    p = alloc(4)
    h = 1
    for i in range(100):
        x = 2.0 + 0.05 * float(i % 23)
        y = -3.0 - 0.03125 * float(i % 17)
        z = 9.25 + 0.125 * float(i % 29)
        t0 = 40.0 + 0.25 * float(i)
        for k in range(12):
            j = 5 * k
            theta = float(k) * 0.5235987755982988
            u = 8.0 + 1.15 * float(k)
            xx = u * cos(theta)
            yy = u * sin(theta)
            zz = 0.61 * float((5 * k) % 11)
            dist = sqrt(xx * xx + yy * yy)
            shear = k % 2
            trace(m, 1 + shear, dist, z, zz, tmp)
            s[j] = xx + x
            s[j + 1] = yy + y
            s[j + 2] = zz
            s[j + 3] = t0 + tmp[0]
            s[j + 4] = float(shear)
        g[0] = x - 0.55
        g[1] = y + 0.40
        g[2] = z - 1.10
        g[3] = t0 - 0.45
        locate(m, s, g, out, a, b, l, row, tmp, p)
        h = digest(out, 21, digest(s, 60, h))
    drop(s)
    drop(g)
    drop(out)
    drop(a)
    drop(b)
    drop(l)
    drop(row)
    drop(tmp)
    drop(p)
    return h


def model() -> Buffer:
    m = alloc(24)
    m[0] = 2.0
    m[1] = 5.4
    m[2] = 2.9
    m[3] = 2.4
    m[4] = 3.0
    m[5] = 5.6
    m[6] = 3.05
    m[7] = 2.55
    m[8] = 4.0
    m[9] = 6.4
    m[10] = 3.55
    m[11] = 2.7
    m[12] = 5.0
    m[13] = 6.65
    m[14] = 3.7
    m[15] = 2.8
    m[16] = 7.0
    m[17] = 7.2
    m[18] = 4.1
    m[19] = 3.05
    m[20] = 30.0
    m[21] = 8.0
    m[22] = 4.6
    m[23] = 3.25
    return m


def bench() -> None:
    m = model()
    fs = alloc(200)
    for i in range(200):
        fs[i] = 0.03 + float(i) * 0.00065
    w1 = 0
    w2 = 0
    w3 = 0
    for rep in range(5):
        w1 = dispersion(m, fs)
        w2 = scattering()
        w3 = locations(m)
    a = clock()
    h1 = dispersion(m, fs)
    b = clock()
    h2 = scattering()
    c = clock()
    h3 = locations(m)
    d = clock()
    require(w1 == h1 and w2 == h2 and w3 == h3)
    print(b - a, c - b, d - c, h1, h2, h3)
    drop(m)
    drop(fs)


if __name__ == '__main__':
    bench()
