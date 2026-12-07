"""Same scalar algorithms on native binary64 lanes in all five comparison arms.

The Python arm uses NumPy-owned contiguous buffers and scalar libm calls.
Only the typed numeric section is translated; the emitter rejects other syntax.
"""
from math import atan2, cos, exp, floor, log, sin, sqrt
from time import perf_counter_ns as clock
import numpy as np

Array = Buffer = memoryview


def alloc(n: int) -> Buffer:
    return memoryview(np.zeros(n, dtype=np.float64))


def drop(a: Buffer) -> None:
    pass  # The C emitter lowers this to free.


def require(ok: bool) -> None:
    if not ok:
        raise ValueError('invalid benchmark result')


def mark(h: int, x: int) -> int:
    return ((h ^ x) * 65599) & 0xFFFFFFFF


# Typed numeric kernel.
def quant(h: int, x: float) -> int:
    require(abs(x) < 1e9)
    return mark(h, int(floor(0.5 + x * 100000.0)))


def digest(buf: Array, n: int, seed: int) -> int:
    h = seed
    for i in range(n):
        h = quant(h, buf[i])
    return h


def mackenzie(t: float, s: float, d: float) -> float:
    ct = t * (4.591 + t * (-0.05304 + 0.0002374 * t))
    cs = (s - 35.0) * (1.340 + -0.01025 * t)
    cd = d * (0.01630 + d * (0.0000001675 + -0.0000000000007139 * (t * d)))
    return 1448.96 + ((ct + cs) + (cd + -3.637978807091713e-14))


def water(t: float) -> float:
    if t > 20.0:
        return 0.0003964 + t * (-0.00001146 + t * (0.000000145 + -0.00000000065 * t))
    return 0.0004937 + t * (-0.0000259 + t * (0.000000911 + -0.000000015 * t))


def fg(hz: float, t: float, s: float, d: float, ph: float) -> float:
    f = hz * 0.001
    f2 = f * f
    tk = t + 273.0
    c = ((1412.0 + 3.21 * t) + 1.19 * s) + 0.0167 * d
    a1 = (8.86 / c) * exp(2.302585092994046 * (0.78 * ph - 5.0))
    r1 = (2.8 * sqrt(s / 35.0)) * exp(2.302585092994046 * (4.0 - 1245.0 / tk))
    a2 = (21.44 * s / c) * (1.0 + 0.025 * t)
    r2 = (8.17 * exp(2.302585092994046 * (8.0 - 1990.0 / tk))) / (1.0 + 0.0018 * (s - 35.0))
    p2 = 1.0 + d * (-0.000137 + 0.0000000062 * d)
    p3 = 1.0 + d * (-0.0000383 + 0.00000000049 * d)
    x = a1 * (f2 * r1 / (f2 + r1 * r1))
    y = (a2 * p2) * (f2 * r2 / (f2 + r2 * r2))
    return (x + y) + (water(t) * p3) * f2


def grid() -> int:
    h = 1
    for i in range(50000):
        t = 0.03125 * float(i % 961)
        s = 30.0 + 0.03125 * float((i * 11) % 321)
        d = float((i * 19) % 8001)
        f = 100.0 + float((i * 1237) % 999901)
        ph = 7.5 + 0.0078125 * float((i * 3) % 129)
        h = quant(quant(h, mackenzie(t, s, d)), fg(f, t, s, d, ph))
    return h


def setup_profile(pf: Buffer) -> None:
    for i in range(17):
        z = 250.0 * float(i)
        eta = (2.0 / 1300.0) * (z - 1300.0)
        pf[2 * i] = z
        pf[2 * i + 1] = 1500.0 + (1500.0 * 0.00737) * (eta + (exp(-eta) - 1.0))


def gradient(pf: Array, i: int) -> float:
    return (pf[i + 3] - pf[i + 1]) / (pf[i + 2] - pf[i])


def angle_time(s: float, q: float) -> float:
    x = log((1.0 + abs(s)) / q)
    if s < 0.0:
        return -x
    return x


def elapsed(p: float, g: float, h: float, s0: float, q0: float, s1: float, q1: float) -> float:
    a = p * h
    d = g * a
    den = q0 * q0 + s0 * d
    u = d / den
    if abs(u) < 0.008:
        v = u * u
        ratio = 1.0 + v * (0.3333333333333333 + v * (0.2 + v * 0.14285714285714285))
        return (a / den) * ratio
    if abs(u) < 0.5:
        return (a / den) * (0.5 * log((1.0 + u) / (1.0 - u)) / u)
    return (angle_time(s0, q0) - angle_time(s1, q1)) / g


def bottom(c: float, s: float, q: float, w: Buffer) -> None:
    # The library interface takes the grazing angle, then reconstructs its sine and cosine.
    theta = atan2(abs(s), q)
    q2 = (1700.0 / c) * cos(theta)
    a = (1650.0 * 1700.0) * sin(theta)
    z = 1025.0 * c
    if q2 > 1.0:
        b = z * sqrt((q2 - 1.0) * (q2 + 1.0))
        d = a * a + b * b
        w[0] = ((a - b) * (a + b)) / d
        w[1] = (-2.0 * (a * b)) / d
    else:
        b = z * sqrt((1.0 - q2) * (1.0 + q2))
        w[0] = (a - b) / (a + b)
        w[1] = 0.0


def trace(pf: Array, theta: float, out: Buffer, j: int, w: Buffer) -> None:
    z = 900.0
    lo = 0
    hi = 16
    for k in range(16):
        if hi - lo <= 1:
            break
        mid = (lo + hi) // 2
        if z < pf[2 * mid]:
            hi = mid
        else:
            lo = mid
    i = 2 * lo
    c = pf[i + 1] + gradient(pf, i) * (z - pf[i])
    s = sin(theta)
    ds = cos(theta)
    p = ds / c
    dp = -s / c
    jac = 0.0
    tau = 0.0
    re = 1.0
    im = 0.0
    x = 0.0
    done = False
    for step in range(512):
        g = gradient(pf, i)
        pg = p * g
        h = 50000.0 - x
        q = p * c
        k = i
        down = s > 0.0 or (s == 0.0 and g < 0.0)
        if down:
            k = i + 2
        zb = pf[k]
        cb = pf[k + 1]
        qb = p * cb
        dz = zb - z
        s2 = s * s - ((pg * dz) * (q + qb))
        kind = 0
        sb = s
        hb = 0.0
        if dz != 0.0:
            if g == 0.0:
                if s != 0.0:
                    hb = dz * q / s
                else:
                    hb = h * 2.0
            else:
                if s2 <= 0.0:
                    kind = 1
                    hb = s / pg
                    zb = z + hb * (s / (q + 1.0))
                    cb = 1.0 / p
                    sb = 0.0
                else:
                    sb = sqrt(s2)
                    if not down:
                        sb = -sb
                    hb = (dz * (q + qb)) / (s + sb)
        if h < hb:
            done = True
            d = (g * p) * h
            sb = s - d
            q1 = sqrt(q * q + d * (s + sb))
            dz = h * ((s + sb) / (q + q1))
            zb = z + dz
            cb = c + g * dz
        else:
            done = h <= hb
            h = hb
        q1 = p * cb
        ds1 = ds - (g * dp) * h
        dq0 = (-1.0 * (s * ds)) / q
        dq1 = (-1.0 * (sb * ds1)) / q1
        qsum = q + q1
        slope = (s + sb) / qsum
        jac = jac + h * (((ds + ds1) - slope * (dq0 + dq1)) / qsum)
        if h != 0.0:
            tau = tau + elapsed(p, g, h, s, q, sb, q1)
        x = x + h
        z = zb
        c = cb
        s = sb
        ds = ds1
        if done:
            break
        if kind == 0:
            dx = ((-1.0 * jac) * p * c) / s
            if k == 0 or k == 32:
                if k == 0:
                    w[0] = -1.0
                    w[1] = 0.0
                else:
                    bottom(c, s, q1, w)
                r1 = re * w[0] - im * w[1]
                im = re * w[1] + im * w[0]
                re = r1
                s = -s
                jac = -jac
                ds = -ds + ((2.0 * g) * p) * dx
            else:
                if down:
                    i = i + 2
                else:
                    i = i - 2
                ds = ds + (p * (gradient(pf, i) - g)) * dx
    require(done)
    out[j] = theta
    out[j + 1] = 50000.0
    out[j + 2] = z
    out[j + 3] = c
    out[j + 4] = s
    out[j + 5] = p * c
    out[j + 6] = tau
    out[j + 7] = jac
    out[j + 8] = re
    out[j + 9] = im


def fan(pf: Array) -> int:
    out = alloc(5000)
    w = alloc(2)
    for i in range(500):
        theta = -0.2 + (0.4 * (float(i) / 499.0))
        trace(pf, theta, out, 10 * i, w)
    h = digest(out, 5000, 1)
    drop(w)
    drop(out)
    return h


def cutoff(i: int) -> float:
    return 3.141592653589793 * (float(i) + 0.5)


def phase(v: float, a: float, base: float, bfr: Buffer) -> None:
    dv = v - base
    lo = 0.0
    u = 0.0
    b = 0.0
    t = 0.0
    if dv > 1.5707963267948966:
        hi = 1.5707963267948966
        u = 0.7853981633974483
        for it in range(81):
            t = base + u
            b = sqrt((v - t) * (v + t))
            ab = a * b
            e = u - atan2(ab, t)
            if e < 0.0:
                lo = u
            else:
                hi = u
            mid = 0.5 * (lo + hi)
            d = 1.0 + (a * (v * v)) / (b * (t * t + ab * ab))
            raw = u - e / d
            if e == 0.0 or raw == u or it == 80 or mid == lo or mid == hi:
                break
            if lo < raw and raw < hi:
                u = raw
            else:
                u = mid
    else:
        hi = atan2(sqrt(dv * (v + base)), base)
        beta = 0.5 * hi
        for it in range(81):
            s = sin(beta)
            c = cos(beta)
            sa = a * s
            sb = sin(0.5 * beta)
            drop_t = (2.0 * v) * (sb * sb)
            u = dv - drop_t
            t = v - drop_t
            b = v * s
            e = u - atan2(sa, c)
            if e > 0.0:
                lo = beta
            else:
                hi = beta
            mid = 0.5 * (lo + hi)
            d = v * s + a / (c * c + sa * sa)
            raw = beta + e / d
            if e == 0.0 or raw == beta or it == 80 or mid == lo or mid == hi:
                break
            if lo < raw and raw < hi:
                beta = raw
            else:
                beta = mid
    require(b > 0.0 and abs(u - atan2(a * b, t)) < 1e-13)
    bfr[0] = t
    bfr[1] = b
    bfr[2] = u


def spectrum(f: float, out: Buffer, temp: Buffer) -> int:
    omega = 6.283185307179586 * f
    k2 = omega / 1800.0
    v = ((omega / 1500.0) * 140.0) * sqrt(((1800.0 - 1500.0) / 1800.0) * (1.0 + 1500.0 / 1800.0))
    a = 1025.0 / 1630.0
    n = int(0.5 + v / 3.141592653589793)
    if n > 0 and v <= cutoff(n - 1):
        n = n - 1
    else:
        if cutoff(n) < v:
            n = n + 1
    require(n > 0 and n <= 16)
    for i in range(n):
        phase(v, a, cutoff(i), temp)
        t = temp[0]
        b = temp[1]
        g1 = t / 140.0
        g2 = b / 140.0
        ab = a * b
        scale = t
        if ab > t:
            scale = ab
        ct = t / scale
        st = ab / scale
        d = ct * ct + st * st
        sb = ct / sqrt(d)
        if i % 2 != 0:
            sb = -sb
        sin2 = (2.0 * (ct * st)) / d
        ww = (70.0 / 1025.0) * (1.0 + sin2 / (2.0 * t))
        wb = (sb * sb) / ((2.0 * g2) * 1630.0)
        norm = 1.0 / sqrt(ww + wb)
        k = sqrt(k2 * k2 + g2 * g2)
        cp = omega / k
        cg = (ww + wb) / (cp * (ww / (1500.0 * 1500.0) + wb / (1800.0 * 1800.0)))
        j = 7 * i
        out[j] = k
        out[j + 1] = g1
        out[j + 2] = g2
        out[j + 3] = norm
        out[j + 4] = cp
        out[j + 5] = cg
        out[j + 6] = sb
    return n


def tl(modes: Array, n: int, x: float, out: Buffer) -> None:
    re = 0.0
    im = 0.0
    power = 0.0
    for i in range(n):
        j = i * 7
        k = modes[j]
        g1 = modes[j + 1]
        norm = modes[j + 3]
        kr = k * x
        require(kr >= 1.0)
        theta = kr + 0.7853981633974483
        a = ((norm * sin(35.0 * g1)) * (norm * sin(53.0 * g1))) / sqrt(k)
        re = re + a * cos(theta)
        im = im + a * sin(theta)
        power = power + a * a
    scale = sqrt(6.283185307179586 / x) / 1025.0
    r = scale * re
    s = scale * im
    p0 = r * r + s * s
    p1 = (scale * scale) * power
    require(p0 > 0.0 and p1 > 0.0)
    out[0] = -4.342944819032518 * log(p0)
    out[1] = -4.342944819032518 * log(p1)
    out[2] = r
    out[3] = s


def mode_sweep() -> int:
    h = 1
    m = alloc(112)
    bfr = alloc(3)
    o = alloc(4)
    for i in range(50):
        f = 42.5 + 1.05 * float(i)
        n = spectrum(f, m, bfr)
        h = digest(m, 7 * n, h)
        for j in range(200):
            x = 1000.0 + 46.25 * float(j)
            tl(m, n, x, o)
            h = digest(o, 4, h)
    drop(o)
    drop(bfr)
    drop(m)
    return h


def bench() -> None:
    pf = alloc(34)
    setup_profile(pf)
    g = 0
    r = 0
    m = 0
    for rep in range(5):
        require(rep < 5)
        g = grid()
        r = fan(pf)
        m = mode_sweep()
    a = clock()
    h1 = grid()
    b = clock()
    h2 = fan(pf)
    c = clock()
    h3 = mode_sweep()
    d = clock()
    drop(pf)
    require(h1 == g and h2 == r and h3 == m)
    print(b - a, c - b, d - c, h1, h2, h3)


if __name__ == '__main__':
    bench()
