"""Keep the scalar reduction order and use NumPy to quantize the three binary64 fingerprints."""
import math
import time

import numpy as np

def langevin(z):
    if z < 0.6:
        q = z * z
        u = -2.3411706819824882e-12 + q * 2.3721017400233653e-13
        v = -2.2805151204592183e-10 + q * (2.3106432599002624e-11 + q * u)
        a = -2.2214608789979678e-8 + q * (2.2507846516808994e-9 + q * v)
        b = -0.0000021644042808063972 + q * (0.00000021925947851873778 + q * a)
        c = -0.00021164021164021165 + q * (0.000021377799155576934 + q * b)
        d = -0.022222222222222223 + q * (0.0021164021164021165 + q * c)
        return z * (0.33333333333333333 + q * d)
    if z < 2.0:
        q = z * z
        den = 25.0
        for i in range(0, 11):
            den = (23 - 2 * i) + q / den
        return z / den
    if z >= 22.0:
        return 1.0 - 1.0 / z
    x = -2.0 * z
    e = math.exp(x)
    return (1.0 - 1.0 / z) + 2.0 * e / (-math.expm1(x))

def inverse(r):
    gap = 1.0 - r
    lo = 3.0 * r
    if r < 1e-8:
        return lo
    if r >= 0.9545454545454546:
        return 1.0 / gap
    hi = lo / gap
    z = r * (3.0 - r * r) / (gap * (1.0 + r))
    for i in range(0, 80+1):
        err = langevin(z) - r
        if err == 0.0 or i == 80:
            return z
        if err < 0.0:
            lo = z
        else:
            hi = z
        q = z * z

        if z < 0.6:
            d = 0.33333333333333333 + q * (-0.06666666666666667 + q * 0.010582010582010582)
        else:
            e = math.exp(-2.0 * z)
            v = 1.0 - e
            d = 1.0 / q - 4.0 * e / (v * v)
        p = z - err / d
        n = (p if p > lo and p < hi else lo + 0.5 * (hi - lo))
        if p == z or n == lo or n == hi:
            return z
        z = n
    raise ArithmeticError("rheology baseline rejected fixture")

def saos(w, tube):
    g = 0.0
    l = 0.0
    for p in range(128, 0, -1):
        j = (2 * p - 1 if tube else p)
        q = j * j
        tau = (1.4 / q if tube else 1.1 / (9.869604401089358 * q))
        weight = ((0.8105694691387022 * 2.3) / q if tube else 1.5)
        x = w * tau
        z = (x if x <= 1.0 else 1.0 / x)
        den = 1.0 + z * z
        g += weight * (((z * z if x <= 1.0 else 1.0)) / den)
        l += weight * (z / den)
    return (g, l)

def chains(count):
    sum = 0.0
    for i in range(0, count):
        w = 0.05 + 0.00390625 * ((i * 37) & 1023)
        r = 0.01 + 0.000953125 * ((i * 11) & 1023)
        a = saos(w, 0)
        b = saos(w, 1)
        sum += ((inverse(r) + a[0]) + 3.0 * a[1]) + (5.0 * b[0] + 7.0 * b[1])
    return sum

def law(q):
    y = 0.9 * q
    d = 1.0 + y * y
    e = (8.0 - 0.7) / math.sqrt(math.sqrt(d))
    return (q * (0.7 + e), 0.7 + e * (0.5 + 0.5 / d))

def gamma_wall(target):
    q = target / 8.0
    lo = 0.0
    hi = 0.0
    for i in range(0, 96):
        v = law(q)
        e = v[0] - target
        if abs(e) <= 2e-15 * target:
            return q
        if e < 0.0:
            lo = q
        else:
            hi = q
        p = q - e / v[1]
        q = (p if p > lo and (hi == 0.0 or p < hi) else ((lo * 4.0 if hi == 0.0 else lo + 0.5 * (hi - lo))))
    raise ArithmeticError("rheology baseline rejected fixture")

def integrand(s, w, tau):
    v = law(s * w)
    u = v[0] / tau
    return (s * (u * u)) * (v[1] * (w / tau))

def node(w, tau, mid, half, x, weight):
    d = half * x
    return weight * (integrand(mid - d, w, tau) + integrand(mid + d, w, tau))

def gauss(w, tau, a, b):
    h = 0.5 * (b - a)
    m = a + h
    p = node(w, tau, m, h, 0.1834346424956498, 0.3626837833783620)
    q = node(w, tau, m, h, 0.5255324099163290, 0.3137066458778873)
    s = node(w, tau, m, h, 0.7966664774136267, 0.2223810344533745)
    u = node(w, tau, m, h, 0.9602898564975363, 0.1012285362903763)
    return h * ((p + q) + (s + u))

def quad(w, tau, a, b, old, tol, depth):
    mid = 0.5 * (a + b)
    u = gauss(w, tau, a, mid)
    v = gauss(w, tau, mid, b)
    sum = u + v
    if abs(sum - old) <= tol:
        return sum
    if depth == 0:
        raise ArithmeticError("rheology baseline rejected fixture")
    return quad(w, tau, a, mid, u, 0.5 * tol, depth - 1) + quad(w, tau, mid, b, v, 0.5 * tol, depth - 1)

def cy_integral(w, tw):
    knee = (1.0 / 0.9) / w
    rel = 1.5e-14
    g = gauss(w, tw, 0.0, 1.0)
    if not ((knee > 0.0 and knee < 0.015625)):
        return quad(w, tw, 0.0, 1.0, g, rel * g, 16)
    a = 0.0
    sum = 0.0
    floor = (rel * 0.0009765625) * g
    for j in range(0, 384):
        if a >= 1.0:
            return sum
        next = (knee if a < knee else 8.0 * a)
        b = (next if next < 1.0 else 1.0)
        q = gauss(w, tw, a, b)
        tol = rel * q
        sum += quad(w, tw, a, b, q, (tol if tol > floor else floor), 16)
        a = b
    raise ArithmeticError("rheology baseline rejected fixture")

def flux(tw, hb):
    if hb:
        if tw <= 0.7:
            return (0.0, 0.0)
        x = (tw - 0.7) / 1.1
        w = x * x
        a = 0.7 / tw
        d = (tw - 0.7) / tw
        v = d * ((a * a / 3.0 + (2.0 * a) * (d / 4.0)) + d * d / 5.0)
        return (w, w * v)
    w = gamma_wall(tw)
    return (w, w * cy_integral(w, tw))

def pressure(goal, hb):
    y = (0.7 if hb else 0.0)
    w = goal * 4.0
    x = (1.1 * math.sqrt(w) if hb else 8.0 * w)
    lo = 0.0
    hi = 0.0
    if hb:
        first = 0.7000000000000001
        if flux(first, hb)[1] >= goal:
            return first
        lo = first - y
        if x < lo:
            x = lo
    if not (hb) and (not (math.isfinite(x)) or x <= 0.0):
        alt = (0.7 * goal) * 4.0
        x = (alt if math.isfinite(alt) and alt > 0.0 else 1.1235582092889473e307)
    for i in range(0, 96):
        tw = x + y
        v = flux(tw, hb)
        e = v[1] - goal
        if abs(e) <= 4e-15 * goal:
            return tw
        if e < 0.0:
            lo = x
        else:
            hi = x
        den = v[0] - 3.0 * v[1]
        p = x - tw * (e / den)
        u = (p if p > lo and (hi == 0.0 or p < hi) else ((x * 4.0 if hi == 0.0 else lo + 0.5 * (hi - lo))))
        if u == lo or u == hi or u + y == tw:
            if den > 0.0 and abs(e) <= 2e-15 * den:
                return tw
            raise ArithmeticError("rheology baseline rejected fixture")
        x = u
    raise ArithmeticError("rheology baseline rejected fixture")

def flows(count):
    sum = 0.0
    for i in range(0, count):
        hb = i & 1
        r = 0.33 + 0.001953125 * (i & 31)
        dp = 10.0 + 0.0625 * ((i * 13) & 1023)
        rad = 0.5 * r
        geom = 3.141592653589793 * ((r * r) * r)
        q = geom * flux(rad * dp, hb)[1]
        sum += pressure(q / geom, hb) / rad + 9.0 * q
    return sum

def extra(v):
    t = (v[0] + v[1]) + v[2]
    return t / (45.0 - t)

def admissible(v, fene):
    ax = 1.0 + v[0]
    ay = 1.0 + v[1]
    az = 1.0 + v[2]
    return math.isfinite(ax) and math.isfinite(ay) and math.isfinite(az) and ax > 0.0 and ay > 0.0 and az > 0.0 and v[3] * (v[3] / ax) < ay and (not (fene) or ((v[0] + v[1]) + v[2] < 45.0 and (ax + ay) + az < 48.0))

def rhs(v, w, fene, ext):
    ax = 1.0 + v[0]
    ay = 1.0 + v[1]
    az = 1.0 + v[2]
    dx = ((2.0 * w) * ax if ext else (2.0 * w) * v[3])
    dy = (-w * ay if ext else 0.0)
    dz = (-w * az if ext else 0.0)
    ds = ((0.5 * w) * v[3] if ext else w * ay)
    if fene:
        f = extra(v)
        return (dx - v[0] - f * ax, dy - v[1] - f * ay, dz - v[2] - f * az, ds - v[3] - f * v[3])
    a = 0.275
    ss = v[3] * v[3]
    return (dx - v[0] - a * (ss + v[0] * v[0]), dy - v[1] - a * (ss + v[1] * v[1]), dz - v[2] - a * (v[2] * v[2]), ds - v[3] - a * (v[3] * (v[0] + v[1])))

def axpy(v, s, a):
    return (v[0] + s * a[0], v[1] + s * a[1], v[2] + s * a[2], v[3] + s * a[3])

def rk4(v, w, fene, ext, h):
    if not (admissible(v, fene)):
        raise ArithmeticError("rheology baseline rejected fixture")
    a = rhs(v, w, fene, ext)
    p = axpy(v, 0.5 * h, a)
    if not (admissible(p, fene)):
        raise ArithmeticError("rheology baseline rejected fixture")
    b = rhs(p, w, fene, ext)
    q = axpy(v, 0.5 * h, b)
    if not (admissible(q, fene)):
        raise ArithmeticError("rheology baseline rejected fixture")
    c = rhs(q, w, fene, ext)
    z = axpy(v, h, c)
    if not (admissible(z, fene)):
        raise ArithmeticError("rheology baseline rejected fixture")
    k = rhs(z, w, fene, ext)
    sum = axpy(axpy(a, 1.0, k), 2.0, axpy(b, 1.0, c))
    result = axpy(v, h / 6.0, sum)
    if not (admissible(result, fene)):
        raise ArithmeticError("rheology baseline rejected fixture")
    return result

def startups(count):
    sum = 0.0
    for i in range(0, count):
        fene = i & 1
        ext = (i & 2) != 0
        w = 0.2 + 0.00390625 * ((i * 7) & 255)
        t = 0.9 + 0.00390625 * ((i * 23) & 127)
        h = t / 200.0
        v = (0.0, 0.0, 0.0, 0.0)
        for j in range(0, 200):
            v = rk4(v, w, fene, ext, h)
        g = 1.4 * (1.0 + ((extra(v) if fene else 0.0)))
        eta = (0.0 if ext else 0.2 + g * (v[3] / w))
        ee = (3.0 * 0.2 + g * ((v[0] - v[1]) / w) if ext else 0.0)
        shear = (0.0 if ext else 0.2 * w + g * v[3])
        n1 = (w * ee if ext else g * (v[0] - v[1]))
        n2 = g * (v[1] - v[2])
        sum += (shear + 3.0 * n1) + (5.0 * n2 + (7.0 * eta + 11.0 * ee))
    return sum

if __name__ == "__main__":
    assert chains(640) > 0 and flows(640) > 0 and startups(640) > 0
    out = np.empty(3, dtype=np.float64)
    start = time.perf_counter_ns()
    out[0] = chains(50000)
    t1 = time.perf_counter_ns()
    out[1] = flows(10000)
    t2 = time.perf_counter_ns()
    out[2] = startups(500)
    t3 = time.perf_counter_ns()
    print(t1 - start, t2 - t1, t3 - t2, *((out * 10000.0 + 0.5).astype(np.int64)))
