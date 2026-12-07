"""Matched photovoltaic benchmark. NumPy owns reusable binary64 fixture storage."""
from math import atan2, cos, exp, expm1, log, pow, sin, sqrt
from collections import namedtuple
from time import perf_counter_ns
import sys
import numpy as np

Cell = namedtuple('Cell', 'il i0 rs g a')
cell = Cell
real = float


class Pair:
    # The hot math follows the native scalar sequence, with a reusable binary64 buffer.
    lanes = np.empty(2, dtype=np.float64)

    @property
    def x(self):
        return float(self.lanes[0])

    @property
    def y(self):
        return float(self.lanes[1])


scratch = Pair()


def pair(x, y):
    scratch.lanes[0] = x
    scratch.lanes[1] = y
    return scratch

def idiv(a, b):
    return a // b


# Newton in the log domain; no exponentiation of large positive inputs.
def omega(y):
    if y < -38.0:
        return exp(y)
    w = exp(y) if y < 1.0 else y - log(y)
    j = 0
    while j <= 7:
        r = y - w - log(w)
        v = w + r * (w / (w + 1.0))
        if w == v:
            return v
        w = v
        j += 1
    return w


# Inversion of x + exp(x+l) = b without subtracting large, nearly equal values.
def elin(b, l):
    y = b + l
    w = omega(y)
    return log(w) - l if y > 1.0 else b - w


# Photocurrent less dark diode and shunt loss, and minus dI/dx.
def junction(p, x):
    ga = p.g * p.a
    return pair(p.il - p.i0 * expm1(x) - ga * x, ga + p.i0 * exp(x))


# Lambert solution followed by one junction-residual correction.
def direct(p, v):
    den = p.a * (1.0 + p.rs * p.g)
    l = log(p.rs) + log(p.i0) - log(den)
    b = (v + p.rs * (p.il + p.i0)) / den
    x = elin(b, l)
    j = junction(p, x)
    return x + (v - p.a * x + p.rs * j.x) / (p.a + p.rs * j.y)


# Select the less cancellation-prone equation for terminal current.
def terminal(p, v, x):
    j = junction(p, x)
    if p.rs * j.y > p.a:
        return (p.a * x - v) / p.rs
    return j.x


# Inverse voltage and analytic slope along the single-diode curve.
def vslope(p, i):
    d = p.il - i
    ga = p.g * p.a
    x = elin((d + p.i0) / ga, log(p.i0) - log(ga))
    z = d - p.i0 * expm1(x) - ga * x
    x += z / (ga + p.i0 * exp(x))
    v = p.a * x - p.rs * i
    return pair(v, -p.a / (ga + p.i0 * exp(x)) - p.rs)


# Bisect terminal power stationarity in the junction coordinate.
def sde_mpp(p):
    oc = vslope(p, 0.0).x
    lo = direct(p, 0.0)
    sc = terminal(p, 0.0, lo)
    hi = oc / p.a
    n = 90
    x = lo
    while n >= 0:
        x = lo + 0.5 * (hi - lo)
        if n == 0 or x == lo or x == hi:
            break
        j = junction(p, x)
        v = p.a * x - p.rs * j.x
        sign = j.x - v * (j.y / (p.a + p.rs * j.y))
        if sign > 0.0:
            lo = x
        elif sign < 0.0:
            hi = x
        else:
            break
        n -= 1
    i = junction(p, x).x
    return (p.a * x - p.rs * i) * i + (oc + sc)


# Five terminal voltages and one MPP per operating point.
def diode(k):
    u = real(k % 257) / 256.0
    q = real(k % 97) / 96.0
    p = cell(4.3 + 4.6 * u, 2e-09, 0.15 + 0.3 * q, 1.0 / 250.0, 0.9)
    total = sde_mpp(p)
    j = 0
    while j < 5:
        v = 4.0 + 4.0 * real(j)
        total += terminal(p, v, direct(p, v))
        j += 1
    return total


# Spencer sun position, Kasten-Young absolute mass and Hay-Davies POA.
def solar(k):
    site = real(idiv(k, 8760))
    j = k % 8760
    x = 0.01721420632103996 * real(idiv(j, 24))
    hour = real(j % 24)
    lat = -37.6 + 16.4 * site
    lon = -121.4 + 50.3 * site
    c = cos(x)
    s = sin(x)
    c2 = cos(2.0 * x)
    s2 = sin(2.0 * x)
    e = 229.1831180523293 * (7.5e-06 + (0.001868 * c + (-0.032077 * s + (-0.014615 * c2 - 0.040849 * s2))))
    decl = 0.006918 + (-0.399912 * c + (0.070257 * s + (-0.006758 * c2 + (0.000907 * s2 + (-0.002697 * cos(3.0 * x) + 0.00148 * sin(3.0 * x))))))
    ha = 15.0 * (hour - 12.0) + lon + 0.25 * e
    if ha > 180.0:
        ha -= 360.0
    elif ha < -180.0:
        ha += 360.0
    rad = 0.017453292519943295
    deg = 57.29577951308232
    sl = sin(rad * lat)
    cl = cos(rad * lat)
    sd = sin(decl)
    cd = cos(decl)
    east = -sin(rad * ha) * cd
    h = cos(rad * ha) * cd
    north = cl * sd - sl * h
    up = sl * sd + cl * h
    z = deg * atan2(sqrt(east * east + north * north), up)
    az = deg * atan2(east, north)
    if az < 0.0:
        az += 360.0
    out = z + 0.1 * az
    if z >= 90.0:
        return out
    cz = cos(rad * z)
    am = 1.0 / (cz + 0.50572 * pow(96.07995 - z, -1.6364)) * (100000.0 / 101325.0)
    extra = 1366.1 * (1.00011 + (0.034221 * c + (0.00128 * s + (0.000719 * c2 + 7.7e-05 * s2))))
    tilt = rad * (18.0 + 4.0 * site)
    mu = cz * cos(tilt) + sin(rad * z) * sin(tilt) * cos(rad * (az - 179.0))
    if mu < 0.0:
        mu = 0.0
    if mu > 1.0:
        mu = 1.0
    ai = 740.0 / extra
    rb = mu / (cz if cz > 0.0174524064372836 else 0.0174524064372836)
    sky = 0.5 * (1.0 + cos(tilt))
    poa = 740.0 * mu + 140.0 * (ai * rb + (1.0 - ai) * sky) + (740.0 * cz + 140.0) * 0.22 * (1.0 - sky)
    return out + (am + poa)


# Evaluate both active groups, including one-sided tangents at activation.
def curve(p, q, kp, kq, i, right):
    vb = -0.5
    db = 0.0
    vd = -0.5
    dd = 0.0
    if i < kp or (i == kp and (not right)):
        b = vslope(p, i)
        vb = b.x
        db = b.y
    if i < kq or (i == kq and (not right)):
        d = vslope(q, i)
        vd = d.x
        dd = d.y
    return pair(vb + vb + vd, db + db + dd)


# Bracketed Newton for the short-circuit current under bypass clamping.
def string_sc(p, q, kp, kq, hi0):
    lo = 0.0
    hi = hi0
    x = 0.5 * hi
    n = 100
    while n > 0 and x != lo and (x != hi):
        z = curve(p, q, kp, kq, x, False)
        v = z.x
        d = z.y
        if v == 0.0 and d < 0.0:
            return x
        if v > 0.0:
            lo = x
        else:
            hi = x
        nx = x - v / d if d != 0.0 else lo
        x = nx if nx > lo and nx < hi and (abs(nx - x) < 0.75 * (hi - lo)) else lo + 0.5 * (hi - lo)
        n -= 1
    return hi


# Power stationarity on the selected string active set.
def d_power(p, q, kp, kq, i, right):
    j = curve(p, q, kp, kq, i, right)
    return j.x + i * j.y


# Identify and bisect the unique local peak on an active set.
def peak(p, q, kp, kq, low, high):
    if d_power(p, q, kp, kq, low, True) <= 0.0 or d_power(p, q, kp, kq, high, False) >= 0.0:
        return 0.0
    x = low
    lo = low
    hi = high
    n = 82
    while n >= 0:
        x = lo + 0.5 * (hi - lo)
        if n == 0 or x == lo or x == hi:
            break
        if d_power(p, q, kp, kq, x, False) > 0.0:
            lo = x
        else:
            hi = x
        n -= 1
    return x * curve(p, q, kp, kq, x, False).x


# Geometric Planck tail and its derivative for the fixture domain (z >= 0.5).
def photons(x, z):
    e = exp(-z)
    t = e
    s = 0.0
    ds = 0.0
    j = 1
    while j <= 88:
        n = 1.0 / real(j)
        d = t * (x * x + 2.0 * n * (x + n))
        u = s + d * n
        du = ds + d
        if u == s and du == ds:
            return pair(u, du)
        s = u
        ds = du
        t *= e
        j += 1
    return pair(s, ds)


# Generalized Bose-Einstein detailed balance at 6000 K and 300 K.
def sq(eg):
    kc = 8.617333262145179e-05 * 300.0
    area = 2.16e-05 * (20.0 * (20.0 * 20.0))
    x = eg / kc
    xs = x / 20.0
    sun = photons(xs, xs).x
    dark = photons(x, x).x
    light = 2.16e-05 * (8000.0 * sun - dark)
    lo = 0.0
    hi = x
    n = 64
    while n > 0:
        v = lo + 0.5 * (hi - lo)
        if v == lo or v == hi:
            break
        p = photons(x, x - v)
        if light - (p.x - dark) > v * p.y:
            lo = v
        else:
            hi = v
        n -= 1
    emit = photons(x, x - lo).x
    return lo * (light - (emit - dark)) / (area * 20.0 * 6.493939402266829) + lo * kc


# Three 20-cell groups; the bright bypass knees are above short circuit.
def shade(k):
    u = real(k % 251) / 250.0
    il = 7.0 + 1.2 * u
    g = 0.32 + 0.12 * u
    p = cell(il, 2e-09, 0.12, 1.0 / 300.0, 0.8)
    q = cell(il * g, 2e-09, 0.12, 1.0 / (300.0 / g), 0.8)
    kp = terminal(p, -0.5, direct(p, -0.5))
    kq = terminal(q, -0.5, direct(q, -0.5))
    ip = terminal(p, 0.0, direct(p, 0.0))
    iq = terminal(q, 0.0, direct(q, 0.0))
    oc = vslope(p, 0.0).x + vslope(p, 0.0).x + vslope(q, 0.0).x
    hi = string_sc(p, q, kp, kq, ip if ip > iq else iq)
    if oc == 0.0:
        hi = 0.0
    a = peak(p, q, kp, kq, 0.0, kq)
    b = peak(p, q, kp, kq, kq, hi)
    return (a if a > b else b) + 100.0 * sq(0.5 + 1.5 * u)

def work(kernel, n):
    total = 0.0
    for i in range(n):
        total += kernel(i)
    return int(0.5 + total * 1000.0)

if __name__ == '__main__':
    job = sys.argv[1]
    k, n = {'solar': (solar, 52560), 'diode': (diode, 20000), 'shade-sq': (shade, 500)}[job]
    warmup = work(k, n)
    start = perf_counter_ns()
    digest = work(k, n)
    ns = perf_counter_ns() - start
    assert digest == warmup
    print(job, ns, digest)
