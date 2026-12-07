"""Portable scalar kernels for the color comparison arms.

emit.py translates this typed subset of Python to C, Rust, Go, and JavaScript.
Each arm uses the same 81-node locus, bracketed Newton solve, white, and transfer
functions. Language-specific math intrinsics are the only numerical primitives.
"""
from math import atan2, cos, exp, log, sin, sqrt
from typing import Tuple

T2 = Tuple[float, float]
T3 = Tuple[float, float, float]
T6 = Tuple[float, float, float, float, float, float]
T8 = Tuple[float, float, float, float, float, float, float, float]


def dot(x: float, y: float, z: float, a: float, b: float, c: float) -> float:
    return (x * a + y * b) + z * c


def decode(x: float) -> float:
    if x <= 0.04045:
        return x / 12.92
    return pow((x + 0.055) / 1.055, 2.4)


def lab_f(x: float) -> float:
    if x <= 0.008856451679035631:
        return 0.13793103448275862 + x * 7.787037037037037
    p: float = pow(x, 0.3333333333333333)
    return p + (x / (p * p) - p) / 3.0


def rgb_lab(r: float, g: float, b: float) -> T3:
    x: float = decode(r)
    y: float = decode(g)
    z: float = decode(b)
    u: float = dot(x, y, z, 0.4123907992659594, 0.35758433938387796, 0.1804807884018343)
    v: float = dot(x, y, z, 0.2126390058715103, 0.7151686787677559, 0.07219231536073371)
    w: float = dot(x, y, z, 0.019330818715591825, 0.11919477979462596, 0.9505321522496607)
    a: float = lab_f(u / 0.9504559270516716)
    c: float = lab_f(v)
    d: float = lab_f(w / 1.0890577507598784)
    light: float = 116.0 * c - 16.0
    if v <= 0.008856451679035631:
        light = 903.2962962962963 * v
    return (light, 500.0 * (a - c), 200.0 * (c - d))


def norm2(a: float, b: float) -> float:
    x: float = abs(a)
    y: float = abs(b)
    m: float = x
    if y > m:
        m = y
    if m == 0.0:
        return 0.0
    u: float = x / m
    v: float = y / m
    return m * sqrt(u * u + v * v)


def hue(a: float, b: float) -> float:
    h: float = 57.29577951308232 * atan2(b, a)
    if h < 0.0:
        h = 360.0 + h
    if h == 360.0:
        return 0.0
    return h


def c7(c: float) -> float:
    if c > 1.0e8:
        return 1.0
    x: float = c / 25.0
    xx: float = x * x
    p: float = (xx * xx) * xx * x
    return sqrt(p / (1.0 + p))


def metric(x: float, y: float, z: float, rt: float) -> float:
    m: float = abs(x)
    if abs(y) > m:
        m = abs(y)
    if abs(z) > m:
        m = abs(z)
    if m > 1.0e150 or (m > 0.0 and m < 1.0e-150):
        p: float = x / m
        q: float = y / m
        r: float = z / m
        return m * sqrt((p * p + q * q) + (r * r + rt * (q * r)))
    return sqrt((x * x + y * y) + (z * z + rt * (y * z)))


def de_lightness_scale(lm: float) -> float:
    if abs(lm) > 1.0e9:
        return 1.0 + 0.015 * abs(lm)
    ll: float = lm * lm
    return 1.0 + (0.015 * ll) / sqrt(20.0 + ll)


def de(first: T3, second: T3) -> float:
    if first[0] == second[0] and first[1] == second[1] and first[2] == second[2]:
        return 0.0
    g: float = 1.0 + 0.5 * (1.0 - c7(0.5 * norm2(first[1], first[2]) + 0.5 * norm2(second[1], second[2])))
    ax1: float = g * first[1]
    ax2: float = g * second[1]
    c1: float = norm2(ax1, first[2])
    c2: float = norm2(ax2, second[2])
    h1: float = hue(ax1, first[2])
    h2: float = hue(ax2, second[2])
    d: float = h2 - h1
    hs: float = h1 + h2
    hm: float = 0.5 * hs
    if d > 180.00000000000003:
        d = d - 360.0
    if d < -180.00000000000003:
        d = d + 360.0
    if abs(h2 - h1) > 180.00000000000003:
        if hs < 360.0:
            hm = 0.5 * (hs + 360.0)
        else:
            hm = 0.5 * (hs - 360.0)
    if c1 == 0.0 or c2 == 0.0:
        hm = hs
        d = 0.0
    p: float = hm * 0.017453292519943295
    hh: float = ((1.0 - 0.17 * cos(p - 0.5235987755982988)) + 0.24 * cos(2.0 * p)) + (0.32 * cos(3.0 * p + 0.10471975511965977) - 0.20 * cos(4.0 * p - 1.0995574287564276))
    cm: float = 0.5 * c1 + 0.5 * c2
    lm: float = (0.5 * first[0] + 0.5 * second[0]) - 50.0
    sq: float = (hm - 275.0) / 25.0
    rt: float = -2.0 * (c7(cm) * sin(1.0471975511965976 * exp(-1.0 * (sq * sq))))
    e1: float = (second[0] - first[0]) / de_lightness_scale(lm)
    e2: float = (c2 - c1) / (1.0 + 0.045 * cm)
    e3: float = 0.0
    if c1 != 0.0 and c2 != 0.0 and h1 != h2:
        e3 = ((2.0 * (sqrt(c1) * sqrt(c2))) * sin(0.008726646259971648 * d)) / (1.0 + (0.015 * cm) * hh)
    return metric(e1, e2, e3, rt)


def cone_r(a: float, b: float, c: float) -> float:
    return dot(a, b, c, 0.401288, 0.650173, -0.051461)


def cone_g(a: float, b: float, c: float) -> float:
    return dot(a, b, c, -0.250268, 1.204414, 0.045854)


def cone_b(a: float, b: float, c: float) -> float:
    return dot(a, b, c, -0.002079, 0.048952, 0.953127)


def compress(x: float, fl: float) -> float:
    v: float = fl * x
    p: float = pow(abs(v), 0.42)
    q: float = 400.0 * (p / (p + 27.13))
    if v < 0.0:
        return -q
    return q


def expand(x: float, fl: float) -> float:
    a: float = abs(x)
    p: float = pow((27.13 * a) / (400.0 - a), 2.380952380952381) / fl
    if x < 0.0:
        return -p
    return p


def context() -> T8:
    r: float = cone_r(0.9504559270516716, 1.0, 1.0890577507598784)
    g: float = cone_g(0.9504559270516716, 1.0, 1.0890577507598784)
    b: float = cone_b(0.9504559270516716, 1.0, 1.0890577507598784)
    n: float = 0.2
    la: float = 64.0
    d: float = 1.0 - exp((-42.0 - la) / 92.0) / 3.6
    cr: float = (1.0 - d) + d / r
    cg: float = (1.0 - d) + d / g
    cb: float = (1.0 - d) + d / b
    t5: float = 5.0 * la
    k: float = 1.0 / (t5 + 1.0)
    k2: float = k * k
    k4: float = k2 * k2
    q: float = 1.0 - k4
    fl: float = 0.2 * (k4 * t5) + 0.1 * ((q * q) * pow(t5, 0.3333333333333333))
    nb: float = 0.725 * pow(n, -0.2)
    aw: float = nb * dot(compress(r * cr, fl), compress(g * cg, fl), compress(b * cb, fl), 2.0, 1.0, 0.05)
    cz: float = 0.69 * (1.48 + sqrt(n))
    base: float = pow(1.64 - pow(0.29, n), 0.73)
    return (cr, cg, cb, fl, nb, aw, cz, base)


def log_one_plus(x: float) -> float:
    y: float = 1.0 + x
    if y == 1.0:
        return x
    return log(y) * (x / (y - 1.0))


def exp_minus_one(x: float) -> float:
    if x < 0.001:
        return x * (1.0 + x * (0.5 + x * (0.16666666666666666 + x * (0.041666666666666664 + x * 0.008333333333333333))))
    return exp(x) - 1.0


def xyz_ucs(x: float, y: float, z: float, ctx: T8) -> T3:
    if x == 0.0 and y == 0.0 and z == 0.0:
        return (0.0, 0.0, 0.0)
    p: float = compress(ctx[0] * cone_r(x, y, z), ctx[3])
    q: float = compress(ctx[1] * cone_g(x, y, z), ctx[3])
    r: float = compress(ctx[2] * cone_b(x, y, z), ctx[3])
    a: float = (p - q) + (r - q) / 11.0
    b: float = ((p - r) + (q - r)) / 9.0
    neutral: float = 1.7763568394002505e-15 * ((abs(p) + abs(q)) + abs(r))
    if abs(a) <= neutral and abs(b) <= neutral:
        a = 0.0
        b = 0.0
    ang: float = atan2(b, a)
    h: float = hue(a, b) * 0.017453292519943295
    ach: float = ctx[4] * dot(p, q, r, 2.0, 1.0, 0.05)
    den: float = dot(p, q, r, 1.0, 1.0, 1.05) + 0.305
    j: float = 100.0 * pow(ach / ctx[5], ctx[6])
    tw: float = (961.5384615384615 * (ctx[4] * (3.8 + cos(ang + 2.0))) * sqrt(a * a + b * b)) / den
    c: float = pow(tw, 0.9) * (sqrt(j / 100.0) * ctx[7])
    m: float = c * sqrt(sqrt(ctx[3]))
    jp: float = (1.7 * j) / (1.0 + 0.007 * j)
    mp: float = log_one_plus(0.0228 * m) / 0.0228
    return (jp, mp * cos(h), mp * sin(h))


def ucs_xyz(ucs: T3, ctx: T8) -> T3:
    jp: float = ucs[0]
    if jp == 0.0:
        return (0.0, 0.0, 0.0)
    j: float = jp / (1.7 - 0.007 * jp)
    m: float = exp_minus_one(0.0228 * norm2(ucs[1], ucs[2])) / 0.0228
    c: float = m / sqrt(sqrt(ctx[3]))
    rad: float = hue(ucs[1], ucs[2]) * 0.017453292519943295
    co: float = cos(rad)
    si: float = sin(rad)
    p2: float = (ctx[5] / ctx[4]) * pow(j / 100.0, 1.0 / ctx[6])
    t0: float = pow(c / (sqrt(j / 100.0) * ctx[7]), 1.1111111111111112)
    den: float = (23.0 * (961.5384615384615 * (ctx[4] * (3.8 + cos(rad + 2.0))))) + t0 * (11.0 * co + 108.0 * si)
    q: float = ((23.0 * t0) / den) * (p2 + 0.305)
    a: float = q * co
    b: float = q * si
    x: float = expand(dot(p2, a, b, 460.0, 451.0, 288.0) / 1403.0, ctx[3]) / ctx[0]
    y: float = expand(dot(p2, a, b, 460.0, -891.0, -261.0) / 1403.0, ctx[3]) / ctx[1]
    z: float = expand(dot(p2, a, b, 460.0, -220.0, -6300.0) / 1403.0, ctx[3]) / ctx[2]
    return (dot(x, y, z, 1.8620678550872327, -1.0112546305316843, 0.14918677544445175), dot(x, y, z, 0.3875265432361372, 0.6214474419314753, -0.008973985167612518), dot(x, y, z, -0.01584149884933386, -0.03412293802851557, 1.0499644368778494))


def locus(m: float) -> T6:
    x: float = 0.0
    y: float = 0.0
    d: float = 0.0
    xp: float = 0.0
    yp: float = 0.0
    dp: float = 0.0
    xpp: float = 0.0
    ypp: float = 0.0
    dpp: float = 0.0
    i: int = 0
    while i < 324:
        a: float = WEIGHTS[i]
        b: float = WEIGHTS[i + 1]
        c: float = WEIGHTS[i + 2]
        e: float = WEIGHTS[i + 3]
        w: float = 1.0 / (exp(e * m) - 1.0)
        wd: float = e * (1.0 + w)
        wp: float = -(w * wd)
        wpp: float = ((w * wd) * e) * (1.0 + 2.0 * w)
        x = x + w * a
        y = y + w * b
        d = d + w * c
        xp = xp + wp * a
        yp = yp + wp * b
        dp = dp + wp * c
        xpp = xpp + wpp * a
        ypp = ypp + wpp * b
        dpp = dpp + wpp * c
        i = i + 4
    u: float = x / d
    v: float = y / d
    pu: float = (xp - u * dp) / d
    pv: float = (yp - v * dp) / d
    qu: float = ((xpp - u * dpp) - (2.0 * pu) * dp) / d
    qv: float = ((ypp - v * dpp) - (2.0 * pv) * dp) / d
    return (u, v, pu, pv, qu, qv)


def cct(u: float, v: float) -> T2:
    i: int = 0
    best: int = 0
    dist: float = 100.0
    while i < 80:
        x: float = u - SEEDS[i]
        y: float = v - SEEDS[i + 1]
        d: float = x * x + y * y
        if d < dist:
            dist = d
            best = i
        i = i + 2
    m: float = 25.0 + 12.5 * float(best)
    lo: float = m - 25.0
    hi: float = m + 25.0
    if m == 25.0:
        lo = m
    if m == 1000.0:
        hi = m
    j: int = 0
    while j < 40:
        p: T6 = locus(m)
        x0: float = p[0] - u
        y0: float = p[1] - v
        g: float = x0 * p[2] + y0 * p[3]
        h: float = (p[2] * p[2] + p[3] * p[3]) + (x0 * p[4] + y0 * p[5])
        delta: float = g / h
        if (h > 0.0 and abs(delta) <= 2.0e-10) or hi - lo <= 2.0e-10:
            d0: float = sqrt(x0 * x0 + y0 * y0)
            if p[3] * x0 - p[2] * y0 < 0.0:
                d0 = -d0
            return (1000000.0 / m, d0)
        step: float = m - delta
        if g < 0.0:
            lo = m
        else:
            hi = m
        if h > 0.0 and lo < step and step < hi:
            m = step
        else:
            m = 0.5 * (lo + hi)
        j = j + 1
    return (-1.0, 0.0)
