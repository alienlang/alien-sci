"""Matched FLRW, TOV, and Voigt kernel baselines (binary64, one thread)."""
from math import exp, log, sqrt
from time import perf_counter_ns
import sys
import numpy as np

Pair = tuple[float, float]
Triple = tuple[float, float, float]

NODES = (0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363)
WEIGHTS = (0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)
COEF = (
    -3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17,
    4.336469876763116e-17, 2.10357809007448e-17, 7.068313479639792e-20,
    3.859105048166247e-16, 7.253797548522926e-16, -1.8792328220691556e-15,
    -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14,
    2.2154187772000165e-12, 3.4253340904418414e-12, -1.1935451266839411e-11,
    -4.386586767527037e-11, 2.162200234796574e-11, 3.8794220773032034e-10,
    5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07,
    1.949433746724146e-07, -1.9445657790098968e-06, -9.475638240450828e-06,
    -1.905446161911202e-05, 1.7506316371117585e-05, 0.0003078691364088904,
    0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
    0.03586136998337668, 0.07895589553470005, 0.1578633044338047,
    0.2897998907960481, 0.49225702391399057, 0.7780624191484228,
    1.149220464539778, 1.5913084691178003, 2.0707599716742915,
    2.5370484874446904, 2.9304498956237564, 3.194064589395071,
)


def lost(s: float) -> float:
    if s < 0.001:
        return s * (1.0 + s * (-0.5 + s * (0.16666666666666666 + s * (-0.041666666666666664 + s * 0.008333333333333333))))
    return 1.0 - exp(-s)


def inv_e2(s: float) -> float:
    od: float = 1.0 - ((0.31 + 0.00009) + 0.04)
    p: float = 1.0 + 3.0 * (-0.88 + 0.23)
    return 1.0 / sqrt(((0.31 * exp(s) + 0.00009 * exp(2.0 * s)) + 0.04) + od * exp(p * s - (3.0 * 0.23) * lost(s)))


def gauss(lo: float, hi: float) -> Pair:
    h: float = 0.5 * (hi - lo)
    mid: float = lo + h
    dc: float = 0.0
    tl: float = 0.0
    j: int = 0
    while j < 4:
        d: float = h * NODES[j]
        l: float = mid - d
        u: float = mid + d
        a: float = inv_e2(l)
        b: float = inv_e2(u)
        dc = dc + WEIGHTS[j] * (a + b)
        tl = tl + WEIGHTS[j] * (a * exp(-l) + b * exp(-u))
        j = j + 1
    return h * dc, h * tl


def integrate(lo: float, hi: float, d0: float, t0: float) -> Pair:
    mid: float = lo + 0.5 * (hi - lo)
    a: Pair = gauss(lo, mid)
    b: Pair = gauss(mid, hi)
    dc: float = a[0] + b[0]
    tl: float = a[1] + b[1]
    if abs(d0 - dc) <= 3e-15 * dc and abs(t0 - tl) <= 3e-15 * tl:
        return dc, tl
    l: Pair = integrate(lo, mid, a[0], a[1])
    r: Pair = integrate(mid, hi, b[0], b[1])
    return l[0] + r[0], l[1] + r[1]


def hash_lane(h: int, v: float, scale: float) -> int:
    q: int = int(v * scale + 0.25)
    return ((h ^ q) * 16777619) & 4294967295


def catalog_row(i: int, h: int) -> int:
    z: float = 0.01 + float(i) / 3072.0
    a: float = 1.0 + z
    end: float = log(a) * (z / (a - 1.0))
    p: Pair = gauss(0.0, end)
    q: Pair = integrate(0.0, end, p[0], p[1])
    chi: float = q[0]
    u: float = chi * (0.04 * chi)
    x: float = sqrt(u)
    trans: float = 0.0
    shape: float = 0.0
    if u < 0.01:
        trans = chi * (1.0 + u * (0.16666666666666666 + u * (0.008333333333333333 + u * (0.0001984126984126984 + u * 0.0000027557319223985893))))
    else:
        em: float = exp(x)
        trans = (0.5 * (em - 1.0 / em)) / sqrt(0.04)
    if x < 0.1:
        shape = 0.3333333333333333 + u * (0.06666666666666667 + u * (0.006349206349206349 + u * (0.0003527336860670194 + u * 0.00001282667949334616)))
    else:
        ev: float = exp(2.0 * x)
        shape = (0.5 * (ev - 1.0 / ev) - 2.0 * x) / (4.0 * (x * u))
    dh: float = 299792.458 / 67.66
    dc: float = dh * chi
    dm: float = dh * trans
    dl: float = a * dm
    vol: float = (12.566370614359172 * (dc * (dc * dc))) * shape
    mag: float = 25.0 + 2.171472409516259 * log(dl)
    t: float = q[1] * (977.7922216807892 / 67.66)
    h = hash_lane(h, dc, 1e3)
    h = hash_lane(h, dm, 1e3)
    h = hash_lane(h, dl, 1e3)
    h = hash_lane(h, dm / a, 1e3)
    h = hash_lane(h, mag, 1e6)
    h = hash_lane(h, vol, 1e-5)
    return hash_lane(h, t, 1e6)


def radial(r: float, th: float, v: float, sigma: float) -> Pair:
    u: float = max(0.0, th)
    sn: float = 2.0 * sigma
    r2: float = r * r
    dv: float = r2 * (u * (1.0 + sigma * u))
    den: float = r2 * (1.0 - (2.0 * sn) * (v / r))
    num: float = (1.0 + sn * u) * (v + (sigma * u) * (r2 * (r * u)))
    return -num / den, dv


def deriv(x: float, y: float, v: float, sigma: float, theta0: float) -> Pair:
    if theta0 == 0.0:
        return radial(x, y, v, sigma)
    s2: float = x * x
    p: Pair = radial(y, theta0 * (s2 * s2), v, sigma)
    dr: float = ((4.0 * theta0) * (x * s2)) / p[0]
    return dr, dr * p[1]


def rk4(x: float, y: float, v: float, h: float, sigma: float, s: float) -> Pair:
    half: float = 0.5 * h
    mid: float = x + half
    a: Pair = deriv(x, y, v, sigma, s)
    b: Pair = deriv(mid, y + half * a[0], v + half * a[1], sigma, s)
    c: Pair = deriv(mid, y + half * b[0], v + half * b[1], sigma, s)
    d: Pair = deriv(x + h, y + h * c[0], v + h * c[1], sigma, s)
    return (y + (h / 6.0) * ((a[0] + d[0]) + 2.0 * (b[0] + c[0])),
            v + (h / 6.0) * ((a[1] + d[1]) + 2.0 * (b[1] + c[1])))


def rk_pair(x: float, y: float, v: float, h: float, sigma: float, s: float) -> Triple:
    half: float = 0.5 * h
    a: Pair = rk4(x, y, v, h, sigma, s)
    b: Pair = rk4(x, y, v, half, sigma, s)
    c: Pair = rk4(x + half, b[0], b[1], half, sigma, s)
    dy: float = c[0] - a[0]
    dv: float = c[1] - a[1]
    e: float = max(abs(dy) / (1e-300 + abs(c[0])), abs(dv) / (1e-300 + abs(c[1])))
    return c[0] + dy / 15.0, c[1] + dv / 15.0, e


def star_row(i: int, h0: int) -> int:
    pc: float = 0.0001 + float(i) / 2048.0
    rho: float = exp(log(pc) / 2.0)
    sigma: float = pc / rho
    sn: float = 2.0 * sigma
    v3: float = (1.0 + sigma) / 3.0
    t2: float = -0.5 * ((1.0 + sn) * (v3 + sigma))
    x: float = 0.0001 / sqrt(1.0 - t2)
    x2: float = x * x
    y: float = 1.0 + t2 * x2
    v: float = (x * x2) * (v3 + x2 * ((0.2 * t2) * (1.0 + sn)))
    h: float = 0.25 * x
    left: int = 65536
    while y >= 0.125 and left > 0:
        hd: float = min(h, 20.0 - x)
        p: Triple = rk_pair(x, y, v, hd, sigma, 0.0)
        if p[2] > 4e-13 or p[0] <= 0.0 or p[0] > y or p[1] < v:
            h = 0.5 * hd
        else:
            x = x + hd
            y = p[0]
            v = p[1]
            h = 2.0 * hd if p[2] < 1.25e-14 else hd
        left = left - 1
    z: float = 1.0
    h = 0.0625
    while z > 0.0 and left > 0:
        d: float = min(h, z)
        q: Triple = rk_pair(z, x, v, -d, sigma, y)
        if q[2] > 4e-13 or q[0] < x or q[1] < v:
            h = 0.5 * d
        else:
            z = z - d
            x = q[0]
            v = q[1]
            h = 2.0 * d if q[2] < 1.25e-14 else d
        left = left - 1
    if left == 0 or x > 20.0:
        fail()
    a: float = 0.28209479177387814 * (sqrt(sn) / sqrt(rho))
    h0 = hash_lane(h0, a * x, 1e6)
    h0 = hash_lane(h0, a * (sn * v), 1e6)
    h0 = hash_lane(h0, (2.0 * sn) * (v / x), 1e6)
    h0 = hash_lane(h0, x, 1e6)
    return hash_lane(h0, v, 1e6)


def core(a: float, x: float) -> float:
    dr: float = 5.825901260487881 + a
    sw: bool = dr < x
    r: float = -dr / x if sw else -x / dr
    u0: float = -1.0 / x if sw else 1.0 / dr
    den: float = 1.0 + r * r
    ar: float = u0 * r / den if sw else u0 / den
    ai: float = -u0 / den if sw else (-u0 * r) / den
    u: float = 11.651802520975762 * ar - 1.0
    v: float = 11.651802520975762 * ai
    p: float = 0.0
    q: float = 0.0
    i: int = 0
    while i < 48:
        s: float = v * p + u * q
        p = (u * p - v * q) + COEF[i]
        q = s
        i = i + 1
    wr: float = p * (ar * ar - ai * ai) - q * (2.0 * (ar * ai))
    return max(0.0, 0.5641895835477563 * (ar + 3.544907701811032 * wr))


def wing(a: float, u: float) -> float:
    s: float = max(a, u)
    x: float = u / s
    y: float = a / s
    d: float = x * x + y * y
    b: float = (x / d) / s
    a0: float = (y / d) / s
    w: float = 0.5 * (b * b - a0 * a0)
    w0: float = -(a0 * (a0 * b))
    re: float = 1.0
    im: float = 0.0
    total: float = 1.0
    i: int = 1
    while i < 13:
        mul: float = float(2 * i - 1)
        p: float = mul * (re * w - im * w0)
        q: float = mul * (im * w - re * b)
        re = p
        im = q
        total = total + (p - b * q)
        i = i + 1
    return a0 * (0.5641895835477563 * total)


def spectrum_row(i: int, h: int) -> int:
    k: int = 1 + i // 1000
    a: float = float(k) / 256.0 if k % 8 != 0 else float(k)
    x: float = float(i % 1000) / 80.0 if i % 2 == 0 else float(i % 1000)
    p: float = wing(a, x) if max(a, x) > 12.0 else core(a, x)
    return hash_lane(h, p, 1e7)


def catalog() -> int:
    h: int = 2166136261
    i: int = 0
    while i < 25000:
        h = catalog_row(i, h)
        i = i + 1
    return h


def stars() -> int:
    h: int = 2166136261
    i: int = 0
    while i < 200:
        h = star_row(i, h)
        i = i + 1
    return h


def spectrum() -> int:
    h: int = 2166136261
    i: int = 0
    while i < 100000:
        h = spectrum_row(i, h)
        i = i + 1
    return h


def fail() -> None:
    raise ArithmeticError("stellar integration budget exceeded")


def spectrum_numpy() -> int:
    """Independent-lane batching of the same rational/wing recurrences."""
    i = np.arange(100000, dtype=np.int64)
    k = 1 + i // 1000
    a = np.where(k % 8 != 0, k / 256.0, k)
    x = np.where(i % 2 == 0, (i % 1000) / 80.0, i % 1000)
    outer = np.maximum(a, x) > 12.0
    out = np.empty_like(x)
    out[outer] = wing_arrays(a[outer], x[outer])
    u, v = a[~outer], x[~outer]
    dr = 5.825901260487881 + u
    sw = dr < v
    denom = np.where(sw, -v, dr)
    r = np.where(sw, dr, -v) / denom
    u0 = 1.0 / denom
    den = 1.0 + r * r
    ar = np.where(sw, u0 * r, u0) / den
    ai = np.where(sw, -u0, -u0 * r) / den
    wr, wi = 11.651802520975762 * ar - 1.0, 11.651802520975762 * ai
    p, q = 0.0, 0.0
    for coef in COEF:
        p, q = (wr * p - wi * q) + coef, wi * p + wr * q
    re = p * (ar * ar - ai * ai) - q * (2.0 * (ar * ai))
    out[~outer] = np.maximum(0.0, 0.5641895835477563 * (ar + 3.544907701811032 * re))
    h = 2166136261
    for qv in np.trunc(out * 1e7 + 0.25).astype(np.uint32).tolist():
        h = ((h ^ qv) * 16777619) & 4294967295
    return h


def wing_arrays(a: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Run the exact inverse-square recurrence on all selected wing lanes."""
    s = np.maximum(a, u)
    x, y = u / s, a / s
    d = x*x + y*y
    b, a0 = (x/d)/s, (y/d)/s
    w, w0 = 0.5*(b*b - a0*a0), -(a0*(a0*b))
    re, im, total = 1.0, 0.0, 1.0
    for i in range(1, 13):
        mul = float(2*i - 1)
        re, im = mul*(re*w - im*w0), mul*(im*w - re*b)
        total = total + (re - b*im)
    return a0*(0.5641895835477563*total)


if __name__ == "__main__":
    work = {"catalog": catalog, "stars": stars, "spectrum": spectrum_numpy}[sys.argv[1]]
    start = perf_counter_ns()
    digest = work()
    print((perf_counter_ns() - start) / 1e6, digest)
