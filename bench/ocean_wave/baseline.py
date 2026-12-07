"""Matched equations with NumPy arrays for fixed-size quadrature and sample grids."""
import math
import sys
import time

import numpy as np

TAU = math.tau
CUTS = np.array([0, .25, .5, .75, .875, 1, 1.125, 1.25, 1.5, 1.75, 2, 2.4, 2.8, 3.2])
DEPTHS = (.25, 2, 12, 80, 1600, 100000)


def wave(period, depth):
    """Bracketed Newton, followed by the overflow-free group correction."""
    om = TAU / period
    b = om * ((om / 9.81) * depth)
    if b >= 20:
        q = b
    else:
        root = math.sqrt(b)
        q = lo = max(root, b)
        hi = b + root
        for _ in range(60):
            u = -math.expm1(-2 * q)
            th = u / (2 - u)
            f = q * th - b
            if abs(f) <= 5e-16 * b:
                break
            if f < 0:
                lo = q
            else:
                hi = q
            x = q - f / (th + q * ((1 - th) * (1 + th)))
            q = x if lo < x < hi else .5 * (lo + hi)
    k = q / depth
    c = om / k
    x = 2 * q
    group = 0 if q > 24 else (2 * x) * math.exp(-x) / (-math.expm1(-2 * x))
    return k, c, c * (.5 * (1 + group)), q, om


def mix(h, v):
    """Hash inputs remain below 2**53, including the rolling multiply."""
    return (h * 65599 + int(10000 * (v + 100) + .5)) % 1000000007


def rays(_):
    h = 0
    for i in range(50000):
        period = 4 + .009 * (i % 947)
        d = DEPTHS[i % 6] * (1 + .00025 * (i % 277))
        a = -.55 + .002 * (i % 550)
        _, c0, cg0, _, _ = wave(period, 200 + i % 67)
        k, c1, cg1, _, _ = wave(period, d)
        s = (math.sin(a) / c0) * c1
        ct = math.sqrt((1 - s) * (1 + s))
        hs = 2.4 * (math.sqrt(cg0 / cg1) * math.sqrt(math.cos(a) / ct))
        h = mix(mix(mix(mix(h, k), cg1), hs), math.atan2(s, ct))
    return h


def shape(u, lg):
    u2 = u * u
    if lg == 0:
        boost = 1
    else:
        dx = (1 - u) / (u * np.where(u > 1, .07, .09))
        boost = np.where(u > .25, np.exp(lg * np.exp(-.5 * (dx * dx))), 1)
    return np.where(u > 3.2, 0, np.exp(-1.25 * (u2 * u2)) * boost)


def area(gl, lg):
    if lg == 0:
        return .2
    x, w = gl
    half = .5 * np.diff(CUTS)
    mid = CUTS[:-1] + half
    u0 = mid[:, None] - half[:, None] * x
    u1 = mid[:, None] + half[:, None] * x
    return np.sum(half * np.sum(w * ((u0 * (u0 * u0)) * shape(u0, lg) + (u1 * (u1 * u1)) * shape(u1, lg)), axis=1))


def moment_node(l, lg):
    u = np.exp(l)
    u2 = u * u
    z = shape(u, lg)
    z2 = z * u2
    return np.stack((z2 * u2, z2 * u, z2, z))


def moments(gl, wp, lg, scale):
    x, w = gl
    edges = (math.log(wp) - math.log(7), -1.3862943611198906, 0., math.log(wp) - math.log(.35))
    m = np.zeros(4)
    for a, b in zip(edges, edges[1:]):
        step = (b - a) / 8
        mid = a + (np.arange(8) + .5) * step
        half = .5 * step
        d = half * x
        m += half * np.sum(np.sum(w * (moment_node(mid[:, None] - d, lg) + moment_node(mid[:, None] + d, lg)), axis=2), axis=1)
    return m * scale * np.array([1., wp, wp * wp, (wp * wp) * (wp * wp)])


def seas(gl):
    h = 0
    step = (7 - .35) / 256
    t = (np.arange(128) * .125)[:, None]
    for i in range(200):
        hs, wp, lg = 1.5 + .013 * i, .75 + .0025 * (i % 71), math.log(1 + .025 * (i % 101))
        a0 = .25 * hs
        scale = (a0 * a0) / area(gl, lg)
        for v in moments(gl, wp, lg, scale):
            h = mix(h, v)
        om = .35 + step * (np.arange(256) + .5)
        k = np.array([wave(TAU / x, 17)[0] for x in om])
        u = wp / om
        u2 = u * u
        density = (scale / wp) * ((u * (u2 * u2)) * shape(u, lg))
        amp = np.sqrt(2 * (step * density))
        phi = np.empty(256)
        rng = 77 + i
        for j in range(256):
            rng = (rng * 1664525 + 1013904223) & 0xffffffff
            phi[j] = 1.4629180792671596e-9 * rng
        ys = np.sum(amp * np.cos((om * t - k * .75) + phi), axis=1)
        for y in ys:
            h = mix(h, y)
    return h


def pile(gl):
    x, w = gl
    h = 0
    _, c, _, q, om = wave(7.2, 12)
    den, u = .5 * (1 + (9.81 / c) / om), 1.1 * om
    drag, mass = ((.5 * 1025) * 1.2) * 1.4, (((.7853981633974483 * 1025) * 1.9) * 1.4) * 1.4
    phase = (TAU * (np.arange(5000) / 5000))[:, None]
    speed, fi = u * np.cos(phase), mass * ((u * om) * np.sin(phase))

    def force(s):
        ch = np.exp(-q * s) * (den * (1 + np.exp((-2 * (1 - s)) * q)))
        v = speed * ch
        return drag * (v * np.abs(v)) + fi * ch

    s, t = .5 - .5 * x, .5 + .5 * x
    a, b = force(s), force(t)
    f = 1e-5 * ((.5 * np.sum(w * (a + b), axis=1)) * 12)
    m = 1e-5 * (((.5 * np.sum(w * ((1 - s) * a + (1 - t) * b), axis=1)) * 12) * 12)
    for shear, moment in zip(f, m):
        h = mix(mix(h, shear), moment)
    return h


def main():
    name = sys.argv[1]
    f = {'rays': rays, 'seas': seas, 'pile': pile}[name]
    n = 32 if name == 'pile' else 16
    x, w = np.polynomial.legendre.leggauss(n)
    gl = (x[n // 2:], w[n // 2:])
    warm = f(gl)
    t0 = time.perf_counter_ns()
    h = f(gl)
    ns = time.perf_counter_ns() - t0
    if h != warm:
        raise RuntimeError('checksum changed after warmup')
    print(name, ns, h)


if __name__ == '__main__':
    main()
