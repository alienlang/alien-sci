"""NumPy arm: the same Newton, Jacobi and radix-4 Stockham kernels in batches."""
from time import perf_counter_ns

import numpy as np


SURFACES = (
    (0., .035, -.2, 2e-7, -2e-10, 1e-13, 1.52),
    (4., -.015, 0., -1e-7, 0., 0., 1.),
    (7., -.030, 0., 0., 0., 0., 1.64),
    (9., .028, -.5, 3e-7, 0., 0., 1.),
    (12., .035, 0., 0., 0., 0., 1.52),
    (16., -.019, 0., 0., 0., 0., 1.),
    (60., 0., 0., 0., 0., 0., 1.),
)


def mark(h, x):
    return ((h ^ x) * 65599) & 0xffffffff


def lanes(h, a):
    for x in np.floor(a.ravel() * 100000.0 + 0.5).astype(np.int32).tolist():
        h = mark(h, x)
    return h


def seed_point(x, y, z, u, v, w, c, k):
    plane = -z / w
    if c == 0.0:
        return plane
    e = c * (1.0 + k)
    a = c * (u * u + v * v) + e * (w * w)
    b = (c * (x * u + y * v) + e * (z * w)) - w
    g = (c * (x * x + y * y) + e * (z * z)) - 2.0 * z
    disc = b * b - a * g
    h = np.sqrt(np.maximum(0.0, disc))
    j = np.where(b < 0.0, h - b, -(b + h))
    p = np.divide(g, j, out=np.full_like(g, -1.0), where=j != 0.0)
    q = np.divide(j, a, out=np.full_like(j, -1.0), where=a != 0.0)
    good = (disc >= 0.0) & ((u != 0.0) | (v != 0.0))
    p_ok = good & (p >= 0.0) & (e * (z + p * w) < 1.0)
    q_ok = good & (q >= 0.0) & (e * (z + q * w) < 1.0)
    return np.where(p_ok & q_ok, np.minimum(p, q), np.where(p_ok, p, np.where(q_ok, q, plane)))


def rays(count):
    i = np.arange(count, dtype=np.int64)
    x = (i * 73 % 1009 - 504) / 120.0
    y = ((i * 193 + 7) % 1013 - 506) / 120.0
    z = -12.0
    norm = np.sqrt(.015**2 + .009**2 + 1.0)
    u, v, w = .015 / norm, -.009 / norm, 1.0 / norm
    n0, opl = 1.0, 0.0
    for z0, c, k, a4, a6, a8, n1 in SURFACES:
        d = np.broadcast_to(seed_point(x, y, z - z0, u, v, w, c, k), x.shape)
        for _ in range(33):
            px, py = x + d * u, y + d * v
            rr = px * px + py * py
            root = np.sqrt(1.0 - (1.0 + k) * (c * c) * rr)
            conic = c * rr / (1.0 + root)
            asph = (rr * rr) * (a4 + rr * (a6 + rr * a8))
            sag = conic + asph
            slope = c / root + rr * (4.0 * a4 + rr * (6.0 * a6 + rr * (8.0 * a8)))
            sx, sy = px * slope, py * slope
            local_z = (z - z0) + d * w
            res = local_z - sag
            eps = 8.881784197001252e-16 * np.maximum(np.maximum(np.abs(conic), np.abs(asph)),
                                                     np.maximum(np.abs(z - z0), np.abs(local_z)))
            done = np.abs(res) <= eps
            if done.all():
                break
            d = np.where(done, d, d - res / (w - (sx * u + sy * v)))
        else:
            raise ArithmeticError('ray did not converge')
        x, y, z = x + d * u, y + d * v, z + d * w
        opl = opl + n0 * d
        if n0 != n1:
            l = np.sqrt(sx * sx + sy * sy + 1.0)
            nx, ny, nz = -sx / l, -sy / l, 1.0 / l
            inc = nx * u + ny * v + nz * w
            eta = n0 / n1
            tx, ty, tz = eta * (u - inc * nx), eta * (v - inc * ny), eta * (w - inc * nz)
            out = np.sqrt(np.maximum(0.0, 1.0 - (tx * tx + ty * ty + tz * tz)))
            u, v, w = tx + out * nx, ty + out * ny, tz + out * nz
        n0 = n1
    return lanes(1, np.stack((x, y, opl), axis=-1))


def coords(side):
    x = (2 * np.arange(side) + 1 - side) / float(side)
    return np.meshgrid(x, x)


def radial(rho, n, m):
    k = (n - m) // 2
    x = 2.0 * (rho * rho) - 1.0
    a = float(m)
    p, q = np.ones_like(rho), np.ones_like(rho)
    if k > 0:
        p = 0.5 * ((a + 2.0) * x - a)
        for v in range(2, k + 1):
            j = float(v)
            t0 = 2.0 * j + a
            t1, t2 = t0 - 1.0, t0 - 2.0
            p0 = t1 * (t0 * t2 * x - a * a)
            p1 = 2.0 * (j - 1.0) * (j - 1.0 + a) * t0
            p, q = (p0 * p - p1 * q) / (2.0 * j * (j + a) * t2), p
    factor, power, mm = np.ones_like(rho), rho, m
    while mm:
        if mm % 2:
            factor = factor * power
        power, mm = power * power, mm // 2
    return np.where(rho == 1.0, 1.0, factor * p)


def synth(side):
    x, y = coords(side)
    rr = x * x + y * y
    mask = rr <= 1.0
    rho, theta = np.sqrt(rr[mask]), np.arctan2(y[mask], x[mask])
    v = np.zeros_like(rho)
    j = 1
    for n in range(8):
        for k in range(n + 1):
            odd = n % 2
            m = odd + 2 * ((k + 1 - odd) // 2)
            zz = radial(rho, n, m) * np.sqrt((2 if m else 1) * (n + 1))
            if m:
                zz = zz * (np.cos(m * theta) if j % 2 == 0 else np.sin(m * theta))
            v = v + (((j - 1) * 19 % 37 - 18) / 500.0) * zz
            j += 1
    out = np.zeros_like(rr)
    out[mask] = v
    return lanes(1, out)


def fft_axis(a, tw):
    n = a.shape[0]
    stage = 1
    while stage < n:
        step = n // (4 * stage)
        v = a.reshape(stage, 4, step, n)
        j = np.arange(stage)[:, None, None] * step
        a0, a1, a2, a3 = v[:, 0], v[:, 1] * tw[j], v[:, 2] * tw[2*j], v[:, 3] * tw[3*j]
        t0, t1 = a0 + a2, a0 - a2
        t2, t3 = a1 + a3, (a1 - a3) * 1j
        a = np.stack((t0 + t2, t1 - t3, t0 - t2, t1 + t3)).reshape(n, n)
        stage *= 4
    return np.ascontiguousarray(a.T)


def fft2(a, tw):
    return fft_axis(fft_axis(a, tw), tw)


def diffract(side, n, count):
    angle = -6.283185307179586 * np.arange(n) / float(n)
    tw = np.cos(angle) + 1j * np.sin(angle)
    h = 1
    for k in range(count):
        x, y = coords(side)
        r2 = x*x + y*y
        mask = r2 <= 1.0
        wave = (2.0 * r2 - 1.0) * (0.02 + k * 0.006) + 0.011 * x * y
        p = 6.283185307179586 * wave
        a = np.zeros((n, n), dtype=np.complex128)
        a[:side, :side] = np.where(mask, np.cos(p) + 1j * np.sin(p), 0j)
        f = fft2(a, tw)
        psf = (f.real*f.real + f.imag*f.imag) / (n*n * mask.sum())
        h = lanes(h, psf)
        otf = fft2(psf, tw).conj()
        otf = otf / otf[0, 0].real
        mtf = np.sqrt(otf.real*otf.real + otf.imag*otf.imag)
        h = lanes(h, np.stack((otf.real, otf.imag, mtf), axis=-1))
    return h


def main():
    warm = 1
    for i in range(520):
        warm = mark(warm, rays(16 + i % 4))
        warm = mark(warm, synth(8))
        warm = mark(warm, diffract(8, 16, 1))
    t0 = perf_counter_ns()
    a = rays(50000)
    t1 = perf_counter_ns()
    b = synth(128)
    t2 = perf_counter_ns()
    c = diffract(128, 256, 10)
    t3 = perf_counter_ns()
    print(t1-t0, t2-t1, t3-t2, a, b, c, warm)


if __name__ == '__main__':
    main()
