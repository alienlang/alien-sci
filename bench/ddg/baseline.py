"""Vectorized NumPy reference with a canonical sparse matrix, no SciPy dependency."""
import struct
import sys
import time

import numpy as np

TAU = 2.0 * np.pi


def load(path):
    with open(path, 'rb') as f:
        n, nf = struct.unpack('<II', f.read(8))
        xyz = np.fromfile(f, '<f8', 3 * n).reshape(n, 3)
        tri = np.fromfile(f, '<i4', 3 * nf).reshape(nf, 3)
    return xyz, tri


def dot(x, y):
    return (x[..., 0] * y[..., 0] + x[..., 1] * y[..., 1]) + x[..., 2] * y[..., 2]


def norm(x):
    return np.sqrt(dot(x, x))


def assemble(p, t):
    a, b, c = p[t].transpose(1, 0, 2)
    ab, ac, bc = b - a, c - a, c - b
    area = norm(np.cross(ab, ac))
    d = np.stack((dot(ab, ac), -dot(ab, bc), dot(ac, bc)), axis=1)
    s = np.stack((dot(bc, bc), dot(ac, ac), dot(ab, ab)), axis=1)
    q = d / area[:, None]
    length = np.sqrt(s).mean()
    u, v = np.roll(np.arange(3), -1), np.roll(np.arange(3), -2)
    local = s[:, u] * .125 * q[:, u] + s[:, v] * .125 * q[:, v]
    mixed = np.where(d < 0, area[:, None] * .25,
                     np.where((d[:, u] < 0) | (d[:, v] < 0), area[:, None] * .125, local))
    mass = np.bincount(t.ravel(), mixed.ravel(), minlength=len(p))
    angle = np.bincount(t.ravel(), np.arctan2(area[:, None], d).ravel(), minlength=len(p))
    ri = np.concatenate((t.ravel(), t[:, u].ravel(), t[:, v].ravel()))
    ci = np.concatenate((t.ravel(), t[:, v].ravel(), t[:, u].ravel()))
    x = np.concatenate(((.5 * (q[:, u] + q[:, v])).ravel(), (-.5 * q).ravel(), (-.5 * q).ravel()))
    keys = (ri.astype(np.int64) * len(p) + ci)
    order = np.argsort(keys, kind='stable')
    keys = keys[order]
    starts = np.r_[0, np.flatnonzero(keys[1:] != keys[:-1]) + 1]
    r, c = np.divmod(keys[starts], len(p))
    value = np.add.reduceat(x[order], starts)
    ptr = np.r_[0, np.cumsum(np.bincount(r, minlength=len(p)))]
    return ptr, r, c, value, mass, TAU - angle, length * length


def geometry(p, t):
    ptr, r, c, v, mass, k, _ = assemble(p, t)
    z = np.add.reduceat(v[:, None] * (p[c] - p[r]), ptr[:-1], axis=0)
    h = norm(z / (2 * mass[:, None]))
    root = np.sqrt(np.maximum(0, h * h - k / mass))
    return mass, v[r == c], k, h, h + root, h - root


def solve(lap, rhs, x, alpha, beta, pin=-1):
    ptr, r, c, v, mass, _, _ = lap
    data = alpha * v
    diagonal = r == c
    data[diagonal] += beta * mass
    if pin >= 0:
        data[(r == pin) | (c == pin)] = 0
        data[diagonal & (r == pin)] = 1
    inv = 1 / data[diagonal]

    def apply(y):
        return np.add.reduceat(data * y[c], ptr[:-1])

    rem = rhs - apply(x)
    p = rem * inv
    rz = np.dot(rem, p)
    target = 1e-26 * np.dot(rhs, rhs)
    for _ in range(10000):
        if np.dot(rem, rem) <= target:
            return x
        q = apply(p)
        a = rz / np.dot(p, q)
        x += a * p
        rem -= a * q
        z = inv * rem
        after = np.dot(z, rem)
        p = z + (after / rz) * p
        rz = after
    raise RuntimeError('PCG did not converge')


def heat(p, t):
    lap = assemble(p, t)
    rhs = np.zeros(len(p))
    rhs[0] = 1
    u = solve(lap, rhs, np.zeros(len(p)), lap[-1], 1)
    a, b, c = p[t].transpose(1, 0, 2)
    ab, ac = b - a, c - a
    n = np.cross(ab, ac)
    n /= norm(n)[:, None]
    g, h = np.cross(ac, n), np.cross(n, ab)
    ua, ub, uc = u[t].T
    grad = g * (ub - ua)[:, None] + h * (uc - ua)[:, None]
    length = norm(grad)[:, None]
    field = np.divide(-grad, length, out=np.zeros_like(grad), where=length != 0)
    y, z = .5 * dot(g, field), .5 * dot(h, field)
    rhs = np.bincount(t.ravel(), np.stack((-(y + z), y, z), axis=1).ravel(), minlength=len(p))
    rhs[0] = 0
    return np.maximum(0, solve(lap, rhs, np.zeros(len(p)), 1, 0, 0))


def flow(p, t):
    p = p.copy()
    for _ in range(5):
        lap = assemble(p, t)
        for ax in range(3):
            x = p[:, ax].copy()
            p[:, ax] = solve(lap, lap[4] * x, x, .0007, 1)
    return p


def moment(x):
    return np.dot(x, 1 + np.arange(x.size) % 17)


def quant(v, factor):
    return str(int(v * factor + .5))


def run(large, small, report):
    t0 = time.perf_counter_ns()
    mass, diag, k, h, k1, k2 = geometry(*large)
    t1 = time.perf_counter_ns()
    d = heat(*small)
    t2 = time.perf_counter_ns()
    out = flow(*small)
    t3 = time.perf_counter_ns()
    if report:
        ge = ':'.join([quant(mass.sum(), 1e8), quant(diag.sum(), 1e5), quant(k.sum(), 1e8),
                       quant(moment(h), 1e4), quant(moment(k1), 1e4), quant(moment(k2), 1e4)])
        print(t1 - t0, t2 - t1, t3 - t2, ge, quant(moment(d), 1e5), quant(moment(np.abs(out.ravel())), 1e5))


if __name__ == '__main__':
    a, b = map(load, sys.argv[1:])
    run(a, b, False)
    run(a, b, True)
