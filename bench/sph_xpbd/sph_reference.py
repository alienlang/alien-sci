"""Scalar reference for the matched SPH/XPBD arms. The native emitter translates this subset."""
from math import atan2, sqrt

import numpy as np

Fv = memoryview
Iv = memoryview


def zeros(n):
    return memoryview(np.zeros(n, dtype=np.float64))


def izeros(n):
    return memoryview(np.zeros(n, dtype=np.int32))


def integer(x):
    return int(x)


def floor_cell(x: float, width: float) -> int:
    q: float = x / width
    n: int = integer(q)
    if q < float(n):
        return n - 1
    return n


def bucket(x: int, y: int, mask: int) -> int:
    # Reduce before multiplying in the signed int32 C arm. Only low bits matter.
    return (((x & mask) * (73856093 & mask)) ^ ((y & mask) * (19349663 & mask))) & mask


def graph(p: Fv, n: int, h: float, off: Iv, ids: Iv) -> None:
    nb: int = 1
    while nb * 2 <= n:
        nb = nb * 2
    mask: int = nb - 1
    cells: Iv = izeros(2 * n)
    cur: Iv = izeros(nb)
    begin: Iv = izeros(nb + 1)
    sorted_ids: Iv = izeros(n)
    for i in range(n):
        cells[2 * i] = floor_cell(p[2 * i], 2.0 * h)
        cells[2 * i + 1] = floor_cell(p[2 * i + 1], 2.0 * h)
        b: int = bucket(cells[2 * i], cells[2 * i + 1], mask)
        cur[b] = cur[b] + 1
    for b in range(nb):
        begin[b + 1] = begin[b] + cur[b]
        cur[b] = begin[b]
    for i in range(n):
        b: int = bucket(cells[2 * i], cells[2 * i + 1], mask)
        sorted_ids[cur[b]] = i
        cur[b] = cur[b] + 1
    end: int = 0
    for i in range(n):
        off[i] = end
        for dy in range(-1, 2):
            y: int = cells[2 * i + 1] + dy
            for dx in range(-1, 2):
                x: int = cells[2 * i] + dx
                b: int = bucket(x, y, mask)
                for a in range(begin[b], begin[b + 1]):
                    j: int = sorted_ids[a]
                    if cells[2 * j] == x and cells[2 * j + 1] == y:
                        u: float = p[2 * i] - p[2 * j]
                        v: float = p[2 * i + 1] - p[2 * j + 1]
                        if u * u + v * v <= h * h:
                            ids[end] = j
                            end = end + 1
    off[n] = end


def poly(rr: float, h: float, norm: float) -> float:
    u: float = 1.0 - rr / (h * h)
    if u > 0.0:
        return norm * (u * (u * u))
    return 0.0


def spiky(rr: float, h: float, scale: float) -> float:
    if rr > 0.0:
        r: float = sqrt(rr)
        q: float = 1.0 - r / h
        if q > 0.0:
            return scale * (q * q) / r
    return 0.0


def density(p: Fv, n: int, h: float, m: float, norm: float, off: Iv, ids: Iv, rho: Fv) -> None:
    for i in range(n):
        value: float = 0.0
        for t in range(off[i], off[i + 1]):
            j: int = ids[t]
            x: float = p[2 * i] - p[2 * j]
            y: float = p[2 * i + 1] - p[2 * j + 1]
            value = value + poly(x * x + y * y, h, norm)
        rho[i] = m * value


def clip(x: float, a: int) -> float:
    hi: float = 2.4
    if a == 1:
        hi = 2.0
    if x < 0.0:
        return 0.0
    if x > hi:
        return hi
    return x


def wall(x: float, v: float, a: int) -> float:
    hi: float = 2.4
    if a == 1:
        hi = 2.0
    if (x == 0.0 and v < 0.0) or (x == hi and v > 0.0):
        return 0.0 * v
    return v


def wc_step(p: Fv, v: Fv, n: int, h: float, dt: float, m: float, norm: float, g: float, lap: float) -> None:
    off: Iv = izeros(n + 1)
    ids: Iv = izeros(96 * n)
    rho: Fv = zeros(n)
    pre: Fv = zeros(n)
    u: Fv = zeros(2 * n)
    graph(p, n, h, off, ids)
    density(p, n, h, m, norm, off, ids, rho)
    for i in range(n):
        pre[i] = 0.075 * (pow(rho[i], 7.0) - 1.0)
    for i in range(n):
        ax: float = 0.0
        ay: float = 0.0
        for t in range(off[i], off[i + 1]):
            j: int = ids[t]
            x: float = p[2 * i] - p[2 * j]
            y: float = p[2 * i + 1] - p[2 * j + 1]
            rr: float = x * x + y * y
            if rr > 0.0:
                rad: float = sqrt(rr)
                s: float = 1.0 - rad / h
                if s > 0.0:
                    ri: float = rho[i]
                    rj: float = rho[j]
                    ps: float = pre[i] / (ri * ri) + pre[j] / (rj * rj)
                    dot: float = x * (v[2 * i] - v[2 * j]) + y * (v[2 * i + 1] - v[2 * j + 1])
                    vis: float = 0.0
                    if dot != 0.0:
                        vis = (((0.0006 * lap) * (s * dot)) / rr) / (ri + rj)
                    gain: float = -m * (ps * (g * (s * s) / rad) + vis)
                    ax = ax + gain * x
                    ay = ay + gain * y
        u[2 * i] = v[2 * i] + dt * ax
        u[2 * i + 1] = v[2 * i + 1] + dt * (ay - 9.81)
    for k in range(2 * n):
        a: int = k % 2
        p[k] = clip(p[k] + dt * u[k], a)
        v[k] = wall(p[k], u[k], a)


def pressure_lambda(p: Fv, n: int, h: float, m: float, g: float, off: Iv, ids: Iv, rho: Fv, lam: Fv) -> None:
    for i in range(n):
        err: float = rho[i] - 1.0
        lam[i] = 0.0
        if err > 0.0:
            sx: float = 0.0
            sy: float = 0.0
            ss: float = 0.0
            for t in range(off[i], off[i + 1]):
                j: int = ids[t]
                x: float = p[2 * i] - p[2 * j]
                y: float = p[2 * i + 1] - p[2 * j + 1]
                a: float = m * spiky(x * x + y * y, h, g)
                dx: float = a * x
                dy: float = a * y
                sx = sx + dx
                sy = sy + dy
                ss = ss + (dx * dx + dy * dy)
            lam[i] = -err / (0.04 + ((sx * sx + sy * sy) + ss))


def project(p: Fv, n: int, h: float, m: float, norm: float, g: float, off: Iv, ids: Iv, lam: Fv, q: Fv) -> None:
    base: float = poly((h * h) * 0.09, h, norm)
    for i in range(n):
        sx: float = 0.0
        sy: float = 0.0
        for t in range(off[i], off[i + 1]):
            j: int = ids[t]
            x: float = p[2 * i] - p[2 * j]
            y: float = p[2 * i + 1] - p[2 * j + 1]
            rr: float = x * x + y * y
            w: float = poly(rr, h, norm) / base
            w2: float = w * w
            s: float = (m * spiky(rr, h, g)) * ((lam[i] + lam[j]) - 0.0000002 * (w2 * w2))
            sx = sx + s * x
            sy = sy + s * y
        q[2 * i] = clip(p[2 * i] + sx, 0)
        q[2 * i + 1] = clip(p[2 * i + 1] + sy, 1)


def xsph(p: Fv, v: Fv, n: int, h: float, m: float, norm: float, off: Iv, ids: Iv, rho: Fv, out: Fv) -> None:
    for i in range(n):
        sx: float = 0.0
        sy: float = 0.0
        for t in range(off[i], off[i + 1]):
            j: int = ids[t]
            x: float = p[2 * i] - p[2 * j]
            y: float = p[2 * i + 1] - p[2 * j + 1]
            s: float = ((2.0 * m) * poly(x * x + y * y, h, norm)) / (rho[i] + rho[j])
            sx = sx + s * (v[2 * j] - v[2 * i])
            sy = sy + s * (v[2 * j + 1] - v[2 * i + 1])
        out[2 * i] = wall(p[2 * i], v[2 * i] + 0.025 * sx, 0)
        out[2 * i + 1] = wall(p[2 * i + 1], v[2 * i + 1] + 0.025 * sy, 1)


def pbf_step(p: Fv, v: Fv, n: int, h: float, dt: float, m: float, norm: float, g: float) -> None:
    off: Iv = izeros(n + 1)
    ids: Iv = izeros(96 * n)
    rho: Fv = zeros(n)
    lm: Fv = zeros(n)
    q: Fv = zeros(2 * n)
    old: Fv = zeros(2 * n)
    for k in range(2 * n):
        old[k] = p[k]
        a: int = k % 2
        grav: float = -9.81 * float(a)
        p[k] = clip(p[k] + dt * (v[k] + dt * grav), a)
    for step in range(4):
        graph(p, n, h, off, ids)
        density(p, n, h, m, norm, off, ids, rho)
        pressure_lambda(p, n, h, m, g, off, ids, rho, lm)
        project(p, n, h, m, norm, g, off, ids, lm, q)
        for k in range(2 * n):
            p[k] = q[k]
    graph(p, n, h, off, ids)
    density(p, n, h, m, norm, off, ids, rho)
    for k in range(2 * n):
        q[k] = (p[k] - old[k]) / dt
    xsph(p, q, n, h, m, norm, off, ids, rho, v)


def fluid(initial: Fv, n: int, steps: int, pbf: bool, out: Fv) -> None:
    h: float = 0.095
    m: float = 0.00165
    u: float = 1.0 / h
    a: float = (u * u) / 3.141592653589793
    b: float = a / h
    norm: float = a * 4.0
    g: float = b * -30.0
    lap: float = (b * 40.0) / h
    p: Fv = zeros(2 * n)
    v: Fv = zeros(2 * n)
    for j in range(2 * n):
        p[j] = initial[j]
    for s in range(steps):
        if pbf:
            pbf_step(p, v, n, h, 0.004, m, norm, g)
        else:
            wc_step(p, v, n, h, 0.003, m, norm, g, lap)
    for j in range(2 * n):
        out[j] = p[j]
        out[2 * n + j] = v[j]


def dot(a: Fv, b: Fv, i: int, j: int) -> float:
    return (a[i] * b[j] + a[i + 1] * b[j + 1]) + a[i + 2] * b[j + 2]


def cross(a: Fv, b: Fv, out: Fv) -> None:
    out[0] = a[1] * b[2] - a[2] * b[1]
    out[1] = a[2] * b[0] - a[0] * b[2]
    out[2] = a[0] * b[1] - a[1] * b[0]


def distance(p: Fv, a: int, b: int, rest: float, g: Fv) -> float:
    for j in range(3):
        g[j] = p[3 * a + j] - p[3 * b + j]
    length: float = sqrt(dot(g, g, 0, 0))
    if length > 1e-90:
        u: float = 1.0 / length
        for j in range(3):
            g[j] = u * g[j]
            g[3 + j] = -g[j]
    else:
        for j in range(6):
            g[j] = 0.0
    return length - rest


def dihedral(p: Fv, a: int, b: int, c: int, d: int, rest: float, g: Fv) -> float:
    e: Fv = zeros(3)
    u: Fv = zeros(3)
    v: Fv = zeros(3)
    na: Fv = zeros(3)
    nb: Fv = zeros(3)
    ab: Fv = zeros(3)
    for j in range(3):
        x: float = p[3 * a + j]
        e[j] = p[3 * b + j] - x
        u[j] = p[3 * c + j] - x
        v[j] = p[3 * d + j] - x
    cross(e, u, na)
    cross(v, e, nb)
    a2: float = dot(na, na, 0, 0)
    b2: float = dot(nb, nb, 0, 0)
    l2: float = dot(e, e, 0, 0)
    if not (l2 > 1e-100 and a2 > 1e-100 and b2 > 1e-100):
        for j in range(12):
            g[j] = 0.0
        return 0.0
    l: float = sqrt(l2)
    fa: float = -l / a2
    fb: float = -l / b2
    fu: float = -dot(u, e, 0, 0) / l2
    fv: float = -dot(v, e, 0, 0) / l2
    inva: float = 1.0 / sqrt(a2)
    invb: float = 1.0 / sqrt(b2)
    invl: float = 1.0 / l
    for j in range(3):
        g[6 + j] = fa * na[j]
        g[9 + j] = fb * nb[j]
        g[3 + j] = fu * g[6 + j] + fv * g[9 + j]
        g[j] = -(g[3 + j] + (g[6 + j] + g[9 + j]))
        na[j] = inva * na[j]
        nb[j] = invb * nb[j]
        e[j] = invl * e[j]
    cross(na, nb, ab)
    err: float = atan2(dot(e, ab, 0, 0), dot(na, nb, 0, 0)) - rest
    if err > 3.141592653589793:
        return err - 6.283185307179586
    if err < -3.141592653589793:
        return err + 6.283185307179586
    return err


def cloth_sweep(p: Fv, weights: Fv, cons: Fv, nc: int, dt2: float, lam: Fv) -> None:
    g: Fv = zeros(12)
    vertices: Iv = izeros(4)
    mw: Fv = zeros(4)
    for i in range(nc):
        base: int = i * 7
        dim: int = 2
        if cons[base] == 1.0:
            dim = 4
        for j in range(4):
            vertices[j] = integer(cons[base + 1 + j])
            mw[j] = 0.0
            if j < dim:
                mw[j] = weights[vertices[j]]
        rest: float = cons[base + 5]
        err: float = 0.0
        if dim == 2:
            err = distance(p, vertices[0], vertices[1], rest, g)
        else:
            err = dihedral(p, vertices[0], vertices[1], vertices[2], vertices[3], rest, g)
        q2: float = mw[0] * dot(g, g, 0, 0) + mw[1] * dot(g, g, 3, 3)
        if dim == 4:
            q2 = q2 + (mw[2] * dot(g, g, 6, 6) + mw[3] * dot(g, g, 9, 9))
        if q2 > 0.0:
            alpha: float = cons[base + 6] / dt2
            dl: float = (-err - alpha * lam[i]) / (q2 + alpha)
            lam[i] = lam[i] + dl
            if dl != 0.0:
                for j in range(dim):
                    if mw[j] != 0.0:
                        v: int = 3 * vertices[j]
                        s: float = mw[j] * dl
                        for k in range(3):
                            p[v + k] = p[v + k] + s * g[3 * j + k]


def cloth(initial: Fv, weights: Fv, cons: Fv, n: int, nc: int, steps: int, out: Fv) -> None:
    dt: float = 0.016 / 4.0
    kick: float = dt * -9.81
    gain: float = 1.0 / (dt * (1.0 + dt * 1.5))
    p: Fv = zeros(3 * n)
    q: Fv = zeros(3 * n)
    v: Fv = zeros(3 * n)
    lam: Fv = zeros(nc)
    for j in range(3 * n):
        p[j] = initial[j]
    for s in range(4 * steps):
        for j in range(3 * n):
            q[j] = p[j]
            if weights[j // 3] != 0.0:
                g: float = 0.0
                if j % 3 == 1:
                    g = kick
                q[j] = p[j] + dt * (v[j] + g)
        for i in range(nc):
            lam[i] = 0.0
        cloth_sweep(q, weights, cons, nc, dt * dt, lam)
        for j in range(n):
            y: int = 3 * j + 1
            if weights[j] != 0.0 and q[y] < 0.0:
                q[y] = 0.0
        for j in range(3 * n):
            v[j] = (q[j] - p[j]) * gain
            p[j] = q[j]
    for j in range(3 * n):
        out[j] = p[j]
        out[3 * n + j] = v[j]
