"""Packed NumPy baseline for the finite fixtures in run.aln."""
from __future__ import annotations

from dataclasses import dataclass
import math
import sys
import time

import numpy as np

I = int
D = float
V = W = IV = np.ndarray
H = HR = list


@dataclass
class K:
    r0: int
    c0: int
    nr: int
    nc: int
    rank: int
    uv: np.ndarray


@dataclass
class T:
    val: float
    gx: float
    gy: float


def newv(n):
    return np.zeros(n, dtype=np.float64)


def newi(n):
    return np.zeros(n, dtype=np.int64)


def newh():
    return []


def addblock(out, r0, c0, nr, nc, rank, uv):
    out.append(K(r0, c0, nr, nc, rank, uv))


def trim(v, n):
    return v[:n].copy()


def dropv(v):
    pass


def dropi(v):
    pass


def make3(a, b, c):
    return T(a, b, c)


def log(a):
    return math.log(a)


def hypot(a, b):
    ss = a * a + b * b
    return math.sqrt(ss) if 1e-290 < ss < 1e290 else math.hypot(a, b)


def atan2(a, b):
    return math.atan2(a, b)


def sqrt(a):
    return math.sqrt(a)


def dotat(a, ai, b, bi, n):
    return float(np.dot(a[ai:ai+n], b[bi:bi+n]))


def axpyat(y, yi, a, ai, n, c):
    y[yi:yi+n] += c * a[ai:ai+n]


def finite(v):
    return bool(np.isfinite(v).all())


# Exact analytic single-layer kernel at dyadic on-line panel centers.
def kernel_row(n: I) -> V:
    row: V = newv(n)
    h: D = 1.0 / D(n)
    for i in range(n):
        x: D = D(i) * h
        u: D = x + 0.5 * h
        v: D = x - 0.5 * h
        row[i] = -0.15915494309189535 * (u * log(abs(u)) - v * log(abs(v)) - h)
    return row


# Uses packed strided dot products for the same rank-major factors.
def factor(uv: V, nr: I, nc: I, i: I, j: I, rank: I) -> D:
    slab = uv[:rank * (nr + nc)].reshape(rank, nr + nc)
    return float(np.dot(slab[:, i], slab[:, nr + j]))


# Computes the same relative Frobenius certificate, with scale-normalized NumPy reductions.
def certificate(row: V, uv: V, r0: I, c0: I, nr: I, nc: I, rank: I) -> bool:
    i = np.arange(r0, r0 + nr)
    j = np.arange(c0, c0 + nc)
    a = row[np.abs(i[:, None] - j[None, :])]
    slab = uv[:rank * (nr + nc)].reshape(rank, nr + nc)
    e = a - slab[:, :nr].T @ slab[:, nr:]
    aa = float(np.max(np.abs(a)))
    ee = float(np.max(np.abs(e)))
    return ee == 0.0 or (aa > 0.0 and (ee / aa) * math.sqrt(np.sum((e / ee)**2) / np.sum((a / aa)**2)) <= 1e-8)


# Partially pivoted cross; zero rank or failed norm test requests dense storage.
def aca(row: V, r0: I, c0: I, nr: I, nc: I, cap: I) -> V:
    stride: I = nr + nc
    uv: V = newv(stride * cap)
    used: IV = newi(nr)
    rank: I = 0
    i: I = 0
    first: D = 0.0
    keep: I = 0
    while rank < cap:
        off: I = stride * rank
        jmax: I = 0
        mag: D = 0.0
        for j in range(nc):
            v: D = row[abs((r0 + i) - (c0 + j))] - factor(uv, nr, nc, i, j, rank)
            uv[off + nr + j] = v
            if abs(v) > mag:
                mag = abs(v)
                jmax = j
        if mag == 0.0:
            if rank > 0 and certificate(row, uv, r0, c0, nr, nc, rank):
                keep = rank
            break
        pivot: D = uv[off + nr + jmax]
        used[i] = 1
        next_i: I = -1
        nextmag: D = 0.0
        for q in range(nr):
            w: D = row[abs((r0 + q) - (c0 + jmax))] - factor(uv, nr, nc, q, jmax, rank)
            uv[off + q] = w
            if used[q] == 0 and abs(w) > nextmag:
                nextmag = abs(w)
                next_i = q
        for j in range(nc):
            uv[off + nr + j] /= pivot
        rank += 1
        if rank == 1:
            first = mag
        stop: bool = rank == cap or next_i < 0
        if (stop or mag / first < 8e-8) and certificate(row, uv, r0, c0, nr, nc, rank):
            keep = rank
            break
        if stop:
            break
        i = next_i
    result: V = trim(uv, keep * stride)
    dropv(uv)
    dropi(used)
    return result


# Geometric split; dyadic points are already in their spatial-median order.
def tree(row: V, out: H, r0: I, c0: I, nr: I, nc: I) -> None:
    gap: I = max(0, max(c0 - (r0 + nr - 1), r0 - (c0 + nc - 1)))
    far: bool = gap > 0 and min(nr - 1, nc - 1) <= gap
    if far or (nr <= 16 and nc <= 16):
        cap: I = min(32, (nr * nc - 1) // (nr + nc))
        if far and cap > 0:
            uv: V = aca(row, r0, c0, nr, nc, cap)
            if len(uv) != 0:
                addblock(out, r0, c0, nr, nc, len(uv) // (nr + nc), uv)
                return
            dropv(uv)
        dense: V = newv(nr * nc)
        for i in range(nr):
            for j in range(nc):
                dense[i * nc + j] = row[abs((r0 + i) - (c0 + j))]
        addblock(out, r0, c0, nr, nc, -1, dense)
    elif nr > 16 and (nc <= 16 or nr >= nc):
        a: I = nr // 2
        addblock(out, r0, c0, nr, nc, -2, newv(0))
        tree(row, out, r0, c0, a, nc)
        tree(row, out, r0 + a, c0, nr - a, nc)
    else:
        b: I = nc // 2
        addblock(out, r0, c0, nr, nc, -3, newv(0))
        tree(row, out, r0, c0, nr, b)
        tree(row, out, r0, c0 + b, nr, nc - b)


# Applies dense leaves with contiguous dots and ACA leaves as UV, never expanding them.
def multiply(h: HR, x: V, n: I) -> V:
    out: V = newv(n)
    for k in range(len(h)):
        b: K = h[k]
        if b.rank == -1:
            for i in range(b.nr):
                out[b.r0 + i] += dotat(b.uv, i * b.nc, x, b.c0, b.nc)
        elif b.rank > 0:
            for j in range(b.rank):
                base: I = j * (b.nr + b.nc)
                z: D = dotat(b.uv, base + b.nr, x, b.c0, b.nc)
                axpyat(out, b.r0, b.uv, base, b.nr, z)
    return out


# Constant-panel exact double layer and Cartesian target derivatives.
def panel(a: V, j: I, x: D, y: D, selfp: bool) -> T:
    q: I = 2 * j
    b: I = 2 * ((j + 1) % 256)
    dx: D = a[b] - a[q]
    dy: D = a[b + 1] - a[q + 1]
    ell: D = hypot(dx, dy)
    tx: D = dx / ell
    ty: D = dy / ell
    px: D = x - a[q]
    py: D = y - a[q + 1]
    h: D = 0.0 if selfp else (px * dy - py * dx) / ell
    u: D = px * tx + py * ty
    v: D = (x - a[b]) * tx + (y - a[b + 1]) * ty
    p: D = hypot(u, h)
    qd: D = hypot(v, h)
    d: D = 0.0 if h == 0.0 else 0.15915494309189535 * atan2(h * ell, h * h + u * v)
    scale: D = 0.15915494309189535 * ((ell / p) / qd)
    ua: D = u / p
    vb: D = v / qd
    ha: D = h / p
    hb: D = h / qd
    dt: D = -scale * (ua * hb + ha * vb)
    dn: D = scale * (ua * vb - ha * hb)
    return make3(d, tx * dt + ty * dn, ty * dt - tx * dn)


# Left-looking partial-pivot LU, with columns indexed in original row order.
def lu(a: V, rhs: W, n: I) -> V:
    lm: V = newv(n * n)
    um: V = newv(n * n)
    piv: IV = newi(n)
    used: IV = newi(n)
    col: V = newv(n)
    x: V = newv(n)
    for j in range(n):
        for i in range(n):
            col[i] = a[i * n + j]
        for k in range(j):
            b: D = col[piv[k]]
            if b != 0.0:
                axpyat(col, 0, lm, k * n, n, -b)
        p: I = -1
        best: D = 0.0
        for i in range(n):
            c: D = abs(col[i])
            if used[i] == 0 and (p < 0 or c > best):
                p = i
                best = c
        piv[j] = p
        used[p] = 1
        for i in range(j + 1):
            r: I = piv[i]
            um[j * n + i] = col[r]
            col[r] = 0.0
        inv: D = 1.0 / um[j * n + j]
        for i in range(n):
            lm[j * n + i] = col[i] * inv
    for k in range(n):
        s: D = rhs[piv[k]]
        x[k] = s
        axpyat(rhs, 0, lm, k * n, n, -s)
    for j in range(n - 1, -1, -1):
        d: D = x[j] / um[j * n + j]
        x[j] = d
        axpyat(x, 0, um, j * n, j, -d)
    dropv(lm)
    dropv(um)
    dropv(col)
    dropi(piv)
    dropi(used)
    return x


# Computes the complete direct double-layer assembly, solve and target evaluations.
def solve(a: V) -> V:
    n: I = 256
    mat: V = newv(n * n)
    rhs: V = newv(n)
    for i in range(n):
        b: I = 2 * ((i + 1) % n)
        x: D = 0.5 * (a[2 * i] + a[b])
        y: D = 0.5 * (a[2 * i + 1] + a[b + 1])
        rhs[i] = 1.0 + x + 0.5 * (x * x - y * y)
        for j in range(n):
            ent: T = panel(a, j, x, y, i == j)
            mat[i * n + j] = ent.val - (0.5 if i == j else 0.0)
    density: V = lu(mat, rhs, n)
    out: V = newv(600)
    for i in range(200):
        tx: D = -0.59375 + 0.0625 * D(i % 20)
        ty: D = -0.5625 + 0.125 * D(i // 20)
        for j in range(n):
            d: T = panel(a, j, tx, ty, False)
            v: D = density[j]
            out[3 * i] += v * d.val
            out[3 * i + 1] += v * d.gx
            out[3 * i + 2] += v * d.gy
    dropv(density)
    dropv(mat)
    dropv(rhs)
    return out


# Generates the same exactly representable geometry as the Alien fixture.
def square() -> V:
    a: V = newv(512)
    for i in range(256):
        side: I = i // 64
        v: D = D(i % 64) * 0.03125 - 1.0
        if side == 0:
            a[2 * i] = v
            a[2 * i + 1] = -1.0
        elif side == 1:
            a[2 * i] = 1.0
            a[2 * i + 1] = v
        elif side == 2:
            a[2 * i] = -v
            a[2 * i + 1] = 1.0
        else:
            a[2 * i] = -1.0
            a[2 * i + 1] = -v
    return a


# Fixed signal avoids arithmetic library dependencies in the input itself.
def signal(n: I) -> V:
    a: V = newv(n)
    for i in range(n):
        a[i] = D(1 + (i * 37) % 101) * 0.03125
    return a


def build(row):
    h = newh()
    tree(row, h, 0, 0, len(row), len(row))
    return h


def mv50(h, x, count):
    for i in range(count):
        x[0] = i * 0.03125
        out = multiply(h, x, len(x))
    return out


def checksum(v):
    a, b, c = 0.0, 0.0, 0.0
    for i, d in enumerate(v):
        a += d
        b += d * (1 + i % 101)
        c += d * d
    def q(x):
        z = x * 1e7 / len(v)
        return int(z + (-0.5 if z < 0 else 0.5))
    return f"{q(a)}:{q(b)}:{q(c)}"


def main(case):
    if case == "solve":
        a = square()
        solve(a)
        solve(a)
        t0 = time.perf_counter_ns()
        out = solve(a)
        elapsed = time.perf_counter_ns() - t0
    elif case == "build":
        row = kernel_row(1024)
        x = signal(1024)
        build(row)
        build(row)
        t0 = time.perf_counter_ns()
        h = build(row)
        elapsed = time.perf_counter_ns() - t0
        out = multiply(h, x, 1024)
    elif case == "matvec":
        h = build(kernel_row(1024))
        x = signal(1024)
        mv50(h, x, 20)
        t0 = time.perf_counter_ns()
        out = mv50(h, x, 50)
        elapsed = time.perf_counter_ns() - t0
    else:
        raise ValueError("unknown benchmark case")
    if not finite(out):
        raise ArithmeticError("nonfinite benchmark output")
    print(f"{elapsed * 1e-6:.9f} {checksum(out)}")


if __name__ == "__main__":
    main(sys.argv[1])
