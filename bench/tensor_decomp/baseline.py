"""Shared algorithm reference for the tensor decomposition benchmark.

The NumPy arm uses single-threaded array primitives for panel operations. The
scalar C, Rust, Go and JS ports use the same sweeps, thresholds, and mode order.
"""
from dataclasses import dataclass
from math import hypot, sqrt
import sys
from time import perf_counter_ns

import numpy as np


@dataclass
class Mat:
    rows: int
    cols: int
    a: np.ndarray


Mats = list[Mat]
Ints = list[int]


def zeros(rows: int, cols: int) -> Mat:
    return Mat(rows, cols, np.zeros((rows, cols)))


def new_mats(n: int) -> Mats:
    return [None] * n


def new_ints(n: int) -> Ints:
    return [0] * n


def reshape(a: Mat, rows: int, cols: int) -> Mat:
    return Mat(rows, cols, a.a.reshape(rows, cols))


def get(a: Mat, i: int, j: int) -> float:
    return a.a[i, j]


def put(a: Mat, i: int, j: int, v: float) -> None:
    a.a[i, j] = v


def clone(a: Mat) -> Mat:
    return Mat(a.rows, a.cols, a.a.copy())


def transpose(a: Mat) -> Mat:
    return Mat(a.cols, a.rows, a.a.T.copy())


def gemm(a: Mat, b: Mat) -> Mat:
    return Mat(a.rows, b.cols, a.a @ b.a)


def dot(a: Mat, b: Mat) -> float:
    return float(np.dot(a.a.ravel(), b.a.ravel()))


def residual(a: Mat, b: Mat) -> float:
    dist = a.a - b.a
    flat = dist.ravel()
    return sqrt(float(np.dot(flat, flat)))


def rowdot(a: Mat, i: int, b: Mat, j: int) -> float:
    return float(np.dot(a.a[i], b.a[j]))


def rotate(a: Mat, p: int, q: int, c: float, s: float) -> None:
    u = a.a[p].copy()
    v = a.a[q].copy()
    a.a[p] = c * u - s * v
    a.a[q] = s * u + c * v


def qr(a: Mat) -> Mats:
    # LAPACK GEQRF/ORGQR are thin Householder QR, not normal equations.
    q, r = np.linalg.qr(a.a, mode="reduced")
    k = min(a.rows, a.cols)
    return [Mat(a.rows, k, q), Mat(k, a.cols, r)]


def solve(a: Mat, b: Mat) -> Mat:
    # LAPACK GESV uses the same partial-pivoting LU algorithm as the scalar arms.
    return Mat(b.rows, b.cols, np.linalg.solve(a.a, b.a))


def unfold(a: Mat, dims: Ints, mode: int) -> Mat:
    n = a.rows * a.cols
    width = dims[mode]
    return Mat(width, n // width, np.moveaxis(a.a.reshape(dims), mode, 0).reshape(width, -1).copy())


def fold(a: Mat, dims: Ints, mode: int) -> Mat:
    sh = [dims[mode]] + dims[:mode] + dims[mode + 1:]
    n = a.rows * a.cols
    return Mat(1, n, np.moveaxis(a.a.reshape(sh), 0, mode).reshape(1, n).copy())


def kr(a: Mat, b: Mat) -> Mat:
    n = a.rows * b.rows
    return Mat(n, a.cols, (a.a[:, None, :] * b.a[None, :, :]).reshape(n, a.cols))


def hadamard(a: Mat, b: Mat) -> None:
    a.a *= b.a


def column_scale(a: Mat, j: int, scale: float) -> None:
    a.a[:, j] *= scale


def i2f(n: int) -> float:
    return float(n)


# BEGIN SHARED WORKLOADS (the scalar language ports mirror the functions below)

def eye(n: int) -> Mat:
    a: Mat = zeros(n, n)
    for i in range(n):
        put(a, i, i, 1.0)
    return a


def entries(rows: int, cols: int, state: int, seed_panel: bool) -> Mat:
    a: Mat = zeros(rows, cols)
    for i in range(rows):
        for j in range(cols):
            state = (state * 48271) % 2147483647
            if seed_panel:
                put(a, i, j, i2f(state) / 1073741823.5 - 1.0)
            else:
                put(a, i, j, (i2f(state % 257) - 128.0) / 128.0)
    return a


def svd_small(a: Mat) -> Mats:
    w: Mat = transpose(a)
    n: int = a.cols
    v: Mat = eye(n)
    for sweep in range(60):
        changed: bool = False
        for p in range(n):
            pp: float = rowdot(w, p, w, p)
            for q in range(p + 1, n):
                qq: float = rowdot(w, q, w, q)
                pq: float = rowdot(w, p, w, q)
                if abs(pq) > 1.0e-15 * (sqrt(pp) * sqrt(qq)):
                    tau: float = (qq - pp) / (2.0 * pq)
                    t: float = 1.0 / (abs(tau) + hypot(1.0, tau))
                    if tau < 0.0:
                        t = -t
                    c: float = 1.0 / hypot(1.0, t)
                    s: float = c * t
                    rotate(w, p, q, c, s)
                    rotate(v, p, q, c, s)
                    pp = rowdot(w, p, w, p)
                    changed = True
        if not changed:
            break
    vals: Mat = zeros(1, n)
    perm: Ints = new_ints(n)
    for i in range(n):
        perm[i] = i
        put(vals, 0, i, sqrt(rowdot(w, i, w, i)))
    for i in range(n):
        top: int = i
        for j in range(i + 1, n):
            if get(vals, 0, perm[j]) > get(vals, 0, perm[top]):
                top = j
        pivot: int = perm[i]
        perm[i] = perm[top]
        perm[top] = pivot
    st: Mat = zeros(1, n)
    u: Mat = zeros(n, a.rows)
    vt: Mat = zeros(n, n)
    peak: float = get(vals, 0, perm[0])
    for i in range(n):
        pidx: int = perm[i]
        si: float = get(vals, 0, pidx)
        put(st, 0, i, si)
        for j in range(n):
            put(vt, i, j, get(v, pidx, j))
        if si > 1.0e-15 * peak:
            for k in range(a.rows):
                put(u, i, k, get(w, pidx, k) / si)
        else:
            # Complete the null-space columns by two MGS passes.
            for basis in range(a.rows):
                for k in range(a.rows):
                    put(u, i, k, 0.0)
                put(u, i, basis, 1.0)
                for repeat in range(2):
                    for j in range(i):
                        proj: float = rowdot(u, i, u, j)
                        for k in range(a.rows):
                            put(u, i, k, get(u, i, k) - proj * get(u, j, k))
                mag: float = sqrt(rowdot(u, i, u, i))
                if mag > 1.0e-7:
                    for k in range(a.rows):
                        put(u, i, k, get(u, i, k) / mag)
                    break
    out: Mats = new_mats(3)
    out[0] = transpose(u)
    out[1] = st
    out[2] = vt
    return out


def svd_tall(a: Mat) -> Mats:
    if a.rows <= 2 * a.cols:
        return svd_small(a)
    q: Mats = qr(a)
    out: Mats = svd_small(q[1])
    out[0] = gemm(q[0], out[0])
    return out


def svd(a: Mat) -> Mats:
    if a.rows >= a.cols:
        return svd_tall(a)
    out: Mats = svd_tall(transpose(a))
    u: Mat = transpose(out[2])
    out[2] = transpose(out[0])
    out[0] = u
    return out


def leading(a: Mat, rank: int) -> Mat:
    sv: Mats = svd(a)
    u: Mat = sv[0]
    y: Mat = zeros(a.rows, rank)
    for i in range(a.rows):
        for j in range(rank):
            put(y, i, j, get(u, i, j))
    return y


def mode_prod(x: Mat, dims: Ints, mode: int, a: Mat) -> Mat:
    y: Mat = gemm(a, unfold(x, dims, mode))
    dims[mode] = a.rows
    return fold(y, dims, mode)


def contract(x: Mat, dims0: Ints, factors: Mats, skip: int, reverse: bool) -> Mat:
    dims: Ints = new_ints(3)
    for i in range(3):
        dims[i] = dims0[i]
    for i in range(3):
        if i != skip:
            f: Mat = factors[i]
            if reverse:
                f = transpose(f)
            x = mode_prod(x, dims, i, f)
    return x


def tucker(x: Mat) -> Mat:
    dim: Ints = new_ints(3)
    sub: Ints = new_ints(3)
    for i in range(3):
        dim[i] = 48
        sub[i] = 12
    fac: Mats = new_mats(3)
    g: Mat = x
    for i in range(3):
        fac[i] = leading(unfold(g, dim, i), 12)
        g = mode_prod(g, dim, i, transpose(fac[i]))
    for i in range(3):
        dim[i] = 48
    accepted: Mats = new_mats(3)
    for i in range(3):
        accepted[i] = fac[i]
    core: Mat = g
    last: float = residual(x, contract(g, sub, fac, 3, False))
    for sweep in range(10):
        for i in range(3):
            p: Mat = contract(x, dim, fac, i, True)
            pd: Ints = new_ints(3)
            for j in range(3):
                pd[j] = 12
            pd[i] = 48
            fac[i] = leading(unfold(p, pd, i), 12)
        g = contract(x, dim, fac, 3, True)
        candidate: Mat = contract(g, sub, fac, 3, False)
        e: float = residual(x, candidate)
        if e > last:
            break
        for i in range(3):
            accepted[i] = fac[i]
        core = g
        if e == last:
            break
        last = e
    return contract(core, sub, accepted, 3, False)


def cp_predict(fac: Mats) -> Mat:
    prod: Mat = kr(fac[1], fac[2])
    return reshape(gemm(fac[0], transpose(prod)), 1, 64000)


def cp_update(x: Mat, fac: Mats, dim: Ints, mode: int) -> None:
    j: int = 0
    k: int = 1
    if mode == 0:
        j = 1
    if mode != 2:
        k = 2
    aj: Mat = fac[j]
    ak: Mat = fac[k]
    g: Mat = gemm(transpose(aj), aj)
    hadamard(g, gemm(transpose(ak), ak))
    for i in range(12):
        put(g, i, i, get(g, i, i) + 1.0e-8)
    p: Mat = gemm(unfold(x, dim, mode), kr(aj, ak))
    u: Mat = transpose(solve(g, transpose(p)))
    if mode != 0:
        ut: Mat = transpose(u)
        first: Mat = clone(fac[0])
        for i in range(12):
            weight: float = sqrt(rowdot(ut, i, ut, i))
            if weight != 0.0:
                column_scale(u, i, 1.0 / weight)
                column_scale(first, i, weight)
        fac[0] = first
    fac[mode] = u


def cp(x: Mat) -> Mat:
    fac: Mats = new_mats(3)
    dim: Ints = new_ints(3)
    for i in range(3):
        fac[i] = entries(40, 12, 1987 + 7919 * i, True)
        dim[i] = 40
    accepted: Mats = new_mats(3)
    for i in range(3):
        accepted[i] = fac[i]
    norm: float = sqrt(dot(x, x))
    last: float = residual(x, cp_predict(fac)) / norm
    for sweep in range(25):
        for i in range(3):
            cp_update(x, fac, dim, i)
        candidate: Mat = cp_predict(fac)
        e: float = residual(x, candidate) / norm
        if e > last:
            break
        for i in range(3):
            accepted[i] = fac[i]
        if e == last:
            break
        last = e
    return cp_predict(accepted)


def split(a: Mat, delta: float) -> Mats:
    sv: Mats = svd(a)
    s: Mat = sv[1]
    peak: float = get(s, 0, 0)
    k: int = s.cols
    used: float = 0.0
    if peak != 0.0:
        while k > 1:
            tail: float = get(s, 0, k - 1) / peak
            trial: float = used + tail * tail
            if sqrt(trial) > delta / peak:
                break
            used = trial
            k = k - 1
    else:
        k = 1
    left: Mat = zeros(a.rows, k)
    rest: Mat = zeros(k, a.cols)
    for i in range(a.rows):
        for j in range(k):
            put(left, i, j, get(sv[0], i, j))
    for i in range(k):
        for j in range(a.cols):
            put(rest, i, j, get(sv[2], i, j) * get(s, 0, i))
    out: Mats = new_mats(2)
    out[0] = left
    out[1] = rest
    return out


def tt_svd(x: Mat) -> Mats:
    cs: Mats = new_mats(6)
    data: Mat = x
    r: int = 1
    delta: float = sqrt(dot(x, x)) * (1.0e-8 / sqrt(5.0))
    for i in range(5):
        a: Mat = reshape(data, 6 * r, (data.rows * data.cols) // (6 * r))
        sv: Mats = split(a, delta)
        r = sv[0].cols
        cs[i] = reshape(sv[0], a.rows // 6, 6 * r)
        data = sv[1]
    cs[5] = reshape(data, r, 6)
    return cs


def tt_sum(a: Mats, b: Mats) -> Mats:
    out: Mats = new_mats(6)
    for i in range(6):
        left: int = a[i].rows + b[i].rows
        right: int = a[i].cols // 6 + b[i].cols // 6
        boff: int = a[i].rows
        coff: int = a[i].cols // 6
        if i == 0:
            left = 1
            boff = 0
        if i == 5:
            right = 1
            coff = 0
        z: Mat = zeros(left, 6 * right)
        for j in range(a[i].rows):
            for k in range(6):
                for q in range(a[i].cols // 6):
                    put(z, j, k * right + q, get(a[i], j, k * (a[i].cols // 6) + q))
        for j in range(b[i].rows):
            for k in range(6):
                for q in range(b[i].cols // 6):
                    put(z, boff + j, k * right + coff + q, get(b[i], j, k * (b[i].cols // 6) + q))
        out[i] = z
    return out


def tt_round(x: Mats) -> Mats:
    for j in reversed(range(5)):
        i: int = j + 1
        q: Mats = qr(transpose(x[i]))
        x[i] = transpose(q[0])
        prev: Mat = x[j]
        p: Mat = gemm(reshape(prev, prev.rows * 6, prev.cols // 6), transpose(q[1]))
        x[j] = reshape(p, prev.rows, 6 * p.cols)
    delta: float = sqrt(dot(x[0], x[0])) * (1.0e-8 / sqrt(5.0))
    for i in range(5):
        a: Mat = x[i]
        parts: Mats = split(reshape(a, a.rows * 6, a.cols // 6), delta)
        x[i] = reshape(parts[0], a.rows, 6 * parts[0].cols)
        x[i + 1] = gemm(parts[1], x[i + 1])
    return x


def tt_dot(a: Mats, b: Mats) -> float:
    e: Mat = eye(1)
    for i in range(6):
        p: Mat = gemm(e, b[i])
        left: Mat = transpose(reshape(a[i], a[i].rows * 6, a[i].cols // 6))
        e = gemm(left, reshape(p, p.rows * 6, p.cols // 6))
    return get(e, 0, 0)


def tt_pipe(x: Mat) -> Mat:
    a: Mats = tt_svd(x)
    b: Mats = new_mats(6)
    for i in range(6):
        b[i] = a[i]
    for i in range(2):
        b[i] = clone(a[i])
        scale: float = 0.5
        if i == 0:
            scale = 2.5
        for j in range(b[i].cols):
            column_scale(b[i], j, scale)
    q: Mats = tt_round(tt_sum(a, b))
    obs: Mat = zeros(1, 6)
    put(obs, 0, 0, tt_dot(a, q))
    for i in range(5):
        put(obs, 0, i + 1, i2f(q[i].cols // 6))
    return obs


def tt_fixture() -> Mat:
    rs: Ints = new_ints(7)
    for i in range(7):
        rs[i] = 3
    rs[0] = 1
    rs[6] = 1
    data: Mat = eye(1)
    prefix: int = 1
    for i in range(6):
        core: Mat = entries(rs[i], 6 * rs[i + 1], 6661 + i * 9743, False)
        data = gemm(reshape(data, prefix, rs[i]), core)
        prefix = prefix * 6
    return reshape(data, 1, 46656)


# END SHARED WORKLOADS


def main(name: str, reps: int, warm: int) -> None:
    if name == "tucker":
        work, x = tucker, entries(1, 48**3, 12345, False)
    elif name == "cp":
        work, x = cp, entries(1, 40**3, 12345, False)
    elif name == "tt":
        work, x = tt_pipe, tt_fixture()
    else:
        raise ValueError(name)
    for _ in range(warm):
        work(x)
    start = perf_counter_ns()
    for _ in range(reps):
        y = work(x)
    ms = (perf_counter_ns() - start) / (reps * 1e6)
    flat = y.a.ravel()
    values = [sqrt(dot(y, y))] + [flat[(i * (len(flat) - 1)) // 16] for i in range(17)]
    checksum = ":".join(str(int(v * 1e6 + (-0.5 if v < 0 else 0.5))) for v in values)
    print(f"WORKLOAD {name} MS {ms:.6f} CHECKSUM {checksum}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
