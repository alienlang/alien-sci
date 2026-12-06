"""Scalar reference; NumPy generates the interpolation fixture outside the timer."""
from math import floor, isfinite, sqrt
from time import perf_counter_ns

import numpy as np

Read = list[float]
Write = list[float]
N = 4096
EVALS = 16384
MASK = 4294967295
SEED = 2166136261
BEZIER = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
DU = [0, 1, 0, 2, 1, 0]
DV = [0, 0, 1, 0, 1, 2]


def alloc(n: int) -> Write:
    return [0.0] * n


def term(x: float, a: float, d: float) -> float:
    return 0.0 if d == 0.0 or a == 0.0 else (x / d) * a


def basis(k: Read, n: int, u: float, order: int, out: Write) -> int:
    lo: int = 3
    hi: int = n
    while hi - lo > 1:
        mid: int = (lo + hi) // 2
        if k[mid] < u if u == k[n] else k[mid] <= u:
            lo = mid
        else:
            hi = mid
    first: int = lo - 3
    for i in range(4 * (order + 1)):
        out[i] = 0.0
    out[3] = 1.0
    for d in range(1, 4):
        for j in range(min(d, order), -1, -1):
            src: int = 4 * (0 if j == 0 else j - 1)
            for t in range(3 - d, 4):
                i: int = first + t
                left: float = 0.0 if t == 3 - d else out[src + t]
                right: float = 0.0 if t == 3 else out[src + t + 1]
                x: float = k[i]
                y: float = k[i + 1]
                a: float = k[i + d]
                z: float = k[i + d + 1]
                val: float = (term(u - x, left, a - x) + term(z - u, right, z - y) if j == 0
                              else term(float(d), left, a - x) - term(float(d), right, z - y))
                out[4 * j + t] = val
    return first


def contract(b: Read, h: Read, row: int, lane: int, step: int) -> float:
    if row != 0:
        x: float = h[lane]
        if (x == h[lane + step] and x == h[lane + 2 * step] and x == h[lane + 3 * step]):
            return 0.0
    total: float = 0.0
    for i in range(4):
        a: float = b[4 * row + i]
        if a != 0.0:
            total += a * h[lane + i * step]
    return total


def surface(h: Read, u: float, v: float, order: int, d: Write) -> None:
    bu: Write = alloc(12)
    bv: Write = alloc(12)
    mid: Write = alloc(48)
    jet: Write = alloc(24)
    basis(BEZIER, 4, u, order, bu)
    basis(BEZIER, 4, v, order, bv)
    for b in range(order + 1):
        for j in range(16):
            mid[16 * b + j] = contract(bv, h, b, 16 * (j // 4) + j % 4, 4)
    blocks: int = 1 if order == 0 else 6
    for i in range(blocks):
        for c in range(4):
            jet[4 * i + c] = contract(bu, mid, DU[i], 16 * DV[i] + c, 4)
    for i in range(blocks):
        for c in range(3):
            a: float = jet[4 * i + c]
            if i > 0:
                a -= jet[4 * i + 3] * d[c]
            if i == 3:
                a -= (2.0 * jet[7]) * d[3 + c]
            if i == 4:
                a -= jet[7] * d[6 + c]
                a -= jet[11] * d[3 + c]
            if i == 5:
                a -= (2.0 * jet[11]) * d[6 + c]
            d[3 * i + c] = a / jet[3]


def dot(x: float, y: float, z: float, v: Read, i: int) -> float:
    return (x * v[i] + y * v[i + 1]) + z * v[i + 2]


def jetdot(d: Read, i: int, j: int) -> float:
    return dot(d[i], d[i + 1], d[i + 2], d, j)


def norm(x: float, y: float, z: float) -> float:
    return sqrt((x * x + y * y) + z * z)


def distance(p: Read, a: int, q: Read, b: int) -> float:
    return norm(p[a] - q[b], p[a + 1] - q[b + 1], p[a + 2] - q[b + 2])


def forms(d: Read, o: Write) -> None:
    lu: float = norm(d[3], d[4], d[5])
    lv: float = norm(d[6], d[7], d[8])
    x: float = d[3] / lu
    y: float = d[4] / lu
    z: float = d[5] / lu
    a: float = d[6] / lv
    b: float = d[7] / lv
    c: float = d[8] / lv
    nx: float = y * c - z * b
    ny: float = z * a - x * c
    nz: float = x * b - y * a
    n: float = norm(nx, ny, nz)
    nx /= n
    ny /= n
    nz /= n
    o[0] = nx
    o[1] = ny
    o[2] = nz
    o[3] = jetdot(d, 3, 3)
    o[4] = jetdot(d, 3, 6)
    o[5] = jetdot(d, 6, 6)
    o[6] = 0.0 - dot(nx, ny, nz, d, 9)
    o[7] = 0.0 - dot(nx, ny, nz, d, 12)
    o[8] = 0.0 - dot(nx, ny, nz, d, 15)
    aa: float = (o[6] / lu) / lu
    bb: float = (o[7] / lu) / lv
    cc: float = (o[8] / lv) / lv
    co: float = (o[4] / lu) / lv
    den: float = n * n
    o[9] = (aa * cc - bb * bb) / den
    o[10] = (0.5 * ((aa + cc) - 2.0 * (bb * co))) / den


def clamp(x: float) -> float:
    return 0.0 if x < 0.0 else (1.0 if x > 1.0 else x)


def locked(x: float, g: float) -> bool:
    return (x == 0.0 and g > 0.0) or (x == 1.0 and g < 0.0)


def project_local(h: Read, q: Read, i: int, start_distance: float, out: Write) -> None:
    u: float = float(i // 5) / 4.0
    v: float = float(i % 5) / 4.0
    best: float = start_distance
    p: Write = alloc(3)
    d: Write = alloc(18)
    for _it in range(32):
        surface(h, u, v, 2, d)
        x: float = d[0] - q[0]
        y: float = d[1] - q[1]
        z: float = d[2] - q[2]
        gu: float = dot(x, y, z, d, 3)
        gv: float = dot(x, y, z, d, 6)
        e: float = jetdot(d, 3, 3)
        f: float = jetdot(d, 3, 6)
        g: float = jetdot(d, 6, 6)
        h0: float = e + dot(x, y, z, d, 9)
        h1: float = f + dot(x, y, z, d, 12)
        h2: float = g + dot(x, y, z, d, 15)
        lu: bool = locked(u, gu)
        lv: bool = locked(v, gv)
        good: bool = h0 > 0.0 and h2 > 0.0 and h0 * h2 - h1 * h1 > 0.0
        damp: float = 1e-8 * (e + g)
        aa: float = h0 if good else e + damp
        bb: float = h1 if good else f
        cc: float = h2 if good else g + damp
        det: float = aa * cc - bb * bb
        du: float = 0.0 if lu else (gu / aa if lv else (cc * gu - bb * gv) / det)
        dv: float = 0.0 if lv else (gv / cc if lu else (aa * gv - bb * gu) / det)
        eps: float = 8.881784197001252e-16
        resolved: bool = du >= -eps and du <= eps and dv >= -eps and dv <= eps
        if not isfinite(du) or not isfinite(dv) or resolved:
            break
        moved: bool = False
        for _j in range(16):
            nu: float = clamp(u - du)
            nv: float = clamp(v - dv)
            if nu == u and nv == v:
                break
            surface(h, nu, nv, 0, p)
            err: float = distance(p, 0, q, 0)
            if isfinite(err) and err - best <= eps * best:
                best = err
                u = nu
                v = nv
                moved = True
                break
            du *= 0.5
            dv *= 0.5
        if not moved:
            break
    out[0] = u
    out[1] = v
    surface(h, u, v, 0, p)
    for i in range(3):
        out[2 + i] = p[i]
    out[5] = best


def in_region(i: int, group: int) -> bool:
    u: int = i // 5
    v: int = i % 5
    if group == 1:
        return u > 0 and u < 4 and v > 0 and v < 4
    if group == 2:
        return u == 0
    if group == 3:
        return u == 4
    if group == 4:
        return v == 0
    return v == 4


def refine(h: Read, q: Read, i: int, d: float, out: Write, scratch: Write) -> None:
    project_local(h, q, i, d, scratch)
    if scratch[5] < out[5]:
        for j in range(6):
            out[j] = scratch[j]


def project(h: Read, q: Read, out: Write) -> None:
    distances: Write = alloc(25)
    seen: Write = alloc(25)
    p: Write = alloc(3)
    scratch: Write = alloc(6)
    scale: float = 1.0e100
    for i in range(25):
        u: float = float(i // 5) / 4.0
        v: float = float(i % 5) / 4.0
        surface(h, u, v, 0, p)
        d: float = distance(p, 0, q, 0)
        distances[i] = d
        if d < scale:
            scale = d
    out[5] = 1.0e100
    for group in range(1, 6):
        chosen: int = -1
        lowest: float = 1.0e100
        for i in range(25):
            if in_region(i, group) and distances[i] < lowest:
                lowest = distances[i]
                chosen = i
        if chosen >= 0 and seen[chosen] == 0.0:
            seen[chosen] = 1.0
            refine(h, q, chosen, lowest, out, scratch)
    for i in range(25):
        if seen[i] == 0.0 and distances[i] - scale <= 8.881784197001252e-16 * scale:
            refine(h, q, i, distances[i], out, scratch)


def slot(row: int, col: int) -> int:
    return 7 * row + (col - row + 3)


def interpolate(points: Read, knots: Write, out: Write) -> None:
    sites: Write = alloc(N)
    a: Write = alloc(7 * N)
    rhs: Write = alloc(3 * N)
    v: Write = alloc(4)
    for i in range(1, N):
        sites[i] = sites[i - 1] + distance(points, 3 * i, points, 3 * (i - 1))
    total: float = sites[N - 1]
    for i in range(1, N):
        sites[i] /= total
    for i in range(N + 4):
        knots[i] = 0.0 if i < 4 else (1.0 if i >= N else ((sites[i - 3] + sites[i - 2]) + sites[i - 1]) / 3.0)
    for i in range(N):
        first: int = basis(knots, N, sites[i], 0, v)
        assert i - 3 <= first and first <= i
        for j in range(4):
            a[slot(i, first + j)] = v[j]
        for c in range(3):
            rhs[3 * i + c] = points[3 * i + c]
    for k in range(N):
        pivot: float = a[slot(k, k)]
        assert isfinite(pivot) and pivot != 0.0
        for i in range(k + 1, min(N, k + 4)):
            m: float = a[slot(i, k)] / pivot
            for j in range(k + 1, min(N, k + 4)):
                a[slot(i, j)] -= m * a[slot(k, j)]
            for c in range(3):
                rhs[3 * i + c] -= m * rhs[3 * k + c]
    for k in range(N - 1, -1, -1):
        for c in range(3):
            rhs[3 * k + c] /= a[slot(k, k)]
        for i in range(k - 1, max(-1, k - 4), -1):
            for c in range(3):
                rhs[3 * i + c] -= a[slot(i, k)] * rhs[3 * k + c]
        for c in range(3):
            out[4 * k + c] = rhs[3 * k + c]
        out[4 * k + 3] = 1.0


def quant(h: int, x: float) -> int:
    assert isfinite(x) and x > -1000.0 and x < 1000.0
    return (65599 * h + floor(0.5 + 100000.0 * x)) & MASK


def digest(h: int, v: Read, lo: int, hi: int) -> int:
    total: int = h
    for i in range(lo, hi):
        total = quant(total, v[i])
    return total


def eval_grid(patch: Read) -> int:
    total: int = SEED
    p: Write = alloc(3)
    d: Write = alloc(18)
    f: Write = alloc(11)
    for i in range(128):
        for j in range(128):
            u: float = float(i) / 127.0
            v: float = float(j) / 127.0
            surface(patch, u, v, 0, p)
            surface(patch, u, v, 2, d)
            forms(d, f)
            total = digest(digest(digest(total, p, 0, 3), f, 0, 3), f, 9, 11)
    return total


def interpolate_grid(points: Read) -> int:
    total: int = SEED
    knots: Write = alloc(N + 4)
    h: Write = alloc(4 * N)
    b: Write = alloc(4)
    d: Write = alloc(3)
    interpolate(points, knots, h)
    for i in range(EVALS):
        j: int = 4 * basis(knots, N, float(i) / 16383.0, 0, b)
        w: float = contract(b, h, 0, j + 3, 4)
        for c in range(3):
            d[c] = contract(b, h, 0, j + c, 4) / w
        total = digest(total, d, 0, 3)
    return total


def project_grid(h: Read) -> int:
    total: int = SEED
    q: Write = alloc(3)
    d: Write = alloc(6)
    for i in range(1000):
        q[0] = 0.15 + 0.7 * (float(i % 997) / 997.0)
        q[1] = 0.15 + 0.7 * (float((i * 67) % 991) / 991.0)
        q[2] = 0.55
        project(h, q, d)
        total = digest(total, d, 0, 6)
    return total


def control_net() -> Write:
    patch: Write = alloc(64)
    for i in range(16):
        x: float = float(i // 4) / 3.0
        y: float = float(i % 4) / 3.0
        z: float = 0.2 * (x * x + y * y)
        w: float = 1.0 + 0.05 * float(i % 5)
        patch[4 * i] = w * x
        patch[4 * i + 1] = w * y
        patch[4 * i + 2] = w * z
        patch[4 * i + 3] = w
    return patch


def main() -> None:
    patch = control_net()
    x = np.arange(N, dtype=np.float64) / 4095.0
    y = x * x
    points = np.column_stack((x, y, x * y)).ravel().tolist()
    t0 = perf_counter_ns()
    a = eval_grid(patch)
    t1 = perf_counter_ns()
    b = interpolate_grid(points)
    t2 = perf_counter_ns()
    c = project_grid(patch)
    t3 = perf_counter_ns()
    print(t1 - t0, t2 - t1, t3 - t2, a, b, c)


if __name__ == "__main__":
    main()
