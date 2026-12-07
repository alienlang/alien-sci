"""NumPy reference arm: the same stencils, vectorized across contiguous cell batches."""
import sys
import time

import numpy as np

G = 1.4
GM = G - 1.0


def energy(q):
    d, u, v, p = q.T
    return p / GM + (0.5 * d) * (u * u + v * v)


def physical(q, e):
    d, u, v, p = q.T
    j = d * u
    return np.column_stack((j, j * u + p, j * v, u * (e + p)))


def correction(q, e, f, s, sm, d, es):
    dm = s * (d - q[:, 0])
    return np.column_stack((f[:, 0] + dm, f[:, 1] + s * (d * sm - f[:, 0]),
                            f[:, 2] + dm * q[:, 2], f[:, 3] + s * (es - e)))


def hllc(l, r):
    dl, ul, vl, pl = l.T
    dr, ur, vr, pr = r.T
    el, er = energy(l), energy(r)
    fl, fr = physical(l, el), physical(r, er)
    a, b = np.sqrt(dl), np.sqrt(dr)
    w, z = a / (a + b), b / (a + b)
    du, dv, u = ur - ul, vr - vl, w * ul + z * ur
    cl2, cr2 = G * (pl / dl), G * (pr / dr)
    cl, cr = np.sqrt(cl2), np.sqrt(cr2)
    c = np.sqrt((w * cl2 + z * cr2) + (0.5 * GM * (w * z)) * (du * du + dv * dv))
    sl = np.minimum(np.minimum(ul - cl, ur - cr), u - c)
    sr = np.maximum(np.maximum(ul + cl, ur + cr), u + c)
    a, b = dl * (sl - ul), dr * (sr - ur)
    sm = ((pr - pl) + (a * ul - b * ur)) / (a - b)
    ps = pl + a * (sm - ul)
    with np.errstate(divide='ignore', invalid='ignore'):
        ds, dt = a / (sl - sm), b / (sr - sm)
        le = ((sl - ul) * el + (ps * sm - pl * ul)) / (sl - sm)
        re = ((sr - ur) * er + (ps * sm - pr * ur)) / (sr - sm)
        keep = ((sm > sl) & (sm < sr) & (ds > 0) & (dt > 0)
                & (le > (0.5 * ds) * (sm * sm + vl * vl)) & (re > (0.5 * dt) * (sm * sm + vr * vr)))
        c0 = correction(l, el, fl, sl, sm, ds, le)
        c1 = correction(r, er, fr, sr, sm, dt, re)
    a, b = sr / (sr - sl), -sl / (sr - sl)
    dvq = np.column_stack((dr - dl, fr[:, 0] - fl[:, 0], dr * vr - dl * vl, er - el))
    h = (a[:, None] * fl + b[:, None] * fr) + (a * sl)[:, None] * dvq
    ans = np.where(keep[:, None], np.where((sm >= 0)[:, None], c0, c1), h)
    contact = (ul == ur) & (pl == pr)
    ans = np.where(((sl >= 0) | (contact & (ul >= 0)))[:, None], fl, ans)
    return np.where(((sr <= 0) | (contact & (ul < 0)))[:, None], fr, ans)


def good(q):
    return (q[:, 0] > 0) & (q[:, 3] > 0) & np.isfinite(q).all(axis=1)


def prim1(q):
    d, j, e = q.T
    u = j / d
    return np.column_stack((d, u, np.zeros_like(u), GM * (e - (0.5 * u) * j)))


def prim2(q):
    d, j, h, e = q.T
    u, v = j / d, h / d
    return np.column_stack((d, u, v, GM * (e - 0.5 * (u * j + v * h))))


def weno(a, b, c, d, e):
    s = np.maximum(np.maximum(np.abs(a), np.abs(b)), np.maximum(np.abs(c), np.maximum(np.abs(d), np.abs(e))))
    scale = np.where(s > 0, s, 1.0)
    a, b, c, d, e = a / scale, b / scale, c / scale, d / scale, e / scale
    ab, bc, cd, de = b - a, c - b, d - c, e - d
    p, q, r = bc - ab, cd - bc, de - cd
    x, y, z = 3 * bc - ab, bc + cd, de - 3 * cd
    b0 = 1e-6 + (1.0833333333333333 * (p * p) + 0.25 * (x * x))
    b1 = 1e-6 + (1.0833333333333333 * (q * q) + 0.25 * (y * y))
    b2 = 1e-6 + (1.0833333333333333 * (r * r) + 0.25 * (z * z))
    w0, w1, w2 = 0.1 / (b0 * b0), 0.6 / (b1 * b1), 0.3 / (b2 * b2)
    return s * (c + ((w0 * ((5 * bc - 2 * ab) / 6) + w1 * ((bc + 2 * cd) / 6))
                     + w2 * ((4 * cd - de) / 6)) / ((w0 + w1) + w2))


def trace1(q, i, direction):
    a, b, c, d, e = (q[np.clip(i + d * direction, 0, len(q) - 1)] for d in range(-2, 3))
    p = prim1(weno(a, b, c, d, e))
    return np.where(good(p)[:, None], p, prim1(c))


def stage1(base, q, faces, dt, w):
    f = hllc(trace1(q, faces - 1, 1), trace1(q, faces, -1))[:, [0, 1, 3]]
    e = q + dt * (f[:-1] - f[1:])
    res = e if w == 1.0 else base + w * (e - base)
    return res if good(prim1(res)).all() else None


def sod():
    n = 2048
    dx = 1.0 / n
    i = np.arange(n)
    q = np.column_stack((np.where(i < n // 2, 1.0, 0.125), np.zeros(n), np.where(i < n // 2, 1.0, 0.1) / GM))
    faces = np.arange(n + 1)
    for _ in range(300):
        d, u, _, p = prim1(q).T
        dt = dx * (0.45 / np.max(np.abs(u) + np.sqrt(G * (p / d))))
        for _ in range(17):
            a = stage1(q, q, faces, dt / dx, 1.0)
            if a is not None:
                b = stage1(q, a, faces, dt / dx, 0.25)
                if b is not None:
                    c = stage1(q, b, faces, dt / dx, 2.0 / 3.0)
                    if c is not None:
                        q = c
                        break
            dt *= 0.5
        else:
            raise ValueError('invalid Sod stage')
    return q


def extrap(l, c, r, s):
    a, b = c - l, r - c
    m = np.where((a > 0) & (b > 0), np.minimum(a, b), np.where((a < 0) & (b < 0), np.maximum(a, b), 0.0))
    v = np.where(m == a, b, a)
    v = np.where(m == 0, 1.0, v)
    return c + s * (m * (2.0 / (1.0 + m / v)))


def trace2(p, i, n, vertical, side):
    def idx(k):
        if vertical:
            return ((i // n + k) % n) * n + i % n
        return (i // n) * n + (i % n + k) % n
    c = p[idx(0)]
    q = extrap(p[idx(-1)], c, p[idx(1)], side)
    return np.where(good(q)[:, None], q, c)


def stage2(base, q, n, i, px, py, rx, ry, w):
    p = prim2(q)
    pv = np.ascontiguousarray(p[:, [0, 2, 1, 3]])
    x = hllc(trace2(p, px, n, False, 0.5), trace2(p, i, n, False, -0.5))
    y = hllc(trace2(pv, py, n, True, 0.5), trace2(pv, i, n, True, -0.5))[:, [0, 2, 1, 3]]
    e = q + (rx * (x - np.roll(x.reshape(n, n, 4), -1, axis=1).reshape(-1, 4))
             + ry * (y - np.roll(y, -n, axis=0)))
    res = e if w == 1.0 else base + w * (e - base)
    return res if good(prim2(res)).all() else None


def vortex():
    n = 96
    dx = 10.0 / n
    i = np.arange(n * n)
    x, y = dx * (i % n + 0.5) - 5, dx * (i // n + 0.5) - 5
    s = 0.477464829275686 * np.exp(0.5 * (1 - (x * x + y * y)))
    t = 1 - 0.14285714285714285 * (s * s)
    d, u, v, p = t ** 2.5, 1 - s * y, 0.5 + s * x, t ** 3.5
    j, h = d * u, d * v
    q = np.column_stack((d, j, h, p / GM + 0.5 * (u * j + v * h)))
    px, py = (i // n) * n + (i % n - 1) % n, (i - n) % (n * n)
    for _ in range(80):
        d, u, v, p = prim2(q).T
        c = np.sqrt(G * (p / d))
        dt = 0.45 / np.max((np.abs(u) + c) / dx + (np.abs(v) + c) / dx)
        for _ in range(17):
            r = dt / dx
            a = stage2(q, q, n, i, px, py, r, r, 1.0)
            if a is not None:
                b = stage2(q, a, n, i, px, py, r, r, 0.5)
                if b is not None:
                    q = b
                    break
            dt *= 0.5
        else:
            raise ValueError('invalid vortex stage')
    return q


def curve(p, data):
    d, _, p0, c = data
    shock = p > p0
    den = p + (GM / (G + 1)) * p0
    w = np.sqrt((2 / ((G + 1) * d)) / den)
    dj = p - p0
    x = (GM / (2 * G)) * np.log(p / p0)
    z = np.exp(x)
    dz = np.where(x > -0.5, np.expm1(x), z - 1)
    return np.where(shock, dj * w, (2 * c / GM) * dz), np.where(shock, w * (1 - 0.5 * (dj / den)), c * z / (G * p))


def batch():
    i = np.arange(40000)
    pl, pr = 0.08 + (23 * i % 991) * 0.011, 0.12 + (13 * i % 983) * 0.009
    dl, dr = 0.6 + (67 * i % 907) * 0.005, 0.9 + (73 * i % 911) * 0.004
    ul, ur = (37 * i % 1993 - 996) * 0.003, (91 * i % 2003 - 1001) * 0.003
    cl, cr = np.sqrt(G * (pl / dl)), np.sqrt(G * (pr / dr))
    l, r = (dl, ul, pl, cl), (dr, ur, pr, cr)
    du, z = ur - ul, 2 / GM
    gap = z * (cl + cr) - du
    vac = gap <= 0
    contact = (du == 0) & (pl == pr)
    a = GM / (2 * G)
    lo, hi = np.minimum(pl, pr), np.maximum(pl, pr)
    den = cl * (lo / pl) ** a + cr * (lo / pr) ** a
    p = lo * (((0.5 * GM) * np.where(vac, 1.0, gap)) / den) ** (1 / a)
    flo = (curve(lo, l)[0] + curve(lo, r)[0]) + du
    active = (~vac) & (~contact) & (flo != 0)
    higher = active & (flo < 0)
    lower = active & (flo > 0)
    while True:
        grow = higher & ((curve(hi, l)[0] + curve(hi, r)[0]) + du < 0)
        if not grow.any():
            break
        hi = np.where(grow, hi * 2, hi)
    p = np.where(higher, np.maximum(lo, np.minimum(p, hi)), p)
    p = np.where(lower, np.where(p > 0, np.minimum(p, lo), 0.5 * lo), p)
    p = np.where(flo == 0, lo, p)
    hi, lo = np.where(lower, lo, hi), np.where(lower, 0.0, lo)
    for _ in range(128):
        if not active.any():
            break
        fl, df = curve(p, l)
        fr, dr = curve(p, r)
        f = (fl + fr) + du
        active &= (f != 0) & (hi - lo > 1e-15 * p)
        lo, hi = np.where(active & (f < 0), p, lo), np.where(active & (f > 0), p, hi)
        v, mid = p - f / (df + dr), lo + 0.5 * (hi - lo)
        active &= (mid != lo) & (mid != hi)
        p = np.where(active, np.where((v > lo) & (v < hi), v, mid), p)
    u = 0.5 * ((ul + ur) + (curve(p, r)[0] - curve(p, l)[0]))
    return np.column_stack((np.where(vac, 0.0, np.where(contact, pl, p)),
                            np.where(vac, 0.5 * ((ul + z * cl) + (ur - z * cr)), np.where(contact, ul, u))))


def main():
    run = {'sod': sod, 'vortex': vortex, 'exact': batch}[sys.argv[1]]
    t = time.perf_counter_ns()
    q = run()
    ms = (time.perf_counter_ns() - t) / 1e6
    assert np.isfinite(q).all()
    w = 1 + (13 * np.arange(len(q))) % 97
    x = np.sum(q * w[:, None], axis=0) * 10000 / len(q)
    check = ':'.join(str(int(v + (0.5 if v >= 0 else -0.5))) for v in x)
    print(f'{ms:.6f} {check}')


if __name__ == '__main__':
    main()
