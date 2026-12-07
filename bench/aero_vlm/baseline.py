"""NumPy arm: identical collocation, pivoted LU, wake, and scalar root algorithms in packed batches."""

import math
import sys
import time

import numpy as np

INV4PI = 0.07957747154594767
INV2PI = 0.15915494309189535


def weights(n):
    return 1 + 13 * np.arange(n) % 97


def dense(a, n, nr):
    """Partial pivoting with first-maximum tie breaking; update the two blocks together."""
    for k in range(n):
        p = k + np.argmax(np.abs(a[k:, k]))
        if not np.isfinite(a[p, k]) or a[p, k] == 0:
            raise ArithmeticError("singular pivot")
        if p != k:
            a[[k, p], k:] = a[[p, k], k:]
        a[k + 1 :, k + 1 :] -= (a[k + 1 :, k : k + 1] / a[k, k]) * a[k, k + 1 :]
    x = np.empty((n, nr), dtype=np.float64)
    for k in range(n - 1, -1, -1):
        x[k] = (a[k, n:] - np.sum(a[k, k + 1 : n, None] * x[k + 1 :], axis=0)) / a[k, k]
    return x


def foil_geometry(n):
    """Closed-trailing-edge NACA 2412, stored counterclockwise."""
    i = np.arange(n)
    x = 0.5 * (1.0 + np.cos(2 * np.pi * (np.minimum(i, n - i) / n)))
    cam = 0.02 / np.where(x < 0.4, 0.4, 0.6) ** 2
    dx = x - 0.4
    yc = 0.02 - cam * dx**2
    slope = -2.0 * cam * dx
    t = np.where(i <= n // 2, 5.0, -5.0) * 0.12 * (
        0.2969 * np.sqrt(x) + x * (-0.126 + x * (-0.3516 + x * (0.2843 - 0.1036 * x)))
    )
    yn = t / np.sqrt(1.0 + slope**2)
    xy = np.column_stack((x - slope * yn, yc + yn))
    xy[0] = (1.0, 0.0)
    dxy = np.roll(xy, -1, axis=0) - xy
    length = np.sqrt(np.sum(dxy**2, axis=1))
    return xy, xy + 0.5 * dxy, dxy / length[:, None], length


def influence(xy, ctr, tang, length, direction):
    """Linear endpoint basis from the zeroth and first moments of a unit source."""
    dx = ctr[:, None, 0] - xy[None, :, 0]
    dy = ctr[:, None, 1] - xy[None, :, 1]
    tx, ty = tang.T
    h = dy * tx - dx * ty
    s = dx * tx + dy * ty
    e = s - length
    u = INV4PI * np.log((s**2 + h**2) / (e**2 + h**2))
    w = INV2PI * np.arctan2(h * length, s * e + h**2)
    u1 = (s / length) * u + (h / length) * w - INV2PI
    w1 = (s / length) * w - (h / length) * u
    for a, v in [(u, 0.0), (w, -0.5), (u1, -INV2PI), (w1, -0.25)]:
        np.fill_diagonal(a, v)
    t0 = direction[:, None, 0] * tx + direction[:, None, 1] * ty
    z = direction[:, None, 1] * tx - direction[:, None, 0] * ty
    end = z * u1 - t0 * w1
    return z * u - t0 * w - end, end


def panel():
    """Repeat complete matrix assembly, factorization and Cp integration at 20 incidences."""
    n = 200
    xy, ctr, tang, length = foil_geometry(n)
    normal = np.column_stack((tang[:, 1], -tang[:, 0]))
    out = np.zeros(3)
    ws = weights(n)
    for k, weight in enumerate(weights(20)):
        alpha = -0.12 + 0.012 * k
        ca, sa = math.cos(alpha), math.sin(alpha)
        start, end = influence(xy, ctr, tang, length, normal)
        a = np.zeros((n + 1, n + 2))
        a[:n, :n] = start
        a[:n, 1 : n + 1] += end
        a[:n, n + 1] = -(ca * normal[:, 0] + sa * normal[:, 1])
        a[n, [0, n]] = 1.0
        z = dense(a, n + 1, 1)[:, 0]
        start, end = influence(xy, ctr, tang, length, tang)
        u = ca * tang[:, 0] + sa * tang[:, 1] + np.sum(start * z[:-1] + end * z[1:], axis=1)
        cp = 1.0 - u**2
        fx, fy = (-cp * length * normal.T)
        cl = np.sum(fy * ca - fx * sa)
        cm = np.sum(ctr[:, 1] * fx - (ctr[:, 0] - 0.25) * fy)
        circ = np.sum(0.5 * length * (z[:-1] + z[1:]))
        out += (weight * (cl - 4.0 * circ + 5.0 * cm) / 20.0, np.sum(ws * cp) / 4000.0, np.sum(ws * u) / 4000.0)
    return out


def vlm():
    """Fully assemble the regularized horseshoes in broadcast form, then integrate all far-wake filaments."""
    ns, nc = 32, 8
    n = ns * nc
    station = np.sin((0.5 * np.pi) * ((2 * np.arange(ns + 1) - ns) / ns))
    station[0], station[-1] = -1.0, 1.0
    lo, hi = np.repeat(station[:-1], nc), np.repeat(station[1:], nc)
    mid = np.repeat(np.sin((0.5 * np.pi) * ((2 * np.arange(ns) + 1 - ns) / ns)), nc)
    tau = (mid - lo) / (hi - lo)
    j = np.arange(n) % nc
    sweep, dih = math.tan(0.18), math.tan(0.1)
    ca, sa, core = math.cos(0.07), math.sin(0.07), (1e-7)**2

    def point(y, frac):
        ab = np.abs(y)
        ang = -0.05 * ab
        off = frac * (1.0 - 0.5 * ab)
        return np.column_stack((4.0 * ab * sweep + off * np.cos(ang), 4.0 * y, 4.0 * ab * dih - off * np.sin(ang)))

    a, b = point(lo, (j + 0.25) / nc), point(hi, (j + 0.25) / nc)
    c = point(mid, (j + 0.75) / nc)
    tangent = np.column_stack((np.cos(-0.05 * abs(mid)), np.zeros(n), -np.sin(-0.05 * abs(mid))))
    norm = np.cross(tangent, point(hi, (j + 0.75) / nc) - point(lo, (j + 0.75) / nc))
    norm /= np.sqrt(np.sum(norm**2, axis=1))[:, None]
    span = b - a
    u, v = c[:, None, :] - a, c[:, None, :] - b
    x = np.cross(u, v)
    l1 = np.sqrt(np.maximum(np.sum(u**2, axis=2), core))
    l2 = np.sqrt(np.maximum(np.sum(v**2, axis=2), core))
    bound = (np.sum(span * u, axis=2) / l1 - np.sum(span * v, axis=2) / l2) / (np.sum(x**2, axis=2) + core * np.sum(span**2, axis=1))

    def leg(r, length):
        fac = (1.0 + r[:, :, 0] / length) / (core + np.sum(r[:, :, 1:]**2, axis=2))
        return fac * (norm[:, None, 2] * r[:, :, 1] - norm[:, None, 1] * r[:, :, 2])

    aug = np.empty((n, n + 2))
    aug[:, :n] = INV4PI * (np.sum(x * norm[:, None, :], axis=2) * bound + leg(v, l2) - leg(u, l1))
    aug[:, n] = -(ca * norm[:, 0] + sa * norm[:, 2])
    aug[:, n + 1] = sa * norm[:, 0] - ca * norm[:, 2]
    gamma, da = dense(aug, n, 2).T
    ctr = 0.5 * (a + b)
    dx, dy, dz = span.T
    xx, y, z = ctr.T
    m0, m1 = -dy * (z * sa + (xx - 0.25) * ca), dy * ((xx - 0.25) * sa - z * ca)
    cl, cm = np.sum(gamma * dy) * (2.0 / 6.0), np.sum(gamma * m0)
    roll = np.sum(gamma * (y * (ca * dy) - z * (sa * dx - ca * dz)))
    cla, cma = np.sum(da * dy) * (2.0 / 6.0), np.sum(gamma * m1 + da * m0)
    trefftz = a[:, 1:] + tau[:, None] * span[:, 1:]
    u, v = trefftz[:, None, :] - a[:, 1:], trefftz[:, None, :] - b[:, 1:]
    ul = gamma / (np.sum(u**2, axis=2) + core)
    vl = gamma / (np.sum(v**2, axis=2) + core)
    wy = INV2PI * np.sum(ul * u[:, :, 1] - vl * v[:, :, 1], axis=1)
    wz = INV2PI * np.sum(vl * v[:, :, 0] - ul * u[:, :, 0], axis=1)
    cd = np.sum(gamma * (wy * dz - wz * dy)) / 6.0
    den = np.pi * ((64.0 / 6.0) * cd)
    efficiency = cl**2 / den if den > 0.0 else 0.0
    scale = (2.0 / 6.0) / (7.0 / 9.0)
    lift = 2 * np.sum(gamma.reshape(ns, nc), axis=1) / (1.0 - 0.5 * abs(mid[::nc]))
    wash = np.mean(wz.reshape(ns, nc), axis=1)
    return (
        cl + 3 * cd + 5 * cm * scale + 0.2 * cla + 0.4 * cma * scale + efficiency + roll * ((2.0 / 6.0) / 8.0),
        np.mean(weights(n) * gamma),
        np.mean(weights(ns) * (lift + 3.0 * wash)),
    )


def gas():
    """Batched bisection and safeguarded Newton with per-state convergence masks."""
    i = np.arange(50000)
    mach = 1.5 + (37 * i % 4096) / 128.0
    theta = 0.04 + (11 * i % 91) * 0.0005
    weak = i % 2 == 0
    k = 1.0 / mach**2
    gm = 1.4 - 1.0
    c = gm + 2.0 * k
    d = c + 2.0
    a = 1.0 - k
    b = a * (d / c) + 3.0 * k
    peak = np.sqrt(2.0 * a / (b + np.sqrt(b**2 + 4.0 * k * d / c * a)))

    def theta_tan(z):
        return 2.0 * z / (c + d * z**2) * (1.0 - k * (1.0 + z**2))

    def theta_beta(beta):
        sn, cs = np.sin(beta), np.cos(beta)
        s2 = sn**2
        return (2.0 * (sn * cs) / (c * s2 + d * cs**2)) * (1.0 - k / s2)

    peak_beta = np.arctan2(1.0, peak)
    edge = np.arctan2(1.0, np.sqrt((mach - 1.0) * (mach + 1.0)))
    target = np.sin(theta) / np.cos(theta)
    lo = np.where(weak, edge, peak_beta)
    hi = np.where(weak, np.minimum(2.0 * lo, peak_beta), 0.5 * np.pi)
    for _ in range(512):
        move = weak & (hi < peak_beta) & (theta_beta(hi) < target)
        if not np.any(move):
            break
        lo = np.where(move, hi, lo)
        hi = np.where(move, np.minimum(2.0 * lo, peak_beta), hi)
    beta = 0.5 * (lo + hi)
    active = np.ones(beta.shape, dtype=bool)
    for _ in range(65):
        beta = np.where(active, 0.5 * (lo + hi), beta)
        turn = theta_beta(beta)
        active &= (beta != lo) & (beta != hi) & (turn != target)
        if not active.any():
            break
        up = (turn < target) == weak
        hi, lo = np.where(active & ~up, beta, hi), np.where(active & up, beta, lo)
    mn = mach * np.sin(beta)
    dm = (mn - 1.0) * (mn + 1.0)
    r = gm / (1.4 + 1.0)
    dp = (1.0 + r) * dm
    p = 1.0 + dp
    den = 1.0 + r * dm
    rho = mn**2 / den
    ent = np.log1p((r * (dm / (1.0 + dm))) * (2.0 + dp)) / gm - np.log1p(((2.0 / (1.4 + 1.0)) * dm) / den)
    down = np.sqrt(den / p) / np.sin(beta - theta)

    def pm(m):
        y = np.sqrt((m - 1.0) * (m + 1.0))
        a = math.sqrt(r)
        b = (2.0 / (1.4 + 1.0)) / (1.0 + a)
        return (b / a) * np.arctan(a * y) - np.arctan(b / (1.0 / y + a * y))

    nu = pm(mach)
    lo, hi = np.ones_like(nu), np.full_like(nu, 2.0)
    for _ in range(9):
        up = nu > pm(hi)
        if not up.any():
            break
        hi = np.where(up, 2.0 * hi, hi)
    lo = 0.5 * hi
    x, active = 0.5 * (lo + hi), np.ones(nu.shape, dtype=bool)
    for _ in range(81):
        err = pm(x) - nu
        lo, hi = np.where(err < 0.0, x, lo), np.where(err < 0.0, hi, x)
        mid = 0.5 * (lo + hi)
        adjacent = active & ((lo == mid) | (hi == mid)) & (err != 0.0)
        other = np.where(err < 0.0, hi, lo)
        x = np.where(adjacent & (abs(pm(other) - nu) < abs(err)), other, x)
        active &= (err != 0.0) & (lo != mid) & (hi != mid)
        if not active.any():
            break
        slope = (np.sqrt((x - 1.0) * (x + 1.0)) / x) / (1.0 + 0.5 * gm * x**2)
        nxt = x - err / slope
        x = np.where(active, np.where((lo < nxt) & (nxt < hi), nxt, mid), x)
    w = weights(50000)
    return (np.mean(w * (beta + np.arctan(theta_tan(peak)) + down)), np.mean(w * (0.01 * p + rho + p / rho + ent + np.exp(-ent))), np.mean(w * x))


def main():
    run = {"vlm": vlm, "panel": panel, "gas": gas}[sys.argv[1]]
    t0 = time.perf_counter_ns()
    out = run()
    ms = (time.perf_counter_ns() - t0) * 1e-6
    if not all(map(math.isfinite, out)):
        raise ArithmeticError("nonfinite workload result")
    q = [str(int(math.copysign(math.floor(abs(x) * 1e7 + 0.5), x))) for x in out]
    print(f"{ms:.9f} {':'.join(q)}")


if __name__ == "__main__":
    main()
