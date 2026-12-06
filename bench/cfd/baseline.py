"""NumPy reference using vectorized D2Q9 planes and color-indexed MAC stencils."""
import sys
from time import perf_counter

import numpy as np

CX = (0, 1, 0, -1, 0, 1, -1, -1, 1)
CY = (0, 0, 1, 0, -1, 1, 1, -1, -1)
OPP = (0, 3, 4, 1, 2, 7, 8, 5, 6)


def eq(q, d, b, p):
    weight = 4 / 9 if q == 0 else 1 / 9 if q < 5 else 1 / 36
    return (weight * d) * (b + p * (3 + 4.5 * p))


def moments(f, fluid):
    a, e, b, w, c, ne, nw, sw, se = f
    d = (a + ((e + b) + (w + c))) + ((ne + nw) + (sw + se))
    denom = np.where(fluid, d, 1.0)
    return d, ((e + (ne + se)) - (w + (nw + sw))) / denom, ((b + (ne + nw)) - (c + (sw + se))) / denom


def cylinder():
    w, h = 192, 96
    y, x = np.indices((h, w))
    solid = (x + 0.5 - 48)**2 + (y + 0.5 - 48)**2 <= 144
    fluid = ~solid
    f = np.array([np.where(fluid, eq(q, 1, 1 - 1.5 * 0.04**2, 0.04 * CX[q]), 0.) for q in range(9)])
    p = np.zeros_like(f)
    links = []
    for dx, dy in zip(CX, CY):
        sy, sx = y - dy, (x - dx) % w
        near = np.clip(sy, 0, h - 1)
        links.append((near, sx, (sy != near) | solid[near, sx]))
    for _ in range(300):
        d, u, v = moments(f, fluid)
        b = 1 - 1.5 * (u * u + v * v)
        for q in range(9):
            e = eq(q, d, b, u * CX[q] + v * CY[q])
            p[q] = e + (1 - 1 / 0.62) * (f[q] - e)
        for q, (sy, sx, bounce) in enumerate(links):
            f[q] = np.where(fluid, np.where(bounce, p[OPP[q]], p[q, sy, sx]), 0.)
        z = f[:, :, 0]
        cross = 0.5 * (z[2] - z[4])
        j = (((z[0] + (z[2] + z[4])) + 2 * (z[3] + (z[6] + z[7]))) / (1 - 0.04)) * 0.04
        z[1], z[5], z[8] = z[3] + (2 / 3) * j, z[7] + ((1 / 6) * j - cross), z[6] + ((1 / 6) * j + cross)
        z = f[:, :, -1]
        cross = 0.5 * (z[2] - z[4])
        j = ((z[0] + (z[2] + z[4])) + 2 * (z[1] + (z[5] + z[8]))) - 1
        z[3], z[6], z[7] = z[1] - (2 / 3) * j, z[8] - ((1 / 6) * j + cross), z[5] + (cross - (1 / 6) * j)
    d, u, v = moments(f, fluid)
    return np.sum((0.5 * d) * (u * u + v * v)), (f,), 0.0


N = 64
W = N + 2
S = W * W


def halo(a, periodic, u):
    a = a.reshape(W, W)
    if periodic:
        a[1:-1, 0], a[1:-1, -1] = a[1:-1, -2], a[1:-1, 1]
        a[0], a[-1] = a[-2], a[1]
    elif u:
        a[1:-1, [0, -2, -1]] = 0
        a[0], a[-1] = -a[1], 2 - a[-2]
    else:
        a[1:-1, 0], a[1:-1, -1] = -a[1:-1, 1], -a[1:-1, -2]
        a[0], a[-2], a[-1] = 0, 0, -a[-3]


def predict(a, i, x, y, diff, adv):
    mid, left, right, below, above = a[i], a[i - 1], a[i + 1], a[i - W], a[i + W]
    lap = ((left + right) + (below + above)) - 4 * mid
    return mid + (diff * lap - adv * (x * (0.5 * (right - left)) + y * (0.5 * (above - below))))


def mac(periodic):
    h, dt, nu = (1, 1, 0.07) if periodic else (1 / N, 0.002, 0.01)
    adv, diff = dt / h, (nu / h) * (dt / h)
    omega, k = 2 / (1 + np.pi / N), 2 * np.pi / N
    u, v, p, a, b = np.zeros((5, S))
    y, x = np.indices((N, N)).reshape(2, -1) + 1
    cell = y * W + x
    normal = np.full(len(x), True)
    iu, iv = (normal, normal) if periodic else (x < N, y < N)
    i, j = cell[iu], cell[iv]
    grad_x = cell + np.where(x == N, 1 - N, 1)
    grad_y = cell + np.where(y == N, (1 - N) * W, W)
    if periodic:
        u[cell] = 0.01 * (np.sin(k * x) * np.cos(k * (y - 0.5)))
        v[cell] = -0.01 * (np.cos(k * (x - 0.5)) * np.sin(k * y))
    halo(u, periodic, True)
    halo(v, periodic, False)
    left = cell + np.where((x == 1) & periodic, N - 1, -1)
    right = cell + np.where((x == N) & periodic, 1 - N, 1)
    below = cell + np.where((y == 1) & periodic, (N - 1) * W, -W)
    above = cell + np.where((y == N) & periodic, (1 - N) * W, W)
    wall = not periodic
    diag = 4 - (wall & ((x == 1) | (x == N))) - (wall & ((y == 1) | (y == N)))
    stencils = [tuple(a0[((x + y) & 1) == col] for a0 in (cell, left, right, below, above, diag)) for col in (0, 1)]
    rhs = np.zeros(S)
    for _ in range(150):
        a[i] = predict(u, i, u[i], 0.25 * ((v[i] + v[i + 1]) + (v[i - W] + v[i - W + 1])), diff, adv)
        b[j] = predict(v, j, 0.25 * ((u[j] + u[j - 1]) + (u[j + W] + u[j + W - 1])), v[j], diff, adv)
        halo(a, periodic, True)
        halo(b, periodic, False)
        rhs[cell] = (a[cell] - a[cell - 1]) + (b[cell] - b[cell - W])
        for iteration in range(0, 20001, 8):
            res = ((p[left] + p[right]) + (p[below] + p[above])) - diag * p[cell] - rhs[cell]
            if np.max(np.abs(res)) < 2.5e-9 * h:
                break
            if iteration == 20000:
                raise RuntimeError('Poisson budget')
            for _ in range(8):
                for ix, le, ri, lo, hi, d in stencils:
                    summation = (p[le] + p[ri]) + (p[lo] + p[hi])
                    p[ix] += omega * ((summation - rhs[ix]) / d - p[ix])
        u[i] = a[i] - (p[grad_x[iu]] - p[i])
        v[j] = b[j] - (p[grad_y[iv]] - p[j])
        halo(u, periodic, True)
        halo(v, periodic, False)
    uu, vv = 0.5 * (u[cell] + u[cell - 1]), 0.5 * (v[cell] + v[cell - W])
    div = np.max(np.abs((u[cell] - u[cell - 1]) + (v[cell] - v[cell - W]))) / h
    return (0.5 * h) * (h * np.sum(uu * uu + vv * vv)), (u, v), div


def quant(x):
    return int(x * 1e7 + (-0.5 if x < 0 else 0.5))


def checksum(a):
    v = a.ravel()
    return f'{quant(np.mean(v))}:{quant(np.mean(v * (1 + np.arange(len(v)) % 101)))}'


if __name__ == '__main__':
    work = sys.argv[1]
    if work not in ('cylinder', 'cavity', 'taylor'):
        raise SystemExit(2)
    solve = cylinder if work == 'cylinder' else lambda: mac(work == 'taylor')
    solve()
    start = perf_counter()
    energy, arrays, div = solve()
    ms = (perf_counter() - start) * 1000
    print(f'{ms} {quant(energy)}:' + ':'.join(map(checksum, arrays)) + f' {div}')
