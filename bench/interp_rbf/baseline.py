"""Matched NumPy arm: Thomas, Hermite contractions, and equilibrated partial-pivot LU."""

from time import perf_counter_ns

import numpy as np


def axis(n):
    i = np.arange(n, dtype=np.int64)
    return (i + (i % 7) / 16.0) / (n - 1)


def secants(x, y):
    h = np.diff(x)
    return h, np.diff(y) / h


def end_slope(a, b, m, n):
    d = ((2 * a + b) * m - a * n) / (a + b)
    if np.sign(d) != np.sign(m):
        return 0.0
    return 3 * m if np.sign(m) != np.sign(n) and abs(d) > 3 * abs(m) else d


def slopes(x, y, shape=False):
    n = len(x)
    h, s = secants(x, y)
    d = np.zeros(n, dtype=np.float64)
    if shape:
        a, b = s[:-1], s[1:]
        k = (a != 0) & (b != 0) & (np.sign(a) == np.sign(b))
        w1, w2 = 2 * h[1:] + h[:-1], h[1:] + 2 * h[:-1]
        d[1:-1][k] = 1 / ((w1[k] / a[k] + w2[k] / b[k]) / (w1[k] + w2[k]))
        d[0], d[-1] = end_slope(h[0], h[1], s[0], s[1]), end_slope(h[-1], h[-2], s[-1], s[-2])
        return d
    lo, di, hi = (np.zeros(n, dtype=np.float64) for _ in range(3))
    lo[1:-1], hi[1:-1] = h[1:], h[:-1]
    di[1:-1] = 2 * (h[:-1] + h[1:])
    d[1:-1] = 3 * (h[1:] * s[:-1] + h[:-1] * s[1:])
    u, v, a, b = x[2] - x[0], x[-1] - x[-3], h[-1], h[-2]
    hi[0], di[0] = u, h[1]
    d[0] = ((h[0] + 2 * u) / u * h[1]) * s[0] + (h[0] / u * h[0]) * s[1]
    lo[-1], di[-1] = v, b
    d[-1] = (a / v * a) * s[-2] + ((2 * v + a) / v * b) * s[-1]
    for i in range(1, n):
        w = lo[i] / di[i - 1]
        di[i] -= w * hi[i - 1]
        d[i] -= w * d[i - 1]
    d[-1] /= di[-1]
    for i in range(n - 2, -1, -1):
        d[i] = (d[i] - hi[i] * d[i + 1]) / di[i]
    return d


def coefficients(x, y, shape):
    d = slopes(x, y, shape)
    h, s = secants(x, y)
    t = (d[:-1] + d[1:] - 2 * s) / h
    return np.column_stack([t / h, (s - d[:-1]) / h - t, d[:-1], y[:-1]])


def bracket(x, q, k):
    if x[k] <= q < x[k + 1]:
        return k
    if k < len(x) - 2 and x[k + 1] <= q < x[k + 2]:
        return k + 1
    lo, hi = 0, len(x) - 2
    while lo < hi:
        m = lo + (hi - lo + 1) // 2
        if x[m] > q:
            hi = m - 1
        else:
            lo = m
    return lo


def spline(x, c, q):
    ids = np.empty(len(q), dtype=np.intp)
    k = 0
    for j, v in enumerate(q):
        k = bracket(x, v, k)
        ids[j] = k
    s = q - x[ids]
    a = c[ids]
    return ((a[:, 0] * s + a[:, 1]) * s + a[:, 2]) * s + a[:, 3]


def fields(x, src, stride, dst):
    n = len(x)
    for i in range(n):
        base = (i // stride) * n * stride + i % stride
        take = slice(base, base + n * stride, stride)
        dst[take] = slopes(x, np.ascontiguousarray(src[take]))


def basis(x, i, q):
    h = x[i + 1] - x[i]
    t = (q - x[i]) / h
    u, tt = 1 - t, t * t
    uu, v = u * u, 6 * (t * u) / h
    return ((1 + 2 * t) * uu, h * (t * uu), tt * (3 - 2 * t), h * (tt * (t - 1))), (
        -v, u * (1 - 3 * t), v, t * (3 * t - 2))


def mix(w, a, b, c, d):
    return (w[0] * a + w[2] * c) + (w[1] * b + w[3] * d)


def y_mix(f, m, i, w):
    return mix(w, f[m, i], f[m + 2, i], f[m, i + 1], f[m + 2, i + 1])


def grid(x, z, q):
    n = len(x)
    f = np.empty((4, n * n), dtype=np.float64)
    f[0] = z.ravel()
    fields(x, f[0], n, f[1])
    fields(x, f[0], 1, f[2])
    fields(x, f[1], 1, f[3])
    a, b = (np.clip(np.searchsorted(x, q[:, j], side="right") - 1, 0, n - 2) for j in range(2))
    u, du = basis(x, a, q[:, 0])
    v, dv = basis(x, b, q[:, 1])
    i, j = a * n + b, (a + 1) * n + b
    a0, a1, b0, b1 = y_mix(f, 0, i, v), y_mix(f, 1, i, v), y_mix(f, 0, j, v), y_mix(f, 1, j, v)
    c0, c1, d0, d1 = y_mix(f, 0, i, dv), y_mix(f, 1, i, dv), y_mix(f, 0, j, dv), y_mix(f, 1, j, dv)
    return np.column_stack([mix(u, a0, a1, b0, b1), mix(du, a0, a1, b0, b1),
                            mix(u, c0, c1, d0, d1), mix(du, c0, c1, d0, d1)]).ravel()


def kernel(x, q, cubic):
    a, b, c = (x[None, :, i] - q[:, None, i] for i in range(3))
    d = (a * a + b * b) + c * c
    if cubic:
        return d * np.sqrt(d)
    logs = np.zeros_like(d)
    np.log(d, out=logs, where=d != 0)
    return (0.5 * d) * logs


def lu(a):
    m = len(a)
    a /= np.max(np.abs(a[:, :m]), axis=1, keepdims=True)
    for j in range(m):
        p = j + np.argmax(np.abs(a[j:, j]))
        if abs(a[p, j]) <= 1.4210854715202004e-14:
            raise ArithmeticError("singular matrix")
        if p != j:
            a[[p, j], j:] = a[[j, p], j:]
        scale = a[j + 1:, j] / a[j, j]
        a[j + 1:, j + 1:] -= scale[:, None] * a[j, j + 1:]
    x = np.empty(m, dtype=np.float64)
    for i in range(m - 1, -1, -1):
        v = a[i, m]
        for j in range(i + 1, m):
            v -= a[i, j] * x[j]
        x[i] = v / a[i, i]
    return x


def fit(x, y, cubic):
    n = len(y)
    lo, hi = np.min(x, axis=0), np.max(x, axis=0)
    shift = 0.5 * lo + 0.5 * hi
    scale = np.maximum(shift - lo, hi - shift)
    p = np.column_stack([np.ones(n), ((x - shift) / scale)[:, ::-1]])
    a = np.zeros((n + 4, n + 5), dtype=np.float64)
    a[:n, :n] = kernel(x, x, cubic)
    k = np.arange(n)
    a[k, k] += .001
    a[:n, n:n + 4], a[n:, :n], a[:n, -1] = p, p.T, y
    # Balance the radial block against the normalized polynomial basis.
    radial_scale = np.max(np.abs(a[:n, :n])) or 1.0
    if radial_scale != 1.0:
        a[:n, :n] /= radial_scale
    coefs = lu(a)
    if radial_scale != 1.0:
        coefs[:n] /= radial_scale
    return shift, scale, coefs


def predict(x, q, model, cubic):
    shift, scale, c = model
    n = len(x)
    out = np.empty(len(q), dtype=np.float64)
    for lo in range(0, len(q), 128):
        block = q[lo:lo + 128]
        v = np.cumsum(kernel(x, block, cubic) * c[:n], axis=1)[:, -1]
        v += c[n]
        for j in range(3):
            k = 2 - j
            v += ((block[:, k] - shift[k]) / scale[k]) * c[n + 1 + j]
        out[lo:lo + len(block)] = v
    return out


def cloud(n, bias):
    i = np.arange(bias, bias + n, dtype=np.int64)
    return np.column_stack([i * 313 % 1021, i * 593 % 1023, i * 479 % 1019]) / 1024.0


def digest(x, h=1729):
    if not np.isfinite(x).all():
        raise ArithmeticError("nonfinite checksum lane")
    q = np.trunc(1000 * x + np.where(x < 0, -0.5, 0.5)).astype(np.int64)
    for v in q.tolist():
        h = (65599 * h + v) & 2147483647
    return h


def main():
    x = axis(10000)
    y = ((np.arange(10000) * 29) % 101 - 50) / 64.0
    q = (np.arange(200000) + 0.25) / 200000.0
    t = perf_counter_ns()
    cn, cp = coefficients(x, y, False), coefficients(x, y, True)
    u, v = spline(x, cn, q), spline(x, cp, q)
    t1 = perf_counter_ns() - t
    h1 = digest(v, digest(u))

    x = axis(128)
    i, j = np.ogrid[:128, :128]
    z = ((i * (i + 29) + j * (3 * j + 7 * i + 11)) % 997 - 498) / 512.0
    k = np.arange(100000, dtype=np.int64)
    q = np.column_stack([(k * 38137 % 131071 + 0.25) / 131071, (k * 19843 % 131071 + 0.5) / 131071])
    t = perf_counter_ns()
    v = grid(x, z, q)
    t2 = perf_counter_ns() - t
    h2 = digest(v)

    x, q = cloud(400, 0), cloud(20000, 751)
    a, b, c = x.T
    y = a * b + c * (0.25 * c - 0.75 * b)
    t = perf_counter_ns()
    m0, m1 = fit(x, y, False), fit(x, y, True)
    u, v = predict(x, q, m0, False), predict(x, q, m1, True)
    t3 = perf_counter_ns() - t
    print(t1, t2, t3, h1, h2, digest(v, digest(u)))


if __name__ == "__main__":
    main()
