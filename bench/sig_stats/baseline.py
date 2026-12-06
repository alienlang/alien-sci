"""Independent NumPy workload. Requires only NumPy; single-thread BLAS is set by run.aln."""
import math
import sys
import time

import numpy as np

N, S, K, P, M, C = 65536, 1024, 7, 32, 8192, 8
PI = math.pi
MASK = 0xFFFFFFFF


def uniforms(seed, n):
    """Generate the same high-16-bit variates as the native arms, off the clock."""
    out = np.empty(n)
    for i in range(n):
        seed = (seed * 1664525 + 1013904223) & MASK
        out[i] = (seed >> 16) / 32768 - 1
    return out


def samples():
    return uniforms(141087, N) + np.where(np.arange(N) & 63 < 32, 0.5, -0.5)


def mixtures():
    v = uniforms(731128, M * C).reshape(M, C)
    v[:, 1::4] *= v[:, 1::4] * v[:, 1::4]
    u = v[:, 2::4]
    v[:, 2::4] = np.where(u < 0.1, -0.9, 1.1)
    u = v[:, 3::4]
    v[:, 3::4] = np.where(u < -0.8, -1.4, np.where(u > 0.8, 1.4, 0.1 * u))
    return v + v.sum(axis=1, keepdims=True) * (0.1 + 0.0078125 * np.arange(C))


def checksum(h, values, scale):
    a = scale * np.ravel(values)
    for q in np.trunc(a + np.where(a < 0, -0.5, 0.5)).astype(np.int64):
        h = ((h * 1664525) ^ int(q)) & MASK
    return h


def bisect(d, e2, rank):
    lo, hi = -0.5, 0.5
    for _ in range(62):
        mid = (lo + hi) * 0.5
        if mid == lo or mid == hi:
            return mid
        q = d[0] - mid
        if abs(q) < 1e-100:
            q = -1e-100
        count = int(q < 0)
        for j, b in enumerate(e2, 1):
            q = (d[j] - mid) - b / q
            if abs(q) < 1e-100:
                q = -1e-100
            count += int(q < 0)
        if count > rank:
            hi = mid
        else:
            lo = mid
    return (lo + hi) * 0.5


def dpss():
    """Sturm bisection, shifted tridiagonal inverse iteration, and the sinc quadratic form."""
    i = np.arange(S)
    z = (S - 1 - 2 * i) / S
    d = z * z * (0.25 * math.cos(8 * PI / S))
    e = ((i[1:] * (S - i[1:])) / (S * S)) * 0.5
    e2 = e * e
    p = PI * i[1:]
    kernel = np.r_[8 / S, 2 * np.sin(p * (8 / S)) / p]
    basis = np.empty((K, S))
    ratio = np.empty(K)
    ld = np.empty(S)
    y = np.empty(S)
    for k in range(K):
        mu = bisect(d, e2, S - 1 - k) + 2e-15
        for j in range(S):
            q = d[j] - mu - (e2[j - 1] / ld[j - 1] if j else 0.0)
            ld[j] = math.copysign(1e-30, q) if abs(q) < 1e-30 else q
        x = ((i + 1) * (k + 257) % 1009) / 504 - 1
        sg = (-1) ** k
        for _ in range(5):
            y[0] = x[0]
            for j in range(1, S):
                y[j] = x[j] - e[j - 1] * (y[j - 1] / ld[j - 1])
            x[-1] = y[-1] / ld[-1]
            for j in range(S - 2, -1, -1):
                x[j] = (y[j] - e[j] * x[j + 1]) / ld[j]
            x = (x + sg * x[::-1]) * 0.5
            for _ in range(2):
                for j in range(k & 1, k, 2):
                    x -= np.dot(x, basis[j]) * basis[j]
            x *= 1 / np.sqrt(np.dot(x, x))
        basis[k] = x
        ratio[k] = min(0.9999999999999999, math.fsum(kernel[j] * np.dot(x[: S - j], x[j:]) for j in range(S)))
    return ratio


def welch(x):
    scale = np.max(np.abs(x))
    w = 0.5 - 0.5 * np.cos(2 * PI * np.arange(S) / S)
    windows = np.lib.stride_tricks.sliding_window_view(x, S)[:: S // 2] / scale
    f = np.fft.rfft((windows - windows.mean(axis=1, keepdims=True)) * w)
    p = (f.real**2 + f.imag**2).sum(axis=0)
    p[1:-1] *= 2
    return scale * ((p / (len(windows) * np.dot(w, w))) * scale)


def burg(x):
    scale = np.max(np.abs(x))
    f = x / scale
    f -= np.mean(f)
    b = f.copy()
    v = np.dot(f, f) / N
    c = np.zeros(P)
    for m in range(P):
        u, w = f[m + 1 :], b[m:-1]
        k = -2 * np.dot(u, w) / np.sum(u * u + w * w)
        v = (v * (1 - k)) * (1 + k)
        c[:m] += k * c[:m][::-1]
        c[m] = k
        if m + 1 < P:
            tmp = u + k * w
            b[m + 1 :] = w + k * u
            f[m + 1 :] = tmp
    return c, scale * (v * scale)


def envelope(x):
    u = np.fft.fft(x)
    u[1 : N // 2] *= 2
    u[N // 2 + 1 :] = 0
    return np.abs(np.fft.ifft(u))


def fastica(x):
    scale = np.max(np.abs(x))
    z = x / scale
    z -= z.mean(axis=0)
    u, s, vt = np.linalg.svd(z, full_matrices=False)
    z = u * np.sqrt(M)
    transform = ((np.sqrt(M) / s)[:, None] * vt) / scale
    i = np.arange(C)
    w = np.sqrt(2 / C) * np.cos(PI * i[:, None] * (i + 0.5) / C)
    w[0] = np.sqrt(1 / C)
    for _ in range(25):
        g = np.tanh(z @ w.T)
        m = (g.T @ z) / M - (1 - g * g).mean(axis=0)[:, None] * w
        u, _, vt = np.linalg.svd(m, full_matrices=False)
        w = u @ vt
    return w @ transform, z @ w.T


def amari(u):
    a = np.eye(C) + (0.1 + 0.0078125 * np.arange(C))[:, None]
    g = np.abs(u @ a)
    return (np.sum(g / g.max(axis=0)) + np.sum(g / g.max(axis=1)[:, None]) - 2 * C) / (2 * C * (C - 1))


def measure(kind):
    x = mixtures() if kind == "ica" else samples()
    t0 = time.perf_counter_ns()
    if kind == "spectral":
        d, y = dpss(), welch(x)
        t1 = time.perf_counter_ns()
        h = checksum(checksum(1, d, 1e6), y, 1e6)
    elif kind == "ar":
        a, v = burg(x)
        y = envelope(x)
        t1 = time.perf_counter_ns()
        h = checksum(checksum(checksum(1, v, 1e6), a, 1e6), y, 1e5)
    elif kind == "ica":
        a, y = fastica(x)
        t1 = time.perf_counter_ns()
        assert np.isfinite(y[-1, -1])
        h = checksum(1, amari(a), 1e5)
    else:
        raise ValueError(kind)
    print(f"CHECK {h} {(t1 - t0) / 1e6:.6f}")


if __name__ == "__main__":
    measure(sys.argv[1])
