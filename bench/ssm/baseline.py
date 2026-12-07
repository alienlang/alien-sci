"""Python/NumPy arm of the dense SSM benchmark, including full tape and lag output."""
import sys
import time

import numpy as np


def model(n):
    i, j = np.indices((n, n))
    f = np.where(i == j, 0.6875 - i / 64, ((i * 3 + j * 5) % 7 - 3) / 128)
    i, j = np.indices((4, n))
    h = np.where(i == j, 1, ((i * 5 + j * 3) % 9 - 4) / 16)
    return f, h, 0.125 * np.eye(n), 0.375 * np.eye(4), 0.5 * np.eye(n)


def sym(a):
    return 0.5 * a + 0.5 * a.T


def chol(a):
    d = np.sqrt(a.diagonal())
    u = a / np.maximum(d[:, None], d[None, :]) / np.minimum(d[:, None], d[None, :])
    np.fill_diagonal(u, 1.0)
    return d[:, None] * np.linalg.cholesky(u)


def solve(l, b):
    """Forward and backward Cholesky solves for one or several right-hand sides."""
    x = np.empty_like(b)
    for i in range(len(l)):
        x[i] = (b[i] - l[i, :i] @ x[:i]) / l[i, i]
    for i in range(len(l) - 1, -1, -1):
        x[i] = (x[i] - l[i + 1 :, i] @ x[i + 1 :]) / l[i, i]
    return x


def filter(m, y):
    f, h, q, r, p = m
    n = len(f)
    a, ll = np.zeros(n), 0.0
    tape = np.empty((len(y), 7 * n + 4 * n * n + 20))
    i4, inn = np.eye(4), np.eye(n)
    for i, obs in enumerate(y):
        v = obs - h @ a
        innovation = sym(h @ p @ h.T + r)
        projected = h * (1e-7 * np.sqrt(np.maximum(p.diagonal(), 0.0)))
        if np.any(innovation.diagonal() <= 1e-14 * r.diagonal() + np.sum(projected**2, axis=1)):
            raise ValueError('singular innovation')
        l0 = chol(innovation)
        gain = solve(l0, (p @ h.T).T).T
        alpha = solve(l0, v)
        w = solve(l0, i4)
        g, u = h.T @ alpha, h.T @ solve(l0, h)
        a0 = inn - gain @ h
        l, b = f @ a0, a + gain @ v
        c = sym(a0 @ p @ a0.T + gain @ r @ gain.T)
        ll -= 0.5 * (4 * 1.8378770664093453 + (2 * np.log(l0.diagonal()).sum() + v @ alpha))
        off = 0
        for values in (a, p, b, c, l, g, u, gain, w, alpha):
            tape[i, off : off + values.size] = values.reshape(-1)
            off += values.size
        a, p = f @ b, sym(f @ c @ f.T + q)
    return ll, tape, a, p


def smooth(m, y):
    ll, tape, _, _ = filter(m, y)
    f = m[0]
    n, t = len(f), len(y)
    nn = n * n
    i1, i2, i3, i4, i5, i6, i7 = n, n + nn, 2 * n + nn, 2 * n + 2 * nn, 2 * n + 3 * nn, 3 * n + 3 * nn, 3 * n + 4 * nn
    means, covs, lags = np.empty((t, n)), np.empty((t, n, n)), np.empty((t - 1, n, n))
    inn = np.eye(n)
    score, info, left = np.zeros(n), np.zeros((n, n)), inn
    for i in range(t - 1, -1, -1):
        row = tape[i]
        p, b = row[i1:i2].reshape(n, n), row[i2:i3]
        v, l = row[i3:i4].reshape(n, n), row[i4:i5].reshape(n, n)
        g, u = row[i5:i6], row[i6:i7].reshape(n, n)
        r0, n0 = g + l.T @ score, sym(u + l.T @ (info @ l))
        fv = f @ v
        if i == t - 1:
            means[i], covs[i] = b, v
        else:
            means[i], covs[i], lags[i] = b + fv.T @ score, sym(v - fv.T @ (info @ fv)), left @ fv
        score, info, left = r0, n0, inn - p @ n0
    return ll, means, covs, lags


def mstep(m, s, y):
    f, h, _, _, p0 = m
    _, means, covs, lags = s
    n = len(f)
    q, r = np.zeros((n, n)), np.zeros((4, 4))
    for i, (x, v, yi) in enumerate(zip(means, covs, y)):
        if i > 0:
            e = x - f @ means[i - 1]
            lf = lags[i - 1] @ f.T
            cq = (v + f @ covs[i - 1] @ f.T) - (lf + lf.T)
            q += cq + np.outer(e, e)
        ey = yi - h @ x
        r += h @ v @ h.T + np.outer(ey, ey)
    return f, h, sym(q * (1.0 / (len(y) - 1))), sym(r * (1.0 / len(y))), p0

def check(v, h):
    x = float(v) * 1e6
    return (h * 65599 + int(x + (-0.5 if x < 0 else 0.5))) & 2147483647


def fold(v, h):
    x = v.reshape(-1)
    # Preserve the reference's left-to-right reduction order at six-decimal quantization.
    counts = 1 + np.arange(x.size) % 13
    return check(np.cumsum(x * counts)[-1], check(np.cumsum(x)[-1], h))


def work(mode, m, y):
    if mode == 'filter':
        ll, tape, a, p = filter(m, y)
        return fold(p, fold(a, fold(tape, check(ll, 0))))
    s = smooth(m, y)
    if mode == 'smooth':
        ll, x, c, lags = s
        return fold(lags, fold(c, fold(x, check(ll, 0))))
    history = np.empty(26)
    history[0] = s[0]
    for i in range(1, 26):
        m = mstep(m, s, y)
        new = smooth(m, y)
        if new[0] < s[0]:
            raise ValueError('EM decreased likelihood')
        s, history[i] = new, new[0]
    return fold(m[3], fold(m[2], fold(history, len(m[0]))))


def main(mode):
    if mode not in ('filter', 'smooth', 'em'):
        raise SystemExit(2)
    n, t = (6, 2000) if mode == 'em' else (8, 10000)
    i, c = np.indices((t, 4))
    y = ((i * (11 + c) + c * 17) % 113 - 56) / 64 + ((i * (19 + c * 2) + c * 11) % 67 - 33) / 128
    m = model(n)
    warm = work(mode, m, y)
    t0 = time.perf_counter_ns()
    h = work(mode, m, y)
    ms = (time.perf_counter_ns() - t0) / 1e6
    if h != warm:
        raise ValueError('warmup checksum mismatch')
    print(f'CHECK {h} {ms:.8f}')


if __name__ == '__main__':
    main(sys.argv[1])
