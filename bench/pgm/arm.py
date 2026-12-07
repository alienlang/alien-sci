"""NumPy arm: contiguous float64 arrays and the same log-domain recurrences."""
import time

import numpy as np

OFFSET = 2166136261


def mix(h, x):
    q = int(x * 1_000_000 + (0.5 if x >= 0 else -0.5))
    return ((h ^ q) * 16777619) & 0xFFFFFFFF


def packed(h, xs):
    for x in xs.flat:
        h = mix(h, x)
    return h


def normalized(x, linear):
    peak = x.max(axis=-1, keepdims=True)
    shifted = x - peak
    ex = np.exp(shifted)
    z = ex.sum(axis=-1, keepdims=True)
    return ex / z if linear else shifted - np.log(z)


def contract(x, axis):
    peak = x.max(axis=axis, keepdims=True)
    return peak.squeeze(axis) + np.log(np.exp(x - peak).sum(axis=axis))


def smooth(start, a, e):
    n, k = e.shape
    f = np.empty_like(e)
    b = np.empty_like(e)
    total = err = 0.0
    row = start + e[0]
    for t in range(n):
        peak = row.max()
        shifted = row - peak
        norm = np.log(np.exp(shifted).sum())
        f[t] = shifted - norm
        y = (peak + norm) - err
        next_total = total + y
        err = (next_total - total) - y
        total = next_total
        if t + 1 < n:
            row = contract(f[t, :, None] + a, 0) + e[t + 1]
    b[-1] = 0.0
    for t in range(n - 2, -1, -1):
        b[t] = normalized(contract(a + (e[t + 1] + b[t + 1])[None, :], 1), False)
    g = normalized(f + b, True)
    x = ((f[:-1, :, None] + a[None, :, :]) + (e[1:] + b[1:])[:, None, :]).reshape(n - 1, k * k)
    x = normalized(x, True)
    return total, g, x


def viterbi(a, e):
    n, k = e.shape
    prev = np.empty((n, k), dtype=np.int32)
    x = e[0].copy()
    labels = np.arange(k)
    for t in range(1, n):
        scores = x[:, None] + a
        prev[t] = scores.argmax(axis=0)
        x = scores[prev[t], labels] + e[t]
    j = x.argmax()
    val = x[j]
    path = np.empty(n, dtype=np.int32)
    for t in range(n - 1, -1, -1):
        path[t] = j
        if t > 0:
            j = prev[t, j]
    return val, path


def stochastic(x):
    return x / x.sum(axis=-1, keepdims=True)


def hmm():
    n, k, d = 10000, 16, 8
    t = np.arange(n)
    ids = (5 * t + t // 13 + t // 41) % d
    i, j = np.arange(k)[:, None], np.arange(k)
    pi = stochastic(1 + (7 * j + 3) % 17)
    a = stochastic(1 + (5 * i + 3 * j + i * j) % 17)
    j = np.arange(d)
    b = stochastic(1 + (5 * i + 7 * j + i * j) % 11)
    hist = np.empty(11)
    for q in range(11):
        e = np.ascontiguousarray(np.log(b)[:, ids].T)
        hist[q], g, x = smooth(np.log(pi), np.log(a), e)
        if q and hist[q] < hist[q - 1]:
            raise ValueError('decreasing likelihood')
        if q == 10:
            break
        pi = stochastic(g[0].copy())
        a = stochastic(x.sum(axis=0).reshape(k, k))
        counts = np.zeros((d, k))
        np.add.at(counts, ids, g)
        b = stochastic(np.ascontiguousarray(counts.T))
    return packed(packed(packed(packed(OFFSET, hist), pi), a), b)


def crf():
    n, k = 64, 12
    i, j = np.arange(k)[:, None], np.arange(k)
    a = ((7 * i + 5 * j + i * j) % 19 - 9) / 17.0
    t = np.arange(n)[:, None]
    h = OFFSET
    for q in range(200):
        e = ((7 * q + 3 * t + 13 * j) % 29 - 14) / 13.0
        logz, g, x = smooth(np.zeros(k), a, e)
        score, path = viterbi(a, e)
        h = mix(mix(h, logz), score)
        h = mix(mix(h, g.flat[q * 53 % g.size]), x.flat[q * 137 % x.size])
        h = packed(h, path)
    return h


def ising():
    v, n = 256, 1216
    adj = [[] for _ in range(v)]
    arc, sib, scores = [], [], []

    def add(i, j, score):
        adj[i].append(len(arc))
        arc.append(i)
        sib.append(j)
        scores.append(score)

    for i in range(v):
        h, j = ((7 * i) % 19 - 9) / 90, (12 + i % 5) / 50
        add(i, -1, h)
        if i % 16 != 15:
            p = len(arc)
            add(i, p + 1, j)
            add(i + 1, p, j)
        if i < 240:
            p = len(arc)
            add(i, p + 1, j)
            add(i + 16, p, j)
    width = 5
    incoming = np.array([row[::-1] + [n] * (width - len(row)) for row in adj])
    except_self = incoming[arc].copy()
    except_self[except_self == np.arange(n)[:, None]] = n
    h = np.array(scores)
    siblings = np.maximum(sib, 0)
    unary = np.array(sib) < 0
    fv = np.full((n + 1, 2), -np.log(2.0))
    fv[-1] = 0.0
    vf = fv[:-1].copy()
    d, alpha = np.log(0.35), np.log(0.65)
    for _ in range(25):
        raw = fv[except_self].sum(axis=1)
        vf = np.logaddexp(d + vf, alpha + normalized(raw, False))
        other = vf[siblings]
        raw = np.column_stack((np.logaddexp(h + other[:, 0], -h + other[:, 1]),
                               np.logaddexp(-h + other[:, 0], h + other[:, 1])))
        raw[unary, 0] = h[unary]
        raw[unary, 1] = -h[unary]
        fv[:-1] = np.logaddexp(d + fv[:-1], alpha + normalized(raw, False))
    return packed(OFFSET, normalized(fv[incoming].sum(axis=1), True))


def main():
    start = time.perf_counter_ns()
    a = hmm()
    mid1 = time.perf_counter_ns()
    b = crf()
    mid2 = time.perf_counter_ns()
    c = ising()
    end = time.perf_counter_ns()
    print(mid1 - start, mid2 - mid1, end - mid2, a, b, c)


if __name__ == '__main__':
    main()
