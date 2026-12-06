"""NumPy implementation of the same fixed-sweep OT and transportation-simplex workloads."""
import sys
from time import perf_counter_ns

import numpy as np


def mass(values):
    total = err = 0.0
    for x in values:
        y = float(x) - err
        nxt = total + y
        err = (nxt - total) - y
        total = nxt
    return total


def sinkhorn(a, b, c):
    ct = c.T.copy()
    f, g = np.zeros_like(a), np.zeros_like(b)

    def update(mat, w, dual):
        d = dual - mat
        peak = d.max(axis=1)
        return 0.05 * np.log(w) - (peak + 0.05 * np.log(np.exp((d - peak[:, None]) / 0.05).sum(axis=1)))

    for _ in range(100):
        f = update(c, a, g)
        g = update(ct, b, f)
    z = ((f[:, None] - c) + g) / 0.05
    p = np.exp(z)
    cost = float((p * c).sum())
    objective = cost + 0.05 * (p * (z - 1.0)).sum()
    assert np.isfinite([objective, np.abs(p.sum(axis=1) - a).sum(), np.abs(p.sum(axis=0) - b).sum()]).all()
    return p, cost


def emd(a, b, c):
    scale = float(np.abs(c).max())
    if scale > 0.0 and scale != 1.0:
        c = c / scale
    n = len(a)
    c0 = c.ravel()
    ids, flow = [], []
    i = j = 0
    u, v = float(a[i]), float(b[j])
    while True:
        step = min(u, v)
        ids.append(i * n + j)
        flow.append(step)
        if i == j == n - 1:
            break
        if i + 1 < n and (j + 1 == n or u <= v):
            i += 1
            u, v = float(a[i]), v - step
        else:
            j += 1
            u, v = u - step, float(b[j])
    bland = False
    for it in range(20001):
        adj = [[] for _ in range(2 * n)]
        for k, e in enumerate(ids):
            row, col = divmod(e, n)
            adj[row].append((col + n, k))
            adj[col + n].append((row, k))
        par, depth, slots = [-1] * (2 * n), [0] * (2 * n), [-1] * (2 * n)
        dual = np.zeros(2 * n)
        queue = [0]
        for v in queue:
            for w, k in reversed(adj[v]):
                if w != par[v]:
                    par[w], depth[w], slots[w] = v, depth[v] + 1, k
                    dual[w] = c0[ids[k]] - dual[v]
                    queue.append(w)
        rc = (c - (dual[:n, None] + dual[None, n:])).ravel()
        assert len(queue) == 2 * n
        rc[ids] = 0
        if bland:
            candidates = np.flatnonzero(rc < -2.5e-14)
            enter = int(candidates[0]) if len(candidates) else -1
        else:
            enter = int(rc.argmin())
            if rc[enter] >= -2.5e-14:
                enter = -1
        if enter < 0:
            break
        assert it < 20000
        i, j = enter // n, n + enter % n
        path, leave, step = [], -1, 0.0
        while i != j:
            left = depth[i] >= depth[j]
            node = i if left else j
            k = slots[node]
            minus = (node < n) if left else (node >= n)
            path.append((k, minus))
            f = flow[k]
            if minus and (leave < 0 or f < step or (f == step and ids[k] < ids[leave])):
                leave, step = k, f
            if left:
                i = par[node]
            else:
                j = par[node]
        for k, minus in path:
            flow[k] += -step if minus else step
        ids[leave], flow[leave] = enter, step
        bland = step < 1e-16
    p = np.zeros_like(c)
    p.ravel()[ids] = flow
    cost = mass(c0[ids] * flow)
    assert np.abs(p.sum(axis=1) - a).sum() < 1e-12 and np.abs(p.sum(axis=0) - b).sum() < 1e-12
    assert (dual[:n, None] + dual[None, n:] - c).max() < 1e-12
    assert abs(cost - (mass(a * dual[:n]) + mass(b * dual[n:]))) < 1e-11
    return p, cost * scale


def barycenter(images):
    x = np.arange(64)
    kernel = np.exp(-((x[:, None] - x)**2) / 48.0)
    v = np.ones_like(images)
    for it in range(40):
        u = images / (kernel @ (v @ kernel.T))
        z = kernel @ (u @ kernel.T)
        q = np.exp(0.25 * sum(np.log(z[j]) for j in range(4)))
        total = mass(q.ravel())
        assert np.isfinite(total) and total > 0
        if it < 39:
            v = q / z
    q *= 1.0 / total
    assert abs(mass(q.ravel()) - 1.0) < 5e-14
    return q, None


def fixture(mode):
    if mode == "sinkhorn":
        i = np.arange(256)[:, None]
        j = i.T
        c = ((i - j)**2 + (17 * i + 13 * j) % 29) / 65536.0
        a = np.full(256, 1.0 / 256)
        return lambda: sinkhorn(a, a, c)
    if mode == "emd":
        i = np.arange(96)[:, None]
        j = i.T
        a = (i[:, 0] + 1) / 4656.0
        b = (1 + (13 * (i[:, 0] + 83)) % 96) / 4656.0
        c = abs(j - (37 * i + 13) % 96) + ((11 * i + 7 * j) % 31) / 256.0
        return lambda: emd(a, b, c)
    if mode != "barycenter":
        raise ValueError(mode)
    x, y = np.arange(64)[None, :], np.arange(64)[:, None]
    a = np.stack([np.exp(-((x - cx)**2 + (y - cy)**2) / 24.0) for cx, cy in ((19, 22), (39, 25), (27, 43), (46, 40))])
    for img in a:
        img *= 1.0 / mass(img.ravel())
    return lambda: barycenter(a)


def digest(p, cost):
    h = 2166136261
    for x in (p.ravel() * 1e9 + 0.5).astype(np.uint64):
        h = ((h ^ int(x)) * 16777619) & 0xFFFFFFFF
    if cost is not None:
        h = ((h ^ int(cost * 1e9 + 0.5)) * 16777619) & 0xFFFFFFFF
    return h


if __name__ == "__main__":
    solve = fixture(sys.argv[1])
    want = digest(*solve())
    times = []
    for _ in range(3):
        start = perf_counter_ns()
        p, cost = solve()
        times.append(perf_counter_ns() - start)
        assert want == digest(p, cost)
    print("CHECK", want, min(times))
