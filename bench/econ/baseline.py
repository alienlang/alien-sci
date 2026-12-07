"""NumPy reference arm. LAPACK QR and Cholesky use one BLAS thread."""
import sys
from time import perf_counter

import numpy as np

N, K, L = 100_000, 10, 14


def draw(i, j):
    k = i * 32 + j + 1
    a = ((k ^ (k >> 16)) * 83492791) & 0x7fffffff
    b = ((a ^ (a >> 13)) * 742193) & 0x7fffffff
    return (b ^ (b >> 16)) / 1073741824.0 - 1.0


def fixture(job):
    i = np.arange(N)
    raw = draw(i[:, None], np.arange(17))
    x = raw[:, :K].copy(order="C")
    if job == "panel":
        unit, period = i // 200, i % 200
        y = (1 + .0001 * unit) * x[:, 0] - .4 * x[:, 1] + .005 * unit + .005 * period + .5 * raw[:, 14]
        return x, y, unit, period
    x[:, 0] = 1
    if job == "iv":
        z = raw[:, :L].copy(order="C")
        z[:, 0] = 1
        x[:, 1:] += .2 * raw[:, 5:14] + .35 * raw[:, 15, None]
        y = 1.5 * x[:, 1] - .75 * x[:, 2] + .25 * x[:, 9] + raw[:, 15] * (1 + .1 * raw[:, 1]) + .4 * raw[:, 16]
        return x, y, z
    t = (raw[:, 16] < .4 * x[:, 1] - .2 * x[:, 2]).astype(np.float64)
    m0 = .3 + .8 * x[:, 1]
    m1 = m0 + (1.3 + .3 * x[:, 3])
    return x, t, np.where(t != 0, m1, m0) + .4 * raw[:, 15], m0, m1


def compress(ids):
    _, g = np.unique(ids, return_inverse=True)
    return g, np.bincount(g)


def sums(x, ids, n):
    return np.column_stack([np.bincount(ids, weights=v, minlength=n) for v in x.T])


def fit(x, y, basis=None):
    q, r = np.linalg.qr(x, mode="reduced")
    ri = np.linalg.solve(r, np.eye(len(r)))
    a = q @ ri.T
    return ri @ (q.T @ y), a if basis is None else basis @ a


def panel(x, y, unit, period):
    a, na = compress(unit)
    b, nb = compress(period)
    xy = np.column_stack((x, y))
    tol = 2e-15 * np.max(np.abs(xy), axis=0)
    for _ in range(500):
        ma = sums(xy, a, len(na)) / na[:, None]
        xy -= ma[a]
        mb = sums(xy, b, len(nb)) / nb[:, None]
        xy -= mb[b]
        if np.all(np.maximum(np.max(np.abs(ma), axis=0), np.max(np.abs(mb), axis=0)) <= tol):
            break
    else:
        raise ArithmeticError("within did not converge")
    x, y = xy[:, :K].copy(), xy[:, K].copy()
    beta, influence = fit(x, y)
    s = sums(influence * (y - x @ beta)[:, None], a, len(na))
    df = N - K - len(na) - len(nb) + 1  # the balanced fixture is connected
    v = (s.T @ s) * (len(na) / (len(na) - 1)) * ((N - 1) / df)
    return [(beta, 1e7), (v, 1e9)]


def iv(x, y, z):
    q, _ = np.linalg.qr(z, mode="reduced")
    dx, dy = q.T @ x, q.T @ y
    mx = x - q @ dx
    first_f = np.sum(dx[1:, 1:] ** 2, axis=0) / np.sum(mx[:, 1:] ** 2, axis=0) * ((N - L) / (L - 1))
    beta, a = fit(dx, dy, q)
    u = y - x @ beta
    su = q * u[:, None]
    s = su.T @ su
    w = np.linalg.solve(np.linalg.cholesky(s), np.eye(L))
    gamma, b = fit(w @ dx, w @ dy, q @ w.T)
    v = y - x @ gamma
    j = w @ (q.T @ v)
    us, vs = a * u[:, None], b * v[:, None]
    g = q.T @ u
    return [(beta, 1e7), (us.T @ us, 1e9), (gamma, 1e7), (vs.T @ vs, 1e9),
            (j @ j, 1e7), (N * (g @ g) / (u @ u), 1e7), (first_f, 1e5)]


def logit_state(x, t, b):
    eta = x @ b
    ex = np.exp(-np.abs(eta))
    den = 1 + ex
    p = np.where(eta < 0, ex, 1) / den
    grad = np.where(t == 1, np.where(eta < 0, 1, ex), -np.where(eta < 0, ex, 1)) / den
    loss = np.sum(np.maximum(np.where(t != 0, -eta, eta), 0) + np.log1p(ex)) + .25 * (b @ b)
    return p, grad, np.sqrt(ex) / den, loss


def aipw(x, t, y, m0, m1):
    beta = np.zeros(K)
    state = logit_state(x, t, beta)
    for _ in range(51):
        p, g, w, loss = state
        score = x.T @ g - .5 * beta
        weighted = x * w[:, None]
        h = np.linalg.cholesky(weighted.T @ weighted + .5 * np.eye(K))
        step = np.linalg.solve(h.T, np.linalg.solve(h, score))
        if step @ score <= 1e-14 * N and np.max(np.abs(step)) <= 1e-7 * (1 + np.max(np.abs(beta))):
            break
        a = 1.0
        for _ in range(40):
            b = beta + a * step
            v = logit_state(x, t, b)
            if v[-1] <= loss * (1 + 8e-16):
                beta, state = b, v
                break
            a *= .5
        else:
            raise ArithmeticError("line search failed")
    else:
        raise ArithmeticError("IRLS did not converge")
    p = np.clip(p, .01, .99)
    score = m1 - m0 + np.where(t != 0, (y - m1) / p, (m0 - y) / (1 - p))
    return [(beta, 1e7), (np.mean(score), 1e7), (np.std(score, ddof=1) / np.sqrt(N), 1e9)]


def checksum(blocks):
    h = 19
    for v, scale in blocks:
        for x in np.ravel(v):
            q = int(x * scale + (-.5 if x < 0 else .5))
            h = (h * 65599 + q) & 0x7fffffff
    return h


def main():
    job, reps, warm = sys.argv[1:]
    reps, warm = int(reps), int(warm)
    data = fixture(job)
    run = {"panel": panel, "iv": iv, "aipw": aipw}[job]
    for _ in range(warm):
        checksum(run(*data))
    start = perf_counter()
    for _ in range(reps):
        ck = checksum(run(*data))
    print(f"WORKLOAD {job} MS {(perf_counter() - start) * 1000 / reps:.9f} CHECKSUM {ck}")


if __name__ == "__main__":
    main()
