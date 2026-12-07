"""Standalone NumPy arm. Uses contiguous float64 buffers and processes for four chains."""
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from math import exp, log, cos, sqrt, floor, isfinite
from sys import argv
from time import perf_counter_ns

import numpy as np

D, OBS, NP = 16, 24, 2048
BASE, GAMMA, MASK = 2166136261, 0x9E3779B97F4A7C15, (1 << 64) - 1


def mix(s):
    s = ((s ^ (s >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    s = ((s ^ (s >> 27)) * 0x94D049BB133111EB) & MASK
    return s ^ (s >> 31)


class Rng:
    def __init__(self, state):
        self.state = state

    def unit(self):
        self.state = (self.state + GAMMA) & MASK
        return (mix(self.state) >> 11) * 2.0**-53

    def normal(self):
        return sqrt(-2 * log(1 - self.unit())) * cos(6.283185307179586 * (1 - self.unit()))


def quant(x, checksum):
    if not isfinite(x) or abs(x) > 1e12:
        raise ValueError("nonfinite benchmark lane")
    return ((checksum ^ int(100000 * x)) * 16777619) & 0xFFFFFFFF


def digest(x, checksum):
    for v in x:
        checksum = quant(v, checksum)
    return checksum


def design(n, logistic):
    rows = OBS if logistic else 0
    x = np.empty((rows, n), dtype=np.float64)
    for j in range(rows):
        for i in range(n):
            x[j, i] = 0.125 * (((j + 1) * (i + 1) + 3 * (j % 7)) % 17 - 8)
    y = np.array([1.0 if j * 5 % 11 < 6 else -1.0 for j in range(rows)])
    return x, y


def evaluate(f, q):
    x, y = f
    mu = (0.6 / (0.4 + 0.6 * len(q))) * float(np.sum(q))
    g = 2.5 * (mu - q)
    lp = float(np.dot(0.5 * q, g))
    if len(y):
        z = y * (x @ q)
        u = np.exp(-np.abs(z))
        lp += float(np.sum(np.minimum(z, 0) - np.log(1 + u)))
        g += (y * (np.where(z < 0, 1.0, u) / (1 + u))) @ x
    return lp, g


def dot(a, p, v):
    return float(np.dot(a, p * v))


def forward(x, y, rho, v):
    a, b = dot(rho, x[1], v), dot(rho, y[1], v)
    return isfinite(a) and isfinite(b) and a > 0 and b > 0


def leaf(x, orbit, step):
    f, v, lp0, k0 = orbit
    q, p, g, _ = x
    h = 0.5 * step
    p = p + h * g
    q = q + step * (v * p)
    lp, g = evaluate(f, q)
    p = p + h * g
    w = (lp - lp0) + (k0 - 0.5 * dot(p, p, v))
    y = (q, p, g, lp)
    alpha = 0 if not isfinite(w) else 1 if w >= 0 else exp(w)
    return (y, y, y, p, w, 1.0, alpha, 1, isfinite(w) and w >= -1000)


def rejected(a, b):
    return (*a[:6], a[6] + b[6], a[7] + b[7], False)


def merge(a, b, v, rng, back, outer):
    l, r = (b, a) if back else (a, b)
    peak = max(a[4], b[4])
    u, w = a[5] * exp(a[4] - peak), b[5] * exp(b[4] - peak)
    mass, t = u + w, 1 - rng.unit()
    den = u if outer else mass
    pick = b[2] if w >= den or t * den < w else a[2]
    rho = l[3] + r[3]
    ok = (forward(l[0], r[1], rho, v) and forward(l[0], r[0], l[3] + r[0][1], v)
          and forward(l[1], r[1], l[1][1] + r[3], v))
    return (l[0], r[1], pick, rho, peak, mass, a[6] + b[6], a[7] + b[7], ok)


def build(x, orbit, step, depth, rng, back):
    if depth == 0:
        return leaf(x, orbit, step)
    a = build(x, orbit, step, depth - 1, rng, back)
    if not a[8]:
        return a
    b = build(a[0] if back else a[1], orbit, step, depth - 1, rng, back)
    return merge(a, b, orbit[1], rng, back, False) if b[8] else rejected(a, b)


def transition(x, f, v, eps, rng):
    q, _, g, lp = x
    p = np.fromiter((rng.normal() / sqrt(v[i]) for i in range(8)), dtype=np.float64, count=8)
    orbit = (f, v, lp, 0.5 * dot(p, p, v))
    x = (q, p, g, lp)
    a = (x, x, x, p, 0.0, 1.0, 0.0, 0, True)
    for j in range(8):
        if not a[8]:
            break
        back = 1 - rng.unit() < 0.5
        b = build(a[0] if back else a[1], orbit, -eps if back else eps, j, rng, back)
        a = merge(a, b, v, rng, back, True) if b[8] else rejected(a, b)
    return a


def clamp(x, lo, hi):
    return min(hi, max(lo, x))


def chain(id, logistic):
    f, v = design(8, logistic), np.ones(8)
    q = np.full(8, (-0.6, -0.2, 0.2, 0.6)[id])
    lp, g = evaluate(f, q)
    x = (q, None, g, lp)
    rng = Rng(mix((1234 + GAMMA * (id + 1)) & MASK))
    draws, mean, m2 = np.empty((1000, 8)), np.zeros(8), np.zeros(8)
    eps, avg = 0.08, log(0.08)
    center, err = avg + 2.302585092994046, 0.0
    lo, hi, count, da = 75, 100, 0, 0
    for j in range(1500):
        tr = transition(x, f, v, eps, rng)
        x = tr[2]
        if j >= 500:
            draws[j - 500] = x[0]
            continue
        da += 1
        eta = 1 / (da + 10)
        err = (1 - eta) * err + eta * (0.8 - tr[6] / tr[7])
        z, w = clamp(center - (sqrt(da) / 0.05) * err, -20, 8), 1 / sqrt(da * sqrt(da))
        avg = w * z + (1 - w) * avg
        eps = exp(avg if j + 1 == 500 else z)
        if lo <= j < hi:
            count += 1
            delta = x[0] - mean
            mean += delta / count
            m2 += delta * (x[0] - mean)
            if j + 1 == hi:
                var = (count / (count + 5)) * (m2 / (count - 1)) + 0.005 / (count + 5)
                v = np.where(np.isfinite(var) & (var > 0), np.clip(var, 1e-8, 1e8), v)
                mean.fill(0)
                m2.fill(0)
                eps = exp(avg)
                avg = clamp(log(eps), -20, 8)
                center, err, count, da = avg + 2.302585092994046, 0, 0, 0
                span, lo = 2 * (hi - lo), hi
                hi = 450 if lo + 3 * span >= 450 else lo + span
    return draws, v, eps


def nuts(logistic, parallel):
    f = partial(chain, logistic=logistic)
    if parallel:
        with ProcessPoolExecutor(max_workers=4) as pool:
            rows = list(pool.map(f, range(4)))
    else:
        rows = list(map(f, range(4)))
    summary = full = BASE
    for draws, v, eps in rows:
        full = quant(eps, digest(v, digest(draws.reshape(-1), full)))
    draws = np.concatenate([x[0] for x in rows])
    mean, sd = np.mean(draws, axis=0), np.std(draws, axis=0)
    for m, v in zip(mean, sd):
        summary = quant(floor(4 * v + 0.5), quant(floor(4 * m + 0.5), summary))
    return summary, full


def advi():
    f, rng = design(D, True), Rng(671)
    idx = np.tril_indices(D)
    diag = np.arange(D)
    diag_ix = diag * (diag + 1) // 2 + diag + D
    x = np.zeros(D + len(idx[0]))
    m1, m2, hist, L = np.zeros_like(x), np.zeros_like(x), np.empty(600), np.zeros((D, D))
    x[diag_ix] = log(0.8)
    b1 = b2 = 1.0
    for k in range(600):
        L[idx] = x[D:]
        sd = np.exp(x[diag_ix])
        L[diag, diag] = sd
        grad, elbo = np.zeros_like(x), 0.0
        for sample in range(8):
            sign = 1.0 if sample % 2 == 0 else -1.0
            if sign > 0:
                eps = np.fromiter((rng.normal() for _ in range(D)), dtype=np.float64, count=D)
            lp, g = evaluate(f, x[:D] + sign * (L @ eps))
            elbo += 0.125 * lp
            grad[:D] += 0.125 * g
            h = (sign * (0.125 * g))[:, None] * eps
            h[diag, diag] *= sd
            grad[D:] += h[idx]
        hist[k] = (elbo + 1.4189385332046727 * D) + float(np.sum(x[diag_ix]))
        grad[diag_ix] += 1
        b1, b2 = b1 * 0.9, b2 * 0.999
        m1 = 0.9 * m1 + 0.1 * grad
        m2 = 0.999 * m2 + ((1.0 - 0.999) * grad) * grad
        x += 0.01 * ((m1 / (1 - b1)) / (np.sqrt(m2 / (1 - b2)) + 1e-8))
        x[diag_ix] = np.clip(x[diag_ix], -30, 30)
    L[idx] = x[D:]
    L[diag, diag] = np.exp(x[diag_ix])
    cov = L @ L.T
    return digest(hist, digest(cov.reshape(-1), digest(np.sqrt(cov.diagonal()), digest(x[:D], BASE))))


def quad(x):
    return (-0.5 * x) * x


def densities(q):
    x = float(q[0])
    y, a, b = quad(x * 0.25), quad(x + 4), quad(x - 4)
    prior = ((y + quad(float(q[1]))) + quad(float(q[2]))) + quad(float(q[3]))
    ll = (max(a, b) - 0.5568528194400547) + log(1 + exp(min(a, b) - max(a, b))) - y
    return prior, ll


def moments(ll, beta, previous, peak):
    w = np.exp((beta - previous) * (ll - peak))
    s, ss = np.cumsum(w)[-1], np.cumsum(w * w)[-1]
    return beta, s, s * s / ss, w


def smc():
    rng = Rng(229)
    x = np.fromiter((rng.normal() for _ in range(NP * 4)), dtype=np.float64, count=NP * 4).reshape(NP, 4)
    x[:, 0] *= 4
    prior, ll = np.array([densities(q) for q in x]).T.copy()
    rng = Rng(224)
    path, hist = [0.0], []
    beta = evidence = 0.0
    for _ in range(16):
        if beta == 1:
            break
        peak = float(np.max(ll))
        nxt, total, ess, raw = moments(ll, 1.0, beta, peak)
        if ess < 0.8 * NP:
            nxt, hi = beta, 1.0
            for _ in range(40):
                mid = 0.5 * (nxt + hi)
                if mid == nxt or mid == hi:
                    break
                b, s, e, w = moments(ll, mid, beta, peak)
                if e >= 0.8 * NP:
                    nxt, total, ess, raw = b, s, e, w
                else:
                    hi = mid
        delta, spacing = nxt - beta, total / NP
        if not delta > 0:
            raise ValueError("no positive temperature increment")
        evidence += delta * peak + log(spacing)
        beta = nxt
        path.append(beta)
        hist.append(ess)
        cdf = np.cumsum(raw)
        target = (np.arange(NP) + rng.unit()) * spacing
        idx = np.minimum(np.searchsorted(cdf, target, side="right"), np.searchsorted(cdf, total, side="left"))
        x, prior, ll = x[idx], prior[idx], ll[idx]
        for j in range(NP):
            for _ in range(3):
                q = x[j] + 1.35 * np.fromiter((rng.normal() for _ in range(4)), dtype=np.float64, count=4)
                p, l = densities(q)
                if (p - prior[j]) + beta * (l - ll[j]) > log(1 - rng.unit()):
                    x[j], prior[j], ll[j] = q, p, l
    if beta != 1:
        raise ValueError("temperature did not reach 1")
    return digest(hist, digest(path, quant(evidence, digest(x.reshape(-1), BASE))))


def main():
    w = argv[1]
    now = perf_counter_ns()
    if w in ("gauss1", "gauss4", "logit1", "logit4"):
        checksum, full = nuts(w.startswith("logit"), w.endswith("4"))
    elif w == "advi":
        checksum = full = advi()
    elif w == "smc":
        checksum = full = smc()
    else:
        raise ValueError("unknown workload")
    print(f"CHECK {checksum} {full} NS {perf_counter_ns() - now}")


if __name__ == "__main__":
    main()
