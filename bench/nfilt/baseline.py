"""NumPy baseline for the same binary64 nonlinear filtering work and fixtures."""
import sys
from time import perf_counter_ns

import numpy as np

PI = 3.141592653589793
TWO_PI = 6.283185307179586
LOG_2PI = 1.8378770664093453


def noise(t, j):
    return (73 * t + 31 * j) % 91 - 45


def wrap(x):
    return np.where(x >= PI, x - TWO_PI, np.where(x < -PI, x + TWO_PI, x))


def sym(x):
    return 0.5 * x + 0.5 * x.T


def solve(l, b):
    return np.linalg.solve(l.T, np.linalg.solve(l, b.T)).T


def likelihood(d, l):
    u = np.linalg.solve(l, d)
    return -0.5 * (d.size * LOG_2PI + (2 * np.log(np.diag(l)).sum() + u @ u))


def radar_f(x):
    return np.concatenate(((0.997 * x[..., :3] + 0.1 * x[..., 3:])
                            + np.array([0.12, 0.04, 0.025]), 0.96 * x[..., 3:]), axis=-1)


def radar_h(x):
    a, b, c = x[..., 0], x[..., 1], x[..., 2]
    xy = a * a + b * b
    return np.stack((np.sqrt(xy + c * c), np.arctan2(b, a), np.arctan2(c, np.sqrt(xy))), axis=-1)


def radar_diff(a, b):
    y = a - b
    y[..., 1:] = wrap(y[..., 1:])
    return y


def radar_fixture():
    x = np.array([30.0, 11.0, 7.0, 0.28, -0.12, 0.06])
    y = np.zeros((2000, 3))
    sc = np.array([0.001, 0.00006, 0.00006])
    for t in range(len(y)):
        x = radar_f(x)
        y[t] = radar_h(x) + sc * noise(t, np.arange(3))
    return (y,)


def rank(l, v, sign):
    for j, a in enumerate(v):
        if a != 0.0:
            d = l[j, j]
            if sign < 0:
                assert abs(a) < d
                r = np.sqrt(d - abs(a)) * (np.sqrt(d) * np.sqrt(1 + abs(a) / d))
            else:
                r = np.hypot(d, a)
            c, s = d / r, a / r
            l[j, j] = r
            z = l[j+1:, j].copy()
            l[j+1:, j] = c * z + sign * s * v[j+1:]
            v[j+1:] = c * v[j+1:] - s * z


def transform(x, l, rn, f, diff):
    n = len(x)
    scale = 0.25 * n
    gamma, w, w0 = np.sqrt(scale), 0.5 / scale, -0.25
    points = np.zeros((2 * n + 1, n))
    points[0] = x
    points[1::2] = x + gamma * l.T
    points[2::2] = x - gamma * l.T
    a = points - x
    y = f(points)
    anchor = y[0].copy()
    mean = anchor + w * (diff(y[1::2], anchor) + diff(y[2::2], anchor)).sum(axis=0)
    d = diff(y, mean)
    # LAPACK reduced QR is the Householder factorization of the same weighted rows.
    rr = np.linalg.qr(np.vstack((rn.T, np.sqrt(w) * d[1:])), mode="r")
    root = (np.sign(np.diag(rr))[:, None] * rr).T.copy()
    rank(root, np.sqrt(abs(w0)) * d[0], -1.0)
    cross = w * (a[1:].T @ d[1:]) + w0 * np.outer(a[0], d[0])
    return mean, root, cross


def radar_work(ys):
    x = np.array([30.25, 11.0, 7.0, 0.28, -0.12, 0.06])
    l = np.eye(6) * np.sqrt(0.2)
    q = np.eye(6) * 0.02
    r = np.diag([0.125, 0.005, 0.005])
    xs, ls, preds = [], [], []
    ll = []
    for obs in ys:
        xp, lp, cp = transform(x, l, q, radar_f, np.subtract)
        y, ly, c = transform(xp, lp, r, radar_h, radar_diff)
        d = radar_diff(obs, y)
        gain = solve(ly, c)
        x = xp + gain @ d
        l = lp.copy()
        for ci in (gain @ ly).T:
            rank(l, ci.copy(), -1.0)
        xs.append(x)
        ls.append(l)
        preds.append((xp, lp, cp))
        ll.append(likelihood(d, ly))
    smooth = np.empty(len(ys))
    smooth[-1] = x[2]
    for t in range(len(ys) - 2, -1, -1):
        xp, lp, c = preds[t+1]
        gain = solve(lp, c)
        x = xs[t] + gain @ (x - xp)
        lf = ls[t]
        l = np.linalg.cholesky(sym(lf @ lf.T + (gain @ (l @ l.T - lp @ lp.T)) @ gain.T))
        smooth[t] = x[2]
    return [sum(x[0] for x in xs), sum(l[0, 0] ** 2 for l in ls), sum(ll), sum(smooth)]


def pf_f(x, z):
    return np.concatenate(((x[..., :2] + 0.25 * x[..., 2:]) + 0.045 * z[..., :2],
                           0.98 * x[..., 2:] + 0.025 * z[..., 2:]), axis=-1)


def pf_h(x):
    return np.stack((np.arctan2(x[..., 1], x[..., 0]), np.arctan2(x[..., 1] - 3.0, x[..., 0] - 24.0)), axis=-1)


def pf_fixture():
    x = np.array([12.0, -4.0, 0.12, 0.18])
    flat = x + 0.01 * ((29 * np.arange(8000)[:, None] + 31 * np.arange(4)) % 101 - 50)
    y = np.zeros((100, 2))
    for t in range(len(y)):
        x = pf_f(x, np.zeros(4))
        y[t] = pf_h(x) + 0.0005 * noise(t, np.arange(2))
    return y, flat


def uniforms(s):
    # Multiplication and shifts are lane-wise native unsigned 64-bit operations.
    z = (s ^ (s >> 30)) * np.uint64(0xbf58476d1ce4e5b9)
    z = (z ^ (z >> 27)) * np.uint64(0x94d049bb133111eb)
    return ((z ^ (z >> 31)) >> 11).astype(np.float64) / 9007199254740992.0


def pf_work(ys, bank):
    n = len(bank)
    s = 7654
    gamma = 0x9e3779b97f4a7c15
    mask = (1 << 64) - 1
    strides = np.uint64(gamma) * np.arange(1, 8 * n + 1, dtype=np.uint64)
    index = np.arange(n, dtype=np.float64)
    ulog = -np.log(n)
    lw = np.full(n, ulog)
    out = np.zeros(4)
    for y in ys:
        v = (1.0 - uniforms(np.uint64(s) + strides)).reshape(n, 4, 2)
        s = (s + gamma * 8 * n) & mask
        z = np.sqrt(-2.0 * np.log(v[..., 0])) * np.cos(TWO_PI * v[..., 1])
        bank = pf_f(bank, z)
        d = wrap(y - pf_h(bank))
        ell = 4.153587480698636 - 200.0 * (d[:, 0] * d[:, 0] + d[:, 1] * d[:, 1])
        anchor = ell.max()
        lw += ell - anchor
        peak = lw.max()
        w = np.exp(lw - peak)
        mass = w.sum()
        ess = mass * mass / (w @ w)
        lm = np.log(mass)
        lw = (lw - peak) - lm
        w = np.exp(lw)
        mean = w @ bank
        delta = bank - mean
        cov = (w[:, None] * delta).T @ delta
        out += [mean[0], cov[0, 0], anchor + (peak + lm), ess / n]
        if ess < 0.65 * n:
            s = (s + gamma) & mask
            u = uniforms(np.array([s], dtype=np.uint64))[0]
            picks = np.searchsorted(np.cumsum(w), w.sum() * ((index + u) / n), side="right")
            bank = bank[np.minimum(picks, n - 1)]
            lw.fill(ulog)
    return out


def imm_matrix(kind):
    ct, ca = kind == 2, kind == 1
    sn, cs = (np.sin(0.045), np.cos(0.045)) if ct else (0.0, 1.0)
    a, b = (sn / 0.18, (1.0 - cs) / 0.18) if ct else (0.25, 0.0)
    return np.array([[1, 0, a, -b, 0.03125 * ca], [0, 1, b, a, 0.015625 * ca],
                     [0, 0, cs, -sn, 0.25 * ca], [0, 0, sn, cs, 0.125 * ca],
                     [0, 0, 0, 0, 0.998 if ca else 0.98]])


def imm_fixture():
    x = np.array([12.0, -4.0, 0.8, 0.35, 0.08])
    fs = np.stack([imm_matrix(j) for j in range(3)])
    y = np.zeros((2000, 2))
    for t in range(len(y)):
        x = fs[(t % 180) // 60] @ x
        y[t] = x[:2] + 0.002 * noise(t, np.arange(2))
    return y, fs


def lse(v):
    a = np.max(v)
    z = np.log(np.exp(v - a).sum())
    return (v - a) - z, a + z


def mix(x, p, w):
    mean = w @ x
    d = x - mean
    cov = np.einsum("i,ijk->jk", w, p) + (w[:, None] * d).T @ d
    return mean, sym(cov)


def imm_work(ys, fs):
    x = np.tile([12.0, -4.0, 0.8, 0.35, 0.08], (3, 1))
    p = np.tile(np.eye(5) * 0.1, (3, 1, 1))
    mu = np.full(3, np.log(1.0 / 3.0))
    pi = np.log(np.eye(3) * 0.988 + 0.004)
    q, r = np.eye(5) * 0.0004, np.eye(2) * 0.04
    h = np.eye(5)[:2]
    eye = np.eye(5)
    out = np.zeros(4)
    v, cv, prior, ll = x.copy(), p.copy(), mu.copy(), np.zeros(3)
    for obs in ys:
        for j, f in enumerate(fs):
            w, prior[j] = lse(mu + pi[:, j])
            mx, mp = mix(x, p, np.exp(w))
            xp, pp = f @ mx, sym((f @ mp) @ f.T + q)
            d = obs - xp[:2]
            ly = np.linalg.cholesky(pp[:2, :2] + r)
            k = solve(ly, pp[:, :2])
            a = eye - k @ h
            v[j] = xp + k @ d
            cv[j] = sym((a @ pp) @ a.T + (k @ r) @ k.T)
            ll[j] = likelihood(d, ly)
        anchor = ll.max()
        mu, z = lse(prior + (ll - anchor))
        w = np.exp(mu)
        mean, cov = mix(v, cv, w)
        out += [mean[0], cov[0, 0], anchor + z, w[2]]
        x[:], p[:] = v, cv
    return out


def quant(x):
    return ":".join(str(int(v * 100000.0 + (-0.5 if v < 0 else 0.5))) for v in x)


def main():
    fixture, work = {"ukf": (radar_fixture, radar_work), "pf": (pf_fixture, pf_work),
                     "imm": (imm_fixture, imm_work)}[sys.argv[1]]
    data = fixture()
    warm = quant(work(*data))
    t0 = perf_counter_ns()
    result = work(*data)
    elapsed = (perf_counter_ns() - t0) / 1e6
    check = quant(result)
    assert check == warm
    print(f"CHECK {check} {elapsed:.9f}")


if __name__ == "__main__":
    main()
