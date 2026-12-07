"""Float64 NumPy port of the same log-KKT, mass-action and Rosenbrock-Euler workloads."""
import math
import time

import numpy as np

ATOMS = np.array([[1, 0, 1, 0, 1, 0, 0, 0], [0, 2, 0, 2, 4, 0, 0, 3],
                  [1, 1, 2, 0, 0, 2, 0, 0], [0, 0, 0, 0, 0, 0, 2, 1]], dtype=np.float64)
FEED = np.array([1, .5, 0, 0, .25, .2, .5, 0], dtype=np.float64)
G0 = np.array([-2, -3, -4, 0, -2.8, -.1, .1, -1.2], dtype=np.float64)
LN_P0 = 11.512925464970229
R = 8.31446261815324


def residual(g, b, logp, z):
    if not np.all((-690 < z[:8]) & (z[:8] < 30)):
        return math.inf, None, None, None
    x = np.exp(z[:8])
    s = sum(x)
    f = np.concatenate((g + (z[:8] + (logp - math.log(s))) + ATOMS.T @ z[8:],
                        (ATOMS @ x - b) / b))
    return float(np.max(np.abs(f))), x, s, f


def equilibrium(i, out):
    total = sum(FEED)
    y = FEED / total
    b = ATOMS @ y
    t = 650 + (13 * i) % 501
    g = G0 + .0005 * (t - 900) * np.arange(-3, 5, dtype=np.float64)
    logp = math.log(90000 + 1000 * (i % 97)) - LN_P0
    z = np.concatenate((np.log(np.maximum(y, .125 / 8)), np.zeros(4)))
    j = np.zeros((12, 12))
    j[:8, 8:] = ATOMS.T
    for _ in range(181):
        err, x, s, f = residual(g, b, logp, z)
        if err < 2e-13:
            out[:] = x * total
            return
        j[:8, :8] = np.eye(8) - x / s
        j[8:, :8] = ATOMS * x / b[:, None]
        d = np.linalg.solve(j, -f)
        h = 1.
        for _ in range(48):
            nxt = z + h * d
            if residual(g, b, logp, nxt)[0] < err:
                z = nxt
                break
            h *= .5
        else:
            raise ArithmeticError('line search stalled')
    raise ArithmeticError('iteration limit')


def rows():
    for i in range(24):
        l, r = [0] * 12, [0] * 12
        l[i % 12] = r[(i + 1) % 12] = 1
        if i % 4:
            l[(i + 3) % 12] = r[(i + 7) % 12] = 1
        yield (l, r, i % 2, .25 + .0625 * (i + 1), 0 if i % 3 else .125, 50 * (i + 1))


RX = tuple(rows())
WGS = [([1, 1, 0, 0], [0, 0, 1, 1], True, 8, 0, 0)]
ROB = [([1, 0, 0], [0, 1, 0], False, .04, 0, 0), ([0, 1, 1], [1, 0, 1], False, 1e4, 0, 0),
       ([0, 2, 0], [0, 1, 1], False, 3e7, 0, 0)]


def mono(x, a, d, p):
    for j, e in enumerate(a):
        if j == d:
            if not e:
                return 0.
            p *= e
            e -= 1
        for _ in range(e):
            p *= x[j]
    return p


def kinetics(rx, t, g, x, progress, f, jac):
    f.fill(0.)
    jac.fill(0.)
    lt, rt = math.log(t), R * t
    for i, (l, r, reversible, a, beta, ea) in enumerate(rx):
        k = a if beta == 0 and ea == 0 else math.exp(math.log(a) + (beta * lt - ea / rt))
        nu = np.subtract(r, l, dtype=np.float64)
        rev = math.exp(float(nu @ g) - float(nu.sum()) * (LN_P0 - math.log(rt))) if reversible else 0.
        omega = k * (mono(x, l, -1, 1.) - (mono(x, r, -1, rev) if rev else 0.))
        progress[i] = omega
        f += nu * omega
        for c in range(len(x)):
            d = k * (mono(x, l, c, 1.) - (mono(x, r, c, rev) if rev else 0.))
            jac[:, c] += nu * d


GASES = (np.arange(12, dtype=np.float64) - 5) * .03125


def rates(i, out):
    x = [.125 + ((3 * i + 5 * j) % 64) * .015625 for j in range(12)]
    kinetics(RX, 500 + (11 * i) % 400, GASES, x, out[:24], out[24:36], out[36:].reshape(12, 12))


def reactor(i, out):
    even = i % 2 == 0
    n = 4 if even else 3
    h = .00001
    y = np.array([1 + (i % 7) * .03125, .75, 0, 0] if even else [1 + (i % 7) * .03125, 0, 0])
    g = np.array([.2, -.1, -.4, .3]) if even else np.zeros(3)
    f, a, w, eye = np.zeros(n), np.zeros((n, n)), np.zeros(3), np.eye(n)
    for _ in range(56):
        kinetics(WGS if even else ROB, 900 if even else 300, g, y, w, f, a)
        y += np.linalg.solve(eye - h * a, h * f)
        h *= 1.22
    out[:n] = y
    out[n:] = 0.


def digest(x):
    if not np.all(np.abs(x) < 1e8):
        raise ArithmeticError('nonfinite output')
    h = 2166136261
    words = np.trunc(100000 * x + np.where(x < 0., -.5, .5)).astype(np.int64)
    for q in words.flat:
        h = ((h ^ (int(q) & 0xffffffff)) * 16777619) & 0xffffffff
    return h


def main():
    a, b, d = np.zeros((500, 8)), np.zeros((5000, 180)), np.zeros((50, 4))
    equilibrium(0, a[0])
    rates(0, b[0])
    reactor(0, d[0])
    reactor(1, d[0])
    t0 = time.perf_counter_ns()
    for i, out in enumerate(a):
        equilibrium(i, out)
    t1 = time.perf_counter_ns()
    for i, out in enumerate(b):
        rates(i, out)
    t2 = time.perf_counter_ns()
    for i, out in enumerate(d):
        reactor(i, out)
    t3 = time.perf_counter_ns()
    print(t1 - t0, t2 - t1, t3 - t2, digest(a), digest(b), digest(d))


if __name__ == '__main__':
    main()
