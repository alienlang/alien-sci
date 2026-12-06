"""NumPy reference: vectorized Aberth and nodal collocation, plus scalar brackets."""
import math
import sys
import numpy as np


def bins(x):
    return (np.sign(x) * np.floor(np.abs(x) * 1e8 + .5)).astype(np.int64)


def real():
    def f(x):
        return math.sin(100*x) + .3*math.cos(37*x) - .1*x

    roots = []
    a, v = -1., f(-1.)
    for i in range(1, 513):
        b = i / 256. - 1.
        w = f(b)
        if (v < 0) != (w < 0):
            lo, hi = a, b
            for _ in range(48):
                m = (lo + hi) * .5
                if (f(m) < 0) == (v < 0):
                    lo = m
                else:
                    hi = m
            roots.append((lo + hi) * .5)
        a, v = b, w
    assert len(roots) == 63
    return int(np.arange(1, 64) @ bins(roots))


def complex_roots():
    n = 64
    c = np.zeros(n+1, dtype=np.complex128)
    c[0], c[17], c[n] = -.8-.3j, .05+.04j, 1.
    z = abs(c[0])**(1/n) * np.exp(1j*(.89 + 2*np.pi*np.arange(n)/n))
    for _ in range(40):
        p, d = np.ones(n, dtype=z.dtype), np.zeros(n, dtype=z.dtype)
        for a in c[-2::-1]:
            d = d*z + p
            p = p*z + a
        diff = z[:, None] - z[None, :]
        np.fill_diagonal(diff, np.inf)
        delta = p / (d - p * (1./diff).sum(axis=1))
        z -= delta
        if np.max(np.abs(delta)) < 2e-15:
            break
    assert np.max(np.abs(np.polynomial.polynomial.polyval(z, c))) < 1e-12
    z.sort()
    return int(np.arange(1, 65) @ (2*bins(z.real) + 3*bins(z.imag)))


def collocation():
    n = 96
    i = np.arange(n+1)
    x = np.cos(np.pi*i/n)
    c = (-1.)**i
    c[[0, -1]] *= 2.
    dx = x[:, None] - x[None, :]
    np.fill_diagonal(dx, np.inf)
    d = (c[:, None] / c[None, :]) / dx
    np.fill_diagonal(d, -d.sum(axis=1))
    d2 = 2.*d*(d.diagonal()[:, None] - 1./dx)
    np.fill_diagonal(d2, 0.)
    np.fill_diagonal(d2, -d2.sum(axis=1))
    a = (1.+x*x)[:, None]*d2 + (2.*x)[:, None]*d - np.eye(n+1)
    b = (x*x+2.*x)*np.exp(x)
    a[[0, -1]] = 0.
    a[0, 0] = a[-1, -1] = 1.
    b[[0, -1]] = np.exp(x[[0, -1]])
    u = np.linalg.solve(a, b)
    assert np.max(np.abs(u-np.exp(x))) < 1e-8
    return int((i+1) @ bins(u))


if __name__ == '__main__':
    f, reps = {'real': (real, 10), 'complex': (complex_roots, 50), 'bvp': (collocation, 50)}[sys.argv[1]]
    print('CHECK', sum(f() for _ in range(reps)))
