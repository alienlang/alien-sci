"""NumPy baseline using identical pivoted eliminations, not a different LAPACK algorithm."""
from math import cos, sin
from time import perf_counter_ns

import numpy as np

N, M, R, SEED = 64, 100, 63, 2166136261


def mix(h, q):
    return ((h ^ (q & 0xFFFFFFFF)) * 16777619) & 0xFFFFFFFF


def digest(h, x):
    values = np.ascontiguousarray(x).view(np.float64).ravel() * 10000000.0
    q = (values + np.where(values < 0, -0.5, 0.5)).astype(np.int32)
    for v in q:
        h = mix(h, int(v))
    return h


def fixture(skip):
    f, t, branches = [], [], []
    for i in range(M):
        if i == skip:
            continue
        a = i if i < N else (i * 7) % N
        f.append(a)
        t.append((a + (1 if i < N else 13 + i % 7)) % N)
        branches.append((.01 + .001 * (i % 5), .11 + .01 * (i % 7), .001 * (1 + i % 4),
                         1.02 if i % 19 == 0 else 1., .015 if i % 23 == 0 else 0.))
    return np.asarray(f, dtype=np.intp), np.asarray(t, dtype=np.intp), branches


def ybus(f, t, branches, ground):
    y = np.zeros((N, N), dtype=np.complex128)
    if ground:
        np.fill_diagonal(y, complex(.2, -.8))
    for i, (r, x, bc, tap, shift) in enumerate(branches):
        m = max(abs(r), abs(x))
        u, v = r / m, x / m
        d = u*u + v*v
        g, b = (u / d) / m, (-v / d) / m
        bt, cs, sn = b + .5*bc, cos(shift)/tap, sin(shift)/tap
        gc, bc0, gs, bs = g*cs, b*cs, g*sn, b*sn
        a, z = f[i], t[i]
        y[a, a] += complex((g/tap)/tap, (bt/tap)/tap)
        y[a, z] += complex(bs-gc, -(bc0+gs))
        y[z, a] += complex(-(gc+bs), gs-bc0)
        y[z, z] += complex(g, bt)
    return y


def solve(a, b):
    """Partial pivoting on [A|B], followed by back substitution for each RHS."""
    n, m = b.shape
    u = np.concatenate((a, b), axis=1)
    scales = np.max(np.abs(a), axis=0)
    for k in range(n):
        p = k + np.argmax(np.abs(u[k:, k]))
        den = u[p, k]
        if not np.isfinite(den) or abs(den) <= 1e-15 * scales[k]:
            raise ValueError('singular real matrix')
        if p != k:
            u[[k, p], k:] = u[[p, k], k:]
        factors = u[k+1:, k] / den
        u[k+1:, k+1:] -= factors[:, None] * u[k, k+1:]
    x = np.zeros((n, m))
    for i in range(n-1, -1, -1):
        x[i] = (u[i, n:] - u[i, i+1:n] @ x[i+1:]) / u[i, i]
    return x


def powers(y, v):
    z = v[N:] * (np.cos(v[:N]) + 1.j*np.sin(v[:N]))
    s = z * np.conjugate(y @ z)
    return z, np.concatenate((s.real, s.imag))


def jacobian(y, v, z, s, idx):
    i = idx % N
    qr = idx >= N
    adm = y[i[:, None], i]
    diag = i[:, None] == i
    w = z[i, None] * z[i].conjugate()
    p = w.real*adm.real + w.imag*adm.imag
    q = w.imag*adm.real - w.real*adm.imag
    vm = v[N+i]
    h = np.where(diag, -s[N+i, None] - adm.imag*vm[:, None]**2, q)
    a = np.where(diag, s[i, None]/vm[:, None] + adm.real*vm[:, None], p/vm)
    b = np.where(diag, s[i, None] - adm.real*vm[:, None]**2, -p)
    l = np.where(diag, s[N+i, None]/vm[:, None] - adm.imag*vm[:, None], q/vm)
    return np.where(qr[:, None], np.where(qr, l, b), np.where(qr, a, h))


def nr_case(h, scenario):
    y = ybus(*fixture(N+scenario), False)
    i = np.arange(N, dtype=np.intp)
    pq = i % 13 != 0
    idx = np.concatenate((i[1:], N+i[pq]))
    p = .006 * (1+(i*7+scenario*3)%13)
    target = np.concatenate((np.where(i == 0, 0, np.where(pq, -p, .08)), np.where(pq, -.35*p, 0)))
    v = np.concatenate((np.zeros(N), np.where(i == 0, 1.03, np.where(pq, 1., 1.01))))
    for _ in range(25):
        z, s = powers(y, v)
        err = target[idx] - s[idx]
        old = np.max(np.abs(err))
        if old <= 7e-13:
            return digest(digest(h, v), s)
        step = solve(jacobian(y, v, z, s, idx), err[:, None])[:, 0]
        scale = 1.
        for _ in range(14):
            w = v.copy()
            w[idx] += scale * step
            if np.min(w[N:]) > 1e-8:
                _, su = powers(y, w)
                if np.max(np.abs(target[idx]-su[idx])) < old:
                    v = w
                    break
            scale *= .5
        else:
            raise ValueError('Newton step failed')
    raise ValueError('Newton did not converge')


def ac_run():
    h = SEED
    for i in range(20):
        h = nr_case(h, i)
    return h


def root(p, i):
    while p[i] != i:
        i = p[i]
    return i


def connected(f, t, skip):
    p, left = list(range(N)), N
    for i, (a, b) in enumerate(zip(f, t)):
        if i != skip:
            x, y = root(p, a), root(p, b)
            if x != y:
                p[max(x,y)] = min(x,y)
                left -= 1
                if left == 1:
                    return True
    return False


def dc_run():
    f, t, br = fixture(-1)
    coef = np.array([(1/x)/tap for _, x, _, tap, _ in br])
    a = np.zeros((N, N))
    for i in range(M):
        x, y, k = f[i], t[i], coef[i]
        a[x,x] += k
        a[y,y] += k
        a[x,y] -= k
        a[y,x] -= k
    inv = np.zeros((N, N))
    inv[1:,1:] = solve(a[1:,1:], np.eye(R))
    h = coef[:,None] * (inv[f] - inv[t])
    l = np.zeros((M, M))
    bridge = np.zeros(M, dtype=np.int32)
    for j in range(M):
        if not connected(f,t,j):
            bridge[j] = 1
            continue
        d = h[:,f[j]] - h[:,t[j]]
        den = 1. - d[j]
        if abs(den) <= 1e-14:
            raise ValueError('singular contingency')
        l[:,j] = d / den
        l[j,j] = -1.
    out = digest(digest(SEED, h), l)
    for flag in bridge:
        out = mix(out, int(flag))
    return out


def zabs(z):
    return np.maximum(np.abs(z.real), np.abs(z.imag))


def zdiv(a, b):
    s = zabs(b)
    u, v, x, y = b.real/s, b.imag/s, a.real/s, a.imag/s
    den = u*u + v*v
    return (x*u+y*v)/den + 1.j*((y*u-x*v)/den)


def inverse(a):
    """Gauss-Jordan elimination, using the maximum complex component as pivot score."""
    u = np.concatenate((a, np.eye(N, dtype=np.complex128)), axis=1)
    scales = np.max(zabs(a), axis=0)
    for k in range(N):
        p = k + np.argmax(zabs(u[k:,k]))
        den = u[p,k]
        if not np.isfinite(den) or zabs(den) <= 1e-15*scales[k]:
            raise ValueError('singular sequence system')
        if p != k:
            u[[p,k],k:] = u[[k,p],k:]
        u[k,k+1:] = zdiv(u[k,k+1:], den)
        u[:k,k+1:] -= u[:k,k,None] * u[k,k+1:]
        u[k+1:,k+1:] -= u[k+1:,k,None] * u[k,k+1:]
    return u[:,N:]


def phase(a, b, c):
    bc, d = b+c, b-c
    h = a-.5*bc
    j = -.86602540378443864676j*d
    return np.stack((a+bc, h+j, h-j), axis=-1)


def fault(h, z0, z1, z2, p, j, slg):
    zf = complex(.015,.02)
    den = (z0[j,j]+z1[j,j]) + (z2[j,j]+3*zf) if slg else z1[j,j]+zf
    i1 = zdiv(p[j], den)
    i0 = i1 if slg else 0.j
    cur = phase(i0, i1, i0)
    v = phase(z0[:,j]*(-i0), p-z1[:,j]*i1, z2[:,j]*(-i0))
    return digest(digest(h, cur), v)


def sc_run():
    y = ybus(*fixture(-1), True)
    z0, z1, z2 = inverse(y*.68), inverse(y), inverse(y*.88)
    i = np.arange(N)
    p = 1+.0005*(i%9) + 1.j*(.003*(i%5)-.005)
    h = digest(digest(digest(SEED, z0), z1), z2)
    for j in range(N):
        h = fault(h, z0, z1, z2, p, j, True)
        h = fault(h, z0, z1, z2, p, j, False)
    return h


if __name__ == '__main__':
    ac_run(); dc_run(); sc_run()
    t0 = perf_counter_ns(); a = ac_run(); t1 = perf_counter_ns()
    b = dc_run(); t2 = perf_counter_ns(); c = sc_run(); t3 = perf_counter_ns()
    print(t1-t0, t2-t1, t3-t2, a, b, c)
