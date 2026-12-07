"""Single-threaded NumPy/SciPy arm. DSYEV uses Householder then tridiagonal QR/QL."""
import sys
from time import perf_counter_ns

import numpy as np
from scipy.linalg import solve_triangular
from scipy.linalg.lapack import dsyev

AXIS = np.array([[0, 1, 2], [1, 0, 2], [2, 1, 0]], dtype=np.intp)
SIGN = np.array([[1, 1, 1], [1, -1, 1], [1, 1, -1]], dtype=np.float64)
BEND = [[1, 5, 7, 11], [2, 4, 8, 10]]
EK = np.array([[12, 6, -12, 6], [6, 4, -6, 2], [-12, -6, 12, -6], [6, 2, -6, 4]])
MT = np.array([[156, 22, 54, -13], [22, 4, 13, -3], [54, 13, 156, -22], [-13, -3, -22, 4]])
MR = np.array([[36, 3, -36, 3], [3, 4, -3, -1], [-36, -3, 36, -3], [3, -1, -3, 4]])
Q = np.array([0, -1/128, 1/256, 0, -1/1536, -1/768, 0, -1/128, 1/256, 0, 1/1536, 1/768])
BEND_SIGN = np.outer([1, -1, 1, -1], [1, -1, 1, -1])


def fixture(build):
    if build:
        return 384, 96, [(i, i + (1 << (2*j)), j) for i in range(64) for j in range(3)
                         if ((i >> (2*j)) & 3) != 3]
    return 126, 6, [(i, i+1, i % 3) for i in range(20)]


def local(mass):
    a = np.zeros((12, 12))
    for k, d, o in [(0, 1.875/3, 1.875/6) if mass else (0, 12, -12),
                    (3, 0.3125/3, 0.3125/6) if mass else (3, 0.525, -0.525)]:
        a[k, k] = a[k+6, k+6] = d
        a[k, k+6] = a[k+6, k] = o
    for i, idx in enumerate(BEND):
        z = (1.875/420)*MT + ([0.1875, 0.125][i]/30)*MR if mass else [1.2, 0.8][i]*EK
        a[np.ix_(idx, idx)] = z if i == 0 else z*BEND_SIGN
    return a


def transform(e):
    a, b, axis = e
    p = AXIS[axis]
    return np.concatenate((p + 6*a, p + 6*a + 3, p + 6*b, p + 6*b + 3)), np.tile(SIGN[axis], 4)


def assemble(model, mass, load=None):
    n, _, members = model
    a = np.zeros((n, n))
    for e in members:
        idx, s = transform(e)
        a[np.ix_(idx, idx)] += local(mass) * s[:, None] * s[None, :]
        if load is not None:
            load[idx] += Q*s
    return a


def solve(l, f):
    y = solve_triangular(l, f, lower=True, check_finite=False)
    return solve_triangular(l, y, lower=True, trans='T', check_finite=False)


def static(model):
    n, fix, members = model
    f = np.zeros(n)
    f[fix:] = (np.arange(fix, n) % 11 - 5) / 128
    k = assemble(model, False, f)
    u, p = np.zeros(n), np.zeros(n)
    u[fix:] = solve(np.linalg.cholesky(k[fix:, fix:]), f[fix:])
    p[:fix] = k[:fix, :] @ u - f[:fix]
    end = np.empty((len(members), 12))
    for i, e in enumerate(members):
        idx, s = transform(e)
        end[i] = local(False) @ (s*u[idx]) - Q
    return np.concatenate((u, p, end.ravel()))


def operators(model):
    fix = model[1]
    return assemble(model, False)[fix:, fix:].copy(), assemble(model, True)[fix:, fix:].copy()


def inertia(mass):
    direction = np.zeros(mass.shape[0])
    direction[::6] = 1
    return mass @ direction


def modal(model):
    k, mass = operators(model)
    elastic = np.linalg.cholesky(k)
    if np.any(np.diag(elastic) <= 1e-7 * np.sqrt(np.diag(k))):
        raise ArithmeticError('elastic mechanism')
    l = np.linalg.cholesky(mass)
    x = solve_triangular(l, k, lower=True, check_finite=False)
    a = solve_triangular(l, x.T, lower=True, check_finite=False).T
    a = np.asfortranarray(0.5*(a+a.T))
    d, q, rc = dsyev(a, compute_v=1, lower=1, overwrite_a=1)
    if rc or not np.all(d > 0):
        raise ArithmeticError('modal eigensolve failed')
    phi = solve_triangular(l, q, lower=True, trans='T', check_finite=False)
    mr = inertia(mass)
    return np.concatenate((np.sqrt(d), ((mr @ phi)**2)/np.sum(mr[::6])))


def dynamic_inputs(model):
    k, mass = operators(model)
    mr = inertia(mass)
    force = ((np.arange(501)*17 % 41 - 20)[:, None]/2048) * mr[None, :]
    return k, mass, force


def dynamic(inputs):
    k, mass, force = inputs
    dt = 0.01
    bu, bv = 0.25*dt*dt, 0.5*dt
    c = 0.015*mass + 0.0002*k
    l0, l = np.linalg.cholesky(mass), np.linalg.cholesky(mass+(bv*c+bu*k))
    out = np.zeros((3, *force.shape))
    u, v, a = out
    a[0] = solve(l0, force[0])
    for i in range(1, len(u)):
        up, vp = (u[i-1]+dt*v[i-1])+bu*a[i-1], v[i-1]+bv*a[i-1]
        ai = solve(l, (force[i]-k@up)-c@vp)
        u[i], v[i], a[i] = up+bu*ai, vp+bv*ai, ai
    return out.ravel()


def digest(x, scale):
    lanes = np.floor(scale*x + 0.5)
    if not np.all(np.isfinite(lanes) & (np.abs(lanes) <= 2147483647)):
        raise ArithmeticError('nonrepresentable checksum lane')
    h = 2166136261
    for k in lanes.astype(np.int32).tolist():
        h = ((h ^ k) * 16777619) & 0xffffffff
    return h


def main():
    mode = sys.argv[1]
    work, scale = {"static": (static, 1048576), "modal": (modal, 65536), "dynamic": (dynamic, 262144)}[mode]
    args = fixture(mode == "static")
    if mode == "dynamic":
        args = dynamic_inputs(args)
    work(args)
    t = perf_counter_ns()
    out = work(args)
    ns = perf_counter_ns() - t
    print(f"CHECK {digest(out, scale)} {out.size} {ns}")


if __name__ == '__main__':
    main()
