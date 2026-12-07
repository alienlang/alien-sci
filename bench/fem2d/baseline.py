"""Independent NumPy FEM/PCG baseline, plus the live SciPy mixed-boundary oracle."""
import json
import math
import sys
import time

import numpy as np

Q = (
    (1 / 3, 1 / 3, 0.1125),
    (0.47014206410511509, 0.47014206410511509, 0.06619707639425309),
    (0.05971587178976982, 0.47014206410511509, 0.06619707639425309),
    (0.47014206410511509, 0.05971587178976982, 0.06619707639425309),
    (0.10128650732345634, 0.10128650732345634, 0.062969590272413576),
    (0.79742698535308732, 0.10128650732345634, 0.062969590272413576),
    (0.10128650732345634, 0.79742698535308732, 0.062969590272413576),
)
T = (0.11270166537925831, 0.5, 0.88729833462074169)
W = (5 / 18, 4 / 9, 5 / 18)


def grid(nx, ny, p2, x1=1., y0=0.):
    """Keep row-major corners and first-incidence midpoint numbering."""
    a = np.arange((nx + 1) * (ny + 1), dtype=np.int32)
    n0 = len(a)
    xy = np.stack((a % (nx + 1) / nx * x1, a // (nx + 1) / ny + y0), axis=1)
    b = a[(a % (nx + 1) < nx) & (a // (nx + 1) < ny)]
    c = b + nx + 1
    tri = np.stack((b, b+1, c+1, b, c+1, c), axis=1).reshape(-1, 3)
    if not p2:
        return xy, tri
    u, v = tri.ravel(), np.roll(tri, -1, axis=1).ravel()
    lo, delta = np.minimum(u, v), np.abs(u-v)
    key = lo + n0 * np.where(delta == 1, 0, np.where(delta == nx+1, 1, 2))
    idx = np.arange(len(key), dtype=np.int32)
    first = np.full(3*n0, len(key), dtype=np.int32)
    np.minimum.at(first, key, idx)
    add = first[key] == idx
    ids = np.zeros(3*n0, dtype=np.int32)
    ids[key[add]] = n0 + np.arange(np.count_nonzero(add), dtype=np.int32)
    return np.vstack((xy, 0.5*(xy[u[add]]+xy[v[add]]))), np.column_stack((tri, ids[key].reshape(-1, 3)))


def geom(xy, tri):
    a, b, c = (xy[tri[:, k]] for k in range(3))
    ax, ay = (b-a).T
    bx, by = (c-a).T
    det = ax*by-ay*bx
    if not (det > 0).all():
        raise ValueError('nonpositive element')
    return a, b-a, c-a, det, np.stack((ay-by, by, -ay), 1)/det[:, None], np.stack((bx-ax, -bx, ax), 1)/det[:, None]


def basis(r, s, gx, gy, p2):
    l = np.array([1-(r+s), r, s]); nxt = [1, 2, 0]
    if not p2:
        return l, gx, gy
    phi = np.r_[l*(2*l-1), 4*(l*l[nxt])]
    d = lambda g: np.column_stack(((4*l-1)*g, 4*(l[nxt]*g+l*g[:, nxt])))
    return phi, d(gx), d(gy)


def blocks(xy, tri, p2, elastic):
    _, _, _, det, gx, gy = geom(xy, tri)
    w = 6 if p2 or elastic else 3
    a, b = np.zeros((len(tri), w, w)), np.zeros((len(tri), w))
    if elastic:
        e, nu = 1000., 0.3
        d, mu = e/((1+nu)*(1-nu)), 0.5*e/(1+nu)
        g = (gx, gy)
        for i in range(6):
            for j in range(i, 6):
                p, q = i % 2, j % 2
                u = g[p][:, i//2]*g[q][:, j//2]
                v = g[1-p][:, i//2]*g[1-q][:, j//2]
                a[:, i, j] = a[:, j, i] = 0.5*det*((d if p == q else d*nu)*u+mu*v)
    else:
        k = np.zeros_like(det)
        for r, s, q in Q:
            weight = det*q
            phi, x, y = basis(r, s, gx, gy, p2)
            b += weight[:, None]*phi
            if p2:
                a += weight[:, None, None]*(x[:, :, None]*x[:, None, :]+y[:, :, None]*y[:, None, :])
            else:
                k += weight
        if not p2:
            a = k[:, None, None]*(gx[:, :, None]*gx[:, None, :]+gy[:, :, None]*gy[:, None, :])
    return a, b


def edge_nodes(xy, tri, x1, y0, y1):
    u, v = tri[:, :3].ravel(), np.roll(tri[:, :3], -1, axis=1).ravel()
    ax, ay = xy[u].T; bx, by = xy[v].T
    mask = ((ax == bx) & ((ax == 0) | (ax == x1))) | ((ay == by) & ((ay == y0) | (ay == y1)))
    mid = tri[:, 3:].ravel()[mask] if tri.shape[1] == 6 else None
    return u[mask], v[mask], mid


def counting(keys, n):
    counts = np.bincount(keys, minlength=n)
    starts = np.empty(n, dtype=np.int32); starts[0] = 0
    np.cumsum(counts[:-1], out=starts[1:])
    perm = np.empty(len(keys), dtype=np.int32)
    p, c = memoryview(perm), memoryview(starts)
    for i, k in enumerate(memoryview(keys)):
        j = c[k]; p[j] = i; c[k] = j+1
    return perm


def compress(rows, cols, data, fixed, rhs):
    n = len(rhs)
    p = counting(cols, n)
    p = p[counting(rows[p], n)]
    i, j, v = rows[p], cols[p], data[p]
    start = np.r_[0, np.flatnonzero((i[1:] != i[:-1]) | (j[1:] != j[:-1])) + 1]
    i, j, v = i[start], j[start], np.add.reduceat(v, start)
    keep = (i == j) | (~fixed[i] & ~fixed[j] & (v != 0.))
    i, j, v = i[keep], j[keep].astype(np.int32), v[keep]
    v[fixed[i]] = 1.
    rhs[fixed] = 0.
    ptr = np.empty(n+1, dtype=np.int32); ptr[0] = 0
    np.cumsum(np.bincount(i, minlength=n), out=ptr[1:])
    diag = np.flatnonzero(i == j).astype(np.int32)
    if len(diag) != n or not (v[diag] > 0).all():
        raise ValueError('invalid diagonal')
    return ptr, j, diag, v, rhs


def assemble(work):
    p2, elastic = work == 'p2', work == 'elastic'
    nx = 64 if p2 or elastic else 128; ny = 32 if elastic else nx
    x1, y0, y1, d = (4., -0.5, 0.5, 2) if elastic else (1., 0., 1., 1)
    xy, tri = grid(nx, ny, p2, x1, y0)
    a, b = blocks(xy, tri, p2, elastic)
    ids = (d*tri[:, :, None]+np.arange(d, dtype=np.int64)).reshape(len(tri), -1)
    u, v, mid = edge_nodes(xy, tri, x1, y0, y1)
    edges = np.column_stack((u, v, mid)) if p2 else np.column_stack((u, v))
    eid = (d*edges[:, :, None]+np.arange(d, dtype=np.int64)).reshape(len(edges), -1)
    w, ew = ids.shape[1], eid.shape[1]
    rows = np.r_[np.repeat(ids, w, axis=1).ravel(), np.repeat(eid, ew, axis=1).ravel()]
    cols = np.r_[np.tile(ids, (1, w)).ravel(), np.tile(eid, (1, ew)).ravel()]
    data = np.r_[a.ravel(), np.zeros(len(eid)*ew*ew)]
    n = len(xy)*d
    rhs = np.bincount(ids.ravel(), weights=b.ravel(), minlength=n)
    fixed = xy[:, 0] == 0
    if elastic:
        right = (xy[u, 0] == x1) & (xy[v, 0] == x1)
        uu, vv = u[right], v[right]; y = xy[uu, 1]; dy = xy[vv, 1]-y
        b0, b1 = np.zeros_like(y), np.zeros_like(y)
        for t, w in zip(T, W):
            yy = y+t*dy; h = -6*(0.25-yy*yy); wt = np.abs(dy)*w
            b0 += wt*(h*(1-t)); b1 += wt*(h*t)
        np.add.at(rhs, d*uu+1, b0); np.add.at(rhs, d*vv+1, b1)
    else:
        fixed = fixed | (xy[:, 0] == x1) | (xy[:, 1] == y0) | (xy[:, 1] == y1)
    return compress(rows, cols, data, np.repeat(fixed, d), rhs)


def solve(work):
    ptr, col, diag, val, b = assemble(work)
    n = len(b); ssor = work == 'p1'
    p0, c0, d0, v0 = map(memoryview, (ptr, col, diag, val))
    dv = val[diag]
    x, r, p, q, z = np.zeros(n), b.copy(), np.zeros(n), np.zeros(n), np.zeros(n)
    rr, pp, zz = map(memoryview, (r, p, z))
    nb = np.linalg.norm(b)

    def pre(out, buf):
        if not ssor:
            np.divide(r, dv, out=out)
            return
        for i in range(n):
            s = rr[i]
            for k in range(p0[i], d0[i]):
                s -= v0[k]*buf[c0[k]]
            buf[i] = s/v0[d0[i]]
        for i in range(n-1, -1, -1):
            d = v0[d0[i]]; s = d*buf[i]
            for k in range(p0[i+1]-1, d0[i], -1):
                s -= v0[k]*buf[c0[k]]
            buf[i] = s/d

    def spmv(vec):
        np.add.reduceat(val*vec[col], ptr[:-1], out=q)

    pre(p, pp); rz = np.dot(r, p)
    for _ in range(10000):
        spmv(p); alpha = rz/np.dot(p, q)
        x += alpha*p; r -= alpha*q
        if np.linalg.norm(r)/nb <= 1e-10:
            spmv(x); np.subtract(b, q, out=r)
            rel = np.linalg.norm(r)/nb
            if rel <= 1e-10:
                return x, rel
            pre(p, pp); rz = np.dot(r, p)
            continue
        pre(z, zz); rnext = np.dot(r, z)
        p *= rnext/rz; p += z; rz = rnext
    raise ValueError('PCG did not converge')


def oracle():
    """Independently assemble and solve the variable-coefficient mixed P2 patch."""
    from scipy.sparse import coo_matrix, csr_matrix, diags
    from scipy.sparse.linalg import spsolve

    xy, tri = grid(3, 3, True)
    n = len(xy); a, ax, bx, det, gx, gy = geom(xy, tri)
    local = np.zeros((len(tri), 6, 6)); load = np.zeros((len(tri), 6))
    affine = lambda x, y: 1+2*x-3*y
    for u, v, weight in Q:
        x, y = (a+u*ax+v*bx).T
        phi, dx, dy = basis(u, v, gx, gy, True)
        ks = dx[:, :, None]*dx[:, None, :]+dy[:, :, None]*dy[:, None, :]
        local += (det*weight)[:, None, None]*((1+x)[:, None, None]*ks+2*np.outer(phi, phi))
        load += (det*weight*(2*affine(x, y)-2))[:, None]*phi
    rows = list(np.repeat(tri, 6, axis=1).ravel()); cols = list(np.tile(tri, (1, 6)).ravel())
    vals = list(local.ravel()); rhs = np.bincount(tri.ravel(), weights=load.ravel(), minlength=n)
    u, v, mid = edge_nodes(xy, tri, 1, 0, 1)
    for i, j, k in zip(u, v, mid):
        ea, eb = xy[i], xy[j]
        if ea[1] == eb[1] == 0:
            continue
        ids = [i, j, k]; length = np.linalg.norm(eb-ea)
        for t, w in zip(T, W):
            x, y = ea+t*(eb-ea); b = 1-t
            phi = np.array([b*(2*b-1), t*(2*t-1), 4*b*t])
            alpha, h = (3., 3*(affine(x, y)-(1+x))) if ea[1] == eb[1] == 1 else (0., 4. if x == 1 else -2.)
            rhs[ids] += length*w*h*phi
            for r, col in enumerate(ids):
                for s, row in enumerate(ids):
                    rows.append(row); cols.append(col); vals.append(length*w*alpha*phi[r]*phi[s])
    A = coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    fixed = xy[:, 1] == 0.; D = diags(~fixed, dtype=float)
    exact = affine(*xy.T); prescribed = exact*fixed
    rhs = (rhs-A@prescribed)*(~fixed)+prescribed
    A = (D@A@D+diags(fixed, dtype=float)).tocsr()
    expected = spsolve(A, rhs)
    p, j, data, alien_rhs, got = (np.fromstring(line, sep=' ') for line in json.loads(sys.stdin.read()).splitlines())
    alien = csr_matrix((data, j.astype(np.int32), p.astype(np.int32)), shape=(n, n))
    difference = alien-A
    mat_err = np.max(np.abs(difference.data), initial=0.)
    err = max(np.max(np.abs(expected-got)), np.max(np.abs(exact-got)))
    rhs_err = np.max(np.abs(rhs-alien_rhs))
    assert max(mat_err, rhs_err, err) < 1e-12, (mat_err, rhs_err, err)
    print(f'FEM2D_SCIPY_OK matrix={mat_err:.3g} rhs={rhs_err:.3g} solution={err:.3g}')


if __name__ == '__main__':
    w = sys.argv[1]
    if w == 'oracle':
        oracle()
    else:
        assert w in ('p1', 'p2', 'elastic')
        solve(w); solve(w)
        t = time.perf_counter_ns(); x, rel = solve(w); ms = (time.perf_counter_ns()-t)*1e-6
        q = lambda v: math.trunc(v*1e7 + math.copysign(0.5, v))
        print(f'{ms:.9f} {q(x.mean())}:{q(np.mean(x*(1+np.arange(len(x))%101)))}:{q(np.mean(x*x))} {rel:.17g}')
