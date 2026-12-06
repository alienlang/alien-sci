"""Standalone NumPy reference for the deterministic geometry benchmark."""
import math
import time

import numpy as np


def det(a, b, c, d):
    u, v, w = b - a, c - a, d - a
    s = np.dot(np.cross(u, v), w)
    if abs(s) > 1e-12:
        return s
    x, y, z = (int(t * 8388608) for t in u)
    q, r, h = (int(t * 8388608) for t in v)
    X, Y, Z = (int(t * 8388608) for t in w)
    return (y*h - z*r)*X + (z*q - x*h)*Y + (x*r - y*q)*Z


def compact(ps, fs):
    used, ids = np.unique(fs, return_inverse=True)
    return ps[used], ids.reshape(-1, 3)


def hull(ps):
    def face(a, b, c, d):
        return (b, a, c) if det(ps[a], ps[b], ps[c], ps[d]) > 0 else (a, b, c)

    fs = np.array([face(0, 1, 2, 3), face(0, 3, 1, 2), face(0, 2, 3, 1), face(1, 3, 2, 0)])

    def planes():
        a, b, c = ps[fs].transpose(1, 0, 2)
        return a, np.cross(b - a, c - a)

    a, n = planes()
    for i in range(4, len(ps)):
        scores = np.einsum('ij,ij->i', n, ps[i] - a)
        visible = scores > 1e-12
        # Use integral determinants only on inconclusive dyadic orientations.
        for j in np.flatnonzero(np.abs(scores) <= 1e-12):
            visible[j] = det(*ps[fs[j]], ps[i]) > 0
        if not np.any(visible):
            continue
        edges = {(u, v) for u, v, w in fs[visible] for u, v in ((u, v), (v, w), (w, u))}
        rim = [(u, v, i) for u, v in sorted(edges) if (v, u) not in edges]
        fs = np.concatenate((fs[~visible], np.array(rim)), axis=0)
        a, n = planes()
    return compact(ps, fs)


N = 65
PL = N*N
OFF = [0, 1, 1+N, N, PL, PL+1, PL+1+N, PL+N]
CA = [0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 2, 3]
CB = [1, 2, 3, 0, 5, 6, 7, 4, 4, 5, 6, 7]
FC = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [3, 7, 6, 2], [0, 4, 7, 3], [1, 2, 6, 5]]
FE = [[3, 2, 1, 0], [4, 5, 6, 7], [0, 9, 4, 8], [11, 6, 10, 2], [8, 7, 11, 3], [1, 10, 5, 9]]
FM = [5, 33, 9, 17, 6, 34, 10, 18, 20, 36, 40, 24]


def contours(s):
    out = {}

    def arc(a, b, enter):
        if not enter:
            a, b = b, a
        out[a] = b

    for cs, es in zip(FC, FE):
        values = [s[c] for c in cs]
        a, b, c, d = signs = [v < 0 for v in values]
        if a == c and b == d and a != b:
            if values[0]*values[2] >= values[1]*values[3]:
                arc(es[0], es[1], not a)
                arc(es[2], es[3], not c)
            else:
                arc(es[3], es[0], not d)
                arc(es[1], es[2], not b)
        else:
            enter = [es[j] for j in range(4) if not signs[j] and signs[(j+1) & 3]]
            if enter:
                out[enter[0]] = next(es[j] for j in range(4) if signs[j] and not signs[(j+1) & 3])
    return out


def cubes():
    z, y, x = np.indices((N, N, N))
    grid = np.stack((-1.403+(1.397+1.403)/64*x.ravel(), -1.391+(1.409+1.391)/64*y.ravel(),
                     -1.407+(1.393+1.407)/64*z.ravel()), axis=1)
    box = np.abs(grid) - np.array([1, .45, 1])
    d = np.maximum(np.linalg.norm(np.maximum(0., box), axis=1) + np.minimum(0., box.max(axis=1)),
                   .65 - np.linalg.norm(grid, axis=1))
    i = (z[:64, :64, :64]*PL+y[:64, :64, :64]*N+x[:64, :64, :64]).ravel()
    samples = d[i[:, None] + OFF]
    neg = samples < 0
    active = (neg.any(axis=1) & ~neg.all(axis=1))
    vertices, faces, welds = [], [], {}

    def weld(a, b):
        if a > b:
            a, b = b, a
        k = (a, b)
        if k not in welds:
            u, v = abs(d[a]), abs(d[b])
            welds[k] = len(vertices)
            vertices.append(grid[a] + (grid[b] - grid[a]) * (u/(u+v)))
        return welds[k]

    def fan(es, vs):
        n = len(es)
        for r in range(n):
            if all(not (FM[es[r]] & FM[es[(r+j) % n]]) for j in range(2, n-1)):
                faces.extend((vs[r], vs[(r+j) % n], vs[(r+j+1) % n]) for j in range(1, n-1))
                return
        c = len(vertices)
        vertices.append(np.mean([vertices[v] for v in vs], axis=0))
        faces.extend((c, vs[j], vs[(j+1) % n]) for j in range(n))

    for k, s in zip(i[active], samples[active].tolist()):
        remain = contours(s)
        for e in range(12):
            if e not in remain:
                continue
            path, cuts, j = [], [], e
            while j in remain:
                path.append(j)
                cuts.append(weld(k+OFF[CA[j]], k+OFF[CB[j]]))
                j = remain.pop(j)
            assert j == e
            fan(path, cuts)
    return np.array(vertices), np.array(faces)


def sphere():
    t = (1+math.sqrt(5))/2
    a = 1/math.sqrt(1+t*t)
    b = t*a
    ps = list(np.array([[-a,b,0],[a,b,0],[-a,-b,0],[a,-b,0],[0,-a,b],[0,a,b],[0,-a,-b],[0,a,-b],
                        [b,0,-a],[b,0,a],[-b,0,-a],[-b,0,a]]))
    fs = [(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),
          (3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)]
    for _ in range(4):
        seen, out = {}, []

        def midpoint(a, b):
            k = tuple(sorted((a, b)))
            if k not in seen:
                p = ps[a] + ps[b]
                seen[k] = len(ps)
                ps.append(p/np.linalg.norm(p))
            return seen[k]

        for a, b, c in fs:
            u, v, w = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            out.extend(((a,u,w),(b,v,u),(c,w,v),(u,v,w)))
        fs = out
    return np.array(ps), np.array(fs)


def qem(mesh):
    ps, fs = mesh
    a, b, c = ps[fs].transpose(1, 0, 2)
    n = np.cross(b-a, c-a)
    n /= np.linalg.norm(n, axis=1)[:, None]
    v = np.column_stack((n, -np.einsum('ij,ij->i', n, a)))
    quads = np.zeros((len(ps), 4, 4))
    q0 = np.einsum('ni,nj->nij', v, v)
    for column in fs.T:
        np.add.at(quads, column, q0)

    def costs(q, x):
        u = np.column_stack((x, np.ones(len(x))))
        return np.maximum(0., np.einsum('ni,nij,nj->n', u, q, u))

    def upright(p, u, v, ring):
        ids = ring[u]
        if not ids:
            return True
        a, b = np.array(ids).T
        keep = (a != v) & (b != v)
        x, y = ps[a[keep]], ps[b[keep]]
        n = np.cross(x-ps[u], y-ps[u])
        m = np.cross(x-p, y-p)
        return np.all(np.einsum('ij,ij->i', n, m) > 1e-12*np.einsum('ij,ij->i', n, n))

    while len(fs) > 512:
        ring, neighbors = [list() for _ in ps], [set() for _ in ps]
        for a, b, c in fs.tolist():
            for x, y, z in ((a,b,c),(b,c,a),(c,a,b)):
                ring[x].append((y,z))
                neighbors[x].add(y)
        a, b = np.array([(a,b) for a, vs in enumerate(neighbors) for b in sorted(vs)
                         if a < b and len(vs & neighbors[b]) == 2]).T
        q = quads[a]+quads[b]
        pa, pb = ps[a], ps[b]
        mid = (pa+pb)*.5
        x, y, m = costs(q, pa), costs(q, pb), costs(q, mid)
        denom = 2*(x+y-2*m)
        frac = np.where(m <= np.minimum(x,y), .5, np.where(x<y, 0., 1.))
        np.divide(4*m-(3*x+y), -2*denom, out=frac, where=denom>0)
        line = pa + (pb-pa)*np.clip(frac, 0., 1.)[:, None]
        block = q[:, :3, :3]
        solve = np.linalg.det(block) > 1e-13*np.trace(block, axis1=1, axis2=2)**3
        opt = line.copy()
        opt[solve] = np.linalg.solve(block[solve], -q[solve, :3, 3:4])[:, :, 0]
        points = np.stack((opt, line, pb, pa))
        scores = np.stack([costs(q, candidates) for candidates in points])
        move, edge = np.unravel_index(np.argsort(scores.ravel(), kind='stable'), scores.shape)
        blocked = np.zeros(len(ps), dtype=bool)
        remap = np.arange(len(ps))
        count, need = 0, (len(fs)-512)//2
        for k, i in zip(move, edge):
            u, v = a[i], b[i]
            if blocked[u] or blocked[v]:
                continue
            p = points[k, i]
            if not (upright(p,u,v,ring) and upright(p,v,u,ring)):
                continue
            remap[v] = u
            ps[u], quads[u] = p, q[i]
            blocked[list(neighbors[u] | neighbors[v])] = True
            count += 1
            if count == need:
                break
        assert count > 0
        a, b, c = remap[fs].T
        out = np.column_stack((a,b,c))[(a != b) & (b != c) & (c != a)]
        assert len(out) == len(fs)-2*count
        fs = out
    return compact(ps, fs)


def metrics(mesh, scale):
    ps, fs = mesh
    a, b, c = (ps[fs]-ps[0]).transpose(1, 0, 2)
    v = np.einsum('ij,ij->i', a, np.cross(b,c)).sum()/6
    return f'{len(ps)}:{len(fs)}:{math.floor(v*scale+.5)}'


def main():
    xyz = np.empty(60000)
    s = 1703019
    for i in range(len(xyz)):
        s = (s*1664525+1013904223) & 0xffffffff
        xyz[i] = (s >> 8)/8388608-1
    ico = sphere()
    ns = time.perf_counter_ns
    t0 = ns(); a = hull(xyz.reshape(-1, 3)); t1 = ns()
    b = cubes(); t2 = ns(); c = qem(ico); t3 = ns()
    print(t1-t0, t2-t1, t3-t2, metrics(a, 1000000), metrics(b, 1000), metrics(c, 10))


if __name__ == '__main__':
    main()
