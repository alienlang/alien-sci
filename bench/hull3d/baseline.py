"""Independent Python reference. NumPy evaluates the same in-sphere scan in batches."""
from time import perf_counter_ns

import numpy as np


def step(s):
    return (1664525 * s + 1013904223) & 0xFFFFFFFF


def cloud(n, s, mix=False, query=False):
    p = []
    while len(p) < n:
        x, y, z = ((s := step(s)) >> 23 for _ in range(3))
        x, y, z = x - 256, y - 256, z - 256
        box = abs(x) <= 212 and abs(y) <= 130 and abs(z) <= 100
        if mix and not (box if len(p) % 4 == 0 else 4*x*x + 9*y*y + 16*z*z <= 200000):
            continue
        p.append(tuple(j * .625 + .03125 for j in (x, y, z)) if query else (float(x), float(y), float(z)))
    return p


def sub(a, b):
    return a[0]-b[0], a[1]-b[1], a[2]-b[2]


def cross(a, b):
    return a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]


def dot(a, b):
    return (a[0]*b[0]+a[1]*b[1])+a[2]*b[2]


def det(a, b, c):
    return dot(a, cross(b, c))


def orient(p, a, b, c, q):
    return det(sub(p[b], p[a]), sub(p[c], p[a]), sub(q, p[a]))


def sign(x):
    return (x > 0) - (x < 0)


def seed(p):
    b = next(i for i in range(1, len(p)) if p[i] != p[0])
    c = next(i for i in range(1, len(p)) if any(cross(sub(p[b], p[0]), sub(p[i], p[0]))))
    d = next(i for i in range(1, len(p)) if orient(p, 0, b, c, p[i]))
    return (0, b, c, d) if orient(p, 0, b, c, p[d]) > 0 else (0, c, b, d)


def side(t, i):
    a, b, c, d = t
    return ((b, c, d), (a, d, c), (a, b, d), (a, c, b))[i]


def hull(p):
    s = seed(p)
    fs = [(side(s, i), []) for i in (3, 2, 1, 0)]

    def assign(xs, pivot=-1):
        for (a, b, c), owned in fs:
            if not xs:
                break
            rest, newly_owned = [], []
            for i in xs:
                if i == pivot:
                    continue
                (newly_owned if orient(p, a, b, c, p[i]) > 0 else rest).append(i)
            owned[:0] = reversed(newly_owned)
            xs = reversed(rest)
        fs.reverse()

    assign([i for i in reversed(range(len(p))) if i not in s])
    while True:
        pivot = next((xs[0] for _, xs in fs if xs), -1)
        if pivot < 0:
            return [f for f, _ in fs]
        keep, rim, orphans = [], {}, []
        for (a, b, c), xs in fs:
            if orient(p, a, b, c, p[pivot]) <= 0:
                keep.append(((a, b, c), xs))
                continue
            for u, v in ((a, b), (b, c), (c, a)):
                if (v, u) in rim:
                    del rim[v, u]
                else:
                    rim[u, v] = (u, v, pivot)
            orphans[:0] = reversed(xs)
        fs = [(rim[k], []) for k in sorted(rim, reverse=True)] + keep[::-1]
        assign(orphans, pivot)


def priority(ids, values):
    return min(((i, v) for i, v in zip(ids, values) if v), default=(0, 0))[1]


def disk(p, t, q):
    i, j, k, _ = t
    a, b, c = (sub(p[x], p[q]) for x in (i, j, k))
    n = cross(sub(b, a), sub(c, a))
    axis = 0 if n[0] else 1 if n[1] else 2
    ab, bc, ca = (cross(u, v)[axis] for u, v in ((a, b), (b, c), (c, a)))
    turn = sign(ab+bc+ca)
    return turn * (sign(dot(a,a)*bc+dot(b,b)*ca+dot(c,c)*ab) or
                   priority((i,j,k,q), (sign(bc),sign(ca),sign(ab),-turn)))


def lift_tie(p, t, q):
    a, b, c, d = t
    o = p[q]
    return priority((a, b, c, d, q), (-sign(orient(p,b,c,d,o)), sign(orient(p,a,c,d,o)),
        -sign(orient(p,a,b,d,o)), sign(orient(p,a,b,c,o)), -sign(orient(p,a,b,c,p[d]))))


def batch_dot(a, b):
    return (a[0]*b[0]+a[1]*b[1])+a[2]*b[2]


def batch_det(a, b, c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])


def conflicts(p, pts, ts, q):
    # Structure-of-arrays batch, with all degree-five monomials exactly representable.
    ghost = ts[:, 3] < 0
    ids = np.flatnonzero(ghost)
    row = ts[ids, :3]
    a, b, c = (pts[row[:, j]].T for j in range(3))
    v = batch_det(b-a, c-a, pts[q, :, None]-a)
    bad = np.empty(len(ts), dtype=np.bool_)
    bad[ids] = v > 0
    for j in ids[v == 0]:
        bad[j] = disk(p, tuple(int(x) for x in ts[j]), q) > 0
    ids = np.flatnonzero(~ghost)
    row = ts[ids]
    a, b, c, d = ((pts[row[:, j]] - pts[q]).T for j in range(4))
    v = ((batch_dot(a,a)*batch_det(b,c,d)-batch_dot(b,b)*batch_det(a,c,d)) +
         (batch_dot(c,c)*batch_det(a,b,d)-batch_dot(d,d)*batch_det(a,b,c)))
    bad[ids] = v > 0
    for j in ids[v == 0]:
        bad[j] = lift_tie(p, tuple(int(x) for x in ts[j]), q) > 0
    return bad


def join(p, f, q):
    a, b, c = f
    if a < 0:
        return c, q, b, -1
    if b < 0:
        return q, c, a, -1
    if c < 0:
        return q, a, b, -1
    assert orient(p, a, c, b, p[q]) > 0
    return a, c, b, q


def delaunay(p):
    s = seed(p)
    cells = np.array([s, *(side(s, j) + (-1,) for j in range(4))], dtype=np.int32)
    ids = list(dict.fromkeys(p))
    index = {}
    for i, q in enumerate(p):
        index.setdefault(q, i)
    ids = [index[x] for x in ids]
    state = 73244475
    for i in range(len(ids)-1, 0, -1):
        state = step(state)
        j = state % (i+1)
        ids[i], ids[j] = ids[j], ids[i]
    pts = np.asarray(p)
    for q in ids:
        if q in s:
            continue
        rim = {}
        bad = conflicts(p, pts, cells, q)
        for t in cells[bad].tolist():
            for j in range(4):
                f = side(t, j)
                key = tuple(sorted(f))
                if key in rim:
                    del rim[key]
                else:
                    rim[key] = f
        assert rim
        new = np.array([join(p, rim[key], q) for key in sorted(rim, reverse=True)], dtype=np.int32)
        cells = np.concatenate((new, cells[~bad][::-1]))
    ts = cells[cells[:,3]>=0][::-1].tolist()
    adj, rim = [-1]*(4*len(ts)), {}
    for j in range(len(adj)):
        key = tuple(sorted(side(ts[j//4], j%4)))
        if key in rim:
            i = rim[key]
            adj[i], adj[j] = j//4, i//4
        else:
            rim[key] = j
    return ts, adj


def exit_face(p, t, q):
    for i in range(4):
        a, b, c = side(t, i)
        if orient(p, a, b, c, q) > 0:
            return i
    return -1


def locate(p, ts, adj, q, i):
    prev = -2
    for _ in range(min(128, len(ts))):
        f = exit_face(p, ts[i], q)
        if f < 0:
            return i
        j = adj[i*4+f]
        if j < 0 or j in (prev, i):
            break
        prev, i = i, j
    return next(j for j, t in enumerate(ts) if exit_face(p, t, q) < 0)


def add(s, v):
    return ((s ^ v) * 16777619) & 0xFFFFFFFF


def mesh_hash(ts, adj=()):
    h = 2166136261
    for t in ts:
        for v in t:
            h = add(h, v)
    for v in adj:
        h = add(h, v)
    return f'{len(ts)}:{h}'


def walk(p, ts, adj, qs):
    i, h = 0, 2166136261
    for q in qs:
        i = locate(p, ts, adj, q, i)
        a, b, c, d = (sub(p[j], q) for j in ts[i])
        u, v, w, x = det(b,c,d), -det(a,c,d), det(a,b,d), -det(a,b,c)
        den = (u+v)+(w+x)
        h = add(h, i)
        for n in (u,v,w,x):
            h = add(h, int(.5+1e6*(n/den)))
    return h


def main():
    a, b, q = cloud(20000,1703019,True), cloud(2000,12345), cloud(20000,722228,query=True)
    t = perf_counter_ns()
    h = hull(a)
    u = perf_counter_ns()
    ts, adj = delaunay(b)
    v = perf_counter_ns()
    qh = walk(b, ts, adj, q)
    w = perf_counter_ns()
    print(u-t, v-u, w-v, mesh_hash(h), mesh_hash(ts,adj), qh)


if __name__ == '__main__':
    main()
