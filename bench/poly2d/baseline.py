"""Exact orthogonal specialization of the interval, slab and caliper sweeps."""
from time import perf_counter_ns


def gear(n, seed, dx=0, dy=0):
    ring = []
    for side in range(4):
        points = [(-80, -80)]
        for i in range(n - (side == 3)):
            x = -68 + 18*i
            z = x + 7 + (seed+side+i) % 5
            y = -83 - (seed+side*3+i*5) % 13
            points.extend(((x, -80), (x, y), (z, y), (z, -80)))
        for x, y in points:
            u, v = ((x, y), (-y, x), (-x, -y), (y, -x))[side]
            ring.append((u+dx, v+dy))
    return ring


def hole(x, y, n):
    return [(x, y), (x, y+n), (x+n, y+n), (x+n, y)]


def edges(p, group):
    return [(min(u, v), max(u, v), 1 if u < v else -1, group)
            for ring in p for u, v in zip(ring, ring[1:]+ring[:1]) if u != v]


def split(e, f, xs, ys):
    a, b, _, _ = e
    c, d, _, _ = f
    ax = int(a[0] == b[0])
    ay = int(c[0] == d[0])
    if ax == ay:
        if a[1-ax] == c[1-ax]:
            xs.extend(p for p in (c, d) if a < p < b)
            ys.extend(p for p in (a, b) if c < p < d)
    else:
        z = (a[0], c[1]) if ax else (c[0], a[1])
        if a <= z <= b and c <= z <= d:
            if a < z < b:
                xs.append(z)
            if c < z < d:
                ys.append(z)


def filled(op, x, y):
    return (x or y) if op == 0 else (x and y) if op == 1 else (x and not y)


def boundary(ps, es, op):
    out = []
    for a, b in sorted(set(ps)):
        k = int(a[0] == b[0])
        u = a[k] + b[k]
        v = a[1-k] + b[1-k]
        w0 = [0, 0]
        jump = [0, 0]
        for c, d, sign, group in es:
            if 2*c[k] <= u < 2*d[k]:
                t = 2*c[1-k]
                if t == v:
                    jump[group] += sign
                elif (t < v) != bool(k):
                    w0[group] += sign
        right = filled(op, w0[0] != 0, w0[1] != 0)
        left = filled(op, w0[0]+jump[0] != 0, w0[1]+jump[1] != 0)
        if left != right:
            out.append((a, b) if left else (b, a))
    return out


def heading(a, b):
    return 0 if b[0] > a[0] else 2 if b[0] < a[0] else 1 if b[1] < a[1] else 3


def turn(a, b, c):
    return (b[0]-a[0])*(c[1]-b[1]) - (b[1]-a[1])*(c[0]-b[0])


def link(bs):
    out, graph, seen = [], {}, set()
    for a, b in bs:
        graph.setdefault(a, []).append(b)
    for e in bs:
        if e in seen:
            continue
        a, b = e
        cycle = []
        while (a, b) not in seen:
            seen.add((a, b))
            cycle.append(a)
            back = heading(b, a)
            a, b = b, min(graph[b], key=lambda c: (heading(b, c)-back) % 4)
        assert (a, b) == e
        out.append([p for i, p in enumerate(cycle) if turn(cycle[i-1], p, cycle[(i+1) % len(cycle)])])
    return out


def overlay(p, q, op):
    es = sorted(edges(p, 0)+edges(q, 1))
    cuts = [[a, b] for a, b, _, _ in es]
    active = []
    for i, e in enumerate(es):
        active = [j for j in active if es[j][1][0] >= e[0][0]]
        for j in active:
            split(e, es[j], cuts[i], cuts[j])
        active.append(i)
    atoms = []
    for cs in cuts:
        cs.sort()
        atoms.extend((a, b) for a, b in zip(cs, cs[1:]) if a != b)
    return link(boundary(atoms, es, op))


def area2(p):
    return sum(x*v-y*u for ring in p for (x, y), (u, v) in zip(ring, ring[1:]+ring[:1]))


def tri(p):
    es = edges(overlay(p, [], 0), 0)
    xs = sorted({v[0] for e in es for v in e[:2]})
    out = []
    for a, b in zip(xs, xs[1:]):
        ys = sorted(c[1] for c, d, _, _ in es if 2*c[0] < a+b < 2*d[0])
        for c, d in zip(ys[::2], ys[1::2]):
            out.extend(([(a, c), (b, c), (b, d)], [(a, c), (b, d), (a, d)]))
    return out


def buffer(p, delta):
    p = overlay(p, [], 0)
    patches = []
    for ring in p:
        shifts = []
        for a, b in zip(ring, ring[1:]+ring[:1]):
            k = heading(a, b)
            shifts.append(((0, -delta), (-delta, 0), (0, delta), (delta, 0))[k])
        for i, (a, b) in enumerate(zip(ring, ring[1:]+ring[:1])):
            x, y = shifts[i]
            u, v = shifts[(i+1) % len(ring)]
            a0, b0 = (a[0]+x, a[1]+y), (b[0]+x, b[1]+y)
            patches.append([a, a0, b0, b] if delta > 0 else [a, b, b0, a0])
            if delta*(x*v-y*u) > 0:
                c, d = (b[0]+x+u, b[1]+y+v), (b[0]+u, b[1]+v)
                patches.append([b, b0, c, d] if delta > 0 else [d, c, b0, b])
    return overlay(p, patches, 0 if delta > 0 else 2)


def chain(points):
    out = []
    for p in points:
        while len(out) >= 2 and turn(out[-2], out[-1], p) <= 0:
            out.pop()
        out.append(p)
    return out[:-1]


def box(p):
    points = sorted({v for ring in p for v in ring})
    h = chain(points)+chain(reversed(points))
    n = len(h)
    pos = [0, 0, 0]
    best = (0, 1)
    for i, (a, b) in enumerate(zip(h, h[1:]+h[:1])):
        x, y = b[0]-a[0], b[1]-a[1]
        supports = []
        for j, (u, v) in enumerate(((-x, -y), (x, y), (-y, x))):
            def dot(k):
                return u*h[k][0]+v*h[k][1]
            k = pos[j] if i else max(range(n), key=dot)
            while dot((k+1) % n) >= dot(k):
                k = (k+1) % n
            pos[j] = k
            supports.append(dot(k))
        w = supports[0] + supports[1]
        z = supports[2] - (-y*a[0]+x*a[1])
        c, d = w*z, x*x+y*y
        if i == 0 or c*best[1] < best[0]*d:
            best = c, d
    return (1000*best[0]+best[1]//2)//best[1]


def measure():
    t0 = perf_counter_ns()
    a = 0
    for i in range(50):
        p, q = [gear(4, i)], [gear(4, i+31, 10+i % 15, i % 19-7)]
        a += sum(k*area2(overlay(p, q, j)) for j, k in enumerate((1, 17, 31)))
    t1 = perf_counter_ns()
    b = 0
    for i in range(200):
        v = tri([gear(7, i)]+[hole(x, y, 9+i % 6) for x in (-44, 29) for y in (-37, 23)])
        b += area2(v)+251*len(v)
    t2 = perf_counter_ns()
    c = 0
    for i in range(200):
        p = buffer([gear(4, i)], 1 if i % 2 == 0 else -1)
        c += area2(p)+101*box(p)
    return t1-t0, t2-t1, perf_counter_ns()-t2, a, b, c


if __name__ == "__main__":
    print(*measure())
