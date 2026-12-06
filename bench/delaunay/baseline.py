"""Independent NumPy / SciPy Qhull arm. All point generation is outside timed regions."""
import time

import numpy as np
from scipy.spatial import Delaunay


def cloud(n, seed):
    out = np.empty(2*n, dtype=np.float64)
    for i in range(2*n):
        seed = (1664525*seed + 1013904223) & 0xffffffff
        out[i] = seed / 4294967296
    return out.reshape((n, 2))


def triangle_area(q):
    u, v = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    return (u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0])/2


def clip(poly, nx, ny):
    rhs = (nx*nx + ny*ny)/2
    out = []
    ax, ay = poly[-1]
    sa = ax*nx + ay*ny - rhs
    for bx, by in poly:
        sb = bx*nx + by*ny - rhs
        if (sa > 0) != (sb > 0):
            t = sa / (sa - sb)
            out.append((ax + t*(bx-ax), ay + t*(by-ay)))
        if sb <= 0:
            out.append((bx, by))
        ax, ay, sa = bx, by, sb
    assert len(out) >= 3
    return out


def lloyd_pass(points):
    tri = Delaunay(points)
    offsets, ns = tri.vertex_neighbor_vertices
    p = points.tolist()
    out = []
    area = energy = 0.0
    for i, (x, y) in enumerate(p):
        poly = [(-x,-y), (1-x,-y), (1-x,1-y), (-x,1-y)]
        for j in ns[offsets[i]:offsets[i+1]]:
            u, v = p[j]
            poly = clip(poly, u-x, v-y)
        x0, y0 = poly[-1]
        z = mx = my = en = 0.0
        for x1, y1 in poly:
            d = x0*y1 - y0*x1
            z += d
            mx += d*(x0+x1)
            my += d*(y0+y1)
            en += d*((x0*x0+x0*x1+x1*x1) + (y0*y0+y0*y1+y1*y1))
            x0, y0 = x1, y1
        area += z/2
        energy += en/12
        out.append((x+mx/(3*z), y+my/(3*z)))
    return np.array(out), area, energy


def in_void(x, y):
    return ((y > 6) & (6 < x) & (x < 8) |
            (2 < y) & (y < 4) & ((2 < x) & (x < 4) | (8 < x) & (x < 10)))


def boundary(a, b):
    x, y = ((a+b)/2).T
    short = np.abs(a-b).sum(axis=1) == 0.25
    vert = a[:, 0] == b[:, 0]
    side = (x == 0) | (x == 12) | ((x == 6) | (x == 8)) & (y > 6) | np.isin(x, [2,4,8,10]) & (2 < y) & (y < 4)
    top = ((y == 0) | (y == 8) & ((x < 6) | (x > 8)) | (y == 6) & (6 < x) & (x < 8) |
           np.isin(y, [2,4]) & ((2 < x) & (x < 4) | (8 < x) & (x < 10)))
    return int(np.count_nonzero(short & np.where(vert, side, top)))


def plate_seed():
    return np.array([(x/4,y/4) for y in range(33) for x in range(49)
                     if not (in_void(x/4,y/4) or x in (4,20,44) and y%8 == 4)])


def refine_plate(p):
    for _ in range(4):
        q = p[Delaunay(p).simplices]
        x, y = q.mean(axis=1).T
        q = q[~in_void(x,y)]
        a = triangle_area(q)
        assert np.all(a > 0)
        locks = sum(boundary(q[:,i], q[:,(i+1)%3]) for i in range(3))
        assert locks == 240
        u, v, w = q[:, 1]-q[:, 0], q[:, 2]-q[:, 0], q[:, 1]-q[:, 2]
        ul, vl, wl = (v0[:,0]**2 + v0[:,1]**2 for v0 in (u,v,w))
        bad = a > 0.04
        if not np.any(bad):
            assert np.all(2*a >= 0.3420201433256687 * np.maximum(ul,np.maximum(vl,wl)))
            return len(a), a.sum(), locks
        denominator = 4*a[bad]
        x = q[bad,0,0] + (v[bad,1]*ul[bad] - u[bad,1]*vl[bad])/denominator
        y = q[bad,0,1] + (u[bad,0]*vl[bad] - v[bad,0]*ul[bad])/denominator
        assert not np.any(in_void(x,y))
        p = np.unique(np.vstack([p,np.column_stack([x,y])]),axis=0)
    raise ValueError('refinement did not terminate')


def main():
    p = cloud(20000,1207)
    t = time.perf_counter_ns()
    f = Delaunay(p).simplices
    dt = time.perf_counter_ns()-t
    area = triangle_area(p[f]).sum()
    p = cloud(2000,9347)
    t = time.perf_counter_ns()
    for _ in range(6):
        p, va, ve = lloyd_pass(p)
    vt = time.perf_counter_ns()-t
    p = plate_seed()
    t = time.perf_counter_ns()
    n, pa, locks = refine_plate(p)
    rt = time.perf_counter_ns()-t
    print(f'{dt} {vt} {rt} {len(f)}:{round(area*1e9)} 2000:{round(va*1e12)}:{round(ve*1e12)} {n}:{round(pa*1e9)}:{locks}')


if __name__ == '__main__':
    main()
