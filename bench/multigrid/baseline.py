"""Python/NumPy implementation of the shared multigrid workloads."""
import sys
import time
from dataclasses import dataclass
from math import sqrt

import numpy as np


def signal(n):
    i = np.arange(n, dtype=np.int64)
    return ((173 * i + 33 * (i % 191)) % 71 - 32) * 0.0625


def fingerprint(x):
    s = 1e6 * x
    q = (s + np.where(s < 0, -0.5, 0.5)).astype('<i4')
    h = 2166136261
    for b in q.tobytes():
        h = ((h ^ b) * 16777619) & 0xFFFFFFFF
    return h


class Grid:
    def __init__(self, n, z):
        self.n, self.z, self.m = n, z, n*n*z
        self.xy = n*n
        self.w = float((n-1)**2)
        self.d = self.w * (4 if z == 1 else 6)
        i = np.arange(self.m)
        x, y, d = i % n, (i // n) % n, i // self.xy
        self.x, self.y, self.k = x, y, d
        self.edge = self.boundary(x, y, d)
        self.inner = i[~self.edge]
        self.color = tuple(i[(~self.edge) & (((x+y+d) & 1) == c)] for c in range(2))
        self.coarse = None

    def boundary(self, x, y, z):
        s = (x == 0) | (y == 0) | (x == self.n-1) | (y == self.n-1)
        return s if self.z == 1 else s | (z == 0) | (z == self.z-1)

    def setup(self):
        if self.n == 3:
            return
        self.coarse = c = Grid(1+self.n//2, 1 if self.z == 1 else 1+self.z//2)
        n, x, y, z = c.n, self.x, self.y, self.k
        self.xs, self.ys, self.zs = (x & 1), (y & 1)*n, (z & 1)*n*n
        self.wx, self.wy, self.wz = (x & 1)*0.5, (y & 1)*0.5, (z & 1)*0.5
        self.index = x//2 + n*(y//2 + n*(z//2))
        keys, weights = [], []
        for dz in range(2):
            for dy in range(2):
                for dx in range(2):
                    u, q, k = x//2+dx, y//2+dy, z//2+dz
                    a, b, d = self.wx, self.wy, self.wz
                    w = ((d if dz else 1-d)*(b if dy else 1-b))*(a if dx else 1-a)
                    keep = (w != 0) & ~c.boundary(u, q, k)
                    keys.append(np.where(keep, u+n*(q+n*k), c.m))
                    weights.append(np.where(keep, w, 0.0))
        # Lane-major scatter matches the scalar reference accumulation order.
        self.keys = np.stack(keys, axis=1).reshape(-1)
        self.weights = np.stack(weights, axis=1).reshape(-1)
        c.setup()

    def neighbors(self, x, i):
        w, n, xy = self.w, self.n, self.xy
        a, b = w*x[i-1] + w*x[i+1], w*x[i-n] + w*x[i+n]
        return a+b if self.z == 1 else (a+b) + (w*x[i-xy] + w*x[i+xy])

    def field(self, x, b=None):
        i = self.inner
        r = x.copy()
        r[i] = self.d*x[i] - self.neighbors(x, i)
        return r if b is None else b-r

    def smooth(self, b, x, first):
        for k in range(4):
            i = self.color[first ^ (k & 1)]
            x[i] = (b[i] + self.neighbors(x, i))/self.d

    def restrict(self, r):
        v = r * (0.25 if self.z == 1 else 0.125)
        b = np.zeros(self.coarse.m+1)
        np.add.at(b, self.keys, np.repeat(v, 8)*self.weights)
        return b[:-1]

    def prolong(self, e):
        j, xs, ys, zs = self.index, self.xs, self.ys, self.zs
        wx, wy, wz = self.wx, self.wy, self.wz
        lo = (1-wy)*((1-wx)*e[j]+wx*e[j+xs])+wy*((1-wx)*e[j+ys]+wx*e[j+ys+xs])
        j = j+zs
        hi = (1-wy)*((1-wx)*e[j]+wx*e[j+xs])+wy*((1-wx)*e[j+ys]+wx*e[j+ys+xs])
        return (1-wz)*lo+wz*hi

    def cycle(self, b, x):
        if self.coarse is None:
            i = self.m//2
            x[i] = b[i]/self.d
            return
        self.smooth(b, x, 0)
        bc = self.restrict(self.field(x, b))
        e = np.zeros(self.coarse.m)
        self.coarse.cycle(bc, e)
        x += self.prolong(e)
        self.smooth(b, x, 1)

    def solve(self, b):
        self.setup()
        lift = np.where(self.edge, b, 0.0)
        rhs = self.field(lift, b)
        den = np.linalg.norm(rhs)
        x = np.zeros(self.m)
        for k in range(61):
            out = x+lift
            if np.linalg.norm(self.field(out, b))/den <= 1e-10:
                return out, k
            if k < 60:
                self.cycle(rhs, x)
        raise RuntimeError('geometric convergence')


@dataclass
class Mat:
    cols: int
    rows: list

    def __post_init__(self):
        self.n = len(self.rows)
        self.indices = np.array([j for row in self.rows for j, _ in row], dtype=np.int32)
        self.data = np.array([v for row in self.rows for _, v in row], dtype=np.float64)
        self.offsets = np.cumsum([0] + [len(row) for row in self.rows])[:-1]
        self.full = all(self.rows)

    def apply(self, x):
        values = self.data*x[self.indices]
        if self.full:
            return np.add.reduceat(values, self.offsets)
        return np.array([sum(v*x[j] for j, v in row) for row in self.rows])

    def transpose(self):
        rows = [[] for _ in range(self.cols)]
        for i, row in enumerate(self.rows):
            for j, x in row:
                rows[j].append((i, x))
        return Mat(self.n, rows)

    def product(self, b):
        rows = []
        for row in self.rows:
            work = {}
            for k, v in row:
                for j, w in b.rows[k]:
                    work[j] = work.get(j, 0.0) + v*w
            rows.append([(j, w) for j, w in sorted(work.items()) if w != 0])
        return Mat(b.cols, rows)

    def symmetrize(self):
        rows = []
        for row, rev in zip(self.rows, self.transpose().rows):
            s = {j: 0.5*v for j, v in row}
            for j, v in rev:
                s[j] = s.get(j, 0.0) + 0.5*v
            rows.append([(j, v) for j, v in sorted(s.items()) if v != 0])
        return Mat(self.cols, rows)


def jump(n):
    rows = []
    cross = 1/(0.5+0.5/10000)
    for i in range(n*n):
        x, y = i % n, i // n
        m = 1 if x < n//2 else 10000
        g, h = (cross if x == n//2 else m), (cross if x+1 == n//2 else m)
        row = []
        if y:
            row.append((i-n, -m))
        if x:
            row.append((i-1, -g))
        row.append((i, (g+h)+(m+m)))
        if x+1 < n:
            row.append((i+1, -h))
        if y+1 < n:
            row.append((i+n, -m))
        rows.append(row)
    return Mat(n*n, rows)


def strong(v, cut):
    return v <= -cut if cut > 0 else cut < 0 and v >= -cut


def strengths(a):
    rows, cut = [], []
    for i, row in enumerate(a.rows):
        off = [v for j, v in row if j != i]
        neg, pos = max([0] + [-v for v in off]), max([0] + off)
        t = 0.25*(neg if neg > 0 else -pos)
        cut.append(t)
        rows.append([(j, 1.0) for j, v in row if j != i and strong(v, t)])
    return Mat(a.n, rows), cut


def split(s):
    st = s.transpose()
    n = s.n
    c = [0]*n
    bucket = [[] for _ in range(n)]
    for i, row in enumerate(st.rows):
        bucket[len(row)].append(i)
    for group in reversed(bucket):
        for i in group:
            if c[i] == 0:
                c[i] = 1
                for j, _ in st.rows[i]:
                    if c[j] == 0:
                        c[j] = -1
    parents = [{j for j, _ in row if c[j] > 0} for row in s.rows]
    for i, row in enumerate(s.rows):
        if c[i] < 0:
            for j, _ in row:
                if c[j] < 0 and parents[i].isdisjoint(parents[j]):
                    c[i] = 1
                    break
    nc = 0
    for i in range(n):
        if c[i] > 0:
            c[i] = nc
            nc += 1
    return c, nc


def interpolate(a, d, cut, c, nc):
    p = []
    for i, row in enumerate(a.rows):
        if c[i] >= 0:
            p.append([(c[i], 1.0)])
            continue
        neg, sel, pos = 0.0, 0.0, 0.0
        for j, v in row:
            if j != i:
                if v < 0:
                    neg += v
                    if c[j] >= 0 and strong(v, cut[i]):
                        sel += v
                else:
                    pos += v
        scale = 1/d[i] if cut[i] < 0 else (neg/sel)/(d[i]+pos)
        p.append([(c[j], -v*scale) for j, v in row if c[j] >= 0 and strong(v, cut[i])])
    return Mat(nc, p)


class Level:
    def __init__(self, a):
        self.a = a
        self.d = [next(v for j, v in row if j == i) for i, row in enumerate(a.rows)]
        self.f = self.child = None
        n = a.n
        if n <= 32:
            self.f = f = [[0.0]*n for _ in range(n)]
            for i, row in enumerate(a.rows):
                at = dict(row)
                for j in range(i+1):
                    s = at.get(j, 0.0)
                    for k in range(j):
                        s -= f[i][k]*f[j][k]
                    f[i][j] = sqrt(s) if i == j else s/f[j][j]
        else:
            s, cut = strengths(a)
            c, nc = split(s)
            if 4*nc < 3*n:
                self.p = p = interpolate(a, self.d, cut, c, nc)
                self.pt = pt = p.transpose()
                self.child = Level(pt.product(a.product(p)).symmetrize())

    def cycle(self, b):
        n = self.a.n
        if self.f is not None:
            f, y, x = self.f, b.tolist(), [0.0]*n
            for i in range(n):
                for j in range(i):
                    y[i] -= f[i][j]*y[j]
                y[i] /= f[i][i]
            for i in reversed(range(n)):
                s = y[i]
                for j in range(i+1, n):
                    s -= f[j][i]*x[j]
                x[i] = s/f[i][i]
            return np.array(x)
        rhs, x = b.tolist(), [0.0]*n
        for k in range(4):
            if k == 2 and self.child is not None:
                v = np.asarray(x)
                bc = self.pt.apply(b-self.a.apply(v))
                x = (v+self.p.apply(self.child.cycle(bc))).tolist()
            rows = range(n) if k < 2 else reversed(range(n))
            for i in rows:
                s = rhs[i]
                for j, aij in self.a.rows[i]:
                    if i != j:
                        s -= aij*x[j]
                x[i] = s/self.d[i]
        return np.array(x)


def pcg(level, b):
    a = level.a
    den, x = np.linalg.norm(b), np.zeros(a.n)
    r = b/den
    p = level.cycle(r)
    rho = np.dot(r, p)
    for k in range(1, 61):
        q = a.apply(p)
        alpha = rho/np.dot(p, q)
        x += alpha*p
        solution = den*x
        rt = b-a.apply(solution)
        if np.linalg.norm(rt)/den <= 1e-10:
            return solution, k
        r -= alpha*q
        restart = np.linalg.norm(r) <= 1e-10
        if restart:
            r = rt/den
        z = level.cycle(r)
        rho1 = np.dot(r, z)
        p = z if restart else z+(rho1/rho)*p
        rho = rho1
    raise RuntimeError('algebraic convergence')


def main(key):
    if key == 'amg2':
        a = jump(128)
        b = a.apply(signal(a.n))
        begin = time.perf_counter_ns()
        x, k = pcg(Level(a), b)
    else:
        n, d = {'gmg2': (257, 1), 'gmg3': (33, 33)}[key]
        b = Grid(n, d).field(signal(n*n*d))
        begin = time.perf_counter_ns()
        x, k = Grid(n, d).solve(b)
    elapsed = time.perf_counter_ns() - begin
    print('CHECK', k, fingerprint(x), elapsed)


if __name__ == '__main__':
    main(sys.argv[1])
