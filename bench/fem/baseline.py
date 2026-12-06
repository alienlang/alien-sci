"""Vectorized NumPy P1 FEM baseline. No SciPy or native solver wrappers."""
import math
import sys
import time

import numpy as np

D11 = 1000.0 / (1.0 - 0.3 * 0.3)
D12 = 0.3 * D11
MU = 500.0 / 1.3
OFF = [(-1, -1), (0, -1), (-1, 0), (0, 0), (1, 0), (0, 1), (1, 1)]
SHAPES = [((0, 0), (1, 0), (1, 1)), ((0, 0), (1, 1), (0, 1))]
QUAD = [(0.11270166537925831, 5 / 18), (0.5, 4 / 9), (0.88729833462074169, 5 / 18)]


class Grid:
    """ELLPACK rows with 7 scalar or 14 vector slots and zero padding."""

    def __init__(self, nx, ny, d, length):
        self.nx, self.ny, self.d = nx, ny, d
        self.hx, self.hy = length / nx, 1 / ny
        self.n = (nx + 1) * (ny + 1) * d
        i = np.arange(self.n)
        x, y = i // d % (nx + 1), i // d // (nx + 1)
        self.fixed = (x == 0) | ((d == 1) & ((x == nx) | (y == 0) | (y == ny)))
        self.col = np.zeros((self.n, 7 * d), dtype=np.int32)
        for k, (dx, dy) in enumerate(OFF):
            a, b = x + dx, y + dy
            ok = (a >= 0) & (a <= nx) & (b >= 0) & (b <= ny)
            for c in range(d):
                self.col[ok, k * d + c] = (b[ok] * (nx + 1) + a[ok]) * d + c
        self.a = np.zeros(self.col.shape)
        self.b = np.zeros(self.col.shape)
        cells = np.arange(nx * ny)
        self.cell = cells // nx * (nx + 1) + cells % nx
        ix, iy = 1 / self.hx, 1 / self.hy
        self.grads = [((-ix, ix, 0), (0, -iy, iy)), ((0, ix, -ix), (-iy, 0, iy))]

    def tri(self, h):
        return [self.cell + y * (self.nx + 1) + x for x, y in SHAPES[h]]

    def assemble(self, heat):
        rhs = np.zeros(self.n)
        d = self.d
        area = self.hx * self.hy / 2
        for h in range(2):
            nodes = self.tri(h)
            dx, dy = self.grads[h]
            shape = SHAPES[h]
            for i in range(3 * d):
                u, a = divmod(i, d)
                row = nodes[u] * d + a
                if not heat and d == 1:
                    rhs[row] += area / 3
                for j in range(3 * d):
                    v, b = divmod(j, d)
                    step = (shape[v][0] - shape[u][0], shape[v][1] - shape[u][1])
                    k = OFF.index(step) * d + b
                    if d == 1:
                        stiff = area * (dx[u] * dx[v] + dy[u] * dy[v])
                    else:
                        p, s = (dy[u], dx[u]) if a else (dx[u], dy[u])
                        q, t = (dy[v], dx[v]) if b else (dx[v], dy[v])
                        stiff = area * ((D11 if a == b else D12) * p * q + MU * s * t)
                    if heat:
                        mass = area / (6 if i == j else 12)
                        self.a[row, k] += mass + 0.0005 * stiff
                        self.b[row, k] += mass - 0.0005 * stiff
                    else:
                        self.a[row, k] += stiff
        if d == 2:
            row = 2 * (np.arange(self.ny) * (self.nx + 1) + self.nx) + 1
            for s, w in QUAD:
                p = -0.5 + (np.arange(self.ny) + s) * self.hy
                load = -6 * (0.25 - p * p) * w * self.hy
                rhs[row] += (1 - s) * load
                rhs[row + 2 * (self.nx + 1)] += s * load
        rhs[self.fixed] = 0
        self.a[self.fixed[:, None] | self.fixed[self.col]] = 0
        ix = np.flatnonzero(self.fixed)
        self.a[ix, 3 * d + ix % d] = 1
        return rhs

    def mv(self, mat, u):
        return np.einsum('ij,ij->i', mat, u[self.col])

    def pcg(self, b, u):
        d = 1 / self.a[np.arange(self.n), 3 * self.d + np.arange(self.n) % self.d]
        r = b - self.mv(self.a, u)
        p = d * r
        rho, b2 = np.dot(r, p), np.dot(b, b)
        target = 1e-20 * b2
        for _ in range(20000):
            if np.dot(r, r) <= target:
                break
            q = self.mv(self.a, p)
            alpha = rho / np.dot(p, q)
            u += alpha * p
            r -= alpha * q
            z = d * r
            new = np.dot(r, z)
            p = z + (new / rho) * p
            rho = new
        else:
            raise RuntimeError('PCG did not converge')
        r = b - self.mv(self.a, u)
        r2 = np.dot(r, r)
        if not r2 <= (1e-16 if self.d == 2 else 1.21e-20) * b2:
            raise RuntimeError('true residual too large')
        return math.sqrt(r2)

    def stress(self, u):
        s = np.empty((len(self.cell), 2, 4))
        for h in range(2):
            dx, dy = self.grads[h]
            a, b = u[0::2][self.tri(h)], u[1::2][self.tri(h)]
            ex, ey, t = np.array(dx) @ a, np.array(dy) @ b, np.array(dy) @ a + np.array(dx) @ b
            xx, yy, xy = D11 * ex + D12 * ey, D12 * ex + D11 * ey, MU * t
            s[:, h, :] = np.stack([xx, yy, xy, np.sqrt(xx * xx - xx * yy + yy * yy + 3 * xy * xy)], axis=1)
        return s.ravel()


def solve(name):
    g = Grid(*{'poisson': (120, 120, 1, 1), 'heat': (60, 60, 1, 1), 'elastic': (80, 20, 2, 8)}[name])
    heat = name == 'heat'
    rhs = g.assemble(heat)
    if heat:
        i = np.arange(g.n)
        x, y = (i % (g.nx + 1)) * g.hx, (i // (g.nx + 1)) * g.hy
        u = x * (1 - x) * y * (1 - y)
        for _ in range(50):
            rhs = g.mv(g.b, u)
            rhs[g.fixed] = 0
            r = g.pcg(rhs, u)
    else:
        u = np.zeros(g.n)
        r = g.pcg(rhs, u)
    return u, g.stress(u) if name == 'elastic' else np.empty(0), r


def checksum(v):
    reduced = (v.sum(), np.dot(v, np.arange(len(v)) % 101 + 1), np.dot(v, v))
    k = 1e5 / max(1, len(v))
    return ':'.join(str(math.trunc(k * x + (-0.5 if x < 0 else 0.5))) for x in reduced)


if __name__ == '__main__':
    name = sys.argv[1]
    solve(name)
    t0 = time.perf_counter_ns()
    u, s, residual = solve(name)
    ms = (time.perf_counter_ns() - t0) / 1e6
    print(f'{ms:.6f} {checksum(u)}:{checksum(s)} {residual:.17g}')
