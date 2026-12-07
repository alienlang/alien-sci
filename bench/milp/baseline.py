"""Packed NumPy arm for the dense two-phase/dual-simplex MILP benchmark."""

import heapq
import sys
import time

import numpy as np

EPS = 1e-12


class Dictionary:
    """Nonbasic-column dictionary with structural/slack identities and one artificial column."""

    def __init__(self, d, basic, free):
        self.d, self.basic, self.free = d, basic, free
        self.h, self.w = len(basic), len(free) - 1

    def pivot(self, r, s):
        d = self.d
        z = d[r, s]
        f = d[:, s] / z
        f[r] = 0.0
        d -= f[:, None] * d[r, :]
        d[:, s] = -f
        d[r, s] = 1.0
        d[r, :] /= z
        self.basic[r], self.free[s] = self.free[s], self.basic[r]

    def primal(self, obj):
        d, h, w = self.d, self.h, self.w
        for left in range(10000, 0, -1):
            pick = [j for j in range(w + 1) if self.free[j] >= 0 and d[obj, j] < -EPS]
            if not pick:
                return True
            s = min(pick, key=self.free.__getitem__)
            dust = EPS * max(1.0, float(np.max(np.abs(d[:h, s]))))
            rows = [i for i in range(h) if d[i, s] > dust]
            if not rows:
                raise ValueError("benchmark LP unexpectedly unbounded")
            if left & 63:
                theta = min(max(0.0, d[i, -1] + EPS) / d[i, s] for i in rows)
                viable = [i for i in rows if max(0.0, d[i, -1]) / d[i, s] <= theta]
                r = min(viable, key=lambda i: (-d[i, s], self.basic[i]))
            else:
                r = min(rows, key=lambda i: (max(0.0, d[i, -1]) / d[i, s], self.basic[i]))
            self.pivot(r, s)
        raise ValueError("pivot limit")

    def dual(self):
        d, h, w = self.d, self.h, self.w
        for _ in range(10000):
            rows = [i for i in range(h) if d[i, -1] < -EPS]
            if not rows:
                return True
            r = min(rows, key=self.basic.__getitem__)
            dust = EPS * max([1.0] + [abs(d[r, j]) for j in range(w + 1) if self.free[j] >= 0])
            cols = [j for j in range(w + 1) if self.free[j] >= 0 and d[r, j] < -dust]
            if not cols:
                return False
            s = min(cols, key=lambda j: (max(0.0, d[h, j]) / -d[r, j], self.free[j]))
            self.pivot(r, s)
        raise ValueError("dual pivot limit")

    def append(self, j, direction, bound):
        h, w = self.h, self.w
        d = np.zeros((h + 3, w + 2))
        d[:h, :] = self.d[:h, :]
        d[h + 1, :] = self.d[h, :]
        d[h, -1] = direction * bound
        if j in self.basic:
            d[h, :] -= direction * self.d[self.basic.index(j), :]
            d[h, self.free.index(-1)] = 0.0
        else:
            d[h, self.free.index(j)] = direction
        return Dictionary(d, self.basic + [w + h], self.free.copy())

    def point(self):
        x = np.zeros(self.w)
        for i, j in enumerate(self.basic):
            if 0 <= j < self.w:
                x[j] = max(0.0, self.d[i, -1])
        return x


def cold(a, b, c):
    h, w = a.shape
    d = np.zeros((h + 2, w + 2))
    d[:h, :w], d[:h, w], d[:h, -1] = a, -1.0, b
    d[h, :w], d[h + 1, w] = c, 1.0
    t = Dictionary(d, list(range(w, w + h)), list(range(w)) + [-1])
    r = int(np.argmin(b))
    if b[r] < 0.0:
        t.pivot(r, w)
        t.primal(h + 1)
        if d[h + 1, -1] < -EPS:
            return None
        if -1 in t.basic:
            r = t.basic.index(-1)
            s = max((j for j in range(w + 1) if t.free[j] >= 0), key=lambda j: abs(d[r, j]))
            if d[r, s]:
                d[r, -1] = 0.0
                t.pivot(r, s)
    t.primal(h)
    return t


def benched(a, b, c, k):
    h, w = a.shape
    stack = [(-np.inf, 0, None, ())]
    best, nodes, ticket = np.inf, 0, 1
    while stack:
        lb, _, parent, faces = heapq.heappop(stack)
        if best < np.inf and best - lb <= 1e-9 * max(1.0, abs(best)):
            continue
        nodes += 1
        t = parent.append(*faces[-1]) if parent is not None and -1 not in parent.basic else None
        if t is None or not t.dual():
            aa = np.zeros((h + len(faces), w))
            bb = np.zeros(h + len(faces))
            aa[:h, :], bb[:h] = a, b
            for idx, (j, direction, cap) in enumerate(faces, h):
                aa[idx, j], bb[idx] = direction, direction * cap
            t = cold(aa, bb, c)
            if t is None:
                continue
        x = t.point()
        fl = np.floor(x[:k])
        delta = x[:k] - fl
        v = np.dot(c, x)
        lb = max(lb, v)
        z = x.copy()
        z[:k] = np.floor(z[:k] + 0.5)
        if np.all(a @ z <= b + 1e-7):
            best = min(best, np.dot(c, z))
        if best < np.inf and best - lb <= 1e-9 * max(1.0, abs(best)):
            continue
        d = np.minimum(delta, np.ceil(x[:k]) - x[:k])
        j = int(np.argmax(d))
        if d[j] == 0.0:
            raise ValueError("invalid integral candidate")
        opts = [(j, 1, fl[j]), (j, -1, fl[j] + 1.0)]
        if delta[j] > 0.5:
            opts.reverse()
        for face in opts:
            heapq.heappush(stack, (lb, ticket, t, faces + (face,)))
            ticket += 1
    if not np.isfinite(best) or abs(best - round(best)) > 1e-9:
        raise ValueError("nonintegral or absent objective")
    return round(best), nodes


def read(path):
    with open(path, encoding="ascii") as f:
        vals = np.fromstring(f.read().replace("(", " ").replace(")", " "), sep=" ")
    h, w, k = map(int, vals[:3])
    c = vals[3:3 + w].copy()
    b = np.r_[vals[3 + w:3 + w + h], np.ones(w)]
    a = np.vstack((vals[3 + w + h:].reshape((h, w)), np.eye(w)))
    return a, b, c, k


def main():
    data = read(sys.argv[1])
    reps = int(sys.argv[2])
    for _ in range(12):
        want = benched(*data)
    start = time.perf_counter_ns()
    for _ in range(reps):
        v, n = benched(*data)
        if (v, n) != want:
            raise ValueError("unstable solve")
    print(f"{(time.perf_counter_ns() - start) / (1e6 * reps):.6f} {v}:{n}")


if __name__ == "__main__":
    main()
