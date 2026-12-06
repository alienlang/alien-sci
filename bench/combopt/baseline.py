"""Independent CPython baselines; SciPy is used only by the opt-in assignment oracle."""
from collections import deque
from heapq import heappop, heappush
from pathlib import Path
from time import perf_counter_ns
import random
import sys


def residual(n, edges):
    adj = [[] for _ in range(n)]
    arcs = []
    for u, v, cap, cost in edges:
        adj[u].append(len(arcs))
        arcs.append([v, cap, cost])
        adj[v].append(len(arcs))
        arcs.append([u, 0, -cost])
    return adj, arcs


def dinic(n, edges):
    adj, arcs = residual(n, edges)
    sink, total = n - 1, 0
    while True:
        level = [-1] * n
        level[0] = 0
        bfs = deque([0])
        while bfs:
            u = bfs.popleft()
            for a in adj[u]:
                v, cap, _ = arcs[a]
                if cap and level[v] < 0:
                    level[v] = level[u] + 1
                    bfs.append(v)
        if level[sink] == -1:
            return total
        cursor = [0] * n

        def send(u, limit):
            if u == sink:
                return limit
            row = adj[u]
            while cursor[u] < len(row):
                a = row[cursor[u]]
                v, cap, _ = arcs[a]
                if cap and level[v] == level[u] + 1:
                    delta = send(v, min(cap, limit))
                    if delta:
                        arcs[a][1] -= delta
                        arcs[a ^ 1][1] += delta
                        return delta
                cursor[u] += 1
            return 0

        while delta := send(0, 1 << 30):
            total += delta


def min_cost(n, edges):
    adj, arcs = residual(n, edges)
    potential = [0] * n
    for _ in range(n):
        changed = False
        for u, v, cap, cost in edges:
            d = potential[u] + cost
            if cap and d < potential[v]:
                potential[v] = d
                changed = True
        if not changed:
            break
    else:
        raise AssertionError("negative cycle")
    value = total = 0
    sink = n - 1
    inf = 1 << 29
    while True:
        dist = [inf] * n
        parent = [-1] * n
        dist[0], heap = 0, [(0, 0)]
        while heap:
            d, u = heappop(heap)
            if d != dist[u]:
                continue
            if u == sink:
                break
            key = d + potential[u]
            for a in adj[u]:
                v, cap, cost = arcs[a]
                cand = key + cost - potential[v]
                if cap and cand < dist[v]:
                    dist[v], parent[v] = cand, a
                    heappush(heap, (cand, v))
        if dist[sink] == inf:
            return value, total
        cutoff = dist[sink]
        for i, d in enumerate(dist):
            potential[i] += min(d, cutoff)
        v, path, delta = sink, [], inf
        while v:
            a = parent[v]
            path.append(a)
            delta = min(delta, arcs[a][1])
            v = arcs[a ^ 1][0]
        for a in path:
            arcs[a][1] -= delta
            arcs[a ^ 1][1] += delta
            total += arcs[a][2] * delta
        value += delta


def hungarian(n, cost):
    u, v, p, way, slack, used = ([0] * (n + 1) for _ in range(6))
    for i in range(1, n + 1):
        p[0], j = i, 0
        while True:
            used[j] = i
            r, delta, k = p[j], 1 << 30, 0
            off = (r - 1) * n - 1
            ur = u[r]
            for c in range(1, n + 1):
                if used[c] != i:
                    x = cost[off + c] - ur - v[c]
                    if not j or x < slack[c]:
                        slack[c], way[c] = x, j
                    if slack[c] < delta:
                        delta, k = slack[c], c
            for c in range(n + 1):
                if used[c] == i:
                    u[p[c]] += delta
                    v[c] -= delta
                else:
                    slack[c] -= delta
            j = k
            if not p[j]:
                break
        while j:
            p[j], j = p[way[j]], way[j]
    return sum(cost[(p[j] - 1) * n + j - 1] for j in range(1, n + 1))


EPS = 1e-9


def relaxation(model, zeros, ones):
    A, b, c = model
    n, width = len(c), len(c) + 2
    m, rhs = len(A) + len(c), n + 1
    lo = [(ones >> j) & 1 for j in range(n)]
    d = [[float(x) for x in row] + [-1.0, float(bi - sum(x * y for x, y in zip(row, lo)))]
         for row, bi in zip(A, b)]
    for j in range(n):
        row = [0.0] * width
        row[j], row[n], row[rhs] = 1.0, -1.0, float(1 - (((zeros | ones) >> j) & 1))
        d.append(row)
    d += [[float(x) for x in c] + [0.0, 0.0], [0.0] * n + [1.0, 0.0]]
    basic, nonbasic = list(range(n, n + m)), list(range(n)) + [-1]

    def pivot(r, s):
        pr = d[r]
        inv = 1 / pr[s]
        for i, row in enumerate(d):
            if i != r and row[s]:
                factor = row[s] * inv
                for j in range(width):
                    if j != s:
                        row[j] -= pr[j] * factor
                row[s] = -factor
        for j in range(width):
            if j != s:
                pr[j] *= inv
        pr[s] = inv
        basic[r], nonbasic[s] = nonbasic[s], basic[r]

    def simplex(phase):
        obj = d[m + (phase == 1)]
        for _ in range(10000):
            eligible = [i for i, x in enumerate(obj[:n + 1]) if x < -EPS and (phase == 1 or nonbasic[i] >= 0)]
            if not eligible:
                return True
            s = min(eligible, key=nonbasic.__getitem__)
            r, ratio = -1, float('inf')
            for i in range(m):
                if d[i][s] > EPS:
                    q = d[i][rhs] / d[i][s]
                    if q < ratio - EPS or (abs(q - ratio) <= EPS and basic[i] < basic[r]):
                        r, ratio = i, q
            if r == -1:
                return False
            pivot(r, s)
        raise AssertionError("pivot budget")

    r = min(range(m), key=lambda i: d[i][rhs])
    if d[r][rhs] < -EPS:
        pivot(r, n)
        if not simplex(1) or d[m + 1][rhs] < -EPS:
            return None
        if -1 in basic:
            r = basic.index(-1)
            for s in range(n + 1):
                if abs(d[r][s]) > EPS:
                    pivot(r, s)
                    break
    if not simplex(2):
        raise AssertionError("unexpected unbounded binary relaxation")
    for i, j in enumerate(basic):
        if 0 <= j < n:
            lo[j] += d[i][rhs]
    return lo, sum(v * x for v, x in zip(c, lo))


def branch_and_bound(model):
    heap = [(float('-inf'), 0, 0, 0)]
    ticket, best = 1, float('inf')
    while heap:
        lower, _, zeros, ones = heappop(heap)
        if lower > best + EPS:
            break
        sol = relaxation(model, zeros, ones)
        if sol is None or sol[1] > best + EPS:
            continue
        x, bound = sol
        frac = [abs(v - round(v)) for v in x]
        j = max(range(len(frac)), key=frac.__getitem__)
        if frac[j] <= EPS:
            best = min(best, round(bound))
        else:
            heappush(heap, (bound, ticket, zeros | (1 << j), ones))
            heappush(heap, (bound, ticket + 1, zeros, ones | (1 << j)))
            ticket += 2
    assert isinstance(best, int)
    return best


def read_models(data):
    models = []
    for _ in range(next(data)):
        n, m = next(data), next(data)
        models.append(([[next(data) for _ in range(n)] for _ in range(m)],
                       [next(data) for _ in range(m)], [next(data) for _ in range(n)]))
    return models


def exhaustive_milp(path):
    """Check the classic fixtures by integer-only enumeration, not by simplex."""
    data = iter(map(int, Path(path).read_bytes().split()))
    out = []
    for A, b, c in read_models(data):
        best = None
        for mask in range(1 << len(c)):
            selected = [j for j in range(len(c)) if mask & (1 << j)]
            value = sum(c[j] for j in selected)
            if best is not None and value >= best:
                continue
            if all(sum(row[j] for j in selected) <= rhs for row, rhs in zip(A, b)):
                best = value
        assert best is not None
        out.append(best)
    print(','.join(map(str, out)))


def measure(kind, path):
    data = iter(map(int, Path(path).read_bytes().split()))
    if kind == "milp":
        models = read_models(data)
        start = perf_counter_ns()
        value = [branch_and_bound(m) for m in models]
    elif kind == "assignment":
        n, cost = next(data), list(data)
        start = perf_counter_ns()
        value = [hungarian(n, cost)]
    else:
        n, m = next(data), next(data)
        edges = [tuple(next(data) for _ in range(4)) for _ in range(m)]
        start = perf_counter_ns()
        value = min_cost(n, edges) if kind == "min-cost" else [dinic(n, edges)]
    elapsed = perf_counter_ns() - start
    print(elapsed, ",".join(map(str, value)))


def scipy_oracle():
    try:
        import numpy as np
        from scipy.optimize import linear_sum_assignment
    except ImportError:
        return 77
    print(''';;; Optional live SciPy objective oracle, generated from deterministic matrices.
(import exp.assign :as a)
(import exp.combopt_limits :as lim)
(import result :as res)
;; Checks reproducible rectangular and square signed SciPy cases independently.
(def- verify ((r i64) (c i64) (mode sym) (value f64) (data f64-vec)) -> bool
  (match (a/assign-linear-sum data r c mode (lim/opt-limits))
    ((res/Ok s) (f64= (f64 (a/assignment-value s)) value)) ((res/Err _) nil)))
;; Every mode and shape must agree with SciPy's independently selected objective.
(def main () -> str
  (if (and''')
    rng = random.Random(3924)
    for seed in range(48):
        r, c = rng.randrange(1, 24), rng.randrange(1, 24)
        if seed % 3 == 0:
            c = r
        data = [rng.randrange(-400, 401) / 8 for _ in range(r * c)]
        cost = np.array(data, dtype=np.float64).reshape(r, c)
        row, col = linear_sum_assignment(cost, maximize=bool(seed % 2))
        value = float(cost[row, col].sum())
        vals = " ".join(map(str, data))
        print(f"    (verify {r} {c} '{'max' if seed % 2 else 'min'} {value} (f64-vec-from-list (list {vals})))")
    print('  ) "COMBOPT_SCIPY_OK cases=48" (error "SciPy assignment mismatch")))')
    return 0


if __name__ == "__main__":
    if sys.argv[1:] == ["scipy-oracle"]:
        sys.exit(scipy_oracle())
    if len(sys.argv) == 3 and sys.argv[1] == 'exhaustive-milp':
        exhaustive_milp(sys.argv[2])
    else:
        measure(*sys.argv[1:])
