"""Six-language SMT workload reference. See README.md for shared case generation."""
import sys


def root(p, x):
    while p[x] != x:
        x = p[x]
    return x


def merge(p, x, y):
    a, b = root(p, x), root(p, y)
    p[b] = a
    return a != b


def euf(k):
    p, sig, prev = list(range(400)), [], 0
    merge(p, 0, 1)
    for i in range(66):
        x = 4 + 6 * i
        merge(p, x, x + 1)
        merge(p, x, x + 2)
        if not (k % 2 and i == 65):
            merge(p, x + 1, x + 3)
            merge(p, x + 2, x + 3)
        sig.extend(((x, prev, x + 4), (x + 3, prev + 1, x + 5)))
        prev = x + 4
    while True:
        changed = False
        for i, (a, b, v) in enumerate(sig):
            for c, d, w in sig[:i]:
                if root(p, a) == root(p, c) and root(p, b) == root(p, d):
                    changed = merge(p, v, w) or changed
        if not changed:
            return root(p, 398) != root(p, 399)


def lra(k):
    s = k + 1

    def step():
        nonlocal s
        s = (s * 1664525 + 1013904223) & 0xFFFFFFFF
        return s

    def pot(i):
        return (19 * i + k) % 11 - 5

    edges = []
    for i in range(24):
        if k % 2 and i >= 22:
            edges.append((0, 1, 0) if i == 22 else (1, 0, -1))
        else:
            u = (step() >> 16) % 12
            v = (u + 1 + (step() >> 16) % 11) % 12
            c = step()
            extra = (c >> 16) & 3
            w = 65536 * (pot(v) - pot(u) + extra) - int(extra > 0 and (c >> 20) & 1)
            edges.append((u, v, w))
    d = [0] * 12
    for _ in range(12):
        changed = False
        for u, v, w in edges:
            if d[u] + w < d[v]:
                d[v], changed = d[u] + w, True
        if not changed:
            return True
    return False


def combined(k):
    a, c, gap = k % 7, (5 * k) % 11, (k // 3) % 4
    b, d = a + 2 + (k // 4) % 3, c + 1 + (k // 5) % 4
    return any(x > 0 and x >= gap for x in (d - b, c - b, d - a))


if __name__ == "__main__":
    cases = {"euf": (50, euf), "lra": (100, lra), "combined": (40, combined)}
    if len(sys.argv) != 2 or sys.argv[1] not in cases:
        sys.exit(2)
    phase = sys.argv[1]
    n, solve = cases[phase]
    h, count = 2166136261, 0
    for i in range(n):
        yes = int(solve(i))
        count += yes
        h = ((h ^ yes) * 16777619) & 0xFFFFFFFF
    print(phase, n, count, h)
