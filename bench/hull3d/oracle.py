#!/usr/bin/env python3
"""Regenerate exact sign pairs and independent SciPy geometry references.

Run from the project root with an interpreter that has numpy and scipy.
The Alien tests pin the printed fixtures, so the ordinary test gate needs neither.
"""
from fractions import Fraction
from itertools import combinations, permutations, product


def step(s):
    return (1664525 * s + 1013904223) & 0xFFFFFFFF


def predicate_sites(group, case):
    state = 12345 + case * 971
    scale = (1.0, 1.0, 1.0, 1.0, 1.0, 5e-324, 1e100, 1e-100, 1e150, 1e-150, 1.0, 1e308)[group]
    out = []
    for i in range(5):
        state = step(state)
        m = (state >> 16) & 31
        coords = tuple(((state >> j) & 31) - 16 for j in (1, 7, 13))
        x, y, z = tuple(c / 16.0 for c in coords)
        delta = -1.7763568394002505e-15 if case & 1 else 1.7763568394002505e-15
        if group in (1, 2):
            z = x + 2.0 * y + (delta if group == 2 and i == 3 else 0.0)
        elif group in (3, 4):
            x, y, z = tuple((1.0 if axis == m % 3 else 2.0) * (-1.0 if state & (1 << (axis + 25)) else 1.0)
                            for axis in range(3))
            if group == 4 and i == 4:
                z += delta
        elif group == 5:
            x, y, z = coords
        elif group == 10:
            x *= 1e150
            y *= 1e-150
        out.append((x * scale, y * scale, z * scale))
    return out


def determinant(rows):
    n = len(rows)
    return sum((-1) ** sum(i > j for i, j in combinations(order, 2)) * _product(rows[i][j] for i, j in enumerate(order))
               for order in permutations(range(n)))


def _product(xs):
    v = 1
    for x in xs:
        v *= x
    return v


def signs(pts):
    rows = [tuple(map(Fraction.from_float, p)) for p in pts]
    orientation = determinant([(1, *p) for p in rows[:4]])
    sphere = -determinant([(*p, sum(c * c for c in p), 1) for p in rows])
    return ''.join('012'[(v > 0) - (v < 0) + 1] for v in (orientation, sphere))


def random_points(n):
    state = 12345
    for _ in range(n):
        point = []
        for _ in range(3):
            state = step(state)
            point.append((state >> 8) / 16777216.0)
        yield point


def signed_cyclic(p):
    for i in range(3):
        for a, b, c in product((1, -1), repeat=3):
            yield tuple(s * p[(j + i) % 3] for j, s in enumerate((a, b, c)))


def polar_vertices(normals):
    for rows in combinations([tuple(map(Fraction.from_float, row)) for row in normals], 3):
        d = determinant(rows)
        if not d:
            continue
        v = [determinant([tuple(1 if j == k else row[j] for j in range(3)) for row in rows]) / d for k in range(3)]
        if all(sum(Fraction.from_float(c) * v[j] for j, c in enumerate(row)) <= 1 for row in normals):
            yield tuple(map(float, v))


def main():
    for k in range(12):
        print(f'(({k}) "{"".join(signs(predicate_sites(k, i)) for i in range(64))}")')
    from scipy.spatial import ConvexHull, Delaunay
    phi = float.fromhex('0x1.9e3779b97f4a8p+0')
    ico = list(dict.fromkeys(signed_cyclic((0.0, 1.0, phi))))
    sphere = list(dict.fromkeys(signed_cyclic((1.0, 2.0, 2.0))))
    for key, pts in [('random2000', list(random_points(2000))), ('icosahedron', ico), ('lattice sphere', sphere),
                     ('dodecahedron', list(dict.fromkeys(polar_vertices(ico))))]:
        h = ConvexHull(pts)
        print(key, repr(float(h.volume)), repr(float(h.area)))
    for n in (125, 500):
        t = Delaunay(list(random_points(n)))
        print('random Delaunay', n, len(t.simplices))


if __name__ == '__main__':
    main()
