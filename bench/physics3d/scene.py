"""Scalar reference for the three checked physics3d fixtures. NumPy quantizes snapshots."""
from __future__ import annotations

from math import sqrt
from typing import NamedTuple


class V(NamedTuple):
    x: float
    y: float
    z: float


class Q(NamedTuple):
    w: float
    v: V


class M(NamedTuple):
    x: V
    y: V
    z: V


class Body(NamedTuple):
    kind: int
    mass: float
    mu: float
    size: V
    inertia: V
    inv: V
    p: V
    q: Q
    v: V
    w: V


class Frame(NamedTuple):
    basis: M
    iw: M
    lo: V
    hi: V


class Hit(NamedTuple):
    p: V
    d: float


class Patch(NamedTuple):
    n: V
    count: int


class Sat(NamedTuple):
    n: V
    d: float
    a: int
    b: int


class Motion(NamedTuple):
    v: V
    w: V
    pv: V
    pw: V


class Duo(NamedTuple):
    a: Motion
    b: Motion


class Row(NamedTuple):
    n: V
    ra: V
    rb: V
    va: V
    vb: V
    wa: V
    wb: V
    k: float


class Contact(NamedTuple):
    n: Row
    u: Row
    v: Row
    mk: float
    mt: float
    bias: float
    pa: V
    pb: V
    jn: float
    ju: float
    jv: float
    jp: float


class Store(NamedTuple):
    n: V
    pa: V
    pb: V
    jn: float
    jt: V


class Group(NamedTuple):
    a: int
    b: int
    begin: int
    end: int
    mu: float


class Joint(NamedTuple):
    axis: Row
    k: float
    target: float
    j: float


# Vector operations keep the same summation order on all five reference targets.
def zero() -> V:
    return V(0.0, 0.0, 0.0)


def add(a: V, b: V) -> V:
    return V(a.x + b.x, a.y + b.y, a.z + b.z)


def sub(a: V, b: V) -> V:
    return V(a.x - b.x, a.y - b.y, a.z - b.z)


def scale(a: V, s: float) -> V:
    return V(a.x * s, a.y * s, a.z * s)


def dot(a: V, b: V) -> float:
    return (a.x * b.x + a.y * b.y) + a.z * b.z


def cross(a: V, b: V) -> V:
    return V(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)


def sq(a: V) -> float:
    return dot(a, a)


def absf(x: float) -> float:
    return 0.0 - x if x < 0.0 else x


def lo(a: float, b: float) -> float:
    return a if a < b else b


def hi(a: float, b: float) -> float:
    return a if a > b else b


def clamp(x: float, a: float, b: float) -> float:
    return lo(b, hi(a, x))


def unit(a: V, backup: V) -> V:
    n: float = sq(a)
    return scale(a, 1.0 / sqrt(n)) if n > 1e-300 else backup


def absv(a: V) -> V:
    return V(absf(a.x), absf(a.y), absf(a.z))


def component(v: V, i: int) -> float:
    return v.x if i == 0 else (v.y if i == 1 else v.z)


def column(m: M, i: int) -> V:
    return m.x if i == 0 else (m.y if i == 1 else m.z)


def basis(i: int) -> V:
    return V(1.0, 0.0, 0.0) if i == 0 else (V(0.0, 1.0, 0.0) if i == 1 else V(0.0, 0.0, 1.0))


def sgn(x: float) -> float:
    return -1.0 if x < 0.0 else 1.0


def splat(x: float) -> V:
    return V(x, x, x)


# Quaternion drift integrates at fixed world L, with the same roundoff-sensitive staging as the engine.
def identity() -> Q:
    return Q(1.0, zero())


def rotate(q: Q, v: V) -> V:
    a: V = scale(cross(q.v, v), 2.0)
    return add(add(v, scale(a, q.w)), cross(q.v, a))


def unrotate(q: Q, v: V) -> V:
    return rotate(Q(q.w, scale(q.v, -1.0)), v)


def diag(a: V, b: V) -> V:
    return V(a.x * b.x, a.y * b.y, a.z * b.z)


def inertia_apply(q: Q, i: V, w: V) -> V:
    return rotate(q, diag(i, unrotate(q, w)))


def renorm(q: Q) -> Q:
    a: float = 1.0 / sqrt(q.w * q.w + sq(q.v))
    return Q(q.w * a, scale(q.v, a))


def deriv(a: Q, inv: V, l: V) -> Q:
    q: Q = renorm(a)
    w: V = scale(inertia_apply(q, inv, l), 0.5)
    return Q(0.0 * q.w - dot(w, q.v), add(add(scale(q.v, 0.0), scale(w, q.w)), cross(w, q.v)))


def qadd(a: Q, b: Q, s: float) -> Q:
    return Q(a.w + b.w * s, add(a.v, scale(b.v, s)))


def drift_rotation(a: Q, inv: V, l: V, dt: float) -> Q:
    if sq(l) == 0.0:
        return a
    h: float = dt * 0.5
    k1: Q = deriv(a, inv, l)
    k2: Q = deriv(qadd(a, k1, h), inv, l)
    k3: Q = deriv(qadd(a, k2, h), inv, l)
    k4: Q = deriv(qadd(a, k3, dt), inv, l)
    s: float = dt / 6.0
    return renorm(qadd(qadd(qadd(qadd(a, k1, s), k2, 2.0 * s), k3, 2.0 * s), k4, s))


def mv(m: M, b: V) -> V:
    return add(add(scale(m.x, b.x), scale(m.y, b.y)), scale(m.z, b.z))


def frame(b: Body) -> Frame:
    r: M = M(rotate(b.q, basis(0)), rotate(b.q, basis(1)), rotate(b.q, basis(2)))
    x: V = V(r.x.x, r.y.x, r.z.x)
    y: V = V(r.x.y, r.y.y, r.z.y)
    z: V = V(r.x.z, r.y.z, r.z.z)
    iw: M = M(mv(r, diag(b.inv, x)), mv(r, diag(b.inv, y)), mv(r, diag(b.inv, z)))
    e: V = mv(M(absv(r.x), absv(r.y), absv(r.z)), b.size) if b.kind == 0 else splat(b.size.x)
    return Frame(r, iw, sub(b.p, e), add(b.p, e))


# Assemble the same three deterministic scenes. Kinds are 0 (box), 1 (sphere), 2 (plane).
def solid(kind: int, size: V, p: V, v: V, mu: float) -> Body:
    rr: float = size.x * size.x
    mm: float = 1.0 / 3.0
    yy: float = size.y * size.y
    zz: float = size.z * size.z
    ii: V = V(mm * (yy + zz), mm * (rr + zz), mm * (rr + yy)) if kind == 0 else splat(0.4 * rr)
    inv: V = V(1.0 / ii.x, 1.0 / ii.y, 1.0 / ii.z)
    return Body(kind, 1.0, mu, size, ii, inv, p, identity(), v, zero())


def fixed(kind: int, p: V, q: Q, mu: float) -> Body:
    return Body(kind, 0.0, mu, splat(0.14), zero(), zero(), p, q, zero(), zero())


def fixture(scene: int, bs: list[Body]) -> int:
    if scene == 0:
        bs[0] = fixed(2, zero(), identity(), 0.65)
        k: int = 1
        for row in range(0, 8):
            for i in range(0, 8 - row):
                p: V = V(float(i) - 0.5 * float(7 - row), 0.4999 + 0.9999 * float(row), 0.04 * float(row & 1))
                bs[k] = solid(0, V(0.5, 0.5, 0.55), p, zero(), 0.65)
                k += 1
        return 37
    if scene == 1:
        bs[0] = fixed(2, zero(), identity(), 0.45)
        bs[1] = fixed(2, V(-2.0, 0.0, 0.0), Q(0.5, V(-0.5, -0.5, -0.5)), 0.45)
        bs[2] = fixed(2, V(2.0, 0.0, 0.0), Q(0.5, V(0.5, -0.5, 0.5)), 0.45)
        bs[3] = fixed(2, V(0.0, 0.0, -1.6), Q(0.5, V(0.5, 0.5, 0.5)), 0.45)
        bs[4] = fixed(2, V(0.0, 0.0, 1.6), Q(0.5, V(-0.5, -0.5, 0.5)), 0.45)
        for i in range(0, 192):
            a: int = i % 8
            b: int = (i // 8) % 6
            d: int = i // 48
            x: float = (-1.75 + 0.5 * float(a)) + 0.03 * float(d & 1)
            y: float = (0.24 + 0.45 * float(d)) + 0.005 * float(i % 7)
            z: float = (-1.375 + 0.55 * float(b)) + -0.025 * float(d & 1)
            v: V = V(0.17 * float((i % 5) - 2), 0.0, 0.13 * float((i % 7) - 3))
            bs[i + 5] = solid(1, splat(0.225), V(x, y, z), v, 0.45)
        return 197
    bs[0] = fixed(1, V(0.0, 10.0, 0.0), identity(), 0.25)
    for i in range(1, 32):
        d: float = float(i)
        bs[i] = solid(1, splat(0.14), V(0.33 * d, 10.0 + -0.19 * d, 0.08 * d),
                      V(0.0, 0.0, 0.015 * float((i % 9) - 4)), 0.25)
    return 32


# Narrow phase. Reference fixtures need only sphere/sphere, box/box, and plane pairs.
def box_rad(m: M, half: V, n: V) -> float:
    return dot(half, V(absf(dot(m.x, n)), absf(dot(m.y, n)), absf(dot(m.z, n))))


def hit(n: V, a: V, b: V, d: float, out: list[Hit]) -> Patch:
    out[0] = Hit(add(a, scale(sub(b, a), 0.5)), d)
    return Patch(n, 1)


def sphere_pair(a: Body, b: Body, out: list[Hit]) -> Patch:
    d: V = sub(b.p, a.p)
    dd: float = sq(d)
    rr: float = a.size.x + b.size.x
    if dd > rr * rr:
        return Patch(zero(), 0)
    n: V = unit(d, basis(0))
    return hit(n, add(a.p, scale(n, a.size.x)), sub(b.p, scale(n, b.size.x)), hi(0.0, rr - sqrt(dd)), out)


def reduce_hits(out: list[Hit], nn: int, chosen: list[Hit]) -> int:
    used: int = 0
    count: int = 0
    while count < 4:
        best: int = -1
        top: float = -1.0
        for i in range(0, nn):
            if (used & (1 << i)) == 0:
                h: Hit = out[i]
                s: float = h.d
                if count > 0:
                    s = 1e300
                    for j in range(0, count):
                        s = lo(sq(sub(h.p, chosen[j].p)), s)
                if s > top:
                    best = i
                    top = s
        if best < 0 or (count > 0 and top == 0.0):
            break
        chosen[count] = out[best]
        count += 1
        used |= 1 << best
    for i in range(0, count):
        out[i] = chosen[i]
    return count


def plane_pair(a: Body, r: M, o: V, n: V, out: list[Hit], chosen: list[Hit]) -> Patch:
    delta: V = sub(a.p, o)
    if a.kind == 1:
        d: float = dot(delta, n) - a.size.x
        if d > 0.0:
            return Patch(n, 0)
        s: V = sub(a.p, scale(n, a.size.x))
        out[0] = Hit(sub(s, scale(n, d)), hi(0.0, 0.0 - d))
        return Patch(n, 1)
    if dot(delta, n) > box_rad(r, a.size, n):
        return Patch(n, 0)
    count: int = 0
    for i in range(0, 8):
        x: float = a.size.x * (-1.0 if (i & 1) == 0 else 1.0)
        y: float = a.size.y * (-1.0 if (i & 2) == 0 else 1.0)
        z: float = a.size.z * (-1.0 if (i & 4) == 0 else 1.0)
        p: V = add(delta, mv(r, V(x, y, z)))
        d: float = dot(p, n)
        if d <= 0.0:
            out[count] = Hit(add(o, sub(p, scale(n, d))), 0.0 - d)
            count += 1
    return Patch(n, reduce_hits(out, count, chosen))


def parallel_edge(squared_sine: float) -> bool:
    return squared_sine <= 1e-12


def sat(a: Body, b: Body, ra: M, rb: M, begin: int, end: int, previous: Sat) -> Sat:
    s: Sat = previous
    delta: V = sub(b.p, a.p)
    for i in range(begin, end):
        if s.d < 0.0:
            break
        ia: int = i if i < 3 else (-1 if i < 6 else (i - 6) // 3)
        ib: int = -1 if i < 3 else (i - 3 if i < 6 else (i - 6) % 3)
        d: V = column(ra, ia) if ib < 0 else (column(rb, ib) if ia < 0 else cross(column(ra, ia), column(rb, ib)))
        ll: float = sq(d)
        if ll != 0.0 and not (ia >= 0 and ib >= 0 and parallel_edge(ll)):
            n: V = scale(d, 1.0 / sqrt(ll))
            t: float = dot(delta, n)
            dep: float = (box_rad(ra, a.size, n) + box_rad(rb, b.size, n)) - absf(t)
            edge: float = 0.05 * s.d if ia >= 0 and ib >= 0 and (s.a < 0 or s.b < 0) else 0.0
            if dep < 0.0:
                return Sat(n, dep, ia, ib)
            if dep < s.d - edge:
                s = Sat(scale(n, sgn(t)), dep, ia, ib)
    return s


def clip(src: list[V], dst: list[V], count: int, n: V, d: float) -> int:
    if count == 0:
        return 0
    prev: V = src[count - 1]
    pd: float = dot(prev, n) - d
    total: int = 0
    for i in range(0, count):
        p: V = src[i]
        sd: float = dot(p, n) - d
        if (pd <= 0.0) != (sd <= 0.0):
            dst[total] = add(prev, scale(sub(p, prev), pd / (pd - sd)))
            total += 1
        if sd <= 0.0:
            dst[total] = p
            total += 1
        prev = p
        pd = sd
    return total


def face(a: Body, b: Body, ra: M, rb: M, i: int, n: V, out: list[Hit], chosen: list[Hit], xs: list[V], ys: list[V]) -> int:
    x: float = absf(dot(rb.x, n))
    y: float = absf(dot(rb.y, n))
    z: float = absf(dot(rb.z, n))
    f: int = (0 if x >= z else 2) if x >= y else (1 if y >= z else 2)
    j: int = (f + 1) % 3
    k: int = (f + 2) % 3
    u: V = column(rb, f)
    v: V = scale(column(rb, j), component(b.size, j))
    w: V = scale(column(rb, k), component(b.size, k))
    p: V = sub(sub(b.p, a.p), scale(u, sgn(dot(u, n)) * component(b.size, f)))
    xs[0] = sub(sub(p, v), w)
    xs[1] = sub(add(p, v), w)
    xs[2] = add(add(p, v), w)
    xs[3] = add(sub(p, v), w)
    j = (i + 1) % 3
    k = (i + 2) % 3
    u = column(ra, j)
    v = column(ra, k)
    du: float = component(a.size, j)
    dv: float = component(a.size, k)
    m: int = clip(xs, ys, 4, u, du)
    m = clip(ys, xs, m, scale(u, -1.0), du)
    m = clip(xs, ys, m, v, dv)
    m = clip(ys, xs, m, scale(v, -1.0), dv)
    count: int = 0
    for k in range(0, m):
        p = xs[k]
        d: float = component(a.size, i) - dot(p, n)
        if d >= -1e-10:
            out[count] = Hit(add(a.p, add(p, scale(n, 0.5 * d))), hi(0.0, d))
            count += 1
    return reduce_hits(out, count, chosen)


def edge_center(a: Body, r: M, i: int, n: V) -> V:
    j: int = (i + 1) % 3
    k: int = (i + 2) % 3
    u: V = column(r, j)
    v: V = column(r, k)
    return add(a.p, add(scale(u, sgn(dot(u, n)) * component(a.size, j)), scale(v, sgn(dot(v, n)) * component(a.size, k))))


def edge(a: Body, b: Body, ra: M, rb: M, s: Sat, out: list[Hit]) -> Patch:
    u: V = column(ra, s.a)
    v: V = column(rb, s.b)
    h: float = component(a.size, s.a)
    k: float = component(b.size, s.b)
    p: V = edge_center(a, ra, s.a, s.n)
    q: V = edge_center(b, rb, s.b, scale(s.n, -1.0))
    d: V = sub(p, q)
    uv: float = dot(u, v)
    ud: float = dot(u, d)
    vd: float = dot(v, d)
    x: float = clamp((uv * vd - ud) / sq(cross(u, v)), 0.0 - h, h)
    y: float = clamp(vd + uv * x, 0.0 - k, k)
    xx: float = clamp(uv * y - ud, 0.0 - h, h)
    return hit(s.n, add(p, scale(u, xx)), add(q, scale(v, y)), s.d, out)


def support(a: Body, m: M, n: V) -> V:
    return add(edge_center(a, m, 0, n), scale(m.x, sgn(dot(m.x, n)) * a.size.x))


def clamp_to_face(a: Body, r: M, i: int, n: V, p: V) -> V:
    j: int = (i + 1) % 3
    k: int = (i + 2) % 3
    u: V = column(r, i)
    v: V = column(r, j)
    w: V = column(r, k)
    d: V = sub(p, a.p)
    hv: float = component(a.size, j)
    hw: float = component(a.size, k)
    y: float = clamp(dot(d, v), 0.0 - hv, hv)
    z: float = clamp(dot(d, w), 0.0 - hw, hw)
    return add(add(a.p, scale(u, sgn(dot(u, n)) * component(a.size, i))), add(scale(v, y), scale(w, z)))


def face_patch(a: Body, b: Body, ra: M, rb: M, s: Sat, out: list[Hit], chosen: list[Hit], xs: list[V], ys: list[V]) -> Patch:
    neg: V = scale(s.n, -1.0)
    if s.a >= 0:
        na: int = face(a, b, ra, rb, s.a, s.n, out, chosen, xs, ys)
        if na == 0:
            p: V = support(b, rb, neg)
            return hit(s.n, clamp_to_face(a, ra, s.a, s.n, p), p, s.d, out)
        return Patch(s.n, na)
    nb: int = face(b, a, rb, ra, s.b, neg, out, chosen, xs, ys)
    if nb == 0:
        p: V = support(a, ra, s.n)
        return hit(s.n, clamp_to_face(b, rb, s.b, neg, p), p, s.d, out)
    return Patch(s.n, nb)


def narrow(a: Body, b: Body, ra: M, rb: M, out: list[Hit], chosen: list[Hit], xs: list[V], ys: list[V]) -> Patch:
    if a.kind == 2:
        return plane_pair(b, rb, a.p, ra.y, out, chosen)
    if a.kind == 1:
        return sphere_pair(a, b, out)
    f: Sat = sat(a, b, ra, rb, 0, 6, Sat(basis(0), 1e300, -1, -1))
    s: Sat = sat(a, b, ra, rb, 6, 15, f)
    if s.d < 0.0:
        return Patch(s.n, 0)
    if s.a >= 0 and s.b >= 0 and not parallel_edge(sq(cross(column(ra, s.a), column(rb, s.b)))):
        return edge(a, b, ra, rb, s, out)
    return face_patch(a, b, ra, rb, f, out, chosen, xs, ys)


# Sweep and prune sorts finite X intervals stably, then checks both other axes and the plane lane.
def sort_ids(fs: list[Frame], ids: list[int], temp: list[int], begin: int, n: int) -> None:
    for i in range(0, n):
        ids[i] = i + begin
    width: int = 1
    while width < n:
        base: int = 0
        while base < n:
            lhs: int = base
            rhs: int = min(base + width, n)
            middle: int = rhs
            end: int = min(base + width + width, n)
            for i in range(base, end):
                if lhs < middle and (rhs >= end or fs[ids[lhs]].lo.x <= fs[ids[rhs]].lo.x):
                    temp[i] = ids[lhs]
                    lhs += 1
                else:
                    temp[i] = ids[rhs]
                    rhs += 1
            base = end
        for i in range(0, n):
            ids[i] = temp[i]
        width *= 2


def overlap(a: Frame, b: Frame) -> bool:
    return a.lo.y <= b.hi.y and b.lo.y <= a.hi.y and a.lo.z <= b.hi.z and b.lo.z <= a.hi.z


def plane_overlaps(b: Frame, a: Body, n: V) -> bool:
    p: V = V(b.hi.x if n.x < 0.0 else b.lo.x, b.hi.y if n.y < 0.0 else b.lo.y, b.hi.z if n.z < 0.0 else b.lo.z)
    return dot(sub(p, a.p), n) <= 0.0


def pairs(bs: list[Body], fs: list[Frame], ids: list[int], temp: list[int], pa: list[int], pb: list[int], planes: int, count: int) -> int:
    n: int = count - planes
    sort_ids(fs, ids, temp, planes, n)
    size: int = 0
    for i in range(0, n):
        a: int = ids[i]
        f: Frame = fs[a]
        for j in range(0, planes):
            if plane_overlaps(f, bs[j], fs[j].basis.y):
                pa[size] = j
                pb[size] = a
                size += 1
        for j in range(i + 1, n):
            b: int = ids[j]
            if fs[b].lo.x > f.hi.x:
                break
            if overlap(f, fs[b]):
                pa[size] = min(a, b)
                pb[size] = max(a, b)
                size += 1
    return size


# Effective-mass rows and PGS. Tangential increments take a trace-bounded step before disk projection.
def row(a: Body, b: Body, fa: Frame, fb: Frame, ra: V, rb: V, n: V) -> Row:
    u: V = cross(ra, n)
    v: V = cross(rb, n)
    va: V = scale(n, a.mass)
    vb: V = scale(n, b.mass)
    wa: V = mv(fa.iw, u)
    wb: V = mv(fb.iw, v)
    k: float = dot(n, add(va, vb)) + (dot(u, wa) + dot(v, wb))
    return Row(n, u, v, va, vb, wa, wb, k)


def inv_k(k: float) -> float:
    return 1.0 / k if k > 1e-24 else 0.0


def tangent(n: V) -> V:
    return unit(cross(n, basis(0) if absf(n.x) < 0.5773502691896258 else basis(1)), basis(2))


def disk(x: float, y: float, cap: float) -> float:
    r: float = x * x + y * y
    return cap / sqrt(r) if r > cap * cap else 1.0


def relative(m: Duo, r: Row, pseudo: bool) -> float:
    a: Motion = m.a
    b: Motion = m.b
    va: V = a.pv if pseudo else a.v
    vb: V = b.pv if pseudo else b.v
    wa: V = a.pw if pseudo else a.w
    wb: V = b.pw if pseudo else b.w
    return dot(r.n, sub(vb, va)) + (dot(r.rb, wb) - dot(r.ra, wa))


def change(m: Motion, v: V, w: V, s: float, pseudo: bool) -> Motion:
    dv: V = scale(v, s)
    dw: V = scale(w, s)
    if pseudo:
        return Motion(m.v, m.w, add(m.pv, dv), add(m.pw, dw))
    return Motion(add(m.v, dv), add(m.w, dw), m.pv, m.pw)


def impulse(m: Duo, r: Row, s: float, pseudo: bool) -> Duo:
    if s == 0.0:
        return m
    return Duo(change(m.a, r.va, r.wa, 0.0 - s, pseudo), change(m.b, r.vb, r.wb, s, pseudo))


def prep_points(a: Body, b: Body, fa: Frame, fb: Frame, patch: Patch, hits: list[Hit],
                start: int, rows: list[Contact], old: Group, cache: list[Store], mu: float, dt: float) -> None:
    used: int = 0
    n: V = patch.n
    u: V = tangent(n)
    v: V = cross(n, u)
    for i in range(0, patch.count):
        h: Hit = hits[i]
        ra: V = sub(h.p, a.p)
        rb: V = sub(h.p, b.p)
        pa: V = unrotate(a.q, ra)
        pb: V = unrotate(b.q, rb)
        best: int = -1
        dist: float = 0.0018
        for j in range(old.begin, old.end):
            if (used & (1 << (j - old.begin))) == 0:
                c: Store = cache[j]
                k: float = sq(sub(pa, c.pa)) + sq(sub(pb, c.pb))
                if dot(n, c.n) >= 0.95 and k < dist:
                    best = j
                    dist = k
        jn: float = 0.0
        ju: float = 0.0
        jv: float = 0.0
        if best >= 0:
            c: Store = cache[best]
            jn = c.jn
            ju = dot(c.jt, u)
            jv = dot(c.jt, v)
            used |= 1 << (best - old.begin)
        rx: Row = row(a, b, fa, fb, ra, rb, n)
        ry: Row = row(a, b, fa, fb, ra, rb, u)
        rz: Row = row(a, b, fa, fb, ra, rb, v)
        bias: float = lo(10.0, (0.22 * hi(0.0, h.d - 0.0001)) / dt)
        s: float = disk(ju, jv, mu * jn)
        rows[start + i] = Contact(rx, ry, rz, inv_k(rx.k), inv_k(ry.k + rz.k), bias, pa, pb, jn, ju * s, jv * s, 0.0)


def solve_group(g: Group, ms: list[Motion], rows: list[Contact], warm: bool) -> None:
    m: Duo = Duo(ms[g.a], ms[g.b])
    for i in range(g.begin, g.end):
        c: Contact = rows[i]
        if warm:
            m = impulse(impulse(impulse(m, c.n, c.jn, False), c.u, c.ju, False), c.v, c.jv, False)
        else:
            nn: float = hi(0.0, c.jn + c.mk * (0.0 - relative(m, c.n, False)))
            x: Duo = impulse(m, c.n, nn - c.jn, False)
            u: float = c.ju - c.mt * relative(x, c.u, False)
            v: float = c.jv - c.mt * relative(x, c.v, False)
            s: float = disk(u, v, g.mu * nn)
            nu: float = s * u
            nv: float = s * v
            np: float = 0.0 if c.bias == 0.0 else hi(0.0, c.jp + c.mk * (c.bias - relative(x, c.n, True)))
            m = impulse(impulse(impulse(x, c.u, nu - c.ju, False), c.v, nv - c.jv, False), c.n, np - c.jp, True)
            rows[i] = Contact(c.n, c.u, c.v, c.mk, c.mt, c.bias, c.pa, c.pb, nn, nu, nv, np)
    ms[g.a] = m.a
    ms[g.b] = m.b


def prep_joints(bs: list[Body], fs: list[Frame], js: list[Joint], step: int, dt: float) -> None:
    for i in range(1, 32):
        a: Body = bs[i - 1]
        b: Body = bs[i]
        ra: V = rotate(a.q, V(0.165, -0.095, 0.04))
        rb: V = rotate(b.q, V(-0.165, 0.095, -0.04))
        e: V = add(sub(b.p, a.p), sub(rb, ra))
        for k in range(0, 3):
            id: int = (i - 1) * 3 + k
            r: Row = row(a, b, fs[i - 1], fs[i], ra, rb, basis(k))
            bias: float = clamp((-0.25 * component(e, k)) / dt, -20.0, 20.0)
            seed: float = 0.0 if step == 0 else js[id].j
            js[id] = Joint(r, inv_k(r.k), bias, seed)


def solve_joints(js: list[Joint], ms: list[Motion], warm: bool) -> None:
    for i in range(1, 32):
        m: Duo = Duo(ms[i - 1], ms[i])
        for k in range(0, 3):
            id: int = (i - 1) * 3 + k
            j: Joint = js[id]
            d: float = j.j if warm else j.k * (j.target - relative(m, j.axis, False))
            m = impulse(m, j.axis, d, False)
            if not warm:
                js[id] = Joint(j.axis, j.k, j.target, j.j + d)
        ms[i - 1] = m.a
        ms[i] = m.b


def drift(b: Body, m: Motion, dt: float) -> Body:
    if b.mass == 0.0:
        return b
    p: V = add(b.p, scale(add(m.v, m.pv), dt))
    l: V = inertia_apply(b.q, b.inertia, m.w)
    c: V = inertia_apply(b.q, b.inertia, add(m.w, m.pw))
    q: Q = drift_rotation(b.q, b.inv, c, dt)
    w: V = inertia_apply(q, b.inv, l)
    return Body(b.kind, b.mass, b.mu, b.size, b.inertia, b.inv, p, q, m.v, w)


# Fixed-size fixture workspaces. Pair buffers hold the maximum n*(n-1)/2 possible IDs.
def run(scene: int) -> None:
    bs: list[Body] = arr_Body(197)
    n: int = fixture(scene, bs)
    planes: int = 1 if scene == 0 else (5 if scene == 1 else 0)
    steps: int = 400 if scene == 2 else 150
    dt: float = 1.0 / 120.0
    fs: list[Frame] = arr_Frame(n)
    ms: list[Motion] = arr_Motion(n)
    ids: list[int] = arr_int(n)
    tmp: list[int] = arr_int(n)
    cap: int = (n * (n - 1)) // 2
    pa: list[int] = arr_int(cap)
    pb: list[int] = arr_int(cap)
    gs: list[Group] = arr_Group(cap)
    prev: list[Group] = arr_Group(n * n)
    last_keys: list[int] = arr_int(cap)
    last_count: int = 0
    rows: list[Contact] = arr_Contact(cap * 4)
    cache: list[Store] = arr_Store(cap * 4)
    js: list[Joint] = arr_Joint(93)
    hits: list[Hit] = arr_Hit(16)
    chosen: list[Hit] = arr_Hit(4)
    xs: list[V] = arr_V(16)
    ys: list[V] = arr_V(16)
    empty: Group = Group(0, 0, 0, 0, 0.0)
    for i in range(0, n * n):
        prev[i] = empty
    for step in range(0, steps):
        for i in range(0, n):
            b: Body = bs[i]
            fs[i] = frame(b)
            v: V = zero() if b.mass == 0.0 else add(b.v, V(0.0, -9.81 * dt, 0.0))
            ms[i] = Motion(v, b.w, zero(), zero())
        count: int = pairs(bs, fs, ids, tmp, pa, pb, planes, n)
        at: int = 0
        groups: int = 0
        for j in range(0, count):
            a: int = pa[j]
            b: int = pb[j]
            patch: Patch = narrow(bs[a], bs[b], fs[a].basis, fs[b].basis, hits, chosen, xs, ys)
            if patch.count > 0:
                mu: float = sqrt(bs[a].mu * bs[b].mu)
                prep_points(bs[a], bs[b], fs[a], fs[b], patch, hits, at, rows, prev[a * n + b], cache, mu, dt)
                gs[groups] = Group(a, b, at, at + patch.count, mu)
                at += patch.count
                groups += 1
        if scene == 2:
            prep_joints(bs, fs, js, step, dt)
        for k in range(-1, 8):
            if scene == 2:
                solve_joints(js, ms, k < 0)
            for i in range(0, groups):
                solve_group(gs[i], ms, rows, k < 0)
        for i in range(0, last_count):
            prev[last_keys[i]] = empty
        for i in range(0, groups):
            g: Group = gs[i]
            key: int = g.a * n + g.b
            prev[key] = g
            last_keys[i] = key
        last_count = groups
        for i in range(0, at):
            c: Contact = rows[i]
            jt: V = add(scale(c.u.n, c.ju), scale(c.v.n, c.jv))
            cache[i] = Store(c.n.n, c.pa, c.pb, c.jn, jt)
        for i in range(0, n):
            bs[i] = drift(bs[i], ms[i], dt)
    checksum(bs, n)
    release(ys)
    release(xs)
    release(chosen)
    release(hits)
    release(js)
    release(cache)
    release(rows)
    release(last_keys)
    release(prev)
    release(gs)
    release(pb)
    release(pa)
    release(tmp)
    release(ids)
    release(ms)
    release(fs)
    release(bs)


def body_energy(b: Body, potential: bool) -> float:
    if potential:
        return (0.0 - b.mass) * dot(V(0.0, -9.81, 0.0), b.p)
    u: V = unrotate(b.q, b.w)
    return ((b.mass * 0.5) * sq(b.v)) + (0.5 * dot(u, diag(b.inertia, u)))


def energy(bs: list[Body], n: int, potential: bool) -> float:
    total: float = 0.0
    for i in range(0, n):
        total += body_energy(bs[i], potential)
    return total


# Python-only adapter. Compiled peers use the same quantization and serial integer fold.
import sys
import numpy as np


def _allocate(n: int) -> list:
    return [None] * n


arr_Body = arr_Frame = arr_Motion = arr_Group = arr_Contact = arr_Store = _allocate
arr_Joint = arr_Hit = arr_V = arr_int = _allocate


def release(_value: list) -> None:
    pass  # Python's lifetime owns the buffers.


def checksum(bs: list[Body], n: int) -> None:
    data = np.array([b.p for b in bs[:n]], dtype=np.float64)
    poses = np.trunc(data.reshape(-1) * 1_000_000.0).astype(np.int64) + 1_000_000_000
    total = 17
    for x in poses.tolist():
        total = (total * 65599 + x) % 2147483647
    ek = 1000000000 + int(energy(bs, n, False) * 1e6)
    ep = 1000000000 + int(energy(bs, n, True) * 1e6)
    print(f"{total}:{ek}:{ep}")


if __name__ == "__main__":
    run(("pyramid", "grains", "chain").index(sys.argv[1]))
