"""Scalar reference and typed source for the C, Rust, Go, and Node benchmark arms.

The functions below use a deliberately small Python subset so each emitted arm performs the
same numerical work. Fv and Iv are homogeneous float and int scratch buffers. Fixture reading,
timing, warmup, and quantization live in emit.py so they are not in the timed kernels.
"""
from math import atan2, cos, log, pow, sin, sqrt
from typing import List

Fv = List[float]
Iv = List[int]
U32 = int


def zeros(n: int) -> Fv:
    return [0.0] * n


def izeros(n: int) -> Iv:
    return [0] * n


def xorshift(s: int) -> int:
    s = (s ^ (s << 13)) & 0xFFFFFFFF
    s = s ^ (s >> 17)
    return (s ^ (s << 5)) & 0xFFFFFFFF


def uniform(s: U32) -> float:
    return (float(s) + 0.5) * 2.3283064365386963e-10


def wrap_angle(a: float) -> float:
    while a > 3.141592653589793:
        a = a - 6.283185307179586
    while a < -3.141592653589793:
        a = a + 6.283185307179586
    return a


def forward(a: float) -> float:
    a = wrap_angle(a)
    if a < -2.0e-15:
        a = a + 6.283185307179586
    elif a < 0.0:
        a = 0.0
    return a


def norm2(a: float, b: float) -> float:
    x: float = max(abs(a), abs(b))
    if x == 0.0:
        return 0.0
    q: float = min(abs(a), abs(b)) / x
    return x * sqrt(1.0 + q * q)


def acos01(a: float) -> float:
    a = min(a, 1.0)
    return atan2(sqrt((1.0 - a) * (1.0 + a)), a)


def csc(x: float, y: float, h: float, si: float, co: float, other: int, rs: int) -> float:
    dx: float = x - si
    dy: float = (y - 1.0) + co
    if other == 1:
        dx = x + si
        dy = y - (1.0 + co)
    d: float = norm2(dx, dy)
    u: float = d
    a: float = atan2(dy, dx)
    if other == 0 and d <= min(2.0e-15, 4.0e-14 * abs(h)):
        a = 0.0
    if other == 1:
        if d < 2.0:
            return 1.0e200
        u = sqrt((d - 2.0) * (d + 2.0))
        a = a + atan2(2.0, u)
    v: float = h - a
    if other == 1:
        v = a - h
    if rs == 1:
        a = wrap_angle(a)
        v = wrap_angle(v)
        if a < -2.0e-15 or v < -2.0e-15:
            return 1.0e200
    else:
        a = forward(a)
        v = forward(v)
    return (abs(a) + u) + abs(v)


def ccc(x: float, y: float, h: float, si: float, co: float, mode: int) -> float:
    dx: float = x - si
    dy: float = (y - 1.0) + co
    d: float = norm2(dx, dy)
    if d > 4.0:
        return 1.0e200
    v: float = min(0.25 * d, 1.0)
    half: float = atan2(v, sqrt((1.0 - v) * (1.0 + v)))
    a: float = atan2(dy, dx) + (3.141592653589793 - half)
    u: float = -2.0 * half
    if mode == 0:
        u = 6.283185307179586 - 2.0 * half
        a = forward(a)
        v = forward((h - a) + u)
    else:
        a = wrap_angle(a)
        v = wrap_angle((h - a) + u)
        if a < -2.0e-15 or (mode == 1 and v < -2.0e-15) or (mode == 2 and v > 2.0e-15):
            return 1.0e200
    return (abs(a) + abs(u)) + abs(v)


def cccc(x: float, y: float, h: float, si: float, co: float, same: int) -> float:
    dx: float = x + si
    dy: float = y - (1.0 + co)
    d: float = norm2(dx, dy)
    u: float = 0.0
    w: float = 0.0
    if same == 1:
        if d < 2.0 or d > 4.47213595499958:
            return 1.0e200
        u = -acos01((20.0 - d * d) * 0.0625)
        w = u
    else:
        if d > 2.0:
            return 1.0e200
        u = acos01((2.0 + d) * 0.25)
        w = -u
    delta: float = w - u
    qx: float = sin(u) + sin(delta)
    qy: float = (cos(u) - cos(delta)) - 1.0
    a: float = wrap_angle(atan2(dy, dx) - atan2(qy, qx))
    v: float = wrap_angle((a + delta) - h)
    if a < -2.0e-15 or (same == 1 and v < -2.0e-15) or (same == 0 and v > 2.0e-15):
        return 1.0e200
    return ((abs(a) + abs(u)) + abs(w)) + abs(v)


def fixed(x: float, y: float, h: float, si: float, co: float, kind: int) -> float:
    dx: float = x + si
    dy: float = y - (1.0 + co)
    if kind == 0:
        dx = x - si
        dy = (y - 1.0) + co
    d: float = norm2(dx, dy)
    if (kind == 0 and d < 2.8284271247461903) or (kind == 1 and d < 2.0) or (kind == 2 and d < 4.47213595499958):
        return 1.0e200
    straight: float = d
    offset: float = 1.5707963267948966
    if kind != 1:
        straight = sqrt((d - 2.0) * (d + 2.0))
        offset = atan2(straight, -2.0)
    u: float = 2.0 - straight
    a: float = wrap_angle(atan2(dy, dx) + offset)
    v: float = wrap_angle((a + 1.5707963267948966) - h)
    if kind == 0:
        v = wrap_angle((h - 1.5707963267948966) - a)
    if kind == 2:
        u = 4.0 - straight
        v = wrap_angle(a - h)
    if a < -2.0e-15 or (kind == 2 and v < -2.0e-15) or (kind != 2 and v > 2.0e-15):
        return 1.0e200
    total: float = (abs(a) + 1.5707963267948966) + abs(u)
    if kind == 2:
        total = total + 1.5707963267948966
    return total + abs(v)


def rs_base(x: float, y: float, h: float, si: float, co: float, b: int) -> float:
    if b < 2:
        return csc(x, y, h, si, co, b, 1)
    if b == 2:
        return ccc(x, y, h, si, co, 1)
    if b == 8 or b == 11:
        return ccc(x, y, h, si, co, 2)
    if b == 3 or b == 4:
        return cccc(x, y, h, si, co, b - 3)
    if b == 5 or b == 9:
        return fixed(x, y, h, si, co, 0)
    if b == 6 or b == 10:
        return fixed(x, y, h, si, co, 1)
    return fixed(x, y, h, si, co, 2)


def rs_one(a: Fv, i: int) -> float:
    start: float = wrap_angle(a[i + 2])
    h: float = wrap_angle(wrap_angle(a[i + 5]) - start)
    rad: float = a[i + 6]
    dx: float = (a[i + 3] - a[i]) / rad
    dy: float = (a[i + 4] - a[i + 1]) / rad
    x: float = cos(start) * dx + sin(start) * dy
    y: float = cos(start) * dy - sin(start) * dx
    si: float = sin(h)
    co: float = cos(h)
    rx: float = x * co + y * si
    ry: float = x * si - y * co
    best: float = min(csc(x, y, h, si, co, 0, 0), csc(x, y, h, si, co, 1, 0))
    best = min(best, ccc(x, y, h, si, co, 0))
    best = min(best, csc(x, -y, -h, -si, co, 0, 0))
    best = min(best, csc(x, -y, -h, -si, co, 1, 0))
    best = min(best, ccc(x, -y, -h, -si, co, 0))
    j: int = 0
    while j < 48:
        b: int = j // 4
        p: float = x
        q: float = y
        f: float = h
        g: float = si
        if b >= 8 and b <= 10:
            p = rx
            q = ry
        if j % 2 == 1:
            p = -p
            f = -f
            g = -g
        if j % 4 >= 2:
            q = -q
            f = -f
            g = -g
        best = min(best, rs_base(p, q, f, g, co, b))
        j = j + 1
    return rad * best


def rs_batch(poses: Fv, out: Fv) -> None:
    i: int = 0
    while i < 20000:
        out[i] = rs_one(poses, i * 7)
        i = i + 1


def slab(o: Fv, k: int, a: float, b: float, x: float, y: float) -> int:
    enter: float = 0.0
    leave: float = 1.0
    d: float = x - a
    if d == 0.0:
        if a < o[k] or a > o[k + 2]:
            return 0
    else:
        p: float = (o[k] - a) / d
        q: float = (o[k + 2] - a) / d
        enter = max(0.0, min(p, q))
        leave = min(1.0, max(p, q))
    if enter > leave:
        return 0
    d = y - b
    if d == 0.0:
        if b < o[k + 1] or b > o[k + 3]:
            return 0
    else:
        u: float = (o[k + 1] - b) / d
        v: float = (o[k + 3] - b) / d
        enter = max(enter, min(u, v))
        leave = min(leave, max(u, v))
    if enter > leave:
        return 0
    return 1


def visible(o: Fv, a: float, b: float, x: float, y: float) -> int:
    k: int = 0
    while k < 48:
        if slab(o, k, a, b, x, y) == 1:
            return 0
        k = k + 4
    return 1


def distance(a: float, b: float, x: float, y: float) -> float:
    dx: float = x - a
    dy: float = y - b
    return sqrt(dx * dx + dy * dy)


def reparent(parent: Iv, head: Iv, prev: Iv, tail: Iv, i: int, p: int) -> None:
    old: int = parent[i]
    q: int = prev[i]
    r: int = tail[i]
    if old >= 0:
        if q < 0:
            head[old] = r
        else:
            tail[q] = r
        if r >= 0:
            prev[r] = q
    r = head[p]
    parent[i] = p
    head[p] = i
    prev[i] = -1
    tail[i] = r
    if r >= 0:
        prev[r] = i


def lower_cost(cost: Fv, parent: Iv, head: Iv, tail: Iv, root: int, delta: float) -> None:
    q: int = root
    while q >= 0:
        cost[q] = cost[q] + delta
        if head[q] >= 0:
            q = head[q]
        else:
            while q != root and tail[q] < 0:
                q = parent[q]
            if q == root:
                q = -1
            else:
                q = tail[q]


def rrt(o: Fv, out: Fv) -> None:
    x: Fv = zeros(1501)
    y: Fv = zeros(1501)
    cost: Fv = zeros(1501)
    link: Fv = zeros(1501)
    parent: Iv = izeros(1501)
    head: Iv = izeros(1501)
    prev: Iv = izeros(1501)
    tail: Iv = izeros(1501)
    x[0] = 1.0
    y[0] = 2.0
    parent[0] = -1
    head[0] = -1
    prev[0] = -1
    tail[0] = -1
    link[0] = 1.0e200
    goal_cost: float = 1.0e200
    winner: int = -1
    gamma: float = 2.0 * (sqrt(2.0) * 10.0)
    n: int = 1
    draw: int = 0
    state: U32 = 1234567
    while draw < 1500:
        if goal_cost <= 8.0:
            break
        draw = draw + 1
        state = xorshift(state)
        u: float = uniform(state)
        state = xorshift(state)
        v: float = uniform(state)
        a: float = 10.0 * u
        b: float = 10.0 * v
        if winner >= 0:
            state = xorshift(state)
            g: float = sqrt(-2.0 * log(u))
            phi: float = 6.283185307179586 * v
            z0: float = g * cos(phi)
            z1: float = g * sin(phi)
            scale: float = pow(uniform(state), 0.5) / sqrt(z0 * z0 + z1 * z1)
            major: float = 0.5 * goal_cost
            minor: float = 0.5 * sqrt(max(0.0, goal_cost - 8.0) * (goal_cost + 8.0))
            turn: float = (2.0 * (scale * (minor * (2.0 * z0) + (major - minor) * (2.0 * z0)))) / 4.0
            a = 5.0 - (scale * (major * z0) - 2.0 * turn)
            b = 2.0 - scale * (minor * z1)
        if a < 0.0 or a > 10.0 or b < 0.0 or b > 10.0:
            continue
        i: int = 0
        nearest: int = 0
        near: float = 1.0e200
        while i < n:
            d: float = distance(a, b, x[i], y[i])
            if d < near:
                near = d
                nearest = i
            i = i + 1
        if near > 0.68:
            fraction: float = 0.68 / near
            a = x[nearest] + fraction * (a - x[nearest])
            b = y[nearest] + fraction * (b - y[nearest])
        edge: float = distance(a, b, x[nearest], y[nearest])
        if edge == 0.0 or a < 0.0 or a > 10.0 or b < 0.0 or b > 10.0 or visible(o, x[nearest], y[nearest], a, b) == 0:
            continue
        nn: float = float(n + 1)
        rad: float = min(0.68, gamma * pow(log(nn) / nn, 0.5))
        best: float = cost[nearest] + edge
        p: int = nearest
        i = 0
        while i < n:
            d: float = distance(x[i], y[i], a, b)
            c: float = cost[i] + d
            if d <= rad and c < best and visible(o, x[i], y[i], a, b) == 1:
                best = c
                p = i
            i = i + 1
        x[n] = a
        y[n] = b
        cost[n] = best
        link[n] = distance(a, b, 9.0, 2.0)
        if link[n] > 0.68 or visible(o, a, b, 9.0, 2.0) == 0:
            link[n] = 1.0e200
        head[n] = -1
        parent[n] = -1
        prev[n] = -1
        tail[n] = -1
        reparent(parent, head, prev, tail, n, p)
        i = 1
        while i < n:
            d: float = distance(x[i], y[i], a, b)
            c: float = best + d
            if d <= rad and c < cost[i] * 0.999999999999999 and visible(o, x[i], y[i], a, b) == 1:
                delta: float = c - cost[i]
                reparent(parent, head, prev, tail, i, n)
                lower_cost(cost, parent, head, tail, i, delta)
            i = i + 1
        n = n + 1
        i = 0
        while i < n:
            c: float = cost[i] + link[i]
            if c < goal_cost:
                goal_cost = c
                winner = i
            i = i + 1
    out[0] = -1.0
    if winner >= 0:
        k: int = 1
        q: int = winner
        while q >= 0:
            k = k + 1
            q = parent[q]
        out[0] = float(k)
        out[2 * k - 1] = 9.0
        out[2 * k] = 2.0
        q = winner
        k = k - 1
        while q >= 0:
            out[2 * k - 1] = x[q]
            out[2 * k] = y[q]
            k = k - 1
            q = parent[q]


def fpow(a: float, k: int) -> float:
    value: float = 1.0
    while k > 0:
        value = value * a
        k = k - 1
    return value


def fall(k: int, j: int) -> float:
    value: float = 1.0
    while j > 0:
        value = value * float(k)
        k = k - 1
        j = j - 1
    return value


def entry(h: Fv, dt: float, i: int, j: int) -> float:
    return h[8 * i + j] / fpow(dt, 7 - i % 4 - j % 4)


def rhs(h: Fv, pos: Fv, time: Fv, s: int, i: int, d: int) -> float:
    delta: float = pos[3 * (s + 1) + d] - pos[3 * s + d]
    return -entry(h, time[s], i, 4) * delta


def factor(h: Fv, time: Fv, l: Fv) -> int:
    i: int = 0
    while i < 30:
        lo: int = max(0, i - 5)
        j: int = lo
        ki: int = 1 + i // 3
        di: int = 1 + i % 3
        t: float = time[ki - 1]
        while j <= i:
            kj: int = 1 + j // 3
            dj: int = 1 + j % 3
            a: float = 0.0
            if ki == kj:
                a = entry(h, t, 4 + di, 4 + dj) + entry(h, time[ki], di, dj)
            elif ki == kj + 1:
                a = entry(h, t, 4 + di, dj)
            z: float = 0.0
            k: int = lo
            while k < j:
                z = z + l[6 * i + i - k] * l[6 * j + j - k]
                k = k + 1
            if i == j:
                if not (a - z > 1.0e-11 * a):
                    return 0
                l[6 * i] = sqrt(a - z)
            else:
                l[6 * i + i - j] = (a - z) / l[6 * j]
            j = j + 1
        i = i + 1
    return 1


def jets(h: Fv, pos: Fv, time: Fv, l: Fv, out: Fv) -> None:
    a: int = 0
    while a < 3:
        x: Fv = zeros(30)
        i: int = 0
        while i < 30:
            k: int = 1 + i // 3
            d: int = 1 + i % 3
            z: float = rhs(h, pos, time, k - 1, 4 + d, a) + rhs(h, pos, time, k, d, a)
            j: int = max(0, i - 5)
            while j < i:
                z = z - l[6 * i + i - j] * x[j]
                j = j + 1
            x[i] = z / l[6 * i]
            i = i + 1
        i = 29
        while i >= 0:
            v: float = x[i]
            j2: int = i + 1
            while j2 < min(30, i + 6):
                v = v - l[6 * j2 + j2 - i] * x[j2]
                j2 = j2 + 1
            x[i] = v / l[6 * i]
            i = i - 1
        s: int = 0
        while s < 12:
            out[12 * s + a] = pos[3 * s + a]
            if s > 0 and s < 11:
                out[12 * s + 3 + a] = x[3 * (s - 1)]
                out[12 * s + 6 + a] = x[3 * (s - 1) + 1]
                out[12 * s + 9 + a] = x[3 * (s - 1) + 2]
            s = s + 1
        a = a + 1


def coefficients(jets0: Fv, i: int, k: int, h: float, z: Fv, row: int) -> None:
    h2: float = h * h
    h3: float = h * h2
    z[row + 0] = jets0[i]
    z[row + 1] = jets0[i + 3] * h
    a: float = jets0[i + 6] * h2
    b: float = jets0[i + 9] * h3
    z[row + 2] = 0.5 * a
    z[row + 3] = b / 6.0
    p: float = (((jets0[k] - z[row + 0]) - z[row + 1]) - z[row + 2]) - z[row + 3]
    q: float = ((h * jets0[k + 3] - z[row + 1]) - a) - 0.5 * b
    s: float = (h2 * jets0[k + 6] - a) - b
    t: float = h3 * jets0[k + 9] - b
    z[row + 4] = ((35.0 * p - 15.0 * q) + 2.5 * s) - t / 6.0
    z[row + 5] = ((-84.0 * p + 39.0 * q) - 7.0 * s) + 0.5 * t
    z[row + 6] = ((70.0 * p - 34.0 * q) + 6.5 * s) - 0.5 * t
    z[row + 7] = ((-20.0 * p + 10.0 * q) - 2.0 * s) + t / 6.0


def evaluate(jets0: Fv, i: int, z: Fv, row: int, u: float, h: float, j: int) -> float:
    if u == 0.0 and j < 4:
        return jets0[i + 3 * j]
    value: float = 0.0
    degree: int = 7
    while degree >= j:
        value = value * u + z[row + degree] * fall(degree, j)
        degree = degree - 1
    return value / fpow(h, j)


def stationarity(z: Fv, time: Fv) -> int:
    knot: int = 1
    while knot < 11:
        axis: int = 0
        while axis < 3:
            left: int = 8 * ((3 * (knot - 1) + axis) * 2 + 1)
            right: int = 8 * ((3 * knot + axis) * 2)
            j: int = 4
            while j < 7:
                f: float = fall(j, j)
                a: float = (z[left + j] * f) / fpow(-time[knot - 1], j)
                b: float = (z[right + j] * f) / fpow(time[knot], j)
                if not (abs(a - b) < 1.0e-10 * max(1.0, max(abs(a), abs(b)))):
                    return 0
                j = j + 1
            axis = axis + 1
        knot = knot + 1
    return 1


def trajectory(h: Fv, pos: Fv, time: Fv, out: Fv) -> None:
    clock: Fv = zeros(12)
    l: Fv = zeros(180)
    q: Fv = zeros(144)
    k: int = 0
    while k < 11:
        clock[k + 1] = clock[k] + time[k]
        k = k + 1
    if factor(h, time, l) == 0:
        out[0] = 1.0e200
        return
    jets(h, pos, time, l, q)
    z: Fv = zeros(528)
    row0: int = 0
    while row0 < 66:
        s: int = row0 // 6
        axis: int = (row0 // 2) % 3
        start: int = 12 * s + axis
        end0: int = start + 12
        dt0: float = time[s]
        if row0 % 2 == 1:
            start = start + 12
            end0 = end0 - 12
            dt0 = -dt0
        coefficients(q, start, end0, dt0, z, 8 * row0)
        row0 = row0 + 1
    if stationarity(z, time) == 0:
        out[0] = 1.0e200
        return
    k = 0
    while k < 1000:
        tick: float = clock[11] * float(k) / 999.0
        if k == 999:
            tick = clock[11]
        i: int = 0
        e: int = 11
        while i + 1 < e:
            mid: int = (i + e) // 2
            if tick < clock[mid]:
                e = mid
            else:
                i = mid
        dt: float = time[i]
        u: float = min(1.0, (tick - clock[i]) / dt)
        if k == 999:
            u = 1.0
        begin: int = i * 12
        side: int = 0
        if u > 0.5:
            begin = (i + 1) * 12
            side = 1
            u = 1.0 - u
            dt = -dt
        axis: int = 0
        while axis < 3:
            out[3 * k + axis] = evaluate(q, begin + axis, z, 8 * ((3 * i + axis) * 2 + side), u, dt, k % 5)
            axis = axis + 1
        k = k + 1
