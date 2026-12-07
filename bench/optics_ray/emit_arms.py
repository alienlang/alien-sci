"""Shared scalar C, Rust, Go and Node benchmark kernel specification.

The existing numeric subset emitter generates each arm with native f64 lanes
and native integers (JS Number and Math.imul, no BigInt). See run.aln.
"""
from __future__ import annotations

import ast
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'sharm_optics'))
from emit_arms import Emitter


def emit(directory):
    source = Path(__file__).read_text().split('# Scalar kernel specification follows.\n', 1)[1]
    functions = [f for f in ast.parse(source).body if isinstance(f, ast.FunctionDef)]
    for lang in ('c', 'rs', 'go', 'js'):
        (directory / f'arm.{lang}').write_text(Emitter(lang, functions).render())


if __name__ == '__main__':
    emit(Path(sys.argv[1]))

# Scalar kernel specification follows.


def absf(x: float) -> float:
    if x < 0.0:
        return -x
    return x


def maxf(x: float, y: float) -> float:
    if x > y:
        return x
    return y


def hash_lane(h: int, x: float) -> int:
    return mark(h, int(floor(x * 100000.0 + 0.5)))


def seed_point(x: float, y: float, z: float, u: float, v: float, w: float, c: float, k: float) -> float:
    plane = -z / w
    if c == 0.0 or (u == 0.0 and v == 0.0):
        return plane
    e = c * (1.0 + k)
    a = c * (u * u + v * v) + e * (w * w)
    b = (c * (x * u + y * v) + e * (z * w)) - w
    g = (c * (x * x + y * y) + e * (z * z)) - 2.0 * z
    d2 = b * b - a * g
    if d2 < 0.0:
        return plane
    h = sqrt(d2)
    j = -(b + h)
    if b < 0.0:
        j = h - b
    p = -1.0
    q = -1.0
    if j != 0.0:
        p = g / j
    if a != 0.0:
        q = j / a
    p_ok = p >= 0.0 and e * (z + p * w) < 1.0
    q_ok = q >= 0.0 and e * (z + q * w) < 1.0
    if p_ok and q_ok:
        if p < q:
            return p
        return q
    if p_ok:
        return p
    if q_ok:
        return q
    return plane


def rays(count: int) -> int:
    # Synthetic Cooke-form prescription: vertex, c, k, A4/A6/A8 and exit index.
    s = alloc(49)
    s[1] = 0.035
    s[2] = -0.2
    s[3] = 2e-7
    s[4] = -2e-10
    s[5] = 1e-13
    s[6] = 1.52
    s[7] = 4.0
    s[8] = -0.015
    s[10] = -1e-7
    s[13] = 1.0
    s[14] = 7.0
    s[15] = -0.030
    s[20] = 1.64
    s[21] = 9.0
    s[22] = 0.028
    s[23] = -0.5
    s[24] = 3e-7
    s[27] = 1.0
    s[28] = 12.0
    s[29] = 0.035
    s[34] = 1.52
    s[35] = 16.0
    s[36] = -0.019
    s[41] = 1.0
    s[42] = 60.0
    s[48] = 1.0
    h = 1
    for i in range(count):
        x = float(i * 73 % 1009 - 504) / 120.0
        y = float((i * 193 + 7) % 1013 - 506) / 120.0
        z = -12.0
        norm = sqrt(0.015 * 0.015 + 0.009 * 0.009 + 1.0)
        u = 0.015 / norm
        v = -0.009 / norm
        w = 1.0 / norm
        n0 = 1.0
        opl = 0.0
        for j in range(7):
            b = 7 * j
            z0 = s[b]
            c = s[b + 1]
            k = s[b + 2]
            a4 = s[b + 3]
            a6 = s[b + 4]
            a8 = s[b + 5]
            n1 = s[b + 6]
            d = seed_point(x, y, z - z0, u, v, w, c, k)
            sx = 0.0
            sy = 0.0
            # The forward fixture does not need a damped Newton step.
            for step in range(33):
                px = x + d * u
                py = y + d * v
                rr = px * px + py * py
                root = sqrt(1.0 - (1.0 + k) * (c * c) * rr)
                conic = c * rr / (1.0 + root)
                asph = (rr * rr) * (a4 + rr * (a6 + rr * a8))
                sag = conic + asph
                slope = c / root + rr * (4.0 * a4 + rr * (6.0 * a6 + rr * (8.0 * a8)))
                sx = px * slope
                sy = py * slope
                local_z = (z - z0) + d * w
                res = local_z - sag
                eps = 8.881784197001252e-16 * maxf(maxf(absf(conic), absf(asph)), maxf(absf(z - z0), absf(local_z)))
                if absf(res) <= eps:
                    break
                d = d - res / (w - (sx * u + sy * v))
            x = x + d * u
            y = y + d * v
            z = z + d * w
            opl = opl + n0 * d
            if n0 != n1:
                l = sqrt(sx * sx + sy * sy + 1.0)
                nx = -sx / l
                ny = -sy / l
                nz = 1.0 / l
                inc = nx * u + ny * v + nz * w
                eta = n0 / n1
                tx = eta * (u - inc * nx)
                ty = eta * (v - inc * ny)
                tz = eta * (w - inc * nz)
                out = sqrt(maxf(0.0, 1.0 - (tx * tx + ty * ty + tz * tz)))
                u = tx + out * nx
                v = ty + out * ny
                w = tz + out * nz
            n0 = n1
        h = hash_lane(hash_lane(hash_lane(h, x), y), opl)
    drop(s)
    return h


def radial(rho: float, n: int, m: int) -> float:
    k = (n - m) // 2
    if rho == 1.0:
        return 1.0
    if rho == 0.0:
        if m > 0:
            return 0.0
        if k % 2 == 0:
            return 1.0
        return -1.0
    x = 2.0 * (rho * rho) - 1.0
    a = float(m)
    p = 1.0
    if k > 0:
        p = 0.5 * ((a + 2.0) * x - a)
        q = 1.0
        for v in range(2, k + 1):
            j = float(v)
            t0 = 2.0 * j + a
            t1 = t0 - 1.0
            t2 = t0 - 2.0
            p0 = t1 * (t0 * t2 * x - a * a)
            p1 = 2.0 * (j - 1.0) * (j - 1.0 + a) * t0
            den = 2.0 * j * (j + a) * t2
            next_p = (p0 * p - p1 * q) / den
            q = p
            p = next_p
    factor = 1.0
    power = rho
    mm = m
    for b in range(3):
        if mm % 2 == 1:
            factor = factor * power
        power = power * power
        mm = mm // 2
        if b == 2:
            break
    return factor * p


def series(rho: float, theta: float) -> float:
    wave = 0.0
    j = 1
    for n in range(8):
        for k in range(n + 1):
            odd = n % 2
            m = odd + 2 * ((k + (1 - odd)) // 2)
            zz = radial(rho, n, m)
            if m == 0:
                zz = zz * sqrt(float(n + 1))
            else:
                a = float(m) * theta
                if j % 2 == 0:
                    zz = zz * sqrt(2.0 * float(n + 1)) * cos(a)
                else:
                    zz = zz * sqrt(2.0 * float(n + 1)) * sin(a)
            coeff = float(((j - 1) * 19) % 37 - 18) / 500.0
            wave = wave + coeff * zz
            j = j + 1
    return wave


def coord(i: int, side: int) -> float:
    return float(2 * i + 1 - side) / float(side)


def synth(side: int) -> int:
    h = 1
    for i in range(side * side):
        x = coord(i % side, side)
        y = coord(i // side, side)
        r2 = x * x + y * y
        v = 0.0
        if r2 <= 1.0:
            v = series(sqrt(r2), atan2(y, x))
        h = hash_lane(h, v)
    return h


def fft_axis(src: Array, n: int, tw: Array) -> Array:
    # Radix-4 Stockham, columns transformed together. Transpose after the
    # final stage, as in the Alien tiled pass. The grid is a power of four.
    a = alloc(2 * n * n)
    for i in range(2 * n * n):
        a[i] = src[i]
    stage = 1
    for st in range(8):
        step = n // (4 * stage)
        b = alloc(2 * n * n)
        for j in range(stage):
            i1 = 2 * j * step
            i2 = 2 * i1
            i3 = 3 * i1
            for k in range(step):
                row = (j * 4 * step + k) * n
                dest = (j * step + k) * n
                jump = n * n // 4
                for col in range(n):
                    idx = 2 * (row + col)
                    p1 = idx + 2 * n * step
                    p2 = p1 + 2 * n * step
                    p3 = p2 + 2 * n * step
                    ar = a[idx]
                    ai = a[idx + 1]
                    cr = a[p1] * tw[i1] - a[p1 + 1] * tw[i1 + 1]
                    ci = a[p1] * tw[i1 + 1] + a[p1 + 1] * tw[i1]
                    dr = a[p2] * tw[i2] - a[p2 + 1] * tw[i2 + 1]
                    di = a[p2] * tw[i2 + 1] + a[p2 + 1] * tw[i2]
                    er = a[p3] * tw[i3] - a[p3 + 1] * tw[i3 + 1]
                    ei = a[p3] * tw[i3 + 1] + a[p3 + 1] * tw[i3]
                    p = dest + col
                    q = p + jump
                    r = q + jump
                    s = r + jump
                    if step == 1:
                        p = col * n + j
                        q = p + n // 4
                        r = q + n // 4
                        s = r + n // 4
                    b[2 * p] = (ar + dr) + (cr + er)
                    b[2 * p + 1] = (ai + di) + (ci + ei)
                    b[2 * q] = (ar - dr) + (ci - ei)
                    b[2 * q + 1] = (ai - di) - (cr - er)
                    b[2 * r] = (ar + dr) - (cr + er)
                    b[2 * r + 1] = (ai + di) - (ci + ei)
                    b[2 * s] = (ar - dr) - (ci - ei)
                    b[2 * s + 1] = (ai - di) + (cr - er)
        drop(a)
        a = b
        if step == 1:
            break
        stage = stage * 4
        if st == 7:
            break
    return a


def fft2(a: Array, n: int, tw: Array) -> Array:
    x = fft_axis(a, n, tw)
    y = fft_axis(x, n, tw)
    drop(x)
    return y


def diffract(side: int, n: int, count: int) -> int:
    tw = alloc(2 * n)
    for j in range(n):
        angle = -6.283185307179586 * float(j) / float(n)
        tw[2 * j] = cos(angle)
        tw[2 * j + 1] = sin(angle)
    h = 1
    for k in range(count):
        a = alloc(2 * n * n)
        e = 0.0
        for i in range(side * side):
            row = i // side
            col = i % side
            x = coord(col, side)
            y = coord(row, side)
            r2 = x * x + y * y
            if r2 <= 1.0:
                wave = (2.0 * r2 - 1.0) * (0.02 + float(k) * 0.006) + 0.011 * x * y
                angle = 6.283185307179586 * wave
                idx = 2 * (row * n + col)
                a[idx] = cos(angle)
                a[idx + 1] = sin(angle)
                e = e + 1.0
        f = fft2(a, n, tw)
        drop(a)
        p = alloc(2 * n * n)
        scale = float(n * n) * e
        for i in range(n * n):
            x = f[2 * i]
            y = f[2 * i + 1]
            p[2 * i] = (x * x + y * y) / scale
            h = hash_lane(h, p[2 * i])
        drop(f)
        otf = fft2(p, n, tw)
        drop(p)
        dc = otf[0]
        for i in range(n * n):
            x = otf[2 * i] / dc
            y = -otf[2 * i + 1] / dc
            h = hash_lane(hash_lane(hash_lane(h, x), y), sqrt(x * x + y * y))
        drop(otf)
    drop(tw)
    return h


def bench() -> None:
    # Warm the same three kernels at smaller sizes without swallowing the
    # return values, so optimizing VMs cannot discard the exercise.
    warm = 1
    for i in range(520):
        warm = mark(warm, rays(16 + i % 4))
        warm = mark(warm, synth(8))
        warm = mark(warm, diffract(8, 16, 1))
    t0 = clock()
    a = rays(50000)
    t1 = clock()
    b = synth(128)
    t2 = clock()
    c = diffract(128, 256, 10)
    t3 = clock()
    print(t1 - t0, t2 - t1, t3 - t2, a, b, c, warm)
