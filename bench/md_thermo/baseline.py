"""Scalar linked-cell, BAOAB/Verlet and PR reference, with NumPy fixture storage.

The native baselines use the same scalar kernels. The timings exclude fixture
construction and checksums. All compositions are six-component mole fractions.
"""
import math
import sys
import time
import numpy as np

F = list[float]
W = list[float]
I = list[int]
IW = list[int]
sqrt, cos, sin, log, exp = math.sqrt, math.cos, math.sin, math.log, math.exp
floor, atan2, log1p = math.floor, math.atan2, math.log1p


def floats(n: int) -> W:
    return [0.0] * n


def ints(n: int) -> IW:
    return [0] * n


def require(x: bool) -> None:
    if not x:
        raise RuntimeError("benchmark fixture invariant failed")


def clamp(x: float, a: float, b: float) -> float:
    return max(a, min(b, x))


def wrap(x: float) -> float:
    if 0.0 <= x and x < 11.0:
        return x
    y: float = x - 11.0 * floor(x / 11.0)
    if y < 0.0:
        r: float = y + 11.0
        if r < 11.0:
            return r
        return 0.0
    if y >= 11.0:
        return 0.0
    return y


def image(d: float) -> float:
    if d > 5.5:
        return d - 11.0
    if d < -5.5:
        return d + 11.0
    return d


def center(q: F, o: int) -> int:
    x: int = min(3, int((q[o] / 11.0) * 4.0))
    y: int = min(3, int((q[o + 1] / 11.0) * 4.0))
    z: int = min(3, int((q[o + 2] / 11.0) * 4.0))
    return x + 4 * (y + 4 * z)


def neighbor(c: int, d: int) -> int:
    if d == 0:
        return c
    if d == 1:
        return (c + 1) & 3
    return (c + 3) & 3


def accum(out: W, i: int, x: float) -> None:
    y: float = x - out[i + 10]
    old: float = out[i]
    s: float = old + y
    out[i] = s
    out[i + 10] = (s - old) - y


def pair(q: F, i: int, j: int, wc: float, fc: float, out: W) -> None:
    x: float = image(q[i] - q[j])
    y: float = image(q[i + 1] - q[j + 1])
    z: float = image(q[i + 2] - q[j + 2])
    d2: float = (x * x + y * y) + z * z
    if d2 >= 6.25:
        return
    rr: float = sqrt(d2)
    ir: float = 1.0 / rr
    p: float = 1.0 / d2
    s: float = (p * p) * p
    d: float = (24.0 * ir) * (s * (2.0 * s - 1.0))
    a: float = ir * (d - fc)
    fx: float = a * x
    fy: float = a * y
    fz: float = a * z
    out[i] += fx
    out[i + 1] += fy
    out[i + 2] += fz
    out[j] -= fx
    out[j + 1] -= fy
    out[j + 2] -= fz
    accum(out, 1500, ((4.0 * s) * (s - 1.0) - wc) + (rr - 2.5) * fc)
    accum(out, 1501, x * fx)
    accum(out, 1502, x * fy)
    accum(out, 1503, x * fz)
    accum(out, 1504, y * fx)
    accum(out, 1505, y * fy)
    accum(out, 1506, y * fz)
    accum(out, 1507, z * fx)
    accum(out, 1508, z * fy)
    accum(out, 1509, z * fz)


def forces(q: F, w: W, links: IW, out: W) -> None:
    for i in range(1520):
        out[i] = 0.0
    for i in range(64):
        links[i] = -1
    for i in range(1500):
        w[i] = wrap(q[i])
    for i in range(500):
        a: int = 499 - i
        cell: int = center(w, 3 * a)
        links[64 + a] = links[cell]
        links[cell] = a
    sc: float = (0.16 * 0.16) * 0.16
    wc: float = (4.0 * sc) * (sc - 1.0)
    fc: float = (24.0 * 0.4) * (sc * (2.0 * sc - 1.0))
    for i in range(500):
        home: int = center(w, 3 * i)
        for dz in range(3):
            cz: int = neighbor(home // 16, dz)
            for dy in range(3):
                cy: int = neighbor((home // 4) & 3, dy)
                for dx in range(3):
                    cx: int = neighbor(home & 3, dx)
                    j: int = links[cx + 4 * (cy + 4 * cz)]
                    while j >= 0:
                        if i < j:
                            pair(w, 3 * i, 3 * j, wc, fc, out)
                        j = links[64 + j]


def next_seed(seed: int) -> int:
    return (48271 * seed) % 2147483647


def kinetic(v: F) -> float:
    k: float = 0.0
    for i in range(500):
        o: int = 3 * i
        k += (v[o] * v[o] + v[o + 1] * v[o + 1]) + v[o + 2] * v[o + 2]
    return 0.5 * k


def trajectory(q0: F, v0: F, steps: int, stochastic: bool, out: W) -> None:
    q: W = floats(1500)
    v: W = floats(1500)
    w: W = floats(1500)
    f: W = floats(1520)
    links: IW = ints(564)
    for i in range(1500):
        q[i] = q0[i]
        v[i] = v0[i]
    seed: int = 16271
    dt: float = 0.002
    h: float = 0.001
    decay: float = exp(-0.8 * dt)
    sd: float = sqrt(0.7 * (1.0 - exp(-1.6 * dt)))
    forces(q, w, links, f)
    e0: float = kinetic(v) + f[1500]
    drift: float = 0.0
    km: float = 0.0
    um: float = 0.0
    for step in range(steps):
        for i in range(1500):
            v[i] += h * f[i]
        if stochastic:
            for i in range(1500):
                q[i] += h * v[i]
            for i in range(750):
                seed = next_seed(seed)
                rr: float = sqrt(-2.0 * log(float(seed) * 4.656612875245797e-10))
                seed = next_seed(seed)
                a: float = float(seed) * 2.9258361598967696e-9
                v[2 * i] = decay * v[2 * i] + sd * (rr * cos(a))
                v[2 * i + 1] = decay * v[2 * i + 1] + sd * (rr * sin(a))
            for i in range(1500):
                q[i] += h * v[i]
        else:
            for i in range(1500):
                q[i] += dt * v[i]
        forces(q, w, links, f)
        for i in range(1500):
            v[i] += h * f[i]
        ke: float = kinetic(v)
        u: float = f[1500]
        drift = max(drift, abs((ke + u) - e0))
        km += (ke - km) / float(step + 1)
        um += (u - um) / float(step + 1)
    out[4510] = e0
    out[4511] = drift
    out[4512] = km
    out[4513] = um
    for i in range(1500):
        out[i] = q[i]
        out[1500 + i] = v[i]
    for i in range(1510):
        out[3000 + i] = f[i]


def row(dot: F, x: F, o: int) -> float:
    r: float = 0.0
    for j in range(6):
        r += dot[o + j] * x[j]
    return r


def polynomial(z: float, b: float, c: float, d: float) -> float:
    return z * (z * (z + b) + c) + d


def polish(z0: float, b: float, c: float, d: float) -> float:
    z: float = z0
    for i in range(3):
        der: float = z * (3.0 * z + 2.0 * b) + c
        if der != 0.0:
            step: float = polynomial(z, b, c, d) / der
            if abs(step) < 1e-8 + 0.25 * abs(z):
                z -= step
    return z


def cbrt(x: float) -> float:
    if x == 0.0:
        return 0.0
    a: float = abs(x)
    y: float = exp(log(a) / 3.0)
    u: float = (2.0 * y + a / (y * y)) / 3.0
    if x < 0.0:
        return -u
    return u


def attraction(a: float, b: float, z: float) -> float:
    den: float = z - 0.41421356237309505 * b
    x: float = (2.82842712474619 * b) / den
    if x < 1e-8:
        return (a / den) * (1.0 - 0.5 * x)
    return (a / den) * (log1p(x) / x)


def gibbs(a: float, b: float, z: float) -> float:
    return ((z - 1.0) - log(z - b)) - attraction(a, b, z)


def eos_root(a: float, b: float, phase: int) -> float:
    c2: float = 2.0 * b - (1.0 + b)
    c1: float = a + (-(b * b) - (2.0 * b) * (1.0 + b))
    c0: float = -(-(b * b) * (1.0 + b) + a * b)
    t: float = c2 / 3.0
    p: float = (c1 - c2 * t) / 3.0
    q: float = -0.5 * (c0 + t * (2.0 * (t * t) - c1))
    disc: float = q * q + p * (p * p)
    if p < 0.0 and disc <= 0.0:
        rad: float = 2.0 * sqrt(-p)
        t0: float = atan2(sqrt(max(0.0, -disc)), q) / 3.0
        z0: float = polish(rad * cos(t0 + 2.0943951023931957) - t, c2, c1, c0)
        z1: float = polish(rad * cos(t0 - 2.0943951023931957) - t, c2, c1, c0)
        z2: float = polish(rad * cos(t0) - t, c2, c1, c0)
        l: float = z0
        if l <= b:
            l = z1
        if l <= b:
            l = z2
        if phase < 0:
            return l
        if phase == 0 and gibbs(a, b, l) < gibbs(a, b, z2):
            return l
        return z2
    s: float = sqrt(max(0.0, disc))
    if q < 0.0:
        s = -s
    u: float = cbrt(q + s)
    v: float = 0.0
    if u != 0.0:
        v = -p / u
    return polish((u + v) - t, c2, c1, c0)


def phase_state(aa: F, bb: F, dd: F, rt: float, x: F, phase: int, phi: W) -> float:
    ab: W = floats(6)
    a: float = 0.0
    b: float = 0.0
    d: float = 0.0
    for i in range(6):
        ab[i] = row(aa, x, 6 * i)
        a += x[i] * ab[i]
        b += x[i] * bb[i]
        d += x[i] * row(dd, x, 6 * i)
    z: float = eos_root(a, b, phase)
    require(z > b)
    lg: float = log(z - b)
    l: float = attraction(a, b, z)
    for i in range(6):
        bi: float = bb[i] / b
        phi[i] = ((bi * (z - 1.0)) - lg) - l * (2.0 * (ab[i] / a) - bi)
    dl: float = (d / a) * l
    phi[6] = rt * (((z - 1.0) - l) + dl)
    phi[7] = 8.31446261815324 * (lg + dl)
    return z


def weights(z: F, w: F, f: F, sign: float, out: W) -> None:
    s: float = 0.0
    for i in range(6):
        out[i] = z[i] * exp(clamp(sign * (w[i] - f[i]), -500.0, 500.0))
        s += out[i]
    for i in range(6):
        out[i] /= s


def tangent_gap(z: F, trial: F, lf: F, phi: F) -> float:
    tpd: float = 0.0
    for i in range(6):
        tpd += trial[i] * ((log(trial[i]) - log(z[i])) + (phi[i] - lf[i]))
    return tpd


def unstable(aa: F, bb: F, dd: F, rt: float, z: F, lf: F, wilson: F, phase: int) -> bool:
    old: W = floats(6)
    new: W = floats(6)
    phi: W = floats(8)
    zero: W = floats(6)
    weights(z, wilson, zero, float(phase), old)
    for k in range(140):
        phase_state(aa, bb, dd, rt, old, 0, phi)
        if tangent_gap(z, old, lf, phi) < -1e-10:
            return True
        weights(z, lf, phi, 1.0, new)
        d: float = 0.0
        dz: float = 0.0
        for i in range(6):
            d = max(d, abs(old[i] - new[i]))
            dz = max(dz, abs(z[i] - new[i]))
            old[i] = new[i]
        if d < 1e-9 or dz < 1e-9:
            return False
    require(False)
    return False


def rr(z: F, k: F, b: float) -> float:
    f: float = 0.0
    for i in range(6):
        f += z[i] * ((k[i] - 1.0) / ((1.0 - b) + b * k[i]))
    return f


def rr_beta(z: F, k: F) -> float:
    l: float = 0.0
    h: float = 1.0
    b: float = 0.5
    for step in range(80):
        f: float = 0.0
        d: float = 0.0
        for i in range(6):
            r: float = (k[i] - 1.0) / ((1.0 - b) + b * k[i])
            v: float = z[i] * r
            f += v
            d -= v * r
        if abs(f) < 1e-16:
            return b
        if f > 0.0:
            l = b
        if f < 0.0:
            h = b
        mid: float = 0.5 * (l + h)
        if mid == l or mid == h:
            return mid
        v0: float = b - f / d
        b = mid
        if v0 > l and v0 < h:
            b = v0
    return b


def flash(c: F, z: F, temp: float, pres: float, o: int, out: W) -> None:
    a: W = floats(6)
    bb: W = floats(6)
    aa: W = floats(36)
    dd: W = floats(36)
    slope: W = floats(6)
    rt: float = 8.31446261815324 * temp
    w: W = floats(6)
    k: W = floats(6)
    x: W = floats(6)
    y: W = floats(6)
    l: W = floats(8)
    v: W = floats(8)
    for i in range(6):
        tr: float = temp / c[3 * i]
        pc: float = c[3 * i + 1]
        om: float = c[3 * i + 2]
        kap: float = 0.37464 + om * (1.54226 - 0.26992 * om)
        s: float = 1.0 + kap * (1.0 - sqrt(tr))
        p: float = pres / pc
        base: float = sqrt(0.4572355289213822 * p) / tr
        a[i] = base * abs(s)
        sign: float = -0.5
        if s < 0.0:
            sign = 0.5
        slope[i] = sign * (base * (kap * sqrt(tr)))
        bb[i] = 0.07779607390388846 * (p / tr)
        w[i] = clamp((log(pc) - log(pres)) + (5.373 * (1.0 + om)) * (1.0 - c[3 * i] / temp), -40.0, 40.0)
    for i in range(6):
        for j in range(6):
            aa[6 * i + j] = a[i] * a[j]
            dd[6 * i + j] = a[i] * slope[j] + a[j] * slope[i]
    lf: W = floats(8)
    phase_state(aa, bb, dd, rt, z, 0, lf)
    uv: bool = unstable(aa, bb, dd, rt, z, lf, w, 1)
    if not uv:
        uv = unstable(aa, bb, dd, rt, z, lf, w, -1)
    require(uv)
    for t in range(140):
        for i in range(6):
            k[i] = exp(clamp(w[i], -60.0, 60.0))
        require(rr(z, k, 0.0) > 0.0 and rr(z, k, 1.0) < 0.0)
        beta: float = rr_beta(z, k)
        for i in range(6):
            x[i] = z[i] / ((1.0 - beta) + beta * k[i])
            y[i] = k[i] * x[i]
        lz: float = phase_state(aa, bb, dd, rt, x, 0, l)
        vz: float = phase_state(aa, bb, dd, rt, y, 0, v)
        err: float = 0.0
        sep: float = 0.0
        for i in range(6):
            eq: float = l[i] - v[i]
            err = max(err, abs(w[i] - eq))
            sep = max(sep, abs(x[i] - y[i]))
            w[i] = eq
        require(sep >= 1e-8)
        if err < 2e-12:
            dg: float = (1.0 - beta) * tangent_gap(z, x, lf, l) + beta * tangent_gap(z, y, lf, v)
            require(dg < 0.0 and lz <= vz)
            out[o] = beta
            out[o + 1] = lz
            out[o + 2] = vz
            for i in range(6):
                out[o + 3 + i] = x[i]
                out[o + 9 + i] = y[i]
            out[o + 15] = l[6]
            out[o + 16] = l[7]
            out[o + 17] = v[6]
            out[o + 18] = v[7]
            return
    require(False)


def flash_batch(c: F, z: F, n: int, out: W) -> None:
    for i in range(n):
        temp: float = 276.0 + float(i % 32) * 0.25
        press: float = 1590000.0 + float((i // 32) % 64) * 5000.0
        flash(c, z, temp, press, 19 * i, out)


def digest(a: F, n: int, scale: float) -> int:
    h: int = 2166136261
    for i in range(n):
        q: int = int(a[i] * scale)
        h = ((h ^ (q & 4294967295)) * 16777619) & 4294967295
    return h


# Wrapper is intentionally not part of the portable scalar kernels above.
def main() -> None:
    data = np.fromfile(sys.argv[1], dtype="<f8")
    if len(data) != 3024 or not np.isfinite(data).all():
        raise ValueError("invalid benchmark fixture")
    q, v, c, z = (x.tolist() for x in np.split(data, (1500, 3000, 3018)))
    a, b, batch = floats(4514), floats(4514), floats(38000)
    trajectory(q, v, 1, False, a)
    trajectory(q, v, 1, True, b)
    flash_batch(c, z, 1, batch)
    t0 = time.perf_counter_ns()
    trajectory(q, v, 100, False, a)
    t1 = time.perf_counter_ns()
    trajectory(q, v, 80, True, b)
    t2 = time.perf_counter_ns()
    flash_batch(c, z, 2000, batch)
    t3 = time.perf_counter_ns()
    print(t1-t0, t2-t1, t3-t2, digest(a, 4514, 1e5), digest(b, 4514, 1e5), digest(batch, 38000, 1e6))


if __name__ == "__main__":
    main()
