"""Scalar binary64 reference arms. NumPy supplies packed binary64 fixture storage."""
import sys
from math import exp, log, log1p, sqrt
from time import perf_counter_ns

import numpy as np


# Keep the match kernels in the C, Rust, Go, JS, and Alien arms in sync.
def reference(x: float, h: int) -> int:
    return (h * 127 + int(x * 100000.0 + 0.5)) % 2147483647


def kval(a: int, temp: float, prop: list[float]) -> float:
    return exp(2.302585092994046 * prop[a] - 2.302585092994046 * prop[a + 1] / (temp + prop[a + 2]))


def bubble(x: list[float], row: int, temp: float, prop: list[float]) -> float:
    lo: float = 320.0
    hi: float = 1600.0 / 4.2
    for _ in range(65):
        val: float = 0.0
        deriv: float = 0.0
        for i in range(5):
            a: int = i * 5
            den: float = temp + prop[a + 2]
            y: float = x[row + i] * kval(a, temp, prop)
            val = val + y
            deriv = deriv + y * ((2.302585092994046 * prop[a + 1] / den) / den)
        f: float = val - 1.0
        if abs(f) < 4e-16 or lo == hi or _ == 64:
            return temp
        if f < 0.0:
            lo = temp
        if f > 0.0:
            hi = temp
        z: float = temp - f / deriv
        if not (z > lo and z < hi):
            z = lo + 0.5 * (hi - lo)
        if z == temp:
            return temp
        temp = z
    return temp


def certified(x: list[float], y: list[float], ls: list[float], vs: list[float], feed: list[float]) -> int:
    err: float = 0.0
    for j in range(20):
        sx: float = 0.0
        sy: float = 0.0
        for i in range(5):
            n: int = j * 5 + i
            inflow: float = 0.0
            outflow: float = vs[1] * x[n]
            vf: float = 0.0
            vfout: float = 0.0
            f: float = 0.0
            if j < 19:
                vf = vs[j + 1] * y[n + 5]
            if j > 0:
                inflow = ls[j - 1] * x[n - 5]
                outflow = ls[j] * x[n]
                vfout = vs[j] * y[n]
            if j == 9:
                f = feed[i]
            err = max(err, abs((inflow - outflow) + ((vf - vfout) + f)))
            sx = sx + x[n]
            sy = sy + y[n]
        if not (abs(sx - 1.0) < 5e-14 and abs(sy - 1.0) < 5e-14):
            return 0
    for i in range(5):
        err = max(err, abs((feed[i] - 0.43 * x[i]) - (1.0 - 0.43) * x[95 + i]))
    if err < 8e-14:
        return 1
    return 0


def column(index: int, h: int, prop: list[float]) -> int:
    feed: list[float] = array(5, 0.0)
    dz: float = float(index % 17) / 1000.0
    feed[0] = 0.23 + dz
    feed[1] = 0.18 - dz
    feed[2] = 0.31
    feed[3] = 0.19
    feed[4] = 0.09
    xd: float = 0.43
    rr: float = 2.4 + float(index % 23) / 40.0
    x: list[float] = array(100, 0.0)
    k: list[float] = array(100, 0.0)
    y: list[float] = array(100, 0.0)
    nx: list[float] = array(100, 0.0)
    ts: list[float] = array(20, 320.0 + 0.5 * (1600.0 / 4.2 - 320.0))
    hl: list[float] = array(20, 0.0)
    hv: list[float] = array(20, 0.0)
    ls: list[float] = array(20, 0.0)
    vs: list[float] = array(20, 0.0)
    cs: list[float] = array(20, 0.0)
    ds: list[float] = array(20, 0.0)
    for i in range(100):
        x[i] = feed[i % 5]
    for _ in range(4096):
        for j in range(20):
            row: int = j * 5
            ts[j] = bubble(x, row, ts[j], prop)
            hl[j] = 0.0
            hv[j] = 0.0
            for i in range(5):
                n: int = row + i
                a: int = i * 5
                k[n] = kval(a, ts[j], prop)
                y[n] = x[n] * k[n]
                s: float = prop[a + 3] * (ts[j] - 298.15)
                hl[j] = hl[j] + x[n] * s
                hv[j] = hv[j] + y[n] * (s + prop[a + 4])
        ls[0] = xd * rr
        vs[1] = ls[0] + xd
        for j in range(1, 19):
            f: float = 0.0
            hf: float = 0.0
            if j >= 9:
                f = 1.0
            if j == 9:
                hf = 0.095
            off: float = f - xd
            vs[j + 1] = ((vs[j] * hv[j] - ls[j - 1] * hl[j - 1]) + (off * hl[j] - hf)) / (hv[j + 1] - hl[j])
            ls[j] = vs[j + 1] + off
        ls[19] = 1.0 - xd
        for i in range(5):
            cs[0] = -k[5 + i]
            ds[0] = 0.0
            for j in range(1, 20):
                n: int = j * 5 + i
                low: float = -ls[j - 1]
                up: float = 0.0
                source: float = 0.0
                if j < 19:
                    up = -(vs[j + 1] * k[n + 5])
                if j == 9:
                    source = feed[i]
                den: float = (ls[j] + vs[j] * k[n]) - low * cs[j - 1]
                cs[j] = up / den
                ds[j] = (source - low * ds[j - 1]) / den
            nxt: float = 0.0
            for j in range(19, -1, -1):
                nxt = ds[j] - cs[j] * nxt
                nx[j * 5 + i] = nxt
        defect: float = 0.0
        for j in range(20):
            total: float = 0.0
            row: int = j * 5
            for i in range(5):
                total = total + nx[row + i]
            defect = max(defect, abs(total - 1.0))
            for i in range(5):
                n: int = row + i
                nx[n] = nx[n] / total
        if defect < 2e-14 and certified(x, y, ls, vs, feed) != 0:
            for i in range(100):
                h = reference(x[i], h)
                h = reference(y[i], h)
            for j in range(20):
                h = reference(ts[j] / 1000.0, h)
                h = reference(ls[j], h)
                h = reference(vs[j], h)
            h = reference(vs[1] * (hv[1] - hl[0]), h)
            h = reference((ls[19] * hl[19] - ls[18] * hl[18]) + vs[19] * hv[19], h)
            return h
        for i in range(100):
            x[i] = nx[i]
    return -1


def ergun(eps: float, dp: float, rho: float, mu: float, u: float, length: float) -> float:
    solid: float = 1.0 - eps
    geom: float = (solid / dp) / (eps * (eps * eps))
    a: float = ((150.0 * mu) / dp) * (solid * geom)
    b: float = (1.75 * rho) * geom
    return length * (u * (a + b * u))


def rates(order: int, t0: float, rise: float, cool: float, logda: float, drop: float,
          x: float, u: float, p2: float, d: list[float], off: int) -> None:
    temp: float = (t0 + rise * x) + u
    tr: float = temp / t0
    c: float = (1.0 - x) * (sqrt(p2) / tr)
    if order == 2:
        c = c * c
    d[off] = exp(logda - 620.0 / temp) * c
    d[off + 1] = cool * (295.0 - temp)
    d[off + 2] = drop * tr


def reactor(i: int, h: int) -> int:
    t0: float = 310.0 + float(i % 7)
    rise: float = 120.0 + float(i % 31)
    a: float = 2.0 + float(i % 23) * 0.07
    tau: float = 1.2 + float(i % 13) * 0.04
    u0: float = 0.12 + float(i % 17) * 0.004
    order: int = i % 2 + 1
    cool: float = tau * 0.08
    logda: float = log(tau) + log(a)
    drop: float = -2.0 * (3.0 * (ergun(0.4, 0.004, 3.0, 0.000018, u0, 1.0) / 480000.0))
    x: float = 0.0
    u: float = 0.0
    p: float = 1.0
    dt: float = 1.0 / 500.0
    hh: float = dt * 0.5
    dd: float = dt / 6.0
    d: list[float] = array(12, 0.0)
    for _ in range(500):
        rates(order, t0, rise, cool, logda, drop, x, u, p, d, 0)
        rates(order, t0, rise, cool, logda, drop, x + hh * d[0], u + hh * d[1], p + hh * d[2], d, 3)
        rates(order, t0, rise, cool, logda, drop, x + hh * d[3], u + hh * d[4], p + hh * d[5], d, 6)
        rates(order, t0, rise, cool, logda, drop, x + dt * d[6], u + dt * d[7], p + dt * d[8], d, 9)
        x = x + dd * ((d[0] + d[9]) + 2.0 * (d[3] + d[6]))
        u = u + dd * ((d[1] + d[10]) + 2.0 * (d[4] + d[7]))
        p = p + dd * ((d[2] + d[11]) + 2.0 * (d[5] + d[8]))
    return reference(sqrt(p), reference(((t0 + rise * x) + u) / 1000.0, reference(x, h)))


def decay(x: float) -> float:
    if x < 0.0001:
        return x * (1.0 + x * (-0.5 + x * (0.16666666666666667 + x * -0.041666666666666664)))
    return 1.0 - exp(-x)


def packed(i: int, h: int) -> int:
    eps: float = 0.36 + float(i % 61) * 0.001
    dp: float = 0.002 + float(i % 79) * 0.00005
    rho: float = 1.1 + float(i % 41) * 0.025
    mu: float = 0.000018 + float(i % 23) * 0.00000005
    u: float = 0.05 + float(i % 97) * 0.002
    loss: float = ergun(eps, dp, rho, mu, u, 2.5)
    ar: float = 9.81 * dp * dp * dp * rho * (2400.0 - rho) / (mu * mu)
    w: float = 0.0408 * ar
    re: float = w / (33.7 + sqrt(1135.69 + w))
    a: float = 0.6 + float(i % 81) * 0.01
    n: float = float(2 + i % 17)
    frac: float = n / (n + 1.0)
    if a != 1.0:
        lh: float = abs(log1p(a - 1.0))
        frac = decay(n * lh) / decay((n + 1.0) * lh)
        if a < 1.0:
            frac = frac * a
    return reference(frac, reference(re / 100.0, reference(loss / 10000.0, h)))


def array(n: int, value: float) -> list[float]:
    return [value] * n


def main() -> None:
    prop = np.asarray([
        5.0, 1600.0, 0.0, 0.0020, 1.0, 4.8, 1600.0, 0.0, 0.0021, 1.05,
        4.6, 1600.0, 0.0, 0.0022, 1.10, 4.4, 1600.0, 0.0, 0.0023, 1.15,
        4.2, 1600.0, 0.0, 0.0024, 1.20,
    ], dtype=np.float64).tolist()
    work = sys.argv[1]
    start = perf_counter_ns()
    h = 1
    if work == "mesh":
        for i in range(100):
            h = column(i, h, prop)
            if h < 0:
                raise RuntimeError("MESH did not converge")
    elif work == "pbr":
        for i in range(100):
            h = reactor(i, h)
    elif work == "packed":
        for i in range(50000):
            h = packed(i, h)
    else:
        raise ValueError(work)
    elapsed = perf_counter_ns() - start
    print(work, elapsed, h)


if __name__ == "__main__":
    main()
