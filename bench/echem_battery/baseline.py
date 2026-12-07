"""Matched reference kernels for the electrochemistry benchmark (NumPy binary64 buffers)."""
from math import asinh, cos, exp, floor, log, sin, sqrt
from time import perf_counter_ns

import numpy as np

V = np.ndarray
R = np.ndarray


def zeros(n: int) -> V:
    return np.zeros(n, dtype=np.float64)


def quant(h: int, i: int, x: float) -> int:
    return (h + (1 + i % 1021) * int(floor(x * 1.0e5 + 0.5))) & 4294967295


def checksum(h: int, data: R, n: int) -> int:
    for i in range(n):
        h = quant(h, i, data[i])
    return h


def objective(x: R, freq: R, obs: R, n: int, residual: V, jac: V) -> float:
    """Five-coordinate analytic Randles Jacobian and modulus-weighted residuals."""
    rs: float = exp(x[0])
    rct: float = exp(x[1])
    q: float = exp(x[2])
    alpha: float = x[3]
    aw: float = exp(x[4])
    ca: float = cos(1.5707963267948966 * alpha)
    sa: float = sin(1.5707963267948966 * alpha)
    cost: float = 0.0
    for i in range(n):
        w: float = 6.283185307179586 * freq[i]
        lw: float = log(w)
        yp: float = q * exp(alpha * lw)
        yr: float = yp * ca
        yi: float = yp * sa
        wr: float = 0.7071067811865476 * aw / sqrt(w)
        wi: float = -wr
        fr: float = rct + wr
        fi: float = wi
        dr: float = 1.0 + (yr * fr - yi * fi)
        di: float = yr * fi + yi * fr
        k: float = max(abs(dr), abs(di))
        u: float = dr / k
        v: float = di / k
        ds: float = u * u + v * v
        ir: float = (u / k) / ds
        ii: float = -(v / k) / ds
        zr: float = fr * ir - fi * ii
        zi: float = fr * ii + fi * ir
        ur: float = ir * ir - ii * ii
        ui: float = ir * ii + ii * ir
        qr: float = zr * zr - zi * zi
        qi: float = zr * zi + zi * zr
        cr: float = -(qr * yr - qi * yi)
        ci: float = -(qr * yi + qi * yr)
        ar: float = cr * lw - ci * 1.5707963267948966
        ai: float = cr * 1.5707963267948966 + ci * lw
        er: float = ur * wr - ui * wi
        ei: float = ur * wi + ui * wr
        j: int = 2 * i
        m: float = max(1.0e-100, max(abs(obs[j]), abs(obs[j + 1])))
        orr: float = obs[j] / m
        oii: float = obs[j + 1] / m
        weight: float = (1.0 / m) / max(1.0, sqrt(orr * orr + oii * oii))
        xr: float = weight * ((rs + zr) - obs[j])
        xi: float = weight * (zi - obs[j + 1])
        residual[j] = xr
        residual[j + 1] = xi
        cost += xr * xr + xi * xi
        off: int = 10 * i
        jac[off] = weight * rs
        jac[off + 1] = weight * (rct * ur)
        jac[off + 2] = weight * cr
        jac[off + 3] = weight * ar
        jac[off + 4] = weight * er
        jac[off + 5] = 0.0
        jac[off + 6] = weight * (rct * ui)
        jac[off + 7] = weight * ci
        jac[off + 8] = weight * ai
        jac[off + 9] = weight * ei
    return cost


def gram(jac: R, residual: R, rows: int, a: V, g: V) -> None:
    """Compute J'J and J'r using the same row order as the production solver."""
    for i in range(5):
        gs: float = 0.0
        for k in range(rows):
            gs += jac[5 * k + i] * residual[k]
        g[i] = gs
        for j in range(i, 5):
            s: float = 0.0
            for k in range(rows):
                s += jac[5 * k + i] * jac[5 * k + j]
            a[5 * i + j] = s
            a[5 * j + i] = s


def damped_step(a: R, g: R, mu: float, out: V) -> bool:
    """Solves the damped five-dimensional normal equations by Cholesky."""
    l: V = zeros(25)
    for i in range(5):
        for j in range(i + 1):
            s: float = 0.0
            for k in range(j):
                s += l[5 * i + k] * l[5 * j + k]
            d: float = a[5 * i + j]
            if i == j:
                d += mu * (d if d > 0.0 else 1.0)
                if d <= s:
                    return False
                l[5 * i + j] = sqrt(d - s)
            else:
                l[5 * i + j] = (d - s) / l[5 * j + j]
    for i in range(5):
        s: float = 0.0
        for j in range(i):
            s += l[5 * i + j] * out[j]
        out[i] = (-g[i] - s) / l[5 * i + i]
    for v in range(5):
        i: int = 4 - v
        s: float = 0.0
        for j in range(i + 1, 5):
            s += l[5 * j + i] * out[j]
        out[i] = (out[i] - s) / l[5 * i + i]
    return True


def cnls(freq: R, data: R, n: int, p: V) -> None:
    """LM with log-positive parameters, direct alpha, and a decrease-only damping schedule."""
    p[0] = log(1.2)
    p[1] = log(3.0)
    p[2] = log(0.05)
    p[3] = 0.71
    p[4] = log(0.8)
    residual: V = zeros(2 * n)
    jac: V = zeros(10 * n)
    trial_residual: V = zeros(2 * n)
    trial_jac: V = zeros(10 * n)
    a: V = zeros(25)
    g: V = zeros(5)
    d: V = zeros(5)
    y: V = zeros(5)
    cost: float = objective(p, freq, data, n, residual, jac)
    mu: float = 0.001
    refresh: bool = True
    for attempt in range(80):
        if cost < 1.0e-30:
            break
        if refresh:
            gram(jac, residual, 2 * n, a, g)
            refresh = False
        if not damped_step(a, g, mu, d):
            mu *= 10.0
            continue
        step: float = 0.0
        valid: bool = True
        for j in range(5):
            step = max(step, abs(d[j]))
            y[j] = p[j] + d[j]
            if j == 3:
                valid = valid and y[j] > 0.0 and y[j] < 1.0
            else:
                valid = valid and abs(y[j]) < 75.0
        if not valid:
            mu *= 10.0
            continue
        new_cost: float = objective(y, freq, data, n, trial_residual, trial_jac)
        if new_cost < cost:
            for j in range(5):
                p[j] = y[j]
            if new_cost < 1.0e-30 or step < 2.0e-14 or (step < 1.0e-9 and cost - new_cost <= 2.0e-14 * cost):
                break
            for j in range(2 * n):
                residual[j] = trial_residual[j]
            for j in range(10 * n):
                jac[j] = trial_jac[j]
            cost = new_cost
            mu = max(1.0e-15, 0.2 * mu)
            refresh = True
        else:
            if mu < 0.1 and step < 2.0e-12:
                break
            mu *= 10.0
    for i in range(5):
        if i != 3:
            p[i] = exp(p[i])


def eis_fixture(freq: V, data: V, n: int, count: int) -> None:
    """Shared geometric frequency window and independent synthetic Randles spectra."""
    for i in range(n):
        freq[i] = exp(-5.0 + 13.0 * (float(i) / float(n - 1)))
    for rep in range(count):
        rs: float = 0.8 + 0.002 * float(rep)
        rct: float = 4.1 + 0.01 * float(rep)
        q: float = 0.032 + 0.00003 * float(rep)
        alpha: float = 0.84 - 0.0002 * float(rep)
        aw: float = 0.6 + 0.003 * float(rep)
        for i in range(n):
            w: float = 6.283185307179586 * freq[i]
            w0: float = 0.7071067811865476 * aw / sqrt(w)
            angle: float = 1.5707963267948966 * alpha
            yp: float = q * exp(alpha * log(w))
            yr: float = yp * cos(angle)
            yi: float = yp * sin(angle)
            fr: float = rct + w0
            fi: float = -w0
            dr: float = 1.0 + (yr * fr - yi * fi)
            di: float = yr * fi + yi * fr
            ds: float = dr * dr + di * di
            j: int = 2 * (rep * n + i)
            data[j] = rs + (fr * dr + fi * di) / ds
            data[j + 1] = (fi * dr - fr * di) / ds


def eis(count: int, n: int, freq: R, data: R) -> int:
    h: int = 0
    p: V = zeros(5)
    obs: V = zeros(2 * n)
    for rep in range(count):
        for i in range(2 * n):
            obs[i] = data[rep * 2 * n + i]
        cnls(freq, obs, n, p)
        h = checksum(h, p, 5)
    return h


def volume(i: int) -> float:
    x: float = float(i)
    return 1.0 + 3.0 * (x * (x + 1.0))


def factor(a: V, impulse: V, n: int, dt: float, sign: float) -> None:
    """Conservative volume weights and a precomputed Thomas factor/flux response."""
    rate: float = 1e-13 / (1e-5 * 1e-5)
    x: float = float(n)
    k: float = 1.5 * ((x * x) * (rate * dt))
    upper: float = 0.0
    for i in range(n):
        f: float = float(i)
        norm: float = k / volume(i)
        l: float = norm * (f * f)
        r: float = norm * ((f + 1.0) * (f + 1.0)) if i + 1 < n else 0.0
        d: float = 1.0 / (1.0 + (l * (1.0 - upper) + r))
        upper = r * d
        a[4 * i] = l
        a[4 * i + 1] = r
        a[4 * i + 2] = d
        a[4 * i + 3] = upper
    rhs: float = (sign / 18000.0 * dt) * ((x * (x * x)) / volume(n - 1))
    impulse[n - 1] = rhs * a[4 * (n - 1) + 2]
    for t in range(n - 1):
        i: int = n - 2 - t
        impulse[i] = impulse[i + 1] * a[4 * i + 3]


def solve_shells(a: R, impulse: R, x: V, d: V, n: int, current: float) -> float:
    """Advances the zero-flux system, adds the affine flux response, and returns volume average."""
    prev: float = 0.0
    for i in range(n):
        y: float = x[i]
        l: float = x[i - 1] if i > 0 else y
        r: float = x[i + 1] if i + 1 < n else y
        b: float = y + (a[4 * i] * (l - y) + a[4 * i + 1] * (r - y))
        prev = a[4 * i + 2] * (b + a[4 * i] * prev)
        d[i] = prev
    prev = 0.0
    for j in range(n):
        i: int = n - 1 - j
        prev = d[i] + prev * a[4 * i + 3]
        d[i] = prev
    s: float = 0.0
    for i in range(n):
        y: float = d[i] + current * impulse[i]
        x[i] = y
        s += y * volume(i)
    f: float = float(n)
    return s / (f * (f * f))


def moment(h: float, x: float, y: float, z: float, d: float, e: float) -> float:
    return (x + h * (-2.0 * y + h * z)) / (1.0 + h * (-2.0 * d + h * e))


def spm(cells: int, n: int, steps: int) -> int:
    h: int = 0
    hs: float = 1.0 / float(n)
    m1: float = moment(hs, 0.5, 0.3333333333333333, 0.25, 0.5, 0.3333333333333333)
    m2: float = moment(hs, 1.5, 2.3333333333333335, 3.75, 1.5, 2.3333333333333335)
    n1: float = moment(hs, 0.3333333333333333, 0.25, 0.2, 0.5, 0.3333333333333333)
    n2: float = moment(hs, 2.3333333333333335, 3.75, 6.2, 1.5, 2.3333333333333335)
    sb: float = n1 / (n2 - n1)
    sa: float = hs * (m1 - sb * (m2 - m1))
    grad: float = (1.0 / 18000.0) / (3.0 * (1e-13 / (1e-5 * 1e-5)))
    dt: float = 3.6
    for rep in range(cells):
        i: float = 1.0 + 0.02 * float(rep)
        ap: V = zeros(4 * n)
        an: V = zeros(4 * n)
        bp: V = zeros(n)
        bn: V = zeros(n)
        p: V = zeros(n)
        q: V = zeros(n)
        dp: V = zeros(n)
        dn: V = zeros(n)
        trace: V = zeros(9 * steps)
        factor(ap, bp, n, dt, 1.0)
        factor(an, bn, n, dt, -1.0)
        for j in range(n):
            p[j] = 0.20
            q[j] = 0.80
        temp: float = 298.15
        for j in range(steps):
            mp: float = solve_shells(ap, bp, p, dp, n, i)
            mn: float = solve_shells(an, bn, q, dn, n, i)
            sp: float = p[n - 1] + (sb * (p[n - 1] - p[n - 2]) + sa * (i * grad))
            sn: float = q[n - 1] + (sb * (q[n - 1] - q[n - 2]) + sa * (i * -grad))
            yn: float = 1.0 - sn
            up: float = 4.35 - sp * (0.6 + sp * 0.35)
            un: float = 0.06 + yn * (0.10 + 0.20 * yn)
            ocv: float = up - un
            ip: float = 8.0 * (2.0 * sqrt(sp * (1.0 - sp)))
            inn: float = 8.0 * (2.0 * sqrt(sn * (1.0 - sn)))
            vt: float = 8.617333262145179e-5 * temp
            vp: float = vt * (2.0 * asinh(0.5 * (i / ip)))
            vn: float = vt * (2.0 * asinh(0.5 * (i / inn)))
            volt: float = ocv - ((vp + vn) + i * 0.025)
            k: float = dt * (1.0 / 170.0)
            b: float = 0.5 * (k * 0.25)
            temp += (k * (i * (ocv - volt)) - (2.0 * b) * (temp - 298.15)) / (1.0 + b)
            off: int = 9 * j
            trace[off] = float(j + 1) * dt
            trace[off + 1] = i
            trace[off + 2] = volt
            trace[off + 3] = ocv
            trace[off + 4] = temp
            trace[off + 5] = sp
            trace[off + 6] = sn
            trace[off + 7] = mp
            trace[off + 8] = mn
        h = checksum(h, trace, 9 * steps)
    return h


def mesh(i: int, n: int, end: float) -> float:
    x: float = float(i) / float(n)
    return end * (x * (0.075 + 0.925 * x))


def cv(count: int, n: int, half: int) -> int:
    h: int = 0
    span: float = 48.0
    vt: float = 8.617333262145179e-5 * 298.15
    dt: float = 2.0 * span / float(half)
    end: float = 18.0 * sqrt(span)
    hh: float = mesh(1, n, end)
    xx: float = mesh(2, n, end)
    d0: float = xx / (hh * (xx - hh))
    d1: float = hh / (xx * (xx - hh))
    far: float = 1.0 / (1.0 + exp(span))
    for rep in range(count):
        scan: float = 0.025 + 0.01 * float(rep)
        amp: float = 96485.33212331002 * (0.0001 * (10.0 * (sqrt(1e-9) * sqrt(scan / vt))))
        a: V = zeros(4 * n)
        old: V = zeros(n + 1)
        w: V = zeros(n + 1)
        trace: V = zeros(4 * half + 2)
        prev: float = 0.0
        for i in range(1, n):
            x: float = mesh(i, n, end)
            h0: float = x - mesh(i - 1, n, end)
            h1: float = mesh(i + 1, n, end) - x
            l: float = dt / (h0 * (h0 + h1))
            r: float = dt / (h1 * (h0 + h1))
            d: float = 1.0 / (1.0 + (l * (1.0 - prev) + r))
            prev = r * d
            a[4 * i] = l
            a[4 * i + 1] = r
            a[4 * i + 2] = d
            a[4 * i + 3] = prev
        for j in range(n + 1):
            old[j] = far
        trace[0] = -span * vt
        for j in range(1, 2 * half + 1):
            p: int = j if j <= half else 2 * half - j
            e: float = span * (float(2 * p) / float(half) - 1.0)
            s: float = 1.0 / (1.0 + exp(-e))
            prev = s
            for i in range(1, n):
                x: float = old[i]
                b: float = x + (a[4 * i] * (old[i - 1] - x) + a[4 * i + 1] * (old[i + 1] - x))
                prev = a[4 * i + 2] * (b + a[4 * i] * prev)
                w[i] = prev
            w[n - 1] += far * a[4 * (n - 1) + 3]
            prev = 0.0
            for t in range(n - 1):
                i: int = n - 1 - t
                prev = w[i] + prev * a[4 * i + 3]
                old[i] = prev
            old[0] = s
            trace[2 * j] = e * vt
            trace[2 * j + 1] = ((s - old[1]) * d0 - (s - old[2]) * d1) * amp
        h = checksum(h, trace, 4 * half + 2)
    return h


if __name__ == "__main__":
    freq = zeros(60)
    data = zeros(100 * 120)
    eis_fixture(freq, data, 60, 100)
    eis(100, 60, freq, data)
    spm(20, 40, 1000)
    cv(10, 128, 400)
    start = perf_counter_ns()
    a = eis(100, 60, freq, data)
    middle = perf_counter_ns()
    b = spm(20, 40, 1000)
    last = perf_counter_ns()
    c = cv(10, 128, 400)
    stop = perf_counter_ns()
    print(middle - start, last - middle, stop - last, a, b, c)
