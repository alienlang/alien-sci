"""NumPy arm: explicit direct solves, no SciPy integrators or linked BLAS in the timed kernel."""
from math import sqrt, pow, isfinite
from time import perf_counter_ns
import sys
import numpy as np

V = np.ndarray
P = np.ndarray


def zeros(n: int) -> V:
    return np.zeros(n, dtype=np.float64)


def izeros(n: int) -> P:
    return np.zeros(n, dtype=np.int64)


def die(message: str) -> None:
    raise RuntimeError(message)


def copy(n: int, dst: V, src: V) -> None:
    for i in range(n):
        dst[i] = src[i]


def init(work: int, y: V, n: int) -> None:
    if work == 0:
        y[0] = 2.0
    elif work == 1:
        y[0] = 1.0
    elif work == 2:
        for i in range(n // 2):
            y[2 * i] = 1.0 + 1.0e-5 * float((i + 1) * (n // 2 - i))
            y[2 * i + 1] = 3.0
    else:
        y[0] = 0.444
        y[1] = 0.00123
        y[3] = 0.007
        y[5] = (115.83 * y[0]) * y[3]


def rhs(work: int, y: V, f: V, n: int) -> None:
    if work == 0:
        f[0] = y[1]
        f[1] = (1000.0 * (1.0 - y[0] * y[0])) * y[1] - y[0]
    elif work == 1:
        d: float = -0.04 * y[0] + 1.0e4 * (y[1] * y[2])
        z: float = 3.0e7 * (y[1] * y[1])
        f[0] = d
        f[1] = -d - z
        f[2] = z
    elif work == 2:
        for j in range(n // 2):
            i: int = 2 * j
            u: float = y[i]
            v: float = y[i + 1]
            uv: float = (u * u) * v
            ul: float = 1.0 if i == 0 else y[i - 2]
            ur: float = 1.0 if i + 2 == n else y[i + 2]
            vl: float = 3.0 if i == 0 else y[i - 1]
            vr: float = 3.0 if i + 2 == n else y[i + 3]
            f[i] = ((1.0 - 4.0 * u) + uv) + 332.82 * ((ul + ur) - 2.0 * u)
            f[i + 1] = (3.0 * u - uv) + 332.82 * ((vl + vr) - 2.0 * v)
    else:
        a: float = y[0]
        b: float = y[1]
        c: float = y[2]
        q: float = y[3]
        e: float = y[4]
        z0: float = y[5]
        a2: float = a * a
        sq: float = sqrt(b)
        r1: float = 18.7 * ((a2 * a2) * sq)
        r2: float = 0.58 * (c * q)
        r3: float = (0.58 / 34.4) * (a * e)
        r4: float = 0.09 * (a * (q * q))
        r5: float = 0.42 * ((z0 * z0) * sq)
        feed: float = 3.3 * (0.9 / 737.0 - b)
        f[0] = ((-2.0 * r1 + r2) - r3) - r4
        f[1] = ((-0.5 * r1 - r4) - 0.5 * r5) + feed
        f[2] = (r1 - r2) + r3
        f[3] = (r3 - r2) - 2.0 * r4
        f[4] = (r2 - r3) + r5
        f[5] = (115.83 * a) * q - z0


def width(n: int, band: int) -> int:
    return n if band < 0 else 3 * band + 1


def cell(i: int, j: int, w: int, band: int) -> int:
    return i * w + (j if band < 0 else band + j - i)


def jac(work: int, n: int, band: int, y: V, fy: V, m: V) -> None:
    if work == 0:
        m[0] = 0.0
        m[1] = 1.0
        m[2] = -2000.0 * (y[0] * y[1]) - 1.0
        m[3] = 1000.0 * (1.0 - y[0] * y[0])
        return
    stride: int = n if band < 0 else 2 * band + 1
    pad: int = width(n, band)
    tmp: V = zeros(n)
    f: V = zeros(n)
    for color in range(stride):
        copy(n, tmp, y)
        for j in range(color, n, stride):
            value: float = y[j]
            atol: float = 2.0e-12 if work == 2 else 1.0e-10
            d: float = max(5.0e-324, 1.4901161193847656e-8 * max(abs(value), atol))
            tmp[j] = value - d if value > 1.0 else value + d
        rhs(work, tmp, f, n)
        for j in range(color, n, stride):
            lo: int = 0 if band < 0 else max(0, j - band)
            hi: int = n if band < 0 else min(n, j + band + 1)
            d0: float = tmp[j] - y[j]
            for i in range(lo, hi):
                m[cell(i, j, pad, band)] = (f[i] - fy[i]) / d0


def magnitude(a: V, k: int, lanes: int) -> float:
    return abs(a[k]) if lanes == 1 else max(abs(a[k]), abs(a[k + 1]))


def quotient(a: V, k: int, br: float, bi: float, lanes: int) -> None:
    if lanes == 1:
        a[k] = a[k] / br
    else:
        s: float = max(abs(br), abs(bi))
        u: float = br / s
        v: float = bi / s
        x: float = a[k] / s
        y: float = a[k + 1] / s
        d: float = u * u + v * v
        a[k] = (x * u + y * v) / d
        a[k + 1] = (y * u - x * v) / d


def subtract(a: V, k: int, xr: float, xi: float, yr: float, yi: float, lanes: int) -> None:
    a[k] = a[k] - (xr * yr if lanes == 1 else xr * yr - xi * yi)
    if lanes == 2:
        a[k + 1] = a[k + 1] - (xr * yi + xi * yr)


def lu(a: V, piv: P, n: int, band: int, lanes: int) -> bool:
    w: int = width(n, band)
    for k in range(n):
        last: int = n if band < 0 else min(n, k + band + 1)
        end: int = n if band < 0 else min(n, k + 2 * band + 1)
        best: int = k
        mag: float = -1.0
        for i in range(k, last):
            v: float = magnitude(a, lanes * cell(i, k, w, band), lanes)
            if v > mag:
                mag = v
                best = i
        if mag <= 0.0 or not isfinite(mag):
            return False
        piv[k] = best
        if best != k:
            for j in range(k, end):
                left: int = lanes * cell(k, j, w, band)
                right: int = lanes * cell(best, j, w, band)
                for l in range(lanes):
                    tmp: float = a[left + l]
                    a[left + l] = a[right + l]
                    a[right + l] = tmp
        pk: int = lanes * cell(k, k, w, band)
        br: float = a[pk]
        bi: float = a[pk + 1] if lanes == 2 else 0.0
        for i in range(k + 1, last):
            q: int = lanes * cell(i, k, w, band)
            quotient(a, q, br, bi, lanes)
            xr: float = a[q]
            xi: float = a[q + 1] if lanes == 2 else 0.0
            for j in range(k + 1, end):
                v0: int = lanes * cell(k, j, w, band)
                subtract(a, lanes * cell(i, j, w, band), xr, xi, a[v0], a[v0 + 1] if lanes == 2 else 0.0, lanes)
    return True


def solve(a: V, piv: P, x: V, n: int, band: int, lanes: int) -> None:
    w: int = width(n, band)
    for k in range(n):
        p: int = int(piv[k])
        for l in range(lanes):
            tmp: float = x[k * lanes + l]
            x[k * lanes + l] = x[p * lanes + l]
            x[p * lanes + l] = tmp
        xr: float = x[k * lanes]
        xi: float = x[k * lanes + 1] if lanes == 2 else 0.0
        end: int = n if band < 0 else min(n, k + band + 1)
        for i in range(k + 1, end):
            u: int = lanes * cell(i, k, w, band)
            subtract(x, i * lanes, a[u], a[u + 1] if lanes == 2 else 0.0, xr, xi, lanes)
    for k in range(n - 1, -1, -1):
        end0: int = n if band < 0 else min(n, k + 2 * band + 1)
        for j in range(k + 1, end0):
            u0: int = lanes * cell(k, j, w, band)
            p0: int = lanes * j
            subtract(x, k * lanes, a[u0], a[u0 + 1] if lanes == 2 else 0.0, x[p0], x[p0 + 1] if lanes == 2 else 0.0, lanes)
        pk: int = lanes * cell(k, k, w, band)
        quotient(x, k * lanes, a[pk], a[pk + 1] if lanes == 2 else 0.0, lanes)


def norm(n: int, e: V, off: int, y: V, yn: V, rtol: float, atol: float) -> float:
    acc: float = 0.0
    for i in range(n):
        v: float = e[off + i] / (atol + rtol * max(abs(y[i]), abs(yn[i])))
        acc = acc + v * v
    return sqrt(acc) / sqrt(float(n))


def stages(n: int, w: V, wc: V, z: V) -> None:
    for i in range(n):
        a: float = w[i]
        b: float = wc[2 * i]
        c: float = wc[2 * i + 1]
        z[i] = (0.09443876248897524 * a - 0.1412552950209542 * b) + 0.03002919410514742 * c
        z[n + i] = (0.2502131229653333 * a + 0.20412935229379994 * b) - 0.3829421127572619 * c
        z[2 * n + i] = a + b


def mass_diag(work: int, i: int) -> float:
    return 0.0 if work == 3 and i == 5 else 1.0


def radau_correct(work: int, n: int, h: float, y: V, z: V, yn: V, ar: V, ac: V, pr: P, pc: P) -> int:
    w: V = zeros(n)
    wc: V = zeros(2 * n)
    dr: V = zeros(n)
    dc: V = zeros(2 * n)
    tmp: V = zeros(n)
    f1: V = zeros(n)
    f2: V = zeros(n)
    f3: V = zeros(n)
    rtol: float = 1.0e-8
    atol: float = 1.0e-10
    tol: float = max(2.220446049250313e-15 / rtol, min(0.03, sqrt(rtol)))
    prev: float = 0.0
    for k in range(1, 9):
        stages(n, w, wc, z)
        for i in range(n):
            tmp[i] = y[i] + z[i]
        rhs(work, tmp, f1, n)
        for i in range(n):
            tmp[i] = y[i] + z[n + i]
        rhs(work, tmp, f2, n)
        for i in range(n):
            tmp[i] = y[i] + z[2 * n + i]
        rhs(work, tmp, f3, n)
        for i in range(n):
            a: float = f1[i]
            b: float = f2[i]
            c: float = f3[i]
            m: float = mass_diag(work, i)
            mr: float = m * wc[2 * i]
            mi: float = m * wc[2 * i + 1]
            dr[i] = h * ((4.178718591551904 * a + 0.32768282076106237 * b) + 0.5233764454994495 * c) - 3.637834252744496 * (m * w[i])
            dc[2 * i] = h * ((-4.178718591551904 * a - 0.32768282076106237 * b) + 0.47662355450055044 * c) - (2.6810828736277523 * mr - (-3.050430199247411) * mi)
            dc[2 * i + 1] = h * ((0.5028726349457868 * a - 2.571926949855605 * b) + 0.5960392048282249 * c) - (2.6810828736277523 * mi + (-3.050430199247411) * mr)
        solve(ar, pr, dr, n, -1, 1)
        solve(ac, pc, dc, n, -1, 2)
        stages(n, dr, dc, z)
        q: float = max(norm(n, z, 0, y, y, rtol, atol), max(norm(n, z, n, y, y, rtol, atol), norm(n, z, 2 * n, y, y, rtol, atol)))
        rate: float = q / prev if k > 1 else 0.0
        for i in range(n):
            w[i] = w[i] + dr[i]
            wc[2 * i] = wc[2 * i] + dc[2 * i]
            wc[2 * i + 1] = wc[2 * i + 1] + dc[2 * i + 1]
        if q == 0.0 or (k > 1 and rate < 1.0 and rate * q <= tol * (1.0 - rate)):
            stages(n, w, wc, z)
            for i in range(n):
                yn[i] = y[i] + z[2 * n + i]
            return k
        if not isfinite(q) or (k > 2 and rate >= 1.0):
            return 0
        prev = q
    return 0


def radau_predict(h: float, prevh: float, err: float, preve: float, iterations: int, rejected: bool) -> float:
    e: float = max(err, 1.0e-16)
    p: float = 1.0
    if prevh > 0.0 and preve > 0.0:
        p = min(1.0, (h / prevh) * sqrt(sqrt(preve / e)))
    cap: float = 1.0 if rejected else 8.0
    return max(0.2, min(cap, (8.5 / float(8 + iterations)) * (p * (1.0 / sqrt(sqrt(e))))))


def constraint_ok(n: int, y: V, j: V, residual: float) -> bool:
    if residual == 0.0:
        return True
    off: int = (n - 1) * n
    scale: float = 0.0
    for k in range(n):
        scale = max(scale, abs(j[off + k]))
    if scale <= 0.0 or not isfinite(scale):
        return False
    tol: float = 0.0
    for k in range(n):
        weight: float = abs(j[off + k]) / scale
        tol = tol + weight * ((1.0e-4 * 1.0e-10) + (1.0e-4 * 1.0e-8) * abs(y[k]))
    err: float = abs(residual) / scale
    return isfinite(err) and isfinite(tol) and err <= tol


def radau(work: int, n: int, end: float, y: V) -> int:
    t: float = 0.0
    h: float = 0.001
    prevh: float = 0.0
    preve: float = 0.0
    hkey: float = -1.0
    age: int = -1
    accepted: int = 0
    attempts: int = 0
    rejected: bool = False
    j: V = zeros(n * n)
    ar: V = zeros(n * n)
    ac: V = zeros(2 * n * n)
    pr: P = izeros(n)
    pc: P = izeros(n)
    f0: V = zeros(n)
    f1: V = zeros(n)
    yn: V = zeros(n)
    z: V = zeros(3 * n)
    e: V = zeros(n)
    ez: V = zeros(n)
    yp: V = zeros(n)
    rhs(work, y, f0, n)
    while t < end:
        attempts = attempts + 1
        tn: float = min(end, t + h)
        actual: float = tn - t
        if actual <= 0.0 or attempts > 200000:
            die("Radau did not advance")
        if age < 0:
            jac(work, n, -1, y, f0, j)
            hkey = -1.0
            age = 0
        ready: bool = True
        if actual != hkey:
            for i in range(n):
                for k in range(n):
                    mass: float = mass_diag(work, i) if i == k else 0.0
                    slot: int = i * n + k
                    hj: float = actual * j[slot]
                    ar[slot] = 3.637834252744496 * mass - hj
                    ac[2 * slot] = 2.6810828736277523 * mass - hj
                    ac[2 * slot + 1] = -3.050430199247411 * mass
            ready = lu(ar, pr, n, -1, 1) and lu(ac, pc, n, -1, 2)
        it: int = radau_correct(work, n, actual, y, z, yn, ar, ac, pr, pc) if ready else 0
        if it > 0:
            rhs(work, yn, f1, n)
            if work == 3 and not constraint_ok(n, yn, j, f1[5]):
                it = 0
        if it == 0:
            hkey = -1.0
            if age > 0:
                age = -1
            else:
                h = 0.5 * actual
                rejected = True
            continue
        for i in range(n):
            ez[i] = mass_diag(work, i) * ((-10.048809399827414 * z[i] + 1.382142733160748 * z[n + i]) - 0.3333333333333333 * z[2 * n + i])
            e[i] = actual * f0[i] + ez[i]
        solve(ar, pr, e, n, -1, 1)
        error: float = norm(n, e, 0, y, yn, 1.0e-8, 1.0e-10)
        if error > 1.0 and (rejected or accepted == 0):
            for i in range(n):
                yp[i] = y[i] + e[i]
            rhs(work, yp, e, n)
            for i in range(n):
                e[i] = actual * e[i] + ez[i]
            solve(ar, pr, e, n, -1, 1)
            error = norm(n, e, 0, y, yn, 1.0e-8, 1.0e-10)
        if error <= 1.0:
            ratio: float = radau_predict(actual, prevh, error, preve, it, rejected)
            same: bool = ratio >= 1.0 and ratio < 1.2
            h = actual if same else actual * ratio
            hkey = actual if h == actual else -1.0
            age = -1 if it >= 5 else age + 1
            t = tn
            prevh = actual
            preve = error
            accepted = accepted + 1
            rejected = False
            copy(n, y, yn)
            copy(n, f0, f1)
        else:
            h = actual * min(0.8, radau_predict(actual, prevh, error, preve, it, True))
            hkey = -1.0
            rejected = True
    return accepted


def harmonic(k: int) -> float:
    if k == 1:
        return 1.0
    if k == 2:
        return 1.5
    if k == 3:
        return 1.8333333333333333
    if k == 4:
        return 2.0833333333333333
    return 2.2833333333333333


def entry(ratio: float, row: int, column: int) -> float:
    prod: float = 1.0
    for j in range(1, row + 1):
        prod = prod * ((float(j - 1) - ratio * float(column)) / float(j))
    return prod


def rescale(n: int, ratio: float, k: int, ds: V, d: V) -> None:
    copy(8 * n, ds, d)
    if ratio == 1.0:
        return
    for i in range(1, k + 1):
        for x in range(n):
            ds[i * n + x] = 0.0
        for j in range(1, k + 1):
            q: float = 0.0
            for p in range(1, k + 1):
                q = q + entry(ratio, j, p) * entry(1.0, p, i)
            for x in range(n):
                ds[i * n + x] = ds[i * n + x] + q * d[j * n + x]


def suggestion(e: float, k: int) -> float:
    return pow(max(e, 1.0e-16), -1.0 / float(k + 1)) if isfinite(e) else 0.0


def bdf_correct(n: int, c: float, yn: V, delta: V, psi: V, factors: V, piv: P) -> int:
    f: V = zeros(n)
    dy: V = zeros(n)
    rtol: float = 2.0e-10
    atol: float = 2.0e-12
    tol: float = max(2.220446049250313e-15 / rtol, min(0.03, sqrt(rtol)))
    prev: float = 0.0
    for k in range(1, 9):
        rhs(2, yn, f, n)
        for i in range(n):
            dy[i] = (c * f[i] - psi[i]) - delta[i]
        solve(factors, piv, dy, n, 2, 1)
        q: float = norm(n, dy, 0, yn, yn, rtol, atol)
        rate: float = q / prev if k > 1 else 0.0
        for i in range(n):
            yn[i] = yn[i] + dy[i]
            delta[i] = delta[i] + dy[i]
        if q == 0.0 or (k > 1 and rate < 1.0 and rate * q <= tol * (1.0 - rate)):
            return k
        if not isfinite(q) or (k > 2 and rate >= 1.0):
            return 0
        prev = q
    return 0


def bdf(n: int, end: float, y: V) -> int:
    d: V = zeros(8 * n)
    ds: V = zeros(8 * n)
    nband: int = n * width(n, 2)
    j: V = zeros(nband)
    a: V = zeros(nband)
    piv: P = izeros(n)
    f: V = zeros(n)
    yn: V = zeros(n)
    psi: V = zeros(n)
    delta: V = zeros(n)
    order: int = 1
    stable: int = 0
    accepted: int = 0
    attempts: int = 0
    age: int = -1
    rejected: bool = False
    t: float = 0.0
    h: float = 1.0e-6
    spacing: float = h
    ckey: float = -1.0
    rhs(2, y, f, n)
    for i in range(n):
        d[i] = y[i]
        d[n + i] = h * f[i]
    while t < end:
        attempts = attempts + 1
        tn: float = min(end, t + h)
        actual: float = tn - t
        if actual <= 0.0 or attempts > 200000:
            die("BDF did not advance")
        if age < 0:
            rhs(2, y, f, n)
            jac(2, n, 2, y, f, j)
            ckey = -1.0
            age = 0
        c: float = actual / harmonic(order)
        ready: bool = True
        if c != ckey:
            for i in range(nband):
                a[i] = (-c) * j[i]
            for i in range(n):
                a[i * 7 + 2] = 1.0 + a[i * 7 + 2]
            ready = lu(a, piv, n, 2, 1)
        r: float = actual / spacing
        rescale(n, r, order, ds, d)
        nstable: int = 1 if abs(r - 1.0) > 1.0e-3 else stable + 1
        for i in range(n):
            yn[i] = y[i]
            psi[i] = 0.0
            delta[i] = 0.0
        for z in range(1, order + 1):
            weight: float = harmonic(z) / harmonic(order)
            for i in range(n):
                yn[i] = yn[i] + ds[z * n + i]
                psi[i] = psi[i] + weight * ds[z * n + i]
        it: int = bdf_correct(n, c, yn, delta, psi, a, piv) if ready else 0
        if it == 0:
            ckey = -1.0
            if age > 0:
                age = -1
            else:
                h = 0.5 * actual
                stable = 0
                rejected = True
            continue
        err: float = norm(n, delta, 0, y, yn, 2.0e-10, 2.0e-12) / float(order + 1)
        if not isfinite(err) or err > 1.0:
            h = actual * max(0.2, min(0.8, 0.8 * suggestion(err, order)))
            ckey = -1.0
            stable = 0
            rejected = True
            continue
        accepted = accepted + 1
        copy(n, y, yn)
        t = tn
        if t == end:
            return accepted
        for i in range(n):
            ds[(order + 2) * n + i] = delta[i] - ds[(order + 1) * n + i]
            ds[(order + 1) * n + i] = delta[i]
            ds[i] = y[i]
        for q in range(order, 0, -1):
            for i in range(n):
                ds[q * n + i] = ds[q * n + i] + ds[(q + 1) * n + i]
        copy(8 * n, d, ds)
        next_order: int = order
        factor: float = 1.0
        if nstable >= order + 1:
            mid: float = suggestion(err, order)
            lo: float = 0.0 if order == 1 else suggestion(norm(n, d, order * n, y, y, 2.0e-10, 2.0e-12) / float(order), order - 1)
            hi: float = 0.0 if order == 5 else suggestion(norm(n, d, (order + 2) * n, y, y, 2.0e-10, 2.0e-12) / float(order + 2), order + 1)
            best: float = mid
            if lo > mid and lo >= hi:
                next_order = order - 1
                best = lo
            elif hi > mid:
                next_order = order + 1
                best = hi
            factor = max(0.5, min(1.0 if rejected else 4.0, 0.88 * best))
        held: bool = order == next_order and factor >= 0.95 and factor < 1.15
        h = actual if held else actual * factor
        spacing = actual
        stable = nstable if order == next_order and h == actual else 0
        order = next_order
        ckey = c
        age = -1 if it >= 5 else age + 1
        rejected = False
    return accepted


def integrate(work: int, old: V, y: V, n: int) -> int:
    if work == 0:
        return radau(0, n, 3000.0, y)
    if work == 1:
        return radau(1, n, 1.0e7, y)
    if work == 2:
        return bdf(n, 20.0, y)
    steps: int = 0
    for _ in range(50):
        copy(n, y, old)
        steps = steps + radau(3, n, 180.0, y)
    return steps


def run(work: int) -> None:
    n = (2, 3, 256, 6)[work]
    old = zeros(n)
    y = zeros(n)
    init(work, old, n)
    copy(n, y, old)
    start = perf_counter_ns()
    steps = integrate(work, old, y, n)
    elapsed = perf_counter_ns() - start
    h = 2166136261
    for x in y:
        if not isfinite(x):
            die("nonfinite answer")
        q = int(x * 1.0e5 + (-0.5 if x < 0.0 else 0.5))
        for s in range(0, 32, 8):
            h = ((h ^ ((q >> s) & 255)) * 16777619) & 4294967295
    print(f"CHECK {h} {steps} {elapsed}")


if __name__ == "__main__":
    run(("vdp", "robertson", "brusselator", "akzo50").index(sys.argv[1]))
