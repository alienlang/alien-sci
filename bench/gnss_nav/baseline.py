"""Matched benchmark kernels and Python/NumPy arm.

The native baseline emitter uses the typed numerical definitions below, not the
Alien implementation. All arms use binary64 and native-width loop counters.
Run the complete comparison from the repository root via run.aln.
"""
from math import atan2, cbrt, cos, sin, sqrt
from time import perf_counter
from typing import TypeAlias

F64: TypeAlias = list[float]
Trace: TypeAlias = list[float]


def trace(n: int) -> Trace:
    return [0.0] * (17 * n)


def zeros(n: int) -> F64:
    return [0.0] * n


def mix(h: int, x: float) -> int:
    return (h * 1664525 + int(x + 0.3141592653589793)) & 0xffffffff


def ephem(j: int, tm: float) -> F64:
    a: float = 5153.7954775 * 5153.7954775
    ec: float = 0.0123456789
    tk: float = tm - 301920.0
    tc: float = tm - 301904.0
    n: float = sqrt(3.986005e14 / (a * (a * a))) + 4.5e-9
    mean: float = -1.2 + 0.077 * float(j) + n * tk
    turns: float = float(int(mean / 6.283185307179586 + (-0.5 if mean < 0.0 else 0.5)))
    ma: float = (mean - turns * 6.2831853069365025) - turns * 2.430840202602477e-10
    sign: float = -1.0 if ma < 0.0 else 1.0
    ma = abs(ma)
    lo: float = ma
    hi: float = 3.141592653589793
    ea: float = ma / (1.0 - ec) if ma <= 0.1 * (1.0 - ec) else ma
    for it in range(96):
        s: float = sin(ea)
        sh: float = sin(0.5 * ea)
        z: float = ea * ea
        p0: float = -0.00000002505210838544172 + z * 1.6059043836821613e-10
        q0: float = -0.008333333333333333 + z * (0.0001984126984126984 + z * (-0.0000027557319223985893 - z * p0))
        stable: float = ((ea * z) * (0.16666666666666666 + z * q0)) if ea <= 0.25 else ea - s
        f: float = ((1.0 - ec) * ea + ec * stable) - ma
        nex: float = ea - f / ((1.0 - ec) + 2.0 * ec * (sh * sh))
        if f == 0.0 or nex == ea:
            break
        if f < 0.0:
            lo = ea
        else:
            hi = ea
        if nex <= lo or nex >= hi:
            nex = 0.5 * (lo + hi)
        if ea == nex:
            break
        ea = nex
    ea = sign * ea
    se: float = sin(ea)
    ce: float = cos(ea)
    d: float = 1.0 - ec * ce
    ed: float = n / d
    h: float = sqrt((1.0 - ec) * (1.0 + ec))
    cv: float = (ce - ec) / d
    sv: float = h * se / d
    cp: float = cv * cos(0.91) - sv * sin(0.91)
    sp: float = sv * cos(0.91) + cv * sin(0.91)
    c2: float = cp * cp - sp * sp
    s2: float = 2.0 * (cp * sp)
    vd: float = h * ed / d
    du: float = 1.4e-6 * c2 - 5.5e-6 * s2
    cu: float = cp * cos(du) - sp * sin(du)
    su: float = sp * cos(du) + cp * sin(du)
    ud: float = vd + (2.0 * vd) * (-5.5e-6 * c2 - 1.4e-6 * s2)
    rad: float = a * d + (114.875 * c2 - 70.5 * s2)
    rd: float = a * (ec * (se * ed)) + (2.0 * vd) * (-70.5 * c2 - 114.875 * s2)
    inc: float = (0.97 + 3.0e-10 * tk) + (3.0e-7 * c2 - 1.6e-7 * s2)
    idot: float = 3.0e-10 + (2.0 * vd) * (-1.6e-7 * c2 - 3.0e-7 * s2)
    w: float = -8.3e-9 - 7.2921151467e-5
    node: float = (0.2 + 0.061 * float(j)) + (w * tk - 7.2921151467e-5 * 301920.0)
    ca: float = cos(node)
    sa: float = sin(node)
    ci: float = cos(inc)
    si: float = sin(inc)
    p: float = rad * cu
    q: float = rad * su
    pd: float = rd * cu - q * ud
    qd: float = rd * su + p * ud
    qi: float = q * ci
    z: float = q * si
    qid: float = qd * ci - z * idot
    x: float = p * ca - qi * sa
    y: float = p * sa + qi * ca
    rf: float = -4.442807633e-10 * (ec * 5153.7954775)
    bias: float = 1.23e-4 + (tc * (3.1e-12 - tc * 6.0e-20) + rf * se)
    drift: float = 3.1e-12 + ((2.0 * tc) * -6.0e-20 + rf * (ce * ed))
    return [x, y, z, (pd * ca - qid * sa) - w * y, (pd * sa + qid * ca) + w * x, qd * si + qi * idot, bias, drift, -1.8e-9, ea]


def orbit_batch(count: int) -> int:
    h: int = 1
    scales: F64 = [0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 1.0e9, 1.0e13, 1.0e10, 1.0e4]
    for i in range(count):
        tm: float = 301920.0 + 15.0 * float(i)
        for j in range(32):
            s: F64 = ephem(j, tm)
            for k in range(10):
                h = mix(h, s[k] * scales[k])
    return h


def norm3(x: float, y: float, z: float) -> float:
    return sqrt((x * x + y * y) + z * z)


def range_row(x: float, y: float, z: float, state: F64, out: F64) -> F64:
    dx: float = x - state[0]
    dy: float = y - state[1]
    dz: float = z - state[2]
    d: float = norm3(dx, dy, dz)
    px: float = x
    py: float = y
    for it in range(6):
        ang: float = 7.2921151467e-5 * (d / 299792458.0)
        cs: float = cos(ang)
        sn: float = sin(ang)
        px = cs * x + sn * y
        py = cs * y - sn * x
        dx = px - state[0]
        dy = py - state[1]
        new_d: float = norm3(dx, dy, dz)
        if d == new_d or it == 5:
            d = new_d
            break
        d = new_d
    out[0] = dx
    out[1] = dy
    out[2] = dz
    out[3] = d
    out[4] = 7.2921151467e-5 * (dx * py - dy * px)
    return out


def givens_norm(a: float, b: float) -> float:
    d2: float = a * a + b * b
    if d2 < 1.0e-300:
        ab: float = abs(b)
        scale: float = a if a > ab else ab
        small: float = ab if a > ab else a
        t: float = small / scale
        return scale * sqrt(1.0 + t * t)
    return sqrt(d2)


def qr(q: F64, row: F64) -> F64:
    for i in range(4):
        b: float = row[i]
        if b != 0.0:
            a: float = q[i * 6]
            d: float = givens_norm(a, b)
            c: float = a / d
            s: float = b / d
            q[i * 6] = d
            for j in range(i + 1, 5):
                p: float = q[5 * i + j]
                u: float = row[j]
                q[5 * i + j] = c * p + s * u
                row[j] = c * u - s * p
    return q


def linearize(obs: F64, state: F64, omit: int, q: F64, row: F64) -> F64:
    for j in range(21):
        q[j] = 0.0
    for i in range(12):
        if i != omit:
            k: int = i * 5
            row = range_row(obs[k], obs[k + 1], obs[k + 2], state, row)
            w: float = 1.0 / sqrt(obs[k + 4])
            f: float = -w / (row[3] - row[4] / 299792458.0)
            v: float = w * (obs[k + 3] - (row[3] + state[3]))
            row[0] *= f
            row[1] *= f
            row[2] *= f
            row[3] = w
            row[4] = v
            q = qr(q, row)
            q[20] += v * v
    return q


def back(q: F64, col: int) -> F64:
    x: F64 = zeros(4)
    for k in range(4):
        i: int = 3 - k
        v: float = q[i * 5 + 4] if col == 4 else (1.0 if i == col else 0.0)
        for j in range(i + 1, 4):
            v -= q[i * 5 + j] * x[j]
        x[i] = v / q[i * 6]
    return x


def fit(obs: F64, omit: int) -> F64:
    state: F64 = zeros(5)
    q: F64 = zeros(21)
    row: F64 = zeros(5)
    for it in range(24):
        q = linearize(obs, state, omit, q, row)
        d: F64 = back(q, 4)
        for j in range(4):
            state[j] += d[j]
        if norm3(d[0], d[1], d[2]) < 1.0e-7 and abs(d[3]) <= 1.0e-7:
            q = linearize(obs, state, omit, q, row)
            state[4] = q[20]
            return state
    return zeros(5)


def dop(obs: F64, state: F64, omit: int) -> F64:
    r: float = sqrt(state[0] * state[0] + state[1] * state[1])
    cl: float = state[0] / r
    sl: float = state[1] / r
    # Vermeille's normal branch for the benchmark's terrestrial receiver sites.
    e2: float = 0.0066943799901413165
    a: float = 6378137.0
    ra: float = r / a
    za: float = state[2] / a
    p0: float = ra * ra
    q0: float = (1.0 - e2) * (za * za)
    e4: float = e2 * e2
    rr: float = ((p0 + q0) - e4) / 6.0
    ss: float = e4 * (0.25 * (p0 * q0))
    r2: float = rr * rr
    r3: float = rr * r2
    root: float = cbrt((ss + r3) + sqrt(ss * (ss + 2.0 * r3)))
    u0: float = rr + (root + r2 / root)
    v0: float = sqrt(u0 * u0 + e4 * q0)
    uv: float = u0 + v0
    w: float = e2 * (uv - q0) / (2.0 * v0)
    k0: float = uv / (sqrt(uv + w * w) + w)
    lat: float = atan2(state[2] / k0, r / (k0 + e2))
    s: float = sin(lat)
    c: float = cos(lat)
    q: F64 = zeros(20)
    row: F64 = zeros(5)
    for i in range(12):
        if i != omit:
            k: int = i * 5
            row = range_row(obs[k], obs[k + 1], obs[k + 2], state, row)
            rad: float = cl * row[0] + sl * row[1]
            e: float = cl * row[1] - sl * row[0]
            n: float = c * row[2] - s * rad
            u: float = s * row[2] + c * rad
            d: float = row[3]
            row[0] = e / d
            row[1] = n / d
            row[2] = u / d
            row[3] = 1.0
            row[4] = 0.0
            q = qr(q, row)
    acc: F64 = zeros(4)
    for i in range(4):
        x: F64 = back(q, i)
        for j in range(4):
            acc[j] += x[j] * x[j]
    hd: float = acc[0] + acc[1]
    pd: float = hd + acc[2]
    return [sqrt(pd + acc[3]), sqrt(pd), sqrt(hd), sqrt(acc[2]), sqrt(acc[3])]


def spp_batch(count: int) -> int:
    h: int = 1
    row: F64 = zeros(5)
    for i in range(count):
        f: float = float(i)
        state: F64 = [6378137.0 + 3.0 * f, 2000.0 + 0.4 * f, 1000.0 - 0.7 * f, 512.0]
        obs: F64 = zeros(60)
        fault: int = 7 if i % 20 == 0 else -1
        for j in range(12):
            a: float = 2.399963229728653 * float(j)
            cz: float = 0.16 * float(j) - 0.87
            rxy: float = 26560000.0 * sqrt(1.0 - cz * cz)
            k: int = j * 5
            obs[k] = rxy * cos(a)
            obs[k + 1] = rxy * sin(a)
            obs[k + 2] = 26560000.0 * cz
            row = range_row(obs[k], obs[k + 1], obs[k + 2], state, row)
            obs[k + 3] = (row[3] + 512.0) + (50.0 if j == fault else 0.0)
            obs[k + 4] = 1.0 + 0.1 * float(j)
        s: F64 = fit(obs, -1)
        omit: int = -1
        raw: float = s[4]
        if raw > 20.090235029663233:
            for j in range(12):
                cand: F64 = fit(obs, j)
                if cand[4] <= 18.475306906582357:
                    if omit != -1:
                        return 0
                    omit = j
                    s = cand
        if omit != fault:
            return 0
        ds: F64 = dop(obs, s, omit)
        for j in range(4):
            h = mix(h, s[j] * 0.001)
        for j in range(5):
            h = mix(h, ds[j] * 1000.0)
        h = mix(h, float(omit + 1))
        h = mix(h, s[4] * 0.1)
    return h


def quat(w: float, x: float, y: float, z: float) -> F64:
    d: float = sqrt((w * w + x * x) + (y * y + z * z))
    return [w / d, x / d, y / d, z / d]


def expq(x: float, y: float, z: float) -> F64:
    t: float = (x * x + y * y) + z * z
    half: float = 0.5 * sqrt(t)
    s: float = 0.5 - t / 48.0 if t < 1.0e-12 else sin(half) / (2.0 * half)
    return [cos(half), s * x, s * y, s * z]


def mulq(a: F64, b: F64) -> F64:
    w: float = a[0]
    x: float = a[1]
    y: float = a[2]
    z: float = a[3]
    v: float = b[0]
    p: float = b[1]
    q: float = b[2]
    s: float = b[3]
    return quat(((w * v - x * p) - y * q) - z * s,
                (w * p + x * v) + (y * s - z * q),
                (w * q + y * v) + (z * p - x * s),
                (w * s + z * v) + (x * q - y * p))


def attitude(q: F64, dt: float) -> F64:
    return mulq(expq(-7.292115e-5 * dt, 0.0, 0.0), mulq(q, expq(7.292115e-5 * dt, 0.0, 0.0003 * dt)))


def gravity(down: float) -> float:
    a: float = -down / 6378137.0
    return 9.7803253359 * ((1.0 - (2.0 * 1.0068025971715883) * a) + 3.0 * (a * a))


def skew(i: int, j: int, x: float, y: float, z: float) -> float:
    if i == j:
        return 0.0
    if i == 0:
        return -z if j == 1 else y
    if i == 1:
        return z if j == 0 else -x
    return -y if j == 0 else x


def mm(a: F64, b: F64, rows: int, inner: int, cols: int) -> F64:
    out: F64 = zeros(rows * cols)
    for i in range(rows):
        for j in range(cols):
            s: float = 0.0
            for k in range(inner):
                s += a[i * inner + k] * b[k * cols + j]
            out[i * cols + j] = s
    return out


def mt(a: F64, b: F64, rows: int, inner: int) -> F64:
    out: F64 = zeros(rows * rows)
    for i in range(rows):
        for j in range(rows):
            s: float = 0.0
            for k in range(inner):
                s += a[i * inner + k] * b[j * inner + k]
            out[i * rows + j] = s
    return out


def cong(a: F64, p: F64, rows: int, inner: int) -> F64:
    return mt(mm(a, p, rows, inner, inner), a, rows, inner)


def chol(a: F64, n: int) -> F64:
    out: F64 = zeros(n * n)
    for i in range(n):
        for j in range(i + 1):
            v: float = a[i * n + j]
            for k in range(j):
                v -= out[i * n + k] * out[j * n + k]
            out[i * n + j] = sqrt(v) if i == j else v / out[j * n + j]
    return out


def right_solve(b: F64, l: F64, rows: int) -> F64:
    out: F64 = zeros(rows * 6)
    for i in range(rows):
        for j in range(6):
            v: float = b[i * 6 + j]
            for k in range(j):
                v -= l[j * 6 + k] * out[i * 6 + k]
            out[i * 6 + j] = v / l[j * 6 + j]
        for t in range(6):
            j2: int = 5 - t
            w: float = out[i * 6 + j2]
            for k in range(j2 + 1, 6):
                w -= l[k * 6 + j2] * out[i * 6 + k]
            out[i * 6 + j2] = w / l[j2 * 6 + j2]
    return out


def sym(p: F64) -> F64:
    for i in range(9):
        for j in range(i):
            v: float = 0.5 * p[i * 9 + j] + 0.5 * p[j * 9 + i]
            p[i * 9 + j] = v
            p[j * 9 + i] = v
    return p


def propagate(p: F64, dt: float, x: float, y: float, z: float, dg: float) -> F64:
    f: F64 = zeros(81)
    w: float = 7.292115e-5
    f[47] = dg
    for i in range(3):
        f[i * 9 + i + 3] = 1.0
        for j in range(3):
            f[(i + 3) * 9 + j + 3] = -2.0 * skew(i, j, w, 0.0, 0.0)
            f[(i + 3) * 9 + j + 6] = -skew(i, j, x, y, z)
            f[(i + 6) * 9 + j + 6] = -skew(i, j, w, 0.0, 0.0)
    a: F64 = zeros(81)
    for i in range(9):
        for j in range(9):
            d: float = f[i * 9 + j]
            if i < 3:
                d += (0.5 * dt) * f[(i + 3) * 9 + j]
            a[i * 9 + j] = (1.0 if i == j else 0.0) + dt * d
    next_p: F64 = sym(cong(a, p, 9, 9))
    for i in range(9):
        psd: float = 1.0e-4 if i < 6 else 1.0e-6
        d0: float = dt * psd
        next_p[i * 10] += d0 * ((dt * dt) / 3.0) if i < 3 else d0
        if i < 3:
            d1: float = (0.5 * (dt * dt)) * 1.0e-4
            next_p[10 * i + 3] += d1
            next_p[10 * i + 27] += d1
    return next_p


def reset_cov(p: F64, eta: F64) -> F64:
    x: float = eta[6]
    y: float = eta[7]
    z: float = eta[8]
    t2: float = (x * x + y * y) + z * z
    t: float = sqrt(t2)
    a: float = 0.5 - t2 / 24.0 if t2 < 1.0e-8 else (1.0 - cos(t)) / t2
    b: float = 0.16666666666666666 - t2 / 120.0 if t2 < 1.0e-8 else (t - sin(t)) / (t * t2)
    g: F64 = zeros(81)
    for i in range(9):
        g[i * 10] = 1.0
    for i in range(3):
        for j in range(3):
            d: float = 1.0 if i == j else 0.0
            g[(i + 6) * 9 + j + 6] = d + (a * skew(i, j, x, y, z) + b * (eta[i + 6] * eta[j + 6] - t2 * d))
    return sym(cong(g, p, 9, 9))


def ins_batch(count: int) -> int:
    h: int = 1
    dt: float = 0.05
    w: float = 7.292115e-5
    pos: F64 = zeros(3)
    vel: F64 = zeros(3)
    q: F64 = [1.0, 0.0, 0.0, 0.0]
    p: F64 = zeros(81)
    trajectory: Trace = trace(count)
    for i in range(9):
        p[i * 10] = 0.1
    for i in range(count):
        mid: F64 = attitude(q, 0.5 * dt)
        q = attitude(q, dt)
        x: float = mid[1]
        y: float = mid[2]
        z: float = mid[3]
        s: float = mid[0]
        fx: float = (1.0 - (2.0 * (y*y) + 2.0 * (z*z))) * 0.02 + (2.0 * (x*z) + 2.0 * (s*y)) * -9.7803253359
        fy: float = (2.0 * (x*y) + 2.0 * (s*z)) * 0.02 + (2.0 * (y*z) - 2.0 * (s*x)) * -9.7803253359
        fz: float = (2.0 * (x*z) - 2.0 * (s*y)) * 0.02 + (1.0 - (2.0 * (x*x) + 2.0 * (y*y))) * -9.7803253359
        down: float = pos[2] + (0.5 * dt) * vel[2]
        g: float = gravity(down)
        dg: float = 0.5 * (gravity(down + 1.0) - gravity(down - 1.0))
        av: F64 = [fx, fy + (2.0 * (w * vel[2])), (fz + g) + (-2.0 * (w * vel[1]))]
        dv: F64 = [fx * dt,
                   (fy + (2.0 * (w * (vel[2] + (0.5 * dt) * av[2])))) * dt,
                   ((fz + g) + (-2.0 * (w * (vel[1] + (0.5 * dt) * av[1])))) * dt]
        for j in range(3):
            pos[j] += dt * (vel[j] + 0.5 * dv[j])
            vel[j] += dv[j]
        p = propagate(p, dt, fx, fy, fz, dg)
        nis: float = -1.0
        if i % 10 == 9:
            rz: F64 = zeros(36)
            ss: F64 = zeros(36)
            ph: F64 = zeros(54)
            rr: F64 = [-pos[0], -pos[1], -pos[2], -vel[0], -vel[1], -vel[2]]
            for j in range(6):
                rz[j * 7] = 0.01 if j < 3 else 0.003
            for j in range(9):
                for k in range(6):
                    ph[j * 6 + k] = p[j * 9 + k]
                    if j < 6:
                        ss[j * 6 + k] = ph[j * 6 + k] + rz[j * 6 + k]
            ll: F64 = chol(ss, 6)
            ww: F64 = right_solve(rr, ll, 1)
            nis = 0.0
            for j in range(6):
                nis += rr[j] * ww[j]
            gain: F64 = right_solve(ph, ll, 9)
            eta: F64 = mm(gain, rr, 9, 6, 1)
            for j in range(3):
                pos[j] += eta[j]
                vel[j] += eta[j + 3]
            q = mulq(expq(eta[6], eta[7], eta[8]), q)
            a: F64 = zeros(81)
            for j in range(9):
                for k in range(9):
                    a[j * 9 + k] = (1.0 if j == k else 0.0) - (gain[j * 6 + k] if k < 6 else 0.0)
            pj: F64 = cong(a, p, 9, 9)
            noise: F64 = cong(gain, rz, 9, 6)
            for j in range(81):
                pj[j] += noise[j]
            p = reset_cov(pj, eta)
        cert: F64 = chol(p, 9)
        if cert[80] <= 0.0:
            return 0
        base: int = i * 17
        for j in range(3):
            trajectory[base + j] = pos[j]
            trajectory[base + j + 3] = vel[j]
        for j in range(4):
            trajectory[base + j + 6] = q[j]
        trajectory[base + 16] = nis
    for i in range(count):
        base: int = i * 17
        for j in range(6):
            h = mix(h, trajectory[base + j] * 100.0)
        for j in range(6, 10):
            h = mix(h, trajectory[base + j] * 1000.0)
        h = mix(h, trajectory[base + 16] * 10.0)
    for j in range(9):
        h = mix(h, p[j * 10] * 1000.0)
    return h


def main():
    import numpy as np

    def np_mm(a, b, rows, inner, cols):
        return (np.asarray(a).reshape(rows, inner) @ np.asarray(b).reshape(inner, cols)).ravel().tolist()

    def np_mt(a, b, rows, inner):
        return (np.asarray(a).reshape(rows, inner) @ np.asarray(b).reshape(rows, inner).T).ravel().tolist()

    globals().update(mm=np_mm, mt=np_mt)
    for fn, n in ((orbit_batch, 1000), (spp_batch, 2000), (ins_batch, 10000)):
        start = perf_counter()
        checksum = fn(n)
        print(f'{(perf_counter() - start) * 1000:.9f} {checksum}')


if __name__ == '__main__':
    main()
