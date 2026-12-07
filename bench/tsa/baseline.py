"""Reference kernels for the five non-Alien benchmark arms.

The numeric functions between KERNELS markers are executable Python/NumPy and
are lowered verbatim to C, Rust, Go and JavaScript by emit.py. No target calls
another language or BLAS. Every arm reads the same little-endian f64 fixture.
"""
import sys
import time
from math import exp, floor, log, log1p, sqrt, tanh

import numpy as np

A = np.ndarray


def buf(n):
    return np.zeros(n, dtype=np.float64)


# BEGIN KERNELS

def padded(phi: float, psi: float, i: int, j: int) -> float:
    if j == 0:
        return phi if i == 0 else psi
    return 1.0 if i == 0 else 0.0


def arma(y: A, u: A) -> float:
    k2: float = tanh(0.5 * u[1])
    phi: float = tanh(0.5 * u[0]) * (1.0 - k2)
    theta: float = -tanh(0.5 * u[2])
    # Solve the stationary Kronecker Lyapunov equation by scaled partial pivoting.
    a: A = buf(20)
    scale: A = buf(4)
    for i in range(4):
        for j in range(4):
            x: float = (1.0 if i == j else 0.0) - padded(phi, k2, i // 2, j // 2) * padded(phi, k2, i % 2, j % 2)
            a[i * 5 + j] = x
            scale[i] = max(scale[i], abs(x))
        a[i * 5 + 4] = (1.0 if i // 2 == 0 else theta) * (1.0 if i % 2 == 0 else theta)
    for j in range(4):
        pivot: int = j
        for i in range(j + 1, 4):
            if abs(a[i * 5 + j]) / scale[i] > abs(a[pivot * 5 + j]) / scale[pivot]:
                pivot = i
        if pivot != j:
            for i in range(5):
                z: float = a[pivot * 5 + i]
                a[pivot * 5 + i] = a[j * 5 + i]
                a[j * 5 + i] = z
            z: float = scale[pivot]
            scale[pivot] = scale[j]
            scale[j] = z
        for i in range(j + 1, 4):
            ratio: float = a[i * 5 + j] / a[j * 5 + j]
            for l in range(j + 1, 5):
                a[i * 5 + l] -= ratio * a[j * 5 + l]
    p: A = buf(4)
    for j0 in range(4):
        i: int = 3 - j0
        d: float = 0.0
        for j in range(i + 1, 4):
            d += a[i * 5 + j] * p[j]
        p[i] = (a[i * 5 + 4] - d) / a[i * 5 + i]
    p00: float = p[0]
    p10: float = p[2]
    p01: float = p[1]
    p11: float = p[3]
    x0: float = 0.0
    x1: float = 0.0
    ss: float = 0.0
    sc: float = 0.0
    ld: float = 0.0
    lc: float = 0.0
    for i in range(len(y)):
        obs: float = y[i]
        e: float = obs - x0
        s: float = e * (e / p00) - sc
        su: float = ss + s
        sc = (su - ss) - s
        ss = su
        d: float = log(p00) - lc
        du: float = ld + d
        lc = (du - ld) - d
        ld = du
        x0 = phi * obs + (x1 + p10 * (e / p00))
        x1 = k2 * obs
        p00 = p11 - (p10 / p00) * p01 + 1.0
        p01 = theta
        p10 = theta
        p11 = theta * theta
    n: float = float(len(y))
    variance: float = ss / n
    return 0.5 * (n * (1.8378770664093453 + log(variance)) + (ld + ss / variance)) / n


def backcast(y: A) -> float:
    weights: float = 0.0
    total: float = 0.0
    w: float = 1.0
    for i in range(75):
        e: float = y[i]
        total += w * (e * e)
        weights += w
        w *= 0.94
    return total / weights


def params(u: A) -> A:
    z: A = buf(5)
    shift: float = max(0.0, max(u[1], max(u[2], u[3])))
    a: float = exp(u[1] - shift)
    g: float = exp(u[2] - shift)
    b: float = exp(u[3] - shift)
    scale: float = 1.0 / ((exp(-shift) + a) + (g + b))
    z[0] = exp(u[0])
    z[1] = 2.0 * (a * scale)
    z[2] = 2.0 * (g * scale - a * scale)
    z[3] = b * scale
    z[4] = 2.0 + 500.0 * (1.0 / (1.0 + exp(-u[4])) if u[4] >= 0.0 else exp(u[4]) / (1.0 + exp(u[4])))
    return z


def lgamma(x: float) -> float:
    z: float = x - 1.0
    a: float = 0.99999999999980993 + 676.5203681218851 / x
    a += -1259.1392167224028 / (z + 2.0)
    a += 771.3234287776531 / (z + 3.0)
    a += -176.6150291621406 / (z + 4.0)
    a += 12.507343278686905 / (z + 5.0)
    a += -0.13857109526572012 / (z + 6.0)
    a += 0.000009984369578019572 / (z + 7.0)
    a += 0.00000015056327351493116 / (z + 8.0)
    t: float = z + 7.5
    return ((x - 0.5) * log(t) - t) + (0.91893853320467274178 + log(a))


def garch(y: A, u: A, back: float) -> float:
    z: A = params(u)
    om: float = z[0]
    a: float = z[1]
    g: float = z[2]
    b: float = z[3]
    nu: float = z[4]
    df: float = nu - 2.0
    norm: float = (lgamma(0.5 * (nu + 1.0)) - lgamma(0.5 * nu)) - 0.5 * (1.1447298858494002 + log(df))
    h: float = ((om + a * back) + g * (0.5 * back)) + b * back
    ss: float = 0.0
    sc: float = 0.0
    for i in range(len(y)):
        e: float = y[i]
        v: float = e / sqrt(h)
        x: float = (norm - 0.5 * (log(h) + (nu + 1.0) * log1p(v * v / df))) - sc
        s: float = ss + x
        sc = (s - ss) - x
        ss = s
        vv: float = e * e
        h = ((om + a * vv) + g * (vv if e < 0.0 else 0.0)) + b * h
    return -ss / float(len(y))


def objective(mode: int, y: A, u: A, bc: float) -> float:
    return arma(y, u) if mode == 0 else garch(y, u, bc)


def vertex(x: A, base: int, d: int) -> A:
    z: A = buf(d)
    for j in range(d):
        z[j] = x[base + j]
    return z


def reflected(center: A, v: A, fac: float, d: int) -> A:
    out: A = buf(d)
    for j in range(d):
        out[j] = center[j] + fac * (center[j] - v[j])
    return out


def mle(mode: int, y: A, start: A, bc: float) -> A:
    # Dimension-adaptive Nelder-Mead (Gao and Han), with the same termination as Alien's opt-in solver.
    d: int = len(start)
    v: A = buf((d + 1) * d)
    f: A = buf(d + 1)
    for i in range(d + 1):
        for j in range(d):
            v[i * d + j] = start[j] + (0.2 * max(1.0, abs(start[j])) if i == j + 1 else 0.0)
        f[i] = objective(mode, y, vertex(v, i * d, d), bc)
    cen: A = buf(d)
    for iteration in range(1500):
        best: int = 0
        worst: int = 0
        for i in range(1, d + 1):
            if f[i] < f[best]:
                best = i
            if f[i] >= f[worst]:
                worst = i
        second: int = 1 if worst == 0 else 0
        far: float = 0.0
        for j in range(d):
            ss: float = 0.0
            for i in range(d + 1):
                if i != worst:
                    if f[i] > f[second]:
                        second = i
                    ss += v[i * d + j]
                origin: float = v[best * d + j]
                far = max(far, abs(v[i * d + j] - origin) / max(1.0, abs(origin)))
            cen[j] = ss / float(d)
        if far <= 0.0000002 and f[worst] - f[best] <= 0.0000002 * max(1.0, abs(f[best])):
            return vertex(v, best * d, d)
        hi: A = vertex(v, worst * d, d)
        r: A = reflected(cen, hi, 1.0, d)
        fr: float = objective(mode, y, r, bc)
        shrink: int = 0
        if fr < f[best]:
            e: A = reflected(cen, r, -(1.0 + 2.0 / float(d)), d)
            fe: float = objective(mode, y, e, bc)
            if fe < fr:
                r = e
                fr = fe
        elif fr >= f[second]:
            rho: float = 0.75 - 0.5 / float(d)
            cout: int = 1 if fr < f[worst] else 0
            c: A = reflected(cen, r, -rho, d) if cout == 1 else reflected(cen, hi, -rho, d)
            fc: float = objective(mode, y, c, bc)
            if (cout == 1 and fc <= fr) or (cout == 0 and fc < f[worst]):
                r = c
                fr = fc
            else:
                shrink = 1
        if shrink == 0:
            for j in range(d):
                v[worst * d + j] = r[j]
            f[worst] = fr
        else:
            anchor: A = vertex(v, best * d, d)
            for i in range(d + 1):
                if i != best:
                    cand: A = reflected(anchor, vertex(v, i * d, d), -(1.0 - 1.0 / float(d)), d)
                    for j in range(d):
                        v[i * d + j] = cand[j]
                    f[i] = objective(mode, y, cand, bc)
    return buf(0)


def householder(a: A, n: int, w: int) -> A:
    # Column-major working panel: contiguous reflector dots/AXPY, then explicit thin Q.
    reflectors: A = buf(n * w)
    upper: A = buf(w * w)
    tau: A = buf(w)
    z: A = buf(n)
    for j in range(w):
        for i in range(n):
            z[i] = a[i * w + j]
        for k in range(j):
            d: float = 0.0
            for i in range(k, n):
                d += reflectors[k * n + i] * z[i]
            d *= tau[k]
            for i in range(k, n):
                z[i] += d * reflectors[k * n + i]
        for i in range(j):
            upper[i * w + j] = z[i]
        s: float = 0.0
        for i in range(j, n):
            s += z[i] * z[i]
        diag: float = sqrt(s) if z[j] < 0.0 else -sqrt(s)
        upper[j * w + j] = diag
        z[j] -= diag
        s = 0.0
        for i in range(j, n):
            s += z[i] * z[i]
            reflectors[j * n + i] = z[i]
        tau[j] = -2.0 / s
    out: A = buf(n * w + w * w)
    for j in range(w):
        for i in range(n):
            z[i] = 1.0 if i == j else 0.0
        for l in range(j + 1):
            k: int = j - l
            dot: float = 0.0
            for i in range(k, n):
                dot += reflectors[k * n + i] * z[i]
            dot *= tau[k]
            for i in range(k, n):
                z[i] += dot * reflectors[k * n + i]
        for i in range(n):
            out[i * w + j] = z[i]
    for i in range(w * w):
        out[n * w + i] = upper[i]
    return out


def qr_fit(x: A, y: A, n: int, w: int, k: int, start: int) -> A:
    qr: A = householder(x, n, w)
    out: A = buf(w * k)
    for a in range(w):
        i: int = w - 1 - a
        for j in range(k):
            s: float = 0.0
            for t in range(n):
                s += qr[t * w + i] * y[(t + start) * k + j]
            p: float = 0.0
            for l in range(i + 1, w):
                p += qr[n * w + i * w + l] * out[l * k + j]
            out[i * k + j] = (s - p) / qr[n * w + i * w + i]
    return out


def covariance(x: A, y: A, coef: A, n: int, w: int, k: int, start: int) -> A:
    residual: A = buf(n * k)
    for i in range(n):
        for j in range(k):
            s: float = 0.0
            for t in range(w):
                s += x[i * w + t] * coef[t * k + j]
            residual[i * k + j] = y[(i + start) * k + j] - s
    cov: A = buf(k * k)
    for i in range(k):
        for j in range(k):
            s: float = 0.0
            for t in range(n):
                s += residual[t * k + i] * residual[t * k + j]
            cov[i * k + j] = s / float(n - w)
    return cov


def chol(v: A, k: int, s: int) -> A:
    out: A = buf(s * k)
    for i in range(k):
        for j in range(i + 1):
            d: float = 0.0
            for l in range(j):
                d += out[i * k + l] * out[j * k + l]
            x: float = v[i * k + j] - d
            out[i * k + j] = sqrt(x) if i == j else x / out[j * k + j]
    return out


def impulse(coef: A, cov: A, k: int, p: int, h: int) -> A:
    s: int = k * p
    kk: int = k * k
    f: A = buf(s * s)
    for i in range(s):
        for j in range(s):
            f[i * s + j] = coef[(j + 1) * k + i] if i < k else (1.0 if i == j + k else 0.0)
    out: A = buf(h * kk)
    state: A = chol(cov, k, s)
    temp: A = buf(s * k)
    for t in range(h):
        for i in range(kk):
            out[t * kk + i] = state[i]
        if t + 1 < h:
            for i in range(s):
                for j in range(k):
                    d: float = 0.0
                    for l in range(s):
                        d += f[i * s + l] * state[l * k + j]
                    temp[i * k + j] = d
            swap: A = temp
            temp = state
            state = swap
    return out


def decomposition(ir: A, k: int, h: int) -> A:
    cumulative: A = buf(k * k)
    out: A = buf(len(ir))
    for t in range(h):
        for i in range(k):
            den: float = 0.0
            for j in range(k):
                a: int = i * k + j
                v: float = ir[t * k * k + a]
                cumulative[a] += v * v
                den += cumulative[a]
            for j in range(k):
                a: int = i * k + j
                out[t * k * k + a] = cumulative[a] / den
    return out


def checksum(h: int, x: float) -> int:
    return (h * 65599 + int(floor(x * 10000.0 + 0.5))) & 2147483647


def fold(h: int, x: A) -> int:
    s: float = 0.0
    t: float = 0.0
    for i in range(len(x)):
        s += x[i]
        t += x[i] * float(1 + i % 13)
    return checksum(checksum(h, s), t)


def workload(mode: int, y: A) -> int:
    if mode < 2:
        d: int = 3 if mode == 0 else 5
        x: A = buf(d)
        bc: float = 0.0
        if mode == 1:
            x[0] = -2.0
            x[1] = -0.5
            x[2] = 0.1
            x[3] = 2.0
            x[4] = -4.2
            bc = backcast(y)
        ll: float = objective(mode, y, x, bc)
        z: A = mle(mode, y, x, bc)
        if len(z) != d:
            return -1
        h: int = checksum(checksum(0, ll), objective(mode, y, z, bc))
        return fold(h, z) if mode == 0 else fold(h, params(z))
    p: int = 4
    k: int = 6
    w: int = 25
    n: int = len(y) // k - p
    x: A = buf(n * w)
    for i in range(n):
        x[i * w] = 1.0
        for j in range(1, w):
            x[i * w + j] = y[(i + p - 1 - (j - 1) // k) * k + (j - 1) % k]
    coef: A = qr_fit(x, y, n, w, k, p)
    cov: A = covariance(x, y, coef, n, w, k, p)
    ir: A = impulse(coef, cov, k, p, 40)
    f: A = decomposition(ir, k, 40)
    return fold(fold(fold(fold(0, coef), cov), ir), f)

# END KERNELS


def generate(directory):
    rng = np.random.default_rng(48111623)
    e = rng.normal(size=4100)
    y = np.zeros(e.size)
    for i in range(2, e.size):
        y[i] = (0.65 * y[i - 1] - 0.28 * y[i - 2]) + (e[i] + 0.35 * e[i - 1])
    y[100:].astype('<f8').tofile(f'{directory}/arma.f64')
    eps = rng.standard_t(8.0, 5100) * sqrt(0.75)
    y = np.zeros(eps.size)
    h = 1.0
    for i, z in enumerate(eps):
        e = sqrt(h) * z
        y[i] = e
        h = 0.08 + (0.10 + (0.12 if e < 0.0 else 0.0)) * e * e + 0.78 * h
    y[100:].astype('<f8').tofile(f'{directory}/gjr.f64')
    eps = rng.normal(size=(2100, 6))
    y = np.zeros_like(eps)
    for i in range(4, len(y)):
        y[i] = 0.3 * y[i - 1] - 0.1 * y[i - 2] + 0.04 * y[i - 4] + 0.2 * np.roll(y[i - 1], 1) + eps[i]
    y[100:].astype('<f8').tofile(f'{directory}/var.f64')


def main():
    if sys.argv[1] == '--generate':
        generate(sys.argv[2])
        return
    mode = ('arma', 'gjr', 'var').index(sys.argv[1])
    y = np.fromfile(sys.argv[2], dtype='<f8')
    assert len(y) == (4000, 5000, 12000)[mode]
    warm = workload(mode, y)
    start = time.perf_counter_ns()
    check = workload(mode, y)
    ms = (time.perf_counter_ns() - start) / 1e6
    if check < 0 or warm != check:
        raise RuntimeError('workload failed or changed after warmup')
    print(f'CHECK {check} {ms:.9f}')


if __name__ == '__main__':
    main()
