"""Vectorized NumPy baseline using pocketfft for all complex transforms."""
import math
import sys
import time

import numpy as np


def scatter_weights(samples, active, dt, zero_limit):
    """Fill zero modes analytically and scatter contour weights only at active modes."""
    out = np.full(active.shape, dt * zero_limit)
    out[active] = samples * (dt / 16)
    return out


def etd(u, symbol, dt, steps, keep, rhs):
    fft, ifft = (np.fft.fft2, np.fft.ifft2) if u.ndim == 2 else (np.fft.fft, np.fft.ifft)
    z = dt * symbol
    e, eh = np.exp(z), np.exp(0.5 * z)
    # Discarded and exact zero modes need no contour evaluation. Use their RK4 limits.
    active = z != 0
    roots = np.exp(2j * np.pi * (np.arange(16) + 0.5) / 32)
    q, f1, f2, f3 = (np.zeros(np.count_nonzero(active)) for _ in range(4))
    w0 = z[active]
    for r in roots:
        w = w0 + r
        a = np.expm1(w) / w
        b = (a - 1) / w
        c = (b - 0.5) / w
        q += (np.expm1(w / 2) / w).real
        f1 += (a - 3 * b + 4 * c).real
        f2 += (b - 2 * c).real
        f3 += (4 * c - b).real
    q, f1, f2, f3 = (scatter_weights(w, active, dt, c) for w, c in zip((q, f1, f2, f3), (0.5, 1/6, 1/6, 1/6)))
    v = keep * fft(u)
    for _ in range(steps):
        nv = rhs(v)
        a = eh * v + q * nv
        na = rhs(a)
        b = eh * v + q * na
        nb = rhs(b)
        c = eh * a + q * (2 * nb - nv)
        nc = rhs(c)
        v = (e * v + f1 * nv) + (2 * f2 * (na + nb) + f3 * nc)
    return ifft(v).real


def ns():
    n = 128
    j = np.arange(n) * (math.tau / n)
    x, y = j[None, :], j[:, None]
    u = 0.1 * (np.cos(x + y) + np.sin(2 * x - y))
    k = np.fft.fftfreq(n, 1 / n)
    kx, ky = k[None, :], k[:, None]
    k2 = kx*kx + ky*ky
    keep = (3 * abs(kx) < n) & (3 * abs(ky) < n)
    derivative = 1j*kx - ky
    poisson = np.divide(derivative, k2, out=np.zeros_like(k2, dtype=complex), where=k2 != 0)

    def rhs(v):
        dw = np.fft.ifft2(derivative * v)
        dp = np.fft.ifft2(poisson * v)
        f = keep * np.fft.fft2(dp.real * dw.imag - dp.imag * dw.real)
        f[0, 0] = 0
        return f

    return etd(u, -0.01*k2*keep, 0.01, 150, keep, rhs), k2, math.tau


def ks():
    n, length = 1024, 32.0
    a = np.arange(n) * (math.tau / n)
    u = np.cos(a) + 0.1*np.sin(2*a)
    mode = np.fft.fftfreq(n, 1 / n)
    k = math.tau / length * mode
    keep = 3 * abs(mode) < n
    k2 = k*k

    def rhs(v):
        return (-0.5j*k*keep) * np.fft.fft(np.fft.ifft(v).real**2)

    return etd(u, keep*k2*(1-k2), 0.025, 400, keep, rhs), k2, length


def nls():
    n, length, dt = 2048, 80.0, 0.0125
    x = np.arange(n) * (length/n)
    u = np.exp(4j*x)/np.cosh(x-0.375*length) + np.exp(-4j*x)/np.cosh(x-0.625*length)
    k = math.tau / length * np.fft.fftfreq(n, 1/n)
    k2 = k*k
    h1, h0 = 1.3512071919596578*dt, -1.7024143839193153*dt
    a, b = np.exp(-0.25j*h1*k2), np.exp(-0.25j*(h1+h0)*k2)
    v = np.fft.fft(u)
    for _ in range(400):
        for d, h in ((a,h1), (b,h0), (b,h1)):
            z = np.fft.ifft(d*v)
            v = np.fft.fft(z*np.exp(1j*h*(z.real*z.real+z.imag*z.imag)))
        v *= a
    return np.fft.ifft(v), k2, length


def quantize(x):
    if not np.all(np.isfinite(x)) or np.max(np.abs(x)) > 1e8:
        raise ValueError("non-finite or oversized result")
    return (np.sign(x)*np.floor(1e6*np.abs(x)+0.5)).astype(np.int64)


def report(work, v, k2, length, ms):
    if work == "ns":
        w = np.abs(np.fft.fft2(v))**2 / (v.size*v.size)
        energy = length*math.tau/2 * np.sum(np.divide(w, k2, out=np.zeros_like(w), where=k2!=0))
    elif work == "ks":
        energy = length/2 * np.mean(v*v)
    else:
        energy = length/2 * (np.sum(k2*np.abs(np.fft.fft(v))**2)/(v.size*v.size) - np.mean(np.abs(v)**4))
    lanes = (np.column_stack((v.real,v.imag)) if work == "nls" else v).ravel()
    h = 2166136261
    for x in quantize(lanes).tolist():
        h = (h*16777619 + x) & 0xffffffff
    print(f"{work} {ms:.9f} {h} {quantize(energy)}")


if __name__ == "__main__":
    name, = sys.argv[1:]
    start = time.perf_counter_ns()
    data = {"ns": ns, "ks": ks, "nls": nls}[name]()
    report(name, *data, (time.perf_counter_ns()-start)*1e-6)
