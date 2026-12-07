"""Shared foreign-arm algorithms. emit_arms.py translates these typed loops.

The Python arm runs the same scalar loops on binary64 NumPy arrays. Native
arms use their standard scalar libm. All reported arrays are quantized.
"""
from math import atan2, cos, floor, sin, sqrt
from time import perf_counter_ns as clock

import numpy as np

Array = np.ndarray


def alloc(n: int) -> Array:
    return np.zeros(n, dtype=np.float64)


def drop(a: Array) -> None:
    # Native C frees each affine temporary at the corresponding site.
    pass


def mark(h: int, x: int) -> int:
    return ((h ^ x) * 65599) & 0xFFFFFFFF


# The translator starts here. Keep this numeric subset explicit.
def coeff(l: int, m: int) -> int:
    return l * (l + 1) + m


def grid(n: int, p: int) -> Array:
    latstart = n
    trigstart = n + n * (n * (n + 1) // 2)
    g = alloc(trigstart + 2 * n * p)
    for j in range((n + 1) // 2):
        theta = 3.141592653589793 * ((float(j) + 0.75) / (float(n) + 0.5))
        x = 0.0
        st = 1.0
        dx = 0.0
        d = 0.0
        for it in range(13):
            if 2 * j + 1 < n:
                x = cos(theta)
                st = sin(theta)
                dx = -(st * st) / (1.0 + x)
            v = 1.0
            q = 0.0
            inc = 0.0
            for k in range(1, n + 1):
                fk = float(k)
                t = float(2 * k - 1)
                if x > 0.75:
                    inc = ((fk - 1.0) * inc + t * (dx * v)) / fk
                    nv = v + inc
                else:
                    nv = (t * (x * v) - (fk - 1.0) * q) / fk
                q = v
                v = nv
            d = float(n) * (x * v - q) / st
            nxt = theta - v / d
            if 2 * j + 1 == n or nxt == theta or it == 12:
                break
            theta = nxt
        w = 2.0 / (d * d)
        for hemi in range(2):
            lat = j
            if hemi == 1:
                lat = n - 1 - j
            if hemi == 0 or lat != j:
                g[lat] = w
                pdiag = 0.28209479177387814
                col = latstart + lat
                for m in range(n):
                    v = pdiag
                    q = 0.0
                    inc = 0.0
                    lost = 0.0
                    for l in range(m, n):
                        pol = v * sqrt(float(2 * l + 1))
                        if hemi == 1 and (l + m) % 2 == 1:
                            pol = -pol
                        g[col] = pol
                        col = col + n
                        if l + 1 < n:
                            k = l + 1
                            a = k - m
                            b = k + m
                            den = sqrt(float(a * b))
                            if x > 0.75:
                                inc = (float(a - 1) * inc + float(2 * k - 1) * (dx * v)) / den
                                if m == 0 and x > 0.9999:
                                    step = inc + lost
                                    nv = v + step
                                    lost = step - (nv - v)
                                else:
                                    nv = sqrt(float(b) / float(a)) * v + inc
                            else:
                                nv = (float(2 * k - 1) * (x * v) - sqrt(float((a - 1) * (b - 1))) * q) / den
                            q = v
                            v = nv
                    pdiag = (-st * pdiag) * sqrt(float(2 * m + 1) / float(2 * m + 2))
    for m in range(n):
        for j in range(p):
            k = (m * j) % p
            u = k
            if k > p // 2:
                u = p - k
            angle = 6.283185307179586 * (float(u) / float(p))
            sv = 0.0
            if u != 0 and 2 * u != p:
                sv = sin(angle)
            if k > p // 2:
                sv = -sv
            idx = trigstart + 2 * (m * p + j)
            g[idx] = cos(angle)
            g[idx + 1] = sv
    return g


def synth(a: Array, n: int, p: int) -> Array:
    g = grid(n, p)
    out = alloc(n * p)
    amp = alloc(2 * n)
    trig = n + n * (n * (n + 1) // 2)
    for j in range(n):
        col = n + j
        for m in range(n - 1):
            re = 0.0
            im = 0.0
            for l in range(m, n):
                y = g[col]
                re = re + y * a[coeff(l, m)]
                if m != 0:
                    im = im + y * a[coeff(l, -m)]
                col = col + n
            f = 1.0
            if m != 0:
                f = 1.4142135623730951
            amp[2 * m] = f * re
            amp[2 * m + 1] = f * im
        for k in range(p):
            q = 0.0
            for m in range(n):
                off = trig + 2 * (m * p + k)
                q = q + (amp[2 * m] * g[off] + amp[2 * m + 1] * g[off + 1])
            out[j * p + k] = q
    drop(g)
    drop(amp)
    return out


def analyze(f: Array, n: int, p: int) -> Array:
    g = grid(n, p)
    amp = alloc(2 * n * n)
    out = alloc(n * n)
    trig = n + n * (n * (n + 1) // 2)
    for j in range(n):
        w = (6.283185307179586 / float(p)) * g[j]
        for m in range(n - 1):
            re = 0.0
            im = 0.0
            for k in range(p):
                off = trig + 2 * (m * p + k)
                x = f[j * p + k]
                re = re + x * g[off]
                im = im + x * g[off + 1]
            off = 2 * (m * n + j)
            s = w
            if m != 0:
                s = w * 1.4142135623730951
            amp[off] = re * s
            amp[off + 1] = im * s
    col = n
    for m in range(n):
        for l in range(m, n):
            re = 0.0
            im = 0.0
            for j in range(n):
                y = g[col]
                off = 2 * (m * n + j)
                re = re + y * amp[off]
                im = im + y * amp[off + 1]
                col = col + 1
            out[coeff(l, m)] = re
            if m != 0:
                out[coeff(l, -m)] = im
    drop(amp)
    drop(g)
    return out


def spin(old: Array, k: int, c: float, s: float) -> Array:
    n = k + 1
    out = alloc(n * n)
    w = alloc(n)
    for i in range(n):
        w[i] = sqrt(float(i) / float(k))
    for i in range(n):
        for j in range(n):
            p = 0.0
            q = 0.0
            a = 0.0
            b = 0.0
            if i < k and j < k:
                p = ((w[k - i] * w[k - j]) * c) * old[i * k + j]
            if i < k and j > 0:
                q = ((w[k - i] * w[j]) * s) * old[i * k + j - 1]
            if i > 0 and j < k:
                a = ((w[i] * w[k - j]) * s) * old[(i - 1) * k + j]
            if i > 0 and j > 0:
                b = ((w[i] * w[j]) * c) * old[(i - 1) * k + j - 1]
            out[i * n + j] = (p + q) + (b - a)
    drop(w)
    return out


def rotate(a: Array, lmax: int, alpha: float, beta: float, gamma: float) -> Array:
    c = cos(0.5 * beta)
    s = sin(0.5 * beta)
    d = alloc(1)
    d[0] = 1.0
    out = alloc((lmax + 1) * (lmax + 1))
    for l in range(lmax + 1):
        n = 2 * l + 1
        v = alloc(2 * n)
        for m in range(-l, l + 1):
            k = m
            if m < 0:
                k = -m
            f = 0.7071067811865475
            if m < 0 and k % 2 == 1:
                f = -f
            re = a[coeff(l, k)]
            im = 0.0
            if m != 0:
                re = f * re
                if m > 0:
                    im = -f * a[coeff(l, -k)]
                else:
                    im = f * a[coeff(l, -k)]
            x = float(m) * gamma
            cp = cos(x)
            sp = sin(x)
            off = 2 * (m + l)
            v[off] = re * cp + im * sp
            v[off + 1] = im * cp - re * sp
        for m in range(l + 1):
            re = 0.0
            im = 0.0
            for j in range(n):
                w = d[(l + m) * n + j]
                re = re + w * v[2 * j]
                im = im + w * v[2 * j + 1]
            x = float(m) * alpha
            cp = cos(x)
            sp = sin(x)
            zr = re * cp + im * sp
            zi = im * cp - re * sp
            if m == 0:
                out[coeff(l, 0)] = zr
            else:
                out[coeff(l, m)] = 1.4142135623730951 * zr
                out[coeff(l, -m)] = -1.4142135623730951 * zi
        drop(v)
        if l != lmax:
            e = spin(d, 2 * l + 1, c, s)
            drop(d)
            d = spin(e, 2 * l + 2, c, s)
            drop(e)
    drop(d)
    return out


def wrap(x: float) -> float:
    if x > 3.141592653589793:
        return x - 6.283185307179586
    if x < -3.141592653589793:
        return x + 6.283185307179586
    return x


def wavelength(i: int) -> float:
    return (420.0 + float(i) * 0.17) * 1e-9


def spectrum(nw: int, tm: bool) -> Array:
    # Passive real indices only on this fixture. The same scaled Abeles
    # recurrence expands into real and imaginary lanes with Im(q)=0.
    p = sin(0.45)
    y0 = cos(0.45)
    ys = sqrt((1.52 - p) * (1.52 + p))
    if tm:
        ys = (ys / 1.52) / 1.52
    out = alloc(nw * 10)
    for j in range(nw):
        w = wavelength(j)
        fr = 1.0
        fi = 0.0
        gr = ys
        gi = 0.0
        pr = 1.0
        pi = 0.0
        for k in range(40):
            n = 1.43
            if k % 2 == 1:
                n = 2.25
            d = 0.25 * (5.9e-7 / n)
            q = sqrt((n - p) * (n + p))
            y = q
            if tm:
                y = (q / n) / n
            x = ((d / w) * q) * 6.283185307179586
            c = cos(x)
            s = sin(x)
            sr = s * s
            si = -(s * c)
            cr = 1.0 - sr
            ci = -si
            ur = sr / y
            ui = si / y
            vr = sr * y
            vi = si * y
            nf = (cr * fr - ci * fi) + (ur * gr - ui * gi)
            mf = (cr * fi + ci * fr) + (ur * gi + ui * gr)
            ng = (vr * fr - vi * fi) + (cr * gr - ci * gi)
            mg = (vr * fi + vi * fr) + (cr * gi + ci * gr)
            fr = nf
            fi = mf
            gr = ng
            gi = mg
            phase = pr * c - pi * s
            pi = pr * s + pi * c
            pr = phase
        x = y0 * fr + gr
        y = y0 * fi + gi
        den = x * x + y * y
        a = y0 * fr - gr
        b = y0 * fi - gi
        rr = (a * x + b * y) / den
        ri = (b * x - a * y) / den
        hr = (2.0 * y0 * x) / den
        hi = -(2.0 * y0 * y) / den
        tr = hr * pr - hi * pi
        ti = hr * pi + hi * pr
        rf = rr * rr + ri * ri
        tf = (ys / y0) * (tr * tr + ti * ti)
        if tm:
            tr = tr / 1.52
            ti = ti / 1.52
        ph = atan2(ti, tr)
        off = j * 10
        out[off] = rf
        out[off + 1] = tf
        out[off + 2] = (1.0 - rf) - tf
        out[off + 3] = rr
        out[off + 4] = ri
        out[off + 5] = tr
        out[off + 6] = ti
        out[off + 7] = ph
        out[off + 8] = (ph / 1883651567.3088531) * w
    for j in range(nw):
        lo = j
        upper = j
        if j > 0:
            lo = j - 1
        if j + 1 < nw:
            upper = j + 1
        a = out[lo * 10 + 7]
        b = out[j * 10 + 7]
        c = out[upper * 10 + 7]
        wl = wavelength(lo)
        wh = wavelength(upper)
        dp = wrap(b - a) + wrap(c - b)
        out[j * 10 + 9] = ((dp / ((wl - wh) / wh)) / 1883651567.3088531) * wl
    return out


def coefficients(k: int) -> Array:
    out = alloc(k)
    for i in range(k):
        x = (i * 48271 + (i * i) % 11003) % 65521 - 32760
        out[i] = float(x) / 64203.0
    return out


def hashvec(a: Array, size: int, h: int) -> int:
    for i in range(size):
        h = mark(h, int(floor(a[i] * 1000000.0 + 0.5)))
    return h


def transforms(a: Array, count: int) -> int:
    h = 1
    for i in range(count):
        g = synth(a, 65, 128)
        r = analyze(g, 65, 128)
        h = hashvec(r, 4225, hashvec(g, 8320, h))
        drop(g)
        drop(r)
    return h


def rotations(a: Array, count: int) -> int:
    h = 1
    for i in range(count):
        f = float(i)
        r = rotate(a, 32, 0.35 + f * 0.023, 0.72 + f * 0.049, -0.83 - f * 0.031)
        h = hashvec(r, 1089, h)
        drop(r)
    return h


def spectra(nw: int) -> int:
    s = spectrum(nw, False)
    p = spectrum(nw, True)
    h = hashvec(p, nw * 10, hashvec(s, nw * 10, 1))
    drop(s)
    drop(p)
    return h


def bench() -> None:
    a = coefficients(4225)
    a[4096] = 0.0
    a[4224] = 0.0
    b = coefficients(1089)
    transforms(a, 3)
    rotations(b, 3)
    spectra(200)
    t0 = clock()
    h1 = transforms(a, 20)
    t1 = clock()
    h2 = rotations(b, 20)
    t2 = clock()
    h3 = spectra(2000)
    t3 = clock()
    print(t1 - t0, t2 - t1, t3 - t2, h1, h2, h3)
    drop(a)
    drop(b)


if __name__ == '__main__':
    bench()
