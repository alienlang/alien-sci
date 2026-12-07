"""Typed reference port of exp.nlp_sqp, exp.nlp_qp, exp.nlp_ipm and exp.nlp_linalg for the six-language benchmark.

The Python arm runs this file with NumPy storage; emit_port.py translates the same functions to C, Rust, Go and
JavaScript. Annotations: V is a float array, P an int array; arrays come only from zeros/izeros. Problem ids:
0-8 are HS71, HS06, HS07, HS14, HS21, HS35, HS41, HS51, HS63; 9 is the control problem; 10 is circle packing.
"""
import sys
import time
from math import sin, cos, log, exp, sqrt, isfinite, inf

import numpy as np

INF = inf
V = np.ndarray
P = np.ndarray


def zeros(n: int) -> V:
    return np.zeros(n)


def izeros(n: int) -> P:
    return np.zeros(n, dtype=np.int64)


def die(msg: str) -> None:
    raise SystemExit(msg)


def maxf(a: float, b: float) -> float:
    return a if a > b else b


def minf(a: float, b: float) -> float:
    return a if a < b else b


def absf(a: float) -> float:
    return -a if a < 0.0 else a + 0.0


def fin(a: float) -> bool:
    return isfinite(a)


def dot(a: V, a0: int, b: V, b0: int, n: int) -> float:
    s: float = 0.0
    for k in range(n):
        s = s + a[a0 + k] * b[b0 + k]
    return s


def norm_inf(v: V, n: int) -> float:
    s: float = 0.0
    for i in range(n):
        s = maxf(s, absf(v[i]))
    return s


def l1norm(v: V, a: int, n: int) -> float:
    s: float = 0.0
    for i in range(a, a + n):
        s = s + absf(v[i])
    return s


def vfin(v: V, n: int) -> bool:
    for i in range(n):
        if not fin(v[i]):
            return False
    return True


def dual_scale(l1: float, cnt: int) -> float:
    return maxf(1.0, l1 / (100.0 * float(cnt)))


def certified(prim: float, dual: float, comp: float, l1: float, cnt: int, tol: float, sf: float) -> bool:
    lim: float = tol * dual_scale(l1, cnt) / maxf(1.0, sf)
    return not (prim > tol) and not (dual > lim) and not (comp > lim)


def copyv(dst: V, src: V, n: int) -> None:
    for i in range(n):
        dst[i] = src[i]


def dims(prob: int, which: int) -> int:
    n: int = 0
    meq: int = 0
    mi: int = 0
    if prob == 0:
        n = 4
        meq = 1
        mi = 1
    if prob == 1 or prob == 2:
        n = 2
        meq = 1
    if prob == 3:
        n = 2
        meq = 1
        mi = 1
    if prob == 4:
        n = 2
        mi = 1
    if prob == 5:
        n = 3
        mi = 1
    if prob == 6:
        n = 4
        meq = 1
    if prob == 7:
        n = 5
        meq = 3
    if prob == 8:
        n = 3
        meq = 2
    if prob == 9:
        n = 32
        meq = 17
    if prob == 10:
        n = 24
        mi = 66
    if which == 0:
        return n
    if which == 1:
        return meq
    return mi


def setup(prob: int, lo: V, hi: V, x0: V) -> None:
    n: int = dims(prob, 0)
    for i in range(n):
        lo[i] = -INF
        hi[i] = INF
    if prob == 0:
        for i in range(4):
            lo[i] = 1.0
            hi[i] = 5.0
        x0[0] = 1.0
        x0[1] = 5.0
        x0[2] = 5.0
        x0[3] = 1.0
    if prob == 1:
        x0[0] = -1.2
        x0[1] = 1.0
    if prob == 2 or prob == 3:
        x0[0] = 2.0
        x0[1] = 2.0
    if prob == 4:
        lo[0] = 2.0
        lo[1] = -50.0
        hi[0] = 50.0
        hi[1] = 50.0
        x0[0] = -1.0
        x0[1] = -1.0
    if prob == 5:
        for i in range(3):
            lo[i] = 0.0
            x0[i] = 0.5
    if prob == 6:
        for i in range(4):
            lo[i] = 0.0
            hi[i] = 1.0
            x0[i] = 2.0
        hi[3] = 2.0
    if prob == 7:
        x0[0] = 2.5
        x0[1] = 0.5
        x0[2] = 2.0
        x0[3] = -1.0
        x0[4] = 0.5
    if prob == 8:
        for i in range(3):
            lo[i] = 0.0
            x0[i] = 2.0
    if prob == 9:
        for i in range(16):
            lo[16 + i] = -2.0
            hi[16 + i] = 2.0
    if prob == 10:
        for i in range(12):
            row: int = i // 4
            col: int = i % 4
            jx: float = 0.05 * float((i * 7) % 5)
            jy: float = 0.05 * float((i * 3) % 4)
            shift: float = 0.0
            if row == 1:
                shift = 0.4
            x0[2 * i] = 1.3 * (float(col) - 1.5) + (jx + shift)
            x0[2 * i + 1] = 1.2 * (float(row) - 1.0) + jy
        for i in range(24):
            lo[i] = -10.0
            hi[i] = 10.0


def sumsq(x: V, a: int, b: int) -> float:
    s: float = 0.0
    for i in range(a, b):
        s = s + x[i] * x[i]
    return s


def state(x: V, k: int) -> float:
    if k == 0:
        return 0.0
    return x[k - 1]


def obj(prob: int, x: V) -> float:
    if prob == 0:
        return x[0] * x[3] * (x[0] + (x[1] + x[2])) + x[2]
    if prob == 1:
        return (1.0 - x[0]) * (1.0 - x[0])
    if prob == 2:
        return log(1.0 + x[0] * x[0]) - x[1]
    if prob == 3:
        return (x[0] - 2.0) * (x[0] - 2.0) + (x[1] - 1.0) * (x[1] - 1.0)
    if prob == 4:
        return 0.01 * (x[0] * x[0]) + x[1] * x[1] - 100.0
    if prob == 5:
        return (9.0 - 8.0 * x[0] - 6.0 * x[1] - 4.0 * x[2]) + ((2.0 * (x[0] * x[0]) + 2.0 * (x[1] * x[1])) + (x[2] * x[2] + (2.0 * (x[0] * x[1]) + 2.0 * (x[0] * x[2]))))
    if prob == 6:
        return 2.0 - x[0] * (x[1] * x[2])
    if prob == 7:
        return ((x[0] - x[1]) * (x[0] - x[1]) + (x[1] + x[2] - 2.0) * (x[1] + x[2] - 2.0)) + ((x[3] - 1.0) * (x[3] - 1.0) + (x[4] - 1.0) * (x[4] - 1.0))
    if prob == 8:
        return 1000.0 - x[0] * x[0] - 2.0 * (x[1] * x[1]) - x[2] * x[2] - x[0] * x[1] - x[0] * x[2]
    if prob == 9:
        return 0.25 * sumsq(x, 16, 32)
    acc: float = 0.0
    for i in range(12):
        acc = acc + (x[2 * i] * x[2 * i] + 2.0 * (x[2 * i + 1] * x[2 * i + 1]))
    return acc


def grad(prob: int, x: V, g: V) -> None:
    n: int = dims(prob, 0)
    for i in range(n):
        g[i] = 0.0
    if prob == 0:
        g[0] = x[3] * (2.0 * x[0] + (x[1] + x[2]))
        g[1] = x[0] * x[3]
        g[2] = x[0] * x[3] + 1.0
        g[3] = x[0] * (x[0] + (x[1] + x[2]))
    if prob == 1:
        g[0] = -2.0 * (1.0 - x[0])
    if prob == 2:
        g[0] = 2.0 * x[0] / (1.0 + x[0] * x[0])
        g[1] = -1.0
    if prob == 3:
        g[0] = 2.0 * (x[0] - 2.0)
        g[1] = 2.0 * (x[1] - 1.0)
    if prob == 4:
        g[0] = 0.02 * x[0]
        g[1] = 2.0 * x[1]
    if prob == 5:
        g[0] = -8.0 + (4.0 * x[0] + (2.0 * x[1] + 2.0 * x[2]))
        g[1] = -6.0 + (4.0 * x[1] + 2.0 * x[0])
        g[2] = -4.0 + (2.0 * x[2] + 2.0 * x[0])
    if prob == 6:
        g[0] = 0.0 - x[1] * x[2]
        g[1] = 0.0 - x[0] * x[2]
        g[2] = 0.0 - x[0] * x[1]
    if prob == 7:
        g[0] = 2.0 * (x[0] - x[1])
        g[1] = -2.0 * (x[0] - x[1]) + 2.0 * (x[1] + x[2] - 2.0)
        g[2] = 2.0 * (x[1] + x[2] - 2.0)
        g[3] = 2.0 * (x[3] - 1.0)
        g[4] = 2.0 * (x[4] - 1.0)
    if prob == 8:
        g[0] = -2.0 * x[0] - x[1] - x[2]
        g[1] = -4.0 * x[1] - x[0]
        g[2] = -2.0 * x[2] - x[0]
    if prob == 9:
        for i in range(16, 32):
            g[i] = 0.5 * x[i]
    if prob == 10:
        for i in range(24):
            if i % 2 == 0:
                g[i] = 2.0 * x[i]
            else:
                g[i] = 4.0 * x[i]


def cons(prob: int, x: V, c: V) -> None:
    if prob == 0:
        c[0] = ((x[0] * x[0] + x[1] * x[1]) + (x[2] * x[2] + x[3] * x[3])) - 40.0
        c[1] = (x[0] * x[1]) * (x[2] * x[3]) - 25.0
    if prob == 1:
        c[0] = 10.0 * (x[1] - x[0] * x[0])
    if prob == 2:
        q: float = 1.0 + x[0] * x[0]
        c[0] = (q * q + x[1] * x[1]) - 4.0
    if prob == 3:
        c[0] = (x[0] - 2.0 * x[1]) + 1.0
        c[1] = (-0.25 * (x[0] * x[0]) - x[1] * x[1]) + 1.0
    if prob == 4:
        c[0] = (10.0 * x[0] - x[1]) - 10.0
    if prob == 5:
        c[0] = ((3.0 - x[0]) - x[1]) - 2.0 * x[2]
    if prob == 6:
        c[0] = ((x[0] + 2.0 * x[1]) + 2.0 * x[2]) - x[3]
    if prob == 7:
        c[0] = (x[0] + 3.0 * x[1]) - 4.0
        c[1] = (x[2] + x[3]) - 2.0 * x[4]
        c[2] = x[1] - x[4]
    if prob == 8:
        c[0] = ((8.0 * x[0] + 14.0 * x[1]) + 7.0 * x[2]) - 56.0
        c[1] = ((x[0] * x[0] + x[1] * x[1]) + x[2] * x[2]) - 25.0
    if prob == 9:
        for k in range(16):
            c[k] = state(x, k + 1) - (state(x, k) + 0.25 * (x[16 + k] - sin(state(x, k))))
        c[16] = x[15] - 2.0
    if prob == 10:
        k: int = 0
        for i in range(11):
            for j in range(i + 1, 12):
                dx: float = x[2 * i] - x[2 * j]
                dy: float = x[2 * i + 1] - x[2 * j + 1]
                c[k] = (dx * dx + dy * dy) - 1.0
                k = k + 1


def jac(prob: int, x: V, jm: V) -> None:
    n: int = dims(prob, 0)
    m: int = dims(prob, 1) + dims(prob, 2)
    for i in range(m * n):
        jm[i] = 0.0
    if prob == 0:
        for i in range(4):
            jm[i] = 2.0 * x[i]
        jm[4] = x[1] * (x[2] * x[3])
        jm[5] = x[0] * (x[2] * x[3])
        jm[6] = x[0] * (x[1] * x[3])
        jm[7] = x[0] * (x[1] * x[2])
    if prob == 1:
        jm[0] = -20.0 * x[0]
        jm[1] = 10.0
    if prob == 2:
        q: float = 1.0 + x[0] * x[0]
        jm[0] = 4.0 * (x[0] * q)
        jm[1] = 2.0 * x[1]
    if prob == 3:
        jm[0] = 1.0
        jm[1] = -2.0
        jm[2] = -0.5 * x[0]
        jm[3] = -2.0 * x[1]
    if prob == 4:
        jm[0] = 10.0
        jm[1] = -1.0
    if prob == 5:
        jm[0] = -1.0
        jm[1] = -1.0
        jm[2] = -2.0
    if prob == 6:
        jm[0] = 1.0
        jm[1] = 2.0
        jm[2] = 2.0
        jm[3] = -1.0
    if prob == 7:
        jm[0] = 1.0
        jm[1] = 3.0
        jm[7] = 1.0
        jm[8] = 1.0
        jm[9] = -2.0
        jm[11] = 1.0
        jm[14] = -1.0
    if prob == 8:
        jm[0] = 8.0
        jm[1] = 14.0
        jm[2] = 7.0
        jm[3] = 2.0 * x[0]
        jm[4] = 2.0 * x[1]
        jm[5] = 2.0 * x[2]
    if prob == 9:
        for k in range(16):
            jm[k * 32 + k] = 1.0
            jm[k * 32 + 16 + k] = -0.25
            if k > 0:
                jm[k * 32 + k - 1] = 0.25 * cos(state(x, k)) - 1.0
        jm[16 * 32 + 15] = 1.0
    if prob == 10:
        r: int = 0
        for i in range(11):
            for j in range(i + 1, 12):
                dx: float = x[2 * i] - x[2 * j]
                dy: float = x[2 * i + 1] - x[2 * j + 1]
                jm[r * 24 + 2 * i] = 2.0 * dx
                jm[r * 24 + 2 * i + 1] = 2.0 * dy
                jm[r * 24 + 2 * j] = -2.0 * dx
                jm[r * 24 + 2 * j + 1] = -2.0 * dy
                r = r + 1


def obj_scale(g0: float) -> float:
    s: float = 1.0
    k: int = 0
    if g0 > 100.0:
        while k < 60 and s * g0 > 100.0:
            s = s * 0.5
            k = k + 1
    elif g0 > 0.0 and g0 < 1.0:
        while k < 60 and s * g0 < 1.0:
            s = s * 2.0
            k = k + 1
    return s


def mat_t_vec(a: V, y: V, m: int, n: int, out: V) -> None:
    for j in range(n):
        s: float = 0.0
        for i in range(m):
            s = s + a[i * n + j] * y[i]
        out[j] = s


def kkt(prob: int, x: V, c: V, g: V, sg: float, jm: V, y: V, zl: V, zu: V, lo: V, hi: V, out: V) -> None:
    n: int = dims(prob, 0)
    meq: int = dims(prob, 1)
    m: int = meq + dims(prob, 2)
    jty: V = zeros(n)
    mat_t_vec(jm, y, m, n, jty)
    prim: float = 0.0
    dual: float = 0.0
    comp: float = 0.0
    for i in range(n):
        prim = maxf(prim, maxf(lo[i] - x[i], x[i] - hi[i]))
    for i in range(m):
        if i < meq:
            prim = maxf(prim, absf(c[i]))
        else:
            prim = maxf(prim, maxf(0.0, 0.0 - c[i]))
            dual = maxf(dual, maxf(0.0, 0.0 - y[i]))
            comp = maxf(comp, absf(y[i] * c[i]))
    for i in range(n):
        st: float = absf(((sg * g[i] - jty[i]) - zl[i]) + zu[i])
        sign: float = maxf(maxf(0.0, 0.0 - zl[i]), maxf(0.0, 0.0 - zu[i]))
        absent: float = 0.0
        if not fin(lo[i]):
            absent = absf(zl[i])
        if not fin(hi[i]):
            absent = maxf(absent, absf(zu[i]))
        dual = maxf(dual, maxf(st, maxf(sign, absent)))
        if fin(lo[i]):
            comp = maxf(comp, absf(zl[i] * (x[i] - lo[i])))
        if fin(hi[i]):
            comp = maxf(comp, absf(zu[i] * (hi[i] - x[i])))
    out[0] = prim
    out[1] = dual
    out[2] = comp


def chol(a: V, l: V, n: int) -> bool:
    big: float = maxf(norm_inf(a, n * n), 1.0e-300)
    floor: float = 1.0e-300 * big
    for i in range(n * n):
        l[i] = 0.0
    for j in range(n):
        d: float = a[j * n + j] - dot(l, j * n, l, j * n, j)
        if not (fin(d) and d > floor):
            return False
        s: float = sqrt(d)
        l[j * n + j] = s
        for i in range(j + 1, n):
            l[i * n + j] = (a[i * n + j] - dot(l, i * n, l, j * n, j)) / s
    return True


def lower_solve(l: V, b: V, y: V, n: int) -> None:
    for i in range(n):
        y[i] = b[i]
    for i in range(n):
        y[i] = (y[i] - dot(l, i * n, y, 0, i)) / l[i * n + i]


def upper_t_solve(l: V, y: V, x: V, n: int) -> None:
    for i in range(n):
        x[i] = y[i]
    i: int = n - 1
    while i >= 0:
        s: float = 0.0
        for k in range(i + 1, n):
            s = s + l[k * n + i] * x[k]
        x[i] = (x[i] - s) / l[i * n + i]
        i = i - 1


def hypot2(a: float, b: float) -> float:
    x: float = absf(a)
    y: float = absf(b)
    big: float = maxf(x, y)
    small: float = minf(x, y)
    if big == 0.0:
        return 0.0
    t: float = small / big
    return big * sqrt(1.0 + t * t)


def classify(v: float, ztol: float, inertia: P) -> None:
    if v > ztol:
        inertia[0] = inertia[0] + 1
    elif v < 0.0 - ztol:
        inertia[1] = inertia[1] + 1
    else:
        inertia[2] = inertia[2] + 1


def swap_entries(a: V, p: int, q: int) -> None:
    if p != q:
        t: float = a[p]
        a[p] = a[q]
        a[q] = t


def interchange(a: V, p: int, q: int, k: int, n: int) -> None:
    if p != q:
        for j in range(k, n):
            swap_entries(a, p * n + j, q * n + j)
        for i in range(k, n):
            swap_entries(a, i * n + p, i * n + q)


def ldl_factor(a: V, piv: P, n: int, ztol: float, inertia: P) -> bool:
    alpha: float = 0.6403882032022076
    inertia[0] = 0
    inertia[1] = 0
    inertia[2] = 0
    k: int = 0
    while k < n:
        akk: float = absf(a[k * n + k])
        imax: int = -1
        colmax: float = -1.0
        for i in range(k + 1, n):
            v: float = absf(a[i * n + k])
            if v > colmax:
                colmax = v
                imax = i
        if imax < 0:
            colmax = 0.0
        if not (maxf(akk, colmax) > ztol):
            classify(0.0, ztol, inertia)
            for i in range(k + 1, n):
                a[i * n + k] = 0.0
            piv[k] = k
            k = k + 1
            continue
        kp: int = k
        kstep: int = 1
        if not (akk > ztol and akk >= alpha * colmax):
            rowmax: float = 0.0
            for j in range(k, n):
                if j != imax:
                    rowmax = maxf(rowmax, absf(a[imax * n + j]))
            amm: float = absf(a[imax * n + imax])
            if akk > ztol and akk * rowmax >= alpha * (colmax * colmax):
                kp = k
            elif amm > ztol and amm >= alpha * rowmax:
                kp = imax
            else:
                kp = imax
                kstep = 2
        if kstep == 1:
            interchange(a, k, kp, k, n)
            d: float = a[k * n + k]
            classify(d, ztol, inertia)
            for i in range(k + 1, n):
                a[i * n + k] = a[i * n + k] / d
            for i in range(k + 1, n):
                for j in range(k + 1, n):
                    a[i * n + j] = a[i * n + j] - a[i * n + k] * a[k * n + j]
            piv[k] = kp
            k = k + 1
        else:
            interchange(a, k + 1, kp, k, n)
            p: float = a[k * n + k]
            q: float = a[(k + 1) * n + k]
            s: float = a[(k + 1) * n + k + 1]
            det: float = p * s - q * q
            if not (fin(det) and det != 0.0):
                return False
            mm: float = 0.5 * (p + s)
            hh: float = 0.5 * (p - s)
            rr: float = hypot2(hh, q)
            classify(mm + rr, ztol, inertia)
            classify(mm - rr, ztol, inertia)
            for i in range(k + 2, n):
                x0: float = a[i * n + k]
                y0: float = a[i * n + k + 1]
                a[i * n + k] = (x0 * s - y0 * q) / det
                a[i * n + k + 1] = (y0 * p - x0 * q) / det
            for i in range(k + 2, n):
                for j in range(k + 2, n):
                    a[i * n + j] = a[i * n + j] - (a[i * n + k] * a[k * n + j] + a[i * n + k + 1] * a[(k + 1) * n + j])
            piv[k] = -1 - kp
            piv[k + 1] = -1 - kp
            k = k + 2
    for i in range(n * n):
        if not fin(a[i]):
            return False
    return True


def ldl_solve(f: V, piv: P, x: V, n: int, ztol: float) -> None:
    k: int = 0
    while k < n:
        p: int = piv[k]
        if p >= 0:
            swap_entries(x, k, p)
            v: float = x[k]
            for i in range(k + 1, n):
                x[i] = x[i] - f[i * n + k] * v
            d: float = f[k * n + k]
            if absf(d) > ztol:
                x[k] = v / d
            else:
                x[k] = 0.0
            k = k + 1
        else:
            kp: int = -1 - p
            swap_entries(x, k + 1, kp)
            u: float = x[k]
            for i in range(k + 2, n):
                x[i] = x[i] - f[i * n + k] * u
            w: float = x[k + 1]
            for i in range(k + 2, n):
                x[i] = x[i] - f[i * n + k + 1] * w
            a: float = f[k * n + k]
            b: float = f[(k + 1) * n + k]
            s: float = f[(k + 1) * n + k + 1]
            det: float = a * s - b * b
            x[k] = (s * u - b * w) / det
            x[k + 1] = (a * w - b * u) / det
            k = k + 2
    k = n - 1
    while k >= 0:
        p2: int = piv[k]
        if p2 >= 0:
            t: float = 0.0
            for i in range(k + 1, n):
                t = t + f[i * n + k] * x[i]
            x[k] = x[k] - t
            swap_entries(x, k, p2)
            k = k - 1
        else:
            t1: float = 0.0
            for i in range(k + 1, n):
                t1 = t1 + f[i * n + k] * x[i]
            t0: float = 0.0
            for i in range(k + 1, n):
                t0 = t0 + f[i * n + k - 1] * x[i]
            x[k] = x[k] - t1
            x[k - 1] = x[k - 1] - t0
            swap_entries(x, k, -1 - p2)
            k = k - 2


def code_index(e: int) -> int:
    if e > 0:
        return e - 1
    return -1 - e


def code_sign(e: int) -> float:
    if e > 0:
        return 1.0
    return -1.0


def slack(cm: V, b: V, x: V, i: int, nv: int) -> float:
    return dot(cm, i * nv, x, 0, nv) - b[i]


def tol_of(b: V, i: int) -> float:
    return 1.0e-12 * (1.0 + absf(b[i]))


def loose_tol(cm: V, b: V, x: V, i: int, nv: int) -> float:
    s: float = 0.0
    for k in range(nv):
        s = s + absf(cm[i * nv + k] * x[k])
    return 1.0e-9 * ((1.0 + absf(b[i])) + s)


def project(qm: V, upto: int, nv: int, v: V, w: V, coef: V) -> None:
    for j in range(nv):
        w[j] = v[j]
    for k in range(upto):
        coef[k] = 0.0
    for sweep in range(2):
        for k in range(upto):
            cf: float = dot(qm, k * nv, w, 0, nv)
            for j in range(nv):
                w[j] = w[j] - cf * qm[k * nv + j]
            coef[k] = coef[k] + cf


def mgs(mm: V, q: int, nv: int, qm: V, rm: V) -> bool:
    w: V = zeros(nv)
    coef: V = zeros(nv + 1)
    row: V = zeros(nv)
    for k in range(q):
        for j in range(nv):
            row[j] = mm[k * nv + j]
        project(qm, k, nv, row, w, coef)
        h: float = sqrt(dot(w, 0, w, 0, nv))
        scale: float = sqrt(dot(mm, k * nv, mm, k * nv, nv))
        if not (h > 1.0e-13 * scale):
            return False
        for j in range(nv):
            qm[k * nv + j] = w[j] * (1.0 / h)
        rm[k * q + k] = h
        for j in range(k):
            rm[j * q + k] = coef[j]
    return True


def rsolve(rm: V, q: int, x: V) -> None:
    i: int = q - 1
    while i >= 0:
        s: float = 0.0
        for k in range(i + 1, q):
            s = s + rm[i * q + k] * x[k]
        x[i] = (x[i] - s) / rm[i * q + i]
        i = i - 1


def rtsolve(rm: V, q: int, y: V) -> None:
    for i in range(q):
        s: float = 0.0
        for k in range(i):
            s = s + rm[k * q + i] * y[k]
        y[i] = (y[i] - s) / rm[i * q + i]


def gather(vv: V, act: P, q: int, nv: int, mm: V) -> None:
    for k in range(q):
        e: int = act[k]
        i: int = code_index(e)
        sg: float = code_sign(e)
        for j in range(nv):
            mm[k * nv + j] = sg * vv[i * nv + j]


def directions(l: V, vv: V, act: P, q: int, e: int, nv: int, z: V, rr: V) -> float:
    mm: V = zeros((q + 1) * nv)
    qm: V = zeros((q + 1) * nv)
    rm: V = zeros((q + 1) * (q + 1))
    v: V = zeros(nv)
    w: V = zeros(nv)
    i: int = code_index(e)
    sg: float = code_sign(e)
    for j in range(nv):
        v[j] = sg * vv[i * nv + j]
    gather(vv, act, q, nv, mm)
    if not mgs(mm, q, nv, qm, rm):
        return -1.0
    project(qm, q, nv, v, w, rr)
    rsolve(rm, q, rr)
    ww: float = dot(w, 0, w, 0, nv)
    if not (sqrt(ww) > 1.0e-10 * sqrt(dot(v, 0, v, 0, nv))):
        for j in range(nv):
            z[j] = 0.0
        return 0.0
    upper_t_solve(l, w, z, nv)
    return ww


def add_con(l: V, vv: V, cm: V, b: V, x: V, act: P, u: V, qs: P, e: int, meq: int, nv: int, left: int) -> int:
    z: V = zeros(nv)
    rr: V = zeros(nv + 1)
    up: float = 0.0
    budget: int = left
    while True:
        if budget <= 0:
            return -1
        q: int = qs[0]
        i: int = code_index(e)
        s: float = code_sign(e) * slack(cm, b, x, i, nv)
        zn: float = directions(l, vv, act, q, e, nv, z, rr)
        if zn < 0.0:
            return -1
        t1: float = INF
        pos: int = -1
        for k in range(q):
            if code_index(act[k]) >= meq and rr[k] > 0.0 and u[k] / rr[k] < t1:
                t1 = u[k] / rr[k]
                pos = k
        t2: float = INF
        if zn > 0.0:
            t2 = (0.0 - s) / zn
        t: float = minf(t1, t2)
        if not (s < 0.0 - tol_of(b, i)):
            if up > 0.0 or (i < meq and zn > 0.0):
                act[q] = e
                u[q] = up
                qs[0] = q + 1
            return 0
        if not fin(t):
            if up == 0.0 and not (0.0 - s > loose_tol(cm, b, x, i, nv)):
                return 2
            return 1
        if zn > 0.0:
            for j in range(nv):
                x[j] = x[j] + t * z[j]
        for k in range(q):
            nu: float = u[k] - t * rr[k]
            if code_index(act[k]) >= meq and nu < 0.0:
                nu = 0.0
            u[k] = nu
        if t1 < t2:
            for k in range(pos, q - 1):
                act[k] = act[k + 1]
                u[k] = u[k + 1]
            qs[0] = q - 1
            up = up + t
            budget = budget - 1
        else:
            act[q] = e
            u[q] = up + t
            qs[0] = q + 1
            return 0


def is_active(act: P, q: int, i: int) -> bool:
    for k in range(q):
        if code_index(act[k]) == i:
            return True
    return False


def refine(l: V, cm: V, b: V, qm: V, rm: V, act: P, q: int, nv: int, x: V) -> None:
    y: V = zeros(q)
    t: V = zeros(nv)
    dx: V = zeros(nv)
    for p in range(2):
        for j in range(q):
            e: int = act[j]
            y[j] = (0.0 - code_sign(e)) * slack(cm, b, x, code_index(e), nv)
        rtsolve(rm, q, y)
        mat_t_vec(qm, y, q, nv, t)
        upper_t_solve(l, t, dx, nv)
        ok: bool = True
        for j in range(nv):
            if not fin(x[j] + dx[j]):
                ok = False
        if not ok:
            return
        for j in range(nv):
            x[j] = x[j] + dx[j]


def polish(l: V, vv: V, cm: V, b: V, x: V, act: P, q: int, nv: int) -> None:
    if q == 0:
        return
    mm: V = zeros(q * nv)
    qm: V = zeros(q * nv)
    rm: V = zeros(q * q)
    gather(vv, act, q, nv, mm)
    if mgs(mm, q, nv, qm, rm):
        refine(l, cm, b, qm, rm, act, q, nv, x)


def qp_solve(h: V, g: V, cm: V, b: V, nv: int, mc: int, meq: int, maxit: int, x: V, lam: V) -> int:
    l: V = zeros(nv * nv)
    if not chol(h, l, nv):
        return -1
    vv: V = zeros(mc * nv + 1)
    row: V = zeros(nv)
    tv: V = zeros(nv)
    for i in range(mc):
        for j in range(nv):
            row[j] = cm[i * nv + j]
        lower_solve(l, row, tv, nv)
        for j in range(nv):
            vv[i * nv + j] = tv[j]
    lower_solve(l, g, tv, nv)
    upper_t_solve(l, tv, x, nv)
    for j in range(nv):
        x[j] = x[j] * -1.0
    act: P = izeros(nv + 2)
    u: V = zeros(nv + 2)
    qs: P = izeros(1)
    skip: P = izeros(mc + 1)
    status: int = 0
    left: int = maxit
    for i in range(meq):
        s0: float = slack(cm, b, x, i, nv)
        e: int = i + 1
        if s0 > 0.0:
            e = -1 - i
        st: int = add_con(l, vv, cm, b, x, act, u, qs, e, meq, nv, left)
        if st < 0:
            return -1
        if st == 1:
            status = 1
        elif absf(slack(cm, b, x, i, nv)) > 100.0 * loose_tol(cm, b, x, i, nv):
            status = 1
        if status == 1:
            break
        left = left - 1
    left = maxit
    while status == 0:
        if left <= 0:
            return -1
        p: int = -1
        worst: float = 0.0
        for i in range(meq, mc):
            s1: float = slack(cm, b, x, i, nv)
            if s1 < 0.0 - tol_of(b, i) and (not is_active(act, qs[0], i)) and skip[i] == 0:
                nrm: float = maxf(sqrt(dot(cm, i * nv, cm, i * nv, nv)), 1.0e-300)
                if s1 / nrm < worst:
                    worst = s1 / nrm
                    p = i
        if p < 0:
            break
        st2: int = add_con(l, vv, cm, b, x, act, u, qs, p + 1, meq, nv, left)
        if st2 < 0:
            return -1
        if st2 == 1:
            status = 1
        elif st2 == 2:
            skip[p] = 1
        else:
            for i in range(mc):
                skip[i] = 0
        left = left - 1
    if status == 0:
        polish(l, vv, cm, b, x, act, qs[0], nv)
    for i in range(mc):
        lam[i] = 0.0
    for k in range(qs[0]):
        lam[code_index(act[k])] = code_sign(act[k]) * u[k]
    for j in range(nv):
        if not fin(x[j]):
            return -1
    if status == 0:
        for i in range(mc):
            s2: float = slack(cm, b, x, i, nv)
            tl: float = 100.0 * loose_tol(cm, b, x, i, nv)
            if i < meq:
                if absf(s2) > tl:
                    return -1
            elif s2 < 0.0 - tl:
                return -1
    return status


def evaluate(prob: int, x: V, g: V, c: V, jm: V) -> float:
    grad(prob, x, g)
    cons(prob, x, c)
    jac(prob, x, jm)
    return obj(prob, x)


def violation(c: V, meq: int, m: int) -> float:
    s: float = 0.0
    for i in range(m):
        if i < meq:
            s = s + absf(c[i])
        else:
            s = s + maxf(0.0, 0.0 - c[i])
    return s


def armijo(phi: float, refm: float, a: float, dd: float) -> bool:
    return fin(phi) and not (phi > (refm + 1.0e-4 * (a * dd)) + 2.220446049250313e-15 * (1.0 + absf(refm)))


def qp_rows(n: int, m: int, x: V, c: V, jm: V, lo: V, hi: V, nv: int, cm: V, b: V) -> int:
    row: int = 0
    for i in range(m):
        for j in range(nv):
            cm[i * nv + j] = 0.0
        for j in range(n):
            cm[i * nv + j] = jm[i * n + j]
        b[i] = 0.0 - c[i]
        row = row + 1
    for i in range(n):
        if fin(lo[i]):
            for j in range(nv):
                cm[row * nv + j] = 0.0
            cm[row * nv + i] = 1.0
            b[row] = lo[i] - x[i]
            row = row + 1
    for i in range(n):
        if fin(hi[i]):
            for j in range(nv):
                cm[row * nv + j] = 0.0
            cm[row * nv + i] = -1.0
            b[row] = x[i] - hi[i]
            row = row + 1
    return row


def subproblem(prob: int, x: V, g: V, c: V, jm: V, bm: V, sf: float, lo: V, hi: V, nu: float, lamprev: V, d: V, lamq: V, out: V) -> int:
    n: int = dims(prob, 0)
    meq: int = dims(prob, 1)
    mi: int = dims(prob, 2)
    m: int = meq + mi
    cm: V = zeros((m + 2 * n) * n + 1)
    b: V = zeros(m + 2 * n + 1)
    mc: int = qp_rows(n, m, x, c, jm, lo, hi, n, cm, b)
    gs: V = zeros(n)
    for j in range(n):
        gs[j] = g[j] * sf
    st: int = qp_solve(bm, gs, cm, b, n, mc, meq, 50 * (n + (mc + 4)), d, lamq)
    if st < 0:
        return -1
    out[0] = 0.0
    if st == 0:
        return 0
    return elastic(prob, x, c, jm, bm, gs, lo, hi, nu, lamprev, d, lamq, out)


def elastic(prob: int, x: V, c: V, jm: V, bm: V, gs: V, lo: V, hi: V, nu: float, lamprev: V, d: V, lamq: V, out: V) -> int:
    n: int = dims(prob, 0)
    meq: int = dims(prob, 1)
    mi: int = dims(prob, 2)
    m: int = meq + mi
    nv: int = n + (meq + (meq + mi))
    ne: int = nv - n
    cap2: int = m + 2 * n + ne
    cm: V = zeros(cap2 * nv + 1)
    b: V = zeros(cap2 + 1)
    row: int = qp_rows(n, m, x, c, jm, lo, hi, nv, cm, b)
    for i in range(m):
        if i < meq:
            cm[i * nv + n + i] = -1.0
            cm[i * nv + n + meq + i] = 1.0
        else:
            cm[i * nv + n + meq + i] = 1.0
    for k in range(ne):
        for j in range(nv):
            cm[(row + k) * nv + j] = 0.0
        cm[(row + k) * nv + n + k] = 1.0
        b[row + k] = 0.0
    mc: int = row + ne
    rho: float = maxf(100.0, 10.0 * maxf(nu, norm_inf(lamprev, m)))
    h: V = zeros(nv * nv)
    for i in range(nv):
        for j in range(nv):
            if i < n and j < n:
                h[i * nv + j] = bm[i * n + j]
            elif i == j:
                h[i * nv + j] = 1.0e-8 * rho
    ge: V = zeros(nv)
    for i in range(nv):
        if i < n:
            ge[i] = gs[i]
        else:
            ge[i] = rho
    xe: V = zeros(nv)
    st: int = qp_solve(h, ge, cm, b, nv, mc, meq, 50 * (nv + (mc + 4)), xe, lamq)
    if st != 0 and st != 2:
        return -1
    for j in range(n):
        d[j] = xe[j]
    viol: float = violation(c, meq, m)
    ratio: float = 0.0
    if viol > 0.0:
        lin: V = zeros(m)
        for i in range(m):
            lin[i] = c[i] + dot(jm, i * n, d, 0, n)
        ratio = minf(1.0, violation(lin, meq, m) / viol)
    out[0] = maxf(ratio, 1.0e-300)
    return 0


def merit(sf: float, f: float, c: V, meq: int, m: int, nu: float) -> float:
    return sf * f + nu * violation(c, meq, m)


def trial_x(x: V, d: V, a: float, lo: V, hi: V, xt: V, n: int) -> None:
    for i in range(n):
        xt[i] = minf(hi[i], maxf(lo[i], x[i] + a * d[i]))


def bfgs(bm: V, s: V, y0: V, n: int, fresh: bool) -> None:
    sy0: float = dot(s, 0, y0, 0, n)
    yy: float = dot(y0, 0, y0, 0, n)
    if fresh and sy0 > 0.0 and yy > 0.0:
        for i in range(n * n):
            bm[i] = 0.0
        for i in range(n):
            bm[i * n + i] = yy / sy0
    bs: V = zeros(n)
    for i in range(n):
        bs[i] = dot(bm, i * n, s, 0, n)
    sbs: float = dot(s, 0, bs, 0, n)
    if not (sbs > 0.0 and fin(sbs)):
        return
    theta: float = 1.0
    if not (sy0 >= 0.2 * sbs):
        theta = 0.8 * sbs / (sbs - sy0)
    y: V = zeros(n)
    for i in range(n):
        y[i] = (1.0 - theta) * bs[i] + y0[i] * theta
    sy: float = dot(s, 0, y, 0, n)
    if not (sy > 1.0e-14 * sbs and fin(sy)):
        return
    for i in range(n):
        for j in range(n):
            bm[i * n + j] = bm[i * n + j] + (y[i] * y[j] / sy - bs[i] * bs[j] / sbs)


def sqp(prob: int, x: V, tol: float, maxit: int, res: V) -> int:
    n: int = dims(prob, 0)
    meq: int = dims(prob, 1)
    m: int = meq + dims(prob, 2)
    lo: V = zeros(n)
    hi: V = zeros(n)
    x0: V = zeros(n)
    setup(prob, lo, hi, x0)
    for i in range(n):
        x[i] = minf(hi[i], maxf(lo[i], x0[i]))
    g: V = zeros(n)
    c: V = zeros(m + 1)
    jm: V = zeros(m * n + 1)
    f: float = evaluate(prob, x, g, c, jm)
    sf: float = obj_scale(norm_inf(g, n))
    bm: V = zeros(n * n)
    for i in range(n):
        bm[i * n + i] = 1.0
    lam: V = zeros(m + 1)
    zl: V = zeros(n)
    zu: V = zeros(n)
    zlq: V = zeros(n)
    zuq: V = zeros(n)
    nu: float = 0.0
    stall: int = 0
    flat: int = 0
    fresh: bool = True
    eye: bool = True
    k: int = 0
    d: V = zeros(n)
    ds: V = zeros(n)
    lamq: V = zeros(3 * m + 2 * n + 1)
    out: V = zeros(1)
    xt: V = zeros(n)
    gt: V = zeros(n)
    ct: V = zeros(m + 1)
    jt: V = zeros(m * n + 1)
    csh: V = zeros(m + 1)
    lc: V = zeros(m + 1)
    kk: V = zeros(3)
    s: V = zeros(n)
    y: V = zeros(n)
    l1: V = zeros(n)
    l2: V = zeros(n)
    done: bool = False
    while not done and k < maxit and stall < 8 and flat < 3:
        if subproblem(prob, x, g, c, jm, bm, sf, lo, hi, nu, lam, d, lamq, out) < 0:
            if eye:
                break
            for i in range(n * n):
                bm[i] = 0.0
            for i in range(n):
                bm[i * n + i] = 1.0
            eye = True
            fresh = True
            continue
        delta: float = out[0]
        for i in range(m):
            lc[i] = lamq[i]
        for i in range(n):
            zlq[i] = 0.0
            zuq[i] = 0.0
        pos: int = m
        for i in range(n):
            if fin(lo[i]):
                zlq[i] = lamq[pos]
                pos = pos + 1
        for i in range(n):
            if fin(hi[i]):
                zuq[i] = lamq[pos]
                pos = pos + 1
        kkt(prob, x, c, g, sf, jm, lc, zlq, zuq, lo, hi, kk)
        l1s: float = (l1norm(lc, 0, m) + (l1norm(zlq, 0, n) + l1norm(zuq, 0, n))) / sf
        if delta == 0.0 and certified(kk[0], kk[1] / sf, kk[2] / sf, l1s, m + n, tol, sf):
            for i in range(m):
                lam[i] = lc[i]
            copyv(zl, zlq, n)
            copyv(zu, zuq, n)
            done = True
            continue
        gd: float = sf * dot(g, 0, d, 0, n)
        viol: float = violation(c, meq, m)
        need: float = 1.1 * norm_inf(lc, m) + 1.0e-6
        base: float = maxf(need, 0.5 * (nu + need))
        room: float = (1.0 - delta) * viol
        nu = base
        if room > 0.0 and not (gd - base * room < -0.5 * (base * room)):
            cand: float = maxf(base, 2.0 * gd / room)
            if fin(cand):
                nu = minf(cand, maxf(1.0e20, 10.0 * base))
        dd: float = minf(gd - ((1.0 - delta) * viol) * nu, -1.0e-300)
        refm: float = merit(sf, f, c, meq, m, nu)
        trial_x(x, d, 1.0, lo, hi, xt, n)
        ft: float = evaluate(prob, xt, gt, ct, jt)
        accepted: bool = armijo(merit(sf, ft, ct, meq, m, nu), refm, 1.0, dd)
        if not accepted:
            for i in range(m):
                csh[i] = ct[i] - dot(jm, i * n, d, 0, n)
            if subproblem(prob, x, g, csh, jm, bm, sf, lo, hi, nu, lam, ds, lamq, out) == 0 and not (out[0] > 0.0):
                trial_x(x, ds, 1.0, lo, hi, xt, n)
                ft = evaluate(prob, xt, gt, ct, jt)
                accepted = armijo(merit(sf, ft, ct, meq, m, nu), refm, 1.0, dd)
        a: float = 0.5
        left: int = 40
        while not accepted and left > 0:
            trial_x(x, d, a, lo, hi, xt, n)
            ft = evaluate(prob, xt, gt, ct, jt)
            phi: float = merit(sf, ft, ct, meq, m, nu)
            if armijo(phi, refm, a, dd):
                accepted = True
            else:
                den: float = 2.0 * ((phi - refm) - a * dd)
                aq: float = 0.5 * a
                if den > 0.0:
                    aq = (0.0 - dd) * (a * a) / den
                a = maxf(0.1 * a, minf(0.5 * a, aq))
                left = left - 1
        if not accepted:
            break
        for i in range(m):
            lam[i] = lc[i]
        copyv(zl, zlq, n)
        copyv(zu, zuq, n)
        mat_t_vec(jt, lc, m, n, l1)
        mat_t_vec(jm, lc, m, n, l2)
        for i in range(n):
            s[i] = xt[i] - x[i]
            y[i] = (gt[i] * sf - l1[i]) - (g[i] * sf - l2[i])
        isflat: bool = not (norm_inf(s, n) > 1.0e-13 * (1.0 + norm_inf(x, n)))
        if isflat:
            for i in range(n * n):
                bm[i] = 0.0
            for i in range(n):
                bm[i * n + i] = 1.0
            flat = flat + 1
        else:
            bfgs(bm, s, y, n, fresh)
            flat = 0
        eye = isflat
        if delta > 0.999999:
            stall = stall + 1
        else:
            stall = 0
        fresh = False
        copyv(x, xt, n)
        copyv(g, gt, n)
        copyv(c, ct, m)
        copyv(jm, jt, m * n)
        f = ft
        k = k + 1
    for i in range(m):
        lam[i] = lam[i] / sf
    for i in range(n):
        zl[i] = zl[i] / sf
        zu[i] = zu[i] / sf
    kkt(prob, x, c, g, 1.0, jm, lam, zl, zu, lo, hi, kk)
    if kk[0] > tol:
        return -1
    res[0] = f
    return k


def is_fixed(lo: V, hi: V, i: int) -> bool:
    l: float = lo[i]
    u: float = hi[i]
    if fin(l) and fin(u):
        m: float = 0.5 * l + 0.5 * u
        return (not (l < m)) or (not (m < u))
    if fin(l):
        return l == 1.7976931348623157e308
    if fin(u):
        return u == -1.7976931348623157e308
    return False


def blo(lo: V, hi: V, i: int) -> float:
    if is_fixed(lo, hi, i):
        return -INF
    return lo[i]


def bhi(lo: V, hi: V, i: int) -> float:
    if is_fixed(lo, hi, i):
        return INF
    return hi[i]


def push_into(lo: V, hi: V, x: V, out: V, n: int) -> None:
    for i in range(n):
        l: float = lo[i]
        u: float = hi[i]
        w: float = u - l
        v: float = x[i]
        pl: float = 0.0
        if fin(l):
            pl = minf(0.01 * maxf(1.0, absf(l)), 0.01 * w)
        pu: float = 0.0
        if fin(u):
            pu = minf(0.01 * maxf(1.0, absf(u)), 0.01 * w)
        big: float = 1.7976931348623157e308
        lp: float = l + pl
        if not (fin(lp) and l < lp):
            if fin(u):
                lp = 0.5 * l + 0.5 * u
            else:
                lp = 0.5 * l + 0.5 * big
        up: float = u - pu
        if not (fin(up) and up < u):
            if fin(l):
                up = 0.5 * l + 0.5 * u
            else:
                up = 0.5 * (0.0 - big) + 0.5 * u
        a: float = v
        if fin(l):
            a = maxf(v, lp)
        b: float = a
        if fin(u):
            b = minf(a, up)
        if not is_fixed(lo, hi, i):
            out[i] = b
        elif fin(l):
            out[i] = l
        else:
            out[i] = u


def init_s(c: V, meq: int, mi: int, s: V) -> None:
    for j in range(mi):
        v: float = c[meq + j]
        s[j] = maxf(v, 0.01 * maxf(1.0, absf(v)))


def theta(c: V, s: V, meq: int, m: int) -> float:
    t: float = 0.0
    for i in range(m):
        if i < meq:
            t = t + absf(c[i])
        else:
            t = t + absf(c[i] - s[i - meq])
    return t


def theta_inf(c: V, s: V, meq: int, m: int) -> float:
    t: float = 0.0
    for i in range(m):
        if i < meq:
            t = maxf(t, absf(c[i]))
        else:
            t = maxf(t, absf(c[i] - s[i - meq]))
    return t


def phi(lo: V, hi: V, x: V, s: V, n: int, mi: int, sf: float, f: float, mu: float) -> float:
    acc: float = 0.0
    for i in range(n):
        l: float = blo(lo, hi, i)
        u: float = bhi(lo, hi, i)
        a: float = 0.0
        if fin(l):
            a = log(x[i] - l)
        b: float = 0.0
        if fin(u):
            b = log(u - x[i])
        acc = acc + (a + b)
    for j in range(mi):
        acc = acc + log(s[j])
    return sf * f - mu * acc


def dphi(lo: V, hi: V, x: V, s: V, g: V, dx: V, ds: V, n: int, mi: int, sf: float, mu: float) -> float:
    acc: float = 0.0
    for i in range(n):
        l: float = blo(lo, hi, i)
        u: float = bhi(lo, hi, i)
        a: float = 0.0
        if fin(l):
            a = (0.0 - dx[i]) / (x[i] - l)
        b: float = 0.0
        if fin(u):
            b = dx[i] / (u - x[i])
        acc = acc + (a + b)
    for j in range(mi):
        acc = acc - ds[j] / s[j]
    return sf * dot(g, 0, dx, 0, n) + mu * acc


def sigma_x(lo: V, hi: V, x: V, zl: V, zu: V, i: int) -> float:
    l: float = blo(lo, hi, i)
    u: float = bhi(lo, hi, i)
    a: float = 0.0
    if fin(l):
        a = zl[i] / (x[i] - l)
    b: float = 0.0
    if fin(u):
        b = zu[i] / (u - x[i])
    return a + b


def grad_lag(g: V, jm: V, y: V, sf: float, m: int, n: int, out: V) -> None:
    t: V = zeros(n)
    mat_t_vec(jm, y, m, n, t)
    for i in range(n):
        out[i] = g[i] * sf - t[i]


def fd_hessian(prob: int, x: V, sf: float, y: V, g: V, jm: V, lo: V, hi: V, h: V) -> None:
    n: int = dims(prob, 0)
    m: int = dims(prob, 1) + dims(prob, 2)
    l0: V = zeros(n)
    lp: V = zeros(n)
    xs: V = zeros(n)
    gp: V = zeros(n)
    jp: V = zeros(m * n + 1)
    grad_lag(g, jm, y, sf, m, n, l0)
    skip: P = izeros(n)
    for j in range(n):
        xj: float = x[j]
        st: float = 1.4901161193847656e-08 * maxf(absf(xj), 1.0)
        xp: float = xj
        if not (xj + st > hi[j]):
            xp = xj + st
        elif not (xj - st < lo[j]):
            xp = xj - st
        elif hi[j] - xj > xj - lo[j]:
            xp = xj + 0.5 * (hi[j] - xj)
        elif xj - lo[j] > 0.0:
            xp = xj - 0.5 * (xj - lo[j])
        d: float = xp - xj
        if not (absf(d) > 0.0):
            skip[j] = 1
            for i in range(n):
                h[i * n + j] = 0.0
            continue
        copyv(xs, x, n)
        xs[j] = xp
        grad(prob, xs, gp)
        jac(prob, xs, jp)
        grad_lag(gp, jp, y, sf, m, n, lp)
        for i in range(n):
            h[i * n + j] = (lp[i] - l0[i]) / d
    for j in range(n):
        if skip[j] == 1:
            for i in range(n):
                h[j * n + i] = 0.0
                h[i * n + j] = 0.0
    for i in range(n):
        for j in range(i):
            v: float = 0.5 * (h[i * n + j] + h[j * n + i])
            h[i * n + j] = v
            h[j * n + i] = v


def fill_k(lo: V, hi: V, x: V, zl: V, zu: V, w: V, jm: V, n: int, m: int, kb: V) -> None:
    nn: int = n + m
    for i in range(nn * nn):
        kb[i] = 0.0
    for i in range(n):
        for j in range(n):
            if is_fixed(lo, hi, i) or is_fixed(lo, hi, j):
                if i == j:
                    kb[i * nn + j] = 1.0
            else:
                extra: float = 0.0
                if i == j:
                    extra = sigma_x(lo, hi, x, zl, zu, i)
                kb[i * nn + j] = w[i * n + j] + extra
    for r in range(m):
        for j in range(n):
            v: float = jm[r * n + j]
            if is_fixed(lo, hi, j):
                v = 0.0
            kb[(n + r) * nn + j] = v
            kb[j * nn + n + r] = v


def try_factor(lo: V, hi: V, s: V, vm: V, kb: V, n: int, meq: int, m: int, dw: float, dc: float, f: V, piv: P, sc: V) -> int:
    nn: int = n + m
    for i in range(nn * nn):
        f[i] = kb[i]
    for i in range(nn):
        if i < n:
            if not is_fixed(lo, hi, i):
                f[i * nn + i] = f[i * nn + i] + dw
        elif i < n + meq:
            f[i * nn + i] = 0.0
        else:
            j: int = i - (n + meq)
            f[i * nn + i] = -1.0 / (vm[j] / s[j] + dw)
    for i in range(nn):
        mx: float = 0.0
        for j in range(nn):
            mx = maxf(mx, absf(f[i * nn + j]))
        if mx > 0.0:
            sc[i] = 1.0 / sqrt(mx)
        else:
            sc[i] = 1.0
    for i in range(nn):
        for j in range(nn):
            f[i * nn + j] = (sc[i] * sc[j]) * f[i * nn + j]
    for i in range(n, nn):
        f[i * nn + i] = f[i * nn + i] - dc
    inertia: P = izeros(3)
    if not ldl_factor(f, piv, nn, 1.0e-13, inertia):
        return -1
    if inertia[0] == n and inertia[1] == m:
        return 0
    if inertia[2] > 0:
        return 2
    return 1


def correct(lo: V, hi: V, s: V, vm: V, kb: V, n: int, meq: int, m: int, mu: float, dlast: float, f: V, piv: P, sc: V, out: V) -> bool:
    dc0: float = 1.0e-8 * sqrt(sqrt(mu))
    dw: float = 1.0e-4
    if dlast != 0.0:
        dw = maxf(1.0e-20, dlast / 3.0)
    dc: float = dc0
    st: int = try_factor(lo, hi, s, vm, kb, n, meq, m, 0.0, 0.0, f, piv, sc)
    if st == 0:
        out[0] = 0.0
        out[1] = 0.0
        return True
    if st == 1:
        dc = 0.0
    k: int = 0
    while True:
        if dw > 1.0e40 or k > 80:
            return False
        nxt: float = dw * 8.0
        if dlast == 0.0:
            nxt = dw * 100.0
        st = try_factor(lo, hi, s, vm, kb, n, meq, m, dw, dc, f, piv, sc)
        if st < 0:
            dc = maxf(dc, 1.0e-8)
            dw = nxt
        elif st == 0:
            out[0] = dw
            out[1] = dc
            return True
        elif st == 2 and dc < 1.0e-2:
            dc = maxf(1.0e-8, 10.0 * dc)
        else:
            dw = nxt
        k = k + 1


def direction(prob: int, lo: V, hi: V, x: V, s: V, c: V, g: V, jm: V, y: V, zl: V, zu: V, vm: V, w: V, sf: float, mu: float, dlast: float, restore: bool, dx: V, ds: V, dy: V, dzl: V, dzu: V, dv: V, out: V) -> bool:
    n: int = dims(prob, 0)
    meq: int = dims(prob, 1)
    mi: int = dims(prob, 2)
    m: int = meq + mi
    nn: int = n + m
    yy: V = zeros(m + 1)
    zzl: V = zeros(n)
    zzu: V = zeros(n)
    vv: V = zeros(mi + 1)
    if restore:
        for i in range(n):
            l: float = blo(lo, hi, i)
            u: float = bhi(lo, hi, i)
            if fin(l):
                zzl[i] = mu / (x[i] - l)
            if fin(u):
                zzu[i] = mu / (u - x[i])
        for j in range(mi):
            vv[j] = mu / s[j]
    else:
        copyv(yy, y, m)
        copyv(zzl, zl, n)
        copyv(zzu, zu, n)
        copyv(vv, vm, mi)
    kb: V = zeros(nn * nn)
    fill_k(lo, hi, x, zzl, zzu, w, jm, n, m, kb)
    rxv: V = zeros(n)
    if not restore:
        grad_lag(g, jm, yy, sf, m, n, rxv)
    for i in range(n):
        l2: float = blo(lo, hi, i)
        u2: float = bhi(lo, hi, i)
        bb: float = 0.0
        if fin(l2):
            bb = (0.0 - mu) / (x[i] - l2)
        if fin(u2):
            bb = bb + mu / (u2 - x[i])
        rxv[i] = rxv[i] + bb
    fm: V = zeros(nn * nn)
    piv: P = izeros(nn)
    sc: V = zeros(nn)
    shifts: V = zeros(2)
    if not correct(lo, hi, s, vv, kb, n, meq, m, mu, dlast, fm, piv, sc, shifts):
        return False
    dw: float = shifts[0]
    rhs: V = zeros(nn)
    for i in range(nn):
        if i < n:
            if is_fixed(lo, hi, i):
                rhs[i] = 0.0
            else:
                rhs[i] = 0.0 - rxv[i]
        elif i < n + meq:
            rhs[i] = 0.0 - c[i - n]
        else:
            j: int = i - (n + meq)
            rs: float = yy[meq + j] - mu / s[j]
            rhs[i] = (0.0 - (c[meq + j] - s[j])) - rs / (vv[j] / s[j] + dw)
    for i in range(nn):
        rhs[i] = sc[i] * rhs[i]
    ldl_solve(fm, piv, rhs, nn, 1.0e-13)
    for i in range(nn):
        rhs[i] = sc[i] * rhs[i]
        if not fin(rhs[i]):
            return False
    for i in range(n):
        dx[i] = rhs[i]
    for i in range(m):
        dy[i] = rhs[n + i] * -1.0
    for j in range(mi):
        rs2: float = yy[meq + j] - mu / s[j]
        ds[j] = (rhs[n + meq + j] - rs2) / (vv[j] / s[j] + dw)
    for i in range(n):
        l3: float = blo(lo, hi, i)
        u3: float = bhi(lo, hi, i)
        dzl[i] = 0.0
        dzu[i] = 0.0
        if fin(l3):
            gap: float = x[i] - l3
            dzl[i] = (mu / gap - zzl[i]) + zzl[i] * (0.0 - dx[i]) / gap
        if fin(u3):
            gap2: float = u3 - x[i]
            dzu[i] = (mu / gap2 - zzu[i]) + zzu[i] * dx[i] / gap2
    for j in range(mi):
        dv[j] = (mu / s[j] - vv[j]) - vv[j] * ds[j] / s[j]
    out[0] = dw
    return True


def ftb(v: V, dv: V, tau: float, n: int, a: float) -> float:
    r: float = a
    for i in range(n):
        if dv[i] < 0.0:
            r = minf(r, (0.0 - tau) * v[i] / dv[i])
    return r


def ftb_x(lo: V, hi: V, x: V, dx: V, tau: float, n: int, a: float) -> float:
    r: float = a
    for i in range(n):
        l: float = blo(lo, hi, i)
        u: float = bhi(lo, hi, i)
        d: float = dx[i]
        if fin(l) and d < 0.0:
            r = minf(r, tau * (x[i] - l) / (0.0 - d))
        if fin(u) and d > 0.0:
            r = minf(r, tau * (u - x[i]) / d)
    return r


def pow_pos(x: float, p: float) -> float:
    if x > 0.0:
        return exp(p * log(x))
    return 0.0


def filter_ok(ft: V, fp: V, nf: int, th: float, ph: float) -> bool:
    for i in range(nf):
        if not (th < ft[i]) and not (ph < fp[i]):
            return False
    return True


def clip_z(z: V, gap: float, mu: float, i: int) -> None:
    if fin(gap):
        z[i] = maxf(minf(z[i], 1.0e10 * mu / gap), mu / (1.0e10 * gap))
    else:
        z[i] = 0.0


def barrier_error(lo: V, hi: V, x: V, s: V, c: V, g: V, jm: V, y: V, zl: V, zu: V, vm: V, n: int, meq: int, m: int, sf: float, mu: float) -> float:
    gl: V = zeros(n)
    grad_lag(g, jm, y, sf, m, n, gl)
    st: float = 0.0
    cen: float = 0.0
    for i in range(n):
        a: float = zl[i]
        b: float = zu[i]
        if is_fixed(lo, hi, i):
            a = maxf(0.0, gl[i])
            b = maxf(0.0, (-1.0) * gl[i])
        st = maxf(st, absf((gl[i] - a) + b))
        l: float = blo(lo, hi, i)
        u: float = bhi(lo, hi, i)
        if fin(l):
            cen = maxf(cen, absf((x[i] - l) * a - mu))
        if fin(u):
            cen = maxf(cen, absf((u - x[i]) * b - mu))
    sv: float = 0.0
    for j in range(m - meq):
        sv = maxf(sv, maxf(absf(y[meq + j] - vm[j]), absf(s[j] * vm[j] - mu)))
    return maxf(maxf(st, sv), maxf(cen, theta_inf(c, s, meq, m)))


def kkt_now(prob: int, lo: V, hi: V, x: V, c: V, g: V, jm: V, y: V, zl: V, zu: V, sf: float, out: V) -> None:
    n: int = dims(prob, 0)
    meq: int = dims(prob, 1)
    m: int = meq + dims(prob, 2)
    gl: V = zeros(n)
    grad_lag(g, jm, y, sf, m, n, gl)
    yk: V = zeros(m + 1)
    a: V = zeros(n)
    b: V = zeros(n)
    for i in range(m):
        if i < meq:
            yk[i] = y[i]
        else:
            yk[i] = maxf(0.0, y[i])
    for i in range(n):
        a[i] = zl[i]
        b[i] = zu[i]
        if is_fixed(lo, hi, i):
            a[i] = maxf(0.0, gl[i])
            b[i] = maxf(0.0, (-1.0) * gl[i])
    kkt(prob, x, c, g, sf, jm, yk, a, b, lo, hi, out)
    out[3] = (l1norm(yk, 0, meq) + l1norm(yk, meq, m - meq)) + (l1norm(a, 0, n) + l1norm(b, 0, n))


def new_duals(lo: V, hi: V, x: V, s: V, y: V, zl: V, zu: V, vm: V, dy: V, dzl: V, dzu: V, dv: V, n: int, m: int, mi: int, a: float, az: float, mu: float) -> None:
    for i in range(m):
        y[i] = y[i] + a * dy[i]
    for i in range(n):
        zl[i] = zl[i] + az * dzl[i]
        zu[i] = zu[i] + az * dzu[i]
        l: float = blo(lo, hi, i)
        u: float = bhi(lo, hi, i)
        gl: float = INF
        if fin(l):
            gl = x[i] - l
        gu: float = INF
        if fin(u):
            gu = u - x[i]
        clip_z(zl, gl, mu, i)
        clip_z(zu, gu, mu, i)
    for j in range(mi):
        vm[j] = vm[j] + az * dv[j]
        clip_z(vm, s[j], mu, j)


def primal_duals(lo: V, hi: V, x: V, s: V, zl: V, zu: V, vm: V, n: int, mi: int, mu: float) -> None:
    for i in range(n):
        l: float = blo(lo, hi, i)
        u: float = bhi(lo, hi, i)
        zl[i] = 0.0
        zu[i] = 0.0
        if fin(l):
            zl[i] = mu / (x[i] - l)
        if fin(u):
            zu[i] = mu / (u - x[i])
    for j in range(mi):
        vm[j] = mu / s[j]


def ipm(prob: int, x: V, tol: float, maxit: int, res: V) -> int:
    n: int = dims(prob, 0)
    meq: int = dims(prob, 1)
    mi: int = dims(prob, 2)
    m: int = meq + mi
    lo: V = zeros(n)
    hi: V = zeros(n)
    x0: V = zeros(n)
    setup(prob, lo, hi, x0)
    push_into(lo, hi, x0, x, n)
    s: V = zeros(mi + 1)
    c: V = zeros(m + 1)
    g: V = zeros(n)
    jm: V = zeros(m * n + 1)
    cons(prob, x, c)
    init_s(c, meq, mi, s)
    f: float = evaluate(prob, x, g, c, jm)
    th: float = theta(c, s, meq, m)
    sf: float = obj_scale(norm_inf(g, n))
    tmax: float = 1.0e4 * maxf(1.0, th)
    tmin: float = 1.0e-4 * maxf(1.0, th)
    y: V = zeros(m + 1)
    zl: V = zeros(n)
    zu: V = zeros(n)
    vm: V = zeros(mi + 1)
    for i in range(n):
        if fin(blo(lo, hi, i)):
            zl[i] = 1.0
        if fin(bhi(lo, hi, i)):
            zu[i] = 1.0
    for j in range(mi):
        vm[j] = 1.0
    mu: float = 0.1
    ft: V = zeros(maxit + 512)
    fp: V = zeros(maxit + 512)
    nf: int = 0
    dlast: float = 0.0
    k: int = 0
    w: V = zeros(n * n)
    dx: V = zeros(n)
    ds: V = zeros(mi + 1)
    dy: V = zeros(m + 1)
    dzl: V = zeros(n)
    dzu: V = zeros(n)
    dv: V = zeros(mi + 1)
    out: V = zeros(1)
    xt: V = zeros(n)
    st: V = zeros(mi + 1)
    ct: V = zeros(m + 1)
    kk: V = zeros(4)
    failed: bool = False
    while True:
        kkt_now(prob, lo, hi, x, c, g, jm, y, zl, zu, sf, kk)
        if certified(kk[0], kk[1] / sf, kk[2] / sf, kk[3] / sf, m + n, tol, sf) or k >= maxit:
            break
        kstart: int = k
        mumin: float = (0.1 * tol) * minf(1.0, sf)
        cnt: int = 0
        while cnt <= 40 and mu > mumin and not (barrier_error(lo, hi, x, s, c, g, jm, y, zl, zu, vm, n, meq, m, sf, mu) > 10.0 * mu):
            mu = maxf(mumin, minf(0.2 * mu, mu * sqrt(mu)))
            nf = 0
            cnt = cnt + 1
        fd_hessian(prob, x, sf, y, g, jm, lo, hi, w)
        restore: bool = False
        if not direction(prob, lo, hi, x, s, c, g, jm, y, zl, zu, vm, w, sf, mu, dlast, False, dx, ds, dy, dzl, dzu, dv, out):
            restore = True
        else:
            dw: float = out[0]
            tau: float = maxf(0.995, 1.0 - mu)
            amax: float = ftb(s, ds, tau, mi, ftb_x(lo, hi, x, dx, tau, n, 1.0))
            th0: float = theta(c, s, meq, m)
            ph0: float = phi(lo, hi, x, s, n, mi, sf, f, mu)
            gd: float = dphi(lo, hi, x, s, g, dx, ds, n, mi, sf, mu)
            amin: float = 0.05 * 1.0e-5
            if gd < 0.0:
                amin = 0.05 * minf(1.0e-5, minf(1.0e-8 * th0 / (0.0 - gd), pow_pos(th0, 1.1) / pow_pos(0.0 - gd, 2.3)))
            a: float = amax
            found: bool = False
            augment: bool = False
            ftrial: float = 0.0
            while not found and a > amin and a > 1.0e-16:
                for i in range(n):
                    xt[i] = x[i] + a * dx[i]
                for j in range(mi):
                    st[j] = s[j] + a * ds[j]
                ftrial = obj(prob, xt)
                cons(prob, xt, ct)
                tht: float = theta(ct, st, meq, m)
                pht: float = phi(lo, hi, xt, st, n, mi, sf, ftrial, mu)
                if fin(pht) and fin(tht) and not (tht > tmax) and filter_ok(ft, fp, nf, tht, pht):
                    sw: bool = gd < 0.0 and a * pow_pos(0.0 - gd, 2.3) > pow_pos(th0, 1.1) and not (th0 > tmin)
                    if sw:
                        found = not (pht > ph0 + 1.0e-8 * (a * gd))
                    else:
                        found = not (tht > (1.0 - 1.0e-5) * th0) or not (pht > ph0 - 1.0e-8 * th0)
                    augment = not sw
                if not found:
                    a = 0.5 * a
            if not found:
                restore = True
            else:
                az: float = ftb(vm, dv, tau, mi, ftb(zu, dzu, tau, n, ftb(zl, dzl, tau, n, 1.0)))
                copyv(x, xt, n)
                copyv(s, st, mi)
                f = evaluate(prob, x, g, c, jm)
                new_duals(lo, hi, x, s, y, zl, zu, vm, dy, dzl, dzu, dv, n, m, mi, a, az, mu)
                if augment:
                    ft[nf] = (1.0 - 1.0e-5) * th0
                    fp[nf] = ph0 - 1.0e-8 * th0
                    nf = nf + 1
                dlast = dw
                k = k + 1
        if restore:
            thr: float = theta(c, s, meq, m)
            push_into(lo, hi, x, xt, n)
            copyv(x, xt, n)
            cons(prob, x, c)
            init_s(c, meq, mi, s)
            f = evaluate(prob, x, g, c, jm)
            rk: int = 1
            ok: bool = False
            while not ok:
                thc: float = theta(c, s, meq, m)
                if rk > 1 and (not (thc > tol) or (not (thc > 0.9 * thr) and filter_ok(ft, fp, nf, thc, phi(lo, hi, x, s, n, mi, sf, f, mu)))):
                    primal_duals(lo, hi, x, s, zl, zu, vm, n, mi, mu)
                    ok = True
                    continue
                if rk > 200 or k >= maxit:
                    failed = True
                    break
                for i in range(n * n):
                    w[i] = 0.0
                for i in range(n):
                    w[i * n + i] = maxf(1.0e-8, sqrt(mu))
                mur: float = maxf(mu, theta_inf(c, s, meq, m))
                if not direction(prob, lo, hi, x, s, c, g, jm, y, zl, zu, vm, w, sf, mur, dlast, True, dx, ds, dy, dzl, dzu, dv, out):
                    failed = True
                    break
                tau2: float = maxf(0.995, 1.0 - mu)
                a2: float = ftb(s, ds, tau2, mi, ftb_x(lo, hi, x, dx, tau2, n, 1.0))
                got: bool = False
                while not got and a2 > 1.0e-12:
                    for i in range(n):
                        xt[i] = x[i] + a2 * dx[i]
                    for j in range(mi):
                        st[j] = s[j] + a2 * ds[j]
                    cons(prob, xt, ct)
                    tht2: float = theta(ct, st, meq, m)
                    if fin(tht2) and vfin(st, mi) and not (tht2 > (1.0 - 1.0e-4 * a2) * thc):
                        got = True
                    else:
                        a2 = 0.5 * a2
                if not got:
                    failed = True
                    break
                copyv(x, xt, n)
                copyv(s, st, mi)
                f = evaluate(prob, x, g, c, jm)
                new_duals(lo, hi, x, s, y, zl, zu, vm, dy, dzl, dzu, dv, n, m, mi, 0.0, 0.0, mu)
                k = k + 1
                rk = rk + 1
            if failed:
                break
        if k == kstart:
            k = k + 1
    if failed:
        return -1
    gl: V = zeros(n)
    grad_lag(g, jm, y, sf, m, n, gl)
    for i in range(n):
        if is_fixed(lo, hi, i):
            zl[i] = maxf(0.0, gl[i])
            zu[i] = maxf(0.0, (-1.0) * gl[i])
    for i in range(m):
        if i < meq:
            y[i] = y[i] / sf
        else:
            y[i] = maxf(0.0, y[i]) / sf
    for i in range(n):
        zl[i] = zl[i] / sf
        zu[i] = zu[i] / sf
    kkt(prob, x, c, g, 1.0, jm, y, zl, zu, lo, hi, kk)
    if kk[0] > tol:
        return -1
    res[0] = f
    return k


def hash_word(v: int, h: int) -> int:
    q: int = v
    r: int = h
    for b in range(4):
        r = ((r ^ (q & 255)) * 16777619) % 4294967296
        q = q >> 8
    return r


def quantize(v: float) -> int:
    t: float = v * 1.0e6
    if t < 0.0:
        return int(t - 0.5)
    return int(t + 0.5)


def solve_all(first: int, last: int, out: V, info: P) -> int:
    pos: int = 0
    iters: int = 0
    res: V = zeros(1)
    for prob in range(first, last + 1):
        n: int = dims(prob, 0)
        xa: V = zeros(n)
        ka: int = sqp(prob, xa, 1.0e-8, 300, res)
        if ka < 0:
            return -1
        for i in range(n):
            out[pos] = xa[i]
            pos = pos + 1
        out[pos] = res[0]
        pos = pos + 1
        xb: V = zeros(n)
        kb: int = ipm(prob, xb, 1.0e-8, 300, res)
        if kb < 0:
            return -1
        for i in range(n):
            out[pos] = xb[i]
            pos = pos + 1
        out[pos] = res[0]
        pos = pos + 1
        iters = iters + ka + kb
    info[0] = iters
    return pos


def run(work: int, out: V, info: P) -> int:
    first: int = 0
    last: int = 8
    reps: int = 200
    if work == 1:
        first = 9
        last = 9
        reps = 10
    if work == 2:
        first = 10
        last = 10
        reps = 10
    cnt: int = 0
    for r in range(reps):
        cnt = solve_all(first, last, out, info)
        if cnt < 0:
            return -1
    return cnt


def main() -> None:
    names = ["hs", "ctrl", "pack"]
    if len(sys.argv) != 2 or sys.argv[1] not in names:
        die("usage: baseline.py hs|ctrl|pack")
    info: P = izeros(2)
    out: V = zeros(256)
    start = time.perf_counter_ns()
    cnt = run(names.index(sys.argv[1]), out, info)
    ns = time.perf_counter_ns() - start
    if cnt < 0:
        die("solver failure")
    h: int = 2166136261
    for i in range(cnt):
        h = hash_word(quantize(out[i]), h)
    print(f"CHECK {h} {int(info[0])} {ns}")


if __name__ == "__main__":
    main()
