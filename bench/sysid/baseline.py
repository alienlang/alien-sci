"""System ID comparison arm (NumPy storage, dot products and dense products).

The scalar control flow also specifies the C, Rust, Go and JS arms: Householder
QR, one-sided Jacobi SVD, real Francis double shifts, exact DMD, thresholded
ridge regression, and the two balanced realization algorithms. No estimator
calls a reference package that performs work outside the timed window.
"""
import math
import sys
import time

import numpy as np

i = int
f = float
b = bool
v = w = np.ndarray
u = int


def alloc(n: i) -> v:
    return np.zeros(n, dtype=np.float64)


def fl(x: i) -> f:
    return float(x)


def trunc(x: f) -> i:
    return int(x)


def dot(a: v, o: i, z: v, p: i, n: i) -> f:
    return float(np.dot(a[o:o+n], z[p:p+n]))


def rotate(a: w, p: i, q: i, n: i, c: f, s: f) -> None:
    x, y = a[p:p+n].copy(), a[q:q+n].copy()
    a[p:p+n], a[q:q+n] = c*x-s*y, s*x+c*y


def axpy(a: w, p: i, z: v, q: i, n: i, s: f) -> None:
    a[p:p+n] += s*z[q:q+n]


def trans(a: v, rows: i, cols: i) -> v:
    return a.reshape(rows, cols).T.copy().ravel()


def mm(a: v, z: v, rows: i, inner: i, cols: i) -> v:
    return (a.reshape(rows, inner) @ z.reshape(inner, cols)).ravel()


def lcg(x: u) -> u:
    return (1664525*x + 1013904223) & 0xffffffff


def jhash(h: u, q: i) -> u:
    return (h*65599 + q) & 2147483647


def need(ok: b) -> None:
    if not ok:
        raise ArithmeticError("invalid benchmark factorization")


# The portable core starts here. i/f/u are signed indices, binary64, and uint32,
# respectively. v is read-only and w is a mutable packed binary64 buffer.

def noise(n: i, seed: u, scale: f) -> v:
    a: v = alloc(n)
    x: u = seed
    for k in range(n):
        x = lcg(x)
        a[k] = scale*(fl(x >> 8)/8388608.0 - 1.0)
    return a


def digest(a: v, count: i, seed: u) -> u:
    h: u = seed
    for k in range(count):
        z: f = 100000.0*a[k]
        q: i = trunc(z + (-0.500001 if z < 0.0 else 0.500001))
        h = jhash(h, q)
    return h


def thin_qr(a: v, rows: i, cols: i, q: w, r: w) -> None:
    z: v = trans(a, rows, cols)
    h: v = alloc(rows*cols)
    for j in range(cols):
        off: i = j*rows
        nn: f = math.sqrt(dot(z, off+j, z, off+j, rows-j))
        if nn != 0.0:
            sign: f = -1.0 if z[off+j] >= 0.0 else 1.0
            for k in range(j, rows):
                h[off+k] = z[off+k]
            h[off+j] -= sign*nn
            scale: f = math.sqrt(dot(h, off+j, h, off+j, rows-j))
            for k in range(j, rows):
                h[off+k] /= scale
            for k in range(j, cols):
                p: i = k*rows+j
                x: f = -2.0*dot(z, p, h, off+j, rows-j)
                axpy(z, p, h, off+j, rows-j, x)
        for k in range(j, cols):
            r[j*cols+k] = z[k*rows+j]
    for j in range(cols):
        for k in range(rows):
            z[j*rows+k] = 1.0 if k == j else 0.0
        for k in range(j, -1, -1):
            p: i = j*rows+k
            t: i = k*rows+k
            x: f = -2.0*dot(z, p, h, t, rows-k)
            axpy(z, p, h, t, rows-k, x)
        for k in range(rows):
            q[k*cols+j] = z[j*rows+k]


def jacobi(a: v, rows: i, cols: i, u0: w, s0: w, vt: w) -> None:
    z: v = trans(a, rows, cols)
    v0: v = alloc(cols*cols)
    sig: v = alloc(cols)
    for p in range(cols):
        v0[p*(cols+1)] = 1.0
    for _sweep in range(60):
        moved: b = False
        for p in range(cols):
            for q in range(p+1, cols):
                pp: i = p*rows
                qq: i = q*rows
                aa: f = dot(z, pp, z, pp, rows)
                bb: f = dot(z, qq, z, qq, rows)
                cross: f = dot(z, pp, z, qq, rows)
                if abs(cross) > 1.0e-15*(math.sqrt(aa)*math.sqrt(bb)):
                    tau: f = (bb-aa)/(2.0*cross)
                    t: f = (1.0 if tau >= 0.0 else -1.0)/(abs(tau)+math.sqrt(1.0+tau*tau))
                    c: f = 1.0/math.sqrt(1.0+t*t)
                    k: f = c*t
                    rotate(z, pp, qq, rows, c, k)
                    rotate(v0, p*cols, q*cols, cols, c, k)
                    moved = True
        if not moved:
            break
    for j in range(cols):
        sig[j] = math.sqrt(dot(z, j*rows, z, j*rows, rows))
    for j in range(cols):
        p: i = 0
        for k in range(1, cols):
            if sig[k] > sig[p]:
                p = k
        ss: f = sig[p]
        s0[j] = ss
        sig[p] = -1.0
        for k in range(rows):
            u0[k*cols+j] = z[p*rows+k]/ss if ss > 0.0 else 0.0
        for k in range(cols):
            vt[j*cols+k] = v0[p*cols+k]


def svd(a: v, rows: i, cols: i, u0: w, s0: w, vt: w) -> None:
    if rows < cols:
        at: v = trans(a, rows, cols)
        v2: v = alloc(rows*cols)
        ut: v = alloc(rows*rows)
        svd(at, cols, rows, v2, s0, ut)
        for j in range(rows):
            for k in range(cols):
                vt[j*cols+k] = v2[k*rows+j]
            for k in range(rows):
                u0[j*rows+k] = ut[k*rows+j]
    elif rows > 2*cols:
        q: v = alloc(rows*cols)
        r: v = alloc(cols*cols)
        z: v = alloc(cols*cols)
        thin_qr(a, rows, cols, q, r)
        jacobi(r, cols, cols, z, s0, vt)
        mul: v = mm(q, z, rows, cols, cols)
        for j in range(rows*cols):
            u0[j] = mul[j]
    else:
        jacobi(a, rows, cols, u0, s0, vt)


def least(a: v, y: v, rows: i, cols: i, rhs: i) -> v:
    k: i = min(rows, cols)
    q: v = alloc(rows*k)
    sig: v = alloc(k)
    vt: v = alloc(k*cols)
    svd(a, rows, cols, q, sig, vt)
    qt: v = trans(q, rows, k)
    z: v = mm(qt, y, k, rows, rhs)
    for j in range(k):
        for p in range(cols):
            vt[j*cols+p] = vt[j*cols+p]/sig[j] if sig[j] > 1.0e-13*sig[0] else 0.0
    vv: v = trans(vt, k, cols)
    return mm(vv, z, cols, k, rhs)


def sim_house(h: w, z: v, n: i, beg: i, size: i, top: i, left: i, end: i) -> None:
    for c in range(left, end+1):
        d: f = 0.0
        for j in range(size):
            d += z[j]*h[(beg+j)*n+c]
        for j in range(size):
            h[(beg+j)*n+c] -= (2.0*d)*z[j]
    for r in range(top, end+1):
        off: i = r*n+beg
        d: f = 2.0*dot(h, off, z, 0, size)
        axpy(h, off, z, 0, size, -d)


def norm_house(z: w, count: i) -> b:
    p: f = math.sqrt(dot(z, 0, z, 0, count))
    if p == 0.0:
        return False
    z[0] += p if z[0] >= 0.0 else -p
    v0: f = math.sqrt(dot(z, 0, z, 0, count))
    for j in range(count):
        z[j] /= v0
    return True


def poles(a: v, n: i, re: w, im: w) -> None:
    h: v = alloc(n*n)
    z: v = alloc(n)
    peak: f = 0.0
    for j in range(n*n):
        peak = max(peak, abs(a[j]))
    for j in range(n*n):
        h[j] = a[j]/peak
    for k in range(n-2):
        off: i = k+1
        for j in range(n-off):
            z[j] = h[(off+j)*n+k]
        if norm_house(z, n-off):
            sim_house(h, z, n, off, n-off, 0, k, n-1)
        for j in range(k+2, n):
            h[j*n+k] = 0.0
    k0: i = n-1
    ticks: i = 0
    while k0 >= 0:
        j0: i = k0
        while j0 > 0:
            x: f = abs(h[j0*n+j0-1])
            s: f = abs(h[j0*n+j0])+abs(h[(j0-1)*n+j0-1])
            if x <= 2.220446049250313e-16*(s if s > 0.0 else 1.0):
                break
            j0 -= 1
        if k0 == j0:
            re[k0] = peak*h[k0*n+k0]
            k0 -= 1
            ticks = 0
        elif k0 == j0+1:
            xa: f = h[j0*n+j0]
            xb: f = h[j0*n+k0]
            xc: f = h[k0*n+j0]
            xd: f = h[k0*n+k0]
            h0: f = 0.5*(xa+xd)
            h1: f = 0.5*(xa-xd)
            disc: f = h1*h1+xb*xc
            if disc < 0.0:
                re[j0] = peak*h0
                re[k0] = peak*h0
                im[j0] = peak*math.sqrt(-disc)
                im[k0] = -im[j0]
            else:
                dd: f = math.sqrt(disc)
                re[j0] = peak*(h0+dd)
                re[k0] = peak*(h0-dd)
            k0 -= 2
            ticks = 0
        else:
            ticks += 1
            need(ticks < 40*n)
            tail: i = k0-1
            s: f = h[tail*n+tail]+h[k0*n+k0]
            p: f = h[tail*n+tail]*h[k0*n+k0]-h[tail*n+k0]*h[k0*n+tail]
            if ticks % 10 == 0:
                shift: f = abs(h[k0*n+tail])+abs(h[tail*n+tail-1])
                center: f = h[k0*n+k0]+0.75*shift
                s = 2.0*center
                p = center*center+0.4375*shift*shift
            a0: f = h[j0*n+j0]
            a1: f = h[(j0+1)*n+j0]
            z[0] = a0*(a0-s)+p+h[j0*n+j0+1]*a1
            z[1] = a1*(a0+h[(j0+1)*n+j0+1]-s)
            z[2] = a1*h[(j0+2)*n+j0+1]
            for j in range(j0, k0):
                width: i = min(3, k0-j+1)
                if j > j0:
                    for g in range(width):
                        z[g] = h[(j+g)*n+j-1]
                if norm_house(z, width):
                    sim_house(h, z, n, j, width, j0, j if j == j0 else j-1, k0)
                if j > j0:
                    for g in range(1, width):
                        h[(j+g)*n+j-1] = 0.0


def spatial(g: v, a: v, re: v, im: v, n: i, rank: i, pr: w, pi: w) -> None:
    for j in range(rank):
        if im[j] >= 0.0:
            w0: i = rank if im[j] == 0.0 else 2*rank
            sh: v = alloc(w0*w0)
            q: v = alloc(w0*w0)
            sv: v = alloc(w0)
            vt: v = alloc(w0*w0)
            for p in range(w0):
                for k in range(w0):
                    x: f = 0.0
                    if p//rank == k//rank:
                        x = a[(p % rank)*rank+k % rank]
                        if p == k:
                            x -= re[j]
                    elif p % rank == k % rank:
                        x = im[j] if p < rank else -im[j]
                    sh[p*w0+k] = x
            svd(sh, w0, w0, q, sv, vt)
            need(sv[w0-1] < 5.0e-12)
            last: i = (w0-1)*w0
            peak: f = 0.0
            for p in range(n):
                pr[p*rank+j] = dot(g, p*rank, vt, last, rank)
                if im[j] > 0.0:
                    pi[p*rank+j] = dot(g, p*rank, vt, last+rank, rank)
                peak = max(peak, max(abs(pr[p*rank+j]), abs(pi[p*rank+j])))
            need(peak > 0.0)
            norm: f = 0.0
            for p in range(n):
                a0: f = pr[p*rank+j]/peak
                b0: f = pi[p*rank+j]/peak
                norm += a0*a0+b0*b0
            root: f = math.sqrt(norm)
            for p in range(n):
                pr[p*rank+j] = (pr[p*rank+j]/peak)/root
                pi[p*rank+j] = (pi[p*rank+j]/peak)/root
                if im[j] > 0.0:
                    pr[p*rank+j+1] = pr[p*rank+j]
                    pi[p*rank+j+1] = -pi[p*rank+j]


def exact_dmd(x: v, y: v, n: i, samples: i, rank: i) -> v:
    qu: v = alloc(n*n)
    sv: v = alloc(n)
    vt: v = alloc(n*samples)
    svd(x, n, samples, qu, sv, vt)
    ub: v = alloc(rank*n)
    vb: v = alloc(rank*samples)
    for j in range(rank):
        for k in range(n):
            ub[j*n+k] = qu[k*n+j]
        for k in range(samples):
            vb[j*samples+k] = vt[j*samples+k]/sv[j]
    vbt: v = trans(vb, rank, samples)
    g: v = mm(y, vbt, n, samples, rank)
    a: v = mm(ub, g, rank, n, rank)
    re: v = alloc(rank)
    im: v = alloc(rank)
    poles(a, rank, re, im)
    pr: v = alloc(n*rank)
    pi: v = alloc(n*rank)
    spatial(g, a, re, im, n, rank, pr, pi)
    design: v = alloc(n*rank)
    b0: v = alloc(n)
    for p in range(n):
        b0[p] = x[p*samples]
        for j in range(rank):
            if im[j] > 0.0:
                design[p*rank+j] = 2.0*pr[p*rank+j]
                design[p*rank+j+1] = -2.0*pi[p*rank+j]
            elif im[j] == 0.0:
                design[p*rank+j] = pr[p*rank+j]
    amp: v = least(design, b0, n, rank, 1)
    tr: v = alloc(rank*samples)
    ti: v = alloc(rank*samples)
    for j in range(rank):
        rr: f = amp[j-1] if im[j] < 0.0 else amp[j]
        ii: f = 0.0
        if im[j] != 0.0:
            ii = amp[j+1] if im[j] > 0.0 else -amp[j]
        zr: f = 1.0
        zi: f = 0.0
        for t in range(samples):
            tr[j*samples+t] = rr*zr-ii*zi
            ti[j*samples+t] = rr*zi+ii*zr
            r1: f = zr*re[j]-zi*im[j]
            zi = zr*im[j]+zi*re[j]
            zr = r1
    out: v = mm(pr, tr, n, rank, samples)
    outi: v = mm(pi, ti, n, rank, samples)
    for j in range(n*samples):
        out[j] -= outi[j]
    return out


def dmd_work() -> u:
    p: v = arr(0.984375, 0.125, 0.875, 0.4375, 0.625, 0.75, 0.25, 0.9375, -0.3125, 0.9375, -0.6875, 0.6875)
    tape: v = alloc(2412)
    for j in range(6):
        x: f = 1.0
        y: f = 0.25
        a: f = p[2*j]
        b0: f = p[2*j+1]
        for t in range(201):
            tape[402*j+t] = x
            tape[402*j+201+t] = y
            x1: f = a*x-b0*y
            y = b0*x+a*y
            x = x1
    x0: v = alloc(12800)
    y0: v = alloc(12800)
    for r in range(64):
        j: i = r % 12
        k: i = (7*r+5) % 12
        w0: f = fl(7*r % 9-4)/16.0
        for t in range(200):
            x0[r*200+t] = tape[201*j+t]+w0*tape[201*k+t]
            y0[r*200+t] = tape[201*j+t+1]+w0*tape[201*k+t+1]
    z: v = exact_dmd(x0, y0, 64, 200, 12)
    return digest(z, 12800, 0)


def terms(x: v, a: w, rows: i) -> None:
    for r in range(rows):
        a[r*35] = 1.0
        g: i = 1
        for p in range(3):
            a[r*35+g] = x[3*r+p]
            g += 1
        for p in range(3):
            for q in range(p, 3):
                a[r*35+g] = x[3*r+q]*x[3*r+p]
                g += 1
        for p in range(3):
            for q in range(p, 3):
                for j in range(q, 3):
                    a[r*35+g] = (x[3*r+j]*x[3*r+q])*x[3*r+p]
                    g += 1
        for p in range(3):
            for q in range(p, 3):
                for j in range(q, 3):
                    for k in range(j, 3):
                        a[r*35+g] = ((x[3*r+k]*x[3*r+j])*x[3*r+q])*x[3*r+p]
                        g += 1


def restricted(a: v, y: v, active: v, rows: i, cols: i, width: i, ridge: f) -> v:
    n: i = rows+width if ridge > 0.0 else rows
    q: v = alloc(n*width)
    z: v = alloc(n)
    out: v = alloc(cols)
    if width == 0:
        return out
    for r in range(rows):
        z[r] = y[r]
        for j in range(width):
            q[r*width+j] = a[r*cols+trunc(active[j])]
    if ridge > 0.0:
        for j in range(width):
            q[(rows+j)*width+j] = math.sqrt(ridge)
    c: v = least(q, z, n, width, 1)
    for j in range(width):
        out[trunc(active[j])] = c[j]
    return out


def stlsq(a: v, y: v, rows: i, cols: i, rhs: i) -> v:
    out: v = alloc(cols*rhs)
    for j in range(rhs):
        active: v = alloc(cols)
        z: v = alloc(rows)
        for r in range(rows):
            z[r] = y[r*rhs+j]
        for k in range(cols):
            active[k] = fl(k)
        width: i = cols
        for t in range(15):
            b0: v = restricted(a, z, active, rows, cols, width, 0.00001)
            next0: i = 0
            for k in range(cols):
                if abs(b0[k]) >= 0.1:
                    active[next0] = fl(k)
                    next0 += 1
            if width == next0 or t == 14:
                width = next0
                break
            width = next0
        fit: v = restricted(a, z, active, rows, cols, width, 0.0)
        for k in range(cols):
            out[k*rhs+j] = fit[k]
    return out


def sindy_work() -> u:
    x: v = noise(12000, 192, 2.0)
    a: v = alloc(140000)
    y: v = alloc(12000)
    for r in range(4000):
        p: f = x[3*r]
        q: f = x[3*r+1]
        z: f = x[3*r+2]
        y[3*r] = 10.0*(q-p)
        y[3*r+1] = p*(28.0-z)-q
        y[3*r+2] = p*q-2.6666666666666665*z
    terms(x, a, 4000)
    beta: v = stlsq(a, y, 4000, 35, 3)
    return digest(beta, 105, 0)


def sim(a: v, b0: v, c: v, d: v, u0: v, steps: i) -> v:
    out: v = alloc(steps*2)
    x: v = alloc(4)
    z: v = alloc(4)
    for k in range(steps):
        for j in range(2):
            out[k*2+j] = dot(c, j*4, x, 0, 4)+dot(d, j*2, u0, k*2, 2)
        for j in range(4):
            z[j] = dot(a, j*4, x, 0, 4)+dot(b0, j*2, u0, k*2, 2)
        for j in range(4):
            x[j] = z[j]
    return out


def markov(a: v, b0: v, c: v, d: v, steps: i) -> v:
    g: v = alloc(4*steps)
    x: v = alloc(8)
    for j in range(4):
        g[j] = d[j]
    for j in range(8):
        x[j] = b0[j]
    for k in range(1, steps):
        h: v = mm(c, x, 2, 4, 2)
        nx: v = mm(a, x, 4, 4, 2)
        for j in range(4):
            g[4*k+j] = h[j]
        for j in range(8):
            x[j] = nx[j]
    return g


def era(g: v, a: w, b0: w, c: w, d: w) -> None:
    h: v = alloc(256)
    h1: v = alloc(256)
    for j in range(16):
        for k in range(16):
            idx: i = (1+j//2+k//2)*4+(j % 2)*2+k % 2
            h[j*16+k] = g[idx]
            h1[j*16+k] = g[idx+4]
    u0: v = alloc(256)
    vt: v = alloc(256)
    sv: v = alloc(16)
    svd(h, 16, 16, u0, sv, vt)
    ul: v = alloc(64)
    vr: v = alloc(64)
    for j in range(4):
        s: f = math.sqrt(sv[j])
        for k in range(16):
            ul[j*16+k] = u0[k*16+j]/s
            vr[k*4+j] = vt[j*16+k]/s
        for k in range(2):
            b0[j*2+k] = s*vt[j*16+k]
            c[k*4+j] = s*u0[k*16+j]
    z: v = mm(ul, h1, 4, 16, 16)
    q: v = mm(z, vr, 4, 16, 4)
    for j in range(16):
        a[j] = q[j]
    for j in range(4):
        d[j] = g[j]


def n4sid(u0: v, y0: v, a: w, b0: w, c: w, d: w) -> None:
    rows: i = 385
    reg: v = alloc(rows*48)
    fut: v = alloc(rows*16)
    past: v = alloc(rows*32)
    for r in range(rows):
        for j in range(16):
            reg[r*48+j] = u0[r*2+16+j]
            fut[r*16+j] = y0[r*2+16+j]
        for t in range(8):
            for j in range(2):
                p: i = 4*t+j
                off: i = (r+t)*2+j
                past[r*32+p] = u0[off]
                past[r*32+p+2] = y0[off]
                reg[r*48+16+p] = u0[off]
                reg[r*48+18+p] = y0[off]
    fit: v = least(reg, fut, rows, 48, 16)
    pf: v = alloc(512)
    for j in range(512):
        pf[j] = fit[256+j]
    obs: v = mm(past, pf, rows, 32, 16)
    us: v = alloc(rows*16)
    sv: v = alloc(16)
    vt: v = alloc(256)
    svd(obs, rows, 16, us, sv, vt)
    peak: f = 0.0
    for j in range(800):
        peak = max(peak, abs(u0[j]))
    need(peak > 0.0)
    ss: f = 0.0
    for j in range(800):
        z: f = u0[j]/peak
        ss += z*z
    rms: f = peak*math.sqrt(ss/800.0)
    x: v = alloc(rows*4)
    for r in range(rows):
        for j in range(4):
            x[r*4+j] = (us[r*16+j]*rms)*math.sqrt(sv[j]/sv[0])
    xx: v = alloc((rows-1)*6)
    xy: v = alloc((rows-1)*6)
    for r in range(rows-1):
        for j in range(4):
            xx[r*6+j] = x[r*4+j]
            xy[r*6+j] = x[(r+1)*4+j]
        for j in range(2):
            xx[r*6+4+j] = u0[(r+8)*2+j]
            xy[r*6+4+j] = y0[(r+8)*2+j]
    sys: v = least(xx, xy, rows-1, 6, 6)
    for j in range(4):
        for k in range(4):
            a[j*4+k] = sys[k*6+j]
        for k in range(2):
            b0[j*2+k] = sys[(k+4)*6+j]
            c[k*4+j] = sys[j*6+k+4]
    for j in range(2):
        for k in range(2):
            d[j*2+k] = sys[(k+4)*6+j+4]


def subspace_work() -> u:
    a: v = arr(0.75, -0.25, 0.0, 0.0, 0.25, 0.75, 0.0, 0.0, 0.0, 0.0, 0.5, -0.125, 0.0, 0.0, 0.125, 0.5)
    b0: v = arr(0.75, 0.125, -0.25, 0.5, 0.25, -0.125, 0.125, 0.5)
    c: v = arr(0.75, 0.125, 0.5, -0.25, 0.0, -0.5, 0.25, 0.75)
    d: v = arr(0.125, -0.125, 0.0625, 0.0)
    u0: v = noise(800, 291, 1.0)
    y: v = sim(a, b0, c, d, u0, 400)
    g: v = markov(a, b0, c, d, 31)
    ae: v = alloc(16)
    be: v = alloc(8)
    ce: v = alloc(8)
    de: v = alloc(4)
    era(g, ae, be, ce, de)
    ye: v = sim(ae, be, ce, de, u0, 400)
    n4sid(u0, y, ae, be, ce, de)
    yn: v = sim(ae, be, ce, de, u0, 400)
    return digest(yn, 800, digest(ye, 800, 0))


def arr(*vals: float) -> v:
    return np.array(vals, dtype=np.float64)


def main() -> None:
    work = {"dmd": dmd_work, "sindy": sindy_work, "subspace": subspace_work}[sys.argv[1]]
    a, b0 = work(), work()
    start = time.perf_counter_ns()
    c = work()
    stop = time.perf_counter_ns()
    need(a == b0 == c)
    print(f"CHECK {c} {(stop-start)/1_000_000:.9f}")


if __name__ == "__main__":
    main()
