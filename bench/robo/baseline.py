"""Common scalar robotics kernels for the C, Rust, Go, Node and Python arms.

F is a read-only f64 span; W is writable. The emitter translates this small
numerical subset directly, without a Python or C runtime in the native arms.
"""
from math import atan2, cos, isfinite, sin, sqrt
from typing import Sequence

F = Sequence[float]
W = memoryview


def alloc(n):
    import numpy as np
    return memoryview(np.zeros(n, dtype=np.float64))


def fail():
    raise ArithmeticError('robotics benchmark: solve did not converge to a finite pose')


def sample(i: int, j: int, scale: float) -> float:
    return float((17*j+i) % 29 - 14)*scale


def copy_lanes(src: F, a: int, dst: W, b: int, n: int) -> None:
    for j in range(n):
        dst[b+j] = src[a+j]


def pose(a: W, o: int, k: int, q: float, px: float, py: float, pz: float) -> None:
    for j in range(9):
        a[o+j] = 1.0 if j % 4 == 0 else 0.0
    a[o+9] = px
    a[o+10] = py
    a[o+11] = pz
    if k < 0:
        return
    if k < 3:
        i: int = (k+1) % 3
        j: int = (k+2) % 3
        c: float = cos(q)
        s: float = sin(q)
        a[o+3*i+i] = c
        a[o+3*j+j] = c
        a[o+3*i+j] = -s
        a[o+3*j+i] = s
    else:
        a[o+9+k-3] += q


def frames(q: F, x: W, axes: W, parent: W) -> None:
    for i in range(18):
        k: int = (5*i) % 6
        pose(x, 12*i, k, q[i], 0.08, 0.035, -0.042)
        axes[i] = float(k)
        parent[i] = -1.0 if i == 0 else float((i-1)//2)


def init_inertia(a: W) -> None:
    for i in range(18):
        b: int = 36*i
        a[b] = 0.11
        a[b+7] = 0.11072
        a[b+14] = 0.11072
        a[b+21] = 0.8
        a[b+28] = 0.8
        a[b+35] = 0.8
        a[b+11] = -0.024
        a[b+31] = -0.024
        a[b+16] = 0.024
        a[b+26] = 0.024


def mv(a: F, o: int, v: F, k: int, out: W, p: int) -> None:
    for i in range(6):
        t: float = 0.0
        for j in range(6):
            t += a[o+6*i+j]*v[k+j]
        out[p+i] = t


def motion_x(x: F, o: int, v: F, k: int, out: W, p: int) -> None:
    wx: float = v[k]
    wy: float = v[k+1]
    wz: float = v[k+2]
    px: float = x[o+9]
    py: float = x[o+10]
    pz: float = x[o+11]
    vx: float = v[k+3]-(py*wz-pz*wy)
    vy: float = v[k+4]-(pz*wx-px*wz)
    vz: float = v[k+5]-(px*wy-py*wx)
    for i in range(3):
        a: float = x[o+i]
        b: float = x[o+3+i]
        c: float = x[o+6+i]
        out[p+i] = (a*wx+b*wy)+c*wz
        out[p+3+i] = (a*vx+b*vy)+c*vz


def force_x(x: F, o: int, v: F, k: int, out: W) -> None:
    for i in range(3):
        a: float = x[o+3*i]
        b: float = x[o+3*i+1]
        c: float = x[o+3*i+2]
        out[3+i] = (a*v[k+3]+b*v[k+4])+c*v[k+5]
        out[i] = (a*v[k]+b*v[k+1])+c*v[k+2]
    out[0] += x[o+10]*out[5]-x[o+11]*out[4]
    out[1] += x[o+11]*out[3]-x[o+9]*out[5]
    out[2] += x[o+9]*out[4]-x[o+10]*out[3]


def cross_motion(v: F, k: int, b: F, out: W, p: int) -> None:
    for i in range(3):
        j: int = (i+1) % 3
        l: int = (i+2) % 3
        out[p+i] = v[k+j]*b[l]-v[k+l]*b[j]
        out[p+3+i] = (v[k+j]*b[3+l]-v[k+l]*b[3+j])+(v[k+3+j]*b[l]-v[k+3+l]*b[j])


def cross_force(v: F, k: int, b: F, out: W, p: int) -> None:
    for i in range(3):
        j: int = (i+1) % 3
        l: int = (i+2) % 3
        out[p+i] = (v[k+j]*b[l]-v[k+l]*b[j])+(v[k+3+j]*b[3+l]-v[k+3+l]*b[3+j])
        out[p+3+i] = v[k+j]*b[3+l]-v[k+l]*b[3+j]


def fold_inertia(ia: W, child: F, o: int, x: F, px: int, into: int) -> None:
    e: W = alloc(6)
    y: W = alloc(6)
    f: W = alloc(6)
    z: W = alloc(6)
    for j in range(6):
        e[j] = 1.0
        motion_x(x, px, e, 0, y, 0)
        e[j] = 0.0
        mv(child, o, y, 0, f, 0)
        force_x(x, px, f, 0, z)
        for i in range(j, 6):
            a: float = ia[into+6*i+j]+z[i]
            ia[into+6*i+j] = a
            ia[into+6*j+i] = a


def initial_pass(x: F, axes: F, parent: F, v: F, ic: F, vel: W, c: W, f: W) -> None:
    zero: W = alloc(6)
    temp: W = alloc(6)
    vj: W = alloc(6)
    mov: W = alloc(6)
    for i in range(18):
        k: int = int(axes[i])
        p: int = int(parent[i])
        o: int = 6*i
        if p >= 0:
            motion_x(x, 12*i, vel, 6*p, mov, 0)
        else:
            motion_x(x, 12*i, zero, 0, mov, 0)
        copy_lanes(mov, 0, vel, o, 6)
        vel[o+k] += v[i]
        vj[k] = v[i]
        cross_motion(vel, o, vj, c, o)
        vj[k] = 0.0
        mv(ic, 36*i, vel, o, temp, 0)
        cross_force(vel, o, temp, f, o)


def base_gravity(a: W) -> None:
    a[3] = -0.32
    a[4] = 0.67
    a[5] = 1.1


def rnea(q: F, v: F, dd: F, out: W) -> None:
    x: W = alloc(216)
    axes: W = alloc(18)
    par: W = alloc(18)
    ic: W = alloc(648)
    vel: W = alloc(108)
    c: W = alloc(108)
    f: W = alloc(108)
    a: W = alloc(108)
    g: W = alloc(6)
    tmp: W = alloc(6)
    mov: W = alloc(6)
    frames(q, x, axes, par)
    init_inertia(ic)
    initial_pass(x, axes, par, v, ic, vel, c, f)
    base_gravity(g)
    for i in range(18):
        o: int = 6*i
        p: int = int(par[i])
        k: int = int(axes[i])
        if p >= 0:
            motion_x(x, 12*i, a, 6*p, mov, 0)
        else:
            motion_x(x, 12*i, g, 0, mov, 0)
        for j in range(6):
            a[o+j] = mov[j]+c[o+j]
        a[o+k] += dd[i]
        mv(ic, 36*i, a, o, tmp, 0)
        for j in range(6):
            f[o+j] = tmp[j]+f[o+j]
    for j in range(18):
        i: int = 17-j
        p: int = int(par[i])
        o: int = 6*i
        out[i] = f[o+int(axes[i])]
        if p >= 0:
            force_x(x, 12*i, f, o, tmp)
            for k in range(6):
                f[6*p+k] += tmp[k]


def crba(q: F, out: W) -> None:
    x: W = alloc(216)
    axes: W = alloc(18)
    par: W = alloc(18)
    ic: W = alloc(648)
    cid: W = alloc(36)
    f: W = alloc(6)
    tmp: W = alloc(6)
    frames(q, x, axes, par)
    init_inertia(ic)
    for j in range(18):
        i: int = 17-j
        k: int = int(axes[i])
        copy_lanes(ic, 36*i, cid, 0, 36)
        for col in range(6):
            f[col] = cid[6*col+k]
        b: int = i
        p: int = int(par[b])
        out[18*i+i] = f[k]
        while p >= 0:
            force_x(x, 12*b, f, 0, tmp)
            copy_lanes(tmp, 0, f, 0, 6)
            out[18*i+p] = f[int(axes[p])]
            out[18*p+i] = out[18*i+p]
            b = p
            p = int(par[b])
        p = int(par[i])
        if p >= 0:
            fold_inertia(ic, cid, 0, x, 12*i, 36*p)


def aba(q: F, v: F, tau: F, out: W) -> None:
    x: W = alloc(216)
    axes: W = alloc(18)
    par: W = alloc(18)
    ia: W = alloc(648)
    vel: W = alloc(108)
    c: W = alloc(108)
    pa: W = alloc(108)
    uvec: W = alloc(108)
    pivot: W = alloc(18)
    u: W = alloc(18)
    small: W = alloc(36)
    tmp: W = alloc(6)
    ft: W = alloc(6)
    acc: W = alloc(108)
    g: W = alloc(6)
    frames(q, x, axes, par)
    init_inertia(ia)
    initial_pass(x, axes, par, v, ia, vel, c, pa)
    base_gravity(g)
    for j in range(18):
        i: int = 17-j
        p: int = int(par[i])
        k: int = int(axes[i])
        o: int = 6*i
        a: int = 36*i
        for lane in range(6):
            uvec[o+lane] = ia[a+6*lane+k]
        d: float = uvec[o+k]
        pivot[i] = d
        u[i] = tau[i]-pa[o+k]
        if not (d > 0.0):
            fail()
        if p >= 0:
            for row in range(6):
                for col in range(row, 6):
                    v0: float = ia[a+6*row+col]-(uvec[o+row]/d)*uvec[o+col]
                    small[6*row+col] = v0
                    small[6*col+row] = v0
            mv(small, 0, c, o, tmp, 0)
            for lane in range(6):
                tmp[lane] = (pa[o+lane]+tmp[lane])+uvec[o+lane]*(u[i]/d)
            force_x(x, 12*i, tmp, 0, ft)
            for lane in range(6):
                pa[6*p+lane] += ft[lane]
            fold_inertia(ia, small, 0, x, 12*i, 36*p)
    for i in range(18):
        p: int = int(par[i])
        k: int = int(axes[i])
        o: int = 6*i
        if p >= 0:
            motion_x(x, 12*i, acc, 6*p, tmp, 0)
        else:
            motion_x(x, 12*i, g, 0, tmp, 0)
        dot: float = 0.0
        for j in range(6):
            acc[o+j] = tmp[j]+c[o+j]
            dot += uvec[o+j]*acc[o+j]
        out[i] = (u[i]-dot)/pivot[i]
        acc[o+k] += out[i]


def stage(q: F, v: F, a: F, h: float, qa: W, va: W) -> None:
    for j in range(18):
        qa[j] = q[j]+h*v[j]
        va[j] = v[j]+h*a[j]


def rk4(q: W, v: W, tau: F, h: float) -> None:
    a: W = alloc(18)
    b: W = alloc(18)
    c: W = alloc(18)
    d: W = alloc(18)
    qa: W = alloc(18)
    vb: W = alloc(18)
    vc: W = alloc(18)
    vd: W = alloc(18)
    aba(q, v, tau, a)
    stage(q, v, a, h*0.5, qa, vb)
    aba(qa, vb, tau, b)
    for j in range(18):
        qa[j] = q[j]+h*0.5*vb[j]
        vc[j] = v[j]+h*0.5*b[j]
    aba(qa, vc, tau, c)
    for j in range(18):
        qa[j] = q[j]+h*vc[j]
        vd[j] = v[j]+h*c[j]
    aba(qa, vd, tau, d)
    for j in range(18):
        q[j] += ((v[j]+vd[j])+2.0*(vb[j]+vc[j]))*(h/6.0)
        v[j] += ((a[j]+d[j])+2.0*(b[j]+c[j]))*(h/6.0)


def axis_arm(i: int) -> int:
    if i == 0 or i == 6:
        return 2
    if i == 7:
        return -1
    return 1 if i % 2 == 1 else 0


def arm_x(i: int) -> float:
    if i == 0:
        return 0.0
    if i == 1:
        return 0.1
    if i == 2:
        return 0.35
    if i == 3:
        return 0.30
    if i == 4:
        return 0.03
    if i == 5:
        return 0.12
    return 0.09 if i == 6 else 0.08


def fk_arm(q: F, p: W) -> None:
    x: W = alloc(12)
    u: W = alloc(12)
    for i in range(8):
        angle: float = q[i] if i < 7 else 0.0
        pose(x, 0, axis_arm(i), angle, arm_x(i), 0.0, 0.32 if i == 1 else 0.0)
        if i == 0:
            copy_lanes(x, 0, p, 0, 12)
        else:
            k: int = 12*(i-1)
            for j in range(3):
                a: float = p[k+3*j]
                b: float = p[k+3*j+1]
                c: float = p[k+3*j+2]
                for col in range(3):
                    u[3*j+col] = (a*x[col]+b*x[3+col])+c*x[6+col]
                u[9+j] = p[k+9+j]+((a*x[9]+b*x[10])+c*x[11])
            copy_lanes(u, 0, p, 12*i, 12)


def residual(p: F, want: F, e: W) -> float:
    a: W = alloc(9)
    for j in range(3):
        for k in range(3):
            a[3*j+k] = (p[84+j]*want[84+k]+p[87+j]*want[87+k])+p[90+j]*want[90+k]
        e[3+j] = want[93+j]-p[93+j]
    tr: float = (a[0]+a[4])+a[8]
    w: float = 1.0+tr
    x: float = a[7]-a[5]
    y: float = a[2]-a[6]
    z: float = a[3]-a[1]
    if not (tr > 0.0):
        if a[0] >= a[4] and a[0] >= a[8]:
            w = x
            x = (1.0+a[0])-(a[4]+a[8])
            y = a[1]+a[3]
            z = a[2]+a[6]
        else:
            if a[4] >= a[8]:
                w = y
                x = a[1]+a[3]
                y = (1.0+a[4])-(a[0]+a[8])
                z = a[5]+a[7]
            else:
                w = z
                x = a[2]+a[6]
                y = a[5]+a[7]
                z = (1.0+a[8])-(a[0]+a[4])
    sn: float = sqrt((x*x+y*y)+z*z)
    f: float = 0.0
    if sn < 1.0e-7*abs(w):
        u: float = sn/abs(w)
        f = (2.0/abs(w))*(1.0-0.3333333333333333*(u*u))
    else:
        f = (2.0*atan2(sn, abs(w)))/sn
    if w < 0.0:
        f = -f
    e[0] = f*x
    e[1] = f*y
    e[2] = f*z
    return ((e[0]*e[0]+e[1]*e[1])+e[2]*e[2])+((e[3]*e[3]+e[4]*e[4])+e[5]*e[5])


def columns(p: F, e: F, a: W) -> None:
    v: W = alloc(3)
    w: W = alloc(3)
    z: W = alloc(3)
    angle2: float = (e[0]*e[0]+e[1]*e[1])+e[2]*e[2]
    b: float = 0.0
    if angle2 < 0.01:
        b = 0.08333333333333333+angle2*(0.001388888888888889+angle2*(0.00003306878306878307+angle2*0.0000008267195767195767))
    else:
        h: float = 0.5*sqrt(angle2)
        b = (1.0-h*cos(h)/sin(h))/angle2
    for i in range(7):
        k: int = axis_arm(i)
        off: int = 12*i
        for j in range(3):
            v[j] = p[off+3*j+k]
            z[j] = p[93+j]-p[off+9+j]
        for j in range(3):
            k1: int = (j+1) % 3
            k2: int = (j+2) % 3
            w[j] = (p[84+j]*v[0]+p[87+j]*v[1])+p[90+j]*v[2]
            a[6*i+3+j] = v[k1]*z[k2]-v[k2]*z[k1]
        for j in range(3):
            k1: int = (j+1) % 3
            k2: int = (j+2) % 3
            z[j] = e[k1]*w[k2]-e[k2]*w[k1]
        for j in range(3):
            k1: int = (j+1) % 3
            k2: int = (j+2) % 3
            a[6*i+j] = w[j]+(-0.5*z[j]+b*(e[k1]*z[k2]-e[k2]*z[k1]))


def clip(x: float, lo: float, hi: float) -> float:
    if x < lo:
        return lo
    return hi if x > hi else x


def lm_step(q: F, a: F, e: F, lam: float, nextq: W) -> None:
    free: W = alloc(7)
    l: W = alloc(36)
    y: W = alloc(6)
    for j in range(7):
        free[j] = 1.0
    for turn in range(8):
        for i in range(6):
            for j in range(i+1):
                g: float = 0.0
                for k in range(7):
                    if free[k] > 0.0:
                        g += a[6*k+i]*a[6*k+j]
                s: float = 0.0
                for k in range(j):
                    s += l[6*i+k]*l[6*j+k]
                if i == j:
                    d: float = (g+lam*lam)-s
                    if not (d > 0.0):
                        copy_lanes(q, 0, nextq, 0, 7)
                        return
                    l[6*i+i] = sqrt(d)
                else:
                    l[6*i+j] = (g-s)/l[6*j+j]
        for i in range(6):
            s: float = 0.0
            for j in range(i):
                s += l[6*i+j]*y[j]
            y[i] = (e[i]-s)/l[6*i+i]
        for it in range(6):
            i: int = 5-it
            s: float = 0.0
            for j in range(i+1, 6):
                s += l[6*j+i]*y[j]
            y[i] = (y[i]-s)/l[6*i+i]
        changed: int = 0
        for k in range(7):
            delta: float = 0.0
            if free[k] > 0.0:
                for j in range(6):
                    delta += a[6*k+j]*y[j]
                if (q[k] == -1.3 and delta < 0.0) or (q[k] == 1.3 and delta > 0.0):
                    free[k] = 0.0
                    delta = 0.0
                    changed = 1
            nextq[k] = clip(q[k]+clip(delta, -0.5, 0.5), -1.3, 1.3)
        if changed == 0 or turn == 7:
            return


def ik(want: F, q: W, out: W) -> None:
    pc: W = alloc(96)
    cand: W = alloc(7)
    e: W = alloc(6)
    en: W = alloc(6)
    j: W = alloc(42)
    bestq: W = alloc(7)
    lam: float = 0.01
    stuck: int = 0
    restart: int = 0
    fk_arm(q, out)
    cost: float = residual(out, want, e)
    best: float = cost
    copy_lanes(q, 0, bestq, 0, 7)
    for it in range(161):
        pe: float = sqrt((e[3]*e[3]+e[4]*e[4])+e[5]*e[5])
        re: float = sqrt((e[0]*e[0]+e[1]*e[1])+e[2]*e[2])
        if isfinite(pe) and isfinite(re) and pe <= 1.0e-10 and re <= 1.0e-10:
            return
        if it == 160:
            fail()
        if stuck >= 5:
            copy_lanes(bestq, 0, cand, 0, 7)
            idx: int = (restart//2) % 7
            bump: float = 0.12 if restart % 2 == 0 else -0.12
            cand[idx] = clip(cand[idx]+bump, -1.3, 1.3)
        else:
            columns(out, e, j)
            lm_step(q, j, e, lam, cand)
        fk_arm(cand, pc)
        nc: float = residual(pc, want, en)
        ep: float = sqrt((en[3]*en[3]+en[4]*en[4])+en[5]*en[5])
        er: float = sqrt((en[0]*en[0]+en[1]*en[1])+en[2]*en[2])
        if ep <= 1.0e-10 and er <= 1.0e-10:
            copy_lanes(cand, 0, q, 0, 7)
            copy_lanes(pc, 0, out, 0, 96)
            return
        if nc < best:
            best = nc
            copy_lanes(cand, 0, bestq, 0, 7)
        if nc < cost or stuck >= 5:
            copy_lanes(cand, 0, q, 0, 7)
            copy_lanes(pc, 0, out, 0, 96)
            copy_lanes(en, 0, e, 0, 6)
            cost = nc
            if stuck >= 5:
                restart += 1
                lam = 0.01
            else:
                lam = clip(lam*0.35, 1.0e-7, 1.0e12)
            stuck = 0
        else:
            stuck += 1
            lam = clip(lam*4.0, 1.0e-7, 1.0e12)
    fail()


def score(a: F, base: int, n: int, acc: float) -> float:
    total: float = acc
    for i in range(n):
        total += a[base+i]*float(1+i % 7)
    return total


def workload0(n: int) -> float:
    q: W = alloc(18)
    dq: W = alloc(18)
    dd: W = alloc(18)
    tau: W = alloc(18)
    a: W = alloc(324)
    acc: float = 0.0
    for j in range(18):
        dq[j] = sample(12, j, 0.008)
        dd[j] = sample(6, j, 0.004)
    for i in range(n):
        for j in range(18):
            q[j] = sample(i, j, 0.01)
        rnea(q, dq, dd, tau)
        crba(q, a)
        acc = score(a, 0, 324, score(tau, 0, 18, acc))
    return acc


def workload1(n: int) -> float:
    q: W = alloc(18)
    v: W = alloc(18)
    tau: W = alloc(18)
    acc: float = 0.0
    for j in range(18):
        q[j] = sample(7, j, 0.01)
        v[j] = sample(12, j, 0.008)
        tau[j] = sample(2, j, 0.02)
    for i in range(n):
        rk4(q, v, tau, 0.00004)
        acc = score(v, 0, 18, score(q, 0, 18, acc))
    return acc


def workload2(n: int) -> float:
    q: W = alloc(7)
    t: W = alloc(7)
    want: W = alloc(96)
    out: W = alloc(96)
    acc: float = 0.0
    for i in range(n):
        for j in range(7):
            q[j] = sample(4, j, 0.036)
            t[j] = (q[j]+sample(i, j, 0.002))+(float(i)*0.00002 if j == 0 else 0.0)
        fk_arm(t, want)
        ik(want, q, out)
        acc = score(out, 84, 12, acc)
    return acc
