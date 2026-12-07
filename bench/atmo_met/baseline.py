"""Scalar binary64 reference for the three matched atmospheric workloads.

NumPy provides zeroed binary64 column buffers, exposed as native Python floats
for the same scalar traversal as the compiled baselines. Timing excludes import.
"""
from __future__ import annotations

import math
import sys
import time

import numpy as np

F = float
I = int
B = bool
V = list[float]
P2 = tuple[float, float]
P6 = tuple[float, float, float, float, float, float]
P7 = tuple[float, float, float, float, float, float, float]

E = [2.6264836340240917e-11, 1.8232522867668653e-8, 3.0290772846152594e-6,
     0.0001835837919508657, 0.005316161392268461, 0.0881144041618458,
     0.9423699642551805, 6.965760091147332, 37.666998017875926, 159.95360331809957,
     561.9822563330814, 1689.4688985265, 4458.44710914939, 10545.480905921286]
K = [-1.004399951265423, -0.5554980596814857, -0.28801300488756165,
     -0.13430897486099905, -0.05376054445420236, -0.02089051273796311,
     -0.019170950383433413, -0.03758806693420663, -0.06864517791747653,
     -0.10715447892169788, -0.149481027111531, -0.19305588246110725,
     -0.23605471404782422, -0.2771810191012113]


def Z(n: I) -> V:
    return np.zeros(n, dtype=np.float64).tolist()


def sat(temp: F) -> P2:
    i: I = I(temp * 0.0625) - 7
    base: F = F(112 + 16 * i)
    d: F = temp - base
    v: F = d / (base * temp)
    z: F = (d / base) / (2.0 + d / base)
    z2: F = z * z
    l: F = 2.0 * z * (1.0 + z2 * (1/3 + z2 * (1/5 + z2 * (1/7 + z2 * (1/9 + z2 * (1/11 + z2/13))))))
    h0: F = math.tanh(0.0415 * (base - 218.8))
    hd: F = math.tanh(0.0415 * d)
    dh: F = hd * ((1.0 - h0) * (1.0 + h0)) / (1.0 + h0 * hd)
    h: F = h0 + dh
    db: F = 1331.22 * v - 9.44523 * l + 0.014025 * d
    da: F = 6763.22 * v - 4.210 * l + 0.000367 * d
    inv: F = 1.0 / temp
    inv2: F = inv * inv
    ap: F = 6763.22 * inv2 - 4.210 * inv + 0.000367
    bp: F = 1331.22 * inv2 - 9.44523 * inv + 0.014025
    hp: F = 0.0415 * ((1.0 - h) * (1.0 + h))
    e: F = 611.657 if temp == 273.16 else E[i] * math.exp(da + (dh * K[i] + h * db))
    return e, e * (ap + (h * bp + hp * (K[i] + db)))


def press(t0: F) -> F:
    e, _ = sat(t0)
    return e


def ratio(p: F, e: F) -> F:
    return 0.621945 * (e / (p - e))


def residual(x: F, kind: I, temp: F, p: F, e0: F, w: F) -> P2:
    e, de = sat(x)
    if kind == 0:
        return e - e0, de
    if kind == 1:
        ep: F = e0 * math.pow(x/temp, 3.497648493293851)
        return e - ep, de - ep * (3.497648493293851/x)
    c: F = 1004.0 + 1860.0 * w
    latent: F = 2501000.0 - 2326.0 * (x - 273.15)
    gap: F = p - e
    dw: F = 0.621945 * (((p/(p-e0))*(e-e0))/gap)
    der: F = (0.621945/gap)*((p/gap)*de)
    return x - temp + dw * (latent/c), 1.0 + (latent*der - 2326.0*dw)/c


def root(kind: I, temp: F, p: F, e: F, w: F) -> F:
    lo: F = 123.0
    hi: F = temp
    fl, _ = residual(lo, kind, temp, p, e, w)
    fh, _ = residual(hi, kind, temp, p, e, w)
    if fl == 0.0:
        return lo
    if fh == 0.0:
        return hi
    assert fl < 0.0 and fh > 0.0
    x: F = 0.5*(lo + hi)
    for i in range(81):
        f, df = residual(x, kind, temp, p, e, w)
        if f == 0.0:
            return x
        if f < 0.0:
            lo = x
        else:
            hi = x
        mid: F = lo + 0.5*(hi - lo)
        y: F = x - f/df
        if mid == lo or mid == hi or i == 80:
            fl, _ = residual(lo, kind, temp, p, e, w)
            fh, _ = residual(hi, kind, temp, p, e, w)
            return lo if -fl < fh else hi
        x = y if lo < y and y < hi else mid
    return x


def psychro_cell(i: I) -> F:
    temp: F = 268.0 + 0.067 * F(i % 811)
    p: F = 70000.0 + 137.0 * F(i % 251)
    rh: F = 0.15 + 0.001 * F(i % 850)
    es: F = press(temp)
    assert p > es and 0.0 <= rh and rh <= 1.0
    e: F = rh * es
    w: F = ratio(p, e)
    tw: F = root(2, temp, p, e, w)
    tl: F = root(1, temp, p, e, 0.0)
    pl: F = p * math.pow(tl/temp, 3.497648493293851)
    td: F = root(0, temp, p, e, 0.0)
    bl: F = 56.0 + 1.0/(1.0/(td-56.0) + math.log(temp/td)/800.0)
    th: F = temp * math.pow(100000.0/(p-e), 0.2854)
    x: F = (0.28*w)*math.log(temp/bl) + ((3036.0/bl-1.78)*w)*(1.0 + 0.448*w)
    return (0.001 * es + tw) + (0.001 * pl + (tl + th * math.exp(x)))


def logdepth(p: F, q: F) -> F:
    x: F = (p-q)/q
    z: F = 1.0+x
    if z == 1.0:
        return x
    return math.log(z)*(x/(z-1.0)) if x < 0.5 else math.log(p/q)


def slope(temp: F, p: F) -> F:
    e: F = press(temp)
    assert 0.0 < e and e < p
    wt: F = 0.621945 * (e/p)
    dt: F = (p-e)/p
    return ((287.05*temp)*dt + 2500000.0*wt) / (1004.0*dt + (13541739244.03414/(temp*temp))*wt)


def rk4(x: F, p: F, pm: F, pe: F, h: F) -> F:
    half: F = 0.5*h
    k1: F = slope(x, p)
    k2: F = slope(x + half*k1, pm)
    k3: F = slope(x + half*k2, pm)
    k4: F = slope(x + h*k3, pe)
    return x + (h/6.0)*((k1+k4) + 2.0*(k2+k3))


def advance(temp: F, p: F, q: F, h: F) -> F:
    h2: F = 0.5*h
    h4: F = 0.25*h
    e8: F = math.exp(0.125*h)
    p1: F = p*e8
    p2: F = p1*e8
    p3: F = p2*e8
    p4: F = p3*e8
    p5: F = p4*e8
    p6: F = p5*e8
    p7: F = p6*e8
    v1: F = rk4(temp, p, p4, q, h)
    v2: F = rk4(rk4(temp, p, p2, p4, h2), p4, p6, q, h2)
    v3: F = rk4(rk4(rk4(rk4(temp, p, p1, p2, h4), p2, p3, p4, h4), p4, p5, p6, h4), p6, p7, q, h4)
    a: F = (v2-v1)/15.0
    b: F = (v3-v2)/15.0
    return v3 + (47.0*b - a)/31.0


def moist(temp: F, p: F, q: F) -> F:
    d: F = logdepth(p, q)
    n: I = 1 + I(64.0*d)
    h: F = -d/F(n)
    for i in range(n):
        x: F = p if i == 0 else p * math.exp(F(i)*h)
        y: F = q if i+1 == n else p * math.exp(F(i+1)*h)
        temp = advance(temp, x, y, h)
    return temp


def virtual_temp(temp: F, p: F, e: F) -> F:
    return temp/(1.0 - 0.378055*(e/p))


def split(a: F, b: F) -> F:
    aa: F = math.fabs(a)
    bb: F = math.fabs(b)
    if aa > bb:
        return 1.0 / (1.0 + bb/aa)
    u: F = aa/bb
    return u/(1.0+u)


def areas(a: F, b: F, d: F) -> P2:
    half: F = 143.525*d
    pa: B = a > 0.0
    pb: B = b > 0.0
    if pa == pb:
        v: F = half*a + half*b
        if pa:
            return v, 0.0
        return 0.0, v
    x: F = split(a, b)
    lo: F = half*(x*a)
    hi: F = half*((1.0-x)*b)
    if pa:
        return lo, hi
    return hi, lo


def sounding_cell(i: I) -> F:
    p0: F = 100000.0 + 9.0 * F(i % 71)
    src: F = 302.0 + 0.012 * F(i % 73)
    p: V = Z(40)
    ts: V = Z(40)
    rh: V = Z(40)
    tv: V = Z(40)
    parcel: V = Z(40)
    for k in range(40):
        p[k] = p0 - 2300.0 * F(k)
        ts[k] = src + 0.3*F(k) if k < 3 else (src - 2.78*F(k)) + (0.55*F(k % 7 - 3) + (13.0 if k >= 35 else 0.0))
        rh[k] = 1.0 if k == 0 else 0.4 + 0.05*F(k % 6)
        assert p[k] > press(ts[k]) and 0.0 <= rh[k] and rh[k] <= 1.0
    parcel[0] = src
    tv[0] = virtual_temp(src, p0, press(src))
    for k in range(1,40):
        parcel[k] = moist(parcel[k-1], p[k-1], p[k])
        tv[k] = virtual_temp(parcel[k], p[k], press(parcel[k]))
    a: F = 0.0
    cape: F = 0.0
    cin: F = 0.0
    lfc: F = 0.0
    el: F = 0.0
    for k in range(1,40):
        b: F = tv[k] - virtual_temp(ts[k], p[k], rh[k] * press(ts[k]))
        d: F = logdepth(p[k-1], p[k])
        pa: B = a > 0.0
        pb: B = b > 0.0
        cross: F = p[k-1]*math.exp(-d*split(a,b)) if pa != pb else 0.0
        pos, neg = areas(a,b,d)
        cape += pos
        if lfc == 0.0:
            cin += 0.0 if pa else neg
            if pa or pb:
                lfc = p[k-1] if pa else cross
        if pb:
            el = 0.0
        elif pa:
            el = cross
        a = b
    return 0.001*(cape - cin) + 0.0001*(lfc + el) if lfc > 0.0 else 0.0


def extinct(y: F) -> F:
    if y < 0.01:
        return y*(1.0+y*(-0.5+y*(1/6+y*(-1/24+y*(1/120+y*(-1/720+y/5040))))))
    return 1.0-math.exp(-y)


def thin(x: F, y: F, loss: F, back: F, up: F, down: F) -> P6:
    l: F = x*loss
    b: F = x*back
    a: F = l+b
    k2: F = l*(a+b)
    s: F = 1.0+k2*(1/6+k2*(1/120+k2/5040))
    c1: F = 0.5+k2*(1/24+k2*(1/720+k2/40320))
    cm: F = k2*c1
    tr: F = 1.0/(1.0+(cm+a*s))
    re: F = tr*(b*s)
    ab: F = tr*(cm+l*s)
    d: F = y*down
    u: F = y*up
    cx: F = d
    cy: F = -u
    cb: F = -y
    sd: F = cx
    su: F = cy
    integral: F = 0.5*(d-u)
    for n in range(2,11):
        ni: F = 1.0/F(n)
        nx: F = ni*((b*cy-a*cx)+d*cb)
        ny: F = ni*((a*cy-b*cx)-u*cb)
        cb = ni*(-y*cb)
        sd += nx
        su += ny
        integral += (nx+ny)/F(n+1)
        cx = nx
        cy = ny
    ur: F = -su*tr
    path: F = ur*(s+(a+b)*c1)+integral
    ad: F = (0.5*loss)*extinct(y)+l*path
    return re, tr, ab, ur, sd+re*(-su), ad


def scaled(x: F, y: F, loss: F, back: F, up: F, down: F) -> P6:
    if x <= 0.015625 and y <= 0.03125:
        return thin(x,y,loss,back,up,down)
    r, t, a, br, bd, ad = scaled(0.5*x,0.5*y,loss,back,up,down)
    b: F = math.exp(-0.5*y)
    s: F = t+a
    v: F = (t/s)/(1.0+r)
    t2: F = t*v
    rb: F = br*b
    ad2: F = ad*(1.0+b)+(a/s)*(bd+rb)
    return r+t2*r, t2, a*(1.0+t/s), br+v*(r*bd+rb), b*bd+v*(bd+r*rb), ad2


def response(tau: F, w: F, g: F, mu: F) -> P7:
    # Fixtures only use strictly positive scattering and forward asymmetry.
    assert tau > 0.0 and w > 0.0 and w <= 1.0 and g > 0.0 and g < 1.0
    df: F = (1.0-g)*(1.0+g)
    gt: F = g/(1.0+g)
    ow: F = w*df
    los: F = 1.0-w
    s: F = ow+los
    v: F = ow/s
    l: F = los/s
    b: F = 0.75*(v*(1.0-gt))-0.25*l
    f: F = 0.5-0.75*(gt*mu)
    x: F = tau*s
    y: F = x/mu
    rr, tt, aa, rd, td, ad = scaled(x,y,2.0*l,b if b > 0.0 else 0.0,v*f,v*(1.0-f))
    return rr, tt, aa, rd, td, ad, math.exp(-y)


def radiation_cell(i: I, band: I) -> F:
    mu: F = 0.47+0.004*F(i % 19)
    albedo: F = 0.08+0.02*F(i % 13)
    rho: V = Z(61)
    lose: V = Z(61)
    beta: V = Z(61)
    tab: V = Z(360)
    up: V = Z(61)
    down: V = Z(61)
    beam: V = Z(61)
    absorp: V = Z(60)
    rho[60] = albedo
    lose[60] = 1.0-albedo
    beta[60] = albedo
    for j0 in range(60):
        j: I = 59-j0
        x: F = 0.02+0.008*F((j+i+3*band) % 40)
        w: F = 0.72+0.045*F(j % 6)
        g: F = 0.49+0.045*F((j+band) % 7)
        rr, tt, aa, rd, td, ad, b = response(x,w,g,mu)
        rb: F = rho[j+1]
        lb: F = lose[j+1]
        bb: F = beta[j+1]
        den: F = (tt+aa)+rr*lb
        v: F = tt/den
        rho[j] = rr+(tt*rb)*v
        lose[j] = aa+v*(lb+rb*aa)
        beta[j] = rd+v*(rb*td+bb*b)
        k: I = 6*j
        tab[k] = rr
        tab[k+1] = tt
        tab[k+2] = aa
        tab[k+3] = td
        tab[k+4] = b
        tab[k+5] = ad
    beam[0] = 1.0
    for j in range(61):
        up[j] = rho[j]*down[j]+beta[j]*beam[j]
        if j < 60:
            k: I = 6*j
            beam[j+1] = beam[j]*tab[k+4]
            bs: F = beta[j+1]*beam[j+1]
            aa: F = tab[k+2]
            den: F = tab[k+1]+aa+tab[k]*lose[j+1]
            d: F = (tab[k+1]*down[j]+(tab[k+3]*beam[j]+tab[k]*bs))/den
            u: F = rho[j+1]*d+bs
            absorp[j] = tab[k+5]*beam[j]+(aa*down[j]+aa*u)
            down[j+1] = d
    total: F = 0.0
    for j in range(61):
        ab: F = absorp[j] if j < 60 else 0.0
        total += up[j]+(0.5*(down[j]+beam[j])+2.0*ab)
    return total


def work(mode: I) -> I:
    total: F = 0.0
    if mode == 0:
        for i in range(25000):
            total += psychro_cell(i)
    elif mode == 1:
        for i in range(2000):
            total += sounding_cell(i)
    else:
        for i in range(500):
            for band in range(3):
                total += radiation_cell(i, band)
    return I(0.5 + 1000.0*total)


if __name__ == '__main__':
    name = sys.argv[1]
    mode = ('psychro', 'sounding', 'radiation').index(name)
    warm = work(mode)
    start = time.perf_counter_ns()
    checksum = work(mode)
    elapsed = time.perf_counter_ns() - start
    assert warm == checksum
    print(name, elapsed, checksum)
