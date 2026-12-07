"""Binary64 reference. NumPy batches the same Fadum primitives across receivers."""
import math
import sys
import time

import numpy as np

KH = 0.025
PHI = 0.4487989505128276
BAD = (math.nan, math.nan)


def ground(x):
    return 10.0 if x <= 0.0 else 0.0 if x >= 20.0 else 10.0 - 0.5*x


def build(x0, x1, sag):
    y0, dx = ground(x0), x1 - x0
    dy = ground(x1) - y0
    length = dx * math.sqrt(1 + (dy/dx)**2)
    t = sag/length
    h = 0.125/t - 0.5*t
    rr = h + t
    r, ux, uy = length*rr, dx/length, dy/length
    c0, c1, cx = (h*ux + 0.5*uy)/rr, (h*ux - 0.5*uy)/rr, 0.5*dx - h*dy
    u0, width = -cx/r, dx/30

    def bed(x):
        d = x - x0
        u = (d - cx)/r
        return y0 + d*((u0 + u)/(c0 + math.sqrt((1-u)*(1+u))))

    if not (c0 > 1e-8 and c1 > 1e-8 and abs(u0) < 1 and 10 > bed(0) and 0 > bed(20)):
        return []
    rows, tau = [], math.tan(PHI)
    for i in range(30):
        x = x0 + width*(i + 0.5)
        u = ((x - x0) - cx)/r
        c = math.sqrt((1-u)*(1+u))
        ht = ground(x) - bed(x)
        w = (20*ht)*width
        if not (c > 0 and w > 0):
            return []
        rows.append((-u, c, w, 0.15*(w/c), 10*(width/c), tau, c-(0.5*ht)/r))
    return rows


def scalar(a, f):
    val = der = 0.0
    for s, c, w, u, cl, t, _ in a:
        b = f*c + t*s
        if not b > f*1e-14:
            return BAD
        net = w-u*c
        active = f*net-cl*s > 0
        q = (cl*c+net*t)/b if active else cl/f
        val += q
        der += q*(c/b if active else 1/f)
    return val, der


def bishop(a):
    w = d = ordnum = pole = 0.0
    for s, c, wi, u, cl, t, arm in a:
        h = KH*wi
        w += wi
        d += wi*s + h*arm
        ordnum += cl + t*max(0,(wi*c-h*s)-u)
        pole = max(pole, (-t*s)/(c-1e-13))
    if not d > 0:
        return 0.0, w
    seed = ordnum/d
    lo = max(1e-65, pole)
    hi = max(1, max(2*lo, seed))
    if not scalar(a, lo)[0] > d:
        return 0.0, w
    for _ in range(64):
        if not scalar(a, hi)[0] > d:
            break
        hi *= 2
    x = seed if lo < seed < hi else lo+0.5*(hi-lo)
    for _ in range(73):
        q, j = scalar(a, x)
        f = d-q
        if abs(f) <= d*2e-15:
            return x, w
        if f < 0:
            lo = x
        else:
            hi = x
        y = x - f/j if j > 0 else math.nan
        if not lo < y < hi:
            y = lo+0.5*(hi-lo)
        if y == x:
            break
        x = y
    return 0.0, w


def sweep(a, f, lam, weight):
    if not (f > 0 and math.isfinite(f) and abs(lam) <= 4):
        return BAD
    e = m = 0.0
    for s, c, w, u, cl, t, arm in a:
        h = KH*w
        active = (w+lam*h)-(u*(c-lam*s)+(cl/f)*(s+lam*c)) > 0
        tp, k = (t/f,(cl-u*t)/f) if active else (0.0,cl/f)
        aa, b = s-tp*c, c+tp*s
        den = b-aa*lam
        if not (den > 1e-14 and b > 1e-14):
            return BAD
        en = ((e*den+(b*h+aa*w))-k)/den
        n = ((w-k*s)-e*lam+en*lam)/b
        m += (k+tp*n)-(w*s+h*arm)
        e = en
    return e/weight, m/weight


def mp(a, f, w):
    lam = 0.0
    force, moment = sweep(a, f, lam, w)
    for _ in range(37):
        err = max(abs(force), abs(moment))
        if err <= 2e-14:
            return f
        hf, hl = 1e-5*f, -1e-5 if lam >= 0 else 1e-5
        sf, sm = sweep(a, f+hf, lam, w)
        tf, tm = sweep(a, f, lam+hl, w)
        aa, b, c, d = (sf-force)/hf, (tf-force)/hl, (sm-moment)/hf, (tm-moment)/hl
        det = aa*d-b*c
        if not det or not math.isfinite(det):
            break
        df, dl = (b*moment-d*force)/det, (c*force-aa*moment)/det
        step = 1.0
        for _ in range(15):
            x, y = f+step*df, lam+step*dl
            ff, mm = sweep(a, x, y, w)
            if max(abs(ff), abs(mm)) < err:
                f, lam, force, moment = x, y, ff, mm
                break
            step *= 0.5
        else:
            break
    return 0.0


def digest(h, x, scale):
    return (h*257 + int(x*scale+0.5)) & 0xffffffff


def slope():
    best = [math.inf, math.inf]
    for mode in range(2):
        for i in range(500):
            s, t, u = (i%10)/9, (i//10%10)/9, (i//100)/4
            a = build((1-s)*-6+s*-2, (1-t)*22+t*26, (1-u)*4+u*6)
            if not a:
                continue
            f,w = bishop(a)
            if mode and f > 0:
                f = mp(a,f,w)
            if 0 < f < best[mode]:
                best[mode] = f
    if not all(map(math.isfinite, best)):
        raise ArithmeticError('no admissible circle')
    return digest(digest(0,best[0],1e8),best[1],1e8)


def orient(x, y):
    a, b, z = np.abs(x), np.abs(y), 2.5
    hi, lo = np.maximum(a, b), np.minimum(a, b)
    s = np.maximum(hi,z)
    xx, yy, w = hi/s, lo/s, z/s
    r = np.sqrt(xx*xx + (yy*yy + w*w))
    d, e = xx/r, yy/r
    sl, sh = np.maximum(lo,z), np.maximum(hi,z)
    pl, ql, ph, qh = lo/sl, z/sl, hi/sh, z/sh
    t1, t2 = d*((pl*ql)/(pl*pl+ql*ql)), e*((ph*qh)/(ph*ph+qh*qh))
    k = 0.15915494309189535*(np.arctan2(d*pl,ql)+(t1+t2))
    return np.where((x<0)==(y<0),k,-k)


def stress():
    i = np.arange(4096, dtype=np.int64)
    x, y = -2+(i%64)*0.15625, -2+(i//64)*0.15625
    total = np.zeros(4096, dtype=np.float64)
    for j in range(16):
        a, b = 1.75*(j%4)-x, 1.5*(j//4)-y
        c, d = a+1.25, b+0.875
        total += (40+j)*((orient(c,d)-orient(c,b))-(orient(a,d)-orient(a,b)))
    h = 0
    for val in (total*1e5 + 0.5).astype(np.uint32).tolist():
        h = (h*257+val) & 0xffffffff
    return h


def load(i):
    return 1+0.001*min(i,500-i)


def column():
    n = 128
    p = [1.0]*48 + [1.5]*48 + [0.75]*32
    k = [0.5]*48 + [0.875]*48 + [0.25]*32
    q, g, m, z, w = [0.0]*n, [0.0]*(n+1), [0.0]*n, [0.0]*n, [0.0]*n
    fac = 0.5*((0.000125/0.0078125)/0.0078125)
    g[0] = fac*(2*k[0])
    for i in range(1,n):
        l, h = min(k[i-1],k[i]), max(k[i-1],k[i])
        g[i] = fac*(l/(0.5+0.5*(l/h)))
    anchor = -1.0
    for t in range(1,501):
        src = (load(t-1)+anchor)-(load(t)-anchor)
        margin, last = 1.0, 0.0
        for i in range(n):
            a,b = g[i]/p[i], g[i+1]/p[i]
            base = 1+a*margin
            den = base+b
            last = ((src+2*q[i])+a*last)/den
            margin, z[i], m[i] = base/den, last, b/den
        last = 0.0
        for i in range(n-1,-1,-1):
            last = z[i]+m[i]*last
            w[i] = last
        acc = corr = 0.0
        for i in range(n):
            y = p[i]*(w[i]-(src+2*q[i]))-corr
            s = acc+y
            corr, acc, q[i] = (s-acc)-y, s, w[i]-q[i]
        flux = -g[0]*w[0]
        if abs(acc-flux) > 1e-9*max(1,abs(acc),abs(flux)):
            raise ArithmeticError('consolidation balance')
        anchor = -anchor
    h = 0
    for d in q:
        h = digest(h, (load(500)+anchor)+d, 1e8)
    return h


if __name__ == '__main__':
    work = {'slope': (slope,15000,3), 'stress': (stress,65536,10), 'column': (column,64000,3)}
    run,count,loops = work[sys.argv[1]]
    expected = run()
    start = time.perf_counter_ns()
    for _ in range(loops):
        if run() != expected:
            raise ArithmeticError('unstable checksum')
    print('CHECK', expected, count, (time.perf_counter_ns()-start)//loops)
