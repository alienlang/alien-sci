"""Matched binary64 kernels: Householder/Francis, complex elimination and Smallwood."""
from __future__ import annotations
from math import sqrt, exp, sin, cos
from pathlib import Path
import sys
import time
import numpy as np

absf = abs
minf = mini = min
maxf = maxi = max

def buf(n):
    return [0.0] * n


def bad_pivot():
    raise ValueError("unresolved complex pivot")


def hessenberg(h: A, n: I) -> None:
    v: A = buf(n)
    for k in range(0, n-2):
        k1: I = k+1
        sc: F = 0.0
        for i in range(k1, n):
            sc = maxf(sc, absf(h[i*n+k]))
        if sc == 0.0:
            continue
        acc: F = 0.0
        for i in range(k1, n):
            v[i] = h[i*n+k] / sc
            acc = acc + v[i]*v[i]
        norm: F = sqrt(acc)
        x0: F = v[k1]
        v0: F = x0 - (norm if x0 < 0.0 else -norm)
        iv: F = 1.0 / sqrt(v0*v0 + maxf(0.0, norm*norm-x0*x0))
        v[k1] = v0
        for i in range(k1, n):
            v[i] = v[i]*iv
        for j in range(k, n):
            s: F = 0.0
            for i in range(k1, n):
                s = s + v[i]*h[i*n+j]
            s = 2.0*s
            for i in range(k1, n):
                h[i*n+j] = h[i*n+j] - s*v[i]
        for i in range(0, n):
            s: F = 0.0
            for j in range(k1, n):
                s = s + h[i*n+j]*v[j]
            s = 2.0*s
            for j in range(k1, n):
                h[i*n+j] = h[i*n+j] - s*v[j]


def chase(h: A, n: I, lo: I, hi: I, x0: F, y0: F, z0: F) -> None:
    x: F = x0
    y: F = y0
    z: F = z0
    for k in range(lo-1, hi-1):
        r: I = k+1
        two: B = k+3 > hi
        if two:
            z = 0.0
        sc: F = maxf(absf(x), maxf(absf(y), absf(z)))
        if sc > 0.0:
            a: F = x/sc
            b: F = y/sc
            c: F = z/sc
            norm: F = sqrt(a*a + (b*b+c*c))
            a = a - (norm if a < 0.0 else -norm)
            iv: F = 1.0 / sqrt(a*a + (b*b+c*c))
            a = a*iv
            b = b*iv
            c = c*iv
            for j in range(maxi(lo,k), hi+1):
                p: I = r*n+j
                third: F = 0.0 if two else h[p+2*n]
                s: F = 2.0*(a*h[p] + (b*h[p+n]+c*third))
                h[p] = h[p]-s*a
                h[p+n] = h[p+n]-s*b
                if not two:
                    h[p+2*n] = third-s*c
            for i in range(lo, mini(k+4,hi)+1):
                p: I = i*n+r
                third: F = 0.0 if two else h[p+2]
                s: F = 2.0*(a*h[p] + (b*h[p+1]+c*third))
                h[p] = h[p]-s*a
                h[p+1] = h[p+1]-s*b
                if not two:
                    h[p+2] = third-s*c
            if k >= lo:
                h[(r+1)*n+k] = 0.0
                if not two:
                    h[(r+2)*n+k] = 0.0
        if k+1 < hi-1:
            x = h[(r+1)*n+r]
            y = h[(r+2)*n+r]
            z = h[(r+3)*n+r] if r+3 <= hi else 0.0


def roots(h: A, im: A, n: I) -> I:
    hessenberg(h,n)
    hi: I = n-1
    itr: I = 0
    steps: I = 0
    count: I = 0
    while hi >= 0:
        lo: I = hi
        while lo > 0:
            sub: F = absf(h[lo*n+lo-1])
            if sub <= 1.0e-290:
                break
            a: F = h[(lo-1)*n+lo-1]
            b: F = h[lo*n+lo]
            sup: F = absf(h[(lo-1)*n+lo])
            sc: F = absf(a)+absf(b)
            if sc == 0.0:
                prev: F = absf(h[(lo-1)*n+lo-2]) if lo > 1 else 0.0
                nxt: F = absf(h[(lo+1)*n+lo]) if lo < hi else 0.0
                sc = prev+nxt
                if sc == 0.0:
                    sc = sup
            if sc > 0.0 and sub <= 2.220446049250313e-16*sc:
                ab: F = maxf(sub,sup)
                ba: F = minf(sub,sup)
                aa: F = maxf(absf(b),absf(a-b))
                bb: F = minf(absf(b),absf(a-b))
                s: F = aa+ab
                if itr >= 20 or s == 0.0 or ba*(ab/s) <= maxf(1.0e-290,2.220446049250313e-16*(bb*(aa/s))):
                    break
            lo = lo-1
        if lo == hi:
            hi = hi-1
            itr = 0
            continue
        m: I = hi-1
        a: F = h[m*n+m]
        b: F = h[m*n+hi]
        c: F = h[hi*n+m]
        d: F = h[hi*n+hi]
        if lo == m:
            sc: F = maxf(maxf(absf(a),absf(b)),maxf(absf(c),absf(d)))
            if sc > 0.0:
                hd: F = 0.5*(a-d)/sc
                disc: F = hd*hd+(b/sc)*(c/sc)
                if disc < 0.0:
                    im[count] = sc*sqrt(-disc)
                    count = count+1
            hi = hi-2
            itr = 0
            continue
        tr: F = a+d
        det: F = a*d-b*c
        if itr > 0 and itr % 10 == 0:
            ex: F = absf(c)+absf(h[m*n+(m-1)])
            p: F = d + (-0.75 if itr % 20 == 0 else 0.75)*ex
            tr = 2.0*p
            det = p*p + 0.4375*(ex*ex)
        h0: F = h[lo*n+lo]
        h1: F = h[(lo+1)*n+lo]
        chase(h,n,lo,hi,(h0*(h0-tr)+det)+h[lo*n+lo+1]*h1,
              h1*((h0+h[(lo+1)*n+lo+1])-tr), h1*h[(lo+2)*n+lo+1])
        itr = itr+1
        steps = steps+1
        if steps >= 40*n:
            return -1
    return count


def companion(fx: R, h: A, n: I, w: F) -> F:
    nn: I = n*n
    sx: I = 2*n
    dm: F = 0.0
    km: F = 0.0
    for i in range(0, nn):
        dm = maxf(dm, absf(fx[4*nn+i]+w*fx[6*nn+i]))
        km = maxf(km, absf(fx[5*nn+i]))
    s: F = maxf(dm,sqrt(km))
    for i in range(0, sx*sx):
        h[i] = 0.0
    for i in range(0, n):
        h[i*sx+n+i] = 1.0
        for j in range(0, n):
            p: I = i*n+j
            q: I = (i+n)*sx+j
            h[q] = (-fx[5*nn+p]/s)/s
            h[q+n] = -(fx[4*nn+p]+w*fx[6*nn+p])/s
    return s


def response(fx: R, x: A, a: A, n: I, w: F) -> None:
    nn: I = n*n
    st: I = 2*(n+1)
    ww: F = w*w
    for i in range(0, n):
        for j in range(0, n):
            p: I = i*n+j
            q: I = i*st+2*j
            a[q] = fx[2*nn+p] - ww*fx[p]
            a[q+1] = w*(fx[nn+p]+w*fx[3*nn+p])
        a[i*st+2*n] = 0.0001*ww if i == 8 else 0.0
        a[i*st+2*n+1] = -0.0001*ww if i == 9 else 0.0
    scales: A = buf(n)
    for i in range(0, n):
        row: F = 0.0
        for j in range(0, n):
            p: I = i*st+2*j
            row = maxf(row, maxf(absf(a[p]), absf(a[p+1])))
        scales[i] = row
    for k in range(0, n):
        ip: I = k
        sc: F = 0.0
        for i in range(k,n):
            p: I = i*st+2*k
            size: F = maxf(absf(a[p]),absf(a[p+1]))
            if size > sc and scales[i] > 0.0 and size/scales[i] > 1.0e-13:
                ip = i
                sc = size
        if sc == 0.0:
            bad_pivot()
        if ip != k:
            row: F = scales[k]
            scales[k] = scales[ip]
            scales[ip] = row
            for j in range(0,st):
                b: F = a[k*st+j]
                a[k*st+j] = a[ip*st+j]
                a[ip*st+j] = b
        q: I = k*st+2*k
        u: F = a[q]/sc
        v: F = a[q+1]/sc
        d: F = u*u+v*v
        u = u/d
        v = v/d
        for i in range(k+1,n):
            p: I = i*st+2*k
            ar: F = a[p]/sc
            ai: F = a[p+1]/sc
            xr: F = ar*u+ai*v
            xi: F = ai*u-ar*v
            for j in range(k+1,n+1):
                p = i*st+2*j
                t: I = k*st+2*j
                a[p] = a[p]-(xr*a[t]-xi*a[t+1])
                a[p+1] = a[p+1]-(xr*a[t+1]+xi*a[t])
    for k in range(0,n):
        i: I = n-1-k
        rr: F = a[i*st+2*n]
        ii: F = a[i*st+2*n+1]
        for j in range(i+1,n):
            p: I = i*st+2*j
            rr = rr-(a[p]*x[2*j]-a[p+1]*x[2*j+1])
            ii = ii-(a[p]*x[2*j+1]+a[p+1]*x[2*j])
        p: I = i*st+2*i
        sc: F = maxf(absf(a[p]),absf(a[p+1]))
        u: F = a[p]/sc
        v: F = a[p+1]/sc
        d: F = u*u+v*v
        r0: F = rr/sc
        i0: F = ii/sc
        x[2*i] = (r0*u+i0*v)/d
        x[2*i+1] = (i0*u-r0*v)/d


def shock(samples: R, out: A, n: I, hz: F) -> None:
    x0: F = 6.283185307179586*(0.00048828125*hz)
    a: F = x0*0.05
    b: F = x0*sqrt((1.0-0.05)*(1.0+0.05))
    e: F = exp(-a)
    l: F = 1.0-e
    si: F = sin(b)/b
    om: F = 1.0-si
    sc: F = si-cos(b)
    h: F = sin(0.5*b)
    dc: F = l*l+(4.0*e)*(h*h)
    b0: F = l+e*om
    b1: F = (2.0*e)*sc
    b2: F = e*(om-l)
    a1: F = 0.0
    a2: F = 0.0
    y: F = 0.0
    dy: F = 0.0
    pos: F = 0.0
    neg: F = 0.0
    for i in range(0,n):
        x: F = samples[i]
        u: F = b0*x+(b1*a1+b2*a2)
        dy = ((e*e)*dy-dc*y)+u
        y = y+dy
        pos = maxf(pos,y)
        neg = maxf(neg,-y)
        a2 = a1
        a1 = x
    out[0] = maxf(pos,neg)
    out[1] = pos
    out[2] = neg

def checksum(h, xs, n, scale):
    for i in range(n):
        q = xs[i] * scale + 0.25
        if not -2147483648 <= q <= 2147483647:
            raise ValueError("checksum lane")
        h = ((h ^ int(q)) * 16777619) & 0xFFFFFFFF
    return h


def main():
    task, file = sys.argv[1:]
    fx = np.fromstring(Path(file).read_text(), sep=" ").tolist()
    if len(fx) != 4032:
        raise ValueError("fixture shape")
    samples = ((np.arange(4096) % 257 - 128) / 128.0).tolist()
    a, x = buf(2304), buf(48)
    h = 2166136261
    t = time.perf_counter_ns()
    if task == "campbell":
        for i in range(40):
            s = companion(fx, a, 24, (60.0+60.0*i)*0.10471975511965977)
            if roots(a, x, 48) != 24:
                raise ValueError("nonoscillatory benchmark pole")
            h = checksum(h, sorted(y*s for y in x[:24]), 24, 1000.0)
    elif task == "frf":
        for i in range(2000):
            response(fx, x, a, 24, 10.0+0.5*i)
            h = checksum(h, x, 48, 100000.0)
    elif task == "srs":
        for i in range(100):
            shock(samples, x, 4096, 10.0+4.0*i)
            h = checksum(h, x, 3, 1000000.0)
    else:
        raise ValueError("unknown workload")
    print(f"{(time.perf_counter_ns()-t)*1e-6:.9f} {h}")


if __name__ == "__main__":
    main()
