"""NumPy comparison arm. Elementwise stencils and ordered reductions, no BLAS."""
from math import fsum, isfinite, sqrt
from time import perf_counter_ns

import numpy as np

W = M = 256
K = 128
N = 262144
BASIS = 2166136261


def samples(seed, n):
    for _ in range(n):
        seed = (seed * 48271 + 1) % 2147483647
        yield ((seed % 2048) - 1024) / 2048.0


def check(a, h=BASIS):
    v = a.ravel()
    if not np.all(np.abs(v) < 2000):
        raise ValueError("nonfinite or unquantizable lane")
    q = (np.abs(v) * 1_000_000 + 0.5).astype(np.int32)
    q[v < 0] *= -1
    for code in q.tolist():
        h = ((h ^ (code & 0xffffffff)) * 16777619) & 0xffffffff
    return h


def norm(x, y):
    a, b = np.abs(x), np.abs(y)
    m = np.maximum(a, b)
    q = np.divide(np.minimum(a, b), m, out=np.zeros_like(m), where=m != 0)
    return m * np.sqrt(1 + q*q)


def gradient(u, a, b):
    np.subtract(u[:, 1:], u[:, :-1], out=a[:, :-1])
    np.subtract(u[1:, :], u[:-1, :], out=b[:-1, :])


def adjoint(p, q, left, up):
    left[:, 1:] = p[:, :-1]
    up[1:, :] = q[:-1, :]
    return (left + up) - (p + q)


def rof():
    tau, lam, shrink = 0.35, 0.13, 0.9999999999999991
    y = np.fromiter(samples(501, W*W), dtype=np.float64, count=W*W).reshape(W,W) * 0.5
    y[:, 128:] += 1.0
    u, bar = y.copy(), y.copy()
    p, q, a, b, left, up = (np.zeros_like(y) for _ in range(6))
    for _ in range(80):
        gradient(bar, a, b)
        p += tau*a
        q += tau*b
        r2, rad = p*p+q*q, shrink*lam
        scale = np.divide(rad, np.sqrt(r2), out=np.ones_like(r2), where=r2 > rad*rad)
        p *= scale
        q *= scale
        updated = u + (tau/1.35)*((y-u)-adjoint(p,q,left,up))
        bar, u = updated + (updated-u), updated
    gradient(u, a, b)
    term = lam*norm(a,b)
    dot = a*p + b*q
    e = (u-y) + adjoint(p,q,left,up)
    gap = fsum((0.5*(e*e) + (np.maximum(0,term-dot) + 3.552713678800501e-15*term)).ravel())
    if not isfinite(gap):
        raise ValueError("ROF gap")
    return check(u)


def mv(matrix, x):
    return np.cumsum(matrix*x, axis=1)[:, -1]


def dot(x, y):
    return np.cumsum(x*y)[-1]


def soft(x, t):
    return np.copysign(np.maximum(0, np.abs(x)-t), x)


def lasso():
    draws = np.fromiter(samples(313, M*K+M), dtype=np.float64, count=M*K+M)
    a = draws[:M*K].reshape(M,K) / 16
    ix = np.arange(K)
    a[ix,ix] += 0.25 + (ix % 16) / 8
    divisor = float(np.max(np.abs(a)))
    a /= divisor
    b = draws[M*K:] / divisor
    penalty = (0.01/divisor)/divisor
    at = np.ascontiguousarray(a.T)
    x = np.zeros(K)
    y = x.copy()
    step = 1.0 / np.max(np.cumsum(at*at, axis=1)[:, -1])
    scale = max(penalty, np.max(np.abs(mv(at,mv(a,x)-b))))
    theta = 1.0
    for _ in range(120):
        g = mv(at,mv(a,y)-b)
        for _ in range(64):
            z = soft(y-step*g, step*penalty)
            d = z-y
            ad = mv(a,d)
            if step*dot(ad,ad) <= 1.000000000000002*dot(d,d):
                break
            step *= 0.5
        else:
            raise ValueError("FISTA majorization")
        if dot(y-z,z-x) > 0:
            theta, y = 1.0, z
        else:
            t = 0.5*(1+sqrt(1+4*(theta*theta)))
            y = z+((theta-1)/t)*(z-x)
            theta = t
        x = z
    r = np.max(np.abs(x-soft(x-step*mv(at,mv(a,x)-b),step*penalty)))
    if not isfinite(r/step/scale):
        raise ValueError("FISTA residual")
    return check(x)


def tv(y, x, lam):
    yy = memoryview(y)
    start = k = km = kp = 0
    lo, hi, um, up = yy[0]-lam, yy[0]+lam, lam, -lam
    while True:
        take = 0
        if k == len(yy)-1:
            if um < 0:
                take = -1
            elif up > 0:
                take = 1
            else:
                x[start:k+1] = lo + um/(k-start+1)
                return
        else:
            a, b = um+(yy[k+1]-lo), up+(yy[k+1]-hi)
            if a < -lam:
                take = -1
            elif b > lam:
                take = 1
            else:
                k += 1
                um, up = a, b
                if a >= lam:
                    km, lo, um = k, lo+(a-lam)/(k-start+1), lam
                if b <= -lam:
                    kp, hi, up = k, hi+(b+lam)/(k-start+1), -lam
        if take:
            end, v = (km,lo) if take < 0 else (kp,hi)
            x[start:end+1] = v
            k = km = kp = start = end+1
            lo, hi = (yy[k],yy[k]+(lam+lam)) if take < 0 else (yy[k]-(lam+lam),yy[k])
            um, up = lam, -lam


def sift(a, i, n, v):
    l = 2*i+1
    while l < n:
        j = l+1 if l+1 < n and a[l+1] > a[l] else l
        if a[j] <= v:
            break
        a[i], i = a[j], j
        l = 2*i+1
    a[i] = v


def simplex(y, x, r):
    n, top = len(y), float(np.max(y))
    x[:] = np.minimum(r, top-y)/r
    a = memoryview(x)
    for i in range(n//2-1,-1,-1):
        sift(a,i,n,a[i])
    for i in range(n-1,0,-1):
        v,a[i] = a[i],a[0]
        sift(a,0,i,v)
    prev = spent = c = 0.0
    for i in range(1,n+1):
        delta = ((1-spent)+c)/i
        if i == n or a[i]-prev >= delta:
            break
        v = i*(a[i]-prev)-c
        s = spent+v
        c,spent,prev = (s-spent)-v,s,a[i]
    for pass_index in range(2):
        x[:] = r*np.maximum(0,(prev-(top-y)/r)+delta)
        residual = 1-fsum(x/r)
        active = np.count_nonzero(x > 0)
        if pass_index == 0 and active and abs(residual) > 1e-14:
            delta += residual/active
        else:
            if not abs(residual) < 1e-13:
                raise ValueError("simplex mass")
            break


def chains():
    y = np.fromiter(samples(711,N), dtype=np.float64, count=N)
    y.reshape(-1,1024)[:,512:] += 0.5
    x = np.empty_like(y)
    tv(y,x,0.09)
    h = check(x)
    simplex(y,x,32768.0)
    return check(x,h)


if __name__ == '__main__':
    t0 = perf_counter_ns()
    a = rof()
    t1 = perf_counter_ns()
    b = lasso()
    t2 = perf_counter_ns()
    c = chains()
    t3 = perf_counter_ns()
    print(t1-t0,t2-t1,t3-t2,a,b,c)
