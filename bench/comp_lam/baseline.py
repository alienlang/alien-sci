"""Vectorized NumPy implementation of the matched composite mechanics sweeps."""
import time

import numpy as np


def sq(x):
    return x * x


def solve(a, b):
    """Diagonal equilibrium and the same 6x6 Cholesky/triangular loops in batches."""
    s = np.sqrt(np.diagonal(a, axis1=-2, axis2=-1))
    l = np.zeros_like(a)
    for i in range(6):
        for j in range(i + 1):
            x = np.ones(len(a)) if i == j else a[:, i, j] / s[:, i] / s[:, j]
            for k in range(j):
                x -= l[:, i, k] * l[:, j, k]
            l[:, i, j] = np.sqrt(x) if i == j else x / l[:, j, j]
    b /= s
    for i in range(6):
        for j in range(i):
            b[:, i] -= l[:, i, j] * b[:, j]
        b[:, i] /= l[:, i, i]
    for i in range(5, -1, -1):
        for j in range(i + 1, 6):
            b[:, i] -= l[:, j, i] * b[:, j]
        b[:, i] /= l[:, i, i]
    return b / s


def root(a, b):
    h = 0.5 * b
    d = np.sqrt(sq(h) + a)
    return np.where(h < 0, (d - h) / a, 1 / (d + h))


def laminate(n):
    i = np.arange(n)[:, None]
    j = np.arange(8)[None, :]
    e = 12 + 0.01 * (i % 23)
    d = 1 - 0.04 * 3 / e
    q1, q2, g = e / d, 3 / d, 1.1
    q12 = 0.2 * q2
    u, v = q1 - q12 - 2 * g, q2 - q12 - 2 * g
    theta = 0.08 * (j - 3) + 0.002 * (i % 37)
    c, s = np.cos(theta), np.sin(theta)
    x, y, z = sq(c), sq(s), c * s
    w = (u + v) * sq(z)
    q = np.stack((q1*x+q2*y-w, q1*y+q2*x-w, q12+w, g+w, z*(u*x-v*y), z*(u*y-v*x)), axis=-1)
    mid = (j - 7.5) * 0.05
    zero = np.zeros((n, 6))
    pack = np.concatenate((np.sum(0.1*q, axis=1), zero, np.sum(q*(0.1*(sq(mid)+sq(0.05)/12))[..., None], axis=1)), axis=-1)
    p = np.arange(6)
    order = np.array([[0,2,4],[2,1,5],[4,5,3]])
    a = pack[:, 6*(p[:, None]//3+p[None, :]//3)+order[p[:, None]%3,p[None, :]%3]]
    th = 0.025 * (i[:, 0] % 65)
    c0, s0 = np.cos(th), np.sin(th)
    b = np.stack((sq(c0), sq(s0), c0*s0, zero[:, 0], zero[:, 0], zero[:, 0]), axis=-1)
    ex, ey, gamma, *_ = solve(a, b).T[:, :, None]
    mirror = np.r_[np.arange(8), np.arange(7,-1,-1)]
    x, y, z = (x[:, mirror] for x in (x, y, z))
    e1, e2 = x*ex+y*ey+z*gamma, y*ex+x*ey-z*gamma
    s1, s2 = q1*e1+q12*e2, q12*e1+q2*e2
    tau = g*(2*z*(ey-ex)+(x-y)*gamma)/3
    a0, b0 = s1/np.sqrt(80), s2/np.sqrt(35)
    tw = root(sq(a0)+sq(b0)-0.8*a0*b0+sq(tau), -0.025*s1+(2/35)*s2)
    ft = np.where(s1 >= 0, np.sqrt(sq(s1/10)+sq(tau)), -s1/8)
    mc = np.where(s2 < 0, root(sq(s2/4)+sq(tau),(sq(7/4)-1)*(s2/7)), 1/np.sqrt(sq(s2/5)+sq(tau)))
    fi = np.full_like(ft, np.inf)
    np.divide(1, ft, out=fi, where=ft > 0)
    return a[:,0,0]+a[:,3,3]+(np.min(tw,axis=1)+np.min(np.minimum(fi,mc),axis=1))


def plate(n):
    i = np.arange(n)[:, None, None]
    a, b = 1+0.013*(i%23), 1+0.009*(i%17)
    d1, d2, q = 1+0.03*(i%13), 0.8+0.02*(i%11), 1+0.01*(i%31)
    u, v = np.pi*np.arange(1,26)[None,:,None], np.pi*np.arange(1,26)[None,None,:]
    kx, ky = u/a, v/b
    x, y = sq(kx), sq(ky)
    k = d1*sq(x)+1.68*x*y+d2*sq(y)
    cr = np.min(k/(x+0.2*y), axis=(1,2))
    x, y, kx, ky, u, v, k = (z[:,::2,::2] for z in (x,y,kx,ky,u,v,k))
    g = ((q*(4/u))*(4/v))/k
    t = g*np.sin(0.41*u)*np.sin(0.37*v)
    w = np.sum(t, axis=(1,2))
    mx = np.sum((d1*x+0.22*y)*t, axis=(1,2))
    my = np.sum((0.22*x+d2*y)*t, axis=(1,2))
    mxy = np.sum(-0.62*g*kx*ky*np.cos(0.41*u)*np.cos(0.37*v), axis=(1,2))
    return (w+0.001*(mx+my+mxy))+0.01*cr


NODES = np.array([.9956571630258081,.9739065285171717,.9301574913557082,.8650633666889845,
    .7808177265864169,.6794095682990244,.5627571346686047,.4333953941292472,.2943928627014602,.1488743389816312])
WEIGHTS = np.array([.011694638867371874,.03255816230796473,.054755896574352,.07503967481091995,
    .09312545458369761,.10938715880229764,.12349197626206585,.13470921731147333,.14277593857706008,.1477391049013385])
GAUSS = np.array([.06667134430868814,.1494513491505806,.21908636251598204,.26926671930999635,.29552422471475287])


def density(x, load, kind):
    u = 1-x
    g = np.empty_like(x)
    ct = kind % 2 == 0
    z, v = x[ct], u[ct]
    g[ct] = (2+z)*(.886+z*(4.64+z*(-13.32+z*(14.72-5.6*z))))/(v*np.sqrt(v))
    z, v = x[~ct], u[~ct]
    g[~ct] = 3*np.sqrt(z)*(1.99-z*v*(2.15+z*(-3.93+2.7*z)))/((2+4*z)*v*np.sqrt(v))
    k = load*g
    numerator = np.where((kind >= 2)[:,None], .82*(45-k), 1)
    return numerator/(1e-8*np.power(.82*k,2.7))


def fracture(n):
    i = np.arange(n)
    a = .27+.001*(i%31)
    b, load = a+.07+.001*(i%17), (1.8+.03*(i%19))[:,None]
    mid, h = ((a+b)*.5)[:,None], ((b-a)*.5)[:,None]
    t = h*NODES
    pair = density(mid-t,load,i%4)+density(mid+t,load,i%4)
    k = .1494455540029169*density(mid,load,i%4)[:,0]+np.sum(WEIGHTS*pair,axis=1)
    g = np.sum(GAUSS*pair[:,1::2],axis=1)
    if not np.all(np.abs(k-g) <= 1.2e-14*k):
        raise ArithmeticError('quadrature exceeded one panel')
    return (h[:,0]*k)*1e-7


def checksum(fn, n):
    v = 1e7*fn(n)+.123456789
    if not np.all(np.isfinite(v)):
        raise ArithmeticError('nonfinite benchmark output')
    return np.sum(v.astype(np.int64), dtype=np.int64)


def main():
    ns, sums = [], []
    for fn, n in ((laminate,5000),(plate,400),(fracture,10000)):
        warm = checksum(fn,n)
        start = time.perf_counter_ns()
        value = checksum(fn,n)
        ns.append(time.perf_counter_ns()-start)
        if warm != value:
            raise ArithmeticError('unstable checksum')
        sums.append(value)
    print(*ns,*sums)


if __name__ == '__main__':
    main()
