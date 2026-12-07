"""Scalar Python baseline, with NumPy loading the shared binary64 coefficients."""
import math
import sys
import time

import numpy as np

R = 8.31446261815324
P0 = 101325.0
DATA = np.loadtxt(sys.argv[1], dtype=np.float64).tolist()


def poly(t, a, b, c, d, e):
    return a + t * (b + t * (c + t * (d + t * e)))


def hr(a, t):
    return a[5] + t * poly(t, a[0], a[1]*.5, a[2]/3, a[3]*.25, a[4]*.2)


def sr(a, t, lt):
    return poly(t, a[6]+a[0]*lt, a[1], a[2]*.5, a[3]/3, a[4]*.25)


def cp(a, t):
    return poly(t, a[0], a[1], a[2], a[3], a[4])


def aggregate(x, total, off):
    a = [0.0]*7
    for k in range(7):
        z = 0.0
        for i in range(12):
            z += x[i]*DATA[i][off+k]
        a[k] = z/total
    return a


def hinv(a, goal, lo, hi):
    l, h = R*hr(a, lo), R*hr(a, hi)
    if goal < l or goal > h:
        return -1
    if goal == l:
        return lo
    if goal == h:
        return hi
    t = lo+(hi-lo)*((goal-l)/(h-l))
    for i in range(65):
        f = R*hr(a, t)-goal
        if f == 0 or i == 64:
            return t
        if f < 0:
            lo = t
        else:
            hi = t
        mid, new = .5*(lo+hi), t-f/(R*cp(a, t))
        if mid == lo or mid == hi:
            other = hi if t == lo else lo
            return other if abs(R*hr(a, other)-goal) < abs(f) else t
        t = new if lo < new < hi else mid
    raise ArithmeticError('energy inverse exhausted')


def mix_one(j):
    t, p = 300+(j % 257)*(4699.0/256), 100000+(j % 9)*20000
    x, total = [0.0]*12, 0.0
    for i in range(12):
        x[i] = (1.73 if i == j % 12 else 0 if i == (j+1) % 12 else .125)/1.73
        total += x[i]
    a = aggregate(x, total, 10 if t > 1000 else 3)
    c, h, u = cp(a, t), R*hr(a, t), R*(hr(a, t)-t)
    gamma, mass, mix = c/(c-1), 0.0, 0.0
    for i in range(12):
        y = x[i]/total
        if y > 0:
            mix -= y*math.log(y)
        mass += x[i]*DATA[i][2]
    mass /= total
    entropy = R*(sr(a, t, math.log(t))+(mix-(math.log(p)-11.52608845149651)))
    sound = math.sqrt((R*(gamma*t))/mass)
    back = hinv(aggregate(x, total, 3), h, 200, 1000)
    if back < 0:
        back = hinv(aggregate(x, total, 10), h, 1000.0000000000001, 5000)
    if back < 0:
        raise ArithmeticError('energy outside NASA inverse')
    return int(.5+1000*(back+sound+R*c+.1*entropy+.0001*(h+u)+10*gamma+100*mass))


def positive(a, b, c):
    return 2*c/(b+math.sqrt(b*b+4*(a*c)))


def at_oxygen(f, g, x, q, factor):
    c, bh, _, bn, _, _ = f
    base, half = .5*g[1], .5*g[0]
    z = x+(base+(g[4]-g[5]))
    cr = math.exp(-abs(z))
    ratio = cr/factor if z > 0 else factor*cr
    big = c/(1+ratio)
    small = ratio*big
    co, co2 = (small, big) if z > 0 else (big, small)
    rw, rh = factor*math.exp(x+(base+(g[0]-g[3]))), math.exp(half-g[9])
    roh = factor*math.exp(x+(base+(half-g[8])))
    hy = positive(2*(1+rw), rh+roh, q*bh)
    h2 = hy*hy/q
    w, h, oh = rw*h2, rh*(hy/q), roh*(hy/q)
    hd = (4*h2*(w+oh)+(w*(h+oh)+h*oh))/(4*(h2+w)+(h+oh))
    rn = factor*math.exp(x+(base+(.5*g[2]-g[11])))
    ny = positive(2, rn, q*bn)
    n2, no = ny*ny/q, rn*(ny/q)
    nd = (4*n2/(4*n2+no))*no
    o2, o = (factor*factor)*math.exp(2*x)/q, factor*math.exp(x+(base-g[10]))/q
    cd = (co/c)*co2 if c > 0 else 0
    return ((h2, o2, n2, w, co, co2, 0., 0., oh, h, o, no),
            (2*o2+o)+((co+2*co2)+((w+oh)+no)), ((4*o2+o)+cd)+(hd+nd))


def oxygen_root(f, g, q):
    hi0 = .5*math.log(.5*(q*f[2]))
    lo, hi, x, factor, refine = hi0-300, hi0+.001, hi0-3, 1., False
    for _ in range(96):
        y, o, derivative = at_oxygen(f, g, x, q, factor)
        residual = o-f[2]
        if abs(residual) < 1.2e-15*f[2]:
            return y
        delta = residual/derivative
        if residual < 0:
            lo = x
        else:
            hi = x
        mid, trial = .5*(lo+hi), x-delta
        if mid == lo or mid == hi or refine:
            if not abs(delta) < 1e-8:
                raise ArithmeticError('oxygen balance below resolution')
            refine = True
            factor *= math.exp(-delta)
        else:
            x = trial if lo < trial < hi else mid
    raise ArithmeticError('oxygen balance did not converge')


def thermal(f, t):
    h, g, lt = [0.0]*12, [0.0]*12, math.log(t)
    for i in range(12):
        a = DATA[i][10 if t > 1000 else 3:]
        h[i] = hr(a, t)
        g[i] = h[i]/t-sr(a, t, lt)
    q = f[4]/(f[0]+.5*(f[2]+(f[1]+f[3])))
    for _ in range(96):
        y = oxygen_root(f, g, q)
        n = 0.0
        for a in y:
            n += a
        new = f[4]/n
        if abs(q-new) < 2e-15*new:
            total = 0.
            for i in range(12):
                total += h[i]*y[i]
            return total-f[5], y
        q = new
    raise ArithmeticError('pressure balance did not converge')


def flame_one(i):
    fuel = (6, 0, 7)[i % 3]
    c, h = ((1., 4.), (0., 2.), (3., 8.))[i % 3]
    t0, p = 298.15+.9375*(i % 129), (100000+1250*(i % 121))/P0
    phi = .70+(i % 111)*.005
    o2 = (c+.25*h)/phi
    n2 = o2*3.76
    initial = (o2*hr(DATA[1][3:], t0)+n2*hr(DATA[2][3:], t0))+hr(DATA[fuel][3:], t0)
    f = c, h, 2*o2, 2*n2, p, initial
    lo, hi = t0, 3500.0
    fl, _ = thermal(f, lo)
    fh, _ = thermal(f, hi)
    tol = 4e-14*max(abs(initial), p/(p/((1+(o2+n2))*t0)))
    prev = 0
    for _ in range(96):
        t = lo+(hi-lo)*(fl/(fl-fh))
        if not lo < t < hi:
            t = .5*(lo+hi)
        residual, y = thermal(f, t)
        if abs(residual) < tol:
            checksum = t
            for k in range(12):
                checksum += (k+1)*y[k]
            return int(.5+1000*checksum)
        if residual < 0:
            lo, fl = t, residual
            if prev == -1:
                fh *= .5
            prev = -1
        else:
            hi, fh = t, residual
            if prev == 1:
                fl *= .5
            prev = 1
    raise ArithmeticError('thermal balance did not converge')


def main():
    for i in range(500):
        mix_one(i)
        flame_one(i)
    start = time.perf_counter_ns()
    m = sum(mix_one(i) for i in range(25000))
    end = time.perf_counter_ns()
    start_f = time.perf_counter_ns()
    f = sum(flame_one(i) for i in range(2000))
    print(end-start, time.perf_counter_ns()-start_f, m, f)


if __name__ == '__main__':
    main()
