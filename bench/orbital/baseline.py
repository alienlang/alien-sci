"""Common scalar benchmark kernels for Python and the generated C, Rust, Go and JS arms.

The typed subset is intentionally small. Keep all arithmetic, stopping criteria,
coefficient order and packed storage in this file; emit.py supplies only syntax,
platform math, typed allocation, clock, and fixture IO. Kernels mirror the
public Alien algorithms on the common, validated benchmark input domain.
"""

from array import array
from math import asinh, atan2, exp, frexp, isfinite, ldexp, log, pow, sin, sqrt

F = W = array


def alloc(n: int) -> W:
    return array('d', [0.0]) * n


def fail() -> None:
    raise ArithmeticError('orbit benchmark solve failed')


def infinite() -> float:
    return float('inf')


def hash32(h: int, q: int) -> int:
    return ((h ^ (q & 4294967295)) * 16777619) & 4294967295


def scale2(x: float) -> float:
    if 1.0 <= x < 2.0:
        return 1.0
    return ldexp(1.0, max(-1022, frexp(x)[1] - 1))


def sq(x: float) -> float:
    return x * x


def norm(x: float, y: float, z: float) -> float:
    return sqrt((x*x + y*y) + z*z)


def maxf(x: float, y: float) -> float:
    return x if x > y else y


def minf(x: float, y: float) -> float:
    return x if x < y else y


def poly(z: float, c6: float, c5: float, c4: float, c3: float, c2: float, c1: float, c0: float) -> float:
    return c0-z*(c1-z*(c2-z*(c3-z*(c4-z*(c5-z*c6)))))


def universal(x: float, alpha: float, u: W) -> None:
    x2: float = x*x
    z: float = alpha*x2
    if abs(z) < 0.25:
        u[1] = x2*poly(z, 1.0/87178291200.0, 1.0/479001600.0, 1.0/3628800.0, 1.0/40320.0, 1.0/720.0, 1.0/24.0, 0.5)
        u[2] = (x*x2)*poly(z, 1.0/1307674368000.0, 1.0/6227020800.0, 1.0/39916800.0, 1.0/362880.0, 1.0/5040.0, 1.0/120.0, 1.0/6.0)
        u[0] = x-alpha*u[2]
    elif alpha > 0.0:
        k: float = sqrt(alpha)
        a: float = k*x
        u[0] = sin(a)/k
        u[1] = (2.0*sq(sin(0.5*a)))/alpha
        u[2] = (x-u[0])/alpha
    else:
        k: float = sqrt(-alpha)
        e: float = exp(0.5*(k*x))
        inv: float = 1.0/e
        d: float = e-inv
        u[0] = (d/(2.0*k))*(e+inv)
        u[1] = 0.5*sq(d/k)
        u[2] = (u[0]-x)/(-alpha)


def seed(t: float, alpha: float) -> float:
    if alpha < -1e-8:
        k: float = sqrt(-alpha)
        u: float = t*k
        if t < 0.5 and u < 0.5:
            return t
        if u >= 0.001:
            return log(1.0+u)/k
        return pow(6.0*t, 0.3333333333333333)
    if t < 0.5:
        return t
    return maxf(alpha*t, pow(6.0*t, 0.3333333333333333))


def kepler(s: F, dt: float, o: W, i: int, u: W) -> None:
    dist: float = norm(s[i], s[i+1], s[i+2])
    speed: float = 1.0/sqrt(dist)
    rx: float = s[i]/dist
    ry: float = s[i+1]/dist
    rz: float = s[i+2]/dist
    vx: float = s[i+3]/speed
    vy: float = s[i+4]/speed
    vz: float = s[i+5]/speed
    alpha: float = 2.0-((vx*vx+vy*vy)+vz*vz)
    tau: float = (dt/dist)*speed
    if alpha > 0.0:
        period: float = 6.283185307179586/(alpha*sqrt(alpha))
        q: float = tau/period
        if abs(q) >= 0.5:
            turns: int = int(q+(-0.5 if q < 0.0 else 0.5))
            tau = tau-period*float(turns)
    sign: float = -1.0 if tau < 0.0 else 1.0
    tau = abs(tau)
    if tau == 0.0:
        for j in range(6):
            o[i+j] = s[i+j]
        return
    sigma: float = sign*((rx*vx+ry*vy)+rz*vz)
    x: float = seed(tau, alpha)
    lo: float = 0.0
    hi: float = x
    for j in range(97):
        universal(hi, alpha, u)
        y: float = (u[0]+sigma*u[1])+u[2]
        if not isfinite(y) or y >= tau:
            break
        hi *= 2.0
        if j == 96:
            fail()
    for j in range(97):
        universal(x, alpha, u)
        y: float = ((u[0]+sigma*u[1])+u[2])-tau
        u0: float = 1.0-alpha*u[1]
        dr: float = (u0+sigma*u[0])+u[1]
        d2: float = sigma*u0+(1.0-alpha)*u[0]
        d: float = y/dr
        step: float = x-d/(1.0-(0.5*d)*(d2/dr))
        if y == 0.0 or abs(d) < 4e-16*x:
            break
        if j == 96:
            fail()
        lo = x if y < 0.0 else lo
        hi = hi if y < 0.0 else x
        mid: float = lo+0.5*(hi-lo)
        if mid == lo or mid == hi:
            x = mid
            break
        x = step if lo < step and step < hi else mid
    universal(x, alpha, u)
    f: float = 1.0-u[1]
    g: float = sign*(u[0]+sigma*u[1])
    px: float = f*rx+g*vx
    py: float = f*ry+g*vy
    pz: float = f*rz+g*vz
    rn: float = norm(px, py, pz)
    fd: float = (-sign*u[0])/rn
    gd: float = 1.0-u[1]/rn
    o[i] = dist*px
    o[i+1] = dist*py
    o[i+2] = dist*pz
    o[i+3] = speed*(fd*rx+gd*vx)
    o[i+4] = speed*(fd*ry+gd*vy)
    o[i+5] = speed*(fd*rz+gd*vz)


def aux(x: float, ll: float, d: float) -> float:
    return sqrt(d+sq(ll*x))


def eta(lx: float, y: float, d: float) -> float:
    return d/(y+lx) if lx > 0.0 else y-lx


def hyp(q: float) -> float:
    term: float = 1.0
    acc: float = 1.0
    for i in range(64):
        j: float = float(i)
        term = (q*term)*((j+3.0)/(j+2.5))
        out: float = acc+term
        if out == acc:
            return out
        acc = out
    return acc


def x_minus_ly(x: float, ll: float, y: float, d: float) -> float:
    if x*ll > 0.0:
        return d*(((1.0+sq(ll))*sq(x)-sq(ll))/(x+ll*y))
    return x-ll*y


def tof(x: float, ll: float, d: float, m: float) -> float:
    y: float = aux(x, ll, d)
    e: float = eta(ll*x, y, d)
    u: float = (1.0-x)*(1.0+x)
    mp: float = m*3.141592653589793
    if x > 0.8 and x < 1.2:
        om: float = d/(1.0+ll) if ll > 0.0 else 1.0-ll
        q: float = 0.5*(om-x*e)
        t0: float = 0.5*((sq(e)*e)*1.3333333333333333*hyp(q)+(4.0*ll)*e)
        return t0 if m == 0.0 else t0+mp/(u*sqrt(u))
    if u > 0.0:
        w: float = sqrt(u)
        psi: float = atan2(e*w, x*y+ll*u)
        return ((psi+mp)/w-x_minus_ly(x, ll, y, d))/u
    w: float = sqrt(-u)
    psi: float = asinh(e*w)
    return (x_minus_ly(x, ll, y, d)-psi/w)/(-u)


def derivatives(x: float, ll: float, d: float, time: float, a: W) -> None:
    y: float = aux(x, ll, d)
    u: float = (1.0-x)*(1.0+x)
    l2: float = sq(ll)
    l3: float = ll*l2
    iy: float = 1.0/y
    iy3: float = sq(iy)*iy
    d1: float = (((3.0*time)*x-2.0)+(2.0*l3)*(x*iy))/u
    d2: float = ((3.0*time+(5.0*x)*d1)+(2.0*l3)*(d*iy3))/u
    d3: float = ((8.0*d1+(7.0*x)*d2)-((6.0*l3)*l2)*((d*x)*(sq(iy)*iy3)))/u
    a[0] = d1
    a[1] = d2
    a[2] = d3


def min_time_x(ll: float, d: float, m: float, a: W) -> float:
    x: float = 0.1
    lo: float = 0.0
    hi: float = 1.0
    for j in range(97):
        t: float = tof(x, ll, d, m)
        derivatives(x, ll, d, t, a)
        if abs(a[0]) < 3e-15*t:
            return x
        if a[0] < 0.0:
            lo = x
        else:
            hi = x
        mid: float = 0.5*(lo+hi)
        n: float = a[0]/a[1]
        step: float = x-n/(1.0-0.5*(n*(a[2]/a[1])))
        if mid == lo or mid == hi:
            return mid
        x = step if lo < step and step < hi else mid
    fail()
    return -2.0


def seed_zero(target: float, ll: float, d: float, t1: float) -> float:
    t0: float = tof(0.0, ll, d, 0.0)
    if target >= t0:
        return pow(t0/target, 0.6666666666666666)-1.0
    if target < t1:
        l5: float = ll*sq(sq(ll))
        return 1.0+((2.5*t1)/(1.0-l5))*((t1-target)/target)
    return pow(target/t0, 0.6931471805599453/log(t1/t0))-1.0


def solve_lam(target: float, ll: float, d: float, m: float, a: W) -> float:
    lo: float = -1.0
    hi: float = 1.0
    x: float = 0.0
    if m == 0.0:
        t1: float = tof(1.0, ll, d, 0.0)
        if target == t1:
            return 1.0
        x = seed_zero(target, ll, d, t1)
        if target < t1:
            hi = 2.0
            while tof(hi, ll, d, 0.0) > target:
                hi *= 2.0
                if hi > 2e16:
                    fail()
    else:
        lo = min_time_x(ll, d, m, a)
        tmin: float = tof(lo, ll, d, m)
        if target < tmin:
            fail()
        if target == tmin:
            return lo
        s: float = pow((2.5464790894703255*target)/m, 0.6666666666666666)
        x = (s-1.0)/(s+1.0)
    if x <= lo or x >= hi:
        x = 0.5*(lo+hi)
    for j in range(97):
        tt: float = tof(x, ll, d, m)
        delta: float = tt-target
        if abs(delta) < 2e-15*target:
            return x
        if (delta > 0.0 if m == 0.0 else delta < 0.0):
            lo = x
        else:
            hi = x
        mid: float = lo+0.5*(hi-lo)
        step: float = 0.0
        if m == 0.0 and abs(x-1.0) < 0.01:
            slope: float = (tof(x+1e-6, ll, d, 0.0)-tof(x-1e-6, ll, d, 0.0))/2e-6
            step = x-delta/slope
        else:
            derivatives(x, ll, d, tt, a)
            n: float = delta/a[0]
            q: float = n*(a[1]/a[0])
            top: float = n*(1.0-0.5*q)
            bot: float = (1.0-q)+(0.5*sq(q)-0.16666666666666666*(sq(n)*(a[2]/a[0])))
            step = x-top/bot
        if mid == lo or mid == hi:
            if abs(delta) < 2e-13*target:
                return x
            break
        x = step if lo < step and step < hi else mid
    fail()
    return -2.0


def lambert(row: F, m: float, out: W, i: int, j: int, a: W) -> None:
    mag: float = maxf(maxf(maxf(abs(row[i]),abs(row[i+1])),abs(row[i+2])),
                        maxf(maxf(abs(row[i+3]),abs(row[i+4])),abs(row[i+5])))
    scale: float = scale2(mag)
    ax: float = row[i]/scale
    ay: float = row[i+1]/scale
    az: float = row[i+2]/scale
    bx: float = row[i+3]/scale
    by: float = row[i+4]/scale
    bz: float = row[i+5]/scale
    r1: float = norm(ax,ay,az)
    r2: float = norm(bx,by,bz)
    c: float = norm(ax-bx,ay-by,az-bz)
    s: float = 0.5*((r1+r2)+c)
    hx: float = ay*bz-az*by
    hy: float = az*bx-ax*bz
    hz: float = ax*by-ay*bx
    h: float = norm(hx,hy,hz)
    sign: float = -1.0 if hz < 0.0 else 1.0
    hx = sign*(hx/h)
    hy = sign*(hy/h)
    hz = sign*(hz/h)
    ax /= r1
    ay /= r1
    az /= r1
    bx /= r2
    by /= r2
    bz /= r2
    dab: float = sqrt(r1)*sqrt(r2)
    d: float = c/s
    ll: float = sign*((0.5*dab)/s)*norm(ax+bx,ay+by,az+bz)
    sigma: float = (dab/c)*norm(ax-bx,ay-by,az-bz)
    rho: float = (r1-r2)/c
    sphys: float = s*scale
    speed: float = 1.0/sqrt(sphys)
    t: float = 1.4142135623730951*((row[i+6]/sphys)*speed)
    x: float = solve_lam(t,ll,d,m,a)
    y: float = aux(x,ll,d)
    minus: float = x_minus_ly(x,ll,y,d)
    plus: float = ll*y+x
    g: float = 0.7071067811865476*speed
    g1: float = g*(s/r1)
    g2: float = g*(s/r2)
    vr1: float = g1*(-minus-rho*plus)
    vr2: float = g2*(minus-rho*plus)
    vt: float = sigma*eta(-(ll*x),y,d)
    vt1: float = g1*vt
    vt2: float = g2*vt
    out[j] = vr1*ax+vt1*(hy*az-hz*ay)
    out[j+1] = vr1*ay+vt1*(hz*ax-hx*az)
    out[j+2] = vr1*az+vt1*(hx*ay-hy*ax)
    out[j+3] = vr2*bx+vt2*(hy*bz-hz*by)
    out[j+4] = vr2*by+vt2*(hz*bx-hx*bz)
    out[j+5] = vr2*bz+vt2*(hx*by-hy*bx)


def accel(x: float, y: float, z: float, work: W, i: int) -> None:
    rho: float = norm(x,y,z)
    s: float = z/rho
    mu_r2: float = (-1.0/rho)/rho
    rr: float = 1.0/rho
    rp: float = rr*rr
    p0: float = 1.0
    p1: float = s
    d0: float = 0.0
    d1: float = 1.0
    rad: float = 0.0
    polar: float = 0.0
    for n in range(2,5):
        j: float = float(n)
        a: float = 2.0*j-1.0
        c: float = j-1.0
        p: float = (a*(s*p1)-c*p0)/j
        d: float = (a*(p1+s*d1)-c*d0)/j
        coef: float = 0.00108262668 if n == 2 else (-2.5324e-6 if n == 3 else (-1.6196e-6 if n == 4 else 0.0))
        q: float = rp*coef
        rad += (j+1.0)*(q*p)
        polar += q*d
        rp *= rr
        p0 = p1
        p1 = p
        d0 = d1
        d1 = d
    q: float = mu_r2*((1.0-rad)-s*polar)
    work[i] = q*(x/rho)
    work[i+1] = q*(y/rho)
    work[i+2] = q*s+mu_r2*polar


def weighted(tab: F, off: int, work: F, j: int, n: int) -> float:
    acc: float = 0.0
    for i in range(n):
        c: float = tab[off+i]
        if c != 0.0:
            acc += c*work[6*i+j]
    return acc


def predict(s: F, h: float, tab: F, off: int, work: F, n: int, j: int) -> float:
    return s[j]+h*weighted(tab,off,work,j,n)


def dop_step(tab: F, s: F, out: W, work: W, h: float) -> float:
    off: int = 0
    for i in range(12):
        ix: int = 6*i
        work[ix] = predict(s,h,tab,off,work,i,3)
        work[ix+1] = predict(s,h,tab,off,work,i,4)
        work[ix+2] = predict(s,h,tab,off,work,i,5)
        accel(predict(s,h,tab,off,work,i,0),predict(s,h,tab,off,work,i,1),
              predict(s,h,tab,off,work,i,2),work,ix+3)
        off += i
    e5: float = 0.0
    e3: float = 0.0
    for j in range(6):
        out[j] = predict(s,h,tab,66,work,12,j)
        scale: float = 1e-15+4e-13*maxf(abs(s[j]),abs(out[j]))
        e5 += sq(weighted(tab,78,work,j,12)/scale)
        e3 += sq(weighted(tab,90,work,j,12)/scale)
    denom: float = 6.0*(e5+0.01*e3)
    if not isfinite(e5) or not isfinite(e3) or not isfinite(denom):
        return infinite()
    if e5 == 0.0 and e3 == 0.0:
        return 0.0
    return (abs(h)*e5)/sqrt(denom)


def dop(tab: F, inp: F, out: W, i: int, dt: float, state: W, nexts: W, work: W) -> None:
    for k in range(6):
        state[k] = inp[i+k]
    elapsed: float = 0.0
    lost: float = 0.0
    max_h: float = 0.2
    h0: float = max_h
    for attempt in range(1000000):
        left: float = (dt-elapsed)+lost
        h: float = minf(left,h0)
        inc: float = h-lost
        nxt: float = elapsed+inc
        err: float = dop_step(tab,state,nexts,work,h)
        factor: float = 0.2 if not isfinite(err) else (5.0 if err == 0.0 else maxf(0.2,minf(5.0,0.9*pow(err,-0.125))))
        if isfinite(err) and err <= 1.0:
            for k in range(6):
                state[k] = nexts[k]
            if h == left:
                for k in range(6):
                    out[i+k] = state[k]
                return
            h0 = minf(max_h,h*factor)
            lost = (nxt-elapsed)-inc
            elapsed = nxt
        else:
            h0 = h*minf(factor,0.5)
    fail()


def yoshida(tab: F, s: F, o: W, i: int, dt: float, work: W) -> None:
    h: float = dt/2560.0
    x: float = s[i]
    y: float = s[i+1]
    z: float = s[i+2]
    vx: float = s[i+3]
    vy: float = s[i+4]
    vz: float = s[i+5]
    for it in range(2560):
        prev: float = 0.0
        for j in range(16):
            w: float = 0.0 if j == 15 else tab[14-j if j > 7 else j]
            kick: float = (h*0.5)*(prev+w)
            drift: float = h*w
            accel(x,y,z,work,0)
            vx += kick*work[0]
            vy += kick*work[1]
            vz += kick*work[2]
            if j != 15:
                x += drift*vx
                y += drift*vy
                z += drift*vz
            prev = w
    o[i] = x
    o[i+1] = y
    o[i+2] = z
    o[i+3] = vx
    o[i+4] = vy
    o[i+5] = vz


def bench_k(s: F, dt: F, out: W, n: int) -> None:
    u: W = alloc(3)
    for i in range(n):
        kepler(s,dt[i],out,6*i,u)


def bench_l(rows: F, revs: F, out: W, n: int) -> None:
    tr: W = alloc(3)
    for i in range(n):
        lambert(rows,revs[i],out,7*i,6*i,tr)


def bench_d(tab: F, s: F, dt: F, out: W, n: int) -> None:
    st: W = alloc(6)
    nxt: W = alloc(6)
    work: W = alloc(72)
    for i in range(n):
        dop(tab,s,out,6*i,dt[i],st,nxt,work)


def bench_y(tab: F, s: F, dt: F, out: W, n: int) -> None:
    work: W = alloc(3)
    for i in range(n):
        yoshida(tab,s,out,6*i,dt[i],work)


def checksum(xs: F, n: int) -> int:
    h: int = 2166136261
    for i in range(n):
        x: float = xs[i]
        if not isfinite(x) or abs(x) >= 10000.0:
            fail()
        q: int = int(abs(x)*16384.0+0.5)
        h = hash32(h, -q if x < 0.0 else q)
    return h
