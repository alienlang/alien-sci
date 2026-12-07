"""Matched scalar math over a NumPy float64 fixture; no algorithmic vectorization."""
import math
import time
import numpy as np

H = (0,11000,20000,32000,47000,51000,71000)
T = (288.15,216.65,216.65,228.65,270.65,270.65,214.65)
P = (101325,22632.06397346293,5474.88866967778,868.0186847552274,110.90630555496588,66.93887311868727,3.9564204280407287)
L = (-.0065,0,.001,.0028,0,-.0028,-.002)
MOL = (1,.999996,.999989,.999971,.999941,.999909,.999870,.999829,.999786,.999741,.999694,.999641,.999579)
GAS, R0, G0 = 8314.32/28.9644, 6356766, 9.80665

def log_one(x):
    if abs(x) > .25:
        return math.log(1+x)
    y = x/(2+x)
    yy, p = y*y, 0.0
    for j in range(21, 1, -2):
        p = 1/j + yy*p
    return (2*y)*(1+yy*p)

def exp_one(x):
    if abs(x) > .25:
        return math.exp(x)-1
    p = 1.0
    for j in range(16, 1, -1):
        p = 1+x*p/j
    return x*p

def p7(x):
    return ((x*x)*x)*math.sqrt(x)

def impact(m):
    mm, sonic = m*m, p7(1.2)-1
    if m < 1:
        x = .2*mm
        z = 1+x
        return min(sonic, x*((1+z*(1+z))+z*(z*z)/(1+math.sqrt(z))))
    if m == 1:
        return sonic
    if m < 1.00001:
        x = (m-1)*(m+1)
        return sonic+(1+sonic)*exp_one(3.5*log_one(x)-2.5*log_one(1.1666666666666667*x))
    s = 7*mm-1
    return (s/6)*p7(7.2*mm/s)-1

def mach(q):
    sonic = impact(1)
    if q == sonic:
        return 1.0
    if q < sonic:
        return math.sqrt(5*exp_one(log_one(q)/3.5))
    lo, hi = 1.0, math.sqrt(1+q)
    for k in range(80,-1,-1):
        mid = .5*(lo+hi)
        p = impact(mid)
        if not k or mid == lo or mid == hi or p == q:
            return mid
        if p < q:
            lo = mid
        else:
            hi = mid
    raise AssertionError('bounded bracket did not terminate')

def condition(total,z,tas):
    h = R0*z/(R0+z)
    i = 6
    while i and h < H[i]:
        i -= 1
    dh, l, t0 = h-H[i], L[i], T[i]
    dt = l*dh
    tm, k = t0+dt, -G0/GAS
    p = P[i]*math.exp(k*dh/t0 if not l else (k/l)*log_one(dt/t0))
    f = 1.
    if z >= 86000:
        f = MOL[12]
    elif z > 80000:
        x = (z-80000)*.002
        j = int(x)
        f = MOL[j]+(MOL[j+1]-MOL[j])*(x-j)
    tk, rt = tm*f, GAS*tm
    a, a0, g = math.sqrt(1.4*rt), math.sqrt(1.4*(GAS*288.15)), R0/(R0+z)
    d, mu, m = p/rt, (1.458e-6*(tk*math.sqrt(tk)))/(tk+110.4), tas/a
    q, ps = impact(m), p/101325
    cas, eas = a0*mach(q*ps), m*(a0*math.sqrt(ps))
    for v in ((h+6000)*100,tk*1000,tm*1000,p*.125,d*1e6,a*1000,mu*1e11,G0*(g*g)*1000,m*1e6,cas*1000,eas*1000,(p*q)*.125):
        total = (total*1664525+int(v+.5)) & 0xffffffff
    return total

if __name__ == '__main__':
    # Build/check the input index fixture outside timing; generation of physical coordinates stays inside for every arm.
    indices = np.arange(50000, dtype=np.int32).tolist()
    h=1
    start=time.perf_counter_ns()
    for i in indices:
        h=condition(h,-5000.+(i*239)%91001,3.+(i*191%119701)*.01)
    print(f'{(time.perf_counter_ns()-start)/1e6:.9f} {h}')
