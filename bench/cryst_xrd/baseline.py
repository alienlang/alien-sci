"""Matched binary64 reference: scalar reflection enumeration, batched NumPy grids."""
from itertools import product
from math import atan2, cos, exp, pi, sin, sqrt, trunc
from time import perf_counter_ns

import numpy as np

FF = (
    (6.2915, 3.0353, 1.9891, 1.541, 2.4386, 32.3337, .6785, 81.6937, 1.1407),
    (13.338, 7.1676, 5.6158, 1.6735, 3.5828, .247, 11.3966, 64.8126, 1.191),
    (6.4202, 1.9002, 1.5936, 1.9646, 3.0387, .7426, 31.5472, 85.0886, 1.1151),
    (3.0485, 2.2868, 1.5463, .867, 13.2771, 5.7011, .3239, 32.9089, .2508),
)
FCC = ((0., 0., 0.), (0., .5, .5), (.5, 0., .5), (.5, .5, 0.))
AL = ((0., 0., .3522), (0., 0., -.3522), (0., 0., .8522), (0., 0., .1478))
OX = ((.306, 0., .25), (0., .306, .25), (-.306, -.306, .25),
      (-.306, 0., .75), (0., -.306, .75), (.306, .306, .75))
ZERO = (0., 0., 0.)
CENTER = (ZERO, (2/3, 1/3, 1/3), (1/3, 2/3, 2/3))
RIGHT = pi/2


def sum_error(a, b, s):
    v = s-a
    return (a-(s-v))+(b-v)


def complement(s, err):
    return (RIGHT-.5*s)+(6.123233995736766e-17-.5*err)


def gap(a, b, c):
    return .5*(a+(b-c) if a < b else b+(a-c))


def cell(a, b, c, alpha, beta, gamma):
    ca, cb, cg = (0. if x == RIGHT else cos(x) for x in (alpha, beta, gamma))
    sg, ab = sin(gamma), alpha+beta
    total, err = ab+gamma, sum_error(alpha, beta, ab)
    s = .5*total
    t = s if s <= RIGHT else 2*complement(s, .5*(err+sum_error(ab, gamma, total)))
    ortho = alpha == RIGHT and beta == RIGHT
    z = c if ortho else c*(sqrt(4*sin(t)*sin(gap(beta,gamma,alpha))*(sin(gap(alpha,gamma,beta))*sin(gap(alpha,beta,gamma))))/sg)
    d, gh = .5*(alpha-beta), .5*gamma
    if ortho or gamma == RIGHT:
        y = ca
    elif gamma < RIGHT:
        y = 2*(cb*sin(gh)**2-sin(.5*ab)*sin(d))
    else:
        y = 2*(sin(complement(ab,err))*cos(d)-cb*cos(gh)**2)
    return a, b*cg, b*sg, c*cb, c*(y/sg), z


def motif(element, coords, t=ZERO, thermal=0.):
    a, b, c = t
    return [(element, x+a, y+b, z+c, thermal) for x, y, z in coords]


PHASES = (
    (cell(5.431, 5.431, 5.431, RIGHT, RIGHT, RIGHT), motif(0, FCC)+motif(0, FCC, (.25,)*3)),
    (cell(3.615, 3.615, 3.615, RIGHT, RIGHT, RIGHT), motif(1, FCC)),
    (cell(4.759, 4.759, 12.991, RIGHT, RIGHT, 2*pi/3),
     [a for t in CENTER for a in motif(2, AL, t, .35)+motif(3, OX, t, .5)]),
)
CELLS = np.array([cell(4.1+.1*i, 5.3, 6.7, 1.02, 1.28+.03*i, 1.39) for i in range(4)])


def reciprocal(c):
    a, b, c, d, e, f = c
    ax, by, cz = 2*pi/a, 2*pi/c, 2*pi/f
    ay = -b*ax/c
    return ax, ay, by, -(d*ax+e*ay)/f, -e*by/f, cz


def frac(x):
    return x-trunc(x)


def power(sites, h, k, l, s):
    re = im = er = ei = 0.
    for el, x, y, z, b in sites:
        p = frac(frac(h*frac(x))+frac(k*frac(y))+frac(l*frac(z)))
        if p > .5:
            p -= 1.
        elif p < -.5:
            p += 1.
        if p == 0:
            r, j = 1., 0.
        elif abs(p) == .5:
            r, j = -1., 0.
        elif p == .25:
            r, j = 0., 1.
        elif p == -.25:
            r, j = 0., -1.
        else:
            r, j = cos(2*pi*p), sin(2*pi*p)
        a1, a2, a3, a4, b1, b2, b3, b4, c = FF[el]
        f = (a1*exp(-b1*s)+a2*exp(-b2*s)+a3*exp(-b3*s)+a4*exp(-b4*s)+c)*exp(-b*s)
        u, v = f*r-er, f*j-ei
        nr, ni = re+u, im+v
        re, im, er, ei = nr, ni, (nr-re)-u, (ni-im)-v
    return re*re+im*im


def merge_sort(a):
    n = len(a)
    if n < 2:
        return a
    m = n//2
    left, right = merge_sort(a[:m]), merge_sort(a[m:])
    out, i, j = [], 0, 0
    while i < m and j < n-m:
        if left[i][0] <= right[j][0]:
            out.append(left[i]); i += 1
        else:
            out.append(right[j]); j += 1
    return out+left[i:]+right[j:]


def extent(d, s, wave):
    x = 2*s*d/wave
    return trunc(x+1e-12*(1+x))


def pattern(phase, wave, points):
    c, sites = phase
    ax, ay, by, az, bz, cz = reciprocal(c)
    s = sin(50*pi/180)
    hm, km, lm = (extent(d, s, wave) for d in (c[0], sqrt(c[1]**2+c[2]**2), sqrt(c[3]**2+c[4]**2+c[5]**2)))
    a = []
    for h, k, l in product(range(hm+1), range(-km, km+1), range(-lm, lm+1)):
        if h == 0 and (k < 0 or (k == 0 and l <= 0)):
            continue
        s0 = sqrt((ax*h)**2+(ay*h+by*k)**2+(az*h+bz*k+cz*l)**2)/(4*pi)
        t = s0*wave
        if not 0 < t < 1:
            continue
        angle = atan2(t, sqrt((1-t)*(1+t)))*(360/pi)
        if not 10 <= angle <= 100:
            continue
        f, t2 = power(sites, h, k, l, s0*s0), t*t
        if f > 1e-26:
            a.append([angle, 2*f*(1+(1-2*t2)**2)/(t2*sqrt((1-t)*(1+t)))])
    merged = []
    for angle, weight in merge_sort(a):
        if merged and angle-merged[-1][0] <= 1e-9:
            merged[-1][1] += weight
        else:
            merged.append([angle, weight])
    grid = np.arange(points, dtype=np.int64)
    angles, weights = np.asarray(merged).T
    u = ((10+.0225*grid[:, None]-angles)/.17)**2
    ga, lo = .65*.9394372786996513/.17, .35*.6366197723675814/.17
    y = ((ga*np.exp(-2.772588722239781*u)+lo/(1+4*u))*weights).sum(axis=1)
    return float(((1+grid % 17)*y).sum())


def powder(rounds, points):
    return sum(sum(pattern(p, 1.540598+.00001*i, points) for p in PHASES) for i in range(rounds))


def diff(i, a, b, c, d):
    return (i*a+b)%1009/1009-(i*c+d)%1009/1009


def pairs(n):
    i = np.arange(n, dtype=np.int64)
    c = CELLS[i & 3].T
    b = reciprocal(c)
    dx, dy, dz = diff(i,17,29,37,11), diff(i,31,7,67,3), diff(i,41,5,73,19)
    offsets = np.array(tuple(product(range(-1, 2), repeat=3)), dtype=np.int64).T
    x, y, z = (p[:, None]-np.rint(p)[:, None]+o for p, o in zip((dx, dy, dz), offsets))
    ax, bx, by, cx, cy, cz = c[:, :, None]
    d = np.sqrt(((ax*x+bx*y+cx*z)**2+(by*y+cy*z)**2+(cz*z)**2).min(axis=1))
    return float((d+.125*(b[0]+b[1]+b[3]+b[2]+b[4]+b[5])).sum())


def dos(n):
    i, j = np.indices((n, n), dtype=np.int64)
    step = 2*pi/n
    x, y, z = step*i-pi, step*j-pi, step*((i*31+j*17)%n)-pi
    u, v = .8660254037844386*((x-y)*.5773502691896258), 1.5*((x+y)/3)
    d = abs(u)-2.0943951023931953
    re = np.where(abs(d)<.125, -4*np.sin(.5*(abs(u)+2.0943951023931953))*np.sin(.5*d), 1+2*np.cos(u))
    g = np.hypot(re-2*np.sin(.5*v)**2, np.sin(v))
    u, v, w = y+z, x+z, x+y
    a, b, c = (np.cos(.5*p) for p in (u-x, v-y, w-z))
    bcc = -8*(np.cos(.5*u)*np.cos(.5*v)*np.cos(.5*w))
    energies = np.stack((-g, g, -2*(np.cos(x)+np.cos(y)+np.cos(z)), bcc, -4*(a*b+b*c+c*a)))
    bins = ((energies+12.51)/.3967).astype(np.int64)+64*np.arange(5, dtype=np.int64)[:, None, None]
    return int((np.bincount(bins.ravel(), minlength=320)*np.arange(1, 321, dtype=np.int64)).sum())


GN = np.array([.1252334085114689, .3678314989981802, .5873179542866175, .7699026741943047, .9041172563704749, .9815606342467192])
GW = np.array([.24914704581340277, .2334925365383548, .20316742672306592, .16007832854334622, .10693932599531843, .04717533638651183])
SCALES = np.array([.0001, .001, .01, .1, 1., 10., 100., 1000.])


def cv_node(t, y):
    x = t*y
    z = x*x
    s = 1-.5*x+z*(.08333333333333333+z*(-.001388888888888889+z*(.00003306878306878307+
        z*(-8.267195767195768e-7+z*(2.08767569878681e-8+z*(-5.284190138687493e-10+z*1.338253653068468e-11))))))
    e = np.exp(-x)
    u = np.where(x<.5, s, x*e/(1-e))
    return (t*t)*(u*(u+x))


def heat(n):
    i = np.arange(n, dtype=np.int64)
    y = 1/(SCALES[i//1250]*(1+.0072*(i%1250)))
    low, high = y >= 50, y < .01
    out = np.empty_like(y)
    r = 1/y[low]
    out[low] = 233.78181848160585*(r*r*r)
    z = y[high]**2
    out[high] = 3*(1+z*(-.05+z*(.0017857142857142857-z*.00005511463844797178)))
    mid = ~(low | high)
    panels = (1+.5*y).astype(np.int64)
    for count in np.unique(panels[mid]):
        at = mid & (panels == count)
        step = 1/float(count)
        center = step*(.5+np.arange(count, dtype=np.int64))[:, None]
        half = .5*step
        d = half*GN
        z = y[at, None, None]
        v = GW*(cv_node(center-d, z)+cv_node(center+d, z))
        out[at] = 9*(half*v.sum(axis=(1, 2)))
    return float(out.sum())


def main():
    assert powder(1, 4000)+pairs(500)+dos(20)+heat(500)>0
    t0 = perf_counter_ns(); a = round(.01*powder(50, 4000))
    t1 = perf_counter_ns(); b = round(1000*pairs(25000))
    t2 = perf_counter_ns(); d = dos(200)+round(1000*heat(10000)); t3 = perf_counter_ns()
    print(t1-t0, t2-t1, t3-t2, a, b, d)


if __name__ == '__main__':
    main()
