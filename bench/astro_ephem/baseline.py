"""Matched NumPy astronomy baseline, vectorizing epochs without changing the series."""
import sys
from time import perf_counter_ns

import numpy as np

PI = np.pi
TAU = 2 * np.pi
D2R = np.pi / 180


def weight(v, n):
    return sum((i + 1) * v[i] for i in range(n))


def escale(v, c):
    return v[abs(int(c))]

def wrap(x):
    return x - TAU * np.floor(x / TAU)

def asrad(x):
    return x * 4.84813681109536e-6

def fa(u, a, b, c, d, e):
    return TAU * ((((a*u+b)*u+c)*u+d)*u+e) / 1296000.0

def nutation(tb, u):
    l = wrap(asrad(485868.249036+1717915923.2178*u))
    lp = wrap(asrad(1287104.79305+129596581.0481*u))
    f = wrap(asrad(335779.526232+1739527262.8478*u))
    d = wrap(asrad(1072260.70369+1602961601.2090*u))
    om = wrap(asrad(450160.398036-6962890.5431*u))
    p = 0.0
    e = 0.0
    for j in range(77):
        i = (76-j)*11
        a = (((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om
        s = np.sin(a)
        c = np.cos(a)
        p += (tb[i+5]+tb[i+6]*u)*s+tb[i+7]*c
        e += (tb[i+8]+tb[i+9]*u)*c+tb[i+10]*s
    return (asrad(p*1e-7-0.000135),asrad(e*1e-7+0.000388))

def obliquity(u):
    return asrad(((((-0.0000000434*u-0.000000576)*u+0.00200340)*u-0.0001831)*u-46.836769)*u+84381.406)

def matrix(u, n):
    ga = asrad(((((0.0000000260*u-0.000002788)*u-0.00031238)*u+0.4932044)*u+10.556378)*u-0.052928)
    ph = asrad(((((-0.0000000176*u-0.000000440)*u+0.00053289)*u+0.0511268)*u-46.811016)*u+84381.412819)
    ps = n[0]+asrad(((((-0.0000000148*u-0.000026452)*u-0.00018522)*u+1.5584175)*u+5038.481484)*u-0.041775)
    eps = obliquity(u)+n[1]
    cg = np.cos(ga)
    sg = np.sin(ga)
    cp = np.cos(ph)
    sp = np.sin(ph)
    cs = np.cos(ps)
    ss = np.sin(ps)
    q = np.cos(eps)
    s = np.sin(eps)
    k = cp*sg
    l = cp*cg
    a = cs*cg+ss*k
    b = cs*sg-ss*l
    c = -ss*sp
    d = ss*cg-cs*k
    e = ss*sg+cs*l
    f = cs*sp
    g = sp*sg
    h = -sp*cg
    return (a,b,c,q*d-s*g,q*e-s*h,q*f-s*cp,s*d+q*g,s*e+q*h,s*f+q*cp)

def gast(tb, days, u, n):
    l = wrap(fa(u,-0.00024470,0.051635,31.8792,1717915923.2178,485868.249036))
    lp = wrap(fa(u,-0.00001149,0.000136,-0.5532,129596581.0481,1287104.793048))
    f = wrap(fa(u,0.00000417,-0.001037,-12.7512,1739527262.8478,335779.526232))
    d = wrap(fa(u,-0.00003169,0.006593,-6.3706,1602961601.2090,1072260.703692))
    om = wrap(fa(u,-0.00005939,0.0077022,7.4722,-6962890.5431,450160.398036))
    ve = 3.176146697+1021.3285546211*u
    ea = 1.753470314+628.3075849991*u
    pa = u*(0.024381750+0.00000538691*u)
    eq = 0.0
    for j in range(33):
        i = 847+(32-j)*10
        a = ((((((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om)+tb[i+5]*ve)+tb[i+6]*ea)+tb[i+7]*pa
        eq += tb[i+8]*np.sin(a)+tb[i+9]*np.cos(a)
    corr = asrad(eq-0.00000087*u*np.sin(om))+n[0]*np.cos(obliquity(u))
    gm = ((((-0.0000000368*u-0.000029956)*u-0.00000044)*u+1.3915817)*u+4612.156534)*u+0.014506
    era = days-np.floor(days)+0.7790572732640+0.00273781191135448*days
    return wrap(TAU*(era+gm/1296000.0)+corr)

def vsop(tb, off, count, tau):
    acc = 0.0
    for j in range(count):
        i = off+3*(count-1-j)
        acc += tb[i]*np.cos(tb[i+1]+tb[i+2]*tau)
    return acc

def sun_l(tb, tau):
    return (vsop(tb,1837,95,tau)+vsop(tb,2122,95,tau)+vsop(tb,2407,95,tau)+vsop(tb,2692,31,tau))+tau*((vsop(tb,2785,32,tau))+tau*((vsop(tb,2881,2,tau))))

def sun_b(tb, tau):
    return vsop(tb,2887,61,tau)

def sun_r(tb, tau):
    return (vsop(tb,3070,95,tau)+vsop(tb,3355,95,tau)+vsop(tb,3640,57,tau))+tau*((vsop(tb,3811,9,tau))+tau*((vsop(tb,3838,1,tau))))

def sun(tb, days):
    tau = days/365250.0
    radius = sun_r(tb,tau)
    lon = wrap(sun_l(tb,tau)+PI-asrad(0.09033+20.4898/radius))
    q = lon-D2R*tau*(13.97+0.031*tau)
    lat = -sun_b(tb,tau)+1.8980311632237755e-7*(np.cos(q)-np.sin(q))
    return (lon,lat,radius)

def moon(tb, u):
    ll = wrap(D2R*((((-1.5338834862103876e-8*u+0.0000018558350236893465)*u-0.0015786)*u+481267.88123421)*u+218.3164477))
    d = wrap(D2R*((((-8.8444699951351e-9*u+0.0000018319447192367393)*u-0.0018819)*u+445267.1114034)*u+297.8501921))
    sm = wrap(D2R*(((4.083299306104533e-8*u-0.0001535)*u+35999.0502909)*u+357.5291092))
    mm = wrap(D2R*((((-6.797172376291463e-8*u+0.000014347406705978565)*u+0.0087414)*u+477198.8675055)*u+134.9633964))
    f = wrap(D2R*((((1.1583324641197253e-9*u-0.0000002836074872376631)*u-0.0036539)*u+483202.0175233)*u+93.272095))
    a1 = D2R*(119.75+131.849*u)
    a2 = D2R*(53.09+479264.29*u)
    a3 = D2R*(313.45+481266.484*u)
    ecc = (-0.0000074*u-0.002516)*u+1.0
    es = (1.0,ecc,ecc*ecc)
    sl = 3958.0*np.sin(a1)+1962.0*np.sin(ll-f)+318.0*np.sin(a2)
    sr = 0.0
    sb = (-2235.0*np.sin(ll)+382.0*np.sin(a3))+(175.0*np.sin(a1-f)+175.0*np.sin(a1+f))+(127.0*np.sin(ll-mm)-115.0*np.sin(ll+mm))
    for j in range(60):
        i = 1177+j*6
        a = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f
        e = escale(es,tb[i+1])
        sl += e*(tb[i+4]*np.sin(a))
        sr += e*(tb[i+5]*np.cos(a))
    for j in range(60):
        i = 1537+j*5
        a = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f
        sb += escale(es,tb[i+1])*(tb[i+4]*np.sin(a))
    return (wrap(ll+D2R*(1e-6*sl)),D2R*(1e-6*sb),385000.56+1e-3*sr)

def apparent(u, p, n):
    lon = wrap(p[0]+n[0])
    b = p[1]
    eps = obliquity(u)+n[1]
    x = np.cos(b)*np.cos(lon)
    y0 = np.cos(b)*np.sin(lon)
    z0 = np.sin(b)
    y = np.cos(eps)*y0-np.sin(eps)*z0
    z = np.cos(eps)*z0+np.sin(eps)*y0
    return (lon,b,p[2],wrap(np.arctan2(y,x)),np.arctan2(z,np.sqrt(x*x+y*y)))

def orient_checksum(tb, days):
    u = days/36525.0
    n = nutation(tb,u)
    p = matrix(u,nutation(tb,u))
    return 10000.0*(n[0]+2.0*n[1])+weight(p,9)

def ephem_checksum(tb, days):
    u = days/36525.0
    s = apparent(u,sun(tb,days),nutation(tb,u))
    l = apparent(u,moon(tb,u),nutation(tb,u))
    return weight(s,5)+(weight(l,5)-2.999997*l[2])

def bend(x):
    d = x*57.29577951308232
    a = D2R*(d+10.3/(d+5.11))
    return 0.000296705972839036*(np.cos(a)/np.sin(a))

def horizontal(ra, dec, p, site):
    x = np.cos(dec)*np.cos(ra)
    y = np.cos(dec)*np.sin(ra)
    z = np.sin(dec)
    xx = (p[0]*x+p[1]*y)+p[2]*z
    yy = (p[3]*x+p[4]*y)+p[5]*z
    zz = (p[6]*x+p[7]*y)+p[8]*z
    mer = site[1]*xx+site[0]*yy
    e = site[1]*yy-site[0]*xx
    n = site[3]*zz-site[2]*mer
    u = site[3]*mer+site[2]*zz
    a = np.arctan2(u,np.sqrt(n*n+e*e))
    active = (a > -0.05235987755982989) & (a < 1.5707963267948966)
    h = a[active]
    w = np.minimum(1.0, (h + 0.05235987755982989) / 0.03490658503988659)
    a[active] = h + w * (bend(np.maximum(h, -0.017453292519943295)) - bend(1.5707963267948966))
    return wrap(np.arctan2(e, n)), a
def orient_sweep(tb, days):
    return np.sum(orient_checksum(tb, days), dtype=np.float64)


def ephem_sweep(tb, days):
    return np.sum(ephem_checksum(tb, days), dtype=np.float64)


def horiz_sweep(tb, ra, dec):
    if not np.all((ra >= -TAU) & (ra <= TAU) & (dec >= -PI / 2) & (dec <= PI / 2)):
        raise ValueError('invalid star')
    days = 8000.125
    u = days / 36525.0
    pn = matrix(u, nutation(tb, u))
    lst = gast(tb, days, u, nutation(tb, u)) - 1.2
    site = (np.sin(lst), np.cos(lst), np.sin(0.73), np.cos(0.73))
    az, alt = horizontal(ra, dec, pn, site)
    return np.sum(az + 2.0 * alt, dtype=np.float64)


def main():
    tb = np.fromfile(sys.argv[1], sep=' ', dtype=np.float64)
    if tb.size != 3841:
        raise ValueError('coefficient table length')
    days1 = (np.arange(50000, dtype=np.float64) - 25000.0) * 1.375 + 0.125
    days2 = np.arange(20000, dtype=np.float64) * 4.0 - 70000.0 + 0.25
    i = np.arange(100000, dtype=np.int64)
    ra = ((i * 73) % 628318) / 100000.0
    dec = (((i * 137) % 314150) - 157075) / 100000.0
    orient_sweep(tb, days1)
    ephem_sweep(tb, days2)
    horiz_sweep(tb, ra, dec)
    t0 = perf_counter_ns()
    a = orient_sweep(tb, days1)
    t1 = perf_counter_ns()
    b = ephem_sweep(tb, days2)
    t2 = perf_counter_ns()
    c = horiz_sweep(tb, ra, dec)
    t3 = perf_counter_ns()
    print(t1-t0, t2-t1, t3-t2, int(0.5+1e6*a/50000), int(0.5+1e6*b/20000), int(0.5+1e6*c/100000))


if __name__ == '__main__':
    main()
