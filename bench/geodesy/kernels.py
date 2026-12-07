"""WGS84 order-six Krueger TM and Vermeille kernels shared by the native baselines.

The benchmark translates this small scalar subset to C, Rust, Go and JS. Python
runs the same file directly. Input samples stay away from the special pole/axis
and evolute branches. GeographicLib notices: lib/exp/GEODESY-LICENSE.txt.
"""

from math import asinh, atan2, cbrt, cos, hypot, sin, sinh, sqrt


def alpha(j: int, n: float) -> float:
    if j == 0:
        return (((((31564.0*n - 66675.0)*n + 34440.0)*n + 47250.0)*n - 100800.0)*n + 75600.0) / 151200.0
    if j == 1:
        return ((((-1983433.0*n + 863232.0)*n + 748608.0)*n - 1161216.0)*n + 524160.0) / 1935360.0
    if j == 2:
        return (((670412.0*n + 406647.0)*n - 533952.0)*n + 184464.0) / 725760.0
    if j == 3:
        return ((6601661.0*n - 7732800.0)*n + 2230245.0) / 7257600.0
    if j == 4:
        return (-13675556.0*n + 3438171.0) / 7983360.0
    return 212378941.0 / 319334400.0


def beta(j: int, n: float) -> float:
    if j == 0:
        return (((((384796.0*n - 382725.0)*n - 6720.0)*n + 932400.0)*n - 1612800.0)*n + 1209600.0) / 2419200.0
    if j == 1:
        return ((((-1118711.0*n + 1695744.0)*n - 1174656.0)*n + 258048.0)*n + 80640.0) / 3870720.0
    if j == 2:
        return (((22276.0*n - 16929.0)*n - 15984.0)*n + 12852.0) / 362880.0
    if j == 3:
        return ((-830251.0*n - 158400.0)*n + 197865.0) / 7257600.0
    if j == 4:
        return (-435388.0*n + 453717.0) / 15966720.0
    return 20648693.0 / 638668800.0


def krueger(n: float, xi: float, eta: float, rev: bool) -> tuple[float, float, float, float]:
    s0 = sin(2.0*xi)
    c0 = cos(2.0*xi)
    sh0 = sinh(2.0*eta)
    ch0 = hypot(1.0, sh0)
    s = s0
    c = c0
    sh = sh0
    ch = ch0
    x = 0.0
    y = 0.0
    p = 0.0
    q = 0.0
    pw = n
    for j in range(6):
        a = pw * alpha(j, n)
        if rev:
            a = -pw * beta(j, n)
        b = float(2*(j+1)) * a
        x = x + a*(s*ch)
        y = y + a*(c*sh)
        p = p + b*(c*ch)
        q = q - b*(s*sh)
        sn = s*c0 + c*s0
        cn = c*c0 - s*s0
        shn = sh*ch0 + ch*sh0
        chn = ch*ch0 + sh*sh0
        s = sn
        c = cn
        sh = shn
        ch = chn
        pw = pw*n
    return xi+x, eta+y, 1.0+p, q


def esatanhe(s: float, e2: float) -> float:
    z = e2*(s*s)
    k = 8
    if z < 0.0003:
        k = 4
    a = 0.0
    for j in range(k):
        a = 1.0/float(2*(k-j)+1) + z*a
    return e2 * (s*(1.0 + z*a))


def tpf(tau: float, e2: float) -> float:
    h = hypot(1.0, tau)
    t = sinh(esatanhe(tau/h, e2))
    return tau*hypot(1.0, t) - t*h


def tpi(tp: float, e2: float) -> float:
    w = 1.0-e2
    v = tp/w
    for j in range(9):
        s = tpf(v, e2)
        d = ((tp-s)/hypot(1.0, s))*((1.0/w+v*v)/hypot(1.0, v))
        t = v+d
        if t == v:
            return v
        v = t
    return v


def rectifying(n: float) -> float:
    z = n*n
    return (1.0 + z*(0.25+z*(0.015625+z*0.00390625))) / (1.0+n)


def tm(lat: float, dl: float, n: float, e2: float, a: float) -> tuple[float, float, float, float]:
    phi = lat*0.017453292519943295
    lam = dl*0.017453292519943295
    s = sin(phi)
    c = cos(phi)
    sl = sin(lam)
    cl = cos(lam)
    tau = s/c
    tp = tpf(tau, e2)
    den = hypot(cl,tp)
    ga = atan2(sl*tp,cl*hypot(1.0,tp))
    k = sqrt(1.0-e2*(s*s))*hypot(1.0,tau)/den
    xi, eta, p, q = krueger(n, atan2(tp,cl), asinh(sl/den), False)
    rad = rectifying(n)*0.9996
    ak = a*rad
    return ak*eta, ak*xi, (ga-atan2(q,p))*57.29577951308232, rad*k*hypot(p,q)


def utm_value(lat: float, lon: float) -> float:
    a = 6378137.0
    f = 1.0/298.257223563
    n = f/(2.0-f)
    e2 = f*(2.0-f)
    x, y, ga, k = tm(lat,lon-3.0,n,e2,a)
    x0 = 500000.0
    y0 = 0.0
    if lat < 0.0:
        y0 = 10000000.0
    east = x0+x
    north = y0+y
    ak = a*(rectifying(n)*0.9996)
    xi, eta, u, v = krueger(n,(north-y0)/ak,(east-x0)/ak,True)
    s = sinh(eta)
    c = cos(xi)
    sn = sin(xi)
    hr = hypot(s,c)
    tau = tpi(sn/hr,e2)
    ht = hypot(1.0,tau)
    pr = atan2(tau,1.0)*57.29577951308232
    dl = atan2(s,c)*57.29577951308232
    gr = (atan2(v,u)+atan2(sn*(s/hypot(1.0,s)),c))*57.29577951308232
    kr = (rectifying(n)*0.9996)*(sqrt(1.0-e2+e2/(ht*ht))*(ht*hr)/hypot(u,v))
    return east + north + ga + k + pr + (dl+3.0) + gr + kr


def eccentric_u(r: float, s: float) -> float:
    r2 = r*r
    r3 = r*r2
    v = s+r3
    disc = s*(s+2.0*r3)
    if disc < 0.0:
        return r + (2.0*r)*cos(atan2(sqrt(-disc),-v)/3.0)
    root = sqrt(disc)
    if v < 0.0:
        root = -root
    t = cbrt(v+root)
    if t == 0.0:
        return r
    return r+(t+r2/t)


def ecef_value(lat: float, lon: float, h: float) -> float:
    a = 6378137.0
    f = 1.0/298.257223563
    f1 = 1.0-f
    e2m = f1*f1
    e2 = f*(2.0-f)
    e4 = e2*e2
    rad = 0.017453292519943295
    s = sin(lat*rad)
    c = cos(lat*rad)
    n = a/sqrt(1.0-e2*(s*s))
    rho = (n+h)*c
    x = rho*cos(lon*rad)
    y = rho*sin(lon*rad)
    z = (e2m*n+h)*s
    rr = hypot(x,y)
    p = (rr/a)*(rr/a)
    q = e2m*((z/a)*(z/a))
    r = (p+q-e4)/6.0
    eq = e4*q
    u = eccentric_u(r, (0.25*p)*eq)
    v = sqrt(u*u+eq)
    uv = u+v
    if u < 0.0:
        uv = eq/(v-u)
    w = e2*(uv-q)/(2.0*v)
    if w < 0.0:
        w = 0.0
    k = uv/(sqrt(uv+w*w)+w)
    zz = z/k
    xx = rr/(k+e2)
    outlat = atan2(zz,xx)*57.29577951308232
    outlon = atan2(y,x)*57.29577951308232
    outh = (k-e2m)*hypot(xx,zz)
    return x + y + z + outh + outlat + outlon
