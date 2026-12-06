"""Standard-library Python reference; times kernels rather than interpreter startup."""
import math
import sys
from time import perf_counter_ns


def checksum(*arrays):
    h = 0
    for a in arrays:
        for x in a:
            z = x * 100000.0
            h = (1009 * h + int(z + (-0.5 if z < 0 else 0.5))) % 2147483647
    return h


def fixture(kind, size):
    out = []
    for i in range(size):
        z = 13 * i + 7
        if kind == "pelt":
            v = (i // 1819) * 8 + (z % 31 - 15) / 64.0
        elif kind == "seasonal":
            v = (20.0 + i / 256.0) + ((i % 24 - 12) / 8.0 + (z % 19 - 9) / 256.0)
        else:
            v = (z % 113 - 56) / 16.0
        out.append(v)
    return out


def product(a, b, n, inner, m, trans=False):
    out = [0.0] * (n * m)
    for i in range(n):
        ri = i * inner
        for j in range(m):
            start, stride = (j * inner, 1) if trans else (j, m)
            s = 0.0
            for k in range(inner):
                s += a[ri + k] * b[start + k * stride]
            out[i * m + j] = s
    return out


def plus(a, b):
    return [x + y for x, y in zip(a, b)]


def minus(a, b):
    return [x - y for x, y in zip(a, b)]


def congruence(a, p, n, m):
    return product(product(a, p, n, m, m), a, n, m, n, True)


def sym(a, n):
    for i in range(n):
        for j in range(i):
            a[i*n+j] = a[j*n+i] = 0.5*a[i*n+j] + 0.5*a[j*n+i]
    return a


def chol(a, n):
    l = [0.0] * (n * n)
    for i in range(n):
        for j in range(i+1):
            d = a[i*n+j]
            for k in range(j):
                d -= l[i*n+k] * l[j*n+k]
            l[i*n+j] = math.sqrt(d) if i == j else d / l[j*n+j]
    return l


def solve(b, l, n, m):
    b = b[:]
    for i in range(n):
        o = i*m
        for j in range(m):
            v = b[o+j]
            for k in range(j):
                v -= l[j*m+k] * b[o+k]
            b[o+j] = v/l[j*m+j]
        for j in range(m-1, -1, -1):
            v = b[o+j]
            for k in range(m-1, j, -1):
                v -= l[k*m+j] * b[o+k]
            b[o+j] = v/l[j*m+j]
    return b


def kalman(y):
    f, q, h, p, x = [0.0]*36, [0.0]*36, [0.0]*18, [0.0]*36, [0.0]*6
    for i in range(6):
        f[i*7] = p[i*7] = 1.0
        q[i*7] = 0.125 if i < 3 else 0.0625
        if i < 3:
            f[7*i+3], h[7*i] = 0.125, 1.0
            q[7*i+3] = q[(i+3)*6+i] = 0.015625
    r = [0.75 if i%4 == 0 else 0.0625 for i in range(9)]
    start = perf_counter_ns()
    pr, po, ll = [], [], 0.0
    for i in range(20000):
        xp = product(f, x, 6, 6, 1)
        pp = sym(plus(congruence(f, p, 6, 6), q), 6)
        cross = product(pp, h, 6, 6, 3, True)
        l = chol(sym(plus(product(h, cross, 3, 6, 3), r), 3), 3)
        g = solve(cross, l, 6, 3)
        v = minus(y[3*i:3*i+3], product(h, xp, 3, 6, 1))
        a = product(g, h, 6, 3, 6)
        a = [(1.0 if j%7 == 0 else 0.0) - t for j, t in enumerate(a)]
        x = plus(xp, product(g, v, 6, 3, 1))
        p = sym(plus(congruence(a, pp, 6, 6), congruence(g, r, 6, 3)), 6)
        wh = solve(v, l, 1, 3)
        quad = sum(v[j]*wh[j] for j in range(3))
        logdet = sum(math.log(l[j*4]) for j in range(3))
        ll -= 0.5*(3*1.8378770664093454836 + (2*logdet + quad))
        pr.append((xp, pp))
        po.append((x, p))
    sm = [None] * 20000
    sm[-1] = po[-1]
    for i in range(19998, -1, -1):
        x, p = po[i]
        xp, pp = pr[i+1]
        xs, ps = sm[i+1]
        g = solve(product(p, f, 6, 6, 6, True), chol(pp, 6), 6, 6)
        sm[i] = (plus(x, product(g, minus(xs, xp), 6, 6, 1)),
                 sym(plus(p, congruence(g, minus(ps, pp), 6, 6)), 6))
    elapsed = perf_counter_ns() - start
    arrays = [v for triple in zip(pr, po, sm) for state in triple for v in state]
    return checksum([ll], *arrays), elapsed


def pelt(x):
    n = len(x)
    start = perf_counter_ns()
    s, q, dp, prev, active = ([0.0]*(n+1), [0.0]*(n+1), [0.0]*(n+1), [0]*(n+1), [0]*(n+1))
    for i, v in enumerate(x):
        z = v-x[0]
        s[i+1], q[i+1] = s[i]+z, q[i]+z*z
    dp[0] = -16.0
    raws = [0.0]*(n+1)
    count = 1
    slack = 1e-12*(n+max(1.0, q[n])+16*n)
    for b in range(1, n+1):
        best, win, k = math.inf, 0, 0
        sb, qb = s[b], q[b]
        for j in range(count):
            a = active[j]
            z = sb-s[a]
            loss = qb-q[a]-(z/(b-a))*z if a+1 < b else 0.0
            raw = dp[a]+(loss if loss > 0.0 else 0.0)
            c = raw+16.0
            if c < best:
                best, win = c, a
            raws[j] = raw
        threshold = best + slack
        for j in range(count):
            if raws[j] <= threshold:
                active[k] = active[j]
                k += 1
        active[k], count = b, k+1
        dp[b], prev[b] = best, win
    cuts = []
    a = prev[n]
    while a:
        cuts.append(a)
        a = prev[a]
    cuts.reverse()
    elapsed = perf_counter_ns() - start
    if len(cuts) != 10:
        raise ValueError("expected ten changes")
    return checksum([dp[n]], cuts), elapsed


def rolling(x, w, std):
    mu = m2 = 0.0
    means, devs = [], []
    for i in range(len(x)-w+1):
        if i%w == 0:
            mu, m2 = x[i], 0.0
            for j in range(1, w):
                d = x[i+j]-mu
                mu += d/(j+1)
                if std:
                    m2 += d*(x[i+j]-mu)
        else:
            a, b = x[i-1], x[i+w-1]
            d = b-a
            m = mu+d/w
            if std:
                m2 += d*((b-m)+(a-mu))
            mu = m
        means.append(mu)
        if std:
            devs.append(math.sqrt(max(0.0, m2)/(w-1)))
    return means, devs


def lowpass(x, p):
    ma, _ = rolling(x, p, False)
    lo, hi = p//2, len(x)-1-p//2

    def center(i):
        j = i-p//2
        return ma[j] if p%2 else ma[j]+0.5*(ma[j+1]-ma[j])

    l, r = center(lo), center(hi)
    ld, rd = center(lo+1)-l, r-center(hi-1)
    return [l+(i-lo)*ld if i < lo else r+(i-hi)*rd if i > hi else center(i) for i in range(len(x))]


def loess(x, step, span):
    n = len(x)
    out = [0.0]*n
    for i in range(n):
        at, ph = divmod(i, step)
        count = 1+(n-1-ph)//step
        w = min(count, span)
        lo = min(max(0, at-w//2), count-w)
        rad, y0 = 1+max(at-lo, lo+w-1-at), x[i]
        s = sx = sy = sxx = sxy = 0.0
        for j in range(lo, lo+w):
            u = (j-at)/rad
            a = abs(u)
            t = 1-a*(a*a)
            wt = t*(t*t)
            y = x[ph+j*step]-y0
            s += wt
            sx += wt*u
            sy += wt*y
            sxx += wt*(u*u)
            sxy += wt*u*y
        det = s*sxx-sx*sx
        out[i] = y0+((sxx*sy-sx*sxy)/det if det > 1e-14*(s*sxx) else sy/s if s > 0 else 0)
    return out


def hw(x):
    c0 = c1 = 0.0
    for i in range(1, 24):
        c0 += (x[i]-x[0]-c0)/(i+1)
        c1 += (x[i+24]-x[24]-c1)/(i+1)
    c0, c1 = c0+x[0], c1+x[24]
    b = (c1-c0)/24
    base = c0-11.5*b
    level, sse = base-b, 0.0
    season = [x[i]-(base+b*i) for i in range(24)]
    for i, v in enumerate(x):
        j = i%24
        y = level+b
        e = v-(y+season[j])
        delta = 0.25*e
        level = y+delta
        b += 0.125*delta
        sse += e*e
        season[j] += 0.375*(e-delta)
    sigma, var = math.sqrt(sse/len(x)), 1.0
    mid, lo, hi = [], [], []
    for i in range(48):
        h = i+1
        y = (level+h*b)+season[(len(x)+i)%24]
        rad = 1.96*(math.sqrt(var)*sigma)
        mid.append(y)
        lo.append(y-rad)
        hi.append(y+rad)
        a = 0.25*(1+0.125*h)+(0.28125 if h%24 == 0 else 0.0)
        var += a*a
    return mid, lo, hi, [sigma]


def seasonal(x):
    start = perf_counter_ns()
    raw = loess(minus(x, lowpass(x, 24)), 24, 7)
    season = minus(raw, lowpass(raw, 24))
    adj = minus(x, season)
    trend = loess(adj, 1, 35)
    r = minus(adj, trend)
    forecasts = hw(x)
    elapsed = perf_counter_ns() - start
    return checksum(trend, season, r, *forecasts), elapsed


def windows(x):
    n = len(x)
    start = perf_counter_ns()
    mean, dev = rolling(x, 63, True)
    mu = 0.0
    for i in range(1, n):
        mu += (x[i]-x[0]-mu)/(i+1)
    z = [v-x[0]-mu for v in x]
    norm = sum(v*v for v in z)
    acf = [1.0] + [sum(z[i]*z[i+j] for i in range(n-j))/norm for j in range(1, 65)]
    elapsed = perf_counter_ns() - start
    return checksum(mean, dev, acf), elapsed


if __name__ == "__main__":
    key = sys.argv[1]
    n = {"kalman": 60000, "rolling": 100000}.get(key, 20000)
    run = {"kalman": kalman, "pelt": pelt, "seasonal": seasonal, "rolling": windows}[key]
    print(*run(fixture(key, n)))
