"""bench/quant/quant.py: Python arm of bench/quant, a line-by-line port of the exp.sobol, exp.pde_fd and exp.quant
algorithms with the same operation order as the Alien and C arms. Usage: python3 quant.py asian|psor|iv"""
import math
import struct
import sys
import time

INF = float('inf')
NAN = float('nan')


def max_f(x, y):
    return x if x > y else y


def min_f(x, y):
    return x if x < y else y


def abs_f(x):
    return 0.0 - x if x < 0.0 else x


def finite_f(x):
    return x - x == 0.0


def pow2(n):
    acc = 1.0
    while True:
        if n > 59:
            acc = acc * 5.764607523034235e+17
            n -= 59
        elif n < -59:
            acc = acc * 1.734723475976807e-18
            n += 59
        elif n >= 0:
            return acc * float(1 << n)
        else:
            return acc / float(1 << (-n))


def scale2(y, k):
    if y == 0.0 or not (y - y == 0.0):
        return y
    left = 2
    while True:
        if k > 1023 and left > 0:
            y = y * 8.98846567431158e+307
            k -= 1023
        elif k < -1022 and left > 0:
            y = y * 2.004168360008973e-292
            k += 969
        elif k > 1023:
            return y * pow2(1023)
        elif k < -1022:
            return y * pow2(-1022)
        else:
            return y * pow2(k)
        left -= 1


def exp_kernel(hi, lo):
    r = hi - lo
    t2 = r * r
    p = (1.66666666666666019037e-01 + (t2 * (-2.77777777770155933842e-03 + (t2 * (6.61375632143793436117e-05 + (t2 * (-1.65339022054652515390e-06 + (t2 * 4.13813679705723846039e-08))))))))
    c = r - t2 * p
    return 1.0 - ((lo - (r * c) / (2.0 - c)) - hi)


def exp_reduced(x):
    if not (x == x):
        return x
    if x > 7.09782712893383973096e+02:
        return INF
    if x < -7.45133219101941108420e+02:
        return 0.0
    u = x * 1.4426950408889634
    k = int(u - 0.5) if x < 0.0 else int(u + 0.5)
    dk = float(k)
    return scale2(exp_kernel(x - dk * 6.93147180369123816490e-01, dk * 1.90821492927058770002e-10), k)


def qexp(x):
    a = abs_f(x)
    if not (a < 0.3465):
        return exp_reduced(x)
    if a < 3.725290298461914e-09:
        return 1.0 + x
    return exp_kernel(x, 0.0)


def log_poly(m, dk):
    f = m - 1.0
    s = f / (2.0 + f)
    s2 = s * s
    s4 = s2 * s2
    t1 = s2 * (6.666666666666735130e-01 + s4 * (2.857142874366239149e-01 + s4 * (1.818357216161805012e-01 + s4 * 1.479819860511658591e-01)))
    t2 = s4 * (3.999999999940941908e-01 + s4 * (2.222219843214978396e-01 + s4 * 1.531383769920937332e-01))
    hfsq = (0.5 * f) * f
    return dk * 6.93147180369123816490e-01 - ((hfsq - (s * (hfsq + (t1 + t2)) + dk * 1.90821492927058770002e-10)) - f)


def log_scale(m, dk):
    while True:
        if not (m < 4294967296.0):
            m = m * 2.3283064365386963e-10
            dk = dk + 32.0
        elif m < 2.3283064365386963e-10:
            m = m * 4294967296.0
            dk = dk - 32.0
        elif not (m < 256.0):
            m = m * 0.00390625
            dk = dk + 8.0
        elif m < 0.00390625:
            m = m * 256.0
            dk = dk - 8.0
        elif not (m < 2.0):
            m = m * 0.5
            dk = dk + 1.0
        elif m < 1.0:
            m = m * 2.0
            dk = dk - 1.0
        elif not (m < 1.4142135623730951):
            return log_poly(m * 0.5, dk + 1.0)
        else:
            return log_poly(m, dk)


def qlog(x):
    if not (x > 0.0):
        return -INF if x == 0.0 else NAN
    if x > 1.7976931348623157e+308:
        return x
    if x == 1.0:
        return 0.0
    return log_scale(x, 0.0)


def vhi(x):
    c = 134217729.0 * x
    return c - (c - x)


def erf_small_ratio(z):
    return ((1.28379167095512558561e-01 + (z * (-3.25042107247001499370e-01 + (z * (-2.84817495755985104766e-02 + (z * (-5.77027029648944159157e-03 + (z * -2.37630166566501626084e-05)))))))) / (1.0 + (z * (3.97917223959155352819e-01 + (z * (6.50222499887672944485e-02 + (z * (5.08130628187576562776e-03 + (z * (1.32494738004321644526e-04 + (z * -3.96022827877536812320e-06)))))))))))


def erf_mid_ratio(s):
    return ((-2.36211856075265944077e-03 + (s * (4.14856118683748331666e-01 + (s * (-3.72207876035701323847e-01 + (s * (3.18346619901161753674e-01 + (s * (-1.10894694282396677476e-01 + (s * (3.54783043256182359371e-02 + (s * -2.16637559486879084300e-03)))))))))))) / (1.0 + (s * (1.06420880400844228286e-01 + (s * (5.40397917702171048937e-01 + (s * (7.18286544141962662868e-02 + (s * (1.26171219808761642112e-01 + (s * (1.36370839120290507362e-02 + (s * 1.19844998467991074170e-02)))))))))))))


def erfc_near_ratio(s):
    return ((-9.86494403484714822705e-03 + (s * (-6.93858572707181764372e-01 + (s * (-1.05586262253232909814e+01 + (s * (-6.23753324503260060396e+01 + (s * (-1.62396669462573470355e+02 + (s * (-1.84605092906711035994e+02 + (s * (-8.12874355063065934246e+01 + (s * -9.81432934416914548592e+00)))))))))))))) / (1.0 + (s * (1.96512716674392571292e+01 + (s * (1.37657754143519042600e+02 + (s * (4.34565877475229228821e+02 + (s * (6.45387271733267880336e+02 + (s * (4.29008140027567833386e+02 + (s * (1.08635005541779435134e+02 + (s * (6.57024977031928170135e+00 + (s * -6.04244152148580987438e-02)))))))))))))))))


def erfc_far_ratio(s):
    return ((-9.86494292470009928597e-03 + (s * (-7.99283237680523006574e-01 + (s * (-1.77579549177547519889e+01 + (s * (-1.60636384855821916062e+02 + (s * (-6.37566443368389627722e+02 + (s * (-1.02509513161107724954e+03 + (s * -4.83519191608651397019e+02)))))))))))) / (1.0 + (s * (3.03380607434824582924e+01 + (s * (3.25792512996573918826e+02 + (s * (1.53672958608443695994e+03 + (s * (3.19985821950859553908e+03 + (s * (2.55305040643316442583e+03 + (s * (4.74528541206955367215e+02 + (s * -2.24409524465858183362e+01)))))))))))))))


def erf_small(t):
    return t + t * erf_small_ratio(t * t)


def erfc_small(x):
    if x < 1.3877787807814457e-17:
        return 1.0 - x
    if x < 0.25:
        return 1.0 - erf_small(x)
    if x < 0.84375:
        return 0.5 - (x * erf_small_ratio(x * x) + (x - 0.5))
    return (1.0 - 8.45062911510467529297e-01) - erf_mid_ratio(x - 1.0)


def tail_ratio(a):
    s = 2.0 / (a * a)
    return erfc_near_ratio(s) if a < 4.040610178208843 else erfc_far_ratio(s)


def lower_tail_far(a):
    ah = vhi(a)
    al = a - ah
    b = 0.0 - al * (ah + 0.5 * al)
    e1 = qexp((-0.5 * ah) * ah - 0.5625)
    e2 = qexp(tail_ratio(a) + b)
    return ((0.7071067811865476 / a) * e1) * e2


def lower_tail(a):
    if not (a < 1.7677669529663689):
        return 0.0 if a > 38.5 else lower_tail_far(a)
    return 0.5 * erfc_small(a * 0.7071067811865476)


def norm_pdf(x):
    a = abs_f(x)
    if not (x == x):
        return x
    if a > 40.0:
        return 0.0
    if a < 1.0:
        return 0.3989422804014327 * qexp((-0.5 * a) * a)
    ah = vhi(a)
    al = a - ah
    b = 0.0 - al * (ah + 0.5 * al)
    eb = 1.0 + b * (1.0 + b * (0.5 + b * 0.16666666666666666))
    return (0.3989422804014327 * qexp((-0.5 * ah) * ah)) * eb


def norm_cdf(x):
    if not (x == x):
        return x
    if x < 0.0:
        return lower_tail(0.0 - x)
    return 1.0 - lower_tail(x)


def acklam_center(q):
    u = q - 0.5
    r = u * u
    return (((2.506628277459239e+00 + (r * (-3.066479806614716e+01 + (r * (1.383577518672690e+02 + (r * (-2.759285104469687e+02 + (r * (2.209460984245205e+02 + (r * -3.969683028665376e+01)))))))))) * u) / (1.0 + (r * (-1.328068155288572e+01 + (r * (6.680131188771972e+01 + (r * (-1.556989798598866e+02 + (r * (1.615858368580409e+02 + (r * -5.447609879822406e+01)))))))))))


def acklam_tail(r):
    return ((2.938163982698783e+00 + (r * (4.374664141464968e+00 + (r * (-2.549732539343734e+00 + (r * (-2.400758277161838e+00 + (r * (-3.223964580411365e-01 + (r * -7.784894002430293e-03)))))))))) / (1.0 + (r * (3.754408661907416e+00 + (r * (2.445134137142996e+00 + (r * (3.224671290700398e-01 + (r * 7.784695709041462e-03)))))))))


def halley_tail(x, lq):
    a = 0.0 - x
    ah = vhi(a)
    al = a - ah
    b = 0.0 - al * (ah + 0.5 * al)
    pre = 0.7071067811865476 / a
    rs = tail_ratio(a)
    lphi = (-0.5 * ah) * ah + ((qlog(pre) - 0.5625) + (rs + b))
    g = lphi - lq
    m = (pre / 0.3989422804014327) * qexp(rs - 0.5625)
    return x - (g * m) / (1.0 + (g * (x * m + 1.0)) * 0.5)


def halley_center(x, q):
    e = lower_tail(0.0 - x) - q if q < 0.25 else -0.5 * erf_small((0.0 - x) * 0.7071067811865476) - (q - 0.5)
    u = e / norm_pdf(x)
    return x - u / (1.0 + (x * u) * 0.5)


def lower_quantile(q):
    if q < 0.02425:
        lq = qlog(q)
        return halley_tail(acklam_tail(math.sqrt(-2.0 * lq)), lq)
    return halley_center(acklam_center(q), q)


def norm_inv_cdf(p):
    if not (p > 0.0 and p < 1.0):
        return -INF if p == 0.0 else (INF if p == 1.0 else NAN)
    if not (p > 0.5):
        return lower_quantile(p)
    return 0.0 - lower_quantile(1.0 - p)


JK = [1, 0, 1, 2, 1, 1, 3, 3, 1, 1, 3, 1, 3, 2, 1, 1, 1, 4, 1, 1, 1, 3, 3, 4, 4, 1, 3, 5, 13,
      5, 2, 1, 1, 5, 5, 17, 5, 4, 1, 1, 5, 5, 5, 5, 7, 1, 1, 7, 11, 19, 5, 11, 1, 1, 5, 1, 1, 5, 13, 1, 1, 1, 3, 11,
      5, 14, 1, 3, 5, 5, 31, 6, 1, 1, 3, 3, 9, 7, 49, 6, 13, 1, 1, 1, 15, 21, 21, 6, 16, 1, 3, 1, 13, 27, 49,
      6, 19, 1, 1, 1, 15, 7, 5, 6, 22, 1, 3, 1, 15, 13, 25, 6, 25, 1, 1, 5, 5, 19, 61, 7, 1, 1, 3, 7, 11, 23, 15, 103,
      7, 4, 1, 3, 7, 13, 13, 15, 69]


def sobol_dirs(dim):
    v = [0] * (dim * 32)
    for k in range(1, 33):
        v[k - 1] = 1 << (32 - k)
    off = 0
    for j in range(1, dim):
        s, a, base = JK[off], JK[off + 1], j * 32
        for k in range(1, 33):
            if k <= s:
                v[base + k - 1] = JK[off + 2 + k - 1] << (32 - k)
                continue
            w = v[base + (k - s) - 1]
            acc = w ^ (w >> s)
            for i in range(1, s):
                if ((a >> ((s - 1) - i)) & 1) == 1:
                    acc ^= v[base + k - (i + 1)]
            v[base + k - 1] = acc
        off += 2 + s
    return v


def gray_bit(n):
    c = 0
    while (n & 1) == 1:
        n >>= 1
        c += 1
    return c


def state_at(dirs, dim, index):
    g = index ^ (index >> 1)
    x = [0] * dim
    for j in range(dim):
        acc, gg, k = 0, g, 0
        while gg != 0:
            if (gg & 1) == 1:
                acc ^= dirs[j * 32 + k]
            gg >>= 1
            k += 1
        x[j] = acc
    return x


def slice_start(c, nc, n):
    return (n // nc) * c + ((n % nc) * c) // nc


def run_slices(fn, n, nc):
    a, b = 0.0, 0.0
    for c in range(nc):
        r = fn(slice_start(c, nc, n), slice_start(c + 1, nc, n))
        a = a + r[0]
        b = b + r[1]
    return a, b


def bridge_plan(n):
    mp = [0] * 21
    ints = [0] * 63
    reals = [0.0] * 63
    mp[n - 1] = 1
    ints[0] = n - 1
    reals[2] = math.sqrt(float(n))
    j0 = 0
    for i in range(1, n):
        j = j0
        while mp[j] != 0:
            j += 1
        k = j
        while mp[k] == 0:
            k += 1
        l = j + (((k - 1) - j) >> 1)
        tl, tk, tj = float(l + 1), float(k + 1), float(j)
        lw = (tk - tl) / (tk - tj)
        rw = (tl - tj) / (tk - tj)
        sd = math.sqrt(((tl - tj) * (tk - tl)) / (tk - tj))
        j0 = 0 if k + 1 >= n else k + 1
        mp[l] = i
        ints[3 * i], ints[3 * i + 1], ints[3 * i + 2] = l, j, k
        reals[3 * i], reals[3 * i + 1], reals[3 * i + 2] = lw, rw, sd
    return ints, reals


def asian_slice(A, a, b):
    n, dirs, half, ints, reals = A['n'], A['dirs'], A['half'], A['ints'], A['reals']
    s0, kk, mdt, vdt = A['s'], A['k'], A['mdt'], A['vdt']
    s1, s2 = 0.0, 0.0
    if a >= b:
        return 0.0, 0.0
    st = state_at(dirs, n, a)
    ws = [0.0] * (2 * n)
    nf = float(n)
    for idx in range(a, b):
        for j in range(n):
            ws[j] = norm_inv_cdf(float(st[j] + half) * 2.3283064365386963e-10)
        for i in range(n):
            l, j, k = ints[3 * i], ints[3 * i + 1], ints[3 * i + 2]
            zi = reals[3 * i + 2] * ws[i]
            if i == 0:
                w = zi
            elif j == 0:
                w = reals[3 * i + 1] * ws[n + k] + zi
            else:
                w = (reals[3 * i] * ws[n + (j - 1)] + reals[3 * i + 1] * ws[n + k]) + zi
            ws[n + l] = w
        x, ax, wprev = s0, 0.0, 0.0
        for j in range(n):
            w = ws[n + j]
            dw = vdt * (w - wprev)
            x = x * qexp(mdt + dw)
            ax = ax + x
            wprev = w
        val = max_f(ax / nf - kk, 0.0)
        s1 = s1 + val
        s2 = s2 + val * val
        if idx + 1 < b:
            c = gray_bit(idx)
            for j in range(n):
                st[j] ^= dirs[j * 32 + c]
    return s1, s2


def asian():
    s, k, tau, r, q, sigma, steps, paths = 100.0, 100.0, 1.0, 0.05, 0.02, 0.2, 12, 524288
    dt = tau / float(steps)
    m, p = 0, 1
    while p < paths:
        m += 1
        p *= 2
    ints, reals = bridge_plan(steps)
    A = {'n': steps, 's': s, 'k': k, 'mdt': ((r - q) - 0.5 * (sigma * sigma)) * dt, 'vdt': sigma * math.sqrt(dt),
         'half': 1 << (31 - m), 'dirs': sobol_dirs(steps), 'ints': ints, 'reals': reals}
    sums = run_slices(lambda a, b: asian_slice(A, a, b), paths, paths if paths < 64 else 64)
    return qexp(0.0 - r * tau) * (sums[0] / float(paths))


def psor():
    s, k, tau, r, q, sigma, space, steps = 100.0, 100.0, 1.0, 0.05, 0.02, 0.2, 200, 2000
    m = space + space % 2
    i0 = m // 2
    sdv = sigma * math.sqrt(tau)
    drift = abs_f(((r - q) - 0.5 * (sigma * sigma)) * tau)
    z = max_f(max_f(5.0 * sdv, abs_f(qlog(k / s)) + 3.0 * sdv), drift + 4.0 * sdv)
    dx = (2.0 * z) / float(m)
    xmin = qlog(s) - z
    nu = 0.5 * (sigma * sigma)
    mu = (r - q) - nu
    half_mu = 0.5 * (abs_f(mu) * dx)
    nf = nu
    if half_mu > nu:
        e = qexp((-2.0 * half_mu) / nu)
        nf = half_mu * ((1.0 + e) / (1.0 - e))
    fit = nf > nu
    lo = nf / (dx * dx) - mu / (2.0 * dx)
    up = nf / (dx * dx) + mu / (2.0 * dx)
    di = (0.0 - (lo + up)) - r if fit else (-2.0 * nu) / (dx * dx) - r
    theta = 1.0 if fit else 0.5
    tol = 1e-12 * max_f(1.0, k)
    dt = tau / float(steps)
    if not ((theta * dt) * (0.0 - r) < 1.0):
        raise SystemExit('pde: time step too large for the negative rate')
    eh = qexp(0.5 * dx)
    lk = qlog(k)
    sv = [s * qexp(float(i - i0) * dx) for i in range(m + 1)]
    v = [0.0] * (m + 1)
    ob = [0.0] * (m + 1)
    wk = [0.0] * (m + 1)
    for i in range(m + 1):
        si = sv[i]
        x = xmin + float(i) * dx
        xl, xr = x - 0.5 * dx, x + 0.5 * dx
        sl, sr = si / eh, si * eh
        if not (xl < lk):
            c = 0.0
        elif not (xr > lk):
            c = k - (sr - sl) / dx
        else:
            c = ((k * (lk - xl)) - (k - sl)) / dx
        v[i] = c
        ob[i] = max_f(k - si, 0.0)
    s0 = sv[0]
    sub, dia, sup, w, om = [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]
    for t, (th, h) in enumerate(((theta, dt), (1.0, 0.5 * dt))):
        sub[t] = 0.0 - (th * h) * lo
        dia[t] = 1.0 - (th * h) * di
        sup[t] = 0.0 - (th * h) * up
        rho = (2.0 * math.sqrt(sub[t] * sup[t])) / dia[t] if sub[t] * sup[t] > 0.0 else 0.0
        om[t] = 2.0 / (1.0 + math.sqrt(1.0 - rho * rho)) if (rho > 0.0 and rho < 1.0) else 1.0
        w[t] = (1.0 - th) * h
    sweeps = 0
    for n in range(steps):
        cap, lim = 64 * steps + 1000, 268435456 // m
        budget = (cap if cap < lim else lim) - sweeps
        taun = float(n + 1) * dt
        half = taun - 0.5 * dt
        parts, t = (2, 1) if n < 2 else (1, 0)
        used = 0.0
        sb, db, pb, wt, ot = sub[t], dia[t], sup[t], w[t], om[t]
        for ph in range(parts):
            tt = (half if ph == 0 else taun) if parts == 2 else taun
            for i in range(1, m):
                wk[i] = v[i] + wt * ((lo * v[i - 1] + di * v[i]) + up * v[i + 1])
            fwd = max_f(k * qexp(0.0 - r * tt) - s0 * qexp(0.0 - q * tt), 0.0)
            v[0] = max_f(fwd, k - s0)
            v[m] = 0.0
            it = 0
            while True:
                err = 0.0
                for i in range(1, m):
                    vi = v[i]
                    gs = ((wk[i] - sb * v[i - 1]) - pb * v[i + 1]) / db
                    vn = vi + ot * (gs - vi)
                    o = ob[i]
                    if not (o > vn):
                        o = vn
                    d = o - vi
                    if d < 0.0:
                        d = 0.0 - d
                    v[i] = o
                    if d > err or d != d:
                        err = d
                if err != err:
                    u = -1.0
                    break
                if not (err > tol):
                    u = float(it + 1)
                    break
                if it + 1 >= budget or it >= 1000:
                    u = -1.0
                    break
                it += 1
            if u < 0.0:
                raise SystemExit('PSOR budget exhausted')
            used = used + u
        sweeps += int(used)
    return max_f(v[i0], 0.0)


def log_ratio(a, b):
    x = a / b
    if x > 2.2250738585072014e-308 and x < 1.7976931348623157e+308:
        return qlog(x)
    return qlog(a) - qlog(b)


def erf_q(x):
    """erf for |x| < 0.84375, the only range black reaches (|d| < 0.25, so |d / sqrt 2| < 0.18)."""
    return erf_small(x)


def otm_call(a, b, d1, d2):
    return max_f(a * norm_cdf(d1) - b * norm_cdf(d2), 0.0)


def otm_put(a, b, d1, d2):
    return max_f(b * norm_cdf(0.0 - d2) - a * norm_cdf(0.0 - d1), 0.0)


def atm_call(a, b, d1, d2):
    return 0.5 * (a - b) + 0.5 * (a * erf_q(d1 * 0.7071067811865476) - b * erf_q(d2 * 0.7071067811865476))


def black(call, a, b, lnfk, sd):
    d1 = lnfk / sd + 0.5 * sd
    d2 = d1 - sd
    if abs_f(d1) < 0.25 and abs_f(d2) < 0.25:
        c = atm_call(a, b, d1, d2)
        return max_f(c, max_f(a - b, 0.0)) if call else max_f(c - (a - b), max_f(b - a, 0.0))
    if a > b:
        return (a - b) + otm_put(a, b, d1, d2) if call else otm_put(a, b, d1, d2)
    if call:
        return otm_call(a, b, d1, d2)
    return (b - a) + otm_call(a, b, d1, d2)


def black_scale(a, b, lnfk, sd):
    d1 = lnfk / sd + 0.5 * sd
    d2 = d1 - sd
    if abs_f(d1) < 0.25 and abs_f(d2) < 0.25:
        return 0.5 * abs_f(a - b) + 0.5 * (abs_f(a * erf_q(d1 * 0.7071067811865476)) + abs_f(b * erf_q(d2 * 0.7071067811865476)))
    if a > b:
        return (a - b) + (b * norm_cdf(0.0 - d2) + a * norm_cdf(0.0 - d1))
    return (b - a) + (a * norm_cdf(d1) + b * norm_cdf(d2))


def residual(p, sigma):
    call, a, b, lnfk, rt, target = p
    sd = sigma * rt
    if sd > 0.0:
        v = black(call, a, b, lnfk, sd)
    else:
        v = max_f(a - b, 0.0) if call else max_f(b - a, 0.0)
    return v - target


def brent(p, a, fa, b, fb, c, fc, d, e):
    n = 0
    while True:
        if (fb > 0.0 and fc > 0.0) or (fb < 0.0 and fc < 0.0):
            c, fc, d, e = a, fa, b - a, b - a
        if abs_f(fc) < abs_f(fb):
            a, fa, b, fb, c, fc = b, fb, c, fc, b, fb
        tol1 = 4.440892098500626e-16 * abs_f(b) + 1e-320
        xm = 0.5 * (c - b)
        if not (abs_f(xm) > tol1) or fb == 0.0 or n >= 200:
            return b
        interp = (not (abs_f(e) < tol1)) and abs_f(fa) > abs_f(fb)
        pp, qq = 0.0, 1.0
        if interp:
            s = fb / fa
            if a == c:
                pp = (2.0 * xm) * s
                qq = 1.0 - s
            else:
                qf, rf = fa / fc, fb / fc
                pp = s * (((2.0 * xm) * qf) * (qf - rf) - (b - a) * (rf - 1.0))
                qq = ((qf - 1.0) * (rf - 1.0)) * (s - 1.0)
        q0 = 0.0 - qq if pp > 0.0 else qq
        p0 = abs_f(pp)
        accept = interp and (2.0 * p0 < min_f((3.0 * xm) * q0 - abs_f(tol1 * q0), abs_f(e * q0)))
        d2, e2 = (p0 / q0, d) if accept else (xm, xm)
        bn = b + (d2 if abs_f(d2) > tol1 else (0.0 - tol1 if xm < 0.0 else tol1))
        a, fa, b, fb, d, e = b, fb, bn, residual(p, bn), d2, e2
        n += 1


def halley(p, sigma, lo, hi):
    n = 0
    a, lnfk, rt = p[1], p[3], p[4]
    while True:
        sd = sigma * rt
        d1 = lnfk / sd + 0.5 * sd
        d2 = d1 - sd
        f = residual(p, sigma)
        vega = (a * norm_pdf(d1)) * rt
        lo2 = sigma if f < 0.0 else lo
        hi2 = sigma if f > 0.0 else hi
        dn = f / vega
        corr = 1.0 - (0.5 * dn) * ((d1 * d2) / sigma)
        step = dn / corr if (corr > 0.5 and corr < 2.0) else dn
        cand = sigma - step
        nxt = cand if (cand > lo2 and cand < hi2) else 0.5 * (lo2 + hi2)
        if f == 0.0:
            return sigma
        if not (abs_f(nxt - sigma) > 1e-15 * nxt):
            return nxt
        if n >= 60:
            flo, fhi = residual(p, lo2), residual(p, hi2)
            return brent(p, lo2, flo, hi2, fhi, lo2, flo, hi2 - lo2, hi2 - lo2)
        sigma, lo, hi = nxt, lo2, hi2
        n += 1


def implied_vol(call, s, k, tau, r, q, price):
    a = s * qexp(0.0 - q * tau)
    b = k * qexp(0.0 - r * tau)
    lower = max_f(a - b, 0.0) if call else max_f(b - a, 0.0)
    upper = a if call else b
    if not (finite_f(a) and finite_f(b) and a > 0.0 and b > 0.0) or price < lower or not (price < upper) or price == lower:
        return 0.0
    p = (call, a, b, log_ratio(a, b), math.sqrt(tau), price)
    x = abs_f(p[3])
    g0 = math.sqrt((2.0 * x) / tau) if x > 1e-12 else p[5] / ((0.3989422804014327 * p[1]) * p[4])
    g = 1e-300 if not (g0 > 1e-300) else (10.0 if g0 > 10.0 else g0)
    if residual(p, g) > 0.0:
        lo, hi = 0.0, g
    else:
        lo, hi = g, 2.0 * g
        while not (residual(p, hi) > 0.0 or hi > 16384.0):
            lo, hi = hi, 2.0 * hi
    if not (residual(p, hi) > 0.0):
        return 0.0
    sigma = halley(p, g if (not (g < lo) and not (g > hi)) else 0.5 * (lo + hi), lo, hi)
    if not (finite_f(sigma) and sigma > 0.0):
        return 0.0
    if abs_f(residual(p, sigma)) > 1e-9 * p[5] + 1.4210854715202004e-14 * black_scale(p[1], p[2], p[3], sigma * p[4]):
        return 0.0
    return sigma


def bs_value(call, s, k, tau, r, q, sigma):
    a = s * qexp(0.0 - q * tau)
    b = k * qexp(0.0 - r * tau)
    sd = sigma * math.sqrt(tau)
    if not (tau > 0.0):
        return max_f(s - k, 0.0) if call else max_f(k - s, 0.0)
    if not (sd > 0.0) or a == 0.0 or b == 0.0:
        return max_f(a - b, 0.0) if call else max_f(b - a, 0.0)
    return black(call, a, b, log_ratio(a, b), sd)


def iv_case(i):
    u = (float((i * 7919) % 100000) + 0.5) / 100000.0
    v = (float((i * 104729) % 99991) + 0.5) / 99991.0
    w = (float((i * 15485863) % 99989) + 0.5) / 99989.0
    call = i % 2 == 0
    k = 100.0 * qexp(0.8 * u - 0.4)
    tau = 0.25 + 1.75 * v
    sig = 0.1 + 0.5 * w
    price = bs_value(call, 100.0, k, tau, 0.03, 0.01, sig)
    if not finite_f(price):
        price = 0.0
    return implied_vol(call, 100.0, k, tau, 0.03, 0.01, price)


def iv_chunk(a, b):
    acc = 0.0
    for i in range(a, b):
        acc = acc + iv_case(i)
    return acc, 0.0


def iv():
    return run_slices(iv_chunk, 100000, 64)[0]


def main():
    wl = sys.argv[1] if len(sys.argv) > 1 else 'asian'
    t0 = time.perf_counter()
    x = psor() if wl == 'psor' else (iv() if wl == 'iv' else asian())
    ms = (time.perf_counter() - t0) * 1000.0
    rss = 0
    with open('/proc/self/status') as f:
        for ln in f:
            if ln.startswith('VmHWM:'):
                rss = int(ln.split()[1])
    print('ms=%.3f sum=%s value=%.17g rss_kb=%d' % (ms, struct.pack('>d', x).hex(), x, rss))


if __name__ == '__main__':
    main()
