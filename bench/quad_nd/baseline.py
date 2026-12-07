# bench/quad_nd/baseline.py -- Python/NumPy arm for 6-language QAGS / QAWO / HCubature benchmark.
import math
import time
import numpy as np

EPS = 2.220446049250313e-16
UFLOW = 2.2250738585072014e-308
OFLOW = 1.7976931348623157e308
GM_L2 = 0.3585685828003181
GM_L4 = 0.9486832980505138
GM_L5 = 0.6882472016116853

XG15 = np.array([
    -0.9914553711208126, -0.9491079123427585, -0.8648644233597691, -0.7415311855993944,
    -0.5860872354676911, -0.4058451513773972, -0.2077849550078985, 0.0,
     0.2077849550078985,  0.4058451513773972,  0.5860872354676911,  0.7415311855993944,
     0.8648644233597691,  0.9491079123427585,  0.9914553711208126,
], dtype=np.float64)
WK15 = np.array([
    0.022935322010529225, 0.06309209262997855, 0.10479001032225018, 0.14065325971552592,
    0.1690047266392679,   0.1903505780647854,  0.2044329400752989,  0.20948214108472782,
    0.2044329400752989,   0.1903505780647854,  0.1690047266392679,  0.14065325971552592,
    0.10479001032225018,  0.06309209262997855, 0.022935322010529225,
], dtype=np.float64)
WG15 = np.array([
    0.0, 0.1294849661688697, 0.0, 0.27970539148927667, 0.0, 0.38183005050511894, 0.0,
    0.4179591836734694,  0.0, 0.38183005050511894, 0.0, 0.27970539148927667, 0.0, 0.1294849661688697, 0.0,
], dtype=np.float64)

XG21 = np.array([
    -0.9956571630258081, -0.9739065285171717, -0.9301574913557082, -0.8650633666889845,
    -0.7808177265864169, -0.6794095682990244, -0.5627571346686047, -0.4333953941292472,
    -0.2943928627014602, -0.1488743389816312,  0.0,
     0.1488743389816312,  0.2943928627014602,  0.4333953941292472,  0.5627571346686047,
     0.6794095682990244,  0.7808177265864169,  0.8650633666889845,  0.9301574913557082,
     0.9739065285171717,  0.9956571630258081,
], dtype=np.float64)
WK21 = np.array([
    0.011694638867371874, 0.03255816230796473, 0.054755896574351996, 0.07503967481091995,
    0.0931254545836976,   0.10938715880229764, 0.12349197626206585,  0.13470921731147333,
    0.14277593857706008,  0.1477391049013385,  0.1494455540029169,
    0.1477391049013385,   0.14277593857706008, 0.13470921731147333,  0.12349197626206585,
    0.10938715880229764,  0.0931254545836976,  0.07503967481091995,  0.054755896574351996,
    0.03255816230796473,  0.011694638867371874,
], dtype=np.float64)
WG21 = np.array([
    0.0, 0.06667134430868814, 0.0, 0.1494513491505806, 0.0, 0.21908636251598204, 0.0,
    0.26926671930999636, 0.0, 0.29552422471475287, 0.0,
    0.29552422471475287, 0.0, 0.26926671930999636, 0.0, 0.21908636251598204, 0.0,
    0.1494513491505806,  0.0, 0.06667134430868814, 0.0,
], dtype=np.float64)

T24 = np.cos(np.arange(25, dtype=np.float64) * (math.pi / 24.0))
DCT24 = np.cos(np.outer(np.arange(25), np.arange(25)) * (math.pi / 24.0))
DCT24[:, 0] *= 0.5; DCT24[:, 24] *= 0.5; DCT24 *= (1.0 / 12.0)
DCT24[0, :] *= 0.5; DCT24[24, :] *= 0.5

DCT12 = np.cos(np.outer(np.arange(13), np.arange(13)) * (math.pi / 12.0))
DCT12[:, 0] *= 0.5; DCT12[:, 12] *= 0.5; DCT12 *= (1.0 / 6.0)
DCT12[0, :] *= 0.5; DCT12[12, :] *= 0.5


def fnv_vec(v):
    h = 2166136261
    for x in v:
        s = float(x) * 1048576.0
        q = int(s - 0.5) if s < 0.0 else int(s + 0.5)
        h = ((h ^ (q & 0xffffffff)) * 16777619) & 0xffffffff
    return h


def qk_error(err0, resasc, resabs):
    e1 = err0
    if resasc != 0.0 and err0 != 0.0:
        q = (200.0 * err0) / resasc
        e1 = resasc * (q * math.sqrt(q) if q < 1.0 else 1.0)
    fl = 50.0 * EPS * resabs
    if resabs > UFLOW / (50.0 * EPS) and fl > e1:
        e1 = fl
    return e1


def gk15_raw(f, a, b):
    c = 0.5 * a + 0.5 * b
    h = 0.5 * b - 0.5 * a
    dh = abs(h)
    ys = f(c + h * XG15)
    resk = float(np.dot(WK15, ys))
    resg = float(np.dot(WG15, ys))
    rabs = float(np.dot(WK15, np.abs(ys))) * dh
    rasc = float(np.dot(WK15, np.abs(ys - 0.5 * resk))) * dh
    return resk * h, qk_error(abs((resk - resg) * h), rasc, rabs), rabs, rasc


def gk21_raw(f, a, b):
    c = 0.5 * a + 0.5 * b
    h = 0.5 * b - 0.5 * a
    dh = abs(h)
    ys = f(c + h * XG21)
    resk = float(np.dot(WK21, ys))
    resg = float(np.dot(WG21, ys))
    rabs = float(np.dot(WK21, np.abs(ys))) * dh
    rasc = float(np.dot(WK21, np.abs(ys - 0.5 * resk))) * dh
    return resk * h, qk_error(abs((resk - resg) * h), rasc, rabs), rabs, rasc


def wynn_step(ep, r3, n, nres):
    cur = ep[n - 1]
    if n < 3:
        return n, nres, cur, OFLOW
    nres += 1
    newelm = (n - 1) // 2
    ep[n + 1] = cur
    ep[n - 1] = OFLOW
    num = n
    k1 = n - 1
    best_r = cur
    best_e = OFLOW
    early = False
    for i in range(1, newelm + 1):
        k2 = k1 - 1; k3 = k1 - 2
        res = ep[k1 + 2]; e0 = ep[k3]; e1 = ep[k2]; e2 = res
        e1abs = abs(e1)
        d2 = e2 - e1; err2 = abs(d2); tol2 = max(abs(e2), e1abs) * EPS
        d3 = e1 - e0; err3 = abs(d3); tol3 = max(e1abs, abs(e0)) * EPS
        if err2 <= tol2 and err3 <= tol3:
            best_r = res; best_e = err2 + err3; early = True; break
        e3 = ep[k1]; ep[k1] = e1
        d1 = e1 - e3; err1 = abs(d1); tol1 = max(e1abs, abs(e3)) * EPS
        if err1 <= tol1 or err2 <= tol2 or err3 <= tol3:
            n = i + i - 1; break
        ss = 1.0 / d1 + 1.0 / d2 - 1.0 / d3
        if not math.isfinite(ss) or abs(ss * e1) <= 1.0e-4:
            n = i + i - 1; break
        rn = e1 + 1.0 / ss
        ep[k1] = rn; k1 -= 2
        er = err2 + abs(rn - e2) + err3
        if er <= best_e:
            best_e = er; best_r = rn
    if early:
        return n, nres, best_r, max(best_e, 5.0 * EPS * abs(best_r))
    if n == 50:
        n = 49
    ib = 1 if (num & 1) == 0 else 0
    for _ in range(newelm + 1):
        ep[ib] = ep[ib + 2]; ib += 2
    if num != n:
        off = num - n
        ep[:n] = ep[off:off + n]
    if nres < 4:
        r3[nres - 1] = best_r; e0 = OFLOW
    else:
        e0 = abs(best_r - r3[2]) + abs(best_r - r3[1]) + abs(best_r - r3[0])
        r3[0] = r3[1]; r3[1] = r3[2]; r3[2] = best_r
    return n, nres, best_r, max(e0, 5.0 * EPS * abs(best_r))


def heap_push4(buf, sz, a, b, v, e):
    pos = sz
    buf[pos, 0] = a; buf[pos, 1] = b; buf[pos, 2] = v; buf[pos, 3] = e
    while pos > 0:
        par = (pos - 1) >> 1
        if buf[pos, 3] > buf[par, 3]:
            tmp = buf[pos].copy(); buf[pos] = buf[par]; buf[par] = tmp
            pos = par
        else:
            break


def heap_drop4(buf, sz):
    nsz = sz - 1
    if nsz == 0:
        return
    buf[0] = buf[nsz]
    pos = 0
    while True:
        l = 2 * pos + 1; r = l + 1
        if l >= nsz:
            break
        best = r if (r < nsz and buf[r, 3] > buf[l, 3]) else l
        if buf[best, 3] > buf[pos, 3]:
            tmp = buf[pos].copy(); buf[pos] = buf[best]; buf[best] = tmp
            pos = best
        else:
            break


def quad_qags(f, a, b, atol, rtol, cap):
    v0, e0, _, _ = gk21_raw(f, a, b)
    ebnd = max(atol, rtol * abs(v0))
    if e0 <= ebnd or cap <= 1:
        return v0
    buf = np.zeros((cap, 4), dtype=np.float64)
    ep = np.zeros(52, dtype=np.float64)
    r3 = np.zeros(3, dtype=np.float64)
    buf[0] = (a, b, v0, e0); ep[0] = v0
    area = v0; errsum = e0; res_best = v0; err_best = OFLOW
    erlarg = e0; ertest = ebnd; small = abs(b - a) * 0.375
    n = 1; hsz = 1; dsz = 0; ep_n = 1; nres = 0; ktmin = 0
    ir1 = ir2 = ir3 = ierro = 0
    extrap = False; noext = False
    while True:
        if not noext and extrap:
            do_ext = (ierro >= 3 or erlarg <= ertest)
            if not do_ext:
                found = False
                while hsz > 0:
                    a1, b2, r_old, e_old = float(buf[0, 0]), float(buf[0, 1]), float(buf[0, 2]), float(buf[0, 3])
                    heap_drop4(buf, hsz); hsz -= 1
                    if abs(b2 - a1) > small:
                        found = True; break
                    dst = cap - dsz - 1
                    buf[dst] = (a1, b2, r_old, e_old); dsz += 1
                if not found:
                    do_ext = True
            if do_ext:
                ep[ep_n] = area; ep_n += 1
                ep_n, nres, reseps, abseps = wynn_step(ep, r3, ep_n, nres)
                ktmin += 1
                if ktmin > 5 and err_best < 1.0e-3 * errsum:
                    break
                if math.isfinite(reseps) and math.isfinite(abseps) and abseps < err_best:
                    ktmin = 0; res_best = reseps; err_best = abseps
                    ertest = max(atol, rtol * abs(reseps))
                    if err_best <= ertest:
                        return res_best
                if ep_n == 1:
                    noext = True
                while dsz > 0:
                    src = cap - dsz
                    heap_push4(buf, hsz, float(buf[src, 0]), float(buf[src, 1]), float(buf[src, 2]), float(buf[src, 3]))
                    hsz += 1; dsz -= 1
                small *= 0.5; erlarg = errsum; extrap = False
                continue
        else:
            if hsz == 0:
                break
            a1, b2, r_old, e_old = float(buf[0, 0]), float(buf[0, 1]), float(buf[0, 2]), float(buf[0, 3])
            heap_drop4(buf, hsz); hsz -= 1
            if not noext and n > 1 and abs(b2 - a1) <= small:
                dst = cap - dsz - 1
                buf[dst] = (a1, b2, r_old, e_old); dsz += 1; extrap = True; continue
        mid = 0.5 * a1 + 0.5 * b2
        if mid == a1 or mid == b2 or abs(b2 - a1) <= 100.0 * EPS * (abs(a1) + abs(b2)) + 1000.0 * UFLOW:
            heap_push4(buf, hsz, a1, b2, r_old, e_old); hsz += 1; break
        v1, e1, _, sc1 = gk21_raw(f, a1, mid)
        v2, e2, _, sc2 = gk21_raw(f, mid, b2)
        a12 = v1 + v2; e12 = e1 + e2
        area += a12 - r_old; errsum = max(0.0, errsum + e12 - e_old)
        if sc1 != e1 and sc2 != e2 and abs(r_old - a12) <= 1.0e-5 * abs(a12) and e12 >= 0.99 * e_old:
            if extrap: ir2 += 1
            else: ir1 += 1
        if n > 10 and e12 > e_old:
            ir3 += 1
        if ir2 >= 5:
            ierro = 3
        ebnd = max(atol, rtol * abs(area)); ertest = ebnd
        erlarg = max(0.0, erlarg - e_old)
        if abs(mid - a1) > small:
            erlarg += e12
        heap_push4(buf, hsz, a1, mid, v1, e1); hsz += 1
        heap_push4(buf, hsz, mid, b2, v2, e2); hsz += 1
        n += 1
        if errsum <= ebnd or ir1 + ir2 >= 10 or ir3 >= 20 or n >= cap:
            break
    sv = float(np.sum(buf[:hsz, 2])) + float(np.sum(buf[cap - dsz:cap, 2]))
    se = float(np.sum(buf[:hsz, 3])) + float(np.sum(buf[cap - dsz:cap, 3]))
    return res_best if (math.isfinite(res_best) and math.isfinite(err_best) and err_best < se) else sv


def solve_tri_anchor(ap, p2, sp, cp, m1, m2, start_m):
    sz = 49 - start_m
    asub = [0.0] * sz; d0 = [0.0] * sz; u1 = [0.0] * sz; u2 = [0.0] * sz; rhs = [0.0] * sz
    for idx in range(sz):
        m = idx + start_m; k = 2.0 * m
        if m == 1:
            d0[idx] = 2.0 - p2 / 12.0; u1[idx] = p2 / 24.0
            rhs[idx] = -4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0
        else:
            asub[idx] = p2 / (2.0 * (k - 1.0) * (k - 2.0))
            d0[idx] = 2.0 - p2 / (k * k - 1.0)
            u1[idx] = p2 / (2.0 * (k + 1.0) * (k + 2.0))
            rhs[idx] = (-4.0 * cp / (k * k - 1.0)
                        - 2.0 * ap * sp / ((k + 1.0) * ((k + 1.0) ** 2 - 1.0))
                        + 2.0 * ap * sp / ((k - 1.0) * ((k - 1.0) ** 2 - 1.0)))
    if start_m == 2:
        rhs[0] -= asub[0] * m2
    rhs[sz - 1] -= u1[sz - 1] * (-2.0 * cp / (98.0 * 98.0 - 1.0))
    mpiv = OFLOW
    for i in range(sz - 1):
        if abs(asub[i + 1]) > abs(d0[i]):
            d0[i], asub[i + 1] = asub[i + 1], d0[i]
            u1[i], d0[i + 1] = d0[i + 1], u1[i]
            u2[i], u1[i + 1] = u1[i + 1], u2[i]
            rhs[i], rhs[i + 1] = rhs[i + 1], rhs[i]
        if abs(d0[i]) < mpiv: mpiv = abs(d0[i])
        fac = 0.0 if d0[i] == 0.0 else asub[i + 1] / d0[i]
        d0[i + 1] -= fac * u1[i]; u1[i + 1] -= fac * u2[i]; rhs[i + 1] -= fac * rhs[i]
    if abs(d0[sz - 1]) < mpiv: mpiv = abs(d0[sz - 1])
    v = [0.0] * sz
    v[sz - 1] = rhs[sz - 1] / d0[sz - 1]
    v[sz - 2] = (rhs[sz - 2] - u1[sz - 2] * v[sz - 1]) / d0[sz - 2]
    for i in range(sz - 3, -1, -1):
        v[i] = (rhs[i] - u1[i] * v[i + 1] - u2[i] * v[i + 2]) / d0[i]
    return v, mpiv


def qawo_moments(p):
    ap = abs(p); sp = math.sin(ap); cp = math.cos(ap); p2 = ap * ap
    m0 = 2.0 * sp / ap; m1 = 2.0 * (sp - ap * cp) / p2
    m2 = (2.0 * (p2 - 4.0) * sp + 8.0 * ap * cp) / (p2 * ap)
    M = np.zeros(25, dtype=np.float64)
    M[0] = m0; M[1] = m1; M[2] = m2
    if ap > 24.0:
        for k in range(2, 24):
            k2m1 = k * k - 1.0
            if k & 1:
                M[k + 1] = (k + 1) * (M[k - 1] / (k - 1) - (2.0 * M[k] + 4.0 * sp / k2m1) / ap)
            else:
                M[k + 1] = (k + 1) * (M[k - 1] / (k - 1) + (2.0 * M[k] + 4.0 * cp / k2m1) / ap)
    else:
        v2, piv2 = solve_tri_anchor(ap, p2, sp, cp, m1, m2, 2)
        res2 = abs((2.0 - p2 / 12.0) * m2 + (p2 / 24.0) * v2[0] - (-4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0))
        vsel, sm = v2, 2
        if not (res2 <= 1.0e-10 and piv2 >= 1.0e-3):
            v1, _ = solve_tri_anchor(ap, p2, sp, cp, m1, m2, 1)
            if abs(v1[0] - m2) <= res2:
                vsel, sm = v1, 1
        for i in range(1, 13):
            M[2 * i] = m2 if (i == 1 and sm == 2) else vsel[i - sm]
        for i in range(1, 12):
            k = 2.0 * i + 1.0
            M[2 * i + 1] = -2.0 * sp / (k * k - 1.0) - 0.5 * ap * (M[2 * i + 2] / (k + 1.0) - M[2 * i] / (k - 1.0))
    if p < 0.0:
        M[1::2] = -M[1::2]
    return M


def qawo_panel(a, b, aa, bb, omega, is_cos):
    c = 0.5 * a + 0.5 * b; h = 0.5 * b - 0.5 * a; pp = omega * h; ap = abs(pp)
    if ap <= 4.0:
        def wf(x):
            d = x - 0.6
            fv = np.exp(-aa * x) / (1.0 + bb * d * d)
            return fv * (np.cos(omega * x) if is_cos else np.sin(omega * x))
        v, e, _, _ = gk15_raw(wf, a, b)
        return v, e
    xs = c + h * T24
    ds = xs - 0.6
    fs = np.exp(-aa * xs) / (1.0 + bb * ds * ds)
    c24 = DCT24 @ fs
    c12 = DCT12 @ fs[::2]
    ms = qawo_moments(pp)
    ev24 = float(np.dot(c24[0::2], ms[0::2])); od24 = float(np.dot(c24[1::2], ms[1::2]))
    ev12 = float(np.dot(c12[0::2], ms[0:13:2])); od12 = float(np.dot(c12[1::2], ms[1:12:2]))
    co = math.cos(omega * c); si = math.sin(omega * c)
    v24 = h * ((co * ev24 - si * od24) if is_cos else (si * ev24 + co * od24))
    v12 = h * ((co * ev12 - si * od12) if is_cos else (si * ev12 + co * od12))
    tail = abs(float(c24[22])) + abs(float(c24[23])) + abs(float(c24[24]))
    return v24, max(max(abs(v24 - v12), abs(h) * tail * (2.0 / ap)), 50.0 * EPS * abs(v24))


def quad_qawo(a, b, aa, bb, omega, is_cos, atol, rtol, cap):
    v0, e0 = qawo_panel(a, b, aa, bb, omega, is_cos)
    if e0 <= max(atol, rtol * abs(v0)) or cap <= 1:
        return v0
    buf = np.zeros((cap, 4), dtype=np.float64)
    buf[0] = (a, b, v0, e0)
    n = 1; hsz = 1; stall = 0; area = v0; errsum = e0
    while True:
        a1, b2, r0, e_old = float(buf[0, 0]), float(buf[0, 1]), float(buf[0, 2]), float(buf[0, 3])
        heap_drop4(buf, hsz); hsz -= 1
        mid = 0.5 * a1 + 0.5 * b2
        if mid == a1 or mid == b2:
            heap_push4(buf, hsz, a1, b2, r0, e_old); hsz += 1; break
        v1, e1 = qawo_panel(a1, mid, aa, bb, omega, is_cos)
        v2, e2 = qawo_panel(mid, b2, aa, bb, omega, is_cos)
        a12 = v1 + v2; e12 = e1 + e2
        area += a12 - r0; errsum = max(0.0, errsum + e12 - e_old)
        if abs(r0 - a12) <= 1.0e-5 * abs(a12) and e12 >= 0.99 * e_old:
            stall += 1
        heap_push4(buf, hsz, a1, mid, v1, e1); hsz += 1
        heap_push4(buf, hsz, mid, b2, v2, e2); hsz += 1
        n += 1
        if errsum <= max(atol, rtol * abs(area)) or stall >= 15 or n >= cap:
            break
    return float(np.sum(buf[:hsz, 2]))


def make_gm7_offsets(d):
    # Precompute canonical [-1, 1]^d point matrix of shape (npts, d) for vectorized NumPy evaluation
    pts = [np.zeros(d, dtype=np.float64)]
    for i in range(d):
        p = np.zeros(d); p[i] = GM_L2; pts.append(p)
        p = np.zeros(d); p[i] = -GM_L2; pts.append(p)
    for i in range(d):
        p = np.zeros(d); p[i] = GM_L4; pts.append(p)
        p = np.zeros(d); p[i] = -GM_L4; pts.append(p)
    for i in range(d - 1):
        for j in range(i + 1, d):
            for si in (GM_L4, -GM_L4):
                for sj in (GM_L4, -GM_L4):
                    p = np.zeros(d); p[i] = si; p[j] = sj; pts.append(p)
    for mask in range(1 << d):
        p = np.array([GM_L5 if (mask >> i) & 1 else -GM_L5 for i in range(d)], dtype=np.float64)
        pts.append(p)
    return np.asarray(pts, dtype=np.float64)


GM_OFF = {3: make_gm7_offsets(3), 4: make_gm7_offsets(4)}


def gm7_eval(f_batch, c, h, d):
    pts = c + h * GM_OFF[d]
    ys = f_batch(pts)
    s1 = float(ys[0])
    s2_arr = ys[1:1 + 2 * d].reshape(d, 2).sum(axis=1)
    s3_arr = ys[1 + 2 * d:1 + 4 * d].reshape(d, 2).sum(axis=1)
    s2 = float(s2_arr.sum()); s3 = float(s3_arr.sum())
    s4_start = 1 + 4 * d; s4_end = s4_start + 2 * d * (d - 1)
    s4 = float(ys[s4_start:s4_end].sum())
    s5 = float(ys[s4_end:].sum())
    best_ax = -1; best_d4 = -1.0; best_hw = -1.0
    for i in range(d):
        ci = float(c[i]); hi = float(h[i]); ahi = abs(hi)
        d4 = abs((float(s3_arr[i]) - 2.0 * s1) - 7.0 * (float(s2_arr[i]) - 2.0 * s1))
        can = ahi > 100.0 * EPS * (abs(ci) + ahi) + 1000.0 * UFLOW and ci - 0.5 * ahi != ci and ci + 0.5 * ahi != ci
        if can and (best_ax < 0 or d4 > 1.1 * best_d4 or (d4 >= 0.9 * best_d4 and ahi > best_hw)):
            best_ax = i; best_d4 = d4; best_hw = ahi
    vol = float(np.prod(2.0 * h))
    ncorn = 1 << d; df = float(d)
    w1 = (12824.0 - 9120.0 * df + 400.0 * df * df) / 19683.0
    w2 = 980.0 / 6561.0; w3 = (1820.0 - 400.0 * df) / 19683.0
    w4 = 200.0 / 19683.0; w5 = 6859.0 / (19683.0 * ncorn)
    wp1 = (729.0 - 950.0 * df + 50.0 * df * df) / 729.0
    wp2 = 245.0 / 486.0; wp3 = (265.0 - 100.0 * df) / 1458.0; wp4 = 25.0 / 729.0
    i7 = vol * (w1 * s1 + w2 * s2 + w3 * s3 + w4 * s4 + w5 * s5)
    i5 = vol * (wp1 * s1 + wp2 * s2 + wp3 * s3 + wp4 * s4)
    return i7, abs(i7 - i5), best_ax


def bheap_push(buf, sz, d, c, h, val, err, ax):
    pos = sz; eoff = 2 * d + 1
    buf[pos, :d] = c; buf[pos, d:2 * d] = h
    buf[pos, 2 * d] = val; buf[pos, eoff] = err; buf[pos, 2 * d + 2] = ax
    while pos > 0:
        par = (pos - 1) >> 1
        if buf[pos, eoff] > buf[par, eoff]:
            tmp = buf[pos].copy(); buf[pos] = buf[par]; buf[par] = tmp
            pos = par
        else:
            break


def bheap_drop(buf, sz, d):
    nsz = sz - 1; eoff = 2 * d + 1
    if nsz == 0:
        return
    buf[0] = buf[nsz]
    pos = 0
    while True:
        l = 2 * pos + 1; r = l + 1
        if l >= nsz:
            break
        best = r if (r < nsz and buf[r, eoff] > buf[l, eoff]) else l
        if buf[best, eoff] > buf[pos, eoff]:
            tmp = buf[pos].copy(); buf[pos] = buf[best]; buf[best] = tmp
            pos = best
        else:
            break


def quad_hcubature(f_batch, d, atol, rtol, cap):
    c0 = np.full(d, 0.5, dtype=np.float64); h0 = np.full(d, 0.5, dtype=np.float64)
    v0, e0, ax0 = gm7_eval(f_batch, c0, h0, d)
    if e0 <= max(atol, rtol * abs(v0)) or cap <= 1:
        return v0
    buf = np.zeros((cap, 2 * d + 3), dtype=np.float64)
    bheap_push(buf, 0, d, c0, h0, v0, e0, ax0)
    n = 1; area = v0; errsum = e0
    while True:
        ax = int(buf[0, 2 * d + 2])
        if ax < 0:
            break
        cc = buf[0, :d].copy(); hh = buf[0, d:2 * d].copy()
        vo = float(buf[0, 2 * d]); eo = float(buf[0, 2 * d + 1])
        bheap_drop(buf, n, d); n -= 1
        hhalf = 0.5 * hh[ax]; ca = cc[ax]
        hh[ax] = hhalf
        cl = cc.copy(); cr = cc.copy()
        cl[ax] = ca - hhalf; cr[ax] = ca + hhalf
        vl, el, axl = gm7_eval(f_batch, cl, hh, d)
        vr, er, axr = gm7_eval(f_batch, cr, hh, d)
        area += (vl + vr) - vo; errsum = max(0.0, errsum + (el + er) - eo)
        bheap_push(buf, n, d, cl, hh, vl, el, axl); n += 1
        bheap_push(buf, n, d, cr, hh, vr, er, axr); n += 1
        if errsum <= max(atol, rtol * abs(area)):
            sv = float(np.sum(buf[:n, 2 * d])); se = float(np.sum(buf[:n, 2 * d + 1]))
            if se <= max(atol, rtol * abs(sv)) or n >= cap:
                return sv
            area = sv; errsum = se
        elif n >= cap:
            break
    return float(np.sum(buf[:n, 2 * d]))


def main():
    out1 = np.zeros(500, dtype=np.float64)
    out2 = np.zeros(200, dtype=np.float64)
    out3 = np.zeros(6, dtype=np.float64)
    t0 = time.perf_counter_ns()
    for i in range(500):
        kind = i % 3
        if kind == 0:
            alpha = 0.2 + 0.72 * ((i // 3) / 167.0)
            beta = 0.25 + 0.01 * (i % 29)
            out1[i] = quad_qags(lambda x, a=alpha, b=beta: np.power(x, -a) * np.exp(-b * x), 0.0, 1.0, 1.0e-11, 1.0e-11, 200)
        elif kind == 1:
            om = 6.0 + (i % 25); cc = 20.0 + 2.0 * (i % 31); pk = 0.2 + 0.6 * ((i % 17) / 17.0)
            out1[i] = quad_qags(lambda x, o=om, c=cc, p=pk: np.cos(o * x) / (1.0 + c * (x - p) ** 2), 0.0, 1.0, 1.0e-11, 1.0e-11, 200)
        else:
            aa = 0.5 + 0.02 * (i % 41); bb = 0.5 + 0.1 * (i % 19)
            def qagi_f(t, a=aa, b=bb):
                u = (1.0 - t) / t
                fx = 2.0 * np.exp(-a * u * u) * np.cos(b * u)
                return np.where(fx == 0.0, 0.0, (fx / t) / t)
            out1[i] = quad_qags(qagi_f, 0.0, 1.0, 1.0e-11, 1.0e-11, 200)
    t1 = time.perf_counter_ns()
    for i in range(200):
        omega = 100.0 + 49900.0 * (i / 199.0)
        aa = 0.3 + 0.02 * (i % 37); bb = 10.0 + 1.5 * (i % 23)
        out2[i] = quad_qawo(0.0, 1.5, aa, bb, omega, (i & 1) == 0, 1.0e-11, 1.0e-11, 200)
    t2 = time.perf_counter_ns()
    out3[0] = quad_hcubature(lambda x: 1.0 / ((0.25 + (x[:, 0] - 0.35) ** 2) * (0.25 + (x[:, 1] - 0.52) ** 2) * (0.25 + (x[:, 2] - 0.68) ** 2)), 3, 1.0e-8, 1.0e-8, 4000)
    out3[1] = quad_hcubature(lambda x: 1.0 / ((1.0 + 0.6 * x[:, 0] + 0.5 * x[:, 1] + 0.4 * x[:, 2]) ** 4), 3, 1.0e-8, 1.0e-8, 4000)
    out3[2] = quad_hcubature(lambda x: np.exp(-(1.5 * x[:, 0] ** 2 + 2.5 * x[:, 1] ** 2 + 3.5 * x[:, 2] ** 2)), 3, 1.0e-8, 1.0e-8, 4000)
    out3[3] = quad_hcubature(lambda x: 1.0 / ((0.36 + (x[:, 0] - 0.3) ** 2) * (0.36 + (x[:, 1] - 0.45) ** 2) * (0.36 + (x[:, 2] - 0.55) ** 2) * (0.36 + (x[:, 3] - 0.7) ** 2)), 4, 1.0e-8, 1.0e-8, 6000)
    out3[4] = quad_hcubature(lambda x: 1.0 / ((1.0 + 0.35 * x[:, 0] + 0.3 * x[:, 1] + 0.25 * x[:, 2] + 0.2 * x[:, 3]) ** 5), 4, 1.0e-8, 1.0e-8, 6000)
    out3[5] = quad_hcubature(lambda x: np.exp(-(0.5 * x[:, 0] ** 2 + x[:, 1] ** 2 + 1.5 * x[:, 2] ** 2 + 2.0 * x[:, 3] ** 2)), 4, 1.0e-8, 1.0e-8, 6000)
    t3 = time.perf_counter_ns()
    print(f"{t1 - t0} {t2 - t1} {t3 - t2} {fnv_vec(out1)} {fnv_vec(out2)} {fnv_vec(out3)}")


if __name__ == "__main__":
    main()
