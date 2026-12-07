"""Reference implementations of the algorithms used in the Epi/Pop benchmark."""
from math import exp, expm1, log, log1p, sqrt
from time import perf_counter_ns
import numpy as np


def arr(n):
    return np.zeros(n, dtype=np.float64).tolist()


def real(n):
    return float(n)


def sumv(v_v, n_i):
    total = 0.0
    for i_i in range(n_i):
        total += v_v[i_i]
    return total


def force(matrix_v, state_v, row_i, n_i):
    s = 0.0
    c = 0.0
    for j_i in range(n_i):
        u = matrix_v[row_i * n_i + j_i] * state_v[j_i] - c
        z = s + u
        c = (z - s) - u
        s = z
    return s


def seirs_rhs(y_v, b, k_o, i_i) -> None:
    inf = b * (y_v[0] * y_v[2])
    reach = 0.35 * y_v[1]
    back = 0.05 * y_v[3]
    recover = 0.17 * y_v[2]
    k_o[i_i] = back - inf
    k_o[i_i + 1] = inf - reach
    k_o[i_i + 2] = reach - recover
    k_o[i_i + 3] = recover - back


def seirs(beta, seed):
    tableau_v = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                 1.0/5.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                 3.0/40.0, 9.0/40.0, 0.0, 0.0, 0.0, 0.0,
                 44.0/45.0, -56.0/15.0, 32.0/9.0, 0.0, 0.0, 0.0,
                 19372.0/6561.0, -25360.0/2187.0, 64448.0/6561.0, -212.0/729.0, 0.0, 0.0,
                 9017.0/3168.0, -355.0/33.0, 46732.0/5247.0, 49.0/176.0, -5103.0/18656.0, 0.0,
                 35.0/384.0, 0.0, 500.0/1113.0, 125.0/192.0, -2187.0/6784.0, 11.0/84.0]
    err_v = [-71.0/57600.0, 0.0, 71.0/16695.0, -71.0/1920.0, 17253.0/339200.0, -22.0/525.0, 1.0/40.0]
    y_v = [1.0 - seed, 0.0, seed, 0.0]
    k_v = arr(28)
    tmp_v = arr(4)
    scale_v = arr(4)
    seirs_rhs(y_v, beta, k_v, 0)
    d0 = 0.0
    d1 = 0.0
    for j_i in range(4):
        scale_v[j_i] = 2e-16 + 4e-14 * y_v[j_i]
        q = y_v[j_i] / scale_v[j_i]
        r = k_v[j_i] / scale_v[j_i]
        d0 += q * q
        d1 += r * r
    d0 = sqrt(d0 * 0.25)
    d1 = sqrt(d1 * 0.25)
    h = min(24.0, 0.01 * d0 / d1)
    for j_i in range(4):
        tmp_v[j_i] = y_v[j_i] + h * k_v[j_i]
    seirs_rhs(tmp_v, beta, k_v, 4)
    d2 = 0.0
    for j_i in range(4):
        q = (k_v[4 + j_i] - k_v[j_i]) / scale_v[j_i]
        d2 += q * q
    d2 = sqrt(d2 * 0.25) / h
    h = min(min(100.0 * h, power(0.01 / max(d1, d2), 0.2)), 24.0)
    t = 0.0
    rejected_i = 0
    while t < 24.0:
        tn = min(t + h, 24.0)
        h = tn - t
        for i_i in range(1, 7):
            for j_i in range(4):
                s = 0.0
                for k_i in range(i_i):
                    s += tableau_v[i_i * 6 + k_i] * k_v[k_i * 4 + j_i]
                tmp_v[j_i] = y_v[j_i] + h * s
            seirs_rhs(tmp_v, beta, k_v, i_i * 4)
        error = 0.0
        for j_i in range(4):
            term = 0.0
            for k_i in range(7):
                term += err_v[k_i] * k_v[k_i * 4 + j_i]
            q = (h * term) / (2e-16 + 4e-14 * max(abs(y_v[j_i]), abs(tmp_v[j_i])))
            error += q * q
        error = sqrt(error * 0.25)
        fac = 10.0
        if error > 0.0:
            fac = 0.9 * power(error, -0.2)
        if error < 1.0:
            t = tn
            fac = min(10.0, fac)
            if rejected_i != 0:
                fac = min(1.0, fac)
            rejected_i = 0
            for j_i in range(4):
                y_v[j_i] = tmp_v[j_i]
                k_v[j_i] = k_v[24 + j_i]
        else:
            rejected_i = 1
            fac = max(0.2, fac)
        h *= fac
    return (y_v[0] + y_v[1] * 0.5 + y_v[2] * 0.25 + y_v[3] * 0.125) / sumv(y_v, 4)


def ngm(id_i):
    a_v = arr(256)
    v_v = arr(16)
    w_v = arr(16)
    attack_v = arr(16)
    amax = 0.0
    for i_i in range(16):
        for j_i in range(16):
            entry = real(14 + (19 * i_i + 13 * j_i + id_i) % 17) / 128.0
            a_v[16 * i_i + j_i] = entry
            amax = max(amax, entry)
        v_v[i_i] = 0.0625
    scale_v = arr(256)
    for j_i in range(256):
        scale_v[j_i] = a_v[j_i] / amax
    rho = 0.0
    for it_i in range(512):
        for i_i in range(16):
            w_v[i_i] = force(scale_v, v_v, i_i, 16)
        rho = sumv(w_v, 16)
        res = 0.0
        for i_i in range(16):
            res = max(res, abs(w_v[i_i] - rho * v_v[i_i]))
        if res <= 5e-16 * rho:
            break
        den = sumv(v_v, 16) + rho
        for i_i in range(16):
            v_v[i_i] = (v_v[i_i] + w_v[i_i]) / den
    for i_i in range(16):
        v_v[i_i] = 0.0
    for it2_i in range(512):
        for i_i in range(16):
            seed = real(8 + i_i % 3) / 1024.0
            attack_v[i_i] = seed + (1.0 - seed) * -expm1(-v_v[i_i])
        changed_i = 0
        for i_i in range(16):
            w_v[i_i] = force(a_v, attack_v, i_i, 16)
            old = -expm1(-v_v[i_i])
            new = -expm1(-w_v[i_i])
            if abs(old - new) > 4e-16 * new:
                changed_i = 1
            v_v[i_i] = w_v[i_i]
        if changed_i == 0:
            break
    size = 0.0
    for i_i in range(16):
        size += (1.0 - real(8 + i_i % 3) / 1024.0) * exp(-v_v[i_i])
    return rho * amax + size + seirs(0.45 + real(id_i % 31) / 128.0, real(8 + id_i % 7) / 1024.0)


def birthsum(w_v, x):
    s = 0.0
    c = 0.0
    for j_i in range(32):
        v = exp(w_v[j_i] - real(j_i + 1) * x) - c
        z = s + v
        c = (z - s) - v
        s = z
    return s


def leslie(id_i):
    f_v = arr(32)
    surv_v = arr(31)
    birth_v = arr(32)
    left_v = arr(32)
    wl_v = arr(32)
    stable_v = arr(32)
    right_v = arr(32)
    sens_v = arr(1024)
    elast_v = arr(1024)
    rows_v = arr(3232)
    loglife = 0.0
    life = 1.0
    net = 0.0
    correction = 0.0
    lo = -1e300
    for j_i in range(32):
        f_v[j_i] = real(1 + (j_i * 7 + id_i % 31) % 13) / 64.0
        right_v[j_i] = loglife
        birth_v[j_i] = log(f_v[j_i]) + loglife
        lo = max(lo, birth_v[j_i] / real(j_i + 1))
        a = life * f_v[j_i] - correction
        sn = net + a
        correction = (sn - net) - a
        net = sn
        if j_i < 31:
            surv_v[j_i] = real(102 + (j_i + id_i) % 15) / 128.0
            loglife += log(surv_v[j_i])
            life *= surv_v[j_i]
        rows_v[j_i] = real(1 + (id_i + j_i) % 31) / 16.0
    hi = lo + log(32.0)
    x = 0.0
    for k_i in range(110):
        x = lo + 0.5 * (hi - lo)
        y = birthsum(birth_v, x)
        if x == lo or x == hi or y == 1.0:
            break
        if y > 1.0:
            lo = x
        else:
            hi = x
    lam = exp(x)
    ws = -1e300
    ls = -1e300
    last = -1e300
    mass = 0.0
    den = 0.0
    for j_i in range(32):
        i_i = 31 - j_i
        y = log(f_v[i_i])
        if i_i < 31:
            z = log(surv_v[i_i]) + last
            mx = max(y, z)
            y = mx + log(1.0 + exp(min(y, z) - mx))
        last = y - x
        left_v[i_i] = last
        ls = max(ls, last)
        right_v[j_i] -= real(j_i) * x
        ws = max(ws, right_v[j_i])
        w = exp(birth_v[j_i] - real(j_i + 1) * x)
        mass += w
        den += real(j_i + 1) * w
    scaled_v = arr(32)
    age = 0.0
    for j_i in range(32):
        scaled_v[j_i] = exp(right_v[j_i] - ws)
        age += scaled_v[j_i]
        wl_v[j_i] = exp(left_v[j_i] - ls)
    h = 0.0
    a = ws + log(age)
    pairing = 0.0
    correction = 0.0
    for j_i in range(32):
        term = wl_v[j_i] * scaled_v[j_i] - correction
        nxt = pairing + term
        correction = (nxt - pairing) - term
        pairing = nxt
    for j_i in range(32):
        stable_v[j_i] = exp(right_v[j_i] - a)
        i_i = 31 - j_i
        f = exp(birth_v[i_i] - real(i_i + 1) * x) / den
        elast_v[i_i] = f
        if i_i < 31:
            elast_v[(i_i + 1) * 32 + i_i] = h
        h += f
        factor = wl_v[j_i] / pairing
        for z_i in range(32):
            sens_v[j_i * 32 + z_i] = factor * scaled_v[z_i]
    for i_i in range(100):
        s = 0.0
        c = 0.0
        for j_i in range(32):
            v = f_v[j_i] * rows_v[i_i * 32 + j_i] - c
            z = s + v
            c = (z - s) - v
            s = z
            if j_i < 31:
                rows_v[(i_i + 1) * 32 + j_i + 1] = rows_v[i_i * 32 + j_i] * surv_v[j_i]
        rows_v[(i_i + 1) * 32] = s
    return lam + net + den / mass + sumv(stable_v, 32) + sumv(wl_v, 32) / 32.0 + sumv(sens_v, 1024) / 1024.0 + sumv(elast_v, 1024) + sumv(rows_v, 3232) / 3232.0


def gamma_tail(a, x, high_i):
    shift = x - a
    delta = shift / a
    dev = a * log1p(delta) - shift
    # The same Stirling coefficients are used by the library for these a >= 8 shapes.
    u = 1.0 / a
    v = u * u
    rem = u * (1.0/12.0 + v * (-1.0/360.0 + v * (1.0/1260.0 + v * (-1.0/1680.0 + v * (1.0/1188.0 + v * (-691.0/360360.0 + v * (1.0/156.0 - v * 3617.0/122400.0)))))))
    if x < a + 1.0:
        s = 1.0
        term = 1.0
        for k_i in range(1, 20000):
            term *= x / (a + real(k_i))
            s += term
            if term <= s * 2.2e-16:
                break
        p = min(1.0, exp(dev - 0.5 * log(a) - (0.91893853320467274178 + rem) + log(s)))
        if high_i != 0:
            return 1.0 - p
        return p
    b = shift + 1.0
    c = 1e300
    d = 1.0 / b
    h = d
    for k_i in range(1, 20000):
        k = real(k_i)
        an = k * (a - k)
        b += 2.0
        d = 1.0 / (b + an * d)
        c = b + an / c
        f = c * d
        h *= f
        if abs(f - 1.0) < 8e-16:
            break
    q = min(1.0, exp(dev + 0.5 * log(a) - (0.91893853320467274178 + rem) + log(h)))
    if high_i != 0:
        return q
    return 1.0 - q


def qgamma(a, p, high_i):
    lo = 0.0
    hi = a
    while (gamma_tail(a, hi, high_i) < p) == (high_i == 0):
        lo = hi
        hi *= 2.0
    x = 0.0
    for j_i in range(1100):
        x = lo + 0.5 * (hi - lo)
        fx = gamma_tail(a, x, high_i)
        if x == lo or x == hi or fx == p:
            break
        if (fx < p) == (high_i == 0):
            lo = x
        else:
            hi = x
    return x


def renew(id_i):
    inc_v = arr(365)
    lam_v = arr(365)
    weights_v = [0.125, 0.25, 0.5, 0.125]
    for j_i in range(365):
        inc_v[j_i] = real(1 + (13 * j_i + id_i * 7) % 37) / 16.0
        s = 0.0
        c = 0.0
        for k_i in range(min(j_i, 4)):
            y = inc_v[j_i - (k_i + 1)] * weights_v[k_i] - c
            z = s + y
            c = (z - s) - y
            s = z
        lam_v[j_i] = s
    total = 0.0
    for j_i in range(1, 16):
        a = 2.0
        b = 1.0
        ac = 0.0
        bc = 0.0
        for k_i in range(j_i, j_i + 350):
            u = inc_v[k_i] - ac
            v = lam_v[k_i] - bc
            sa = a + u
            sb = b + v
            ac = (sa - a) - u
            bc = (sb - b) - v
            a = sa
            b = sb
        total += a + b + a / b + sqrt(a) / b + qgamma(a, 0.025, 0) / b + qgamma(a, 0.5, 0) / b + qgamma(a, 1.0-0.975, 1) / b
    return total / 10000.0


def extinct(id_i):
    mean = 1.5 + real(id_i % 71) / 16.0
    k = 0.25 + real(id_i % 33) / 8.0
    if k == 1.0:
        return 1.0 / mean
    lo = 0.0
    hi = 1.0
    u = 0.5
    dep = 0.0
    for j_i in range(1150):
        u = lo + 0.5 * (hi - lo)
        dep = k * log1p(mean * u / k)
        if u == lo or u == hi:
            break
        if dep > -log1p(-u):
            lo = u
        else:
            hi = u
    return exp(-dep)


def power(x, y):
    return x ** y


def main():
    # Warm each kernel in the process that will measure it, especially for the Node JIT.
    warm = 0.0
    for i in range(500):
        warm += ngm(i) + leslie(i) + renew(i) + extinct(i)
    assert warm > 0.0
    a = b = c = 0.0
    t = perf_counter_ns()
    for i in range(500):
        a += ngm(i)
    ta = perf_counter_ns() - t
    t = perf_counter_ns()
    for i in range(5000):
        b += leslie(i)
    tb = perf_counter_ns() - t
    t = perf_counter_ns()
    for i in range(1000):
        c += renew(i)
    for i in range(20000):
        c += extinct(i)
    tc = perf_counter_ns() - t
    print(ta, tb, tc, *(int(x * 1e6 + 0.5) for x in (a, b, c)))


if __name__ == "__main__":
    main()
