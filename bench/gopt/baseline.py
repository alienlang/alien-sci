"""Scalar-loop NumPy baseline for the matched global optimization workloads.

Sections are mirrored by the C, Rust, Go, and Node arms. Workspace elements
are binary64 or 64-bit integers; the RNG uses SplitMix64's modular word.
"""
from math import cos, exp, log, sin, sqrt
from time import perf_counter_ns

import numpy as np

I = int
F = float
A = B = M = N = U = np.ndarray


def make_f(n: I) -> M:
    return np.zeros(n, dtype=np.float64)


def make_i(n: I) -> N:
    return np.zeros(n, dtype=np.int64)


def seed(n: I) -> U:
    return [n]


def next_word(rng: U) -> I:
    mask = (1 << 64) - 1
    rng[0] = (rng[0] + 0x9E3779B97F4A7C15) & mask
    z = rng[0]
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & mask
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
    return z ^ (z >> 31)


def unit(rng: U) -> F:
    return (next_word(rng) >> 11) / 9007199254740992.0


def below(rng: U, n: I) -> I:
    k = 0
    for _ in range(8):
        v = next_word(rng) >> 4
        k = v % int(n)
        if v - k <= (1 << 60) - int(n):
            break
    return k


def hypot2(a: F, b: F) -> F:
    hi: F = max(abs(a), abs(b))
    lo: F = min(abs(a), abs(b))
    if hi == 0.0:
        return 0.0
    z: F = lo / hi
    return hi * sqrt(1.0 + z * z)


def eigen(mat: A, d: M, qt: M, n: I) -> None:
    """Householder reduction plus implicit QL; rows of qt are eigenvectors."""
    z: M = make_f(n * n)
    e: M = make_f(n)
    hs: M = make_f(n)
    for i in range(n):
        for j in range(n):
            z[i * n + j] = mat[i * n + j]
            qt[i * n + j] = 1.0 if i == j else 0.0
    for i in range(n - 1, 0, -1):
        base: I = i * n
        if i == 1:
            e[1] = z[n]
            continue
        sc: F = 0.0
        for k in range(i):
            sc += abs(z[base + k])
        if sc <= 1e-300:
            continue
        h0: F = 0.0
        for k in range(i):
            u: F = z[base + k] / sc
            z[base + k] = u
            h0 += u * u
        f: F = z[base + i - 1]
        g: F = sqrt(h0) if f < 0.0 else -sqrt(h0)
        e[i] = sc * g
        h: F = h0 - f * g
        z[base + i - 1] = f - g
        for k in range(i):
            e[k] = 0.0
        for j in range(i):
            uj: F = z[base + j]
            s: F = z[j * n + j] * uj
            for k in range(j):
                ajk: F = z[j * n + k]
                s += ajk * z[base + k]
                e[k] += ajk * uj
            e[j] += s
        inv_h: F = 1.0 / h
        fdot: F = 0.0
        for k in range(i):
            e[k] *= inv_h
            fdot += z[base + k] * e[k]
        hh: F = fdot / (2.0 * h)
        for k in range(i):
            e[k] -= hh * z[base + k]
        for j in range(i):
            for k in range(j + 1):
                z[j * n + k] -= z[base + j] * e[k] + e[j] * z[base + k]
        hs[i] = h
    for k in range(n):
        d[k] = z[k * n + k]
        e[k] = e[k + 1] if k < n - 1 else 0.0
    for i in range(2, n):
        if hs[i] == 0.0:
            continue
        for j in range(i):
            dot: F = 0.0
            for k in range(i):
                dot += qt[j * n + k] * z[i * n + k]
            t: F = dot / hs[i]
            for k in range(i):
                qt[j * n + k] -= t * z[i * n + k]
    for l in range(n):
        for it in range(80):
            m: I = l
            while m < n - 1:
                if abs(e[m]) <= 2.220446049250313e-16 * (abs(d[m]) + abs(d[m + 1])):
                    break
                m += 1
            if m == l:
                break
            g0: F = (d[l + 1] - d[l]) / (2.0 * e[l])
            r0: F = hypot2(g0, 1.0)
            g1: F = d[m] - d[l] + e[l] / (g0 + (-r0 if g0 < 0.0 else r0))
            sn: F = 1.0
            cs: F = 1.0
            p: F = 0.0
            broke: I = 0
            for i in range(m - 1, l - 1, -1):
                f1: F = sn * e[i]
                b: F = cs * e[i]
                r1: F = hypot2(f1, g1)
                e[i + 1] = r1
                if r1 == 0.0:
                    d[i + 1] -= p
                    e[m] = 0.0
                    broke = 1
                    break
                sn = f1 / r1
                cs = g1 / r1
                g2: F = d[i + 1] - p
                r2: F = (d[i] - g2) * sn + (2.0 * cs) * b
                p = sn * r2
                d[i + 1] = g2 + p
                g1 = cs * r2 - b
                for k in range(n):
                    u0: F = qt[i * n + k]
                    u1: F = qt[(i + 1) * n + k]
                    qt[i * n + k] = cs * u0 - sn * u1
                    qt[(i + 1) * n + k] = sn * u0 + cs * u1
            if broke == 0:
                d[l] -= p
                e[l] = g1
                e[m] = 0.0
    for i in range(n - 1):
        kmin: I = i
        for j in range(i + 1, n):
            if d[j] < d[kmin]:
                kmin = j
        if kmin != i:
            w: F = d[i]
            d[i] = d[kmin]
            d[kmin] = w
            for k in range(n):
                tmp: F = qt[i * n + k]
                qt[i * n + k] = qt[kmin * n + k]
                qt[kmin * n + k] = tmp


def ellipse(x: A, n: I) -> F:
    total: F = 0.0
    for i in range(n):
        total += x[i]
    center: F = 2.0 * total / float(n)
    out: F = 0.0
    for i in range(n):
        u: F = x[i] - center
        out += exp(13.815510557964274 * (float(i) / float(n - 1))) * (u * u)
    return out


def insert_rank(scores: A, order: N, i: I) -> None:
    j: I = i
    while j > 0 and scores[i] < scores[order[j - 1]]:
        order[j] = order[j - 1]
        j -= 1
    order[j] = i


def cma() -> F:
    n: I = 20
    lam: I = 12
    mu: I = 6
    weights: M = make_f(lam)
    sp: F = 0.0
    sp2: F = 0.0
    sn: F = 0.0
    sn2: F = 0.0
    for i in range(lam):
        w: F = log(0.5 * float(lam + 1)) - log(float(i + 1))
        weights[i] = w
        if i < mu:
            sp += w
            sp2 += w * w
        else:
            sn -= w
            sn2 += w * w
    me: F = (sp * sp) / sp2
    men: F = (sn * sn) / sn2
    cs: F = (me + 2.0) / ((float(n) + me) + 5.0)
    ds: F = (1.0 + cs) + 2.0 * max(0.0, sqrt((me - 1.0) / (float(n) + 1.0)) - 1.0)
    dq: F = me / float(n)
    cc: F = (4.0 + dq) / ((float(n) + 4.0) + 2.0 * dq)
    c1: F = 2.0 / ((float(n) + 1.3) * (float(n) + 1.3) + me)
    cm: F = min(1.0 - c1, 2.0 * ((me - 2.0) + 1.0 / me) / ((float(n) + 2.0) * (float(n) + 2.0) + me))
    alpha: F = min(1.0 + c1 / cm, min(1.0 + 2.0 * men / (me + 2.0), ((1.0 - c1) - cm) / (float(n) * cm)))
    for i in range(lam):
        weights[i] *= 1.0 / sp if i < mu else alpha / sn
    chi: F = 1.2533141373155003
    for k in range(2, n, 2):
        chi *= float(k + 1) / float(k)
    pc: M = make_f(n)
    ps: M = make_f(n)
    mean: M = make_f(n)
    cov: M = make_f(n * n)
    qt: M = make_f(n * n)
    eig: M = make_f(n)
    signed_d: M = make_f(n)
    x: M = make_f(n)
    z: M = make_f(n)
    y: M = make_f(n * lam)
    ymean: M = make_f(n)
    z2: M = make_f(lam)
    scores: M = make_f(lam)
    order: N = make_i(lam)
    aw: M = make_f(lam)
    rng: U = seed(17)
    sigma: F = 1.2
    for i in range(n):
        mean[i] = 2.1
        cov[i * n + i] = 1.0
    best: F = ellipse(mean, n)
    for t in range(1, 601):
        eigen(cov, eig, qt, n)
        for j in range(n):
            eig[j] = sqrt(eig[j])
            pivot: F = 0.0
            for i in range(n):
                val: F = qt[j * n + i]
                if abs(val) > abs(pivot):
                    pivot = val
            signed_d[j] = -eig[j] if pivot < 0.0 else eig[j]
        for k in range(lam):
            z2[k] = 0.0
            for j in range(0, n, 2):
                rad: F = sqrt(-2.0 * log(1.0 - unit(rng)))
                phase: F = 6.283185307179586 * unit(rng)
                a: F = rad * cos(phase)
                b: F = rad * sin(phase)
                z[j] = a
                z[j + 1] = b
                z2[k] = (z2[k] + a * a) + b * b
            for i in range(n):
                v: F = 0.0
                for j in range(n):
                    v += qt[j * n + i] * (z[j] * signed_d[j])
                y[k * n + i] = v
                x[i] = max(-8.0, min(8.0, mean[i] + sigma * v))
            scores[k] = ellipse(x, n)
            best = min(best, scores[k])
            insert_rank(scores, order, k)
        for i in range(n):
            v1: F = 0.0
            for j in range(mu):
                v1 += weights[j] * y[order[j] * n + i]
            ymean[i] = v1
        for i in range(n):
            tmp: F = 0.0
            for j in range(n):
                tmp += qt[i * n + j] * ymean[j]
            z[i] = tmp / eig[i]
        norm: F = 0.0
        for i in range(n):
            wd: F = 0.0
            for j in range(n):
                wd += qt[j * n + i] * z[j]
            ps[i] = (1.0 - cs) * ps[i] + sqrt((cs * (2.0 - cs)) * me) * wd
            norm += ps[i] * ps[i]
        ratio: F = sqrt(norm) / chi
        bound: F = (1.4 + 2.0 / (float(n) + 1.0)) * sqrt(1.0 - exp(float(2 * t) * log(1.0 - cs)))
        corr: F = 1.0 if ratio < bound else 1.0 - cc * (2.0 - cc)
        pcgain: F = sqrt((cc * (2.0 - cc)) * me) if ratio < bound else 0.0
        neg: F = 0.0
        for j in range(lam):
            w0: F = weights[j]
            if j >= mu and w0 < 0.0 and z2[order[j]] > 0.0:
                aw[j] = w0 * (float(n) / z2[order[j]])
                neg += w0
            else:
                aw[j] = w0
        decay: F = (1.0 - c1 * corr) - cm * (1.0 + neg)
        for i in range(n):
            pc[i] = (1.0 - cc) * pc[i] + pcgain * ymean[i]
            mean[i] = max(-8.0, min(8.0, mean[i] + sigma * ymean[i]))
        for i in range(n):
            for j in range(i + 1):
                outer: F = 0.0
                for k in range(lam):
                    off: I = order[k] * n
                    outer += aw[k] * (y[off + i] * y[off + j])
                q: F = (decay * cov[i * n + j] + c1 * (pc[i] * pc[j])) + cm * outer
                cov[i * n + j] = q
                cov[j * n + i] = q
        sigma *= exp((cs / ds) * (ratio - 1.0))
    return best


def objective(u: A, off: I, n: I, rad: F, kind: I) -> F:
    acc: F = 0.0
    co: F = 0.0
    for i in range(n):
        x: F = max(-rad, min(rad, -rad + u[off + i] * (2.0 * rad)))
        if kind == 0:
            s: F = sin(3.141592653589793 * x)
            acc += x * x + 20.0 * (s * s)
        else:
            acc += x * x
            co += cos(6.283185307179586 * x)
    if kind == 0:
        return acc
    return (20.0 - 20.0 * exp(-0.2 * sqrt(acc / float(n)))) + (exp(1.0) - exp(co / float(n)))


def merge_ranks(scores: A, order: N, buf: N, a: I, b: I) -> None:
    if b == a + 1:
        order[a] = a
        return
    mid: I = (a + b) // 2
    merge_ranks(scores, order, buf, a, mid)
    merge_ranks(scores, order, buf, mid, b)
    i: I = a
    j: I = mid
    for k in range(a, b):
        if j >= b or (i < mid and scores[order[i]] <= scores[order[j]]):
            buf[k] = order[i]
            i += 1
        else:
            buf[k] = order[j]
            j += 1
    for k in range(a, b):
        order[k] = buf[k]


def reflect(v: F) -> F:
    if v < -1.0:
        return v + 2.0
    if v < 0.0:
        return -v
    if v > 2.0:
        return v - 2.0
    if v > 1.0:
        return 2.0 - v
    return v


def shade(kind: I) -> F:
    n: I = 15
    pop: I = 60
    rad: F = 5.12 if kind == 0 else 32.768
    ps: M = make_f(pop * n)
    nextp: M = make_f(pop * n)
    archive: M = make_f(pop * n)
    oldar: M = make_f(pop * n)
    scores: M = make_f(pop)
    vals: M = make_f(pop)
    F_mem: M = make_f(6)
    C_mem: M = make_f(6)
    gain: M = make_f(pop)
    goodF: M = make_f(pop)
    goodC: M = make_f(pop)
    order: N = make_i(pop)
    sort_buf: N = make_i(pop)
    rng: U = seed(17 if kind == 0 else 19)
    arsize: I = 0
    slot: I = 0
    best: F = 1.0e300
    for j in range(n):
        for i in range(pop):
            order[i] = i
        for i in range(pop - 1, 0, -1):
            q: I = below(rng, i + 1)
            w: I = order[q]
            order[q] = order[i]
            order[i] = w
        for i in range(pop):
            ps[i * n + j] = (float(order[i]) + unit(rng)) / float(pop)
    for i in range(pop):
        scores[i] = objective(ps, i * n, n, rad, kind)
        best = min(best, scores[i])
    for j in range(6):
        F_mem[j] = 0.5
        C_mem[j] = 0.5
    for gen in range(250):
        oldsize: I = arsize
        for j in range(oldsize * n):
            oldar[j] = archive[j]
        merge_ranks(scores, order, sort_buf, 0, pop)
        gains: I = 0
        scale: F = 1e-300
        for i in range(pop):
            mem: I = below(rng, 6)
            f: F = F_mem[mem]
            for k in range(16):
                ang: F = 3.141592653589793 * (unit(rng) - 0.5)
                tryf: F = F_mem[mem] + 0.1 * (sin(ang) / cos(ang))
                if tryf > 0.0:
                    f = min(1.0, tryf)
                    break
            z: F = sqrt(-2.0 * log(1.0 - unit(rng)))
            phase: F = 6.283185307179586 * unit(rng)
            cr: F = max(0.0, min(1.0, C_mem[mem] + 0.1 * (z * cos(phase))))
            top: I = int(2.0 + 10.0 * unit(rng))
            pb: I = order[below(rng, top)]
            r1: I = below(rng, pop - 1)
            if r1 >= i:
                r1 += 1
            r2: I = below(rng, pop + oldsize - 2)
            if r2 >= min(i, r1):
                r2 += 1
            if r2 >= max(i, r1):
                r2 += 1
            forced: I = below(rng, n)
            off: I = i * n
            for j in range(n):
                flip: F = unit(rng)
                x: F = ps[off + j]
                if j == forced or flip < cr:
                    other: F = ps[r2 * n + j] if r2 < pop else oldar[(r2 - pop) * n + j]
                    x = reflect((x + f * (ps[pb * n + j] - x)) + f * (ps[r1 * n + j] - other))
                nextp[off + j] = x
            trial: F = objective(nextp, off, n, rad, kind)
            old: F = scores[i]
            best = min(best, trial)
            vals[i] = min(old, trial)
            if trial < old:
                at: I = arsize
                if arsize < pop:
                    arsize += 1
                else:
                    at = below(rng, pop)
                for j in range(n):
                    archive[at * n + j] = ps[off + j]
                scale = max(scale, max(abs(old), abs(trial)))
                gain[gains] = old - trial
                goodF[gains] = f
                goodC[gains] = cr
                gains += 1
            if trial > old:
                for j in range(n):
                    nextp[off + j] = ps[off + j]
        if gains > 0:
            sf: F = 0.0
            sf2: F = 0.0
            sc: F = 0.0
            sc2: F = 0.0
            for j in range(gains - 1, -1, -1):
                wgt: F = gain[j] / scale
                wf: F = wgt * goodF[j]
                wc: F = wgt * goodC[j]
                sf += wf
                sf2 += wf * goodF[j]
                sc += wc
                sc2 += wc * goodC[j]
            if sf > 0.0:
                F_mem[slot] = max(1e-12, min(1.0, sf2 / sf))
            C_mem[slot] = max(0.0, min(1.0, sc2 / sc)) if sc > 0.0 else 0.0
            slot = (slot + 1) % 6
        for j in range(pop * n):
            ps[j] = nextp[j]
        for j in range(pop):
            scores[j] = vals[j]
    return best


def hart_row(x: A, off: I, a: A, p: B, row: I) -> F:
    total: F = 0.0
    for i in range(6):
        z: F = x[off + i] - 0.0001 * float(p[row * 6 + i])
        total += a[row * 6 + i] * (z * z)
    return exp(-total)


def hartmann(x: A, off: I, a: A, p: B) -> F:
    u: F = hart_row(x, off, a, p, 0)
    v: F = hart_row(x, off, a, p, 1)
    w: F = hart_row(x, off, a, p, 2)
    z: F = hart_row(x, off, a, p, 3)
    return -((u + 1.2 * v) + (3.0 * w + 3.2 * z))


def meld(x: I, y: I, values: A, left: N, right: N, ranks: N) -> I:
    """Leftist heap meld; rectangle number is also its creation order."""
    if x == 0:
        return y
    if y == 0:
        return x
    a: I = x
    b: I = y
    if values[b] < values[a] or (values[b] == values[a] and b < a):
        a = y
        b = x
    l: I = left[a]
    r: I = meld(right[a], b, values, left, right, ranks)
    if ranks[l] < ranks[r]:
        left[a] = r
        right[a] = l
        ranks[a] = ranks[l] + 1
    else:
        left[a] = l
        right[a] = r
        ranks[a] = ranks[r] + 1
    return a


def enqueue(bins: N, k: I, i: I, values: A, left: N, right: N, ranks: N) -> None:
    left[i] = 0
    right[i] = 0
    ranks[i] = 1
    bins[k] = meld(bins[k], i, values, left, right, ranks)


def third(k: I, start: F) -> F:
    t: F = start
    for i in range(k):
        t /= 3.0
    return t


def direct() -> F:
    n: I = 6
    budget: I = 15000
    centers: M = make_f((budget + 1) * n)
    divisions: N = make_i((budget + 1) * n)
    values: M = make_f(budget + 1)
    left: N = make_i(budget + 1)
    right: N = make_i(budget + 1)
    ranks: N = make_i(budget + 1)
    bins: N = make_i(193)
    sizes: M = make_f(193)
    hull: N = make_i(193)
    selected: N = make_i(193)
    ax: N = make_i(n)
    pairs: N = make_i(n)
    p: B = [1312, 1696, 5569, 124, 8283, 5886, 2329, 4135, 8307, 3736, 1004, 9991, 2348, 1451, 3522, 2883, 3047, 6650, 4047, 8828, 8732, 5743, 1091, 381]
    a: A = [10.0, 3.0, 17.0, 3.5, 1.7, 8.0, 0.05, 10.0, 17.0, 0.1, 8.0, 14.0, 3.0, 3.5, 1.7, 10.0, 17.0, 8.0, 17.0, 8.0, 0.05, 10.0, 0.1, 14.0]
    for j in range(n):
        centers[n + j] = 0.5
    for k in range(193):
        rem: I = k % n
        sizes[k] = third(k // n, 0.5) * sqrt(float(n - rem) + float(rem) / 9.0)
    best: F = hartmann(centers, n, a, p)
    values[1] = best
    enqueue(bins, 0, 1, values, left, right, ranks)
    used: I = 1
    while used + 2 <= budget:
        scale: F = abs(best) if best != 0.0 else 1.0
        for k in range(193):
            if bins[k] != 0:
                scale = max(scale, abs(values[bins[k]]))
        count: I = 0
        for k in range(191, -1, -1):
            if bins[k] == 0:
                continue
            while count >= 2:
                b: I = hull[count - 1]
                c: I = hull[count - 2]
                lhs: F = (values[bins[b]] / scale - values[bins[c]] / scale) * (sizes[k] - sizes[b])
                rhs: F = (values[bins[k]] / scale - values[bins[b]] / scale) * (sizes[b] - sizes[c])
                if lhs <= rhs:
                    break
                count -= 1
            hull[count] = k
            count += 1
        floor0: F = best / scale - 1e-9 * abs(best / scale)
        ns: I = 0
        for i in range(count):
            k0: I = hull[i]
            y: F = values[bins[k0]] / scale
            if i + 1 < count:
                k1: I = hull[i + 1]
                slope: F = (values[bins[k1]] / scale - y) / (sizes[k1] - sizes[k0])
                if slope <= 0.0 or slope < (y - floor0) / sizes[k0]:
                    continue
            selected[ns] = k0
            ns += 1
        if ns == 0:
            break
        for bidx in range(ns):
            k2: I = selected[bidx]
            f0: F = values[bins[k2]]
            level: I = k2 // n
            step: F = third(level + 1, 1.0)
            while bins[k2] != 0 and values[bins[k2]] == f0 and used + 2 <= budget:
                root: I = bins[k2]
                bins[k2] = meld(left[root], right[root], values, left, right, ranks)
                npairs: I = 0
                for i in range(n):
                    if divisions[root * n + i] != level or used + 2 > budget:
                        continue
                    at: I = used + 1
                    used += 2
                    for j in range(n):
                        centers[at * n + j] = centers[root * n + j]
                        centers[(at + 1) * n + j] = centers[root * n + j]
                    centers[at * n + i] -= step
                    centers[(at + 1) * n + i] += step
                    v0: F = hartmann(centers, at * n, a, p)
                    v1: F = hartmann(centers, (at + 1) * n, a, p)
                    values[at] = v0
                    values[at + 1] = v1
                    best = min(best, min(v0, v1))
                    j0: I = npairs
                    while j0 > 0 and min(v0, v1) < min(values[pairs[j0 - 1]], values[pairs[j0 - 1] + 1]):
                        pairs[j0] = pairs[j0 - 1]
                        ax[j0] = ax[j0 - 1]
                        j0 -= 1
                    pairs[j0] = at
                    ax[j0] = i
                    npairs += 1
                depth: I = k2
                for i in range(npairs):
                    id0: I = pairs[i]
                    divisions[root * n + ax[i]] += 1
                    depth += 1
                    for j in range(n):
                        div: I = divisions[root * n + j]
                        divisions[id0 * n + j] = div
                        divisions[(id0 + 1) * n + j] = div
                    enqueue(bins, depth, id0, values, left, right, ranks)
                    enqueue(bins, depth, id0 + 1, values, left, right, ranks)
                enqueue(bins, depth, root, values, left, right, ranks)
    if used != 14999:
        return 1e300
    return best


def main():
    t0 = perf_counter_ns()
    a = cma()
    t1 = perf_counter_ns()
    b = shade(0)
    c = shade(1)
    t2 = perf_counter_ns()
    d = direct()
    t3 = perf_counter_ns()
    print(t1 - t0, t2 - t1, t3 - t2, float(a), float(b), float(c), float(d))


if __name__ == "__main__":
    main()
