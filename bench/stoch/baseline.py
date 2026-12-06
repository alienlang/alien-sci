"""Apples-to-apples Python/NumPy baseline for bench/stoch.

Vectorized NumPy uint64 Xoshiro256** + 256-layer Ziggurat for sde4d and oufpt;
exact indexed min-heap Gibson-Bruck Next-Reaction SSA for ssa200.
"""
import math
import sys
import time
import numpy as np

MASK64 = np.uint64(0xFFFFFFFFFFFFFFFF)
GAMMA = np.uint64(0x9E3779B97F4A7C15)
M1 = np.uint64(0xBF58476D1CE4E5B9)
M2 = np.uint64(0x94D049BB133111EB)
SCALE53 = 1.1102230246251565e-16
POW53 = 9007199254740992.0


def quant(x: float, scale: float) -> int:
    y = x * scale
    return int(y - 0.5) if y < 0.0 else int(y + 0.5)


def sm64_mix_vec(z):
    z = (z ^ (z >> np.uint64(30))) * M1
    z = (z ^ (z >> np.uint64(27))) * M2
    return z ^ (z >> np.uint64(31))


def seed_vec(seed: int, n: int):
    with np.errstate(over="ignore"):
        s_u = np.uint64(seed & 0xFFFFFFFFFFFFFFFF)
        m0 = sm64_mix_vec(s_u + GAMMA)
        streams = np.arange(n, dtype=np.uint64)
        st = sm64_mix_vec(m0 ^ (streams + GAMMA))
        st = st + GAMMA
        s0 = sm64_mix_vec(st)
        st = st + GAMMA
        s1 = sm64_mix_vec(st)
        st = st + GAMMA
        s2 = sm64_mix_vec(st)
        st = st + GAMMA
        s3 = sm64_mix_vec(st)
        zero = (s0 | s1 | s2 | s3) == np.uint64(0)
        if np.any(zero):
            s0[zero] = np.uint64(1)
        return s0, s1, s2, s3


def rng_step_vec(s0, s1, s2, s3):
    with np.errstate(over="ignore"):
        p5 = s1 * np.uint64(5)
        rot7 = (p5 << np.uint64(7)) | (p5 >> np.uint64(57))
        res = rot7 * np.uint64(9)
        t = s1 << np.uint64(17)
        s2 ^= s0
        s3 ^= s1
        s1 ^= s2
        s0 ^= s3
        s2 ^= t
        s3[:] = (s3 << np.uint64(45)) | (s3 >> np.uint64(19))
        return res


def sm64_mix_scalar(z: int) -> int:
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


def seed_scalar(seed: int, stream: int):
    g = 0x9E3779B97F4A7C15
    m0 = sm64_mix_scalar((seed + g) & 0xFFFFFFFFFFFFFFFF)
    st = sm64_mix_scalar(m0 ^ ((stream + g) & 0xFFFFFFFFFFFFFFFF))
    s = [0, 0, 0, 0]
    for i in range(4):
        st = (st + g) & 0xFFFFFFFFFFFFFFFF
        s[i] = sm64_mix_scalar(st)
    if (s[0] | s[1] | s[2] | s[3]) == 0:
        s[0] = 1
    return s


def rng_step_scalar(s):
    m5 = (s[1] * 5) & 0xFFFFFFFFFFFFFFFF
    rot7 = ((m5 << 7) | (m5 >> 57)) & 0xFFFFFFFFFFFFFFFF
    res = (rot7 * 9) & 0xFFFFFFFFFFFFFFFF
    t = (s[1] << 17) & 0xFFFFFFFFFFFFFFFF
    s[2] ^= s[0]
    s[3] ^= s[1]
    s[1] ^= s[2]
    s[0] ^= s[3]
    s[2] ^= t
    s[3] = ((s[3] << 45) | (s[3] >> 19)) & 0xFFFFFFFFFFFFFFFF
    return res


def make_zig_tables():
    r_cut = 3.6541528853610092
    v_area = 0.0049286732339746484
    xs = np.zeros(257, dtype=np.float64)
    fi = np.zeros(257, dtype=np.float64)
    fr = math.exp(-0.5 * r_cut * r_cut)
    xs[0] = v_area / fr
    xs[1] = r_cut
    fi[0] = 0.0
    fi[1] = fr
    for i in range(2, 256):
        fn = fi[i - 1] + v_area / xs[i - 1]
        xs[i] = 0.0 if fn >= 1.0 else math.sqrt(-2.0 * math.log(fn))
        fi[i] = math.exp(-0.5 * xs[i] * xs[i])
    xs[256] = 0.0
    fi[256] = 1.0
    ki = np.zeros(256, dtype=np.uint64)
    wi = np.zeros(256, dtype=np.float64)
    for i in range(256):
        xnext = r_cut if i == 0 else xs[i + 1]
        ratio = (xnext / xs[i]) * POW53
        ki[i] = np.uint64(int(ratio)) if 0.0 < ratio < POW53 else np.uint64(0)
        wi[i] = xs[i] * SCALE53
    return ki, wi, fi


def zig_slow_one(s, ki_py, wi_py, fi_py, i: int, neg: int, u53: int) -> float:
    tries = 0
    while True:
        if i == 0:
            t = 0
            while True:
                u1 = ((rng_step_scalar(s) >> 11) + 1) * SCALE53
                u2 = ((rng_step_scalar(s) >> 11) + 1) * SCALE53
                tx = -math.log(u1) / 3.6541528853610092
                ty = -math.log(u2)
                if 2.0 * ty >= tx * tx or t >= 64:
                    mag = 3.6541528853610092 + tx
                    return -mag if neg else mag
                t += 1
        x = u53 * wi_py[i]
        u = (rng_step_scalar(s) >> 11) * SCALE53
        y0 = fi_py[i]
        y1 = fi_py[i + 1]
        if y0 + u * (y1 - y0) < math.exp(-0.5 * x * x) or tries >= 64:
            return -x if neg else x
        w = rng_step_scalar(s)
        u53 = w >> 11
        i = w & 255
        neg = (w >> 8) & 1
        if u53 < ki_py[i]:
            mag = u53 * wi_py[i]
            return -mag if neg else mag
        tries += 1


def zig_normal_vec(s0, s1, s2, s3, ki, wi, fi, ki_py, wi_py, fi_py):
    w = rng_step_vec(s0, s1, s2, s3)
    u53 = w >> np.uint64(11)
    idx = (w & np.uint64(255)).astype(np.intp)
    neg = (w >> np.uint64(8)) & np.uint64(1)
    mag = u53.astype(np.float64) * wi[idx]
    z = np.where(neg == np.uint64(0), mag, -mag)
    bad = np.flatnonzero(u53 >= ki[idx])
    for j in bad:
        st = [int(s0[j]), int(s1[j]), int(s2[j]), int(s3[j])]
        z[j] = zig_slow_one(st, ki_py, wi_py, fi_py, int(idx[j]), int(neg[j]), int(u53[j]))
        s0[j], s1[j], s2[j], s3[j] = st[0], st[1], st[2], st[3]
    return z


def run_sde4d() -> str:
    n = 32768
    dt = 0.005
    sdt = math.sqrt(dt)
    corr = np.array(
        [
            [1.0, 0.65, -0.25, 0.15],
            [0.65, 1.0, -0.15, 0.35],
            [-0.25, -0.15, 1.0, -0.55],
            [0.15, 0.35, -0.55, 1.0],
        ],
        dtype=np.float64,
    )
    l = np.linalg.cholesky(corr) * sdt
    ki, wi, fi = make_zig_tables()
    ki_py, wi_py, fi_py = ki.tolist(), wi.tolist(), fi.tolist()
    s0, s1, s2, s3 = seed_vec(20261206, n)
    x0 = np.full(n, 1.0, dtype=np.float64)
    x1 = np.full(n, 1.0, dtype=np.float64)
    x2 = np.full(n, 0.5, dtype=np.float64)
    x3 = np.full(n, -0.5, dtype=np.float64)
    l00 = l[0, 0]
    l10, l11 = l[1, 0], l[1, 1]
    l20, l21, l22 = l[2, 0], l[2, 1], l[2, 2]
    l30, l31, l32, l33 = l[3, 0], l[3, 1], l[3, 2], l[3, 3]
    c0_m = 0.5 * (0.22 * 0.22)
    c1_m = 0.5 * (0.28 * 0.28)
    for _ in range(200):
        z0 = zig_normal_vec(s0, s1, s2, s3, ki, wi, fi, ki_py, wi_py, fi_py)
        z1 = zig_normal_vec(s0, s1, s2, s3, ki, wi, fi, ki_py, wi_py, fi_py)
        z2 = zig_normal_vec(s0, s1, s2, s3, ki, wi, fi, ki_py, wi_py, fi_py)
        z3 = zig_normal_vec(s0, s1, s2, s3, ki, wi, fi, ki_py, wi_py, fi_py)
        dw0 = l00 * z0
        dw1 = l10 * z0 + l11 * z1
        dw2 = (l20 * z0 + l21 * z1) + l22 * z2
        dw3 = ((l30 * z0 + l31 * z1) + l32 * z2) + l33 * z3
        x0 = (x0 + (0.05 * x0) * dt) + (0.22 * x0) * dw0 + c0_m * x0 * (dw0 * dw0 - dt)
        x1 = (x1 + (0.03 * x1) * dt) + (0.28 * x1) * dw1 + c1_m * x1 * (dw1 * dw1 - dt)
        x2 = (x2 + (1.8 * (0.2 - x2)) * dt) + 0.45 * dw2
        x3 = (x3 + (1.2 * (-0.1 - x3)) * dt) + 0.40 * dw3
    parts = []
    for col in (x0, x1, x2, x3):
        mean = float(np.mean(col))
        var = float(np.var(col, ddof=1))
        q50 = float(np.quantile(col, 0.5))
        parts.extend([str(quant(mean, 1e6)), str(quant(var, 1e6)), str(quant(q50, 1e6))])
    return ":".join(parts)


def run_ssa200() -> str:
    ns, m, max_ev = 100, 200, 250000
    pop = [10] * ns
    r_kind = [0] * m
    r_s1 = [-1] * m
    stoich_sp = [0] * m
    stoich_dv = [0] * m
    rate = [0.0] * m
    for s in range(ns):
        r0, r1 = 2 * s, 2 * s + 1
        r_kind[r0] = 0 if s == 0 else 1
        r_s1[r0] = -1 if s == 0 else s - 1
        rate[r0] = 12.0 if s == 0 else 1.0
        stoich_sp[r0] = s
        stoich_dv[r0] = 1
        r_kind[r1] = 1
        r_s1[r1] = s
        rate[r1] = 1.0
        stoich_sp[r1] = s
        stoich_dv[r1] = -1
    deps = []
    for j in range(m):
        s = stoich_sp[j]
        lst = []
        deg = 2 * s + 1
        if deg != j:
            lst.append(deg)
        if s + 1 < ns:
            act = 2 * (s + 1)
            if act != j:
                lst.append(act)
        deps.append(tuple(lst))

    rng = seed_scalar(20261206, 0)
    prop = [0.0] * m
    tau = [0.0] * m
    hr = list(range(m))
    rp = list(range(m))
    inf = float("inf")
    log = math.log
    isfinite = math.isfinite

    def sift_down(pos: int):
        while True:
            l = (pos << 1) + 1
            if l >= m:
                return
            r = l + 1
            best = l
            if r < m:
                rr, rl = hr[r], hr[l]
                tr, tl = tau[rr], tau[rl]
                if tr < tl or (tr == tl and rr < rl):
                    best = r
            rb, rpos = hr[best], hr[pos]
            tb, tp = tau[rb], tau[rpos]
            if tb < tp or (tb == tp and rb < rpos):
                hr[pos], hr[best] = rb, rpos
                rp[rb], rp[rpos] = pos, best
                pos = best
            else:
                return

    def sift_up(pos: int):
        while pos > 0:
            par = (pos - 1) >> 1
            rc, rpar = hr[pos], hr[par]
            tc, tp = tau[rc], tau[rpar]
            if tc < tp or (tc == tp and rc < rpar):
                hr[pos], hr[par] = rpar, rc
                rp[rpar], rp[rc] = pos, par
                pos = par
            else:
                return

    for r in range(m):
        a = rate[r] if r_kind[r] == 0 else (rate[r] * pop[r_s1[r]] if pop[r_s1[r]] > 0 else 0.0)
        prop[r] = a
        tau[r] = -log(((rng_step_scalar(rng) >> 11) + 1) * SCALE53) / a if a > 0.0 else inf
    for i in range((m >> 1) - 1, -1, -1):
        sift_down(i)

    t_cur = 0.0
    events = 0
    while events < max_ev:
        mu = hr[0]
        t_next = tau[mu]
        if not isfinite(t_next) or t_next > 1.0e9:
            break
        t_cur = t_next
        events += 1
        pop[stoich_sp[mu]] += stoich_dv[mu]
        anew = rate[mu] if r_kind[mu] == 0 else (rate[mu] * pop[r_s1[mu]] if pop[r_s1[mu]] > 0 else 0.0)
        prop[mu] = anew
        tau[mu] = t_cur + (-log(((rng_step_scalar(rng) >> 11) + 1) * SCALE53) / anew) if anew > 0.0 else inf
        sift_down(0)
        for r in deps[mu]:
            aold = prop[r]
            an = rate[r] if r_kind[r] == 0 else (rate[r] * pop[r_s1[r]] if pop[r_s1[r]] > 0 else 0.0)
            if an == aold:
                continue
            told = tau[r]
            prop[r] = an
            if an <= 0.0:
                tf = inf
            elif aold > 0.0 and isfinite(told):
                rem = told - t_cur
                if rem < 0.0:
                    rem = 0.0
                tf = t_cur + (aold / an) * rem
                if not isfinite(tf):
                    tf = inf
            else:
                tf = t_cur + (-log(((rng_step_scalar(rng) >> 11) + 1) * SCALE53) / an)
            tau[r] = tf
            if tf < told:
                sift_up(rp[r])
            else:
                sift_down(rp[r])
    return f"{events}:{sum(pop)}:{pop[0]}:{pop[25]}:{pop[50]}:{pop[75]}:{pop[99]}:{quant(t_cur, 1e4)}"


def run_oufpt() -> str:
    n = 65536
    dt = 0.005
    t_max = 400.0 * dt
    sig_sdt = math.sqrt(dt)
    ki, wi, fi = make_zig_tables()
    ki_py, wi_py, fi_py = ki.tolist(), wi.tolist(), fi.tolist()
    s0, s1, s2, s3 = seed_vec(20261206, n)
    x = np.zeros(n, dtype=np.float64)
    fpts = np.full(n, -1.0, dtype=np.float64)
    active = np.arange(n, dtype=np.intp)
    for k in range(401):
        hit_mask = x >= 1.0
        if np.any(hit_mask):
            fpts[active[hit_mask]] = k * dt
            keep = ~hit_mask
            active = active[keep]
            x = x[keep]
            s0 = s0[keep]
            s1 = s1[keep]
            s2 = s2[keep]
            s3 = s3[keep]
        if k == 400 or active.size == 0:
            break
        z = zig_normal_vec(s0, s1, s2, s3, ki, wi, fi, ki_py, wi_py, fi_py)
        x = (x + (1.5 * (0.0 - x)) * dt) + sig_sdt * z
    hbuf = fpts[fpts >= 0.0]
    hits = int(hbuf.size)
    hprob = hits / float(n)
    mfpt = float(np.mean(hbuf)) if hits > 0 else 0.0
    vfpt = float(np.var(hbuf, ddof=1)) if hits > 1 else 0.0
    mcens = float(np.mean(np.where(fpts >= 0.0, fpts, t_max)))
    q50 = float(np.quantile(hbuf, 0.5)) if hits > 0 else t_max
    return f"{hits}:{quant(hprob, 1e6)}:{quant(mfpt, 1e6)}:{quant(vfpt, 1e6)}:{quant(mcens, 1e6)}:{quant(q50, 1e6)}"


def dispatch(work: str) -> str:
    if work == "sde4d":
        return run_sde4d()
    if work == "ssa200":
        return run_ssa200()
    if work == "oufpt":
        return run_oufpt()
    raise ValueError(f"unknown workload: {work}")


def main():
    work = sys.argv[1]
    reps = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    chk = dispatch(work)
    best = -1.0
    for _ in range(reps):
        t0 = time.perf_counter_ns()
        cur = dispatch(work)
        dt = (time.perf_counter_ns() - t0) * 1e-6
        if cur != chk:
            raise RuntimeError("checksum drift")
        if best < 0.0 or dt < best:
            best = dt
    print(f"{best:.3f} {chk}")


if __name__ == "__main__":
    main()
