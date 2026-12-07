"""Vectorized NumPy baseline matching the exact continuum algorithms and quantized FNV-1a checksums."""
from time import perf_counter_ns
import numpy as np

SEED = 2166136261


def hash_vec(arr, sc, h):
    v = np.ascontiguousarray(arr, dtype=np.float64).ravel() * sc
    q = np.trunc(v + np.where(v < 0.0, -0.5, 0.5)).astype(np.int64).tolist()
    for x in q:
        h = ((h ^ (x & 0xFFFFFFFF)) * 16777619) & 0xFFFFFFFF
    return h


def tri_wave_vec(p):
    return np.where(p < 10, 0.1 * p, np.where(p < 30, 0.1 * (20 - p), 0.1 * (p - 40)))


def expm1_k(x):
    return np.where(
        np.abs(x) < 0.02,
        x * (1.0 + x * (0.5 + x * (0.16666666666666666 +
            x * (0.041666666666666664 + x * (0.008333333333333333 +
            x * (0.001388888888888889 + x * 0.0001984126984126984)))))),
        np.exp(x) - 1.0,
    )


def log1p_k(x):
    u = 1.0 + x
    return np.where(u == 1.0, x, np.where(np.abs(x) < 0.5, np.log(u) - ((u - 1.0) - x) / u, np.log(u)))


def ogden_gab_vec(mus, als, lama, lamb, lba, sa, sb, tvma):
    diff = lamb - lama
    sc = np.maximum(lama, lamb)
    far = np.abs(diff) >= 1e-2 * sc
    safe_den = np.where(far, lama - lamb, 1.0)
    res_far = 2.0 * (sa - sb) / safe_den
    u = np.where(far, 0.0, diff / lama)
    s0 = np.zeros_like(lama)
    u_nz = u != 0.0
    safe_u = np.where(u_nz, u, 1.0)
    lu = np.where(u_nz, log1p_k(u), 0.0)
    for mu, al in zip(mus, als):
        q = 0.5 * al - 1.0
        dd = np.where(u_nz, expm1_k(q * lu) / safe_u, q)
        s0 += mu * np.exp(al * lba) * dd
    res_near = 2.0 * (s0 / (lama * lama) - tvma / (lama * lamb))
    return np.where(far, res_far, res_near)


def bench_ogden():
    N = 5000
    mus = (0.63, 0.012, -0.01)
    als = (1.3, 5.0, -2.0)
    kp = 12.0

    g = np.arange(N, dtype=np.int64)
    F = np.zeros((N, 3, 3), dtype=np.float64)
    deg = (g % 50) == 0
    u = 0.008 * ((g % 97) - 48)
    v = 0.006 * (((g * 13) % 89) - 44)
    w = 0.005 * (((g * 29) % 83) - 41)
    lam = 1.25 + 0.001 * (g % 37)
    F[:, 0, 0] = np.where(deg, lam, 1.0 + u)
    F[:, 0, 1] = np.where(deg, 0.0, 0.4 * v)
    F[:, 0, 2] = np.where(deg, 0.0, -0.3 * w)
    F[:, 1, 0] = np.where(deg, 0.0, -0.25 * v)
    F[:, 1, 1] = np.where(deg, lam, 1.0 + 0.3 * w - 0.5 * u)
    F[:, 1, 2] = np.where(deg, 0.0, 0.35 * u)
    F[:, 2, 0] = np.where(deg, 0.0, 0.2 * w)
    F[:, 2, 1] = np.where(deg, 0.0, -0.3 * v)
    F[:, 2, 2] = np.where(deg, 0.85, 1.0 + 0.4 * v - 0.2 * u)

    j = (F[:, 0, 0] * (F[:, 1, 1] * F[:, 2, 2] - F[:, 1, 2] * F[:, 2, 1])
         + F[:, 0, 2] * (F[:, 1, 0] * F[:, 2, 1] - F[:, 1, 1] * F[:, 2, 0])
         - F[:, 0, 1] * (F[:, 1, 0] * F[:, 2, 2] - F[:, 1, 2] * F[:, 2, 0]))
    C = np.einsum("nij,nik->njk", F, F)
    evals, evecs = np.linalg.eigh(C)
    evals = evals[:, ::-1]
    evecs = evecs[:, :, ::-1]
    l0, l1, l2 = evals[:, 0], evals[:, 1], evals[:, 2]
    ln0, ln1, ln2 = 0.5 * np.log(l0), 0.5 * np.log(l1), 0.5 * np.log(l2)
    lnj = ln0 + ln1 + ln2
    mean = lnj / 3.0
    lb0, lb1 = ln0 - mean, ln1 - mean

    psi_iso = np.zeros(N, dtype=np.float64)
    a0 = np.zeros(N); a1 = np.zeros(N); a2 = np.zeros(N)
    b0 = np.zeros(N); b1 = np.zeros(N); b2 = np.zeros(N)
    for mu, al in zip(mus, als):
        ma = mu * al
        e0 = np.exp(al * lb0)
        e1 = np.exp(al * lb1)
        e2 = 1.0 / (e0 * e1)
        psi_iso += (mu / al) * (e0 + e1 + e2 - 3.0)
        a0 += mu * e0; a1 += mu * e1; a2 += mu * e2
        b0 += ma * e0; b1 += ma * e1; b2 += ma * e2

    abar = (a0 + a1 + a2) / 3.0
    bbar = (b0 + b1 + b2) / 3.0
    j2 = j * j
    tv = 0.5 * kp * (j2 - 1.0)
    tvma = tv - abar
    t0, t1, t2 = (a0 - abar) + tv, (a1 - abar) + tv, (a2 - abar) + tv
    s0, s1, s2 = t0 / l0, t1 / l1, t2 / l2
    kv = bbar / 3.0 + kp * j2
    c00, c11, c22 = b0 / 3.0 + kv, b1 / 3.0 + kv, b2 / 3.0 + kv
    c01, c12, c02 = kv - (b0 + b1) / 3.0, kv - (b1 + b2) / 3.0, kv - (b0 + b2) / 3.0

    Gm = np.empty((N, 3, 3), dtype=np.float64)
    Gm[:, 0, 0] = (c00 - 2.0 * t0) / (l0 * l0)
    Gm[:, 0, 1] = c01 / (l0 * l1); Gm[:, 0, 2] = c02 / (l0 * l2)
    Gm[:, 1, 0] = c01 / (l1 * l0); Gm[:, 1, 1] = (c11 - 2.0 * t1) / (l1 * l1); Gm[:, 1, 2] = c12 / (l1 * l2)
    Gm[:, 2, 0] = c02 / (l2 * l0); Gm[:, 2, 1] = c12 / (l2 * l1); Gm[:, 2, 2] = (c22 - 2.0 * t2) / (l2 * l2)

    M = np.empty((N, 3, 6), dtype=np.float64)
    for c in range(3):
        n0, n1, n2 = evecs[:, 0, c], evecs[:, 1, c], evecs[:, 2, c]
        M[:, c, 0] = n0 * n0; M[:, c, 1] = n1 * n1; M[:, c, 2] = n2 * n2
        M[:, c, 3] = n0 * n1; M[:, c, 4] = n1 * n2; M[:, c, 5] = n0 * n2

    E = np.empty((N, 3, 6), dtype=np.float64)
    for c, (ca, cb) in enumerate(((0, 1), (1, 2), (0, 2))):
        ax, ay, az = evecs[:, 0, ca], evecs[:, 1, ca], evecs[:, 2, ca]
        bx, by, bz = evecs[:, 0, cb], evecs[:, 1, cb], evecs[:, 2, cb]
        E[:, c, 0] = 2.0 * ax * bx; E[:, c, 1] = 2.0 * ay * by; E[:, c, 2] = 2.0 * az * bz
        E[:, c, 3] = ax * by + ay * bx; E[:, c, 4] = ay * bz + az * by; E[:, c, 5] = ax * bz + az * bx

    pk2s = s0[:, None] * M[:, 0, :] + s1[:, None] * M[:, 1, :] + s2[:, None] * M[:, 2, :]
    g01 = ogden_gab_vec(mus, als, l0, l1, lb0, s0, s1, tvma)
    g12 = ogden_gab_vec(mus, als, l1, l2, lb1, s1, s2, tvma)
    g02 = ogden_gab_vec(mus, als, l0, l2, lb0, s0, s2, tvma)

    GM = np.einsum("nab,nbj->naj", Gm, M)
    tans = np.einsum("nai,naj->nij", M, GM)
    tans += 0.5 * (
        g01[:, None, None] * E[:, 0, :, None] * E[:, 0, None, :]
        + g12[:, None, None] * E[:, 1, :, None] * E[:, 1, None, :]
        + g02[:, None, None] * E[:, 2, :, None] * E[:, 2, None, :]
    )
    psis = psi_iso + 0.25 * kp * (j2 - 1.0 - 2.0 * lnj)

    Smat = np.empty((N, 3, 3), dtype=np.float64)
    Smat[:, 0, 0] = pk2s[:, 0]; Smat[:, 1, 1] = pk2s[:, 1]; Smat[:, 2, 2] = pk2s[:, 2]
    Smat[:, 0, 1] = Smat[:, 1, 0] = pk2s[:, 3]
    Smat[:, 1, 2] = Smat[:, 2, 1] = pk2s[:, 4]
    Smat[:, 0, 2] = Smat[:, 2, 0] = pk2s[:, 5]
    Sig = np.einsum("nij,njk,nlk->nil", F, Smat, F) / j[:, None, None]
    caus = np.stack((Sig[:, 0, 0], Sig[:, 1, 1], Sig[:, 2, 2], Sig[:, 0, 1], Sig[:, 1, 2], Sig[:, 0, 2]), axis=1)

    h = SEED
    h = hash_vec(psis, 100000.0, h)
    h = hash_vec(pk2s, 100000.0, h)
    h = hash_vec(caus, 100000.0, h)
    return hash_vec(tans, 100000.0, h)


def bench_j2():
    E, nu, sy0, H, Q, delta, ck, gk = 210000.0, 0.3, 250.0, 1500.0, 180.0, 15.0, 12000.0, 60.0
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    s15, s6, s23 = 1.224744871391589, 2.449489742783178, 0.816496580927726
    NG, NT = 50, 200

    g = np.arange(NG, dtype=np.int64)[:, None]
    t = np.arange(NT, dtype=np.int64)[None, :]
    a = 0.004 + 0.00015 * (g % 25)
    w1 = tri_wave_vec((t + (g * 7) % 40) % 40)
    w2 = tri_wave_vec((t + 10 + (g * 11) % 40) % 40)
    eps = np.empty((NG, NT, 6), dtype=np.float64)
    eps[:, :, 0] = a * w1
    eps[:, :, 1] = a * (-0.35 * w1 + 0.3 * w2)
    eps[:, :, 2] = a * (-0.35 * w1 - 0.3 * w2)
    eps[:, :, 3] = 0.7 * a * w2
    eps[:, :, 4] = 0.25 * a * w1
    eps[:, :, 5] = -0.2 * a * w2

    sigs = np.empty((NG, NT, 6), dtype=np.float64)
    tans = np.zeros((NG, NT, 6, 6), dtype=np.float64)
    eqs = np.empty((NG, NT), dtype=np.float64)
    diss = np.empty((NG, NT), dtype=np.float64)

    ep = np.zeros((NG, 6), dtype=np.float64)
    al = np.zeros((NG, 6), dtype=np.float64)
    eqp = np.zeros(NG, dtype=np.float64)
    wt = np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0], dtype=np.float64)
    I_dev = np.zeros((6, 6), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            I_dev[i, j] = 2.0 / 3.0 if i == j else -1.0 / 3.0
    I_dev[3, 3] = I_dev[4, 4] = I_dev[5, 5] = 0.5
    I_vol = np.zeros((6, 6), dtype=np.float64)
    I_vol[:3, :3] = K
    C_el = I_vol + 2.0 * G * I_dev

    for ti in range(NT):
        et = eps[:, ti, :] - ep
        ev = et[:, 0] + et[:, 1] + et[:, 2]
        em = ev / 3.0
        p = K * ev
        d0 = et[:, 0] - em
        d1 = et[:, 1] - em
        d2 = -(d0 + d1)
        st = np.stack((2.0 * G * d0, 2.0 * G * d1, 2.0 * G * d2, G * et[:, 3], G * et[:, 4], G * et[:, 5]), axis=1)
        ss = np.sum(st * st * wt, axis=1)
        sa = np.sum(st * al * wt, axis=1)
        aa = np.sum(al * al * wt, axis=1)
        et2 = np.maximum(0.0, ss + aa - 2.0 * sa)
        qtr = np.sqrt(1.5 * et2)
        om0 = -expm1_k(-delta * eqp)
        sy_cur = sy0 + H * eqp + Q * om0
        syp0 = H + Q * delta * (1.0 - om0)
        ftr = qtr - sy_cur

        pl_mask = ftr > 0.0
        el_mask = ~pl_mask
        if np.any(el_mask):
            sigs[el_mask, ti, 0] = p[el_mask] + st[el_mask, 0]
            sigs[el_mask, ti, 1] = p[el_mask] + st[el_mask, 1]
            sigs[el_mask, ti, 2] = p[el_mask] + st[el_mask, 2]
            sigs[el_mask, ti, 3:] = st[el_mask, 3:]
            tans[el_mask, ti] = C_el
            eqs[el_mask, ti] = eqp[el_mask]
            diss[el_mask, ti] = 0.0

        if np.any(pl_mask):
            idx = np.nonzero(pl_mask)[0]
            ss_p, sa_p, aa_p = ss[idx], sa[idx], aa[idx]
            eq0_p, qtr_p, ftr_p, syp0_p = eqp[idx], qtr[idx], ftr[idx], syp0[idx]
            tol = 1e-15 * np.maximum(qtr_p, sy0)
            lo = np.zeros_like(eq0_p)
            hi = s15 * (np.sqrt(ss_p) + np.sqrt(aa_p)) / (3.0 * G)
            dg = ftr_p / (3.0 * G + ck + syp0_p)
            dg = np.where((dg > lo) & (dg < hi), dg, 0.5 * hi)
            for _ in range(64):
                th = 1.0 / (1.0 + gk * dg)
                th2 = th * th
                xi = np.sqrt(np.maximum(0.0, ss_p + th2 * aa_p - 2.0 * th * sa_p))
                ep1 = eq0_p + dg
                om = -expm1_k(-delta * ep1)
                sy = sy0 + H * ep1 + Q * om
                syp = H + Q * delta * (1.0 - om)
                res = s15 * xi - (3.0 * G + ck * th) * dg - sy
                done = (np.abs(res) <= tol) | ((hi - lo) <= 1e-15 * (1.0 + dg))
                if np.all(done):
                    break
                lo = np.where((~done) & (res > 0.0), dg, lo)
                hi = np.where((~done) & (res <= 0.0), dg, hi)
                xia = sa_p - th * aa_p
                dxi = np.where(xi > 0.0, s15 * gk * th2 * xia / np.where(xi > 0.0, xi, 1.0), 0.0)
                dres = dxi - (3.0 * G + ck * th2 + syp)
                mid = 0.5 * (lo + hi)
                cand = np.where(dres < -1e-30, dg - res / np.where(dres < -1e-30, dres, -1.0), mid)
                nxt = np.where((cand > lo) & (cand < hi), cand, mid)
                dg = np.where(done, dg, nxt)

            th = 1.0 / (1.0 + gk * dg)
            th2 = th * th
            st_p = st[idx]
            al_p = al[idx]
            x = st_p - th[:, None] * al_p
            x[:, 2] = -(x[:, 0] + x[:, 1])
            xi = np.sqrt(np.sum(x * x * wt, axis=1))
            n = x / xi[:, None]
            na = np.sum(n * al_p * wt, axis=1)
            ap = al_p - na[:, None] * n
            ep1 = eq0_p + dg
            om1 = -expm1_k(-delta * ep1)
            sy1 = sy0 + H * ep1 + Q * om1
            syp1 = H + Q * delta * (1.0 - om1)
            den = 3.0 * G + ck * th2 + syp1 - s15 * gk * th2 * na
            fac = s6 * G * dg / xi
            b1 = 2.0 * G * (1.0 - fac)
            b2 = 2.0 * G * (fac - 3.0 * G / den)
            b3 = -6.0 * G * G * dg * gk * th2 / (xi * den)
            tans[idx, ti] = (
                I_vol[None, :, :]
                + b1[:, None, None] * I_dev[None, :, :]
                + b2[:, None, None] * n[:, :, None] * n[:, None, :]
                + b3[:, None, None] * ap[:, :, None] * n[:, None, :]
            )
            ep_new = ep[idx].copy()
            ep_new[:, 0] += s15 * dg * n[:, 0]
            ep_new[:, 1] += s15 * dg * n[:, 1]
            ep_new[:, 2] = -(ep_new[:, 0] + ep_new[:, 1])
            ep_new[:, 3:] += (s6 * dg)[:, None] * n[:, 3:]
            ep[idx] = ep_new
            al_new = th[:, None] * (al_p + (s23 * ck * dg)[:, None] * n)
            al_new[:, 2] = -(al_new[:, 0] + al_new[:, 1])
            al[idx] = al_new
            eqp[idx] = ep1
            ds = (s6 * G * dg)[:, None] * n
            sd = st_p - ds
            sigs[idx, ti, 0] = p[idx] + sd[:, 0]
            sigs[idx, ti, 1] = p[idx] + sd[:, 1]
            sigs[idx, ti, 2] = p[idx] + sd[:, 2]
            sigs[idx, ti, 3:] = sd[:, 3:]
            aln2 = np.sum(al_new * al_new * wt, axis=1)
            eqs[idx, ti] = ep1
            diss[idx, ti] = dg * (sy1 + 1.5 * gk * aln2 / ck)

    h = SEED
    for gi in range(NG):
        h = hash_vec(sigs[gi], 1000.0, h)
        h = hash_vec(tans[gi], 10.0, h)
        h = hash_vec(eqs[gi], 10000000.0, h)
        h = hash_vec(diss[gi], 1000.0, h)
    return h


def diss_cbb_vec(x, e1):
    small = x < 0.05
    poly = x * (0.3333333333333333 + x * (-0.25 + x * (0.11666666666666667 +
        x * (-0.041666666666666664 + x * (0.012301587301587301 + x * (-0.003125 +
        x * (0.0006999559082892416 + x * -0.00014054232804232805)))))))
    return np.where(small, poly, (x - e1 - 0.5 * e1 * e1) / (x * x))


def bench_visco():
    G0, K0, gi = 1000.0, 2500.0, 0.27
    ws = np.array([0.18, 0.16, 0.14, 0.11, 0.08, 0.06], dtype=np.float64)
    ts = np.array([0.005, 0.02, 0.08, 0.35, 1.5, 6.0], dtype=np.float64)
    NG, NT = 100, 500

    g = np.arange(NG, dtype=np.int64)[:, None]
    t = np.arange(NT, dtype=np.int64)[None, :]
    a = 0.005 + 0.0002 * (g % 20)
    w1 = tri_wave_vec((t + (g * 5) % 40) % 40)
    w2 = tri_wave_vec((t + 13 + (g * 9) % 40) % 40)
    eps = np.empty((NG, NT, 6), dtype=np.float64)
    eps[:, :, 0] = a * w1
    eps[:, :, 1] = -0.4 * a * w1
    eps[:, :, 2] = 0.25 * a * w2
    eps[:, :, 3] = 0.8 * a * w2
    eps[:, :, 4] = -0.35 * a * w1
    eps[:, :, 5] = 0.45 * a * w2
    dts = 0.004 + 0.001 * ((t + g) % 7)

    sigs = np.empty((NG, NT, 6), dtype=np.float64)
    tans = np.zeros((NG, NT, 36), dtype=np.float64)
    diss = np.empty((NG, NT), dtype=np.float64)

    s0_prev = np.zeros((NG, 6), dtype=np.float64)
    hb = np.zeros((NG, 6, 6), dtype=np.float64)
    wt = np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0], dtype=np.float64)

    for ti in range(NT):
        e = eps[:, ti, :]
        dt = dts[:, ti]
        ev = e[:, 0] + e[:, 1] + e[:, 2]
        em = ev / 3.0
        p = K0 * ev
        d0 = e[:, 0] - em
        d1 = e[:, 1] - em
        d2 = -(d0 + d1)
        ns = np.stack((2.0 * G0 * d0, 2.0 * G0 * d1, 2.0 * G0 * d2, G0 * e[:, 3], G0 * e[:, 4], G0 * e[:, 5]), axis=1)
        ds = ns - s0_prev
        s0_prev = ns

        x = dt[:, None] / ts[None, :]
        e1 = -expm1_k(-x)
        al = 1.0 - e1
        bt = e1 / x
        gb = ws[None, :] * bt

        aa = np.sum(hb * hb * wt[None, None, :], axis=2)
        ab = ws[None, :] * np.sum(hb * ds[:, None, :] * wt[None, None, :], axis=2)
        dsd = np.sum(ds * ds * wt[None, :], axis=1)
        bb = (ws[None, :] ** 2) * dsd[:, None]
        caa = 0.5 * e1 * (2.0 - e1)
        cab = (e1 * e1) / (2.0 * x)
        cbb = diss_cbb_vec(x, e1)
        dm = np.maximum(0.0, (caa * aa + 2.0 * cab * ab + cbb * bb) / (2.0 * G0 * ws[None, :]))
        diss[:, ti] = np.sum(dm, axis=1)

        hb = al[:, :, None] * hb + gb[:, :, None] * ds[:, None, :]
        hb[:, :, 2] = -(hb[:, :, 0] + hb[:, :, 1])
        sum_h = np.sum(hb, axis=1)
        sigs[:, ti, 0] = p + gi * ns[:, 0] + sum_h[:, 0]
        sigs[:, ti, 1] = p + gi * ns[:, 1] + sum_h[:, 1]
        sigs[:, ti, 2] = p + gi * ns[:, 2] + sum_h[:, 2]
        sigs[:, ti, 3:] = gi * ns[:, 3:] + sum_h[:, 3:]

        geff = G0 * (gi + np.sum(gb, axis=1))
        diag = K0 + 1.3333333333333333 * geff
        off = K0 - 0.6666666666666666 * geff
        tans[:, ti, 0] = diag; tans[:, ti, 1] = off; tans[:, ti, 2] = off
        tans[:, ti, 6] = off; tans[:, ti, 7] = diag; tans[:, ti, 8] = off
        tans[:, ti, 12] = off; tans[:, ti, 13] = off; tans[:, ti, 14] = diag
        tans[:, ti, 21] = geff; tans[:, ti, 28] = geff; tans[:, ti, 35] = geff

    h = SEED
    for gi_idx in range(NG):
        h = hash_vec(sigs[gi_idx], 10000.0, h)
        h = hash_vec(tans[gi_idx], 100.0, h)
        h = hash_vec(diss[gi_idx], 100000.0, h)
    return h


if __name__ == "__main__":
    _ = bench_ogden() ^ bench_j2() ^ bench_visco()
    t0 = perf_counter_ns(); h1 = bench_ogden(); t1 = perf_counter_ns()
    h2 = bench_j2(); t2 = perf_counter_ns(); h3 = bench_visco(); t3 = perf_counter_ns()
    print(t1 - t0, t2 - t1, t3 - t2, h1, h2, h3)
