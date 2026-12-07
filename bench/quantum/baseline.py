import math
import sys
import time
import numpy as np

PI = 3.141592653589793
INV_SQRT2 = 0.7071067811865476


def q6(x: float) -> int:
    return int(x * 1.0e6 - 0.5) if x < 0.0 else int(x * 1.0e6 + 0.5)


def prng_step(s: int) -> int:
    return (s + 2654435769) & 0xFFFFFFFF


def mix32(a: int) -> int:
    a = ((a ^ (a >> 16)) * 2246822519) & 0xFFFFFFFF
    a = ((a ^ (a >> 13)) * 3266489917) & 0xFFFFFFFF
    return (a ^ (a >> 16)) & 0xFFFFFFFF


def build_sv_circuit():
    n = 18
    gs = []
    for q in range(n):
        gs.append((1, q, 0, 0.13 * (q + 1)))
    for q in range(n - 1):
        gs.append((3, q, q + 1, 0.0))
    gs.append((2, 0, 0, 0.37))
    for j in range(n - 1, -1, -1):
        gs.append((0, j, 0, 0.0))
        ang = 0.5 * PI
        for k in range(j - 1, -1, -1):
            gs.append((4, k, j, ang))
            ang *= 0.5
    for j in range(n // 2):
        gs.append((5, j, n - 1 - j, 0.0))
    for q in range(n):
        gs.append((2, q, 0, 0.07 * (q + 1)))
    for q in range(n):
        gs.append((3, q, (q + 1) % n, 0.0))
    return gs


def sv_exec(re: np.ndarray, im: np.ndarray, gs):
    dim = re.shape[0]
    for kind, q0, q1, a0 in gs:
        if kind == 0:  # H
            s = 1 << q0
            r = re.reshape(-1, 2, s)
            x = im.reshape(-1, 2, s)
            r0, r1 = r[:, 0, :].copy(), r[:, 1, :]
            x0, x1 = x[:, 0, :].copy(), x[:, 1, :]
            r[:, 0, :] = (r0 + r1) * INV_SQRT2
            r[:, 1, :] = (r0 - r1) * INV_SQRT2
            x[:, 0, :] = (x0 + x1) * INV_SQRT2
            x[:, 1, :] = (x0 - x1) * INV_SQRT2
        elif kind == 1:  # Ry
            c, sn = math.cos(0.5 * a0), math.sin(0.5 * a0)
            s = 1 << q0
            r = re.reshape(-1, 2, s)
            x = im.reshape(-1, 2, s)
            r0, r1 = r[:, 0, :].copy(), r[:, 1, :]
            x0, x1 = x[:, 0, :].copy(), x[:, 1, :]
            r[:, 0, :] = c * r0 - sn * r1
            r[:, 1, :] = sn * r0 + c * r1
            x[:, 0, :] = c * x0 - sn * x1
            x[:, 1, :] = sn * x0 + c * x1
        elif kind == 2:  # Rz
            c, sn = math.cos(0.5 * a0), math.sin(0.5 * a0)
            s = 1 << q0
            r = re.reshape(-1, 2, s)
            x = im.reshape(-1, 2, s)
            r0, x0 = r[:, 0, :].copy(), x[:, 0, :].copy()
            r1, x1 = r[:, 1, :].copy(), x[:, 1, :].copy()
            r[:, 0, :] = c * r0 + sn * x0
            x[:, 0, :] = c * x0 - sn * r0
            r[:, 1, :] = c * r1 - sn * x1
            x[:, 1, :] = sn * r1 + c * x1
        elif kind == 3:  # CNOT
            hi, lo = (q0, q1) if q0 > q1 else (q1, q0)
            shi, slo = 1 << hi, 1 << lo
            r = re.reshape(-1, 2, shi // (2 * slo), 2, slo)
            x = im.reshape(-1, 2, shi // (2 * slo), 2, slo)
            if q0 == hi:
                t = r[:, 1, :, 0, :].copy()
                r[:, 1, :, 0, :] = r[:, 1, :, 1, :]
                r[:, 1, :, 1, :] = t
                t = x[:, 1, :, 0, :].copy()
                x[:, 1, :, 0, :] = x[:, 1, :, 1, :]
                x[:, 1, :, 1, :] = t
            else:
                t = r[:, 0, :, 1, :].copy()
                r[:, 0, :, 1, :] = r[:, 1, :, 1, :]
                r[:, 1, :, 1, :] = t
                t = x[:, 0, :, 1, :].copy()
                x[:, 0, :, 1, :] = x[:, 1, :, 1, :]
                x[:, 1, :, 1, :] = t
        elif kind == 4:  # CP
            c, sn = math.cos(a0), math.sin(a0)
            hi, lo = (q0, q1) if q0 > q1 else (q1, q0)
            shi, slo = 1 << hi, 1 << lo
            r = re.reshape(-1, 2, shi // (2 * slo), 2, slo)
            x = im.reshape(-1, 2, shi // (2 * slo), 2, slo)
            r1 = r[:, 1, :, 1, :].copy()
            x1 = x[:, 1, :, 1, :].copy()
            r[:, 1, :, 1, :] = c * r1 - sn * x1
            x[:, 1, :, 1, :] = sn * r1 + c * x1
        elif kind == 5:  # SWAP
            hi, lo = (q0, q1) if q0 > q1 else (q1, q0)
            shi, slo = 1 << hi, 1 << lo
            r = re.reshape(-1, 2, shi // (2 * slo), 2, slo)
            x = im.reshape(-1, 2, shi // (2 * slo), 2, slo)
            t = r[:, 0, :, 1, :].copy()
            r[:, 0, :, 1, :] = r[:, 1, :, 0, :]
            r[:, 1, :, 0, :] = t
            t = x[:, 0, :, 1, :].copy()
            x[:, 0, :, 1, :] = x[:, 1, :, 0, :]
            x[:, 1, :, 0, :] = t


def run_sv_bench(reps: int):
    dim = 1 << 18
    gs = build_sv_circuit()
    re = np.zeros(dim, dtype=np.float64)
    im = np.zeros(dim, dtype=np.float64)
    re[0] = 1.0
    sv_exec(re, im, gs)
    ts = []
    n2 = sr = si = plo = 0.0
    for rep in range(reps):
        re.fill(0.0)
        im.fill(0.0)
        re[0] = 1.0
        t0 = time.perf_counter_ns()
        sv_exec(re, im, gs)
        ts.append(time.perf_counter_ns() - t0)
        if rep == 0:
            p = re * re + im * im
            idx = np.arange(dim, dtype=np.int64)
            n2 = float(np.sum(p))
            sr = float(np.sum(re * ((idx % 7) - 3)))
            si = float(np.sum(im * ((idx % 11) - 5)))
            plo = float(np.sum(p[:4096]))
    ts.sort()
    print(f"RESULT sv_qft18 {ts[reps // 2] / 1e6:.6f} {q6(n2)}:{q6(sr)}:{q6(si)}:{q6(plo)}")


def prefix_xor64_arr(zw: np.ndarray) -> np.ndarray:
    p = zw << np.uint64(1)
    p ^= p << np.uint64(1)
    p ^= p << np.uint64(2)
    p ^= p << np.uint64(4)
    p ^= p << np.uint64(8)
    p ^= p << np.uint64(16)
    p ^= p << np.uint64(32)
    return p


def popcnt64_arr(x: np.ndarray) -> np.ndarray:
    return np.bitwise_count(x)


def run_stab_once(ops, n: int, seed: int):
    hw = n // 64
    rw = hw * 2
    xc = np.zeros((n, rw), dtype=np.uint64)
    zc = np.zeros((n, rw), dtype=np.uint64)
    rv = np.zeros(rw, dtype=np.uint64)
    for q in range(n):
        xc[q, q >> 6] = np.uint64(1) << np.uint64(q & 63)
        zc[q, hw + (q >> 6)] = np.uint64(1) << np.uint64(q & 63)
    outs = []
    rng = seed & 0xFFFFFFFF
    zero64 = np.uint64(0)
    one64 = np.uint64(1)
    all1 = np.uint64(0xFFFFFFFFFFFFFFFF)
    for k, q0, q1 in ops:
        if k == 0:
            xv = xc[q0].copy()
            zv = zc[q0]
            rv ^= xv & zv
            xc[q0] = zv
            zc[q0] = xv
        elif k == 1:
            xv = xc[q0]
            zv = zc[q0]
            rv ^= xv & zv
            zc[q0] = zv ^ xv
        elif k == 2:
            a, b, c, d = xc[q0], zc[q0], xc[q1], zc[q1]
            rv ^= a & d & (~(c ^ b))
            xc[q1] = c ^ a
            zc[q0] = b ^ d
        else:
            xa = xc[q0]
            stab_x = xa[hw:]
            nz = np.flatnonzero(stab_x)
            if nz.size == 0:
                sel = xa[:hw]
                rpar = int(np.sum(popcnt64_arr(sel & rv[hw:]))) & 1
                xw = xc[:, hw:] & sel
                zw = zc[:, hw:] & sel
                ycnt = int(np.sum(popcnt64_arr(xw & zw)))
                cpar = int(np.sum(popcnt64_arr(prefix_xor64_arr(zw) & xw))) & 1
                xp_mat = popcnt64_arr(xw) & 1
                zp_mat = popcnt64_arr(zw) & 1
                zpref = np.bitwise_xor.accumulate(zp_mat, axis=1) ^ zp_mat
                cpar ^= int(np.sum(zpref & xp_mat)) & 1
                outs.append((rpar ^ cpar ^ (ycnt >> 1)) & 1)
            else:
                kw = int(nz[0])
                wval = int(stab_x[kw])
                pb = (wval & -wval).bit_length() - 1
                pbit = one64 << np.uint64(pb)
                mask = xa.copy()
                mask[kw] &= ~pbit
                mask[hw + kw] &= ~pbit
                xp_col = (xc[:, hw + kw] >> np.uint64(pb)) & one64
                zp_col = (zc[:, hw + kw] >> np.uint64(pb)) & one64
                xy_idx = np.flatnonzero(xp_col & zp_col)
                x_idx = np.flatnonzero(xp_col & (one64 ^ zp_col))
                z_idx = np.flatnonzero((one64 ^ xp_col) & zp_col)
                tot = np.zeros(rw * 64, dtype=np.int32)
                if xy_idx.size:
                    xi = xc[xy_idx]
                    zi = zc[xy_idx]
                    pos = (~xi) & zi
                    neg = xi & (~zi)
                    tot += np.unpackbits(pos.view(np.uint8), axis=1, bitorder="little").sum(axis=0, dtype=np.int32)
                    tot -= np.unpackbits(neg.view(np.uint8), axis=1, bitorder="little").sum(axis=0, dtype=np.int32)
                    xc[xy_idx] = xi ^ mask
                    zc[xy_idx] = zi ^ mask
                if x_idx.size:
                    xi = xc[x_idx]
                    zi = zc[x_idx]
                    pos = xi & zi
                    neg = (~xi) & zi
                    tot += np.unpackbits(pos.view(np.uint8), axis=1, bitorder="little").sum(axis=0, dtype=np.int32)
                    tot -= np.unpackbits(neg.view(np.uint8), axis=1, bitorder="little").sum(axis=0, dtype=np.int32)
                    xc[x_idx] = xi ^ mask
                if z_idx.size:
                    xi = xc[z_idx]
                    zi = zc[z_idx]
                    pos = xi & (~zi)
                    neg = xi & zi
                    tot += np.unpackbits(pos.view(np.uint8), axis=1, bitorder="little").sum(axis=0, dtype=np.int32)
                    tot -= np.unpackbits(neg.view(np.uint8), axis=1, bitorder="little").sum(axis=0, dtype=np.int32)
                    zc[z_idx] = zi ^ mask
                acc_hi = np.packbits(((tot >> 1) & 1).astype(np.uint8), bitorder="little").view(np.uint64)
                rp = int((rv[hw + kw] >> np.uint64(pb)) & one64)
                rpm = all1 if rp else zero64
                rv ^= mask & (acc_hi ^ rpm)
                rng = prng_step(rng)
                outcome = mix32(rng) & 1
                rv[kw] = (rv[kw] & ~pbit) | (pbit if rp else zero64)
                rv[hw + kw] = (rv[hw + kw] & ~pbit) | (pbit if outcome else zero64)
                sx = xc[:, hw + kw] & pbit
                sz = zc[:, hw + kw] & pbit
                xc[:, kw] = (xc[:, kw] & ~pbit) | sx
                xc[:, hw + kw] &= ~pbit
                zc[:, kw] = (zc[:, kw] & ~pbit) | sz
                zc[:, hw + kw] &= ~pbit
                zc[q0, hw + kw] |= pbit
                outs.append(outcome)
    return outs


def run_stab_bench(reps: int):
    n, ng = 512, 5000
    ops = []
    rng = 20261206
    for _ in range(ng):
        r1 = prng_step(rng); m1 = mix32(r1)
        r2 = prng_step(r1); m2 = mix32(r2)
        r3 = prng_step(r2); m3 = mix32(r3)
        k = m1 % 3
        q0 = m2 % n
        q10 = m3 % (n - 1)
        q1 = q10 + 1 if q10 >= q0 else q10
        ops.append((k, q0, q1))
        rng = r3
    for q in range(n):
        ops.append((3, q, 0))
    run_stab_once(ops, n, 1234567)
    ts = []
    h = 2166136261
    ones = 0
    for rep in range(reps):
        t0 = time.perf_counter_ns()
        outs = run_stab_once(ops, n, 1234567)
        ts.append(time.perf_counter_ns() - t0)
        if rep == 0:
            for b in outs:
                h = ((h ^ b) * 16777619) & 0xFFFFFFFF
                ones += b
    ts.sort()
    print(f"RESULT stab_512 {ts[reps // 2] / 1e6:.6f} {ones}:{h}")


def dm_apply_1q(re, im, q, u00r, u00i, u01r, u01i, u10r, u10i, u11r, u11i):
    s = 1 << q
    r = re.reshape(-1, 2, s, 64)
    x = im.reshape(-1, 2, s, 64)
    r0, x0 = r[:, 0].copy(), x[:, 0].copy()
    r1, x1 = r[:, 1].copy(), x[:, 1].copy()
    r[:, 0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1)
    x[:, 0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1)
    r[:, 1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1)
    x[:, 1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1)
    u00i, u01i, u10i, u11i = -u00i, -u01i, -u10i, -u11i
    rc = re.reshape(64, -1, 2, s)
    xc = im.reshape(64, -1, 2, s)
    r0, x0 = rc[:, :, 0].copy(), xc[:, :, 0].copy()
    r1, x1 = rc[:, :, 1].copy(), xc[:, :, 1].copy()
    rc[:, :, 0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1)
    xc[:, :, 0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1)
    rc[:, :, 1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1)
    xc[:, :, 1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1)


def dm_apply_cnot(re, im, ctrl, targ):
    cb, tb = 1 << ctrl, 1 << targ
    idx = np.arange(64)
    perm = np.where((idx & cb) != 0, idx ^ tb, idx)
    re[:] = re[perm][:, perm]
    im[:] = im[perm][:, perm]


def dm_apply_depol(re, im, q, p):
    s = 1 << q
    a, b, f = 1.0 - 0.5 * p, 0.5 * p, 1.0 - p
    for arr in (re, im):
        v = arr.reshape(-1, 2, s, 64 // (2 * s), 2, s)
        b00, b11 = v[:, 0, :, :, 0, :].copy(), v[:, 1, :, :, 1, :].copy()
        v[:, 0, :, :, 0, :] = a * b00 + b * b11
        v[:, 1, :, :, 1, :] = b * b00 + a * b11
        v[:, 0, :, :, 1, :] *= f
        v[:, 1, :, :, 0, :] *= f


def dm_apply_amp_damp(re, im, q, g):
    s = 1 << q
    om, sg = 1.0 - g, math.sqrt(1.0 - g)
    for arr in (re, im):
        v = arr.reshape(-1, 2, s, 64 // (2 * s), 2, s)
        v[:, 0, :, :, 0, :] += g * v[:, 1, :, :, 1, :]
        v[:, 1, :, :, 1, :] *= om
        v[:, 0, :, :, 1, :] *= sg
        v[:, 1, :, :, 0, :] *= sg


def run_dm_once(re, im):
    re.fill(0.0); im.fill(0.0); re[0, 0] = 1.0
    for l in range(30):
        for q in range(6):
            th = 0.11 * (l + 1) + 0.17 * q
            c, sn = math.cos(0.5 * th), math.sin(0.5 * th)
            dm_apply_1q(re, im, q, c, 0.0, -sn, 0.0, sn, 0.0, c, 0.0)
        for q in range(6):
            th = 0.09 * (l + 1) - 0.13 * q
            c, sn = math.cos(0.5 * th), math.sin(0.5 * th)
            dm_apply_1q(re, im, q, c, -sn, 0.0, 0.0, 0.0, 0.0, c, sn)
        for q in range(6):
            dm_apply_cnot(re, im, q, (q + 1) % 6)
        for q in range(6):
            dm_apply_depol(re, im, q, 0.015)
        for q in range(6):
            dm_apply_amp_damp(re, im, q, 0.010)


def run_dm_bench(reps: int):
    re = np.zeros((64, 64), dtype=np.float64)
    im = np.zeros((64, 64), dtype=np.float64)
    run_dm_once(re, im)
    ts = []
    tr = pur = sr = si = 0.0
    for rep in range(reps):
        t0 = time.perf_counter_ns()
        run_dm_once(re, im)
        ts.append(time.perf_counter_ns() - t0)
        if rep == 0:
            tr = float(np.trace(re))
            pur = float(np.sum(re * re.T - im * im.T))
            rf = re.ravel(); xf = im.ravel()
            idx = np.arange(4096, dtype=np.int64)
            sr = float(np.sum(rf * ((idx % 7) - 3)))
            si = float(np.sum(xf * ((idx % 11) - 5)))
    ts.sort()
    print(f"RESULT dm_noisy6 {ts[reps // 2] / 1e6:.6f} {q6(tr)}:{q6(pur)}:{q6(sr)}:{q6(si)}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(2)
    wl = sys.argv[1]
    reps = max(1, int(sys.argv[2]))
    if wl == "sv_qft18":
        run_sv_bench(reps)
    elif wl == "stab_512":
        run_stab_bench(reps)
    elif wl == "dm_noisy6":
        run_dm_bench(reps)
    else:
        sys.exit(2)
