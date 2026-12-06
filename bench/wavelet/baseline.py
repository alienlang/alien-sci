# bench/wavelet/baseline.py -- Python/NumPy vectorized reference arm for the 6-language wavelet benchmark.
import math
import os
import sys
import time
import numpy as np

DB4_HD = np.array([
    -0.010597401785069032, 0.032883011666885197, 0.030841381835560764, -0.18703481171909309,
    -0.027983769416859854, 0.63088076792985892, 0.71484657055291567, 0.23037781330889651,
], dtype=np.float64)
DB4_GD = np.array([
    -0.23037781330889651, 0.71484657055291567, -0.63088076792985892, -0.027983769416859854,
     0.18703481171909309, 0.030841381835560764, -0.032883011666885197, -0.010597401785069032,
], dtype=np.float64)
DB4_HR = np.array([
     0.23037781330889651, 0.71484657055291567, 0.63088076792985892, -0.027983769416859854,
    -0.18703481171909309, 0.030841381835560764, 0.032883011666885197, -0.010597401785069032,
], dtype=np.float64)
DB4_GR = np.array([
    -0.010597401785069032, -0.032883011666885197, 0.030841381835560764, 0.18703481171909309,
    -0.027983769416859854, -0.63088076792985892, 0.71484657055291567, -0.23037781330889651,
], dtype=np.float64)

C97_A  = -1.5861343420599237
C97_B  = -0.052980118572961414
C97_G  =  0.88291107553093329
C97_D  =  0.44350685204397117
C97_K  =  1.1496043988602411
C97_IK =  0.86986445162478132


def qcheck(v: np.ndarray) -> int:
    idx = (np.arange(v.size, dtype=np.int64) % 97) + 1
    s = (float(np.dot(idx.astype(np.float64), v.ravel())) / float(v.size)) * 1e6
    return int(s - 0.5) if s < 0.0 else int(s + 0.5)


def dwt1d_db4(x: np.ndarray):
    n = x.size
    xp = np.pad(x, (6, 7), mode="symmetric")
    m_len = (n + 7) // 2
    ca = np.convolve(xp, DB4_HD, mode="valid")[0:2 * m_len:2]
    cd = np.convolve(xp, DB4_GD, mode="valid")[0:2 * m_len:2]
    return ca, cd


def idwt1d_db4(ca: np.ndarray, cd: np.ndarray, out_n: int):
    pairs = out_n // 2
    a0, a1, a2, a3 = ca[3:3 + pairs], ca[2:2 + pairs], ca[1:1 + pairs], ca[0:pairs]
    d0, d1, d2, d3 = cd[3:3 + pairs], cd[2:2 + pairs], cd[1:1 + pairs], cd[0:pairs]
    y = np.empty(out_n, dtype=np.float64)
    y[0:2 * pairs:2] = (
        a0 * DB4_HR[0] + d0 * DB4_GR[0] + a1 * DB4_HR[2] + d1 * DB4_GR[2]
        + a2 * DB4_HR[4] + d2 * DB4_GR[4] + a3 * DB4_HR[6] + d3 * DB4_GR[6]
    )
    y[1:2 * pairs:2] = (
        a0 * DB4_HR[1] + d0 * DB4_GR[1] + a1 * DB4_HR[3] + d1 * DB4_GR[3]
        + a2 * DB4_HR[5] + d2 * DB4_GR[5] + a3 * DB4_HR[7] + d3 * DB4_GR[7]
    )
    if out_n & 1:
        r = pairs
        y[2 * r] = (
            ca[r + 3] * DB4_HR[0] + cd[r + 3] * DB4_GR[0] + ca[r + 2] * DB4_HR[2] + cd[r + 2] * DB4_GR[2]
            + ca[r + 1] * DB4_HR[4] + cd[r + 1] * DB4_GR[4] + ca[r] * DB4_HR[6] + cd[r] * DB4_GR[6]
        )
    return y


def run_dwt1d(x: np.ndarray) -> np.ndarray:
    cur = x
    ds = []
    lens = []
    for _ in range(6):
        lens.append(cur.size)
        ca, cd = dwt1d_db4(cur)
        ds.append(cd)
        cur = ca
    ca6 = cur.copy()
    for lv in range(5, -1, -1):
        cur = idwt1d_db4(cur, ds[lv], lens[lv])
    cur[:ca6.size] += 0.5 * ca6
    return cur


def cdf97_axis0_fwd(a: np.ndarray) -> np.ndarray:
    n = a.shape[0]
    if n <= 1:
        return a.copy()
    ns, nd = (n + 1) // 2, n // 2
    s = a[0::2].copy()
    d = a[1::2].copy()
    s_next = np.empty_like(d)
    if ns == nd:
        s_next[:-1] = s[1:]
        s_next[-1] = s[-1]
    else:
        s_next[:] = s[1:]
    d += C97_A * (s[:nd] + s_next)
    d_l = np.empty_like(s)
    d_l[0] = d[0]
    d_l[1:] = d[:ns - 1]
    d_r = np.empty_like(s)
    if ns > nd:
        d_r[:-1] = d
        d_r[-1] = d[-1]
    else:
        d_r[:] = d
    s += C97_B * (d_l + d_r)
    if ns == nd:
        s_next[:-1] = s[1:]
        s_next[-1] = s[-1]
    else:
        s_next[:] = s[1:]
    d += C97_G * (s[:nd] + s_next)
    d_l[0] = d[0]
    d_l[1:] = d[:ns - 1]
    if ns > nd:
        d_r[:-1] = d
        d_r[-1] = d[-1]
    else:
        d_r[:] = d
    s += C97_D * (d_l + d_r)
    s *= C97_K
    d *= C97_IK
    return np.concatenate([s, d], axis=0)


def cdf97_axis0_inv(a: np.ndarray) -> np.ndarray:
    n = a.shape[0]
    if n <= 1:
        return a.copy()
    ns, nd = (n + 1) // 2, n // 2
    s = a[:ns] * C97_IK
    d = a[ns:] * C97_K
    d_l = np.empty_like(s)
    d_l[0] = d[0]
    d_l[1:] = d[:ns - 1]
    d_r = np.empty_like(s)
    if ns > nd:
        d_r[:-1] = d
        d_r[-1] = d[-1]
    else:
        d_r[:] = d
    s -= C97_D * (d_l + d_r)
    s_next = np.empty_like(d)
    if ns == nd:
        s_next[:-1] = s[1:]
        s_next[-1] = s[-1]
    else:
        s_next[:] = s[1:]
    d -= C97_G * (s[:nd] + s_next)
    d_l[0] = d[0]
    d_l[1:] = d[:ns - 1]
    if ns > nd:
        d_r[:-1] = d
        d_r[-1] = d[-1]
    else:
        d_r[:] = d
    s -= C97_B * (d_l + d_r)
    if ns == nd:
        s_next[:-1] = s[1:]
        s_next[-1] = s[-1]
    else:
        s_next[:] = s[1:]
    d -= C97_A * (s[:nd] + s_next)
    out = np.empty_like(a)
    out[0::2] = s
    out[1::2] = d
    return out


def run_cdf97_2d(img: np.ndarray, h: int, w: int, levels: int) -> np.ndarray:
    fwd = img.reshape(h, w).copy()
    ah, aw = h, w
    for _ in range(levels):
        fwd[:ah, :aw] = cdf97_axis0_fwd(fwd[:ah, :aw].T).T
        fwd[:ah, :aw] = cdf97_axis0_fwd(fwd[:ah, :aw])
        ah, aw = (ah + 1) // 2, (aw + 1) // 2
    inv = fwd.copy()
    for lv in range(levels - 1, -1, -1):
        lh, lw = h, w
        for _ in range(lv):
            lh, lw = (lh + 1) // 2, (lw + 1) // 2
        inv[:lh, :lw] = cdf97_axis0_inv(inv[:lh, :lw])
        inv[:lh, :lw] = cdf97_axis0_inv(inv[:lh, :lw].T).T
    return (fwd + 0.5 * inv).ravel()


def run_cwt_morlet(x: np.ndarray, scales: np.ndarray) -> np.ndarray:
    n = x.size
    half = n // 2
    xhat = np.fft.rfft(x)
    k = np.arange(1, half + 1, dtype=np.float64)
    dw = 6.283185307179586 / float(n)
    w0 = 6.0
    adm = math.exp(-0.5 * w0 * w0)
    norm0 = 1.8827925275534299
    u = scales[:, None] * (k[None, :] * dw)
    du = u - w0
    psi = (norm0 * np.sqrt(scales)[:, None]) * (np.exp(-0.5 * du * du) - adm * np.exp(-0.5 * u * u))
    spec = np.zeros((scales.size, n), dtype=np.complex128)
    spec[:, 1:half + 1] = xhat[None, 1:half + 1] * psi
    w = np.fft.ifft(spec, axis=-1)
    return (w.real + 0.5 * w.imag).ravel()


def main():
    if len(sys.argv) < 4:
        sys.exit(2)
    wl, d, reps = sys.argv[1], sys.argv[2], max(1, int(sys.argv[3]))
    times = []
    if wl == "dwt1d":
        x = np.fromfile(os.path.join(d, "x1d.bin"), dtype="<f8")
        out = run_dwt1d(x)
        for _ in range(reps):
            t0 = time.perf_counter()
            out = run_dwt1d(x)
            times.append((time.perf_counter() - t0) * 1000.0)
    elif wl == "cdf97_2d":
        img = np.fromfile(os.path.join(d, "img2d.bin"), dtype="<f8")
        out = run_cdf97_2d(img, 1024, 1024, 4)
        for _ in range(reps):
            t0 = time.perf_counter()
            out = run_cdf97_2d(img, 1024, 1024, 4)
            times.append((time.perf_counter() - t0) * 1000.0)
    elif wl == "cwt_morlet":
        x = np.fromfile(os.path.join(d, "xcwt.bin"), dtype="<f8")
        sc = np.fromfile(os.path.join(d, "scales.bin"), dtype="<f8")
        out = run_cwt_morlet(x, sc)
        for _ in range(reps):
            t0 = time.perf_counter()
            out = run_cwt_morlet(x, sc)
            times.append((time.perf_counter() - t0) * 1000.0)
    else:
        sys.exit(2)
    times.sort()
    out.astype("<f8").tofile(os.path.join(d, f"out_python_{wl}.bin"))
    print(f"RESULT {wl} {times[reps // 2]:.6f} {qcheck(out)}")


if __name__ == "__main__":
    main()
