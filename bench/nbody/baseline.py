"""Single-threaded, vectorized NumPy baseline for the tight octree and levelwise FMM."""
import math
import sys
import time

import numpy as np

NB, NF, NY = 16384, 8192, 128
SIDE, NEAR, P = 32, 4, 11
EPS2 = .02 * .02


def norm2(v):
    return (v[..., 0]**2 + v[..., 1]**2) + v[..., 2]**2


def octree(pos, mass, ids, depth):
    p = pos[ids]
    lo, hi = p.min(axis=0), p.max(axis=0)
    w = mass[ids]
    m = w.sum()
    center = (p * w[:, None]).sum(axis=0) / m
    r2 = norm2(np.maximum(center - lo, hi - center))
    if depth == 0 or len(ids) <= 8 or np.array_equal(lo, hi):
        return center, m, r2, ids, ()
    mid = lo + .5 * (hi - lo)
    mid = np.where(mid < hi, mid, lo)
    key = (p > mid) @ np.array([4, 2, 1])
    children = tuple(octree(pos, mass, ids[key == j], depth-1)
                     for j in range(8) if np.any(key == j))
    return center, m, r2, ids, children


def bh_targets(pos, mass, target, node, out):
    center, m, r2, ids, children = node
    if children:
        d = center - pos[target]
        r = norm2(d)
        far = (r > r2) & (4*r2 < .25*r)
        j = target[far]
        s = r[far] + EPS2
        u = m / np.sqrt(s)
        out[j, :3] += d[far] * (u/s)[:, None]
        out[j, 3] -= u
        close = target[~far]
        if len(close):
            for c in children:
                bh_targets(pos, mass, close, c, out)
    else:
        d = pos[ids][None, :, :] - pos[target][:, None, :]
        s = norm2(d) + EPS2
        u = mass[ids][None, :] / np.sqrt(s)
        u = np.where(target[:, None] != ids[None, :], u, 0.)
        out[target, :3] += (d * (u/s)[..., None]).sum(axis=1)
        out[target, 3] -= u.sum(axis=1)


def barnes_hut(pos, mass):
    ids = np.arange(len(mass))
    out = np.zeros((len(mass), 4))
    bh_targets(pos, mass, ids, octree(pos, mass, ids, 32), out)
    return out


def matrix(mode, z, logd=0.):
    powers = [1.+0j]
    for _ in range(2*P-2):
        powers.append(powers[-1] * z)
    out = np.zeros((P, P), dtype=np.complex128)
    for k in range(P):
        for j in range(P):
            if mode == 0 and j <= k:
                out[k, j] = (math.comb(k, j) / (1 << j)) * powers[k-j]
            elif mode == 1 and j >= k:
                out[k, j] = (math.comb(j, k) / (1 << k)) * powers[j-k]
            elif mode == 2:
                a = (math.comb(j+k-1, k) / j if j else 1./k) if (j or k) else 0.
                out[k, j] = (a if k % 2 else -a) * powers[j+k] if (j or k) else logd
    return out


def upward(mp, used, m2m, side):
    out = np.zeros((side, side, P), dtype=np.complex128)
    occ = np.zeros((side, side), dtype=np.bool_)
    for k in range(4):
        y, x = divmod(k, 2)
        out += mp[y::2, x::2] @ m2m[k].T
        occ |= used[y::2, x::2]
    return out, occ


def downward(levels, kernels, l2l, width):
    parent = np.zeros((4, 4, P), dtype=np.complex128)
    for mp, used in levels:
        side = len(mp)
        cur = np.zeros_like(mp)
        logh = math.log(width/side)
        for y, x in zip(*np.where(used)):
            py, px = y//2, x//2
            yl, yh = max(0, 2*(py-NEAR)), min(side, 2*(py+NEAR+1))
            xl, xh = max(0, 2*(px-NEAR)), min(side, 2*(px+NEAR+1))
            iy, ix = np.where(used[yl:yh, xl:xh])
            iy, ix = iy + yl, ix + xl
            far = (abs(iy-y) > NEAR) | (abs(ix-x) > NEAR)
            iy, ix = iy[far], ix[far]
            a = mp[iy, ix]
            k = kernels[y-iy+9, x-ix+9]
            cur[y, x] = l2l[2*(y % 2)+x % 2] @ parent[py, px] + np.einsum('sij,sj->i', k, a)
            cur[y, x, 0] += a[:, 0].real.sum() * logh
        parent = cur
    return parent


def local_and_near(xy, q, xyrel, cell, buckets, local, scale):
    out = np.empty((len(q), 3))
    used = sorted(buckets)
    for y, x in used:
        j = buckets[(y, x)]
        rel = xyrel[j] - np.array([x+.5, y+.5])
        z = rel[:, 0] + 1j*rel[:, 1]
        a = local[y, x]
        val, der = np.zeros_like(z), np.zeros_like(z)
        for c in a[::-1]:
            der, val = val+z*der, c+z*val
        sources = [i for yy in range(max(0, y-NEAR), min(SIDE, y+NEAR+1))
                   for xx in range(max(0, x-NEAR), min(SIDE, x+NEAR+1))
                   for i in buckets.get((yy, xx), ())]
        ids = np.asarray(sources)
        v = xy[j, None, :] - xy[None, ids, :]
        s = v[..., 0]**2+v[..., 1]**2
        same = np.asarray(j)[:, None] == ids
        s[same] = 1.
        k = np.where(same, 0., q[ids]/s)
        e = (v * k[..., None]).sum(axis=1)
        out[j, 0] = scale*der.real + e[:, 0]
        out[j, 1] = -scale*der.imag + e[:, 1]
        out[j, 2] = -(val.real + (q[ids]*(.5*np.log(s))).sum(axis=1))
    return out


def multipole(xy, q):
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    width = max(hi-lo)
    scale = SIDE/width
    xyrel = (xy-lo)*scale
    cell = np.minimum(xyrel.astype(np.int32), SIDE-1)
    buckets = {}
    mp = np.zeros((SIDE, SIDE, P), dtype=np.complex128)
    used = np.zeros((SIDE, SIDE), dtype=np.bool_)
    for i, (x, y) in enumerate(cell):
        buckets.setdefault((y, x), []).append(i)
    for (y, x), j in buckets.items():
        rel = xyrel[j] - np.array([x+.5, y+.5])
        z = rel[:, 0] + 1j*rel[:, 1]
        a = q[j].astype(np.complex128)
        used[y, x] = True
        for k in range(P):
            mp[y, x, k] = a.sum()
            a *= z
    shift = [complex(.5*(k % 2)-.25, .5*(k//2)-.25) for k in range(4)]
    m2m, l2l = ([matrix(mode, z) for z in shift] for mode in (0, 1))
    kernels = np.zeros((19, 19, P, P), dtype=np.complex128)
    for y in range(-9, 10):
        for x in range(-9, 10):
            if abs(x) > NEAR or abs(y) > NEAR:
                s = x*x+y*y
                kernels[y+9, x+9] = matrix(2, complex(x/s, -y/s), .5*math.log(s))
    levels = [(mp, used)]
    for side in (16, 8, 4, 2, 1):
        mp, used = upward(mp, used, m2m, side)
        levels.append((mp, used))
    local = downward(levels[2::-1], kernels, l2l, width)
    return local_and_near(xy, q, xyrel, cell, buckets, local, scale)


def direct(x, m):
    v = x[None, :, :] - x[:, None, :]
    s = norm2(v) + EPS2
    # The diagonal vector is exactly zero, including for the Plummer softening.
    return (v * (m[None, :] / np.sqrt(s) / s)[..., None]).sum(axis=1)


def yoshida(x, v, m):
    g = direct(x, m)
    h1, h0 = 1.3512071919596578*.001, -1.7024143839193153*.001
    o, b = .5*h1, .5*(h1+h0)
    for _ in range(500):
        for k, h in ((o, h1), (b, h0), (b, h1)):
            v += k*g
            x += h*v
            g = direct(x, m)
        v += o*g


def energy(x, v, m):
    a, b = np.triu_indices(len(m), k=1)
    return .5*(m*norm2(v)).sum() - (m[a]*m[b]/np.sqrt(norm2(x[b]-x[a])+EPS2)).sum()


def digest(a, s):
    assert np.all(np.isfinite(a))
    h = 2166136261
    for w in (a.ravel()*s).astype(np.int64):
        h = ((h ^ (int(w) & 0xffffffff)) * 16777619) & 0xffffffff
    return h


def main():
    data = np.fromfile(sys.argv[1], dtype='<f8')
    assert len(data) == 4*NB+3*NF+7*NY
    p, m, xy, q, pos, vel, mass = np.split(data, (3*NB, 4*NB, 4*NB+2*NF, 4*NB+3*NF,
                                                 4*NB+3*NF+3*NY, 4*NB+3*NF+6*NY))
    p, xy, pos, vel = p.reshape(-1, 3), xy.reshape(-1, 2), pos.reshape(-1, 3), vel.reshape(-1, 3)
    clock = time.perf_counter_ns
    t0 = clock()
    a = barnes_hut(p, m)
    t1 = clock()
    b = multipole(xy, q)
    t2 = clock()
    yoshida(pos, vel, mass)
    t3 = clock()
    print(t1-t0, t2-t1, t3-t2, digest(a, 1e5), digest(b, 100), int(energy(pos, vel, mass)*1e12))


if __name__ == '__main__':
    main()
