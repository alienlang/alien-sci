#!/usr/bin/env python3
# bench/raytrace/raytrace_py.py -- Python baseline for bench/raytrace (exp.mesh + exp.bvh + exp.raytrace).
#
# Same algorithms (stackless skip-link traversal included) and floating-point evaluation order as raytrace_c.c and lib/exp/{bvh_build,bvh,raytrace}.aln;
# the RGBA output is bit-identical. Multi-core rendering forks a multiprocessing pool after the BVH is built, so
# workers inherit the scene copy-on-write and return finished rows.
#
# Usage: python3 raytrace_py.py build <mesh.stl> <rounds>
#        python3 raytrace_py.py render <scene.stl> <out.rgba> <width> <height> <spp> <depth> <threads>
import math
import multiprocessing as mp
import struct
import sys
import time

BINS, MAX_LEAF, MAX_DEPTH, CT, CI = 16, 4, 64, 1.0, 1.0
M32 = 0xFFFFFFFF


def load_stl(path):
    with open(path, "rb") as f:
        buf = f.read()
    if len(buf) < 84:
        return None
    nt = struct.unpack_from("<I", buf, 80)[0]
    if 84 + 50 * nt != len(buf):
        return None
    pos, mat = [0.0] * (9 * nt), [0] * nt
    for k in range(nt):
        o = 84 + 50 * k
        pos[9 * k:9 * k + 9] = struct.unpack_from("<9f", buf, o + 12)
        mat[k] = struct.unpack_from("<H", buf, o + 48)[0]
    return nt, pos, mat


def box_area(b, o):
    dx, dy, dz = b[o + 3] - b[o], b[o + 4] - b[o + 1], b[o + 5] - b[o + 2]
    if dx < 0.0 or dy < 0.0 or dz < 0.0:
        return 0.0
    return 2.0 * ((dx * dy + dy * dz) + dz * dx)


def grow(b, o, x0, y0, z0, x1, y1, z1):
    if x0 < b[o]:
        b[o] = x0
    if y0 < b[o + 1]:
        b[o + 1] = y0
    if z0 < b[o + 2]:
        b[o + 2] = z0
    if x1 > b[o + 3]:
        b[o + 3] = x1
    if y1 > b[o + 4]:
        b[o + 4] = y1
    if z1 > b[o + 5]:
        b[o + 5] = z1


RESET = [float('inf'), float('inf'), float('inf'), float('-inf'), float('-inf'), float('-inf')]


def bin_of(c, lo, k, nb):
    x = (c - lo) * k
    if x < 0.0:
        return 0
    b = 31 if not (x < 32.0) else int(x)
    return nb - 1 if b >= nb else b


def bvh_build(nt, pos):
    mx = 0.0
    for v in pos:
        a = 0.0 - v if v < 0.0 else v
        if a > mx:
            mx = a
    pad = mx * 4.656612873077393e-10
    if not (pad > 9.332636185032189e-302):
        pad = 9.332636185032189e-302
    r = []
    for k in range(nt):
        p = 9 * k
        xs, ys, zs = (pos[p], pos[p + 3], pos[p + 6]), (pos[p + 1], pos[p + 4], pos[p + 7]), (pos[p + 2], pos[p + 5], pos[p + 8])
        x0, y0, z0 = min3(*xs) - pad, min3(*ys) - pad, min3(*zs) - pad
        x1, y1, z1 = max3(*xs) + pad, max3(*ys) + pad, max3(*zs) + pad
        r.append([0.5 * x0 + 0.5 * x1, 0.5 * y0 + 0.5 * y1, 0.5 * z0 + 0.5 * z1, x0, y0, z0, x1, y1, z1, k])
    maxn = 1 if nt < 1 else 2 * nt - 1
    nb, nm = [0.0] * (6 * maxn), [0] * (2 * maxn)
    ws = [[0, 0, nt, 0]]
    nxt, maxd = 1, 0
    while ws:
        w = ws[-1]
        node, s, e, d = w
        nbox, cbox = RESET[:], RESET[:]
        for i in range(s, e):
            o = r[i]
            grow(nbox, 0, o[3], o[4], o[5], o[6], o[7], o[8])
            grow(cbox, 0, o[0], o[1], o[2], o[0], o[1], o[2])
        nb[6 * node:6 * node + 6] = nbox
        mid, axis = choose_split(r, s, e, d, nbox, cbox)
        if d > maxd:
            maxd = d
        if mid <= s:
            nm[2 * node], nm[2 * node + 1] = s, e - s
            ws.pop()
        else:
            nm[2 * node], nm[2 * node + 1] = nxt, -1 - (0 if axis < 0 else axis)
            ws[-1] = [nxt + 1, mid, e, d + 1]
            ws.append([nxt, s, mid, d + 1])
            nxt += 2
    tv, tb, ids = [0.0] * (9 * nt), [0.0] * (6 * nt), [0] * nt
    for k in range(nt):
        o = r[k]
        i = o[9]
        ids[k] = i
        tv[9 * k:9 * k + 9] = pos[9 * i:9 * i + 9]
        tb[6 * k:6 * k + 6] = o[3:9]
    acc, leaves = 0.0, 0
    for i in range(nxt):
        a = box_area(nb, 6 * i)
        c = nm[2 * i + 1]
        if c >= 0:
            acc = acc + a * (CI * float(c))
            leaves += 1
        else:
            acc = acc + a * CT
    ra = box_area(nb, 0)
    sk = [-1] * (8 * nxt)
    for o in range(8):
        base = o * nxt
        for i in range(nxt):
            a, c = nm[2 * i], nm[2 * i + 1]
            if c >= 0:
                continue
            neg = (o >> (-1 - c)) & 1
            c1, c2 = (a + 1, a) if neg else (a, a + 1)
            sk[base + c1] = c2
            sk[base + c2] = sk[base + i]
    return {"nb": nb[:6 * nxt], "nm": nm[:2 * nxt], "tv": tv, "tb": tb, "ids": ids, "sk": sk, "nodes": nxt, "nt": nt,
            "depth": maxd, "leaves": leaves, "sah": acc / ra if ra > 0.0 else 0.0}


def min3(a, b, c):
    return (a if a < c else c) if a < b else (b if b < c else c)


def max3(a, b, c):
    return (a if a > c else c) if a > b else (b if b > c else c)


def choose_split(r, s, e, d, nbox, cbox):
    cnt = e - s
    nbins = (2 if cnt < 2 else cnt) if cnt < BINS else BINS
    f = float(nbins) * 0.9999990463256836
    kk = [0.0, 0.0, 0.0]
    for a in range(3):
        ex = cbox[3 + a] - cbox[a]
        if ex > 0.0:
            q = f / ex
            if q - q == 0.0:
                kk[a] = q
    area = box_area(nbox, 0)
    inv_area = 1.0 / area if area > 0.0 else 0.0
    ex, ey, ez = cbox[3] - cbox[0], cbox[4] - cbox[1], cbox[5] - cbox[2]
    wide = 0 if (not (ex < ey) and not (ex < ez)) else (1 if not (ey < ez) else 2)
    median = (s + e) // 2
    small = cnt <= MAX_LEAF
    if cnt <= 1:
        return s, -1
    if d >= MAX_DEPTH:
        return (s, -1) if small else (median, wide)
    bins = [[[0.0] + RESET[:] for _ in range(nbins)] for _ in range(3)]
    for i in range(s, e):
        o = r[i]
        for a in range(3):
            if not (kk[a] > 0.0):
                continue
            bn = bins[a][bin_of(o[a], cbox[a], kk[a], nbins)]
            bn[0] = bn[0] + 1.0
            grow(bn, 1, o[3], o[4], o[5], o[6], o[7], o[8])
    best_axis, best_split, best_cost = -1, 0, 1e308
    for a in range(3):
        if not (kk[a] > 0.0):
            continue
        lbox, cnt_l = RESET[:], 0.0
        parea, pcnt = [0.0] * nbins, [0.0] * nbins
        for i in range(nbins - 1):
            bn = bins[a][i]
            if bn[0] > 0.0:
                cnt_l = cnt_l + bn[0]
                grow(lbox, 0, bn[1], bn[2], bn[3], bn[4], bn[5], bn[6])
            parea[i] = box_area(lbox, 0)
            pcnt[i] = cnt_l
        rbox, c2 = RESET[:], 0.0
        for i in range(nbins - 1, 0, -1):
            bn = bins[a][i]
            if bn[0] > 0.0:
                c2 = c2 + bn[0]
                grow(rbox, 0, bn[1], bn[2], bn[3], bn[4], bn[5], bn[6])
            lcnt = pcnt[i - 1]
            cost = CT + (CI * inv_area) * (parea[i - 1] * lcnt + box_area(rbox, 0) * c2)
            if lcnt > 0.0 and c2 > 0.0 and cost < best_cost:
                best_axis, best_split, best_cost = a, i, cost
    if best_axis < 0:
        return (s, -1) if small else (median, wide)
    if not (best_cost < CI * float(cnt)) and small:
        return s, -1
    i, j, a = s, e - 1, best_axis
    lo, k = cbox[a], kk[a]
    while i <= j:
        if bin_of(r[i][a], lo, k, nbins) < best_split:
            i += 1
        else:
            r[i], r[j] = r[j], r[i]
            j -= 1
    if i <= s or i >= e:
        return median, best_axis
    return i, best_axis


# -------------------------------------------------------------------------------------------------------------
# Traversal and path tracing
# -------------------------------------------------------------------------------------------------------------

def hash32(x):
    a = x & M32
    b = ((a ^ (a >> 16)) * 0x7FEB352D) & M32
    c = ((b ^ (b >> 15)) * 0x846CA68B) & M32
    return c ^ (c >> 16)


def rnd(ss, d):
    return (hash32(ss + d * 1663821227) >> 8) * 5.9604644775390625e-08


MATS = [(0, 0.73, 0.73, 0.73, 0.0, 1.0, 0.0, 0.0, 0.0), (0, 0.65, 0.05, 0.05, 0.0, 1.0, 0.0, 0.0, 0.0),
        (0, 0.12, 0.45, 0.15, 0.0, 1.0, 0.0, 0.0, 0.0), (3, 0.0, 0.0, 0.0, 0.0, 1.0, 15.0, 15.0, 15.0),
        (1, 0.8, 0.85, 0.88, 0.05, 1.0, 0.0, 0.0, 0.0), (2, 1.0, 1.0, 1.0, 0.0, 1.5, 0.0, 0.0, 0.0),
        (0, 0.8, 0.55, 0.2, 0.0, 1.0, 0.0, 0.0, 0.0)]

SC = None  # the scene, set before the pool forks


def trace(ox, oy, oz, dx, dy, dz, tmin, tmax, anyhit):
    """Closest hit (slot, t) or any-hit bool over SC's BVH (stackless near-first traversal over skip links)."""
    b = SC
    if not ((ox - ox) == 0.0 and (oy - oy) == 0.0 and (oz - oz) == 0.0 and (dx - dx) == 0.0 and (dy - dy) == 0.0
            and (dz - dz) == 0.0):
        return False if anyhit else (-1, tmax)
    if (dx == 0.0 and dy == 0.0 and dz == 0.0) or not (tmin < tmax or tmin == tmax) or b["nt"] == 0:
        return False if anyhit else (-1, tmax)
    nbx, nm, tv, tb, ids, sk = b["nb"], b["nm"], b["tv"], b["tb"], b["ids"], b["sk"]
    ix, iy, iz = 1.0 / dx if dx != 0.0 else math.copysign(math.inf, dx), \
        1.0 / dy if dy != 0.0 else math.copysign(math.inf, dy), 1.0 / dz if dz != 0.0 else math.copysign(math.inf, dz)
    nxo, nyo, nzo = (3 if ix < 0.0 else 0), (3 if iy < 0.0 else 0), (3 if iz < 0.0 else 0)
    ob = ((1 if nxo == 3 else 0) + (2 if nyo == 3 else 0) + (4 if nzo == 3 else 0)) * b["nodes"]
    node, bk, best = 0, -1, tmax
    while node >= 0:
        if True:
            o = 6 * node
            hi = tmax if anyhit else best
            tnx, tfx = (nbx[o + nxo] - ox) * ix, (nbx[o + 3 - nxo] - ox) * ix
            tny, tfy = (nbx[o + 1 + nyo] - oy) * iy, (nbx[o + 4 - nyo] - oy) * iy
            tnz, tfz = (nbx[o + 2 + nzo] - oz) * iz, (nbx[o + 5 - nzo] - oz) * iz
            if not (tnx > tfy or tnx > tfz or tny > tfx or tny > tfz or tnz > tfx or tnz > tfy or tnx > hi or tny > hi
                    or tnz > hi or tmin > tfx or tmin > tfy or tmin > tfz):
                na, c = nm[2 * node], nm[2 * node + 1]
                if c >= 0:
                    for ti in range(na, na + c):
                        p = 9 * ti
                        v0x, v0y, v0z = tv[p], tv[p + 1], tv[p + 2]
                        e2x, e2y, e2z = tv[p + 6] - v0x, tv[p + 7] - v0y, tv[p + 8] - v0z
                        px, py, pz = dy * e2z - dz * e2y, dz * e2x - dx * e2z, dx * e2y - dy * e2x
                        e1x, e1y, e1z = tv[p + 3] - v0x, tv[p + 4] - v0y, tv[p + 5] - v0z
                        det = (e1x * px + e1y * py) + e1z * pz
                        if det == 0.0:
                            continue
                        inv = 1.0 / det
                        sx, sy, sz = ox - v0x, oy - v0y, oz - v0z
                        u = ((sx * px + sy * py) + sz * pz) * inv
                        if not (u >= 0.0 and u <= 1.0):
                            continue
                        qx, qy, qz = sy * e1z - sz * e1y, sz * e1x - sx * e1z, sx * e1y - sy * e1x
                        v = ((dx * qx + dy * qy) + dz * qz) * inv
                        if not (v >= 0.0 and u + v <= 1.0):
                            continue
                        th = ((e2x * qx + e2y * qy) + e2z * qz) * inv
                        if not (th >= tmin and th <= hi):
                            continue
                        if not anyhit and not (th < best or bk < 0 or ids[ti] < ids[bk]):
                            continue
                        q = 6 * ti
                        if ((tb[q + nxo] - ox) * ix > th or (tb[q + 1 + nyo] - oy) * iy > th or
                                (tb[q + 2 + nzo] - oz) * iz > th or th > (tb[q + 3 - nxo] - ox) * ix or
                                th > (tb[q + 4 - nyo] - oy) * iy or th > (tb[q + 5 - nzo] - oz) * iz):
                            continue
                        if anyhit:
                            return True
                        best, bk = th, ti
                        hi = best
                    node = sk[ob + node]
                else:
                    flip = (nxo == 3) if c == -1 else ((nyo == 3) if c == -2 else (nzo == 3))
                    node = na + 1 if flip else na
            else:
                node = sk[ob + node]
    return False if anyhit else (bk, best)


def direct_light(st, ss, base, mi):
    lights, cdf, nl, larea, eps = SC["lights"], SC["cdf"], SC["nl"], SC["larea"], SC["eps"]
    target, lo, hi = rnd(ss, base + 2) * larea, 0, nl
    while lo < hi - 1:
        mid = (lo + hi) // 2
        if cdf[mid - 1] > target:
            hi = mid
        else:
            lo = mid
    su, u2 = math.sqrt(rnd(ss, base + 3)), rnd(ss, base + 4)
    ba, bb = su * (1.0 - u2), su * u2
    l = 14 * lo
    qx = (lights[l] + ba * lights[l + 3]) + bb * lights[l + 6]
    qy = (lights[l + 1] + ba * lights[l + 4]) + bb * lights[l + 7]
    qz = (lights[l + 2] + ba * lights[l + 5]) + bb * lights[l + 8]
    px, py, pz, nx, ny, nz = st[12], st[13], st[14], st[15], st[16], st[17]
    wx, wy, wz = qx - px, qy - py, qz - pz
    d2 = (wx * wx + wy * wy) + wz * wz
    dist = math.sqrt(d2)
    if dist == 0.0:
        return  # C, Go, Rust and Node reach the same rejection through NaN direction lanes
    inv = 1.0 / dist
    ux, uy, uz = wx * inv, wy * inv, wz * inv
    cs = (nx * ux + ny * uy) + nz * uz
    cl = 0.0 - ((lights[l + 9] * ux + lights[l + 10] * uy) + lights[l + 11] * uz)
    if not (cs > 0.0 and cl > 0.0 and dist > 4.0 * eps):
        return
    if trace(px + nx * eps, py + ny * eps, pz + nz * eps, ux, uy, uz, 0.0, dist - 2.0 * eps, True):
        return
    g = (((cs * cl) / d2) * larea) * 0.3183098861837907
    am, lm = MATS[mi], MATS[int(lights[l + 13])]
    add_rad(st, (am[1] * lm[6]) * g, (am[2] * lm[7]) * g, (am[3] * lm[8]) * g)


def add_rad(st, fr, fg, fb):
    st[9] = st[9] + st[6] * fr
    st[10] = st[10] + st[7] * fg
    st[11] = st[11] + st[8] * fb


def set_ray(st, ox, oy, oz, dx, dy, dz):
    st[0], st[1], st[2], st[3], st[4], st[5] = ox, oy, oz, dx, dy, dz


def lambert(st, ss, base, mi):
    if SC["nl"] > 0:
        direct_light(st, ss, base, mi)
    k = -1
    for i in range(16):
        x, y = 2.0 * rnd(ss, base + 5 + 2 * i) - 1.0, 2.0 * rnd(ss, base + 5 + 2 * i + 1) - 1.0
        if x * x + y * y < 1.0:
            k = i
            break
    x = 0.0 if k < 0 else 2.0 * rnd(ss, (base + 5) + 2 * k) - 1.0
    y = 0.0 if k < 0 else 2.0 * rnd(ss, (base + 5) + (2 * k + 1)) - 1.0
    zz = (1.0 - x * x) - y * y
    z = math.sqrt(zz if zz > 0.0 else 0.0)
    nx, ny, nz = st[15], st[16], st[17]
    sg = -1.0 if nz < 0.0 else 1.0
    a = -1.0 / (sg + nz)
    bq = (nx * ny) * a
    t1x, t1y, t1z = 1.0 + ((sg * nx) * nx) * a, sg * bq, (0.0 - sg) * nx
    t2x, t2y, t2z = bq, sg + (ny * ny) * a, 0.0 - ny
    eps, m = SC["eps"], MATS[mi]
    set_ray(st, st[12] + nx * eps, st[13] + ny * eps, st[14] + nz * eps, (x * t1x + y * t2x) + z * nx,
            (x * t1y + y * t2y) + z * ny, (x * t1z + y * t2z) + z * nz)
    st[6], st[7], st[8] = st[6] * m[1], st[7] * m[2], st[8] * m[3]
    st[18] = False


def metal(st, ss, base, mi):
    dx, dy, dz, nx, ny, nz = st[3], st[4], st[5], st[15], st[16], st[17]
    dn = 2.0 * ((dx * nx + dy * ny) + dz * nz)
    m = MATS[mi]
    rough = m[4]
    k = -1
    for i in range(16):
        x, y = 2.0 * rnd(ss, base + 5 + 3 * i) - 1.0, 2.0 * rnd(ss, base + 5 + 3 * i + 1) - 1.0
        z = 2.0 * rnd(ss, base + 5 + 3 * i + 2) - 1.0
        if (x * x + y * y) + z * z < 1.0:
            k = i
            break
    qx = 0.0 if k < 0 else 2.0 * rnd(ss, (base + 5) + 3 * k) - 1.0
    qy = 0.0 if k < 0 else 2.0 * rnd(ss, (base + 5) + (3 * k + 1)) - 1.0
    qz = 0.0 if k < 0 else 2.0 * rnd(ss, (base + 5) + (3 * k + 2)) - 1.0
    rx, ry, rz = (dx - dn * nx) + rough * qx, (dy - dn * ny) + rough * qy, (dz - dn * nz) + rough * qz
    ln = math.sqrt((rx * rx + ry * ry) + rz * rz)
    inv = 1.0 / ln if ln > 0.0 else 0.0
    ux, uy, uz = rx * inv, ry * inv, rz * inv
    if not (((ux * nx + uy * ny) + uz * nz) > 0.0):
        st[19] = False
        return
    eps = SC["eps"]
    set_ray(st, st[12] + nx * eps, st[13] + ny * eps, st[14] + nz * eps, ux, uy, uz)
    st[6], st[7], st[8] = st[6] * m[1], st[7] * m[2], st[8] * m[3]


def dielectric(st, ss, base, mi):
    dx, dy, dz, nx, ny, nz = st[3], st[4], st[5], st[15], st[16], st[17]
    m = MATS[mi]
    ior = m[5]
    eta = 1.0 / ior if st[20] else ior
    c0 = 0.0 - ((dx * nx + dy * ny) + dz * nz)
    c = 1.0 if c0 > 1.0 else c0
    sin2 = 1.0 - c * c
    r0a = (1.0 - ior) / (1.0 + ior)
    r0 = r0a * r0a
    mm = 1.0 - c
    m5 = (((mm * mm) * mm) * mm) * mm
    schlick = r0 + (1.0 - r0) * m5
    reflect = ((eta * eta) * sin2 > 1.0) or (rnd(ss, base + 2) < schlick)
    eps = SC["eps"]
    sgn = eps if reflect else 0.0 - eps
    ox, oy, oz = st[12] + nx * sgn, st[13] + ny * sgn, st[14] + nz * sgn
    tr, tg, tb = st[6] * m[1], st[7] * m[2], st[8] * m[3]
    if reflect:
        d2 = 2.0 * (0.0 - c)
        set_ray(st, ox, oy, oz, dx - d2 * nx, dy - d2 * ny, dz - d2 * nz)
    else:
        px, py, pz = eta * (dx + c * nx), eta * (dy + c * ny), eta * (dz + c * nz)
        k0 = 1.0 - ((px * px + py * py) + pz * pz)
        k = 0.0 - math.sqrt(0.0 - k0 if k0 < 0.0 else k0)
        set_ray(st, ox, oy, oz, px + k * nx, py + k * ny, pz + k * nz)
    st[6], st[7], st[8] = tr, tg, tb


def path_trace(st, ss):
    tv, tmat = SC["tv"], SC["tmat"]
    for depth in range(SC["maxd"]):
        k, t = trace(st[0], st[1], st[2], st[3], st[4], st[5], 0.0, float('inf'), False)
        if k < 0:
            return
        q = 9 * k
        dx, dy, dz = st[3], st[4], st[5]
        st[12], st[13], st[14] = st[0] + t * dx, st[1] + t * dy, st[2] + t * dz
        e1x, e1y, e1z = tv[q + 3] - tv[q], tv[q + 4] - tv[q + 1], tv[q + 5] - tv[q + 2]
        e2x, e2y, e2z = tv[q + 6] - tv[q], tv[q + 7] - tv[q + 1], tv[q + 8] - tv[q + 2]
        cx, cy, cz = e1y * e2z - e1z * e2y, e1z * e2x - e1x * e2z, e1x * e2y - e1y * e2x
        inv = 1.0 / math.sqrt((cx * cx + cy * cy) + cz * cz)
        ux, uy, uz = cx * inv, cy * inv, cz * inv
        front = ((dx * ux + dy * uy) + dz * uz) < 0.0
        s = 1.0 if front else -1.0
        st[15], st[16], st[17], st[20] = ux * s, uy * s, uz * s, front
        mi = tmat[k]
        m = MATS[mi]
        base = depth * 64
        if m[0] == 3:
            if st[18] and front:
                add_rad(st, m[6], m[7], m[8])
            return
        if m[0] == 0:
            lambert(st, ss, base, mi)
        elif m[0] == 1:
            metal(st, ss, base, mi)
        else:
            dielectric(st, ss, base, mi)
        if st[19] and depth >= 3:
            tr, tg, tb = st[6], st[7], st[8]
            m1 = tr if tr > tg else tg
            mx = m1 if m1 > tb else tb
            pr = 0.95 if mx > 0.95 else (0.05 if mx < 0.05 else mx)
            if not (rnd(ss, base + 63) < pr):
                st[19] = False
            else:
                st[6], st[7], st[8] = tr / pr, tg / pr, tb / pr
        if not st[19]:
            return


def tonemap(c):
    x = c * 1.0
    if not (x > 0.0):
        return 0
    if x > 1e100:
        return 255
    y = (x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14)
    yc = 1.0 if y > 1.0 else (y if y > 0.0 else 0.0)
    return int(math.sqrt(yc) * 255.0 + 0.5)


def render_row(y):
    sc = SC
    w, h, spp, seed, cam = sc["w"], sc["h"], sc["spp"], sc["seed"], sc["cam"]
    inv = 1.0 / float(spp)
    out = bytearray(4 * w)
    for x in range(w):
        sr = sg = sb = 0.0
        for s in range(spp):
            ss = hash32((y * w + x) * 2654435761 + s * 2246822519 + seed)
            fu = (float(x) + rnd(ss, 0)) / float(w)
            fv = (float(h - y) - rnd(ss, 1)) / float(h)
            ox, oy, oz = cam[0], cam[1], cam[2]
            dx = (cam[3] + fu * cam[6]) + fv * cam[9]
            dy = (cam[4] + fu * cam[7]) + fv * cam[10]
            dz = (cam[5] + fu * cam[8]) + fv * cam[11]
            inr = 1.0 / math.sqrt((dx * dx + dy * dy) + dz * dz)
            # 0..5 ray, 6..8 throughput, 9..11 radiance, 12..14 hit point, 15..17 normal, 18 spec, 19 alive, 20 front
            st = [ox, oy, oz, dx * inr, dy * inr, dz * inr, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0,
                  0.0, 0.0, 0.0, 0.0, 0.0, 0.0, True, True, False]
            path_trace(st, ss)
            sr = sr + ((10.0 if st[9] > 10.0 else st[9]) if st[9] > 0.0 else 0.0)
            sg = sg + ((10.0 if st[10] > 10.0 else st[10]) if st[10] > 0.0 else 0.0)
            sb = sb + ((10.0 if st[11] > 10.0 else st[11]) if st[11] > 0.0 else 0.0)
        out[4 * x] = tonemap(sr * inv)
        out[4 * x + 1] = tonemap(sg * inv)
        out[4 * x + 2] = tonemap(sb * inv)
        out[4 * x + 3] = 255
    return bytes(out)


def unit3(x, y, z):
    ln = math.sqrt((x * x + y * y) + z * z)
    inv = 1.0 / ln if ln > 0.0 else 0.0
    return x * inv, y * inv, z * inv


def camera(aspect):
    fx, fy, fz, hh = 0.0, 1.0, 3.9, 0.36
    hw = aspect * hh
    wx, wy, wz = unit3(fx - 0.0, fy - 1.0, fz - 0.0)
    ux, uy, uz = unit3(1.0 * wz - 0.0 * wy, 0.0 * wx - 0.0 * wz, 0.0 * wy - 1.0 * wx)
    vx, vy, vz = wy * uz - wz * uy, wz * ux - wx * uz, wx * uy - wy * ux
    hx, hy, hz = (2.0 * hw) * ux, (2.0 * hw) * uy, (2.0 * hw) * uz
    qx, qy, qz = (2.0 * hh) * vx, (2.0 * hh) * vy, (2.0 * hh) * vz
    return [fx, fy, fz, (-0.5 * hx - 0.5 * qx) - wx, (-0.5 * hy - 0.5 * qy) - wy,
            (-0.5 * hz - 0.5 * qz) - wz, hx, hy, hz, qx, qy, qz]


def scene_setup(nt, pos, mat, b):
    tmat = [mat[i] for i in b["ids"]]
    lights, cdf, acc = [], [], 0.0
    for k in range(nt):
        p = 9 * k
        e1x, e1y, e1z = pos[p + 3] - pos[p], pos[p + 4] - pos[p + 1], pos[p + 5] - pos[p + 2]
        e2x, e2y, e2z = pos[p + 6] - pos[p], pos[p + 7] - pos[p + 1], pos[p + 8] - pos[p + 2]
        cx, cy, cz = e1y * e2z - e1z * e2y, e1z * e2x - e1x * e2z, e1x * e2y - e1y * e2x
        da = math.sqrt((cx * cx + cy * cy) + cz * cz)
        if MATS[mat[k]][0] == 3 and da > 0.0:
            inv = 1.0 / da
            lights += [pos[p], pos[p + 1], pos[p + 2], e1x, e1y, e1z, e2x, e2y, e2z, (e1y * e2z - e1z * e2y) * inv,
                       (e1z * e2x - e1x * e2z) * inv, (e1x * e2y - e1y * e2x) * inv, 0.5 * da, float(mat[k])]
            acc = acc + 0.5 * da
            cdf.append(acc)
    bb = [pos[0], pos[1], pos[2], pos[0], pos[1], pos[2]]
    for i in range(3 * nt):
        for a in range(3):
            v = pos[3 * i + a]
            if v < bb[a]:
                bb[a] = v
            if v > bb[3 + a]:
                bb[3 + a] = v
    ext = ((bb[3] - bb[0]) + (bb[4] - bb[1])) + (bb[5] - bb[2])
    sc = dict(b)
    sc.update({"tmat": tmat, "lights": lights, "cdf": cdf, "nl": len(cdf), "larea": acc,
               "eps": ext * 1e-4 if ext > 0.0 else 1e-4})
    return sc


def fnv1a(p):
    h = 14695981039346656037
    for c in p:
        h = ((h ^ c) * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    return "%016x" % h


def main():
    global SC
    a = sys.argv[1:]
    if len(a) >= 3 and a[0] == "build":
        m = load_stl(a[1])
        if m is None:
            sys.exit(2)
        best, b = float("inf"), None
        for _ in range(max(1, int(a[2]))):
            t0 = time.perf_counter()
            b = bvh_build(m[0], m[1])
            best = min(best, (time.perf_counter() - t0) * 1e3)
        bits = struct.unpack("<Q", struct.pack("<d", b["sah"]))[0]
        print("RESULT arm=python build_ms=%.3f nodes=%d leaves=%d depth=%d sah=%.6f sah_bits=%016x" %
              (best, b["nodes"], b["leaves"], b["depth"], b["sah"], bits))
        return
    if len(a) >= 8 and a[0] == "render":
        m = load_stl(a[1])
        if m is None:
            sys.exit(2)
        w, h, spp, maxd, threads = int(a[3]), int(a[4]), int(a[5]), int(a[6]), max(1, int(a[7]))
        t0 = time.perf_counter()
        b = bvh_build(m[0], m[1])
        build_ms = (time.perf_counter() - t0) * 1e3
        SC = scene_setup(m[0], m[1], m[2], b)
        SC.update({"w": w, "h": h, "spp": spp, "maxd": maxd, "seed": 7, "cam": camera(float(w) / float(h))})
        t2 = time.perf_counter()
        if threads <= 1:
            rows = [render_row(y) for y in range(h)]
        else:
            with mp.get_context("fork").Pool(threads) as pool:
                rows = pool.map(render_row, range(h), chunksize=1)
        render_ms = (time.perf_counter() - t2) * 1e3
        out = b"".join(rows)
        with open(a[2], "wb") as f:
            f.write(out)
        print("RESULT arm=python threads=%d build_ms=%.3f render_ms=%.3f fnv=%s" %
              (threads, build_ms, render_ms, fnv1a(out)))
        return
    sys.stderr.write("usage: raytrace_py.py build <mesh.stl> <rounds> | render <scene.stl> <out.rgba> <w> <h> <spp> "
                     "<depth> <threads>\n")
    sys.exit(2)


if __name__ == "__main__":
    main()
