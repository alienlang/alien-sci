"""Head-to-head Python/NumPy baseline implementing the same STR R-Tree, k-NN, and planar overlay pipeline:
  1. Bulk-loaded flat SoA STR R-Tree (fanout 16) + 2,000 box overlap queries
  2. Best-first priority-queue exact 10-NN on the 50,000-box STR R-Tree
  3. 2D polygon boolean overlay (union + intersection + difference) on 200 64-vertex gear pairs
Note: uses fast binary64 orientation without input/output validation (Alien arm runs full validated API).
"""
import heapq
import math
import sys
import time
import numpy as np


def isqrt_ceil(n: int) -> int:
    if n <= 1:
        return n
    s = math.isqrt(n)
    return s if s * s == n else s + 1


def build_rtree(boxes: np.ndarray):
    M = 16
    n = boxes.shape[0]
    cx = boxes[:, 0] + 0.5 * (boxes[:, 2] - boxes[:, 0])
    cy = boxes[:, 1] + 0.5 * (boxes[:, 3] - boxes[:, 1])
    leaf_cnt = (n + M - 1) // M
    slice_sz = isqrt_ceil(leaf_cnt) * M

    # Exact STR grouping by (cx, id) then per-slice (cy, id) using vectorized NumPy lexsort.
    idx = np.arange(n, dtype=np.int32)
    perm = np.lexsort((idx, cx)).astype(np.int32)
    for lo in range(0, n, slice_sz):
        hi = min(lo + slice_sz, n)
        sl = perm[lo:hi]
        order = np.lexsort((sl, cy[sl]))
        perm[lo:hi] = sl[order]

    ib = boxes[perm]
    ix0 = np.ascontiguousarray(ib[:, 0])
    iy0 = np.ascontiguousarray(ib[:, 1])
    ix1 = np.ascontiguousarray(ib[:, 2])
    iy1 = np.ascontiguousarray(ib[:, 3])

    # Build level 0 leaves
    n_x0_list, n_y0_list, n_x1_list, n_y1_list = [], [], [], []
    n_st_list, n_en_list, n_lv_list = [], [], []

    # Pad to multiple of M for fast vectorized leaf bbox reduction
    c_x0 = np.empty(leaf_cnt, dtype=np.float64)
    c_y0 = np.empty(leaf_cnt, dtype=np.float64)
    c_x1 = np.empty(leaf_cnt, dtype=np.float64)
    c_y1 = np.empty(leaf_cnt, dtype=np.float64)
    full = (n // M) * M
    if full > 0:
        nf = full // M
        c_x0[:nf] = ix0[:full].reshape(nf, M).min(axis=1)
        c_y0[:nf] = iy0[:full].reshape(nf, M).min(axis=1)
        c_x1[:nf] = ix1[:full].reshape(nf, M).max(axis=1)
        c_y1[:nf] = iy1[:full].reshape(nf, M).max(axis=1)
    if full < n:
        c_x0[-1] = ix0[full:].min()
        c_y0[-1] = iy0[full:].min()
        c_x1[-1] = ix1[full:].max()
        c_y1[-1] = iy1[full:].max()
    c_st = np.arange(0, n, M, dtype=np.int32)
    c_en = np.minimum(c_st + M, n).astype(np.int32)
    c_lv = np.zeros(leaf_cnt, dtype=np.int32)

    base = 0
    lvl = 1
    while True:
        cnt = len(c_x0)
        if cnt <= 1:
            n_x0_list.append(c_x0); n_y0_list.append(c_y0)
            n_x1_list.append(c_x1); n_y1_list.append(c_y1)
            n_st_list.append(c_st); n_en_list.append(c_en); n_lv_list.append(c_lv)
            root = base
            break
        next_cnt = (cnt + M - 1) // M
        if cnt > M:
            lkx = c_x0 + 0.5 * (c_x1 - c_x0)
            lky = c_y0 + 0.5 * (c_y1 - c_y0)
            lidx = np.arange(cnt, dtype=np.int32)
            pm = np.lexsort((lidx, lkx)).astype(np.int32)
            ssz = isqrt_ceil(next_cnt) * M
            for lo in range(0, cnt, ssz):
                hi = min(lo + ssz, cnt)
                sl = pm[lo:hi]
                pm[lo:hi] = sl[np.lexsort((sl, lky[sl]))]
            c_x0, c_y0, c_x1, c_y1 = c_x0[pm], c_y0[pm], c_x1[pm], c_y1[pm]
            c_st, c_en, c_lv = c_st[pm], c_en[pm], c_lv[pm]
        n_x0_list.append(c_x0); n_y0_list.append(c_y0)
        n_x1_list.append(c_x1); n_y1_list.append(c_y1)
        n_st_list.append(c_st); n_en_list.append(c_en); n_lv_list.append(c_lv)

        p_x0 = np.empty(next_cnt, dtype=np.float64)
        p_y0 = np.empty(next_cnt, dtype=np.float64)
        p_x1 = np.empty(next_cnt, dtype=np.float64)
        p_y1 = np.empty(next_cnt, dtype=np.float64)
        pfull = (cnt // M) * M
        if pfull > 0:
            nf = pfull // M
            p_x0[:nf] = c_x0[:pfull].reshape(nf, M).min(axis=1)
            p_y0[:nf] = c_y0[:pfull].reshape(nf, M).min(axis=1)
            p_x1[:nf] = c_x1[:pfull].reshape(nf, M).max(axis=1)
            p_y1[:nf] = c_y1[:pfull].reshape(nf, M).max(axis=1)
        if pfull < cnt:
            p_x0[-1] = c_x0[pfull:].min()
            p_y0[-1] = c_y0[pfull:].min()
            p_x1[-1] = c_x1[pfull:].max()
            p_y1[-1] = c_y1[pfull:].max()
        p_st = base + np.arange(0, cnt, M, dtype=np.int32)
        p_en = base + np.minimum(np.arange(0, cnt, M, dtype=np.int32) + M, cnt)
        p_lv = np.full(next_cnt, lvl, dtype=np.int32)
        base += cnt
        c_x0, c_y0, c_x1, c_y1, c_st, c_en, c_lv = p_x0, p_y0, p_x1, p_y1, p_st, p_en, p_lv
        lvl += 1

    nx0 = np.concatenate(n_x0_list); ny0 = np.concatenate(n_y0_list)
    nx1 = np.concatenate(n_x1_list); ny1 = np.concatenate(n_y1_list)
    nst = np.concatenate(n_st_list); nen = np.concatenate(n_en_list); nlv = np.concatenate(n_lv_list)
    return (ix0.tolist(), iy0.tolist(), ix1.tolist(), iy1.tolist(), perm.tolist(),
            nx0.tolist(), ny0.tolist(), nx1.tolist(), ny1.tolist(),
            nst.tolist(), nen.tolist(), nlv.tolist(), root)


def query_box(tr, qx0: float, qy0: float, qx1: float, qy1: float):
    ix0, iy0, ix1, iy1, ids, nx0, ny0, nx1, ny1, nst, nen, nlv, root = tr
    if nx0[root] > qx1 or nx1[root] < qx0 or ny0[root] > qy1 or ny1[root] < qy0:
        return []
    stk = [root]
    out = []
    while stk:
        u = stk.pop()
        st, en, lv = nst[u], nen[u], nlv[u]
        if lv == 0:
            for i in range(st, en):
                if ix0[i] <= qx1 and ix1[i] >= qx0 and iy0[i] <= qy1 and iy1[i] >= qy0:
                    out.append(ids[i])
        else:
            for i in range(st, en):
                if nx0[i] <= qx1 and nx1[i] >= qx0 and ny0[i] <= qy1 and ny1[i] >= qy0:
                    stk.append(i)
    out.sort()
    return out


def knn(tr, qx: float, qy: float, k: int):
    ix0, iy0, ix1, iy1, ids, nx0, ny0, nx1, ny1, nst, nen, nlv, root = tr
    sqrt = math.sqrt
    heappush = heapq.heappush
    heappop = heapq.heappop
    dx = (nx0[root] - qx) if qx < nx0[root] else ((qx - nx1[root]) if qx > nx1[root] else 0.0)
    dy = (ny0[root] - qy) if qy < ny0[root] else ((qy - ny1[root]) if qy > ny1[root] else 0.0)
    h = [(sqrt(dx * dx + dy * dy), -1 - root)]
    out_ids = []
    out_ds = []
    while len(out_ids) < k and h:
        d, tag = heappop(h)
        if tag >= 0:
            out_ids.append(tag)
            out_ds.append(d)
        else:
            u = -1 - tag
            st, en, lv = nst[u], nen[u], nlv[u]
            if lv == 0:
                for i in range(st, en):
                    x0, x1 = ix0[i], ix1[i]
                    y0, y1 = iy0[i], iy1[i]
                    dx = (x0 - qx) if qx < x0 else ((qx - x1) if qx > x1 else 0.0)
                    dy = (y0 - qy) if qy < y0 else ((qy - y1) if qy > y1 else 0.0)
                    heappush(h, (sqrt(dx * dx + dy * dy), ids[i]))
            else:
                for i in range(st, en):
                    x0, x1 = nx0[i], nx1[i]
                    y0, y1 = ny0[i], ny1[i]
                    dx = (x0 - qx) if qx < x0 else ((qx - x1) if qx > x1 else 0.0)
                    dy = (y0 - qy) if qy < y0 else ((qy - y1) if qy > y1 else 0.0)
                    heappush(h, (sqrt(dx * dx + dy * dy), -1 - i))
    return out_ids, out_ds


def orient2d(ax, ay, bx, by, cx, cy):
    if (ax == cx and ay == cy) or (bx == cx and by == cy):
        return 0
    d = (ax - cx) * (by - cy) - (ay - cy) * (bx - cx)
    return 1 if d > 0.0 else (-1 if d < 0.0 else 0)


def pt_on_seg(ax, ay, bx, by, px, py):
    if (px == ax and py == ay) or (px == bx and py == by):
        return False
    return (min(ax, bx) <= px <= max(ax, bx) and min(ay, by) <= py <= max(ay, by)
            and orient2d(ax, ay, bx, by, px, py) == 0)


def poly_bool_pair(ca, cb, op: int):
    na = len(ca) // 2
    nb = len(cb) // 2
    E = na + nb
    ax = [0.0] * E; ay = [0.0] * E; bx = [0.0] * E; by = [0.0] * E
    xmins = [0.0] * E; ymins = [0.0] * E; epoly = [0] * E
    for i in range(na):
        j = 0 if i + 1 == na else i + 1
        ax[i], ay[i] = ca[2 * i], ca[2 * i + 1]
        bx[i], by[i] = ca[2 * j], ca[2 * j + 1]
        xmins[i] = ax[i] if ax[i] < bx[i] else bx[i]
        ymins[i] = ay[i] if ay[i] < by[i] else by[i]
    for i in range(nb):
        j = 0 if i + 1 == nb else i + 1
        e = na + i
        ax[e], ay[e] = cb[2 * i], cb[2 * i + 1]
        bx[e], by[e] = cb[2 * j], cb[2 * j + 1]
        xmins[e] = ax[e] if ax[e] < bx[e] else bx[e]
        ymins[e] = ay[e] if ay[e] < by[e] else by[e]
        epoly[e] = 1
    ordx = sorted(range(E), key=lambda k: (xmins[k], k))
    ordy = sorted(range(E), key=lambda k: (ymins[k], k))
    pmaxx = [0.0] * E; pmaxy = [0.0] * E
    curx = -1e300; cury = -1e300
    for i in range(E):
        e = ordx[i]; mx = ax[e] if ax[e] > bx[e] else bx[e]
        if i == 0 or mx > curx: curx = mx
        pmaxx[i] = curx
        ey = ordy[i]; my = ay[ey] if ay[ey] > by[ey] else by[ey]
        if i == 0 or my > cury: cury = my
        pmaxy[i] = cury

    pairs = []
    ncross = 0
    for si in range(E):
        e = ordx[si]
        axe, aye, bxe, bye = ax[e], ay[e], bx[e], by[e]
        exmax = axe if axe > bxe else bxe
        eymin = aye if aye < bye else bye
        eymax = aye if aye > bye else bye
        pe = epoly[e]
        for sj in range(si + 1, E):
            f = ordx[sj]
            if xmins[f] > exmax:
                break
            if epoly[f] == pe:
                continue
            ayf, byf = ay[f], by[f]
            if ymins[f] > eymax or (ayf if ayf > byf else byf) < eymin:
                continue
            axf, bxf = ax[f], bx[f]
            o1 = orient2d(axe, aye, bxe, bye, axf, ayf)
            o2 = orient2d(axe, aye, bxe, bye, bxf, byf)
            o3 = orient2d(axf, ayf, bxf, byf, axe, aye)
            o4 = orient2d(axf, ayf, bxf, byf, bxe, bye)
            if o1 * o2 < 0 and o3 * o4 < 0:
                pairs.append((e, f))
                ncross += 1
            elif ((o1 == 0 and pt_on_seg(axe, aye, bxe, bye, axf, ayf)) or
                  (o2 == 0 and pt_on_seg(axe, aye, bxe, bye, bxf, byf)) or
                  (o3 == 0 and pt_on_seg(axf, ayf, bxf, byf, axe, aye)) or
                  (o4 == 0 and pt_on_seg(axf, ayf, bxf, byf, bxe, bye))):
                pairs.append((e, -1 - f))

    V = 2 * E + ncross
    vx = [0.0] * V; vy = [0.0] * V
    for i in range(E):
        vx[2 * i], vy[2 * i] = ax[i], ay[i]
        vx[2 * i + 1], vy[2 * i + 1] = bx[i], by[i]
    esplits = [[2 * i, 2 * i + 1] for i in range(E)]
    vid = 2 * E
    for e, fraw in pairs:
        if fraw >= 0:
            f = fraw
            dx1, dy1 = bx[e] - ax[e], by[e] - ay[e]
            dx2, dy2 = bx[f] - ax[f], by[f] - ay[f]
            det = dx1 * dy2 - dy1 * dx2
            te = ((ax[f] - ax[e]) * dy2 - (ay[f] - ay[e]) * dx2) / det
            if te < 0.0: te = 0.0
            elif te > 1.0: te = 1.0
            ix = ax[e] if ax[e] == bx[e] else (ax[f] if ax[f] == bx[f] else ax[e] + te * dx1)
            iy = ay[e] if ay[e] == by[e] else (ay[f] if ay[f] == by[f] else ay[e] + te * dy1)
            vx[vid] = 0.0 if ix == 0.0 else ix
            vy[vid] = 0.0 if iy == 0.0 else iy
            esplits[e].append(vid); esplits[f].append(vid)
            vid += 1
        else:
            f = -1 - fraw
            if pt_on_seg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f]): esplits[e].append(2 * f)
            if pt_on_seg(ax[e], ay[e], bx[e], by[e], bx[f], by[f]): esplits[e].append(2 * f + 1)
            if pt_on_seg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e]): esplits[f].append(2 * e)
            if pt_on_seg(ax[f], ay[f], bx[f], by[f], bx[e], by[e]): esplits[f].append(2 * e + 1)

    vord = sorted(range(V), key=lambda k: (vx[k], k))
    uf = list(range(V))
    def find(x):
        while uf[x] != x:
            uf[x] = uf[uf[x]]
            x = uf[x]
        return x
    for i in range(V):
        va = vord[i]; x = vx[va]; y = vy[va]
        tx = 1.0e-12 * max(1.0, abs(x)); ty = 1.0e-12 * max(1.0, abs(y))
        for j in range(i + 1, V):
            vb = vord[j]
            if vx[vb] - x > tx:
                break
            if abs(vy[vb] - y) <= ty:
                ra, rb = find(va), find(vb)
                if ra != rb:
                    if ra < rb: uf[rb] = ra
                    else: uf[ra] = rb
    for i in range(V):
        uf[i] = find(i)

    seg_map = {}
    for e in range(E):
        pts = [uf[v] for v in esplits[e]]
        fwd = ax[e] < bx[e] or (ax[e] == bx[e] and ay[e] < by[e])
        pts.sort(key=lambda v: (vx[v], vy[v]), reverse=not fwd)
        pe = epoly[e]
        for i in range(len(pts) - 1):
            u, v = pts[i], pts[i + 1]
            if u == v:
                continue
            lt = vx[u] < vx[v] or (vx[u] == vx[v] and vy[u] < vy[v])
            cu, cv, d = (u, v, 1) if lt else (v, u, -1)
            key = (cu, cv)
            prev = seg_map.get(key)
            if prev is None:
                seg_map[key] = [d if pe == 0 else 0, d if pe == 1 else 0, e]
            else:
                if pe == 0: prev[0] += d
                else: prev[1] += d

    oute = []
    xmin_ord = [xmins[k] for k in ordx]
    ymin_ord = [ymins[k] for k in ordy]
    import bisect
    for (cu, cv), (dA, dB, oe) in seg_map.items():
        if dA == 0 and dB == 0:
            continue
        ux, uy, wx, wy = vx[cu], vy[cu], vx[cv], vy[cv]
        mx, my = ux + 0.5 * (wx - ux), uy + 0.5 * (wy - uy)
        if ux == wx:
            hi = bisect.bisect_right(ymin_ord, my + 1.0e-12)
            wAL = 0; wBL = 0
            for k in range(hi - 1, -1, -1):
                if pmaxy[k] <= my - 1.0e-12:
                    break
                f = ordy[k]
                if f == oe: continue
                up = ay[f] < by[f]
                ly, uy0 = (ay[f], by[f]) if up else (by[f], ay[f])
                if ly == uy0 or my < ly or my >= uy0: continue
                lx, ux0 = (ax[f], bx[f]) if up else (bx[f], ax[f])
                if orient2d(lx, ly, ux0, uy0, mx, my) < 0:
                    dw = -1 if up else 1
                    if epoly[f] == 0: wAL += dw
                    else: wBL += dw
            wAR, wBR = wAL - dA, wBL - dB
        else:
            hi = bisect.bisect_right(xmin_ord, mx + 1.0e-12)
            wAR = 0; wBR = 0
            for k in range(hi - 1, -1, -1):
                if pmaxx[k] <= mx - 1.0e-12:
                    break
                f = ordx[k]
                if f == oe: continue
                l2r = ax[f] < bx[f]
                lx, rx = (ax[f], bx[f]) if l2r else (bx[f], ax[f])
                if lx == rx or mx < lx or mx >= rx: continue
                ly, ry = (ay[f], by[f]) if l2r else (by[f], ay[f])
                if (ly if ly < ry else ry) > my: continue
                if (ly if ly > ry else ry) < my or orient2d(lx, ly, rx, ry, mx, my) > 0:
                    dw = 1 if l2r else -1
                    if epoly[f] == 0: wAR += dw
                    else: wBR += dw
            wAL, wBL = wAR + dA, wBR + dB
        inAL, inBL, inAR, inBR = wAL != 0, wBL != 0, wAR != 0, wBR != 0
        if op == 0:
            outL, outR = (inAL or inBL), (inAR or inBR)
        elif op == 1:
            outL, outR = (inAL and inBL), (inAR and inBR)
        else:
            outL, outR = (inAL and not inBL), (inAR and not inBR)
        if outL and not outR: oute.append((cu, cv))
        elif not outL and outR: oute.append((cv, cu))

    ocnt = len(oute)
    if ocnt == 0:
        return 0, 0.0
    adj = {}
    for idx, (u, _) in enumerate(oute):
        adj.setdefault(u, []).append(idx)
    def ang_key(v, dst):
        dx = vx[dst] - vx[v]; dy = vy[dst] - vy[v]
        return math.atan2(dy, dx)
    for v, lst in adj.items():
        if len(lst) > 1:
            lst.sort(key=lambda e: ang_key(v, oute[e][1]))
    used = [False] * ocnt
    instk = {}
    rings = 0
    area = 0.0
    for e0 in range(ocnt):
        if used[e0]:
            continue
        u0 = oute[e0][0]
        stk = [u0]; sprev = [0]; instk.clear(); instk[u0] = 0
        cur_e = e0
        while cur_e >= 0:
            u, v = oute[cur_e]
            used[cur_e] = True
            pos = instk.get(v, -1)
            if pos >= 0:
                cnt = len(stk) - pos
                if cnt >= 3:
                    x0, y0 = vx[stk[pos]], vy[stk[pos]]
                    acc = 0.0
                    for k in range(cnt):
                        v1 = stk[pos + k]; v2 = stk[pos + (0 if k + 1 == cnt else k + 1)]
                        acc += (vx[v1] - x0) * (vy[v2] - y0) - (vx[v2] - x0) * (vy[v1] - y0)
                    a = 0.5 * acc
                    if a != 0.0:
                        rings += 1; area += a
                if pos == 0:
                    break
                for k in range(pos + 1, len(stk)):
                    instk.pop(stk[k], None)
                del stk[pos + 1:]
                del sprev[pos + 1:]
                u = sprev[pos]
            else:
                instk[v] = len(stk)
                stk.append(v); sprev.append(u)
            lst = adj.get(v, ())
            deg = len(lst)
            cur_e = -1
            if deg == 1:
                if not used[lst[0]]: cur_e = lst[0]
            elif deg > 1:
                bu = ang_key(v, u)
                bpos = 0
                while bpos < deg and ang_key(v, oute[lst[bpos]][1]) <= bu:
                    bpos += 1
                idx = deg - 1 if bpos == 0 else bpos - 1
                for _ in range(deg):
                    cand = lst[idx]
                    if not used[cand]:
                        cur_e = cand; break
                    idx = deg - 1 if idx == 0 else idx - 1
    return rings, area


def main():
    data = np.fromfile(sys.argv[1], dtype='<f8')
    boxes = data[:200000].reshape(50000, 4)
    qboxes = data[200000:208000].reshape(2000, 4).tolist()
    qpts = data[208000:212000].reshape(2000, 2).tolist()
    gears_arr = data[212000:263200].reshape(200, 2, 128).tolist()

    t0 = time.perf_counter_ns()
    tr = build_rtree(boxes)
    bhits = 0
    bhash = 0
    for q in range(2000):
        qb = qboxes[q]
        res = query_box(tr, qb[0], qb[1], qb[2], qb[3])
        bhits += len(res)
        qterm = (q + 1) * 17
        for rid in res:
            bhash = (bhash * 131 + qterm + rid) & 2147483647
    t1 = time.perf_counter_ns()

    khash = 0
    kdsum = 0.0
    for q in range(2000):
        qp = qpts[q]
        ids, ds = knn(tr, qp[0], qp[1], 10)
        for rid, d in zip(ids, ds):
            khash = (khash * 131 + 1 + rid) & 2147483647
            kdsum += d
    t2 = time.perf_counter_ns()

    brings = 0
    basum = 0.0
    for i in range(200):
        ca, cb = gears_arr[i][0], gears_arr[i][1]
        ru, au = poly_bool_pair(ca, cb, 0)
        ri, ai = poly_bool_pair(ca, cb, 1)
        rd, ad = poly_bool_pair(ca, cb, 2)
        brings += ru + ri + rd
        basum += au + ai + ad
    t3 = time.perf_counter_ns()

    kq = int(kdsum * 10000.0 + 0.5)
    bq = int(basum * 10000.0 + 0.5)
    print(f"{t1 - t0} {t2 - t1} {t3 - t2} {bhits}:{bhash} {khash}:{kq} {brings}:{bq}")


if __name__ == "__main__":
    main()
