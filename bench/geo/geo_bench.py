#!/usr/bin/env python3
"""bench/geo/geo_bench.py -- CPython arm of the exp.geo cross-language benchmark (see bench/geo/run.aln).

Same data (shared 48-bit LCG), algorithms and RESULT line as bench/geo/geo_bench.c for rtree, hull, pip and wkb
(the Delaunay workload has no Python arm).  Sorting uses CPython's built-in list.sort on (k1, k2, id) tuples: it is
native code, so a pure-Python bucket sort would only slow this arm down.  Pure Python, no third-party modules.
"""
import heapq
import math
import struct
import sys
import time

M48 = (1 << 48) - 1


def lcg(s):
    return (s * 25214903917 + 11) & M48


def u01(s):
    return (s >> 16) / 4294967296.0


def gen_points(n, s):
    out = [0.0] * (2 * n)
    for i in range(2 * n):
        s = lcg(s)
        out[i] = 1000.0 * u01(s)
    return out


# ------------------------------------------------------------------ exact predicates
SPLITTER = 134217729.0


def two_prod(a, b):
    p = a * b
    c = SPLITTER * a
    ah = c - (c - a)
    al = a - ah
    c = SPLITTER * b
    bh = c - (c - b)
    bl = b - bh
    e3 = ((p - ah * bh) - al * bh) - ah * bl
    return p, al * bl - e3


def grow(e, b):
    h = []
    q = b
    for x in e:
        s = q + x
        bv = s - q
        av = s - bv
        t = (q - av) + (x - bv)
        q = s
        if t != 0.0:
            h.append(t)
    if q != 0.0 or not h:
        h.append(q)
    return h


def orient_exact(ax, ay, bx, by, cx, cy):
    h = [0.0]
    for p, q in (two_prod(ax, by), two_prod(-ax, cy), two_prod(-cx, by), two_prod(-ay, bx), two_prod(ay, cx), two_prod(cy, bx)):
        h = grow(h, p)
        h = grow(h, q)
    for x in reversed(h):
        if x != 0.0:
            return 1 if x > 0 else -1
    return 0


def orient(ax, ay, bx, by, cx, cy):
    l = (ax - cx) * (by - cy)
    r = (ay - cy) * (bx - cx)
    det = l - r
    if l > 0.0:
        if r > 0.0:
            b = 3.3306690738754716e-16 * (l + r)
            if det > b:
                return 1
            if det < -b:
                return -1
            return orient_exact(ax, ay, bx, by, cx, cy)
        return 1 if r == r else orient_exact(ax, ay, bx, by, cx, cy)
    if l < 0.0:
        if r < 0.0:
            b = 3.3306690738754716e-16 * -(l + r)
            if det > b:
                return 1
            if det < -b:
                return -1
            return orient_exact(ax, ay, bx, by, cx, cy)
        return -1 if r == r else orient_exact(ax, ay, bx, by, cx, cy)
    if det > 0.0:
        return 1
    if det < 0.0:
        return -1
    return 0 if det == det else orient_exact(ax, ay, bx, by, cx, cy)


# ------------------------------------------------------------------ STR R-tree
def isqrt_ceil(n):
    r = int(math.sqrt(n))
    if r * r < n:
        return r + 1
    if r > 1 and (r - 1) * (r - 1) >= n:
        return r - 1
    return r


def str_order(b, m, f):
    width = isqrt_ceil((m + f - 1) // f) * f
    t = [(0.5 * (b[4 * i] + b[4 * i + 2]), 0.5 * (b[4 * i + 1] + b[4 * i + 3]), i) for i in range(m)]
    t.sort()
    xord = [x[2] for x in t]
    ord_ = []
    for s in range(0, m, width):
        u = [(0.5 * (b[4 * i + 1] + b[4 * i + 3]), 0.5 * (b[4 * i] + b[4 * i + 2]), i) for i in xord[s:s + width]]
        u.sort()
        ord_.extend(x[2] for x in u)
    return ord_


def union_groups(b, m, f):
    out = []
    for lo in range(0, m, f):
        hi = min(lo + f, m)
        x0, y0, x1, y1 = b[4 * lo], b[4 * lo + 1], b[4 * lo + 2], b[4 * lo + 3]
        for i in range(lo + 1, hi):
            o = 4 * i
            if b[o] < x0:
                x0 = b[o]
            if b[o + 1] < y0:
                y0 = b[o + 1]
            if b[o + 2] > x1:
                x1 = b[o + 2]
            if b[o + 3] > y1:
                y1 = b[o + 3]
        out.extend((x0, y0, x1, y1))
    return out


def group_ranges(m, f, base):
    out = []
    for lo in range(0, m, f):
        out.extend((base + lo, base + min(lo + f, m)))
    return out


def rtree_build(boxes, f):
    n = len(boxes) // 4
    ord_ = str_order(boxes, n, f)
    ebox = []
    for k in ord_:
        ebox.extend(boxes[4 * k:4 * k + 4])
    nl = (n + f - 1) // f
    b, c = union_groups(ebox, n, f), group_ranges(n, f, 0)
    nbox, nchild = [], []
    m, base = nl, 0
    while m > 1:
        o = str_order(b, m, f)
        start = len(nbox) // 4
        for i in o:
            nbox.extend(b[4 * i:4 * i + 4])
            nchild.extend((c[2 * i], c[2 * i + 1]))
        b, c = union_groups(nbox[4 * start:], m, f), group_ranges(m, f, base)
        base += m
        m = (m + f - 1) // f
    nbox.extend(b)
    nchild.extend(c)
    return (n, nl, nbox, nchild, ebox, ord_)


def query_bbox(t, x0, y0, x1, y1):
    n, leaves, nbox, nchild, ebox, ids = t
    out = []
    nodes = len(nchild) // 2
    if nodes == 0:
        return out
    root = nodes - 1
    o = 4 * root
    if nbox[o] > x1 or nbox[o + 2] < x0 or nbox[o + 1] > y1 or nbox[o + 3] < y0:
        return out
    stack = [root]
    while stack:
        node = stack.pop()
        lo, hi = nchild[2 * node], nchild[2 * node + 1]
        if node < leaves:
            for k in range(lo, hi):
                o = 4 * k
                if not (ebox[o] > x1 or ebox[o + 2] < x0 or ebox[o + 1] > y1 or ebox[o + 3] < y0):
                    out.append(ids[k])
        else:
            for k in range(lo, hi):
                o = 4 * k
                if not (nbox[o] > x1 or nbox[o + 2] < x0 or nbox[o + 1] > y1 or nbox[o + 3] < y0):
                    stack.append(k)
    return out


def mindist2(b, o, px, py):
    a = b[o] - px
    c = px - b[o + 2]
    d = b[o + 1] - py
    e = py - b[o + 3]
    dx = (a if a > 0 else 0.0) + (c if c > 0 else 0.0)
    dy = (d if d > 0 else 0.0) + (e if e > 0 else 0.0)
    return dx * dx + dy * dy


def knn(t, x, y, k):
    n, leaves, nbox, nchild, ebox, ids = t
    k = min(k, n)
    nodes = len(nchild) // 2
    out = []
    if k <= 0 or nodes == 0:
        return out
    root = nodes - 1
    h = [(mindist2(nbox, 4 * root, x, y), 0, root)]
    while len(out) < k and h:
        d, kind, i = heapq.heappop(h)
        if kind == 1:
            out.append(i)
            continue
        lo, hi = nchild[2 * i], nchild[2 * i + 1]
        if i < leaves:
            for e in range(lo, hi):
                heapq.heappush(h, (mindist2(ebox, 4 * e, x, y), 1, ids[e]))
        else:
            for e in range(lo, hi):
                heapq.heappush(h, (mindist2(nbox, 4 * e, x, y), 0, e))
    return out


def bench_rtree():
    n = 200000
    boxes = [0.0] * (4 * n)
    s = 1
    for i in range(n):
        s1 = lcg(s)
        s2 = lcg(s1)
        s3 = lcg(s2)
        s4 = lcg(s3)
        x, y, w, h = 1000.0 * u01(s1), 1000.0 * u01(s2), 2.0 * u01(s3), 2.0 * u01(s4)
        boxes[4 * i:4 * i + 4] = (x, y, x + w, y + h)
        s = s4
    wq, kq = gen_points(5000, 2), gen_points(2000, 3)
    t0 = time.perf_counter()
    t = rtree_build(boxes, 16)
    t1 = time.perf_counter()
    hits = total = 0
    for q in range(5000):
        x, y = wq[2 * q], wq[2 * q + 1]
        r = query_bbox(t, x, y, x + 10.0, y + 10.0)
        hits += len(r)
        total += sum(r)
    t2 = time.perf_counter()
    kn = 0
    for q in range(2000):
        for i, idv in enumerate(knn(t, kq[2 * q], kq[2 * q + 1], 10)):
            kn += (i + 1) * idv
    t3 = time.perf_counter()
    print("RESULT name=rtree checksum=%d:%d:%d ms=%.3f build_ms=%.3f bbox_ms=%.3f knn_ms=%.3f"
          % (hits, total, kn, (t3 - t0) * 1e3, (t1 - t0) * 1e3, (t2 - t1) * 1e3, (t3 - t2) * 1e3))


# ------------------------------------------------------------------ hull, pip
def bench_hull():
    n = 200000
    c = gen_points(n, 5)
    t0 = time.perf_counter()
    t = [(c[2 * i], c[2 * i + 1], i) for i in range(n)]
    t.sort()
    h = []
    for x, y, p in t:
        while len(h) >= 2:
            a, b = h[-2], h[-1]
            if orient(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], x, y) <= 0:
                h.pop()
            else:
                break
        h.append(p)
    lim = len(h)
    for i in range(n - 2, -1, -1):
        x, y, p = t[i]
        while len(h) > lim:
            a, b = h[-2], h[-1]
            if orient(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], x, y) <= 0:
                h.pop()
            else:
                break
        h.append(p)
    cnt = len(h) - 1
    t1 = time.perf_counter()
    s = sum((i + 1) * h[i] for i in range(cnt))
    print("RESULT name=hull checksum=%d:%d ms=%.3f" % (cnt, s, (t1 - t0) * 1e3))


INF = float("inf")


def is_finite(x):
    return x == x and -INF < x < INF


def between(a, b, p):
    return (not (p < a) and not (p > b)) or (not (p < b) and not (p > a))


def pip_ring(r, n, px, py):
    cnt = 0
    for i in range(n):
        j = 0 if i + 1 == n else i + 1
        ay = r[2 * i + 1]
        by = r[2 * j + 1]
        if ay > py:
            if by > py:
                continue
            up = False
        elif by > py:
            up = True
        elif ay != py:
            continue
        else:
            ax, bx = r[2 * i], r[2 * j]
            if ax == px:
                return -1
            if by == py and is_finite(ax) and is_finite(bx) and between(ax, bx, px):
                return -1
            continue
        ax, bx = r[2 * i], r[2 * j]
        if not (is_finite(ax) and is_finite(ay) and is_finite(bx) and is_finite(by)):
            continue
        o = orient(ax, ay, bx, by, px, py)
        if o == 0:
            if between(ax, bx, px) and between(ay, by, py):
                return -1
            continue
        if (o > 0) if up else (o < 0):
            cnt += 1
    return cnt & 1


def bench_pip():
    ring = [0.0] * 2000
    s = 6
    for i in range(1000):
        s = lcg(s)
        if i < 500:
            ring[2 * i], ring[2 * i + 1] = float(2 * i), 300.0 + 100.0 * u01(s)
        else:
            ring[2 * i], ring[2 * i + 1] = float(999 - 2 * (i - 500)), 600.0 + 100.0 * u01(s)
    q = gen_points(100000, 7)
    t0 = time.perf_counter()
    ins = bnd = total = 0
    for i in range(100000):
        c = pip_ring(ring, 1000, q[2 * i], q[2 * i + 1])
        if c < 0:
            bnd += 1
        elif c == 1:
            ins += 1
            total += i
    t1 = time.perf_counter()
    print("RESULT name=pip checksum=%d:%d:%d ms=%.3f" % (ins, bnd, total, (t1 - t0) * 1e3))


# ------------------------------------------------------------------ WKB polygons
def wkb_decode_polygon(s):
    ln = len(s)
    if ln < 5 or s[0] > 1:
        return None
    be = s[0] == 0
    e = ">" if be else "<"
    (ty,) = struct.unpack_from(e + "I", s, 1)
    srid, ez, em = ty & 0x20000000 != 0, ty & 0x80000000 != 0, ty & 0x40000000 != 0
    base = ty & 0x1FFFFFFF
    iso, dim = base % 1000, base // 1000
    if ez or em:
        layout = -1 if dim > 0 else (1 if ez else 0) + (2 if em else 0)
    else:
        layout = dim if dim <= 3 else -1
    if iso != 3 or layout < 0:
        return None
    pos = 5 + (4 if srid else 0)
    stride = 2 if layout == 0 else 4 if layout == 3 else 3
    if pos + 4 > ln:
        return None
    (nr,) = struct.unpack_from(e + "I", s, pos)
    pos += 4
    if nr > (ln - pos) // 4 or nr > 1048576:
        return None
    rings = []
    coords = 0
    for _ in range(nr):
        if pos + 4 > ln:
            return None
        (np_,) = struct.unpack_from(e + "I", s, pos)
        pos += 4
        if np_ > (ln - pos) // (8 * stride) or coords + np_ > 16777216:
            return None
        lanes = np_ * stride
        v = struct.unpack_from(e + "%dd" % lanes, s, pos)
        for x in v:
            if not is_finite(x):
                return None
        rings.append(v)
        pos += 8 * lanes
        coords += np_
    if pos != ln:
        return None
    return (layout, rings)


def wkb_encode_polygon(p):
    layout, rings = p
    stride = 2 if layout == 0 else 4 if layout == 3 else 3
    parts = [struct.pack("<BII", 1, 3 + 1000 * layout, len(rings))]
    for r in rings:
        parts.append(struct.pack("<I%dd" % len(r), len(r) // stride, *r))
    return b"".join(parts)


def bench_wkb():
    n = 50000
    ws = []
    s = 8
    for j in range(n):
        m = 8 + j % 9
        rings = []
        for r in range(2 if j % 5 == 0 else 1):
            mm = m if r == 0 else 5
            v = [0.0] * (2 * (mm + 1))
            for i in range(mm):
                s = lcg(s)
                v[2 * i] = 1000.0 * u01(s)
                s = lcg(s)
                v[2 * i + 1] = 1000.0 * u01(s)
            v[2 * mm], v[2 * mm + 1] = v[0], v[1]
            rings.append(v)
        ws.append(wkb_encode_polygon((0, rings)))
    t0 = time.perf_counter()
    os_ = []
    for w in ws:
        p = wkb_decode_polygon(w)
        if p is None:
            raise SystemExit("decode failed")
        os_.append(wkb_encode_polygon(p))
    t1 = time.perf_counter()
    eq = sum(1 for a, b in zip(os_, ws) if a == b)
    nbytes = sum(len(a) for a in os_)
    print("RESULT name=wkb checksum=%d:%d ms=%.3f" % (eq, nbytes, (t1 - t0) * 1e3))


if __name__ == "__main__":
    table = {"rtree": bench_rtree, "hull": bench_hull, "pip": bench_pip, "wkb": bench_wkb}
    w = sys.argv[1] if len(sys.argv) > 1 else ""
    if w not in table:
        sys.stderr.write("usage: geo_bench.py <rtree|hull|pip|wkb>\n")
        sys.exit(2)
    table[w]()
