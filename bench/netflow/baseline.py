"""Python/NumPy benchmark baseline for exact network flows & matching.
Uses the same contiguous CSR/array core algorithms as exp.netflow_* (verifying Dinic min-cut,
Min-Cost complementary slackness, JV duals, and HK Konig cover; omitting input validation and
Blossom Tutte-Berge certification).
"""
import sys
import time
import numpy as np


class Lcg:
    __slots__ = ("s",)
    def __init__(self, seed):
        self.s = seed & 0x7FFFFFFF
    def next(self):
        self.s = (self.s * 1664525 + 1013904223) & 0x7FFFFFFF
        return self.s
    def rng(self, lo, hi):
        return lo + ((self.next() >> 15) % (hi - lo + 1))


def solve_dinic(n, u, v, cap, src, sink):
    m = len(u)
    arcs = 2 * m
    deg = [0] * n
    for i in range(m):
        deg[u[i]] += 1
        deg[v[i]] += 1
    head = [0] * (n + 1)
    cur = [0] * n
    off = 0
    for i in range(n):
        head[i] = off
        cur[i] = off
        off += deg[i]
    head[n] = off
    to = [0] * arcs
    rev = [0] * arcs
    fwd = [0] * m
    rem = [0] * arcs
    for i in range(m):
        a = u[i]
        b = v[i]
        pa = cur[a]; cur[a] = pa + 1
        pb = cur[b]; cur[b] = pb + 1
        to[pa] = b; to[pb] = a
        rev[pa] = pb; rev[pb] = pa
        fwd[i] = pa; rem[pa] = cap[i]

    q = [0] * n
    stk_v = [0] * n
    stk_a = [0] * n
    flow = 0
    INF = 1 << 60
    while True:
        level = [-1] * n
        level[src] = 0
        q[0] = src
        qh = 0; qt = 1
        while qh < qt:
            x = q[qh]; qh += 1
            nl = level[x] + 1
            for a in range(head[x], head[x + 1]):
                if rem[a] > 0:
                    w = to[a]
                    if level[w] < 0:
                        level[w] = nl
                        q[qt] = w; qt += 1
        if level[sink] < 0:
            break
        cur = head[:n]
        stk_v[0] = src
        depth = 0
        while True:
            x = stk_v[depth]
            if x == sink:
                pushed = INF
                for k in range(depth):
                    c = rem[stk_a[k]]
                    if c < pushed:
                        pushed = c
                ret = -1
                for k in range(depth):
                    a = stk_a[k]
                    rem[a] -= pushed
                    rem[rev[a]] += pushed
                    if ret < 0 and rem[a] == 0:
                        ret = k
                flow += pushed
                depth = ret
                cur[stk_v[ret]] += 1
                continue
            end = head[x + 1]
            nl = level[x] + 1
            a = cur[x]
            while a < end and not (rem[a] > 0 and level[to[a]] == nl):
                a += 1
            if a < end:
                cur[x] = a
                stk_a[depth] = a
                depth += 1
                stk_v[depth] = to[a]
            else:
                cur[x] = end
                level[x] = -1
                if depth == 0:
                    break
                depth -= 1
                cur[stk_v[depth]] += 1

    cut_cap = 0
    for i in range(m):
        if level[u[i]] >= 0 and level[v[i]] < 0:
            cut_cap += cap[i]
    assert cut_cap == flow
    return flow


def solve_mincost(n, u, v, cap, ec, src, sink):
    INF = 288230376151711744
    m = len(u)
    arcs = 2 * m
    deg = [0] * n
    has_neg = False
    for i in range(m):
        deg[u[i]] += 1
        deg[v[i]] += 1
        if cap[i] > 0 and ec[i] < 0:
            has_neg = True
    head = [0] * (n + 1)
    cur = [0] * n
    off = 0
    for i in range(n):
        head[i] = off; cur[i] = off; off += deg[i]
    head[n] = off
    to = [0] * arcs; rev = [0] * arcs; fwd = [0] * m
    rem = [0] * arcs; ac = [0] * arcs
    for i in range(m):
        a = u[i]; b = v[i]
        pa = cur[a]; cur[a] = pa + 1
        pb = cur[b]; cur[b] = pb + 1
        to[pa] = b; to[pb] = a; rev[pa] = pb; rev[pb] = pa
        fwd[i] = pa; rem[pa] = cap[i]; ac[pa] = ec[i]; ac[pb] = -ec[i]

    pi = [0] * n
    hv = [0] * n; hd = [0] * n; hp = [0] * n; spfa_len = [0] * n
    if has_neg:
        qh = 0; qcnt = n
        for i in range(n):
            hv[i] = i; hp[i] = 1
        while qcnt > 0:
            x = hv[qh]; qh += 1
            if qh == n:
                qh = 0
            qcnt -= 1; hp[x] = 0
            px = pi[x]; lx = spfa_len[x]
            for a in range(head[x], head[x + 1]):
                if rem[a] > 0:
                    w = to[a]
                    cand = px + ac[a]
                    if cand < pi[w]:
                        pi[w] = cand
                        spfa_len[w] = lx + 1
                        assert spfa_len[w] < n
                        if hp[w] == 0:
                            slot = qh + qcnt
                            if slot >= n:
                                slot -= n
                            hv[slot] = w; qcnt += 1; hp[w] = 1

    flow = 0
    while True:
        dist = [INF] * n
        prev_arc = [-1] * n
        hp = [-1] * n
        dist[src] = 0; hv[0] = src; hd[0] = 0; hp[src] = 0
        hsz = 1
        while hsz > 0:
            x = hv[0]
            if x == sink:
                break
            key = hd[0] + pi[x]
            hsz -= 1; hp[x] = -2
            if hsz > 0:
                lv = hv[hsz]; ld = hd[hsz]
                k = 0
                while True:
                    l = (k << 1) + 1
                    if l >= hsz:
                        break
                    r = l + 1
                    ci = r if (r < hsz and (hd[r] < hd[l] or (hd[r] == hd[l] and hv[r] < hv[l]))) else l
                    if hd[ci] < ld or (hd[ci] == ld and hv[ci] < lv):
                        hv[k] = hv[ci]; hd[k] = hd[ci]; hp[hv[ci]] = k; k = ci
                    else:
                        break
                hv[k] = lv; hd[k] = ld; hp[lv] = k
            for a in range(head[x], head[x + 1]):
                if rem[a] > 0:
                    w = to[a]; pos = hp[w]
                    if pos >= -1:
                        cand = key + ac[a] - pi[w]
                        if cand < dist[w]:
                            dist[w] = cand; prev_arc[w] = a
                            if pos < 0:
                                k = hsz; hsz += 1
                            else:
                                k = pos
                            while k > 0:
                                par = (k - 1) >> 1
                                if cand < hd[par] or (cand == hd[par] and w < hv[par]):
                                    hv[k] = hv[par]; hd[k] = hd[par]; hp[hv[par]] = k; k = par
                                else:
                                    break
                            hv[k] = w; hd[k] = cand; hp[w] = k
        if dist[sink] >= INF:
            break
        dt = dist[sink]
        for i in range(n):
            if dist[i] < dt:
                pi[i] += dist[i] - dt
        delta = INF
        x = sink
        while x != src:
            a = prev_arc[x]
            if rem[a] < delta:
                delta = rem[a]
            x = to[rev[a]]
        x = sink
        while x != src:
            a = prev_arc[x]
            rem[a] -= delta; rem[rev[a]] += delta
            x = to[rev[a]]
        flow += delta

    tot_cost = 0
    for i in range(m):
        f = rem[rev[fwd[i]]]
        tot_cost += f * ec[i]
        rc = ec[i] + pi[u[i]] - pi[v[i]]
        assert not (f < cap[i] and rc < 0)
        assert not (f > 0 and rc > 0)
    return flow * 1000000000 + tot_cost


def solve_jv(n, costs_np):
    # Vectorized NumPy Crouse / Jonker-Volgenant shortest augmenting path (apples-to-apples algorithm).
    INF = 288230376151711744
    u = np.zeros(n, dtype=np.int64)
    v = np.zeros(n, dtype=np.int64)
    c4r = np.full(n, -1, dtype=np.int32)
    r4c = np.full(n, -1, dtype=np.int32)
    path = np.zeros(n, dtype=np.int32)
    base_rem = np.arange(n - 1, -1, -1, dtype=np.int32)

    for cur_row in range(n):
        spc = np.full(n, INF, dtype=np.int64)
        rem = base_rem.copy()
        nrem = n
        vr = []
        vc = []
        i = cur_row
        min_val = 0
        sink = -1
        while sink < 0:
            vr.append(i)
            active = rem[:nrem]
            r = min_val + costs_np[i, active] - u[i] - v[active]
            imp = r < spc[active]
            if np.any(imp):
                upd = active[imp]
                spc[upd] = r[imp]
                path[upd] = i
            cur_s = spc[active]
            lowest = int(cur_s.min())
            ties = np.flatnonzero(cur_s == lowest)
            bidx = int(ties[0])
            if len(ties) > 1:
                unass = ties[r4c[active[ties]] < 0]
                if len(unass) > 0:
                    bidx = int(unass[0])
            min_val = lowest
            j = int(rem[bidx])
            nrem -= 1
            rem[bidx] = rem[nrem]
            vc.append(j)
            if r4c[j] < 0:
                sink = j
            else:
                i = int(r4c[j])
        u[cur_row] += min_val
        if len(vr) > 1:
            vr_arr = np.array(vr[1:], dtype=np.int32)
            u[vr_arr] += min_val - spc[c4r[vr_arr]]
        vc_arr = np.array(vc, dtype=np.int32)
        v[vc_arr] -= min_val - spc[vc_arr]
        j = sink
        while True:
            r = int(path[j])
            prev_j = int(c4r[r])
            r4c[j] = r
            c4r[r] = j
            if r == cur_row:
                break
            j = prev_j

    tot = int(costs_np[np.arange(n), c4r].sum())
    assert tot == int(u.sum() + v.sum())
    assert bool(np.all(u[:, None] + v[None, :] <= costs_np))
    return tot


def solve_hk(nl, nr, u, v):
    m = len(u)
    deg = [0] * nl
    for i in range(m):
        deg[u[i]] += 1
    head = [0] * (nl + 1)
    cur = [0] * nl
    off = 0
    for i in range(nl):
        head[i] = off; cur[i] = off; off += deg[i]
    head[nl] = off
    to = [0] * m
    for i in range(m):
        a = u[i]; to[cur[a]] = v[i]; cur[a] += 1
    lm = [-1] * nl; rm = [-1] * nr
    for i in range(m):
        a = u[i]; b = v[i]
        if lm[a] < 0 and rm[b] < 0:
            lm[a] = b; rm[b] = a
    q = [0] * nl; stk_u = [0] * nl; stk_v = [0] * nl
    while True:
        dist = [-1] * nl
        qh = 0; qt = 0; fd = -1
        for i in range(nl):
            if lm[i] < 0:
                dist[i] = 0; q[qt] = i; qt += 1
        while qh < qt:
            x = q[qh]; qh += 1; dx = dist[x]
            if fd >= 0 and dx >= fd:
                continue
            nd = dx + 1
            for a in range(head[x], head[x + 1]):
                w = to[a]; mw = rm[w]
                if mw < 0:
                    if fd < 0:
                        fd = nd
                elif dist[mw] < 0:
                    dist[mw] = nd; q[qt] = mw; qt += 1
        if fd < 0:
            break
        cur = head[:nl]
        for root in range(nl):
            if lm[root] >= 0:
                continue
            stk_u[0] = root; depth = 0
            while True:
                x = stk_u[depth]; dx = dist[x]; a = cur[x]; end = head[x + 1]
                if a == end:
                    dist[x] = -1
                    if depth == 0:
                        break
                    depth -= 1
                    continue
                cur[x] = a + 1
                w = to[a]; mw = rm[w]
                if mw < 0 and dx + 1 == fd:
                    stk_v[depth] = w
                    for k in range(depth + 1):
                        lm[stk_u[k]] = stk_v[k]; rm[stk_v[k]] = stk_u[k]
                    break
                elif mw >= 0 and dist[mw] == dx + 1:
                    stk_v[depth] = w; depth += 1; stk_u[depth] = mw
    sz = sum(1 for x in lm if x >= 0)
    vc = sum(1 for d in dist if d < 0) + sum(1 for r in rm if r >= 0 and dist[r] >= 0)
    assert sz == vc
    return sz


def solve_blossom(n, u, v):
    m = len(u)
    deg = [0] * n
    for i in range(m):
        deg[u[i]] += 1; deg[v[i]] += 1
    head = [0] * (n + 1); cur = [0] * n
    off = 0
    for i in range(n):
        head[i] = off; cur[i] = off; off += deg[i]
    head[n] = off
    to = [0] * (2 * m)
    for i in range(m):
        a = u[i]; b = v[i]
        to[cur[a]] = b; cur[a] += 1
        to[cur[b]] = a; cur[b] += 1
    mate = [-1] * n
    for i in range(m):
        a = u[i]; b = v[i]
        if mate[a] < 0 and mate[b] < 0:
            mate[a] = b; mate[b] = a
    p = [-1] * n; base = list(range(n)); state = [-1] * n
    q = [0] * n; touched = [0] * n; lca_mark = [0] * n; blos_mark = [0] * n
    nt = 0; lca_st = 0; blos_st = 0
    for root in range(n):
        if mate[root] >= 0:
            continue
        for i in range(nt):
            x = touched[i]; p[x] = -1; base[x] = x; state[x] = -1
        nt = 0; state[root] = 0; q[0] = root; touched[0] = root; nt = 1
        qh = 0; qt = 1; found = False
        while qh < qt and not found:
            x = q[qh]; qh += 1
            for a in range(head[x], head[x + 1]):
                w = to[a]
                if base[x] == base[w] or mate[x] == w:
                    continue
                if state[w] == 0:
                    lca_st += 1
                    ca = x; cb = w
                    while True:
                        ca = base[ca]; lca_mark[ca] = lca_st
                        if mate[ca] < 0:
                            break
                        ca = p[mate[ca]]
                    while True:
                        cb = base[cb]
                        if lca_mark[cb] == lca_st:
                            break
                        cb = p[mate[cb]]
                    b = cb; blos_st += 1
                    cv = x; ch = w
                    while base[cv] != b:
                        blos_mark[base[cv]] = blos_mark[base[mate[cv]]] = blos_st
                        p[cv] = ch; ch = mate[cv]; cv = p[mate[cv]]
                    cv = w; ch = x
                    while base[cv] != b:
                        blos_mark[base[cv]] = blos_mark[base[mate[cv]]] = blos_st
                        p[cv] = ch; ch = mate[cv]; cv = p[mate[cv]]
                    for i in range(nt):
                        t = touched[i]
                        if blos_mark[base[t]] == blos_st:
                            base[t] = b
                            if state[t] != 0:
                                state[t] = 0; q[qt] = t; qt += 1
                elif state[w] < 0:
                    p[w] = x
                    if mate[w] < 0:
                        touched[nt] = w; nt += 1
                        v0 = w
                        while v0 >= 0:
                            pv = p[v0]; ppv = mate[pv]
                            mate[v0] = pv; mate[pv] = v0; v0 = ppv
                        found = True; break
                    mw = mate[w]
                    state[w] = 1; touched[nt] = w; nt += 1
                    state[mw] = 0; touched[nt] = mw; nt += 1
                    q[qt] = mw; qt += 1
    return sum(1 for i in range(n) if mate[i] > i)


def gen_dinic():
    r = Lcg(1010101)
    u = [0] * 80000; v = [0] * 80000; c = [0] * 80000
    for i in range(100):
        c1 = r.rng(50, 150); c2 = r.rng(50, 150)
        u[2 * i] = 0; v[2 * i] = 1 + i; c[2 * i] = c1
        u[2 * i + 1] = 9899 + i; v[2 * i + 1] = 9999; c[2 * i + 1] = c2
    for i in range(200, 80000):
        a = r.rng(0, 9899); la = a // 100
        k = r.rng(0, 9); max_dl = min(99 - la, 4)
        dl = -1 if (k == 0 and la > 0) else r.rng(1, max_dl)
        lb = la + dl; b0 = lb * 100 + r.rng(0, 99)
        u[i] = a; v[i] = ((a + 1) % 10000) if a == b0 else b0; c[i] = r.rng(1, 100)
    return u, v, c


def gen_mincost():
    r = Lcg(2020202)
    phi = [r.rng(-50, 50) for _ in range(1000)]
    u = [0] * 8000; v = [0] * 8000; c = [0] * 8000; w = [0] * 8000
    for i in range(20):
        c1 = r.rng(5, 20); r1 = r.rng(0, 40); c2 = r.rng(5, 20); r2 = r.rng(0, 40)
        b1 = 1 + i; a2 = 979 + i
        u[2 * i] = 0; v[2 * i] = b1; c[2 * i] = c1; w[2 * i] = r1 - phi[0] + phi[b1]
        u[2 * i + 1] = a2; v[2 * i + 1] = 999; c[2 * i + 1] = c2; w[2 * i + 1] = r2 - phi[a2] + phi[999]
    for i in range(40, 8000):
        a = r.rng(0, 979); la = a // 20; max_dl = min(49 - la, 3)
        k = r.rng(0, 9); dl = 0 if k == 0 else r.rng(1, max_dl)
        lb = la + dl; b0 = lb * 20 + r.rng(0, 19)
        b = ((a + 1) % 1000) if a == b0 else b0
        cp = r.rng(1, 15); rc = r.rng(0, 40)
        u[i] = a; v[i] = b; c[i] = cp; w[i] = rc - phi[a] + phi[b]
    return u, v, c, w


def gen_lsa():
    r = Lcg(3030303)
    return np.array([r.rng(-5000, 5000) for _ in range(160000)], dtype=np.int64).reshape(400, 400)


def gen_bip():
    r = Lcg(4040404)
    u = [0] * 64000; v = [0] * 64000
    for i in range(64000):
        u[i] = r.rng(0, 7999); v[i] = r.rng(0, 7999)
    return u, v


def gen_blos():
    r = Lcg(5050505)
    u = [0] * 900; v = [0] * 900
    for i in range(200):
        g = i // 5; o = i % 5; u[i] = g * 5 + o; v[i] = g * 5 + (o + 1) % 5
    for i in range(200, 260):
        k = i - 200; g = k // 3; o = k % 3; u[i] = 200 + g * 3 + o; v[i] = 200 + g * 3 + (o + 1) % 3
    for i in range(260, 900):
        a = r.rng(0, 299); b0 = r.rng(0, 299)
        u[i] = a; v[i] = ((a + 1) % 300) if a == b0 else b0
    return u, v


def main():
    w = sys.argv[1] if len(sys.argv) > 1 else ""
    if w == "dinic":
        u, v, c = gen_dinic()
        solve_dinic(10000, u, v, c, 0, 9999)
        t0 = time.perf_counter_ns()
        chk = solve_dinic(10000, u, v, c, 0, 9999)
        print(f"CHECK {chk} {time.perf_counter_ns() - t0}")
    elif w == "mincost":
        u, v, c, ec = gen_mincost()
        solve_mincost(1000, u, v, c, ec, 0, 999)
        t0 = time.perf_counter_ns()
        chk = solve_mincost(1000, u, v, c, ec, 0, 999)
        print(f"CHECK {chk} {time.perf_counter_ns() - t0}")
    elif w == "jv":
        a = gen_lsa()
        solve_jv(400, a)
        t0 = time.perf_counter_ns()
        chk = solve_jv(400, a)
        print(f"CHECK {chk} {time.perf_counter_ns() - t0}")
    elif w == "hk":
        u, v = gen_bip()
        solve_hk(8000, 8000, u, v)
        t0 = time.perf_counter_ns()
        chk = solve_hk(8000, 8000, u, v)
        print(f"CHECK {chk} {time.perf_counter_ns() - t0}")
    elif w == "blossom":
        u, v = gen_blos()
        solve_blossom(300, u, v)
        t0 = time.perf_counter_ns()
        chk = 0
        for _ in range(5):
            chk = solve_blossom(300, u, v)
        print(f"CHECK {chk} {(time.perf_counter_ns() - t0) // 5}")
    elif w == "match":
        a = gen_lsa(); bu, bv = gen_bip(); nu, nv = gen_blos()
        solve_jv(400, a); solve_hk(8000, 8000, bu, bv); solve_blossom(300, nu, nv)
        t0 = time.perf_counter_ns()
        c1 = solve_jv(400, a); c2 = solve_hk(8000, 8000, bu, bv); c3 = solve_blossom(300, nu, nv)
        print(f"CHECK {c1}:{c2}:{c3} {time.perf_counter_ns() - t0}")
    else:
        sys.exit(2)


if __name__ == "__main__":
    main()
