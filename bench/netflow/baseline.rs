// Rust benchmark baseline for exact network flows & matching.
// Uses the same contiguous CSR/array core algorithms as exp.netflow_* (verifying Dinic min-cut,
// Min-Cost complementary slackness, JV duals, and HK Konig cover; omitting input validation and
// Blossom Tutte-Berge certification).
use std::env;
use std::time::Instant;

struct Lcg(i32);
impl Lcg {
    #[inline]
    fn next(&mut self) -> i32 {
        self.0 = (((self.0 as u32 as u64).wrapping_mul(1664525).wrapping_add(1013904223))
            & 0x7fff_ffff) as i32;
        self.0
    }
    #[inline]
    fn range(&mut self, lo: i32, hi: i32) -> i32 {
        let v = self.next();
        lo + ((v >> 15) % (hi - lo + 1))
    }
}

fn solve_dinic(n: usize, u: &[i32], v: &[i32], cap: &[i64], src: usize, sink: usize) -> i64 {
    let m = u.len();
    let arcs = 2 * m;
    let mut deg = vec![0i32; n];
    for i in 0..m {
        deg[u[i] as usize] += 1;
        deg[v[i] as usize] += 1;
    }
    let mut head = vec![0i32; n + 1];
    let mut cur = vec![0i32; n];
    let mut off = 0i32;
    for i in 0..n {
        head[i] = off;
        cur[i] = off;
        off += deg[i];
    }
    head[n] = off;
    let mut to = vec![0i32; arcs];
    let mut rev = vec![0i32; arcs];
    let mut fwd = vec![0i32; m];
    let mut rem = vec![0i64; arcs];
    for i in 0..m {
        let a = u[i] as usize;
        let b = v[i] as usize;
        let pa = cur[a] as usize;
        cur[a] += 1;
        let pb = cur[b] as usize;
        cur[b] += 1;
        to[pa] = b as i32;
        to[pb] = a as i32;
        rev[pa] = pb as i32;
        rev[pb] = pa as i32;
        fwd[i] = pa as i32;
        rem[pa] = cap[i];
    }

    let mut level = vec![-1i32; n];
    let mut q = vec![0i32; n];
    let mut stk_v = vec![0i32; n];
    let mut stk_a = vec![0i32; n];
    let mut flow = 0i64;
    loop {
        level.fill(-1);
        level[src] = 0;
        q[0] = src as i32;
        let mut qh = 0usize;
        let mut qt = 1usize;
        while qh < qt {
            let x = q[qh] as usize;
            qh += 1;
            let nl = level[x] + 1;
            for a in head[x] as usize..head[x + 1] as usize {
                if rem[a] > 0 {
                    let w = to[a] as usize;
                    if level[w] < 0 {
                        level[w] = nl;
                        q[qt] = w as i32;
                        qt += 1;
                    }
                }
            }
        }
        if level[sink] < 0 {
            break;
        }
        cur.copy_from_slice(&head[..n]);
        stk_v[0] = src as i32;
        let mut depth = 0usize;
        loop {
            let x = stk_v[depth] as usize;
            if x == sink {
                let mut pushed = 1i64 << 60;
                for k in 0..depth {
                    let c = rem[stk_a[k] as usize];
                    if c < pushed {
                        pushed = c;
                    }
                }
                let mut ret = usize::MAX;
                for k in 0..depth {
                    let a = stk_a[k] as usize;
                    rem[a] -= pushed;
                    rem[rev[a] as usize] += pushed;
                    if ret == usize::MAX && rem[a] == 0 {
                        ret = k;
                    }
                }
                flow += pushed;
                depth = ret;
                cur[stk_v[ret] as usize] += 1;
                continue;
            }
            let end = head[x + 1] as usize;
            let nl = level[x] + 1;
            let mut a = cur[x] as usize;
            while a < end && !(rem[a] > 0 && level[to[a] as usize] == nl) {
                a += 1;
            }
            if a < end {
                cur[x] = a as i32;
                stk_a[depth] = a as i32;
                depth += 1;
                stk_v[depth] = to[a];
            } else {
                cur[x] = end as i32;
                level[x] = -1;
                if depth == 0 {
                    break;
                }
                depth -= 1;
                cur[stk_v[depth] as usize] += 1;
            }
        }
    }
    let mut net = vec![0i64; n];
    let mut cut_cap = 0i64;
    for i in 0..m {
        let f = rem[rev[fwd[i] as usize] as usize];
        net[u[i] as usize] -= f;
        net[v[i] as usize] += f;
        if level[u[i] as usize] >= 0 && level[v[i] as usize] < 0 {
            cut_cap += cap[i];
        }
    }
    assert_eq!(cut_cap, flow);
    assert_eq!(net[src], -flow);
    assert_eq!(net[sink], flow);
    flow
}

#[inline]
fn heap_lt(da: i64, a: i32, db: i64, b: i32) -> bool {
    da < db || (da == db && a < b)
}

fn solve_mincost(
    n: usize,
    u: &[i32],
    v: &[i32],
    cap: &[i64],
    ec: &[i64],
    src: usize,
    sink: usize,
) -> i64 {
    const INF: i64 = 288230376151711744;
    let m = u.len();
    let arcs = 2 * m;
    let mut deg = vec![0i32; n];
    let mut has_neg = false;
    for i in 0..m {
        deg[u[i] as usize] += 1;
        deg[v[i] as usize] += 1;
        if cap[i] > 0 && ec[i] < 0 {
            has_neg = true;
        }
    }
    let mut head = vec![0i32; n + 1];
    let mut cur = vec![0i32; n];
    let mut off = 0i32;
    for i in 0..n {
        head[i] = off;
        cur[i] = off;
        off += deg[i];
    }
    head[n] = off;
    let mut to = vec![0i32; arcs];
    let mut rev = vec![0i32; arcs];
    let mut fwd = vec![0i32; m];
    let mut rem = vec![0i64; arcs];
    let mut ac = vec![0i64; arcs];
    for i in 0..m {
        let a = u[i] as usize;
        let b = v[i] as usize;
        let pa = cur[a] as usize;
        cur[a] += 1;
        let pb = cur[b] as usize;
        cur[b] += 1;
        to[pa] = b as i32;
        to[pb] = a as i32;
        rev[pa] = pb as i32;
        rev[pb] = pa as i32;
        fwd[i] = pa as i32;
        rem[pa] = cap[i];
        ac[pa] = ec[i];
        ac[pb] = -ec[i];
    }
    let mut pi = vec![0i64; n];
    let mut dist = vec![INF; n];
    let mut prev_arc = vec![-1i32; n];
    let mut hv = vec![0i32; n];
    let mut hd = vec![0i64; n];
    let mut hp = vec![0i32; n];
    let mut spfa_len = vec![0i32; n];

    if has_neg {
        let mut qh = 0usize;
        let mut qcnt = n;
        for i in 0..n {
            hv[i] = i as i32;
            hp[i] = 1;
        }
        while qcnt > 0 {
            let x = hv[qh] as usize;
            qh += 1;
            if qh == n {
                qh = 0;
            }
            qcnt -= 1;
            hp[x] = 0;
            let px = pi[x];
            let lx = spfa_len[x];
            for a in head[x] as usize..head[x + 1] as usize {
                if rem[a] > 0 {
                    let w = to[a] as usize;
                    let cand = px + ac[a];
                    if cand < pi[w] {
                        pi[w] = cand;
                        spfa_len[w] = lx + 1;
                        assert!((spfa_len[w] as usize) < n);
                        if hp[w] == 0 {
                            let mut slot = qh + qcnt;
                            if slot >= n {
                                slot -= n;
                            }
                            hv[slot] = w as i32;
                            qcnt += 1;
                            hp[w] = 1;
                        }
                    }
                }
            }
        }
    }

    let mut flow = 0i64;
    loop {
        dist.fill(INF);
        prev_arc.fill(-1);
        hp.fill(-1);
        dist[src] = 0;
        hv[0] = src as i32;
        hd[0] = 0;
        hp[src] = 0;
        let mut hsz = 1usize;
        while hsz > 0 {
            let x = hv[0] as usize;
            if x == sink {
                break;
            }
            let key = hd[0] + pi[x];
            hsz -= 1;
            hp[x] = -2;
            if hsz > 0 {
                let lv = hv[hsz];
                let ld = hd[hsz];
                let mut k = 0usize;
                loop {
                    let l = (k << 1) + 1;
                    if l >= hsz {
                        break;
                    }
                    let r = l + 1;
                    let ci = if r < hsz && heap_lt(hd[r], hv[r], hd[l], hv[l]) {
                        r
                    } else {
                        l
                    };
                    if heap_lt(hd[ci], hv[ci], ld, lv) {
                        hv[k] = hv[ci];
                        hd[k] = hd[ci];
                        hp[hv[ci] as usize] = k as i32;
                        k = ci;
                    } else {
                        break;
                    }
                }
                hv[k] = lv;
                hd[k] = ld;
                hp[lv as usize] = k as i32;
            }
            for a in head[x] as usize..head[x + 1] as usize {
                if rem[a] > 0 {
                    let w = to[a] as usize;
                    let pos = hp[w];
                    if pos >= -1 {
                        let cand = key + ac[a] - pi[w];
                        if cand < dist[w] {
                            dist[w] = cand;
                            prev_arc[w] = a as i32;
                            let mut k = if pos < 0 {
                                let t = hsz;
                                hsz += 1;
                                t
                            } else {
                                pos as usize
                            };
                            while k > 0 {
                                let par = (k - 1) >> 1;
                                if heap_lt(cand, w as i32, hd[par], hv[par]) {
                                    hv[k] = hv[par];
                                    hd[k] = hd[par];
                                    hp[hv[par] as usize] = k as i32;
                                    k = par;
                                } else {
                                    break;
                                }
                            }
                            hv[k] = w as i32;
                            hd[k] = cand;
                            hp[w] = k as i32;
                        }
                    }
                }
            }
        }
        if dist[sink] >= INF {
            break;
        }
        let dt = dist[sink];
        for i in 0..n {
            if dist[i] < dt {
                pi[i] += dist[i] - dt;
            }
        }
        let mut delta = INF;
        let mut x = sink;
        while x != src {
            let a = prev_arc[x] as usize;
            if rem[a] < delta {
                delta = rem[a];
            }
            x = to[rev[a] as usize] as usize;
        }
        let mut x = sink;
        while x != src {
            let a = prev_arc[x] as usize;
            rem[a] -= delta;
            rem[rev[a] as usize] += delta;
            x = to[rev[a] as usize] as usize;
        }
        flow += delta;
    }

    let mut tot_cost = 0i64;
    let mut net = vec![0i64; n];
    for i in 0..m {
        let f = rem[rev[fwd[i] as usize] as usize];
        tot_cost += f * ec[i];
        net[u[i] as usize] -= f;
        net[v[i] as usize] += f;
        let rc = ec[i] + pi[u[i] as usize] - pi[v[i] as usize];
        assert!(!(f < cap[i] && rc < 0));
        assert!(!(f > 0 && rc > 0));
    }
    assert_eq!(net[src], -flow);
    assert_eq!(net[sink], flow);
    flow * 1_000_000_000 + tot_cost
}

fn solve_jv(n: usize, costs: &[i64]) -> i64 {
    const INF: i64 = 288230376151711744;
    let mut u = vec![0i64; n];
    let mut v = vec![0i64; n];
    let mut spc = vec![INF; n];
    let mut c4r = vec![-1i32; n];
    let mut r4c = vec![-1i32; n];
    let mut rem = vec![0i32; n];
    let mut path = vec![0i32; n];
    let mut vr = vec![0i32; n];
    let mut vc = vec![0i32; n];

    for cur_row in 0..n {
        for j in 0..n {
            spc[j] = INF;
            rem[j] = (n - 1 - j) as i32;
        }
        let mut i = cur_row;
        let mut nrem = n;
        let mut nvr = 0usize;
        let mut nvc = 0usize;
        let mut min_val = 0i64;
        let sink: usize;
        loop {
            vr[nvr] = i as i32;
            nvr += 1;
            let ui = u[i];
            let row = &costs[i * n..(i + 1) * n];
            let mut bidx = usize::MAX;
            let mut lowest = INF;
            for idx in 0..nrem {
                let j = rem[idx] as usize;
                let r = min_val + row[j] - ui - v[j];
                if r < spc[j] {
                    spc[j] = r;
                    path[j] = i as i32;
                }
                let cur = spc[j];
                if bidx == usize::MAX
                    || cur < lowest
                    || (cur == lowest && r4c[j] < 0 && r4c[rem[bidx] as usize] >= 0)
                {
                    bidx = idx;
                    lowest = cur;
                }
            }
            min_val = lowest;
            let j = rem[bidx] as usize;
            nrem -= 1;
            rem[bidx] = rem[nrem];
            vc[nvc] = j as i32;
            nvc += 1;
            if r4c[j] < 0 {
                sink = j;
                break;
            }
            i = r4c[j] as usize;
        }
        u[cur_row] += min_val;
        for k in 1..nvr {
            let r = vr[k] as usize;
            u[r] += min_val - spc[c4r[r] as usize];
        }
        for k in 0..nvc {
            let j = vc[k] as usize;
            v[j] -= min_val - spc[j];
        }
        let mut j = sink;
        loop {
            let r = path[j] as usize;
            let prev_j = c4r[r];
            r4c[j] = r as i32;
            c4r[r] = j as i32;
            if r == cur_row {
                break;
            }
            j = prev_j as usize;
        }
    }
    let mut tot = 0i64;
    let mut dsum = 0i64;
    for i in 0..n {
        tot += costs[i * n + c4r[i] as usize];
        dsum += u[i] + v[i];
        let ui = u[i];
        let row = &costs[i * n..(i + 1) * n];
        for j in 0..n {
            assert!(ui + v[j] <= row[j]);
        }
    }
    assert_eq!(tot, dsum);
    tot
}

fn solve_hk(nl: usize, nr: usize, u: &[i32], v: &[i32]) -> i64 {
    let m = u.len();
    let mut deg = vec![0i32; nl];
    for i in 0..m {
        deg[u[i] as usize] += 1;
    }
    let mut head = vec![0i32; nl + 1];
    let mut cur = vec![0i32; nl];
    let mut off = 0i32;
    for i in 0..nl {
        head[i] = off;
        cur[i] = off;
        off += deg[i];
    }
    head[nl] = off;
    let mut to = vec![0i32; m];
    for i in 0..m {
        let a = u[i] as usize;
        to[cur[a] as usize] = v[i];
        cur[a] += 1;
    }
    let mut lm = vec![-1i32; nl];
    let mut rm = vec![-1i32; nr];
    for i in 0..m {
        let a = u[i] as usize;
        let b = v[i] as usize;
        if lm[a] < 0 && rm[b] < 0 {
            lm[a] = b as i32;
            rm[b] = a as i32;
        }
    }
    let mut dist = vec![-1i32; nl];
    let mut q = vec![0i32; nl];
    let mut stk_u = vec![0i32; nl];
    let mut stk_v = vec![0i32; nl];
    loop {
        let mut qh = 0usize;
        let mut qt = 0usize;
        let mut fd = -1i32;
        for i in 0..nl {
            if lm[i] < 0 {
                dist[i] = 0;
                q[qt] = i as i32;
                qt += 1;
            } else {
                dist[i] = -1;
            }
        }
        while qh < qt {
            let x = q[qh] as usize;
            qh += 1;
            let dx = dist[x];
            if fd >= 0 && dx >= fd {
                continue;
            }
            let nd = dx + 1;
            for a in head[x] as usize..head[x + 1] as usize {
                let w = to[a] as usize;
                let mw = rm[w];
                if mw < 0 {
                    if fd < 0 {
                        fd = nd;
                    }
                } else if dist[mw as usize] < 0 {
                    dist[mw as usize] = nd;
                    q[qt] = mw;
                    qt += 1;
                }
            }
        }
        if fd < 0 {
            break;
        }
        cur.copy_from_slice(&head[..nl]);
        for root in 0..nl {
            if lm[root] >= 0 {
                continue;
            }
            stk_u[0] = root as i32;
            let mut depth = 0usize;
            loop {
                let x = stk_u[depth] as usize;
                let dx = dist[x];
                let a = cur[x] as usize;
                let end = head[x + 1] as usize;
                if a == end {
                    dist[x] = -1;
                    if depth == 0 {
                        break;
                    }
                    depth -= 1;
                    continue;
                }
                cur[x] = (a + 1) as i32;
                let w = to[a] as usize;
                let mw = rm[w];
                if mw < 0 && dx + 1 == fd {
                    stk_v[depth] = w as i32;
                    for k in 0..=depth {
                        lm[stk_u[k] as usize] = stk_v[k];
                        rm[stk_v[k] as usize] = stk_u[k];
                    }
                    break;
                } else if mw >= 0 && dist[mw as usize] == dx + 1 {
                    stk_v[depth] = w as i32;
                    depth += 1;
                    stk_u[depth] = mw;
                }
            }
        }
    }
    let mut sz = 0i64;
    let mut vc = 0i64;
    for i in 0..nl {
        if lm[i] >= 0 {
            sz += 1;
        }
        if dist[i] < 0 {
            vc += 1;
        }
    }
    for j in 0..nr {
        if rm[j] >= 0 && dist[rm[j] as usize] >= 0 {
            vc += 1;
        }
    }
    for i in 0..m {
        let a = u[i] as usize;
        let b = v[i] as usize;
        assert!(dist[a] < 0 || (rm[b] >= 0 && dist[rm[b] as usize] >= 0));
    }
    assert_eq!(sz, vc);
    sz
}

fn solve_blossom(n: usize, u: &[i32], v: &[i32]) -> i64 {
    let m = u.len();
    let mut deg = vec![0i32; n];
    for i in 0..m {
        deg[u[i] as usize] += 1;
        deg[v[i] as usize] += 1;
    }
    let mut head = vec![0i32; n + 1];
    let mut cur = vec![0i32; n];
    let mut off = 0i32;
    for i in 0..n {
        head[i] = off;
        cur[i] = off;
        off += deg[i];
    }
    head[n] = off;
    let mut to = vec![0i32; 2 * m];
    for i in 0..m {
        let a = u[i] as usize;
        let b = v[i] as usize;
        to[cur[a] as usize] = b as i32;
        cur[a] += 1;
        to[cur[b] as usize] = a as i32;
        cur[b] += 1;
    }
    let mut mate = vec![-1i32; n];
    for i in 0..m {
        let a = u[i] as usize;
        let b = v[i] as usize;
        if mate[a] < 0 && mate[b] < 0 {
            mate[a] = b as i32;
            mate[b] = a as i32;
        }
    }
    let mut p = vec![-1i32; n];
    let mut base: Vec<i32> = (0..n as i32).collect();
    let mut state = vec![-1i32; n];
    let mut q = vec![0i32; n];
    let mut touched = vec![0i32; n];
    let mut lca_mark = vec![0i32; n];
    let mut blos_mark = vec![0i32; n];
    let mut nt = 0usize;
    let mut lca_st = 0i32;
    let mut blos_st = 0i32;

    for root in 0..n {
        if mate[root] >= 0 {
            continue;
        }
        for i in 0..nt {
            let x = touched[i] as usize;
            p[x] = -1;
            base[x] = x as i32;
            state[x] = -1;
        }
        nt = 0;
        state[root] = 0;
        q[0] = root as i32;
        touched[nt] = root as i32;
        nt += 1;
        let mut qh = 0usize;
        let mut qt = 1usize;
        let mut found = false;
        while qh < qt && !found {
            let x = q[qh] as usize;
            qh += 1;
            for a in head[x] as usize..head[x + 1] as usize {
                let w = to[a] as usize;
                if base[x] == base[w] || mate[x] == w as i32 {
                    continue;
                }
                if state[w] == 0 {
                    lca_st += 1;
                    let mut ca = x;
                    loop {
                        ca = base[ca] as usize;
                        lca_mark[ca] = lca_st;
                        if mate[ca] < 0 {
                            break;
                        }
                        ca = p[mate[ca] as usize] as usize;
                    }
                    let mut cb = w;
                    loop {
                        cb = base[cb] as usize;
                        if lca_mark[cb] == lca_st {
                            break;
                        }
                        cb = p[mate[cb] as usize] as usize;
                    }
                    let b = cb as i32;
                    blos_st += 1;
                    let mut cv = x;
                    let mut ch = w as i32;
                    while base[cv] != b {
                        blos_mark[base[cv] as usize] = blos_st;
                        blos_mark[base[mate[cv] as usize] as usize] = blos_st;
                        p[cv] = ch;
                        ch = mate[cv];
                        cv = p[mate[cv] as usize] as usize;
                    }
                    let mut cv = w;
                    let mut ch = x as i32;
                    while base[cv] != b {
                        blos_mark[base[cv] as usize] = blos_st;
                        blos_mark[base[mate[cv] as usize] as usize] = blos_st;
                        p[cv] = ch;
                        ch = mate[cv];
                        cv = p[mate[cv] as usize] as usize;
                    }
                    for i in 0..nt {
                        let t = touched[i] as usize;
                        if blos_mark[base[t] as usize] == blos_st {
                            base[t] = b;
                            if state[t] != 0 {
                                state[t] = 0;
                                q[qt] = t as i32;
                                qt += 1;
                            }
                        }
                    }
                } else if state[w] < 0 {
                    p[w] = x as i32;
                    if mate[w] < 0 {
                        touched[nt] = w as i32;
                        nt += 1;
                        let mut v0 = w as i32;
                        while v0 >= 0 {
                            let pv = p[v0 as usize];
                            let ppv = mate[pv as usize];
                            mate[v0 as usize] = pv;
                            mate[pv as usize] = v0;
                            v0 = ppv;
                        }
                        found = true;
                        break;
                    }
                    let mw = mate[w] as usize;
                    state[w] = 1;
                    touched[nt] = w as i32;
                    nt += 1;
                    state[mw] = 0;
                    touched[nt] = mw as i32;
                    nt += 1;
                    q[qt] = mw as i32;
                    qt += 1;
                }
            }
        }
    }
    let mut sz = 0i64;
    for i in 0..n {
        if mate[i] > i as i32 {
            sz += 1;
        }
    }
    sz
}

fn gen_dinic() -> (Vec<i32>, Vec<i32>, Vec<i64>) {
    let mut rng = Lcg(1010101);
    let mut u = vec![0i32; 80000];
    let mut v = vec![0i32; 80000];
    let mut c = vec![0i64; 80000];
    for i in 0..100 {
        let c1 = rng.range(50, 150) as i64;
        let c2 = rng.range(50, 150) as i64;
        u[2 * i] = 0;
        v[2 * i] = (1 + i) as i32;
        c[2 * i] = c1;
        u[2 * i + 1] = (9899 + i) as i32;
        v[2 * i + 1] = 9999;
        c[2 * i + 1] = c2;
    }
    for i in 200..80000 {
        let a = rng.range(0, 9899);
        let la = a / 100;
        let r = rng.range(0, 9);
        let max_dl = (99 - la).min(4);
        let dl = if r == 0 && la > 0 { -1 } else { rng.range(1, max_dl) };
        let lb = la + dl;
        let b0 = lb * 100 + rng.range(0, 99);
        let b = if a == b0 { (a + 1) % 10000 } else { b0 };
        let cp = rng.range(1, 100) as i64;
        u[i] = a;
        v[i] = b;
        c[i] = cp;
    }
    (u, v, c)
}

fn gen_mincost() -> (Vec<i32>, Vec<i32>, Vec<i64>, Vec<i64>) {
    let mut rng = Lcg(2020202);
    let mut phi = vec![0i64; 1000];
    for i in 0..1000 {
        phi[i] = rng.range(-50, 50) as i64;
    }
    let mut u = vec![0i32; 8000];
    let mut v = vec![0i32; 8000];
    let mut c = vec![0i64; 8000];
    let mut w = vec![0i64; 8000];
    for i in 0..20 {
        let c1 = rng.range(5, 20) as i64;
        let r1 = rng.range(0, 40) as i64;
        let c2 = rng.range(5, 20) as i64;
        let r2 = rng.range(0, 40) as i64;
        let b1 = 1 + i;
        let a2 = 979 + i;
        u[2 * i] = 0;
        v[2 * i] = b1 as i32;
        c[2 * i] = c1;
        w[2 * i] = r1 - phi[0] + phi[b1];
        u[2 * i + 1] = a2 as i32;
        v[2 * i + 1] = 999;
        c[2 * i + 1] = c2;
        w[2 * i + 1] = r2 - phi[a2] + phi[999];
    }
    for i in 40..8000 {
        let a = rng.range(0, 979);
        let la = a / 20;
        let max_dl = (49 - la).min(3);
        let r = rng.range(0, 9);
        let dl = if r == 0 { 0 } else { rng.range(1, max_dl) };
        let lb = la + dl;
        let b0 = lb * 20 + rng.range(0, 19);
        let b = if a == b0 { (a + 1) % 1000 } else { b0 };
        let cp = rng.range(1, 15) as i64;
        let rc = rng.range(0, 40) as i64;
        u[i] = a;
        v[i] = b;
        c[i] = cp;
        w[i] = rc - phi[a as usize] + phi[b as usize];
    }
    (u, v, c, w)
}

fn gen_lsa() -> Vec<i64> {
    let mut rng = Lcg(3030303);
    (0..160000).map(|_| rng.range(-5000, 5000) as i64).collect()
}

fn gen_bip() -> (Vec<i32>, Vec<i32>) {
    let mut rng = Lcg(4040404);
    let mut u = vec![0i32; 64000];
    let mut v = vec![0i32; 64000];
    for i in 0..64000 {
        u[i] = rng.range(0, 7999);
        v[i] = rng.range(0, 7999);
    }
    (u, v)
}

fn gen_blos() -> (Vec<i32>, Vec<i32>) {
    let mut rng = Lcg(5050505);
    let mut u = vec![0i32; 900];
    let mut v = vec![0i32; 900];
    for i in 0..200 {
        let g = i / 5;
        let o = i % 5;
        u[i] = (g * 5 + o) as i32;
        v[i] = (g * 5 + (o + 1) % 5) as i32;
    }
    for i in 200..260 {
        let k = i - 200;
        let g = k / 3;
        let o = k % 3;
        u[i] = (200 + g * 3 + o) as i32;
        v[i] = (200 + g * 3 + (o + 1) % 3) as i32;
    }
    for i in 260..900 {
        let a = rng.range(0, 299);
        let b0 = rng.range(0, 299);
        u[i] = a;
        v[i] = if a == b0 { (a + 1) % 300 } else { b0 };
    }
    (u, v)
}

fn main() {
    let w = env::args().nth(1).unwrap_or_default();
    match w.as_str() {
        "dinic" => {
            let (u, v, c) = gen_dinic();
            let _ = solve_dinic(10000, &u, &v, &c, 0, 9999);
            let t0 = Instant::now();
            let mut chk = 0;
            for _ in 0..5 {
                chk = solve_dinic(10000, &u, &v, &c, 0, 9999);
            }
            let dt = t0.elapsed().as_nanos() / 5;
            println!("CHECK {} {}", chk, dt);
        }
        "mincost" => {
            let (u, v, c, ec) = gen_mincost();
            let _ = solve_mincost(1000, &u, &v, &c, &ec, 0, 999);
            let t0 = Instant::now();
            let mut chk = 0;
            for _ in 0..5 {
                chk = solve_mincost(1000, &u, &v, &c, &ec, 0, 999);
            }
            let dt = t0.elapsed().as_nanos() / 5;
            println!("CHECK {} {}", chk, dt);
        }
        "jv" => {
            let a = gen_lsa();
            let _ = solve_jv(400, &a);
            let t0 = Instant::now();
            let mut chk = 0;
            for _ in 0..5 {
                chk = solve_jv(400, &a);
            }
            let dt = t0.elapsed().as_nanos() / 5;
            println!("CHECK {} {}", chk, dt);
        }
        "hk" => {
            let (u, v) = gen_bip();
            let _ = solve_hk(8000, 8000, &u, &v);
            let t0 = Instant::now();
            let mut chk = 0;
            for _ in 0..5 {
                chk = solve_hk(8000, 8000, &u, &v);
            }
            let dt = t0.elapsed().as_nanos() / 5;
            println!("CHECK {} {}", chk, dt);
        }
        "blossom" => {
            let (u, v) = gen_blos();
            let _ = solve_blossom(300, &u, &v);
            let t0 = Instant::now();
            let mut chk = 0;
            for _ in 0..20 {
                chk = solve_blossom(300, &u, &v);
            }
            let dt = t0.elapsed().as_nanos() / 20;
            println!("CHECK {} {}", chk, dt);
        }
        "match" => {
            let a = gen_lsa();
            let (bu, bv) = gen_bip();
            let (nu, nv) = gen_blos();
            let _ = solve_jv(400, &a);
            let _ = solve_hk(8000, 8000, &bu, &bv);
            let _ = solve_blossom(300, &nu, &nv);
            let t0 = Instant::now();
            let (mut c1, mut c2, mut c3) = (0, 0, 0);
            for _ in 0..3 {
                c1 = solve_jv(400, &a);
                c2 = solve_hk(8000, 8000, &bu, &bv);
                c3 = solve_blossom(300, &nu, &nv);
            }
            let dt = t0.elapsed().as_nanos() / 3;
            println!("CHECK {}:{}:{} {}", c1, c2, c3, dt);
        }
        _ => std::process::exit(2),
    }
}
