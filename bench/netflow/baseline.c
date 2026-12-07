/* C11 benchmark baseline for exact network flows & matching.
 * Uses the same contiguous CSR/array core algorithms as exp.netflow_* (verifying Dinic min-cut,
 * Min-Cost complementary slackness, JV duals, and HK Konig cover; omitting input validation and
 * Blossom Tutte-Berge certification).
 */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static inline int64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (int64_t)ts.tv_sec * 1000000000LL + (int64_t)ts.tv_nsec;
}

static inline int32_t lcg_next(int32_t *s) {
    *s = (int32_t)(((uint64_t)(uint32_t)(*s) * 1664525ULL + 1013904223ULL) & 0x7fffffffULL);
    return *s;
}

static inline int32_t lcg_range(int32_t *s, int32_t lo, int32_t hi) {
    int32_t v = lcg_next(s);
    return lo + ((v >> 15) % (hi - lo + 1));
}

/* --- 1. Dinic Max-Flow (10,000 nodes, 80,000 directed edges) --- */
static int64_t solve_dinic(int n, int m, const int32_t *u, const int32_t *v,
                           const int64_t *cap, int src, int sink) {
    int arcs = 2 * m;
    int32_t *deg = calloc((size_t)n, sizeof(int32_t));
    int32_t *head = malloc((size_t)(n + 1) * sizeof(int32_t));
    int32_t *cur = malloc((size_t)n * sizeof(int32_t));
    int32_t *to = malloc((size_t)arcs * sizeof(int32_t));
    int32_t *rev = malloc((size_t)arcs * sizeof(int32_t));
    int32_t *fwd = malloc((size_t)m * sizeof(int32_t));
    int64_t *rem = calloc((size_t)arcs, sizeof(int64_t));
    int32_t *level = malloc((size_t)n * sizeof(int32_t));
    int32_t *q = malloc((size_t)n * sizeof(int32_t));
    int32_t *stk_v = malloc((size_t)n * sizeof(int32_t));
    int32_t *stk_a = malloc((size_t)n * sizeof(int32_t));

    for (int i = 0; i < m; i++) { deg[u[i]]++; deg[v[i]]++; }
    int32_t off = 0;
    for (int i = 0; i < n; i++) { head[i] = off; cur[i] = off; off += deg[i]; }
    head[n] = off;
    for (int i = 0; i < m; i++) {
        int a = u[i], b = v[i];
        int pa = cur[a]++, pb = cur[b]++;
        to[pa] = b; to[pb] = a;
        rev[pa] = pb; rev[pb] = pa;
        fwd[i] = pa;
        rem[pa] = cap[i];
    }

    int64_t flow = 0;
    for (;;) {
        for (int i = 0; i < n; i++) level[i] = -1;
        level[src] = 0; q[0] = src;
        int qh = 0, qt = 1;
        while (qh < qt) {
            int x = q[qh++];
            int nl = level[x] + 1;
            for (int a = head[x], end = head[x + 1]; a < end; a++) {
                if (rem[a] > 0) {
                    int w = to[a];
                    if (level[w] < 0) { level[w] = nl; q[qt++] = w; }
                }
            }
        }
        if (level[sink] < 0) break;
        memcpy(cur, head, (size_t)n * sizeof(int32_t));
        stk_v[0] = src;
        int depth = 0;
        for (;;) {
            int x = stk_v[depth];
            if (x == sink) {
                int64_t pushed = 1LL << 60;
                for (int k = 0; k < depth; k++) {
                    int64_t c = rem[stk_a[k]];
                    if (c < pushed) pushed = c;
                }
                int ret = -1;
                for (int k = 0; k < depth; k++) {
                    int a = stk_a[k];
                    rem[a] -= pushed;
                    rem[rev[a]] += pushed;
                    if (ret < 0 && rem[a] == 0) ret = k;
                }
                flow += pushed;
                depth = ret;
                cur[stk_v[ret]]++;
                continue;
            }
            int end = head[x + 1], nl = level[x] + 1, a = cur[x];
            while (a < end && !(rem[a] > 0 && level[to[a]] == nl)) a++;
            if (a < end) {
                cur[x] = a;
                stk_a[depth] = a;
                stk_v[++depth] = to[a];
            } else {
                cur[x] = end;
                level[x] = -1;
                if (depth == 0) break;
                depth--;
                cur[stk_v[depth]]++;
            }
        }
    }

    int64_t *net = calloc((size_t)n, sizeof(int64_t));
    int64_t cut_cap = 0;
    for (int i = 0; i < m; i++) {
        int64_t f = rem[rev[fwd[i]]];
        net[u[i]] -= f; net[v[i]] += f;
        if (level[u[i]] >= 0 && level[v[i]] < 0) cut_cap += cap[i];
    }
    if (cut_cap != flow || net[src] != -flow || net[sink] != flow) { fprintf(stderr, "dinic cert failed\n"); exit(1); }

    free(net); free(deg); free(head); free(cur); free(to); free(rev); free(fwd);
    free(rem); free(level); free(q); free(stk_v); free(stk_a);
    return flow;
}

/* --- 2. Min-Cost Max-Flow (SPFA + Indexed Binary-Heap Dijkstra Johnson Potentials) --- */
static inline int heap_lt(int64_t da, int32_t a, int64_t db, int32_t b) {
    return da < db || (da == db && a < b);
}

static int64_t solve_mincost(int n, int m, const int32_t *u, const int32_t *v,
                             const int64_t *cap, const int64_t *ec, int src, int sink) {
    const int64_t INF = 288230376151711744LL;
    int arcs = 2 * m;
    int32_t *deg = calloc((size_t)n, sizeof(int32_t));
    int32_t *head = malloc((size_t)(n + 1) * sizeof(int32_t));
    int32_t *cur = malloc((size_t)n * sizeof(int32_t));
    int32_t *to = malloc((size_t)arcs * sizeof(int32_t));
    int32_t *rev = malloc((size_t)arcs * sizeof(int32_t));
    int32_t *fwd = malloc((size_t)m * sizeof(int32_t));
    int64_t *rem = calloc((size_t)arcs, sizeof(int64_t));
    int64_t *ac = malloc((size_t)arcs * sizeof(int64_t));
    int64_t *pi = calloc((size_t)n, sizeof(int64_t));
    int64_t *dist = malloc((size_t)n * sizeof(int64_t));
    int32_t *prev_arc = malloc((size_t)n * sizeof(int32_t));
    int32_t *hv = malloc((size_t)n * sizeof(int32_t));
    int64_t *hd = malloc((size_t)n * sizeof(int64_t));
    int32_t *hp = malloc((size_t)n * sizeof(int32_t));
    int32_t *spfa_len = calloc((size_t)n, sizeof(int32_t));

    int has_neg = 0;
    for (int i = 0; i < m; i++) {
        deg[u[i]]++; deg[v[i]]++;
        if (cap[i] > 0 && ec[i] < 0) has_neg = 1;
    }
    int32_t off = 0;
    for (int i = 0; i < n; i++) { head[i] = off; cur[i] = off; off += deg[i]; }
    head[n] = off;
    for (int i = 0; i < m; i++) {
        int a = u[i], b = v[i];
        int pa = cur[a]++, pb = cur[b]++;
        to[pa] = b; to[pb] = a;
        rev[pa] = pb; rev[pb] = pa;
        fwd[i] = pa;
        rem[pa] = cap[i];
        ac[pa] = ec[i]; ac[pb] = -ec[i];
    }

    if (has_neg) {
        int qh = 0, qcnt = n;
        for (int i = 0; i < n; i++) { hv[i] = i; hp[i] = 1; }
        while (qcnt > 0) {
            int x = hv[qh];
            qh++; if (qh == n) qh = 0;
            qcnt--; hp[x] = 0;
            int64_t px = pi[x];
            int lx = spfa_len[x];
            for (int a = head[x], end = head[x + 1]; a < end; a++) {
                if (rem[a] > 0) {
                    int w = to[a];
                    int64_t cand = px + ac[a];
                    if (cand < pi[w]) {
                        pi[w] = cand;
                        spfa_len[w] = lx + 1;
                        if (spfa_len[w] >= n) { fprintf(stderr, "neg cycle\n"); exit(1); }
                        if (!hp[w]) {
                            int slot = qh + qcnt;
                            if (slot >= n) slot -= n;
                            hv[slot] = w; qcnt++; hp[w] = 1;
                        }
                    }
                }
            }
        }
    }

    int64_t flow = 0;
    for (;;) {
        for (int i = 0; i < n; i++) { dist[i] = INF; prev_arc[i] = -1; hp[i] = -1; }
        dist[src] = 0; hv[0] = src; hd[0] = 0; hp[src] = 0;
        int hsz = 1;
        while (hsz > 0) {
            int x = hv[0];
            if (x == sink) break;
            int64_t key = hd[0] + pi[x];
            hsz--;
            hp[x] = -2;
            if (hsz > 0) {
                int lv = hv[hsz];
                int64_t ld = hd[hsz];
                int k = 0;
                for (;;) {
                    int l = (k << 1) + 1;
                    if (l >= hsz) break;
                    int r = l + 1;
                    int ci = l;
                    if (r < hsz && heap_lt(hd[r], hv[r], hd[l], hv[l])) ci = r;
                    if (heap_lt(hd[ci], hv[ci], ld, lv)) {
                        hv[k] = hv[ci]; hd[k] = hd[ci]; hp[hv[ci]] = k;
                        k = ci;
                    } else break;
                }
                hv[k] = lv; hd[k] = ld; hp[lv] = k;
            }
            for (int a = head[x], end = head[x + 1]; a < end; a++) {
                if (rem[a] > 0) {
                    int w = to[a];
                    int pos = hp[w];
                    if (pos >= -1) {
                        int64_t cand = key + ac[a] - pi[w];
                        if (cand < dist[w]) {
                            dist[w] = cand;
                            prev_arc[w] = a;
                            int k = (pos < 0) ? hsz++ : pos;
                            while (k > 0) {
                                int par = (k - 1) >> 1;
                                if (heap_lt(cand, w, hd[par], hv[par])) {
                                    hv[k] = hv[par]; hd[k] = hd[par]; hp[hv[par]] = k;
                                    k = par;
                                } else break;
                            }
                            hv[k] = w; hd[k] = cand; hp[w] = k;
                        }
                    }
                }
            }
        }
        if (dist[sink] >= INF) break;
        int64_t dt = dist[sink];
        for (int i = 0; i < n; i++) {
            if (dist[i] < dt) pi[i] += dist[i] - dt;
        }
        int64_t delta = INF;
        for (int x = sink; x != src; ) {
            int a = prev_arc[x];
            if (rem[a] < delta) delta = rem[a];
            x = to[rev[a]];
        }
        for (int x = sink; x != src; ) {
            int a = prev_arc[x];
            rem[a] -= delta;
            rem[rev[a]] += delta;
            x = to[rev[a]];
        }
        flow += delta;
    }

    int64_t tot_cost = 0;
    int64_t *net = calloc((size_t)n, sizeof(int64_t));
    for (int i = 0; i < m; i++) {
        int64_t f = rem[rev[fwd[i]]];
        tot_cost += f * ec[i];
        net[u[i]] -= f; net[v[i]] += f;
        int64_t rc = ec[i] + pi[u[i]] - pi[v[i]];
        if ((f < cap[i] && rc < 0) || (f > 0 && rc > 0)) { fprintf(stderr, "mc cert fail\n"); exit(1); }
    }
    if (net[src] != -flow || net[sink] != flow) { fprintf(stderr, "mc cons fail\n"); exit(1); }

    free(net); free(deg); free(head); free(cur); free(to); free(rev); free(fwd);
    free(rem); free(ac); free(pi); free(dist); free(prev_arc);
    free(hv); free(hd); free(hp); free(spfa_len);
    return flow * 1000000000LL + tot_cost;
}

/* --- 3. Jonker-Volgenant / Crouse 400 x 400 Linear Assignment --- */
static int64_t solve_jv(int n, const int64_t *costs) {
    const int64_t INF = 288230376151711744LL;
    int64_t *u = calloc((size_t)n, sizeof(int64_t));
    int64_t *v = calloc((size_t)n, sizeof(int64_t));
    int64_t *spc = malloc((size_t)n * sizeof(int64_t));
    int32_t *c4r = malloc((size_t)n * sizeof(int32_t));
    int32_t *r4c = malloc((size_t)n * sizeof(int32_t));
    int32_t *rem = malloc((size_t)n * sizeof(int32_t));
    int32_t *path = malloc((size_t)n * sizeof(int32_t));
    int32_t *vr = malloc((size_t)n * sizeof(int32_t));
    int32_t *vc = malloc((size_t)n * sizeof(int32_t));
    for (int i = 0; i < n; i++) { c4r[i] = -1; r4c[i] = -1; }

    for (int cur_row = 0; cur_row < n; cur_row++) {
        for (int j = 0; j < n; j++) { spc[j] = INF; rem[j] = n - 1 - j; }
        int i = cur_row, nrem = n, nvr = 0, nvc = 0, sink = -1;
        int64_t min_val = 0;
        while (sink < 0) {
            vr[nvr++] = i;
            int64_t ui = u[i];
            const int64_t *row = costs + (size_t)i * (size_t)n;
            int bidx = -1;
            int64_t lowest = INF;
            for (int idx = 0; idx < nrem; idx++) {
                int j = rem[idx];
                int64_t r = min_val + row[j] - ui - v[j];
                if (r < spc[j]) { spc[j] = r; path[j] = i; }
                int64_t cur = spc[j];
                if (bidx < 0 || cur < lowest ||
                    (cur == lowest && r4c[j] < 0 && r4c[rem[bidx]] >= 0)) {
                    bidx = idx; lowest = cur;
                }
            }
            min_val = lowest;
            int j = rem[bidx];
            rem[bidx] = rem[--nrem];
            vc[nvc++] = j;
            if (r4c[j] < 0) sink = j;
            else i = r4c[j];
        }
        u[cur_row] += min_val;
        for (int k = 1; k < nvr; k++) { int r = vr[k]; u[r] += min_val - spc[c4r[r]]; }
        for (int k = 0; k < nvc; k++) { int j = vc[k]; v[j] -= min_val - spc[j]; }
        int j = sink;
        for (;;) {
            int r = path[j];
            int prev_j = c4r[r];
            r4c[j] = r; c4r[r] = j;
            if (r == cur_row) break;
            j = prev_j;
        }
    }

    int64_t tot = 0, dsum = 0;
    for (int i = 0; i < n; i++) {
        tot += costs[(size_t)i * (size_t)n + (size_t)c4r[i]]; dsum += u[i] + v[i];
        int64_t ui = u[i];
        const int64_t *row = costs + (size_t)i * (size_t)n;
        for (int j = 0; j < n; j++) if (ui + v[j] > row[j]) { fprintf(stderr, "jv dual fail\n"); exit(1); }
    }
    if (tot != dsum) { fprintf(stderr, "jv cert fail\n"); exit(1); }
    free(u); free(v); free(spc); free(c4r); free(r4c); free(rem); free(path); free(vr); free(vc);
    return tot;
}

/* --- 4. Hopcroft-Karp 8,000 x 8,000 Bipartite Matching + Konig Check --- */
static int64_t solve_hk(int nl, int nr, int m, const int32_t *u, const int32_t *v) {
    int32_t *deg = calloc((size_t)nl, sizeof(int32_t));
    int32_t *head = malloc((size_t)(nl + 1) * sizeof(int32_t));
    int32_t *cur = malloc((size_t)nl * sizeof(int32_t));
    int32_t *to = malloc((size_t)m * sizeof(int32_t));
    int32_t *lm = malloc((size_t)nl * sizeof(int32_t));
    int32_t *rm = malloc((size_t)nr * sizeof(int32_t));
    int32_t *dist = malloc((size_t)nl * sizeof(int32_t));
    int32_t *q = malloc((size_t)nl * sizeof(int32_t));
    int32_t *stk_u = malloc((size_t)nl * sizeof(int32_t));
    int32_t *stk_v = malloc((size_t)nl * sizeof(int32_t));

    for (int i = 0; i < m; i++) deg[u[i]]++;
    int32_t off = 0;
    for (int i = 0; i < nl; i++) { head[i] = off; cur[i] = off; off += deg[i]; lm[i] = -1; }
    head[nl] = off;
    for (int i = 0; i < nr; i++) rm[i] = -1;
    for (int i = 0; i < m; i++) { to[cur[u[i]]++] = v[i]; }
    for (int i = 0; i < m; i++) {
        if (lm[u[i]] < 0 && rm[v[i]] < 0) { lm[u[i]] = v[i]; rm[v[i]] = u[i]; }
    }

    for (;;) {
        int qh = 0, qt = 0, fd = -1;
        for (int i = 0; i < nl; i++) {
            if (lm[i] < 0) { dist[i] = 0; q[qt++] = i; }
            else dist[i] = -1;
        }
        while (qh < qt) {
            int x = q[qh++];
            int dx = dist[x];
            if (fd >= 0 && dx >= fd) continue;
            int nd = dx + 1;
            for (int a = head[x], end = head[x + 1]; a < end; a++) {
                int w = to[a], mw = rm[w];
                if (mw < 0) { if (fd < 0) fd = nd; }
                else if (dist[mw] < 0) { dist[mw] = nd; q[qt++] = mw; }
            }
        }
        if (fd < 0) break;
        memcpy(cur, head, (size_t)nl * sizeof(int32_t));
        for (int root = 0; root < nl; root++) {
            if (lm[root] >= 0) continue;
            stk_u[0] = root;
            int depth = 0;
            for (;;) {
                int x = stk_u[depth], dx = dist[x], a = cur[x], end = head[x + 1];
                if (a == end) {
                    dist[x] = -1;
                    if (depth == 0) break;
                    depth--;
                    continue;
                }
                cur[x] = a + 1;
                int w = to[a], mw = rm[w];
                if (mw < 0 && dx + 1 == fd) {
                    stk_v[depth] = w;
                    for (int k = 0; k <= depth; k++) { lm[stk_u[k]] = stk_v[k]; rm[stk_v[k]] = stk_u[k]; }
                    break;
                } else if (mw >= 0 && dist[mw] == dx + 1) {
                    stk_v[depth] = w;
                    stk_u[++depth] = mw;
                }
            }
        }
    }

    int64_t sz = 0, vc = 0;
    for (int i = 0; i < nl; i++) { if (lm[i] >= 0) sz++; if (dist[i] < 0) vc++; }
    for (int j = 0; j < nr; j++) { if (rm[j] >= 0 && dist[rm[j]] >= 0) vc++; }
    for (int i = 0; i < m; i++) {
        if (!(dist[u[i]] < 0 || (rm[v[i]] >= 0 && dist[rm[v[i]]] >= 0))) { fprintf(stderr, "hk cover fail\n"); exit(1); }
    }
    if (sz != vc) { fprintf(stderr, "hk konig fail\n"); exit(1); }
    free(deg); free(head); free(cur); free(to); free(lm); free(rm);
    free(dist); free(q); free(stk_u); free(stk_v);
    return sz;
}

/* --- 5. Edmonds' Blossom 300-node Non-Bipartite Matching --- */
static int64_t solve_blossom(int n, int m, const int32_t *u, const int32_t *v) {
    int32_t *deg = calloc((size_t)n, sizeof(int32_t));
    int32_t *head = malloc((size_t)(n + 1) * sizeof(int32_t));
    int32_t *cur = malloc((size_t)n * sizeof(int32_t));
    int32_t *to = malloc((size_t)(2 * m) * sizeof(int32_t));
    int32_t *mate = malloc((size_t)n * sizeof(int32_t));
    int32_t *p = malloc((size_t)n * sizeof(int32_t));
    int32_t *base = malloc((size_t)n * sizeof(int32_t));
    int32_t *state = malloc((size_t)n * sizeof(int32_t));
    int32_t *q = malloc((size_t)n * sizeof(int32_t));
    int32_t *touched = malloc((size_t)n * sizeof(int32_t));
    int32_t *lca_mark = calloc((size_t)n, sizeof(int32_t));
    int32_t *blos_mark = calloc((size_t)n, sizeof(int32_t));

    for (int i = 0; i < m; i++) { deg[u[i]]++; deg[v[i]]++; }
    int32_t off = 0;
    for (int i = 0; i < n; i++) {
        head[i] = off; cur[i] = off; off += deg[i];
        mate[i] = -1; p[i] = -1; base[i] = i; state[i] = -1;
    }
    head[n] = off;
    for (int i = 0; i < m; i++) {
        to[cur[u[i]]++] = v[i];
        to[cur[v[i]]++] = u[i];
    }
    for (int i = 0; i < m; i++) {
        if (mate[u[i]] < 0 && mate[v[i]] < 0) { mate[u[i]] = v[i]; mate[v[i]] = u[i]; }
    }

    int nt = 0, lca_st = 0, blos_st = 0;
    for (int root = 0; root < n; root++) {
        if (mate[root] >= 0) continue;
        for (int i = 0; i < nt; i++) { int x = touched[i]; p[x] = -1; base[x] = x; state[x] = -1; }
        nt = 0;
        state[root] = 0; q[0] = root; touched[nt++] = root;
        int qh = 0, qt = 1, found = 0;
        while (qh < qt && !found) {
            int x = q[qh++];
            for (int a = head[x], end = head[x + 1]; a < end; a++) {
                int w = to[a];
                if (base[x] == base[w] || mate[x] == w) continue;
                if (state[w] == 0) {
                    lca_st++;
                    int ca = x, cb = w;
                    for (;;) {
                        ca = base[ca]; lca_mark[ca] = lca_st;
                        if (mate[ca] < 0) break;
                        ca = p[mate[ca]];
                    }
                    for (;;) {
                        cb = base[cb];
                        if (lca_mark[cb] == lca_st) break;
                        cb = p[mate[cb]];
                    }
                    int b = cb;
                    blos_st++;
                    int cur_v = x, ch = w;
                    while (base[cur_v] != b) {
                        blos_mark[base[cur_v]] = blos_mark[base[mate[cur_v]]] = blos_st;
                        p[cur_v] = ch; ch = mate[cur_v]; cur_v = p[mate[cur_v]];
                    }
                    cur_v = w; ch = x;
                    while (base[cur_v] != b) {
                        blos_mark[base[cur_v]] = blos_mark[base[mate[cur_v]]] = blos_st;
                        p[cur_v] = ch; ch = mate[cur_v]; cur_v = p[mate[cur_v]];
                    }
                    for (int i = 0; i < nt; i++) {
                        int t = touched[i];
                        if (blos_mark[base[t]] == blos_st) {
                            base[t] = b;
                            if (state[t] != 0) { state[t] = 0; q[qt++] = t; }
                        }
                    }
                } else if (state[w] < 0) {
                    p[w] = x;
                    if (mate[w] < 0) {
                        touched[nt++] = w;
                        int v0 = w;
                        while (v0 >= 0) {
                            int pv = p[v0], ppv = mate[pv];
                            mate[v0] = pv; mate[pv] = v0; v0 = ppv;
                        }
                        found = 1;
                        break;
                    }
                    int mw = mate[w];
                    state[w] = 1; touched[nt++] = w;
                    state[mw] = 0; touched[nt++] = mw;
                    q[qt++] = mw;
                }
            }
        }
    }

    int64_t sz = 0;
    for (int i = 0; i < n; i++) if (mate[i] > i) sz++;
    free(deg); free(head); free(cur); free(to); free(mate); free(p);
    free(base); free(state); free(q); free(touched); free(lca_mark); free(blos_mark);
    return sz;
}

static void gen_dinic(int32_t *u, int32_t *v, int64_t *c) {
    int32_t s = 1010101;
    for (int i = 0; i < 100; i++) {
        int32_t c1 = lcg_range(&s, 50, 150), c2 = lcg_range(&s, 50, 150);
        u[2 * i] = 0; v[2 * i] = 1 + i; c[2 * i] = c1;
        u[2 * i + 1] = 9899 + i; v[2 * i + 1] = 9999; c[2 * i + 1] = c2;
    }
    for (int i = 200; i < 80000; i++) {
        int a = lcg_range(&s, 0, 9899), la = a / 100;
        int r = lcg_range(&s, 0, 9);
        int rem = 99 - la, max_dl = rem < 4 ? rem : 4;
        int dl = (r == 0 && la > 0) ? -1 : lcg_range(&s, 1, max_dl);
        int lb = la + dl;
        int b0 = lb * 100 + lcg_range(&s, 0, 99);
        int b = (a == b0) ? ((a + 1) % 10000) : b0;
        int cp = lcg_range(&s, 1, 100);
        u[i] = a; v[i] = b; c[i] = cp;
    }
}

static void gen_mincost(int32_t *u, int32_t *v, int64_t *c, int64_t *w) {
    int32_t s = 2020202;
    int64_t phi[1000];
    for (int i = 0; i < 1000; i++) phi[i] = lcg_range(&s, -50, 50);
    for (int i = 0; i < 20; i++) {
        int32_t c1 = lcg_range(&s, 5, 20), r1 = lcg_range(&s, 0, 40);
        int32_t c2 = lcg_range(&s, 5, 20), r2 = lcg_range(&s, 0, 40);
        int b1 = 1 + i, a2 = 979 + i;
        u[2 * i] = 0; v[2 * i] = b1; c[2 * i] = c1; w[2 * i] = r1 - phi[0] + phi[b1];
        u[2 * i + 1] = a2; v[2 * i + 1] = 999; c[2 * i + 1] = c2; w[2 * i + 1] = r2 - phi[a2] + phi[999];
    }
    for (int i = 40; i < 8000; i++) {
        int a = lcg_range(&s, 0, 979), la = a / 20;
        int rem = 49 - la, max_dl = rem < 3 ? rem : 3;
        int r = lcg_range(&s, 0, 9);
        int dl = (r == 0) ? 0 : lcg_range(&s, 1, max_dl);
        int lb = la + dl;
        int b0 = lb * 20 + lcg_range(&s, 0, 19);
        int b = (a == b0) ? ((a + 1) % 1000) : b0;
        int cp = lcg_range(&s, 1, 15), rc = lcg_range(&s, 0, 40);
        u[i] = a; v[i] = b; c[i] = cp; w[i] = rc - phi[a] + phi[b];
    }
}

static void gen_lsa(int64_t *a) {
    int32_t s = 3030303;
    for (int i = 0; i < 160000; i++) a[i] = lcg_range(&s, -5000, 5000);
}

static void gen_bip(int32_t *u, int32_t *v) {
    int32_t s = 4040404;
    for (int i = 0; i < 64000; i++) { u[i] = lcg_range(&s, 0, 7999); v[i] = lcg_range(&s, 0, 7999); }
}

static void gen_blos(int32_t *u, int32_t *v) {
    int32_t s = 5050505;
    for (int i = 0; i < 200; i++) {
        int g = i / 5, o = i % 5;
        u[i] = g * 5 + o; v[i] = g * 5 + (o + 1) % 5;
    }
    for (int i = 200; i < 260; i++) {
        int k = i - 200, g = k / 3, o = k % 3;
        u[i] = 200 + g * 3 + o; v[i] = 200 + g * 3 + (o + 1) % 3;
    }
    for (int i = 260; i < 900; i++) {
        int a = lcg_range(&s, 0, 299), b0 = lcg_range(&s, 0, 299);
        u[i] = a; v[i] = (a == b0) ? ((a + 1) % 300) : b0;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) return 2;
    const char *w = argv[1];
    if (strcmp(w, "dinic") == 0) {
        int32_t *u = malloc(80000 * sizeof(int32_t)), *v = malloc(80000 * sizeof(int32_t));
        int64_t *c = malloc(80000 * sizeof(int64_t));
        gen_dinic(u, v, c);
        (void)solve_dinic(10000, 80000, u, v, c, 0, 9999);
        int64_t t0 = now_ns(), chk = 0;
        for (int r = 0; r < 5; r++) chk = solve_dinic(10000, 80000, u, v, c, 0, 9999);
        int64_t dt = (now_ns() - t0) / 5;
        printf("CHECK %lld %lld\n", (long long)chk, (long long)dt);
        free(u); free(v); free(c);
    } else if (strcmp(w, "mincost") == 0) {
        int32_t *u = malloc(8000 * sizeof(int32_t)), *v = malloc(8000 * sizeof(int32_t));
        int64_t *c = malloc(8000 * sizeof(int64_t)), *ec = malloc(8000 * sizeof(int64_t));
        gen_mincost(u, v, c, ec);
        (void)solve_mincost(1000, 8000, u, v, c, ec, 0, 999);
        int64_t t0 = now_ns(), chk = 0;
        for (int r = 0; r < 5; r++) chk = solve_mincost(1000, 8000, u, v, c, ec, 0, 999);
        int64_t dt = (now_ns() - t0) / 5;
        printf("CHECK %lld %lld\n", (long long)chk, (long long)dt);
        free(u); free(v); free(c); free(ec);
    } else if (strcmp(w, "jv") == 0) {
        int64_t *a = malloc(160000 * sizeof(int64_t));
        gen_lsa(a);
        (void)solve_jv(400, a);
        int64_t t0 = now_ns(), chk = 0;
        for (int r = 0; r < 5; r++) chk = solve_jv(400, a);
        int64_t dt = (now_ns() - t0) / 5;
        printf("CHECK %lld %lld\n", (long long)chk, (long long)dt);
        free(a);
    } else if (strcmp(w, "hk") == 0) {
        int32_t *u = malloc(64000 * sizeof(int32_t)), *v = malloc(64000 * sizeof(int32_t));
        gen_bip(u, v);
        (void)solve_hk(8000, 8000, 64000, u, v);
        int64_t t0 = now_ns(), chk = 0;
        for (int r = 0; r < 5; r++) chk = solve_hk(8000, 8000, 64000, u, v);
        int64_t dt = (now_ns() - t0) / 5;
        printf("CHECK %lld %lld\n", (long long)chk, (long long)dt);
        free(u); free(v);
    } else if (strcmp(w, "blossom") == 0) {
        int32_t *u = malloc(900 * sizeof(int32_t)), *v = malloc(900 * sizeof(int32_t));
        gen_blos(u, v);
        (void)solve_blossom(300, 900, u, v);
        int64_t t0 = now_ns(), chk = 0;
        for (int r = 0; r < 20; r++) chk = solve_blossom(300, 900, u, v);
        int64_t dt = (now_ns() - t0) / 20;
        printf("CHECK %lld %lld\n", (long long)chk, (long long)dt);
        free(u); free(v);
    } else if (strcmp(w, "match") == 0) {
        int64_t *a = malloc(160000 * sizeof(int64_t));
        int32_t *bu = malloc(64000 * sizeof(int32_t)), *bv = malloc(64000 * sizeof(int32_t));
        int32_t *nu = malloc(900 * sizeof(int32_t)), *nv = malloc(900 * sizeof(int32_t));
        gen_lsa(a); gen_bip(bu, bv); gen_blos(nu, nv);
        (void)solve_jv(400, a); (void)solve_hk(8000, 8000, 64000, bu, bv); (void)solve_blossom(300, 900, nu, nv);
        int64_t t0 = now_ns(), c1 = 0, c2 = 0, c3 = 0;
        for (int r = 0; r < 3; r++) {
            c1 = solve_jv(400, a);
            c2 = solve_hk(8000, 8000, 64000, bu, bv);
            c3 = solve_blossom(300, 900, nu, nv);
        }
        int64_t dt = (now_ns() - t0) / 3;
        printf("CHECK %lld:%lld:%lld %lld\n", (long long)c1, (long long)c2, (long long)c3, (long long)dt);
        free(a); free(bu); free(bv); free(nu); free(nv);
    } else return 2;
    return 0;
}
