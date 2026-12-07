/* Head-to-head C11 baseline implementing the same STR R-Tree, k-NN, and planar overlay pipeline:
 *   1. Bulk-loaded flat SoA STR R-Tree (fanout 16) + 2,000 box overlap queries
 *   2. Best-first priority-queue exact 10-NN on the 50,000-box STR R-Tree
 *   3. 2D polygon boolean overlay (union + intersection + difference) on 200 64-vertex gear pairs
 * Note: uses fast binary64 orientation without input/output validation (Alien arm runs full validated API).
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static uint64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

static inline double fmin2(double a, double b) { return a < b ? a : b; }
static inline double fmax2(double a, double b) { return a > b ? a : b; }
static inline double norm0(double x) { return x == 0.0 ? 0.0 : x; }

static int isqrt_ceil(int n) {
    if (n <= 1) return n;
    int s = (int)sqrt((double)n);
    while ((int64_t)s * s < (int64_t)n) s++;
    while (s > 1 && (int64_t)(s - 1) * (s - 1) >= (int64_t)n) s--;
    return s;
}

/* ---------------- Flat SoA STR R-Tree (Fanout = 16) ---------------- */

typedef struct {
    int n, nn, root, height;
    double *ibox;  /* 4*n: [x0 | y0 | x1 | y1] */
    int32_t *ids;  /* n */
    double *nbox;  /* 4*nn */
    int32_t *nmeta;/* 3*nn: [start | end | level] */
} RTree;

static inline int id_less(const double *keys, int32_t a, int32_t b) {
    double ka = keys[a], kb = keys[b];
    return ka < kb || (ka == kb && a < b);
}

static void isort_perm(const double *keys, int32_t *p, int lo, int hi) {
    for (int i = lo + 1; i < hi; i++) {
        int32_t iv = p[i];
        double kv = keys[iv];
        int j = i;
        while (j > lo) {
            int32_t pi = p[j - 1];
            double pk = keys[pi];
            if (kv < pk || (kv == pk && iv < pi)) { p[j] = pi; j--; } else break;
        }
        p[j] = iv;
    }
}

static void hsort_sift(const double *keys, int32_t *p, int lo, int root, int sz) {
    for (;;) {
        int left = root * 2 + 1;
        if (left >= sz) break;
        int right = left + 1;
        int best = (right < sz && id_less(keys, p[lo + left], p[lo + right])) ? right : left;
        if (id_less(keys, p[lo + root], p[lo + best])) {
            int32_t tmp = p[lo + root]; p[lo + root] = p[lo + best]; p[lo + best] = tmp;
            root = best;
        } else break;
    }
}

static void hsort_perm(const double *keys, int32_t *p, int lo, int hi) {
    int sz = hi - lo;
    if (sz <= 1) return;
    for (int i = sz / 2 - 1; i >= 0; i--) hsort_sift(keys, p, lo, i, sz);
    for (int end = sz; end > 1; end--) {
        int32_t tmp = p[lo]; p[lo] = p[lo + end - 1]; p[lo + end - 1] = tmp;
        hsort_sift(keys, p, lo, 0, end - 1);
    }
}

static void qselect_perm(const double *keys, int32_t *p, int lo, int hi, int target, int budget) {
    while (hi - lo > 24 && budget > 0) {
        int mid0 = lo + ((hi - lo) >> 1);
        int32_t i0 = p[lo], i1 = p[mid0], i2 = p[hi - 1];
        int32_t pi = id_less(keys, i0, i1)
            ? (id_less(keys, i1, i2) ? i1 : (id_less(keys, i0, i2) ? i2 : i0))
            : (id_less(keys, i0, i2) ? i0 : (id_less(keys, i1, i2) ? i2 : i1));
        double pk = keys[pi];
        int i = lo, j = hi - 1;
        for (;;) {
            while (keys[p[i]] < pk || (keys[p[i]] == pk && p[i] < pi)) i++;
            while (pk < keys[p[j]] || (pk == keys[p[j]] && pi < p[j])) j--;
            if (i >= j) break;
            int32_t t = p[i]; p[i] = p[j]; p[j] = t;
            i++; j--;
        }
        int mid = j + 1;
        if (target < mid) hi = mid; else lo = mid;
        budget--;
    }
    if (hi - lo <= 24) isort_perm(keys, p, lo, hi);
    else hsort_perm(keys, p, lo, hi);
}

static void multiselect_perm(const double *keys, int32_t *p, int lo, int hi, int chunk) {
    int cnt = hi - lo;
    if (cnt <= chunk) return;
    int num_chunks = (cnt + chunk - 1) / chunk;
    int mid = lo + (num_chunks >> 1) * chunk;
    qselect_perm(keys, p, lo, hi, mid, 48);
    multiselect_perm(keys, p, lo, mid, chunk);
    multiselect_perm(keys, p, mid, hi, chunk);
}

static int count_str_nodes(int cur, int fanout) {
    int acc = 0;
    for (;;) {
        int next = (cur + fanout - 1) / fanout;
        acc += next;
        if (next <= 1) return acc;
        cur = next;
    }
}

static RTree rtree_build(const double *boxes, int n) {
    const int M = 16;
    RTree tr;
    tr.n = n;
    tr.nn = count_str_nodes(n, M);
    tr.ibox = (double *)malloc((size_t)n * 4 * sizeof(double));
    tr.ids = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    tr.nbox = (double *)malloc((size_t)tr.nn * 4 * sizeof(double));
    tr.nmeta = (int32_t *)malloc((size_t)tr.nn * 3 * sizeof(int32_t));

    double *kx = (double *)malloc((size_t)n * sizeof(double));
    double *ky = (double *)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        const double *b = boxes + (size_t)i * 4;
        kx[i] = b[0] + 0.5 * (b[2] - b[0]);
        ky[i] = b[1] + 0.5 * (b[3] - b[1]);
        tr.ids[i] = i;
    }
    int leaf_cnt = (n + M - 1) / M;
    int slice_sz = isqrt_ceil(leaf_cnt) * M;
    multiselect_perm(kx, tr.ids, 0, n, slice_sz);
    for (int lo = 0; lo < n; lo += slice_sz) {
        int hi = lo + slice_sz < n ? lo + slice_sz : n;
        multiselect_perm(ky, tr.ids, lo, hi, M);
    }
    free(kx); free(ky);

    for (int i = 0; i < n; i++) {
        const double *b = boxes + (size_t)tr.ids[i] * 4;
        tr.ibox[i] = norm0(b[0]);
        tr.ibox[i + n] = norm0(b[1]);
        tr.ibox[i + 2 * n] = norm0(b[2]);
        tr.ibox[i + 3 * n] = norm0(b[3]);
    }

    int cnt = leaf_cnt;
    double *cbox = (double *)malloc((size_t)cnt * 4 * sizeof(double));
    int32_t *cmeta = (int32_t *)malloc((size_t)cnt * 3 * sizeof(int32_t));
    for (int idx = 0, st = 0; st < n; idx++, st += M) {
        int en = st + M < n ? st + M : n;
        double x0 = tr.ibox[st], y0 = tr.ibox[st + n], x1 = tr.ibox[st + 2 * n], y1 = tr.ibox[st + 3 * n];
        for (int i = st + 1; i < en; i++) {
            x0 = fmin2(x0, tr.ibox[i]); y0 = fmin2(y0, tr.ibox[i + n]);
            x1 = fmax2(x1, tr.ibox[i + 2 * n]); y1 = fmax2(y1, tr.ibox[i + 3 * n]);
        }
        cbox[idx] = x0; cbox[idx + cnt] = y0; cbox[idx + 2 * cnt] = x1; cbox[idx + 3 * cnt] = y1;
        cmeta[idx] = st; cmeta[idx + cnt] = en; cmeta[idx + 2 * cnt] = 0;
    }

    int base = 0, lvl = 1;
    for (;;) {
        if (cnt <= 1) {
            for (int i = 0; i < cnt; i++) {
                tr.nbox[base + i] = cbox[i];
                tr.nbox[base + i + tr.nn] = cbox[i + cnt];
                tr.nbox[base + i + 2 * tr.nn] = cbox[i + 2 * cnt];
                tr.nbox[base + i + 3 * tr.nn] = cbox[i + 3 * cnt];
                tr.nmeta[base + i] = cmeta[i];
                tr.nmeta[base + i + tr.nn] = cmeta[i + cnt];
                tr.nmeta[base + i + 2 * tr.nn] = cmeta[i + 2 * cnt];
            }
            tr.root = base;
            tr.height = lvl;
            free(cbox); free(cmeta);
            break;
        }
        int next_cnt = (cnt + M - 1) / M;
        if (cnt > M) {
            double *lkx = (double *)malloc((size_t)cnt * sizeof(double));
            double *lky = (double *)malloc((size_t)cnt * sizeof(double));
            int32_t *pm = (int32_t *)malloc((size_t)cnt * sizeof(int32_t));
            for (int i = 0; i < cnt; i++) {
                lkx[i] = cbox[i] + 0.5 * (cbox[i + 2 * cnt] - cbox[i]);
                lky[i] = cbox[i + cnt] + 0.5 * (cbox[i + 3 * cnt] - cbox[i + cnt]);
                pm[i] = i;
            }
            int ssz = isqrt_ceil(next_cnt) * M;
            multiselect_perm(lkx, pm, 0, cnt, ssz);
            for (int lo = 0; lo < cnt; lo += ssz) {
                int hi = lo + ssz < cnt ? lo + ssz : cnt;
                multiselect_perm(lky, pm, lo, hi, M);
            }
            double *obox = (double *)malloc((size_t)cnt * 4 * sizeof(double));
            int32_t *ometa = (int32_t *)malloc((size_t)cnt * 3 * sizeof(int32_t));
            for (int i = 0; i < cnt; i++) {
                int u = pm[i];
                obox[i] = cbox[u]; obox[i + cnt] = cbox[u + cnt];
                obox[i + 2 * cnt] = cbox[u + 2 * cnt]; obox[i + 3 * cnt] = cbox[u + 3 * cnt];
                ometa[i] = cmeta[u]; ometa[i + cnt] = cmeta[u + cnt]; ometa[i + 2 * cnt] = cmeta[u + 2 * cnt];
            }
            free(lkx); free(lky); free(pm); free(cbox); free(cmeta);
            cbox = obox; cmeta = ometa;
        }
        for (int i = 0; i < cnt; i++) {
            tr.nbox[base + i] = cbox[i];
            tr.nbox[base + i + tr.nn] = cbox[i + cnt];
            tr.nbox[base + i + 2 * tr.nn] = cbox[i + 2 * cnt];
            tr.nbox[base + i + 3 * tr.nn] = cbox[i + 3 * cnt];
            tr.nmeta[base + i] = cmeta[i];
            tr.nmeta[base + i + tr.nn] = cmeta[i + cnt];
            tr.nmeta[base + i + 2 * tr.nn] = cmeta[i + 2 * cnt];
        }
        double *pbox = (double *)malloc((size_t)next_cnt * 4 * sizeof(double));
        int32_t *pmeta = (int32_t *)malloc((size_t)next_cnt * 3 * sizeof(int32_t));
        for (int idx = 0, st = 0; st < cnt; idx++, st += M) {
            int en = st + M < cnt ? st + M : cnt;
            double x0 = cbox[st], y0 = cbox[st + cnt], x1 = cbox[st + 2 * cnt], y1 = cbox[st + 3 * cnt];
            for (int i = st + 1; i < en; i++) {
                x0 = fmin2(x0, cbox[i]); y0 = fmin2(y0, cbox[i + cnt]);
                x1 = fmax2(x1, cbox[i + 2 * cnt]); y1 = fmax2(y1, cbox[i + 3 * cnt]);
            }
            pbox[idx] = x0; pbox[idx + next_cnt] = y0;
            pbox[idx + 2 * next_cnt] = x1; pbox[idx + 3 * next_cnt] = y1;
            pmeta[idx] = base + st; pmeta[idx + next_cnt] = base + en; pmeta[idx + 2 * next_cnt] = lvl;
        }
        free(cbox); free(cmeta);
        cbox = pbox; cmeta = pmeta;
        base += cnt; cnt = next_cnt; lvl++;
    }
    return tr;
}

static void rtree_free(RTree *tr) {
    free(tr->ibox); free(tr->ids); free(tr->nbox); free(tr->nmeta);
}

static void sort_i32(int32_t *v, int lo, int hi) {
    if (hi - lo <= 24) {
        for (int i = lo + 1; i < hi; i++) {
            int32_t x = v[i]; int j = i;
            while (j > lo && x < v[j - 1]) { v[j] = v[j - 1]; j--; }
            v[j] = x;
        }
        return;
    }
    int32_t piv = v[lo + ((hi - lo) >> 1)];
    int i = lo, j = hi - 1;
    for (;;) {
        while (v[i] < piv) i++;
        while (piv < v[j]) j--;
        if (i >= j) break;
        int32_t t = v[i]; v[i] = v[j]; v[j] = t;
        i++; j--;
    }
    sort_i32(v, lo, j + 1);
    sort_i32(v, j + 1, hi);
}

static int rtree_query_box(const RTree *tr, double qx0, double qy0, double qx1, double qy1,
                           int32_t **out_buf, int *out_cap) {
    int n = tr->n, nn = tr->nn, root = tr->root;
    const double *nb = tr->nbox, *ib = tr->ibox;
    const int32_t *nm = tr->nmeta, *ids = tr->ids;
    if (n == 0 || nb[root] > qx1 || nb[root + 2 * nn] < qx0 ||
        nb[root + nn] > qy1 || nb[root + 3 * nn] < qy0) return 0;
    int32_t stk[256];
    int top = 0, cnt = 0;
    stk[top++] = root;
    while (top > 0) {
        int u = stk[--top];
        int st = nm[u], en = nm[u + nn], lv = nm[u + 2 * nn];
        if (lv == 0) {
            for (int i = st; i < en; i++) {
                if (ib[i] <= qx1 && ib[i + 2 * n] >= qx0 && ib[i + n] <= qy1 && ib[i + 3 * n] >= qy0) {
                    if (cnt == *out_cap) {
                        *out_cap = *out_cap ? (*out_cap * 2) : 128;
                        *out_buf = (int32_t *)realloc(*out_buf, (size_t)(*out_cap) * sizeof(int32_t));
                    }
                    (*out_buf)[cnt++] = ids[i];
                }
            }
        } else {
            for (int i = st; i < en; i++) {
                if (nb[i] <= qx1 && nb[i + 2 * nn] >= qx0 && nb[i + nn] <= qy1 && nb[i + 3 * nn] >= qy0) {
                    stk[top++] = i;
                }
            }
        }
    }
    sort_i32(*out_buf, 0, cnt);
    return cnt;
}

typedef struct { double d; int32_t tag; } HeapItem;

static inline double box_dist(double qx, double qy, double x0, double y0, double x1, double y1) {
    double dx = qx < x0 ? (x0 - qx) : (qx > x1 ? (qx - x1) : 0.0);
    double dy = qy < y0 ? (y0 - qy) : (qy > y1 ? (qy - y1) : 0.0);
    return sqrt(dx * dx + dy * dy);
}

static inline int hless(HeapItem a, HeapItem b) {
    return a.d < b.d || (a.d == b.d && a.tag < b.tag);
}

static void hpush(HeapItem **h, int *sz, int *cap, double d, int32_t tag) {
    if (*sz == *cap) {
        *cap = *cap ? (*cap * 2) : 256;
        *h = (HeapItem *)realloc(*h, (size_t)(*cap) * sizeof(HeapItem));
    }
    HeapItem it = {d, tag};
    int i = (*sz)++;
    while (i > 0) {
        int p = (i - 1) >> 1;
        if (hless(it, (*h)[p])) { (*h)[i] = (*h)[p]; i = p; } else break;
    }
    (*h)[i] = it;
}

static HeapItem hpop(HeapItem *h, int *sz) {
    HeapItem top = h[0];
    HeapItem last = h[--(*sz)];
    int n = *sz, i = 0;
    for (;;) {
        int l = i * 2 + 1;
        if (l >= n) break;
        int r = l + 1;
        int b = (r < n && hless(h[r], h[l])) ? r : l;
        if (hless(h[b], last)) { h[i] = h[b]; i = b; } else break;
    }
    if (n > 0) h[i] = last;
    return top;
}

static int rtree_knn(const RTree *tr, double qx, double qy, int k,
                     int32_t *out_ids, double *out_dists, HeapItem **hbuf, int *hcap) {
    int n = tr->n, nn = tr->nn, root = tr->root;
    int need = k < n ? k : n;
    if (need == 0) return 0;
    const double *nb = tr->nbox, *ib = tr->ibox;
    const int32_t *nm = tr->nmeta, *ids = tr->ids;
    int hsz = 0, found = 0;
    double rd = box_dist(qx, qy, nb[root], nb[root + nn], nb[root + 2 * nn], nb[root + 3 * nn]);
    hpush(hbuf, &hsz, hcap, rd, -1 - root);
    while (found < need && hsz > 0) {
        HeapItem cur = hpop(*hbuf, &hsz);
        if (cur.tag >= 0) {
            out_ids[found] = cur.tag;
            out_dists[found] = cur.d;
            found++;
        } else {
            int u = -1 - cur.tag;
            int st = nm[u], en = nm[u + nn], lv = nm[u + 2 * nn];
            if (lv == 0) {
                for (int i = st; i < en; i++) {
                    double d = box_dist(qx, qy, ib[i], ib[i + n], ib[i + 2 * n], ib[i + 3 * n]);
                    hpush(hbuf, &hsz, hcap, d, ids[i]);
                }
            } else {
                for (int i = st; i < en; i++) {
                    double d = box_dist(qx, qy, nb[i], nb[i + nn], nb[i + 2 * nn], nb[i + 3 * nn]);
                    hpush(hbuf, &hsz, hcap, d, -1 - i);
                }
            }
        }
    }
    return found;
}

/* ---------------- Exact 2D Polygon Boolean Overlay ---------------- */

static inline int orient2d_fast(double ax, double ay, double bx, double by, double cx, double cy) {
    if ((ax == cx && ay == cy) || (bx == cx && by == cy)) return 0;
    double l = (ax - cx) * (by - cy);
    double r = (ay - cy) * (bx - cx);
    double d = l - r;
    double b = 3.330669073875472e-16 * (fabs(l) + fabs(r)) + 1.0e-300;
    if (d > b) return 1;
    if (d < -b) return -1;
    long double dl = ((long double)ax - (long double)cx) * ((long double)by - (long double)cy)
                   - ((long double)ay - (long double)cy) * ((long double)bx - (long double)cx);
    return dl > 0 ? 1 : (dl < 0 ? -1 : 0);
}

static inline int pt_strictly_on_seg(double ax, double ay, double bx, double by, double px, double py) {
    if ((px == ax && py == ay) || (px == bx && py == by)) return 0;
    return fmin2(ax, bx) <= px && px <= fmax2(ax, bx) &&
           fmin2(ay, by) <= py && py <= fmax2(ay, by) &&
           orient2d_fast(ax, ay, bx, by, px, py) == 0;
}

typedef struct { int32_t cu, cv, dA, dB, oe; } Seg5;
typedef struct { int32_t u, v; } Edge2;

static int cmp_seg5(const void *a, const void *b) {
    const Seg5 *x = (const Seg5 *)a, *y = (const Seg5 *)b;
    if (x->cu != y->cu) return x->cu < y->cu ? -1 : 1;
    if (x->cv != y->cv) return x->cv < y->cv ? -1 : 1;
    return 0;
}

static int uf_find(int32_t *uf, int32_t x) {
    while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; }
    return x;
}

static inline int v_less(const double *vx, const double *vy, int32_t a, int32_t b) {
    if (vx[a] != vx[b]) return vx[a] < vx[b];
    return vy[a] < vy[b];
}

static inline int vec_half(double dx, double dy) {
    return (dy > 0.0 || (dy == 0.0 && dx > 0.0)) ? 0 : 1;
}

static inline int angle_ccw_less(const double *vx, const double *vy, int32_t v, int32_t a, int32_t b) {
    int ha = vec_half(vx[a] - vx[v], vy[a] - vy[v]);
    int hb = vec_half(vx[b] - vx[v], vy[b] - vy[v]);
    if (ha != hb) return ha < hb;
    return orient2d_fast(vx[v], vy[v], vx[a], vy[a], vx[b], vy[b]) > 0;
}

static double ring_signed_area(const double *rx, const double *ry, int n) {
    if (n < 3) return 0.0;
    double x0 = rx[0], y0 = ry[0], acc = 0.0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1 == n) ? 0 : i + 1;
        acc += (rx[i] - x0) * (ry[j] - y0) - (rx[j] - x0) * (ry[i] - y0);
    }
    return 0.5 * acc;
}

typedef struct { int rings; double area; } BoolOut;

static BoolOut poly_bool_pair(const double *ca, int na, const double *cb, int nb, int op) {
    int E = na + nb;
    double *ax = (double *)malloc((size_t)E * sizeof(double));
    double *ay = (double *)malloc((size_t)E * sizeof(double));
    double *bx = (double *)malloc((size_t)E * sizeof(double));
    double *by = (double *)malloc((size_t)E * sizeof(double));
    double *xmins = (double *)malloc((size_t)E * sizeof(double));
    double *ymins = (double *)malloc((size_t)E * sizeof(double));
    int32_t *epoly = (int32_t *)malloc((size_t)E * sizeof(int32_t));
    int32_t *ordx = (int32_t *)malloc((size_t)E * sizeof(int32_t));
    int32_t *ordy = (int32_t *)malloc((size_t)E * sizeof(int32_t));
    for (int i = 0; i < na; i++) {
        int j = (i + 1 == na) ? 0 : i + 1;
        ax[i] = ca[2 * i]; ay[i] = ca[2 * i + 1];
        bx[i] = ca[2 * j]; by[i] = ca[2 * j + 1];
        xmins[i] = fmin2(ax[i], bx[i]); ymins[i] = fmin2(ay[i], by[i]);
        epoly[i] = 0; ordx[i] = i; ordy[i] = i;
    }
    for (int i = 0; i < nb; i++) {
        int j = (i + 1 == nb) ? 0 : i + 1;
        int e = na + i;
        ax[e] = cb[2 * i]; ay[e] = cb[2 * i + 1];
        bx[e] = cb[2 * j]; by[e] = cb[2 * j + 1];
        xmins[e] = fmin2(ax[e], bx[e]); ymins[e] = fmin2(ay[e], by[e]);
        epoly[e] = 1; ordx[e] = e; ordy[e] = e;
    }
    isort_perm(xmins, ordx, 0, E);
    isort_perm(ymins, ordy, 0, E);
    double *pmaxx = (double *)malloc((size_t)E * sizeof(double));
    double *pmaxy = (double *)malloc((size_t)E * sizeof(double));
    for (int i = 0; i < E; i++) {
        int e = ordx[i];
        double mx = fmax2(ax[e], bx[e]);
        pmaxx[i] = (i == 0 || mx > pmaxx[i - 1]) ? mx : pmaxx[i - 1];
        int ey = ordy[i];
        double my = fmax2(ay[ey], by[ey]);
        pmaxy[i] = (i == 0 || my > pmaxy[i - 1]) ? my : pmaxy[i - 1];
    }

    int pcap = 256, pcnt = 0, ncross = 0;
    Edge2 *pairs = (Edge2 *)malloc((size_t)pcap * sizeof(Edge2));
    for (int si = 0; si < E; si++) {
        int e = ordx[si];
        double exmax = fmax2(ax[e], bx[e]), eymin = fmin2(ay[e], by[e]), eymax = fmax2(ay[e], by[e]);
        for (int sj = si + 1; sj < E; sj++) {
            int f = ordx[sj];
            if (xmins[f] > exmax) break;
            if (epoly[e] == epoly[f]) continue;
            if (ymins[f] > eymax || fmax2(ay[f], by[f]) < eymin) continue;
            int o1 = orient2d_fast(ax[e], ay[e], bx[e], by[e], ax[f], ay[f]);
            int o2 = orient2d_fast(ax[e], ay[e], bx[e], by[e], bx[f], by[f]);
            int o3 = orient2d_fast(ax[f], ay[f], bx[f], by[f], ax[e], ay[e]);
            int o4 = orient2d_fast(ax[f], ay[f], bx[f], by[f], bx[e], by[e]);
            if (o1 * o2 < 0 && o3 * o4 < 0) {
                if (pcnt == pcap) { pcap *= 2; pairs = (Edge2 *)realloc(pairs, (size_t)pcap * sizeof(Edge2)); }
                pairs[pcnt++] = (Edge2){e, f};
                ncross++;
            } else if ((o1 == 0 && pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f])) ||
                       (o2 == 0 && pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], bx[f], by[f])) ||
                       (o3 == 0 && pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e])) ||
                       (o4 == 0 && pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], bx[e], by[e]))) {
                if (pcnt == pcap) { pcap *= 2; pairs = (Edge2 *)realloc(pairs, (size_t)pcap * sizeof(Edge2)); }
                pairs[pcnt++] = (Edge2){e, -1 - f};
            }
        }
    }

    int V = 2 * E + ncross;
    double *vx = (double *)malloc((size_t)V * sizeof(double));
    double *vy = (double *)malloc((size_t)V * sizeof(double));
    for (int i = 0; i < E; i++) {
        vx[2 * i] = ax[i]; vy[2 * i] = ay[i];
        vx[2 * i + 1] = bx[i]; vy[2 * i + 1] = by[i];
    }
    int spcap = 2 * E + 2 * ncross + 64, spcnt = 0;
    Edge2 *splits = (Edge2 *)malloc((size_t)spcap * sizeof(Edge2));
    for (int i = 0; i < E; i++) {
        splits[spcnt++] = (Edge2){i, 2 * i};
        splits[spcnt++] = (Edge2){i, 2 * i + 1};
    }
    int vid = 2 * E;
    for (int i = 0; i < pcnt; i++) {
        int e = pairs[i].u, fraw = pairs[i].v;
        if (fraw >= 0) {
            int f = fraw;
            double dx1 = bx[e] - ax[e], dy1 = by[e] - ay[e];
            double dx2 = bx[f] - ax[f], dy2 = by[f] - ay[f];
            double det = dx1 * dy2 - dy1 * dx2;
            double te = ((ax[f] - ax[e]) * dy2 - (ay[f] - ay[e]) * dx2) / det;
            if (te < 0.0) te = 0.0; else if (te > 1.0) te = 1.0;
            vx[vid] = norm0(ax[e] == bx[e] ? ax[e] : (ax[f] == bx[f] ? ax[f] : ax[e] + te * dx1));
            vy[vid] = norm0(ay[e] == by[e] ? ay[e] : (ay[f] == by[f] ? ay[f] : ay[e] + te * dy1));
            if (spcnt + 2 > spcap) { spcap *= 2; splits = (Edge2 *)realloc(splits, (size_t)spcap * sizeof(Edge2)); }
            splits[spcnt++] = (Edge2){e, vid};
            splits[spcnt++] = (Edge2){f, vid};
            vid++;
        } else {
            int f = -1 - fraw;
            if (spcnt + 4 > spcap) { spcap *= 2; splits = (Edge2 *)realloc(splits, (size_t)spcap * sizeof(Edge2)); }
            if (pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f])) splits[spcnt++] = (Edge2){e, 2 * f};
            if (pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], bx[f], by[f])) splits[spcnt++] = (Edge2){e, 2 * f + 1};
            if (pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e])) splits[spcnt++] = (Edge2){f, 2 * e};
            if (pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], bx[e], by[e])) splits[spcnt++] = (Edge2){f, 2 * e + 1};
        }
    }

    int32_t *vord = (int32_t *)malloc((size_t)V * sizeof(int32_t));
    int32_t *uf = (int32_t *)malloc((size_t)V * sizeof(int32_t));
    for (int i = 0; i < V; i++) { vord[i] = i; uf[i] = i; }
    if (V <= 24) isort_perm(vx, vord, 0, V); else hsort_perm(vx, vord, 0, V);
    for (int i = 0; i < V; i++) {
        int va = vord[i];
        double x = vx[va], y = vy[va];
        double tx = 1.0e-12 * fmax2(1.0, fabs(x)), ty = 1.0e-12 * fmax2(1.0, fabs(y));
        for (int j = i + 1; j < V; j++) {
            int vb = vord[j];
            if (vx[vb] - x > tx) break;
            if (fabs(vy[vb] - y) <= ty) {
                int ra = uf_find(uf, va), rb = uf_find(uf, vb);
                if (ra != rb) {
                    if (ra < rb) uf[rb] = ra; else uf[ra] = rb;
                }
            }
        }
    }
    for (int i = 0; i < V; i++) uf[i] = uf_find(uf, i);

    int32_t *offs = (int32_t *)calloc((size_t)(E + 1), sizeof(int32_t));
    for (int i = 0; i < spcnt; i++) offs[splits[i].u + 1]++;
    for (int i = 0; i < E; i++) offs[i + 1] += offs[i];
    int32_t *curs = (int32_t *)malloc((size_t)(E + 1) * sizeof(int32_t));
    memcpy(curs, offs, (size_t)(E + 1) * sizeof(int32_t));
    int32_t *buckets = (int32_t *)malloc((size_t)spcnt * sizeof(int32_t));
    for (int i = 0; i < spcnt; i++) buckets[curs[splits[i].u]++] = uf[splits[i].v];

    Seg5 *raw = (Seg5 *)malloc((size_t)spcnt * sizeof(Seg5));
    int rcnt = 0;
    for (int e = 0; e < E; e++) {
        int lo = offs[e], hi = offs[e + 1];
        int fwd = (ax[e] < bx[e] || (ax[e] == bx[e] && ay[e] < by[e]));
        for (int i = lo + 1; i < hi; i++) {
            int32_t val = buckets[i];
            int j = i;
            while (j > lo) {
                int32_t prev = buckets[j - 1];
                int less = fwd ? v_less(vx, vy, val, prev) : v_less(vx, vy, prev, val);
                if (less) { buckets[j] = prev; j--; } else break;
            }
            buckets[j] = val;
        }
        for (int i = lo; i + 1 < hi; i++) {
            int32_t u = buckets[i], v = buckets[i + 1];
            if (u == v) continue;
            int lt = v_less(vx, vy, u, v);
            int32_t cu = lt ? u : v, cv = lt ? v : u, dir = lt ? 1 : -1;
            int p = epoly[e];
            raw[rcnt++] = (Seg5){cu, cv, p == 0 ? dir : 0, p == 1 ? dir : 0, e};
        }
    }
    qsort(raw, (size_t)rcnt, sizeof(Seg5), cmp_seg5);

    Seg5 *msegs = (Seg5 *)malloc((size_t)(rcnt > 0 ? rcnt : 1) * sizeof(Seg5));
    int mcnt = 0;
    for (int i = 0; i < rcnt; ) {
        int32_t cu = raw[i].cu, cv = raw[i].cv, dA = raw[i].dA, dB = raw[i].dB, oe = raw[i].oe;
        int j = i + 1;
        while (j < rcnt && raw[j].cu == cu && raw[j].cv == cv) { dA += raw[j].dA; dB += raw[j].dB; j++; }
        if (dA != 0 || dB != 0) msegs[mcnt++] = (Seg5){cu, cv, dA, dB, oe};
        i = j;
    }

    Edge2 *oute = (Edge2 *)malloc((size_t)(mcnt > 0 ? mcnt : 1) * sizeof(Edge2));
    int ocnt = 0;
    for (int i = 0; i < mcnt; i++) {
        int32_t cu = msegs[i].cu, cv = msegs[i].cv, dA = msegs[i].dA, dB = msegs[i].dB, oe = msegs[i].oe;
        double ux = vx[cu], uy = vy[cu], wx = vx[cv], wy = vy[cv];
        double mx = ux + 0.5 * (wx - ux), my = uy + 0.5 * (wy - uy);
        int vert = (ux == wx);
        int wAL, wBL, wAR, wBR;
        if (vert) {
            int lo = 0, hi = E;
            double tgt = my + 1.0e-12;
            while (lo < hi) { int md = (lo + hi) >> 1; if (ymins[ordy[md]] <= tgt) lo = md + 1; else hi = md; }
            wAL = 0; wBL = 0;
            for (int k = lo - 1; k >= 0; k--) {
                if (pmaxy[k] <= my - 1.0e-12) break;
                int f = ordy[k];
                if (f == oe) continue;
                int up = ay[f] < by[f];
                double ly = up ? ay[f] : by[f], uy0 = up ? by[f] : ay[f];
                if (ly == uy0 || my < ly || my >= uy0) continue;
                double lx = up ? ax[f] : bx[f], ux0 = up ? bx[f] : ax[f];
                if (orient2d_fast(lx, ly, ux0, uy0, mx, my) < 0) {
                    int dw = up ? -1 : 1;
                    if (epoly[f] == 0) wAL += dw; else wBL += dw;
                }
            }
            wAR = wAL - dA; wBR = wBL - dB;
        } else {
            int lo = 0, hi = E;
            double tgt = mx + 1.0e-12;
            while (lo < hi) { int md = (lo + hi) >> 1; if (xmins[ordx[md]] <= tgt) lo = md + 1; else hi = md; }
            wAR = 0; wBR = 0;
            for (int k = lo - 1; k >= 0; k--) {
                if (pmaxx[k] <= mx - 1.0e-12) break;
                int f = ordx[k];
                if (f == oe) continue;
                int l2r = ax[f] < bx[f];
                double lx = l2r ? ax[f] : bx[f], rx = l2r ? bx[f] : ax[f];
                if (lx == rx || mx < lx || mx >= rx) continue;
                double ly = l2r ? ay[f] : by[f], ry = l2r ? by[f] : ay[f];
                if (fmin2(ly, ry) > my) continue;
                int below = (fmax2(ly, ry) < my) || (orient2d_fast(lx, ly, rx, ry, mx, my) > 0);
                if (below) {
                    int dw = l2r ? 1 : -1;
                    if (epoly[f] == 0) wAR += dw; else wBR += dw;
                }
            }
            wAL = wAR + dA; wBL = wBR + dB;
        }
        int inAL = wAL != 0, inBL = wBL != 0, inAR = wAR != 0, inBR = wBR != 0;
        int outL = (op == 0) ? (inAL || inBL) : (op == 1 ? (inAL && inBL) : (inAL && !inBL));
        int outR = (op == 0) ? (inAR || inBR) : (op == 1 ? (inAR && inBR) : (inAR && !inBR));
        if (outL && !outR) oute[ocnt++] = (Edge2){cu, cv};
        else if (!outL && outR) oute[ocnt++] = (Edge2){cv, cu};
    }

    BoolOut res = {0, 0.0};
    if (ocnt > 0) {
        int32_t *head = (int32_t *)calloc((size_t)(V + 1), sizeof(int32_t));
        for (int i = 0; i < ocnt; i++) head[oute[i].u + 1]++;
        for (int i = 0; i < V; i++) head[i + 1] += head[i];
        int32_t *acur = (int32_t *)malloc((size_t)(V + 1) * sizeof(int32_t));
        memcpy(acur, head, (size_t)(V + 1) * sizeof(int32_t));
        int32_t *adj = (int32_t *)malloc((size_t)ocnt * sizeof(int32_t));
        for (int i = 0; i < ocnt; i++) adj[acur[oute[i].u]++] = i;
        for (int v = 0; v < V; v++) {
            int lo = head[v], hi = head[v + 1];
            if (hi - lo > 1) {
                for (int i = lo + 1; i < hi; i++) {
                    int32_t ev = adj[i]; int j = i;
                    while (j > lo && angle_ccw_less(vx, vy, v, oute[ev].v, oute[adj[j - 1]].v)) {
                        adj[j] = adj[j - 1]; j--;
                    }
                    adj[j] = ev;
                }
            }
        }
        uint8_t *used = (uint8_t *)calloc((size_t)ocnt, 1);
        int32_t *stk = (int32_t *)malloc((size_t)(ocnt + 2) * sizeof(int32_t));
        int32_t *sprev = (int32_t *)malloc((size_t)(ocnt + 2) * sizeof(int32_t));
        int32_t *instk = (int32_t *)malloc((size_t)V * sizeof(int32_t));
        double *rx = (double *)malloc((size_t)(ocnt + 2) * sizeof(double));
        double *ry = (double *)malloc((size_t)(ocnt + 2) * sizeof(double));
        for (int i = 0; i < V; i++) instk[i] = -1;
        for (int e0 = 0; e0 < ocnt; e0++) {
            if (used[e0]) continue;
            int32_t u0 = oute[e0].u;
            int top = 1, cur_e = e0;
            stk[0] = u0; sprev[0] = -1; instk[u0] = 0;
            while (cur_e >= 0) {
                int32_t u = oute[cur_e].u, v = oute[cur_e].v;
                used[cur_e] = 1;
                int pos = instk[v];
                if (pos >= 0) {
                    int cnt = top - pos;
                    if (cnt >= 3) {
                        for (int k = 0; k < cnt; k++) { rx[k] = vx[stk[pos + k]]; ry[k] = vy[stk[pos + k]]; }
                        double a = ring_signed_area(rx, ry, cnt);
                        if (a != 0.0) { res.rings++; res.area += a; }
                    }
                    if (pos == 0) {
                        for (int k = 0; k < top; k++) instk[stk[k]] = -1;
                        break;
                    }
                    for (int k = pos + 1; k < top; k++) instk[stk[k]] = -1;
                    top = pos + 1;
                    u = sprev[pos];
                } else {
                    stk[top] = v; sprev[top] = u; instk[v] = top; top++;
                }
                int lo = head[v], hi = head[v + 1], deg = hi - lo;
                cur_e = -1;
                if (deg == 1) {
                    if (!used[adj[lo]]) cur_e = adj[lo];
                } else if (deg > 1) {
                    int bpos = lo;
                    while (bpos < hi && !angle_ccw_less(vx, vy, v, u, oute[adj[bpos]].v)) bpos++;
                    int idx = (bpos - lo == 0) ? (deg - 1) : (bpos - lo - 1);
                    for (int r = 0; r < deg; r++) {
                        int32_t cand = adj[lo + idx];
                        if (!used[cand]) { cur_e = cand; break; }
                        idx = (idx == 0) ? (deg - 1) : (idx - 1);
                    }
                }
                if (cur_e < 0) { for (int k = 0; k < top; k++) instk[stk[k]] = -1; }
            }
        }
        free(head); free(acur); free(adj); free(used);
        free(stk); free(sprev); free(instk); free(rx); free(ry);
    }

    free(ax); free(ay); free(bx); free(by); free(xmins); free(ymins);
    free(epoly); free(ordx); free(ordy); free(pmaxx); free(pmaxy);
    free(pairs); free(vx); free(vy); free(splits); free(vord); free(uf);
    free(offs); free(curs); free(buckets); free(raw); free(msegs); free(oute);
    return res;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s <fixture.bin>\n", argv[0]); return 2; }
    FILE *fp = fopen(argv[1], "rb");
    if (!fp) { perror("fopen"); return 1; }
    const size_t total_f64 = 263200;
    double *data = (double *)malloc(total_f64 * sizeof(double));
    if (fread(data, sizeof(double), total_f64, fp) != total_f64) {
        fprintf(stderr, "short fixture read\n"); fclose(fp); free(data); return 1;
    }
    fclose(fp);

    const double *boxes = data;
    const double *qboxes = data + 200000;
    const double *qpts = data + 208000;
    const double *gears = data + 212000;

    uint64_t t0 = now_ns();
    RTree tr = rtree_build(boxes, 50000);
    int32_t *qbuf = NULL;
    int qcap = 0;
    int64_t bhits = 0, bhash = 0;
    for (int q = 0; q < 2000; q++) {
        const double *qb = qboxes + (size_t)q * 4;
        int m = rtree_query_box(&tr, qb[0], qb[1], qb[2], qb[3], &qbuf, &qcap);
        bhits += m;
        for (int i = 0; i < m; i++) bhash = (bhash * 131 + (q + 1) * 17 + qbuf[i]) & 2147483647LL;
    }
    uint64_t t1 = now_ns();

    HeapItem *hbuf = NULL;
    int hcap = 0;
    int32_t kids[10];
    double kdists[10];
    int64_t khash = 0;
    double kdsum = 0.0;
    for (int q = 0; q < 2000; q++) {
        int m = rtree_knn(&tr, qpts[2 * q], qpts[2 * q + 1], 10, kids, kdists, &hbuf, &hcap);
        for (int i = 0; i < m; i++) {
            khash = (khash * 131 + 1 + kids[i]) & 2147483647LL;
            kdsum += kdists[i];
        }
    }
    uint64_t t2 = now_ns();

    int64_t brings = 0;
    double basum = 0.0;
    for (int i = 0; i < 200; i++) {
        const double *ca = gears + (size_t)i * 256;
        const double *cb = ca + 128;
        BoolOut u = poly_bool_pair(ca, 64, cb, 64, 0);
        BoolOut inter = poly_bool_pair(ca, 64, cb, 64, 1);
        BoolOut diff = poly_bool_pair(ca, 64, cb, 64, 2);
        brings += u.rings + inter.rings + diff.rings;
        basum += u.area + inter.area + diff.area;
    }
    uint64_t t3 = now_ns();

    int64_t kq = (int64_t)(kdsum * 10000.0 + 0.5);
    int64_t bq = (int64_t)(basum * 10000.0 + 0.5);
    printf("%llu %llu %llu %lld:%lld %lld:%lld %lld:%lld\n",
           (unsigned long long)(t1 - t0), (unsigned long long)(t2 - t1), (unsigned long long)(t3 - t2),
           (long long)bhits, (long long)bhash, (long long)khash, (long long)kq,
           (long long)brings, (long long)bq);

    free(qbuf); free(hbuf); rtree_free(&tr); free(data);
    return 0;
}
