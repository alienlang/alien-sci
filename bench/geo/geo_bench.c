/* bench/geo/geo_bench.c -- C -O3 arm of the exp.geo cross-language benchmark (see bench/geo/run.aln).
 * Same data (shared 48-bit LCG), same algorithms (bucket sort of (k1, k2, id) triples, STR packing, best-first
 * k-NN, Delaunator sweep with exact predicates, monotone chain, crossing-number PIP, validating WKB codec) and the
 * same RESULT line as bench/geo/geo_bench.aln.  Build: cc -O3 -o geo_bench_c geo_bench.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static uint64_t lcg(uint64_t s) { return (s * 25214903917ULL + 11ULL) & ((1ULL << 48) - 1); }
static double u01(uint64_t s) { return (double)(s >> 16) / 4294967296.0; }
static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec * 1e3 + ts.tv_nsec / 1e6;
}
static void *xmalloc(size_t n) {
  void *p = malloc(n ? n : 1);
  if (!p) { fprintf(stderr, "out of memory\n"); exit(1); }
  return p;
}
static void gen_points(double *out, int n, uint64_t s) {
  for (int i = 0; i < 2 * n; i++) { s = lcg(s); out[i] = 1000.0 * u01(s); }
}

/* ---------------------------------------------------------------- exact predicates (expansion arithmetic) */
#define SPLITTER 134217729.0
static void two_sum(double a, double b, double *x, double *y) {
  double s = a + b, bv = s - a, av = s - bv;
  *x = s; *y = (a - av) + (b - bv);
}
static void split(double a, double *hi, double *lo) {
  double c = SPLITTER * a, ab = c - a;
  *hi = c - ab; *lo = a - *hi;
}
static void two_prod(double a, double b, double *x, double *y) {
  double p = a * b, ah, al, bh, bl;
  split(a, &ah, &al); split(b, &bh, &bl);
  double e1 = p - ah * bh, e2 = e1 - al * bh, e3 = e2 - ah * bl;
  *x = p; *y = al * bl - e3;
}
/* h = e + b (zero-eliminated); returns length */
static int grow(int n, const double *e, double b, double *h) {
  double q = b, Q, hh; int k = 0;
  for (int i = 0; i < n; i++) { two_sum(q, e[i], &Q, &hh); q = Q; if (hh != 0.0) h[k++] = hh; }
  if (q != 0.0 || k == 0) h[k++] = q;
  return k;
}
/* h = e + f */
static int exp_sum(int en, const double *e, int fn, const double *f, double *h) {
  double *t = xmalloc(sizeof(double) * (en + fn + 1));
  int n = en; memcpy(h, e, sizeof(double) * en);
  for (int i = 0; i < fn; i++) { n = grow(n, h, f[i], t); memcpy(h, t, sizeof(double) * n); }
  free(t);
  return n;
}
/* h = e * b */
static int exp_scale(int en, const double *e, double b, double *h) {
  double *t = xmalloc(sizeof(double) * (2 * en + 2));
  int n = 1; h[0] = 0.0;
  for (int i = 0; i < en; i++) {
    double x, y; two_prod(e[i], b, &x, &y);
    n = grow(n, h, y, t); memcpy(h, t, sizeof(double) * n);
    n = grow(n, h, x, t); memcpy(h, t, sizeof(double) * n);
  }
  free(t);
  return n;
}
static int exp_sign(int n, const double *e) {
  for (int i = n - 1; i >= 0; i--) if (e[i] != 0.0) return e[i] > 0 ? 1 : -1;
  return 0;
}
static int orient_exact(double ax, double ay, double bx, double by, double cx, double cy) {
  double t[12], h[16], g[16]; int n = 0;
  two_prod(ax, by, &t[0], &t[1]); two_prod(-ax, cy, &t[2], &t[3]); two_prod(-cx, by, &t[4], &t[5]);
  two_prod(-ay, bx, &t[6], &t[7]); two_prod(ay, cx, &t[8], &t[9]); two_prod(cy, bx, &t[10], &t[11]);
  h[0] = 0.0; n = 1;
  for (int i = 0; i < 12; i++) { n = grow(n, h, t[i], g); memcpy(h, g, sizeof(double) * n); }
  return exp_sign(n, h);
}
/* 2x2 minor a.x * b.y - b.x * a.y as an expansion (<= 4 terms) */
static int minor2(double ax, double ay, double bx, double by, double *h) {
  double t[4], g[8]; int n = 1; h[0] = 0.0;
  two_prod(ax, by, &t[0], &t[1]); two_prod(-bx, ay, &t[2], &t[3]);
  for (int i = 0; i < 4; i++) { n = grow(n, h, t[i], g); memcpy(h, g, sizeof(double) * n); }
  return n;
}
static int lift_term(int n, const double *m, double x, double y, double sgn, double *out) {
  double a[64], b[128], c[64], d[128];
  int na = exp_scale(n, m, x, a), nb = exp_scale(na, a, sgn * x, b);
  int nc = exp_scale(n, m, y, c), nd = exp_scale(nc, c, sgn * y, d);
  return exp_sum(nb, b, nd, d, out);
}
static int incircle_exact(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
  double ab[8], bc[8], cd[8], da[8], ac[8], bd[8], t8[16], abc[24], bcd[24], cda[24], dab[24];
  int nab = minor2(ax, ay, bx, by, ab), nbc = minor2(bx, by, cx, cy, bc), ncd = minor2(cx, cy, dx, dy, cd);
  int nda = minor2(dx, dy, ax, ay, da), nac = minor2(ax, ay, cx, cy, ac), nbd = minor2(bx, by, dx, dy, bd);
  int n8 = exp_sum(ncd, cd, nda, da, t8), ncda = exp_sum(n8, t8, nac, ac, cda);
  n8 = exp_sum(nda, da, nab, ab, t8); int ndab = exp_sum(n8, t8, nbd, bd, dab);
  for (int i = 0; i < nbd; i++) bd[i] = -bd[i];
  for (int i = 0; i < nac; i++) ac[i] = -ac[i];
  n8 = exp_sum(nab, ab, nbc, bc, t8); int nabc = exp_sum(n8, t8, nac, ac, abc);
  n8 = exp_sum(nbc, bc, ncd, cd, t8); int nbcd = exp_sum(n8, t8, nbd, bd, bcd);
  double A[256], B[256], C[256], D[256], AB[512], CD[512], R[1024];
  int na = lift_term(nbcd, bcd, ax, ay, 1.0, A), nb = lift_term(ncda, cda, bx, by, -1.0, B);
  int nc = lift_term(ndab, dab, cx, cy, 1.0, C), nd = lift_term(nabc, abc, dx, dy, -1.0, D);
  int nAB = exp_sum(na, A, nb, B, AB), nCD = exp_sum(nc, C, nd, D, CD), nR = exp_sum(nAB, AB, nCD, CD, R);
  return exp_sign(nR, R);
}
/* Shewchuk case-split orientation filter (geo_geom style): 1, -1, 0 or 2 when undecided */
static int orient_fast(double ax, double ay, double bx, double by, double cx, double cy) {
  double l = (ax - cx) * (by - cy), r = (ay - cy) * (bx - cx), det = l - r;
  if (l > 0.0) {
    if (r > 0.0) { double b = 3.3306690738754716e-16 * (l + r); return det > b ? 1 : det < -b ? -1 : 2; }
    return r == r ? 1 : 2;
  }
  if (l < 0.0) {
    if (r < 0.0) { double b = 3.3306690738754716e-16 * -(l + r); return det > b ? 1 : det < -b ? -1 : 2; }
    return r == r ? -1 : 2;
  }
  return det > 0.0 ? 1 : det < 0.0 ? -1 : det == det ? 0 : 2;
}
static int orient(double ax, double ay, double bx, double by, double cx, double cy) {
  int s = orient_fast(ax, ay, bx, by, cx, cy);
  return s == 2 ? orient_exact(ax, ay, bx, by, cx, cy) : s;
}

/* ---------------------------------------------------------------- bucket sort of (k1, k2, id) triples */
typedef struct { double k1, k2; int id; } Trip;
static int trip_lt(const Trip *a, const Trip *b) {
  if (a->k1 != b->k1) return a->k1 < b->k1;
  if (a->k2 != b->k2) return a->k2 < b->k2;
  return a->id < b->id;
}
static void ins_sort(Trip *t, int lo, int hi) {
  for (int i = lo + 1; i < hi; i++) {
    Trip x = t[i]; int j = i - 1;
    while (j >= lo && trip_lt(&x, &t[j])) { t[j + 1] = t[j]; j--; }
    t[j + 1] = x;
  }
}
static void merge_sort(Trip *t, Trip *tmp, int lo, int hi) {
  if (hi - lo <= 16) { ins_sort(t, lo, hi); return; }
  int mid = (lo + hi) / 2;
  merge_sort(t, tmp, lo, mid); merge_sort(t, tmp, mid, hi);
  int i = lo, j = mid, k = lo;
  while (i < mid && j < hi) tmp[k++] = trip_lt(&t[j], &t[i]) ? t[j++] : t[i++];
  while (i < mid) tmp[k++] = t[i++];
  while (j < hi) tmp[k++] = t[j++];
  memcpy(t + lo, tmp + lo, sizeof(Trip) * (hi - lo));
}
static void sort_trips(Trip *t, int n) {
  if (n < 64) { Trip *tmp = xmalloc(sizeof(Trip) * (n + 1)); merge_sort(t, tmp, 0, n); free(tmp); return; }
  double lo = t[0].k1, hi = t[0].k1;
  for (int i = 1; i < n; i++) { if (t[i].k1 < lo) lo = t[i].k1; else if (t[i].k1 > hi) hi = t[i].k1; }
  int nb = n / 2 < 1048576 ? n / 2 : 1048576;
  double span = hi - lo, scale = span > 0.0 ? nb / span : 0.0;
  int *bk = xmalloc(sizeof(int) * n), *st = calloc(nb + 1, sizeof(int)), *cur = xmalloc(sizeof(int) * (nb + 1));
  for (int i = 0; i < n; i++) {
    double v = (t[i].k1 - lo) * scale;
    int b = !(v > 0.0) ? 0 : !(v < (double)nb) ? nb - 1 : (int)v;
    bk[i] = b; st[b + 1]++;
  }
  for (int b = 1; b <= nb; b++) st[b] += st[b - 1];
  memcpy(cur, st, sizeof(int) * (nb + 1));
  Trip *out = xmalloc(sizeof(Trip) * n), *tmp = xmalloc(sizeof(Trip) * n);
  for (int i = 0; i < n; i++) out[cur[bk[i]]++] = t[i];
  for (int b = 0; b < nb; b++) {
    int s = st[b], e = st[b + 1];
    if (e - s <= 1) continue;
    if (e - s <= 48) ins_sort(out, s, e); else merge_sort(out, tmp, s, e);
  }
  memcpy(t, out, sizeof(Trip) * n);
  free(bk); free(st); free(cur); free(out); free(tmp);
}

/* ---------------------------------------------------------------- STR R-tree */
typedef struct { int n, leaves, height, nodes; double *nbox; int *nchild; double *ebox; int *ids; } RTree;
static int isqrt_ceil(int n) {
  int r = (int)sqrt((double)n);
  if (r * r < n) return r + 1;
  if (r > 1 && (r - 1) * (r - 1) >= n) return r - 1;
  return r;
}
static void str_order(const double *b, int m, int F, int *ord) {
  int P = (m + F - 1) / F, S = isqrt_ceil(P), width = S * F;
  Trip *t = xmalloc(sizeof(Trip) * m);
  int *xord = xmalloc(sizeof(int) * m);
  for (int i = 0; i < m; i++) {
    t[i].k1 = 0.5 * (b[4 * i] + b[4 * i + 2]); t[i].k2 = 0.5 * (b[4 * i + 1] + b[4 * i + 3]); t[i].id = i;
  }
  sort_trips(t, m);
  for (int i = 0; i < m; i++) xord[i] = t[i].id;
  for (int s = 0; s < m; s += width) {
    int cnt = s + width < m ? width : m - s;
    for (int k = 0; k < cnt; k++) {
      int i = xord[s + k];
      t[k].k1 = 0.5 * (b[4 * i + 1] + b[4 * i + 3]); t[k].k2 = 0.5 * (b[4 * i] + b[4 * i + 2]); t[k].id = i;
    }
    sort_trips(t, cnt);
    for (int k = 0; k < cnt; k++) ord[s + k] = t[k].id;
  }
  free(t); free(xord);
}
static void union_groups(const double *b, int m, int F, double *out) {
  for (int j = 0; j * F < m; j++) {
    int lo = j * F, hi = lo + F < m ? lo + F : m;
    double x0 = b[4 * lo], y0 = b[4 * lo + 1], x1 = b[4 * lo + 2], y1 = b[4 * lo + 3];
    for (int i = lo + 1; i < hi; i++) {
      if (b[4 * i] < x0) x0 = b[4 * i];
      if (b[4 * i + 1] < y0) y0 = b[4 * i + 1];
      if (b[4 * i + 2] > x1) x1 = b[4 * i + 2];
      if (b[4 * i + 3] > y1) y1 = b[4 * i + 3];
    }
    out[4 * j] = x0; out[4 * j + 1] = y0; out[4 * j + 2] = x1; out[4 * j + 3] = y1;
  }
}
static void group_ranges(int m, int F, int base, int *out) {
  for (int j = 0; j * F < m; j++) { out[2 * j] = base + j * F; out[2 * j + 1] = base + (j * F + F < m ? j * F + F : m); }
}
static RTree rtree_build(const double *boxes, int n, int F) {
  RTree t; memset(&t, 0, sizeof t); t.n = n;
  int *ord = xmalloc(sizeof(int) * n);
  str_order(boxes, n, F, ord);
  t.ebox = xmalloc(sizeof(double) * 4 * n); t.ids = ord;
  for (int k = 0; k < n; k++) memcpy(t.ebox + 4 * k, boxes + 4 * ord[k], sizeof(double) * 4);
  int nl = (n + F - 1) / F; t.leaves = nl;
  /* total nodes bound: sum of ceil(m/F) over levels <= 2 * nl + height */
  int cap = 2 * nl + 64;
  t.nbox = xmalloc(sizeof(double) * 4 * cap); t.nchild = xmalloc(sizeof(int) * 2 * cap);
  double *b = xmalloc(sizeof(double) * 4 * nl); int *c = xmalloc(sizeof(int) * 2 * nl);
  union_groups(t.ebox, n, F, b); group_ranges(n, F, 0, c);
  int m = nl, base = 0, used = 0, height = 0;
  while (m > 1) {
    int *o = xmalloc(sizeof(int) * m);
    str_order(b, m, F, o);
    for (int k = 0; k < m; k++) {
      memcpy(t.nbox + 4 * (used + k), b + 4 * o[k], sizeof(double) * 4);
      t.nchild[2 * (used + k)] = c[2 * o[k]]; t.nchild[2 * (used + k) + 1] = c[2 * o[k] + 1];
    }
    int np = (m + F - 1) / F;
    double *ub = xmalloc(sizeof(double) * 4 * np); int *uc = xmalloc(sizeof(int) * 2 * np);
    union_groups(t.nbox + 4 * used, m, F, ub); group_ranges(m, F, base, uc);
    free(o); free(b); free(c); b = ub; c = uc;
    used += m; base += m; m = np; height++;
  }
  memcpy(t.nbox + 4 * used, b, sizeof(double) * 4 * m);
  memcpy(t.nchild + 2 * used, c, sizeof(int) * 2 * m);
  used += m; height++;
  free(b); free(c);
  t.nodes = used; t.height = height;
  return t;
}
static int box_hit(const double *b, double x0, double y0, double x1, double y1) {
  return !(b[0] > x1) && !(b[2] < x0) && !(b[1] > y1) && !(b[3] < y0);
}
static int rtree_query_bbox(const RTree *t, double x0, double y0, double x1, double y1, int *out, int *stack) {
  int sp = 0, cnt = 0, root = t->nodes - 1;
  if (t->nodes == 0 || !box_hit(t->nbox + 4 * root, x0, y0, x1, y1)) return 0;
  stack[sp++] = root;
  while (sp > 0) {
    int node = stack[--sp], lo = t->nchild[2 * node], hi = t->nchild[2 * node + 1];
    if (node < t->leaves) {
      for (int k = lo; k < hi; k++) if (box_hit(t->ebox + 4 * k, x0, y0, x1, y1)) out[cnt++] = t->ids[k];
    } else {
      for (int k = lo; k < hi; k++) if (box_hit(t->nbox + 4 * k, x0, y0, x1, y1)) stack[sp++] = k;
    }
  }
  return cnt;
}
static double box_mindist2(const double *b, double px, double py) {
  double a = b[0] - px, c = px - b[2], d = b[1] - py, e = py - b[3];
  double dx = (a > 0 ? a : 0) + (c > 0 ? c : 0), dy = (d > 0 ? d : 0) + (e > 0 ? e : 0);
  return dx * dx + dy * dy;
}
typedef struct { double d; int kind, id; } HItem;
static int h_lt(const HItem *a, const HItem *b) {
  if (a->d != b->d) return a->d < b->d;
  if (a->kind != b->kind) return a->kind < b->kind;
  return a->id < b->id;
}
typedef struct { HItem *a; int n, cap; } Heap;
static void h_push(Heap *h, HItem x) {
  if (h->n + 1 >= h->cap) { h->cap *= 2; h->a = realloc(h->a, sizeof(HItem) * h->cap); }
  int i = ++h->n; h->a[i] = x;
  while (i > 1 && h_lt(&h->a[i], &h->a[i / 2])) { HItem t = h->a[i]; h->a[i] = h->a[i / 2]; h->a[i / 2] = t; i /= 2; }
}
static HItem h_pop(Heap *h) {
  HItem top = h->a[1]; h->a[1] = h->a[h->n--];
  int i = 1;
  for (;;) {
    int l = 2 * i, r = l + 1, m = i;
    if (l <= h->n && h_lt(&h->a[l], &h->a[m])) m = l;
    if (r <= h->n && h_lt(&h->a[r], &h->a[m])) m = r;
    if (m == i) break;
    HItem t = h->a[i]; h->a[i] = h->a[m]; h->a[m] = t; i = m;
  }
  return top;
}
static int rtree_knn(const RTree *t, double x, double y, int k, int *out) {
  if (k > t->n) k = t->n;
  if (k <= 0 || t->nodes == 0) return 0;
  Heap h; h.cap = 64; h.n = 0; h.a = xmalloc(sizeof(HItem) * h.cap);
  int root = t->nodes - 1, cnt = 0;
  HItem r0 = {box_mindist2(t->nbox + 4 * root, x, y), 0, root};
  h_push(&h, r0);
  while (cnt < k && h.n > 0) {
    HItem it = h_pop(&h);
    if (it.kind == 1) { out[cnt++] = it.id; continue; }
    int lo = t->nchild[2 * it.id], hi = t->nchild[2 * it.id + 1];
    if (it.id < t->leaves) {
      for (int e = lo; e < hi; e++) { HItem c = {box_mindist2(t->ebox + 4 * e, x, y), 1, t->ids[e]}; h_push(&h, c); }
    } else {
      for (int e = lo; e < hi; e++) { HItem c = {box_mindist2(t->nbox + 4 * e, x, y), 0, e}; h_push(&h, c); }
    }
  }
  free(h.a);
  return cnt;
}
static void bench_rtree(void) {
  int n = 200000;
  double *boxes = xmalloc(sizeof(double) * 4 * n), *wq = xmalloc(sizeof(double) * 10000), *kq = xmalloc(sizeof(double) * 4000);
  uint64_t s = 1;
  for (int i = 0; i < n; i++) {
    uint64_t s1 = lcg(s), s2 = lcg(s1), s3 = lcg(s2), s4 = lcg(s3);
    double x = 1000.0 * u01(s1), y = 1000.0 * u01(s2), w = 2.0 * u01(s3), h = 2.0 * u01(s4);
    boxes[4 * i] = x; boxes[4 * i + 1] = y; boxes[4 * i + 2] = x + w; boxes[4 * i + 3] = y + h; s = s4;
  }
  gen_points(wq, 5000, 2); gen_points(kq, 2000, 3);
  double t0 = now_ms();
  RTree t = rtree_build(boxes, n, 16);
  double t1 = now_ms();
  int *out = xmalloc(sizeof(int) * n), *stack = xmalloc(sizeof(int) * (t.height + 1) * 16 + 64);
  long hits = 0, sum = 0;
  for (int q = 0; q < 5000; q++) {
    double x = wq[2 * q], y = wq[2 * q + 1];
    int c = rtree_query_bbox(&t, x, y, x + 10.0, y + 10.0, out, stack);
    hits += c;
    for (int i = 0; i < c; i++) sum += out[i];
  }
  double t2 = now_ms();
  long kn = 0;
  for (int q = 0; q < 2000; q++) {
    int c = rtree_knn(&t, kq[2 * q], kq[2 * q + 1], 10, out);
    for (int i = 0; i < c; i++) kn += (long)(i + 1) * out[i];
  }
  double t3 = now_ms();
  printf("RESULT name=rtree checksum=%ld:%ld:%ld ms=%.3f build_ms=%.3f bbox_ms=%.3f knn_ms=%.3f\n", hits, sum, kn, t3 - t0,
         t1 - t0, t2 - t1, t3 - t2);
  free(out); free(stack); free(t.nbox); free(t.nchild); free(t.ebox); free(t.ids); free(boxes); free(wq); free(kq);
}

/* ---------------------------------------------------------------- Delaunator sweep */
typedef struct {
  const double *c; int n, hs, tl, hstart, hsize;
  int *tri, *half, *hprev, *hnext, *htri, *hash; double cx, cy;
  int *stack; int stack_cap;
} DT;
static int orient_fast_abs(double ax, double ay, double bx, double by, double cx, double cy) {
  double l = (ax - cx) * (by - cy), r = (ay - cy) * (bx - cx), det = l - r;
  double b = 3.3306690738754716e-16 * (fabs(l) + fabs(r));
  return det > b ? 1 : det < -b ? -1 : 2;
}
static int dt_orient(const double *c, int a, int b, int d) {
  int s = orient_fast_abs(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * d], c[2 * d + 1]);
  return s == 2 ? orient_exact(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * d], c[2 * d + 1]) : s;
}
static int dt_incircle(const double *c, int a, int b, int cc, int d) {
  double dx = c[2 * d], dy = c[2 * d + 1];
  double adx = c[2 * a] - dx, ady = c[2 * a + 1] - dy, bdx = c[2 * b] - dx, bdy = c[2 * b + 1] - dy;
  double cdx = c[2 * cc] - dx, cdy = c[2 * cc + 1] - dy;
  double bc1 = bdx * cdy, bc2 = cdx * bdy, al = adx * adx + ady * ady;
  double ca1 = cdx * ady, ca2 = adx * cdy, bl = bdx * bdx + bdy * bdy;
  double ab1 = adx * bdy, ab2 = bdx * ady, cl = cdx * cdx + cdy * cdy;
  double det = al * (bc1 - bc2) + bl * (ca1 - ca2) + cl * (ab1 - ab2);
  double perm = (fabs(bc1) + fabs(bc2)) * al + (fabs(ca1) + fabs(ca2)) * bl + (fabs(ab1) + fabs(ab2)) * cl;
  double bound = 1.1102230246251577e-15 * perm;
  if (det > bound) return 1;
  if (det < -bound) return -1;
  return incircle_exact(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * cc], c[2 * cc + 1], dx, dy);
}
static void dt_link(DT *t, int a, int b) { t->half[a] = b; if (b >= 0) t->half[b] = a; }
static int dt_add(DT *t, int i0, int i1, int i2, int a, int b, int c) {
  int e = t->tl;
  t->tri[e] = i0; t->tri[e + 1] = i1; t->tri[e + 2] = i2;
  dt_link(t, e, a); dt_link(t, e + 1, b); dt_link(t, e + 2, c);
  t->tl += 3;
  return e;
}
static int angle_key(double v, int hs) {
  double k = v / 4.0 * hs;
  return (k > 0.0 && k < 1e15) ? (int)((int64_t)k % hs) : 0;
}
static int dt_hash_key(const DT *t, int i) {
  double dx = t->c[2 * i] - t->cx, dy = t->c[2 * i + 1] - t->cy;
  double p = dx / (fabs(dx) + fabs(dy));
  return dy > 0.0 ? angle_key(3.0 - p, t->hs) : angle_key(1.0 + p, t->hs);
}
static int dt_legalize(DT *t, int a) {
  int sp = 0, ar = 0;
  for (;;) {
    int b = t->half[a], a0 = a - a % 3;
    ar = a0 + (a + 2) % 3;
    if (b < 0) { if (sp == 0) break; a = t->stack[--sp]; continue; }
    int b0 = b - b % 3, al = a0 + (a + 1) % 3, bl = b0 + (b + 2) % 3;
    int p0 = t->tri[ar], pr = t->tri[a], pl = t->tri[al], p1 = t->tri[bl];
    if (dt_incircle(t->c, p0, pr, pl, p1) > 0) {
      t->tri[a] = p1; t->tri[b] = p0;
      int hbl = t->half[bl];
      if (hbl < 0) {
        int e = t->hstart;
        do { if (t->htri[e] == bl) { t->htri[e] = a; break; } e = t->hprev[e]; } while (e != t->hstart);
      }
      dt_link(t, a, hbl); dt_link(t, b, t->half[ar]); dt_link(t, ar, bl);
      if (sp >= t->stack_cap) { t->stack_cap *= 2; t->stack = realloc(t->stack, sizeof(int) * t->stack_cap); }
      t->stack[sp++] = b0 + (b + 1) % 3;
    } else {
      if (sp == 0) break;
      a = t->stack[--sp];
    }
  }
  return ar;
}
static double dist2(const double *c, int i, double x, double y) { double dx = c[2 * i] - x, dy = c[2 * i + 1] - y; return dx * dx + dy * dy; }
static double circumradius(const double *c, int a, int b, int d) {
  double ax = c[2 * a], ay = c[2 * a + 1], dx = c[2 * b] - ax, dy = c[2 * b + 1] - ay, ex = c[2 * d] - ax, ey = c[2 * d + 1] - ay;
  double bl = dx * dx + dy * dy, cl = ex * ex + ey * ey, den = 0.5 / (dx * ey - dy * ex);
  double x = (ey * bl - dy * cl) * den, y = (dx * cl - ex * bl) * den;
  return x * x + y * y;
}
/* returns triangle count; triangles in *out (caller frees) */
static int delaunay_mesh(const double *c, int n, int **out, int **twins) {
  double minx = c[0], miny = c[1], maxx = c[0], maxy = c[1];
  for (int i = 1; i < n; i++) {
    double x = c[2 * i], y = c[2 * i + 1];
    if (x < minx) minx = x; else if (x > maxx) maxx = x;
    if (y < miny) miny = y; else if (y > maxy) maxy = y;
  }
  double cx = 0.5 * (minx + maxx), cy = 0.5 * (miny + maxy);
  int i0 = -1, i1 = -1, i2 = -1;
  for (int i = 0; i < n; i++) if (i0 < 0 || dist2(c, i, cx, cy) < dist2(c, i0, cx, cy)) i0 = i;
  for (int i = 0; i < n; i++) {
    double d = dist2(c, i, c[2 * i0], c[2 * i0 + 1]);
    if (d > 0.0 && (i1 < 0 || d < dist2(c, i1, c[2 * i0], c[2 * i0 + 1]))) i1 = i;
  }
  for (int i = 0; i < n; i++) {
    if (i == i0 || i == i1) continue;
    double r = circumradius(c, i0, i1, i);
    if (r < HUGE_VAL && (i2 < 0 || r < circumradius(c, i0, i1, i2)) && dt_orient(c, i0, i1, i) != 0) i2 = i;
  }
  if (i2 < 0) { *out = NULL; *twins = NULL; return 0; }
  if (dt_orient(c, i0, i1, i2) < 0) { int t = i1; i1 = i2; i2 = t; }
  DT t; memset(&t, 0, sizeof t);
  t.c = c; t.n = n; t.hs = isqrt_ceil(n);
  {
    double ax = c[2 * i0], ay = c[2 * i0 + 1], dx = c[2 * i1] - ax, dy = c[2 * i1 + 1] - ay, ex = c[2 * i2] - ax, ey = c[2 * i2 + 1] - ay;
    double bl = dx * dx + dy * dy, cl = ex * ex + ey * ey, den = 0.5 / (dx * ey - dy * ex);
    t.cx = ax + (ey * bl - dy * cl) * den; t.cy = ay + (dx * cl - ex * bl) * den;
  }
  Trip *tr = xmalloc(sizeof(Trip) * n);
  for (int i = 0; i < n; i++) { tr[i].k1 = dist2(c, i, t.cx, t.cy); tr[i].k2 = 0.0; tr[i].id = i; }
  sort_trips(tr, n);
  int t3 = 3 * (2 * n - 5 > 1 ? 2 * n - 5 : 1);
  t.tri = xmalloc(sizeof(int) * t3); t.half = xmalloc(sizeof(int) * t3);
  t.hprev = xmalloc(sizeof(int) * n); t.hnext = xmalloc(sizeof(int) * n); t.htri = xmalloc(sizeof(int) * n);
  t.hash = xmalloc(sizeof(int) * t.hs);
  for (int i = 0; i < t.hs; i++) t.hash[i] = -1;
  t.stack_cap = 512; t.stack = xmalloc(sizeof(int) * t.stack_cap);
  t.hnext[i0] = t.hprev[i2] = i1; t.hnext[i1] = t.hprev[i0] = i2; t.hnext[i2] = t.hprev[i1] = i0;
  t.htri[i0] = 0; t.htri[i1] = 1; t.htri[i2] = 2; t.hstart = i0; t.hsize = 3;
  t.hash[dt_hash_key(&t, i0)] = i0; t.hash[dt_hash_key(&t, i1)] = i1; t.hash[dt_hash_key(&t, i2)] = i2;
  dt_add(&t, i0, i1, i2, -1, -1, -1);
  int kp = -1;
  for (int k = 0; k < n; k++) {
    int i = tr[k].id;
    if (kp >= 0 && fabs(c[2 * i] - c[2 * kp]) <= 2.220446049250313e-16 && fabs(c[2 * i + 1] - c[2 * kp + 1]) <= 2.220446049250313e-16) continue;
    kp = i;
    if (i == i0 || i == i1 || i == i2) continue;
    int start = -1, key = dt_hash_key(&t, i);
    for (int j = 0; j < t.hs; j++) {
      start = t.hash[(key + j) % t.hs];
      if (start >= 0 && start != t.hnext[start]) break;
    }
    start = t.hprev[start < 0 ? t.hstart : start];
    int e = start, q;
    for (;;) {
      q = t.hnext[e];
      if (dt_orient(c, i, e, q) < 0) break;
      e = q;
      if (e == start) { e = -1; break; }
    }
    if (e < 0) continue;
    int tt = dt_add(&t, e, i, t.hnext[e], -1, -1, t.htri[e]);
    t.htri[i] = dt_legalize(&t, tt + 2); t.htri[e] = tt; t.hsize++;
    int nn = t.hnext[e];
    for (;;) {
      q = t.hnext[nn];
      if (!(dt_orient(c, i, nn, q) < 0)) break;
      tt = dt_add(&t, nn, i, q, t.htri[i], -1, t.htri[nn]);
      t.htri[i] = dt_legalize(&t, tt + 2); t.hnext[nn] = nn; t.hsize--; nn = q;
    }
    if (e == start) {
      for (;;) {
        q = t.hprev[e];
        if (!(dt_orient(c, i, q, e) < 0)) break;
        tt = dt_add(&t, q, i, e, -1, t.htri[e], t.htri[q]);
        dt_legalize(&t, tt + 2); t.htri[q] = tt; t.hnext[e] = e; t.hsize--; e = q;
      }
    }
    t.hstart = t.hprev[i] = e; t.hnext[e] = t.hprev[nn] = i; t.hnext[i] = nn;
    t.hash[dt_hash_key(&t, i)] = i; t.hash[dt_hash_key(&t, e)] = e;
  }
  *out = t.tri;
  *twins = t.half;
  free(t.hprev); free(t.hnext); free(t.htri); free(t.hash); free(t.stack); free(tr);
  return t.tl / 3;
}
static int delaunay(const double *c, int n, int **out) {
  int *twins, count = delaunay_mesh(c, n, out, &twins);
  free(twins);
  return count;
}
static void bench_delaunay(void) {
  int n = 50000;
  double *pts = xmalloc(sizeof(double) * 2 * n);
  gen_points(pts, n, 4);
  double t0 = now_ms();
  int *tri; int tc = delaunay(pts, n, &tri);
  double t1 = now_ms();
  uint32_t h = 0;
  for (int k = 0; k < tc; k++) {
    int x = tri[3 * k], y = tri[3 * k + 1], z = tri[3 * k + 2];
    int a = x < y ? (x < z ? x : z) : (y < z ? y : z), cc = x > y ? (x > z ? x : z) : (y > z ? y : z), b = x + y + z - a - cc;
    h += (uint32_t)((uint64_t)a * 2654435761ULL + (uint64_t)b * 2246822519ULL + (uint64_t)cc * 3266489917ULL);
  }
  printf("RESULT name=delaunay checksum=%d:%u ms=%.3f\n", tc, h, t1 - t0);
  free(tri); free(pts);
}

/* ---------------------------------------------------------------- convex hull */
static void bench_hull(void) {
  int n = 200000;
  double *c = xmalloc(sizeof(double) * 2 * n);
  gen_points(c, n, 5);
  double t0 = now_ms();
  Trip *tr = xmalloc(sizeof(Trip) * n);
  for (int i = 0; i < n; i++) { tr[i].k1 = c[2 * i]; tr[i].k2 = c[2 * i + 1]; tr[i].id = i; }
  sort_trips(tr, n);
  int *h = xmalloc(sizeof(int) * (2 * n + 2)), k = 0;
  for (int i = 0; i < n; i++) {
    int p = tr[i].id;
    while (k >= 2 && orient(c[2 * h[k - 2]], c[2 * h[k - 2] + 1], c[2 * h[k - 1]], c[2 * h[k - 1] + 1], c[2 * p], c[2 * p + 1]) <= 0) k--;
    h[k++] = p;
  }
  int lim = k;
  for (int i = n - 2; i >= 0; i--) {
    int p = tr[i].id;
    while (k > lim && orient(c[2 * h[k - 2]], c[2 * h[k - 2] + 1], c[2 * h[k - 1]], c[2 * h[k - 1] + 1], c[2 * p], c[2 * p + 1]) <= 0) k--;
    h[k++] = p;
  }
  int cnt = k - 1;
  double t1 = now_ms();
  long s = 0;
  for (int i = 0; i < cnt; i++) s += (long)(i + 1) * h[i];
  printf("RESULT name=hull checksum=%d:%ld ms=%.3f\n", cnt, s, t1 - t0);
  free(h); free(tr); free(c);
}

/* ---------------------------------------------------------------- point in polygon */
static int on_box(double ax, double ay, double bx, double by, double px, double py) {
  int bxok = (!(px < ax) && !(px > bx)) || (!(px < bx) && !(px > ax));
  int byok = (!(py < ay) && !(py > by)) || (!(py < by) && !(py > ay));
  return bxok && byok;
}
static int is_finite(double x) { return x == x && x < HUGE_VAL && x > -HUGE_VAL; }
/* -1 boundary, else crossing parity */
static int pip_ring(const double *r, int n, double px, double py) {
  int cnt = 0;
  for (int i = 0; i < n; i++) {
    int j = i + 1 == n ? 0 : i + 1;
    double ay = r[2 * i + 1], by = r[2 * j + 1];
    int up;
    if (ay > py) { if (by > py) continue; up = 0; }
    else if (by > py) up = 1;
    else if (ay != py) continue;
    else {
      double ax = r[2 * i], bx = r[2 * j];
      if (ax == px) return -1;
      if (by == py && is_finite(ax) && is_finite(bx) && ((!(px < ax) && !(px > bx)) || (!(px < bx) && !(px > ax)))) return -1;
      continue;
    }
    double ax = r[2 * i], bx = r[2 * j];
    if (!(is_finite(ax) && is_finite(ay) && is_finite(bx) && is_finite(by))) continue;
    int o = orient(ax, ay, bx, by, px, py);
    if (o == 0) { if (on_box(ax, ay, bx, by, px, py)) return -1; continue; }
    if (up ? o > 0 : o < 0) cnt++;
  }
  return cnt & 1;
}
static void bench_pip(void) {
  double ring[2000], *q = xmalloc(sizeof(double) * 200000);
  uint64_t s = 6;
  for (int i = 0; i < 1000; i++) {
    s = lcg(s);
    ring[2 * i] = i < 500 ? (double)(2 * i) : (double)(999 - 2 * (i - 500));
    ring[2 * i + 1] = i < 500 ? 300.0 + 100.0 * u01(s) : 600.0 + 100.0 * u01(s);
  }
  gen_points(q, 100000, 7);
  double t0 = now_ms();
  long ins = 0, bnd = 0, sum = 0;
  for (int i = 0; i < 100000; i++) {
    int c = pip_ring(ring, 1000, q[2 * i], q[2 * i + 1]);
    if (c < 0) bnd++; else if (c == 1) { ins++; sum += i; }
  }
  double t1 = now_ms();
  printf("RESULT name=pip checksum=%ld:%ld:%ld ms=%.3f\n", ins, bnd, sum, t1 - t0);
  free(q);
}

/* ---------------------------------------------------------------- WKB polygons */
typedef struct { int layout, nrings; int *npts; double **rings; } Poly;
static uint32_t rd32(const uint8_t *p, int be) {
  return be ? ((uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3])
            : ((uint32_t)p[3] << 24 | (uint32_t)p[2] << 16 | (uint32_t)p[1] << 8 | p[0]);
}
/* full validation as exp.geo_io: header, counts against the remaining bytes and limits, finite coordinates,
 * no trailing bytes. Returns 0 on success. */
static int wkb_decode_polygon(const uint8_t *s, size_t len, Poly *out) {
  if (len < 5 || s[0] > 1) return -1;
  int be = s[0] == 0;
  uint32_t ty = rd32(s + 1, be);
  int srid = (ty & 0x20000000u) != 0, ez = (ty & 0x80000000u) != 0, em = (ty & 0x40000000u) != 0;
  uint32_t base = ty & 0x1FFFFFFFu, iso = base % 1000, dim = base / 1000;
  int layout = (ez || em) ? (dim > 0 ? -1 : (ez ? 1 : 0) + (em ? 2 : 0)) : (dim <= 3 ? (int)dim : -1);
  if (iso != 3 || layout < 0) return -1;
  size_t pos = 5 + (srid ? 4 : 0);
  int stride = layout == 0 ? 2 : layout == 3 ? 4 : 3;
  if (pos + 4 > len) return -1;
  uint32_t nr = rd32(s + pos, be); pos += 4;
  if (nr > (len - pos) / 4 || nr > 1048576) return -1;
  out->layout = layout; out->nrings = 0;
  out->npts = xmalloc(sizeof(int) * (nr ? nr : 1)); out->rings = xmalloc(sizeof(double *) * (nr ? nr : 1));
  size_t coords = 0;
  for (uint32_t r = 0; r < nr; r++) {
    if (pos + 4 > len) goto fail;
    uint32_t np = rd32(s + pos, be); pos += 4;
    if (np > (len - pos) / (8 * (size_t)stride) || coords + np > 16777216) goto fail;
    size_t lanes = (size_t)np * stride;
    double *v = xmalloc(sizeof(double) * (lanes ? lanes : 1));
    if (be) {
      for (size_t k = 0; k < lanes; k++) {
        uint8_t b[8]; for (int q = 0; q < 8; q++) b[q] = s[pos + 8 * k + 7 - q];
        memcpy(&v[k], b, 8);
      }
    } else memcpy(v, s + pos, 8 * lanes);
    for (size_t k = 0; k < lanes; k++) if (!is_finite(v[k])) { free(v); goto fail; }
    out->npts[r] = (int)np; out->rings[r] = v; out->nrings = (int)r + 1; pos += 8 * lanes; coords += np;
  }
  if (pos != len) goto fail;
  return 0;
fail:
  for (int r = 0; r < out->nrings; r++) free(out->rings[r]);
  free(out->rings); free(out->npts);
  return -1;
}
static uint8_t *wkb_encode_polygon(const Poly *p, size_t *len) {
  int stride = p->layout == 0 ? 2 : p->layout == 3 ? 4 : 3;
  size_t n = 9;
  for (int r = 0; r < p->nrings; r++) n += 4 + 8 * (size_t)p->npts[r] * stride;
  uint8_t *o = xmalloc(n), *w = o;
  uint32_t ty = 3 + 1000 * (uint32_t)p->layout, nr = (uint32_t)p->nrings;
  *w++ = 1; memcpy(w, &ty, 4); w += 4; memcpy(w, &nr, 4); w += 4;
  for (int r = 0; r < p->nrings; r++) {
    uint32_t np = (uint32_t)p->npts[r];
    memcpy(w, &np, 4); w += 4; memcpy(w, p->rings[r], 8 * (size_t)np * stride); w += 8 * (size_t)np * stride;
  }
  *len = n;
  return o;
}
static void bench_wkb(void) {
  int n = 50000;
  uint8_t **ws = xmalloc(sizeof(uint8_t *) * n), **os = xmalloc(sizeof(uint8_t *) * n);
  size_t *wl = xmalloc(sizeof(size_t) * n), *ol = xmalloc(sizeof(size_t) * n);
  uint64_t s = 8;
  for (int j = 0; j < n; j++) {
    int m = 8 + j % 9, hole = j % 5 == 0;
    Poly p; p.layout = 0; p.nrings = hole ? 2 : 1;
    int npts[2]; double *rings[2]; p.npts = npts; p.rings = rings;
    for (int r = 0; r < p.nrings; r++) {
      int mm = r == 0 ? m : 5;
      double *v = xmalloc(sizeof(double) * 2 * (mm + 1));
      for (int i = 0; i < mm; i++) { s = lcg(s); v[2 * i] = 1000.0 * u01(s); s = lcg(s); v[2 * i + 1] = 1000.0 * u01(s); }
      v[2 * mm] = v[0]; v[2 * mm + 1] = v[1];
      npts[r] = mm + 1; rings[r] = v;
    }
    ws[j] = wkb_encode_polygon(&p, &wl[j]);
    for (int r = 0; r < p.nrings; r++) free(rings[r]);
  }
  double t0 = now_ms();
  for (int j = 0; j < n; j++) {
    Poly p;
    if (wkb_decode_polygon(ws[j], wl[j], &p) != 0) { fprintf(stderr, "decode failed\n"); exit(1); }
    os[j] = wkb_encode_polygon(&p, &ol[j]);
    for (int r = 0; r < p.nrings; r++) free(p.rings[r]);
    free(p.rings); free(p.npts);
  }
  double t1 = now_ms();
  long eq = 0, bytes = 0;
  for (int j = 0; j < n; j++) { if (ol[j] == wl[j] && memcmp(os[j], ws[j], wl[j]) == 0) eq++; bytes += (long)ol[j]; }
  printf("RESULT name=wkb checksum=%ld:%ld ms=%.3f\n", eq, bytes, t1 - t0);
  for (int j = 0; j < n; j++) { free(ws[j]); free(os[j]); }
  free(ws); free(os); free(wl); free(ol);
}

int main(int argc, char **argv) {
  const char *w = argc > 1 ? argv[1] : "";
  if (!strcmp(w, "rtree")) bench_rtree();
  else if (!strcmp(w, "delaunay")) bench_delaunay();
  else if (!strcmp(w, "hull")) bench_hull();
  else if (!strcmp(w, "pip")) bench_pip();
  else if (!strcmp(w, "wkb")) bench_wkb();
  else { fprintf(stderr, "usage: geo_bench <rtree|delaunay|hull|pip|wkb>\n"); return 2; }
  return 0;
}
