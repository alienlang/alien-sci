// bench/raytrace/raytrace_c.c -- C baseline for bench/raytrace (exp.mesh + exp.bvh + exp.raytrace).
//
// A line-by-line port of lib/exp/bvh_build.aln (binned SAH BVH, identical split decisions and node numbering),
// lib/exp/bvh.aln (stackless near-first traversal over per-octant skip links, sign-based slabs, Moller-Trumbore
// with padded-box acceptance) and
// lib/exp/raytrace.aln (counter-based RNG path tracer). Every floating-point expression keeps the Alien
// evaluation order and only + - * / sqrt are used, so with -ffp-contract=off the RGBA output is bit-identical
// to the Alien arm.
//
// Build: cc -std=c11 -O3 -march=native -ffp-contract=off -pthread raytrace_c.c -lm -o raytrace_c
// Usage: raytrace_c build <mesh.stl> <rounds>
//        raytrace_c render <scene.stl> <out.rgba> <width> <height> <spp> <depth> <threads>
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
  int nt;
  double *pos; // 9 lanes per triangle (unindexed, as exp.mesh_stl parses binary STL)
  int *mat;    // attribute word per triangle
} Mesh;

typedef struct {
  double *nb; // 6 lanes per node
  int *nm;    // 2 lanes per node
  double *tv; // 9 lanes per leaf slot
  double *tb; // 6 lanes per leaf slot
  int *ids;
  int *sk; // per-octant skip links (8 x nodes), as lib/exp/bvh_build.aln skip-loop
  int nodes, nt, depth, leaves;
  double pad, sah;
} Bvh;

static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1e3 + (double)ts.tv_nsec / 1e6;
}

static void *xmalloc(size_t n) {
  void *p = malloc(n ? n : 1);
  if (!p) {
    fprintf(stderr, "out of memory\n");
    exit(1);
  }
  return p;
}

static float rd_f32(const unsigned char *p) {
  float f;
  memcpy(&f, p, 4);
  return f;
}

static int load_stl(const char *path, Mesh *m) {
  FILE *f = fopen(path, "rb");
  if (!f) return 0;
  fseek(f, 0, SEEK_END);
  long n = ftell(f);
  fseek(f, 0, SEEK_SET);
  unsigned char *buf = xmalloc((size_t)n);
  if (fread(buf, 1, (size_t)n, f) != (size_t)n) {
    fclose(f);
    free(buf);
    return 0;
  }
  fclose(f);
  if (n < 84) {
    free(buf);
    return 0;
  }
  uint32_t nt = (uint32_t)buf[80] | ((uint32_t)buf[81] << 8) | ((uint32_t)buf[82] << 16) | ((uint32_t)buf[83] << 24);
  if ((long)84 + 50L * (long)nt != n) {
    free(buf);
    return 0;
  }
  m->nt = (int)nt;
  m->pos = xmalloc(sizeof(double) * 9 * nt);
  m->mat = xmalloc(sizeof(int) * nt);
  for (uint32_t k = 0; k < nt; k++) {
    const unsigned char *r = buf + 84 + 50 * k;
    for (int j = 0; j < 9; j++) m->pos[9 * k + j] = (double)rd_f32(r + 12 + 4 * j);
    m->mat[k] = (int)r[48] | ((int)r[49] << 8);
  }
  free(buf);
  return 1;
}

// ---------------------------------------------------------------------------------------------------------------
// BVH build (lib/exp/bvh_build.aln)
// ---------------------------------------------------------------------------------------------------------------

#define BINS 16
#define MAX_LEAF 4
#define MAX_DEPTH 64
static const double CT = 1.0, CI = 1.0;

static double min3(double a, double b, double c) { return a < b ? (a < c ? a : c) : (b < c ? b : c); }
static double max3(double a, double b, double c) { return a > b ? (a > c ? a : c) : (b > c ? b : c); }

static double box_area(const double *b) {
  double dx = b[3] - b[0], dy = b[4] - b[1], dz = b[5] - b[2];
  if (dx < 0.0 || dy < 0.0 || dz < 0.0) return 0.0;
  return 2.0 * ((dx * dy + dy * dz) + dz * dx);
}

static void reset_box(double *b) {
  b[0] = b[1] = b[2] = INFINITY;
  b[3] = b[4] = b[5] = -INFINITY;
}

static void grow_box(double *b, double x0, double y0, double z0, double x1, double y1, double z1) {
  if (x0 < b[0]) b[0] = x0;
  if (y0 < b[1]) b[1] = y0;
  if (z0 < b[2]) b[2] = z0;
  if (x1 > b[3]) b[3] = x1;
  if (y1 > b[4]) b[4] = y1;
  if (z1 > b[5]) b[5] = z1;
}

static int bin_of(double c, double lo, double k, int nb) {
  double x = (c - lo) * k;
  if (x < 0.0) return 0;
  int b = !(x < 32.0) ? 31 : (int)x;
  return b >= nb ? nb - 1 : b;
}

typedef struct {
  double node[6], cent[6];
  double k[3];
  double inv_area;
  int axis, split;
  double cost;
  double lbox[6], rbox[6];
  double parea[32], pcnt[32];
  double bins[3][32][7]; // count, box
} Scratch;

static void bin_records(Scratch *S, const double *r, int s, int e, int nb) {
  for (int a = 0; a < 3; a++)
    for (int i = 0; i < nb; i++) {
      S->bins[a][i][0] = 0.0;
      reset_box(&S->bins[a][i][1]);
    }
  for (int i = s; i < e; i++) {
    const double *o = r + 10 * i;
    for (int a = 0; a < 3; a++) {
      if (!(S->k[a] > 0.0)) continue;
      int bi = bin_of(o[a], S->cent[a], S->k[a], nb);
      double *bn = S->bins[a][bi];
      bn[0] = bn[0] + 1.0;
      grow_box(bn + 1, o[3], o[4], o[5], o[6], o[7], o[8]);
    }
  }
}

static void sweep_axis(Scratch *S, int a, int nb) {
  reset_box(S->lbox);
  double cnt = 0.0;
  for (int i = 0; i < nb - 1; i++) {
    double *bn = S->bins[a][i];
    if (bn[0] > 0.0) {
      cnt = cnt + bn[0];
      grow_box(S->lbox, bn[1], bn[2], bn[3], bn[4], bn[5], bn[6]);
    }
    S->parea[i] = box_area(S->lbox);
    S->pcnt[i] = cnt;
  }
  reset_box(S->rbox);
  double c2 = 0.0;
  for (int i = nb - 1; i >= 1; i--) {
    double *bn = S->bins[a][i];
    if (bn[0] > 0.0) {
      c2 = c2 + bn[0];
      grow_box(S->rbox, bn[1], bn[2], bn[3], bn[4], bn[5], bn[6]);
    }
    double lcnt = S->pcnt[i - 1];
    double cost = CT + (CI * S->inv_area) * (S->parea[i - 1] * lcnt + box_area(S->rbox) * c2);
    if (lcnt > 0.0 && c2 > 0.0 && cost < S->cost) {
      S->axis = a;
      S->split = i;
      S->cost = cost;
    }
  }
}

static void swap_rec(double *r, int i, int j) {
  double t[10];
  memcpy(t, r + 10 * i, sizeof t);
  memcpy(r + 10 * i, r + 10 * j, sizeof t);
  memcpy(r + 10 * j, t, sizeof t);
}

static int partition(Scratch *S, double *r, int i, int j, int a, int split, int nb) {
  while (i <= j) {
    if (bin_of(r[10 * i + a], S->cent[a], S->k[a], nb) < split) i++;
    else {
      swap_rec(r, i, j);
      j--;
    }
  }
  return i;
}

static int widest(const double *c) {
  double ex = c[3] - c[0], ey = c[4] - c[1], ez = c[5] - c[2];
  if (!(ex < ey) && !(ex < ez)) return 0;
  if (!(ey < ez)) return 1;
  return 2;
}

// Returns the split position (s means leaf); *axis receives the split axis.
static int choose_split(Scratch *S, double *r, int s, int e, int d, int *axis) {
  int cnt = e - s;
  int nb = cnt < BINS ? (cnt < 2 ? 2 : cnt) : BINS;
  double f = (double)nb * 0.9999990463256836;
  for (int a = 0; a < 3; a++) {
    double ex = S->cent[3 + a] - S->cent[a];
    double kk = f / ex;
    S->k[a] = (ex > 0.0 && (kk - kk) == 0.0) ? kk : 0.0;
  }
  S->axis = -1;
  S->split = 0;
  S->cost = 1e308;
  double area = box_area(S->node);
  S->inv_area = area > 0.0 ? 1.0 / area : 0.0;
  int wide = widest(S->cent);
  int median = (s + e) / 2;
  int small = cnt <= MAX_LEAF;
  if (cnt <= 1) return s;
  if (d >= MAX_DEPTH) {
    if (small) return s;
    *axis = wide;
    return median;
  }
  bin_records(S, r, s, e, nb);
  for (int a = 0; a < 3; a++)
    if (S->k[a] > 0.0) sweep_axis(S, a, nb);
  if (S->axis < 0) {
    if (small) return s;
    *axis = wide;
    return median;
  }
  double leaf_cost = CI * (double)cnt;
  if (!(S->cost < leaf_cost) && small) return s;
  *axis = S->axis;
  int mid = partition(S, r, s, e - 1, S->axis, S->split, nb);
  if (mid <= s || mid >= e) return median;
  return mid;
}

static void bvh_build(const Mesh *m, Bvh *b) {
  int nt = m->nt;
  double mx = 0.0;
  for (int i = 0; i < 9 * nt; i++) {
    double a = m->pos[i] < 0.0 ? 0.0 - m->pos[i] : m->pos[i];
    if (a > mx) mx = a;
  }
  double pad = mx * 4.656612873077393e-10;
  if (!(pad > 9.332636185032189e-302)) pad = 9.332636185032189e-302;
  double *r = xmalloc(sizeof(double) * 10 * (size_t)(nt ? nt : 1));
  for (int k = 0; k < nt; k++) {
    const double *p = m->pos + 9 * k;
    double x0 = min3(p[0], p[3], p[6]) - pad, y0 = min3(p[1], p[4], p[7]) - pad, z0 = min3(p[2], p[5], p[8]) - pad;
    double x1 = max3(p[0], p[3], p[6]) + pad, y1 = max3(p[1], p[4], p[7]) + pad, z1 = max3(p[2], p[5], p[8]) + pad;
    double *o = r + 10 * k;
    o[0] = 0.5 * x0 + 0.5 * x1;
    o[1] = 0.5 * y0 + 0.5 * y1;
    o[2] = 0.5 * z0 + 0.5 * z1;
    o[3] = x0, o[4] = y0, o[5] = z0, o[6] = x1, o[7] = y1, o[8] = z1;
    o[9] = (double)k;
  }
  int maxn = nt < 1 ? 1 : 2 * nt - 1;
  b->nb = xmalloc(sizeof(double) * 6 * maxn);
  b->nm = xmalloc(sizeof(int) * 2 * maxn);
  int ws[4 * 300];
  int wsp = 1, next = 1, maxd = 0;
  ws[0] = 0, ws[1] = 0, ws[2] = nt, ws[3] = 0;
  Scratch *S = xmalloc(sizeof(Scratch));
  while (wsp > 0) {
    int *w = ws + 4 * (wsp - 1);
    int node = w[0], s = w[1], e = w[2], d = w[3];
    reset_box(S->node);
    reset_box(S->cent);
    for (int i = s; i < e; i++) {
      const double *o = r + 10 * i;
      grow_box(S->node, o[3], o[4], o[5], o[6], o[7], o[8]);
      grow_box(S->cent, o[0], o[1], o[2], o[0], o[1], o[2]);
    }
    memcpy(b->nb + 6 * node, S->node, sizeof(double) * 6);
    int axis = -1;
    int mid = choose_split(S, r, s, e, d, &axis);
    if (d > maxd) maxd = d;
    if (mid <= s) {
      b->nm[2 * node] = s;
      b->nm[2 * node + 1] = e - s;
      wsp--;
    } else {
      b->nm[2 * node] = next;
      b->nm[2 * node + 1] = -1 - (axis < 0 ? 0 : axis);
      int *wr = ws + 4 * (wsp - 1);
      wr[0] = next + 1, wr[1] = mid, wr[2] = e, wr[3] = d + 1;
      int *wl = ws + 4 * wsp;
      wl[0] = next, wl[1] = s, wl[2] = mid, wl[3] = d + 1;
      wsp++;
      next += 2;
    }
  }
  free(S);
  b->nodes = next;
  b->nt = nt;
  b->depth = maxd;
  b->pad = pad;
  b->tv = xmalloc(sizeof(double) * 9 * (size_t)(nt ? nt : 1));
  b->tb = xmalloc(sizeof(double) * 6 * (size_t)(nt ? nt : 1));
  b->ids = xmalloc(sizeof(int) * (size_t)(nt ? nt : 1));
  for (int k = 0; k < nt; k++) {
    int id = (int)r[10 * k + 9];
    b->ids[k] = id;
    memcpy(b->tv + 9 * k, m->pos + 9 * id, sizeof(double) * 9);
    memcpy(b->tb + 6 * k, r + 10 * k + 3, sizeof(double) * 6);
  }
  free(r);
  double acc = 0.0;
  int leaves = 0;
  for (int i = 0; i < b->nodes; i++) {
    double a = box_area(b->nb + 6 * i);
    int c = b->nm[2 * i + 1];
    if (c >= 0) {
      acc = acc + a * (CI * (double)c);
      leaves++;
    } else acc = acc + a * CT;
  }
  double ra = box_area(b->nb);
  b->sah = ra > 0.0 ? acc / ra : 0.0;
  b->leaves = leaves;
  int n = b->nodes;
  b->sk = xmalloc(sizeof(int) * 8 * (size_t)n);
  for (int i = 0; i < 8 * n; i++) b->sk[i] = -1;
  for (int o = 0; o < 8; o++) {
    int *s = b->sk + o * n;
    for (int i = 0; i < n; i++) {
      int a = b->nm[2 * i], c = b->nm[2 * i + 1];
      if (c >= 0) continue;
      int neg = (o >> (-1 - c)) & 1;
      int c1 = neg ? a + 1 : a, c2 = neg ? a : a + 1;
      s[c1] = c2;
      s[c2] = s[i];
    }
  }
}

static void bvh_free(Bvh *b) {
  free(b->nb), free(b->nm), free(b->tv), free(b->tb), free(b->ids), free(b->sk);
}

// ---------------------------------------------------------------------------------------------------------------
// Traversal (lib/exp/bvh.aln)
// ---------------------------------------------------------------------------------------------------------------

typedef struct {
  double o[3], d[3], tmin, tmax;
} Ray;

static int mt_hit(const double *tv, int k, const Ray *r, double *tout) {
  const double *p = tv + 9 * k;
  double v0x = p[0], v0y = p[1], v0z = p[2];
  double e2x = p[6] - v0x, e2y = p[7] - v0y, e2z = p[8] - v0z;
  double dx = r->d[0], dy = r->d[1], dz = r->d[2];
  double px = dy * e2z - dz * e2y, py = dz * e2x - dx * e2z, pz = dx * e2y - dy * e2x;
  double e1x = p[3] - v0x, e1y = p[4] - v0y, e1z = p[5] - v0z;
  double det = (e1x * px + e1y * py) + e1z * pz;
  if (det == 0.0) return 0;
  double inv = 1.0 / det;
  double sx = r->o[0] - v0x, sy = r->o[1] - v0y, sz = r->o[2] - v0z;
  double u = ((sx * px + sy * py) + sz * pz) * inv;
  if (!(u >= 0.0 && u <= 1.0)) return 0;
  double qx = sy * e1z - sz * e1y, qy = sz * e1x - sx * e1z, qz = sx * e1y - sy * e1x;
  double v = ((dx * qx + dy * qy) + dz * qz) * inv;
  double w = u + v;
  if (!(v >= 0.0 && w <= 1.0)) return 0;
  *tout = ((e2x * qx + e2y * qy) + e2z * qz) * inv;
  return 1;
}

typedef struct {
  double ix, iy, iz;
  int nxo, nyo, nzo;
} RayAux;

static void slab(const double *bx, const Ray *r, const RayAux *a, double *t6) {
  t6[0] = (bx[a->nxo] - r->o[0]) * a->ix;
  t6[1] = (bx[3 - a->nxo] - r->o[0]) * a->ix;
  t6[2] = (bx[1 + a->nyo] - r->o[1]) * a->iy;
  t6[3] = (bx[4 - a->nyo] - r->o[1]) * a->iy;
  t6[4] = (bx[2 + a->nzo] - r->o[2]) * a->iz;
  t6[5] = (bx[5 - a->nzo] - r->o[2]) * a->iz;
}

static int slab_overlaps(const double *t, double lo, double hi) {
  double tnx = t[0], tfx = t[1], tny = t[2], tfy = t[3], tnz = t[4], tfz = t[5];
  return !(tnx > tfy || tnx > tfz || tny > tfx || tny > tfz || tnz > tfx || tnz > tfy || tnx > hi || tny > hi ||
           tnz > hi || lo > tfx || lo > tfy || lo > tfz);
}

static int slab_contains(const double *t, double th) {
  return !(t[0] > th || t[2] > th || t[4] > th || th > t[1] || th > t[3] || th > t[5]);
}

static int ray_ok(const Ray *r) {
  for (int i = 0; i < 3; i++)
    if (!((r->o[i] - r->o[i]) == 0.0) || !((r->d[i] - r->d[i]) == 0.0)) return 0;
  if (r->d[0] == 0.0 && r->d[1] == 0.0 && r->d[2] == 0.0) return 0;
  return r->tmin < r->tmax || r->tmin == r->tmax;
}

static void ray_aux(const Ray *r, RayAux *a) {
  a->ix = 1.0 / r->d[0], a->iy = 1.0 / r->d[1], a->iz = 1.0 / r->d[2];
  a->nxo = a->ix < 0.0 ? 3 : 0, a->nyo = a->iy < 0.0 ? 3 : 0, a->nzo = a->iz < 0.0 ? 3 : 0;
}

// Closest hit by stackless near-first traversal over the octant's skip links: returns the leaf slot (or -1) and
// stores t.
static int trace_closest(const Bvh *b, const Ray *r, double *tout) {
  if (!ray_ok(r) || b->nt == 0) return -1;
  RayAux a;
  ray_aux(r, &a);
  const int *sk = b->sk + ((a.nxo == 3) + 2 * (a.nyo == 3) + 4 * (a.nzo == 3)) * b->nodes;
  int node = 0, bk = -1;
  double best = r->tmax, t6[6];
  while (node >= 0) {
    slab(b->nb + 6 * node, r, &a, t6);
    if (!slab_overlaps(t6, r->tmin, best)) {
      node = sk[node];
      continue;
    }
    int na = b->nm[2 * node], c = b->nm[2 * node + 1];
    if (c >= 0) {
      for (int ti = na; ti < na + c; ti++) {
        double th;
        if (!mt_hit(b->tv, ti, r, &th)) continue;
        if (!(th >= r->tmin && th <= best)) continue;
        if (!(th < best || bk < 0 || b->ids[ti] < b->ids[bk])) continue;
        double tt[6];
        slab(b->tb + 6 * ti, r, &a, tt);
        if (!slab_contains(tt, th)) continue;
        best = th;
        bk = ti;
      }
      node = sk[node];
    } else {
      int flip = c == -1 ? a.nxo == 3 : (c == -2 ? a.nyo == 3 : a.nzo == 3);
      node = flip ? na + 1 : na;
    }
  }
  *tout = best;
  return bk;
}

static int trace_any(const Bvh *b, const Ray *r) {
  if (!ray_ok(r) || b->nt == 0) return 0;
  RayAux a;
  ray_aux(r, &a);
  const int *sk = b->sk + ((a.nxo == 3) + 2 * (a.nyo == 3) + 4 * (a.nzo == 3)) * b->nodes;
  int node = 0;
  double t6[6];
  while (node >= 0) {
    slab(b->nb + 6 * node, r, &a, t6);
    if (!slab_overlaps(t6, r->tmin, r->tmax)) {
      node = sk[node];
      continue;
    }
    int na = b->nm[2 * node], c = b->nm[2 * node + 1];
    if (c >= 0) {
      for (int ti = na; ti < na + c; ti++) {
        double th;
        if (!mt_hit(b->tv, ti, r, &th)) continue;
        if (!(th >= r->tmin && th <= r->tmax)) continue;
        double tt[6];
        slab(b->tb + 6 * ti, r, &a, tt);
        if (slab_contains(tt, th)) return 1;
      }
      node = sk[node];
    } else {
      int flip = c == -1 ? a.nxo == 3 : (c == -2 ? a.nyo == 3 : a.nzo == 3);
      node = flip ? na + 1 : na;
    }
  }
  return 0;
}

// ---------------------------------------------------------------------------------------------------------------
// Path tracer (lib/exp/raytrace.aln)
// ---------------------------------------------------------------------------------------------------------------

static inline uint32_t hash32(uint64_t x) {
  uint32_t a = (uint32_t)x;
  uint32_t b = (a ^ (a >> 16)) * 2146121005u;
  uint32_t c = (b ^ (b >> 15)) * 2221713035u;
  return c ^ (c >> 16);
}

static inline double rnd(uint32_t ss, int d) {
  return (double)(hash32((uint64_t)ss + (uint64_t)d * 1663821227ull) >> 8) * 5.9604644775390625e-08;
}

static inline uint32_t sample_seed(uint32_t seed, int64_t pix, int64_t s) {
  return hash32((uint64_t)pix * 2654435761ull + (uint64_t)s * 2246822519ull + (uint64_t)seed);
}

typedef struct {
  int kind;
  double r, g, b, rough, ior, er, eg, eb;
} Mat;

static const Mat MATS[7] = {
    {0, 0.73, 0.73, 0.73, 0.0, 1.0, 0.0, 0.0, 0.0},   {0, 0.65, 0.05, 0.05, 0.0, 1.0, 0.0, 0.0, 0.0},
    {0, 0.12, 0.45, 0.15, 0.0, 1.0, 0.0, 0.0, 0.0},   {3, 0.0, 0.0, 0.0, 0.0, 1.0, 15.0, 15.0, 15.0},
    {1, 0.8, 0.85, 0.88, 0.05, 1.0, 0.0, 0.0, 0.0},   {2, 1.0, 1.0, 1.0, 0.0, 1.5, 0.0, 0.0, 0.0},
    {0, 0.8, 0.55, 0.2, 0.0, 1.0, 0.0, 0.0, 0.0}};

typedef struct {
  const Bvh *b;
  int *tmat;
  double *lights; // 14 lanes each
  double *cdf;
  int nl;
  double larea, eps, cam[12];
  int w, h, spp, maxd;
  uint32_t seed;
  unsigned char *out;
  int next_row; // shared work counter (atomic)
} Scene;

static void unit3(const double *a, double *o) {
  double l = sqrt((a[0] * a[0] + a[1] * a[1]) + a[2] * a[2]);
  double inv = l > 0.0 ? 1.0 / l : 0.0;
  o[0] = a[0] * inv, o[1] = a[1] * inv, o[2] = a[2] * inv;
}

static void cross3(const double *a, const double *b, double *o) {
  o[0] = a[1] * b[2] - a[2] * b[1];
  o[1] = a[2] * b[0] - a[0] * b[2];
  o[2] = a[0] * b[1] - a[1] * b[0];
}

static void camera(double *cam, double aspect) {
  double from[3] = {0.0, 1.0, 3.9}, at[3] = {0.0, 1.0, 0.0}, up[3] = {0.0, 1.0, 0.0};
  double hh = 0.36, hw = aspect * hh, wv[3], w[3], cu[3], u[3], v[3];
  wv[0] = from[0] - at[0], wv[1] = from[1] - at[1], wv[2] = from[2] - at[2];
  unit3(wv, w);
  cross3(up, w, cu);
  unit3(cu, u);
  cross3(w, u, v);
  double hx = (2.0 * hw) * u[0], hy = (2.0 * hw) * u[1], hz = (2.0 * hw) * u[2];
  double vx = (2.0 * hh) * v[0], vy = (2.0 * hh) * v[1], vz = (2.0 * hh) * v[2];
  cam[0] = from[0], cam[1] = from[1], cam[2] = from[2];
  cam[3] = (-0.5 * hx - 0.5 * vx) - w[0];
  cam[4] = (-0.5 * hy - 0.5 * vy) - w[1];
  cam[5] = (-0.5 * hz - 0.5 * vz) - w[2];
  cam[6] = hx, cam[7] = hy, cam[8] = hz, cam[9] = vx, cam[10] = vy, cam[11] = vz;
}

typedef struct {
  Ray ray;
  double T[3], L[3], P[3], N[3];
  int spec, alive, front;
} Path;

static void add_rad(Path *p, double fr, double fg, double fb) {
  p->L[0] = p->L[0] + p->T[0] * fr;
  p->L[1] = p->L[1] + p->T[1] * fg;
  p->L[2] = p->L[2] + p->T[2] * fb;
}

static void set_hit(Path *p, const double *tv, int k, double t) {
  const double *q = tv + 9 * k;
  double dx = p->ray.d[0], dy = p->ray.d[1], dz = p->ray.d[2];
  p->P[0] = p->ray.o[0] + t * dx, p->P[1] = p->ray.o[1] + t * dy, p->P[2] = p->ray.o[2] + t * dz;
  double e1x = q[3] - q[0], e1y = q[4] - q[1], e1z = q[5] - q[2];
  double e2x = q[6] - q[0], e2y = q[7] - q[1], e2z = q[8] - q[2];
  double nx = e1y * e2z - e1z * e2y, ny = e1z * e2x - e1x * e2z, nz = e1x * e2y - e1y * e2x;
  double inv = 1.0 / sqrt((nx * nx + ny * ny) + nz * nz);
  double ux = nx * inv, uy = ny * inv, uz = nz * inv;
  int front = ((dx * ux + dy * uy) + dz * uz) < 0.0;
  double s = front ? 1.0 : -1.0;
  p->N[0] = ux * s, p->N[1] = uy * s, p->N[2] = uz * s;
  p->front = front;
}

static void set_ray(Path *p, double ox, double oy, double oz, double dx, double dy, double dz) {
  p->ray.o[0] = ox, p->ray.o[1] = oy, p->ray.o[2] = oz;
  p->ray.d[0] = dx, p->ray.d[1] = dy, p->ray.d[2] = dz;
  p->ray.tmin = 0.0, p->ray.tmax = INFINITY;
}

static int pick_light(const double *cdf, int lo, int hi, double target) {
  while (lo < hi - 1) {
    int mid = (lo + hi) / 2;
    if (cdf[mid - 1] > target) hi = mid;
    else lo = mid;
  }
  return lo;
}

static void direct_light(const Scene *sc, Path *p, uint32_t ss, int base, int mi) {
  int j = pick_light(sc->cdf, 0, sc->nl, rnd(ss, base + 2) * sc->larea);
  double su = sqrt(rnd(ss, base + 3)), u2 = rnd(ss, base + 4);
  double ba = su * (1.0 - u2), bb = su * u2;
  const double *l = sc->lights + 14 * j;
  double qx = (l[0] + ba * l[3]) + bb * l[6], qy = (l[1] + ba * l[4]) + bb * l[7], qz = (l[2] + ba * l[5]) + bb * l[8];
  double wx = qx - p->P[0], wy = qy - p->P[1], wz = qz - p->P[2];
  double d2 = (wx * wx + wy * wy) + wz * wz, dist = sqrt(d2), inv = 1.0 / dist;
  double ux = wx * inv, uy = wy * inv, uz = wz * inv;
  double nx = p->N[0], ny = p->N[1], nz = p->N[2];
  double cs = (nx * ux + ny * uy) + nz * uz;
  double cl = 0.0 - ((l[9] * ux + l[10] * uy) + l[11] * uz);
  double eps = sc->eps;
  if (!(cs > 0.0 && cl > 0.0 && dist > 4.0 * eps)) return;
  Ray sh;
  sh.o[0] = p->P[0] + nx * eps, sh.o[1] = p->P[1] + ny * eps, sh.o[2] = p->P[2] + nz * eps;
  sh.d[0] = ux, sh.d[1] = uy, sh.d[2] = uz;
  sh.tmin = 0.0, sh.tmax = dist - 2.0 * eps;
  if (trace_any(sc->b, &sh)) return;
  double g = (((cs * cl) / d2) * sc->larea) * 0.3183098861837907;
  const Mat *am = &MATS[mi], *lm = &MATS[(int)l[13]];
  add_rad(p, (am->r * lm->er) * g, (am->g * lm->eg) * g, (am->b * lm->eb) * g);
}

static int disk_attempt(uint32_t ss, int base) {
  for (int i = 0; i < 16; i++) {
    double x = 2.0 * rnd(ss, base + 2 * i) - 1.0, y = 2.0 * rnd(ss, base + 2 * i + 1) - 1.0;
    if (x * x + y * y < 1.0) return i;
  }
  return -1;
}

static int ball_attempt(uint32_t ss, int base) {
  for (int i = 0; i < 16; i++) {
    double x = 2.0 * rnd(ss, base + 3 * i) - 1.0, y = 2.0 * rnd(ss, base + 3 * i + 1) - 1.0;
    double z = 2.0 * rnd(ss, base + 3 * i + 2) - 1.0;
    if ((x * x + y * y) + z * z < 1.0) return i;
  }
  return -1;
}

static void lambert(const Scene *sc, Path *p, uint32_t ss, int base, int mi) {
  if (sc->nl > 0) direct_light(sc, p, ss, base, mi);
  int k = disk_attempt(ss, base + 5);
  double x = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + 2 * k) - 1.0;
  double y = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + (2 * k + 1)) - 1.0;
  double zz = (1.0 - x * x) - y * y, z = sqrt(zz > 0.0 ? zz : 0.0);
  double nx = p->N[0], ny = p->N[1], nz = p->N[2];
  double sg = nz < 0.0 ? -1.0 : 1.0, a = -1.0 / (sg + nz), bq = (nx * ny) * a;
  double t1x = 1.0 + ((sg * nx) * nx) * a, t1y = sg * bq, t1z = (0.0 - sg) * nx;
  double t2x = bq, t2y = sg + (ny * ny) * a, t2z = 0.0 - ny;
  double dx = (x * t1x + y * t2x) + z * nx, dy = (x * t1y + y * t2y) + z * ny, dz = (x * t1z + y * t2z) + z * nz;
  double eps = sc->eps;
  const Mat *m = &MATS[mi];
  set_ray(p, p->P[0] + nx * eps, p->P[1] + ny * eps, p->P[2] + nz * eps, dx, dy, dz);
  p->T[0] = p->T[0] * m->r, p->T[1] = p->T[1] * m->g, p->T[2] = p->T[2] * m->b;
  p->spec = 0;
}

static void metal(const Scene *sc, Path *p, uint32_t ss, int base, int mi) {
  double dx = p->ray.d[0], dy = p->ray.d[1], dz = p->ray.d[2];
  double nx = p->N[0], ny = p->N[1], nz = p->N[2];
  double dn = 2.0 * ((dx * nx + dy * ny) + dz * nz);
  const Mat *m = &MATS[mi];
  double rough = m->rough;
  int k = ball_attempt(ss, base + 5);
  double qx = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + 3 * k) - 1.0;
  double qy = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + (3 * k + 1)) - 1.0;
  double qz = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + (3 * k + 2)) - 1.0;
  double rx = (dx - dn * nx) + rough * qx, ry = (dy - dn * ny) + rough * qy, rz = (dz - dn * nz) + rough * qz;
  double l = sqrt((rx * rx + ry * ry) + rz * rz), inv = l > 0.0 ? 1.0 / l : 0.0;
  double ux = rx * inv, uy = ry * inv, uz = rz * inv;
  if (!(((ux * nx + uy * ny) + uz * nz) > 0.0)) {
    p->alive = 0;
    return;
  }
  double eps = sc->eps;
  set_ray(p, p->P[0] + nx * eps, p->P[1] + ny * eps, p->P[2] + nz * eps, ux, uy, uz);
  p->T[0] = p->T[0] * m->r, p->T[1] = p->T[1] * m->g, p->T[2] = p->T[2] * m->b;
}

static void dielectric(const Scene *sc, Path *p, uint32_t ss, int base, int mi) {
  double dx = p->ray.d[0], dy = p->ray.d[1], dz = p->ray.d[2];
  double nx = p->N[0], ny = p->N[1], nz = p->N[2];
  const Mat *m = &MATS[mi];
  double ior = m->ior, eta = p->front ? 1.0 / ior : ior;
  double c0 = 0.0 - ((dx * nx + dy * ny) + dz * nz), c = c0 > 1.0 ? 1.0 : c0;
  double sin2 = 1.0 - c * c;
  double r0a = (1.0 - ior) / (1.0 + ior), r0 = r0a * r0a;
  double mm = 1.0 - c, m5 = (((mm * mm) * mm) * mm) * mm;
  double schlick = r0 + (1.0 - r0) * m5;
  int reflect = ((eta * eta) * sin2 > 1.0) || (rnd(ss, base + 2) < schlick);
  double eps = sc->eps, sgn = reflect ? eps : 0.0 - eps;
  double ox = p->P[0] + nx * sgn, oy = p->P[1] + ny * sgn, oz = p->P[2] + nz * sgn;
  double tr = p->T[0] * m->r, tg = p->T[1] * m->g, tb = p->T[2] * m->b;
  if (reflect) {
    double d2 = 2.0 * (0.0 - c);
    set_ray(p, ox, oy, oz, dx - d2 * nx, dy - d2 * ny, dz - d2 * nz);
  } else {
    double px = eta * (dx + c * nx), py = eta * (dy + c * ny), pz = eta * (dz + c * nz);
    double k0 = 1.0 - ((px * px + py * py) + pz * pz);
    double k = 0.0 - sqrt(k0 < 0.0 ? 0.0 - k0 : k0);
    set_ray(p, ox, oy, oz, px + k * nx, py + k * ny, pz + k * nz);
  }
  p->T[0] = tr, p->T[1] = tg, p->T[2] = tb;
}

static void roulette(Path *p, uint32_t ss, int base, int depth) {
  if (depth < 3) return;
  double tr = p->T[0], tg = p->T[1], tb = p->T[2];
  double m1 = tr > tg ? tr : tg, m = m1 > tb ? m1 : tb;
  double pr = m > 0.95 ? 0.95 : (m < 0.05 ? 0.05 : m);
  if (!(rnd(ss, base + 63) < pr)) {
    p->alive = 0;
    return;
  }
  p->T[0] = tr / pr, p->T[1] = tg / pr, p->T[2] = tb / pr;
}

static void path_trace(const Scene *sc, Path *p, uint32_t ss) {
  for (int depth = 0; depth < sc->maxd; depth++) {
    double t;
    int k = trace_closest(sc->b, &p->ray, &t);
    if (k < 0) return; // black background
    set_hit(p, sc->b->tv, k, t);
    int mi = sc->tmat[k];
    const Mat *m = &MATS[mi];
    int base = depth * 64;
    if (m->kind == 3) {
      if (p->spec == 1 && p->front) add_rad(p, m->er, m->eg, m->eb);
      return;
    }
    if (m->kind == 0) lambert(sc, p, ss, base, mi);
    else if (m->kind == 1) metal(sc, p, ss, base, mi);
    else dielectric(sc, p, ss, base, mi);
    if (p->alive) roulette(p, ss, base, depth);
    if (!p->alive) return;
  }
}

static int tonemap_byte(double c) {
  double x = c * 1.0;
  if (!(x > 0.0)) return 0;
  if (x > 1e100) return 255;
  double y = (x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14);
  double yc = y > 1.0 ? 1.0 : (y > 0.0 ? y : 0.0);
  return (int)(sqrt(yc) * 255.0 + 0.5);
}

static void render_row(const Scene *sc, int y) {
  double inv = 1.0 / (double)sc->spp;
  for (int x = 0; x < sc->w; x++) {
    double sum[3] = {0.0, 0.0, 0.0};
    for (int s = 0; s < sc->spp; s++) {
      uint32_t ss = sample_seed(sc->seed, (int64_t)y * sc->w + x, s);
      const double *cam = sc->cam;
      double fu = ((double)x + rnd(ss, 0)) / (double)sc->w;
      double fv = ((double)(sc->h - y) - rnd(ss, 1)) / (double)sc->h;
      double ox = cam[0], oy = cam[1], oz = cam[2];
      double dx = (cam[3] + fu * cam[6]) + fv * cam[9];
      double dy = (cam[4] + fu * cam[7]) + fv * cam[10];
      double dz = (cam[5] + fu * cam[8]) + fv * cam[11];
      double inr = 1.0 / sqrt((dx * dx + dy * dy) + dz * dz);
      Path p;
      set_ray(&p, ox, oy, oz, dx * inr, dy * inr, dz * inr);
      p.T[0] = p.T[1] = p.T[2] = 1.0;
      p.L[0] = p.L[1] = p.L[2] = 0.0;
      p.spec = 1, p.alive = 1, p.front = 0;
      path_trace(sc, &p, ss);
      for (int c = 0; c < 3; c++) sum[c] = sum[c] + (p.L[c] > 0.0 ? (p.L[c] > 10.0 ? 10.0 : p.L[c]) : 0.0);
    }
    unsigned char *o = sc->out + 4 * ((size_t)y * sc->w + x);
    o[0] = (unsigned char)tonemap_byte(sum[0] * inv);
    o[1] = (unsigned char)tonemap_byte(sum[1] * inv);
    o[2] = (unsigned char)tonemap_byte(sum[2] * inv);
    o[3] = 255;
  }
}

static void *worker(void *arg) {
  Scene *sc = arg;
  for (;;) {
    int y = __atomic_fetch_add(&sc->next_row, 1, __ATOMIC_RELAXED);
    if (y >= sc->h) break;
    render_row(sc, y);
  }
  return NULL;
}

static void scene_setup(Scene *sc, const Mesh *m, const Bvh *b) {
  sc->b = b;
  sc->tmat = xmalloc(sizeof(int) * (size_t)(b->nt ? b->nt : 1));
  for (int k = 0; k < b->nt; k++) sc->tmat[k] = m->mat[b->ids[k]];
  int nl = 0;
  double *da = xmalloc(sizeof(double) * (size_t)(m->nt ? m->nt : 1));
  for (int k = 0; k < m->nt; k++) {
    const double *p = m->pos + 9 * k;
    double e1x = p[3] - p[0], e1y = p[4] - p[1], e1z = p[5] - p[2];
    double e2x = p[6] - p[0], e2y = p[7] - p[1], e2z = p[8] - p[2];
    double nx = e1y * e2z - e1z * e2y, ny = e1z * e2x - e1x * e2z, nz = e1x * e2y - e1y * e2x;
    da[k] = sqrt((nx * nx + ny * ny) + nz * nz);
    if (MATS[m->mat[k]].kind == 3 && da[k] > 0.0) nl++;
  }
  sc->lights = xmalloc(sizeof(double) * 14 * (size_t)(nl ? nl : 1));
  sc->cdf = xmalloc(sizeof(double) * (size_t)(nl ? nl : 1));
  int j = 0;
  double acc = 0.0;
  for (int k = 0; k < m->nt; k++) {
    if (!(MATS[m->mat[k]].kind == 3 && da[k] > 0.0)) continue;
    const double *p = m->pos + 9 * k;
    double e1x = p[3] - p[0], e1y = p[4] - p[1], e1z = p[5] - p[2];
    double e2x = p[6] - p[0], e2y = p[7] - p[1], e2z = p[8] - p[2];
    double inv = 1.0 / da[k];
    double *l = sc->lights + 14 * j;
    l[0] = p[0], l[1] = p[1], l[2] = p[2], l[3] = e1x, l[4] = e1y, l[5] = e1z, l[6] = e2x, l[7] = e2y, l[8] = e2z;
    l[9] = (e1y * e2z - e1z * e2y) * inv, l[10] = (e1z * e2x - e1x * e2z) * inv, l[11] = (e1x * e2y - e1y * e2x) * inv;
    l[12] = 0.5 * da[k], l[13] = (double)m->mat[k];
    acc = acc + 0.5 * da[k];
    sc->cdf[j] = acc;
    j++;
  }
  free(da);
  sc->nl = nl;
  sc->larea = acc;
  double bb[6] = {m->pos[0], m->pos[1], m->pos[2], m->pos[0], m->pos[1], m->pos[2]};
  for (int i = 0; i < 3 * m->nt; i++) {
    const double *v = m->pos + 3 * i;
    if (v[0] < bb[0]) bb[0] = v[0];
    if (v[1] < bb[1]) bb[1] = v[1];
    if (v[2] < bb[2]) bb[2] = v[2];
    if (v[0] > bb[3]) bb[3] = v[0];
    if (v[1] > bb[4]) bb[4] = v[1];
    if (v[2] > bb[5]) bb[5] = v[2];
  }
  double ext = ((bb[3] - bb[0]) + (bb[4] - bb[1])) + (bb[5] - bb[2]);
  sc->eps = ext > 0.0 ? ext * 1e-4 : 1e-4;
}

static uint64_t fnv1a(const unsigned char *p, size_t n) {
  uint64_t h = 14695981039346656037ull;
  for (size_t i = 0; i < n; i++) h = (h ^ p[i]) * 1099511628211ull;
  return h;
}

int main(int argc, char **argv) {
  if (argc >= 4 && strcmp(argv[1], "build") == 0) {
    Mesh m;
    if (!load_stl(argv[2], &m)) return 2;
    int rounds = atoi(argv[3]);
    double best = 1e300;
    Bvh b = {0};
    for (int r = 0; r < (rounds < 1 ? 1 : rounds); r++) {
      if (r > 0) bvh_free(&b);
      double t0 = now_ms();
      bvh_build(&m, &b);
      double dt = now_ms() - t0;
      if (dt < best) best = dt;
    }
    uint64_t sb;
    memcpy(&sb, &b.sah, 8);
    printf("RESULT arm=c build_ms=%.3f nodes=%d leaves=%d depth=%d sah=%.6f sah_bits=%016llx\n", best, b.nodes, b.leaves,
           b.depth, b.sah, (unsigned long long)sb);
    bvh_free(&b);
    free(m.pos), free(m.mat);
    return 0;
  }
  if (argc >= 9 && strcmp(argv[1], "render") == 0) {
    Mesh m;
    if (!load_stl(argv[2], &m)) return 2;
    Scene sc;
    memset(&sc, 0, sizeof sc);
    sc.w = atoi(argv[4]), sc.h = atoi(argv[5]), sc.spp = atoi(argv[6]), sc.maxd = atoi(argv[7]);
    int threads = atoi(argv[8]);
    sc.seed = 7;
    double t0 = now_ms();
    Bvh b;
    bvh_build(&m, &b);
    double t1 = now_ms();
    scene_setup(&sc, &m, &b);
    camera(sc.cam, (double)sc.w / (double)sc.h);
    sc.out = xmalloc((size_t)4 * sc.w * sc.h);
    double t2 = now_ms();
    if (threads <= 1) {
      for (int y = 0; y < sc.h; y++) render_row(&sc, y);
    } else {
      pthread_t th[256];
      int n = threads > 256 ? 256 : threads;
      for (int i = 0; i < n; i++) pthread_create(&th[i], NULL, worker, &sc);
      for (int i = 0; i < n; i++) pthread_join(th[i], NULL);
    }
    double t3 = now_ms();
    size_t nbytes = (size_t)4 * sc.w * sc.h;
    FILE *f = fopen(argv[3], "wb");
    if (f) {
      fwrite(sc.out, 1, nbytes, f);
      fclose(f);
    }
    printf("RESULT arm=c threads=%d build_ms=%.3f render_ms=%.3f fnv=%016llx\n", threads, t1 - t0, t3 - t2,
           (unsigned long long)fnv1a(sc.out, nbytes));
    free(sc.out), free(sc.tmat), free(sc.lights), free(sc.cdf);
    bvh_free(&b);
    free(m.pos), free(m.mat);
    return 0;
  }
  fprintf(stderr, "usage: raytrace_c build <mesh.stl> <rounds> | render <scene.stl> <out.rgba> <w> <h> <spp> <depth> <threads>\n");
  return 2;
}
