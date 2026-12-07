/* Independent C11 port of the fixture's exact-sign incremental algorithms. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
  double x, y, z;
} P;
typedef struct {
  int a, b, c, d;
} Cell;
typedef struct {
  int64_t key;
  Cell v;
} Ridge;
typedef struct {
  Cell *v;
  int *adj;
  int n;
} Mesh;

static void *mem(size_t count, size_t size) {
  void *p = calloc(count, size);
  if (!p)
    abort();
  return p;
}
static uint64_t ns(void) {
  struct timespec t;
  if (clock_gettime(CLOCK_MONOTONIC, &t))
    abort();
  return UINT64_C(1000000000) * (uint64_t)t.tv_sec + (uint64_t)t.tv_nsec;
}
static uint32_t step(uint32_t *s) {
  return *s = *s * UINT32_C(1664525) + UINT32_C(1013904223);
}
static int lane(uint32_t *s) { return (int)(step(s) >> 23) - 256; }
static P *cloud(int n, uint32_t s, int mix, int query) {
  P *p = mem((size_t)n, sizeof(P));
  for (int i = 0; i < n;) {
    const int x = lane(&s), y = lane(&s), z = lane(&s);
    const int box = abs(x) <= 212 && abs(y) <= 130 && abs(z) <= 100;
    if (mix &&
        !(i % 4 == 0 ? box : 4 * x * x + 9 * y * y + 16 * z * z <= 200000))
      continue;
    p[i++] = query
                 ? (P){x * .625 + .03125, y * .625 + .03125, z * .625 + .03125}
                 : (P){x, y, z};
  }
  return p;
}
static P sub(P a, P b) { return (P){a.x - b.x, a.y - b.y, a.z - b.z}; }
static P cross(P a, P b) {
  return (P){a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
             a.x * b.y - a.y * b.x};
}
static double dot(P a, P b) { return (a.x * b.x + a.y * b.y) + a.z * b.z; }
static double det(P a, P b, P c) { return dot(a, cross(b, c)); }
static int sign(double x) { return (x > 0) - (x < 0); }
/* At most 511 in each difference, so all degree-five integer partial sums are
   below 2^53. At query time only degree-three determinants are needed, with
   denominator at most 32^3. */
static double orient(const P *p, int a, int b, int c, P q) {
  return det(sub(p[b], p[a]), sub(p[c], p[a]), sub(q, p[a]));
}
static Cell seed(const P *p, int n) {
  int b = 1, c = 1, d = 1;
  while (b < n && dot(sub(p[b], p[0]), sub(p[b], p[0])) == 0)
    ++b;
  assert(b < n);
  while (c < n) {
    P v = cross(sub(p[b], p[0]), sub(p[c], p[0]));
    if (dot(v, v))
      break;
    ++c;
  }
  assert(c < n);
  while (d < n && orient(p, 0, b, c, p[d]) == 0)
    ++d;
  assert(d < n);
  return orient(p, 0, b, c, p[d]) > 0 ? (Cell){0, b, c, d} : (Cell){0, c, b, d};
}
static Cell side(Cell t, int i) {
  switch (i) {
  case 0:
    return (Cell){t.b, t.c, t.d, -1};
  case 1:
    return (Cell){t.a, t.d, t.c, -1};
  case 2:
    return (Cell){t.a, t.b, t.d, -1};
  default:
    return (Cell){t.a, t.c, t.b, -1};
  }
}
static int64_t edge(int a, int b) { return (int64_t)a * 524288 + b; }
static int64_t face(Cell s) {
  int a = s.a, b = s.b, c = s.c;
  if (a > b) {
    int x = a;
    a = b;
    b = x;
  }
  if (b > c) {
    int x = b;
    b = c;
    c = x;
  }
  if (a > b) {
    int x = a;
    a = b;
    b = x;
  }
  return (int64_t)a * INT64_C(274877906944) + edge(b, c);
}
static int cmp(const void *a, const void *b) {
  int64_t x = ((const Ridge *)a)->key, y = ((const Ridge *)b)->key;
  return (x > y) - (x < y);
}
static void reverse(Cell *t, int n) {
  for (int i = 0; i < n / 2; i++) {
    Cell tmp = t[i];
    t[i] = t[n - i - 1];
    t[n - i - 1] = tmp;
  }
}
static int transfer(const P *p, Cell *fs, int nf, int *links, int remaining,
                    int pivot) {
  for (int j = 0; j < nf && remaining >= 0; j++) {
    Cell *f = &fs[j];
    int rest = -1;
    while (remaining >= 0) {
      int i = remaining;
      remaining = links[i];
      if (i == pivot)
        continue;
      if (orient(p, f->a, f->b, f->c, p[i]) > 0) {
        links[i] = f->d;
        f->d = i;
      } else {
        links[i] = rest;
        rest = i;
      }
    }
    remaining = rest;
  }
  reverse(fs, nf);
  return nf;
}
static Mesh hull(const P *p, int n) {
  int cap = 2 * n, nf = 4, *links = mem((size_t)n, sizeof(int)), remaining = -1;
  Cell *v = mem((size_t)cap, sizeof(Cell)),
       *keep = mem((size_t)cap, sizeof(Cell)), s = seed(p, n);
  Ridge *rim = mem((size_t)cap * 3, sizeof(Ridge));
  for (int k = 0; k < 4; k++)
    v[k] = side(s, 3 - k);
  /* Seed order is ABC reversed, ABD, ADC, BCD. */
  for (int i = 0; i < n; i++)
    if (i != s.a && i != s.b && i != s.c && i != s.d) {
      links[i] = remaining;
      remaining = i;
    }
  transfer(p, v, nf, links, remaining, -1);
  for (;;) {
    int pivot = -1, k = 0, r = 0, orphans = -1;
    for (int i = 0; i < nf; i++)
      if (v[i].d >= 0) {
        pivot = v[i].d;
        break;
      }
    if (pivot < 0)
      break;
    for (int i = 0; i < nf; i++) {
      Cell f = v[i];
      if (orient(p, f.a, f.b, f.c, p[pivot]) <= 0) {
        keep[k++] = f;
        continue;
      }
      int a = f.a, b = f.b, c = f.c;
      rim[r++] =
          (Ridge){edge(a < b ? a : b, a < b ? b : a), (Cell){a, b, 0, -1}};
      rim[r++] =
          (Ridge){edge(b < c ? b : c, b < c ? c : b), (Cell){b, c, 0, -1}};
      rim[r++] =
          (Ridge){edge(c < a ? c : a, c < a ? a : c), (Cell){c, a, 0, -1}};
      for (int j = f.d; j >= 0;) {
        int next = links[j];
        links[j] = orphans;
        orphans = j;
        j = next;
      }
    }
    /* Match canonical ordering of directed horizon edges after twin
     * cancellation. */
    qsort(rim, (size_t)r, sizeof(Ridge), cmp);
    int h = 0;
    for (int i = 0; i < r;) {
      if (i + 1 < r && rim[i].key == rim[i + 1].key) {
        i += 2;
        continue;
      }
      Cell e = rim[i++].v;
      rim[h++] = (Ridge){edge(e.a, e.b), (Cell){e.a, e.b, pivot, -1}};
    }
    qsort(rim, (size_t)h, sizeof(Ridge), cmp);
    nf = 0;
    assert(h + k <= cap);
    for (int i = h; i > 0;)
      v[nf++] = rim[--i].v;
    while (k > 0)
      v[nf++] = keep[--k];
    transfer(p, v, nf, links, orphans, pivot);
  }
  free(links);
  free(keep);
  free(rim);
  return (Mesh){v, NULL, nf};
}
static int priority(const int *i, const int *v, int n) {
  int best = INT32_MAX, s = 0;
  for (int k = 0; k < n; k++)
    if (v[k] && i[k] < best) {
      best = i[k];
      s = v[k];
    }
  return s;
}
static double wedge(P a, P b, int axis) {
  P r = cross(a, b);
  return axis == 0 ? r.x : (axis == 1 ? r.y : r.z);
}
static int coplanar_disk(const P *p, Cell t, int q) {
  P a = sub(p[t.a], p[q]), b = sub(p[t.b], p[q]), c = sub(p[t.c], p[q]);
  P n = cross(sub(b, a), sub(c, a));
  int axis = n.x ? 0 : n.y ? 1 : 2;
  double ab = wedge(a, b, axis), bc = wedge(b, c, axis), ca = wedge(c, a, axis);
  int turn = sign(ab + bc + ca),
      s = sign(dot(a, a) * bc + dot(b, b) * ca + dot(c, c) * ab);
  const int ids[] = {t.a, t.b, t.c, q},
            vals[] = {sign(bc), sign(ca), sign(ab), -turn};
  return turn * (s ? s : priority(ids, vals, 4));
}
static int conflict(const P *p, Cell t, int q) {
  if (t.d < 0) {
    int s = sign(orient(p, t.a, t.b, t.c, p[q]));
    return s > 0 || (s == 0 && coplanar_disk(p, t, q) > 0);
  }
  P a = sub(p[t.a], p[q]), b = sub(p[t.b], p[q]), c = sub(p[t.c], p[q]),
    d = sub(p[t.d], p[q]);
  double v = (dot(a, a) * det(b, c, d) - dot(b, b) * det(a, c, d)) +
             (dot(c, c) * det(a, b, d) - dot(d, d) * det(a, b, c));
  if (v)
    return v > 0;
  const int ids[] = {t.a, t.b, t.c, t.d, q};
  const int co[] = {-sign(orient(p, t.b, t.c, t.d, p[q])),
                    sign(orient(p, t.a, t.c, t.d, p[q])),
                    -sign(orient(p, t.a, t.b, t.d, p[q])),
                    sign(orient(p, t.a, t.b, t.c, p[q])),
                    -sign(orient(p, t.a, t.b, t.c, p[t.d]))};
  return priority(ids, co, 5) > 0;
}
static Cell join(const P *p, Cell f, int q) {
  if (f.a < 0)
    return (Cell){f.c, q, f.b, -1};
  if (f.b < 0)
    return (Cell){q, f.c, f.a, -1};
  if (f.c < 0)
    return (Cell){q, f.a, f.b, -1};
  assert(orient(p, f.a, f.c, f.b, p[q]) > 0);
  return (Cell){f.a, f.c, f.b, q};
}
static Mesh delaunay(const P *p, int n) {
  int cap = 16 * n, nt = 5, *ids = mem((size_t)n, sizeof(int)), m = 0;
  Cell *ts = mem((size_t)cap, sizeof(Cell)),
       *keep = mem((size_t)cap, sizeof(Cell));
  Ridge *rim = mem((size_t)cap * 4, sizeof(Ridge));
  Cell s = seed(p, n);
  ts[0] = s;
  for (int i = 0; i < 4; i++)
    ts[i + 1] = side(s, i);
  for (int i = 0; i < n; i++) {
    int j = 0;
    for (; j < i; j++)
      if (p[i].x == p[j].x && p[i].y == p[j].y && p[i].z == p[j].z)
        break;
    if (j == i)
      ids[m++] = i;
  }
  uint32_t state = 73244475;
  for (int i = m - 1; i > 0; i--) {
    int j = (int)(step(&state) % (uint32_t)(i + 1)), a = ids[i];
    ids[i] = ids[j];
    ids[j] = a;
  }
  for (int i = 0; i < m; i++) {
    int q = ids[i], k = 0, r = 0;
    if (q == s.a || q == s.b || q == s.c || q == s.d)
      continue;
    for (int j = 0; j < nt; j++) {
      Cell t = ts[j];
      if (!conflict(p, t, q)) {
        keep[k++] = t;
        continue;
      }
      for (int h = 0; h < 4; h++) {
        Cell f = side(t, h);
        rim[r++] = (Ridge){face(f), f};
      }
    }
    assert(r > 0);
    qsort(rim, (size_t)r, sizeof(Ridge), cmp);
    nt = 0;
    for (int j = r; j > 0;) {
      --j;
      if (j > 0 && rim[j].key == rim[j - 1].key) {
        --j;
        continue;
      }
      assert(nt < cap);
      ts[nt++] = join(p, rim[j].v, q);
    }
    assert(nt + k <= cap);
    while (k > 0)
      ts[nt++] = keep[--k];
  }
  reverse(ts, nt);
  int count = 0;
  for (int j = 0; j < nt; j++)
    if (ts[j].d >= 0)
      ts[count++] = ts[j];
  int *adj = mem((size_t)count * 4, sizeof(int));
  for (int j = 0; j < count * 4; j++) {
    adj[j] = -1;
    rim[j] = (Ridge){face(side(ts[j / 4], j % 4)), (Cell){j, 0, 0, 0}};
  }
  qsort(rim, (size_t)count * 4, sizeof(Ridge), cmp);
  for (int j = 1; j < count * 4; j++)
    if (rim[j].key == rim[j - 1].key) {
      int a = rim[j].v.a, b = rim[j - 1].v.a;
      adj[a] = b / 4;
      adj[b] = a / 4;
      ++j;
    }
  free(keep);
  free(rim);
  free(ids);
  return (Mesh){ts, adj, count};
}
static int exit_face(const P *p, Cell t, P q) {
  for (int i = 0; i < 4; i++) {
    Cell f = side(t, i);
    if (orient(p, f.a, f.b, f.c, q) > 0)
      return i;
  }
  return -1;
}
static int locate(const P *p, Mesh m, P q, int i) {
  int prev = -2;
  for (int k = 0; k < m.n && k < 128; k++) {
    int f = exit_face(p, m.v[i], q);
    if (f < 0)
      return i;
    int next = m.adj[i * 4 + f];
    if (next < 0 || next == i || next == prev)
      break;
    prev = i;
    i = next;
  }
  for (i = 0; i < m.n; i++)
    if (exit_face(p, m.v[i], q) < 0)
      return i;
  abort();
}
static uint32_t add(uint32_t h, int x) {
  return (h ^ (uint32_t)x) * UINT32_C(16777619);
}
static uint32_t weights_hash(const P *p, Cell t, P q, uint32_t h) {
  P a = sub(p[t.a], q), b = sub(p[t.b], q), c = sub(p[t.c], q),
    d = sub(p[t.d], q);
  double u = det(b, c, d), v = -det(a, c, d), w = det(a, b, d),
         x = -det(a, b, c), den = (u + v) + (w + x);
  h = add(h, (int)(.5 + 1e6 * (u / den)));
  h = add(h, (int)(.5 + 1e6 * (v / den)));
  h = add(h, (int)(.5 + 1e6 * (w / den)));
  return add(h, (int)(.5 + 1e6 * (x / den)));
}
static uint32_t mesh_hash(Mesh m, int tet) {
  uint32_t h = 2166136261u;
  for (int j = 0; j < m.n; j++) {
    Cell t = m.v[j];
    h = add(add(add(h, t.a), t.b), t.c);
    if (tet)
      h = add(h, t.d);
  }
  if (tet)
    for (int i = 0; i < 4 * m.n; i++)
      h = add(h, m.adj[i]);
  return h;
}
int main(void) {
  P *a = cloud(20000, 1703019, 1, 0), *b = cloud(2000, 12345, 0, 0),
    *q = cloud(20000, 722228, 0, 1);
  uint64_t t = ns();
  Mesh h = hull(a, 20000);
  uint64_t u = ns();
  Mesh m = delaunay(b, 2000);
  uint64_t v = ns();
  int i = 0;
  uint32_t hq = 2166136261u;
  for (int j = 0; j < 20000; j++) {
    i = locate(b, m, q[j], i);
    hq = weights_hash(b, m.v[i], q[j], add(hq, i));
  }
  uint64_t w = ns();
  printf("%llu %llu %llu %d:%u %d:%u %u\n", (unsigned long long)(u - t),
         (unsigned long long)(v - u), (unsigned long long)(w - v), h.n,
         mesh_hash(h, 0), m.n, mesh_hash(m, 1), hq);
  free(a);
  free(b);
  free(q);
  free(h.v);
  free(m.v);
  free(m.adj);
  return 0;
}
