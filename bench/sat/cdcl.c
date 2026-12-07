/* bench/sat/cdcl.c -- MiniSat-class CDCL comparator for bench/sat (C11, built with gcc -O3).
 *
 * Implements the exact search specified in bench/sat/README.md, the same one lib/exp/sat_cdcl_kernel.aln and the Go,
 * Node.js and Python comparators implement: two unordered watched literals (the other watch is c[0] ^ c[1] ^ false)
 * with blocking literals and swap-remove watch lists, separate binary implication
 * lists, integer EVSIDS on a binary max-heap with phase saving, first-UIP learning with recursive minimization, Luby(100)
 * restarts and LBD-based learned clause database reduction with in-place arena compaction. Every implementation
 * makes identical decisions, so conflict, decision and propagation counts agree exactly.
 *
 * Usage: cdcl FILE.cnf [PROOF.drat | -] [MAX_CONFLICTS] [MAX_DECISIONS]
 * Prints `s SATISFIABLE`, `s UNSATISFIABLE` or `s UNKNOWN` (a budget ran out), a `c stats ...` line and, for SAT,
 * one `v ... 0` model line. The budgets follow lib/exp/sat_cdcl_kernel.aln: a conflict found once MAX_CONFLICTS conflicts
 * were counted stops the search uncounted (so contradictory input units need a budget of one), and a decision is
 * refused once MAX_DECISIONS decisions were made; an empty input clause is a refutation under any budget.
 * parse_ns covers reading and tokenizing the file; solve_ns covers clause normalization, setup and search.
 */
#define _POSIX_C_SOURCE 199309L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Watch entry of a clause with at least three literals: arena offset and a blocking literal. */
typedef struct {
  int cref;
  int blocker;
} Watch;

/* Growable array of watch entries. */
typedef struct {
  Watch *data;
  int size, cap;
} WVec;

/* Growable array of literals (binary implication lists and the parsed formula). */
typedef struct {
  int *data;
  int size, cap;
} IVec;

enum { REASON_NONE = -1, HDR = 3, LBD_BUCKETS = 64 };

static int nvars;
static int8_t *val;              /* per literal: 1 true, -1 false, 0 unassigned */
static int *level, *reason;      /* per variable; reason >= 0 arena clause, -1 none, <= -2 binary (-2 - other) */
static int8_t *phase;            /* per variable: 1 decide negative, 0 decide positive */
static uint8_t *seen;
static int *trail, trail_size, qhead;
static int *trail_lim, dl;
static int *act;          /* integer EVSIDS activity, always below 2^31 (README.md) */
static long long var_inc = 4096;
static int *heap, heap_size, *heap_idx;
static IVec *bins;               /* bins[p]: literals implied when p becomes true */
static WVec *watches;            /* watches[p]: clauses watching the complement of p */
static int *ca, ca_size, ca_cap; /* clause arena: size, (lbd << 2 | learnt << 1 | deleted), forward, literals */
static int *learnt, learnt_size, *toclear, toclear_size, *stack, *lvl_stamp, stamp, path_c;
static int conf_a, conf_b; /* literals of a binary conflict */
static long long conflicts, decisions, propagations, restarts, reductions, learnt_lits, deleted;
static FILE *proof;
static long long max_conflicts = -1, max_decisions = -1; /* negative: unlimited */

static void die(const char *msg) {
  fprintf(stderr, "cdcl: %s\n", msg);
  exit(2);
}

static void *xrealloc(void *p, size_t n) {
  void *q = realloc(p, n ? n : 1);
  if (!q) die("out of memory");
  return q;
}

static void *xcalloc(size_t n, size_t sz) {
  void *p = calloc(n ? n : 1, sz);
  if (!p) die("out of memory");
  return p;
}

static void ipush(IVec *v, int x) {
  if (v->size == v->cap) {
    v->cap = v->cap ? 2 * v->cap : 4;
    v->data = xrealloc(v->data, (size_t)v->cap * sizeof(int));
  }
  v->data[v->size++] = x;
}

static void wpush(WVec *v, Watch w) {
  if (v->size == v->cap) {
    v->cap = v->cap ? 2 * v->cap : 4;
    v->data = xrealloc(v->data, (size_t)v->cap * sizeof(Watch));
  }
  v->data[v->size++] = w;
}

static long long now_ns(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (long long)ts.tv_sec * 1000000000LL + ts.tv_nsec;
}

/* ---- Activity heap: max-heap on act; equal activities keep their heap order ---- */

static void heap_up(int i) {
  int x = heap[i];
  int ax = act[x];
  while (i > 0) {
    int p = (i - 1) >> 1;
    int y = heap[p];
    if (!(ax > act[y])) break;
    heap[i] = y;
    heap_idx[y] = i;
    i = p;
  }
  heap[i] = x;
  heap_idx[x] = i;
}

static void heap_down(int i) {
  int x = heap[i];
  int ax = act[x];
  for (;;) {
    int l = 2 * i + 1;
    if (l >= heap_size) break;
    int r = l + 1;
    int c = (r < heap_size && act[heap[r]] > act[heap[l]]) ? r : l;
    if (!(act[heap[c]] > ax)) break;
    heap[i] = heap[c];
    heap_idx[heap[i]] = i;
    i = c;
  }
  heap[i] = x;
  heap_idx[x] = i;
}

static void heap_insert(int v) {
  heap_idx[v] = heap_size;
  heap[heap_size++] = v;
  heap_up(heap_idx[v]);
}

static int heap_pop(void) {
  int x = heap[0];
  heap[0] = heap[--heap_size];
  heap_idx[heap[0]] = 0;
  heap_idx[x] = -1;
  if (heap_size > 1) heap_down(0);
  return x;
}

static void bump(int v) {
  act[v] += (int)var_inc;
  if (heap_idx[v] >= 0) heap_up(heap_idx[v]);
}

/* Grows the increment by 20/19 (decay 0.95); past 2^26 every activity and the increment shift right by 14. */
static void decay(void) {
  var_inc += var_inc / 19;
  if (var_inc > (1 << 26)) {
    for (int i = 1; i <= nvars; i++) act[i] >>= 14;
    var_inc >>= 14;
  }
}

/* ---- Assignment ---- */

static inline void enqueue(int lit, int why) {
  int v = lit >> 1;
  val[lit] = 1;
  val[lit ^ 1] = -1;
  level[v] = dl;
  reason[v] = why;
  trail[trail_size++] = lit;
}

static void cancel_until(int lvl) {
  if (dl <= lvl) return;
  int stop = trail_lim[lvl];
  for (int c = trail_size - 1; c >= stop; c--) {
    int lit = trail[c];
    int v = lit >> 1;
    val[lit] = 0;
    val[lit ^ 1] = 0;
    phase[v] = (int8_t)(lit & 1);
    if (heap_idx[v] < 0) heap_insert(v);
  }
  trail_size = qhead = stop;
  dl = lvl;
}

/* ---- Clause arena ---- */

static int alloc_clause(const int *lits, int n, int info) {
  if (ca_size + HDR + n > ca_cap) {
    while (ca_size + HDR + n > ca_cap) ca_cap = ca_cap ? 2 * ca_cap : 1024;
    ca = xrealloc(ca, (size_t)ca_cap * sizeof(int));
  }
  int c = ca_size;
  ca[c] = n;
  ca[c + 1] = info;
  ca[c + 2] = 0;
  memcpy(&ca[c + HDR], lits, (size_t)n * sizeof(int));
  ca_size += HDR + n;
  return c;
}

static void write_proof(const int *lits, int n, int del) {
  if (!proof) return;
  if (del) fputs("d ", proof);
  for (int i = 0; i < n; i++) fprintf(proof, "%d ", (lits[i] & 1) ? -(lits[i] >> 1) : (lits[i] >> 1));
  fputs("0\n", proof);
}

/* ---- Unit propagation: binary implications first, then the long watches of each trail literal ---- */

static int propagate(void) {
  while (qhead < trail_size) {
    int p = trail[qhead++];
    int false_lit = p ^ 1;
    propagations++;
    IVec *bl = &bins[p];
    for (int k = 0; k < bl->size; k++) {
      int q = bl->data[k];
      int8_t vq = val[q];
      if (vq == 1) continue;
      if (vq == -1) {
        conf_a = false_lit;
        conf_b = q;
        qhead = trail_size;
        return -2;
      }
      enqueue(q, -2 - false_lit);
    }
    WVec *wl = &watches[p];
    Watch *ws = wl->data;
    int i = 0, n = wl->size;
    while (i < n) {
      int blocker = ws[i].blocker;
      if (val[blocker] == 1) {
        i++;
        continue;
      }
      int cr = ws[i].cref;
      int *c = &ca[cr + HDR];
      int other = c[0] ^ c[1] ^ false_lit;
      if (other != blocker && val[other] == 1) {
        ws[i++].blocker = other;
        continue;
      }
      int sz = ca[cr], k = 2;
      while (k < sz && val[c[k]] == -1) k++;
      if (k < sz) {
        int lit = c[k];
        c[c[0] == false_lit ? 0 : 1] = lit;
        c[k] = false_lit;
        wpush(&watches[lit ^ 1], (Watch){cr, other});
        ws[i] = ws[--n];
        continue;
      }
      ws[i++].blocker = other;
      if (val[other] == -1) {
        wl->size = n;
        qhead = trail_size;
        return cr;
      }
      enqueue(other, cr);
    }
    wl->size = n;
  }
  return REASON_NONE;
}

/* ---- Conflict analysis ---- */

static inline void visit(int q) {
  int v = q >> 1;
  if (!seen[v] && level[v] > 0) {
    bump(v);
    seen[v] = 1;
    if (level[v] >= dl) path_c++;
    else learnt[learnt_size++] = q;
  }
}

/* Visits every literal of a reason clause except the one on variable skip. */
static void visit_reason(int r, int skip) {
  if (r >= 0) {
    int *c = &ca[r + HDR], sz = ca[r];
    for (int k = 0; k < sz; k++)
      if ((c[k] >> 1) != skip) visit(c[k]);
  } else {
    visit(-2 - r);
  }
}

static unsigned abstract_level(int v) { return 1u << (level[v] & 31); }

static int lit_redundant(int p, unsigned abs_levels) {
  int top = toclear_size, sp = 0;
  stack[sp++] = p;
  while (sp > 0) {
    int q = stack[--sp];
    int r = reason[q >> 1];
    int n = r >= 0 ? ca[r] : 1;
    for (int k = 0; k < n; k++) {
      int l = r >= 0 ? ca[r + HDR + k] : -2 - r;
      int v = l >> 1;
      if (v == (q >> 1)) continue;
      if (!seen[v] && level[v] > 0) {
        if (reason[v] != REASON_NONE && (abstract_level(v) & abs_levels) != 0) {
          seen[v] = 1;
          stack[sp++] = l;
          toclear[toclear_size++] = l;
        } else {
          for (int j = top; j < toclear_size; j++) seen[toclear[j] >> 1] = 0;
          toclear_size = top;
          return 0;
        }
      }
    }
  }
  return 1;
}

/* Learns the minimized first-UIP clause into learnt[0..learnt_size) with learnt[1] on the backjump level. */
static int analyze(int confl, int *out_lbd) {
  int idx = trail_size - 1, p;
  path_c = 0;
  learnt_size = 1;
  if (confl >= 0) {
    int *c = &ca[confl + HDR], sz = ca[confl];
    for (int k = 0; k < sz; k++) visit(c[k]);
  } else {
    visit(conf_a);
    visit(conf_b);
  }
  for (;;) {
    while (!seen[trail[idx] >> 1]) idx--;
    p = trail[idx--];
    seen[p >> 1] = 0;
    if (--path_c == 0) break;
    visit_reason(reason[p >> 1], p >> 1);
  }
  learnt[0] = p ^ 1;
  unsigned abs_levels = 0;
  for (int i = 1; i < learnt_size; i++) abs_levels |= abstract_level(learnt[i] >> 1);
  toclear_size = 0;
  for (int i = 0; i < learnt_size; i++) toclear[toclear_size++] = learnt[i];
  int j = 1;
  for (int i = 1; i < learnt_size; i++) {
    int v = learnt[i] >> 1;
    if (reason[v] == REASON_NONE || !lit_redundant(learnt[i], abs_levels)) learnt[j++] = learnt[i];
  }
  learnt_size = j;
  for (int i = 0; i < toclear_size; i++) seen[toclear[i] >> 1] = 0;
  int bt = 0;
  if (learnt_size > 1) {
    int mi = 1;
    for (int i = 2; i < learnt_size; i++)
      if (level[learnt[i] >> 1] > level[learnt[mi] >> 1]) mi = i;
    int t = learnt[1];
    learnt[1] = learnt[mi];
    learnt[mi] = t;
    bt = level[learnt[1] >> 1];
  }
  stamp++;
  int lbd = 0;
  for (int i = 0; i < learnt_size; i++) {
    int lv = level[learnt[i] >> 1];
    if (lvl_stamp[lv] != stamp) {
      lvl_stamp[lv] = stamp;
      lbd++;
    }
  }
  *out_lbd = lbd;
  return bt;
}

/* ---- Learned clause database reduction ---- */

static int locked(int c) {
  int l0 = ca[c + HDR], l1 = ca[c + HDR + 1];
  return (val[l0] == 1 && reason[l0 >> 1] == c) || (val[l1] == 1 && reason[l1 >> 1] == c);
}

static int reducible(int c) { return (ca[c + 1] & 3) == 2 && (ca[c + 1] >> 2) > 2 && !locked(c); }

static void reduce_db(void) {
  int cnt[LBD_BUCKETS] = {0}, ncand = 0;
  for (int c = 0; c < ca_size; c += HDR + ca[c]) {
    if (!reducible(c)) continue;
    int l = ca[c + 1] >> 2;
    cnt[l < LBD_BUCKETS ? l : LBD_BUCKETS - 1]++;
    ncand++;
  }
  int target = ncand / 2, acc = 0, t = LBD_BUCKETS - 1;
  while (t > 2 && acc + cnt[t] <= target) acc += cnt[t--];
  int extra = target - acc;
  for (int c = 0; c < ca_size; c += HDR + ca[c]) {
    if (!reducible(c)) continue;
    int l = ca[c + 1] >> 2;
    if (l >= LBD_BUCKETS) l = LBD_BUCKETS - 1;
    if (l > t || (l == t && extra > 0)) {
      if (l == t) extra--;
      ca[c + 1] |= 1;
      deleted++;
      write_proof(&ca[c + HDR], ca[c], 1);
    }
  }
  int dst = 0;
  for (int c = 0; c < ca_size; c += HDR + ca[c]) {
    if (!(ca[c + 1] & 1)) {
      ca[c + 2] = dst;
      dst += HDR + ca[c];
    }
  }
  for (int lit = 2; lit < 2 * nvars + 2; lit++) {
    WVec *wl = &watches[lit];
    int k = 0;
    for (int i = 0; i < wl->size; i++) {
      Watch w = wl->data[i];
      if (ca[w.cref + 1] & 1) continue;
      w.cref = ca[w.cref + 2];
      wl->data[k++] = w;
    }
    wl->size = k;
  }
  for (int i = 0; i < trail_size; i++) {
    int v = trail[i] >> 1;
    if (reason[v] >= 0) reason[v] = ca[reason[v] + 2];
  }
  for (int c = 0; c < ca_size;) {
    int next = c + HDR + ca[c];
    if (!(ca[c + 1] & 1)) {
      int d = ca[c + 2];
      if (d != c) memmove(&ca[d], &ca[c], (size_t)(HDR + ca[c]) * sizeof(int));
    }
    c = next;
  }
  ca_size = dst;
  reductions++;
}

/* ---- Search ---- */

/* MiniSat's Luby sequence with base 2: 1 1 2 1 1 2 4 ... for x = 0, 1, 2, ... */
static int luby(int x) {
  int size = 1, seq = 0;
  while (size < x + 1) {
    seq++;
    size = 2 * size + 1;
  }
  while (size - 1 != x) {
    size = (size - 1) >> 1;
    seq--;
    x = x % size;
  }
  return 1 << seq;
}

/* Returns 10 (SAT), 20 (UNSAT), 0 when this restart's conflict budget is spent, or -1 when a search budget is. */
static int search(long long budget, long long *next_reduce, long long *reduce_gap) {
  long long local = 0;
  for (;;) {
    int confl = propagate();
    if (confl != REASON_NONE) {
      if (max_conflicts >= 0 && conflicts >= max_conflicts) return -1;
      conflicts++;
      local++;
      if (dl == 0) return 20;
      int lbd;
      int bt = analyze(confl, &lbd);
      cancel_until(bt);
      learnt_lits += learnt_size;
      write_proof(learnt, learnt_size, 0);
      if (learnt_size == 1) {
        enqueue(learnt[0], REASON_NONE);
      } else if (learnt_size == 2) {
        ipush(&bins[learnt[0] ^ 1], learnt[1]);
        ipush(&bins[learnt[1] ^ 1], learnt[0]);
        enqueue(learnt[0], -2 - learnt[1]);
      } else {
        int cr = alloc_clause(learnt, learnt_size, (lbd << 2) | 2);
        wpush(&watches[learnt[0] ^ 1], (Watch){cr, learnt[1]});
        wpush(&watches[learnt[1] ^ 1], (Watch){cr, learnt[0]});
        enqueue(learnt[0], cr);
      }
      decay();
    } else {
      if (local >= budget) {
        cancel_until(0);
        return 0;
      }
      if (conflicts >= *next_reduce) {
        reduce_db();
        *reduce_gap += 300;
        *next_reduce = conflicts + *reduce_gap;
      }
      int next = 0;
      while (next == 0 || val[2 * next] != 0) {
        if (heap_size == 0) return 10;
        next = heap_pop();
      }
      if (max_decisions >= 0 && decisions >= max_decisions) return -1;
      decisions++;
      trail_lim[dl++] = trail_size;
      enqueue(2 * next + phase[next], REASON_NONE);
    }
  }
}

/* ---- DIMACS input ---- */

static char *read_file(const char *path, size_t *len) {
  FILE *f = fopen(path, "rb");
  if (!f) die("cannot open input");
  size_t cap = 1 << 16, n = 0;
  char *buf = xrealloc(NULL, cap + 1);
  for (;;) {
    size_t r = fread(buf + n, 1, cap - n, f);
    n += r;
    if (n < cap) break;
    cap *= 2;
    buf = xrealloc(buf, cap + 1);
  }
  fclose(f);
  buf[n] = 0;
  *len = n;
  return buf;
}

/* Skips whitespace and `c` comment lines (a `c` is only special at the start of a line). */
static const char *skip_space(const char *s, int bol) {
  for (;;) {
    if (*s == '\n') {
      bol = 1;
      s++;
    } else if (*s == ' ' || *s == '\t' || *s == '\r') {
      s++;
    } else if (bol && *s == 'c') {
      while (*s && *s != '\n') s++;
    } else {
      return s;
    }
  }
}

static const char *parse_int(const char *s, long *out) {
  int neg = 0;
  long x = 0;
  if (*s == '-') {
    neg = 1;
    s++;
  }
  if (*s < '0' || *s > '9') die("bad DIMACS integer");
  while (*s >= '0' && *s <= '9') {
    x = x * 10 + (*s - '0');
    if (x > 100000000L) die("DIMACS integer too large");
    s++;
  }
  *out = neg ? -x : x;
  return s;
}

/* Normalizes and installs the parsed clauses; returns 1 when a clause is empty, 2 when input units contradict,
 * and 0 otherwise. */
static int install(const IVec *flat) {
  size_t nn = (size_t)nvars + 1;
  int *mark = xcalloc(nn, sizeof(int)), *mark_lit = xcalloc(nn, sizeof(int));
  uint8_t *occurs = xcalloc(nn, 1);
  IVec cl = {0};
  int unsat = 0, clause_id = 0;
  for (int i = 0; i < flat->size;) {
    clause_id++;
    cl.size = 0;
    int taut = 0;
    for (; flat->data[i] != 0; i++) {
      int x = flat->data[i];
      int v = x < 0 ? -x : x, lit = 2 * v + (x < 0);
      if (mark[v] == clause_id) {
        if (mark_lit[v] != lit) taut = 1;
        continue;
      }
      mark[v] = clause_id;
      mark_lit[v] = lit;
      ipush(&cl, lit);
    }
    i++;
    if (taut) continue;
    for (int k = 0; k < cl.size; k++) occurs[cl.data[k] >> 1] = 1;
    if (cl.size == 0) {
      unsat = 1;
    } else if (cl.size == 1) {
      int lit = cl.data[0];
      if (val[lit] == -1) unsat = unsat ? unsat : 2;
      else if (val[lit] == 0) enqueue(lit, REASON_NONE);
    } else if (cl.size == 2) {
      ipush(&bins[cl.data[0] ^ 1], cl.data[1]);
      ipush(&bins[cl.data[1] ^ 1], cl.data[0]);
    } else {
      int cr = alloc_clause(cl.data, cl.size, 0);
      wpush(&watches[cl.data[0] ^ 1], (Watch){cr, cl.data[1]});
      wpush(&watches[cl.data[1] ^ 1], (Watch){cr, cl.data[0]});
    }
  }
  for (int v = 1; v <= nvars; v++)
    if (occurs[v]) heap_insert(v);
  free(cl.data);
  free(mark);
  free(mark_lit);
  free(occurs);
  return unsat;
}

/* Frees every solver array so leak checkers see a clean exit. */
static void release_all(void) {
  for (int lit = 0; lit < 2 * nvars + 2; lit++) {
    free(bins[lit].data);
    free(watches[lit].data);
  }
  free(bins);
  free(watches);
  free(val);
  free(level);
  free(reason);
  free(phase);
  free(seen);
  free(trail);
  free(trail_lim);
  free(act);
  free(heap);
  free(heap_idx);
  free(learnt);
  free(toclear);
  free(stack);
  free(lvl_stamp);
  free(ca);
}

int main(int argc, char **argv) {
  if (argc < 2) die("usage: cdcl FILE.cnf [PROOF.drat | -] [MAX_CONFLICTS] [MAX_DECISIONS]");
  long long t0 = now_ns();
  size_t len;
  char *text = read_file(argv[1], &len);
  const char *s = skip_space(text, 1);
  if (strncmp(s, "p cnf", 5) != 0) die("missing problem line");
  long nv, nc;
  s = parse_int(skip_space(s + 5, 0), &nv);
  s = parse_int(skip_space(s, 0), &nc);
  IVec flat = {0};
  for (long k = 0; k < nc; k++) {
    for (;;) {
      long x;
      s = parse_int(skip_space(s, 0), &x);
      if (x < -nv || x > nv) die("literal out of range");
      ipush(&flat, (int)x);
      if (x == 0) break;
    }
  }
  free(text);
  long long t1 = now_ns();
  if (argc > 2 && strcmp(argv[2], "-") != 0) {
    proof = fopen(argv[2], "w");
    if (!proof) die("cannot open proof");
  }
  if (argc > 3) max_conflicts = atoll(argv[3]);
  if (argc > 4) max_decisions = atoll(argv[4]);
  nvars = (int)nv;
  size_t nl = 2 * (size_t)nvars + 2, nn = (size_t)nvars + 1, n2 = 2 * nn + 2;
  val = xcalloc(nl, 1);
  bins = xcalloc(nl, sizeof(IVec));
  watches = xcalloc(nl, sizeof(WVec));
  level = xcalloc(nn, sizeof(int));
  reason = xcalloc(nn, sizeof(int));
  phase = xcalloc(nn, 1);
  seen = xcalloc(nn, 1);
  trail = xcalloc(nn, sizeof(int));
  trail_lim = xcalloc(nn, sizeof(int));
  act = xcalloc(nn, sizeof(int));
  heap = xcalloc(nn, sizeof(int));
  heap_idx = xcalloc(nn, sizeof(int));
  learnt = xcalloc(nn, sizeof(int));
  toclear = xcalloc(n2, sizeof(int));
  stack = xcalloc(n2, sizeof(int));
  lvl_stamp = xcalloc(nn, sizeof(int));
  memset(phase, 1, nn);
  for (size_t i = 0; i < nn; i++) heap_idx[i] = -1;
  int status = 20;
  int inst = install(&flat);
  free(flat.data);
  if (inst == 2 && max_conflicts == 0) status = -1;
  if (!inst) {
    long long next_reduce = 2000, reduce_gap = 2000;
    for (int r = 0;; r++) {
      status = search(100LL * luby(r), &next_reduce, &reduce_gap);
      if (status != 0) break;
      restarts++;
    }
  }
  long long t2 = now_ns();
  if (proof) {
    if (status == 20) fputs("0\n", proof);
    fclose(proof);
  }
  printf("s %s\n", status == 10 ? "SATISFIABLE" : status == 20 ? "UNSATISFIABLE" : "UNKNOWN");
  printf("c stats conflicts %lld decisions %lld propagations %lld restarts %lld reductions %lld learnt_lits %lld "
         "deleted %lld parse_ns %lld solve_ns %lld\n",
         conflicts, decisions, propagations, restarts, reductions, learnt_lits, deleted, t1 - t0, t2 - t1);
  if (status == 10) {
    fputs("v", stdout);
    for (int v = 1; v <= nvars; v++) printf(" %d", val[2 * v] == 1 ? v : -v);
    fputs(" 0\n", stdout);
  }
  release_all();
  return status < 0 ? 0 : status;
}
