/* Independent, single-threaded C baselines for the checked-in benchmark workloads. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void *alloc(size_t count, size_t width) {
    void *ptr = calloc(count, width);
    if (!ptr) abort();
    return ptr;
}
static int64_t nanos(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return (int64_t)t.tv_sec * 1000000000 + t.tv_nsec;
}
static int read_int(FILE *f) {
    int x;
    if (fscanf(f, "%d", &x) != 1) abort();
    return x;
}
static int min(int a, int b) { return a < b ? a : b; }

typedef struct { double key; int v; } Item;
typedef struct { Item *data; int size; } Heap;
static bool earlier(Item a, Item b) {
    return a.key < b.key || (a.key == b.key && a.v < b.v);
}
static void enqueue(Heap *q, Item x) {
    int i = q->size++;
    while (i && earlier(x, q->data[(i - 1) / 2])) {
        q->data[i] = q->data[(i - 1) / 2];
        i = (i - 1) / 2;
    }
    q->data[i] = x;
}
static Item dequeue(Heap *q) {
    Item result = q->data[0], x = q->data[--q->size];
    int i = 0;
    while (2 * i + 1 < q->size) {
        int j = 2 * i + 1;
        if (j + 1 < q->size && earlier(q->data[j + 1], q->data[j])) ++j;
        if (!earlier(q->data[j], x)) break;
        q->data[i] = q->data[j];
        i = j;
    }
    q->data[i] = x;
    return result;
}

typedef struct { int u, v, cap, cost; } Input;
typedef struct { int v, next, cap, cost; } Arc;
typedef struct { int n, m, *head; Arc *a; } Graph;
static Graph residual(int n, int m, const Input *input) {
    Graph g = {n, m, alloc(n, sizeof(int)), alloc(2 * m, sizeof(Arc))};
    for (int i = 0; i < n; ++i) g.head[i] = -1;
    for (int i = m - 1; i >= 0; --i) {
        Input e = input[i];
        g.a[2 * i + 1] = (Arc){e.u, g.head[e.v], 0, -e.cost};
        g.head[e.v] = 2 * i + 1;
        g.a[2 * i] = (Arc){e.v, g.head[e.u], e.cap, e.cost};
        g.head[e.u] = 2 * i;
    }
    return g;
}
static int send(Graph g, int u, const int *level, int *cursor, int delta) {
    if (u == g.n - 1) return delta;
    for (int *p = &cursor[u]; *p >= 0; *p = g.a[*p].next) {
        Arc *e = &g.a[*p];
        if (e->cap && level[e->v] == level[u] + 1) {
            int d = send(g, e->v, level, cursor, min(delta, e->cap));
            if (d) { e->cap -= d; g.a[*p ^ 1].cap += d; return d; }
        }
    }
    return 0;
}
static int dinic(Graph g) {
    int *mem = alloc(3 * g.n, sizeof(int));
    int *level = mem, *q = mem + g.n, *cursor = q + g.n, total = 0;
    do {
        for (int i = 0; i < g.n; ++i) level[i] = -1;
        q[0] = level[0] = 0;
        for (int read = 0, end = 1; read < end; ++read) {
            int u = q[read];
            for (int i = g.head[u]; i >= 0; i = g.a[i].next) {
                Arc e = g.a[i];
                if (e.cap && level[e.v] < 0) { level[e.v] = level[u] + 1; q[end++] = e.v; }
            }
        }
        if (level[g.n - 1] < 0) break;
        memcpy(cursor, g.head, g.n * sizeof(int));
        int d;
        while ((d = send(g, 0, level, cursor, INT_MAX))) total += d;
    } while (true);
    free(mem);
    return total;
}
static int min_cost(Graph g, int64_t *cost) {
    int *mem = alloc(3 * g.n, sizeof(int));
    int *p = mem, *d = mem + g.n, *parent = d + g.n;
    Heap q = {alloc(2 * g.m + 1, sizeof(Item)), 0};
    int total = 0, end = g.n - 1, inf = 1 << 29;
    for (int k = 0; k < g.n; ++k) {
        bool changed = false;
        for (int i = 0; i < g.m * 2; i += 2) {
            int u = g.a[i ^ 1].v, v = g.a[i].v, cand = p[u] + g.a[i].cost;
            if (g.a[i].cap && cand < p[v]) { p[v] = cand; changed = true; }
        }
        if (!changed) break;
        if (k == end) abort();
    }
    while (true) {
        q.size = 0;
        for (int i = 0; i < g.n; ++i) d[i] = inf;
        d[0] = 0; enqueue(&q, (Item){0, 0});
        while (q.size) {
            Item x = dequeue(&q);
            int u = x.v;
            if (x.key != d[u]) continue;
            if (u == end) break;
            for (int i = g.head[u]; i >= 0; i = g.a[i].next) {
                Arc e = g.a[i];
                int val = d[u] + e.cost + p[u] - p[e.v];
                if (e.cap && val < d[e.v]) { d[e.v] = val; parent[e.v] = i; enqueue(&q, (Item){val, e.v}); }
            }
        }
        if (d[end] == inf) break;
        for (int x = 0; x < g.n; ++x) p[x] += min(d[x], d[end]);
        int delta = INT_MAX;
        for (int v = end; v; v = g.a[parent[v] ^ 1].v) delta = min(delta, g.a[parent[v]].cap);
        for (int v = end; v; v = g.a[parent[v] ^ 1].v) {
            int a = parent[v];
            g.a[a].cap -= delta; g.a[a ^ 1].cap += delta;
            *cost += (int64_t)delta * g.a[a].cost;
        }
        total += delta;
    }
    free(q.data); free(mem);
    return total;
}

static int64_t hungarian(int n, const int *cost) {
    int width = n + 1;
    int *w = alloc(6 * width, sizeof(int));
    int *u = w, *v = w + width, *p = v + width, *way = p + width, *slack = way + width, *used = slack + width;
    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j = 0;
        do {
            used[j] = i;
            int r = p[j], delta = INT_MAX, k = 0;
            for (int c = 1; c <= n; ++c) if (used[c] != i) {
                int x = cost[(r - 1) * n + c - 1] - u[r] - v[c];
                if (!j || x < slack[c]) { slack[c] = x; way[c] = j; }
                if (slack[c] < delta) { delta = slack[c]; k = c; }
            }
            for (int c = 0; c <= n; ++c) {
                if (used[c] == i) { u[p[c]] += delta; v[c] -= delta; }
                else slack[c] -= delta;
            }
            j = k;
        } while (p[j]);
        while (j) { int k = way[j]; p[j] = p[k]; j = k; }
    }
    int64_t value = 0;
    for (int j = 1; j <= n; ++j) value += cost[(p[j] - 1) * n + j - 1];
    free(w);
    return value;
}

#define MAX_VAR 12
#define MAX_ROW 32
#define EPS 1e-9
typedef struct { int n, m, a[MAX_ROW][MAX_VAR], b[MAX_ROW], c[MAX_VAR]; } Model;
typedef struct {
    int m, n, basic[MAX_ROW], free[MAX_VAR + 1];
    double d[MAX_ROW + 2][MAX_VAR + 2];
} Tableau;
static void pivot(Tableau *t, int r, int s) {
    double inv = 1.0 / t->d[r][s];
    for (int i = 0; i <= t->m + 1; ++i) if (i != r)
        for (int j = 0; j <= t->n + 1; ++j) if (j != s)
            t->d[i][j] -= t->d[r][j] * t->d[i][s] * inv;
    for (int j = 0; j <= t->n + 1; ++j) if (j != s) t->d[r][j] *= inv;
    for (int i = 0; i <= t->m + 1; ++i) if (i != r) t->d[i][s] *= -inv;
    t->d[r][s] = inv;
    int q = t->basic[r]; t->basic[r] = t->free[s]; t->free[s] = q;
}
static bool simplex(Tableau *t, int phase) {
    int rhs = t->n + 1, row = phase == 1 ? t->m + 1 : t->m;
    for (int steps = 0; steps < 10000; ++steps) {
        int s = -1, r = -1;
        for (int j = 0; j <= t->n; ++j)
            if ((phase == 1 || t->free[j] >= 0) && t->d[row][j] < -EPS &&
                    (s < 0 || t->free[j] < t->free[s])) s = j;
        if (s < 0) return true;
        double ratio = INFINITY;
        for (int i = 0; i < t->m; ++i) if (t->d[i][s] > EPS) {
            double q = t->d[i][rhs] / t->d[i][s];
            if (r < 0 || q < ratio - EPS || (fabs(q - ratio) <= EPS && t->basic[i] < t->basic[r])) {
                r = i; ratio = q;
            }
        }
        if (r < 0) return false;
        pivot(t, r, s);
    }
    abort();
}
static bool relaxation(const Model *m, int zeros, int ones, double *point, double *value) {
    Tableau t = {.n = m->n, .m = m->m + m->n};
    int rhs = m->n + 1, r = 0;
    for (int i = 0; i < t.m; ++i) {
        t.d[i][rhs] = i < m->m ? m->b[i] : 1;
        t.d[i][m->n] = -1;
        t.basic[i] = m->n + i;
        for (int j = 0; j < m->n; ++j) {
            if (i < m->m) {
                t.d[i][j] = m->a[i][j];
                if (ones & (1 << j)) t.d[i][rhs] -= m->a[i][j];
            } else if (i - m->m == j) {
                t.d[i][j] = 1;
                if ((zeros | ones) & (1 << j)) t.d[i][rhs] = 0;
            }
        }
        if (t.d[i][rhs] < t.d[r][rhs]) r = i;
    }
    for (int j = 0; j < m->n; ++j) { t.d[t.m][j] = m->c[j]; t.free[j] = j; }
    t.free[m->n] = -1; t.d[t.m + 1][m->n] = 1;
    if (t.d[r][rhs] < -EPS) {
        pivot(&t, r, m->n);
        if (!simplex(&t, 1) || t.d[t.m + 1][rhs] < -EPS) return false;
        for (int i = 0; i < t.m; ++i) if (t.basic[i] < 0) {
            for (int j = 0; j <= m->n; ++j)
                if (fabs(t.d[i][j]) > EPS) { pivot(&t, i, j); break; }
        }
    }
    if (!simplex(&t, 2)) abort();
    *value = 0.0;
    for (int j = 0; j < m->n; ++j) point[j] = (ones >> j) & 1;
    for (int i = 0; i < t.m; ++i) if (t.basic[i] >= 0 && t.basic[i] < m->n) point[t.basic[i]] += t.d[i][rhs];
    for (int j = 0; j < m->n; ++j) *value += point[j] * m->c[j];
    return true;
}

typedef struct { int zeros, ones; } Task;
static int branch_and_bound(const Model *m) {
    int limit = (2 << m->n) + 1;
    Task *jobs = alloc(limit, sizeof(Task));
    Heap queue = {alloc(limit, sizeof(Item)), 0};
    int next = 1, best = INT_MAX;
    enqueue(&queue, (Item){-INFINITY, 0});
    while (queue.size) {
        Item pick = dequeue(&queue);
        if (pick.key > best + EPS) break;
        Task job = jobs[pick.v];
        double point[MAX_VAR], bound;
        if (!relaxation(m, job.zeros, job.ones, point, &bound) || bound > best + EPS) continue;
        int j = -1;
        double most = EPS;
        for (int k = 0; k < m->n; ++k) {
            double gap = fabs(point[k] - round(point[k]));
            if (gap > most) { j = k; most = gap; }
        }
        if (j < 0) {
            best = min(best, (int)llround(bound));
        } else {
            assert(next + 1 < limit && !((job.zeros | job.ones) & (1 << j)));
            jobs[next] = (Task){job.zeros | (1 << j), job.ones};
            enqueue(&queue, (Item){bound, next++});
            jobs[next] = (Task){job.zeros, job.ones | (1 << j)};
            enqueue(&queue, (Item){bound, next++});
        }
    }
    free(queue.data); free(jobs);
    assert(best != INT_MAX);
    return best;
}

static void measure(const char *kind, FILE *f) {
    if (!strcmp(kind, "assignment")) {
        int n = read_int(f);
        assert(n == 500);
        int *c = alloc(n * n, sizeof(int));
        for (int i = 0; i < n * n; ++i) c[i] = read_int(f);
        int64_t t = nanos(), value = hungarian(n, c);
        printf("%" PRId64 " %" PRId64 "\n", nanos() - t, value);
        free(c);
    } else if (!strcmp(kind, "milp")) {
        Model models[20] = {0};
        assert(read_int(f) == 20);
        for (int i = 0; i < 20; ++i) {
            Model *m = &models[i];
            m->n = read_int(f); m->m = read_int(f);
            assert(m->n > 0 && m->n <= MAX_VAR && m->m > 0 && m->m + m->n <= MAX_ROW);
            for (int r = 0; r < m->m; ++r) for (int j = 0; j < m->n; ++j) m->a[r][j] = read_int(f);
            for (int r = 0; r < m->m; ++r) m->b[r] = read_int(f);
            for (int j = 0; j < m->n; ++j) m->c[j] = read_int(f);
        }
        int result[20];
        int64_t t = nanos();
        for (int i = 0; i < 20; ++i) result[i] = branch_and_bound(&models[i]);
        printf("%" PRId64 " ", nanos() - t);
        for (int i = 0; i < 20; ++i) printf("%s%d", i ? "," : "", result[i]);
        puts("");
    } else {
        bool cost = !strcmp(kind, "min-cost");
        int n = read_int(f), m = read_int(f);
        assert((cost && n == 1000 && m == 8000) || (!strcmp(kind, "max-flow") && n == 5000 && m == 40000));
        Input *edges = alloc(m, sizeof(Input));
        for (int i = 0; i < m; ++i) {
            int u = read_int(f), v = read_int(f), cap = read_int(f), c = read_int(f);
            assert(u >= 0 && u < n && v >= 0 && v < n && cap > 0);
            edges[i] = (Input){u, v, cap, c};
        }
        int64_t t = nanos(), val = 0;
        Graph g = residual(n, m, edges);
        int result = cost ? min_cost(g, &val) : dinic(g);
        int64_t elapsed = nanos() - t;
        printf("%" PRId64 " %d", elapsed, result);
        if (cost) printf(",%" PRId64, val);
        puts("");
        free(g.head); free(g.a); free(edges);
    }
}
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    FILE *f = fopen(argv[2], "r");
    if (!f) return 2;
    measure(argv[1], f);
    fclose(f);
    return 0;
}
