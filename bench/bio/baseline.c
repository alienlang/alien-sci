/* Standalone C11 benchmark arm. This consumes only the benchmark's own fixtures. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 1000
#define W (N + 1)
#define BLOCKS ((N + 59) / 60)
#define MASK ((UINT64_C(1) << 60) - 1)
#define INIT UINT32_C(2166136261)
#define NEG (-1000000)

typedef unsigned char byte;
typedef struct { int m, i, d; } cell;

static uint32_t mix(uint32_t h, uint32_t x) { return (h ^ x) * UINT32_C(16777619); }
static int state(cell c) { return c.m >= c.i && c.m >= c.d ? 1 : c.i >= c.d ? 2 : 3; }
static int score(cell c, int s) { return s == 1 ? c.m : s == 2 ? c.i : c.d; }
static uint64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) exit(2);
    return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec;
}

static uint32_t smith(const byte *q, const byte *r, uint32_t h, byte *trace) {
    cell rows[2][W];
    for (int j = 0; j < W; ++j) rows[0][j] = (cell){0, NEG, NEG};
    int hi = 0, hj = 0, hs = 1, high = 0;
    for (int i = 1; i < W; ++i) {
        cell *prev = rows[(i - 1) & 1], *next = rows[i & 1];
        next[0] = (cell){0, NEG, NEG};
        for (int j = 1; j < W; ++j) {
            cell d = prev[j - 1], u = prev[j], l = next[j - 1];
            cell ip = {u.m - 5, u.i - 1, u.d - 5}, dp = {l.m - 5, l.i - 5, l.d - 1};
            int md = state(d), is = state(ip), ds = state(dp);
            int m = score(d, md) + (q[i - 1] == r[j - 1] ? 2 : -3);
            cell n = {m > 0 ? m : 0, score(ip, is), score(dp, ds)};
            trace[i * W + j] = (byte)((m > 0 ? md : 0) | (is << 2) | (ds << 4));
            next[j] = n;
            int st = state(n), v = score(n, st);
            if (v > high) { high = v; hi = i; hj = j; hs = st; }
        }
    }
    h = mix(mix(mix(h, (uint32_t)high), (uint32_t)hi), (uint32_t)hj);
    int op = 0, run = 0, cols = 0;
    for (;;) {
        int parent = (trace[hi * W + hj] >> (2 * (hs - 1))) & 3;
        if (!parent) break;
        if (hs != 3) --hi;
        if (hs != 2) --hj;
        int c = hs == 2 ? 'I' : hs == 3 ? 'D' : q[hi] == r[hj] ? '=' : 'X';
        if (run && c != op) { h = mix(mix(h, (uint32_t)run), (uint32_t)op); run = 0; }
        op = c;
        ++run;
        ++cols;
        hs = parent;
    }
    if (run) h = mix(mix(h, (uint32_t)run), (uint32_t)op);
    return mix(mix(mix(h, (uint32_t)hi), (uint32_t)hj), (uint32_t)cols);
}

static uint32_t myers(const byte *q, const byte *r, uint32_t h) {
    uint64_t eq[256][BLOCKS] = {{0}}, pv[BLOCKS], mv[BLOCKS] = {0};
    for (int i = 0; i < N; ++i) eq[q[i]][i / 60] |= UINT64_C(1) << (i % 60);
    for (int b = 0; b < BLOCKS; ++b) pv[b] = MASK;
    int dist = N;
    for (int j = 0; j < N; ++j) {
        int hin = 1;
        for (int b = 0; b < BLOCKS; ++b) {
            uint64_t v = eq[r[j]][b], xv = v | mv[b], eh = v | (uint64_t)(hin < 0);
            uint64_t xh = (((eh & pv[b]) + pv[b]) ^ pv[b]) | eh;
            uint64_t hp = mv[b] | ~(xh | pv[b]), hm = pv[b] & xh;
            int shift = b == BLOCKS - 1 ? (N - 1) % 60 : 59;
            int hout = (int)((hp >> shift) & 1) - (int)((hm >> shift) & 1);
            hp = (hp << 1) | (uint64_t)(hin > 0);
            hm = (hm << 1) | (uint64_t)(hin < 0);
            pv[b] = (hm | ~(xv | hp)) & MASK;
            mv[b] = hp & xv;
            hin = hout;
        }
        dist += hin;
    }
    return mix(mix(h, (uint32_t)dist), N);
}

static int base(byte c) {
    switch (c & 223) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; }
}

static uint32_t sketch(const byte *s, uint32_t h) {
    uint32_t f = 0, r = 0, key[10];
    int hpos = 0, tail = 0, run = 0, last = -1, pos[10];
    for (int j = 0; j < N; ++j) {
        int c = base(s[j]);
        if (c < 0) { f = r = 0; hpos = tail = run = 0; last = -1; continue; }
        f = ((f << 2) | (uint32_t)c) & UINT32_C(1073741823);
        r = (r >> 2) | ((uint32_t)(3 - c) << 28);
        if (++run < 15) continue;
        int p = j - 14, flip = r < f;
        uint32_t k = flip ? r : f;
        if (hpos < tail && (pos[hpos % 10] >> 1) <= p - 10) ++hpos;
        while (tail > hpos && key[(tail - 1) % 10] > k) --tail;
        key[tail % 10] = k;
        pos[tail++ % 10] = 2 * p + flip;
        int win = pos[hpos % 10];
        if (run >= 24 && (win >> 1) != last) {
            last = win >> 1;
            h = mix(mix(mix(h, (uint32_t)last), key[hpos % 10]), (uint32_t)(win & 1));
        }
    }
    return h;
}

static const byte *line(const byte *p, const byte *end) {
    if (p >= end) exit(2);
    const byte *next = memchr(p, '\n', (size_t)(end - p));
    if (!next) exit(2);
    return next;
}

static uint32_t fastq(const byte *p, size_t len) {
    const byte *end = p + len;
    uint32_t h = INIT;
    for (int i = 0; i < 10000; ++i) {
        const byte *id = line(p, end), *s = id + 1, *q0 = line(s, end) + 1, *q = line(q0, end) + 1;
        const byte *e = line(q, end);
        if (*p != '@' || id - p < 2 || p[1] <= ' ' || q0 - s != W || q - q0 != 2 || *q0 != '+' || e - q != N) exit(2);
        for (const byte *k = p + 1; k < id; ++k) if (*k < 32 || *k > 126) exit(2);
        for (int j = 0; j < N; ++j) {
            int c = s[j] & 223;
            if (q[j] < 33 || q[j] > 126 || (c < 'A' || c > 'Z')) exit(2);
        }
        h = sketch(s, mix(mix(mix(mix(h, (uint32_t)(id - p - 1)), N), q[0]), q[N - 1]));
        p = e + 1;
    }
    if (p != end) exit(2);
    return h;
}

static byte *read_input(const char *root, const char *name, size_t *n) {
    char path[4096];
    int count = snprintf(path, sizeof path, "%s/%s", root, name);
    if (count < 0 || (size_t)count >= sizeof path) exit(2);
    FILE *file = fopen(path, "rb");
    if (!file || fseek(file, 0, SEEK_END)) exit(2);
    long size = ftell(file);
    if (size <= 0 || size > 22000000 || fseek(file, 0, SEEK_SET)) exit(2);
    *n = (size_t)size;
    byte *data = malloc(*n);
    if (!data || fread(data, 1, *n, file) != *n || fclose(file)) exit(2);
    return data;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    size_t n, m;
    byte *p = read_input(argv[1], "pairs.bin", &n), *q = read_input(argv[1], "reads.fq", &m);
    byte *trace = calloc(W * W, 1);
    if (n != 4000000 || !trace) return 2;
    uint32_t a = INIT, b = INIT;
    uint64_t s = ns();
    for (int i = 0; i < 400000; i += 2000) a = smith(p + i, p + i + N, a, trace);
    uint64_t t = ns();
    for (size_t i = 0; i < n; i += 2000) b = myers(p + i, p + i + N, b);
    uint64_t u = ns();
    uint32_t c = fastq(q, m);
    uint64_t v = ns();
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n", t-s, u-t, v-u, a, b, c);
    free(trace);
    free(q);
    free(p);
    return 0;
}
