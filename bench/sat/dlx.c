/* Benchmark Algorithm X: [left,right,up,down,column,row,size] records in one slab. */
#define _POSIX_C_SOURCE 199309L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

struct instance { int p, c, rows, used; int *offset, *cols; };

static int number(FILE *f, int lo, int hi) {
  long value;
  if (fscanf(f, "%ld", &value) != 1 || value < lo || value > hi) {
    fputs("invalid DLX fixture\n", stderr); exit(2);
  }
  return (int)value;
}

static void *alloc(size_t n, size_t size) {
  void *p = calloc(n ? n : 1, size);
  if (!p) exit(2);
  return p;
}

static struct instance read_instance(FILE *f) {
  struct instance q;
  q.p = number(f, 0, 100000);
  q.c = number(f, q.p, 100000);
  q.rows = number(f, 0, 100000);
  q.used = number(f, 0, 3000000);
  q.offset = alloc((size_t)q.rows + 1, sizeof(int));
  q.cols = alloc((size_t)q.used, sizeof(int));
  int next = 0;
  for (int r = 0; r < q.rows; r++) {
    int k = number(f, 1, q.used - next);
    for (int j = 0; j < k; j++) q.cols[next++] = number(f, 0, q.c - 1);
    q.offset[r + 1] = next;
  }
  if (next != q.used) exit(2);
  return q;
}

enum { L, R, U, D, C, ROW, S, WIDTH };
#define A(i, f) a[(size_t)(i) * WIDTH + (f)]

static void cover(int *a, int c) {
  A(A(c, L), R) = A(c, R);
  A(A(c, R), L) = A(c, L);
  for (int i = A(c, D); i != c; i = A(i, D)) {
    for (int j = A(i, R); j != i; j = A(j, R)) {
      A(A(j, U), D) = A(j, D);
      A(A(j, D), U) = A(j, U);
      A(A(j, C), S)--;
    }
  }
}

static void uncover(int *a, int c) {
  for (int i = A(c, U); i != c; i = A(i, U)) {
    for (int j = A(i, L); j != i; j = A(j, L)) {
      A(A(j, U), D) = A(A(j, D), U) = j;
      A(A(j, C), S)++;
    }
  }
  A(A(c, L), R) = A(A(c, R), L) = c;
}

static uint64_t search(int *a) {
  int c = A(0, R);
  if (!c) return 1;
  for (int h = A(c, R); h && A(c, S); h = A(h, R))
    if (A(h, S) < A(c, S)) c = h;
  if (!A(c, S)) return 0;
  uint64_t result = 0;
  cover(a, c);
  for (int r = A(c, D); r != c; r = A(r, D)) {
    for (int j = A(r, R); j != r; j = A(j, R)) cover(a, A(j, C));
    result += search(a);
    for (int j = A(r, L); j != r; j = A(j, L)) uncover(a, A(j, C));
  }
  uncover(a, c);
  return result;
}

static uint64_t solve(const struct instance *q) {
  int *a = alloc((size_t)(q->c + q->used + 1) * WIDTH, sizeof(int));
  for (int i = 0; i <= q->c; i++) {
    A(i, L) = i == 0 ? q->p : i <= q->p ? i - 1 : i;
    A(i, R) = i < q->p ? i + 1 : i == q->p ? 0 : i;
    A(i, U) = A(i, D) = i;
  }
  int x = q->c + 1;
  for (int i = 0; i < q->rows; i++) {
    int lo = q->offset[i], hi = q->offset[i + 1], width = hi - lo;
    for (int j = 0; j < width; j++, x++) {
      int c = q->cols[lo + j] + 1, u = A(c, U);
      A(x, L) = j ? x - 1 : x + width - 1;
      A(x, R) = j == width - 1 ? x - j : x + 1;
      A(x, D) = A(x, C) = c;
      A(x, U) = u; A(x, ROW) = i;
      A(u, D) = A(c, U) = x;
      A(c, S)++;
    }
  }
  uint64_t result = search(a);
  free(a);
  return result;
}

static uint64_t now(void) {
  struct timespec t;
  if (clock_gettime(CLOCK_MONOTONIC, &t)) exit(2);
  return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec;
}

int main(int argc, char **argv) {
  if (argc != 2) return 2;
  FILE *f = fopen(argv[1], "r");
  if (!f) return 2;
  int n = number(f, 1, 100);
  struct instance *qs = alloc((size_t)n, sizeof(*qs));
  uint64_t *answers = alloc((size_t)n, sizeof(*answers));
  for (int i = 0; i < n; i++) qs[i] = read_instance(f);
  fclose(f);
  uint64_t start = now();
  for (int i = 0; i < n; i++) answers[i] = solve(&qs[i]);
  uint64_t elapsed = now() - start;
  printf("%llu\n", (unsigned long long)elapsed);
  for (int i = 0; i < n; i++) {
    printf("%s%llu", i ? " " : "", (unsigned long long)answers[i]);
    free(qs[i].offset); free(qs[i].cols);
  }
  puts(""); free(answers); free(qs);
  return 0;
}
