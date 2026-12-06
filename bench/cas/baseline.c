/* bench/cas/baseline.c -- C arm of the decimal accounting benchmark (w1): the same Python decimal algorithms
 * (28-digit ROUND_HALF_EVEN add, mul, divide, quantize) on unsigned __int128 coefficients, which hold every
 * intermediate of this workload (at most 38 digits). Prints the same result line as bench/cas/bench_cas.aln
 * and kernel_ns=<best of reps>.  Usage: baseline_c w1 [reps]   (other workloads print SKIP)
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef struct { int neg; u128 coef; int exp; } dec;

static u128 P10[39];

static int ndigits(u128 c) { int n = 1; while (n < 39 && c >= P10[n]) n++; return n; }

/* Drops `drop` digits from c with ties to even. */
static u128 rhe(u128 c, int drop) {
  u128 p = P10[drop], q = c / p, r = c - q * p;
  if (r == 0) return q;
  u128 t = 2 * r;
  if (t > p || (t == p && (q & 1))) q += 1;
  return q;
}

static dec fix(dec d, int prec) {
  int n = ndigits(d.coef);
  if (n <= prec) return d;
  u128 q = rhe(d.coef, n - prec);
  int e = d.exp + n - prec;
  if (ndigits(q) > prec) { q /= 10; e++; }
  dec r = {d.neg, q, e};
  return r;
}

static dec parse(const char *s) {
  dec d = {0, 0, 0};
  if (*s == '-') { d.neg = 1; s++; }
  int frac = -1;
  for (; *s; s++) {
    if (*s == '.') { frac = 0; continue; }
    d.coef = d.coef * 10 + (u128)(*s - '0');
    if (frac >= 0) frac++;
  }
  d.exp = frac > 0 ? -frac : 0;
  return d;
}

static dec add(dec a, dec b, int prec) {
  int e = a.exp < b.exp ? a.exp : b.exp;
  u128 x = a.coef * P10[a.exp - e], y = b.coef * P10[b.exp - e];
  dec r;
  if (a.neg == b.neg) { r.neg = a.neg; r.coef = x + y; }
  else if (x >= y) { r.neg = a.neg; r.coef = x - y; }
  else { r.neg = b.neg; r.coef = y - x; }
  if (r.coef == 0) r.neg = 0;
  r.exp = e;
  return fix(r, prec);
}

static dec mul(dec a, dec b, int prec) { dec r = {a.neg != b.neg, a.coef * b.coef, a.exp + b.exp}; return fix(r, prec); }

/* Python's Decimal.__truediv__ for nonzero operands. */
static dec divd(dec a, dec b, int prec) {
  int shift = ndigits(b.coef) - ndigits(a.coef) + prec + 1;
  int e = a.exp - b.exp - shift;
  u128 num = a.coef, den = b.coef;
  if (shift >= 0) num *= P10[shift]; else den *= P10[-shift];
  u128 q = num / den, r = num - q * den;
  if (r != 0) { if (q % 5 == 0) q += 1; }
  else { int ideal = a.exp - b.exp; while (e < ideal && q % 10 == 0) { q /= 10; e++; } }
  dec out = {a.neg != b.neg, q, e};
  return fix(out, prec);
}

static dec quantize(dec a, int e) {
  dec r = {a.neg, 0, e};
  r.coef = a.exp >= e ? a.coef * P10[a.exp - e] : rhe(a.coef, e - a.exp);
  return r;
}

static void u128str(u128 v, char *buf) {
  char t[48]; int n = 0;
  do { t[n++] = (char)('0' + (int)(v % 10)); v /= 10; } while (v);
  for (int i = 0; i < n; i++) buf[i] = t[n - 1 - i];
  buf[n] = 0;
}

/* Python's str(Decimal) for the plain range this workload produces. */
static void sci(dec d, char *out) {
  char ds[48]; u128str(d.coef, ds);
  int len = (int)strlen(ds), left = d.exp + len;
  char *o = out;
  if (d.neg) *o++ = '-';
  if (d.exp <= 0 && left > -6) {
    if (left <= 0) { *o++ = '0'; *o++ = '.'; for (int i = 0; i < -left; i++) *o++ = '0'; strcpy(o, ds); }
    else if (left >= len) strcpy(o, ds);
    else { memcpy(o, ds, (size_t)left); o += left; *o++ = '.'; strcpy(o, ds + left); }
  } else {
    *o++ = ds[0];
    if (len > 1) { *o++ = '.'; strcpy(o, ds + 1); o += len - 1; }
    sprintf(o, "E%+d", left - 1);
  }
}

static void w1(char *out) {
  dec rate = parse("0.0825"), three = parse("3"), total = {0, 0, 0}, share = {0, 0, 0};
  char buf[64];
  for (int i = 0; i < 71429; i++) {
    snprintf(buf, sizeof buf, "%d.%02d", (i * 7919) % 100000, (i * 31) % 100);
    dec price = parse(buf), qty = {0, (u128)(i % 50 + 1), 0};
    dec line = mul(price, qty, 28);
    dec tax = quantize(mul(line, rate, 28), -2);
    share = divd(add(line, tax, 28), three, 28);
    total = add(total, quantize(share, -2), 28);
  }
  char a[64], b[64];
  sci(total, a); sci(share, b);
  sprintf(out, "W1 total=%s last=%s", a, b);
}

int main(int argc, char **argv) {
  P10[0] = 1;
  for (int i = 1; i < 39; i++) P10[i] = P10[i - 1] * 10;
  const char *w = argc > 1 ? argv[1] : "w1";
  int reps = argc > 2 ? atoi(argv[2]) : 3;
  if (strcmp(w, "w1") != 0) { puts("SKIP unsupported workload"); return 0; }
  long long best = -1;
  char out[256];
  for (int r = 0; r < reps; r++) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    w1(out);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    long long dt = (long long)(t1.tv_sec - t0.tv_sec) * 1000000000LL + (t1.tv_nsec - t0.tv_nsec);
    if (best < 0 || dt < best) best = dt;
  }
  puts(out);
  printf("kernel_ns=%lld\n", best);
  return 0;
}
