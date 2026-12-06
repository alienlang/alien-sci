/* C11 reference baseline for the 6-language sparse direct & eigen benchmark.
 * Zero external dependencies beyond libc/libm; builds cleanly under -Wall -Wextra -Werror
 * and -fsanitize=address,undefined,leak. Uses 16-accumulator vdot matching Alien's f64-vec-dot. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1.0e-6;
}

static uint32_t lcg_step(uint32_t s) { return (uint32_t)((uint64_t)s * 1664525u + 1013904223u); }

static int32_t fold6(int32_t h, double v) {
  double x = v * 1.0e6;
  int64_t q = (int64_t)(x < 0.0 ? x - 0.5 : x + 0.5);
  return (int32_t)(((int64_t)h * 65599 + q) & 0x7FFFFFFF);
}

typedef struct {
  int nrows, ncols, nnz;
  int *indptr;
  int *indices;
  double *data;
} Csr;

static void csr_free(Csr *a) {
  free(a->indptr);
  free(a->indices);
  free(a->data);
}

static Csr csr_poisson_2d(int nx, int ny) {
  int n = nx * ny;
  int nnz = 5 * n - 2 * (nx + ny);
  Csr a = {n, n, nnz, calloc((size_t)(n + 1), sizeof(int)),
           malloc((size_t)nnz * sizeof(int)), malloc((size_t)nnz * sizeof(double))};
  int w = 0;
  for (int i = 0; i < nx; i++) {
    for (int j = 0; j < ny; j++) {
      int k = i * ny + j;
      a.indptr[k] = w;
      if (i > 0) { a.indices[w] = k - ny; a.data[w++] = -1.0; }
      if (j > 0) { a.indices[w] = k - 1; a.data[w++] = -1.0; }
      a.indices[w] = k; a.data[w++] = 4.0;
      if (j + 1 < ny) { a.indices[w] = k + 1; a.data[w++] = -1.0; }
      if (i + 1 < nx) { a.indices[w] = k + ny; a.data[w++] = -1.0; }
    }
  }
  a.indptr[n] = w;
  return a;
}

static Csr csr_transpose(const Csr *a) {
  Csr t = {a->ncols, a->nrows, a->nnz, calloc((size_t)(a->ncols + 1), sizeof(int)),
           malloc((size_t)a->nnz * sizeof(int)), malloc((size_t)a->nnz * sizeof(double))};
  for (int k = 0; k < a->nnz; k++) t.indptr[a->indices[k] + 1]++;
  for (int i = 0; i < a->ncols; i++) t.indptr[i + 1] += t.indptr[i];
  int *cur = malloc((size_t)a->ncols * sizeof(int));
  memcpy(cur, t.indptr, (size_t)a->ncols * sizeof(int));
  for (int i = 0; i < a->nrows; i++) {
    for (int k = a->indptr[i]; k < a->indptr[i + 1]; k++) {
      int c = a->indices[k];
      int pos = cur[c]++;
      t.indices[pos] = i;
      t.data[pos] = a->data[k];
    }
  }
  free(cur);
  return t;
}

static Csr csr_from_rect_lcg(int m, int n, int nnz, uint32_t seed) {
  int *ri = malloc((size_t)nnz * sizeof(int));
  int *ci = malloc((size_t)nnz * sizeof(int));
  double *vi = malloc((size_t)nnz * sizeof(double));
  uint32_t s = seed;
  for (int k = 0; k < nnz; k++) {
    s = lcg_step(s); ri[k] = (int)((s >> 8) % (uint32_t)m);
    s = lcg_step(s); ci[k] = (int)((s >> 8) % (uint32_t)n);
    s = lcg_step(s); vi[k] = (double)(s >> 8) * 1.1920928955078125e-7 - 1.0;
  }
  /* Build unsorted CSR then double-transpose + sum duplicates */
  int *p = calloc((size_t)(m + 1), sizeof(int));
  for (int k = 0; k < nnz; k++) p[ri[k] + 1]++;
  for (int i = 0; i < m; i++) p[i + 1] += p[i];
  int *cur = malloc((size_t)m * sizeof(int));
  memcpy(cur, p, (size_t)m * sizeof(int));
  int *ind = malloc((size_t)nnz * sizeof(int));
  double *dat = malloc((size_t)nnz * sizeof(double));
  for (int k = 0; k < nnz; k++) {
    int pos = cur[ri[k]]++;
    ind[pos] = ci[k];
    dat[pos] = vi[k];
  }
  free(ri); free(ci); free(vi); free(cur);
  Csr raw = {m, n, nnz, p, ind, dat};
  Csr t1 = csr_transpose(&raw); csr_free(&raw);
  Csr t2 = csr_transpose(&t1); csr_free(&t1);
  /* Sum adjacent duplicate columns per row */
  int *np = calloc((size_t)(m + 1), sizeof(int));
  int *ni = malloc((size_t)nnz * sizeof(int));
  double *nd = malloc((size_t)nnz * sizeof(double));
  int w = 0;
  for (int i = 0; i < m; i++) {
    np[i] = w;
    int rstart = w;
    for (int k = t2.indptr[i]; k < t2.indptr[i + 1]; k++) {
      int c = t2.indices[k];
      double v = t2.data[k];
      if (w > rstart && ni[w - 1] == c) nd[w - 1] += v;
      else { ni[w] = c; nd[w++] = v; }
    }
  }
  np[m] = w;
  csr_free(&t2);
  Csr out = {m, n, w, np, ni, nd};
  return out;
}

static void spmv(const Csr *a, const double *x, double *y) {
  for (int i = 0; i < a->nrows; i++) {
    double s = 0.0;
    for (int k = a->indptr[i]; k < a->indptr[i + 1]; k++) s += a->data[k] * x[a->indices[k]];
    y[i] = s;
  }
}

/* ---- Workload 1: CSparse AMD + Etree + Counts + Up-Looking Sparse Cholesky + 20 RHS Solves ---- */

static inline int amd_flip(int x) { return -2 - x; }

static int *amd_order(const Csr *a) {
  int n = a->nrows;
  int nnz_off = 0;
  for (int i = 0; i < n; i++)
    for (int k = a->indptr[i]; k < a->indptr[i + 1]; k++)
      if (a->indices[k] != i) nnz_off++;
  int iwmax = nnz_off + nnz_off / 5 + 2 * n + 64;
  int *pe = malloc((size_t)(n + 1) * sizeof(int));
  int *nv = malloc((size_t)(n + 1) * sizeof(int));
  int *vlen = malloc((size_t)(n + 1) * sizeof(int));
  int *elen = malloc((size_t)(n + 1) * sizeof(int));
  int *w = malloc((size_t)(n + 1) * sizeof(int));
  int *deg = malloc((size_t)(n + 1) * sizeof(int));
  int *head = malloc((size_t)(n + 1) * sizeof(int));
  int *nxt = malloc((size_t)(n + 1) * sizeof(int));
  int *last = malloc((size_t)(n + 1) * sizeof(int));
  int *hhead = malloc((size_t)(n + 1) * sizeof(int));
  int *hval = malloc((size_t)(n + 1) * sizeof(int));
  int *hmark = calloc((size_t)(n + 1), sizeof(int));
  int *iw = malloc((size_t)iwmax * sizeof(int));
  for (int i = 0; i <= n; i++) { head[i] = -1; hhead[i] = -1; nxt[i] = -1; last[i] = -1; }
  int pfree = 0, nel = 0;
  for (int i = 0; i < n; i++) {
    pe[i] = pfree;
    for (int k = a->indptr[i]; k < a->indptr[i + 1]; k++)
      if (a->indices[k] != i) iw[pfree++] = a->indices[k];
    int dg = pfree - pe[i];
    nv[i] = 1; vlen[i] = dg; elen[i] = 0; w[i] = 1; deg[i] = dg;
    if (dg == 0) { pe[i] = -1; elen[i] = amd_flip(nel++); w[i] = 0; }
    else {
      int h = head[dg]; nxt[i] = h; last[i] = -1;
      if (h >= 0) last[h] = i;
      head[dg] = i;
    }
  }
  int mindeg = 0, wflg = 2, lemax = 0, stamp = 0;
  while (nel < n) {
    while (mindeg < n && head[mindeg] < 0) mindeg++;
    if (mindeg >= n) break;
    int k = head[mindeg];
    {
      int p = last[k], q = nxt[k];
      if (q >= 0) last[q] = p;
      if (p >= 0) nxt[p] = q; else head[mindeg] = q;
      nxt[k] = -1; last[k] = -1;
    }
    if (pfree + n > iwmax) {
      for (int i = 0; i < n; i++) {
        if (pe[i] >= 0 && vlen[i] > 0) { int f = iw[pe[i]]; iw[pe[i]] = amd_flip(i); pe[i] = f; }
      }
      int src = 0, dst = 0;
      while (src < pfree) {
        int val = iw[src];
        if (val <= -2) {
          int i = amd_flip(val), f = pe[i], ln = vlen[i];
          iw[src] = 0; iw[dst] = f;
          for (int t = 1; t < ln; t++) iw[dst + t] = iw[src + t];
          pe[i] = dst; src += ln; dst += ln;
        } else src++;
      }
      pfree = dst;
    }
    int kp = pe[k], kel = elen[k], kln = vlen[k], nvk = nv[k];
    w[k] = 0; elen[k] = amd_flip(nel); vlen[k] = 0; nel += nvk;
    int pk1 = pfree, pk2 = pk1, dk = 0;
    for (int p = kp; p < kp + kel; p++) {
      int e = iw[p];
      if (pe[e] >= 0 && vlen[e] > 0) {
        for (int q = pe[e]; q < pe[e] + vlen[e]; q++) {
          int j = iw[q];
          if (j != k && nv[j] > 0 && elen[j] >= 0) {
            int d = deg[j], pr = last[j], nx = nxt[j];
            if (nx >= 0) last[nx] = pr;
            if (pr >= 0) nxt[pr] = nx; else head[d] = nx;
            nxt[j] = -1; last[j] = -1;
            dk += nv[j]; nv[j] = -nv[j]; iw[pk2++] = j;
          }
        }
      }
      pe[e] = amd_flip(k); w[e] = 0; vlen[e] = 0;
    }
    for (int p = kp + kel; p < kp + kln; p++) {
      int j = iw[p];
      if (j != k && nv[j] > 0 && elen[j] >= 0) {
        int d = deg[j], pr = last[j], nx = nxt[j];
        if (nx >= 0) last[nx] = pr;
        if (pr >= 0) nxt[pr] = nx; else head[d] = nx;
        nxt[j] = -1; last[j] = -1;
        dk += nv[j]; nv[j] = -nv[j]; iw[pk2++] = j;
      }
    }
    if (wflg < 2 || wflg + lemax >= 1000000000) {
      for (int i = 0; i < n; i++) if (w[i] != 0) w[i] = 1;
      wflg = 2;
    }
    int mark = wflg;
    for (int pk = pk1; pk < pk2; pk++) {
      int i = iw[pk], nvi = -nv[i];
      for (int p = pe[i]; p < pe[i] + elen[i]; p++) {
        int e = iw[p];
        if (w[e] != 0) w[e] = (w[e] >= mark ? w[e] : deg[e] + mark) - nvi;
      }
    }
    for (int pk = pk1; pk < pk2; pk++) {
      int i = iw[pk], pi = pe[i], eli = elen[i], lni = vlen[i];
      int wpos = pi, d_acc = 0, h_acc = 0;
      for (int p = pi; p < pi + eli; p++) {
        int e = iw[p], we = w[e];
        if (we == 0) continue;
        if (we == mark) { pe[e] = amd_flip(k); w[e] = 0; vlen[e] = 0; }
        else { int de = we > mark ? we - mark : deg[e]; iw[wpos++] = e; d_acc += de; h_acc += e; }
      }
      int k_slot = wpos;
      for (int p = pi + eli; p < pi + lni; p++) {
        int j = iw[p];
        if (j == i || j == k || nv[j] <= 0 || elen[j] < 0) continue;
        iw[wpos++] = j; d_acc += nv[j]; h_acc += j;
      }
      if (wpos > k_slot) { iw[wpos] = iw[k_slot]; iw[k_slot] = k; }
      else iw[k_slot] = k;
      elen[i] = (k_slot - pi) + 1;
      vlen[i] = (wpos - pi) + 1;
      if (d_acc < deg[i]) deg[i] = d_acc;
      int h = (h_acc + k) % n;
      hval[i] = h; nxt[i] = hhead[h]; hhead[h] = i;
    }
    for (int pk = pk1; pk < pk2; pk++) {
      int i = iw[pk], h = hval[i];
      if (hhead[h] < 0) continue;
      int i1 = hhead[h]; hhead[h] = -1;
      while (i1 >= 0) {
        int cur = nxt[i1];
        if (cur < 0) break;
        if (++stamp >= 1000000000) { memset(hmark, 0, (size_t)n * sizeof(int)); stamp = 1; }
        int p1 = pe[i1], ln1 = vlen[i1], el1 = elen[i1];
        for (int p = p1; p < p1 + ln1; p++) hmark[iw[p]] = stamp;
        int prev = i1;
        while (cur >= 0) {
          int nx = nxt[cur];
          int match = (vlen[cur] == ln1 && elen[cur] == el1);
          if (match) {
            for (int p = pe[cur]; p < pe[cur] + ln1; p++)
              if (hmark[iw[p]] != stamp) { match = 0; break; }
          }
          if (match) {
            nv[i1] += nv[cur]; pe[cur] = amd_flip(i1); nv[cur] = 0; vlen[cur] = 0; elen[cur] = -1;
            nxt[prev] = nx;
          } else prev = cur;
          cur = nx;
        }
        i1 = nxt[i1];
      }
    }
    int wpos = pk1, rem = n - nel;
    for (int pk = pk1; pk < pk2; pk++) {
      int i = iw[pk];
      if (nv[i] == 0) continue;
      int nvi = -nv[i]; nv[i] = nvi;
      int d0 = deg[i] + dk - nvi;
      if (d0 > rem - nvi) d0 = rem - nvi;
      if (d0 < 0) d0 = 0;
      deg[i] = d0;
      int h = head[d0]; nxt[i] = h; last[i] = -1;
      if (h >= 0) last[h] = i;
      head[d0] = i;
      if (d0 < mindeg) mindeg = d0;
      iw[wpos++] = i;
    }
    pfree = wpos;
    int len_k = pfree - pk1;
    int nlemax = dk > lemax ? dk : lemax;
    wflg = mark + lemax + 1; lemax = nlemax;
    if (len_k == 0) { pe[k] = -1; vlen[k] = 0; w[k] = 0; }
    else { pe[k] = pk1; vlen[k] = len_k; w[k] = 1; deg[k] = dk; }
  }
  int *perm = malloc((size_t)n * sizeof(int));
  int *cursor = malloc((size_t)n * sizeof(int));
  for (int i = 0; i < n; i++) {
    if (nv[i] > 0) { int pos = amd_flip(elen[i]); perm[pos] = i; cursor[i] = pos + 1; }
  }
  for (int i = 0; i < n; i++) {
    if (nv[i] == 0) {
      int r = i;
      while (nv[r] == 0) r = amd_flip(pe[r]);
      perm[cursor[r]++] = i;
    }
  }
  free(pe); free(nv); free(vlen); free(elen); free(w); free(deg);
  free(head); free(nxt); free(last); free(hhead); free(hval); free(hmark); free(iw); free(cursor);
  return perm;
}

static Csr permute_sym(const Csr *a, const int *perm) {
  int n = a->nrows;
  int *inv = malloc((size_t)n * sizeof(int));
  for (int i = 0; i < n; i++) inv[perm[i]] = i;
  int *np = calloc((size_t)(n + 1), sizeof(int));
  int *ni = malloc((size_t)a->nnz * sizeof(int));
  double *nd = malloc((size_t)a->nnz * sizeof(double));
  int w = 0;
  for (int r = 0; r < n; r++) {
    np[r] = w;
    int old_r = perm[r];
    for (int k = a->indptr[old_r]; k < a->indptr[old_r + 1]; k++) {
      ni[w] = inv[a->indices[k]];
      nd[w++] = a->data[k];
    }
  }
  np[n] = w;
  free(inv);
  Csr raw = {n, n, w, np, ni, nd};
  Csr t1 = csr_transpose(&raw); csr_free(&raw);
  Csr t2 = csr_transpose(&t1); csr_free(&t1);
  return t2;
}

static int uf_find(int *anc, int x) {
  int r = x;
  while (anc[r] != r) r = anc[r];
  while (anc[x] != r) { int p = anc[x]; anc[x] = r; x = p; }
  return r;
}

static void run_chol64(void) {
  double t0 = now_ms();
  Csr a = csr_poisson_2d(64, 64);
  int n = a.nrows;
  int *perm = amd_order(&a);
  Csr c = permute_sym(&a, perm);
  /* Etree */
  int *par = malloc((size_t)n * sizeof(int));
  int *anc = malloc((size_t)n * sizeof(int));
  for (int i = 0; i < n; i++) { par[i] = -1; anc[i] = -1; }
  for (int k = 0; k < n; k++) {
    for (int p = c.indptr[k]; p < c.indptr[k + 1]; p++) {
      int i = c.indices[p];
      if (i >= k) break;
      int u = i;
      while (u >= 0 && u < k) {
        int nx = anc[u]; anc[u] = k;
        if (nx < 0) { par[u] = k; break; }
        u = nx;
      }
    }
  }
  /* Postorder */
  int *head = malloc((size_t)n * sizeof(int));
  int *nxt = malloc((size_t)n * sizeof(int));
  int *stk = malloc((size_t)n * sizeof(int));
  int *post = malloc((size_t)n * sizeof(int));
  for (int i = 0; i < n; i++) { head[i] = -1; nxt[i] = -1; }
  for (int i = n - 1; i >= 0; i--) if (par[i] >= 0) { nxt[i] = head[par[i]]; head[par[i]] = i; }
  int pk = 0;
  for (int r = 0; r < n; r++) {
    if (par[r] >= 0) continue;
    int top = 0; stk[0] = r;
    while (top >= 0) {
      int u = stk[top], ch = head[u];
      if (ch >= 0) { head[u] = nxt[ch]; stk[++top] = ch; }
      else { post[pk++] = u; top--; }
    }
  }
  /* Exact symbolic column counts */
  int *first = malloc((size_t)n * sizeof(int));
  int *maxf = malloc((size_t)n * sizeof(int));
  int *prev = malloc((size_t)n * sizeof(int));
  int *delta = calloc((size_t)n, sizeof(int));
  for (int i = 0; i < n; i++) { first[i] = -1; maxf[i] = -1; prev[i] = -1; anc[i] = i; }
  for (int k = 0; k < n; k++) {
    int r = post[k];
    while (r >= 0 && first[r] < 0) { first[r] = k; r = par[r]; }
  }
  for (int k = 0; k < n; k++) {
    int j = post[k], fj = first[j];
    for (int p = c.indptr[j]; p < c.indptr[j + 1]; p++) {
      int i = c.indices[p];
      if (i <= j || fj <= maxf[i]) continue;
      maxf[i] = fj;
      int jp = prev[i]; prev[i] = j; delta[j]++;
      if (jp >= 0) delta[uf_find(anc, jp)]--;
    }
    if (par[j] >= 0) anc[j] = par[j];
  }
  for (int i = 0; i < n; i++) {
    if (par[i] >= 0) delta[par[i]]--;
    if (prev[i] < 0) delta[i]++;
  }
  int *lp = malloc((size_t)(n + 1) * sizeof(int));
  int nnz_l = 0;
  for (int j = 0; j < n; j++) {
    lp[j] = nnz_l; nnz_l += delta[j];
    if (par[j] >= 0) delta[par[j]] += delta[j];
  }
  lp[n] = nnz_l;
  /* Up-looking numeric Cholesky */
  int *li = malloc((size_t)nnz_l * sizeof(int));
  double *lx = malloc((size_t)nnz_l * sizeof(double));
  int *cur = malloc((size_t)n * sizeof(int));
  int *s = malloc((size_t)n * sizeof(int));
  int *mark = malloc((size_t)n * sizeof(int));
  double *x = calloc((size_t)n, sizeof(double));
  memcpy(cur, lp, (size_t)n * sizeof(int));
  for (int i = 0; i < n; i++) mark[i] = -1;
  for (int k = 0; k < n; k++) {
    int top = n; mark[k] = k;
    double d = 0.0;
    for (int p = c.indptr[k]; p < c.indptr[k + 1]; p++) {
      int j = c.indices[p];
      if (j > k) break;
      if (j == k) { d = c.data[p]; continue; }
      x[j] = c.data[p];
      int plen = 0, u = j;
      while (u >= 0 && mark[u] != k) { mark[u] = k; s[plen++] = u; u = par[u]; }
      while (plen > 0) s[--top] = s[--plen];
    }
    for (int idx = top; idx < n; idx++) {
      int i = s[idx];
      double lki = x[i] / lx[lp[i]];
      x[i] = 0.0;
      for (int p = lp[i] + 1; p < cur[i]; p++) x[li[p]] -= lx[p] * lki;
      d -= lki * lki;
      int pos = cur[i]++; li[pos] = k; lx[pos] = lki;
    }
    int pos = cur[k]++; li[pos] = k; lx[pos] = sqrt(d);
  }
  /* 20 RHS solves */
  double *y = malloc((size_t)n * sizeof(double));
  double *sol = malloc((size_t)n * sizeof(double));
  int32_t h = 0;
  for (int r = 0; r < 20; r++) {
    int salt = r * 17;
    for (int i = 0; i < n; i++) {
      int pi = perm[i];
      y[i] = 1.0 + 0.01 * (double)((37 * pi + salt) % 193);
    }
    for (int j = 0; j < n; j++) {
      double yj = y[j] / lx[lp[j]]; y[j] = yj;
      if (yj != 0.0) for (int p = lp[j] + 1; p < lp[j + 1]; p++) y[li[p]] -= lx[p] * yj;
    }
    for (int j = n - 1; j >= 0; j--) {
      double acc = y[j];
      for (int p = lp[j] + 1; p < lp[j + 1]; p++) acc -= lx[p] * y[li[p]];
      y[j] = acc / lx[lp[j]];
    }
    for (int i = 0; i < n; i++) sol[perm[i]] = y[i];
    for (int i = 0; i < n; i++) h = fold6(h, sol[i]);
  }
  printf("CHECK %d %.6f\n", h, now_ms() - t0);
  free(y); free(sol); free(x); free(mark); free(s); free(cur); free(lx); free(li); free(lp);
  free(delta); free(prev); free(maxf); free(first); free(post); free(stk); free(nxt); free(head);
  free(anc); free(par); free(perm); csr_free(&c); csr_free(&a);
}

/* ---- Workloads 2 & 3: Thick-Restart Lanczos (eig10k) & GKL Bidiagonalization (svds2k) ---- */

static double vdot(const double *a, const double *b, int n) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  double s4 = 0.0, s5 = 0.0, s6 = 0.0, s7 = 0.0;
  double s8 = 0.0, s9 = 0.0, s10 = 0.0, s11 = 0.0;
  double s12 = 0.0, s13 = 0.0, s14 = 0.0, s15 = 0.0;
  int i = 0;
  for (; i + 16 <= n; i += 16) {
    s0 += a[i] * b[i];       s1 += a[i + 1] * b[i + 1];   s2 += a[i + 2] * b[i + 2];   s3 += a[i + 3] * b[i + 3];
    s4 += a[i + 4] * b[i + 4]; s5 += a[i + 5] * b[i + 5]; s6 += a[i + 6] * b[i + 6]; s7 += a[i + 7] * b[i + 7];
    s8 += a[i + 8] * b[i + 8]; s9 += a[i + 9] * b[i + 9]; s10 += a[i + 10] * b[i + 10]; s11 += a[i + 11] * b[i + 11];
    s12 += a[i + 12] * b[i + 12]; s13 += a[i + 13] * b[i + 13]; s14 += a[i + 14] * b[i + 14]; s15 += a[i + 15] * b[i + 15];
  }
  double tail = 0.0;
  for (; i < n; i++) tail += a[i] * b[i];
  return ((s0 + s1) + (s2 + s3)) + ((s4 + s5) + (s6 + s7)) +
         ((s8 + s9) + (s10 + s11)) + ((s12 + s13) + (s14 + s15)) + tail;
}

static void vaxpy(double alpha, const double *x, double *y, int n) {
  for (int i = 0; i < n; i++) y[i] += alpha * x[i];
}

static double vnorm(const double *a, int n) { return sqrt(vdot(a, a, n)); }

static void mgs_dgks(double **q, double *w, int cnt, int n) {
  if (cnt <= 0) return;
  double nrm0 = vnorm(w, n);
  double thr = 1.0e-16 * nrm0;
  for (int i = 0; i < cnt; i++) {
    double h = vdot(q[i], w, n);
    if (fabs(h) > thr) vaxpy(-h, q[i], w, n);
  }
  double nrm1 = vnorm(w, n);
  if (nrm1 < 0.7071067811865476 * nrm0) {
    double thr2 = 1.0e-16 * nrm1;
    for (int i = 0; i < cnt; i++) {
      double h = vdot(q[i], w, n);
      if (fabs(h) > thr2) vaxpy(-h, q[i], w, n);
    }
  }
}

static void rand_unit_ortho(double **q, int cnt, double *out, int n, uint32_t *seed) {
  for (int tries = 0; tries < 8; tries++) {
    *seed = lcg_step(*seed + (uint32_t)(8 - tries));
    uint32_t s = *seed;
    for (int i = 0; i < n; i++) { s = lcg_step(s); out[i] = (double)(s >> 8) * 1.1920928955078125e-7 - 1.0; }
    for (int pass = 0; pass < 2; pass++)
      for (int i = 0; i < cnt; i++) vaxpy(-vdot(q[i], out, n), q[i], out, n);
    double nrm = vnorm(out, n);
    if (nrm > 1.0e-7) { for (int i = 0; i < n; i++) out[i] /= nrm; return; }
  }
  for (int eb = 0; eb < n; eb++) {
    memset(out, 0, (size_t)n * sizeof(double)); out[eb] = 1.0;
    for (int pass = 0; pass < 2; pass++)
      for (int i = 0; i < cnt; i++) vaxpy(-vdot(q[i], out, n), q[i], out, n);
    double nrm = vnorm(out, n);
    if (nrm > 1.0e-7) { for (int i = 0; i < n; i++) out[i] /= nrm; return; }
  }
}

static void small_sym_eig(const double *tmat, int m, double *vals, double *ycols) {
  /* Householder tridiagonalization + Implicit QL (col-major ycols: col j is ycols + j*m) */
  double *a = malloc((size_t)(m * m) * sizeof(double));
  memcpy(a, tmat, (size_t)(m * m) * sizeof(double));
  double *d = calloc((size_t)m, sizeof(double));
  double *e = calloc((size_t)m, sizeof(double));
  double *v = calloc((size_t)m, sizeof(double));
  double *p = calloc((size_t)m, sizeof(double));
  memset(ycols, 0, (size_t)(m * m) * sizeof(double));
  for (int j = 0; j < m; j++) ycols[j * m + j] = 1.0;
  for (int k = 0; k < m - 2; k++) {
    double ss = 0.0;
    for (int i = k + 1; i < m; i++) ss += a[k * m + i] * a[k * m + i];
    double nrm = sqrt(ss);
    if (nrm == 0.0) { e[k] = 0.0; continue; }
    double x0 = a[k * m + (k + 1)];
    double alpha = x0 < 0.0 ? nrm : -nrm;
    memset(v, 0, (size_t)(k + 1) * sizeof(double));
    for (int i = k + 1; i < m; i++) v[i] = a[k * m + i];
    v[k + 1] = x0 - alpha;
    double vss = vdot(v + k + 1, v + k + 1, m - k - 1);
    if (vss == 0.0) { e[k] = alpha; continue; }
    double beta = 2.0 / vss;
    for (int i = k + 1; i < m; i++) p[i] = beta * vdot(a + i * m + k + 1, v + k + 1, m - k - 1);
    double kappa = 0.5 * beta * vdot(v + k + 1, p + k + 1, m - k - 1);
    for (int i = k + 1; i < m; i++) p[i] -= kappa * v[i];
    for (int i = k + 1; i < m; i++) {
      double vi = v[i], pi = p[i];
      for (int j = k + 1; j < m; j++) a[i * m + j] -= vi * p[j] + pi * v[j];
    }
    e[k] = alpha;
    /* Accumulate Q = Q * (I - beta v v^T) -> ycols stores Q columns, wait: Q = H_0 H_1 ... */
    for (int i = 0; i < m; i++) {
      double sc = 0.0;
      for (int j = k + 1; j < m; j++) sc += ycols[j * m + i] * v[j];
      sc *= beta;
      for (int j = k + 1; j < m; j++) ycols[j * m + i] -= sc * v[j];
    }
  }
  for (int i = 0; i < m; i++) d[i] = a[i * m + i];
  if (m >= 2) e[m - 2] = a[(m - 2) * m + (m - 1)];
  /* Implicit QL with Wilkinson shift */
  for (int l = 0; l < m; l++) {
    int iter = 0;
    for (;;) {
      int sp = l;
      while (sp < m - 1) {
        double dd = fabs(d[sp]) + fabs(d[sp + 1]);
        if (fabs(e[sp]) <= 2.220446049250313e-16 * dd) break;
        sp++;
      }
      if (sp == l) break;
      if (++iter > 80) break;
      double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
      double r = hypot(g, 1.0);
      g = d[sp] - d[l] + e[l] / (g + copysign(r, g));
      double s = 1.0, c = 1.0, pv = 0.0;
      int i;
      for (i = sp - 1; i >= l; i--) {
        double f = s * e[i], b = c * e[i];
        r = hypot(f, g); e[i + 1] = r;
        if (r == 0.0) { d[i + 1] -= pv; e[sp] = 0.0; break; }
        s = f / r; c = g / r;
        g = d[i + 1] - pv;
        r = (d[i] - g) * s + 2.0 * c * b;
        pv = s * r; d[i + 1] = g + pv; g = c * r - b;
        double *qi = ycols + i * m, *qi1 = ycols + (i + 1) * m;
        for (int row = 0; row < m; row++) {
          double a0 = qi[row], a1 = qi1[row];
          qi1[row] = s * a0 + c * a1;
          qi[row] = c * a0 - s * a1;
        }
      }
      if (r == 0.0 && i >= l) continue;
      d[l] -= pv; e[l] = g; e[sp] = 0.0;
    }
  }
  memcpy(vals, d, (size_t)m * sizeof(double));
  free(a); free(d); free(e); free(v); free(p);
}

static void run_eig10k(void) {
  double t0 = now_ms();
  Csr a = csr_poisson_2d(100, 100);
  int n = a.nrows, k = 6, m = 34;
  double tol = 1.0e-11;
  uint32_t seed = 42u;
  double **q = malloc((size_t)m * sizeof(double *));
  double **qn = malloc((size_t)m * sizeof(double *));
  for (int i = 0; i < m; i++) {
    q[i] = calloc((size_t)n, sizeof(double));
    qn[i] = calloc((size_t)n, sizeof(double));
  }
  double *qm = calloc((size_t)n, sizeof(double));
  double *w = calloc((size_t)n, sizeof(double));
  double *tmat = calloc((size_t)(m * m), sizeof(double));
  double *vals = calloc((size_t)m, sizeof(double));
  double *ycols = calloc((size_t)(m * m), sizeof(double));
  rand_unit_ortho(q, 0, q[0], n, &seed);
  seed = lcg_step(seed);
  int start = 0;
  for (int cyc = 0; cyc < 500; cyc++) {
    double beta = 0.0;
    for (int j = start; j < m; j++) {
      spmv(&a, q[j], w);
      double wn0 = vnorm(w, n);
      double alpha = vdot(q[j], w, n);
      vaxpy(-alpha, q[j], w, n);
      for (int i = 0; i < j; i++) {
        double c = tmat[j * m + i];
        if (c != 0.0) vaxpy(-c, q[i], w, n);
      }
      mgs_dgks(q, w, j + 1, n);
      double b0 = vnorm(w, n);
      tmat[j * m + j] = alpha;
      int defl = (b0 == 0.0 || b0 <= 1.0e-14 * wn0);
      beta = defl ? 0.0 : b0;
      double *dst = (j == m - 1) ? qm : q[j + 1];
      if (defl) rand_unit_ortho(q, j + 1, dst, n, &seed);
      else { double inv = 1.0 / beta; for (int i = 0; i < n; i++) dst[i] = w[i] * inv; }
      if (j < m - 1) { tmat[j * m + j + 1] = beta; tmat[(j + 1) * m + j] = beta; }
      seed = lcg_step(seed);
    }
    small_sym_eig(tmat, m, vals, ycols);
    /* Sort descending */
    for (int i = 0; i < m - 1; i++) {
      int best = i;
      for (int j = i + 1; j < m; j++) if (vals[j] > vals[best]) best = j;
      if (best != i) {
        double tv = vals[i]; vals[i] = vals[best]; vals[best] = tv;
        for (int r = 0; r < m; r++) {
          double tc = ycols[i * m + r]; ycols[i * m + r] = ycols[best * m + r]; ycols[best * m + r] = tc;
        }
      }
    }
    double scale = 0.0;
    for (int i = 0; i < m; i++) if (fabs(vals[i]) > scale) scale = fabs(vals[i]);
    int nconv = 0;
    for (int i = 0; i < k; i++) {
      double rv = fabs(beta * ycols[i * m + (m - 1)]);
      double sc = fabs(vals[i]) > 1.0e-12 * scale ? fabs(vals[i]) : 1.0e-12 * scale;
      if (rv <= tol * sc) nconv++;
    }
    if (nconv >= k) {
      int32_t h = 0;
      for (int i = 0; i < k; i++) h = fold6(h, vals[i]);
      printf("CHECK %d %.6f\n", h, now_ms() - t0);
      break;
    }
    int p0 = k + (nconv > 2 ? nconv : 2);
    int p1 = (m + k) / 2;
    int p = p0 < p1 ? p0 : p1;
    if (p > m - 2) p = m - 2;
    if (p < k) p = k;
    memset(tmat, 0, (size_t)(m * m) * sizeof(double));
    int reorth = ((cyc & 3) == 3);
    for (int i = 0; i < p; i++) {
      memset(qn[i], 0, (size_t)n * sizeof(double));
      for (int j = 0; j < m; j++) {
        double yj = ycols[i * m + j];
        if (yj != 0.0) vaxpy(yj, q[j], qn[i], n);
      }
      double nr = vnorm(qn[i], n);
      if (reorth || fabs(nr - 1.0) > 1.0e-12) {
        mgs_dgks(qn, qn[i], i, n); nr = vnorm(qn[i], n);
      }
      if (fabs(nr - 1.0) > 1.0e-13) for (int t = 0; t < n; t++) qn[i][t] /= nr;
      double si = beta * ycols[i * m + (m - 1)];
      tmat[i * m + i] = vals[i]; tmat[i * m + p] = si; tmat[p * m + i] = si;
    }
    memcpy(qn[p], qm, (size_t)n * sizeof(double));
    mgs_dgks(qn, qn[p], p, n);
    double nr = vnorm(qn[p], n);
    if (nr > 1.0e-12) for (int t = 0; t < n; t++) qn[p][t] /= nr;
    else rand_unit_ortho(qn, p, qn[p], n, &seed);
    double **tmp = q; q = qn; qn = tmp;
    start = p;
    seed = lcg_step(seed);
  }
  for (int i = 0; i < m; i++) { free(q[i]); free(qn[i]); }
  free(q); free(qn); free(qm); free(w); free(tmat); free(vals); free(ycols); csr_free(&a);
}

static void small_svd(const double *bcols, int m, double *s, double *pcols, double *qcols) {
  double *w = malloc((size_t)(m * m) * sizeof(double));
  memcpy(w, bcols, (size_t)(m * m) * sizeof(double));
  memset(qcols, 0, (size_t)(m * m) * sizeof(double));
  for (int i = 0; i < m; i++) qcols[i * m + i] = 1.0;
  for (int sw = 0; sw < 60; sw++) {
    int rot = 0;
    for (int p = 0; p < m - 1; p++) {
      double *wp = w + p * m;
      double app = vdot(wp, wp, m);
      for (int q = p + 1; q < m; q++) {
        double *wq = w + q * m;
        double aqq = vdot(wq, wq, m);
        double apq = vdot(wp, wq, m);
        if (apq == 0.0 || fabs(apq) <= 1.0e-15 * sqrt(app) * sqrt(aqq)) continue;
        rot = 1;
        double tau = (aqq - app) / (2.0 * apq);
        double r = hypot(1.0, tau);
        double tv = tau >= 0.0 ? 1.0 / (tau + r) : -1.0 / (r - tau);
        double c = 1.0 / hypot(1.0, tv), sn = c * tv;
        double *vp = qcols + p * m, *vq = qcols + q * m;
        for (int i = 0; i < m; i++) {
          double a0 = wp[i], a1 = wq[i]; wp[i] = c * a0 - sn * a1; wq[i] = sn * a0 + c * a1;
          double v0 = vp[i], v1 = vq[i]; vp[i] = c * v0 - sn * v1; vq[i] = sn * v0 + c * v1;
        }
        app = vdot(wp, wp, m);
      }
    }
    if (!rot) break;
  }
  for (int j = 0; j < m; j++) s[j] = vnorm(w + j * m, m);
  for (int i = 0; i < m - 1; i++) {
    int best = i;
    for (int j = i + 1; j < m; j++) if (s[j] > s[best]) best = j;
    if (best != i) {
      double ts = s[i]; s[i] = s[best]; s[best] = ts;
      for (int r = 0; r < m; r++) {
        double tw = w[i * m + r]; w[i * m + r] = w[best * m + r]; w[best * m + r] = tw;
        double tv = qcols[i * m + r]; qcols[i * m + r] = qcols[best * m + r]; qcols[best * m + r] = tv;
      }
    }
  }
  double stol = 1.0e-15 * s[0];
  for (int j = 0; j < m; j++) {
    double *pj = pcols + j * m;
    if (s[j] > stol) { double inv = 1.0 / s[j]; for (int i = 0; i < m; i++) pj[i] = w[j * m + i] * inv; }
    else { memset(pj, 0, (size_t)m * sizeof(double)); pj[j] = 1.0; }
  }
  free(w);
}

static void run_svds2k(void) {
  double t0 = now_ms();
  int m = 2000, n = 1000, k = 6, ncv = 34;
  Csr a = csr_from_rect_lcg(m, n, 40000, 12345u);
  Csr atr = csr_transpose(&a);
  double tol = 1.0e-11;
  uint32_t seed = 42u;
  double **u = malloc((size_t)ncv * sizeof(double *));
  double **v = malloc((size_t)ncv * sizeof(double *));
  double **un = malloc((size_t)ncv * sizeof(double *));
  double **vn = malloc((size_t)ncv * sizeof(double *));
  for (int i = 0; i < ncv; i++) {
    u[i] = calloc((size_t)m, sizeof(double)); un[i] = calloc((size_t)m, sizeof(double));
    v[i] = calloc((size_t)n, sizeof(double)); vn[i] = calloc((size_t)n, sizeof(double));
  }
  double *fvec = calloc((size_t)n, sizeof(double));
  double *av = calloc((size_t)m, sizeof(double));
  double *atu = calloc((size_t)n, sizeof(double));
  double *bcols = calloc((size_t)(ncv * ncv), sizeof(double));
  double *s = calloc((size_t)ncv, sizeof(double));
  double *pcols = calloc((size_t)(ncv * ncv), sizeof(double));
  double *qcols = calloc((size_t)(ncv * ncv), sizeof(double));
  rand_unit_ortho(v, 0, v[0], n, &seed);
  seed = lcg_step(seed);
  int start = 0;
  for (int cyc = 0; cyc < 500; cyc++) {
    double beta = 0.0;
    for (int j = start; j < ncv; j++) {
      spmv(&a, v[j], av);
      double an0 = vnorm(av, m);
      for (int i = 0; i < j; i++) {
        double c = bcols[j * ncv + i];
        if (c != 0.0) vaxpy(-c, u[i], av, m);
      }
      mgs_dgks(u, av, j, m);
      double a0 = vnorm(av, m);
      int du = (a0 == 0.0 || a0 <= 1.0e-14 * an0);
      double alpha = du ? 0.0 : a0;
      if (du) rand_unit_ortho(u, j, u[j], m, &seed);
      else { double inv = 1.0 / alpha; for (int i = 0; i < m; i++) u[j][i] = av[i] * inv; }
      bcols[j * ncv + j] = alpha;
      spmv(&atr, u[j], atu);
      double bn0 = vnorm(atu, n);
      vaxpy(-alpha, v[j], atu, n);
      mgs_dgks(v, atu, j + 1, n);
      double b0 = vnorm(atu, n);
      int dv = (b0 == 0.0 || b0 <= 1.0e-14 * bn0);
      beta = dv ? 0.0 : b0;
      seed = lcg_step(seed);
      double *vdst = (j == ncv - 1) ? fvec : v[j + 1];
      if (dv) rand_unit_ortho(v, j + 1, vdst, n, &seed);
      else { double inv = 1.0 / beta; for (int i = 0; i < n; i++) vdst[i] = atu[i] * inv; }
      if (j < ncv - 1) bcols[(j + 1) * ncv + j] = beta;
      seed = lcg_step(seed);
    }
    small_svd(bcols, ncv, s, pcols, qcols);
    int nconv = 0;
    for (int i = 0; i < k; i++) {
      double rv = fabs(beta * pcols[i * ncv + (ncv - 1)]);
      double sc = s[i] > 1.0e-12 * s[0] ? s[i] : 1.0e-12 * s[0];
      if (rv <= tol * sc) nconv++;
    }
    if (nconv >= k) {
      int32_t h = 0;
      for (int i = 0; i < k; i++) h = fold6(h, s[i]);
      printf("CHECK %d %.6f\n", h, now_ms() - t0);
      break;
    }
    int min_step = (ncv - k) / 3; if (min_step < 2) min_step = 2;
    int p_cap = ncv - min_step; if (p_cap < k) p_cap = k;
    int p0 = (ncv + k) / 2, p1 = k + nconv + 2;
    int p = p0 > p1 ? p0 : p1;
    if (p > p_cap) p = p_cap;
    if (p < k) p = k;
    memset(bcols, 0, (size_t)(ncv * ncv) * sizeof(double));
    int reorth = ((cyc & 3) == 3);
    for (int i = 0; i < p; i++) {
      memset(un[i], 0, (size_t)m * sizeof(double));
      memset(vn[i], 0, (size_t)n * sizeof(double));
      for (int j = 0; j < ncv; j++) {
        double pj = pcols[i * ncv + j], qj = qcols[i * ncv + j];
        if (pj != 0.0) vaxpy(pj, u[j], un[i], m);
        if (qj != 0.0) vaxpy(qj, v[j], vn[i], n);
      }
      double unrm = vnorm(un[i], m);
      if (reorth || fabs(unrm - 1.0) > 1.0e-12) { mgs_dgks(un, un[i], i, m); unrm = vnorm(un[i], m); }
      if (fabs(unrm - 1.0) > 1.0e-13) for (int t = 0; t < m; t++) un[i][t] /= unrm;
      double vnrm = vnorm(vn[i], n);
      if (reorth || fabs(vnrm - 1.0) > 1.0e-12) { mgs_dgks(vn, vn[i], i, n); vnrm = vnorm(vn[i], n); }
      if (fabs(vnrm - 1.0) > 1.0e-13) for (int t = 0; t < n; t++) vn[i][t] /= vnrm;
      bcols[i * ncv + i] = s[i];
      bcols[p * ncv + i] = beta * pcols[i * ncv + (ncv - 1)];
    }
    memcpy(vn[p], fvec, (size_t)n * sizeof(double));
    mgs_dgks(vn, vn[p], p, n);
    double vnrm = vnorm(vn[p], n);
    if (vnrm > 1.0e-12) for (int t = 0; t < n; t++) vn[p][t] /= vnrm;
    else rand_unit_ortho(vn, p, vn[p], n, &seed);
    double **tu = u; u = un; un = tu;
    double **tv = v; v = vn; vn = tv;
    start = p;
    seed = lcg_step(seed);
  }
  for (int i = 0; i < ncv; i++) { free(u[i]); free(v[i]); free(un[i]); free(vn[i]); }
  free(u); free(v); free(un); free(vn); free(fvec); free(av); free(atu);
  free(bcols); free(s); free(pcols); free(qcols); csr_free(&atr); csr_free(&a);
}

int main(int argc, char **argv) {
  if (argc != 2) return 2;
  if (strcmp(argv[1], "chol64") == 0) run_chol64();
  else if (strcmp(argv[1], "eig10k") == 0) run_eig10k();
  else if (strcmp(argv[1], "svds2k") == 0) run_svds2k();
  else return 2;
  return 0;
}
