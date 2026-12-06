// Node V8 reference baseline for the 6-language sparse direct & eigen benchmark.
'use strict';

function lcgStep(s) { return (Math.imul(s, 1664525) + 1013904223) >>> 0; }

function fold6(h, v) {
  const x = v * 1.0e6;
  const q = Math.trunc(x < 0.0 ? x - 0.5 : x + 0.5);
  return (Math.imul(h, 65599) + q) & 0x7FFFFFFF;
}

function csrPoisson2d(nx, ny) {
  const n = nx * ny, nnz = 5 * n - 2 * (nx + ny);
  const indptr = new Int32Array(n + 1), indices = new Int32Array(nnz), data = new Float64Array(nnz);
  let w = 0;
  for (let i = 0; i < nx; i++) {
    for (let j = 0; j < ny; j++) {
      const k = i * ny + j;
      indptr[k] = w;
      if (i > 0) { indices[w] = k - ny; data[w++] = -1.0; }
      if (j > 0) { indices[w] = k - 1; data[w++] = -1.0; }
      indices[w] = k; data[w++] = 4.0;
      if (j + 1 < ny) { indices[w] = k + 1; data[w++] = -1.0; }
      if (i + 1 < nx) { indices[w] = k + ny; data[w++] = -1.0; }
    }
  }
  indptr[n] = w;
  return { nrows: n, ncols: n, nnz: w, indptr, indices, data };
}

function csrTranspose(a) {
  const indptr = new Int32Array(a.ncols + 1);
  for (let k = 0; k < a.nnz; k++) indptr[a.indices[k] + 1]++;
  for (let i = 0; i < a.ncols; i++) indptr[i + 1] += indptr[i];
  const cur = new Int32Array(indptr.subarray(0, a.ncols));
  const indices = new Int32Array(a.nnz), data = new Float64Array(a.nnz);
  for (let i = 0; i < a.nrows; i++) {
    for (let k = a.indptr[i]; k < a.indptr[i + 1]; k++) {
      const c = a.indices[k], pos = cur[c]++;
      indices[pos] = i; data[pos] = a.data[k];
    }
  }
  return { nrows: a.ncols, ncols: a.nrows, nnz: a.nnz, indptr, indices, data };
}

function csrFromRectLcg(m, n, nnz, seed) {
  const ri = new Int32Array(nnz), ci = new Int32Array(nnz), vi = new Float64Array(nnz);
  let s = seed >>> 0;
  for (let k = 0; k < nnz; k++) {
    s = lcgStep(s); ri[k] = (s >>> 8) % m;
    s = lcgStep(s); ci[k] = (s >>> 8) % n;
    s = lcgStep(s); vi[k] = (s >>> 8) * 1.1920928955078125e-7 - 1.0;
  }
  const p = new Int32Array(m + 1);
  for (let k = 0; k < nnz; k++) p[ri[k] + 1]++;
  for (let i = 0; i < m; i++) p[i + 1] += p[i];
  const cur = new Int32Array(p.subarray(0, m));
  const ind = new Int32Array(nnz), dat = new Float64Array(nnz);
  for (let k = 0; k < nnz; k++) { const pos = cur[ri[k]]++; ind[pos] = ci[k]; dat[pos] = vi[k]; }
  const t2 = csrTranspose(csrTranspose({ nrows: m, ncols: n, nnz, indptr: p, indices: ind, data: dat }));
  const np = new Int32Array(m + 1), ni = new Int32Array(nnz), nd = new Float64Array(nnz);
  let w = 0;
  for (let i = 0; i < m; i++) {
    np[i] = w; const rstart = w;
    for (let k = t2.indptr[i]; k < t2.indptr[i + 1]; k++) {
      const c = t2.indices[k], v = t2.data[k];
      if (w > rstart && ni[w - 1] === c) nd[w - 1] += v;
      else { ni[w] = c; nd[w++] = v; }
    }
  }
  np[m] = w;
  return { nrows: m, ncols: n, nnz: w, indptr: np, indices: ni.subarray(0, w), data: nd.subarray(0, w) };
}

function spmv(a, x, y) {
  const { nrows, indptr, indices, data } = a;
  for (let i = 0; i < nrows; i++) {
    let s = 0.0;
    for (let k = indptr[i], e = indptr[i + 1]; k < e; k++) s += data[k] * x[indices[k]];
    y[i] = s;
  }
}

function amdFlip(x) { return -2 - x; }

function amdOrder(a) {
  const n = a.nrows;
  let nnzOff = 0;
  for (let i = 0; i < n; i++)
    for (let k = a.indptr[i]; k < a.indptr[i + 1]; k++) if (a.indices[k] !== i) nnzOff++;
  const iwmax = nnzOff + ((nnzOff / 5) | 0) + 2 * n + 64;
  const pe = new Int32Array(n + 1).fill(-1), nv = new Int32Array(n + 1).fill(1);
  const vlen = new Int32Array(n + 1), elen = new Int32Array(n + 1);
  const w = new Int32Array(n + 1).fill(1), deg = new Int32Array(n + 1);
  const head = new Int32Array(n + 1).fill(-1), nxt = new Int32Array(n + 1).fill(-1);
  const last = new Int32Array(n + 1).fill(-1), hhead = new Int32Array(n + 1).fill(-1);
  const hval = new Int32Array(n + 1), hmark = new Int32Array(n + 1), iw = new Int32Array(iwmax);
  let pfree = 0, nel = 0;
  for (let i = 0; i < n; i++) {
    pe[i] = pfree;
    for (let k = a.indptr[i]; k < a.indptr[i + 1]; k++) if (a.indices[k] !== i) iw[pfree++] = a.indices[k];
    const dg = pfree - pe[i];
    vlen[i] = dg; deg[i] = dg;
    if (dg === 0) { pe[i] = -1; elen[i] = amdFlip(nel++); w[i] = 0; }
    else { const h = head[dg]; nxt[i] = h; last[i] = -1; if (h >= 0) last[h] = i; head[dg] = i; }
  }
  let mindeg = 0, wflg = 2, lemax = 0, stamp = 0;
  while (nel < n) {
    while (mindeg < n && head[mindeg] < 0) mindeg++;
    if (mindeg >= n) break;
    const k = head[mindeg];
    { const p = last[k], q = nxt[k]; if (q >= 0) last[q] = p; if (p >= 0) nxt[p] = q; else head[mindeg] = q; nxt[k] = -1; last[k] = -1; }
    if (pfree + n > iwmax) {
      for (let i = 0; i < n; i++) if (pe[i] >= 0 && vlen[i] > 0) { const f = iw[pe[i]]; iw[pe[i]] = amdFlip(i); pe[i] = f; }
      let src = 0, dst = 0;
      while (src < pfree) {
        const val = iw[src];
        if (val <= -2) {
          const i = amdFlip(val), f = pe[i], ln = vlen[i];
          iw[src] = 0; iw[dst] = f;
          for (let t = 1; t < ln; t++) iw[dst + t] = iw[src + t];
          pe[i] = dst; src += ln; dst += ln;
        } else src++;
      }
      pfree = dst;
    }
    const kp = pe[k], kel = elen[k], kln = vlen[k], nvk = nv[k];
    w[k] = 0; elen[k] = amdFlip(nel); vlen[k] = 0; nel += nvk;
    const pk1 = pfree; let pk2 = pk1, dk = 0;
    for (let p = kp; p < kp + kel; p++) {
      const e = iw[p];
      if (pe[e] >= 0 && vlen[e] > 0) {
        for (let q = pe[e], qe = pe[e] + vlen[e]; q < qe; q++) {
          const j = iw[q];
          if (j !== k && nv[j] > 0 && elen[j] >= 0) {
            const d = deg[j], pr = last[j], nx = nxt[j];
            if (nx >= 0) last[nx] = pr; if (pr >= 0) nxt[pr] = nx; else head[d] = nx;
            nxt[j] = -1; last[j] = -1;
            dk += nv[j]; nv[j] = -nv[j]; iw[pk2++] = j;
          }
        }
      }
      pe[e] = amdFlip(k); w[e] = 0; vlen[e] = 0;
    }
    for (let p = kp + kel; p < kp + kln; p++) {
      const j = iw[p];
      if (j !== k && nv[j] > 0 && elen[j] >= 0) {
        const d = deg[j], pr = last[j], nx = nxt[j];
        if (nx >= 0) last[nx] = pr; if (pr >= 0) nxt[pr] = nx; else head[d] = nx;
        nxt[j] = -1; last[j] = -1;
        dk += nv[j]; nv[j] = -nv[j]; iw[pk2++] = j;
      }
    }
    if (wflg < 2 || wflg + lemax >= 1000000000) { for (let i = 0; i < n; i++) if (w[i] !== 0) w[i] = 1; wflg = 2; }
    const mark = wflg;
    for (let pk = pk1; pk < pk2; pk++) {
      const i = iw[pk], nvi = -nv[i];
      for (let p = pe[i], pe2 = pe[i] + elen[i]; p < pe2; p++) {
        const e = iw[p]; if (w[e] !== 0) w[e] = (w[e] >= mark ? w[e] : deg[e] + mark) - nvi;
      }
    }
    for (let pk = pk1; pk < pk2; pk++) {
      const i = iw[pk], pi = pe[i], eli = elen[i], lni = vlen[i];
      let wpos = pi, dAcc = 0, hAcc = 0;
      for (let p = pi; p < pi + eli; p++) {
        const e = iw[p], we = w[e];
        if (we === 0) continue;
        if (we === mark) { pe[e] = amdFlip(k); w[e] = 0; vlen[e] = 0; }
        else { const de = we > mark ? we - mark : deg[e]; iw[wpos++] = e; dAcc += de; hAcc += e; }
      }
      const kSlot = wpos;
      for (let p = pi + eli; p < pi + lni; p++) {
        const j = iw[p]; if (j === i || j === k || nv[j] <= 0 || elen[j] < 0) continue;
        iw[wpos++] = j; dAcc += nv[j]; hAcc += j;
      }
      if (wpos > kSlot) { iw[wpos] = iw[kSlot]; iw[kSlot] = k; } else iw[kSlot] = k;
      elen[i] = kSlot - pi + 1; vlen[i] = wpos - pi + 1;
      if (dAcc < deg[i]) deg[i] = dAcc;
      const h = (hAcc + k) % n;
      hval[i] = h; nxt[i] = hhead[h]; hhead[h] = i;
    }
    for (let pk = pk1; pk < pk2; pk++) {
      const i = iw[pk], h = hval[i];
      if (hhead[h] < 0) continue;
      let i1 = hhead[h]; hhead[h] = -1;
      while (i1 >= 0) {
        let cur = nxt[i1]; if (cur < 0) break;
        if (++stamp >= 1000000000) { hmark.fill(0, 0, n); stamp = 1; }
        const p1 = pe[i1], ln1 = vlen[i1], el1 = elen[i1];
        for (let p = p1; p < p1 + ln1; p++) hmark[iw[p]] = stamp;
        let prev = i1;
        while (cur >= 0) {
          const nx = nxt[cur];
          let matched = (vlen[cur] === ln1 && elen[cur] === el1);
          if (matched) { for (let p = pe[cur], pe2 = pe[cur] + ln1; p < pe2; p++) if (hmark[iw[p]] !== stamp) { matched = false; break; } }
          if (matched) { nv[i1] += nv[cur]; pe[cur] = amdFlip(i1); nv[cur] = 0; vlen[cur] = 0; elen[cur] = -1; nxt[prev] = nx; }
          else prev = cur;
          cur = nx;
        }
        i1 = nxt[i1];
      }
    }
    let wpos = pk1; const rem = n - nel;
    for (let pk = pk1; pk < pk2; pk++) {
      const i = iw[pk]; if (nv[i] === 0) continue;
      const nvi = -nv[i]; nv[i] = nvi;
      let d0 = deg[i] + dk - nvi;
      if (d0 > rem - nvi) d0 = rem - nvi; if (d0 < 0) d0 = 0;
      deg[i] = d0;
      const h = head[d0]; nxt[i] = h; last[i] = -1; if (h >= 0) last[h] = i; head[d0] = i;
      if (d0 < mindeg) mindeg = d0;
      iw[wpos++] = i;
    }
    pfree = wpos; const lenK = pfree - pk1;
    const nlemax = dk > lemax ? dk : lemax; wflg = mark + lemax + 1; lemax = nlemax;
    if (lenK === 0) { pe[k] = -1; vlen[k] = 0; w[k] = 0; }
    else { pe[k] = pk1; vlen[k] = lenK; w[k] = 1; deg[k] = dk; }
  }
  const perm = new Int32Array(n), cursor = new Int32Array(n);
  for (let i = 0; i < n; i++) if (nv[i] > 0) { const pos = amdFlip(elen[i]); perm[pos] = i; cursor[i] = pos + 1; }
  for (let i = 0; i < n; i++) if (nv[i] === 0) { let r = i; while (nv[r] === 0) r = amdFlip(pe[r]); perm[cursor[r]++] = i; }
  return perm;
}

function permuteSym(a, perm) {
  const n = a.nrows, inv = new Int32Array(n);
  for (let i = 0; i < n; i++) inv[perm[i]] = i;
  const np = new Int32Array(n + 1), ni = new Int32Array(a.nnz), nd = new Float64Array(a.nnz);
  let w = 0;
  for (let r = 0; r < n; r++) {
    np[r] = w; const oldR = perm[r];
    for (let k = a.indptr[oldR], e = a.indptr[oldR + 1]; k < e; k++) { ni[w] = inv[a.indices[k]]; nd[w++] = a.data[k]; }
  }
  np[n] = w;
  return csrTranspose(csrTranspose({ nrows: n, ncols: n, nnz: w, indptr: np, indices: ni, data: nd }));
}

function ufFind(anc, x) {
  let r = x; while (anc[r] !== r) r = anc[r];
  while (anc[x] !== r) { const p = anc[x]; anc[x] = r; x = p; }
  return r;
}

function runChol64() {
  const t0 = process.hrtime.bigint();
  const a = csrPoisson2d(64, 64), n = a.nrows;
  const perm = amdOrder(a), c = permuteSym(a, perm);
  const par = new Int32Array(n).fill(-1), anc = new Int32Array(n).fill(-1);
  for (let k = 0; k < n; k++) {
    for (let p = c.indptr[k], pe = c.indptr[k + 1]; p < pe; p++) {
      const i = c.indices[p]; if (i >= k) break;
      let u = i;
      while (u >= 0 && u < k) { const nx = anc[u]; anc[u] = k; if (nx < 0) { par[u] = k; break; } u = nx; }
    }
  }
  const head = new Int32Array(n).fill(-1), nxt = new Int32Array(n).fill(-1);
  for (let i = n - 1; i >= 0; i--) if (par[i] >= 0) { nxt[i] = head[par[i]]; head[par[i]] = i; }
  const post = new Int32Array(n), stk = new Int32Array(n); let pk = 0;
  for (let r = 0; r < n; r++) {
    if (par[r] >= 0) continue;
    let top = 0; stk[0] = r;
    while (top >= 0) {
      const u = stk[top], ch = head[u];
      if (ch >= 0) { head[u] = nxt[ch]; stk[++top] = ch; } else { post[pk++] = u; top--; }
    }
  }
  const first = new Int32Array(n).fill(-1), maxf = new Int32Array(n).fill(-1);
  const prev = new Int32Array(n).fill(-1), delta = new Int32Array(n);
  for (let i = 0; i < n; i++) anc[i] = i;
  for (let k = 0; k < n; k++) { for (let r = post[k]; r >= 0 && first[r] < 0; r = par[r]) first[r] = k; }
  for (let k = 0; k < n; k++) {
    const j = post[k], fj = first[j];
    for (let p = c.indptr[j], pe = c.indptr[j + 1]; p < pe; p++) {
      const i = c.indices[p]; if (i <= j || fj <= maxf[i]) continue;
      maxf[i] = fj; const jp = prev[i]; prev[i] = j; delta[j]++;
      if (jp >= 0) delta[ufFind(anc, jp)]--;
    }
    if (par[j] >= 0) anc[j] = par[j];
  }
  for (let i = 0; i < n; i++) { if (par[i] >= 0) delta[par[i]]--; if (prev[i] < 0) delta[i]++; }
  const lp = new Int32Array(n + 1); let nnzL = 0;
  for (let j = 0; j < n; j++) { lp[j] = nnzL; nnzL += delta[j]; if (par[j] >= 0) delta[par[j]] += delta[j]; }
  lp[n] = nnzL;
  const li = new Int32Array(nnzL), lx = new Float64Array(nnzL);
  const cur = new Int32Array(lp.subarray(0, n)), s = new Int32Array(n);
  const mark = new Int32Array(n).fill(-1), x = new Float64Array(n);
  for (let k = 0; k < n; k++) {
    let top = n; mark[k] = k; let d = 0.0;
    for (let p = c.indptr[k], pe = c.indptr[k + 1]; p < pe; p++) {
      const j = c.indices[p]; if (j > k) break;
      if (j === k) { d = c.data[p]; continue; }
      x[j] = c.data[p]; let plen = 0;
      for (let u = j; u >= 0 && mark[u] !== k; u = par[u]) { mark[u] = k; s[plen++] = u; }
      while (plen > 0) s[--top] = s[--plen];
    }
    for (let idx = top; idx < n; idx++) {
      const i = s[idx], lki = x[i] / lx[lp[i]]; x[i] = 0.0;
      for (let p = lp[i] + 1, pe = cur[i]; p < pe; p++) x[li[p]] -= lx[p] * lki;
      d -= lki * lki;
      const pos = cur[i]++; li[pos] = k; lx[pos] = lki;
    }
    const pos = cur[k]++; li[pos] = k; lx[pos] = Math.sqrt(d);
  }
  const y = new Float64Array(n), sol = new Float64Array(n);
  let h = 0;
  for (let r = 0; r < 20; r++) {
    const salt = r * 17;
    for (let i = 0; i < n; i++) { const pi = perm[i]; y[i] = 1.0 + 0.01 * ((37 * pi + salt) % 193); }
    for (let j = 0; j < n; j++) {
      const yj = y[j] / lx[lp[j]]; y[j] = yj;
      if (yj !== 0.0) for (let p = lp[j] + 1, pe = lp[j + 1]; p < pe; p++) y[li[p]] -= lx[p] * yj;
    }
    for (let j = n - 1; j >= 0; j--) {
      let acc = y[j];
      for (let p = lp[j] + 1, pe = lp[j + 1]; p < pe; p++) acc -= lx[p] * y[li[p]];
      y[j] = acc / lx[lp[j]];
    }
    for (let i = 0; i < n; i++) sol[perm[i]] = y[i];
    for (let i = 0; i < n; i++) h = fold6(h, sol[i]);
  }
  console.log(`CHECK ${h} ${(Number(process.hrtime.bigint() - t0) / 1e6).toFixed(6)}`);
}

function vdot(a, b, n) {
  let s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0, s5 = 0.0, s6 = 0.0, s7 = 0.0;
  let i = 0;
  for (; i + 8 <= n; i += 8) {
    s0 += a[i] * b[i]; s1 += a[i + 1] * b[i + 1]; s2 += a[i + 2] * b[i + 2]; s3 += a[i + 3] * b[i + 3];
    s4 += a[i + 4] * b[i + 4]; s5 += a[i + 5] * b[i + 5]; s6 += a[i + 6] * b[i + 6]; s7 += a[i + 7] * b[i + 7];
  }
  let tail = 0.0;
  for (; i < n; i++) tail += a[i] * b[i];
  return ((s0 + s1) + (s2 + s3)) + ((s4 + s5) + (s6 + s7)) + tail;
}
function vaxpy(alpha, x, y, n) { for (let i = 0; i < n; i++) y[i] += alpha * x[i]; }
function vnorm(a, n) { return Math.sqrt(vdot(a, a, n)); }

function mgsDgks(q, w, cnt, n) {
  if (cnt <= 0) return;
  const nrm0 = vnorm(w, n), thr = 1.0e-16 * nrm0;
  for (let i = 0; i < cnt; i++) { const h = vdot(q[i], w, n); if (Math.abs(h) > thr) vaxpy(-h, q[i], w, n); }
  const nrm1 = vnorm(w, n);
  if (nrm1 < 0.7071067811865476 * nrm0) {
    const thr2 = 1.0e-16 * nrm1;
    for (let i = 0; i < cnt; i++) { const h = vdot(q[i], w, n); if (Math.abs(h) > thr2) vaxpy(-h, q[i], w, n); }
  }
}

function randUnitOrtho(q, cnt, out, n, st) {
  for (let tries = 0; tries < 8; tries++) {
    st.s = lcgStep((st.s + 8 - tries) >>> 0);
    let s = st.s;
    for (let i = 0; i < n; i++) { s = lcgStep(s); out[i] = (s >>> 8) * 1.1920928955078125e-7 - 1.0; }
    for (let pass = 0; pass < 2; pass++) for (let i = 0; i < cnt; i++) vaxpy(-vdot(q[i], out, n), q[i], out, n);
    const nrm = vnorm(out, n);
    if (nrm > 1.0e-7) { for (let i = 0; i < n; i++) out[i] /= nrm; return; }
  }
  for (let eb = 0; eb < n; eb++) {
    out.fill(0.0); out[eb] = 1.0;
    for (let pass = 0; pass < 2; pass++) for (let i = 0; i < cnt; i++) vaxpy(-vdot(q[i], out, n), q[i], out, n);
    const nrm = vnorm(out, n);
    if (nrm > 1.0e-7) { for (let i = 0; i < n; i++) out[i] /= nrm; return; }
  }
}

function smallSymEig(tmat, m, vals, ycols) {
  const a = new Float64Array(tmat), d = new Float64Array(m), e = new Float64Array(m);
  const v = new Float64Array(m), p = new Float64Array(m);
  ycols.fill(0.0);
  for (let j = 0; j < m; j++) ycols[j * m + j] = 1.0;
  for (let k = 0; k < m - 2; k++) {
    let ss = 0.0;
    for (let i = k + 1; i < m; i++) ss += a[k * m + i] * a[k * m + i];
    const nrm = Math.sqrt(ss);
    if (nrm === 0.0) { e[k] = 0.0; continue; }
    const x0 = a[k * m + k + 1], alpha = x0 < 0.0 ? nrm : -nrm;
    v.fill(0.0, 0, k + 1);
    for (let i = k + 1; i < m; i++) v[i] = a[k * m + i];
    v[k + 1] = x0 - alpha;
    let vss = 0.0; for (let i = k + 1; i < m; i++) vss += v[i] * v[i];
    if (vss === 0.0) { e[k] = alpha; continue; }
    const beta = 2.0 / vss;
    for (let i = k + 1; i < m; i++) {
      let s = 0.0; for (let j = k + 1; j < m; j++) s += a[i * m + j] * v[j];
      p[i] = beta * s;
    }
    let vp = 0.0; for (let i = k + 1; i < m; i++) vp += v[i] * p[i];
    const kappa = 0.5 * beta * vp;
    for (let i = k + 1; i < m; i++) p[i] -= kappa * v[i];
    for (let i = k + 1; i < m; i++) {
      const vi = v[i], pi = p[i];
      for (let j = k + 1; j < m; j++) a[i * m + j] -= vi * p[j] + pi * v[j];
    }
    e[k] = alpha;
    for (let i = 0; i < m; i++) {
      let sc = 0.0; for (let j = k + 1; j < m; j++) sc += ycols[j * m + i] * v[j];
      sc *= beta; for (let j = k + 1; j < m; j++) ycols[j * m + i] -= sc * v[j];
    }
  }
  for (let i = 0; i < m; i++) d[i] = a[i * m + i];
  if (m >= 2) e[m - 2] = a[(m - 2) * m + (m - 1)];
  for (let l = 0; l < m; l++) {
    for (let iter = 0; iter < 80; iter++) {
      let sp = l;
      while (sp < m - 1 && Math.abs(e[sp]) > 2.220446049250313e-16 * (Math.abs(d[sp]) + Math.abs(d[sp + 1]))) sp++;
      if (sp === l) break;
      let g = (d[l + 1] - d[l]) / (2.0 * e[l]), r = Math.hypot(g, 1.0);
      g = d[sp] - d[l] + e[l] / (g + (g < 0.0 ? -r : r));
      let s = 1.0, c = 1.0, pv = 0.0, broke = false;
      for (let i = sp - 1; i >= l; i--) {
        const f = s * e[i], b = c * e[i];
        r = Math.hypot(f, g); e[i + 1] = r;
        if (r === 0.0) { d[i + 1] -= pv; e[sp] = 0.0; broke = true; break; }
        s = f / r; c = g / r; g = d[i + 1] - pv;
        r = (d[i] - g) * s + 2.0 * c * b; pv = s * r; d[i + 1] = g + pv; g = c * r - b;
        for (let row = 0; row < m; row++) {
          const a0 = ycols[i * m + row], a1 = ycols[(i + 1) * m + row];
          ycols[(i + 1) * m + row] = s * a0 + c * a1; ycols[i * m + row] = c * a0 - s * a1;
        }
      }
      if (broke) continue;
      d[l] -= pv; e[l] = g; e[sp] = 0.0;
    }
  }
  vals.set(d);
}

function runEig10k() {
  const t0 = process.hrtime.bigint();
  const a = csrPoisson2d(100, 100), n = a.nrows, k = 6, m = 34, tol = 1.0e-11;
  const st = { s: 42 };
  let q = Array.from({ length: m }, () => new Float64Array(n));
  let qn = Array.from({ length: m }, () => new Float64Array(n));
  const qm = new Float64Array(n), w = new Float64Array(n);
  const tmat = new Float64Array(m * m), vals = new Float64Array(m), ycols = new Float64Array(m * m);
  randUnitOrtho(q, 0, q[0], n, st); st.s = lcgStep(st.s);
  let start = 0;
  for (let cyc = 0; cyc < 500; cyc++) {
    let beta = 0.0;
    for (let j = start; j < m; j++) {
      spmv(a, q[j], w);
      const wn0 = vnorm(w, n), alpha = vdot(q[j], w, n);
      vaxpy(-alpha, q[j], w, n);
      for (let i = 0; i < j; i++) { const c = tmat[j * m + i]; if (c !== 0.0) vaxpy(-c, q[i], w, n); }
      mgsDgks(q, w, j + 1, n);
      const b0 = vnorm(w, n); tmat[j * m + j] = alpha;
      const defl = b0 === 0.0 || b0 <= 1.0e-14 * wn0;
      beta = defl ? 0.0 : b0;
      const dst = j === m - 1 ? qm : q[j + 1];
      if (defl) randUnitOrtho(q, j + 1, dst, n, st);
      else { const inv = 1.0 / beta; for (let i = 0; i < n; i++) dst[i] = w[i] * inv; }
      if (j < m - 1) { tmat[j * m + j + 1] = beta; tmat[(j + 1) * m + j] = beta; }
      st.s = lcgStep(st.s);
    }
    smallSymEig(tmat, m, vals, ycols);
    for (let i = 0; i < m - 1; i++) {
      let best = i; for (let j = i + 1; j < m; j++) if (vals[j] > vals[best]) best = j;
      if (best !== i) {
        const tv = vals[i]; vals[i] = vals[best]; vals[best] = tv;
        for (let r = 0; r < m; r++) {
          const tc = ycols[i * m + r]; ycols[i * m + r] = ycols[best * m + r]; ycols[best * m + r] = tc;
        }
      }
    }
    let scale = 0.0; for (let i = 0; i < m; i++) if (Math.abs(vals[i]) > scale) scale = Math.abs(vals[i]);
    let nconv = 0;
    for (let i = 0; i < k; i++) {
      const rv = Math.abs(beta * ycols[i * m + (m - 1)]), sc = Math.max(Math.abs(vals[i]), 1.0e-12 * scale);
      if (rv <= tol * sc) nconv++;
    }
    if (nconv >= k) {
      let h = 0; for (let i = 0; i < k; i++) h = fold6(h, vals[i]);
      console.log(`CHECK ${h} ${(Number(process.hrtime.bigint() - t0) / 1e6).toFixed(6)}`); return;
    }
    let p = Math.min(k + Math.max(nconv, 2), (m + k) >> 1);
    if (p > m - 2) p = m - 2; if (p < k) p = k;
    tmat.fill(0.0);
    const reorth = (cyc & 3) === 3;
    for (let i = 0; i < p; i++) {
      qn[i].fill(0.0);
      for (let j = 0; j < m; j++) { const yj = ycols[i * m + j]; if (yj !== 0.0) vaxpy(yj, q[j], qn[i], n); }
      let nr = vnorm(qn[i], n);
      if (reorth || Math.abs(nr - 1.0) > 1.0e-12) { mgsDgks(qn, qn[i], i, n); nr = vnorm(qn[i], n); }
      if (Math.abs(nr - 1.0) > 1.0e-13) for (let t = 0; t < n; t++) qn[i][t] /= nr;
      const si = beta * ycols[i * m + (m - 1)];
      tmat[i * m + i] = vals[i]; tmat[i * m + p] = si; tmat[p * m + i] = si;
    }
    qn[p].set(qm); mgsDgks(qn, qn[p], p, n); const nr = vnorm(qn[p], n);
    if (nr > 1.0e-12) for (let t = 0; t < n; t++) qn[p][t] /= nr;
    else randUnitOrtho(qn, p, qn[p], n, st);
    const tmp = q; q = qn; qn = tmp; start = p; st.s = lcgStep(st.s);
  }
}

function smallSvd(bcols, m, s, pcols, qcols) {
  const w = new Float64Array(bcols); qcols.fill(0.0);
  for (let i = 0; i < m; i++) qcols[i * m + i] = 1.0;
  for (let sw = 0; sw < 60; sw++) {
    let rot = false;
    for (let p = 0; p < m - 1; p++) {
      const po = p * m; let app = 0.0; for (let i = 0; i < m; i++) app += w[po + i] * w[po + i];
      for (let q = p + 1; q < m; q++) {
        const qo = q * m; let aqq = 0.0, apq = 0.0;
        for (let i = 0; i < m; i++) { aqq += w[qo + i] * w[qo + i]; apq += w[po + i] * w[qo + i]; }
        if (apq === 0.0 || Math.abs(apq) <= 1.0e-15 * Math.sqrt(app) * Math.sqrt(aqq)) continue;
        rot = true;
        const tau = (aqq - app) / (2.0 * apq), r = Math.hypot(1.0, tau);
        const tv = tau >= 0.0 ? 1.0 / (tau + r) : -1.0 / (r - tau);
        const c = 1.0 / Math.hypot(1.0, tv), sn = c * tv;
        for (let i = 0; i < m; i++) {
          const a0 = w[po + i], a1 = w[qo + i]; w[po + i] = c * a0 - sn * a1; w[qo + i] = sn * a0 + c * a1;
          const v0 = qcols[po + i], v1 = qcols[qo + i]; qcols[po + i] = c * v0 - sn * v1; qcols[qo + i] = sn * v0 + c * v1;
        }
        app = 0.0; for (let i = 0; i < m; i++) app += w[po + i] * w[po + i];
      }
    }
    if (!rot) break;
  }
  for (let j = 0; j < m; j++) { let ss = 0.0; for (let i = 0; i < m; i++) ss += w[j * m + i] * w[j * m + i]; s[j] = Math.sqrt(ss); }
  for (let i = 0; i < m - 1; i++) {
    let best = i; for (let j = i + 1; j < m; j++) if (s[j] > s[best]) best = j;
    if (best !== i) {
      const ts = s[i]; s[i] = s[best]; s[best] = ts;
      for (let r = 0; r < m; r++) {
        const tw = w[i * m + r]; w[i * m + r] = w[best * m + r]; w[best * m + r] = tw;
        const tv = qcols[i * m + r]; qcols[i * m + r] = qcols[best * m + r]; qcols[best * m + r] = tv;
      }
    }
  }
  const stol = 1.0e-15 * s[0];
  for (let j = 0; j < m; j++) {
    if (s[j] > stol) { const inv = 1.0 / s[j]; for (let i = 0; i < m; i++) pcols[j * m + i] = w[j * m + i] * inv; }
    else { pcols.fill(0.0, j * m, (j + 1) * m); pcols[j * m + j] = 1.0; }
  }
}

function runSvds2k() {
  const t0 = process.hrtime.bigint();
  const m = 2000, n = 1000, k = 6, ncv = 34, tol = 1.0e-11;
  const a = csrFromRectLcg(m, n, 40000, 12345), atr = csrTranspose(a);
  const st = { s: 42 };
  let u = Array.from({ length: ncv }, () => new Float64Array(m));
  let v = Array.from({ length: ncv }, () => new Float64Array(n));
  let un = Array.from({ length: ncv }, () => new Float64Array(m));
  let vn = Array.from({ length: ncv }, () => new Float64Array(n));
  const fvec = new Float64Array(n), av = new Float64Array(m), atu = new Float64Array(n);
  const bcols = new Float64Array(ncv * ncv), s = new Float64Array(ncv);
  const pcols = new Float64Array(ncv * ncv), qcols = new Float64Array(ncv * ncv);
  randUnitOrtho(v, 0, v[0], n, st); st.s = lcgStep(st.s);
  let start = 0;
  for (let cyc = 0; cyc < 500; cyc++) {
    let beta = 0.0;
    for (let j = start; j < ncv; j++) {
      spmv(a, v[j], av); const an0 = vnorm(av, m);
      for (let i = 0; i < j; i++) { const c = bcols[j * ncv + i]; if (c !== 0.0) vaxpy(-c, u[i], av, m); }
      mgsDgks(u, av, j, m); const a0 = vnorm(av, m);
      const du = a0 === 0.0 || a0 <= 1.0e-14 * an0, alpha = du ? 0.0 : a0;
      if (du) randUnitOrtho(u, j, u[j], m, st); else { const inv = 1.0 / alpha; for (let i = 0; i < m; i++) u[j][i] = av[i] * inv; }
      bcols[j * ncv + j] = alpha;
      spmv(atr, u[j], atu); const bn0 = vnorm(atu, n);
      vaxpy(-alpha, v[j], atu, n); mgsDgks(v, atu, j + 1, n); const b0 = vnorm(atu, n);
      const dv = b0 === 0.0 || b0 <= 1.0e-14 * bn0; beta = dv ? 0.0 : b0;
      st.s = lcgStep(st.s);
      const vdst = j === ncv - 1 ? fvec : v[j + 1];
      if (dv) randUnitOrtho(v, j + 1, vdst, n, st); else { const inv = 1.0 / beta; for (let i = 0; i < n; i++) vdst[i] = atu[i] * inv; }
      if (j < ncv - 1) bcols[(j + 1) * ncv + j] = beta;
      st.s = lcgStep(st.s);
    }
    smallSvd(bcols, ncv, s, pcols, qcols);
    let nconv = 0;
    for (let i = 0; i < k; i++) {
      const rv = Math.abs(beta * pcols[i * ncv + (ncv - 1)]), sc = Math.max(s[i], 1.0e-12 * s[0]);
      if (rv <= tol * sc) nconv++;
    }
    if (nconv >= k) {
      let h = 0; for (let i = 0; i < k; i++) h = fold6(h, s[i]);
      console.log(`CHECK ${h} ${(Number(process.hrtime.bigint() - t0) / 1e6).toFixed(6)}`); return;
    }
    const minStep = Math.max(((ncv - k) / 3) | 0, 2), pCap = Math.max(ncv - minStep, k);
    let p = Math.min(Math.max((ncv + k) >> 1, k + nconv + 2), pCap); if (p < k) p = k;
    bcols.fill(0.0);
    const reorth = (cyc & 3) === 3;
    for (let i = 0; i < p; i++) {
      un[i].fill(0.0); vn[i].fill(0.0);
      for (let j = 0; j < ncv; j++) {
        const pj = pcols[i * ncv + j], qj = qcols[i * ncv + j];
        if (pj !== 0.0) vaxpy(pj, u[j], un[i], m);
        if (qj !== 0.0) vaxpy(qj, v[j], vn[i], n);
      }
      let unrm = vnorm(un[i], m);
      if (reorth || Math.abs(unrm - 1.0) > 1.0e-12) { mgsDgks(un, un[i], i, m); unrm = vnorm(un[i], m); }
      if (Math.abs(unrm - 1.0) > 1.0e-13) for (let t = 0; t < m; t++) un[i][t] /= unrm;
      let vnrm = vnorm(vn[i], n);
      if (reorth || Math.abs(vnrm - 1.0) > 1.0e-12) { mgsDgks(vn, vn[i], i, n); vnrm = vnorm(vn[i], n); }
      if (Math.abs(vnrm - 1.0) > 1.0e-13) for (let t = 0; t < n; t++) vn[i][t] /= vnrm;
      bcols[i * ncv + i] = s[i]; bcols[p * ncv + i] = beta * pcols[i * ncv + (ncv - 1)];
    }
    vn[p].set(fvec); mgsDgks(vn, vn[p], p, n); const vnrm = vnorm(vn[p], n);
    if (vnrm > 1.0e-12) for (let t = 0; t < n; t++) vn[p][t] /= vnrm;
    else randUnitOrtho(vn, p, vn[p], n, st);
    let tmp = u; u = un; un = tmp; tmp = v; v = vn; vn = tmp; start = p; st.s = lcgStep(st.s);
  }
}

const w = process.argv[2];
if (w === 'chol64') runChol64();
else if (w === 'eig10k') runEig10k();
else if (w === 'svds2k') runSvds2k();
else process.exit(2);
