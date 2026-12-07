// Exact apples-to-apples warmed Node.js (V8) baseline using contiguous Float64Arrays.
"use strict";

const PI_VAL = 3.141592653589793;
const FD_EPS = 1.4901161193847656e-8;
const LOB_T1 = 0.17267316464601143;
const LOB_T3 = 0.8273268353539886;

function digestVec(v, n) {
  let h = 2166136261 >>> 0;
  for (let i = 0; i < n; i++) {
    const x = v[i] * 1.0e5;
    let q = (x < 0.0 ? Math.trunc(x - 0.5) : Math.trunc(x + 0.5)) | 0;
    for (let b = 0; b < 4; b++) {
      h = Math.imul((h ^ (q & 0xff)) >>> 0, 16777619) >>> 0;
      q >>>= 8;
    }
  }
  return h >>> 0;
}

function lcgNext(s) {
  return (s * 1664525 + 1013904223) % 2147483648;
}

function fillRand(v, n, s) {
  for (let i = 0; i < n; i++) {
    s = lcgNext(s);
    v[i] = (s % 20001) / 10000.0 - 1.0;
  }
  return s;
}

function pow2InvScale(amax) {
  if (!(amax > 0.0) || !Number.isFinite(amax)) return 0.0;
  let v = amax, e = 0;
  while (v >= 1.3407807929942597e+154) { v *= 7.458340731200207e-155; e -= 512; }
  while (v >= 4294967296.0) { v *= 2.3283064365386963e-10; e -= 32; }
  while (v >= 16.0) { v *= 0.0625; e -= 4; }
  while (v >= 2.0) { v *= 0.5; e -= 1; }
  while (v < 7.458340731200207e-155) { v *= 1.3407807929942597e+154; e += 512; }
  while (v < 2.3283064365386963e-10) { v *= 4294967296.0; e += 32; }
  while (v < 0.0625) { v *= 16.0; e += 4; }
  while (v < 1.0) { v *= 2.0; e += 1; }
  if (e > 1020) e = 1020;
  if (e < -1020) e = -1020;
  return Math.pow(2.0, e);
}

function abdFactor(a, b, c, ga, gb, gp, m, n, k) {
  const nk = n + k, rp = n + nk, cp = n + rp, m1 = m - 1, nvars = (m + 1) * n + k;
  const uRows = m === 1 ? 0 : m1 * n + rp;
  const u = new Float64Array(uRows * cp);
  const l = new Float64Array(m1 * n * nk);
  const fin = new Float64Array(rp * rp);
  const piv = new Int32Array(m1 * n + rp);
  const dRow = new Float64Array(nvars);
  const dCol = new Float64Array(nvars);
  const rNorm = new Float64Array(nvars);
  const rs = new Float64Array(rp);

  for (let blk = 0; blk < m; blk++) {
    for (let r = 0; r < n; r++) {
      const abOff = blk * n * n + r * n, cOff = blk * n * k + r * k;
      let s = 0.0;
      for (let j = 0; j < n; j++) {
        const v1 = Math.abs(a[abOff + j]), v2 = Math.abs(b[abOff + j]);
        if (v1 > s) s = v1;
        if (v2 > s) s = v2;
      }
      for (let j = 0; j < k; j++) { const v = Math.abs(c[cOff + j]); if (v > s) s = v; }
      const dr = pow2InvScale(s);
      if (dr === 0.0) return null;
      const idx = blk * n + r;
      dRow[idx] = dr;
      const rn = dr * s;
      rNorm[idx] = rn < 1.0 ? rn : 1.0;
    }
  }
  for (let r = 0; r < nk; r++) {
    let s = 0.0;
    for (let j = 0; j < n; j++) {
      const v1 = Math.abs(ga[r * n + j]), v2 = Math.abs(gb[r * n + j]);
      if (v1 > s) s = v1;
      if (v2 > s) s = v2;
    }
    for (let j = 0; j < k; j++) { const v = Math.abs(gp[r * k + j]); if (v > s) s = v; }
    const dr = pow2InvScale(s);
    if (dr === 0.0) return null;
    const idx = m * n + r;
    dRow[idx] = dr;
    const rn = dr * s;
    rNorm[idx] = rn < 1.0 ? rn : 1.0;
  }
  const pCol0 = (m + 1) * n;
  for (let blk = 0; blk < m; blk++) {
    const c0 = blk * n;
    for (let r = 0; r < n; r++) {
      const dr = dRow[c0 + r], abOff = blk * n * n + r * n, cOff = blk * n * k + r * k;
      for (let j = 0; j < n; j++) {
        const va = Math.abs(dr * a[abOff + j]), vb = Math.abs(dr * b[abOff + j]);
        if (va > dCol[c0 + j]) dCol[c0 + j] = va;
        if (vb > dCol[c0 + n + j]) dCol[c0 + n + j] = vb;
      }
      for (let j = 0; j < k; j++) {
        const vc = Math.abs(dr * c[cOff + j]);
        if (vc > dCol[pCol0 + j]) dCol[pCol0 + j] = vc;
      }
    }
  }
  for (let r = 0; r < nk; r++) {
    const dr = dRow[m * n + r];
    for (let j = 0; j < n; j++) {
      const va = Math.abs(dr * ga[r * n + j]), vb = Math.abs(dr * gb[r * n + j]);
      if (va > dCol[j]) dCol[j] = va;
      if (vb > dCol[m * n + j]) dCol[m * n + j] = vb;
    }
    for (let j = 0; j < k; j++) {
      const vc = Math.abs(dr * gp[r * k + j]);
      if (vc > dCol[pCol0 + j]) dCol[pCol0 + j] = vc;
    }
  }
  for (let j = 0; j < nvars; j++) {
    const dc = pow2InvScale(dCol[j]);
    if (dc === 0.0) return null;
    dCol[j] = dc;
  }

  for (let r = 0; r < nk; r++) rs[r] = rNorm[m * n + r];

  if (m === 1) {
    for (let r = 0; r < nk; r++) {
      const dr = dRow[n + r];
      for (let j = 0; j < n; j++) {
        fin[r * rp + j] = (dr * ga[r * n + j]) * dCol[j];
        fin[r * rp + n + j] = (dr * gb[r * n + j]) * dCol[n + j];
      }
      for (let j = 0; j < k; j++) fin[r * rp + 2 * n + j] = (dr * gp[r * k + j]) * dCol[2 * n + j];
    }
    for (let r = 0; r < n; r++) {
      const row = nk + r, dr = dRow[r];
      for (let j = 0; j < n; j++) {
        fin[row * rp + j] = (dr * a[r * n + j]) * dCol[j];
        fin[row * rp + n + j] = (dr * b[r * n + j]) * dCol[n + j];
      }
      for (let j = 0; j < k; j++) fin[row * rp + 2 * n + j] = (dr * c[r * k + j]) * dCol[2 * n + j];
      rs[row] = rNorm[r];
    }
  } else {
    for (let r = 0; r < nk; r++) {
      const dr = dRow[m * n + r];
      for (let j = 0; j < n; j++) {
        u[r * cp + j] = (dr * ga[r * n + j]) * dCol[j];
        u[r * cp + 2 * n + j] = (dr * gb[r * n + j]) * dCol[m * n + j];
      }
      for (let j = 0; j < k; j++) u[r * cp + 3 * n + j] = (dr * gp[r * k + j]) * dCol[pCol0 + j];
    }
    for (let blk = 0; blk < m1; blk++) {
      const base = blk * n;
      for (let r = 0; r < n; r++) {
        const row = (base + nk + r) * cp, abOff = blk * n * n + r * n, cOff = blk * n * k + r * k;
        const dr = dRow[base + r];
        for (let j = 0; j < n; j++) {
          u[row + j] = (dr * a[abOff + j]) * dCol[base + j];
          u[row + n + j] = (dr * b[abOff + j]) * dCol[base + n + j];
        }
        for (let j = 0; j < k; j++) u[row + 3 * n + j] = (dr * c[cOff + j]) * dCol[pCol0 + j];
        rs[nk + r] = rNorm[base + r];
      }
      for (let col = 0; col < n; col++) {
        let pr = col, best = -1.0;
        for (let r = col; r < rp; r++) {
          const v = Math.abs(u[(base + r) * cp + col]);
          if (v > best) { best = v; pr = r; }
        }
        const pval = u[(base + pr) * cp + col], pmag = Math.abs(pval), scale = rs[pr];
        if (!Number.isFinite(pval) || pmag === 0.0 || pmag <= 1.0e-14 * scale) return null;
        if (pr !== col) {
          const oc = (base + col) * cp, op = (base + pr) * cp;
          for (let j = col; j < cp; j++) { const tmp = u[oc + j]; u[oc + j] = u[op + j]; u[op + j] = tmp; }
          const ts = rs[col]; rs[col] = rs[pr]; rs[pr] = ts;
        }
        piv[base + col] = pr;
        const oc = (base + col) * cp;
        for (let r = col + 1; r < rp; r++) {
          const oj = (base + r) * cp, ajc = u[oj + col];
          if (ajc === 0.0) continue;
          const mult = ajc / pval;
          u[oj + col] = mult;
          for (let j = col + 1; j < cp; j++) u[oj + j] -= mult * u[oc + j];
        }
      }
      for (let col = 0; col < n; col++) {
        const loff = (base + col) * nk;
        for (let s = 0; s < nk; s++) l[loff + s] = u[(base + n + s) * cp + col];
      }
      for (let s = 0; s < nk; s++) rs[s] = rs[n + s];
      if (blk + 1 < m1) {
        const nb = (blk + 1) * n;
        for (let r = 0; r < nk; r++) {
          const ro = (nb + r) * cp;
          for (let j = 0; j < n; j++) { u[ro + j] = u[ro + n + j]; u[ro + n + j] = 0.0; }
        }
      }
    }
    const nb = m1 * n;
    for (let r = 0; r < nk; r++) {
      const uo = (nb + r) * cp + n, fo = r * rp;
      for (let j = 0; j < rp; j++) fin[fo + j] = u[uo + j];
    }
    for (let r = 0; r < n; r++) {
      const abOff = m1 * n * n + r * n, cOff = m1 * n * k + r * k, fo = (nk + r) * rp, dr = dRow[nb + r];
      for (let j = 0; j < n; j++) {
        fin[fo + j] = (dr * a[abOff + j]) * dCol[nb + j];
        fin[fo + n + j] = (dr * b[abOff + j]) * dCol[nb + n + j];
      }
      for (let j = 0; j < k; j++) fin[fo + 2 * n + j] = (dr * c[cOff + j]) * dCol[pCol0 + j];
      rs[nk + r] = rNorm[nb + r];
    }
  }

  const pivOff = m1 * n;
  for (let col = 0; col < rp; col++) {
    let pr = col, best = -1.0;
    for (let r = col; r < rp; r++) {
      const v = Math.abs(fin[r * rp + col]);
      if (v > best) { best = v; pr = r; }
    }
    const pval = fin[pr * rp + col], pmag = Math.abs(pval), scale = rs[pr];
    if (!Number.isFinite(pval) || pmag === 0.0 || pmag <= 1.0e-14 * scale) return null;
    if (pr !== col) {
      const oc = col * rp, op = pr * rp;
      for (let j = col; j < rp; j++) { const tmp = fin[oc + j]; fin[oc + j] = fin[op + j]; fin[op + j] = tmp; }
      const ts = rs[col]; rs[col] = rs[pr]; rs[pr] = ts;
    }
    piv[pivOff + col] = pr;
    const oc = col * rp;
    for (let r = col + 1; r < rp; r++) {
      const oj = r * rp, ajc = fin[oj + col];
      if (ajc === 0.0) continue;
      const mult = ajc / pval;
      fin[oj + col] = mult;
      for (let j = col + 1; j < rp; j++) fin[oj + j] -= mult * fin[oc + j];
    }
  }
  return { m, n, k, u, l, fin, piv, dRow, dCol };
}

function abdSolve(fac, rhs, z) {
  const { m, n, k, u, l, fin, piv, dRow, dCol } = fac;
  const nk = n + k, rp = n + nk, cp = n + rp, m1 = m - 1, nvars = (m + 1) * n + k;
  const srhs = new Float64Array(nvars);
  for (let i = 0; i < nvars; i++) srhs[i] = rhs[i] * dRow[i];
  const prhs = new Float64Array(rp);
  const rhsU = new Float64Array(m1 * n);
  for (let i = 0; i < nk; i++) prhs[i] = srhs[m * n + i];
  for (let blk = 0; blk < m1; blk++) {
    const base = blk * n;
    for (let i = 0; i < n; i++) prhs[nk + i] = srhs[base + i];
    for (let c = 0; c < n; c++) {
      const pr = piv[base + c];
      if (pr !== c) { const tmp = prhs[c]; prhs[c] = prhs[pr]; prhs[pr] = tmp; }
      const pc = prhs[c];
      for (let j = c + 1; j < n; j++) {
        const mult = u[(base + j) * cp + c];
        if (mult !== 0.0) prhs[j] -= mult * pc;
      }
      const loff = (base + c) * nk;
      for (let s = 0; s < nk; s++) {
        const mult = l[loff + s];
        if (mult !== 0.0) prhs[n + s] -= mult * pc;
      }
    }
    for (let i = 0; i < n; i++) rhsU[base + i] = prhs[i];
    for (let i = 0; i < nk; i++) prhs[i] = prhs[n + i];
  }
  const pivOff = m1 * n;
  for (let i = 0; i < n; i++) prhs[nk + i] = srhs[pivOff + i];
  for (let c = 0; c < rp; c++) {
    const pr = piv[pivOff + c];
    if (pr !== c) { const tmp = prhs[c]; prhs[c] = prhs[pr]; prhs[pr] = tmp; }
    const pc = prhs[c];
    for (let j = c + 1; j < rp; j++) {
      const mult = fin[j * rp + c];
      if (mult !== 0.0) prhs[j] -= mult * pc;
    }
  }
  for (let r = rp - 1; r >= 0; r--) {
    const ro = r * rp;
    let sum = 0.0;
    for (let j = r + 1; j < rp; j++) sum += fin[ro + j] * prhs[j];
    prhs[r] = (prhs[r] - sum) / fin[ro + r];
  }
  for (let i = 0; i < rp; i++) z[pivOff + i] = prhs[i];
  const zmOff = m * n, pOff = (m + 1) * n;
  for (let blk = m - 2; blk >= 0; blk--) {
    const base = blk * n;
    for (let r = n - 1; r >= 0; r--) {
      const uo = (base + r) * cp;
      let sum = 0.0;
      for (let j = r + 1; j < 2 * n; j++) sum += u[uo + j] * z[base + j];
      for (let j = 0; j < n; j++) sum += u[uo + 2 * n + j] * z[zmOff + j];
      for (let j = 0; j < k; j++) sum += u[uo + 3 * n + j] * z[pOff + j];
      z[base + r] = (rhsU[base + r] - sum) / u[uo + r];
    }
  }
  for (let i = 0; i < nvars; i++) z[i] *= dCol[i];
}

function fdPerturb(v) {
  const d = FD_EPS * (1.0 + Math.abs(v));
  const vp = v + d;
  return Number.isFinite(vp) && (vp - v) !== 0.0 ? vp : v - d;
}

function hermiteEvalPoint(x, y, f, nx, n, xq, out, outOff) {
  let lo = 0, hi = nx - 1;
  while (hi - lo > 1) {
    const mid = lo + ((hi - lo) >> 1);
    if (xq < x[mid]) hi = mid; else lo = mid;
  }
  const h = x[lo + 1] - x[lo];
  const tv = (xq - x[lo]) / h;
  const o0 = lo * n, o1 = (lo + 1) * n;
  for (let j = 0; j < n; j++) {
    const y0 = y[o0 + j], y1 = y[o1 + j], f0 = f[o0 + j], f1 = f[o1 + j];
    const dy = y1 - y0, a1 = h * f0;
    const a2 = 3.0 * dy - h * (2.0 * f0 + f1);
    const a3 = h * (f0 + f1) - 2.0 * dy;
    out[outOff + j] = y0 + tv * (a1 + tv * (a2 + tv * a3));
  }
}

function vecNorm2(v, len) {
  let s = 0.0;
  for (let i = 0; i < len; i++) { const a = Math.abs(v[i]); if (a > s) s = a; }
  if (s === 0.0) return 0.0;
  const inv = 1.0 / s;
  let acc = 0.0;
  for (let i = 0; i < len; i++) { const q = v[i] * inv; acc += q * q; }
  return s * Math.sqrt(acc);
}

function collocResidual(fun, bc, x, y, p, m, n, k, res, fn, ym, fm) {
  const nx = m + 1;
  for (let i = 0; i < nx; i++) {
    fun(x[i], y, i * n, p, fn, i * n);
    for (let j = 0; j < n; j++) if (!Number.isFinite(fn[i * n + j])) return false;
  }
  for (let i = 0; i < m; i++) {
    const h = x[i + 1] - x[i], xm = x[i] + 0.5 * h, h8 = 0.125 * h, h6 = h / 6.0;
    const o0 = i * n, o1 = (i + 1) * n;
    for (let j = 0; j < n; j++) ym[o0 + j] = 0.5 * (y[o0 + j] + y[o1 + j]) + h8 * (fn[o0 + j] - fn[o1 + j]);
    fun(xm, ym, o0, p, fm, o0);
    for (let j = 0; j < n; j++) {
      if (!Number.isFinite(fm[o0 + j])) return false;
      const rv = (y[o1 + j] - y[o0 + j]) - h6 * (fn[o0 + j] + 4.0 * fm[o0 + j] + fn[o1 + j]);
      if (!Number.isFinite(rv)) return false;
      res[o0 + j] = rv;
    }
  }
  bc(y, 0, y, m * n, p, res, m * n);
  for (let j = 0; j < n + k; j++) if (!Number.isFinite(res[m * n + j])) return false;
  return true;
}

const _yp = new Float64Array(8), _pp = new Float64Array(8), _f1 = new Float64Array(8), _g1 = new Float64Array(16);

function fdPointJac(fun, x, y, yOff, p, f0, fOff, n, k, jy, jp) {
  for (let j = 0; j < n; j++) _yp[j] = y[yOff + j];
  for (let col = 0; col < n; col++) {
    const vj = _yp[col], vp = fdPerturb(vj), invD = 1.0 / (vp - vj);
    _yp[col] = vp; fun(x, _yp, 0, p, _f1, 0); _yp[col] = vj;
    for (let r = 0; r < n; r++) jy[r * n + col] = (_f1[r] - f0[fOff + r]) * invD;
  }
  if (k > 0) {
    for (let j = 0; j < k; j++) _pp[j] = p[j];
    for (let col = 0; col < k; col++) {
      const vj = _pp[col], vp = fdPerturb(vj), invD = 1.0 / (vp - vj);
      _pp[col] = vp; fun(x, y, yOff, _pp, _f1, 0); _pp[col] = vj;
      for (let r = 0; r < n; r++) jp[r * k + col] = (_f1[r] - f0[fOff + r]) * invD;
    }
  }
}

function collocJacobian(fun, bc, x, y, p, res, fn, ym, fm, m, n, k, a, b, c, ga, gb, gp) {
  const nk = n + k, gOff = m * n;
  for (let j = 0; j < n; j++) _yp[j] = y[j];
  for (let col = 0; col < n; col++) {
    const vj = _yp[col], vp = fdPerturb(vj), invD = 1.0 / (vp - vj);
    _yp[col] = vp; bc(_yp, 0, y, m * n, p, _g1, 0); _yp[col] = vj;
    for (let r = 0; r < nk; r++) ga[r * n + col] = (_g1[r] - res[gOff + r]) * invD;
  }
  for (let j = 0; j < n; j++) _yp[j] = y[m * n + j];
  for (let col = 0; col < n; col++) {
    const vj = _yp[col], vp = fdPerturb(vj), invD = 1.0 / (vp - vj);
    _yp[col] = vp; bc(y, 0, _yp, 0, p, _g1, 0); _yp[col] = vj;
    for (let r = 0; r < nk; r++) gb[r * n + col] = (_g1[r] - res[gOff + r]) * invD;
  }
  if (k > 0) {
    for (let j = 0; j < k; j++) _pp[j] = p[j];
    for (let col = 0; col < k; col++) {
      const vj = _pp[col], vp = fdPerturb(vj), invD = 1.0 / (vp - vj);
      _pp[col] = vp; bc(y, 0, y, m * n, _pp, _g1, 0); _pp[col] = vj;
      for (let r = 0; r < nk; r++) gp[r * k + col] = (_g1[r] - res[gOff + r]) * invD;
    }
  }
  const j0 = new Float64Array(n * n), j1 = new Float64Array(n * n), jm = new Float64Array(n * n);
  const p0 = new Float64Array(n * k), p1 = new Float64Array(n * k), pm = new Float64Array(n * k);
  fdPointJac(fun, x[0], y, 0, p, fn, 0, n, k, j0, p0);
  for (let i = 0; i < m; i++) {
    const h = x[i + 1] - x[i], xm = x[i] + 0.5 * h, h6 = h / 6.0, h212 = (h * h) / 12.0;
    const o0 = i * n, o1 = (i + 1) * n;
    fdPointJac(fun, x[i + 1], y, o1, p, fn, o1, n, k, j1, p1);
    fdPointJac(fun, xm, ym, o0, p, fm, o0, n, k, jm, pm);
    const abBase = i * n * n, cBase = i * n * k;
    for (let r = 0; r < n; r++) {
      for (let col = 0; col < n; col++) {
        let jmj0 = 0.0, jmj1 = 0.0;
        for (let t = 0; t < n; t++) {
          jmj0 += jm[r * n + t] * j0[t * n + col];
          jmj1 += jm[r * n + t] * j1[t * n + col];
        }
        const diag = r === col ? 1.0 : 0.0;
        a[abBase + r * n + col] = -diag - h6 * (j0[r * n + col] + 2.0 * jm[r * n + col]) - h212 * jmj0;
        b[abBase + r * n + col] = diag - h6 * (j1[r * n + col] + 2.0 * jm[r * n + col]) + h212 * jmj1;
      }
      for (let col = 0; col < k; col++) {
        let jmdp = 0.0;
        for (let t = 0; t < n; t++) jmdp += jm[r * n + t] * (p0[t * k + col] - p1[t * k + col]);
        c[cBase + r * k + col] = -h6 * (p0[r * k + col] + 4.0 * pm[r * k + col] + p1[r * k + col]) - h212 * jmdp;
      }
    }
    j0.set(j1);
    if (k > 0) p0.set(p1);
  }
}

function newtonConverged(x, res, fm, m, n, k, colTol, bcTol) {
  let ce = 0.0;
  for (let i = 0; i < m; i++) {
    const h = x[i + 1] - x[i], o0 = i * n;
    for (let j = 0; j < n; j++) {
      const e = Math.abs(1.5 * res[o0 + j]) / (h * (1.0 + Math.abs(fm[o0 + j])));
      if (e > ce) ce = e;
    }
  }
  let be = 0.0;
  for (let r = 0; r < n + k; r++) { const e = Math.abs(res[m * n + r]); if (e > be) be = e; }
  return ce <= colTol && be <= bcTol;
}

function lobattoRms(fun, x, y, p, fn, fm, res, m, n, rms) {
  const s1 = new Float64Array(n), s3 = new Float64Array(n), f1 = new Float64Array(n), f3 = new Float64Array(n);
  const w1 = 49.0 / 180.0, w2 = 16.0 / 45.0;
  for (let i = 0; i < m; i++) {
    const x0 = x[i], h = x[i + 1] - x0, invH = 1.0 / h, o0 = i * n, o1 = (i + 1) * n;
    for (let j = 0; j < n; j++) {
      const y0 = y[o0 + j], y1 = y[o1 + j], f0 = fn[o0 + j], fn1 = fn[o1 + j];
      const dy = y1 - y0, a1 = h * f0, a2 = 3.0 * dy - h * (2.0 * f0 + fn1), a3 = h * (f0 + fn1) - 2.0 * dy;
      s1[j] = y0 + LOB_T1 * (a1 + LOB_T1 * (a2 + LOB_T1 * a3));
      s3[j] = y0 + LOB_T3 * (a1 + LOB_T3 * (a2 + LOB_T3 * a3));
    }
    fun(x0 + LOB_T1 * h, s1, 0, p, f1, 0);
    fun(x0 + LOB_T3 * h, s3, 0, p, f3, 0);
    let q1 = 0.0, q2 = 0.0, q3 = 0.0;
    for (let j = 0; j < n; j++) {
      const y0 = y[o0 + j], y1 = y[o1 + j], f0 = fn[o0 + j], fn1 = fn[o1 + j];
      const dy = y1 - y0, a1 = h * f0, a2 = 3.0 * dy - h * (2.0 * f0 + fn1), a3 = h * (f0 + fn1) - 2.0 * dy;
      const sp1 = invH * (a1 + LOB_T1 * (2.0 * a2 + 3.0 * LOB_T1 * a3));
      const sp3 = invH * (a1 + LOB_T3 * (2.0 * a2 + 3.0 * LOB_T3 * a3));
      const r1 = (sp1 - f1[j]) / (1.0 + Math.abs(f1[j]));
      const r2 = (1.5 * res[o0 + j]) / (h * (1.0 + Math.abs(fm[o0 + j])));
      const r3 = (sp3 - f3[j]) / (1.0 + Math.abs(f3[j]));
      q1 += r1 * r1; q2 += r2 * r2; q3 += r3 * r3;
    }
    const integ = w1 * (q1 + q3) + w2 * q2;
    rms[i] = Math.sqrt(integ > 0.0 ? integ : 0.0);
  }
}

function bvpSolve(fun, bc, x0, y0, p0, n, k, tol, maxNodes) {
  let x = new Float64Array(x0);
  let y = new Float64Array(y0);
  let p = new Float64Array(p0);
  const colTol = Math.max(1.0e-13, Math.min(1.0e-4, 0.05 * tol));
  let fn = null;

  for (let meshIt = 0; meshIt <= 40; meshIt++) {
    const nx = x.length, m = nx - 1, nk = n + k, nvars = nx * n + k;
    const res = new Float64Array(nvars), res2 = new Float64Array(nvars), negR = new Float64Array(nvars);
    fn = new Float64Array(nx * n);
    const fn2 = new Float64Array(nx * n), ym = new Float64Array(m * n), ym2 = new Float64Array(m * n);
    const fm = new Float64Array(m * n), fm2 = new Float64Array(m * n);
    const dz = new Float64Array(nvars), dzSim = new Float64Array(nvars);
    const yTry = new Float64Array(nx * n), pTry = new Float64Array(k);
    const a = new Float64Array(m * n * n), b = new Float64Array(m * n * n), c = new Float64Array(m * n * k);
    const ga = new Float64Array(nk * n), gb = new Float64Array(nk * n), gp = new Float64Array(nk * k);
    const rms = new Float64Array(m);

    collocResidual(fun, bc, x, y, p, m, n, k, res, fn, ym, fm);
    let fac = null, jacFresh = false, reuseCnt = 0, nConv = false;

    for (let it = 0; it < 30; it++) {
      if (!fac) {
        collocJacobian(fun, bc, x, y, p, res, fn, ym, fm, m, n, k, a, b, c, ga, gb, gp);
        fac = abdFactor(a, b, c, ga, gb, gp, m, n, k);
        if (!fac) break;
        for (let i = 0; i < nvars; i++) negR[i] = -res[i];
        abdSolve(fac, negR, dz);
        jacFresh = true; reuseCnt = 0;
      }
      const cost0 = vecNorm2(dz, nvars);
      if (cost0 === 0.0) {
        if (newtonConverged(x, res, fm, m, n, k, colTol, tol)) { nConv = true; break; }
        if (!jacFresh) { fac = null; continue; } else break;
      }

      let alpha = 1.0, accepted = false;
      for (let tr = 0; tr < 8; tr++) {
        for (let i = 0; i < nx * n; i++) yTry[i] = y[i] + alpha * dz[i];
        for (let i = 0; i < k; i++) pTry[i] = p[i] + alpha * dz[nx * n + i];
        if (!collocResidual(fun, bc, x, yTry, pTry, m, n, k, res2, fn2, ym2, fm2)) { alpha *= 0.5; continue; }
        for (let i = 0; i < nvars; i++) negR[i] = -res2[i];
        abdSolve(fac, negR, dzSim);
        const cost1 = vecNorm2(dzSim, nvars);
        const snNew = Math.max(vecNorm2(yTry, nx * n), vecNorm2(pTry, k));
        const stepLim = Math.max(1.0e-30, tol * snNew);
        const roBase = Math.max(1.0e-30, snNew);
        const convOk = newtonConverged(x, res2, fm2, m, n, k, colTol, tol) && cost1 <= stepLim;
        const roOk = alpha === 1.0 && cost1 <= 1.0e-13 * roBase && newtonConverged(x, res2, fm2, m, n, k, tol, tol);
        if (convOk || roOk || cost1 < (1.0 - 0.1 * alpha) * cost0) {
          y.set(yTry); p.set(pTry); res.set(res2); fn.set(fn2); ym.set(ym2); fm.set(fm2);
          accepted = true;
          if (convOk || roOk) { nConv = true; break; }
          if (alpha === 1.0 && cost1 <= 0.5 * cost0 && reuseCnt < 4) {
            dz.set(dzSim); jacFresh = false; reuseCnt++;
          } else { fac = null; jacFresh = false; reuseCnt = 0; }
          break;
        }
        alpha *= 0.5;
      }
      if (nConv) break;
      if (!accepted) { if (!jacFresh) { fac = null; continue; } else break; }
    }

    lobattoRms(fun, x, y, p, fn, fm, res, m, n, rms);
    let mres = 0.0;
    for (let i = 0; i < m; i++) if (rms[i] > mres) mres = rms[i];
    let bce = 0.0;
    for (let r = 0; r < nk; r++) { const e = Math.abs(res[m * n + r]); if (e > bce) bce = e; }
    if ((nConv && bce <= tol && mres <= tol) || !nConv || meshIt === 40) break;

    const ins = new Int32Array(m);
    let tot = 0;
    for (let i = 0; i < m; i++) {
      const x0i = x[i], x1i = x[i + 1], h = x1i - x0i;
      if (rms[i] <= tol) ins[i] = 0;
      else if (rms[i] > 100.0 * tol) {
        const xa = x0i + h / 3.0, xb = x0i + 2.0 * (h / 3.0);
        ins[i] = (x0i < xa && xa < xb && xb < x1i) ? 2 : ((x0i < x0i + 0.5 * h && x0i + 0.5 * h < x1i) ? 1 : 0);
      } else {
        const xm = x0i + 0.5 * h;
        ins[i] = (x0i < xm && xm < x1i) ? 1 : 0;
      }
      tot += ins[i];
    }
    if (tot === 0 || nx + tot > maxNodes) break;
    const nxNew = nx + tot;
    const xn = new Float64Array(nxNew), yn = new Float64Array(nxNew * n);
    let dst = 0;
    for (let i = 0; i < m; i++) {
      const x0i = x[i], h = x[i + 1] - x0i;
      xn[dst] = x0i;
      for (let j = 0; j < n; j++) yn[dst * n + j] = y[i * n + j];
      dst++;
      if (ins[i] === 1) {
        xn[dst] = x0i + 0.5 * h;
        hermiteEvalPoint(x, y, fn, nx, n, xn[dst], yn, dst * n);
        dst++;
      } else if (ins[i] === 2) {
        const h3 = h / 3.0;
        xn[dst] = x0i + h3;
        hermiteEvalPoint(x, y, fn, nx, n, xn[dst], yn, dst * n);
        dst++;
        xn[dst] = x0i + 2.0 * h3;
        hermiteEvalPoint(x, y, fn, nx, n, xn[dst], yn, dst * n);
        dst++;
      }
    }
    xn[dst] = x[m];
    for (let j = 0; j < n; j++) yn[dst * n + j] = y[m * n + j];
    x = xn; y = yn;
  }
  return { x, y, f: fn, p };
}

function linspace(a, b, n) {
  const v = new Float64Array(n);
  for (let i = 0; i < n; i++) v[i] = i === n - 1 ? b : a + (b - a) * (i / (n - 1));
  return v;
}

const work = process.argv[2] || "";
if (work === "suite20") {
  const xb = linspace(0.0, 1.0, 11), yb = new Float64Array(22);
  const xm = linspace(0.0, PI_VAL, 21), ym = new Float64Array(42), pm = new Float64Array([7.0]);
  for (let i = 0; i < 21; i++) { ym[2 * i] = Math.cos(2.0 * xm[i]); ym[2 * i + 1] = -2.0 * Math.sin(2.0 * xm[i]); }
  const xbl = linspace(0.0, 12.0, 13), ybl = new Float64Array(39);
  for (let i = 0; i < 13; i++) { ybl[3 * i] = xbl[i]; ybl[3 * i + 1] = 1.0; }
  const empty = new Float64Array(0);
  const bratuOde = (_x, y, yo, _p, out, oo) => { out[oo] = y[yo + 1]; out[oo + 1] = -Math.exp(y[yo]); };
  const bratuBc = (ya, yao, yb, ybo, _p, out, oo) => { out[oo] = ya[yao]; out[oo + 1] = yb[ybo]; };
  const mathieuOde = (x, y, yo, p, out, oo) => { out[oo] = y[yo + 1]; out[oo + 1] = -(p[0] - 10.0 * Math.cos(2.0 * x)) * y[yo]; };
  const mathieuBc = (ya, yao, yb, ybo, _p, out, oo) => { out[oo] = ya[yao + 1]; out[oo + 1] = yb[ybo + 1]; out[oo + 2] = ya[yao] - 1.0; };
  const blasiusOde = (_x, y, yo, _p, out, oo) => { out[oo] = y[yo + 1]; out[oo + 1] = y[yo + 2]; out[oo + 2] = -0.5 * y[yo] * y[yo + 2]; };
  const blasiusBc = (ya, yao, yb, ybo, _p, out, oo) => { out[oo] = ya[yao]; out[oo + 1] = ya[yao + 1]; out[oo + 2] = yb[ybo + 1] - 1.0; };
  // Warm up V8 TurboFan JIT before timing
  for (let w = 0; w < 2; w++) {
    bvpSolve(bratuOde, bratuBc, xb, yb, empty, 2, 0, 1.0e-6, 15000);
    bvpSolve(mathieuOde, mathieuBc, xm, ym, pm, 2, 1, 1.0e-6, 15000);
    bvpSolve(blasiusOde, blasiusBc, xbl, ybl, empty, 3, 0, 1.0e-6, 15000);
  }
  let s1, s2, s3;
  const t0 = process.hrtime.bigint();
  for (let r = 0; r < 20; r++) {
    s1 = bvpSolve(bratuOde, bratuBc, xb, yb, empty, 2, 0, 1.0e-6, 15000);
    s2 = bvpSolve(mathieuOde, mathieuBc, xm, ym, pm, 2, 1, 1.0e-6, 15000);
    s3 = bvpSolve(blasiusOde, blasiusBc, xbl, ybl, empty, 3, 0, 1.0e-6, 15000);
  }
  const ns = process.hrtime.bigint() - t0;
  const e1a = new Float64Array(2), e1b = new Float64Array(2), e2 = new Float64Array(2), e3a = new Float64Array(3), e3b = new Float64Array(3);
  hermiteEvalPoint(s1.x, s1.y, s1.f, s1.x.length, 2, 0.5, e1a, 0);
  hermiteEvalPoint(s1.x, s1.y, s1.f, s1.x.length, 2, 0.0, e1b, 0);
  hermiteEvalPoint(s2.x, s2.y, s2.f, s2.x.length, 2, PI_VAL, e2, 0);
  hermiteEvalPoint(s3.x, s3.y, s3.f, s3.x.length, 3, 0.0, e3a, 0);
  hermiteEvalPoint(s3.x, s3.y, s3.f, s3.x.length, 3, 12.0, e3b, 0);
  const vals = new Float64Array([e1a[0], e1b[1], s2.p[0], e2[0], e3a[2], e3b[0]]);
  console.log(`CHECK ${digestVec(vals, 6)} ${s1.x.length + s2.x.length + s3.x.length} ${ns}`);
} else if (work === "layer") {
  const xl = linspace(-1.0, 1.0, 21), yl = new Float64Array(42), empty = new Float64Array(0);
  for (let i = 0; i < 21; i++) {
    yl[2 * i] = Math.cos(PI_VAL * xl[i]) + xl[i];
    yl[2 * i + 1] = -PI_VAL * Math.sin(PI_VAL * xl[i]) + 1.0;
  }
  const layerOde = (x, y, yo, _p, out, oo) => {
    const eps = 1.0e-3;
    const rhs = -eps * PI_VAL * PI_VAL * Math.cos(PI_VAL * x) - PI_VAL * x * Math.sin(PI_VAL * x);
    out[oo] = y[yo + 1];
    out[oo + 1] = (rhs - x * y[yo + 1]) / eps;
  };
  const layerBc = (ya, yao, yb, ybo, _p, out, oo) => { out[oo] = ya[yao] + 2.0; out[oo + 1] = yb[ybo]; };
  for (let w = 0; w < 2; w++) bvpSolve(layerOde, layerBc, xl, yl, empty, 2, 0, 1.0e-8, 15000);
  const t0 = process.hrtime.bigint();
  const s = bvpSolve(layerOde, layerBc, xl, yl, empty, 2, 0, 1.0e-8, 15000);
  const ns = process.hrtime.bigint() - t0;
  const xqs = [-0.5, -0.05, -0.02, 0.0, 0.02, 0.05, 0.5];
  const ys = new Float64Array(14);
  for (let i = 0; i < 7; i++) hermiteEvalPoint(s.x, s.y, s.f, s.x.length, 2, xqs[i], ys, 2 * i);
  console.log(`CHECK ${digestVec(ys, 14)} ${s.x.length} ${ns}`);
} else if (work === "abd50") {
  const m = 500, n = 4, k = 2, nk = 6, dim = (m + 1) * n + k;
  const a = new Float64Array(m * n * n), b = new Float64Array(m * n * n), c = new Float64Array(m * n * k);
  const ga = new Float64Array(nk * n), gb = new Float64Array(nk * n), gp = new Float64Array(nk * k);
  const rhs = new Float64Array(dim), z = new Float64Array(dim);
  let s = 12345;
  s = fillRand(a, m * n * n, s); s = fillRand(b, m * n * n, s); s = fillRand(c, m * n * k, s);
  s = fillRand(ga, nk * n, s); s = fillRand(gb, nk * n, s); s = fillRand(gp, nk * k, s);
  fillRand(rhs, dim, s);
  for (let i = 0; i < m; i++) {
    for (let r = 0; r < n; r++) {
      a[i * n * n + r * n + r] -= 4.0;
      b[i * n * n + r * n + r] += 4.0;
    }
  }
  for (let w = 0; w < 3; w++) { const fac = abdFactor(a, b, c, ga, gb, gp, m, n, k); abdSolve(fac, rhs, z); }
  const t0 = process.hrtime.bigint();
  for (let rep = 0; rep < 50; rep++) {
    const fac = abdFactor(a, b, c, ga, gb, gp, m, n, k);
    abdSolve(fac, rhs, z);
  }
  const ns = process.hrtime.bigint() - t0;
  console.log(`CHECK ${digestVec(z, dim)} 50 ${ns}`);
}
