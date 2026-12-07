"use strict";
// Node V8 arm for the 6-language SDP benchmark (identical contiguous Float64Array algorithms).

const SDP_EPS = 2.220446049250313e-16;
const SQRT2 = 1.4142135623730951;
const INV_SQRT2 = 0.7071067811865475;

function mixVal(h, x, scale) {
  const v = scale * x;
  const q = Math.trunc(v + (v < 0.0 ? -0.5 : 0.5));
  return Number((BigInt(h) * 65599n + BigInt(q)) & 2147483647n);
}

function dotN(a, aoff, b, boff, n) {
  let s = 0.0;
  for (let i = 0; i < n; i++) s += a[aoff + i] * b[boff + i];
  return s;
}

function norm2N(a, n) {
  return Math.sqrt(dotN(a, 0, a, 0, n));
}

function normInfN(a, n) {
  let m = 0.0;
  for (let i = 0; i < n; i++) {
    const v = Math.abs(a[i]);
    if (v > m) m = v;
  }
  return m;
}

function hypotSafe(a, b) {
  const aa = Math.abs(a), bb = Math.abs(b);
  const hi = aa > bb ? aa : bb;
  const lo = aa > bb ? bb : aa;
  if (hi === 0.0) return 0.0;
  const r = lo / hi;
  return hi * Math.sqrt(1.0 + r * r);
}

function clamp(x, lo, hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

function symMat(n, seed) {
  const dst = new Float64Array(n * n);
  const bigSeed = BigInt(seed);
  for (let i = 0; i < n; i++) {
    for (let j = i; j < n; j++) {
      const k = BigInt(i) * 131n + BigInt(j) * 17n + bigSeed;
      const h = Number(((k ^ (k >> 7n)) * 2654435761n) & 2147483647n);
      const v = (h % 20001) / 10000.0 - 1.0;
      if (i === j) dst[i * n + i] = 2.0 * v;
      else { dst[i * n + j] = v; dst[j * n + i] = v; }
    }
  }
  return dst;
}

function svec(mat, n) {
  const out = new Float64Array((n * (n + 1)) >> 1);
  let k = 0;
  for (let i = 0; i < n; i++) {
    out[k++] = mat[i * n + i];
    for (let j = i + 1; j < n; j++) {
      out[k++] = SQRT2 * 0.5 * (mat[i * n + j] + mat[j * n + i]);
    }
  }
  return out;
}

function smat(v, out, n) {
  let k = 0;
  for (let i = 0; i < n; i++) {
    out[i * n + i] = v[k++];
    for (let j = i + 1; j < n; j++) {
      const val = INV_SQRT2 * v[k++];
      out[i * n + j] = val;
      out[j * n + i] = val;
    }
  }
}

function symEigQT(mat, moff, d, qt, n) {
  const nn = n * n;
  const z = new Float64Array(nn);
  const e = new Float64Array(n);
  const hs = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    z[i * n + i] = mat[moff + i * n + i];
    for (let j = i + 1; j < n; j++) {
      const avg = 0.5 * (mat[moff + i * n + j] + mat[moff + j * n + i]);
      z[i * n + j] = avg;
      z[j * n + i] = avg;
    }
  }
  for (let i = n - 1; i >= 1; i--) {
    const l = i - 1;
    const ibase = i * n;
    if (l === 0) { e[1] = z[n]; hs[1] = 0.0; continue; }
    let sc = 0.0;
    for (let k = 0; k <= l; k++) sc += Math.abs(z[ibase + k]);
    if (!(sc > 1e-300)) { e[i] = 0.0; hs[i] = 0.0; continue; }
    let h0 = 0.0;
    for (let k = 0; k <= l; k++) {
      const v = z[ibase + k] / sc;
      z[ibase + k] = v;
      h0 += v * v;
    }
    const f = z[ibase + l];
    const g = f < 0.0 ? Math.sqrt(h0) : -Math.sqrt(h0);
    e[i] = sc * g;
    const h = h0 - f * g;
    z[ibase + l] = f - g;
    for (let k = 0; k <= l; k++) e[k] = 0.0;
    for (let j = 0; j <= l; j++) {
      const jbase = j * n;
      const uj = z[ibase + j];
      let s = z[jbase + j] * uj;
      for (let k = 0; k < j; k++) {
        const ajk = z[jbase + k];
        s += ajk * z[ibase + k];
        e[k] += ajk * uj;
      }
      e[j] += s;
    }
    const invH = 1.0 / h;
    let fdot = 0.0;
    for (let k = 0; k <= l; k++) {
      e[k] *= invH;
      fdot += z[ibase + k] * e[k];
    }
    const hh = fdot / (2.0 * h);
    for (let k = 0; k <= l; k++) e[k] -= hh * z[ibase + k];
    for (let j = 0; j <= l; j++) {
      const jbase = j * n;
      const fj = z[ibase + j], gj = e[j];
      for (let k = 0; k <= j; k++) {
        z[jbase + k] -= fj * e[k] + gj * z[ibase + k];
      }
    }
    hs[i] = h;
  }
  for (let k = 0; k < n; k++) d[k] = z[k * n + k];
  for (let k = 0; k < n - 1; k++) e[k] = e[k + 1];
  e[n - 1] = 0.0;
  qt.fill(0.0);
  for (let i = 0; i < n; i++) qt[i * n + i] = 1.0;
  for (let i = 2; i < n; i++) {
    if (hs[i] === 0.0) continue;
    const invH = 1.0 / hs[i];
    const ibase = i * n;
    for (let j = 0; j < i; j++) {
      const jbase = j * n;
      let g = 0.0;
      for (let k = 0; k < i; k++) g += qt[jbase + k] * z[ibase + k];
      const fac = g * invH;
      for (let k = 0; k < i; k++) qt[jbase + k] -= fac * z[ibase + k];
    }
  }
  for (let l = 0; l < n; l++) {
    for (let iter = 0; iter < 80; iter++) {
      let m = l;
      while (m < n - 1) {
        const dd = Math.abs(d[m]) + Math.abs(d[m + 1]);
        if (Math.abs(e[m]) <= SDP_EPS * dd) break;
        m++;
      }
      if (m === l) break;
      const g0 = (d[l + 1] - d[l]) / (2.0 * e[l]);
      const r0 = hypotSafe(g0, 1.0);
      let g = d[m] - d[l] + e[l] / (g0 + (g0 < 0.0 ? -r0 : r0));
      let s = 1.0, c = 1.0, p = 0.0;
      let broke = false;
      for (let i = m - 1; i >= l; i--) {
        const f = s * e[i];
        const b = c * e[i];
        const r = hypotSafe(f, g);
        e[i + 1] = r;
        if (r === 0.0) {
          d[i + 1] -= p;
          e[m] = 0.0;
          broke = true;
          break;
        }
        s = f / r;
        c = g / r;
        const g1 = d[i + 1] - p;
        const r2 = (d[i] - g1) * s + 2.0 * c * b;
        p = s * r2;
        d[i + 1] = g1 + p;
        g = c * r2 - b;
        const b0 = i * n, b1 = (i + 1) * n;
        for (let k = 0; k < n; k++) {
          const q0 = qt[b0 + k], q1 = qt[b1 + k];
          qt[b0 + k] = c * q0 - s * q1;
          qt[b1 + k] = s * q0 + c * q1;
        }
      }
      if (!broke) {
        d[l] -= p;
        e[l] = g;
        e[m] = 0.0;
      }
    }
  }
  for (let i = 0; i < n - 1; i++) {
    let best = i;
    for (let j = i + 1; j < n; j++) if (d[j] < d[best]) best = j;
    if (best !== i) {
      const td = d[i]; d[i] = d[best]; d[best] = td;
      const b0 = i * n, b1 = best * n;
      for (let k = 0; k < n; k++) {
        const t = qt[b0 + k]; qt[b0 + k] = qt[b1 + k]; qt[b1 + k] = t;
      }
    }
  }
}

function projectPsdMat(mat, moff, pos, n) {
  const nn = n * n;
  const d = new Float64Array(n);
  const qt = new Float64Array(nn);
  symEigQT(mat, moff, d, qt, n);
  let npos = 0;
  for (let r = 0; r < n; r++) if (d[r] > 0.0) npos++;
  if (npos === 0) {
    pos.fill(0.0);
  } else if (npos === n) {
    for (let k = 0; k < nn; k++) pos[k] = mat[moff + k];
  } else if (npos * 2 <= n) {
    pos.fill(0.0);
    for (let r = 0; r < n; r++) {
      if (d[r] <= 0.0) continue;
      const rbase = r * n;
      for (let i = 0; i < n; i++) {
        const w = d[r] * qt[rbase + i];
        const ibase = i * n;
        for (let j = i; j < n; j++) pos[ibase + j] += w * qt[rbase + j];
      }
    }
    for (let i = 0; i < n; i++)
      for (let j = i + 1; j < n; j++) pos[j * n + i] = pos[i * n + j];
  } else {
    for (let k = 0; k < nn; k++) pos[k] = mat[moff + k];
    for (let r = 0; r < n; r++) {
      if (d[r] >= 0.0) continue;
      const lam = -d[r];
      const rbase = r * n;
      for (let i = 0; i < n; i++) {
        const w = lam * qt[rbase + i];
        const ibase = i * n;
        for (let j = i; j < n; j++) pos[ibase + j] += w * qt[rbase + j];
      }
    }
    for (let i = 0; i < n; i++)
      for (let j = i + 1; j < n; j++) pos[j * n + i] = pos[i * n + j];
  }
}

function projectPsdSvec(v, voff, out, n, matBuf, dBuf, qtBuf) {
  const p = (n * (n + 1)) >> 1;
  let k0 = 0;
  for (let i = 0; i < n; i++) {
    matBuf[i * n + i] = v[voff + k0++];
    for (let j = i + 1; j < n; j++) {
      const val = INV_SQRT2 * v[voff + k0++];
      matBuf[i * n + j] = val;
      matBuf[j * n + i] = val;
    }
  }
  symEigQT(matBuf, 0, dBuf, qtBuf, n);
  let npos = 0;
  for (let r = 0; r < n; r++) if (dBuf[r] > 0.0) npos++;
  if (npos === 0) {
    out.fill(0.0);
  } else if (npos === n) {
    for (let k = 0; k < p; k++) out[k] = v[voff + k];
  } else if (npos * 2 <= n) {
    out.fill(0.0);
    for (let r = 0; r < n; r++) {
      if (dBuf[r] <= 0.0) continue;
      const rbase = r * n;
      let k = 0;
      for (let i = 0; i < n; i++) {
        const w = dBuf[r] * qtBuf[rbase + i];
        const w2 = SQRT2 * w;
        out[k++] += w * qtBuf[rbase + i];
        for (let j = i + 1; j < n; j++) out[k++] += w2 * qtBuf[rbase + j];
      }
    }
  } else {
    for (let k = 0; k < p; k++) out[k] = v[voff + k];
    for (let r = 0; r < n; r++) {
      if (dBuf[r] >= 0.0) continue;
      const lam = -dBuf[r];
      const rbase = r * n;
      let k = 0;
      for (let i = 0; i < n; i++) {
        const w = lam * qtBuf[rbase + i];
        const w2 = SQRT2 * w;
        out[k++] += w * qtBuf[rbase + i];
        for (let j = i + 1; j < n; j++) out[k++] += w2 * qtBuf[rbase + j];
      }
    }
  }
}

function cholFactor(a, l, n) {
  l.fill(0.0);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < i; j++) {
      let s = a[i * n + j];
      for (let k = 0; k < j; k++) s -= l[i * n + k] * l[j * n + k];
      l[i * n + j] = s / l[j * n + j];
    }
    let d = a[i * n + i];
    for (let k = 0; k < i; k++) d -= l[i * n + k] * l[i * n + k];
    if (!(d > 0.0)) return false;
    l[i * n + i] = Math.sqrt(d);
  }
  return true;
}

function cholSolve(l, rhs, x, n) {
  for (let i = 0; i < n; i++) x[i] = rhs[i];
  for (let i = 0; i < n; i++) {
    let s = x[i];
    for (let k = 0; k < i; k++) s -= l[i * n + k] * x[k];
    x[i] = s / l[i * n + i];
  }
  for (let i = n - 1; i >= 0; i--) {
    let s = x[i];
    for (let k = i + 1; k < n; k++) s -= l[k * n + i] * x[k];
    x[i] = s / l[i * n + i];
  }
}

function cholInv(l, inv, n) {
  const ej = new Float64Array(n);
  const col = new Float64Array(n);
  for (let j = 0; j < n; j++) {
    ej.fill(0.0);
    ej[j] = 1.0;
    cholSolve(l, ej, col, n);
    for (let i = 0; i < n; i++) inv[i * n + j] = col[i];
  }
}

function solveLMat(l, b, boff, y, n) {
  const nn = n * n;
  for (let k = 0; k < nn; k++) y[k] = b[boff + k];
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < i; k++) {
      const lik = l[i * n + k];
      if (lik === 0.0) continue;
      for (let j = 0; j < n; j++) y[i * n + j] -= lik * y[k * n + j];
    }
    const invd = 1.0 / l[i * n + i];
    for (let j = 0; j < n; j++) y[i * n + j] *= invd;
  }
}

function stepMaxCong(l, dm, n) {
  const nn = n * n;
  const y = new Float64Array(nn);
  const yt = new Float64Array(nn);
  const g = new Float64Array(nn);
  const d = new Float64Array(n);
  const qt = new Float64Array(nn);
  solveLMat(l, dm, 0, y, n);
  for (let i = 0; i < n; i++)
    for (let j = 0; j < n; j++) yt[j * n + i] = y[i * n + j];
  solveLMat(l, yt, 0, g, n);
  symEigQT(g, 0, d, qt, n);
  if (d[0] < 0.0) return Math.min(1.0, -1.0 / d[0]);
  return 1.0;
}

function matmulSymR(a, bsym, dst, n) {
  for (let i = 0; i < n; i++) {
    const ib = i * n;
    for (let j = 0; j < n; j++) {
      dst[ib + j] = dotN(a, ib, bsym, j * n, n);
    }
  }
}

function runAdmm48(pr) {
  const { n, m, p, rptr, cols, vals, cSv, bVec } = pr;
  const nnz = vals.length;
  const aEq = new Float64Array(vals);
  const dRow = new Float64Array(m).fill(1.0);
  let eCone = 1.0;
  for (let sw = 0; sw < 5; sw++) {
    for (let i = 0; i < m; i++) {
      let ss = 0.0;
      for (let k = rptr[i]; k < rptr[i + 1]; k++) ss += aEq[k] * aEq[k];
      const rn = Math.sqrt(ss);
      if (rn > 1e-8) {
        const sc = clamp(1.0 / Math.sqrt(rn), 1e-4, 1e4);
        for (let k = rptr[i]; k < rptr[i + 1]; k++) aEq[k] *= sc;
        dRow[i] *= sc;
      }
    }
    const crms = norm2N(aEq, nnz) / Math.sqrt(p);
    if (crms > 1e-8) {
      const es = clamp(1.0 / Math.sqrt(crms), 1e-4, 1e4);
      for (let k = 0; k < nnz; k++) aEq[k] *= es;
      eCone *= es;
    }
  }
  const bEq = new Float64Array(m);
  for (let i = 0; i < m; i++) bEq[i] = dRow[i] * bVec[i];
  const nb = norm2N(bEq, m);
  const sigB = nb > 1e-8 ? clamp(1.0 / nb, 1e-4, 1e4) : 1.0;
  for (let i = 0; i < m; i++) bEq[i] *= sigB;
  const cEq = new Float64Array(p);
  for (let i = 0; i < p; i++) cEq[i] = cSv[i] * eCone;
  const nc = norm2N(cEq, p);
  const sigC = nc > 1e-8 ? clamp(1.0 / nc, 1e-4, 1e4) : 1.0;
  for (let i = 0; i < p; i++) cEq[i] *= sigC;

  const kmat = new Float64Array(m * m);
  for (let i = 0; i < m; i++) {
    for (let j = i; j < m; j++) {
      let ka = rptr[i], ha = rptr[i + 1];
      let kb = rptr[j], hb = rptr[j + 1];
      let s = 0.0;
      while (ka < ha && kb < hb) {
        const ca = cols[ka], cb = cols[kb];
        if (ca === cb) { s += aEq[ka] * aEq[kb]; ka++; kb++; }
        else if (ca < cb) ka++;
        else kb++;
      }
      if (i === j) kmat[i * m + i] = 1.0 + s;
      else { kmat[i * m + j] = s; kmat[j * m + i] = s; }
    }
  }
  const lk = new Float64Array(m * m);
  cholFactor(kmat, lk, m);

  const gy = new Float64Array(m);
  const gx = new Float64Array(cEq);
  const rhsY = new Float64Array(m);
  for (let i = 0; i < m; i++) {
    let d = 0.0;
    for (let k = rptr[i]; k < rptr[i + 1]; k++) d += aEq[k] * cEq[cols[k]];
    rhsY[i] = -bEq[i] - d;
  }
  cholSolve(lk, rhsY, gy, m);
  for (let i = 0; i < m; i++) {
    const yi = gy[i];
    for (let k = rptr[i]; k < rptr[i + 1]; k++) gx[cols[k]] += yi * aEq[k];
  }
  const gam = 1.0 - dotN(bEq, 0, gy, 0, m) + dotN(cEq, 0, gx, 0, p);
  const bnorm = normInfN(bVec, m);
  const cnorm = norm2N(cSv, p);

  const nv = m + p + 1;
  const z = new Float64Array(nv);
  z[m + p] = 1.0;
  const zPrev = new Float64Array(z);
  const gPrev = new Float64Array(nv);
  const tzSafe = new Float64Array(z);
  let gnSafe = 1.0;
  const tz = new Float64Array(nv);
  const g = new Float64Array(nv);
  const x = new Float64Array(p);
  const s = new Float64Array(p);
  const wx = new Float64Array(p);
  const qy = new Float64Array(m);
  const qx = new Float64Array(p);
  const matBuf = new Float64Array(n * n);
  const dBuf = new Float64Array(n);
  const qtBuf = new Float64Array(n * n);
  let dzH = [];
  let dgH = [];
  let triedAA = false;

  for (let it = 0; it <= 5000; it++) {
    const zt = z[m + p];
    projectPsdSvec(z, m, x, n, matBuf, dBuf, qtBuf);
    for (let i = 0; i < p; i++) { s[i] = x[i] - z[m + i]; wx[i] = x[i] + s[i]; }
    const tau = zt > 0.0 ? zt : 0.0;
    const kap = tau - zt;
    for (let i = 0; i < m; i++) {
      let d = 0.0;
      for (let k = rptr[i]; k < rptr[i + 1]; k++) d += aEq[k] * wx[cols[k]];
      rhsY[i] = z[i] - d;
    }
    cholSolve(lk, rhsY, qy, m);
    qx.set(wx);
    for (let i = 0; i < m; i++) {
      const yi = qy[i];
      for (let k = rptr[i]; k < rptr[i + 1]; k++) qx[cols[k]] += yi * aEq[k];
    }
    const tt = (tau + kap - dotN(bEq, 0, qy, 0, m) + dotN(cEq, 0, qx, 0, p)) / gam;
    for (let i = 0; i < m; i++) tz[i] = 1.5 * (qy[i] - tt * gy[i]) - 0.5 * z[i];
    for (let i = 0; i < p; i++) tz[m + i] = z[m + i] + 1.5 * ((qx[i] - tt * gx[i]) - x[i]);
    tz[m + p] = zt + 1.5 * (tt - tau);
    for (let i = 0; i < nv; i++) g[i] = tz[i] - z[i];
    const gn = norm2N(g, nv);
    if (triedAA && gn > 1.2 * gnSafe) {
      z.set(tzSafe);
      dzH = [];
      dgH = [];
      triedAA = false;
      it--;
      continue;
    }
    if (it === 5000 || (it > 0 && it % 25 === 0)) {
      if (tau > 1e-6 * Math.max(1.0, kap)) {
        const sx = eCone / (sigB * tau);
        const sy = 1.0 / (sigC * tau);
        const ss = 1.0 / (sigC * eCone * tau);
        let rpMax = 0.0;
        for (let i = 0; i < m; i++) {
          let d = 0.0;
          for (let k = rptr[i]; k < rptr[i + 1]; k++) d += vals[k] * (x[cols[k]] * sx);
          const r = Math.abs(d - bVec[i]);
          if (r > rpMax) rpMax = r;
        }
        for (let i = 0; i < p; i++) qx[i] = s[i] * ss - cSv[i];
        for (let i = 0; i < m; i++) {
          const yi = dRow[i] * z[i] * sy;
          for (let k = rptr[i]; k < rptr[i + 1]; k++) qx[cols[k]] += yi * vals[k];
        }
        const relP = rpMax / (1.0 + bnorm);
        const relD = norm2N(qx, p) / (1.0 + cnorm);
        const pobj = dotN(cSv, 0, x, 0, p) * sx;
        let dobj = 0.0, ysum = 0.0;
        for (let i = 0; i < m; i++) {
          const yi = dRow[i] * z[i] * sy;
          dobj += bVec[i] * yi;
          ysum += yi;
        }
        const relG = Math.abs(pobj - dobj) / (1.0 + Math.abs(pobj) + Math.abs(dobj));
        if (relP <= 1e-6 && relD <= 1e-6 && relG <= 1e-6) {
          let trX = 0.0, idx = 0;
          for (let i = 0; i < n; i++) { trX += x[idx] * sx; idx += n - i; }
          let h = mixVal(19, pobj, 1e3);
          h = mixVal(h, dobj, 1e3);
          h = mixVal(h, trX, 1e3);
          return mixVal(h, ysum, 1e3);
        }
      }
    }
    if (it > 0) {
      const dz = new Float64Array(nv);
      const dg = new Float64Array(nv);
      for (let i = 0; i < nv; i++) { dz[i] = z[i] - zPrev[i]; dg[i] = g[i] - gPrev[i]; }
      dzH.unshift(dz);
      dgH.unshift(dg);
      if (dzH.length > 8) { dzH.pop(); dgH.pop(); }
    }
    zPrev.set(z);
    gPrev.set(g);
    tzSafe.set(tz);
    gnSafe = gn;
    triedAA = false;
    const hk = dgH.length;
    if (hk > 0) {
      const gm = new Float64Array(hk * hk);
      const gl = new Float64Array(hk * hk);
      const rhsAA = new Float64Array(hk);
      const gamAA = new Float64Array(hk);
      let tr = 0.0;
      for (let i = 0; i < hk; i++) {
        rhsAA[i] = dotN(dgH[i], 0, g, 0, nv);
        for (let j = i; j < hk; j++) {
          const d = dotN(dgH[i], 0, dgH[j], 0, nv);
          gm[i * hk + j] = d;
          gm[j * hk + i] = d;
        }
        tr += gm[i * hk + i];
      }
      const reg = 1e-12 * (tr + 1e-16);
      for (let i = 0; i < hk; i++) gm[i * hk + i] += reg;
      if (cholFactor(gm, gl, hk)) {
        cholSolve(gl, rhsAA, gamAA, hk);
        z.set(tz);
        for (let j = 0; j < hk; j++) {
          const gj = gamAA[j];
          const dzj = dzH[j], dgj = dgH[j];
          for (let i = 0; i < nv; i++) z[i] -= gj * (dzj[i] + dgj[i]);
        }
        triedAA = true;
      } else {
        z.set(tz);
        dzH = [];
        dgH = [];
      }
    } else {
      z.set(tz);
    }
    const unorm = norm2N(z, nv);
    if (unorm > 1e3 || (unorm > 0.0 && unorm < 1e-3)) {
      const scU = 10.0 / unorm;
      for (let i = 0; i < nv; i++) { z[i] *= scU; zPrev[i] *= scU; gPrev[i] *= scU; tzSafe[i] *= scU; }
      gnSafe *= scU;
      for (let j = 0; j < dzH.length; j++) {
        for (let i = 0; i < nv; i++) { dzH[j][i] *= scU; dgH[j][i] *= scU; }
      }
    }
  }
  return 0;
}

function runIpm20(cMat, amats, bVec, n, m) {
  const nn = n * n;
  const bnorm = normInfN(bVec, m);
  const cnorm = norm2N(cMat, nn);
  let amax = 0.0, bp0 = 1.0;
  for (let i = 0; i < m; i++) {
    const an = Math.sqrt(dotN(amats, i * nn, amats, i * nn, nn));
    if (an > amax) amax = an;
    const rat = (1.0 + Math.abs(bVec[i])) / (1.0 + an);
    if (rat > bp0) bp0 = rat;
  }
  const bp = Math.max(1.0, Math.sqrt(n) * bp0);
  const bd = Math.max(1.0, Math.max(cnorm, amax));
  const x = new Float64Array(nn);
  const s = new Float64Array(nn);
  const y = new Float64Array(m);
  for (let i = 0; i < n; i++) { x[i * n + i] = bp; s[i * n + i] = bd; }

  const rp = new Float64Array(m);
  const rd = new Float64Array(nn);
  const lx = new Float64Array(nn);
  const lxt = new Float64Array(nn);
  const ls = new Float64Array(nn);
  const sinv = new Float64Array(nn);
  const bmats = new Float64Array(m * nn);
  const tj = new Float64Array(nn);
  const mmat = new Float64Array(m * m);
  const lm = new Float64Array(m * m);
  const xrd = new Float64Array(nn);
  const tmp = new Float64Array(nn);
  const wbuf = new Float64Array(nn);
  const hvec = new Float64Array(m);
  const dyA = new Float64Array(m);
  const dsA = new Float64Array(nn);
  const dxA = new Float64Array(nn);
  const dxds = new Float64Array(nn);
  const dy = new Float64Array(m);
  const ds = new Float64Array(nn);
  const dx = new Float64Array(nn);

  for (let it = 0; it <= 80; it++) {
    for (let i = 0; i < m; i++) rp[i] = bVec[i] - dotN(amats, i * nn, x, 0, nn);
    for (let k = 0; k < nn; k++) rd[k] = cMat[k] - s[k];
    for (let i = 0; i < m; i++) {
      const yi = y[i];
      if (yi === 0.0) continue;
      const off = i * nn;
      for (let k = 0; k < nn; k++) rd[k] -= yi * amats[off + k];
    }
    const pobj = dotN(cMat, 0, x, 0, nn);
    const dobj = dotN(bVec, 0, y, 0, m);
    const comp = dotN(x, 0, s, 0, nn);
    const mu = (comp > 0.0 ? comp : 0.0) / n;
    const relP = normInfN(rp, m) / (1.0 + bnorm);
    const relD = norm2N(rd, nn) / (1.0 + cnorm);
    const objSc = Math.max(1.0, 0.05 * (Math.abs(pobj) + Math.abs(dobj)));
    const relG = Math.abs(pobj - dobj) / objSc;
    const relC = Math.abs(comp) / objSc;
    if (relP <= 1e-10 && relD <= 1e-10 && relG <= 1e-10 && relC <= 2e-10) {
      let h = mixVal(19, pobj, 1e8);
      h = mixVal(h, dobj, 1e8);
      for (let i = 0; i < m; i++) h = mixVal(h, y[i], 1e4);
      for (let i = 0; i < n; i++) h = mixVal(h, x[i * n + i], 1e4);
      return h;
    }
    cholFactor(x, lx, n);
    cholFactor(s, ls, n);
    cholInv(ls, sinv, n);
    for (let i = 0; i < n; i++)
      for (let j = 0; j < n; j++) lxt[j * n + i] = lx[i * n + j];
    for (let j = 0; j < m; j++) {
      solveLMat(ls, amats, j * nn, tj, n);
      const boff = j * nn;
      for (let r = 0; r < n; r++) {
        for (let c = 0; c < n; c++) {
          let acc = 0.0;
          for (let k = c; k < n; k++) acc += tj[r * n + k] * lxt[c * n + k];
          bmats[boff + r * n + c] = acc;
        }
      }
    }
    for (let i = 0; i < m; i++) {
      for (let j = i; j < m; j++) {
        const d = dotN(bmats, i * nn, bmats, j * nn, nn);
        mmat[i * m + j] = d;
        mmat[j * m + i] = d;
      }
    }
    cholFactor(mmat, lm, m);

    matmulSymR(x, rd, xrd, n);
    matmulSymR(xrd, sinv, tmp, n);
    for (let k = 0; k < nn; k++) wbuf[k] = -x[k] - tmp[k];
    for (let i = 0; i < m; i++) hvec[i] = rp[i] - dotN(amats, i * nn, wbuf, 0, nn);
    cholSolve(lm, hvec, dyA, m);
    dsA.set(rd);
    for (let i = 0; i < m; i++) {
      const off = i * nn, yi = dyA[i];
      for (let k = 0; k < nn; k++) dsA[k] -= yi * amats[off + k];
    }
    matmulSymR(x, dsA, wbuf, n);
    matmulSymR(wbuf, sinv, tmp, n);
    for (let k = 0; k < nn; k++) wbuf[k] = -x[k] - tmp[k];
    for (let i = 0; i < n; i++) {
      dxA[i * n + i] = wbuf[i * n + i];
      for (let j = i + 1; j < n; j++) {
        const avg = 0.5 * (wbuf[i * n + j] + wbuf[j * n + i]);
        dxA[i * n + j] = avg; dxA[j * n + i] = avg;
      }
    }
    const apA = stepMaxCong(lx, dxA, n);
    const adA = stepMaxCong(ls, dsA, n);
    let muA = 0.0;
    for (let k = 0; k < nn; k++) muA += (x[k] + apA * dxA[k]) * (s[k] + adA * dsA[k]);
    muA = (muA > 0.0 ? muA : 0.0) / n;
    const rat = mu > 0.0 ? Math.min(1.0, muA / mu) : 0.0;
    const sig0 = Math.min(0.8, rat * rat * rat);
    const amin = Math.min(apA, adA);
    const sigma = amin < 0.1 ? Math.max(sig0, 0.25) : sig0;
    const eta = amin < 0.1 ? apA * adA : 1.0;

    matmulSymR(dxA, dsA, dxds, n);
    for (let k = 0; k < nn; k++) wbuf[k] = xrd[k] + eta * dxds[k];
    matmulSymR(wbuf, sinv, tmp, n);
    const smu = sigma * mu;
    for (let k = 0; k < nn; k++) wbuf[k] = smu * sinv[k] - x[k] - tmp[k];
    for (let i = 0; i < m; i++) hvec[i] = rp[i] - dotN(amats, i * nn, wbuf, 0, nn);
    cholSolve(lm, hvec, dy, m);
    ds.set(rd);
    for (let i = 0; i < m; i++) {
      const off = i * nn, yi = dy[i];
      for (let k = 0; k < nn; k++) ds[k] -= yi * amats[off + k];
    }
    matmulSymR(x, ds, wbuf, n);
    for (let k = 0; k < nn; k++) wbuf[k] += eta * dxds[k];
    matmulSymR(wbuf, sinv, tmp, n);
    for (let k = 0; k < nn; k++) wbuf[k] = smu * sinv[k] - x[k] - tmp[k];
    for (let i = 0; i < n; i++) {
      dx[i * n + i] = wbuf[i * n + i];
      for (let j = i + 1; j < n; j++) {
        const avg = 0.5 * (wbuf[i * n + j] + wbuf[j * n + i]);
        dx[i * n + j] = avg; dx[j * n + i] = avg;
      }
    }
    const apM = stepMaxCong(lx, dx, n);
    const adM = stepMaxCong(ls, ds, n);
    const gam = Math.min(apM, adM) > 0.5 ? 0.99 : 0.98;
    const ap = Math.min(1.0, gam * apM);
    const ad = Math.min(1.0, gam * adM);
    for (let k = 0; k < nn; k++) { x[k] += ap * dx[k]; s[k] += ad * ds[k]; }
    for (let i = 0; i < m; i++) y[i] += ad * dy[i];
  }
  return 0;
}

function runPsdBatch(mats, cnt, n) {
  const nn = n * n;
  const pos = new Float64Array(nn);
  let h = 19;
  for (let b = 0; b < cnt; b++) {
    projectPsdMat(mats, b * nn, pos, n);
    let tr = 0.0;
    for (let i = 0; i < n; i++) tr += pos[i * n + i];
    const fn = norm2N(pos, nn);
    h = mixVal(mixVal(h, tr, 1e6), fn, 1e6);
  }
  return h;
}

function main() {
  const args = process.argv.slice(2);
  if (args.length !== 3) process.exit(2);
  const job = args[0];
  const reps = parseInt(args[1], 10);
  const warm = parseInt(args[2], 10);
  if (!(reps > 0) || !(warm >= 0)) process.exit(2);

  const n48 = 48;
  const c48 = new Float64Array(n48 * n48);
  for (let i = 0; i < n48; i++) {
    const v1 = (i + 1) % n48, v2 = (i + 3) % n48;
    let v3 = (i * 7 + 17) % n48;
    if (v3 === i) v3 = (i + 2) % n48;
    const ws = [1.0 + 0.25 * ((i + 17) % 5), 0.5 + 0.3 * ((i * 3 + 1) % 7), 0.75 + 0.2 * ((i * 5 + 2) % 6)];
    const vs = [v1, v2, v3];
    for (let e = 0; e < 3; e++) {
      const q = 0.25 * ws[e], v = vs[e];
      c48[i * n48 + i] -= q;
      c48[v * n48 + v] -= q;
      c48[i * n48 + v] += q;
      c48[v * n48 + i] += q;
    }
  }
  const rptr = new Int32Array(n48 + 1);
  const cols = new Int32Array(n48);
  const vals = new Float64Array(n48).fill(1.0);
  const b48 = new Float64Array(n48).fill(1.0);
  let diagK = 0;
  for (let i = 0; i < n48; i++) { rptr[i] = i; cols[i] = diagK; diagK += n48 - i; }
  rptr[n48] = n48;
  const pr48 = { n: n48, m: n48, p: (n48 * (n48 + 1)) >> 1, rptr, cols, vals, cSv: svec(c48, n48), bVec: b48 };

  const n20 = 20, m24 = 24, nn20 = 400;
  const a24 = new Float64Array(m24 * nn20);
  for (let i = 0; i < m24; i++) a24.set(symMat(n20, 100 + i * 37), i * nn20);
  const xt = symMat(n20, 7), st = symMat(n20, 13);
  for (let k = 0; k < nn20; k++) { xt[k] *= 0.05; st[k] *= 0.05; }
  for (let i = 0; i < n20; i++) { xt[i * n20 + i] += 1.5; st[i * n20 + i] += 1.5; }
  const b24 = new Float64Array(m24);
  const c20 = new Float64Array(st);
  for (let i = 0; i < m24; i++) {
    b24[i] = dotN(a24, i * nn20, xt, 0, nn20);
    const yi = ((i * 13 + 7) % 19) / 10.0 - 0.9;
    for (let k = 0; k < nn20; k++) c20[k] += yi * a24[i * nn20 + k];
  }

  const batch32 = new Float64Array(200 * 1024);
  for (let i = 0; i < 200; i++) batch32.set(symMat(32, 500 + i * 19), i * 1024);

  const runOne = () => {
    if (job === "admm_maxcut48") return runAdmm48(pr48);
    if (job === "ipm_dense20") return runIpm20(c20, a24, b24, n20, m24);
    if (job === "psd_proj32") return runPsdBatch(batch32, 200, 32);
    process.exit(2);
  };
  let ck = 0;
  for (let r = 0; r < warm; r++) ck = runOne();
  const t0 = process.hrtime.bigint();
  for (let r = 0; r < reps; r++) ck = runOne();
  const ms = Number(process.hrtime.bigint() - t0) / (1e6 * reps);
  console.log(`WORKLOAD ${job} MS ${ms.toFixed(6)} CHECKSUM ${ck}`);
}

main();
