// bench/wavelet/baseline.js -- Node.js (V8) reference arm for the 6-language wavelet benchmark.
'use strict';
const fs = require('fs');
const { performance } = require('perf_hooks');

const DB4_HD = new Float64Array([
  -0.010597401785069032, 0.032883011666885197, 0.030841381835560764, -0.18703481171909309,
  -0.027983769416859854, 0.63088076792985892, 0.71484657055291567, 0.23037781330889651
]);
const DB4_GD = new Float64Array([
  -0.23037781330889651, 0.71484657055291567, -0.63088076792985892, -0.027983769416859854,
   0.18703481171909309, 0.030841381835560764, -0.032883011666885197, -0.010597401785069032
]);
const DB4_HR = new Float64Array([
   0.23037781330889651, 0.71484657055291567, 0.63088076792985892, -0.027983769416859854,
  -0.18703481171909309, 0.030841381835560764, 0.032883011666885197, -0.010597401785069032
]);
const DB4_GR = new Float64Array([
  -0.010597401785069032, -0.032883011666885197, 0.030841381835560764, 0.18703481171909309,
  -0.027983769416859854, -0.63088076792985892, 0.71484657055291567, -0.23037781330889651
]);

const C97_A = -1.5861343420599237, C97_B = -0.052980118572961414;
const C97_G =  0.88291107553093329, C97_D =  0.44350685204397117;
const C97_K =  1.1496043988602411, C97_IK = 0.86986445162478132;

function readBin(dir, name) {
  const b = fs.readFileSync(dir + '/' + name);
  const out = new Float64Array(b.byteLength / 8);
  Buffer.from(out.buffer).set(b);
  return out;
}

function writeBin(dir, wl, v) {
  fs.writeFileSync(dir + '/out_node_' + wl + '.bin', Buffer.from(v.buffer, v.byteOffset, v.byteLength));
}

function qcheck(v) {
  let acc = 0.0;
  for (let i = 0; i < v.length; i++) acc += ((i % 97) + 1) * v[i];
  const s = (acc / v.length) * 1e6;
  return s < 0 ? Math.trunc(s - 0.5) : Math.trunc(s + 0.5);
}

function symAt(x, i) {
  const n = x.length;
  if (i >= 0 && i < n) return x[i];
  const p = 2 * n;
  let r = i % p;
  if (r < 0) r += p;
  return r < n ? x[r] : x[p - 1 - r];
}

function dwt1dDB4(x) {
  const n = x.length;
  const mLen = (n + 7) >> 1;
  const mLeft = Math.min(3, mLen);
  const mRight = Math.min(mLen, Math.max(mLeft, n >> 1));
  const ca = new Float64Array(mLen);
  const cd = new Float64Array(mLen);
  const h0 = DB4_HD[0], h1 = DB4_HD[1], h2 = DB4_HD[2], h3 = DB4_HD[3];
  const h4 = DB4_HD[4], h5 = DB4_HD[5], h6 = DB4_HD[6], h7 = DB4_HD[7];
  const g0 = DB4_GD[0], g1 = DB4_GD[1], g2 = DB4_GD[2], g3 = DB4_GD[3];
  const g4 = DB4_GD[4], g5 = DB4_GD[5], g6 = DB4_GD[6], g7 = DB4_GD[7];
  for (let m = 0; m < mLeft; m++) {
    let sa = 0, sd = 0, p = 2 * m + 1;
    for (let k = 0; k < 8; k++) { const v = symAt(x, p - k); sa += DB4_HD[k] * v; sd += DB4_GD[k] * v; }
    ca[m] = sa; cd[m] = sd;
  }
  for (let m = mLeft; m < mRight; m++) {
    const p = 2 * m + 1;
    const s7 = x[p], s6 = x[p-1], s5 = x[p-2], s4 = x[p-3];
    const s3 = x[p-4], s2 = x[p-5], s1 = x[p-6], s0 = x[p-7];
    ca[m] = ((h0*s7 + h1*s6) + (h2*s5 + h3*s4)) + ((h4*s3 + h5*s2) + (h6*s1 + h7*s0));
    cd[m] = ((g0*s7 + g1*s6) + (g2*s5 + g3*s4)) + ((g4*s3 + g5*s2) + (g6*s1 + g7*s0));
  }
  for (let m = mRight; m < mLen; m++) {
    let sa = 0, sd = 0, p = 2 * m + 1;
    for (let k = 0; k < 8; k++) { const v = symAt(x, p - k); sa += DB4_HD[k] * v; sd += DB4_GD[k] * v; }
    ca[m] = sa; cd[m] = sd;
  }
  return [ca, cd];
}

function idwt1dDB4(ca, cd, outN) {
  const y = new Float64Array(outN);
  const pairs = outN >> 1;
  const h0 = DB4_HR[0], h1 = DB4_HR[1], h2 = DB4_HR[2], h3 = DB4_HR[3];
  const h4 = DB4_HR[4], h5 = DB4_HR[5], h6 = DB4_HR[6], h7 = DB4_HR[7];
  const g0 = DB4_GR[0], g1 = DB4_GR[1], g2 = DB4_GR[2], g3 = DB4_GR[3];
  const g4 = DB4_GR[4], g5 = DB4_GR[5], g6 = DB4_GR[6], g7 = DB4_GR[7];
  for (let r = 0; r < pairs; r++) {
    const a0 = ca[r+3], a1 = ca[r+2], a2 = ca[r+1], a3 = ca[r];
    const d0 = cd[r+3], d1 = cd[r+2], d2 = cd[r+1], d3 = cd[r];
    y[2*r]   = ((a0*h0 + d0*g0) + (a1*h2 + d1*g2)) + ((a2*h4 + d2*g4) + (a3*h6 + d3*g6));
    y[2*r+1] = ((a0*h1 + d0*g1) + (a1*h3 + d1*g3)) + ((a2*h5 + d2*g5) + (a3*h7 + d3*g7));
  }
  if (outN & 1) {
    const r = pairs;
    const a0 = ca[r+3], a1 = ca[r+2], a2 = ca[r+1], a3 = ca[r];
    const d0 = cd[r+3], d1 = cd[r+2], d2 = cd[r+1], d3 = cd[r];
    y[2*r] = ((a0*h0 + d0*g0) + (a1*h2 + d1*g2)) + ((a2*h4 + d2*g4) + (a3*h6 + d3*g6));
  }
  return y;
}

function runDwt1d(x) {
  let cur = new Float64Array(x);
  const ds = [], lens = [];
  for (let lv = 0; lv < 6; lv++) {
    lens.push(cur.length);
    const [ca, cd] = dwt1dDB4(cur);
    ds.push(cd);
    cur = ca;
  }
  const ca6 = new Float64Array(cur);
  for (let lv = 5; lv >= 0; lv--) cur = idwt1dDB4(cur, ds[lv], lens[lv]);
  for (let i = 0; i < ca6.length; i++) cur[i] += 0.5 * ca6[i];
  return cur;
}

function cdf97RowFwd(mat, off, n, tmp) {
  if (n <= 1) return;
  const ns = (n + 1) >> 1, nd = n >> 1;
  for (let k = 0; k < nd; k++) { tmp[k] = mat[off + 2*k]; tmp[ns + k] = mat[off + 2*k + 1]; }
  if (ns > nd) tmp[nd] = mat[off + 2*nd];
  for (let k = 0; k < nd; k++) tmp[ns + k] += C97_A * (tmp[k] + tmp[k + 1 < ns ? k + 1 : ns - 1]);
  for (let k = 0; k < ns; k++) tmp[k] += C97_B * (tmp[ns + (k > 0 ? k - 1 : 0)] + tmp[ns + (k < nd ? k : nd - 1)]);
  for (let k = 0; k < nd; k++) tmp[ns + k] += C97_G * (tmp[k] + tmp[k + 1 < ns ? k + 1 : ns - 1]);
  for (let k = 0; k < ns; k++) tmp[k] += C97_D * (tmp[ns + (k > 0 ? k - 1 : 0)] + tmp[ns + (k < nd ? k : nd - 1)]);
  for (let k = 0; k < ns; k++) mat[off + k] = tmp[k] * C97_K;
  for (let k = 0; k < nd; k++) mat[off + ns + k] = tmp[ns + k] * C97_IK;
}

function cdf97RowInv(mat, off, n, tmp) {
  if (n <= 1) return;
  const ns = (n + 1) >> 1, nd = n >> 1;
  for (let k = 0; k < ns; k++) tmp[k] = mat[off + k] * C97_IK;
  for (let k = 0; k < nd; k++) tmp[ns + k] = mat[off + ns + k] * C97_K;
  for (let k = 0; k < ns; k++) tmp[k] -= C97_D * (tmp[ns + (k > 0 ? k - 1 : 0)] + tmp[ns + (k < nd ? k : nd - 1)]);
  for (let k = 0; k < nd; k++) tmp[ns + k] -= C97_G * (tmp[k] + tmp[k + 1 < ns ? k + 1 : ns - 1]);
  for (let k = 0; k < ns; k++) tmp[k] -= C97_B * (tmp[ns + (k > 0 ? k - 1 : 0)] + tmp[ns + (k < nd ? k : nd - 1)]);
  for (let k = 0; k < nd; k++) tmp[ns + k] -= C97_A * (tmp[k] + tmp[k + 1 < ns ? k + 1 : ns - 1]);
  for (let k = 0; k < nd; k++) { mat[off + 2*k] = tmp[k]; mat[off + 2*k + 1] = tmp[ns + k]; }
  if (ns > nd) mat[off + 2*nd] = tmp[nd];
}

function liftColStrip(mat, stride, ah, c0, sw, inv, sbuf) {
  const ns = (ah + 1) >> 1, nd = ah >> 1;
  const dOff = ns * sw;
  if (!inv) {
    for (let r = 0; r < nd; r++) {
      const m0 = 2 * r * stride + c0, m1 = (2 * r + 1) * stride + c0;
      const s0 = r * sw, d0 = dOff + r * sw;
      for (let c = 0; c < sw; c++) { sbuf[s0 + c] = mat[m0 + c]; sbuf[d0 + c] = mat[m1 + c]; }
    }
    if (ns > nd) { const m0 = 2*nd*stride + c0, s0 = nd*sw; for (let c = 0; c < sw; c++) sbuf[s0+c] = mat[m0+c]; }
    for (let r = 0; r < nd; r++) {
      const a = r*sw, b = (r+1 < ns ? r+1 : ns-1)*sw, o = dOff + r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] += C97_A * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let r = 0; r < ns; r++) {
      const a = dOff + (r > 0 ? r-1 : 0)*sw, b = dOff + (r < nd ? r : nd-1)*sw, o = r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] += C97_B * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let r = 0; r < nd; r++) {
      const a = r*sw, b = (r+1 < ns ? r+1 : ns-1)*sw, o = dOff + r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] += C97_G * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let r = 0; r < ns; r++) {
      const a = dOff + (r > 0 ? r-1 : 0)*sw, b = dOff + (r < nd ? r : nd-1)*sw, o = r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] += C97_D * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let i = 0; i < dOff; i++) sbuf[i] *= C97_K;
    for (let i = dOff; i < ah * sw; i++) sbuf[i] *= C97_IK;
    for (let r = 0; r < ah; r++) {
      const mo = r*stride + c0, so = r*sw;
      for (let c = 0; c < sw; c++) mat[mo+c] = sbuf[so+c];
    }
  } else {
    for (let r = 0; r < ah; r++) {
      const mo = r*stride + c0, so = r*sw;
      for (let c = 0; c < sw; c++) sbuf[so+c] = mat[mo+c];
    }
    for (let i = 0; i < dOff; i++) sbuf[i] *= C97_IK;
    for (let i = dOff; i < ah * sw; i++) sbuf[i] *= C97_K;
    for (let r = 0; r < ns; r++) {
      const a = dOff + (r > 0 ? r-1 : 0)*sw, b = dOff + (r < nd ? r : nd-1)*sw, o = r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] -= C97_D * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let r = 0; r < nd; r++) {
      const a = r*sw, b = (r+1 < ns ? r+1 : ns-1)*sw, o = dOff + r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] -= C97_G * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let r = 0; r < ns; r++) {
      const a = dOff + (r > 0 ? r-1 : 0)*sw, b = dOff + (r < nd ? r : nd-1)*sw, o = r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] -= C97_B * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let r = 0; r < nd; r++) {
      const a = r*sw, b = (r+1 < ns ? r+1 : ns-1)*sw, o = dOff + r*sw;
      for (let c = 0; c < sw; c++) sbuf[o+c] -= C97_A * (sbuf[a+c] + sbuf[b+c]);
    }
    for (let r = 0; r < nd; r++) {
      const m0 = 2*r*stride + c0, m1 = (2*r+1)*stride + c0, s0 = r*sw, d0 = dOff + r*sw;
      for (let c = 0; c < sw; c++) { mat[m0+c] = sbuf[s0+c]; mat[m1+c] = sbuf[d0+c]; }
    }
    if (ns > nd) { const m0 = 2*nd*stride + c0, s0 = nd*sw; for (let c = 0; c < sw; c++) mat[m0+c] = sbuf[s0+c]; }
  }
}

function runCdf972d(img, h, w, levels) {
  const fwd = new Float64Array(img);
  const tmp = new Float64Array(w);
  const sbuf = new Float64Array(h * 64);
  let ah = h, aw = w;
  for (let lv = 0; lv < levels; lv++) {
    for (let r = 0; r < ah; r++) cdf97RowFwd(fwd, r * w, aw, tmp);
    for (let c = 0; c < aw; c += 64) liftColStrip(fwd, w, ah, c, Math.min(64, aw - c), false, sbuf);
    ah = (ah + 1) >> 1; aw = (aw + 1) >> 1;
  }
  const inv = new Float64Array(fwd);
  for (let lv = levels - 1; lv >= 0; lv--) {
    let lh = h, lw = w;
    for (let k = 0; k < lv; k++) { lh = (lh + 1) >> 1; lw = (lw + 1) >> 1; }
    for (let c = 0; c < lw; c += 64) liftColStrip(inv, w, lh, c, Math.min(64, lw - c), true, sbuf);
    for (let r = 0; r < lh; r++) cdf97RowInv(inv, r * w, lw, tmp);
  }
  const out = new Float64Array(fwd.length);
  for (let i = 0; i < fwd.length; i++) out[i] = fwd[i] + 0.5 * inv[i];
  return out;
}

function fftRadix2Fwd(re, im, twRe, twImInv) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      let t = re[i]; re[i] = re[j]; re[j] = t;
      t = im[i]; im[i] = im[j]; im[j] = t;
    }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const half = len >> 1, step = n / len;
    for (let i = 0; i < n; i += len) {
      for (let k = 0; k < half; k++) {
        const ti = k * step;
        const wr = twRe[ti], wi = -twImInv[ti];
        const u = i + k, v = u + half;
        const vr = re[v] * wr - im[v] * wi, vi = re[v] * wi + im[v] * wr;
        re[v] = re[u] - vr; im[v] = im[u] - vi;
        re[u] += vr; im[u] += vi;
      }
    }
  }
}

function gaussBandFwd(psi, kStart, kEnd, step, center, scale, q) {
  let g = 0.0, r = 0.0, cnt = 0;
  for (let k = kStart; k <= kEnd; k++) {
    if (cnt === 0) {
      const du = k * step - center, du2 = du * du;
      g = du2 < 90.0 ? scale * Math.exp(-0.5 * du2) : 0.0;
      r = Math.exp(-step * du - 0.5 * step * step);
      cnt = 31;
    } else {
      cnt--;
    }
    psi[k] += g;
    g *= r;
    r *= q;
  }
}

function gaussBandBwd(psi, kStart, kLo, step, center, scale, q) {
  let g = 0.0, r = 0.0, cnt = 0;
  for (let k = kStart; k >= kLo; k--) {
    if (cnt === 0) {
      const du = center - k * step, du2 = du * du;
      g = du2 < 90.0 ? scale * Math.exp(-0.5 * du2) : 0.0;
      r = Math.exp(-step * du - 0.5 * step * step);
      cnt = 31;
    } else {
      cnt--;
    }
    psi[k] += g;
    g *= r;
    r *= q;
  }
}

function cwtR4Ifft(sre, sim, br, wre, wim, re, im) {
  const n = re.length, half = n >> 1, q4 = n >> 2;
  {
    const r0 = sre[0], x0 = sim[0], r1 = sre[q4], x1 = sim[q4], r2 = sre[half], x2 = sim[half];
    const t0r = r0 + r2, t0i = x0 + x2, t1r = r0 - r2, t1i = x0 - x2;
    re[0] = t0r + r1; re[1] = t1r - x1; re[2] = t0r - r1; re[3] = t1r + x1;
    im[0] = t0i + x1; im[1] = t1i + r1; im[2] = t0i - x1; im[3] = t1i - r1;
  }
  for (let i = 4; i < n; i += 4) {
    const b0 = br[i], b1 = br[i + 2];
    const r0 = sre[b0], x0 = sim[b0], r1 = sre[b1], x1 = sim[b1];
    re[i] = r0 + r1; re[i + 1] = r0 - x1; re[i + 2] = r0 - r1; re[i + 3] = r0 + x1;
    im[i] = x0 + x1; im[i + 1] = x0 + r1; im[i + 2] = x0 - x1; im[i + 3] = x0 - r1;
  }
  for (let q = 4, step = n >> 4; q < n; q <<= 2, step >>= 2) {
    const q4s = q << 2;
    for (let base = 0; base < n; base += q4s) {
      const i1 = base + q, i2 = i1 + q, i3 = i2 + q;
      const a0r = re[base], a0i = im[base], a1r = re[i2], a1i = im[i2];
      const a2r = re[i1], a2i = im[i1], a3r = re[i3], a3i = im[i3];
      const t0r = a0r + a2r, t0i = a0i + a2i, t1r = a0r - a2r, t1i = a0i - a2i;
      const t2r = a1r + a3r, t2i = a1i + a3i, t3r = a1r - a3r, t3i = a1i - a3i;
      re[base] = t0r + t2r; re[i1] = t1r - t3i; re[i2] = t0r - t2r; re[i3] = t1r + t3i;
      im[base] = t0i + t2i; im[i1] = t1i + t3r; im[i2] = t0i - t2i; im[i3] = t1i - t3r;
      for (let j = 1; j < q; j++) {
        const j0 = base + j, j1 = j0 + q, j2 = j1 + q, j3 = j2 + q;
        const k1 = j * step, k2 = k1 << 1, k3 = k2 + k1;
        const w1r = wre[k1], w1i = wim[k1], w2r = wre[k2], w2i = wim[k2], w3r = wre[k3], w3i = wim[k3];
        const b0r = re[j0], b0i = im[j0], x1r = re[j2], x1i = im[j2];
        const x2r = re[j1], x2i = im[j1], x3r = re[j3], x3i = im[j3];
        const b1r = x1r * w1r - x1i * w1i, b1i = x1r * w1i + x1i * w1r;
        const b2r = x2r * w2r - x2i * w2i, b2i = x2r * w2i + x2i * w2r;
        const b3r = x3r * w3r - x3i * w3i, b3i = x3r * w3i + x3i * w3r;
        const u0r = b0r + b2r, u0i = b0i + b2i, u1r = b0r - b2r, u1i = b0i - b2i;
        const u2r = b1r + b3r, u2i = b1i + b3i, u3r = b1r - b3r, u3i = b1i - b3i;
        re[j0] = u0r + u2r; re[j1] = u1r - u3i; re[j2] = u0r - u2r; re[j3] = u1r + u3i;
        im[j0] = u0i + u2i; im[j1] = u1i + u3r; im[j2] = u0i - u2i; im[j3] = u1i - u3r;
      }
    }
  }
}

function runCwtMorlet(x, scales) {
  const n = x.length, half = n >> 1, ns = scales.length;
  const twRe = new Float64Array(n), twImInv = new Float64Array(n);
  for (let k = 0; k < n; k++) {
    const ang = 6.283185307179586 * k / n;
    twRe[k] = Math.cos(ang); twImInv[k] = Math.sin(ang);
  }
  let logn = 0;
  for (let v = n; v > 1; v >>= 1) logn++;
  const br = new Int32Array(n);
  for (let i = 0; i < n; i++) {
    let r = 0, x0 = i;
    for (let b = 0; b < logn; b++) { r = (r << 1) | (x0 & 1); x0 >>= 1; }
    br[i] = r;
  }
  const xre = new Float64Array(x), xim = new Float64Array(n);
  fftRadix2Fwd(xre, xim, twRe, twImInv);
  const dw = 6.283185307179586 / n, invN = 1.0 / n, w0 = 6.0, adm = Math.exp(-0.5 * w0 * w0), norm0 = 1.8827925275534299;
  const psi = new Float64Array(half + 1), sre = new Float64Array(half + 1), sim = new Float64Array(half + 1);
  const wre = new Float64Array(n), wim = new Float64Array(n);
  const out = new Float64Array(ns * n);
  for (let si = 0; si < ns; si++) {
    const a = scales[si], step = a * dw, cs = norm0 * Math.sqrt(a) * invN;
    const kLoM = Math.max(1, Math.floor((w0 - 9.5) / step));
    const kHiM = Math.min(half, Math.floor((w0 + 9.5) / step) + 1);
    const kHiA = Math.min(half, Math.floor(9.5 / step) + 1);
    const kHi = Math.max(kHiM, kHiA);
    const kLo = kHiA > 0 ? 1 : kLoM;
    const kPk = Math.min(kHiM, Math.max(kLoM, Math.floor(w0 / step)));
    const s2 = step * step, q = s2 < 90.0 ? Math.exp(-s2) : 0.0;
    psi.fill(0, 0, kHi + 1);
    if (kLoM <= kHiM) {
      gaussBandFwd(psi, kPk, kHiM, step, w0, cs, q);
      if (kPk > kLoM) gaussBandBwd(psi, kPk - 1, kLoM, step, w0, cs, q);
    }
    if (kHiA > 0) gaussBandFwd(psi, 1, kHiA, step, 0.0, -cs * adm, q);
    sre.fill(0); sim.fill(0);
    for (let k = kLo; k <= kHi; k++) { const p = psi[k]; sre[k] = xre[k] * p; sim[k] = xim[k] * p; }
    cwtR4Ifft(sre, sim, br, twRe, twImInv, wre, wim);
    const off = si * n;
    for (let k = 0; k < n; k++) out[off + k] = wre[k] + 0.5 * wim[k];
  }
  return out;
}

const wl = process.argv[2], dir = process.argv[3], reps = Math.max(1, parseInt(process.argv[4] || '1', 10));
const times = [];
let out;
if (wl === 'dwt1d') {
  const x = readBin(dir, 'x1d.bin');
  out = runDwt1d(x);
  for (let r = 0; r < reps; r++) { const t0 = performance.now(); out = runDwt1d(x); times.push(performance.now() - t0); }
} else if (wl === 'cdf97_2d') {
  const img = readBin(dir, 'img2d.bin');
  out = runCdf972d(img, 1024, 1024, 4);
  for (let r = 0; r < reps; r++) { const t0 = performance.now(); out = runCdf972d(img, 1024, 1024, 4); times.push(performance.now() - t0); }
} else if (wl === 'cwt_morlet') {
  const x = readBin(dir, 'xcwt.bin'), sc = readBin(dir, 'scales.bin');
  out = runCwtMorlet(x, sc);
  for (let r = 0; r < reps; r++) { const t0 = performance.now(); out = runCwtMorlet(x, sc); times.push(performance.now() - t0); }
} else {
  process.exit(2);
}
times.sort((a, b) => a - b);
writeBin(dir, wl, out);
console.log(`RESULT ${wl} ${times[reps >> 1].toFixed(6)} ${qcheck(out)}`);
