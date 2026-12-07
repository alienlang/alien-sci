// Packed Float64Array two-phase / dual-simplex baseline. One isolate per sample.
'use strict';
const fs = require('node:fs');
const { performance } = require('node:perf_hooks');
const eps = 1e-12;

class Dictionary {
  constructor(h, w) {
    this.h = h; this.w = w; this.stride = w + 2;
    this.d = new Float64Array((h + 2) * this.stride);
    this.basic = new Int32Array(h); this.free = new Int32Array(w + 1);
  }
  pivot(r, s) {
    const { d, stride: w, h, basic, free } = this, p = r * w, div = d[p + s];
    for (let i = 0; i < h + 2; ++i) {
      const o = i * w;
      if (i === r || d[o + s] === 0) continue;
      const z = d[o + s] / div;
      for (let j = 0; j < w; ++j) if (j !== s) d[o + j] -= z * d[p + j];
      d[o + s] = -z;
    }
    d[p + s] = 1;
    for (let j = 0; j < w; ++j) d[p + j] /= div;
    const id = basic[r]; basic[r] = free[s]; free[s] = id;
  }
  primal(obj, left) {
    const { d, h, w, stride, basic, free } = this;
    for (; left >= 0; --left) {
      let s = -1;
      for (let j = 0; j <= w; ++j)
        if (free[j] >= 0 && d[obj * stride + j] < -eps && (s < 0 || free[j] < free[s])) s = j;
      if (s < 0) return;
      if (!left) throw Error('primal budget');
      let theta = Infinity, r = -1, pick = 0, dust = 1;
      for (let i = 0; i < h; ++i) dust = Math.max(dust, Math.abs(d[i * stride + s]));
      dust *= eps;
      for (let i = 0; i < h; ++i) if (d[i * stride + s] > dust)
        theta = Math.min(theta, Math.max(0, d[i * stride + w + 1] + eps) / d[i * stride + s]);
      for (let i = 0; i < h; ++i) {
        const p = d[i * stride + s];
        if (p <= dust) continue;
        const q = Math.max(0, d[i * stride + w + 1]) / p;
        if ((left & 63) ? (q <= theta && (r < 0 || p > pick || (p === pick && basic[i] < basic[r])))
          : (r < 0 || q < pick || (q === pick && basic[i] < basic[r]))) { r = i; pick = left & 63 ? p : q; }
      }
      if (r < 0) throw Error('unexpected primal ray');
      this.pivot(r, s);
    }
  }
  dual() {
    const { d, h, w, stride, basic, free } = this;
    for (let left = 10000; left >= 0; --left) {
      let r = -1, s = -1, best = 0;
      for (let i = 0; i < h; ++i)
        if (d[i * stride + w + 1] < -eps && (r < 0 || basic[i] < basic[r])) r = i;
      if (r < 0) return true;
      let dust = 1;
      for (let j = 0; j <= w; ++j) if (free[j] >= 0) dust = Math.max(dust, Math.abs(d[r * stride + j]));
      dust *= eps;
      for (let j = 0; j <= w; ++j) if (free[j] >= 0 && d[r * stride + j] < -dust) {
        const q = Math.max(0, d[h * stride + j]) / -d[r * stride + j];
        if (s < 0 || q < best || (q === best && free[j] < free[s])) { s = j; best = q; }
      }
      if (s < 0 || !left) return false;
      this.pivot(r, s);
    }
  }
  append([col, dir, cap]) {
    const { h, w, stride, basic, free, d } = this;
    if (basic.includes(-1)) return null;
    const t = new Dictionary(h + 1, w), off = h * stride;
    t.d.set(d.subarray(0, off)); t.d.set(d.subarray(off, off + stride), off + stride);
    t.basic.set(basic); t.basic[h] = w + h; t.free.set(free);
    t.d[off + w + 1] = dir * cap;
    const j = free.indexOf(col), i = basic.indexOf(col);
    if (j >= 0) t.d[off + j] = dir;
    if (i >= 0) for (let k = 0; k <= w + 1; ++k)
      if (k === w + 1 || free[k] >= 0) t.d[off + k] -= dir * d[i * stride + k];
    return t.dual() ? t : null;
  }
}

function cold(m, faces) {
  const { a, b, c, h: root, w } = m, h = root + faces.length;
  const t = new Dictionary(h, w), { d, stride, basic, free } = t;
  for (let i = 0; i < root; ++i) {
    d.set(a.subarray(i * w, (i + 1) * w), i * stride); d[i * stride + w + 1] = b[i];
  }
  for (let i = root; i < h; ++i) {
    const [col, dir, cap] = faces[i - root]; d[i * stride + col] = dir; d[i * stride + w + 1] = dir * cap;
  }
  d.set(c, h * stride); d[(h + 1) * stride + w] = 1;
  let r = 0;
  for (let i = 0; i < h; ++i) {
    basic[i] = w + i; d[i * stride + w] = -1;
    if (d[i * stride + w + 1] < d[r * stride + w + 1]) r = i;
  }
  for (let j = 0; j < w; ++j) free[j] = j;
  free[w] = -1;
  if (d[r * stride + w + 1] < 0) {
    t.pivot(r, w); t.primal(h + 1, 9999);
    if (d[(h + 1) * stride + w + 1] < -eps) return null;
    const i = basic.indexOf(-1);
    if (i >= 0) {
      let s = -1, best = eps;
      for (let j = 0; j <= w; ++j) if (free[j] >= 0 && Math.abs(d[i * stride + j]) > best) {
        s = j; best = Math.abs(d[i * stride + j]);
      }
      if (s >= 0) { d[i * stride + w + 1] = 0; t.pivot(i, s); }
    }
  }
  t.primal(h, 10000);
  return t;
}

// Orders inherited lower bounds first, then the deterministic branch ticket.
const earlier = (a, b) => a.lb < b.lb || (a.lb === b.lb && a.ticket < b.ticket);
function push(q, value) {
  let i = q.length;
  q.push(value);
  for (; i > 0 && earlier(value, q[(i - 1) >> 1]); i = (i - 1) >> 1) q[i] = q[(i - 1) >> 1];
  q[i] = value;
}
function pop(q) {
  const top = q[0], last = q.pop();
  if (!q.length) return top;
  let i = 0;
  for (let k = 1; k < q.length; k = 2 * i + 1) {
    if (k + 1 < q.length && earlier(q[k + 1], q[k])) ++k;
    if (!earlier(q[k], last)) break;
    q[i] = q[k]; i = k;
  }
  q[i] = last; return top;
}
function dot(a, x, off = 0) {
  let v = 0;
  for (let i = 0; i < x.length; ++i) v += a[off + i] * x[i];
  return v;
}
function solve(m) {
  let ev = Infinity, nodes = 0, ticket = 1;
  const q = [{ lb: -Infinity, ticket: 0, parent: null, faces: [] }], { a, b, c, h, w, k } = m;
  const prune = lb => Number.isFinite(ev) && ev - lb <= 1e-9 * Math.max(1, Math.abs(ev));
  while (q.length) {
    const j = pop(q);
    if (prune(j.lb)) continue;
    if (++nodes > 4096) throw Error('node budget');
    let t = j.parent && j.parent.append(j.faces.at(-1));
    t = t || cold(m, j.faces);
    if (!t) continue;
    const x = new Float64Array(w);
    for (let i = 0; i < t.h; ++i) if (t.basic[i] >= 0 && t.basic[i] < w)
      x[t.basic[i]] = Math.max(0, t.d[i * t.stride + w + 1]);
    const z = x.slice(); let col = -1, frac = 0;
    for (let i = 0; i < k; ++i) {
      z[i] = Math.floor(x[i] + 0.5);
      const d = Math.min(x[i] - Math.floor(x[i]), Math.ceil(x[i]) - x[i]);
      if (d > frac) { col = i; frac = d; }
    }
    let ok = true;
    for (let i = 0; i < h && ok; ++i) ok = dot(a, z, i * w) <= b[i] + 1e-7;
    if (ok) ev = Math.min(ev, dot(c, z));
    const lb = Math.max(j.lb, dot(c, x));
    if (prune(lb)) continue;
    if (col < 0) throw Error('invalid integral candidate');
    const f = Math.floor(x[col]);
    const opts = [[col, 1, f], [col, -1, f + 1]];
    if (x[col] - f > 0.5) opts.reverse();
    for (const face of opts) push(q, { lb, ticket: ticket++, parent: t, faces: j.faces.concat([face]) });
  }
  if (!Number.isFinite(ev) || Math.abs(ev - Math.round(ev)) > 1e-9) throw Error('nonintegral or absent objective');
  return `${Math.round(ev)}:${nodes}`;
}
function read(path) {
  const x = fs.readFileSync(path, 'ascii').replace(/[()]/g, ' ').trim().split(/\s+/).map(Number);
  const [r, w, k] = x, h = r + w, c = Float64Array.from(x.slice(3, 3 + w));
  const a = new Float64Array(h * w), b = new Float64Array(h);
  b.set(x.slice(3 + w, 3 + w + r)); a.set(x.slice(3 + w + r));
  for (let j = 0; j < w; ++j) { a[(r + j) * w + j] = 1; b[r + j] = 1; }
  return { a, b, c, h, w, k };
}
const model = read(process.argv[2]), reps = Number(process.argv[3]);
let want;
for (let i = 0; i < 12; ++i) want = solve(model);
const start = performance.now(); let result;
for (let i = 0; i < reps; ++i) {
  result = solve(model);
  if (result !== want) throw Error('unstable solve');
}
console.log(`${((performance.now() - start) / reps).toFixed(6)} ${result}`);
