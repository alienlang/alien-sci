'use strict';
// Dense cone projection ADMM reference (the same equations as baseline.c).
const fs = require('node:fs');

function fixture(path) {
  const data = fs.readFileSync(path, 'utf8').trim().split(/\s+/).map(Number);
  const [n, m, ne, nl, nc, repeats] = data;
  if (![n, m, ne, nl, nc, repeats].every(Number.isInteger) ||
      n < 1 || n > 64 || m < 1 || m > 832 || ne < 0 || ne > m || nl < 0 || nl > m-ne ||
      nc < 0 || nc > m/2 || repeats < 1 || repeats > 20) throw new Error('invalid fixture shape');
  const soc = data.slice(6, 6+nc);
  let left = m-ne-nl;
  for (const w of soc) {
    if (!Number.isInteger(w) || w < 2 || w > left) throw new Error('invalid SOC width');
    left -= w;
  }
  if (left !== 0 || !data.every(Number.isFinite)) throw new Error('invalid fixture data');
  let off = 6+nc;
  const read = len => {
    const v = new Float64Array(data.slice(off, off+len));
    if (v.length !== len) throw new Error('short fixture');
    off += len;
    return v;
  };
  return {n, m, ne, nl, soc, repeats, p: read(n*n), q: read(n), a: read(m*n), b: read(m)};
}

function dot(x, xo, y, yo, n) {
  let v = 0;
  for (let i = 0; i < n; ++i) v += x[xo+i] * y[yo+i];
  return v;
}

function project(p, s) {
  s.fill(0, 0, p.ne);
  let off = p.ne + p.nl;
  for (let i = p.ne; i < off; ++i) s[i] = Math.max(0, s[i]);
  for (const w of p.soc) {
    const h = s[off], norm = Math.sqrt(dot(s, off+1, s, off+1, w-1));
    if (norm <= -h) s.fill(0, off, off+w);
    else if (norm > h) {
      s[off] = 0.5 * (norm+h);
      const frac = s[off]/norm;
      for (let k = 1; k < w; ++k) s[off+k] *= frac;
    }
    off += w;
  }
}

function factor(problem) {
  const {n, m, p, a} = problem;
  const l = new Float64Array(n*n);
  for (let i = 0; i < n; ++i) for (let j = 0; j <= i; ++j) {
    let v = p[i*n+j] + (i === j ? 1e-8 : 0);
    for (let k = 0; k < m; ++k) v += a[k*n+i] * a[k*n+j];
    v -= dot(l, i*n, l, j*n, j);
    if (i === j && !(v > 0 && Number.isFinite(v))) throw new Error('invalid Cholesky pivot');
    l[i*n+j] = i === j ? Math.sqrt(v) : v / l[j*n+j];
  }
  return l;
}

function triangular(l, x, n) {
  for (let i = 0; i < n; ++i) x[i] = (x[i] - dot(l, i*n, x, 0, i)) / l[i*n+i];
  for (let i = n-1; i >= 0; --i) {
    for (let j = i+1; j < n; ++j) x[i] -= l[j*n+i] * x[j];
    x[i] /= l[i*n+i];
  }
}

function kkt(p, x, s, z, ax) {
  const {n, m} = p;
  const within = x => Math.abs(x) <= 2e-10;
  for (let i = 0; i < m; ++i) if (!within(ax[i] + s[i] - p.b[i])) return null;
  let xpx = 0;
  for (let j = 0; j < n; ++j) {
    const px = dot(p.p, j*n, x, 0, n);
    xpx += x[j] * px;
    let d = px + p.q[j];
    for (let i = 0; i < m; ++i) d += p.a[i*n+j] * z[i];
    if (!within(d)) return null;
  }
  const qx = dot(p.q, 0, x, 0, n);
  return within(xpx + qx + dot(p.b, 0, z, 0, m)) && within(dot(s, 0, z, 0, m)) ? 0.5*xpx + qx : null;
}

function solve(p) {
  const {n, m} = p;
  const l = factor(p), x = new Float64Array(n), s = new Float64Array(m), z = new Float64Array(m);
  const ax = new Float64Array(m), t = new Float64Array(m);
  for (let it = 1; it <= 20000; ++it) {
    for (let i = 0; i < m; ++i) t[i] = p.b[i] - s[i] - z[i];
    for (let j = 0; j < n; ++j) x[j] = 1e-8*x[j] - p.q[j];
    for (let i = 0; i < m; ++i) for (let j = 0; j < n; ++j) x[j] += p.a[i*n+j] * t[i];
    triangular(l, x, n);
    for (let i = 0; i < m; ++i) {
      ax[i] = dot(p.a, i*n, x, 0, n);
      t[i] = 1.6*ax[i] - 0.6*(p.b[i]-s[i]) - p.b[i] + z[i];
      s[i] = -t[i];
    }
    project(p, s);
    for (let i = 0; i < m; ++i) z[i] = t[i] + s[i];
    if (it % 5 === 0) {
      const o = kkt(p, x, s, z, ax);
      if (o !== null) return [o, x];
    }
  }
  throw new Error('ADMM did not meet the KKT tolerance');
}

function fingerprint([o, x]) {
  return [o, ...x].map(v => Math.trunc(v*1e7 + (v < 0 ? -0.5 : 0.5))).join(':');
}

const problem = fixture(process.argv[2]);
solve(problem);
const start = process.hrtime.bigint();
const results = Array.from({length: problem.repeats}, () => solve(problem));
const ms = Number(process.hrtime.bigint() - start) * 1e-6;
const key = fingerprint(results[0]);
if (!results.every(r => fingerprint(r) === key)) throw new Error('nondeterministic quantized solution');
console.log(`${ms.toFixed(9)} ${key}`);
