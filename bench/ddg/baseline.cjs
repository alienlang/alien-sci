/* Independent Node/V8 reference. Numeric rows and solver buffers use typed arrays. */
'use strict';
const fs = require('node:fs');
const tau = 2 * Math.PI;
const lane = n => new Float64Array(n);
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const mul = (a, t) => [t * a[0], t * a[1], t * a[2]];
const dot = (a, b) => (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = a => Math.sqrt(dot(a, a));

function load(path) {
  const buf = fs.readFileSync(path);
  const n = buf.readUInt32LE(0), nf = buf.readUInt32LE(4);
  const p = Array.from({length: n}, (_, v) => [buf.readDoubleLE(8 + 24 * v),
    buf.readDoubleLE(16 + 24 * v), buf.readDoubleLE(24 + 24 * v)]);
  const tr = Int32Array.from({length: 3 * nf}, (_, i) => buf.readInt32LE(8 + 24 * n + 4 * i));
  return {p, tr};
}

function assemble(p, tr) {
  const n = p.length, ptr = new Int32Array(n + 1), count = new Int32Array(n);
  for (const i of tr) ptr[i + 1] += 2;
  for (let i = 0; i < n; ++i) ptr[i + 1] += ptr[i] + 1;
  const col = new Int32Array(ptr[n]), val = lane(ptr[n]), mass = lane(n), ang = lane(n);
  let length = 0;
  function put(i, j, x) {
    const end = ptr[i] + count[i];
    let k = ptr[i];
    while (k < end && col[k] < j) ++k;
    if (k < end && col[k] === j) { val[k] += x; return; }
    for (let a = end; a > k; --a) { col[a] = col[a - 1]; val[a] = val[a - 1]; }
    col[k] = j; val[k] = x; ++count[i];
  }
  for (let i = 0; i < tr.length; i += 3) {
    const idx = [tr[i], tr[i + 1], tr[i + 2]];
    const a = p[idx[0]], b = p[idx[1]], c = p[idx[2]];
    const u = sub(b, a), v = sub(c, a), w = sub(c, b), area = norm(cross(u, v));
    const d = [dot(u, v), -dot(u, w), dot(v, w)], s = [dot(w, w), dot(v, v), dot(u, u)];
    const q = d.map(x => x / area);
    length += Math.sqrt(s[2]) + Math.sqrt(s[0]) + Math.sqrt(s[1]);
    for (let k = 0; k < 3; ++k) {
      const j = (k + 1) % 3, h = (k + 2) % 3, a = idx[k];
      mass[a] += d[k] < 0 ? .25 * area : (d[j] < 0 || d[h] < 0) ? .125 * area : (.125 * s[j]) * q[j] + (.125 * s[h]) * q[h];
      ang[a] += Math.atan2(area, d[k]);
      put(a, a, .5 * (q[j] + q[h])); put(idx[j], idx[h], -.5 * q[k]); put(idx[h], idx[j], -.5 * q[k]);
    }
  }
  length /= tr.length;
  return {n, ptr, count, col, val, mass, ang, time: length * length};
}

function geometry({p, tr}) {
  const l = assemble(p, tr), h = lane(l.n), k1 = lane(l.n), k2 = lane(l.n);
  for (let i = 0; i < l.n; ++i) {
    let v = [0, 0, 0];
    for (let j = l.ptr[i]; j < l.ptr[i] + l.count[i]; ++j) v = add(v, mul(sub(p[l.col[j]], p[i]), l.val[j]));
    h[i] = norm(v) / (2 * l.mass[i]);
    const root = Math.sqrt(Math.max(0, h[i] * h[i] - (tau - l.ang[i]) / l.mass[i]));
    k1[i] = h[i] + root; k2[i] = h[i] - root;
  }
  return {l, h, k1, k2};
}

function inner(a, b) {
  let sum = 0;
  for (let i = 0; i < a.length; ++i) sum += a[i] * b[i];
  return sum;
}

function solve(l, x, rhs, alpha, beta, pin = -1) {
  const {n, ptr, count, col, val, mass} = l, p = lane(n), r = lane(n), q = lane(n), di = lane(n);
  function apply(input, out) {
    for (let i = 0; i < n; ++i) {
      if (i === pin) { out[i] = input[i]; continue; }
      let y = 0;
      for (let k = ptr[i]; k < ptr[i] + count[i]; ++k) {
        const j = col[k];
        if (j !== pin) y += (alpha * val[k] + (i === j ? beta * mass[i] : 0)) * input[j];
      }
      out[i] = y;
    }
  }
  apply(x, q);
  let rz = 0;
  for (let i = 0; i < n; ++i) {
    let d = 0;
    for (let j = ptr[i]; j < ptr[i] + count[i]; ++j) if (col[j] === i) d = val[j];
    di[i] = i === pin ? 1 : 1 / (alpha * d + beta * mass[i]);
    r[i] = rhs[i] - q[i]; p[i] = di[i] * r[i]; rz += r[i] * p[i];
  }
  const cutoff = 1e-26 * inner(rhs, rhs);
  for (let it = 0; inner(r, r) > cutoff; ++it) {
    if (it === 10000) throw new Error('PCG did not converge');
    apply(p, q);
    const a = rz / inner(p, q);
    let next = 0;
    for (let i = 0; i < n; ++i) { x[i] += a * p[i]; r[i] -= a * q[i]; next += r[i] * (di[i] * r[i]); }
    const b = next / rz; rz = next;
    for (let i = 0; i < n; ++i) p[i] = di[i] * r[i] + b * p[i];
  }
  return x;
}

function heat({p, tr}) {
  const l = assemble(p, tr), b = lane(l.n);
  b[0] = 1;
  const u = solve(l, lane(l.n), b, l.time, 1);
  b[0] = 0;
  for (let k = 0; k < tr.length; k += 3) {
    const i = tr[k], j = tr[k + 1], h = tr[k + 2], a = sub(p[j], p[i]), c = sub(p[h], p[i]);
    const normal = cross(a, c), n = mul(normal, 1 / norm(normal)), g = cross(c, n), q = cross(n, a);
    const v = add(mul(g, u[j] - u[i]), mul(q, u[h] - u[i])), m = norm(v);
    if (m === 0) continue;
    const field = mul(v, -1 / m), y = .5 * dot(g, field), z = .5 * dot(q, field);
    b[i] -= y + z; b[j] += y; b[h] += z;
  }
  b[0] = 0;
  return solve(l, lane(l.n), b, 1, 0, 0).map(d => Math.max(0, d));
}

function flow({p, tr}) {
  p = p.map(a => a.slice());
  for (let it = 0; it < 5; ++it) {
    const l = assemble(p, tr);
    for (let ax = 0; ax < 3; ++ax) {
      const x = Float64Array.from(p, a => a[ax]), rhs = x.map((a, i) => a * l.mass[i]);
      solve(l, x, rhs, .0007, 1);
      for (let i = 0; i < x.length; ++i) p[i][ax] = x[i];
    }
  }
  return p;
}

const quant = (x, scale) => Math.round(x * scale);
function run(a, b, report) {
  const t0 = process.hrtime.bigint(), g = geometry(a), t1 = process.hrtime.bigint();
  const d = heat(b), t2 = process.hrtime.bigint(), xyz = flow(b), t3 = process.hrtime.bigint();
  if (!report) return;
  const {n, ptr, col, count, val, mass, ang} = g.l;
  let m = 0, tr = 0, k = 0, h = 0, k1 = 0, k2 = 0, dist = 0, pos = 0;
  for (let i = 0; i < n; ++i) {
    const w = 1 + i % 17; m += mass[i]; k += tau - ang[i]; h += w * g.h[i]; k1 += w * g.k1[i]; k2 += w * g.k2[i];
    for (let j = ptr[i]; j < ptr[i] + count[i]; ++j) if (col[j] === i) tr += val[j];
  }
  for (let i = 0; i < d.length; ++i) {
    dist += (1 + i % 17) * d[i];
    for (let a = 0; a < 3; ++a) pos += (1 + (3 * i + a) % 17) * Math.abs(xyz[i][a]);
  }
  console.log(String(t1 - t0), String(t2 - t1), String(t3 - t2),
    [quant(m, 1e8), quant(tr, 1e5), quant(k, 1e8), quant(h, 1e4), quant(k1, 1e4), quant(k2, 1e4)].join(':'),
    quant(dist, 1e5), quant(pos, 1e5));
}

const [a, b] = process.argv.slice(2).map(load);
run(a, b, false);
run(a, b, true);
