// Node reference arm. Matrices are contiguous row-major Float64Arrays.
'use strict';

const N = 100000, K = 10, L = 14;
const mat = (n, k) => ({n, k, v: new Float64Array(n * k)});
const copy = a => ({n: a.n, k: a.k, v: a.v.slice()});

function trans(a) {
  const b = mat(a.k, a.n);
  for (let i = 0; i < a.n; i++)
    for (let j = 0; j < a.k; j++) b.v[j * a.n + i] = a.v[i * a.k + j];
  return b;
}
function mul(a, b) {
  if (a.k !== b.n) throw Error('bad dimensions');
  const c = mat(a.n, b.k);
  for (let i = 0; i < a.n; i++)
    for (let h = 0; h < a.k; h++) {
      const v = a.v[i * a.k + h];
      for (let j = 0; j < b.k; j++) c.v[i * b.k + j] += v * b.v[h * b.k + j];
    }
  return c;
}
// Direct A^T B keeps both inputs packed and never builds a tall transpose.
function tmul(a, b) {
  if (a.n !== b.n) throw Error('bad dimensions');
  const c = mat(a.k, b.k);
  for (let i = 0; i < a.n; i++)
    for (let h = 0; h < a.k; h++) {
      const v = a.v[i * a.k + h];
      for (let j = 0; j < b.k; j++) c.v[h * b.k + j] += v * b.v[i * b.k + j];
    }
  return c;
}
// Use symmetry to avoid computing each off-diagonal score product twice.
function crossSym(a) {
  const v = mat(a.k, a.k);
  for (let i = 0; i < a.n; i++)
    for (let h = 0; h < a.k; h++) {
      const x = a.v[i * a.k + h];
      for (let j = h; j < a.k; j++) v.v[h * a.k + j] += x * a.v[i * a.k + j];
    }
  for (let h = 0; h < a.k; h++)
    for (let j = h + 1; j < a.k; j++) v.v[j * a.k + h] = v.v[h * a.k + j];
  return v;
}
function sub(a, b) {
  const c = mat(a.n, a.k);
  for (let i = 0; i < c.v.length; i++) c.v[i] = a.v[i] - b.v[i];
  return c;
}
const residual = (x, y, b) => sub(y, mul(x, b));
function weighted(x, w) {
  const y = mat(x.n, x.k);
  for (let i = 0; i < x.n; i++)
    for (let j = 0; j < x.k; j++) y.v[i * x.k + j] = x.v[i * x.k + j] * w.v[i];
  return y;
}
function gram(x, w) {
  const s = weighted(x, w);
  return crossSym(s);
}
function dot(x, y) {
  let s = 0;
  for (let i = 0; i < x.length; i++) s += x[i] * y[i];
  return s;
}
function reflect(v, x, tau) {
  const a = tau * dot(v, x);
  for (let i = 0; i < v.length; i++) x[i] -= a * v[i];
}
function qr(x) {
  const {n, k} = x, w = trans(x), r = mat(k, k), qt = mat(k, n), tau = new Float64Array(k);
  const col = (a, j, i) => a.v.subarray(j * n + i, (j + 1) * n);
  for (let j = 0; j < k; j++) {
    const v = col(w, j, j), norm = Math.sqrt(dot(v, v)), head = v[0];
    if (!(norm > 0)) throw Error('singular QR');
    const diag = head < 0 ? norm : -norm;
    tau[j] = 1 - head / diag;
    for (let i = 1; i < v.length; i++) v[i] /= head - diag;
    v[0] = 1;
    r.v[j * k + j] = diag;
    for (let c = j + 1; c < k; c++) {
      const z = col(w, c, j);
      reflect(v, z, tau[j]);
      r.v[j * k + c] = z[0];
    }
  }
  for (let j = 0; j < k; j++) {
    qt.v[j * n + j] = 1;
    for (let c = j; c >= 0; c--) reflect(col(w, c, c), col(qt, j, c), tau[c]);
  }
  return [trans(qt), r];
}
function chol(a) {
  const k = a.n, c = mat(k, k);
  for (let i = 0; i < k; i++)
    for (let j = 0; j <= i; j++) {
      let v = a.v[i * k + j];
      for (let h = 0; h < j; h++) v -= c.v[i * k + h] * c.v[j * k + h];
      if (i === j && !(v > 0)) throw Error('non-SPD Hessian');
      c.v[i * k + j] = i === j ? Math.sqrt(v) : v / c.v[j * k + j];
    }
  return c;
}
function solve(a, b, upper) {
  const x = mat(b.n, b.k);
  for (let row = 0; row < a.n; row++) {
    const i = upper ? a.n - row - 1 : row;
    for (let j = 0; j < b.k; j++) {
      let v = b.v[i * b.k + j];
      for (let h = upper ? i + 1 : 0; h < (upper ? a.n : i); h++) v -= a.v[i * a.n + h] * x.v[h * b.k + j];
      x.v[i * b.k + j] = v / a.v[i * a.n + i];
    }
  }
  return x;
}
function inverse(a, upper) {
  const eye = mat(a.n, a.n);
  for (let i = 0; i < a.n; i++) eye.v[i * (a.n + 1)] = 1;
  return solve(a, eye, upper);
}
function fit(x, y, basis) {
  const [q, r] = qr(x), ri = inverse(r, true), a = mul(q, trans(ri));
  return [mul(ri, tmul(q, y)), basis ? mul(basis, a) : a];
}
function draw(i, j) {
  const k = i * 32 + j + 1;
  const a = Math.imul(k ^ (k >>> 16), 83492791) & 0x7fffffff;
  const b = Math.imul(a ^ (a >>> 13), 742193) & 0x7fffffff;
  return (b ^ (b >>> 16)) / 1073741824 - 1;
}
function fixture(job) {
  const x = mat(N, K), y = mat(N, 1), z = mat(job === 'iv' ? N : 0, L);
  const t = mat(N, 1), m0 = mat(N, 1), m1 = mat(N, 1);
  for (let i = 0; i < N; i++) {
    const xi = i * K, noise = draw(i, 15);
    for (let j = 0; j < K; j++) x.v[xi + j] = job !== 'panel' && j === 0 ? 1 :
      job === 'iv' ? draw(i, j) + .2 * draw(i, j + 4) + .35 * noise : draw(i, j);
    if (job === 'panel') {
      const u = Math.trunc(i / 200), p = i % 200;
      y.v[i] = (1 + .0001 * u) * x.v[xi] - .4 * x.v[xi + 1] + .005 * u + .005 * p + .5 * draw(i, 14);
    } else if (job === 'iv') {
      for (let j = 0; j < L; j++) z.v[i * L + j] = j === 0 ? 1 : draw(i, j);
      y.v[i] = 1.5 * x.v[xi + 1] - .75 * x.v[xi + 2] + .25 * x.v[xi + 9] + noise * (1 + .1 * draw(i, 1)) + .4 * draw(i, 16);
    } else {
      t.v[i] = Number(draw(i, 16) < .4 * x.v[xi + 1] - .2 * x.v[xi + 2]);
      m0.v[i] = .3 + .8 * x.v[xi + 1];
      m1.v[i] = m0.v[i] + (1.3 + .3 * x.v[xi + 3]);
      y.v[i] = (t.v[i] ? m1.v[i] : m0.v[i]) + .4 * noise;
    }
  }
  return {x, y, z, t, m0, m1};
}
const mix = (h, x, s) => {
  if (!Number.isFinite(x)) throw Error('nonfinite checksum input');
  return (h * 65599 + Math.trunc(s * x + (x < 0 ? -.5 : .5))) & 0x7fffffff;
};
function hash(h, a, s) {
  for (const x of a.v) h = mix(h, x, s);
  return h;
}
const group = (i, side) => side ? i % 200 : Math.trunc(i / 200);
function project(v, side) {
  const sums = new Float64Array(side ? 200 : 500), count = new Int32Array(sums.length);
  for (let i = 0; i < N; i++) { const g = group(i, side); sums[g] += v[i]; count[g]++; }
  let peak = 0;
  for (let i = 0; i < sums.length; i++) { sums[i] /= count[i]; peak = Math.max(peak, Math.abs(sums[i])); }
  for (let i = 0; i < N; i++) v[i] -= sums[group(i, side)];
  return peak;
}
function within(a) {
  const z = copy(a);
  for (let j = 0; j < a.k; j++) {
    const v = new Float64Array(N);
    let mx = 0;
    for (let i = 0; i < N; i++) { v[i] = a.v[i * a.k + j]; mx = Math.max(mx, Math.abs(v[i])); }
    let steps = 0;
    while (Math.max(project(v, false), project(v, true)) > 2e-15 * mx)
      if (++steps === 500) throw Error('within did not converge');
    for (let i = 0; i < N; i++) z.v[i * a.k + j] = v[i];
  }
  return z;
}
function panel(d) {
  const x = within(d.x), y = within(d.y), [beta, a] = fit(x, y), u = residual(x, y, beta), s = mat(500, K);
  for (let i = 0; i < N; i++)
    for (let j = 0; j < K; j++) s.v[group(i, false) * K + j] += a.v[i * K + j] * u.v[i];
  const vc = crossSym(s), scale = (500 / 499) * ((N - 1) / (N - K - 699));
  for (let i = 0; i < K * K; i++) vc.v[i] *= scale;
  return hash(hash(19, beta, 1e7), vc, 1e9);
}
function iv(d) {
  const [q] = qr(d.z), dx = tmul(q, d.x), dy = tmul(q, d.y), mx = sub(d.x, mul(q, dx));
  const [b, a] = fit(dx, dy, q), u = residual(d.x, d.y, b), w = inverse(chol(gram(q, u)), false);
  const [gamma, c] = fit(mul(w, dx), mul(w, dy), mul(q, trans(w)));
  const v = residual(d.x, d.y, gamma), wg = mul(w, tmul(q, v)).v, qa = tmul(q, u).v;
  let h = hash(hash(hash(hash(19, b, 1e7), gram(a, u), 1e9), gamma, 1e7), gram(c, v), 1e9);
  h = mix(mix(h, dot(wg, wg), 1e7), N * dot(qa, qa) / dot(u.v, u.v), 1e7);
  for (let j = 1; j < K; j++) {
    let ex = 0, rss = 0;
    for (let i = 1; i < L; i++) ex += dx.v[i * K + j] ** 2;
    for (let i = 0; i < N; i++) rss += mx.v[i * K + j] ** 2;
    h = mix(h, ex / rss * ((N - L) / (L - 1)), 1e5);
  }
  return h;
}
function state(d, beta) {
  const e = mul(d.x, beta).v, p = mat(N, 1), g = mat(N, 1), w = mat(N, 1);
  let loss = .25 * dot(beta.v, beta.v);
  for (let i = 0; i < N; i++) {
    const a = e[i], ex = Math.exp(-Math.abs(a)), den = 1 + ex;
    p.v[i] = (a < 0 ? ex : 1) / den;
    g.v[i] = (d.t.v[i] ? (a < 0 ? 1 : ex) : -(a < 0 ? ex : 1)) / den;
    w.v[i] = Math.sqrt(ex) / den;
    loss += Math.max(0, d.t.v[i] ? -a : a) + Math.log1p(ex);
  }
  return {p, g, w, loss};
}
function aipw(d) {
  let b = mat(K, 1), st = state(d, b), it;
  for (it = 0; it <= 50; it++) {
    const g = tmul(d.x, st.g), h = gram(d.x, st.w);
    for (let j = 0; j < K; j++) { g.v[j] -= .5 * b.v[j]; h.v[j * (K + 1)] += .5; }
    const ch = chol(h), step = solve(trans(ch), solve(ch, g, false), true);
    const delta = Math.max(...step.v.map(Math.abs)), peak = Math.max(...b.v.map(Math.abs));
    if (dot(step.v, g.v) <= 1e-14 * N && delta <= 1e-7 * (1 + peak)) break;
    let a = 1, ls;
    for (ls = 0; ls < 40; ls++, a *= .5) {
      const candidate = copy(b);
      for (let j = 0; j < K; j++) candidate.v[j] += a * step.v[j];
      const next = state(d, candidate);
      if (next.loss <= st.loss + 8e-16 * st.loss) { b = candidate; st = next; break; }
    }
    if (ls === 40) throw Error('line search failed');
  }
  if (it > 50) throw Error('IRLS did not converge');
  let mean = 0, ss = 0;
  for (let i = 0; i < N; i++) {
    const p = Math.max(.01, Math.min(.99, st.p.v[i]));
    const v = d.m1.v[i] - d.m0.v[i] + (d.t.v[i] ? (d.y.v[i] - d.m1.v[i]) / p : (d.m0.v[i] - d.y.v[i]) / (1 - p));
    const dd = v - mean; mean += dd / (i + 1); ss += dd * (v - mean);
  }
  return mix(mix(hash(19, b, 1e7), mean, 1e7), Math.sqrt(ss / (N - 1) / N), 1e9);
}

const [job, reps, warm] = process.argv.slice(2);
const run = {panel, iv, aipw}[job], data = fixture(job);
for (let i = 0; i < +warm; i++) run(data);
const start = process.hrtime.bigint();
let ck;
for (let i = 0; i < +reps; i++) ck = run(data);
console.log(`WORKLOAD ${job} MS ${Number(process.hrtime.bigint() - start) / 1e6 / +reps} CHECKSUM ${ck}`);
