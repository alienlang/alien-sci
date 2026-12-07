// Standalone V8 implementation. Vectors are contiguous Float64Arrays.
'use strict';
const { Worker, isMainThread, parentPort } = require('node:worker_threads');
const { exp, log, sqrt, cos, min, max, abs, trunc, imul } = Math;
const D = 16, OBS = 24, NP = 2048, BASE = 2166136261;
const arr = n => new Float64Array(n);
const gamma = 0x9e3779b97f4a7c15n;
const mask64 = (1n << 64n) - 1n;
function mix(s) {
  s = ((s ^ (s >> 30n)) * 0xbf58476d1ce4e5b9n) & mask64;
  s = ((s ^ (s >> 27n)) * 0x94d049bb133111ebn) & mask64;
  return s ^ (s >> 31n);
}
class Rng {
  constructor(s) { this.s = s & mask64; }
  unit() { this.s = (this.s + gamma) & mask64; return Number(mix(this.s) >> 11n) * 2 ** -53; }
  normal() { return sqrt(-2 * log(1 - this.unit())) * cos(6.283185307179586 * (1 - this.unit())); }
}
function quant(x, h) {
  if (!Number.isFinite(x) || abs(x) > 1e12) throw Error('nonfinite benchmark lane');
  return imul(h ^ trunc(100000 * x), 16777619) >>> 0;
}
function hash(x, h) { for (const v of x) h = quant(v, h); return h; }
function design(n, use) {
  const x = arr(use ? n * OBS : 0);
  for (let k = 0; k < x.length; k++) {
    const j = trunc(k / n), i = k % n;
    x[k] = 0.125 * (((j + 1) * (i + 1) + 3 * (j % 7)) % 17 - 8);
  }
  return x;
}
function evalModel(x, q) {
  const n = q.length, g = arr(n);
  let s = 0, lp = 0;
  for (let i = 0; i < n; i++) s += q[i];
  const mu = (0.6 / (0.4 + 0.6 * n)) * s;
  for (let i = 0; i < n; i++) { g[i] = 2.5 * (mu - q[i]); lp += (0.5 * q[i]) * g[i]; }
  for (let off = 0; off < x.length; off += n) {
    const y = ((off / n) * 5) % 11 < 6 ? 1 : -1;
    let z = 0;
    for (let i = 0; i < n; i++) z += x[off + i] * q[i];
    z *= y;
    const u = exp(z < 0 ? z : -z);
    lp += (z < 0 ? z : 0) - log(1 + u);
    const a = y * ((z < 0 ? 1 : u) / (1 + u));
    for (let i = 0; i < n; i++) g[i] += a * x[off + i];
  }
  return [lp, g];
}
function dot(a, p, v) {
  let x = 0;
  for (let i = 0; i < v.length; i++) x += a[i] * (p[i] * v[i]);
  return x;
}
function forward(x, y, r, v) {
  const a = dot(r, x.p, v), b = dot(r, y.p, v);
  return Number.isFinite(a) && Number.isFinite(b) && a > 0 && b > 0;
}
function leaf(x, o, eps) {
  const q = arr(8), p = arr(8), h = 0.5 * eps;
  for (let i = 0; i < 8; i++) { p[i] = x.p[i] + h * x.g[i]; q[i] = x.q[i] + eps * (o.v[i] * p[i]); }
  const [lp, g] = evalModel(o.f, q);
  for (let i = 0; i < 8; i++) p[i] += h * g[i];
  const w = (lp - o.lp) + (o.k - 0.5 * dot(p, p, o.v)), y = { q, p, g, lp };
  return { lo: y, hi: y, pick: y, rho: p, peak: w, mass: 1,
    alpha: !Number.isFinite(w) ? 0 : w >= 0 ? 1 : exp(w), steps: 1, valid: Number.isFinite(w) && w >= -1000 };
}
function reject(a, b) { a.alpha += b.alpha; a.steps += b.steps; a.valid = false; return a; }
function merge(a, b, v, rng, back, outer) {
  const l = back ? b : a, r = back ? a : b;
  const peak = max(a.peak, b.peak), u = a.mass * exp(a.peak - peak), w = b.mass * exp(b.peak - peak), mass = u + w;
  const den = outer ? u : mass, uniform = 1 - rng.unit();
  const rho = arr(8), ra = arr(8), rb = arr(8);
  for (let i = 0; i < 8; i++) {
    rho[i] = l.rho[i] + r.rho[i]; ra[i] = l.rho[i] + r.lo.p[i]; rb[i] = l.hi.p[i] + r.rho[i];
  }
  return { lo: l.lo, hi: r.hi, pick: w >= den || uniform * den < w ? b.pick : a.pick,
    rho, peak, mass, alpha: a.alpha + b.alpha, steps: a.steps + b.steps,
    valid: forward(l.lo, r.hi, rho, v) && forward(l.lo, r.lo, ra, v) && forward(l.hi, r.hi, rb, v) };
}
function build(x, o, eps, depth, rng, back) {
  if (depth === 0) return leaf(x, o, eps);
  const a = build(x, o, eps, depth - 1, rng, back);
  if (!a.valid) return a;
  const b = build(back ? a.lo : a.hi, o, eps, depth - 1, rng, back);
  return b.valid ? merge(a, b, o.v, rng, back, false) : reject(a, b);
}
function update(x, v, f, eps, rng) {
  const p = arr(8);
  for (let i = 0; i < 8; i++) p[i] = rng.normal() / sqrt(v[i]);
  const o = { v, f, k: 0.5 * dot(p, p, v), lp: x.lp }, t = { q: x.q, p, g: x.g, lp: x.lp };
  let a = { lo: t, hi: t, pick: t, rho: p, peak: 0, mass: 1, alpha: 0, steps: 0, valid: true };
  for (let j = 0; j < 8 && a.valid; j++) {
    const back = 1 - rng.unit() < 0.5, b = build(back ? a.lo : a.hi, o, back ? -eps : eps, j, rng, back);
    a = b.valid ? merge(a, b, v, rng, back, true) : reject(a, b);
  }
  return a;
}
function clamp(x, lo, hi) { return min(hi, max(lo, x)); }
function chain(id, logistic) {
  const f = design(8, logistic), v = arr(8).fill(1), q = arr(8).fill([-0.6, -0.2, 0.2, 0.6][id]);
  const [lp, g] = evalModel(f, q);
  const draws = arr(8000), mean = arr(8), m2 = arr(8);
  const rng = new Rng(mix((1234n + gamma * BigInt(id + 1)) & mask64));
  let x = { q, g, lp }, eps = 0.08, avg = log(eps), center = avg + 2.302585092994046, err = 0;
  let lo = 75, hi = 100, count = 0, da = 0;
  for (let j = 0; j < 1500; j++) {
    const tr = update(x, v, f, eps, rng);
    x = tr.pick;
    if (j >= 500) { draws.set(x.q, 8 * (j - 500)); continue; }
    const i = ++da, eta = 1 / (i + 10);
    err = (1 - eta) * err + eta * (0.8 - tr.alpha / tr.steps);
    const z = clamp(center - (sqrt(i) / 0.05) * err, -20, 8), w = 1 / sqrt(i * sqrt(i));
    avg = w * z + (1 - w) * avg;
    eps = exp(j + 1 === 500 ? avg : z);
    if (j >= lo && j < hi) {
      count++;
      for (let k = 0; k < 8; k++) { const d = x.q[k] - mean[k]; mean[k] += d / count; m2[k] += d * (x.q[k] - mean[k]); }
      if (j + 1 === hi) {
        for (let k = 0; k < 8; k++) {
          const den = count + 5, t = (count / den) * (m2[k] / (count - 1)) + 0.005 / den;
          if (Number.isFinite(t) && t > 0) v[k] = clamp(t, 1e-8, 1e8);
        }
        mean.fill(0); m2.fill(0);
        eps = exp(avg); avg = clamp(log(eps), -20, 8); center = avg + 2.302585092994046; err = 0; count = 0; da = 0;
        const span = 2 * (hi - lo); lo = hi; hi = lo + 3 * span >= 450 ? 450 : lo + span;
      }
    }
  }
  return [draws, v, eps];
}
function resultChains(rows) {
  let h = BASE, summary = BASE;
  for (const [draws, v, eps] of rows) h = quant(eps, hash(v, hash(draws, h)));
  for (let d = 0; d < 8; d++) {
    let m = 0, ss = 0;
    for (const [draws] of rows) for (let i = d; i < draws.length; i += 8) {
      const x = draws[i]; m += x; ss += x * x;
    }
    m /= 4000;
    const sd = sqrt(ss / 4000 - m * m);
    summary = quant(Math.floor(4 * sd + 0.5), quant(Math.floor(4 * m + 0.5), summary));
  }
  return [summary, h];
}
const rb = i => D + i * (i + 1) / 2;
function advi() {
  const f = design(D, true), rng = new Rng(671n), p = D + D * (D + 1) / 2;
  const x = arr(p), m1 = arr(p), m2 = arr(p), hist = arr(600), diag = arr(D), cov = arr(D * D), eps = arr(D), q = arr(D);
  for (let i = 0; i < D; i++) x[rb(i) + i] = log(0.8);
  let b1 = 1, b2 = 1;
  for (let k = 0; k < 600; k++) {
    const grad = arr(p);
    let elbo = 0;
    for (let i = 0; i < D; i++) diag[i] = exp(x[rb(i) + i]);
    for (let sample = 0; sample < 8; sample++) {
      const pos = sample % 2 === 0, sign = pos ? 1 : -1;
      if (pos) for (let i = 0; i < D; i++) eps[i] = rng.normal();
      for (let i = 0; i < D; i++) {
        const base = rb(i);
        let z = diag[i] * eps[i];
        for (let j = 0; j < i; j++) z += x[base + j] * eps[j];
        q[i] = x[i] + sign * z;
      }
      const [lp, g] = evalModel(f, q);
      elbo += 0.125 * lp;
      for (let i = 0; i < D; i++) {
        const base = rb(i), a = 0.125 * g[i], z = sign * a;
        grad[i] += a; grad[base + i] += (z * eps[i]) * diag[i];
        for (let j = 0; j < i; j++) grad[base + j] += z * eps[j];
      }
    }
    elbo += 1.4189385332046727 * D;
    for (let i = 0; i < D; i++) { const j = rb(i) + i; elbo += x[j]; grad[j] += 1; }
    hist[k] = elbo;
    b1 *= 0.9; b2 *= 0.999;
    for (let i = 0, row = 0; i < p; i++) {
      const a = grad[i];
      m1[i] = 0.9 * m1[i] + 0.1 * a; m2[i] = 0.999 * m2[i] + ((1 - 0.999) * a) * a;
      x[i] += 0.01 * ((m1[i] / (1 - b1)) / (sqrt(m2[i] / (1 - b2)) + 1e-8));
      if (row < D && i === rb(row) + row) { x[i] = clamp(x[i], -30, 30); row++; }
    }
  }
  for (let i = 0; i < D; i++) diag[i] = exp(x[rb(i) + i]);
  for (let i = 0; i < D; i++) for (let j = 0; j < D; j++) {
    let v = 0;
    for (let k = 0; k <= min(i, j); k++) v += (k === i ? diag[i] : x[rb(i) + k]) * (k === j ? diag[j] : x[rb(j) + k]);
    cov[i * D + j] = v;
  }
  for (let i = 0; i < D; i++) diag[i] = sqrt(cov[i * D + i]);
  return hash(hist, hash(cov, hash(diag, hash(x.subarray(0, D), BASE))));
}
function quad(x) { return (-0.5 * x) * x; }
function densities(x, p, off) {
  const q = x[off], y = quad(q * 0.25), a = quad(q + 4), b = quad(q - 4);
  p[0] = ((y + quad(x[off + 1])) + quad(x[off + 2])) + quad(x[off + 3]);
  p[1] = ((max(a, b) - 0.5568528194400547) + log(1 + exp(min(a, b) - max(a, b)))) - y;
}
function moments(ll, beta, prev, peak) {
  let sum = 0, ss = 0;
  const delta = beta - prev;
  for (let j = 0; j < NP; j++) { const w = exp(delta * (ll[j] - peak)); sum += w; ss += w * w; }
  return { beta, sum, ess: sum * sum / ss };
}
function smc() {
  let x = arr(NP * 4), y = arr(NP * 4), rng = new Rng(229n);
  const ll = arr(NP), prior = arr(NP), yll = arr(NP), yp = arr(NP), z = arr(2), q = arr(4);
  for (let j = 0; j < NP; j++) {
    for (let i = 0; i < 4; i++) x[4 * j + i] = (i === 0 ? 4 : 1) * rng.normal();
    densities(x, z, j * 4); prior[j] = z[0]; ll[j] = z[1];
  }
  const path = [0], hist = [];
  rng = new Rng(224n);
  let beta = 0, evidence = 0;
  for (let i = 0; i < 16 && beta < 1; i++) {
    let peak = -Infinity;
    for (const v of ll) peak = max(v, peak);
    let w = moments(ll, 1, beta, peak);
    if (w.ess < 0.8 * NP) {
      w = { beta, sum: NP, ess: NP };
      let hi = 1;
      for (let j = 0; j < 40; j++) {
        const mid = 0.5 * (w.beta + hi);
        if (mid === w.beta || mid === hi) break;
        const a = moments(ll, mid, beta, peak);
        if (a.ess >= 0.8 * NP) w = a; else hi = mid;
      }
    }
    const delta = w.beta - beta, spacing = w.sum / NP;
    if (!(delta > 0)) throw Error('no positive temperature increment');
    evidence += delta * peak + log(spacing); beta = w.beta; path.push(beta); hist.push(w.ess);
    const u = rng.unit();
    let cdf = exp(delta * (ll[0] - peak));
    for (let j = 0, k = 0; j < NP; j++) {
      while (k + 1 < NP && cdf < w.sum && (j + u) * spacing >= cdf) cdf += exp(delta * (ll[++k] - peak));
      y.set(x.subarray(4 * k, 4 * k + 4), 4 * j); yp[j] = prior[k]; yll[j] = ll[k];
    }
    for (let j = 0; j < NP; j++) for (let k = 0; k < 3; k++) {
      for (let d = 0; d < 4; d++) q[d] = y[4 * j + d] + 1.35 * rng.normal();
      densities(q, z, 0);
      if ((z[0] - yp[j]) + beta * (z[1] - yll[j]) > log(1 - rng.unit())) { y.set(q, 4 * j); yp[j] = z[0]; yll[j] = z[1]; }
    }
    [x, y] = [y, x]; prior.set(yp); ll.set(yll);
  }
  if (beta !== 1) throw Error('temperature did not reach 1');
  return hash(hist, hash(path, quant(evidence, hash(x, BASE))));
}
if (!isMainThread) {
  parentPort.on('message', ([id, logistic]) => {
    const row = chain(id, logistic);
    parentPort.postMessage(row, [row[0].buffer, row[1].buffer]);
  });
} else {
  async function main() {
    const w = process.argv[2], isNuts = /^(gauss|logit)[14]$/.test(w);
    if (!isNuts && w !== 'advi' && w !== 'smc') throw Error('unknown benchmark workload');
    const workers = isNuts && w.endsWith('4') ? Array.from({ length: 4 }, () => new Worker(__filename)) : [];
    const logistic = w.startsWith('logit');
    const once = async () => {
      if (!isNuts) { const h = w === 'advi' ? advi() : smc(); return [h, h]; }
      const rows = workers.length ? await Promise.all(workers.map((worker, id) => new Promise((resolve, reject) => {
        worker.once('message', resolve); worker.once('error', reject); worker.postMessage([id, logistic]);
      }))) : [0, 1, 2, 3].map(id => chain(id, logistic));
      return resultChains(rows);
    };
    try {
      for (let i = 0; i < 3; i++) await once();
      const t = process.hrtime.bigint(), [h, full] = await once();
      console.log(`CHECK ${h} ${full} NS ${process.hrtime.bigint() - t}`);
    } finally { await Promise.all(workers.map(w => w.terminate())); }
  }
  main().catch(e => { console.error(e); process.exitCode = 1; });
}
