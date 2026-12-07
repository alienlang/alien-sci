// Matched typed-array benchmark. Number represents all checksum integers exactly.
'use strict';
const { performance } = require('node:perf_hooks');
const N = 64, S = 32;
const mix = (h, x) => (65599 * h + Math.floor(0.5 + 1e6 * (x + 10000.0))) % 1000000007;
const em = (x) => -Math.expm1(-x);
const loss = (x) => -Math.log1p(-x);

function sweep(u, out, inv, up, r) {
  for (let row = 0; row < N; row++) {
    let p = 0.0;
    for (let i = 0; i < N; i++) {
      const j = row * N + i, x = u[j], a = row ? u[j - N] : 0, b = row + 1 < N ? u[j + N] : 0;
      p = inv[i] * ((x + r * ((a - x) + (b - x))) + r * p);
      out[i * N + row] = p;
    }
    p = 0.0;
    for (let i = N - 1; i >= 0; i--) {
      const j = i * N + row;
      p = out[j] + up[i] * p;
      out[j] = p;
    }
  }
}

function adi(steps) {
  const u = new Float64Array(N * N), v = new Float64Array(N * N);
  const inv = new Float64Array(N), up = new Float64Array(N);
  const dx = 1.0 / (N + 1), r = (0.5 * 0.000035 / dx) / dx;
  let p = 0.0;
  for (let i = 0; i < N; i++) {
    inv[i] = 1.0 / (1.0 + r * (2.0 - p));
    p = up[i] = r * inv[i];
  }
  for (let i = 0; i < N * N; i++) u[i] = (i % 97 + 1) / 97.0;
  for (let i = 0; i < steps; i++) {
    sweep(u, v, inv, up, r);
    sweep(v, u, inv, up, r);
  }
  let h = 0;
  for (const x of u) h = mix(h, x);
  return h;
}

function enclosure(k, h) {
  const w = new Float64Array(S * (S + 1));
  const j = new Float64Array(S), q = new Float64Array(S), t = new Float64Array(S), eps = new Float64Array(S);
  const f = 1.0 / (S - 1);
  for (let i = 0; i < S; i++) {
    const fixed = i % 5 !== 0, o = i * (S + 1);
    t[i] = 285.0 + (i * 17 + k * 7) % 43;
    eps[i] = 0.55 + 0.025 * (i % 11);
    const e = fixed ? eps[i] : 0.0;
    let sum = 0.0;
    for (let a = 0; a < S; a++) {
      if (i !== a) sum += f;
      w[o + a] = -(1.0 - e) * f;
    }
    w[o + i] = e + (1.0 - e) * sum;
    const z = t[i] * t[i];
    w[o + S] = fixed ? e * ((5.670374419e-8 * z) * z) : 0.5 * ((i + k) % 13 - 6);
  }
  for (let a = 0; a < S; a++) {
    const src = a * (S + 1);
    for (let i = a + 1; i < S; i++) {
      const dst = i * (S + 1), factor = w[dst + a] / w[src + a];
      if (factor !== 0) for (let b = a + 1; b <= S; b++) w[dst + b] -= factor * w[src + b];
    }
  }
  for (let i = S - 1; i >= 0; i--) {
    const o = i * (S + 1);
    let v = w[o + S];
    for (let a = i + 1; a < S; a++) v -= w[o + a] * j[a];
    j[i] = v / w[o + i];
  }
  for (let i = 0; i < S; i++) {
    for (let a = 0; a < S; a++) if (i !== a) q[i] += f * (j[i] - j[a]);
    if (i % 5 === 0) t[i] = Math.sqrt(Math.sqrt(j[i] + (1.0 - eps[i]) * ((0.5 * ((i + k) % 13 - 6)) / eps[i]))) / 0.015431314912411889;
  }
  for (const x of j) h = mix(h, x);
  for (const x of q) h = mix(h, x);
  for (const x of t) h = mix(h, x);
  return h;
}

function cross(a, b) {
  if (b === 0) return em(a);
  let pa = a * Math.exp(-a), pb = Math.exp(-b);
  let ca = em(a), cb = em(b) / b, sum = 0.0, corr = 0.0;
  const end = Math.trunc(18.0 + (b + 12.0 * Math.sqrt(b + 1.0)));
  for (let i = 0; i < end && ca > 0.0 && cb > 0.0; i++) {
    const d = ca * cb - corr, v = sum + d;
    corr = (v - sum) - d;
    sum = v;
    ca -= pa;
    cb -= pb;
    pa *= a / (i + 2.0);
    pb *= b / (i + 2.0);
  }
  return sum;
}

function effectiveness(kind, n, c) {
  if (c === 0) return em(n);
  switch (kind) {
    case 0: {
      const d = 1.0 - c;
      if (d === 0.0) return n / (1.0 + n);
      const z = em(n * d) / d;
      return z / (1.0 + c * z);
    }
    case 1: return em(n * (1.0 + c)) / (1.0 + c);
    case 2: {
      const d = Math.sqrt(1.0 + c * c), z = em(n * d);
      return 2.0 * z / ((1.0 + c) * z + d * (2.0 - z));
    }
    case 3: return cross(n, n * c);
    case 4: return em(c * em(n)) / c;
    default: return em(em(c * n) / c);
  }
}

function crossInverse(e, c) {
  let lo = 0.0, hi = 2.0 * e;
  for (;;) {
    const y = cross(hi, hi * c);
    if (y === e) return hi;
    if (y > e) break;
    if (hi === 512) return -1.0;
    lo = hi;
    hi = Math.min(512, 2.0 * hi);
  }
  for (let left = 60; ; left--) {
    const x = 0.5 * (lo + hi), y = cross(x, x * c);
    if (left === 0 || x === lo || x === hi || y === e) return x;
    if (y < e) lo = x; else hi = x;
  }
}

function inverse(kind, e, c) {
  if (c === 0.0) return loss(e);
  switch (kind) {
    case 0: {
      const a = e / (1.0 - c * e), d = 1.0 - c;
      return d === 0.0 ? a : loss(a * d) / d;
    }
    case 1: return loss(e * (1.0 + c)) / (1.0 + c);
    case 2: {
      const d = Math.sqrt(1.0 + c * c), z = 2.0 - e * ((1.0 + c) - d);
      return loss((2.0 * (e * d)) / z) / d;
    }
    case 3: return crossInverse(e, c);
    case 4: return loss(loss(c * e) / c);
    default: return loss(c * loss(e)) / c;
  }
}

function planck(lt) {
  const x = 14387.768775039337 / lt, scale = 0.15398973382026504;
  if (x <= 1.0) {
    const z = x * x;
    const b = -1.784042261222412e-14 + z * 4.088600979179926e-16;
    const c = -3.522793425791662e-11 + z * (7.872080312167458e-13 + z * b);
    const d = -7.515632515632516e-8 + z * (1.6059043836821615e-9 + z * c);
    const e = -0.0001984126984126984 + z * (3.6743092298647854e-6 + z * d);
    return 1.0 - scale * ((z * x) * ((0.3333333333333333 - 0.125 * x) + z * (0.016666666666666666 + z * e)));
  }
  const e = Math.exp(-x);
  let en = e, sum = 0.0, corr = 0.0;
  for (let n = 1; n <= 64; n++) {
    const ff = n * n, z = x * n, p = 6.0 + z * (6.0 + z * (3.0 + z));
    const v = en * p / (ff * ff), d = v - corr, w = sum + d;
    corr = (w - sum) - d;
    sum = w;
    if (v < 2e-18) break;
    en *= e;
  }
  return scale * sum;
}

const ratios = [0.0, 0.25, 0.5, 0.999999, 1.0];
function rating(i, h) {
  const kind = i % 6, c = ratios[i % 5], n = (i % 471 + 1) / 400.0;
  const e = effectiveness(kind, n, c);
  return mix(mix(mix(h, e), inverse(kind, e, c)), planck(1900.0 + i * 17 % 21000));
}

function work(w) {
  let h = 0;
  if (w === 'adi') return adi(200);
  if (w === 'radiosity') for (let i = 0; i < 100; i++) h = enclosure(i, h);
  else if (w === 'rating') for (let i = 0; i < 20000; i++) h = rating(i, h);
  else throw new Error('unknown workload');
  return h;
}

const w = process.argv[2];
// Call the same hot kernels at least 500 times before the complete untimed warmup.
let burn = 0;
for (let i = 0; i < 550; i++) {
  const x = w === 'adi' ? adi(1) : w === 'radiosity' ? enclosure(i, burn) : rating(i, burn);
  burn = (burn + x) % 1000000007;
}
if (!Number.isFinite(burn)) throw new Error('invalid warmup');
const warm = work(w), t0 = performance.now(), checksum = work(w);
const ns = Math.round((performance.now() - t0) * 1e6);
if (warm !== checksum) throw new Error('checksum changed after warmup');
console.log(`${w} ${ns} ${checksum}`);
