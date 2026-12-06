// Apples-to-apples Node V8 baseline for bench/stoch (zero BigInt inside hot loops, exact 32-bit halves Xoshiro256**).
'use strict';

const SCALE53 = 1.1102230246251565e-16;
const POW53 = 9007199254740992.0;

function quant(x, scale) {
  const y = x * scale;
  return y < 0 ? Math.trunc(y - 0.5) : Math.trunc(y + 0.5);
}

function mul64(ah, al, bh, bl, out, off) {
  const a0 = al & 0xffff, a1 = al >>> 16;
  const b0 = bl & 0xffff, b1 = bl >>> 16;
  const p00 = a0 * b0;
  const mid = a1 * b0 + a0 * b1;
  const low = p00 + (mid & 0xffff) * 65536.0;
  const lo = low >>> 0;
  const hi0 = (a1 * b1 + Math.floor(mid / 65536.0) + Math.floor(low / 4294967296.0)) >>> 0;
  const hi = (hi0 + Math.imul(ah, bl) + Math.imul(al, bh)) >>> 0;
  out[off] = hi;
  out[off + 1] = lo;
}

function add64(ah, al, bh, bl, out, off) {
  const lo = al + bl;
  const carry = lo >= 4294967296.0 ? 1 : 0;
  out[off] = (ah + bh + carry) >>> 0;
  out[off + 1] = lo >>> 0;
}

function xorShr64(h, l, k, out, off) {
  out[off] = (h ^ (h >>> k)) >>> 0;
  out[off + 1] = (l ^ ((l >>> k) | (h << (32 - k)))) >>> 0;
}

const smTmp = new Uint32Array(12);
function sm64Mix(h, l, out, off) {
  xorShr64(h, l, 30, smTmp, 0);
  mul64(smTmp[0], smTmp[1], 0xBF58476D, 0x1CE4E5B9, smTmp, 2);
  xorShr64(smTmp[2], smTmp[3], 27, smTmp, 4);
  mul64(smTmp[4], smTmp[5], 0x94D049BB, 0x133111EB, smTmp, 6);
  xorShr64(smTmp[6], smTmp[7], 31, out, off);
}

const stBuf = new Uint32Array(8);
const seedTmp = new Uint32Array(8);
function seedRng(seed, stream) {
  const gh = 0x9E3779B9, gl = 0x7F4A7C15;
  const sh = seed < 0 ? 0xffffffff : 0, sl = seed >>> 0;
  const ph = 0, pl = stream >>> 0;
  add64(sh, sl, gh, gl, seedTmp, 0);
  sm64Mix(seedTmp[0], seedTmp[1], seedTmp, 2);
  add64(ph, pl, gh, gl, seedTmp, 4);
  sm64Mix((seedTmp[2] ^ seedTmp[4]) >>> 0, (seedTmp[3] ^ seedTmp[5]) >>> 0, seedTmp, 6);
  let ch = seedTmp[6], cl = seedTmp[7];
  for (let i = 0; i < 4; i++) {
    add64(ch, cl, gh, gl, seedTmp, 0);
    ch = seedTmp[0]; cl = seedTmp[1];
    sm64Mix(ch, cl, stBuf, i * 2);
  }
  if ((stBuf[0] | stBuf[1] | stBuf[2] | stBuf[3] | stBuf[4] | stBuf[5] | stBuf[6] | stBuf[7]) === 0) {
    stBuf[1] = 1;
  }
}

let outH = 0, outL = 0;
function rngStep() {
  const s0h = stBuf[0], s0l = stBuf[1];
  const s1h = stBuf[2], s1l = stBuf[3];
  const s2h = stBuf[4], s2l = stBuf[5];
  const s3h = stBuf[6], s3l = stBuf[7];
  const p5l = s1l * 5;
  const m5h = (s1h * 5 + Math.floor(p5l / 4294967296.0)) >>> 0;
  const m5l = p5l >>> 0;
  const rh = ((m5h << 7) | (m5l >>> 25)) >>> 0;
  const rl = ((m5l << 7) | (m5h >>> 25)) >>> 0;
  const p9l = rl * 9;
  outH = (rh * 9 + Math.floor(p9l / 4294967296.0)) >>> 0;
  outL = p9l >>> 0;
  const th = ((s1h << 17) | (s1l >>> 15)) >>> 0;
  const tl = (s1l << 17) >>> 0;
  const n2h = (s2h ^ s0h) >>> 0, n2l = (s2l ^ s0l) >>> 0;
  const n3h = (s3h ^ s1h) >>> 0, n3l = (s3l ^ s1l) >>> 0;
  stBuf[2] = (s1h ^ n2h) >>> 0; stBuf[3] = (s1l ^ n2l) >>> 0;
  stBuf[0] = (s0h ^ n3h) >>> 0; stBuf[1] = (s0l ^ n3l) >>> 0;
  stBuf[4] = (n2h ^ th) >>> 0;  stBuf[5] = (n2l ^ tl) >>> 0;
  stBuf[6] = ((n3l << 13) | (n3h >>> 19)) >>> 0;
  stBuf[7] = ((n3h << 13) | (n3l >>> 19)) >>> 0;
}

function nextU53() {
  rngStep();
  return outH * 2097152.0 + (outL >>> 11);
}

function makeZigTables() {
  const rCut = 3.6541528853610092;
  const vArea = 0.0049286732339746484;
  const xs = new Float64Array(257);
  const fi = new Float64Array(257);
  const ki = new Float64Array(256);
  const wi = new Float64Array(256);
  const fr = Math.exp(-0.5 * rCut * rCut);
  xs[0] = vArea / fr;
  xs[1] = rCut;
  fi[0] = 0.0;
  fi[1] = fr;
  for (let i = 2; i < 256; i++) {
    const fn = fi[i - 1] + vArea / xs[i - 1];
    xs[i] = fn >= 1.0 ? 0.0 : Math.sqrt(-2.0 * Math.log(fn));
    fi[i] = Math.exp(-0.5 * xs[i] * xs[i]);
  }
  xs[256] = 0.0;
  fi[256] = 1.0;
  for (let i = 0; i < 256; i++) {
    const xnext = i === 0 ? rCut : xs[i + 1];
    const ratio = (xnext / xs[i]) * POW53;
    ki[i] = ratio > 0.0 && ratio < POW53 ? Math.floor(ratio) : 0.0;
    wi[i] = xs[i] * SCALE53;
  }
  return { ki, wi, fi };
}

function zigSlow(ki, wi, fi, i, neg, u53) {
  let tries = 0;
  for (;;) {
    if (i === 0) {
      for (let t = 0; ; t++) {
        const u1 = (nextU53() + 1.0) * SCALE53;
        const u2 = (nextU53() + 1.0) * SCALE53;
        const tx = -Math.log(u1) / 3.6541528853610092;
        const ty = -Math.log(u2);
        if (2.0 * ty >= tx * tx || t >= 64) {
          const mag = 3.6541528853610092 + tx;
          return neg ? -mag : mag;
        }
      }
    }
    const x = u53 * wi[i];
    const u = nextU53() * SCALE53;
    const y0 = fi[i], y1 = fi[i + 1];
    if (y0 + u * (y1 - y0) < Math.exp(-0.5 * x * x) || tries >= 64) {
      return neg ? -x : x;
    }
    rngStep();
    u53 = outH * 2097152.0 + (outL >>> 11);
    i = outL & 255;
    neg = (outL >>> 8) & 1;
    if (u53 < ki[i]) {
      const mag = u53 * wi[i];
      return neg ? -mag : mag;
    }
    tries++;
  }
}

function zigNormal(ki, wi, fi) {
  rngStep();
  const u53 = outH * 2097152.0 + (outL >>> 11);
  const i = outL & 255;
  const neg = (outL >>> 8) & 1;
  if (u53 < ki[i]) {
    const mag = u53 * wi[i];
    return neg ? -mag : mag;
  }
  return zigSlow(ki, wi, fi, i, neg, u53);
}

function sortedQ(s, q) {
  const n = s.length;
  if (n <= 1) return s[0];
  const pos = q * (n - 1);
  const lo = Math.trunc(pos);
  const hi = lo + 1 < n ? lo + 1 : lo;
  return s[lo] + (pos - lo) * (s[hi] - s[lo]);
}

function runSde4d() {
  const N = 32768;
  const dt = 0.005, sdt = Math.sqrt(dt);
  const corr = [
    1.0, 0.65, -0.25, 0.15,
    0.65, 1.0, -0.15, 0.35,
    -0.25, -0.15, 1.0, -0.55,
    0.15, 0.35, -0.55, 1.0,
  ];
  const chol = new Float64Array(16);
  for (let j = 0; j < 4; j++) {
    let s = 0.0;
    for (let k = 0; k < j; k++) s += chol[j * 4 + k] * chol[j * 4 + k];
    chol[j * 4 + j] = Math.sqrt(corr[j * 4 + j] - s);
    for (let i = j + 1; i < 4; i++) {
      let s2 = 0.0;
      for (let k = 0; k < j; k++) s2 += chol[i * 4 + k] * chol[j * 4 + k];
      chol[i * 4 + j] = (corr[i * 4 + j] - s2) / chol[j * 4 + j];
    }
  }
  const l = new Float64Array(16);
  for (let i = 0; i < 16; i++) l[i] = chol[i] * sdt;
  const { ki, wi, fi } = makeZigTables();
  const term = new Float64Array(N * 4);
  const l0 = l[0], l4 = l[4], l5 = l[5], l8 = l[8], l9 = l[9], l10 = l[10], l12 = l[12], l13 = l[13], l14 = l[14], l15 = l[15];
  for (let p = 0; p < N; p++) {
    seedRng(20261206, p);
    let x0 = 1.0, x1 = 1.0, x2 = 0.5, x3 = -0.5;
    for (let k = 0; k < 200; k++) {
      const z0 = zigNormal(ki, wi, fi);
      const z1 = zigNormal(ki, wi, fi);
      const z2 = zigNormal(ki, wi, fi);
      const z3 = zigNormal(ki, wi, fi);
      const dw0 = l0 * z0;
      const dw1 = l4 * z0 + l5 * z1;
      const dw2 = (l8 * z0 + l9 * z1) + l10 * z2;
      const dw3 = ((l12 * z0 + l13 * z1) + l14 * z2) + l15 * z3;
      x0 = (x0 + (0.05 * x0) * dt) + (0.22 * x0) * dw0 + (0.5 * (0.22 * 0.22)) * x0 * (dw0 * dw0 - dt);
      x1 = (x1 + (0.03 * x1) * dt) + (0.28 * x1) * dw1 + (0.5 * (0.28 * 0.28)) * x1 * (dw1 * dw1 - dt);
      x2 = (x2 + (1.8 * (0.2 - x2)) * dt) + 0.45 * dw2;
      x3 = (x3 + (1.2 * (-0.1 - x3)) * dt) + 0.40 * dw3;
    }
    const base = p * 4;
    term[base] = x0; term[base + 1] = x1; term[base + 2] = x2; term[base + 3] = x3;
  }
  const col = new Float64Array(N);
  const parts = [];
  for (let d = 0; d < 4; d++) {
    let s = 0.0;
    for (let p = 0; p < N; p++) {
      const v = term[p * 4 + d];
      col[p] = v;
      s += v;
    }
    const mean = s / N;
    let sq = 0.0;
    for (let p = 0; p < N; p++) { const e = col[p] - mean; sq += e * e; }
    const vr = sq / (N - 1);
    col.sort();
    parts.push(quant(mean, 1e6), quant(vr, 1e6), quant(sortedQ(col, 0.5), 1e6));
  }
  return parts.join(':');
}

function runSsa200() {
  const NS = 100, M = 200, MAX_EV = 250000;
  const pop = new Int32Array(NS);
  const rKind = new Uint8Array(M);
  const rS1 = new Int32Array(M);
  const stoichSp = new Int32Array(M);
  const stoichDv = new Int32Array(M);
  const rate = new Float64Array(M);
  const prop = new Float64Array(M);
  const tau = new Float64Array(M);
  const depOff = new Int32Array(M + 1);
  const depRxn = new Int32Array(400);
  const hr = new Int32Array(M);
  const rp = new Int32Array(M);

  for (let s = 0; s < NS; s++) {
    pop[s] = 10;
    const r0 = 2 * s, r1 = 2 * s + 1;
    rKind[r0] = s === 0 ? 0 : 1;
    rS1[r0] = s === 0 ? -1 : s - 1;
    rate[r0] = s === 0 ? 12.0 : 1.0;
    stoichSp[r0] = s; stoichDv[r0] = 1;
    rKind[r1] = 1; rS1[r1] = s; rate[r1] = 1.0;
    stoichSp[r1] = s; stoichDv[r1] = -1;
  }
  let dp = 0;
  for (let j = 0; j < M; j++) {
    depOff[j] = dp;
    const s = stoichSp[j];
    const deg = 2 * s + 1;
    if (deg !== j) depRxn[dp++] = deg;
    if (s + 1 < NS) {
      const act = 2 * (s + 1);
      if (act !== j) depRxn[dp++] = act;
    }
  }
  depOff[M] = dp;

  function siftDown(pos) {
    for (;;) {
      const l = (pos << 1) + 1;
      if (l >= M) return;
      const r = l + 1;
      let best = l;
      if (r < M) {
        const rr = hr[r], rl = hr[l];
        if (tau[rr] < tau[rl] || (tau[rr] === tau[rl] && rr < rl)) best = r;
      }
      const rb = hr[best], rpos = hr[pos];
      if (tau[rb] < tau[rpos] || (tau[rb] === tau[rpos] && rb < rpos)) {
        hr[pos] = rb; hr[best] = rpos;
        rp[rb] = pos; rp[rpos] = best;
        pos = best;
      } else return;
    }
  }
  function siftUp(pos) {
    while (pos > 0) {
      const par = (pos - 1) >> 1;
      const rc = hr[pos], rpar = hr[par];
      if (tau[rc] < tau[rpar] || (tau[rc] === tau[rpar] && rc < rpar)) {
        hr[pos] = rpar; hr[par] = rc;
        rp[rpar] = pos; rp[rc] = par;
        pos = par;
      } else return;
    }
  }

  seedRng(20261206, 0);
  for (let r = 0; r < M; r++) {
    const a = rKind[r] === 0 ? rate[r] : (pop[rS1[r]] > 0 ? rate[r] * pop[rS1[r]] : 0.0);
    prop[r] = a;
    tau[r] = a > 0.0 ? -Math.log((nextU53() + 1.0) * SCALE53) / a : Infinity;
    hr[r] = r; rp[r] = r;
  }
  for (let i = (M >> 1) - 1; i >= 0; i--) siftDown(i);

  let tCur = 0.0, events = 0;
  while (events < MAX_EV) {
    const mu = hr[0];
    const tNext = tau[mu];
    if (!Number.isFinite(tNext) || tNext > 1.0e9) break;
    tCur = tNext;
    events++;
    pop[stoichSp[mu]] += stoichDv[mu];
    const anew = rKind[mu] === 0 ? rate[mu] : (pop[rS1[mu]] > 0 ? rate[mu] * pop[rS1[mu]] : 0.0);
    prop[mu] = anew;
    tau[mu] = anew > 0.0 ? tCur + (-Math.log((nextU53() + 1.0) * SCALE53) / anew) : Infinity;
    siftDown(0);
    const d0 = depOff[mu], d1 = depOff[mu + 1];
    for (let d = d0; d < d1; d++) {
      const r = depRxn[d];
      const aold = prop[r];
      const an = rKind[r] === 0 ? rate[r] : (pop[rS1[r]] > 0 ? rate[r] * pop[rS1[r]] : 0.0);
      if (an === aold) continue;
      const told = tau[r];
      prop[r] = an;
      let tf;
      if (an <= 0.0) tf = Infinity;
      else if (aold > 0.0 && Number.isFinite(told)) {
        const rem = told > tCur ? told - tCur : 0.0;
        tf = tCur + (aold / an) * rem;
        if (!Number.isFinite(tf)) tf = Infinity;
      } else {
        tf = tCur + (-Math.log((nextU53() + 1.0) * SCALE53) / an);
      }
      tau[r] = tf;
      if (tf < told) siftUp(rp[r]); else siftDown(rp[r]);
    }
  }
  let sumPop = 0;
  for (let s = 0; s < NS; s++) sumPop += pop[s];
  return `${events}:${sumPop}:${pop[0]}:${pop[25]}:${pop[50]}:${pop[75]}:${pop[99]}:${quant(tCur, 1e4)}`;
}

function runOufpt() {
  const N = 65536;
  const dt = 0.005, tMax = 400.0 * dt, sigSdt = Math.sqrt(dt);
  const { ki, wi, fi } = makeZigTables();
  const fpts = new Float64Array(N);
  let hits = 0;
  for (let p = 0; p < N; p++) {
    seedRng(20261206, p);
    let x = 0.0, fpt = -1.0;
    for (let k = 0; ; k++) {
      if (x >= 1.0) { fpt = k * dt; hits++; break; }
      if (k === 400) break;
      const z = zigNormal(ki, wi, fi);
      x = (x + (1.5 * (0.0 - x)) * dt) + sigSdt * z;
    }
    fpts[p] = fpt;
  }
  let sumH = 0.0, sumC = 0.0;
  const hbuf = new Float64Array(hits);
  let hi = 0;
  for (let p = 0; p < N; p++) {
    const v = fpts[p];
    if (v >= 0.0) { sumH += v; sumC += v; hbuf[hi++] = v; }
    else sumC += tMax;
  }
  const hprob = hits / N;
  const mfpt = hits > 0 ? sumH / hits : 0.0;
  let sq = 0.0;
  for (let i = 0; i < hits; i++) { const e = hbuf[i] - mfpt; sq += e * e; }
  const vfpt = hits > 1 ? sq / (hits - 1) : 0.0;
  const mcens = sumC / N;
  let q50 = tMax;
  if (hits > 0) { hbuf.sort(); q50 = sortedQ(hbuf, 0.5); }
  return `${hits}:${quant(hprob, 1e6)}:${quant(mfpt, 1e6)}:${quant(vfpt, 1e6)}:${quant(mcens, 1e6)}:${quant(q50, 1e6)}`;
}

function dispatch(work) {
  if (work === 'sde4d') return runSde4d();
  if (work === 'ssa200') return runSsa200();
  if (work === 'oufpt') return runOufpt();
  throw new Error('unknown workload: ' + work);
}

const work = process.argv[2];
const reps = parseInt(process.argv[4] || '3', 10);
const chk = dispatch(work);
let best = -1.0;
for (let i = 0; i < reps; i++) {
  const t0 = process.hrtime.bigint();
  const cur = dispatch(work);
  const dt = Number(process.hrtime.bigint() - t0) * 1e-6;
  if (cur !== chk) throw new Error('checksum drift');
  if (best < 0 || dt < best) best = dt;
}
console.log(`${best.toFixed(3)} ${chk}`);
