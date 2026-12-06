// JavaScript benchmark arm, using 30-bit Myers words to avoid boxing BigInts.
'use strict';
const fs = require('node:fs');
const path = require('node:path');
const { hrtime } = require('node:process');
const N = 1000, W = N + 1, WORDS = Math.ceil(N / 30), MASK = 0x3fffffff;
const INIT = 2166136261, NEG = -1000000;
const mix = (h, v) => Math.imul(h ^ v, 16777619) >>> 0;

function smith(q, r, h, trace) {
  const mat = new Int32Array(W), ins = new Int32Array(W).fill(NEG), del = new Int32Array(W).fill(NEG);
  let high = 0, hi = 0, hj = 0, hs = 1;
  for (let i = 1; i <= N; i++) {
    let um = 0, ui = NEG, ud = NEG;
    let lm = 0, li = NEG, ld = NEG;
    for (let j = 1; j <= N; j++) {
      const md = um >= ui && um >= ud ? 1 : ui >= ud ? 2 : 3;
      const m = (md === 1 ? um : md === 2 ? ui : ud) + (q[i-1] === r[j-1] ? 2 : -3);
      um = mat[j]; ui = ins[j]; ud = del[j];
      const ia = um - 5, ib = ui - 1, ic = ud - 5;
      const da = lm - 5, db = li - 5, dc = ld - 1;
      const ip = ia >= ib && ia >= ic ? 1 : ib >= ic ? 2 : 3;
      const dp = da >= db && da >= dc ? 1 : db >= dc ? 2 : 3;
      lm = m > 0 ? m : 0;
      li = ip === 1 ? ia : ip === 2 ? ib : ic;
      ld = dp === 1 ? da : dp === 2 ? db : dc;
      mat[j] = lm; ins[j] = li; del[j] = ld;
      trace[i*W+j] = (m > 0 ? md : 0) | (ip << 2) | (dp << 4);
      if (lm > high && lm >= li && lm >= ld) { hi = i; hj = j; hs = 1; high = lm; }
      else if (li > high && li >= ld) { hi = i; hj = j; hs = 2; high = li; }
      else if (ld > high) { hi = i; hj = j; hs = 3; high = ld; }
    }
  }
  h = mix(mix(mix(h, high), hi), hj);
  let cols = 0, count = 0, op = 0;
  for (;;) {
    const parent = (trace[hi * W + hj] >> (2 * (hs - 1))) & 3;
    if (!parent) break;
    if (hs !== 3) hi--;
    if (hs !== 2) hj--;
    const c = hs === 2 ? 73 : hs === 3 ? 68 : q[hi] === r[hj] ? 61 : 88;
    if (count && c !== op) { h = mix(mix(h, count), op); count = 0; }
    count++; cols++; op = c; hs = parent;
  }
  if (count) h = mix(mix(h, count), op);
  return mix(mix(mix(h, hi), hj), cols);
}

function myers(q, r, h) {
  const eq = new Int32Array(256 * WORDS);
  const pv = new Int32Array(WORDS).fill(MASK), mv = new Int32Array(WORDS);
  for (let i = 0; i < N; i++) eq[q[i] * WORDS + Math.floor(i / 30)] |= 1 << (i % 30);
  let dist = N;
  for (let j = 0; j < N; j++) {
    let hin = 1;
    const off = r[j] * WORDS;
    for (let b = 0; b < WORDS; b++) {
      const e = eq[off + b], p = pv[b], m = mv[b];
      const xv = e | m, eh = e | (hin < 0 ? 1 : 0);
      const xh = (((eh & p) + p) ^ p) | eh;
      let hp = m | ~(xh | p), hm = p & xh;
      const bit = b === WORDS - 1 ? (N - 1) % 30 : 29;
      const hout = ((hp >> bit) & 1) - ((hm >> bit) & 1);
      hp = (hp << 1) | (hin > 0 ? 1 : 0);
      hm = (hm << 1) | (hin < 0 ? 1 : 0);
      pv[b] = (hm | ~(xv | hp)) & MASK;
      mv[b] = hp & xv;
      hin = hout;
    }
    dist += hin;
  }
  return mix(mix(h, dist), N);
}

const codes = new Int8Array(256).fill(-1);
for (let i = 0; i < 4; i++) {
  codes['ACGT'.charCodeAt(i)] = codes['acgt'.charCodeAt(i)] = i;
}

function sketch(s, h, keys, positions) {
  let f = 0, r = 0, front = 0, tail = 0, run = 0, last = -1;
  for (let j = 0; j < N; j++) {
    const c = codes[s[j]];
    if (c < 0) { f = r = front = tail = run = 0; last = -1; continue; }
    f = ((f << 2) | c) & MASK;
    r = (r >> 2) | ((3 - c) << 28);
    if (++run < 15) continue;
    const p = j - 14, k = r < f ? r : f;
    if (front < tail && (positions[front % 10] >> 1) <= p - 10) front++;
    while (front < tail && keys[(tail - 1) % 10] > k) tail--;
    keys[tail % 10] = k;
    positions[tail++ % 10] = 2 * p + (r < f ? 1 : 0);
    const win = positions[front % 10];
    if (run >= 24 && (win >> 1) !== last) {
      last = win >> 1;
      h = mix(mix(mix(h, last), keys[front % 10]), win & 1);
    }
  }
  return h;
}

function fastq(data) {
  const keys = new Int32Array(10), pos = new Int32Array(10);
  let p = 0, h = INIT;
  for (let i = 0; i < 10000; i++) {
    const end = data.indexOf(10, p), se = data.indexOf(10, end + 1), qe = data.indexOf(10, se + 3);
    if (data[p] !== 64 || end <= p + 1 || data[p+1] <= 32 || se - end !== W ||
        data[se+1] !== 43 || data[se+2] !== 10 || qe - se - 3 !== N) throw Error('bad FASTQ fixture');
    for (let k = p + 1; k < end; k++) if (data[k] < 32 || data[k] > 126) throw Error('bad header');
    for (let k = 0; k < N; k++) {
      const c = data[end + 1 + k] & 223, q = data[se + 3 + k];
      if (c < 65 || c > 90 || q < 33 || q > 126) throw Error('bad read or quality');
    }
    h = sketch(data.subarray(end+1, se), mix(mix(mix(mix(h, end-p-1), N), data[se+3]), data[qe-1]), keys, pos);
    p = qe + 1;
  }
  if (p !== data.length) throw Error('trailing FASTQ bytes');
  return h;
}

const pairs = fs.readFileSync(path.join(process.argv[2], 'pairs.bin'));
const reads = fs.readFileSync(path.join(process.argv[2], 'reads.fq'));
if (pairs.length !== 4000000) throw Error('bad pair fixture');
const trace = new Uint8Array(W * W);
let a = INIT, b = INIT;
const s = hrtime.bigint();
for (let i = 0; i < 400000; i += 2000) a = smith(pairs.subarray(i, i+N), pairs.subarray(i+N, i+2000), a, trace);
const t = hrtime.bigint();
for (let i = 0; i < pairs.length; i += 2000) b = myers(pairs.subarray(i, i+N), pairs.subarray(i+N, i+2000), b);
const u = hrtime.bigint();
const c = fastq(reads);
const v = hrtime.bigint();
console.log(`${t-s} ${u-t} ${v-u} ${a} ${b} ${c}`);
