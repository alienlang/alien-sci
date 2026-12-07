'use strict';

const PI = 3.141592653589793;
const INV_SQRT2 = 0.7071067811865476;

function q6(x) {
  return Math.trunc(x < 0 ? x * 1e6 - 0.5 : x * 1e6 + 0.5);
}

function prngStep(s) {
  return (s + 2654435769) >>> 0;
}

function mix32(a) {
  a = a >>> 0;
  a = Math.imul(a ^ (a >>> 16), 2246822519) >>> 0;
  a = Math.imul(a ^ (a >>> 13), 3266489917) >>> 0;
  return (a ^ (a >>> 16)) >>> 0;
}

function buildSvCircuit() {
  const n = 18;
  const gs = [];
  for (let q = 0; q < n; q++) gs.push([1, q, 0, 0.13 * (q + 1)]);
  for (let q = 0; q < n - 1; q++) gs.push([3, q, q + 1, 0]);
  gs.push([2, 0, 0, 0.37]);
  for (let j = n - 1; j >= 0; j--) {
    gs.push([0, j, 0, 0]);
    let ang = 0.5 * PI;
    for (let k = j - 1; k >= 0; k--) {
      gs.push([4, k, j, ang]);
      ang *= 0.5;
    }
  }
  for (let j = 0; j < (n >> 1); j++) gs.push([5, j, n - 1 - j, 0]);
  for (let q = 0; q < n; q++) gs.push([2, q, 0, 0.07 * (q + 1)]);
  for (let q = 0; q < n; q++) gs.push([3, q, (q + 1) % n, 0]);
  return gs;
}

function svExec(re, im, gs) {
  const dim = re.length;
  for (let gi = 0; gi < gs.length; gi++) {
    const g = gs[gi];
    const kind = g[0], q0 = g[1], q1 = g[2], a0 = g[3];
    if (kind === 0) {
      const s = 1 << q0, step = s << 1;
      for (let base = 0; base < dim; base += step) {
        for (let i0 = base, end = base + s; i0 < end; i0++) {
          const i1 = i0 + s;
          const ar = re[i0], br = re[i1], ai = im[i0], bi = im[i1];
          re[i0] = (ar + br) * INV_SQRT2; re[i1] = (ar - br) * INV_SQRT2;
          im[i0] = (ai + bi) * INV_SQRT2; im[i1] = (ai - bi) * INV_SQRT2;
        }
      }
    } else if (kind === 1) {
      const c = Math.cos(0.5 * a0), sn = Math.sin(0.5 * a0);
      const s = 1 << q0, step = s << 1;
      for (let base = 0; base < dim; base += step) {
        for (let i0 = base, end = base + s; i0 < end; i0++) {
          const i1 = i0 + s;
          const ar = re[i0], br = re[i1], ai = im[i0], bi = im[i1];
          re[i0] = c * ar - sn * br; re[i1] = sn * ar + c * br;
          im[i0] = c * ai - sn * bi; im[i1] = sn * ai + c * bi;
        }
      }
    } else if (kind === 2) {
      const c = Math.cos(0.5 * a0), sn = Math.sin(0.5 * a0);
      const s = 1 << q0, step = s << 1;
      for (let base = 0; base < dim; base += step) {
        for (let i0 = base, end = base + s; i0 < end; i0++) {
          const i1 = i0 + s;
          const r0 = re[i0], x0 = im[i0], r1 = re[i1], x1 = im[i1];
          re[i0] = c * r0 + sn * x0; im[i0] = c * x0 - sn * r0;
          re[i1] = c * r1 - sn * x1; im[i1] = sn * r1 + c * x1;
        }
      }
    } else if (kind === 3) {
      const hi = q0 > q1 ? q0 : q1, lo = q0 > q1 ? q1 : q0;
      const shi = 1 << hi, slo = 1 << lo, st = 1 << q1;
      const offHi = q0 === hi ? shi : 0, offLo = q0 === lo ? slo : 0;
      for (let bhi = offHi; bhi < dim; bhi += (shi << 1)) {
        for (let blo = bhi + offLo, hiEnd = bhi + shi; blo < hiEnd; blo += (slo << 1)) {
          for (let i = blo, end = blo + slo; i < end; i++) {
            const j = i + st;
            const tr = re[i]; re[i] = re[j]; re[j] = tr;
            const ti = im[i]; im[i] = im[j]; im[j] = ti;
          }
        }
      }
    } else if (kind === 4) {
      const c = Math.cos(a0), sn = Math.sin(a0);
      const hi = q0 > q1 ? q0 : q1, lo = q0 > q1 ? q1 : q0;
      const shi = 1 << hi, slo = 1 << lo;
      for (let bhi = shi; bhi < dim; bhi += (shi << 1)) {
        for (let blo = bhi + slo, hiEnd = bhi + shi; blo < hiEnd; blo += (slo << 1)) {
          for (let i = blo, end = blo + slo; i < end; i++) {
            const r0 = re[i], x0 = im[i];
            re[i] = c * r0 - sn * x0; im[i] = sn * r0 + c * x0;
          }
        }
      }
    } else if (kind === 5) {
      const hi = q0 > q1 ? q0 : q1, lo = q0 > q1 ? q1 : q0;
      const shi = 1 << hi, slo = 1 << lo, delta = shi - slo;
      for (let bhi = 0; bhi < dim; bhi += (shi << 1)) {
        for (let blo = bhi + slo, hiEnd = bhi + shi; blo < hiEnd; blo += (slo << 1)) {
          for (let i = blo, end = blo + slo; i < end; i++) {
            const j = i + delta;
            const tr = re[i]; re[i] = re[j]; re[j] = tr;
            const ti = im[i]; im[i] = im[j]; im[j] = ti;
          }
        }
      }
    }
  }
}

function runSvBench(reps) {
  const dim = 1 << 18;
  const gs = buildSvCircuit();
  const re = new Float64Array(dim), im = new Float64Array(dim);
  for (let w = 0; w < 2; w++) { re.fill(0); im.fill(0); re[0] = 1.0; svExec(re, im, gs); }
  const ts = [];
  let n2 = 0, sr = 0, si = 0, plo = 0;
  for (let rep = 0; rep < reps; rep++) {
    re.fill(0); im.fill(0); re[0] = 1.0;
    const t0 = process.hrtime.bigint();
    svExec(re, im, gs);
    ts.push(Number(process.hrtime.bigint() - t0));
    if (rep === 0) {
      for (let i = 0; i < dim; i++) {
        const p = re[i] * re[i] + im[i] * im[i];
        n2 += p; sr += re[i] * ((i % 7) - 3); si += im[i] * ((i % 11) - 5);
        if (i < 4096) plo += p;
      }
    }
  }
  ts.sort((a, b) => a - b);
  console.log(`RESULT sv_qft18 ${(ts[reps >> 1] / 1e6).toFixed(6)} ${q6(n2)}:${q6(sr)}:${q6(si)}:${q6(plo)}`);
}

function popcnt32(x) {
  x = x - ((x >>> 1) & 0x55555555);
  x = (x & 0x33333333) + ((x >>> 2) & 0x33333333);
  return (Math.imul((x + (x >>> 4)) & 0x0f0f0f0f, 0x01010101) >>> 24);
}

function parity32(x) {
  x ^= x >>> 16; x ^= x >>> 8; x ^= x >>> 4;
  return (0x6996 >>> (x & 15)) & 1;
}

function prefixXor32(zw) {
  let p = (zw << 1) >>> 0;
  p ^= (p << 1) >>> 0; p ^= (p << 2) >>> 0; p ^= (p << 4) >>> 0; p ^= (p << 8) >>> 0; p ^= (p << 16) >>> 0;
  return p >>> 0;
}

function runStabOnce(kinds, q0s, q1s, nops, n, seed, outs) {
  const hw = n >> 5, rw = hw << 1;
  const xc = new Uint32Array(n * rw), zc = new Uint32Array(n * rw), rv = new Uint32Array(rw);
  const cXY = new Int32Array(n), cX = new Int32Array(n), cZ = new Int32Array(n);
  for (let q = 0; q < n; q++) {
    xc[q * rw + (q >> 5)] = (1 << (q & 31)) >>> 0;
    zc[q * rw + hw + (q >> 5)] = (1 << (q & 31)) >>> 0;
  }
  let outIdx = 0, rng = seed >>> 0;
  for (let oi = 0; oi < nops; oi++) {
    const k = kinds[oi], q0 = q0s[oi], q1 = q1s[oi];
    if (k === 0) {
      const b = q0 * rw;
      for (let w = 0; w < rw; w++) {
        const xv = xc[b + w], zv = zc[b + w];
        rv[w] ^= xv & zv; xc[b + w] = zv; zc[b + w] = xv;
      }
    } else if (k === 1) {
      const b = q0 * rw;
      for (let w = 0; w < rw; w++) {
        const xv = xc[b + w], zv = zc[b + w];
        rv[w] ^= xv & zv; zc[b + w] = zv ^ xv;
      }
    } else if (k === 2) {
      const ba = q0 * rw, bb = q1 * rw;
      for (let w = 0; w < rw; w++) {
        const a = xc[ba + w], b = zc[ba + w], c = xc[bb + w], d = zc[bb + w];
        rv[w] ^= a & d & (~(c ^ b));
        xc[bb + w] = c ^ a; zc[ba + w] = b ^ d;
      }
    } else {
      const ba = q0 * rw;
      let kw = -1, pb = 0;
      for (let w = 0; w < hw; w++) {
        const word = xc[ba + hw + w];
        if (word !== 0) { kw = w; pb = 31 - Math.clz32(word & -word); break; }
      }
      if (kw < 0) {
        let rpar = 0, cpar = 0, ycnt = 0;
        for (let w = 0; w < hw; w++) rpar ^= parity32(xc[ba + w] & rv[hw + w]);
        for (let j = 0; j < n; j++) {
          let zpref = 0;
          const bj = j * rw + hw;
          for (let w = 0; w < hw; w++) {
            const sw = xc[ba + w];
            if (sw === 0) continue;
            const xw = sw & xc[bj + w], zw = sw & zc[bj + w];
            ycnt += popcnt32(xw & zw);
            const xp = parity32(xw), zp = parity32(zw);
            if (zpref) cpar ^= xp;
            cpar ^= parity32(prefixXor32(zw) & xw);
            zpref ^= zp;
          }
        }
        outs[outIdx++] = (rpar ^ cpar ^ (ycnt >> 1)) & 1;
      } else {
        const pbit = (1 << pb) >>> 0;
        let nxy = 0, nx = 0, nz = 0;
        for (let j = 0; j < n; j++) {
          const bj = j * rw;
          const xp = (xc[bj + hw + kw] >>> pb) & 1, zp = (zc[bj + hw + kw] >>> pb) & 1;
          if (xp && zp) cXY[nxy++] = bj;
          else if (xp) cX[nx++] = bj;
          else if (zp) cZ[nz++] = bj;
        }
        const rp = (rv[hw + kw] >>> pb) & 1;
        const rpm = rp ? 0xffffffff : 0;
        for (let w = 0; w < rw; w++) {
          let mw = xc[ba + w];
          if (w === kw || w === hw + kw) mw = (mw & ~pbit) >>> 0;
          if (mw === 0) continue;
          let lv = 0, hv = 0;
          for (let k = 0; k < nxy; k++) {
            const ix = cXY[k] + w;
            const xi = xc[ix], zi = zc[ix];
            const pos = ~xi & zi, neg = xi & ~zi;
            hv = (hv ^ (lv & pos) ^ (~lv & neg)) >>> 0;
            lv = (lv ^ (pos | neg)) >>> 0;
            xc[ix] = (xi ^ mw) >>> 0; zc[ix] = (zi ^ mw) >>> 0;
          }
          for (let k = 0; k < nx; k++) {
            const ix = cX[k] + w;
            const xi = xc[ix], zi = zc[ix];
            const pos = xi & zi, neg = ~xi & zi;
            hv = (hv ^ (lv & pos) ^ (~lv & neg)) >>> 0;
            lv = (lv ^ (pos | neg)) >>> 0;
            xc[ix] = (xi ^ mw) >>> 0;
          }
          for (let k = 0; k < nz; k++) {
            const ix = cZ[k] + w;
            const xi = xc[ix], zi = zc[ix];
            const pos = xi & ~zi, neg = xi & zi;
            hv = (hv ^ (lv & pos) ^ (~lv & neg)) >>> 0;
            lv = (lv ^ (pos | neg)) >>> 0;
            zc[ix] = (zi ^ mw) >>> 0;
          }
          rv[w] = (rv[w] ^ (mw & (hv ^ rpm))) >>> 0;
        }
        rng = prngStep(rng);
        const outcome = mix32(rng) & 1;
        rv[kw] = ((rv[kw] & ~pbit) | (rp ? pbit : 0)) >>> 0;
        rv[hw + kw] = ((rv[hw + kw] & ~pbit) | (outcome ? pbit : 0)) >>> 0;
        for (let j = 0; j < n; j++) {
          const bj = j * rw;
          const sx = xc[bj + hw + kw] & pbit, sz = zc[bj + hw + kw] & pbit;
          xc[bj + kw] = ((xc[bj + kw] & ~pbit) | sx) >>> 0;
          xc[bj + hw + kw] = (xc[bj + hw + kw] & ~pbit) >>> 0;
          zc[bj + kw] = ((zc[bj + kw] & ~pbit) | sz) >>> 0;
          zc[bj + hw + kw] = (j === q0 ? (zc[bj + hw + kw] | pbit) : (zc[bj + hw + kw] & ~pbit)) >>> 0;
        }
        outs[outIdx++] = outcome;
      }
    }
  }
}

function runStabBench(reps) {
  const n = 512, ng = 5000, nops = ng + n;
  const kinds = new Int32Array(nops), q0s = new Int32Array(nops), q1s = new Int32Array(nops);
  let rng = 20261206 >>> 0;
  for (let i = 0; i < ng; i++) {
    const r1 = prngStep(rng), m1 = mix32(r1);
    const r2 = prngStep(r1), m2 = mix32(r2);
    const r3 = prngStep(r2), m3 = mix32(r3);
    kinds[i] = m1 % 3;
    const q0 = m2 % n, q10 = m3 % (n - 1);
    q0s[i] = q0; q1s[i] = q10 >= q0 ? q10 + 1 : q10;
    rng = r3;
  }
  for (let q = 0; q < n; q++) { kinds[ng + q] = 3; q0s[ng + q] = q; q1s[ng + q] = 0; }
  const outs = new Int32Array(n);
  for (let w = 0; w < 2; w++) runStabOnce(kinds, q0s, q1s, nops, n, 1234567, outs);
  const ts = [];
  let h = 2166136261 >>> 0, ones = 0;
  for (let rep = 0; rep < reps; rep++) {
    const t0 = process.hrtime.bigint();
    runStabOnce(kinds, q0s, q1s, nops, n, 1234567, outs);
    ts.push(Number(process.hrtime.bigint() - t0));
    if (rep === 0) {
      for (let i = 0; i < n; i++) { h = Math.imul((h ^ outs[i]) >>> 0, 16777619) >>> 0; ones += outs[i]; }
    }
  }
  ts.sort((a, b) => a - b);
  console.log(`RESULT stab_512 ${(ts[reps >> 1] / 1e6).toFixed(6)} ${ones}:${h}`);
}

function dmApply1q(re, im, d, q, u00r, u00i, u01r, u01i, u10r, u10i, u11r, u11i) {
  const s = 1 << q, step = s << 1;
  for (let base = 0; base < d; base += step) {
    for (let j = 0; j < s; j++) {
      const o0 = (base + j) * d, o1 = (base + j + s) * d;
      for (let c = 0; c < d; c++) {
        const i0 = o0 + c, i1 = o1 + c;
        const r0 = re[i0], x0 = im[i0], r1 = re[i1], x1 = im[i1];
        re[i0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1);
        im[i0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1);
        re[i1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1);
        im[i1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1);
      }
    }
  }
  u00i = -u00i; u01i = -u01i; u10i = -u10i; u11i = -u11i;
  for (let r = 0; r < d; r++) {
    const rd = r * d;
    for (let base = 0; base < d; base += step) {
      for (let j = 0; j < s; j++) {
        const i0 = rd + base + j, i1 = i0 + s;
        const r0 = re[i0], x0 = im[i0], r1 = re[i1], x1 = im[i1];
        re[i0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1);
        im[i0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1);
        re[i1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1);
        im[i1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1);
      }
    }
  }
}

function dmApplyCnot(re, im, d, ctrl, targ) {
  const cb = 1 << ctrl, tb = 1 << targ;
  for (let i = 0; i < d; i++) {
    if ((i & cb) && !(i & tb)) {
      const o0 = i * d, o1 = (i ^ tb) * d;
      for (let c = 0; c < d; c++) {
        let t = re[o0 + c]; re[o0 + c] = re[o1 + c]; re[o1 + c] = t;
        t = im[o0 + c]; im[o0 + c] = im[o1 + c]; im[o1 + c] = t;
      }
    }
  }
  for (let i = 0; i < d; i++) {
    if ((i & cb) && !(i & tb)) {
      const j = i ^ tb;
      for (let r = 0; r < d; r++) {
        const rd = r * d;
        let t = re[rd + i]; re[rd + i] = re[rd + j]; re[rd + j] = t;
        t = im[rd + i]; im[rd + i] = im[rd + j]; im[rd + j] = t;
      }
    }
  }
}

function dmApplyDepol(re, im, d, q, p) {
  const s = 1 << q, step = s << 1;
  const a = 1 - 0.5 * p, b = 0.5 * p, f = 1 - p;
  for (let rb = 0; rb < d; rb += step) {
    for (let rj = 0; rj < s; rj++) {
      const r0d = (rb + rj) * d, r1d = (rb + rj + s) * d;
      for (let cb = 0; cb < d; cb += step) {
        for (let cj = 0; cj < s; cj++) {
          const c0 = cb + cj, c1 = c0 + s;
          const i00 = r0d + c0, i01 = r0d + c1, i10 = r1d + c0, i11 = r1d + c1;
          const r00 = re[i00], r11 = re[i11];
          re[i00] = a * r00 + b * r11; re[i11] = b * r00 + a * r11; re[i01] *= f; re[i10] *= f;
          const x00 = im[i00], x11 = im[i11];
          im[i00] = a * x00 + b * x11; im[i11] = b * x00 + a * x11; im[i01] *= f; im[i10] *= f;
        }
      }
    }
  }
}

function dmApplyAmpDamp(re, im, d, q, g) {
  const s = 1 << q, step = s << 1, om = 1 - g, sg = Math.sqrt(om);
  for (let rb = 0; rb < d; rb += step) {
    for (let rj = 0; rj < s; rj++) {
      const r0d = (rb + rj) * d, r1d = (rb + rj + s) * d;
      for (let cb = 0; cb < d; cb += step) {
        for (let cj = 0; cj < s; cj++) {
          const c0 = cb + cj, c1 = c0 + s;
          const i00 = r0d + c0, i01 = r0d + c1, i10 = r1d + c0, i11 = r1d + c1;
          re[i00] += g * re[i11]; re[i11] *= om; re[i01] *= sg; re[i10] *= sg;
          im[i00] += g * im[i11]; im[i11] *= om; im[i01] *= sg; im[i10] *= sg;
        }
      }
    }
  }
}

function runDmOnce(re, im) {
  re.fill(0); im.fill(0); re[0] = 1.0;
  for (let l = 0; l < 30; l++) {
    for (let q = 0; q < 6; q++) {
      const th = 0.11 * (l + 1) + 0.17 * q, c = Math.cos(0.5 * th), sn = Math.sin(0.5 * th);
      dmApply1q(re, im, 64, q, c, 0, -sn, 0, sn, 0, c, 0);
    }
    for (let q = 0; q < 6; q++) {
      const th = 0.09 * (l + 1) - 0.13 * q, c = Math.cos(0.5 * th), sn = Math.sin(0.5 * th);
      dmApply1q(re, im, 64, q, c, -sn, 0, 0, 0, 0, c, sn);
    }
    for (let q = 0; q < 6; q++) dmApplyCnot(re, im, 64, q, (q + 1) % 6);
    for (let q = 0; q < 6; q++) dmApplyDepol(re, im, 64, q, 0.015);
    for (let q = 0; q < 6; q++) dmApplyAmpDamp(re, im, 64, q, 0.010);
  }
}

function runDmBench(reps) {
  const re = new Float64Array(4096), im = new Float64Array(4096);
  for (let w = 0; w < 2; w++) runDmOnce(re, im);
  const ts = [];
  let tr = 0, pur = 0, sr = 0, si = 0;
  for (let rep = 0; rep < reps; rep++) {
    const t0 = process.hrtime.bigint();
    runDmOnce(re, im);
    ts.push(Number(process.hrtime.bigint() - t0));
    if (rep === 0) {
      for (let i = 0; i < 64; i++) tr += re[i * 64 + i];
      for (let r = 0; r < 64; r++)
        for (let c = 0; c < 64; c++)
          pur += re[r * 64 + c] * re[c * 64 + r] - im[r * 64 + c] * im[c * 64 + r];
      for (let i = 0; i < 4096; i++) { sr += re[i] * ((i % 7) - 3); si += im[i] * ((i % 11) - 5); }
    }
  }
  ts.sort((a, b) => a - b);
  console.log(`RESULT dm_noisy6 ${(ts[reps >> 1] / 1e6).toFixed(6)} ${q6(tr)}:${q6(pur)}:${q6(sr)}:${q6(si)}`);
}

const wl = process.argv[2], reps = Math.max(1, parseInt(process.argv[3] || '1', 10));
if (wl === 'sv_qft18') runSvBench(reps);
else if (wl === 'stab_512') runStabBench(reps);
else if (wl === 'dm_noisy6') runDmBench(reps);
else process.exit(2);
