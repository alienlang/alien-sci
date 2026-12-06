#!/usr/bin/env node
// bench/raytrace/raytrace_js.js -- Node.js baseline for bench/raytrace (exp.mesh + exp.bvh + exp.raytrace).
//
// Same algorithms (stackless skip-link traversal included) and floating-point evaluation order as raytrace_c.c and lib/exp/{bvh_build,bvh,raytrace}.aln;
// the RGBA output is bit-identical. Multi-core rendering uses worker_threads over SharedArrayBuffers (the BVH is
// built once on the main thread and shared read-only; rows are claimed with Atomics.add).
//
// Usage: node raytrace_js.js build <mesh.stl> <rounds>
//        node raytrace_js.js render <scene.stl> <out.rgba> <width> <height> <spp> <depth> <threads>
'use strict';
const fs = require('fs');
const { Worker, isMainThread, workerData, parentPort } = require('worker_threads');

function loadSTL(path) {
  const buf = fs.readFileSync(path);
  if (buf.length < 84) return null;
  const nt = buf.readUInt32LE(80);
  if (84 + 50 * nt !== buf.length) return null;
  const pos = new Float64Array(9 * nt), mat = new Int32Array(nt);
  for (let k = 0; k < nt; k++) {
    const o = 84 + 50 * k;
    for (let j = 0; j < 9; j++) pos[9 * k + j] = buf.readFloatLE(o + 12 + 4 * j);
    mat[k] = buf.readUInt16LE(o + 48);
  }
  return { nt, pos, mat };
}

// -------------------------------------------------------------------------------------------------------------
// BVH build
// -------------------------------------------------------------------------------------------------------------

const BINS = 16, MAX_LEAF = 4, MAX_DEPTH = 64, CT = 1.0, CI = 1.0;

function boxArea(b, o) {
  const dx = b[o + 3] - b[o], dy = b[o + 4] - b[o + 1], dz = b[o + 5] - b[o + 2];
  if (dx < 0 || dy < 0 || dz < 0) return 0.0;
  return 2.0 * ((dx * dy + dy * dz) + dz * dx);
}

function resetBox(b, o) {
  b[o] = b[o + 1] = b[o + 2] = Infinity;
  b[o + 3] = b[o + 4] = b[o + 5] = -Infinity;
}

function growBox(b, o, x0, y0, z0, x1, y1, z1) {
  if (x0 < b[o]) b[o] = x0;
  if (y0 < b[o + 1]) b[o + 1] = y0;
  if (z0 < b[o + 2]) b[o + 2] = z0;
  if (x1 > b[o + 3]) b[o + 3] = x1;
  if (y1 > b[o + 4]) b[o + 4] = y1;
  if (z1 > b[o + 5]) b[o + 5] = z1;
}

function binOf(c, lo, k, nb) {
  const x = (c - lo) * k;
  if (x < 0) return 0;
  const b = !(x < 32.0) ? 31 : Math.trunc(x);
  return b >= nb ? nb - 1 : b;
}

function min3(a, b, c) { return a < b ? (a < c ? a : c) : (b < c ? b : c); }
function max3(a, b, c) { return a > b ? (a > c ? a : c) : (b > c ? b : c); }

function bvhBuild(m) {
  const nt = m.nt, pos = m.pos;
  let mx = 0.0;
  for (let i = 0; i < 9 * nt; i++) {
    const a = pos[i] < 0 ? 0.0 - pos[i] : pos[i];
    if (a > mx) mx = a;
  }
  let pad = mx * 4.656612873077393e-10;
  if (!(pad > 9.332636185032189e-302)) pad = 9.332636185032189e-302;
  const r = new Float64Array(10 * nt);
  for (let k = 0; k < nt; k++) {
    const p = 9 * k, o = 10 * k;
    const x0 = min3(pos[p], pos[p + 3], pos[p + 6]) - pad, y0 = min3(pos[p + 1], pos[p + 4], pos[p + 7]) - pad;
    const z0 = min3(pos[p + 2], pos[p + 5], pos[p + 8]) - pad;
    const x1 = max3(pos[p], pos[p + 3], pos[p + 6]) + pad, y1 = max3(pos[p + 1], pos[p + 4], pos[p + 7]) + pad;
    const z1 = max3(pos[p + 2], pos[p + 5], pos[p + 8]) + pad;
    r[o] = 0.5 * x0 + 0.5 * x1; r[o + 1] = 0.5 * y0 + 0.5 * y1; r[o + 2] = 0.5 * z0 + 0.5 * z1;
    r[o + 3] = x0; r[o + 4] = y0; r[o + 5] = z0; r[o + 6] = x1; r[o + 7] = y1; r[o + 8] = z1; r[o + 9] = k;
  }
  const maxn = nt < 1 ? 1 : 2 * nt - 1;
  const nb = new Float64Array(6 * maxn), nm = new Int32Array(2 * maxn);
  const node = new Float64Array(6), cent = new Float64Array(6), kk = new Float64Array(3);
  const lbox = new Float64Array(6), rbox = new Float64Array(6), parea = new Float64Array(32), pcnt = new Float64Array(32);
  const bins = new Float64Array(3 * 32 * 7);
  const ws = [[0, 0, nt, 0]];
  let next = 1, maxd = 0;
  let sAxis = -1, sSplit = 0, sCost = 1e308, invArea = 0;
  function sweep(a, nbins) {
    resetBox(lbox, 0);
    let cnt = 0.0;
    for (let i = 0; i < nbins - 1; i++) {
      const o = (a * 32 + i) * 7;
      if (bins[o] > 0) {
        cnt = cnt + bins[o];
        growBox(lbox, 0, bins[o + 1], bins[o + 2], bins[o + 3], bins[o + 4], bins[o + 5], bins[o + 6]);
      }
      parea[i] = boxArea(lbox, 0);
      pcnt[i] = cnt;
    }
    resetBox(rbox, 0);
    let c2 = 0.0;
    for (let i = nbins - 1; i >= 1; i--) {
      const o = (a * 32 + i) * 7;
      if (bins[o] > 0) {
        c2 = c2 + bins[o];
        growBox(rbox, 0, bins[o + 1], bins[o + 2], bins[o + 3], bins[o + 4], bins[o + 5], bins[o + 6]);
      }
      const lcnt = pcnt[i - 1];
      const cost = CT + (CI * invArea) * (parea[i - 1] * lcnt + boxArea(rbox, 0) * c2);
      if (lcnt > 0 && c2 > 0 && cost < sCost) { sAxis = a; sSplit = i; sCost = cost; }
    }
  }
  function swapRec(i, j) {
    for (let t = 0; t < 10; t++) { const v = r[10 * i + t]; r[10 * i + t] = r[10 * j + t]; r[10 * j + t] = v; }
  }
  // Returns [mid, axis]; mid == s means leaf.
  function chooseSplit(s, e, d) {
    const cnt = e - s;
    const nbins = cnt < BINS ? (cnt < 2 ? 2 : cnt) : BINS;
    const f = nbins * 0.9999990463256836;
    for (let a = 0; a < 3; a++) {
      const ex = cent[3 + a] - cent[a];
      const q = f / ex;
      kk[a] = (ex > 0 && (q - q) === 0) ? q : 0.0;
    }
    sAxis = -1; sSplit = 0; sCost = 1e308;
    const area = boxArea(node, 0);
    invArea = area > 0 ? 1.0 / area : 0.0;
    const ex = cent[3] - cent[0], ey = cent[4] - cent[1], ez = cent[5] - cent[2];
    const wide = (!(ex < ey) && !(ex < ez)) ? 0 : (!(ey < ez) ? 1 : 2);
    const median = Math.floor((s + e) / 2);
    const small = cnt <= MAX_LEAF;
    if (cnt <= 1) return [s, -1];
    if (d >= MAX_DEPTH) return small ? [s, -1] : [median, wide];
    for (let a = 0; a < 3; a++) for (let i = 0; i < nbins; i++) { const o = (a * 32 + i) * 7; bins[o] = 0; resetBox(bins, o + 1); }
    for (let i = s; i < e; i++) {
      const o = 10 * i;
      for (let a = 0; a < 3; a++) {
        if (!(kk[a] > 0)) continue;
        const bo = (a * 32 + binOf(r[o + a], cent[a], kk[a], nbins)) * 7;
        bins[bo] = bins[bo] + 1.0;
        growBox(bins, bo + 1, r[o + 3], r[o + 4], r[o + 5], r[o + 6], r[o + 7], r[o + 8]);
      }
    }
    for (let a = 0; a < 3; a++) if (kk[a] > 0) sweep(a, nbins);
    if (sAxis < 0) return small ? [s, -1] : [median, wide];
    const leafCost = CI * cnt;
    if (!(sCost < leafCost) && small) return [s, -1];
    let i = s, j = e - 1;
    const a = sAxis;
    while (i <= j) {
      if (binOf(r[10 * i + a], cent[a], kk[a], nbins) < sSplit) i++;
      else { swapRec(i, j); j--; }
    }
    if (i <= s || i >= e) return [median, sAxis];
    return [i, sAxis];
  }
  while (ws.length > 0) {
    const w = ws[ws.length - 1];
    const nd = w[0], s = w[1], e = w[2], d = w[3];
    resetBox(node, 0); resetBox(cent, 0);
    for (let i = s; i < e; i++) {
      const o = 10 * i;
      growBox(node, 0, r[o + 3], r[o + 4], r[o + 5], r[o + 6], r[o + 7], r[o + 8]);
      growBox(cent, 0, r[o], r[o + 1], r[o + 2], r[o], r[o + 1], r[o + 2]);
    }
    for (let t = 0; t < 6; t++) nb[6 * nd + t] = node[t];
    const [mid, axis] = chooseSplit(s, e, d);
    if (d > maxd) maxd = d;
    if (mid <= s) {
      nm[2 * nd] = s; nm[2 * nd + 1] = e - s;
      ws.pop();
    } else {
      nm[2 * nd] = next; nm[2 * nd + 1] = -1 - (axis < 0 ? 0 : axis);
      ws[ws.length - 1] = [next + 1, mid, e, d + 1];
      ws.push([next, s, mid, d + 1]);
      next += 2;
    }
  }
  const tv = new Float64Array(9 * nt), tb = new Float64Array(6 * nt), ids = new Int32Array(nt);
  for (let k = 0; k < nt; k++) {
    const id = r[10 * k + 9];
    ids[k] = id;
    for (let t = 0; t < 9; t++) tv[9 * k + t] = pos[9 * id + t];
    for (let t = 0; t < 6; t++) tb[6 * k + t] = r[10 * k + 3 + t];
  }
  let acc = 0.0, leaves = 0;
  for (let i = 0; i < next; i++) {
    const a = boxArea(nb, 6 * i), c = nm[2 * i + 1];
    if (c >= 0) { acc = acc + a * (CI * c); leaves++; } else acc = acc + a * CT;
  }
  const ra = boxArea(nb, 0);
  const sk = new Int32Array(8 * next).fill(-1);
  for (let o = 0; o < 8; o++) {
    const base = o * next;
    for (let i = 0; i < next; i++) {
      const a = nm[2 * i], c = nm[2 * i + 1];
      if (c >= 0) continue;
      const neg = (o >> (-1 - c)) & 1;
      const c1 = neg ? a + 1 : a, c2 = neg ? a : a + 1;
      sk[base + c1] = c2;
      sk[base + c2] = sk[base + i];
    }
  }
  return { nb: nb.slice(0, 6 * next), nm: nm.slice(0, 2 * next), tv, tb, ids, sk, nodes: next, nt, depth: maxd, leaves,
           pad, sah: ra > 0 ? acc / ra : 0.0 };
}

// -------------------------------------------------------------------------------------------------------------
// Traversal and path tracing (one Tracer per thread)
// -------------------------------------------------------------------------------------------------------------

function hash32(x) {
  const a = x >>> 0;
  const b = Math.imul(a ^ (a >>> 16), 0x7feb352d) >>> 0;
  const c = Math.imul(b ^ (b >>> 15), 0x846ca68b | 0) >>> 0;
  return (c ^ (c >>> 16)) >>> 0;
}

function rnd(ss, d) { return (hash32(ss + d * 1663821227) >>> 8) * 5.9604644775390625e-08; }

// kind r g b rough ior er eg eb
const MATS = [
  [0, 0.73, 0.73, 0.73, 0, 1, 0, 0, 0], [0, 0.65, 0.05, 0.05, 0, 1, 0, 0, 0], [0, 0.12, 0.45, 0.15, 0, 1, 0, 0, 0],
  [3, 0, 0, 0, 0, 1, 15, 15, 15], [1, 0.8, 0.85, 0.88, 0.05, 1, 0, 0, 0], [2, 1, 1, 1, 0, 1.5, 0, 0, 0],
  [0, 0.8, 0.55, 0.2, 0, 1, 0, 0, 0]];

function makeTracer(sc) {
  const nbx = sc.nb, nm = sc.nm, tv = sc.tv, tb = sc.tb, ids = sc.ids, nt = sc.nt, sk = sc.sk, nodes = sc.nodes;
  // Ray state: o, d, tmin, tmax; aux: ix iy iz nxo nyo nzo
  let ox = 0, oy = 0, oz = 0, dx = 0, dy = 0, dz = 0, tmin = 0, tmax = 0;
  let ix = 0, iy = 0, iz = 0, nxo = 0, nyo = 0, nzo = 0, hitT = 0;
  function setRay(a, b, c, d, e, f, lo, hi) { ox = a; oy = b; oz = c; dx = d; dy = e; dz = f; tmin = lo; tmax = hi; }
  function rayOK() {
    if (!((ox - ox) === 0 && (oy - oy) === 0 && (oz - oz) === 0 && (dx - dx) === 0 && (dy - dy) === 0 && (dz - dz) === 0)) return false;
    if (dx === 0 && dy === 0 && dz === 0) return false;
    return tmin < tmax || tmin === tmax;
  }
  function aux() {
    ix = 1.0 / dx; iy = 1.0 / dy; iz = 1.0 / dz;
    nxo = ix < 0 ? 3 : 0; nyo = iy < 0 ? 3 : 0; nzo = iz < 0 ? 3 : 0;
  }
  function mt(k) {
    const p = 9 * k;
    const v0x = tv[p], v0y = tv[p + 1], v0z = tv[p + 2];
    const e2x = tv[p + 6] - v0x, e2y = tv[p + 7] - v0y, e2z = tv[p + 8] - v0z;
    const px = dy * e2z - dz * e2y, py = dz * e2x - dx * e2z, pz = dx * e2y - dy * e2x;
    const e1x = tv[p + 3] - v0x, e1y = tv[p + 4] - v0y, e1z = tv[p + 5] - v0z;
    const det = (e1x * px + e1y * py) + e1z * pz;
    if (det === 0) return false;
    const inv = 1.0 / det;
    const sx = ox - v0x, sy = oy - v0y, sz = oz - v0z;
    const u = ((sx * px + sy * py) + sz * pz) * inv;
    if (!(u >= 0 && u <= 1)) return false;
    const qx = sy * e1z - sz * e1y, qy = sz * e1x - sx * e1z, qz = sx * e1y - sy * e1x;
    const v = ((dx * qx + dy * qy) + dz * qz) * inv;
    const w = u + v;
    if (!(v >= 0 && w <= 1)) return false;
    hitT = ((e2x * qx + e2y * qy) + e2z * qz) * inv;
    return true;
  }
  function contains(o, th) {
    const t0 = (tb[o + nxo] - ox) * ix, t1 = (tb[o + 3 - nxo] - ox) * ix;
    const t2 = (tb[o + 1 + nyo] - oy) * iy, t3 = (tb[o + 4 - nyo] - oy) * iy;
    const t4 = (tb[o + 2 + nzo] - oz) * iz, t5 = (tb[o + 5 - nzo] - oz) * iz;
    return !(t0 > th || t2 > th || t4 > th || th > t1 || th > t3 || th > t5);
  }
  function overlaps(o, lo, hi) {
    const tnx = (nbx[o + nxo] - ox) * ix, tfx = (nbx[o + 3 - nxo] - ox) * ix;
    const tny = (nbx[o + 1 + nyo] - oy) * iy, tfy = (nbx[o + 4 - nyo] - oy) * iy;
    const tnz = (nbx[o + 2 + nzo] - oz) * iz, tfz = (nbx[o + 5 - nzo] - oz) * iz;
    return !(tnx > tfy || tnx > tfz || tny > tfx || tny > tfz || tnz > tfx || tnz > tfy || tnx > hi || tny > hi ||
             tnz > hi || lo > tfx || lo > tfy || lo > tfz);
  }
  function octantBase() { return ((nxo === 3 ? 1 : 0) + (nyo === 3 ? 2 : 0) + (nzo === 3 ? 4 : 0)) * nodes; }
  // Stackless near-first traversal over the octant's skip links.
  function closest() {
    if (!rayOK() || nt === 0) return -1;
    aux();
    const ob = octantBase();
    let node = 0, bk = -1, best = tmax;
    while (node >= 0) {
      if (!overlaps(6 * node, tmin, best)) { node = sk[ob + node]; continue; }
      const na = nm[2 * node], c = nm[2 * node + 1];
      if (c >= 0) {
        for (let ti = na; ti < na + c; ti++) {
          if (!mt(ti)) continue;
          const th = hitT;
          if (!(th >= tmin && th <= best)) continue;
          if (!(th < best || bk < 0 || ids[ti] < ids[bk])) continue;
          if (!contains(6 * ti, th)) continue;
          best = th; bk = ti;
        }
        node = sk[ob + node];
      } else {
        const flip = c === -1 ? nxo === 3 : (c === -2 ? nyo === 3 : nzo === 3);
        node = flip ? na + 1 : na;
      }
    }
    hitT = best;
    return bk;
  }
  function any() {
    if (!rayOK() || nt === 0) return false;
    aux();
    const ob = octantBase();
    let node = 0;
    while (node >= 0) {
      if (!overlaps(6 * node, tmin, tmax)) { node = sk[ob + node]; continue; }
      const na = nm[2 * node], c = nm[2 * node + 1];
      if (c >= 0) {
        for (let ti = na; ti < na + c; ti++) {
          if (!mt(ti)) continue;
          const th = hitT;
          if (!(th >= tmin && th <= tmax)) continue;
          if (contains(6 * ti, th)) return true;
        }
        node = sk[ob + node];
      } else {
        const flip = c === -1 ? nxo === 3 : (c === -2 ? nyo === 3 : nzo === 3);
        node = flip ? na + 1 : na;
      }
    }
    return false;
  }

  // Path state
  let pox = 0, poy = 0, poz = 0, pdx = 0, pdy = 0, pdz = 0;
  let tr = 1, tg = 1, tbb = 1, lr = 0, lg = 0, lb = 0, px = 0, py = 0, pz = 0, nx = 0, ny = 0, nz = 0;
  let spec = true, alive = true, front = false;
  const lights = sc.lights, cdf = sc.cdf, nl = sc.nl, larea = sc.larea, eps = sc.eps, tmat = sc.tmat;
  function pray(a, b, c, d, e, f) { pox = a; poy = b; poz = c; pdx = d; pdy = e; pdz = f; }
  function addRad(fr, fg, fb) { lr = lr + tr * fr; lg = lg + tg * fg; lb = lb + tbb * fb; }
  function setHit(k, t) {
    const q = 9 * k;
    px = pox + t * pdx; py = poy + t * pdy; pz = poz + t * pdz;
    const e1x = tv[q + 3] - tv[q], e1y = tv[q + 4] - tv[q + 1], e1z = tv[q + 5] - tv[q + 2];
    const e2x = tv[q + 6] - tv[q], e2y = tv[q + 7] - tv[q + 1], e2z = tv[q + 8] - tv[q + 2];
    const cx = e1y * e2z - e1z * e2y, cy = e1z * e2x - e1x * e2z, cz = e1x * e2y - e1y * e2x;
    const inv = 1.0 / Math.sqrt((cx * cx + cy * cy) + cz * cz);
    const ux = cx * inv, uy = cy * inv, uz = cz * inv;
    front = ((pdx * ux + pdy * uy) + pdz * uz) < 0;
    const s = front ? 1.0 : -1.0;
    nx = ux * s; ny = uy * s; nz = uz * s;
  }
  function directLight(ss, base, mi) {
    let target = rnd(ss, base + 2) * larea, lo = 0, hi = nl;
    while (lo < hi - 1) { const mid = (lo + hi) >> 1; if (cdf[mid - 1] > target) hi = mid; else lo = mid; }
    const su = Math.sqrt(rnd(ss, base + 3)), u2 = rnd(ss, base + 4);
    const ba = su * (1.0 - u2), bb = su * u2;
    const l = 14 * lo;
    const qx = (lights[l] + ba * lights[l + 3]) + bb * lights[l + 6];
    const qy = (lights[l + 1] + ba * lights[l + 4]) + bb * lights[l + 7];
    const qz = (lights[l + 2] + ba * lights[l + 5]) + bb * lights[l + 8];
    const wx = qx - px, wy = qy - py, wz = qz - pz;
    const d2 = (wx * wx + wy * wy) + wz * wz, dist = Math.sqrt(d2), inv = 1.0 / dist;
    const ux = wx * inv, uy = wy * inv, uz = wz * inv;
    const cs = (nx * ux + ny * uy) + nz * uz;
    const cl = 0.0 - ((lights[l + 9] * ux + lights[l + 10] * uy) + lights[l + 11] * uz);
    if (!(cs > 0 && cl > 0 && dist > 4.0 * eps)) return;
    setRay(px + nx * eps, py + ny * eps, pz + nz * eps, ux, uy, uz, 0.0, dist - 2.0 * eps);
    if (any()) return;
    const g = (((cs * cl) / d2) * larea) * 0.3183098861837907;
    const am = MATS[mi], lm = MATS[lights[l + 13]];
    addRad((am[1] * lm[6]) * g, (am[2] * lm[7]) * g, (am[3] * lm[8]) * g);
  }
  function lambert(ss, base, mi) {
    if (nl > 0) directLight(ss, base, mi);
    let k = -1;
    for (let i = 0; i < 16; i++) {
      const x = 2.0 * rnd(ss, base + 5 + 2 * i) - 1.0, y = 2.0 * rnd(ss, base + 5 + 2 * i + 1) - 1.0;
      if (x * x + y * y < 1.0) { k = i; break; }
    }
    const x = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + 2 * k) - 1.0;
    const y = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + (2 * k + 1)) - 1.0;
    const zz = (1.0 - x * x) - y * y, z = Math.sqrt(zz > 0 ? zz : 0.0);
    const sg = nz < 0 ? -1.0 : 1.0, a = -1.0 / (sg + nz), bq = (nx * ny) * a;
    const t1x = 1.0 + ((sg * nx) * nx) * a, t1y = sg * bq, t1z = (0.0 - sg) * nx;
    const t2x = bq, t2y = sg + (ny * ny) * a, t2z = 0.0 - ny;
    const m = MATS[mi];
    pray(px + nx * eps, py + ny * eps, pz + nz * eps, (x * t1x + y * t2x) + z * nx, (x * t1y + y * t2y) + z * ny,
         (x * t1z + y * t2z) + z * nz);
    tr = tr * m[1]; tg = tg * m[2]; tbb = tbb * m[3];
    spec = false;
  }
  function metal(ss, base, mi) {
    const dn = 2.0 * ((pdx * nx + pdy * ny) + pdz * nz);
    const m = MATS[mi], rough = m[4];
    let k = -1;
    for (let i = 0; i < 16; i++) {
      const x = 2.0 * rnd(ss, base + 5 + 3 * i) - 1.0, y = 2.0 * rnd(ss, base + 5 + 3 * i + 1) - 1.0;
      const z = 2.0 * rnd(ss, base + 5 + 3 * i + 2) - 1.0;
      if ((x * x + y * y) + z * z < 1.0) { k = i; break; }
    }
    const qx = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + 3 * k) - 1.0;
    const qy = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + (3 * k + 1)) - 1.0;
    const qz = k < 0 ? 0.0 : 2.0 * rnd(ss, (base + 5) + (3 * k + 2)) - 1.0;
    const rx = (pdx - dn * nx) + rough * qx, ry = (pdy - dn * ny) + rough * qy, rz = (pdz - dn * nz) + rough * qz;
    const l = Math.sqrt((rx * rx + ry * ry) + rz * rz), inv = l > 0 ? 1.0 / l : 0.0;
    const ux = rx * inv, uy = ry * inv, uz = rz * inv;
    if (!(((ux * nx + uy * ny) + uz * nz) > 0)) { alive = false; return; }
    pray(px + nx * eps, py + ny * eps, pz + nz * eps, ux, uy, uz);
    tr = tr * m[1]; tg = tg * m[2]; tbb = tbb * m[3];
  }
  function dielectric(ss, base, mi) {
    const m = MATS[mi], ior = m[5], eta = front ? 1.0 / ior : ior;
    const c0 = 0.0 - ((pdx * nx + pdy * ny) + pdz * nz), c = c0 > 1.0 ? 1.0 : c0;
    const sin2 = 1.0 - c * c;
    const r0a = (1.0 - ior) / (1.0 + ior), r0 = r0a * r0a;
    const mm = 1.0 - c, m5 = (((mm * mm) * mm) * mm) * mm;
    const schlick = r0 + (1.0 - r0) * m5;
    const reflect = ((eta * eta) * sin2 > 1.0) || (rnd(ss, base + 2) < schlick);
    const sgn = reflect ? eps : 0.0 - eps;
    const ox2 = px + nx * sgn, oy2 = py + ny * sgn, oz2 = pz + nz * sgn;
    const ntr = tr * m[1], ntg = tg * m[2], ntb = tbb * m[3];
    if (reflect) {
      const d2 = 2.0 * (0.0 - c);
      pray(ox2, oy2, oz2, pdx - d2 * nx, pdy - d2 * ny, pdz - d2 * nz);
    } else {
      const qx = eta * (pdx + c * nx), qy = eta * (pdy + c * ny), qz = eta * (pdz + c * nz);
      const k0 = 1.0 - ((qx * qx + qy * qy) + qz * qz);
      const k = 0.0 - Math.sqrt(k0 < 0 ? 0.0 - k0 : k0);
      pray(ox2, oy2, oz2, qx + k * nx, qy + k * ny, qz + k * nz);
    }
    tr = ntr; tg = ntg; tbb = ntb;
  }
  function roulette(ss, base, depth) {
    if (depth < 3) return;
    const m1 = tr > tg ? tr : tg, m = m1 > tbb ? m1 : tbb;
    const pr = m > 0.95 ? 0.95 : (m < 0.05 ? 0.05 : m);
    if (!(rnd(ss, base + 63) < pr)) { alive = false; return; }
    tr = tr / pr; tg = tg / pr; tbb = tbb / pr;
  }
  function pathTrace(ss) {
    for (let depth = 0; depth < sc.maxd; depth++) {
      setRay(pox, poy, poz, pdx, pdy, pdz, 0.0, Infinity);
      const k = closest();
      if (k < 0) return;
      setHit(k, hitT);
      const mi = tmat[k], m = MATS[mi], base = depth * 64;
      if (m[0] === 3) {
        if (spec && front) addRad(m[6], m[7], m[8]);
        return;
      }
      if (m[0] === 0) lambert(ss, base, mi);
      else if (m[0] === 1) metal(ss, base, mi);
      else dielectric(ss, base, mi);
      if (alive) roulette(ss, base, depth);
      if (!alive) return;
    }
  }
  function tonemap(c) {
    const x = c * 1.0;
    if (!(x > 0)) return 0;
    if (x > 1e100) return 255;
    const y = (x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14);
    const yc = y > 1.0 ? 1.0 : (y > 0 ? y : 0.0);
    return Math.trunc(Math.sqrt(yc) * 255.0 + 0.5);
  }
  const cam = sc.cam, W = sc.w, H = sc.h, spp = sc.spp, seed = sc.seed, out = sc.out;
  function renderRow(yy) {
    const inv = 1.0 / spp;
    for (let x = 0; x < W; x++) {
      let sr = 0.0, sgg = 0.0, sb = 0.0;
      for (let s = 0; s < spp; s++) {
        const ss = hash32((yy * W + x) * 2654435761 + s * 2246822519 + seed);
        const fu = (x + rnd(ss, 0)) / W, fv = ((H - yy) - rnd(ss, 1)) / H;
        const ox0 = cam[0], oy0 = cam[1], oz0 = cam[2];
        const ddx = (cam[3] + fu * cam[6]) + fv * cam[9];
        const ddy = (cam[4] + fu * cam[7]) + fv * cam[10];
        const ddz = (cam[5] + fu * cam[8]) + fv * cam[11];
        const inr = 1.0 / Math.sqrt((ddx * ddx + ddy * ddy) + ddz * ddz);
        pray(ox0, oy0, oz0, ddx * inr, ddy * inr, ddz * inr);
        tr = 1.0; tg = 1.0; tbb = 1.0; lr = 0.0; lg = 0.0; lb = 0.0; spec = true; alive = true; front = false;
        pathTrace(ss);
        sr = sr + (lr > 0.0 ? (lr > 10.0 ? 10.0 : lr) : 0.0);
        sgg = sgg + (lg > 0.0 ? (lg > 10.0 ? 10.0 : lg) : 0.0);
        sb = sb + (lb > 0.0 ? (lb > 10.0 ? 10.0 : lb) : 0.0);
      }
      const o = 4 * (yy * W + x);
      out[o] = tonemap(sr * inv); out[o + 1] = tonemap(sgg * inv); out[o + 2] = tonemap(sb * inv); out[o + 3] = 255;
    }
  }
  return { renderRow };
}

function sceneSetup(m, b) {
  const tmat = new Int32Array(b.nt);
  for (let k = 0; k < b.nt; k++) tmat[k] = m.mat[b.ids[k]];
  const lights = [], cdf = [];
  let acc = 0.0, nl = 0;
  const pos = m.pos;
  for (let k = 0; k < m.nt; k++) {
    const p = 9 * k;
    const e1x = pos[p + 3] - pos[p], e1y = pos[p + 4] - pos[p + 1], e1z = pos[p + 5] - pos[p + 2];
    const e2x = pos[p + 6] - pos[p], e2y = pos[p + 7] - pos[p + 1], e2z = pos[p + 8] - pos[p + 2];
    const cx = e1y * e2z - e1z * e2y, cy = e1z * e2x - e1x * e2z, cz = e1x * e2y - e1y * e2x;
    const da = Math.sqrt((cx * cx + cy * cy) + cz * cz);
    if (MATS[m.mat[k]][0] === 3 && da > 0) {
      const inv = 1.0 / da;
      lights.push(pos[p], pos[p + 1], pos[p + 2], e1x, e1y, e1z, e2x, e2y, e2z, (e1y * e2z - e1z * e2y) * inv,
                  (e1z * e2x - e1x * e2z) * inv, (e1x * e2y - e1y * e2x) * inv, 0.5 * da, m.mat[k]);
      acc = acc + 0.5 * da;
      cdf.push(acc);
      nl++;
    }
  }
  const bb = [pos[0], pos[1], pos[2], pos[0], pos[1], pos[2]];
  for (let i = 0; i < 3 * m.nt; i++) {
    for (let a = 0; a < 3; a++) {
      const v = pos[3 * i + a];
      if (v < bb[a]) bb[a] = v;
      if (v > bb[3 + a]) bb[3 + a] = v;
    }
  }
  const ext = ((bb[3] - bb[0]) + (bb[4] - bb[1])) + (bb[5] - bb[2]);
  return { tmat, lights: Float64Array.from(lights), cdf: Float64Array.from(cdf), nl, larea: acc, eps: ext > 0 ? ext * 1e-4 : 1e-4 };
}

function unit3(x, y, z) {
  const l = Math.sqrt((x * x + y * y) + z * z), inv = l > 0 ? 1.0 / l : 0.0;
  return [x * inv, y * inv, z * inv];
}

function camera(aspect) {
  const fx = 0.0, fy = 1.0, fz = 3.9, hh = 0.36, hw = aspect * hh;
  const [wx, wy, wz] = unit3(fx - 0.0, fy - 1.0, fz - 0.0);
  const [ux, uy, uz] = unit3(1.0 * wz - 0.0 * wy, 0.0 * wx - 0.0 * wz, 0.0 * wy - 1.0 * wx);
  const vx = wy * uz - wz * uy, vy = wz * ux - wx * uz, vz = wx * uy - wy * ux;
  const hx = (2.0 * hw) * ux, hy = (2.0 * hw) * uy, hz = (2.0 * hw) * uz;
  const qx = (2.0 * hh) * vx, qy = (2.0 * hh) * vy, qz = (2.0 * hh) * vz;
  return Float64Array.from([fx, fy, fz, (-0.5 * hx - 0.5 * qx) - wx, (-0.5 * hy - 0.5 * qy) - wy,
                            (-0.5 * hz - 0.5 * qz) - wz, hx, hy, hz, qx, qy, qz]);
}

function toShared(arr) {
  const sab = new SharedArrayBuffer(Math.max(arr.byteLength, 8));
  const view = new arr.constructor(sab, 0, arr.length);
  view.set(arr);
  return view;
}

function fnv1a(p) {
  let h = 0xcbf29ce484222325n;
  for (let i = 0; i < p.length; i++) h = ((h ^ BigInt(p[i])) * 0x100000001b3n) & 0xffffffffffffffffn;
  return h.toString(16).padStart(16, '0');
}

function nowMs() { return Number(process.hrtime.bigint()) / 1e6; }

if (!isMainThread) {
  const d = workerData;
  const sc = Object.assign({}, d, { out: new Uint8Array(d.outSab) });
  const counter = new Int32Array(d.ctrSab);
  const tracer = makeTracer(sc);
  parentPort.on('message', () => {
    for (;;) {
      const y = Atomics.add(counter, 0, 1);
      if (y >= sc.h) break;
      tracer.renderRow(y);
    }
    parentPort.postMessage('done');
  });
  parentPort.postMessage('ready');
} else {
  const a = process.argv.slice(2);
  if (a.length >= 3 && a[0] === 'build') {
    const m = loadSTL(a[1]);
    if (!m) process.exit(2);
    const rounds = Math.max(1, parseInt(a[2], 10) || 1);
    let best = Infinity, b = null;
    for (let r = 0; r < rounds; r++) {
      const t0 = nowMs();
      b = bvhBuild(m);
      const dt = nowMs() - t0;
      if (dt < best) best = dt;
    }
    const dv = new DataView(new ArrayBuffer(8));
    dv.setFloat64(0, b.sah);
    const bits = dv.getBigUint64(0).toString(16).padStart(16, '0');
    console.log(`RESULT arm=node build_ms=${best.toFixed(3)} nodes=${b.nodes} leaves=${b.leaves} depth=${b.depth} sah=${b.sah.toFixed(6)} sah_bits=${bits}`);
  } else if (a.length >= 8 && a[0] === 'render') {
    const m = loadSTL(a[1]);
    if (!m) process.exit(2);
    const w = parseInt(a[3], 10), h = parseInt(a[4], 10), spp = parseInt(a[5], 10), maxd = parseInt(a[6], 10);
    const threads = Math.max(1, parseInt(a[7], 10) || 1);
    const t0 = nowMs();
    const b = bvhBuild(m);
    const buildMs = nowMs() - t0;
    const s = sceneSetup(m, b);
    const outSab = new SharedArrayBuffer(4 * w * h);
    const out = new Uint8Array(outSab);
    const finish = (renderMs) => {
      fs.writeFileSync(a[2], out);
      console.log(`RESULT arm=node threads=${threads} build_ms=${buildMs.toFixed(3)} render_ms=${renderMs.toFixed(3)} fnv=${fnv1a(out)}`);
    };
    const base = { nb: b.nb, nm: b.nm, tv: b.tv, tb: b.tb, ids: b.ids, sk: b.sk, nodes: b.nodes, nt: b.nt, tmat: s.tmat, lights: s.lights,
                   cdf: s.cdf, nl: s.nl, larea: s.larea, eps: s.eps, cam: camera(w / h), w, h, spp, maxd, seed: 7 };
    if (threads <= 1) {
      const tracer = makeTracer(Object.assign({}, base, { out }));
      const t2 = nowMs();
      for (let y = 0; y < h; y++) tracer.renderRow(y);
      finish(nowMs() - t2);
    } else {
      const shared = {};
      for (const k of ['nb', 'nm', 'tv', 'tb', 'ids', 'sk', 'tmat', 'lights', 'cdf', 'cam']) shared[k] = toShared(base[k]);
      const ctrSab = new SharedArrayBuffer(4);
      const wd = Object.assign({}, base, shared, { outSab, ctrSab });
      const workers = [];
      let ready = 0, done = 0, t2 = 0;
      for (let i = 0; i < threads; i++) {
        const wk = new Worker(__filename, { workerData: wd });
        wk.on('message', (msg) => {
          if (msg === 'ready') {
            if (++ready === threads) { t2 = nowMs(); for (const x of workers) x.postMessage('go'); }
          } else if (msg === 'done') {
            if (++done === threads) { const dt = nowMs() - t2; for (const x of workers) x.terminate(); finish(dt); }
          }
        });
        workers.push(wk);
      }
    }
  } else {
    console.error('usage: raytrace_js.js build <mesh.stl> <rounds> | render <scene.stl> <out.rgba> <w> <h> <spp> <depth> <threads>');
    process.exit(2);
  }
}
