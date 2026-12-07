'use strict';
// Head-to-head Node V8 baseline (warmed before timing) implementing the same STR R-Tree, k-NN, and overlay pipeline:
//   1. Bulk-loaded flat SoA STR R-Tree (fanout 16) + 2,000 box overlap queries
//   2. Best-first priority-queue exact 10-NN on the 50,000-box STR R-Tree
//   3. 2D polygon boolean overlay (union + intersection + difference) on 200 64-vertex gear pairs
// Note: uses fast binary64 orientation without input/output validation (Alien arm runs full validated API).

const fs = require('fs');

function norm0(x) { return x === 0.0 ? 0.0 : x; }

function isqrtCeil(n) {
  if (n <= 1) return n;
  let s = Math.floor(Math.sqrt(n));
  while (s * s < n) s++;
  while (s > 1 && (s - 1) * (s - 1) >= n) s--;
  return s;
}

function idLess(keys, a, b) {
  const ka = keys[a], kb = keys[b];
  return ka < kb || (ka === kb && a < b);
}

function isortPerm(keys, p, lo, hi) {
  for (let i = lo + 1; i < hi; i++) {
    const iv = p[i], kv = keys[iv];
    let j = i;
    while (j > lo) {
      const pi = p[j - 1], pk = keys[pi];
      if (kv < pk || (kv === pk && iv < pi)) { p[j] = pi; j--; } else break;
    }
    p[j] = iv;
  }
}

function hsortSift(keys, p, lo, root, sz) {
  for (;;) {
    const left = (root << 1) + 1;
    if (left >= sz) break;
    const right = left + 1;
    const best = (right < sz && idLess(keys, p[lo + left], p[lo + right])) ? right : left;
    if (idLess(keys, p[lo + root], p[lo + best])) {
      const t = p[lo + root]; p[lo + root] = p[lo + best]; p[lo + best] = t;
      root = best;
    } else break;
  }
}

function hsortPerm(keys, p, lo, hi) {
  const sz = hi - lo;
  if (sz <= 1) return;
  for (let i = (sz >> 1) - 1; i >= 0; i--) hsortSift(keys, p, lo, i, sz);
  for (let end = sz; end > 1; end--) {
    const t = p[lo]; p[lo] = p[lo + end - 1]; p[lo + end - 1] = t;
    hsortSift(keys, p, lo, 0, end - 1);
  }
}

function qselectPerm(keys, p, lo, hi, target, budget) {
  while (hi - lo > 24 && budget > 0) {
    const mid0 = lo + ((hi - lo) >> 1);
    const i0 = p[lo], i1 = p[mid0], i2 = p[hi - 1];
    const pi = idLess(keys, i0, i1)
      ? (idLess(keys, i1, i2) ? i1 : (idLess(keys, i0, i2) ? i2 : i0))
      : (idLess(keys, i0, i2) ? i0 : (idLess(keys, i1, i2) ? i2 : i1));
    const pk = keys[pi];
    let i = lo, j = hi - 1;
    for (;;) {
      while (keys[p[i]] < pk || (keys[p[i]] === pk && p[i] < pi)) i++;
      while (pk < keys[p[j]] || (pk === keys[p[j]] && pi < p[j])) j--;
      if (i >= j) break;
      const t = p[i]; p[i] = p[j]; p[j] = t;
      i++; j--;
    }
    const mid = j + 1;
    if (target < mid) hi = mid; else lo = mid;
    budget--;
  }
  if (hi - lo <= 24) isortPerm(keys, p, lo, hi); else hsortPerm(keys, p, lo, hi);
}

function multiselectPerm(keys, p, lo, hi, chunk) {
  const cnt = hi - lo;
  if (cnt <= chunk) return;
  const numChunks = Math.ceil(cnt / chunk);
  const mid = lo + (numChunks >> 1) * chunk;
  qselectPerm(keys, p, lo, hi, mid, 48);
  multiselectPerm(keys, p, lo, mid, chunk);
  multiselectPerm(keys, p, mid, hi, chunk);
}

function countStrNodes(cur, fanout) {
  let acc = 0;
  for (;;) {
    const next = Math.ceil(cur / fanout);
    acc += next;
    if (next <= 1) return acc;
    cur = next;
  }
}

function buildRTree(boxes, n) {
  const M = 16;
  const nn = countStrNodes(n, M);
  const kx = new Float64Array(n), ky = new Float64Array(n);
  const ids = new Int32Array(n);
  for (let i = 0; i < n; i++) {
    const b = i << 2;
    kx[i] = boxes[b] + 0.5 * (boxes[b + 2] - boxes[b]);
    ky[i] = boxes[b + 1] + 0.5 * (boxes[b + 3] - boxes[b + 1]);
    ids[i] = i;
  }
  const leafCnt = Math.ceil(n / M);
  const sliceSz = isqrtCeil(leafCnt) * M;
  multiselectPerm(kx, ids, 0, n, sliceSz);
  for (let lo = 0; lo < n; lo += sliceSz) {
    const hi = lo + sliceSz < n ? lo + sliceSz : n;
    multiselectPerm(ky, ids, lo, hi, M);
  }
  const ibox = new Float64Array(n * 4);
  for (let i = 0; i < n; i++) {
    const b = ids[i] << 2;
    ibox[i] = norm0(boxes[b]);
    ibox[i + n] = norm0(boxes[b + 1]);
    ibox[i + 2 * n] = norm0(boxes[b + 2]);
    ibox[i + 3 * n] = norm0(boxes[b + 3]);
  }
  const nbox = new Float64Array(nn * 4);
  const nmeta = new Int32Array(nn * 3);
  let cnt = leafCnt;
  let cbox = new Float64Array(cnt * 4);
  let cmeta = new Int32Array(cnt * 3);
  for (let idx = 0, st = 0; st < n; idx++, st += M) {
    const en = st + M < n ? st + M : n;
    let x0 = ibox[st], y0 = ibox[st + n], x1 = ibox[st + 2 * n], y1 = ibox[st + 3 * n];
    for (let i = st + 1; i < en; i++) {
      if (ibox[i] < x0) x0 = ibox[i];
      if (ibox[i + n] < y0) y0 = ibox[i + n];
      if (ibox[i + 2 * n] > x1) x1 = ibox[i + 2 * n];
      if (ibox[i + 3 * n] > y1) y1 = ibox[i + 3 * n];
    }
    cbox[idx] = x0; cbox[idx + cnt] = y0; cbox[idx + 2 * cnt] = x1; cbox[idx + 3 * cnt] = y1;
    cmeta[idx] = st; cmeta[idx + cnt] = en; cmeta[idx + 2 * cnt] = 0;
  }
  let base = 0, lvl = 1, root = 0;
  for (;;) {
    if (cnt <= 1) {
      for (let i = 0; i < cnt; i++) {
        nbox[base + i] = cbox[i]; nbox[base + i + nn] = cbox[i + cnt];
        nbox[base + i + 2 * nn] = cbox[i + 2 * cnt]; nbox[base + i + 3 * nn] = cbox[i + 3 * cnt];
        nmeta[base + i] = cmeta[i]; nmeta[base + i + nn] = cmeta[i + cnt]; nmeta[base + i + 2 * nn] = cmeta[i + 2 * cnt];
      }
      root = base;
      break;
    }
    const nextCnt = Math.ceil(cnt / M);
    if (cnt > M) {
      const lkx = new Float64Array(cnt), lky = new Float64Array(cnt), pm = new Int32Array(cnt);
      for (let i = 0; i < cnt; i++) {
        lkx[i] = cbox[i] + 0.5 * (cbox[i + 2 * cnt] - cbox[i]);
        lky[i] = cbox[i + cnt] + 0.5 * (cbox[i + 3 * cnt] - cbox[i + cnt]);
        pm[i] = i;
      }
      const ssz = isqrtCeil(nextCnt) * M;
      multiselectPerm(lkx, pm, 0, cnt, ssz);
      for (let lo = 0; lo < cnt; lo += ssz) {
        const hi = lo + ssz < cnt ? lo + ssz : cnt;
        multiselectPerm(lky, pm, lo, hi, M);
      }
      const obox = new Float64Array(cnt * 4), ometa = new Int32Array(cnt * 3);
      for (let i = 0; i < cnt; i++) {
        const u = pm[i];
        obox[i] = cbox[u]; obox[i + cnt] = cbox[u + cnt];
        obox[i + 2 * cnt] = cbox[u + 2 * cnt]; obox[i + 3 * cnt] = cbox[u + 3 * cnt];
        ometa[i] = cmeta[u]; ometa[i + cnt] = cmeta[u + cnt]; ometa[i + 2 * cnt] = cmeta[u + 2 * cnt];
      }
      cbox = obox; cmeta = ometa;
    }
    for (let i = 0; i < cnt; i++) {
      nbox[base + i] = cbox[i]; nbox[base + i + nn] = cbox[i + cnt];
      nbox[base + i + 2 * nn] = cbox[i + 2 * cnt]; nbox[base + i + 3 * nn] = cbox[i + 3 * cnt];
      nmeta[base + i] = cmeta[i]; nmeta[base + i + nn] = cmeta[i + cnt]; nmeta[base + i + 2 * nn] = cmeta[i + 2 * cnt];
    }
    const pbox = new Float64Array(nextCnt * 4), pmeta = new Int32Array(nextCnt * 3);
    for (let idx = 0, st = 0; st < cnt; idx++, st += M) {
      const en = st + M < cnt ? st + M : cnt;
      let x0 = cbox[st], y0 = cbox[st + cnt], x1 = cbox[st + 2 * cnt], y1 = cbox[st + 3 * cnt];
      for (let i = st + 1; i < en; i++) {
        if (cbox[i] < x0) x0 = cbox[i];
        if (cbox[i + cnt] < y0) y0 = cbox[i + cnt];
        if (cbox[i + 2 * cnt] > x1) x1 = cbox[i + 2 * cnt];
        if (cbox[i + 3 * cnt] > y1) y1 = cbox[i + 3 * cnt];
      }
      pbox[idx] = x0; pbox[idx + nextCnt] = y0; pbox[idx + 2 * nextCnt] = x1; pbox[idx + 3 * nextCnt] = y1;
      pmeta[idx] = base + st; pmeta[idx + nextCnt] = base + en; pmeta[idx + 2 * nextCnt] = lvl;
    }
    base += cnt; cnt = nextCnt; cbox = pbox; cmeta = pmeta; lvl++;
  }
  return { n, nn, root, ibox, ids, nbox, nmeta };
}

const QSTK = new Int32Array(256);

function sortI32(v, lo, hi) {
  if (hi - lo <= 24) {
    for (let i = lo + 1; i < hi; i++) {
      const x = v[i]; let j = i;
      while (j > lo && x < v[j - 1]) { v[j] = v[j - 1]; j--; }
      v[j] = x;
    }
    return;
  }
  const piv = v[lo + ((hi - lo) >> 1)];
  let i = lo, j = hi - 1;
  for (;;) {
    while (v[i] < piv) i++;
    while (piv < v[j]) j--;
    if (i >= j) break;
    const t = v[i]; v[i] = v[j]; v[j] = t;
    i++; j--;
  }
  sortI32(v, lo, j + 1);
  sortI32(v, j + 1, hi);
}

function queryBox(tr, qx0, qy0, qx1, qy1, out) {
  const { n, nn, root, ibox, ids, nbox, nmeta } = tr;
  if (n === 0 || nbox[root] > qx1 || nbox[root + 2 * nn] < qx0 ||
      nbox[root + nn] > qy1 || nbox[root + 3 * nn] < qy0) return 0;
  let top = 1, cnt = 0;
  QSTK[0] = root;
  while (top > 0) {
    const u = QSTK[--top];
    const st = nmeta[u], en = nmeta[u + nn], lv = nmeta[u + 2 * nn];
    if (lv === 0) {
      for (let i = st; i < en; i++) {
        if (ibox[i] <= qx1 && ibox[i + 2 * n] >= qx0 && ibox[i + n] <= qy1 && ibox[i + 3 * n] >= qy0) {
          out[cnt++] = ids[i];
        }
      }
    } else {
      for (let i = st; i < en; i++) {
        if (nbox[i] <= qx1 && nbox[i + 2 * nn] >= qx0 && nbox[i + nn] <= qy1 && nbox[i + 3 * nn] >= qy0) {
          QSTK[top++] = i;
        }
      }
    }
  }
  sortI32(out, 0, cnt);
  return cnt;
}

function boxDist(qx, qy, x0, y0, x1, y1) {
  const dx = qx < x0 ? (x0 - qx) : (qx > x1 ? (qx - x1) : 0.0);
  const dy = qy < y0 ? (y0 - qy) : (qy > y1 ? (qy - y1) : 0.0);
  return Math.sqrt(dx * dx + dy * dy);
}

let hd = new Float64Array(512);
let ht = new Int32Array(512);

function hpush(sz, d, tag) {
  if (sz === hd.length) {
    const nhd = new Float64Array(sz * 2), nht = new Int32Array(sz * 2);
    nhd.set(hd); nht.set(ht); hd = nhd; ht = nht;
  }
  let i = sz;
  while (i > 0) {
    const p = (i - 1) >> 1;
    const pd = hd[p], pt = ht[p];
    if (d < pd || (d === pd && tag < pt)) { hd[i] = pd; ht[i] = pt; i = p; } else break;
  }
  hd[i] = d; ht[i] = tag;
  return sz + 1;
}

function hpop(sz) {
  const lastD = hd[sz - 1], lastT = ht[sz - 1];
  const n = sz - 1;
  if (n > 0) {
    let i = 0;
    for (;;) {
      const l = (i << 1) + 1;
      if (l >= n) break;
      const r = l + 1;
      let b = l, bd = hd[l], bt = ht[l];
      if (r < n) {
        const rd = hd[r], rt = ht[r];
        if (rd < bd || (rd === bd && rt < bt)) { b = r; bd = rd; bt = rt; }
      }
      if (bd < lastD || (bd === lastD && bt < lastT)) { hd[i] = bd; ht[i] = bt; i = b; } else break;
    }
    hd[i] = lastD; ht[i] = lastT;
  }
  return n;
}

function knn(tr, qx, qy, k, outIds, outDists) {
  const { n, nn, root, ibox, ids, nbox, nmeta } = tr;
  const need = k < n ? k : n;
  if (need === 0) return 0;
  let sz = 0, found = 0;
  const rd = boxDist(qx, qy, nbox[root], nbox[root + nn], nbox[root + 2 * nn], nbox[root + 3 * nn]);
  sz = hpush(sz, rd, -1 - root);
  while (found < need && sz > 0) {
    const d = hd[0], tag = ht[0];
    sz = hpop(sz);
    if (tag >= 0) {
      outIds[found] = tag; outDists[found] = d; found++;
    } else {
      const u = -1 - tag;
      const st = nmeta[u], en = nmeta[u + nn], lv = nmeta[u + 2 * nn];
      if (lv === 0) {
        for (let i = st; i < en; i++) {
          sz = hpush(sz, boxDist(qx, qy, ibox[i], ibox[i + n], ibox[i + 2 * n], ibox[i + 3 * n]), ids[i]);
        }
      } else {
        for (let i = st; i < en; i++) {
          sz = hpush(sz, boxDist(qx, qy, nbox[i], nbox[i + nn], nbox[i + 2 * nn], nbox[i + 3 * nn]), -1 - i);
        }
      }
    }
  }
  return found;
}

function orient2d(ax, ay, bx, by, cx, cy) {
  if ((ax === cx && ay === cy) || (bx === cx && by === cy)) return 0;
  const d = (ax - cx) * (by - cy) - (ay - cy) * (bx - cx);
  return d > 0.0 ? 1 : (d < 0.0 ? -1 : 0);
}

function ptStrictlyOnSeg(ax, ay, bx, by, px, py) {
  if ((px === ax && py === ay) || (px === bx && py === by)) return false;
  return Math.min(ax, bx) <= px && px <= Math.max(ax, bx) &&
         Math.min(ay, by) <= py && py <= Math.max(ay, by) &&
         orient2d(ax, ay, bx, by, px, py) === 0;
}

function ufFind(uf, x) {
  while (uf[x] !== x) { uf[x] = uf[uf[x]]; x = uf[x]; }
  return x;
}

function vLess(vx, vy, a, b) {
  return vx[a] < vx[b] || (vx[a] === vx[b] && vy[a] < vy[b]);
}

function angleCcwLess(vx, vy, v, a, b) {
  const dxa = vx[a] - vx[v], dya = vy[a] - vy[v];
  const dxb = vx[b] - vx[v], dyb = vy[b] - vy[v];
  const ha = (dya > 0.0 || (dya === 0.0 && dxa > 0.0)) ? 0 : 1;
  const hb = (dyb > 0.0 || (dyb === 0.0 && dxb > 0.0)) ? 0 : 1;
  if (ha !== hb) return ha < hb;
  return orient2d(vx[v], vy[v], vx[a], vy[a], vx[b], vy[b]) > 0;
}

function ringArea(rx, ry, n) {
  if (n < 3) return 0.0;
  const x0 = rx[0], y0 = ry[0];
  let acc = 0.0;
  for (let i = 0; i < n; i++) {
    const j = (i + 1 === n) ? 0 : i + 1;
    acc += (rx[i] - x0) * (ry[j] - y0) - (rx[j] - x0) * (ry[i] - y0);
  }
  return 0.5 * acc;
}

function polyBoolPair(gears, offA, na, offB, nb, op) {
  const E = na + nb;
  const ax = new Float64Array(E), ay = new Float64Array(E);
  const bx = new Float64Array(E), by = new Float64Array(E);
  const xmins = new Float64Array(E), ymins = new Float64Array(E);
  const epoly = new Int32Array(E), ordx = new Int32Array(E), ordy = new Int32Array(E);
  for (let i = 0; i < na; i++) {
    const j = (i + 1 === na) ? 0 : i + 1;
    ax[i] = gears[offA + 2 * i]; ay[i] = gears[offA + 2 * i + 1];
    bx[i] = gears[offA + 2 * j]; by[i] = gears[offA + 2 * j + 1];
    xmins[i] = ax[i] < bx[i] ? ax[i] : bx[i];
    ymins[i] = ay[i] < by[i] ? ay[i] : by[i];
    epoly[i] = 0; ordx[i] = i; ordy[i] = i;
  }
  for (let i = 0; i < nb; i++) {
    const j = (i + 1 === nb) ? 0 : i + 1;
    const e = na + i;
    ax[e] = gears[offB + 2 * i]; ay[e] = gears[offB + 2 * i + 1];
    bx[e] = gears[offB + 2 * j]; by[e] = gears[offB + 2 * j + 1];
    xmins[e] = ax[e] < bx[e] ? ax[e] : bx[e];
    ymins[e] = ay[e] < by[e] ? ay[e] : by[e];
    epoly[e] = 1; ordx[e] = e; ordy[e] = e;
  }
  isortPerm(xmins, ordx, 0, E);
  isortPerm(ymins, ordy, 0, E);
  const pmaxx = new Float64Array(E), pmaxy = new Float64Array(E);
  for (let i = 0; i < E; i++) {
    const e = ordx[i], mx = ax[e] > bx[e] ? ax[e] : bx[e];
    pmaxx[i] = (i === 0 || mx > pmaxx[i - 1]) ? mx : pmaxx[i - 1];
    const ey = ordy[i], my = ay[ey] > by[ey] ? ay[ey] : by[ey];
    pmaxy[i] = (i === 0 || my > pmaxy[i - 1]) ? my : pmaxy[i - 1];
  }
  const pairsU = [], pairsV = [];
  let ncross = 0;
  for (let si = 0; si < E; si++) {
    const e = ordx[si];
    const exmax = ax[e] > bx[e] ? ax[e] : bx[e];
    const eymin = ay[e] < by[e] ? ay[e] : by[e];
    const eymax = ay[e] > by[e] ? ay[e] : by[e];
    for (let sj = si + 1; sj < E; sj++) {
      const f = ordx[sj];
      if (xmins[f] > exmax) break;
      if (epoly[e] === epoly[f]) continue;
      if (ymins[f] > eymax || (ay[f] > by[f] ? ay[f] : by[f]) < eymin) continue;
      const o1 = orient2d(ax[e], ay[e], bx[e], by[e], ax[f], ay[f]);
      const o2 = orient2d(ax[e], ay[e], bx[e], by[e], bx[f], by[f]);
      const o3 = orient2d(ax[f], ay[f], bx[f], by[f], ax[e], ay[e]);
      const o4 = orient2d(ax[f], ay[f], bx[f], by[f], bx[e], by[e]);
      if (o1 * o2 < 0 && o3 * o4 < 0) {
        pairsU.push(e); pairsV.push(f); ncross++;
      } else if ((o1 === 0 && ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f])) ||
                 (o2 === 0 && ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], bx[f], by[f])) ||
                 (o3 === 0 && ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e])) ||
                 (o4 === 0 && ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], bx[e], by[e]))) {
        pairsU.push(e); pairsV.push(-1 - f);
      }
    }
  }
  const V = 2 * E + ncross;
  const vx = new Float64Array(V), vy = new Float64Array(V);
  for (let i = 0; i < E; i++) {
    vx[2 * i] = ax[i]; vy[2 * i] = ay[i];
    vx[2 * i + 1] = bx[i]; vy[2 * i + 1] = by[i];
  }
  const spE = [], spV = [];
  for (let i = 0; i < E; i++) { spE.push(i, i); spV.push(2 * i, 2 * i + 1); }
  let vid = 2 * E;
  for (let i = 0; i < pairsU.length; i++) {
    const e = pairsU[i], fraw = pairsV[i];
    if (fraw >= 0) {
      const f = fraw;
      const dx1 = bx[e] - ax[e], dy1 = by[e] - ay[e];
      const dx2 = bx[f] - ax[f], dy2 = by[f] - ay[f];
      const det = dx1 * dy2 - dy1 * dx2;
      let te = ((ax[f] - ax[e]) * dy2 - (ay[f] - ay[e]) * dx2) / det;
      if (te < 0.0) te = 0.0; else if (te > 1.0) te = 1.0;
      vx[vid] = norm0(ax[e] === bx[e] ? ax[e] : (ax[f] === bx[f] ? ax[f] : ax[e] + te * dx1));
      vy[vid] = norm0(ay[e] === by[e] ? ay[e] : (ay[f] === by[f] ? ay[f] : ay[e] + te * dy1));
      spE.push(e, f); spV.push(vid, vid); vid++;
    } else {
      const f = -1 - fraw;
      if (ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f])) { spE.push(e); spV.push(2 * f); }
      if (ptStrictlyOnSeg(ax[e], ay[e], bx[e], by[e], bx[f], by[f])) { spE.push(e); spV.push(2 * f + 1); }
      if (ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e])) { spE.push(f); spV.push(2 * e); }
      if (ptStrictlyOnSeg(ax[f], ay[f], bx[f], by[f], bx[e], by[e])) { spE.push(f); spV.push(2 * e + 1); }
    }
  }
  const vord = new Int32Array(V), uf = new Int32Array(V);
  for (let i = 0; i < V; i++) { vord[i] = i; uf[i] = i; }
  if (V <= 24) isortPerm(vx, vord, 0, V); else hsortPerm(vx, vord, 0, V);
  for (let i = 0; i < V; i++) {
    const va = vord[i], x = vx[va], y = vy[va];
    const tx = 1.0e-12 * Math.max(1.0, Math.abs(x)), ty = 1.0e-12 * Math.max(1.0, Math.abs(y));
    for (let j = i + 1; j < V; j++) {
      const vb = vord[j];
      if (vx[vb] - x > tx) break;
      if (Math.abs(vy[vb] - y) <= ty) {
        const ra = ufFind(uf, va), rb = ufFind(uf, vb);
        if (ra !== rb) { if (ra < rb) uf[rb] = ra; else uf[ra] = rb; }
      }
    }
  }
  for (let i = 0; i < V; i++) uf[i] = ufFind(uf, i);

  const offs = new Int32Array(E + 1);
  for (let i = 0; i < spE.length; i++) offs[spE[i] + 1]++;
  for (let i = 0; i < E; i++) offs[i + 1] += offs[i];
  const curs = offs.slice();
  const buckets = new Int32Array(spE.length);
  for (let i = 0; i < spE.length; i++) buckets[curs[spE[i]]++] = uf[spV[i]];

  const raw = [];
  for (let e = 0; e < E; e++) {
    const lo = offs[e], hi = offs[e + 1];
    const fwd = ax[e] < bx[e] || (ax[e] === bx[e] && ay[e] < by[e]);
    for (let i = lo + 1; i < hi; i++) {
      const val = buckets[i]; let j = i;
      while (j > lo) {
        const prev = buckets[j - 1];
        const less = fwd ? vLess(vx, vy, val, prev) : vLess(vx, vy, prev, val);
        if (less) { buckets[j] = prev; j--; } else break;
      }
      buckets[j] = val;
    }
    for (let i = lo; i + 1 < hi; i++) {
      const u = buckets[i], v = buckets[i + 1];
      if (u === v) continue;
      const lt = vLess(vx, vy, u, v);
      const cu = lt ? u : v, cv = lt ? v : u, dir = lt ? 1 : -1;
      const p = epoly[e];
      raw.push([cu, cv, p === 0 ? dir : 0, p === 1 ? dir : 0, e]);
    }
  }
  raw.sort((a, b) => a[0] !== b[0] ? a[0] - b[0] : a[1] - b[1]);

  const msegs = [];
  for (let i = 0; i < raw.length; ) {
    const s = raw[i];
    let dA = s[2], dB = s[3], j = i + 1;
    while (j < raw.length && raw[j][0] === s[0] && raw[j][1] === s[1]) {
      dA += raw[j][2]; dB += raw[j][3]; j++;
    }
    if (dA !== 0 || dB !== 0) msegs.push([s[0], s[1], dA, dB, s[4]]);
    i = j;
  }

  const outU = [], outV = [];
  for (let i = 0; i < msegs.length; i++) {
    const s = msegs[i];
    const cu = s[0], cv = s[1], dA = s[2], dB = s[3], oe = s[4];
    const ux = vx[cu], uy = vy[cu], wx = vx[cv], wy = vy[cv];
    const mx = ux + 0.5 * (wx - ux), my = uy + 0.5 * (wy - uy);
    let wAL = 0, wBL = 0, wAR = 0, wBR = 0;
    if (ux === wx) {
      let lo = 0, hi = E; const tgt = my + 1.0e-12;
      while (lo < hi) { const md = (lo + hi) >> 1; if (ymins[ordy[md]] <= tgt) lo = md + 1; else hi = md; }
      for (let k = lo - 1; k >= 0; k--) {
        if (pmaxy[k] <= my - 1.0e-12) break;
        const f = ordy[k]; if (f === oe) continue;
        const up = ay[f] < by[f];
        const ly = up ? ay[f] : by[f], uy0 = up ? by[f] : ay[f];
        if (ly === uy0 || my < ly || my >= uy0) continue;
        const lx = up ? ax[f] : bx[f], ux0 = up ? bx[f] : ax[f];
        if (orient2d(lx, ly, ux0, uy0, mx, my) < 0) {
          const dw = up ? -1 : 1;
          if (epoly[f] === 0) wAL += dw; else wBL += dw;
        }
      }
      wAR = wAL - dA; wBR = wBL - dB;
    } else {
      let lo = 0, hi = E; const tgt = mx + 1.0e-12;
      while (lo < hi) { const md = (lo + hi) >> 1; if (xmins[ordx[md]] <= tgt) lo = md + 1; else hi = md; }
      for (let k = lo - 1; k >= 0; k--) {
        if (pmaxx[k] <= mx - 1.0e-12) break;
        const f = ordx[k]; if (f === oe) continue;
        const l2r = ax[f] < bx[f];
        const lx = l2r ? ax[f] : bx[f], rx = l2r ? bx[f] : ax[f];
        if (lx === rx || mx < lx || mx >= rx) continue;
        const ly = l2r ? ay[f] : by[f], ry = l2r ? by[f] : ay[f];
        if ((ly < ry ? ly : ry) > my) continue;
        if ((ly > ry ? ly : ry) < my || orient2d(lx, ly, rx, ry, mx, my) > 0) {
          const dw = l2r ? 1 : -1;
          if (epoly[f] === 0) wAR += dw; else wBR += dw;
        }
      }
      wAL = wAR + dA; wBL = wBR + dB;
    }
    const inAL = wAL !== 0, inBL = wBL !== 0, inAR = wAR !== 0, inBR = wBR !== 0;
    const outL = op === 0 ? (inAL || inBL) : (op === 1 ? (inAL && inBL) : (inAL && !inBL));
    const outR = op === 0 ? (inAR || inBR) : (op === 1 ? (inAR && inBR) : (inAR && !inBR));
    if (outL && !outR) { outU.push(cu); outV.push(cv); }
    else if (!outL && outR) { outU.push(cv); outV.push(cu); }
  }

  const ocnt = outU.length;
  if (ocnt === 0) return [0, 0.0];
  const head = new Int32Array(V + 1);
  for (let i = 0; i < ocnt; i++) head[outU[i] + 1]++;
  for (let v = 0; v < V; v++) head[v + 1] += head[v];
  const acur = head.slice();
  const adj = new Int32Array(ocnt);
  for (let i = 0; i < ocnt; i++) adj[acur[outU[i]]++] = i;
  for (let v = 0; v < V; v++) {
    const lo = head[v], hi = head[v + 1];
    if (hi - lo > 1) {
      for (let k = lo + 1; k < hi; k++) {
        const ev = adj[k]; let j = k;
        while (j > lo && angleCcwLess(vx, vy, v, outV[ev], outV[adj[j - 1]])) {
          adj[j] = adj[j - 1]; j--;
        }
        adj[j] = ev;
      }
    }
  }
  const used = new Uint8Array(ocnt);
  const stk = new Int32Array(ocnt + 2), sprev = new Int32Array(ocnt + 2);
  const instk = new Int32Array(V); instk.fill(-1);
  const rx = new Float64Array(ocnt + 2), ry = new Float64Array(ocnt + 2);
  let rings = 0, area = 0.0;
  for (let e0 = 0; e0 < ocnt; e0++) {
    if (used[e0]) continue;
    const u0 = outU[e0];
    let top = 1, curE = e0;
    stk[0] = u0; sprev[0] = 0; instk[u0] = 0;
    while (curE >= 0) {
      let u = outU[curE], v = outV[curE];
      used[curE] = 1;
      const pos = instk[v];
      if (pos >= 0) {
        const cnt = top - pos;
        if (cnt >= 3) {
          for (let k = 0; k < cnt; k++) { rx[k] = vx[stk[pos + k]]; ry[k] = vy[stk[pos + k]]; }
          const a = ringArea(rx, ry, cnt);
          if (a !== 0.0) { rings++; area += a; }
        }
        if (pos === 0) { for (let k = 0; k < top; k++) instk[stk[k]] = -1; break; }
        for (let k = pos + 1; k < top; k++) instk[stk[k]] = -1;
        top = pos + 1; u = sprev[pos];
      } else {
        stk[top] = v; sprev[top] = u; instk[v] = top; top++;
      }
      const lo = head[v], hi = head[v + 1], deg = hi - lo;
      curE = -1;
      if (deg === 1) {
        if (!used[adj[lo]]) curE = adj[lo];
      } else if (deg > 1) {
        let bpos = lo;
        while (bpos < hi && !angleCcwLess(vx, vy, v, u, outV[adj[bpos]])) bpos++;
        let idx = (bpos === lo) ? (deg - 1) : (bpos - lo - 1);
        for (let r = 0; r < deg; r++) {
          const cand = adj[lo + idx];
          if (!used[cand]) { curE = cand; break; }
          idx = (idx === 0) ? (deg - 1) : (idx - 1);
        }
      }
      if (curE < 0) { for (let k = 0; k < top; k++) instk[stk[k]] = -1; }
    }
  }
  return [rings, area];
}

function runAll(boxes, qboxes, qpts, gears) {
  const t0 = process.hrtime.bigint();
  const tr = buildRTree(boxes, 50000);
  const qbuf = new Int32Array(4096);
  let bhits = 0, bhash = 0;
  for (let q = 0; q < 2000; q++) {
    const b = q << 2;
    const m = queryBox(tr, qboxes[b], qboxes[b + 1], qboxes[b + 2], qboxes[b + 3], qbuf);
    bhits += m;
    for (let i = 0; i < m; i++) bhash = (bhash * 131 + (q + 1) * 17 + qbuf[i]) & 2147483647;
  }
  const t1 = process.hrtime.bigint();

  const kids = new Int32Array(10), kdists = new Float64Array(10);
  let khash = 0, kdsum = 0.0;
  for (let q = 0; q < 2000; q++) {
    const m = knn(tr, qpts[2 * q], qpts[2 * q + 1], 10, kids, kdists);
    for (let i = 0; i < m; i++) {
      khash = (khash * 131 + 1 + kids[i]) & 2147483647;
      kdsum += kdists[i];
    }
  }
  const t2 = process.hrtime.bigint();

  let brings = 0, basum = 0.0;
  for (let i = 0; i < 200; i++) {
    const off = i * 256;
    const u = polyBoolPair(gears, off, 64, off + 128, 64, 0);
    const inter = polyBoolPair(gears, off, 64, off + 128, 64, 1);
    const diff = polyBoolPair(gears, off, 64, off + 128, 64, 2);
    brings += u[0] + inter[0] + diff[0];
    basum += u[1] + inter[1] + diff[1];
  }
  const t3 = process.hrtime.bigint();

  const kq = Math.floor(kdsum * 10000.0 + 0.5);
  const bq = Math.floor(basum * 10000.0 + 0.5);
  return `${t1 - t0} ${t2 - t1} ${t3 - t2} ${bhits}:${bhash} ${khash}:${kq} ${brings}:${bq}`;
}

const buf = fs.readFileSync(process.argv[2]);
const data = new Float64Array(buf.buffer, buf.byteOffset, 263200);
const boxes = data.subarray(0, 200000);
const qboxes = data.subarray(200000, 208000);
const qpts = data.subarray(208000, 212000);
const gears = data.subarray(212000, 263200);

// Warm up V8 JIT tiers on a small prefix before timing the full workload.
buildRTree(boxes.subarray(0, 4000), 1000);
for (let i = 0; i < 5; i++) polyBoolPair(gears, i * 256, 64, i * 256 + 128, 64, 0);
runAll(boxes, qboxes, qpts, gears);
console.log(runAll(boxes, qboxes, qpts, gears));
