// bench/geo/geo_bench.js -- Node arm of the exp.geo cross-language benchmark (see bench/geo/run.aln).
// Same data, algorithms and RESULT line as bench/geo/geo_bench.c.  Run: node geo_bench.js <workload>
'use strict';

const M48 = 2n ** 48n - 1n;
const A = 25214903917n;
// Shared 48-bit LCG step (BigInt; only data generation uses it, outside every timed region).
function lcg(s) { return Number((BigInt(s) * A + 11n) & M48); }
function u01(s) { return Math.floor(s / 65536) / 4294967296; }
function genPoints(n, s) {
  const v = new Float64Array(2 * n);
  for (let i = 0; i < 2 * n; i++) { s = lcg(s); v[i] = 1000 * u01(s); }
  return v;
}
const now = () => Number(process.hrtime.bigint()) / 1e6;

// ------------------------------------------------------------------ exact predicates
const SPLITTER = 134217729.0;
function twoProd(a, b) {
  const p = a * b;
  let c = SPLITTER * a; const ah = c - (c - a), al = a - ah;
  c = SPLITTER * b; const bh = c - (c - b), bl = b - bh;
  const e1 = p - ah * bh, e2 = e1 - al * bh, e3 = e2 - ah * bl;
  return [p, al * bl - e3];
}
function grow(e, b) {
  const h = []; let q = b;
  for (const x of e) { const s = q + x, bv = s - q, av = s - bv, t = (q - av) + (x - bv); q = s; if (t !== 0) h.push(t); }
  if (q !== 0 || h.length === 0) h.push(q);
  return h;
}
function expSum(e, f) { let h = e.slice(); for (const x of f) h = grow(h, x); return h; }
function expScale(e, b) { let h = [0]; for (const x of e) { const [p, q] = twoProd(x, b); h = grow(h, q); h = grow(h, p); } return h; }
function expSign(e) { for (let i = e.length - 1; i >= 0; i--) if (e[i] !== 0) return e[i] > 0 ? 1 : -1; return 0; }
function orientExact(ax, ay, bx, by, cx, cy) {
  let h = [0];
  for (const [p, q] of [twoProd(ax, by), twoProd(-ax, cy), twoProd(-cx, by), twoProd(-ay, bx), twoProd(ay, cx), twoProd(cy, bx)]) { h = grow(h, p); h = grow(h, q); }
  return expSign(h);
}
function minor2(ax, ay, bx, by) { const [p, q] = twoProd(ax, by), [r, s] = twoProd(-bx, ay); let h = [0]; for (const x of [p, q, r, s]) h = grow(h, x); return h; }
function liftTerm(m, x, y, sgn) { return expSum(expScale(expScale(m, x), sgn * x), expScale(expScale(m, y), sgn * y)); }
function incircleExact(ax, ay, bx, by, cx, cy, dx, dy) {
  const ab = minor2(ax, ay, bx, by), bc = minor2(bx, by, cx, cy), cd = minor2(cx, cy, dx, dy);
  const da = minor2(dx, dy, ax, ay), ac = minor2(ax, ay, cx, cy), bd = minor2(bx, by, dx, dy);
  const cda = expSum(expSum(cd, da), ac), dab = expSum(expSum(da, ab), bd);
  const nbd = bd.map((x) => -x), nac = ac.map((x) => -x);
  const abc = expSum(expSum(ab, bc), nac), bcd = expSum(expSum(bc, cd), nbd);
  const a = liftTerm(bcd, ax, ay, 1), b = liftTerm(cda, bx, by, -1), c = liftTerm(dab, cx, cy, 1), d = liftTerm(abc, dx, dy, -1);
  return expSign(expSum(expSum(a, b), expSum(c, d)));
}
function orientFast(ax, ay, bx, by, cx, cy) {
  const l = (ax - cx) * (by - cy), r = (ay - cy) * (bx - cx), det = l - r;
  if (l > 0) {
    if (r > 0) { const b = 3.3306690738754716e-16 * (l + r); return det > b ? 1 : det < -b ? -1 : 2; }
    return r === r ? 1 : 2;
  }
  if (l < 0) {
    if (r < 0) { const b = 3.3306690738754716e-16 * -(l + r); return det > b ? 1 : det < -b ? -1 : 2; }
    return r === r ? -1 : 2;
  }
  return det > 0 ? 1 : det < 0 ? -1 : det === det ? 0 : 2;
}
function orient(ax, ay, bx, by, cx, cy) {
  const s = orientFast(ax, ay, bx, by, cx, cy);
  return s === 2 ? orientExact(ax, ay, bx, by, cx, cy) : s;
}

// ------------------------------------------------------------------ bucket sort of (k1, k2, id) in parallel arrays
function tLt(k1, k2, id, i, j) {
  if (k1[i] !== k1[j]) return k1[i] < k1[j];
  if (k2[i] !== k2[j]) return k2[i] < k2[j];
  return id[i] < id[j];
}
// Sorts index permutation p[lo, hi) by (k1, k2, id) of the referenced items.
function insSortIdx(p, lo, hi, k1, k2, id) {
  for (let i = lo + 1; i < hi; i++) {
    const x = p[i]; let j = i - 1;
    while (j >= lo && tLt(k1, k2, id, x, p[j])) { p[j + 1] = p[j]; j--; }
    p[j + 1] = x;
  }
}
function mergeSortIdx(p, tmp, lo, hi, k1, k2, id) {
  if (hi - lo <= 16) { insSortIdx(p, lo, hi, k1, k2, id); return; }
  const mid = (lo + hi) >> 1;
  mergeSortIdx(p, tmp, lo, mid, k1, k2, id); mergeSortIdx(p, tmp, mid, hi, k1, k2, id);
  let i = lo, j = mid, k = lo;
  while (i < mid && j < hi) tmp[k++] = tLt(k1, k2, id, p[j], p[i]) ? p[j++] : p[i++];
  while (i < mid) tmp[k++] = p[i++];
  while (j < hi) tmp[k++] = p[j++];
  for (let q = lo; q < hi; q++) p[q] = tmp[q];
}
// Returns the ids of the n triples sorted by (k1, k2, id).
function sortTrips(k1, k2, id, n) {
  const p = new Int32Array(n);
  if (n < 64) { for (let i = 0; i < n; i++) p[i] = i; mergeSortIdx(p, new Int32Array(n), 0, n, k1, k2, id); return p.map((i) => id[i]); }
  let lo = k1[0], hi = k1[0];
  for (let i = 1; i < n; i++) { const x = k1[i]; if (x < lo) lo = x; else if (x > hi) hi = x; }
  const nb = Math.min(n >> 1, 1048576), span = hi - lo, scale = span > 0 ? nb / span : 0;
  const bk = new Int32Array(n), st = new Int32Array(nb + 1);
  for (let i = 0; i < n; i++) {
    const v = (k1[i] - lo) * scale;
    const b = !(v > 0) ? 0 : !(v < nb) ? nb - 1 : Math.floor(v);
    bk[i] = b; st[b + 1]++;
  }
  for (let b = 1; b <= nb; b++) st[b] += st[b - 1];
  const cur = st.slice();
  for (let i = 0; i < n; i++) p[cur[bk[i]]++] = i;
  const tmp = new Int32Array(n);
  for (let b = 0; b < nb; b++) {
    const s = st[b], e = st[b + 1];
    if (e - s <= 1) continue;
    if (e - s <= 48) insSortIdx(p, s, e, k1, k2, id); else mergeSortIdx(p, tmp, s, e, k1, k2, id);
  }
  const out = new Int32Array(n);
  for (let i = 0; i < n; i++) out[i] = id[p[i]];
  return out;
}

// ------------------------------------------------------------------ STR R-tree
function isqrtCeil(n) { const r = Math.floor(Math.sqrt(n)); if (r * r < n) return r + 1; if (r > 1 && (r - 1) * (r - 1) >= n) return r - 1; return r; }
function strOrder(b, m, f) {
  const width = isqrtCeil(Math.floor((m + f - 1) / f)) * f;
  const k1 = new Float64Array(m), k2 = new Float64Array(m), id = new Int32Array(m);
  for (let i = 0; i < m; i++) { k1[i] = 0.5 * (b[4 * i] + b[4 * i + 2]); k2[i] = 0.5 * (b[4 * i + 1] + b[4 * i + 3]); id[i] = i; }
  const xord = sortTrips(k1, k2, id, m), ord = new Int32Array(m);
  for (let s = 0; s < m; s += width) {
    const cnt = s + width < m ? width : m - s;
    const u1 = new Float64Array(cnt), u2 = new Float64Array(cnt), ui = new Int32Array(cnt);
    for (let k = 0; k < cnt; k++) { const i = xord[s + k]; u1[k] = 0.5 * (b[4 * i + 1] + b[4 * i + 3]); u2[k] = 0.5 * (b[4 * i] + b[4 * i + 2]); ui[k] = i; }
    const o = sortTrips(u1, u2, ui, cnt);
    for (let k = 0; k < cnt; k++) ord[s + k] = o[k];
  }
  return ord;
}
function unionGroups(b, off, m, f) {
  const np = Math.floor((m + f - 1) / f), out = new Float64Array(4 * np);
  for (let j = 0; j < np; j++) {
    const lo = j * f, hi = Math.min(lo + f, m);
    let x0 = b[off + 4 * lo], y0 = b[off + 4 * lo + 1], x1 = b[off + 4 * lo + 2], y1 = b[off + 4 * lo + 3];
    for (let i = lo + 1; i < hi; i++) {
      const o = off + 4 * i;
      if (b[o] < x0) x0 = b[o]; if (b[o + 1] < y0) y0 = b[o + 1]; if (b[o + 2] > x1) x1 = b[o + 2]; if (b[o + 3] > y1) y1 = b[o + 3];
    }
    out[4 * j] = x0; out[4 * j + 1] = y0; out[4 * j + 2] = x1; out[4 * j + 3] = y1;
  }
  return out;
}
function groupRanges(m, f, base) {
  const np = Math.floor((m + f - 1) / f), out = new Int32Array(2 * np);
  for (let j = 0; j < np; j++) { out[2 * j] = base + j * f; out[2 * j + 1] = base + Math.min(j * f + f, m); }
  return out;
}
function rtreeBuild(boxes, f) {
  const n = boxes.length / 4, ord = strOrder(boxes, n, f), ebox = new Float64Array(4 * n);
  for (let k = 0; k < n; k++) { const o = 4 * ord[k]; ebox[4 * k] = boxes[o]; ebox[4 * k + 1] = boxes[o + 1]; ebox[4 * k + 2] = boxes[o + 2]; ebox[4 * k + 3] = boxes[o + 3]; }
  const nl = Math.floor((n + f - 1) / f), cap = 2 * nl + 64;
  const nbox = new Float64Array(4 * cap), nchild = new Int32Array(2 * cap);
  let b = unionGroups(ebox, 0, n, f), c = groupRanges(n, f, 0), m = nl, base = 0, used = 0;
  while (m > 1) {
    const o = strOrder(b, m, f);
    for (let k = 0; k < m; k++) {
      const i = o[k];
      for (let q = 0; q < 4; q++) nbox[4 * (used + k) + q] = b[4 * i + q];
      nchild[2 * (used + k)] = c[2 * i]; nchild[2 * (used + k) + 1] = c[2 * i + 1];
    }
    const ub = unionGroups(nbox, 4 * used, m, f), uc = groupRanges(m, f, base);
    b = ub; c = uc; used += m; base += m; m = Math.floor((m + f - 1) / f);
  }
  nbox.set(b, 4 * used); nchild.set(c, 2 * used); used += m;
  return { n, leaves: nl, nodes: used, nbox, nchild, ebox, ids: ord };
}
function boxHit(b, o, x0, y0, x1, y1) { return !(b[o] > x1) && !(b[o + 2] < x0) && !(b[o + 1] > y1) && !(b[o + 3] < y0); }
function queryBbox(t, x0, y0, x1, y1, out, stack) {
  let cnt = 0, sp = 0;
  const root = t.nodes - 1;
  if (t.nodes === 0 || !boxHit(t.nbox, 4 * root, x0, y0, x1, y1)) return 0;
  stack[sp++] = root;
  while (sp > 0) {
    const node = stack[--sp], lo = t.nchild[2 * node], hi = t.nchild[2 * node + 1];
    if (node < t.leaves) { for (let k = lo; k < hi; k++) if (boxHit(t.ebox, 4 * k, x0, y0, x1, y1)) out[cnt++] = t.ids[k]; }
    else { for (let k = lo; k < hi; k++) if (boxHit(t.nbox, 4 * k, x0, y0, x1, y1)) stack[sp++] = k; }
  }
  return cnt;
}
function mindist2(b, o, px, py) {
  const a = b[o] - px, c = px - b[o + 2], d = b[o + 1] - py, e = py - b[o + 3];
  const dx = (a > 0 ? a : 0) + (c > 0 ? c : 0), dy = (d > 0 ? d : 0) + (e > 0 ? e : 0);
  return dx * dx + dy * dy;
}
// Binary min-heap of (d, kind, id) in parallel typed arrays (slot 0 unused).
class Heap {
  constructor() { this.cap = 64; this.n = 0; this.d = new Float64Array(64); this.k = new Int32Array(64); this.i = new Int32Array(64); }
  lt(a, b) { const d = this.d; if (d[a] !== d[b]) return d[a] < d[b]; const k = this.k; if (k[a] !== k[b]) return k[a] < k[b]; return this.i[a] < this.i[b]; }
  swap(a, b) { const d = this.d, k = this.k, i = this.i; let t = d[a]; d[a] = d[b]; d[b] = t; t = k[a]; k[a] = k[b]; k[b] = t; t = i[a]; i[a] = i[b]; i[b] = t; }
  push(dd, kk, ii) {
    if (this.n + 1 >= this.cap) {
      this.cap *= 2; const d = new Float64Array(this.cap), k = new Int32Array(this.cap), i = new Int32Array(this.cap);
      d.set(this.d); k.set(this.k); i.set(this.i); this.d = d; this.k = k; this.i = i;
    }
    let x = ++this.n; this.d[x] = dd; this.k[x] = kk; this.i[x] = ii;
    while (x > 1 && this.lt(x, x >> 1)) { this.swap(x, x >> 1); x >>= 1; }
  }
  pop() {
    this.swap(1, this.n); this.n--;
    let x = 1;
    for (;;) {
      const l = 2 * x, r = l + 1; let m = x;
      if (l <= this.n && this.lt(l, m)) m = l;
      if (r <= this.n && this.lt(r, m)) m = r;
      if (m === x) break;
      this.swap(x, m); x = m;
    }
    return this.n + 1; // slot holding the popped item
  }
}
function knn(t, x, y, k, out, h) {
  if (k > t.n) k = t.n;
  if (k <= 0 || t.nodes === 0) return 0;
  h.n = 0;
  const root = t.nodes - 1; let cnt = 0;
  h.push(mindist2(t.nbox, 4 * root, x, y), 0, root);
  while (cnt < k && h.n > 0) {
    const s = h.pop(), kind = h.k[s], id = h.i[s];
    if (kind === 1) { out[cnt++] = id; continue; }
    const lo = t.nchild[2 * id], hi = t.nchild[2 * id + 1];
    if (id < t.leaves) { for (let e = lo; e < hi; e++) h.push(mindist2(t.ebox, 4 * e, x, y), 1, t.ids[e]); }
    else { for (let e = lo; e < hi; e++) h.push(mindist2(t.nbox, 4 * e, x, y), 0, e); }
  }
  return cnt;
}
function benchRtree() {
  const n = 200000, boxes = new Float64Array(4 * n); let s = 1;
  for (let i = 0; i < n; i++) {
    const s1 = lcg(s), s2 = lcg(s1), s3 = lcg(s2), s4 = lcg(s3);
    const x = 1000 * u01(s1), y = 1000 * u01(s2), w = 2 * u01(s3), hh = 2 * u01(s4);
    boxes[4 * i] = x; boxes[4 * i + 1] = y; boxes[4 * i + 2] = x + w; boxes[4 * i + 3] = y + hh; s = s4;
  }
  const wq = genPoints(5000, 2), kq = genPoints(2000, 3);
  const t0 = now(); const t = rtreeBuild(boxes, 16); const t1 = now();
  const out = new Int32Array(n), stack = new Int32Array(4096);
  let hits = 0, sum = 0;
  for (let q = 0; q < 5000; q++) {
    const x = wq[2 * q], y = wq[2 * q + 1], c = queryBbox(t, x, y, x + 10, y + 10, out, stack);
    hits += c; for (let i = 0; i < c; i++) sum += out[i];
  }
  const t2 = now(); let kn = 0; const h = new Heap();
  for (let q = 0; q < 2000; q++) { const c = knn(t, kq[2 * q], kq[2 * q + 1], 10, out, h); for (let i = 0; i < c; i++) kn += (i + 1) * out[i]; }
  const t3 = now();
  console.log(`RESULT name=rtree checksum=${hits}:${sum}:${kn} ms=${(t3 - t0).toFixed(3)} build_ms=${(t1 - t0).toFixed(3)} bbox_ms=${(t2 - t1).toFixed(3)} knn_ms=${(t3 - t2).toFixed(3)}`);
}

// ------------------------------------------------------------------ Delaunator sweep
function orientFastAbs(ax, ay, bx, by, cx, cy) {
  const l = (ax - cx) * (by - cy), r = (ay - cy) * (bx - cx), det = l - r, b = 3.3306690738754716e-16 * (Math.abs(l) + Math.abs(r));
  return det > b ? 1 : det < -b ? -1 : 2;
}
function dtOrient(c, a, b, d) {
  const s = orientFastAbs(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * d], c[2 * d + 1]);
  return s === 2 ? orientExact(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * d], c[2 * d + 1]) : s;
}
function dtIncircle(c, a, b, cc, d) {
  const dx = c[2 * d], dy = c[2 * d + 1];
  const adx = c[2 * a] - dx, ady = c[2 * a + 1] - dy, bdx = c[2 * b] - dx, bdy = c[2 * b + 1] - dy, cdx = c[2 * cc] - dx, cdy = c[2 * cc + 1] - dy;
  const bc1 = bdx * cdy, bc2 = cdx * bdy, al = adx * adx + ady * ady;
  const ca1 = cdx * ady, ca2 = adx * cdy, bl = bdx * bdx + bdy * bdy;
  const ab1 = adx * bdy, ab2 = bdx * ady, cl = cdx * cdx + cdy * cdy;
  const det = al * (bc1 - bc2) + bl * (ca1 - ca2) + cl * (ab1 - ab2);
  const perm = (Math.abs(bc1) + Math.abs(bc2)) * al + (Math.abs(ca1) + Math.abs(ca2)) * bl + (Math.abs(ab1) + Math.abs(ab2)) * cl;
  const bound = 1.1102230246251577e-15 * perm;
  if (det > bound) return 1;
  if (det < -bound) return -1;
  return incircleExact(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * cc], c[2 * cc + 1], dx, dy);
}
function dist2(c, i, x, y) { const dx = c[2 * i] - x, dy = c[2 * i + 1] - y; return dx * dx + dy * dy; }
function circumradius(c, a, b, d) {
  const ax = c[2 * a], ay = c[2 * a + 1], dx = c[2 * b] - ax, dy = c[2 * b + 1] - ay, ex = c[2 * d] - ax, ey = c[2 * d + 1] - ay;
  const bl = dx * dx + dy * dy, cl = ex * ex + ey * ey, den = 0.5 / (dx * ey - dy * ex);
  const x = (ey * bl - dy * cl) * den, y = (dx * cl - ex * bl) * den;
  return x * x + y * y;
}
function delaunayMesh(c) {
  const n = c.length / 2;
  let minx = c[0], miny = c[1], maxx = c[0], maxy = c[1];
  for (let i = 1; i < n; i++) { const x = c[2 * i], y = c[2 * i + 1]; if (x < minx) minx = x; else if (x > maxx) maxx = x; if (y < miny) miny = y; else if (y > maxy) maxy = y; }
  const cx0 = 0.5 * (minx + maxx), cy0 = 0.5 * (miny + maxy);
  let i0 = 0, i1 = -1, i2 = -1;
  for (let i = 1; i < n; i++) if (dist2(c, i, cx0, cy0) < dist2(c, i0, cx0, cy0)) i0 = i;
  for (let i = 0; i < n; i++) { const d = dist2(c, i, c[2 * i0], c[2 * i0 + 1]); if (d > 0 && (i1 < 0 || d < dist2(c, i1, c[2 * i0], c[2 * i0 + 1]))) i1 = i; }
  for (let i = 0; i < n; i++) {
    if (i === i0 || i === i1) continue;
    const r = circumradius(c, i0, i1, i);
    if (r < Infinity && (i2 < 0 || r < circumradius(c, i0, i1, i2)) && dtOrient(c, i0, i1, i) !== 0) i2 = i;
  }
  if (i2 < 0) return [new Int32Array(0), new Int32Array(0)];
  if (dtOrient(c, i0, i1, i2) < 0) { const t = i1; i1 = i2; i2 = t; }
  const ax = c[2 * i0], ay = c[2 * i0 + 1], dx = c[2 * i1] - ax, dy = c[2 * i1 + 1] - ay, ex = c[2 * i2] - ax, ey = c[2 * i2 + 1] - ay;
  const bl = dx * dx + dy * dy, cl = ex * ex + ey * ey, den = 0.5 / (dx * ey - dy * ex);
  const ccx = ax + (ey * bl - dy * cl) * den, ccy = ay + (dx * cl - ex * bl) * den;
  const k1 = new Float64Array(n), k2 = new Float64Array(n), idv = new Int32Array(n);
  for (let i = 0; i < n; i++) { k1[i] = dist2(c, i, ccx, ccy); idv[i] = i; }
  const ids = sortTrips(k1, k2, idv, n);
  const t3 = 3 * Math.max(2 * n - 5, 1), hs = isqrtCeil(n);
  const tri = new Int32Array(t3), half = new Int32Array(t3), hprev = new Int32Array(n), hnext = new Int32Array(n), htri = new Int32Array(n);
  const hash = new Int32Array(hs).fill(-1);
  let stack = new Int32Array(512), tl = 0, hstart = i0;
  const link = (a, b) => { half[a] = b; if (b >= 0) half[b] = a; };
  const add = (a0, a1, a2, a, b, cc) => { const e = tl; tri[e] = a0; tri[e + 1] = a1; tri[e + 2] = a2; link(e, a); link(e + 1, b); link(e + 2, cc); tl += 3; return e; };
  const hashKey = (i) => {
    const ddx = c[2 * i] - ccx, ddy = c[2 * i + 1] - ccy, p = ddx / (Math.abs(ddx) + Math.abs(ddy));
    const v = ddy > 0 ? 3 - p : 1 + p, k = v / 4 * hs;
    return k > 0 && k < 1e15 ? Math.floor(k) % hs : 0;
  };
  const legalize = (a) => {
    let sp = 0, ar = 0;
    for (;;) {
      const b = half[a], a0 = a - a % 3;
      ar = a0 + (a + 2) % 3;
      if (b < 0) { if (sp === 0) break; a = stack[--sp]; continue; }
      const b0 = b - b % 3, al = a0 + (a + 1) % 3, bl2 = b0 + (b + 2) % 3;
      const p0 = tri[ar], pr = tri[a], pl = tri[al], p1 = tri[bl2];
      if (dtIncircle(c, p0, pr, pl, p1) > 0) {
        tri[a] = p1; tri[b] = p0;
        const hbl = half[bl2];
        if (hbl < 0) { let e = hstart; do { if (htri[e] === bl2) { htri[e] = a; break; } e = hprev[e]; } while (e !== hstart); }
        link(a, hbl); link(b, half[ar]); link(ar, bl2);
        if (sp >= stack.length) { const s2 = new Int32Array(stack.length * 2); s2.set(stack); stack = s2; }
        stack[sp++] = b0 + (b + 1) % 3;
      } else { if (sp === 0) break; a = stack[--sp]; }
    }
    return ar;
  };
  hnext[i0] = hprev[i2] = i1; hnext[i1] = hprev[i0] = i2; hnext[i2] = hprev[i1] = i0;
  htri[i0] = 0; htri[i1] = 1; htri[i2] = 2;
  hash[hashKey(i0)] = i0; hash[hashKey(i1)] = i1; hash[hashKey(i2)] = i2;
  add(i0, i1, i2, -1, -1, -1);
  let kp = -1;
  for (let k = 0; k < n; k++) {
    const i = ids[k];
    if (kp >= 0 && Math.abs(c[2 * i] - c[2 * kp]) <= 2.220446049250313e-16 && Math.abs(c[2 * i + 1] - c[2 * kp + 1]) <= 2.220446049250313e-16) continue;
    kp = i;
    if (i === i0 || i === i1 || i === i2) continue;
    let start = -1; const key = hashKey(i);
    for (let j = 0; j < hs; j++) { start = hash[(key + j) % hs]; if (start >= 0 && start !== hnext[start]) break; }
    start = hprev[start < 0 ? hstart : start];
    let e = start, q;
    for (;;) { q = hnext[e]; if (dtOrient(c, i, e, q) < 0) break; e = q; if (e === start) { e = -1; break; } }
    if (e < 0) continue;
    let tt = add(e, i, hnext[e], -1, -1, htri[e]);
    htri[i] = legalize(tt + 2); htri[e] = tt;
    let nn = hnext[e];
    for (;;) { q = hnext[nn]; if (!(dtOrient(c, i, nn, q) < 0)) break; tt = add(nn, i, q, htri[i], -1, htri[nn]); htri[i] = legalize(tt + 2); hnext[nn] = nn; nn = q; }
    if (e === start) {
      for (;;) { q = hprev[e]; if (!(dtOrient(c, i, q, e) < 0)) break; tt = add(q, i, e, -1, htri[e], htri[q]); legalize(tt + 2); htri[q] = tt; hnext[e] = e; e = q; }
    }
    hstart = hprev[i] = e; hnext[e] = hprev[nn] = i; hnext[i] = nn;
    hash[hashKey(i)] = i; hash[hashKey(e)] = e;
  }
  return [tri.subarray(0, tl), half.subarray(0, tl)];
}
function delaunay(c) { return delaunayMesh(c)[0]; }
function benchDelaunay() {
  const pts = genPoints(50000, 4);
  const t0 = now(); const tri = delaunay(pts); const t1 = now();
  let h = 0;
  for (let k = 0; k < tri.length / 3; k++) {
    const x = tri[3 * k], y = tri[3 * k + 1], z = tri[3 * k + 2];
    const a = Math.min(x, y, z), cc = Math.max(x, y, z), b = x + y + z - a - cc;
    h = (h + Number((BigInt(a) * 2654435761n + BigInt(b) * 2246822519n + BigInt(cc) * 3266489917n) & 0xFFFFFFFFn)) % 4294967296;
  }
  console.log(`RESULT name=delaunay checksum=${tri.length / 3}:${h} ms=${(t1 - t0).toFixed(3)}`);
}

// ------------------------------------------------------------------ hull, pip
function benchHull() {
  const n = 200000, c = genPoints(n, 5);
  const t0 = now();
  const k1 = new Float64Array(n), k2 = new Float64Array(n), idv = new Int32Array(n);
  for (let i = 0; i < n; i++) { k1[i] = c[2 * i]; k2[i] = c[2 * i + 1]; idv[i] = i; }
  const ids = sortTrips(k1, k2, idv, n);
  const h = new Int32Array(2 * n + 2); let k = 0;
  const turn = (p) => { const a = h[k - 2], b = h[k - 1]; return orient(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * p], c[2 * p + 1]); };
  for (let i = 0; i < n; i++) { const p = ids[i]; while (k >= 2 && turn(p) <= 0) k--; h[k++] = p; }
  const lim = k;
  for (let i = n - 2; i >= 0; i--) { const p = ids[i]; while (k > lim && turn(p) <= 0) k--; h[k++] = p; }
  const cnt = k - 1;
  const t1 = now();
  let s = 0; for (let i = 0; i < cnt; i++) s += (i + 1) * h[i];
  console.log(`RESULT name=hull checksum=${cnt}:${s} ms=${(t1 - t0).toFixed(3)}`);
}
const isFinite_ = (x) => x === x && x < Infinity && x > -Infinity;
const between = (a, b, p) => (!(p < a) && !(p > b)) || (!(p < b) && !(p > a));
function pipRing(r, px, py) {
  const n = r.length / 2; let cnt = 0;
  for (let i = 0; i < n; i++) {
    const j = i + 1 === n ? 0 : i + 1, ay = r[2 * i + 1], by = r[2 * j + 1];
    let up;
    if (ay > py) { if (by > py) continue; up = false; }
    else if (by > py) up = true;
    else if (ay !== py) continue;
    else {
      const ax = r[2 * i], bx = r[2 * j];
      if (ax === px) return -1;
      if (by === py && isFinite_(ax) && isFinite_(bx) && between(ax, bx, px)) return -1;
      continue;
    }
    const ax = r[2 * i], bx = r[2 * j];
    if (!(isFinite_(ax) && isFinite_(ay) && isFinite_(bx) && isFinite_(by))) continue;
    const o = orient(ax, ay, bx, by, px, py);
    if (o === 0) { if (between(ax, bx, px) && between(ay, by, py)) return -1; continue; }
    if (up ? o > 0 : o < 0) cnt++;
  }
  return cnt & 1;
}
function benchPip() {
  const ring = new Float64Array(2000); let s = 6;
  for (let i = 0; i < 1000; i++) {
    s = lcg(s);
    ring[2 * i] = i < 500 ? 2 * i : 999 - 2 * (i - 500);
    ring[2 * i + 1] = i < 500 ? 300 + 100 * u01(s) : 600 + 100 * u01(s);
  }
  const q = genPoints(100000, 7);
  const t0 = now(); let ins = 0, bnd = 0, sum = 0;
  for (let i = 0; i < 100000; i++) { const c = pipRing(ring, q[2 * i], q[2 * i + 1]); if (c < 0) bnd++; else if (c === 1) { ins++; sum += i; } }
  const t1 = now();
  console.log(`RESULT name=pip checksum=${ins}:${bnd}:${sum} ms=${(t1 - t0).toFixed(3)}`);
}

// ------------------------------------------------------------------ WKB polygons
function wkbDecodePolygon(buf) {
  const len = buf.length;
  if (len < 5 || buf[0] > 1) return null;
  const be = buf[0] === 0, dv = new DataView(buf.buffer, buf.byteOffset, len);
  const ty = dv.getUint32(1, !be);
  const srid = (ty & 0x20000000) !== 0, ez = (ty & 0x80000000) !== 0, em = (ty & 0x40000000) !== 0;
  const base = ty & 0x1FFFFFFF, iso = base % 1000, dim = Math.floor(base / 1000);
  const layout = ez || em ? (dim > 0 ? -1 : (ez ? 1 : 0) + (em ? 2 : 0)) : dim <= 3 ? dim : -1;
  if (iso !== 3 || layout < 0) return null;
  let pos = 5 + (srid ? 4 : 0);
  const stride = layout === 0 ? 2 : layout === 3 ? 4 : 3;
  if (pos + 4 > len) return null;
  const nr = dv.getUint32(pos, !be); pos += 4;
  if (nr > Math.floor((len - pos) / 4) || nr > 1048576) return null;
  const rings = []; let coords = 0;
  for (let r = 0; r < nr; r++) {
    if (pos + 4 > len) return null;
    const np = dv.getUint32(pos, !be); pos += 4;
    if (np > Math.floor((len - pos) / (8 * stride)) || coords + np > 16777216) return null;
    const lanes = np * stride, v = new Float64Array(lanes);
    for (let k = 0; k < lanes; k++) { const x = dv.getFloat64(pos + 8 * k, !be); if (!isFinite_(x)) return null; v[k] = x; }
    rings.push(v); pos += 8 * lanes; coords += np;
  }
  if (pos !== len) return null;
  return { layout, rings };
}
function wkbEncodePolygon(p) {
  let n = 9; for (const r of p.rings) n += 4 + 8 * r.length;
  const o = new Uint8Array(n), dv = new DataView(o.buffer);
  const stride = p.layout === 0 ? 2 : p.layout === 3 ? 4 : 3;
  o[0] = 1; dv.setUint32(1, 3 + 1000 * p.layout, true); dv.setUint32(5, p.rings.length, true);
  let w = 9;
  for (const r of p.rings) { dv.setUint32(w, r.length / stride, true); w += 4; for (let k = 0; k < r.length; k++) { dv.setFloat64(w, r[k], true); w += 8; } }
  return o;
}
function benchWkb() {
  const n = 50000, ws = []; let s = 8;
  for (let j = 0; j < n; j++) {
    const m = 8 + j % 9, nr = j % 5 === 0 ? 2 : 1, rings = [];
    for (let r = 0; r < nr; r++) {
      const mm = r === 0 ? m : 5, v = new Float64Array(2 * (mm + 1));
      for (let i = 0; i < mm; i++) { s = lcg(s); v[2 * i] = 1000 * u01(s); s = lcg(s); v[2 * i + 1] = 1000 * u01(s); }
      v[2 * mm] = v[0]; v[2 * mm + 1] = v[1]; rings.push(v);
    }
    ws.push(wkbEncodePolygon({ layout: 0, rings }));
  }
  const t0 = now(); const os = new Array(n);
  for (let j = 0; j < n; j++) { const p = wkbDecodePolygon(ws[j]); if (!p) throw new Error('decode failed'); os[j] = wkbEncodePolygon(p); }
  const t1 = now();
  let eq = 0, bytes = 0;
  for (let j = 0; j < n; j++) { if (Buffer.compare(Buffer.from(os[j].buffer, os[j].byteOffset, os[j].length), Buffer.from(ws[j].buffer, ws[j].byteOffset, ws[j].length)) === 0) eq++; bytes += os[j].length; }
  console.log(`RESULT name=wkb checksum=${eq}:${bytes} ms=${(t1 - t0).toFixed(3)}`);
}

const w = process.argv[2] || '';
const table = { rtree: benchRtree, delaunay: benchDelaunay, hull: benchHull, pip: benchPip, wkb: benchWkb };
if (!table[w]) { console.error('usage: geo_bench <rtree|delaunay|hull|pip|wkb>'); process.exit(2); }
table[w]();
