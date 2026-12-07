// Node.js (warmed V8) benchmark baseline for exact network flows & matching.
// Uses the same contiguous CSR/array core algorithms (Int32Array / Float64Array), verifying Dinic
// min-cut, Min-Cost complementary slackness, JV duals, and HK Konig cover; omitting input
// validation and Blossom Tutte-Berge certification.
'use strict';

class Lcg {
  constructor(seed) { this.s = seed | 0; }
  next() {
    this.s = (Math.imul(this.s, 1664525) + 1013904223) & 0x7fffffff;
    return this.s;
  }
  rng(lo, hi) {
    return lo + ((this.next() >>> 15) % (hi - lo + 1));
  }
}

function solveDinic(n, u, v, cap, src, sink) {
  const m = u.length, arcs = 2 * m;
  const deg = new Int32Array(n);
  for (let i = 0; i < m; i++) { deg[u[i]]++; deg[v[i]]++; }
  const head = new Int32Array(n + 1), cur = new Int32Array(n);
  let off = 0;
  for (let i = 0; i < n; i++) { head[i] = off; cur[i] = off; off += deg[i]; }
  head[n] = off;
  const to = new Int32Array(arcs), rev = new Int32Array(arcs), fwd = new Int32Array(m);
  const rem = new Float64Array(arcs);
  for (let i = 0; i < m; i++) {
    const a = u[i], b = v[i], pa = cur[a]++, pb = cur[b]++;
    to[pa] = b; to[pb] = a; rev[pa] = pb; rev[pb] = pa; fwd[i] = pa; rem[pa] = cap[i];
  }
  const level = new Int32Array(n), q = new Int32Array(n);
  const stkV = new Int32Array(n), stkA = new Int32Array(n);
  let flow = 0;
  for (;;) {
    level.fill(-1);
    level[src] = 0; q[0] = src;
    let qh = 0, qt = 1;
    while (qh < qt) {
      const x = q[qh++], nl = level[x] + 1;
      for (let a = head[x], end = head[x + 1]; a < end; a++) {
        if (rem[a] > 0) {
          const w = to[a];
          if (level[w] < 0) { level[w] = nl; q[qt++] = w; }
        }
      }
    }
    if (level[sink] < 0) break;
    cur.set(head.subarray(0, n));
    stkV[0] = src;
    let depth = 0;
    for (;;) {
      const x = stkV[depth];
      if (x === sink) {
        let pushed = 1e15;
        for (let k = 0; k < depth; k++) { const c = rem[stkA[k]]; if (c < pushed) pushed = c; }
        let ret = -1;
        for (let k = 0; k < depth; k++) {
          const a = stkA[k];
          rem[a] -= pushed; rem[rev[a]] += pushed;
          if (ret < 0 && rem[a] === 0) ret = k;
        }
        flow += pushed; depth = ret; cur[stkV[ret]]++;
        continue;
      }
      const end = head[x + 1], nl = level[x] + 1;
      let a = cur[x];
      while (a < end && !(rem[a] > 0 && level[to[a]] === nl)) a++;
      if (a < end) { cur[x] = a; stkA[depth] = a; stkV[++depth] = to[a]; }
      else {
        cur[x] = end; level[x] = -1;
        if (depth === 0) break;
        depth--; cur[stkV[depth]]++;
      }
    }
  }
  const net = new Float64Array(n);
  let cutCap = 0;
  for (let i = 0; i < m; i++) {
    const f = rem[rev[fwd[i]]];
    net[u[i]] -= f; net[v[i]] += f;
    if (level[u[i]] >= 0 && level[v[i]] < 0) cutCap += cap[i];
  }
  if (cutCap !== flow || net[src] !== -flow || net[sink] !== flow) throw new Error('dinic cert fail');
  return flow;
}

function solveMincost(n, u, v, cap, ec, src, sink) {
  const INF = 1e15;
  const m = u.length, arcs = 2 * m;
  const deg = new Int32Array(n);
  let hasNeg = false;
  for (let i = 0; i < m; i++) {
    deg[u[i]]++; deg[v[i]]++;
    if (cap[i] > 0 && ec[i] < 0) hasNeg = true;
  }
  const head = new Int32Array(n + 1), cur = new Int32Array(n);
  let off = 0;
  for (let i = 0; i < n; i++) { head[i] = off; cur[i] = off; off += deg[i]; }
  head[n] = off;
  const to = new Int32Array(arcs), rev = new Int32Array(arcs), fwd = new Int32Array(m);
  const rem = new Float64Array(arcs), ac = new Float64Array(arcs);
  for (let i = 0; i < m; i++) {
    const a = u[i], b = v[i], pa = cur[a]++, pb = cur[b]++;
    to[pa] = b; to[pb] = a; rev[pa] = pb; rev[pb] = pa; fwd[i] = pa;
    rem[pa] = cap[i]; ac[pa] = ec[i]; ac[pb] = -ec[i];
  }
  const pi = new Float64Array(n), dist = new Float64Array(n), prevArc = new Int32Array(n);
  const hv = new Int32Array(n), hd = new Float64Array(n), hp = new Int32Array(n), spfaLen = new Int32Array(n);

  if (hasNeg) {
    let qh = 0, qcnt = n;
    for (let i = 0; i < n; i++) { hv[i] = i; hp[i] = 1; }
    while (qcnt > 0) {
      const x = hv[qh++]; if (qh === n) qh = 0;
      qcnt--; hp[x] = 0;
      const px = pi[x], lx = spfaLen[x];
      for (let a = head[x], end = head[x + 1]; a < end; a++) {
        if (rem[a] > 0) {
          const w = to[a], cand = px + ac[a];
          if (cand < pi[w]) {
            pi[w] = cand; spfaLen[w] = lx + 1;
            if (spfaLen[w] >= n) throw new Error('neg cycle');
            if (!hp[w]) {
              let slot = qh + qcnt; if (slot >= n) slot -= n;
              hv[slot] = w; qcnt++; hp[w] = 1;
            }
          }
        }
      }
    }
  }

  let flow = 0;
  for (;;) {
    dist.fill(INF); prevArc.fill(-1); hp.fill(-1);
    dist[src] = 0; hv[0] = src; hd[0] = 0; hp[src] = 0;
    let hsz = 1;
    while (hsz > 0) {
      const x = hv[0];
      if (x === sink) break;
      const key = hd[0] + pi[x];
      hsz--; hp[x] = -2;
      if (hsz > 0) {
        const lv = hv[hsz], ld = hd[hsz];
        let k = 0;
        for (;;) {
          const l = (k << 1) + 1;
          if (l >= hsz) break;
          const r = l + 1;
          let ci = l;
          if (r < hsz && (hd[r] < hd[l] || (hd[r] === hd[l] && hv[r] < hv[l]))) ci = r;
          if (hd[ci] < ld || (hd[ci] === ld && hv[ci] < lv)) {
            hv[k] = hv[ci]; hd[k] = hd[ci]; hp[hv[ci]] = k; k = ci;
          } else break;
        }
        hv[k] = lv; hd[k] = ld; hp[lv] = k;
      }
      for (let a = head[x], end = head[x + 1]; a < end; a++) {
        if (rem[a] > 0) {
          const w = to[a], pos = hp[w];
          if (pos >= -1) {
            const cand = key + ac[a] - pi[w];
            if (cand < dist[w]) {
              dist[w] = cand; prevArc[w] = a;
              let k = (pos < 0) ? hsz++ : pos;
              while (k > 0) {
                const par = (k - 1) >> 1;
                if (cand < hd[par] || (cand === hd[par] && w < hv[par])) {
                  hv[k] = hv[par]; hd[k] = hd[par]; hp[hv[par]] = k; k = par;
                } else break;
              }
              hv[k] = w; hd[k] = cand; hp[w] = k;
            }
          }
        }
      }
    }
    if (dist[sink] >= INF) break;
    const dt = dist[sink];
    for (let i = 0; i < n; i++) if (dist[i] < dt) pi[i] += dist[i] - dt;
    let delta = INF;
    for (let x = sink; x !== src; ) {
      const a = prevArc[x];
      if (rem[a] < delta) delta = rem[a];
      x = to[rev[a]];
    }
    for (let x = sink; x !== src; ) {
      const a = prevArc[x];
      rem[a] -= delta; rem[rev[a]] += delta;
      x = to[rev[a]];
    }
    flow += delta;
  }
  let totCost = 0;
  const net = new Float64Array(n);
  for (let i = 0; i < m; i++) {
    const f = rem[rev[fwd[i]]];
    totCost += f * ec[i];
    net[u[i]] -= f; net[v[i]] += f;
    const rc = ec[i] + pi[u[i]] - pi[v[i]];
    if ((f < cap[i] && rc < 0) || (f > 0 && rc > 0)) throw new Error('mc cert fail');
  }
  if (net[src] !== -flow || net[sink] !== flow) throw new Error('mc cons fail');
  return flow * 1000000000 + totCost;
}

function solveJV(n, costs) {
  const INF = 1e15;
  const u = new Float64Array(n), v = new Float64Array(n), spc = new Float64Array(n);
  const c4r = new Int32Array(n).fill(-1), r4c = new Int32Array(n).fill(-1);
  const rem = new Int32Array(n), path = new Int32Array(n), vr = new Int32Array(n), vc = new Int32Array(n);
  for (let curRow = 0; curRow < n; curRow++) {
    for (let j = 0; j < n; j++) { spc[j] = INF; rem[j] = n - 1 - j; }
    let i = curRow, nrem = n, nvr = 0, nvc = 0, sink = -1, minVal = 0;
    while (sink < 0) {
      vr[nvr++] = i;
      const ui = u[i], rowOff = i * n;
      let bidx = -1, lowest = INF;
      for (let idx = 0; idx < nrem; idx++) {
        const j = rem[idx];
        const r = minVal + costs[rowOff + j] - ui - v[j];
        if (r < spc[j]) { spc[j] = r; path[j] = i; }
        const cur = spc[j];
        if (bidx < 0 || cur < lowest || (cur === lowest && r4c[j] < 0 && r4c[rem[bidx]] >= 0)) {
          bidx = idx; lowest = cur;
        }
      }
      minVal = lowest;
      const j = rem[bidx];
      rem[bidx] = rem[--nrem];
      vc[nvc++] = j;
      if (r4c[j] < 0) sink = j; else i = r4c[j];
    }
    u[curRow] += minVal;
    for (let k = 1; k < nvr; k++) { const r = vr[k]; u[r] += minVal - spc[c4r[r]]; }
    for (let k = 0; k < nvc; k++) { const j = vc[k]; v[j] -= minVal - spc[j]; }
    let j = sink;
    for (;;) {
      const r = path[j], prevJ = c4r[r];
      r4c[j] = r; c4r[r] = j;
      if (r === curRow) break;
      j = prevJ;
    }
  }
  let tot = 0, dsum = 0;
  for (let i = 0; i < n; i++) {
    tot += costs[i * n + c4r[i]]; dsum += u[i] + v[i];
    const ui = u[i], off = i * n;
    for (let j = 0; j < n; j++) if (ui + v[j] > costs[off + j]) throw new Error('jv dual fail');
  }
  if (tot !== dsum) throw new Error('jv cert fail');
  return tot;
}

function solveHK(nl, nr, u, v) {
  const m = u.length;
  const deg = new Int32Array(nl);
  for (let i = 0; i < m; i++) deg[u[i]]++;
  const head = new Int32Array(nl + 1), cur = new Int32Array(nl);
  let off = 0;
  for (let i = 0; i < nl; i++) { head[i] = off; cur[i] = off; off += deg[i]; }
  head[nl] = off;
  const to = new Int32Array(m);
  for (let i = 0; i < m; i++) to[cur[u[i]]++] = v[i];
  const lm = new Int32Array(nl).fill(-1), rm = new Int32Array(nr).fill(-1);
  for (let i = 0; i < m; i++) {
    if (lm[u[i]] < 0 && rm[v[i]] < 0) { lm[u[i]] = v[i]; rm[v[i]] = u[i]; }
  }
  const dist = new Int32Array(nl), q = new Int32Array(nl);
  const stkU = new Int32Array(nl), stkV = new Int32Array(nl);
  for (;;) {
    let qh = 0, qt = 0, fd = -1;
    for (let i = 0; i < nl; i++) {
      if (lm[i] < 0) { dist[i] = 0; q[qt++] = i; } else dist[i] = -1;
    }
    while (qh < qt) {
      const x = q[qh++], dx = dist[x];
      if (fd >= 0 && dx >= fd) continue;
      const nd = dx + 1;
      for (let a = head[x], end = head[x + 1]; a < end; a++) {
        const w = to[a], mw = rm[w];
        if (mw < 0) { if (fd < 0) fd = nd; }
        else if (dist[mw] < 0) { dist[mw] = nd; q[qt++] = mw; }
      }
    }
    if (fd < 0) break;
    cur.set(head.subarray(0, nl));
    for (let root = 0; root < nl; root++) {
      if (lm[root] >= 0) continue;
      stkU[0] = root;
      let depth = 0;
      for (;;) {
        const x = stkU[depth], dx = dist[x], a = cur[x], end = head[x + 1];
        if (a === end) { dist[x] = -1; if (depth === 0) break; depth--; continue; }
        cur[x] = a + 1;
        const w = to[a], mw = rm[w];
        if (mw < 0 && dx + 1 === fd) {
          stkV[depth] = w;
          for (let k = 0; k <= depth; k++) { lm[stkU[k]] = stkV[k]; rm[stkV[k]] = stkU[k]; }
          break;
        } else if (mw >= 0 && dist[mw] === dx + 1) {
          stkV[depth] = w; stkU[++depth] = mw;
        }
      }
    }
  }
  let sz = 0, vc = 0;
  for (let i = 0; i < nl; i++) { if (lm[i] >= 0) sz++; if (dist[i] < 0) vc++; }
  for (let j = 0; j < nr; j++) if (rm[j] >= 0 && dist[rm[j]] >= 0) vc++;
  for (let i = 0; i < m; i++) {
    if (!(dist[u[i]] < 0 || (rm[v[i]] >= 0 && dist[rm[v[i]]] >= 0))) throw new Error('hk cover fail');
  }
  if (sz !== vc) throw new Error('hk konig fail');
  return sz;
}

function solveBlossom(n, u, v) {
  const m = u.length, deg = new Int32Array(n);
  for (let i = 0; i < m; i++) { deg[u[i]]++; deg[v[i]]++; }
  const head = new Int32Array(n + 1), cur = new Int32Array(n);
  let off = 0;
  for (let i = 0; i < n; i++) { head[i] = off; cur[i] = off; off += deg[i]; }
  head[n] = off;
  const to = new Int32Array(2 * m);
  for (let i = 0; i < m; i++) { to[cur[u[i]]++] = v[i]; to[cur[v[i]]++] = u[i]; }
  const mate = new Int32Array(n).fill(-1), p = new Int32Array(n).fill(-1);
  const base = new Int32Array(n), state = new Int32Array(n).fill(-1);
  for (let i = 0; i < n; i++) base[i] = i;
  for (let i = 0; i < m; i++) if (mate[u[i]] < 0 && mate[v[i]] < 0) { mate[u[i]] = v[i]; mate[v[i]] = u[i]; }
  const q = new Int32Array(n), touched = new Int32Array(n);
  const lcaMark = new Int32Array(n), blosMark = new Int32Array(n);
  let nt = 0, lcaSt = 0, blosSt = 0;
  for (let root = 0; root < n; root++) {
    if (mate[root] >= 0) continue;
    for (let i = 0; i < nt; i++) { const x = touched[i]; p[x] = -1; base[x] = x; state[x] = -1; }
    nt = 0; state[root] = 0; q[0] = root; touched[nt++] = root;
    let qh = 0, qt = 1, found = false;
    while (qh < qt && !found) {
      const x = q[qh++];
      for (let a = head[x], end = head[x + 1]; a < end; a++) {
        const w = to[a];
        if (base[x] === base[w] || mate[x] === w) continue;
        if (state[w] === 0) {
          lcaSt++;
          let ca = x, cb = w;
          for (;;) { ca = base[ca]; lcaMark[ca] = lcaSt; if (mate[ca] < 0) break; ca = p[mate[ca]]; }
          for (;;) { cb = base[cb]; if (lcaMark[cb] === lcaSt) break; cb = p[mate[cb]]; }
          const b = cb;
          blosSt++;
          let cv = x, ch = w;
          while (base[cv] !== b) {
            blosMark[base[cv]] = blosMark[base[mate[cv]]] = blosSt;
            p[cv] = ch; ch = mate[cv]; cv = p[mate[cv]];
          }
          cv = w; ch = x;
          while (base[cv] !== b) {
            blosMark[base[cv]] = blosMark[base[mate[cv]]] = blosSt;
            p[cv] = ch; ch = mate[cv]; cv = p[mate[cv]];
          }
          for (let i = 0; i < nt; i++) {
            const t = touched[i];
            if (blosMark[base[t]] === blosSt) {
              base[t] = b;
              if (state[t] !== 0) { state[t] = 0; q[qt++] = t; }
            }
          }
        } else if (state[w] < 0) {
          p[w] = x;
          if (mate[w] < 0) {
            touched[nt++] = w;
            let v0 = w;
            while (v0 >= 0) {
              const pv = p[v0], ppv = mate[pv];
              mate[v0] = pv; mate[pv] = v0; v0 = ppv;
            }
            found = true; break;
          }
          const mw = mate[w];
          state[w] = 1; touched[nt++] = w;
          state[mw] = 0; touched[nt++] = mw;
          q[qt++] = mw;
        }
      }
    }
  }
  let sz = 0;
  for (let i = 0; i < n; i++) if (mate[i] > i) sz++;
  return sz;
}

function genDinic() {
  const r = new Lcg(1010101);
  const u = new Int32Array(80000), v = new Int32Array(80000), c = new Float64Array(80000);
  for (let i = 0; i < 100; i++) {
    const c1 = r.rng(50, 150), c2 = r.rng(50, 150);
    u[2 * i] = 0; v[2 * i] = 1 + i; c[2 * i] = c1;
    u[2 * i + 1] = 9899 + i; v[2 * i + 1] = 9999; c[2 * i + 1] = c2;
  }
  for (let i = 200; i < 80000; i++) {
    const a = r.rng(0, 9899), la = (a / 100) | 0;
    const k = r.rng(0, 9), maxDl = Math.min(99 - la, 4);
    const dl = (k === 0 && la > 0) ? -1 : r.rng(1, maxDl);
    const lb = la + dl, b0 = lb * 100 + r.rng(0, 99);
    u[i] = a; v[i] = (a === b0) ? ((a + 1) % 10000) : b0; c[i] = r.rng(1, 100);
  }
  return [u, v, c];
}

function genMincost() {
  const r = new Lcg(2020202);
  const phi = new Float64Array(1000);
  for (let i = 0; i < 1000; i++) phi[i] = r.rng(-50, 50);
  const u = new Int32Array(8000), v = new Int32Array(8000), c = new Float64Array(8000), w = new Float64Array(8000);
  for (let i = 0; i < 20; i++) {
    const c1 = r.rng(5, 20), r1 = r.rng(0, 40), c2 = r.rng(5, 20), r2 = r.rng(0, 40);
    const b1 = 1 + i, a2 = 979 + i;
    u[2 * i] = 0; v[2 * i] = b1; c[2 * i] = c1; w[2 * i] = r1 - phi[0] + phi[b1];
    u[2 * i + 1] = a2; v[2 * i + 1] = 999; c[2 * i + 1] = c2; w[2 * i + 1] = r2 - phi[a2] + phi[999];
  }
  for (let i = 40; i < 8000; i++) {
    const a = r.rng(0, 979), la = (a / 20) | 0, maxDl = Math.min(49 - la, 3);
    const k = r.rng(0, 9), dl = (k === 0) ? 0 : r.rng(1, maxDl);
    const lb = la + dl, b0 = lb * 20 + r.rng(0, 19);
    const b = (a === b0) ? ((a + 1) % 1000) : b0;
    const cp = r.rng(1, 15), rc = r.rng(0, 40);
    u[i] = a; v[i] = b; c[i] = cp; w[i] = rc - phi[a] + phi[b];
  }
  return [u, v, c, w];
}

function genLSA() {
  const r = new Lcg(3030303), a = new Float64Array(160000);
  for (let i = 0; i < 160000; i++) a[i] = r.rng(-5000, 5000);
  return a;
}

function genBip() {
  const r = new Lcg(4040404), u = new Int32Array(64000), v = new Int32Array(64000);
  for (let i = 0; i < 64000; i++) { u[i] = r.rng(0, 7999); v[i] = r.rng(0, 7999); }
  return [u, v];
}

function genBlos() {
  const r = new Lcg(5050505), u = new Int32Array(900), v = new Int32Array(900);
  for (let i = 0; i < 200; i++) { const g = (i / 5) | 0, o = i % 5; u[i] = g * 5 + o; v[i] = g * 5 + (o + 1) % 5; }
  for (let i = 200; i < 260; i++) { const k = i - 200, g = (k / 3) | 0, o = k % 3; u[i] = 200 + g * 3 + o; v[i] = 200 + g * 3 + (o + 1) % 3; }
  for (let i = 260; i < 900; i++) {
    const a = r.rng(0, 299), b0 = r.rng(0, 299);
    u[i] = a; v[i] = (a === b0) ? ((a + 1) % 300) : b0;
  }
  return [u, v];
}

const work = process.argv[2] || '';
if (work === 'dinic') {
  const [u, v, c] = genDinic();
  for (let w = 0; w < 2; w++) solveDinic(10000, u, v, c, 0, 9999);
  const t0 = process.hrtime.bigint();
  let chk = 0;
  for (let r = 0; r < 5; r++) chk = solveDinic(10000, u, v, c, 0, 9999);
  const dt = Number((process.hrtime.bigint() - t0) / 5n);
  console.log(`CHECK ${chk} ${dt}`);
} else if (work === 'mincost') {
  const [u, v, c, ec] = genMincost();
  for (let w = 0; w < 2; w++) solveMincost(1000, u, v, c, ec, 0, 999);
  const t0 = process.hrtime.bigint();
  let chk = 0;
  for (let r = 0; r < 5; r++) chk = solveMincost(1000, u, v, c, ec, 0, 999);
  const dt = Number((process.hrtime.bigint() - t0) / 5n);
  console.log(`CHECK ${chk} ${dt}`);
} else if (work === 'jv') {
  const a = genLSA();
  for (let w = 0; w < 2; w++) solveJV(400, a);
  const t0 = process.hrtime.bigint();
  let chk = 0;
  for (let r = 0; r < 5; r++) chk = solveJV(400, a);
  const dt = Number((process.hrtime.bigint() - t0) / 5n);
  console.log(`CHECK ${chk} ${dt}`);
} else if (work === 'hk') {
  const [u, v] = genBip();
  for (let w = 0; w < 2; w++) solveHK(8000, 8000, u, v);
  const t0 = process.hrtime.bigint();
  let chk = 0;
  for (let r = 0; r < 5; r++) chk = solveHK(8000, 8000, u, v);
  const dt = Number((process.hrtime.bigint() - t0) / 5n);
  console.log(`CHECK ${chk} ${dt}`);
} else if (work === 'blossom') {
  const [u, v] = genBlos();
  for (let w = 0; w < 5; w++) solveBlossom(300, u, v);
  const t0 = process.hrtime.bigint();
  let chk = 0;
  for (let r = 0; r < 20; r++) chk = solveBlossom(300, u, v);
  const dt = Number((process.hrtime.bigint() - t0) / 20n);
  console.log(`CHECK ${chk} ${dt}`);
} else if (work === 'match') {
  const a = genLSA(), [bu, bv] = genBip(), [nu, nv] = genBlos();
  solveJV(400, a); solveHK(8000, 8000, bu, bv); solveBlossom(300, nu, nv);
  const t0 = process.hrtime.bigint();
  let c1 = 0, c2 = 0, c3 = 0;
  for (let r = 0; r < 3; r++) {
    c1 = solveJV(400, a); c2 = solveHK(8000, 8000, bu, bv); c3 = solveBlossom(300, nu, nv);
  }
  const dt = Number((process.hrtime.bigint() - t0) / 3n);
  console.log(`CHECK ${c1}:${c2}:${c3} ${dt}`);
} else process.exit(2);
