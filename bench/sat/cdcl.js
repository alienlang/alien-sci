// bench/sat/cdcl.js -- MiniSat-class CDCL comparator for bench/sat (Node.js).
//
// A line-for-line port of bench/sat/cdcl.c implementing the exact search of bench/sat/README.md, so conflict,
// decision and propagation counts match the C, Go, Python and Alien (lib/exp/sat_cdcl_kernel.aln) solvers. Every array
// is a typed array; watch lists are growable Int32Array pairs (cref, blocker).
//
// Usage: node cdcl.js FILE.cnf [PROOF.drat]
'use strict';
const fs = require('fs');

const REASON_NONE = -1;
const HDR = 3;
const LBD_BUCKETS = 64;

function die(msg) {
  process.stderr.write('cdcl: ' + msg + '\n');
  process.exit(2);
}

// Growable Int32Array with an explicit length.
class IVec {
  constructor(cap) {
    this.data = new Int32Array(cap > 0 ? cap : 4);
    this.size = 0;
  }
  push(x) {
    if (this.size === this.data.length) {
      const d = new Int32Array(this.data.length * 2);
      d.set(this.data);
      this.data = d;
    }
    this.data[this.size++] = x;
  }
  push2(a, b) {
    if (this.size + 2 > this.data.length) {
      const d = new Int32Array(this.data.length * 2);
      d.set(this.data);
      this.data = d;
    }
    this.data[this.size++] = a;
    this.data[this.size++] = b;
  }
}

function parse(buf) {
  let pos = 0;
  let bol = true;
  const n = buf.length;
  function skip() {
    while (pos < n) {
      const b = buf[pos];
      if (b === 10) {
        bol = true;
        pos++;
      } else if (b === 32 || b === 9 || b === 13) {
        pos++;
      } else if (bol && b === 99) {
        while (pos < n && buf[pos] !== 10) pos++;
      } else {
        return;
      }
    }
  }
  function readInt() {
    skip();
    bol = false;
    let neg = false;
    if (pos < n && buf[pos] === 45) {
      neg = true;
      pos++;
    }
    if (pos >= n || buf[pos] < 48 || buf[pos] > 57) die('bad DIMACS integer');
    let x = 0;
    while (pos < n && buf[pos] >= 48 && buf[pos] <= 57) {
      x = x * 10 + (buf[pos] - 48);
      if (x > 100000000) die('DIMACS integer too large');
      pos++;
    }
    return neg ? -x : x;
  }
  skip();
  if (buf.toString('latin1', pos, pos + 5) !== 'p cnf') die('missing problem line');
  pos += 5;
  const nv = readInt();
  const nc = readInt();
  const flat = new IVec(n >> 1);
  for (let k = 0; k < nc; k++) {
    for (;;) {
      const x = readInt();
      if (x < -nv || x > nv) die('literal out of range');
      flat.push(x);
      if (x === 0) break;
    }
  }
  return [nv, flat];
}

function solve(nvars, flat, proofPath, parseNs, emit) {
  const start = process.hrtime.bigint();
  const proofParts = [];
  const nl = 2 * nvars + 2;
  const nn = nvars + 1;
  const val = new Int8Array(nl);
  const bins = new Array(nl);
  const watches = new Array(nl);
  for (let i = 0; i < nl; i++) {
    bins[i] = new IVec(4);
    watches[i] = new IVec(8);
  }
  const level = new Int32Array(nn);
  const reason = new Int32Array(nn);
  const phase = new Int8Array(nn).fill(1);
  const seen = new Uint8Array(nn);
  const trail = new Int32Array(nn);
  const trailLim = new Int32Array(nn);
  const act = new Int32Array(nn);
  const heap = new Int32Array(nn);
  const heapIdx = new Int32Array(nn).fill(-1);
  const learnt = new Int32Array(nn);
  const toclear = new Int32Array(2 * nn + 2);
  const stack = new Int32Array(2 * nn + 2);
  const lvlStamp = new Int32Array(nn);
  let ca = new Int32Array(1024);
  let caSize = 0;
  let trailSize = 0, qhead = 0, dl = 0, heapSize = 0, varInc = 4096;
  let learntSize = 0, toclearSize = 0, stamp = 0, pathC = 0, confA = 0, confB = 0;
  let conflicts = 0, decisions = 0, propagations = 0, restarts = 0, reductions = 0, learntLits = 0, deleted = 0;

  function writeProof(lits, from, count, del) {
    if (proofPath === null) return;
    let line = del ? 'd ' : '';
    for (let i = 0; i < count; i++) {
      const l = lits[from + i];
      line += ((l & 1) ? -(l >> 1) : (l >> 1)) + ' ';
    }
    proofParts.push(line + '0\n');
  }

  function heapUp(i) {
    const x = heap[i];
    const ax = act[x];
    while (i > 0) {
      const p = (i - 1) >> 1;
      const y = heap[p];
      if (!(ax > act[y])) break;
      heap[i] = y;
      heapIdx[y] = i;
      i = p;
    }
    heap[i] = x;
    heapIdx[x] = i;
  }

  function heapDown(i) {
    const x = heap[i];
    const ax = act[x];
    for (;;) {
      const l = 2 * i + 1;
      if (l >= heapSize) break;
      const r = l + 1;
      const c = (r < heapSize && act[heap[r]] > act[heap[l]]) ? r : l;
      if (!(act[heap[c]] > ax)) break;
      heap[i] = heap[c];
      heapIdx[heap[i]] = i;
      i = c;
    }
    heap[i] = x;
    heapIdx[x] = i;
  }

  function heapInsert(v) {
    heapIdx[v] = heapSize;
    heap[heapSize++] = v;
    heapUp(heapIdx[v]);
  }

  function heapPop() {
    const x = heap[0];
    heap[0] = heap[--heapSize];
    heapIdx[heap[0]] = 0;
    heapIdx[x] = -1;
    if (heapSize > 1) heapDown(0);
    return x;
  }

  function bump(v) {
    act[v] += varInc;
    if (heapIdx[v] >= 0) heapUp(heapIdx[v]);
  }

  function decay() {
    varInc += Math.floor(varInc / 19);
    if (varInc > (1 << 26)) {
      for (let i = 1; i <= nvars; i++) act[i] >>= 14;
      varInc >>= 14;
    }
  }

  function enqueue(lit, why) {
    const v = lit >> 1;
    val[lit] = 1;
    val[lit ^ 1] = -1;
    level[v] = dl;
    reason[v] = why;
    trail[trailSize++] = lit;
  }

  function cancelUntil(lvl) {
    if (dl <= lvl) return;
    const stop = trailLim[lvl];
    for (let c = trailSize - 1; c >= stop; c--) {
      const lit = trail[c];
      const v = lit >> 1;
      val[lit] = 0;
      val[lit ^ 1] = 0;
      phase[v] = lit & 1;
      if (heapIdx[v] < 0) heapInsert(v);
    }
    trailSize = qhead = stop;
    dl = lvl;
  }

  function allocClause(lits, from, n, info) {
    if (caSize + HDR + n > ca.length) {
      let cap = ca.length;
      while (caSize + HDR + n > cap) cap *= 2;
      const d = new Int32Array(cap);
      d.set(ca.subarray(0, caSize));
      ca = d;
    }
    const c = caSize;
    ca[c] = n;
    ca[c + 1] = info;
    ca[c + 2] = 0;
    for (let i = 0; i < n; i++) ca[c + HDR + i] = lits[from + i];
    caSize += HDR + n;
    return c;
  }

  function propagate() {
    while (qhead < trailSize) {
      const p = trail[qhead++];
      const falseLit = p ^ 1;
      propagations++;
      const bl = bins[p];
      const bd = bl.data;
      for (let k = 0, bn = bl.size; k < bn; k++) {
        const q = bd[k];
        const vq = val[q];
        if (vq === 1) continue;
        if (vq === -1) {
          confA = falseLit;
          confB = q;
          return -2;
        }
        enqueue(q, -2 - falseLit);
      }
      const wl = watches[p];
      const ws = wl.data;
      let i = 0;
      let n = wl.size;
      while (i < n) {
        const blocker = ws[i + 1];
        if (val[blocker] === 1) {
          i += 2;
          continue;
        }
        const cr = ws[i];
        const c0 = ca[cr + HDR];
        const c1 = ca[cr + HDR + 1];
        const other = c0 ^ c1 ^ falseLit;
        if (other !== blocker && val[other] === 1) {
          ws[i + 1] = other;
          i += 2;
          continue;
        }
        const end = cr + HDR + ca[cr];
        let k = cr + HDR + 2;
        while (k < end && val[ca[k]] === -1) k++;
        if (k < end) {
          const lit = ca[k];
          if (c0 === falseLit) ca[cr + HDR] = lit;
          else ca[cr + HDR + 1] = lit;
          ca[k] = falseLit;
          watches[lit ^ 1].push2(cr, other);
          n -= 2;
          ws[i] = ws[n];
          ws[i + 1] = ws[n + 1];
          continue;
        }
        ws[i + 1] = other;
        i += 2;
        if (val[other] === -1) {
          wl.size = n;
          return cr;
        }
        enqueue(other, cr);
      }
      wl.size = n;
    }
    return REASON_NONE;
  }

  function visit(q) {
    const v = q >> 1;
    if (seen[v] === 0 && level[v] > 0) {
      bump(v);
      seen[v] = 1;
      if (level[v] >= dl) pathC++;
      else learnt[learntSize++] = q;
    }
  }

  function visitReason(r, skip) {
    if (r >= 0) {
      const sz = ca[r];
      for (let k = 0; k < sz; k++) {
        const l = ca[r + HDR + k];
        if ((l >> 1) !== skip) visit(l);
      }
    } else {
      visit(-2 - r);
    }
  }

  function abstractLevel(v) {
    return (1 << (level[v] & 31)) >>> 0;
  }

  function litRedundant(p, absLevels) {
    const top = toclearSize;
    let sp = 0;
    stack[sp++] = p;
    while (sp > 0) {
      const q = stack[--sp];
      const r = reason[q >> 1];
      const n = r >= 0 ? ca[r] : 1;
      for (let k = 0; k < n; k++) {
        const l = r >= 0 ? ca[r + HDR + k] : -2 - r;
        const v = l >> 1;
        if (v === (q >> 1)) continue;
        if (seen[v] === 0 && level[v] > 0) {
          if (reason[v] !== REASON_NONE && ((abstractLevel(v) & absLevels) >>> 0) !== 0) {
            seen[v] = 1;
            stack[sp++] = l;
            toclear[toclearSize++] = l;
          } else {
            for (let j = top; j < toclearSize; j++) seen[toclear[j] >> 1] = 0;
            toclearSize = top;
            return false;
          }
        }
      }
    }
    return true;
  }

  // Returns [backjump level, lbd]; the clause is learnt[0..learntSize).
  function analyze(confl) {
    let idx = trailSize - 1;
    let p = 0;
    pathC = 0;
    learntSize = 1;
    if (confl >= 0) {
      const sz = ca[confl];
      for (let k = 0; k < sz; k++) visit(ca[confl + HDR + k]);
    } else {
      visit(confA);
      visit(confB);
    }
    for (;;) {
      while (seen[trail[idx] >> 1] === 0) idx--;
      p = trail[idx--];
      seen[p >> 1] = 0;
      if (--pathC === 0) break;
      visitReason(reason[p >> 1], p >> 1);
    }
    learnt[0] = p ^ 1;
    let absLevels = 0;
    for (let i = 1; i < learntSize; i++) absLevels = (absLevels | abstractLevel(learnt[i] >> 1)) >>> 0;
    toclearSize = 0;
    for (let i = 0; i < learntSize; i++) toclear[toclearSize++] = learnt[i];
    let j = 1;
    for (let i = 1; i < learntSize; i++) {
      const v = learnt[i] >> 1;
      if (reason[v] === REASON_NONE || !litRedundant(learnt[i], absLevels)) learnt[j++] = learnt[i];
    }
    learntSize = j;
    for (let i = 0; i < toclearSize; i++) seen[toclear[i] >> 1] = 0;
    let bt = 0;
    if (learntSize > 1) {
      let mi = 1;
      for (let i = 2; i < learntSize; i++) if (level[learnt[i] >> 1] > level[learnt[mi] >> 1]) mi = i;
      const t = learnt[1];
      learnt[1] = learnt[mi];
      learnt[mi] = t;
      bt = level[learnt[1] >> 1];
    }
    stamp++;
    let lbd = 0;
    for (let i = 0; i < learntSize; i++) {
      const lv = level[learnt[i] >> 1];
      if (lvlStamp[lv] !== stamp) {
        lvlStamp[lv] = stamp;
        lbd++;
      }
    }
    return [bt, lbd];
  }

  function locked(c) {
    const l0 = ca[c + HDR];
    const l1 = ca[c + HDR + 1];
    return (val[l0] === 1 && reason[l0 >> 1] === c) || (val[l1] === 1 && reason[l1 >> 1] === c);
  }

  function reducible(c) {
    return (ca[c + 1] & 3) === 2 && (ca[c + 1] >> 2) > 2 && !locked(c);
  }

  function reduceDB() {
    const cnt = new Int32Array(LBD_BUCKETS);
    let ncand = 0;
    for (let c = 0; c < caSize; c += HDR + ca[c]) {
      if (!reducible(c)) continue;
      const l = ca[c + 1] >> 2;
      cnt[l < LBD_BUCKETS ? l : LBD_BUCKETS - 1]++;
      ncand++;
    }
    const target = ncand >> 1;
    let acc = 0;
    let t = LBD_BUCKETS - 1;
    while (t > 2 && acc + cnt[t] <= target) acc += cnt[t--];
    let extra = target - acc;
    for (let c = 0; c < caSize; c += HDR + ca[c]) {
      if (!reducible(c)) continue;
      let l = ca[c + 1] >> 2;
      if (l >= LBD_BUCKETS) l = LBD_BUCKETS - 1;
      if (l > t || (l === t && extra > 0)) {
        if (l === t) extra--;
        ca[c + 1] |= 1;
        deleted++;
        writeProof(ca, c + HDR, ca[c], true);
      }
    }
    let dst = 0;
    for (let c = 0; c < caSize; c += HDR + ca[c]) {
      if (!(ca[c + 1] & 1)) {
        ca[c + 2] = dst;
        dst += HDR + ca[c];
      }
    }
    for (let lit = 2; lit < 2 * nvars + 2; lit++) {
      const wl = watches[lit];
      const ws = wl.data;
      let k = 0;
      for (let i = 0; i < wl.size; i += 2) {
        const cr = ws[i];
        if (ca[cr + 1] & 1) continue;
        ws[k] = ca[cr + 2];
        ws[k + 1] = ws[i + 1];
        k += 2;
      }
      wl.size = k;
    }
    for (let i = 0; i < trailSize; i++) {
      const v = trail[i] >> 1;
      if (reason[v] >= 0) reason[v] = ca[reason[v] + 2];
    }
    for (let c = 0; c < caSize;) {
      const next = c + HDR + ca[c];
      if (!(ca[c + 1] & 1)) {
        const d = ca[c + 2];
        if (d !== c) ca.copyWithin(d, c, next);
      }
      c = next;
    }
    caSize = dst;
    reductions++;
  }

  function luby(x) {
    let size = 1;
    let seq = 0;
    while (size < x + 1) {
      seq++;
      size = 2 * size + 1;
    }
    while (size - 1 !== x) {
      size = (size - 1) >> 1;
      seq--;
      x = x % size;
    }
    return 2 ** seq;
  }

  let nextReduce = 2000;
  let reduceGap = 2000;

  // Returns 10 (SAT), 20 (UNSAT), or 0 when this restart's conflict budget is spent.
  function search(budget) {
    let local = 0;
    for (;;) {
      const confl = propagate();
      if (confl !== REASON_NONE) {
        conflicts++;
        local++;
        if (dl === 0) return 20;
        const [bt, lbd] = analyze(confl);
        cancelUntil(bt);
        learntLits += learntSize;
        writeProof(learnt, 0, learntSize, false);
        if (learntSize === 1) {
          enqueue(learnt[0], REASON_NONE);
        } else if (learntSize === 2) {
          bins[learnt[0] ^ 1].push(learnt[1]);
          bins[learnt[1] ^ 1].push(learnt[0]);
          enqueue(learnt[0], -2 - learnt[1]);
        } else {
          const cr = allocClause(learnt, 0, learntSize, (lbd << 2) | 2);
          watches[learnt[0] ^ 1].push2(cr, learnt[1]);
          watches[learnt[1] ^ 1].push2(cr, learnt[0]);
          enqueue(learnt[0], cr);
        }
        decay();
      } else {
        if (local >= budget) {
          cancelUntil(0);
          return 0;
        }
        if (conflicts >= nextReduce) {
          reduceDB();
          reduceGap += 300;
          nextReduce = conflicts + reduceGap;
        }
        let next = 0;
        while (next === 0 || val[2 * next] !== 0) {
          if (heapSize === 0) return 10;
          next = heapPop();
        }
        decisions++;
        trailLim[dl++] = trailSize;
        enqueue(2 * next + phase[next], REASON_NONE);
      }
    }
  }

  // Normalizes and installs the clauses; returns true when a clause is empty or units contradict.
  function install() {
    const mark = new Int32Array(nn);
    const markLit = new Int32Array(nn);
    const occurs = new Uint8Array(nn);
    const cl = new Int32Array(nn);
    const fd = flat.data;
    let unsat = false;
    let id = 0;
    for (let i = 0; i < flat.size;) {
      id++;
      let k = 0;
      let taut = false;
      for (; fd[i] !== 0; i++) {
        const x = fd[i];
        const v = x < 0 ? -x : x;
        const lit = 2 * v + (x < 0 ? 1 : 0);
        if (mark[v] === id) {
          if (markLit[v] !== lit) taut = true;
          continue;
        }
        mark[v] = id;
        markLit[v] = lit;
        cl[k++] = lit;
      }
      i++;
      if (taut) continue;
      for (let j = 0; j < k; j++) occurs[cl[j] >> 1] = 1;
      if (k === 0) {
        unsat = true;
      } else if (k === 1) {
        if (val[cl[0]] === -1) unsat = true;
        else if (val[cl[0]] === 0) enqueue(cl[0], REASON_NONE);
      } else if (k === 2) {
        bins[cl[0] ^ 1].push(cl[1]);
        bins[cl[1] ^ 1].push(cl[0]);
      } else {
        const cr = allocClause(cl, 0, k, 0);
        watches[cl[0] ^ 1].push2(cr, cl[1]);
        watches[cl[1] ^ 1].push2(cr, cl[0]);
      }
    }
    for (let v = 1; v <= nvars; v++) if (occurs[v]) heapInsert(v);
    return unsat;
  }

  let status = 20;
  if (!install()) {
    for (let r = 0; ; r++) {
      status = search(100 * luby(r));
      if (status !== 0) break;
      restarts++;
    }
  }
  const elapsed = process.hrtime.bigint() - start;
  if (!emit) return status;
  if (proofPath !== null) {
    if (status === 20) proofParts.push('0\n');
    fs.writeFileSync(proofPath, proofParts.join(''));
  }
  const out = [];
  out.push(status === 10 ? 's SATISFIABLE' : 's UNSATISFIABLE');
  out.push(`c stats conflicts ${conflicts} decisions ${decisions} propagations ${propagations} restarts ${restarts} ` +
           `reductions ${reductions} learnt_lits ${learntLits} deleted ${deleted} parse_ns ${parseNs} solve_ns ${elapsed}`);
  if (status === 10) {
    const vs = new Array(nvars);
    for (let v = 1; v <= nvars; v++) vs[v - 1] = val[2 * v] === 1 ? v : -v;
    out.push('v ' + vs.join(' ') + ' 0');
  }
  process.stdout.write(out.join('\n') + '\n');
  return status;
}

function main() {
  if (process.argv.length < 3) die('usage: node cdcl.js FILE.cnf [PROOF.drat]');
  const start = process.hrtime.bigint();
  const [nvars, flat] = parse(fs.readFileSync(process.argv[2]));
  const parseNs = process.hrtime.bigint() - start;
  const proof = process.argv.length > 3 ? process.argv[3] : null;
  const warm = proof === null ? Number(process.env.SAT_WARMUP || '0') : 0;
  for (let i = 0; i < warm; i++) solve(nvars, flat, null, parseNs, false);
  process.exitCode = solve(nvars, flat, proof, parseNs, true);
}

main();
