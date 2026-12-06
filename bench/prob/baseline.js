/* V8 comparison arm with packed numeric buffers and worker-thread HMC. */
'use strict';
const { Worker, isMainThread, parentPort, workerData } = require('node:worker_threads');
const K = 32, T = 50000, D = 10;
const quant = x => Math.trunc(x * 100000);
const obs = i => (7 * i + Math.floor(i / 13)) % 8;

function table(n, em) {
  const a = new Float64Array(K * n);
  for (let i = 0; i < K; ++i) {
    let sum = 0;
    for (let j = 0; j < n; ++j) {
      const w = 1 + (i * 17 + j * 13) % 31 + (em ? (i % 8 === j ? 100 : 0) : (i === j ? 200 : 0));
      a[i * n + j] = w; sum += w;
    }
    for (let j = 0; j < n; ++j) a[i * n + j] /= sum;
  }
  return a;
}

function hmm() {
  const a = table(K, false), e = table(8, true), la = a.map(Math.log), le = e.map(Math.log);
  const alpha = new Float64Array(T * K), w = new Uint8Array(T * K), path = new Uint8Array(T);
  let score = new Float64Array(K), next = new Float64Array(K), ll = 0;
  for (let t = 0; t < T; ++t) {
    const y = obs(t); let z = 0;
    for (let j = 0; j < K; ++j) {
      let sum = 1 / K, best = Math.log(1 / K), old = 0;
      if (t) {
        sum = 0; best = -Infinity;
        for (let i = 0; i < K; ++i) {
          sum += alpha[(t - 1) * K + i] * a[i * K + j];
          const s = score[i] + la[i * K + j];
          if (s > best) { best = s; old = i; }
        }
      }
      alpha[t * K + j] = sum * e[j * 8 + y]; z += alpha[t * K + j];
      next[j] = best + le[j * 8 + y]; w[t * K + j] = old;
    }
    for (let j = 0; j < K; ++j) alpha[t * K + j] /= z;
    const tmp = score; score = next; next = tmp;
    ll += Math.log(z);
  }
  let max = 0, gamma = 0;
  for (let j = 1; j < K; ++j) if (score[j] > score[max]) max = j;
  const best = score[max], b = new Float64Array(K).fill(1), bn = new Float64Array(K);
  for (let t = T - 1; t >= 0; --t) {
    path[t] = max; max = w[t * K + max];
    if (t % 127 === 0) {
      let z = 0;
      for (let j = 0; j < K; ++j) z += alpha[t * K + j] * b[j];
      gamma += alpha[t * K + t % K] * b[t % K] / z;
    }
    if (t) {
      const y = obs(t); let z = 0;
      for (let i = 0; i < K; ++i) {
        let s = 0;
        for (let j = 0; j < K; ++j) s += a[i * K + j] * e[j * 8 + y] * b[j];
        bn[i] = s; z += s;
      }
      for (let i = 0; i < K; ++i) b[i] = bn[i] / z;
    }
  }
  let ph = 0;
  for (const j of path) ph = (131 * ph + j) % 1000000007;
  return `${quant(ll)}:${quant(best)}:${quant(gamma)}:${ph}`;
}

function count(m) { let n = 1; for (;m;m &= m-1) n *= 2; return n; }
function spread(i, m) {
  let s = 0;
  for (;m;m &= m-1, i >>= 1) if (i&1) s |= m&-m;
  return s;
}
function pack(s, m) {
  let i = 0, j = 1;
  for (;m;m &= m-1, j <<= 1) if (s&(m&-m)) i |= j;
  return i;
}
function family(i, pos, val) {
  const c = 1 << i, e = 1 << pos, p = i ? c >> 1 : 0, q = i%4 === 3 ? c >> 3 : 0;
  const m = (c|p|q)&~e, xs = new Float64Array(count(m));
  for (let j = 0; j < xs.length; ++j) {
    const s = spread(j, m) | (val ? e : 0), k = Number(!!(s&p)) + 2*Number(!!(s&q));
    const z = (4 + (i*11 + k*7)%25)/32;
    xs[j] = s&c ? z : 1-z;
  }
  return [m, xs];
}
function bn() {
  let sum = 0, mass = 0;
  for (let qi = 0; qi < 200; ++qi) {
    const x = qi%20, pos = (7*qi+13)%20, val = Math.floor(qi/3)%2;
    let fs = Array.from({length:20}, (_, i) => family(i, pos, val));
    for (let i = 0; i < 20; ++i) if (i !== x && i !== pos) {
      const bit = 1<<i, bucket = [], left = [];
      let m = 0;
      for (const f of fs) { if (f[0]&bit) { bucket.push(f); m |= f[0]; } else left.push(f); }
      m &= ~bit;
      const out = new Float64Array(count(m));
      for (let j = 0; j < out.length; ++j) {
        const s = spread(j, m); let a = 1, b = 1;
        for (const [fm, xs] of bucket) { a *= xs[pack(s,fm)]; b *= xs[pack(s|bit,fm)]; }
        out[j] = a+b;
      }
      left.push([m,out]); fs = left;
    }
    let a = 1, b = 1;
    for (const [m,xs] of fs) { a *= xs[0]; b *= xs[Number(!!m)]; }
    sum += b/(a+b); mass += Math.log(a+b);
  }
  return `${quant(sum)}:${quant(mass)}`;
}

const GAMMA = 0x9e3779b97f4a7c15n, MASK = (1n<<64n)-1n;
function mix(z) {
  z = ((z^(z>>30n))*0xbf58476d1ce4e5b9n)&MASK;
  z = ((z^(z>>27n))*0x94d049bb133111ebn)&MASK;
  return z^(z>>31n);
}
function evalPoint(q, g) {
  let lp = 0;
  for (let j = 0; j < D; ++j) {
    const l = j ? q[j-1] : 0, r = j < D-1 ? q[j+1] : 0, d = j && j < D-1 ? 1.2025 : 1;
    g[j] = (0.45*(l+r)-d*q[j])/0.7975; lp += (0.5*q[j])*g[j];
  }
  return lp;
}
function kinetic(v) { let s = 0; for (const x of v) s += (0.5*x)*x; return s; }
function chain(id) {
  let seed = mix((713n+GAMMA*BigInt(id+1))&MASK);
  const unit = () => { seed = (seed+GAMMA)&MASK; return 1-Number(mix(seed)>>11n)/9007199254740992; };
  const x = new Float64Array(D).fill(id-1), q = new Float64Array(D), g = new Float64Array(D), gg = new Float64Array(D);
  const v = new Float64Array(D), p = new Float64Array(D), draws = new Float64Array(D*5000);
  let lp = evalPoint(x,g), yes = 0, sum = 0;
  for (let i = 0; i < 5200; ++i) {
    for (let j = 0; j < D; ++j) {
      v[j] = Math.sqrt(-2*Math.log(unit()))*Math.cos(6.283185307179586*unit());
      p[j] = v[j]+(0.5*0.29)*g[j]; q[j] = x[j];
    }
    let next = 0;
    for (let k = 0; k < 5; ++k) {
      for (let j = 0; j < D; ++j) q[j] += 0.29*p[j];
      next = evalPoint(q,gg);
      for (let j = 0; j < D; ++j) p[j] += (k===4 ? 0.5*0.29 : 0.29)*gg[j];
    }
    const delta = (next-lp)+(kinetic(v)-kinetic(p)), u = unit();
    if (delta>=0 || Math.log(u)<delta) { if(i>=200) ++yes; lp=next; x.set(q); g.set(gg); }
    if (i >= 200) draws.set(x,(i-200)*D);
  }
  for (let i = 0; i < draws.length; ++i) sum += (1+i%D)*draws[i];
  return `${yes}:${quant(sum)}`;
}
async function main(work) {
  if (work === 'hmm') return hmm();
  if (work === 'bn') return bn();
  const ids = [0,1,2,3];
  if (work === 'hmc1') return 'HMC:'+ids.map(chain).join(':');
  if (work !== 'hmc4') throw new Error(work);
  const results = await Promise.all(ids.map(id => new Promise((resolve, reject) => {
    const worker = new Worker(__filename, {workerData:id});
    worker.once('message', resolve);
    worker.once('error', reject);
    worker.once('exit', code => {if (code !== 0) reject(new Error(`worker exit ${code}`));});
  })));
  return 'HMC:'+results.join(':');
}
if (isMainThread) main(process.argv[2]).then(x => console.log('CHECK',x)).catch(e => { console.error(e); process.exitCode = 2; });
else parentPort.postMessage(chain(workerData));
