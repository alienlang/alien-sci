// Native Node/V8 reference for the same row-major OT workloads.
'use strict';
const S = 256, E = 96, G = 64, Z = G * G, K = 4;
const vec = n => new Float64Array(n);
const iv = n => new Int32Array(n);
function check(d) { if (!d) throw new Error('OT benchmark certificate failed'); }
function mass(v) {
  let s = 0, e = 0;
  for (const x of v) { const y = x - e, t = s + y; e = (t - s) - y; s = t; }
  return s;
}
function update(c, w, g, out) {
  for (let i = 0; i < S; ++i) {
    const off = i * S;
    let peak = -Infinity, sum = 0;
    for (let j = 0; j < S; ++j) peak = Math.max(peak, g[j] - c[off + j]);
    for (let j = 0; j < S; ++j) sum += Math.exp(((g[j] - c[off + j]) - peak) / 0.05);
    out[i] = 0.05 * Math.log(w[i]) - (peak + 0.05 * Math.log(sum));
  }
}
function sinkhorn(a, b, c) {
  const ct = vec(S*S), f = vec(S), g = vec(S), p = vec(S*S), col = vec(S);
  for (let i = 0; i < S; ++i) for (let j = 0; j < S; ++j) ct[j*S+i] = c[i*S+j];
  for (let it = 0; it < 100; ++it) { update(c, a, g, f); update(ct, b, f, g); }
  let cost = 0, entropy = 0, er = 0, ec = 0;
  for (let i = 0; i < S; ++i) {
    let row = 0;
    for (let j = 0; j < S; ++j) {
      const k = i*S+j, z = ((f[i] - c[k]) + g[j]) / 0.05, v = Math.exp(z);
      p[k] = v; cost += v*c[k]; row += v; col[j] += v;
      if (v !== 0) entropy += v*(z-1);
    }
    er += Math.abs(row-a[i]);
  }
  for (let j = 0; j < S; ++j) ec += Math.abs(col[j]-b[j]);
  check(Number.isFinite(cost+0.05*entropy) && Number.isFinite(er) && Number.isFinite(ec));
  return [p, cost];
}
function emd(a, b, c) {
  let scale = 0;
  for (const x of c) scale = Math.max(scale, Math.abs(x));
  if (scale > 0 && scale !== 1) c = c.map(x => x / scale);
  const V = 2*E, L = V-1, ids = iv(L), flow = vec(L), dual = vec(V), par = iv(V);
  const head = iv(V), next = iv(2*L), depth = iv(V), slots = iv(V), queue = iv(V), path = iv(V);
  let i = 0, j = 0, u = a[0], v = b[0];
  for (let k = 0; k < L; ++k) {
    const x = Math.min(u, v);
    ids[k] = i*E+j; flow[k] = x;
    if (k+1 === L) break;
    if (i+1 < E && (j+1 === E || u <= v)) { u = a[++i]; v -= x; }
    else { u -= x; v = b[++j]; }
  }
  let bland = false;
  for (let it = 0; ; ++it) {
    head.fill(-1);
    for (let k = 0; k < L; ++k) {
      const i = (ids[k]/E)|0, j = E+ids[k]%E;
      next[2*k] = head[i]; head[i] = 2*k;
      next[2*k+1] = head[j]; head[j] = 2*k+1;
    }
    par[0] = -1; dual[0] = depth[0] = queue[0] = 0;
    for (let q = 0, tail = 1; q < tail; ++q) {
      const v = queue[q];
      for (let arc = head[v]; arc >= 0; arc = next[arc]) {
        const k = arc>>1, e = ids[k], w = v < E ? E+e%E : (e/E)|0;
        if (w === par[v]) continue;
        par[w] = v; slots[w] = k; depth[w] = depth[v]+1;
        dual[w] = c[e]-dual[v]; queue[tail++] = w;
      }
    }
    let enter = -1, best = -2.5e-14;
    for (let i = 0; i < E && !(bland && enter >= 0); ++i) for (let j = 0; j < E; ++j) {
      const k = i*E+j, v = E+j, rc = c[k]-(dual[i]+dual[v]);
      if (rc < best && par[i] !== v && par[v] !== i) {
        best = rc; enter = k; if (bland) break;
      }
    }
    if (enter < 0) break;
    check(it < 20000);
    let i = (enter/E)|0, j = E+enter%E, len = 0, leave = -1, step = 0;
    while (i !== j) {
      const left = depth[i] >= depth[j], v = left ? i : j, k = slots[v];
      const minus = left ? v < E : v >= E;
      path[len++] = minus ? -(k+1) : k+1;
      if (minus && (leave < 0 || flow[k] < step || (flow[k] === step && ids[k] < ids[leave]))) {
        step = flow[k]; leave = k;
      }
      if (left) i = par[v]; else j = par[v];
    }
    for (let k = 0; k < len; ++k) {
      const x = path[k];
      if (x < 0) flow[-x-1] -= step; else flow[x-1] += step;
    }
    ids[leave] = enter; flow[leave] = step; bland = step < 1e-16;
  }
  const plan = vec(E*E), sums = vec(V), terms = vec(L), du = vec(E), dv = vec(E);
  for (let k = 0; k < L; ++k) {
    const x = ids[k];
    plan[x] = flow[k]; sums[(x/E)|0] += flow[k]; sums[E+x%E] += flow[k]; terms[k] = flow[k]*c[x];
  }
  let er = 0, ec = 0;
  for (let i = 0; i < E; ++i) {
    er += Math.abs(sums[i]-a[i]); ec += Math.abs(sums[E+i]-b[i]); du[i] = a[i]*dual[i]; dv[i] = b[i]*dual[E+i];
    for (let j = 0; j < E; ++j) check(dual[i]+dual[E+j]-c[i*E+j] < 1e-12);
  }
  const cost = mass(terms);
  check(er < 1e-12 && ec < 1e-12 && Math.abs(cost-(mass(du)+mass(dv))) < 1e-11);
  return [plan, cost*scale];
}
function filter(k, v, tmp, out) {
  for (let y = 0; y < G; ++y) for (let x = 0; x < G; ++x) {
    let s = 0;
    for (let i = 0; i < G; ++i) s += k[Math.abs(i-x)]*v[y*G+i];
    tmp[y*G+x] = s;
  }
  for (let y = 0; y < G; ++y) for (let x = 0; x < G; ++x) {
    let s = 0;
    for (let i = 0; i < G; ++i) s += k[Math.abs(i-y)]*tmp[i*G+x];
    out[y*G+x] = s;
  }
}
function barycenter(a) {
  const k = vec(G), v = a.map(() => vec(Z).fill(1)), z = a.map(() => vec(Z));
  const u = vec(Z), tmp = vec(Z), q = vec(Z);
  for (let i = 0; i < G; ++i) k[i] = Math.exp(-(i*i)/48);
  for (let it = 0; it < 40; ++it) {
    q.fill(0);
    for (let j = 0; j < K; ++j) {
      filter(k,v[j],tmp,u);
      for (let i = 0; i < Z; ++i) u[i] = a[j][i]/u[i];
      filter(k,u,tmp,z[j]);
      for (let i = 0; i < Z; ++i) q[i] += 0.25*Math.log(z[j][i]);
    }
    for (let i = 0; i < Z; ++i) q[i] = Math.exp(q[i]);
    const s = mass(q);
    check(s > 0 && Number.isFinite(s));
    if (it === 39) {
      const inv = 1/s;
      for (let i = 0; i < Z; ++i) q[i] *= inv;
      check(Math.abs(mass(q)-1) < 5e-14);
    } else {
      for (let j = 0; j < K; ++j) for (let i = 0; i < Z; ++i) v[j][i] = q[i]/z[j][i];
    }
  }
  return [q,null];
}
function fixture(mode) {
  if (mode === 'sinkhorn') {
    const a = vec(S).fill(1/S), c = vec(S*S);
    for (let i = 0; i < S; ++i) for (let j = 0; j < S; ++j) c[i*S+j] = ((i-j)*(i-j)+(17*i+13*j)%29)/65536;
    return () => sinkhorn(a,a,c);
  }
  if (mode === 'emd') {
    const a = vec(E), b = vec(E), c = vec(E*E);
    for (let i = 0; i < E; ++i) {
      a[i] = (i+1)/4656; b[i] = (1+(13*(i+83))%E)/4656;
      for (let j = 0; j < E; ++j) c[i*E+j] = Math.abs(j-(37*i+13)%E)+((11*i+7*j)%31)/256;
    }
    return () => emd(a,b,c);
  }
  check(mode === 'barycenter');
  const images = [[19,22],[39,25],[27,43],[46,40]].map(([cx,cy]) => {
    const a = vec(Z);
    for (let i = 0; i < Z; ++i) {
      const x = i%G-cx, y = ((i/G)|0)-cy;
      a[i] = Math.exp(-(x*x+y*y)/24);
    }
    const inv = 1/mass(a);
    for (let i = 0; i < Z; ++i) a[i] *= inv;
    return a;
  });
  return () => barycenter(images);
}
function digest([p, cost]) {
  let h = 2166136261;
  for (const x of p) h = Math.imul(h^Math.trunc(x*1e9+0.5),16777619);
  if (cost !== null) h = Math.imul(h^Math.trunc(cost*1e9+0.5),16777619);
  return h>>>0;
}
const solve = fixture(process.argv[2]), want = digest(solve());
let best = Infinity;
for (let i = 0; i < 3; ++i) {
  const t = process.hrtime.bigint(), actual = solve();
  best = Math.min(best,Number(process.hrtime.bigint()-t));
  check(digest(actual) === want);
}
console.log('CHECK',want,best);
