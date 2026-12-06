// Pinned Node/V8 arm, using packed Float64Array workspaces and no native addons.
'use strict';
const {sqrt, log, abs, min, max, floor, trunc} = Math;
const now = () => process.hrtime.bigint();
const vector = n => new Float64Array(n);
const make = (n, value) => Float64Array.from({length: n}, (_, i) => value(i));

function checksum(...arrays) {
  let h = 0;
  for (const ar of arrays) {
    for (let i = 0; i < ar.length; ++i) {
      const z = ar[i] * 1e5;
      if (!Number.isFinite(z)) throw Error('non-finite checksum lane');
      h = (1009 * h + trunc(z + (z < 0 ? -0.5 : 0.5))) % 2147483647;
      if (h < 0) h += 2147483647;
    }
  }
  return h;
}

function signal(kind, i) {
  const z = 13*i+7;
  if (kind === 'pelt') return 8*floor(i/1819)+(z%31-15)/64;
  if (kind === 'seasonal') return (20+i/256)+((i%24-12)/8+(z%19-9)/256);
  return (z%113-56)/16;
}

function product(a, b, n, inner, m, trans = false) {
  const out = vector(n*m);
  for (let i = 0; i < n; ++i) for (let j = 0; j < m; ++j) {
    let s = 0, off = trans ? j*inner : j, stride = trans ? 1 : m;
    for (let k = 0; k < inner; ++k) s += a[i*inner+k]*b[off+k*stride];
    out[i*m+j] = s;
  }
  return out;
}

function combine(a, b, sub = false) {
  const out = vector(a.length);
  for (let i = 0; i < out.length; ++i) out[i] = sub ? a[i]-b[i] : a[i]+b[i];
  return out;
}

const congruence = (a, p, n, m) => product(product(a, p, n, m, m), a, n, m, n, true);

function sym(a, n) {
  for (let i = 0; i < n; ++i) for (let j = 0; j < i; ++j) a[i*n+j] = a[j*n+i] = 0.5*a[i*n+j]+0.5*a[j*n+i];
  return a;
}

function chol(a, n) {
  const l = vector(n*n);
  for (let i = 0; i < n; ++i) for (let j = 0; j <= i; ++j) {
    let d = a[i*n+j];
    for (let k = 0; k < j; ++k) d -= l[i*n+k]*l[j*n+k];
    l[i*n+j] = i === j ? sqrt(d) : d/l[j*n+j];
  }
  return l;
}

function solve(b, l, n, m) {
  const out = b.slice();
  for (let i = 0; i < n; ++i) {
    const o = i*m;
    for (let j = 0; j < m; ++j) {
      let v = out[o+j];
      for (let k = 0; k < j; ++k) v -= l[j*m+k]*out[o+k];
      out[o+j] = v/l[j*m+j];
    }
    for (let j = m-1; j >= 0; --j) {
      let v = out[o+j];
      for (let k = m-1; k > j; --k) v -= l[k*m+j]*out[o+k];
      out[o+j] = v/l[j*m+j];
    }
  }
  return out;
}

function kalman(y) {
  const f = vector(36), q = vector(36), h = vector(18), r = make(9, j => j%4 === 0 ? 0.75 : 0.0625);
  let p = vector(36), x = vector(6), ll = 0;
  for (let i = 0; i < 6; ++i) {
    f[i*7] = p[i*7] = 1;
    q[i*7] = i < 3 ? 0.125 : 0.0625;
    if (i < 3) {
      f[7*i+3] = 0.125; h[7*i] = 1;
      q[7*i+3] = q[(i+3)*6+i] = 0.015625;
    }
  }
  const start = now(), n = 20000, pr = new Array(n), po = new Array(n), sm = new Array(n);
  for (let i = 0; i < n; ++i) {
    const xp = product(f, x, 6, 6, 1), pp = sym(combine(congruence(f, p, 6, 6), q), 6);
    const cross = product(pp, h, 6, 6, 3, true), l = chol(sym(combine(product(h, cross, 3, 6, 3), r), 3), 3);
    const g = solve(cross, l, 6, 3), v = combine(y.subarray(3*i,3*i+3), product(h, xp, 3, 6, 1), true);
    const a = product(g, h, 6, 3, 6), wh = solve(v, l, 1, 3);
    for (let j = 0; j < 36; ++j) a[j] = (j%7 === 0 ? 1 : 0)-a[j];
    let quad = 0, logdet = 0;
    for (let j = 0; j < 3; ++j) { quad += v[j]*wh[j]; logdet += log(l[j*4]); }
    ll -= 0.5*(3*1.8378770664093454836+(2*logdet+quad));
    x = combine(xp, product(g, v, 6, 3, 1));
    p = sym(combine(congruence(a, pp, 6, 6), congruence(g, r, 6, 3)), 6);
    pr[i] = [xp, pp]; po[i] = [x, p];
  }
  sm[n-1] = po[n-1];
  for (let i = n-2; i >= 0; --i) {
    const [x, p] = po[i], [xp, pp] = pr[i+1], [xs, ps] = sm[i+1];
    const g = solve(product(p, f, 6, 6, 6, true), chol(pp, 6), 6, 6);
    sm[i] = [combine(x, product(g, combine(xs,xp,true), 6, 6, 1)), sym(combine(p, congruence(g, combine(ps,pp,true), 6, 6)), 6)];
  }
  const ns = now()-start, ar = [[ll]];
  for (let i = 0; i < n; ++i) ar.push(...pr[i], ...po[i], ...sm[i]);
  // Avoid using a 120001-parameter call on V8's comparatively small stack.
  let hs = 0;
  for (const a of ar) for (let j = 0; j < a.length; ++j) {
    const z = a[j]*1e5;
    if (!Number.isFinite(z)) throw Error('non-finite covariance or mean');
    hs = (1009*hs+trunc(z+(z<0 ? -0.5 : 0.5)))%2147483647;
    if (hs < 0) hs += 2147483647;
  }
  return [hs, ns];
}

function pelt(x) {
  const n = x.length, start = now(), s = vector(n+1), q = vector(n+1), dp = vector(n+1);
  const active = new Int32Array(n+1), prev = new Int32Array(n+1), raws = vector(n+1);
  for (let i = 0; i < n; ++i) { const z = x[i]-x[0]; s[i+1] = s[i]+z; q[i+1] = q[i]+z*z; }
  dp[0] = -16;
  const slack = 1e-12*(n+max(1,q[n])+16*n);
  for (let b = 1, count = 1; b <= n; ++b) {
    let best = Infinity, at = 0, k = 0;
    for (let j = 0; j < count; ++j) {
      const a = active[j], z = s[b]-s[a];
      const loss = a+1 === b ? 0 : max(0, q[b]-q[a]-(z/(b-a))*z);
      const raw = dp[a]+loss, c = raw+16;
      if (c < best) { best = c; at = a; }
      raws[j] = raw;
    }
    const threshold = best+slack;
    for (let j = 0; j < count; ++j) if (raws[j] <= threshold) active[k++] = active[j];
    active[k++] = b; count = k; dp[b] = best; prev[b] = at;
  }
  const cuts = [];
  for (let a = prev[n]; a > 0; a = prev[a]) cuts.push(a);
  cuts.reverse();
  const ns = now()-start;
  if (cuts.length !== 10) throw Error('expected ten changes');
  return [checksum([dp[n]], cuts), ns];
}

function rolling(x, w, std) {
  const n = x.length-w+1, mean = vector(n), dev = std ? vector(n) : undefined;
  let mu = 0, m2 = 0;
  for (let i = 0; i < n; ++i) {
    if (i%w === 0) {
      mu = x[i]; m2 = 0;
      for (let j = 1; j < w; ++j) {
        const d = x[i+j]-mu;
        mu += d/(j+1);
        if (std) m2 += d*(x[i+j]-mu);
      }
    } else {
      const a = x[i-1], b = x[i+w-1], d = b-a, m = mu+d/w;
      if (std) m2 += d*((b-m)+(a-mu));
      mu = m;
    }
    mean[i] = mu;
    if (std) dev[i] = sqrt(max(0,m2)/(w-1));
  }
  return [mean, dev];
}

function lowpass(x, p) {
  const [ma] = rolling(x, p, false), half = floor(p/2), lo = half, hi = x.length-1-half;
  const center = i => p%2 ? ma[i-half] : ma[i-half]+0.5*(ma[i-half+1]-ma[i-half]);
  const a = center(lo), b = center(hi), ld = center(lo+1)-a, rd = b-center(hi-1), out = vector(x.length);
  for (let i = 0; i < x.length; ++i) out[i] = i < lo ? a+(i-lo)*ld : i > hi ? b+(i-hi)*rd : center(i);
  return out;
}

function loess(x, step, span) {
  const n = x.length, out = vector(n);
  for (let i = 0; i < n; ++i) {
    const ph = i%step, at = floor(i/step), ct = 1+floor((n-1-ph)/step), w = min(span,ct);
    const lo = min(max(0,at-floor(w/2)),ct-w), rad = 1+max(at-lo,lo+w-1-at), y0 = x[i];
    let s = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (let j = lo; j < lo+w; ++j) {
      const u = (j-at)/rad, a = abs(u), t = 1-a*(a*a), wt = t*(t*t), v = x[ph+j*step]-y0;
      s += wt; sx += wt*u; sy += wt*v; sxx += wt*(u*u); sxy += wt*u*v;
    }
    const d = s*sxx-sx*sx;
    out[i] = y0+(d > 1e-14*(s*sxx) ? (sxx*sy-sx*sxy)/d : s > 0 ? sy/s : 0);
  }
  return out;
}

function hw(x) {
  let c0 = 0, c1 = 0;
  for (let i = 1; i < 24; ++i) { c0 += (x[i]-x[0]-c0)/(i+1); c1 += (x[i+24]-x[24]-c1)/(i+1); }
  c0 += x[0]; c1 += x[24];
  let b = (c1-c0)/24, base = c0-11.5*b, level = base-b, sse = 0;
  const season = make(24, i => x[i]-(base+i*b));
  for (let i = 0; i < x.length; ++i) {
    const j = i%24, p = level+b, e = x[i]-(p+season[j]), d = 0.25*e;
    level = p+d; b += 0.125*d; sse += e*e; season[j] += 0.375*(e-d);
  }
  let sig = sqrt(sse/x.length), v = 1;
  const mid = vector(48), lo = vector(48), hi = vector(48);
  for (let i = 0; i < 48; ++i) {
    const h = i+1, y = (level+h*b)+season[(x.length+i)%24], r = 1.96*(sqrt(v)*sig);
    mid[i] = y; lo[i] = y-r; hi[i] = y+r;
    const a = 0.25*(1+0.125*h)+(h%24 === 0 ? 0.28125 : 0);
    v += a*a;
  }
  return [mid, lo, hi, [sig]];
}

function seasonal(x) {
  const start = now(), raw = loess(combine(x, lowpass(x, 24), true), 24, 7);
  const s = combine(raw, lowpass(raw, 24), true), adj = combine(x, s, true), trend = loess(adj, 1, 35);
  const r = combine(adj, trend, true), forecast = hw(x), ns = now()-start;
  return [checksum(trend, s, r, ...forecast), ns];
}

function windows(x) {
  const n = x.length, start = now(), [m, sd] = rolling(x, 63, true), z = vector(n), acf = vector(65);
  let mu = 0, denom = 0;
  for (let i = 1; i < n; ++i) mu += (x[i]-x[0]-mu)/(i+1);
  for (let i = 0; i < n; ++i) { z[i] = x[i]-x[0]-mu; denom += z[i]*z[i]; }
  acf[0] = 1;
  for (let j = 1; j <= 64; ++j) {
    let sum = 0;
    for (let i = 0; i < n-j; ++i) sum += z[i]*z[i+j];
    acf[j] = sum/denom;
  }
  const ns = now()-start;
  return [checksum(m, sd, acf), ns];
}

const kind = process.argv[2];
const w = {kalman, pelt, seasonal, rolling: windows}[kind];
if (!w) throw Error('unknown workload');
const len = {kalman: 60000, rolling: 100000}[kind] ?? 20000;
const [hash, elapsed] = w(make(len, i => signal(kind, i)));
console.log(`${hash} ${elapsed}`);
