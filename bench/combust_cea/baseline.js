/* Node baseline. IEEE binary64 arithmetic and safe-integer checksums; no BigInt. */
'use strict';
const fs = require('node:fs');
const {performance} = require('node:perf_hooks');
const {abs, exp, log, sqrt, max, trunc, round} = Math;
const R = 8.31446261815324, P0 = 101325;
const data = fs.readFileSync(process.argv[2], 'utf8').trim().split('\n')
  .map(line => Float64Array.from(line.trim().split(/\s+/), Number));

function poly(t, a, b, c, d, e) {
  return a+t*(b+t*(c+t*(d+t*e)));
}
function hr(a, t) {
  return a[5]+t*poly(t,a[0],a[1]*.5,a[2]/3,a[3]*.25,a[4]*.2);
}
function sr(a, t, lt) {
  return poly(t,a[6]+a[0]*lt,a[1],a[2]*.5,a[3]/3,a[4]*.25);
}
function cp(a, t) { return poly(t,a[0],a[1],a[2],a[3],a[4]); }

function aggregate(x, total, off) {
  const a = new Float64Array(7);
  for (let k = 0; k < 7; ++k) {
    let z = 0;
    for (let i = 0; i < 12; ++i) z += x[i]*data[i][off+k];
    a[k] = z/total;
  }
  return a;
}
function hinv(a, goal, lo, hi) {
  const l = R*hr(a,lo), h = R*hr(a,hi);
  if (goal < l || goal > h) return -1;
  if (goal === l) return lo;
  if (goal === h) return hi;
  let t = lo+(hi-lo)*((goal-l)/(h-l));
  for (let i = 0; i <= 64; ++i) {
    const f = R*hr(a,t)-goal;
    if (f === 0 || i === 64) return t;
    if (f < 0) lo = t; else hi = t;
    const mid = .5*(lo+hi), next = t-f/(R*cp(a,t));
    if (mid === lo || mid === hi) {
      const other = t === lo ? hi : lo;
      return abs(R*hr(a,other)-goal) < abs(f) ? other : t;
    }
    t = next > lo && next < hi ? next : mid;
  }
  throw new Error('energy inverse exhausted');
}
function mixOne(j) {
  const t = 300+(j%257)*(4699/256), p = 100000+(j%9)*20000;
  const x = new Float64Array(12);
  let sum = 0, mix = 0, mass = 0;
  for (let i = 0; i < 12; ++i) {
    x[i] = (i === j%12 ? 1.73 : i === (j+1)%12 ? 0 : .125)/1.73;
    sum += x[i];
  }
  const a = aggregate(x,sum,t > 1000 ? 10 : 3);
  const c = cp(a,t), h = R*hr(a,t), u = R*(hr(a,t)-t), gamma = c/(c-1);
  for (let i = 0; i < 12; ++i) {
    const y = x[i]/sum;
    if (y > 0) mix -= y*log(y);
    mass += x[i]*data[i][2];
  }
  mass /= sum;
  const entropy = R*(sr(a,t,log(t))+(mix-(log(p)-11.52608845149651)));
  const sound = sqrt((R*(gamma*t))/mass);
  let back = hinv(aggregate(x,sum,3),h,200,1000);
  if (back < 0) back = hinv(aggregate(x,sum,10),h,1000.0000000000001,5000);
  if (back < 0) throw new Error('energy outside NASA inverse');
  return trunc(.5+1000*(back+sound+R*c+.1*entropy+.0001*(h+u)+10*gamma+100*mass));
}

function positive(a,b,c) { return 2*c/(b+sqrt(b*b+4*(a*c))); }
function atOxygen(f,g,x,q,factor) {
  const base = .5*g[1], half = .5*g[0], z = x+(base+(g[4]-g[5])), cr = exp(-abs(z));
  const ratio = z > 0 ? cr/factor : factor*cr;
  const big = f.c/(1+ratio), small = ratio*big;
  const co = z > 0 ? small : big, co2 = z > 0 ? big : small;
  const rw = factor*exp(x+(base+(g[0]-g[3]))), rh = exp(half-g[9]);
  const roh = factor*exp(x+(base+(half-g[8])));
  const hy = positive(2*(1+rw),rh+roh,q*f.h);
  const h2 = hy*hy/q, w = rw*h2, h = rh*(hy/q), oh = roh*(hy/q);
  const hd = (4*h2*(w+oh)+(w*(h+oh)+h*oh))/(4*(h2+w)+(h+oh));
  const rn = factor*exp(x+(base+(.5*g[2]-g[11]))), ny = positive(2,rn,q*f.n);
  const n2 = ny*ny/q, no = rn*(ny/q), nd = (4*n2/(4*n2+no))*no;
  const o2 = (factor*factor)*exp(2*x)/q, o = factor*exp(x+(base-g[10]))/q;
  const cd = f.c > 0 ? (co/f.c)*co2 : 0;
  return {y:[h2,o2,n2,w,co,co2,0,0,oh,h,o,no], oxygen:(2*o2+o)+((co+2*co2)+((w+oh)+no)),
    derivative:((4*o2+o)+cd)+(hd+nd)};
}
function oxygenRoot(f,g,q) {
  const top = .5*log(.5*(q*f.o));
  let lo = top-300, hi = top+.001, x = top-3, factor = 1, refine = false;
  for (let i = 0; i < 96; ++i) {
    const s = atOxygen(f,g,x,q,factor);
    const residual = s.oxygen-f.o, delta = residual/s.derivative;
    if (abs(residual) < 1.2e-15*f.o) return s.y;
    if (residual < 0) lo = x; else hi = x;
    const mid = .5*(lo+hi), trial = x-delta;
    if (mid === lo || mid === hi || refine) {
      if (!(abs(delta) < 1e-8)) throw new Error('oxygen balance below resolution');
      refine = true;
      factor *= exp(-delta);
    } else x = trial > lo && trial < hi ? trial : mid;
  }
  throw new Error('oxygen balance did not converge');
}
function thermal(f,t) {
  const h = new Float64Array(12), g = new Float64Array(12), lt = log(t);
  for (let i = 0; i < 12; ++i) {
    const a = data[i].subarray(t > 1000 ? 10 : 3);
    h[i] = hr(a,t);
    g[i] = h[i]/t-sr(a,t,lt);
  }
  let q = f.p/(f.c+.5*(f.o+(f.h+f.n)));
  for (let i = 0; i < 96; ++i) {
    const y = oxygenRoot(f,g,q);
    let n = 0;
    for (let k = 0; k < 12; ++k) n += y[k];
    const next = f.p/n;
    if (abs(q-next) < 2e-15*next) {
      let total = 0;
      for (let k = 0; k < 12; ++k) total += h[k]*y[k];
      return {residual:total-f.energy, y};
    }
    q = next;
  }
  throw new Error('pressure balance did not converge');
}
function flameOne(i) {
  const fuel = i%3 === 0 ? 6 : i%3 === 1 ? 0 : 7;
  const c = fuel === 6 ? 1 : fuel === 7 ? 3 : 0, h = fuel === 6 ? 4 : fuel === 7 ? 8 : 2;
  const t0 = 298.15+.9375*(i%129), p = (100000+1250*(i%121))/P0;
  const phi = .70+(i%111)*.005, o2 = (c+.25*h)/phi, n2 = o2*3.76;
  const initial = (o2*hr(data[1].subarray(3),t0)+n2*hr(data[2].subarray(3),t0))+hr(data[fuel].subarray(3),t0);
  const f = {c,h,o:2*o2,n:2*n2,p,energy:initial};
  const tol = 4e-14*max(abs(initial),p/(p/((1+(o2+n2))*t0)));
  let lo = t0, hi = 3500, fl = thermal(f,lo).residual, fh = thermal(f,hi).residual, prev = 0;
  for (let k = 0; k < 96; ++k) {
    let t = lo+(hi-lo)*(fl/(fl-fh));
    if (!(t > lo && t < hi)) t = .5*(lo+hi);
    const {residual,y} = thermal(f,t);
    if (abs(residual) < tol) {
      let checksum = t;
      for (let j = 0; j < 12; ++j) checksum += (j+1)*y[j];
      return trunc(.5+1000*checksum);
    }
    if (residual < 0) { lo = t; fl = residual; if (prev === -1) fh *= .5; prev = -1; }
    else { hi = t; fh = residual; if (prev === 1) fl *= .5; prev = 1; }
  }
  throw new Error('thermal balance did not converge');
}

let warm = 0;
for (let i = 0; i < 500; ++i) { warm += mixOne(i); warm += flameOne(i); }
let m = 0, f = 0;
const start = performance.now();
for (let i = 0; i < 25000; ++i) m += mixOne(i);
const a = performance.now(), b = performance.now();
for (let i = 0; i < 2000; ++i) f += flameOne(i);
const finish = performance.now();
if (![m, f, warm].every(Number.isSafeInteger) || warm === 0) throw new Error('checksum overflow');
console.log(round((a-start)*1e6), round((finish-b)*1e6), m, f);
