// Matched binary64 kernels with reusable buffers and a 512-call V8 warmup.
'use strict';
const { performance } = require('node:perf_hooks');
const pi = new Float64Array(228), q = new Float64Array(16), s = new Float64Array(16);
const d = new Float64Array(16), r = new Float64Array(16);
const tab = new Float64Array(49*18), v = new Float64Array(18), p = new Float64Array(48);
const sums = new Float64Array(10);
function add(x, k) {
  const y = x - sums[k+1], t = sums[k] + y;
  sums[k+1] = (t - sums[k]) - y;
  sums[k] = t;
}
function step(i, a, b) { const u = a*b; return u/(i+u); }
function blocking(c, a) {
  let b = 1;
  for (let i=1; i<=c; i++) b=step(i,a,b);
  return b;
}
function delay(c, a, b) { return c*b/((c-a)+a*b); }
function staff(a) {
  let b = 1;
  for (let i=1; i<=201; i++) {
    b=step(i,a,b);
    if (i>a && 1-delay(i,a,b)>=.8) return i;
  }
  throw Error('staff budget exhausted');
}
function markov(i) {
  const c=1+i%200, k=c+1+i%27, a=(c-.25)*.75, lam=c*(.4+(i%7)*.27), mu=1.25;
  let lo=0, hi=k;
  pi.fill(0,0,k+1);
  while (lo<hi) {
    const mid=Math.floor((lo+hi)/2);
    if (lam>mu*Math.min(mid+1,c)) lo=mid+1; else hi=mid;
  }
  pi[lo]=1;
  for (let j=lo; j>0 && pi[j]!==0; --j) pi[j-1]=pi[j]*(mu*Math.min(j,c)/lam);
  for (let j=lo; j<k && pi[j]!==0; ++j) pi[j+1]=pi[j]*(lam/(mu*Math.min(j+1,c)));
  sums.fill(0);
  for (let j=0;j<=k;++j) add(pi[j],0);
  for (let j=0;j<=k;++j) {
    pi[j]/=sums[0];
    add(j*pi[j],2);
    if (j<c) add(j*pi[j],6); else { add((j-c)*pi[j],4); add(pi[j],8); }
  }
  const l=sums[2], lq=sums[4], x=mu*(sums[6]+c*sums[8]);
  return blocking(c,a*.875)+delay(c,a,blocking(c,a))+staff(a)+pi[k]+l+lq+l/x+lq/x+x;
}
function network(i) {
  let scale=0, x=0;
  q.fill(0);
  for (let j=0;j<16;++j) {
    s[j]=.6+((i*17+j*13)%64)/64;
    d[j]=s[j]*(1+(j%3)*.25);
    scale=Math.max(scale,d[j]);
  }
  for (let j=0;j<16;++j) d[j]/=scale;
  for (let pop=1;pop<=200;++pop) {
    sums[0]=0; sums[1]=0;
    for (let j=0;j<16;++j) add(d[j]*(j%5 ? 1+q[j] : 1),0);
    x=pop/sums[0];
    for (let j=0;j<16;++j) {
      const f=j%5 ? 1+q[j] : 1;
      if (pop===200) r[j]=s[j]*f;
      q[j]=x*(d[j]*f);
    }
  }
  return x/scale+q[i%16]+r[i%16];
}
function mass(buf, off, s) {
  for (let j=17;j>0;--j) buf[off+j]=s*buf[off+j]+(1-s)*buf[off+j-1];
  buf[off]*=s;
}
function reliability(i) {
  tab.fill(0,0,18); tab[0]=1;
  for (let j=0;j<48;++j) {
    p[j]=.5+((i*13+j*17)%32)/64;
    tab.copyWithin(18*(j+1),18*j,18*(j+1));
    mass(tab,18*(j+1),p[j]);
  }
  v.fill(0); v[0]=1;
  for (let j=0;j<48;++j) mass(v,0,p[j]);
  let a=0;
  for (let j=0;j<18;++j) a+=v[j];
  v.fill(0); v[0]=1;
  for (let j=47;j>=0;--j) {
    let b=0;
    for (let h=0;h<18;++h) b+=tab[18*j+h]*v[17-h];
    a+=(j+1)*b;
    mass(v,0,p[j]);
  }
  return a;
}
// Regularized upper gamma Q(1/2,z^2/2), using the series and Lentz fraction.
function survival(z) {
  const u=Math.abs(z)*.7071067811865475244, x=u*u;
  if (x===0) return .5;
  if (u>28) return z<0 ? 1 : 0;
  const log=.5*Math.log(x)-x-.57236494292470008707;
  let tail;
  if (x<1.5) {
    let t=1, sum=1;
    for (let j=1;j<=100;j++) {
      t*=x/(j+.5); sum+=t;
      if (t<=2e-16*sum) break;
    }
    tail=.5*(1-Math.exp(log+.6931471805599453+Math.log(sum)));
  } else {
    let b=x+.5, c=1e300, d=1/b, h=d;
    for (let i=1;i<=1000;i++) {
      const a=i*(.5-i);
      b+=2; d=1/(b+a*d); c=b+a/c;
      const delta=c*d; h*=delta;
      if (Math.abs(delta-1)<=2e-16) break;
    }
    tail=.5*Math.exp(log+Math.log(h));
  }
  return z<0 ? 1-tail : tail;
}
function loss(z, p) {
  if (z>40) return 0;
  if (z< -40) return -z;
  const pdf=.39894228040143267794*Math.exp(-.5*z*z);
  if (z<8) return pdf-z*p;
  let u=0;
  for (let i=32;i>0;--i) u=i/(z+u);
  return pdf*(u/(z+u));
}
function inventory(i) {
  const d=800+i%600, order=25+i%31, h=2+(i%4)*.25, p=12+i%13, mean=100+i%40, sig=12+(i%19)*.5;
  const c=(p/h)*d, b=2*(sig/c), sa=Math.sqrt(((2*order)*h)/d)/p, sb=Math.sqrt(b);
  let lo=-Math.sqrt(2*(Math.log(.7978845608028654)-Math.log(b))), hi=40, z=0;
  for (let n=0;n<=64;++n) {
    z=.5*(lo+hi);
    if (z===lo || z===hi || n===64) break;
    const t=survival(z);
    const term=sb*Math.sqrt(Math.max(0,loss(z,t))), top=Math.max(sa,term), ratio=Math.min(sa,term)/top;
    if (t>top*Math.sqrt(1+ratio*ratio)) lo=z; else hi=z;
  }
  const t=survival(z), shortage=sig*loss(z,t);
  return Math.sqrt((2*d/h)*(order+p*shortage))+(mean+sig*z)+shortage+t;
}
const arm=process.argv[2];
const fn=({markov, network, design:reliability})[arm];
if (!fn) process.exit(2);
const count=({markov:10000, network:200, design:2000})[arm];
let warm=0;
for (let i=0;i<512;++i) warm+=fn(i%count)+(arm==='design' ? inventory(i) : 0);
if (!Number.isFinite(warm)) throw Error('nonfinite warmup');
let sum=0;
const start=performance.now();
for (let i=0;i<count;++i) sum+=fn(i);
if (arm==='design') for (let i=0;i<10000;++i) sum+=inventory(i);
const elapsed=Math.round((performance.now()-start)*1e6);
console.log(`CHECK ${Math.round(sum*1e4)} ${elapsed}`);
