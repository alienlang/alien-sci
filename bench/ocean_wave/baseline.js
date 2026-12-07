'use strict';
// Matched binary64 kernels. Integer checksums and the LCG use exact Number/32-bit arithmetic.
const { performance } = require('node:perf_hooks');
const { cos, sin, exp, expm1, log, sqrt, abs, max, atan2 } = Math;
const tau = 2 * Math.PI;
const cuts = [0,.25,.5,.75,.875,1,1.125,1.25,1.5,1.75,2,2.4,2.8,3.2];
const depths = [.25,2,12,80,1600,100000];
function gauss(n) {
  const xs = new Float64Array(n/2), ws = new Float64Array(n/2);
  for (let j=0; j<n/2; ++j) {
    let x=cos(.5*tau*(j+.75)/(n+.5)), d=0;
    for (let i=0; i<8; ++i) {
      let a=1, b=x;
      for (let k=2; k<=n; ++k) { const c=((2*k-1)*x*b-(k-1)*a)/k; a=b; b=c; }
      d=n*(a-x*b)/(1-x*x); x-=b/d;
    }
    xs[n/2-j-1]=x; ws[n/2-j-1]=2/((1-x*x)*d*d);
  }
  return { xs,ws };
}
function solve(b) {
  if (b>=20) return b;
  const root=sqrt(b); let q=max(root,b), l=q, h=root+b;
  for (let i=0; i<60; ++i) {
    const u=-expm1(-2*q), t=u/(2-u), f=q*t-b;
    if (abs(f)<=5e-16*b) break;
    if (f<0) l=q; else h=q;
    const x=q-f/(t+q*((1-t)*(1+t)));
    q=x>l && x<h ? x : .5*(l+h);
  }
  return q;
}
function wave(period,d) {
  const om=tau/period, q=solve(om*((om/9.81)*d)), k=q/d, c=om/k, x=2*q;
  const g=q>24 ? 0 : (2*x)*exp(-x)/(-expm1(-2*x));
  return { k,c,cg:c*(.5*(1+g)),q,om };
}
function mix(h,v) { return (h*65599+Math.trunc(10000*(v+100)+.5))%1000000007; }
function rays(n) {
  let h=0;
  for (let i=0; i<n; ++i) {
    const t=4+.009*(i%947), d=depths[i%6]*(1+.00025*(i%277)), a=-.55+.002*(i%550);
    const x=wave(t,200+i%67), y=wave(t,d), s=(sin(a)/x.c)*y.c, ct=sqrt((1-s)*(1+s));
    h=mix(mix(mix(mix(h,y.k),y.cg),2.4*(sqrt(x.cg/y.cg)*sqrt(cos(a)/ct))),atan2(s,ct));
  }
  return h;
}
function shape(u,lg) {
  if (u>3.2) return 0;
  const w=u*u;
  let en=1;
  if (lg!==0 && u>.25) { const x=(1-u)/(u*(u>1 ? .07 : .09)); en=exp(lg*exp(-.5*(x*x))); }
  return exp(-1.25*(w*w))*en;
}
function normNode(u,lg) { return (u*(u*u))*shape(u,lg); }
function area(gl,lg) {
  if (lg===0) return .2;
  let sum=0;
  for (let k=1; k<cuts.length; ++k) {
    const a=cuts[k-1], half=.5*(cuts[k]-a), mid=a+half; let local=0;
    for (let j=0; j<8; ++j) {
      const x=half*gl.xs[j]; local+=gl.ws[j]*(normNode(mid-x,lg)+normNode(mid+x,lg));
    }
    sum+=half*local;
  }
  return sum;
}
function momNode(l,lg,out) { const u=exp(l), u2=u*u, z=shape(u,lg), z2=z*u2; out[0]=z2*u2; out[1]=z2*u; out[2]=z2; out[3]=z; }
function moments(gl,wp,lg,scale,h) {
  const edge=[log(wp)-log(7),-1.3862943611198906,0,log(wp)-log(.35)];
  const m=new Float64Array(4), sum=new Float64Array(4), v=new Float64Array(4), w=new Float64Array(4);
  for (let p=0; p<edge.length-1; ++p) {
    const a=edge[p], step=(edge[p+1]-a)/8, half=.5*step;
    for (let i=0; i<8; ++i) {
      const mid=a+(i+.5)*step; sum.fill(0);
      for (let j=0; j<8; ++j) {
        const x=half*gl.xs[j]; momNode(mid-x,lg,v); momNode(mid+x,lg,w);
        for (let k=0; k<4; ++k) sum[k]+=gl.ws[j]*(v[k]+w[k]);
      }
      for (let k=0; k<4; ++k) m[k]+=half*sum[k];
    }
  }
  for (let k=0; k<4; ++k) {
    let x=scale*m[k]; for (let j=0; j<(k===3?4:k); ++j) x*=wp;
    h=mix(h,x);
  }
  return h;
}
function seas(gl,n) {
  let h=0;
  const a=new Float64Array(256), om=new Float64Array(256), k=new Float64Array(256), phi=new Float64Array(256);
  for (let i=0; i<n; ++i) {
    const hs=1.5+.013*i, wp=.75+.0025*(i%71), lg=log(1+.025*(i%101));
    const a0=.25*hs, scale=(a0*a0)/area(gl,lg), step=(7-.35)/256;
    let rng=77+i;
    h=moments(gl,wp,lg,scale,h);
    for (let j=0; j<256; ++j) {
      om[j]=.35+step*(j+.5); k[j]=wave(tau/om[j],17).k;
      const u=wp/om[j], u2=u*u, s=(scale/wp)*((u*(u2*u2))*shape(u,lg));
      a[j]=sqrt(2*(step*s)); rng=(Math.imul(rng,1664525)+1013904223)>>>0;
      phi[j]=1.4629180792671596e-9*rng;
    }
    for (let t=0; t<128; ++t) {
      let y=0;
      for (let j=0; j<256; ++j) y+=a[j]*cos((om[j]*(t*.125)-k[j]*.75)+phi[j]);
      h=mix(h,y);
    }
  }
  return h;
}
function force(s,q,den,speed,fi,fd) {
  const ch=exp(-q*s)*(den*(1+exp((-2*(1-s))*q))), u=speed*ch;
  return fd*(u*abs(u))+fi*ch;
}
function pile(gl,n) {
  let h=0;
  const y=wave(7.2,12), den=.5*(1+(9.81/y.c)/y.om), u=1.1*y.om;
  const cd=((.5*1025)*1.2)*1.4, mass=(((.7853981633974483*1025)*1.9)*1.4)*1.4;
  for (let i=0; i<n; ++i) {
    const phase=tau*(i/5000), speed=u*cos(phase), fi=mass*((u*y.om)*sin(phase));
    let f=0, m=0;
    for (let j=0; j<16; ++j) {
      const x=.5*gl.xs[j], s=.5-x, t=.5+x, a=force(s,y.q,den,speed,fi,cd), b=force(t,y.q,den,speed,fi,cd);
      f+=gl.ws[j]*(a+b); m+=gl.ws[j]*((1-s)*a+(1-t)*b);
    }
    h=mix(mix(h,1e-5*((.5*f)*12)),1e-5*(((.5*m)*12)*12));
  }
  return h;
}
const name=process.argv[2], gl=gauss(name==='pile' ? 32 : 16);
const f={rays, seas:n=>seas(gl,n), pile:n=>pile(gl,n)}[name];
const n={rays:50000,seas:200,pile:5000}[name];
if (!f) process.exit(2);
let warmup=0;
for (let i=0; i<500; ++i) warmup=(warmup+f(name==='rays'?64:2))%1000000007;
if (!Number.isFinite(warmup)) process.exit(1);
const first=f(n), t0=performance.now(), h=f(n), ns=Math.round((performance.now()-t0)*1e6);
if (h!==first) process.exit(1);
console.log(`${name} ${ns} ${h}`);
