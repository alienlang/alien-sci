'use strict';
const W = 256, P = W * W, M = 256, K = 128, N = 262144, BASIS = 2166136261;
const tau = 0.35, lam = 0.13, shrink = 0.9999999999999991;
const buf = n => new Float64Array(n);
const drawFrom = seed => () => {
  seed = (seed * 48271 + 1) % 2147483647;
  return ((seed % 2048) - 1024) / 2048;
};
function check(a, h) {
  for (let i = 0; i < a.length; ++i) {
    const v = a[i];
    if (!(Math.abs(v) < 2000)) throw new Error('invalid lane');
    const q = Math.floor(Math.abs(v) * 1000000 + 0.5);
    h = Math.imul(h ^ (v < 0 ? -q : q), 16777619) >>> 0;
  }
  return h;
}
function norm(x, y) {
  const a = Math.abs(x), b = Math.abs(y), m = Math.max(a, b);
  if (m === 0) return 0;
  const q = Math.min(a, b) / m;
  return m * Math.sqrt(1 + q*q);
}
function adj(p, i) {
  return ((i % W === 0 ? 0 : p[i-1]) + (i < W ? 0 : p[P+i-W])) - (p[i] + p[P+i]);
}
function rof() {
  const y = buf(P), u = buf(P), bar = buf(P), p = buf(2*P), draw = drawFrom(501);
  for (let i = 0; i < P; ++i) y[i] = u[i] = bar[i] = 0.5*draw() + (i%W>=128 ? 1 : 0);
  for (let j = 0; j < 80; ++j) {
    for (let i = 0; i < P; ++i) {
      const a = i%W===W-1 ? 0 : p[i]+tau*(bar[i+1]-bar[i]);
      const b = i+W>=P ? 0 : p[P+i]+tau*(bar[i+W]-bar[i]);
      const r2 = a*a+b*b, rad = shrink*lam, k = r2>rad*rad ? rad/Math.sqrt(r2) : 1;
      p[i]=k*a; p[P+i]=k*b;
    }
    for (let i = 0; i < P; ++i) {
      const x = u[i]+(tau/1.35)*((y[i]-u[i])-adj(p,i));
      bar[i]=x+(x-u[i]); u[i]=x;
    }
  }
  let gap=0, c=0;
  for (let i = 0; i < P; ++i) {
    const a=i%W===W-1 ? 0 : u[i+1]-u[i], b=i+W>=P ? 0 : u[i+W]-u[i];
    const t=lam*norm(a,b), d=a*p[i]+b*p[P+i], e=(u[i]-y[i])+adj(p,i);
    const v=0.5*(e*e)+(Math.max(0,t-d)+3.552713678800501e-15*t)-c, s=gap+v;
    c=(s-gap)-v; gap=s;
  }
  if (!Number.isFinite(gap)) throw new Error('ROF gap');
  return check(u,BASIS);
}
function dot(a, base, x) {
  let s=0;
  for (let i=0;i<x.length;++i) s+=a[base+i]*x[i];
  return s;
}
function grad(a, at, x, b, g, e) {
  for (let i=0;i<M;++i) e[i]=dot(a,i*K,x)-b[i];
  for (let j=0;j<K;++j) g[j]=dot(at,j*M,e);
}
function soft(x,t) { const v=Math.max(0,Math.abs(x)-t); return x<0 ? -v : v; }
function lasso() {
  const a=buf(M*K), at=buf(K*M), b=buf(M), u=buf(M), ad=buf(M);
  const x=buf(K), y=buf(K), g=buf(K), z=buf(K), d=buf(K), draw=drawFrom(313);
  for (let i=0;i<M;++i) for (let j=0;j<K;++j)
    a[i*K+j]=at[j*M+i]=draw()/16+(i===j ? 0.25+(j%16)/8 : 0);
  for (let i=0;i<M;++i) b[i]=draw();
  let divisor=0;
  for (const v of a) divisor=Math.max(divisor,Math.abs(v));
  for (let i=0;i<a.length;++i) { a[i]/=divisor; at[i]/=divisor; }
  for (let i=0;i<b.length;++i) b[i]/=divisor;
  const penalty=(0.01/divisor)/divisor;
  grad(a,at,x,b,g,u);
  let step=0, scale=penalty, theta=1;
  for (let j=0;j<K;++j) { step=Math.max(step,dot(at,j*M,at.subarray(j*M,(j+1)*M))); scale=Math.max(scale,Math.abs(g[j])); }
  step=1/step;
  for (let k=0;k<120;++k) {
    grad(a,at,y,b,g,u);
    for (;;) {
      for (let j=0;j<K;++j) { z[j]=soft(y[j]-step*g[j],step*penalty); d[j]=z[j]-y[j]; }
      for (let i=0;i<M;++i) ad[i]=dot(a,i*K,d);
      if (step*dot(ad,0,ad)<=1.000000000000002*dot(d,0,d)) break;
      step*=0.5;
    }
    let rst=0;
    for (let j=0;j<K;++j) rst+=(y[j]-z[j])*(z[j]-x[j]);
    const next=rst>0 ? 1 : 0.5*(1+Math.sqrt(1+4*(theta*theta))), beta=rst>0 ? 0 : (theta-1)/next;
    for (let j=0;j<K;++j) { y[j]=z[j]+beta*(z[j]-x[j]); x[j]=z[j]; }
    theta=next;
  }
  grad(a,at,x,b,g,u);
  let r=0;
  for (let j=0;j<K;++j) r=Math.max(r,Math.abs(x[j]-soft(x[j]-step*g[j],step*penalty)));
  if (!Number.isFinite(r/step/scale)) throw new Error('FISTA residual');
  return check(x,BASIS);
}
function tv(y,x,l) {
  let start=0,k=0,km=0,kp=0,lo=y[0]-l,hi=y[0]+l,um=l,up=-l;
  for (;;) {
    let take=0;
    if (k===y.length-1) {
      if (um<0) take=-1;
      else if (up>0) take=1;
      else { x.fill(lo+um/(k-start+1),start,k+1); return; }
    } else {
      const a=um+(y[k+1]-lo), b=up+(y[k+1]-hi);
      if (a< -l) take=-1;
      else if (b>l) take=1;
      else {
        ++k; um=a; up=b;
        if (a>=l) { km=k; lo+=(a-l)/(k-start+1); um=l; }
        if (b<=-l) { kp=k; hi+=(b+l)/(k-start+1); up=-l; }
      }
    }
    if (take) {
      const end=take<0 ? km : kp;
      x.fill(take<0 ? lo : hi,start,end+1);
      k=km=kp=start=end+1; lo=take<0 ? y[k] : y[k]-(l+l); hi=take<0 ? y[k]+(l+l) : y[k]; um=l; up=-l;
    }
  }
}
function sift(a,i,n,v) {
  for (let l=2*i+1;l<n;l=2*i+1) {
    const j=l+1<n && a[l+1]>a[l] ? l+1 : l;
    if (a[j]<=v) break;
    a[i]=a[j]; i=j;
  }
  a[i]=v;
}
function simplex(y,x,r) {
  const n=y.length;
  let top=y[0];
  for (let i=1;i<n;++i) top=Math.max(top,y[i]);
  for (let i=0;i<n;++i) x[i]=Math.min(r,top-y[i])/r;
  for (let i=Math.floor(n/2)-1;i>=0;--i) sift(x,i,n,x[i]);
  for (let i=n-1;i>0;--i) { const v=x[i]; x[i]=x[0]; sift(x,0,i,v); }
  let prev=0,spent=0,c=0,delta=0;
  for (let i=1;i<=n;++i) {
    delta=((1-spent)+c)/i;
    if (i===n || x[i]-prev>=delta) break;
    const v=i*(x[i]-prev)-c,s=spent+v; c=(s-spent)-v; spent=s; prev=x[i];
  }
  for (let pass=0;pass<2;++pass) {
    let sum=0, active=0; c=0;
    for (let i=0;i<n;++i) {
      x[i]=r*Math.max(0,(prev-(top-y[i])/r)+delta);
      if (x[i]>0) ++active;
      const v=x[i]/r-c,s=sum+v; c=(s-sum)-v; sum=s;
    }
    const residual=(1-sum)+c;
    if (pass===0 && active>0 && Math.abs(residual)>1e-14) delta+=residual/active;
    else { if (!(Math.abs(residual)<1e-13)) throw new Error('simplex mass'); break; }
  }
}
function chains() {
  const y=buf(N), x=buf(N), draw=drawFrom(711);
  for (let i=0;i<N;++i) y[i]=draw()+(i%1024>=512 ? 0.5 : 0);
  tv(y,x,0.09); const h=check(x,BASIS);
  simplex(y,x,32768); return check(x,h);
}
for (let i=0;i<3;++i) { rof(); lasso(); chains(); }
const t0=process.hrtime.bigint(), a=rof(), t1=process.hrtime.bigint(), b=lasso(), t2=process.hrtime.bigint(), c=chains(), t3=process.hrtime.bigint();
console.log(`${t1-t0} ${t2-t1} ${t3-t2} ${a} ${b} ${c}`);
