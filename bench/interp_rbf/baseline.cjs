// Matched contiguous Float64Array implementation. Warm all three kernels before timing.
'use strict';

const vec = n => new Float64Array(n);
const axis = n => Float64Array.from({length: n}, (_, i) => (i + (i % 7) / 16) / (n - 1));
const secants = (x, y) => {
  const n = x.length - 1, h = vec(n), s = vec(n);
  for (let i = 0; i < n; i++) { h[i] = x[i+1] - x[i]; s[i] = (y[i+1] - y[i]) / h[i]; }
  return [h, s];
};
function edge(a, b, m, n) {
  const d = ((2*a + b)*m - a*n)/(a+b);
  if (Math.sign(d) !== Math.sign(m)) return 0;
  return Math.sign(m) !== Math.sign(n) && Math.abs(d) > 3*Math.abs(m) ? 3*m : d;
}
function slopes(x, y, shape) {
  const n = x.length, [h,s] = secants(x,y), d = vec(n);
  if (shape) {
    d[0] = edge(h[0],h[1],s[0],s[1]);
    d[n-1] = edge(h[n-2],h[n-3],s[n-2],s[n-3]);
    for (let i=1; i<n-1; i++) {
      const a=s[i-1], b=s[i], w1=2*h[i]+h[i-1], w2=h[i]+2*h[i-1];
      if (a && b && Math.sign(a) === Math.sign(b)) d[i] = 1/((w1/a+w2/b)/(w1+w2));
    }
    return d;
  }
  const lo=vec(n), di=vec(n), hi=vec(n);
  for (let i=1; i<n-1; i++) {
    lo[i]=h[i]; hi[i]=h[i-1]; di[i]=2*(h[i-1]+h[i]); d[i]=3*(h[i]*s[i-1]+h[i-1]*s[i]);
  }
  const u=x[2]-x[0], v=x[n-1]-x[n-3], a=h[n-2], b=h[n-3];
  hi[0]=u; di[0]=h[1]; d[0]=((h[0]+2*u)/u*h[1])*s[0]+(h[0]/u*h[0])*s[1];
  lo[n-1]=v; di[n-1]=b; d[n-1]=(a/v*a)*s[n-3]+((2*v+a)/v*b)*s[n-2];
  for (let i=1; i<n; i++) { const w=lo[i]/di[i-1]; di[i]-=w*hi[i-1]; d[i]-=w*d[i-1]; }
  d[n-1]/=di[n-1];
  for (let i=n-2; i>=0; i--) d[i]=(d[i]-hi[i]*d[i+1])/di[i];
  return d;
}
function coefficients(x,y,shape) {
  const d=slopes(x,y,shape), [h,s]=secants(x,y), c=vec(4*h.length);
  for (let i=0; i<h.length; i++) {
    const t=(d[i]+d[i+1]-2*s[i])/h[i], j=4*i;
    c[j]=t/h[i]; c[j+1]=(s[i]-d[i])/h[i]-t; c[j+2]=d[i]; c[j+3]=y[i];
  }
  return c;
}
function bracket(x,v,hint) {
  if (v<x[hint+1] && v>=x[hint]) return hint;
  if (hint<x.length-2 && v>=x[hint+1] && v<x[hint+2]) return hint+1;
  let lo=0, hi=x.length-2;
  while (lo<hi) { const m=lo+((hi-lo+1)>>1); if (x[m]>v) hi=m-1; else lo=m; }
  return lo;
}
function spline(x, c, q) {
  const out=vec(q.length);
  let k=0;
  for (let i=0; i<q.length; i++) {
    k=bracket(x,q[i],k);
    const z=q[i]-x[k], o=4*k;
    out[i]=((c[o]*z+c[o+1])*z+c[o+2])*z+c[o+3];
  }
  return out;
}
function fields(x,src,stride,out) {
  const n=x.length, line=vec(n);
  for (let i=0; i<n; i++) {
    const base=Math.trunc(i/stride)*n*stride+i%stride;
    for (let j=0; j<n; j++) line[j]=src[base+j*stride];
    const d=slopes(x,line,false);
    for (let j=0; j<n; j++) out[base+j*stride]=d[j];
  }
}
function basis(x,i,q,w,d) {
  const h=x[i+1]-x[i], t=(q-x[i])/h, u=1-t, tt=t*t, uu=u*u, v=6*(t*u)/h;
  w[0]=(1+2*t)*uu; w[1]=h*(t*uu); w[2]=tt*(3-2*t); w[3]=h*(tt*(t-1));
  d[0]=-v; d[1]=u*(1-3*t); d[2]=v; d[3]=t*(3*t-2);
}
const mix = (w,a,b,c,d) => (w[0]*a+w[2]*c)+(w[1]*b+w[3]*d);
function yMix(f,m,i,w) { return mix(w,f[m][i],f[m+2][i],f[m][i+1],f[m+2][i+1]); }
function grid(x,z,q) {
  const n=x.length, n2=n*n, slab=vec(4*n2), out=vec(2*q.length);
  const f=[0,1,2,3].map(i=>slab.subarray(i*n2,(i+1)*n2));
  f[0].set(z); fields(x,f[0],n,f[1]); fields(x,f[0],1,f[2]); fields(x,f[1],1,f[3]);
  const u=vec(4), v=vec(4), du=vec(4), dv=vec(4);
  for (let k=0; k<q.length; k+=2) {
    const a=bracket(x,q[k],0), b=bracket(x,q[k+1],0), i=a*n+b, j=i+n;
    basis(x,a,q[k],u,du); basis(x,b,q[k+1],v,dv);
    const a0=yMix(f,0,i,v), a1=yMix(f,1,i,v), b0=yMix(f,0,j,v), b1=yMix(f,1,j,v);
    const c0=yMix(f,0,i,dv), c1=yMix(f,1,i,dv), d0=yMix(f,0,j,dv), d1=yMix(f,1,j,dv);
    const o=2*k;
    out[o]=mix(u,a0,a1,b0,b1); out[o+1]=mix(du,a0,a1,b0,b1);
    out[o+2]=mix(u,c0,c1,d0,d1); out[o+3]=mix(du,c0,c1,d0,d1);
  }
  return out;
}
function kernel(x,i,y,j,cubic) {
  const a=x[i]-y[j], b=x[i+1]-y[j+1], c=x[i+2]-y[j+2], d=(a*a+b*b)+c*c;
  return d===0 ? 0 : cubic ? d*Math.sqrt(d) : (0.5*d)*Math.log(d);
}
function lu(a,m) {
  const w=m+1, x=vec(m);
  for (let i=0; i<m; i++) {
    const r=i*w; let max=0;
    for (let j=0; j<m; j++) max=Math.max(max,Math.abs(a[r+j]));
    for (let j=0; j<=m; j++) a[r+j]/=max;
  }
  for (let j=0; j<m; j++) {
    const b=j*w; let p=b;
    for (let i=j+1; i<m; i++) if (Math.abs(a[i*w+j])>Math.abs(a[p+j])) p=i*w;
    if (!(Math.abs(a[p+j])>1.4210854715202004e-14)) throw Error('singular RBF matrix');
    if (p!==b) for (let k=j; k<=m; k++) { const v=a[b+k]; a[b+k]=a[p+k]; a[p+k]=v; }
    for (let i=j+1; i<m; i++) {
      const r=i*w, f=a[r+j]/a[b+j];
      if (f!==0) for (let k=j+1; k<=m; k++) a[r+k]-=f*a[b+k];
    }
  }
  for (let i=m-1; i>=0; i--) {
    const r=i*w; let v=a[r+m];
    for (let j=i+1; j<m; j++) v-=a[r+j]*x[j];
    x[i]=v/a[r+i];
  }
  return x;
}
function mono(x,i,f,j) { const k=3-j; return j===0 ? 1 : (x[i+k]-f[k])/f[k+3]; }
function fit(x,y,cubic) {
  const n=y.length, m=n+4, w=m+1, f=vec(6), a=vec(m*w);
  for (let j=0; j<3; j++) {
    let lo=x[j], hi=x[j];
    for (let i=1; i<n; i++) { lo=Math.min(lo,x[3*i+j]); hi=Math.max(hi,x[3*i+j]); }
    f[j]=0.5*lo+0.5*hi; f[j+3]=Math.max(f[j]-lo,hi-f[j]);
  }
  for (let i=0; i<n; i++) {
    for (let j=0; j<n; j++) a[i*w+j]=kernel(x,3*i,x,3*j,cubic)+(i===j?0.001:0);
    for (let j=0; j<4; j++) a[i*w+n+j]=a[(n+j)*w+i]=mono(x,3*i,f,j);
    a[i*w+m]=y[i];
  }
  let scale=0;
  for (let i=0; i<n; i++) for (let j=0; j<n; j++) scale=Math.max(scale,Math.abs(a[i*w+j]));
  if (scale===0) scale=1;
  if (scale!==1) for (let i=0; i<n; i++) for (let j=0; j<n; j++) a[i*w+j]/=scale;
  const c=lu(a,m);
  if (scale!==1) for (let i=0; i<n; i++) c[i]/=scale;
  return [f,c];
}
function predict(x,q,m,cubic) {
  const [f,c]=m, n=c.length-4, out=vec(q.length/3);
  for (let i=0; i<out.length; i++) {
    let v=0;
    for (let j=0; j<n; j++) v+=kernel(x,3*j,q,3*i,cubic)*c[j];
    for (let j=0; j<4; j++) v+=mono(q,3*i,f,j)*c[n+j];
    out[i]=v;
  }
  return out;
}
function cloud(n,bias) {
  const x=vec(3*n);
  for (let i=0; i<n; i++) {
    const j=i+bias; x[3*i]=(313*j%1021)/1024; x[3*i+1]=(593*j%1023)/1024; x[3*i+2]=(479*j%1019)/1024;
  }
  return x;
}
function hash(x,h=1729) {
  for (const v of x) {
    if (!Number.isFinite(v)) throw Error('nonfinite checksum lane');
    const q=1000*v;
    h=(Math.imul(h,65599)+Math.trunc(q+(q<0?-0.5:0.5)))&2147483647;
  }
  return h;
}
function fixtures() {
  const x=axis(10000), y=Float64Array.from(x,(_,i)=>((29*i)%101-50)/64);
  const q=Float64Array.from({length:200000},(_,i)=>(i+0.25)/200000);
  const ax=axis(128), z=vec(128*128), uv=vec(200000);
  for (let i=0; i<128; i++) for (let j=0; j<128; j++) z[128*i+j]=((i*(i+29)+j*(3*j+7*i+11))%997-498)/512;
  for (let i=0; i<100000; i++) { uv[2*i]=(i*38137%131071+0.25)/131071; uv[2*i+1]=(i*19843%131071+0.5)/131071; }
  const c=cloud(400,0), d=vec(400), qs=cloud(20000,751);
  for (let i=0; i<400; i++) { const a=c[3*i], b=c[3*i+1], v=c[3*i+2]; d[i]=a*b+v*(v*0.25-b*0.75); }
  return [x,y,q,ax,z,uv,c,d,qs];
}
function run([x,y,q,ax,z,uv,c,d,qs]) {
  const now=process.hrtime.bigint;
  let t=now();
  const cn=coefficients(x,y,false), cp=coefficients(x,y,true);
  const u=spline(x,cn,q), v=spline(x,cp,q), t1=now()-t;
  t=now(); const g=grid(ax,z,uv), t2=now()-t;
  t=now();
  const m0=fit(c,d,false), m1=fit(c,d,true);
  const r0=predict(c,qs,m0,false), r1=predict(c,qs,m1,true), t3=now()-t;
  return [t1,t2,t3,hash(v,hash(u)),hash(g),hash(r1,hash(r0))];
}
const data=fixtures();
run(data); run(data);
console.log(run(data).join(' '));
