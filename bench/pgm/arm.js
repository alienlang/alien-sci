'use strict';
const offset = 2166136261;
const buf = n => new Float64Array(n);
function mix(h, x) {
  const q = Math.trunc(x * 1000000 + (x < 0 ? -0.5 : 0.5));
  return Math.imul(h ^ q, 16777619) >>> 0;
}
function packed(h, x) { for (const v of x) h = mix(h, v); return h; }
function normalize(x, off, n, linear) {
  let peak = -Infinity, sum = 0;
  for (let j = off; j < off+n; ++j) peak = Math.max(peak,x[j]);
  for (let j = off; j < off+n; ++j) {
    const v = Math.exp(x[j]-peak);
    sum += v;
    if (linear) x[j] = v;
  }
  const norm = Math.log(sum);
  for (let j = off; j < off+n; ++j) x[j] = linear ? x[j]/sum : (x[j]-peak)-norm;
  return peak+norm;
}
function link(v, off, a, base, stride, k) {
  let peak = -Infinity, sum = 0;
  for (let i = 0; i < k; ++i) peak = Math.max(peak,v[off+i]+a[base+i*stride]);
  if (peak === -Infinity) return peak;
  for (let i = 0; i < k; ++i) sum += Math.exp(v[off+i]+a[base+i*stride]-peak);
  return peak+Math.log(sum);
}
function smooth(n,k,s,a,e,g,x) {
  const f=buf(n*k), b=buf(n*k), rhs=buf(k);
  let total=0, err=0;
  for (let j=0;j<k;++j) f[j]=s[j]+e[j];
  for (let t=0;t<n;++t) {
    const off=t*k;
    if (t) for (let j=0;j<k;++j) f[off+j]=link(f,off-k,a,j,k,k)+e[off+j];
    const y=normalize(f,off,k,false)-err, next=total+y;
    err=(next-total)-y; total=next;
  }
  for (let t=n-2;t>=0;--t) {
    const off=t*k;
    for (let j=0;j<k;++j) rhs[j]=e[off+k+j]+b[off+k+j];
    for (let i=0;i<k;++i) b[off+i]=link(rhs,0,a,i*k,1,k);
    normalize(b,off,k,false);
  }
  for (let t=0;t<n;++t) {
    const off=t*k;
    for (let i=0;i<k;++i) g[off+i]=f[off+i]+b[off+i];
    normalize(g,off,k,true);
    if (t+1===n) continue;
    for (let j=0;j<k;++j) rhs[j]=e[off+k+j]+b[off+k+j];
    for (let i=0;i<k;++i) for (let j=0;j<k;++j) x[off*k+i*k+j]=(f[off+i]+a[i*k+j])+rhs[j];
    normalize(x,off*k,k*k,true);
  }
  return total;
}
function viterbi(n,k,a,e,path) {
  let x=e.slice(0,k), y=buf(k);
  const prev=new Int32Array(n*k);
  for (let t=1;t<n;++t) {
    for (let j=0;j<k;++j) {
      let peak=-Infinity, who=0;
      for (let i=0;i<k;++i) {
        const v=x[i]+a[i*k+j];
        if (v>peak) { peak=v; who=i; }
      }
      y[j]=peak+e[t*k+j]; prev[t*k+j]=who;
    }
    const tmp=x; x=y; y=tmp;
  }
  let best=0;
  for (let j=1;j<k;++j) if (x[j]>x[best]) best=j;
  const score=x[best];
  for (let t=n-1;t>=0;--t) { path[t]=best; if (t) best=prev[t*k+best]; }
  return score;
}
function stochastic(x,n,d) {
  for (let i=0;i<n;++i) {
    let z=0;
    for (let j=0;j<d;++j) z+=x[i*d+j];
    for (let j=0;j<d;++j) x[i*d+j]/=z;
  }
}
function hmm() {
  const n=10000,k=16,d=8, ids=new Int32Array(n);
  const pi=buf(k),a=buf(k*k),b=buf(k*d),hist=buf(11),e=buf(n*k),g=buf(n*k),x=buf((n-1)*k*k);
  for (let t=0;t<n;++t) ids[t]=(5*t+Math.trunc(t/13)+Math.trunc(t/41))%d;
  for (let i=0;i<k;++i) {
    pi[i]=1+(7*i+3)%17;
    for (let j=0;j<k;++j) a[i*k+j]=1+(5*i+3*j+i*j)%17;
    for (let j=0;j<d;++j) b[i*d+j]=1+(5*i+7*j+i*j)%11;
  }
  stochastic(pi,1,k); stochastic(a,k,k); stochastic(b,k,d);
  for (let q=0;q<=10;++q) {
    const lp=pi.map(Math.log), la=a.map(Math.log), lb=b.map(Math.log);
    for (let t=0;t<n;++t) for (let j=0;j<k;++j) e[t*k+j]=lb[j*d+ids[t]];
    hist[q]=smooth(n,k,lp,la,e,g,x);
    if (q && hist[q]<hist[q-1]) throw Error('decreasing HMM likelihood');
    if (q===10) break;
    pi.set(g.subarray(0,k)); a.fill(0); b.fill(0);
    for (let t=0;t<n-1;++t) for (let j=0;j<k*k;++j) a[j]+=x[t*k*k+j];
    for (let t=0;t<n;++t) for (let j=0;j<k;++j) b[j*d+ids[t]]+=g[t*k+j];
    stochastic(pi,1,k); stochastic(a,k,k); stochastic(b,k,d);
  }
  return packed(packed(packed(packed(offset,hist),pi),a),b);
}
function crf() {
  const n=64,k=12, s=buf(k),a=buf(k*k),e=buf(n*k),g=buf(n*k),x=buf((n-1)*k*k),path=new Int32Array(n);
  let z=offset;
  for (let i=0;i<k;++i) for (let j=0;j<k;++j) a[i*k+j]=((7*i+5*j+i*j)%19-9)/17;
  for (let q=0;q<200;++q) {
    for (let t=0;t<n;++t) for (let j=0;j<k;++j) e[t*k+j]=((7*q+3*t+13*j)%29-14)/13;
    z=mix(z,smooth(n,k,s,a,e,g,x)); z=mix(z,viterbi(n,k,a,e,path));
    z=mix(z,g[q*53%(n*k)]); z=mix(z,x[q*137%((n-1)*k*k)]); z=packed(z,path);
  }
  return z;
}
function ladd(a,b) {
  const hi=Math.max(a,b), lo=Math.min(a,b);
  return hi+Math.log1p(Math.exp(lo-hi));
}
function ising() {
  const v=256, n=1216, deg=new Int32Array(v), adj=new Int32Array(5*v);
  const vs=new Int32Array(n), sib=new Int32Array(n), hs=buf(n), vf=buf(2*n), fv=buf(2*n), row=buf(2);
  const d=Math.log(0.35), a=Math.log(0.65);
  let used=0;
  function arc(i,j,h) { adj[i*5+deg[i]++]=used; vs[used]=i; sib[used]=j; hs[used++]=h; }
  function variable(i,skip) {
    row.fill(0);
    for (let j=deg[i]-1;j>=0;--j) {
      const q=adj[i*5+j]; if (q!==skip) { row[0]+=fv[2*q]; row[1]+=fv[2*q+1]; }
    }
  }
  function damp(old,i) {
    normalize(row,0,2,false);
    old[2*i]=ladd(d+old[2*i],a+row[0]); old[2*i+1]=ladd(d+old[2*i+1],a+row[1]);
  }
  for (let i=0;i<v;++i) {
    const h=((7*i)%19-9)/90, j=(12+i%5)/50;
    arc(i,-1,h);
    if (i%16!==15) { const q=used; arc(i,q+1,j); arc(i+1,q,j); }
    if (i<240) { const q=used; arc(i,q+1,j); arc(i+16,q,j); }
  }
  vf.fill(-Math.log(2)); fv.fill(-Math.log(2));
  for (let t=0;t<25;++t) {
    for (let i=0;i<n;++i) { variable(vs[i],i); damp(vf,i); }
    for (let i=0;i<n;++i) {
      const j=2*sib[i], h=hs[i];
      row[0]=j<0?h:ladd(h+vf[j],-h+vf[j+1]); row[1]=j<0?-h:ladd(-h+vf[j],h+vf[j+1]); damp(fv,i);
    }
  }
  let z=offset;
  for (let i=0;i<v;++i) { variable(i,-1); normalize(row,0,2,true); z=packed(z,row); }
  return z;
}
// A full untimed warmup drives the same typed loops through the optimizing JIT.
const warm = [hmm(),crf(),ising()];
const now = process.hrtime.bigint;
const a=now(), h=hmm(), b=now(), c=crf(), d=now(), i=ising(), e=now();
if (h!==warm[0] || c!==warm[1] || i!==warm[2]) throw Error('warmup parity');
console.log(`${b-a} ${d-b} ${e-d} ${h} ${c} ${i}`);
