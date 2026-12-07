'use strict';

// Dense row-major reference. All four observation channels are present in this workload.
const zeros = n => new Float64Array(n);
function eye(n, v) {
  const a = zeros(n*n); for(let i=0;i<n;i++) a[i*n+i]=v; return a;
}
function trans(a,m,n) {
  const b=zeros(m*n); for(let i=0;i<m;i++) for(let j=0;j<n;j++) b[j*m+i]=a[i*n+j]; return b;
}
function lin(a,b,x=1) {
  const c=zeros(a.length); for(let i=0;i<c.length;i++) c[i]=a[i]+x*b[i]; return c;
}
function scale(a,x) {
  const b=zeros(a.length); for(let i=0;i<b.length;i++) b[i]=a[i]*x; return b;
}
function mm(a,b,m,k,n) {
  const c=zeros(m*n);
  for(let i=0;i<m;i++) for(let j=0;j<n;j++) {
    let s=0; for(let h=0;h<k;h++) s+=a[i*k+h]*b[h*n+j]; c[i*n+j]=s;
  }
  return c;
}
function sym(a,n) {
  for(let i=0;i<n;i++) for(let j=0;j<i;j++) {
    const x=a[i*n+j],y=a[j*n+i]; a[i*n+j]=a[j*n+i]=x===y?x:.5*x+.5*y;
  }
  return a;
}
const congr=(a,b,m,n)=>mm(mm(a,b,m,n,n),trans(a,m,n),m,n,m);
const quad=(a,b,m,n)=>mm(trans(a,m,n),mm(b,a,m,m,n),n,m,n);
function chol(a,n) {
  const d=zeros(n),l=zeros(n*n);
  for(let i=0;i<n;i++) d[i]=Math.sqrt(a[i*n+i]);
  for(let i=0;i<n;i++) for(let j=0;j<=i;j++) {
    let s=0; for(let k=0;k<j;k++) s+=l[i*n+k]*l[j*n+k];
    const x=i===j?1:a[i*n+j]/Math.max(d[i],d[j])/Math.min(d[i],d[j]);
    l[i*n+j]=i===j?Math.sqrt(x-s):(x-s)/l[j*n+j];
  }
  for(let i=0;i<n;i++) for(let j=0;j<=i;j++) l[i*n+j]*=d[i];
  return l;
}
function solve(l,y,n,k) {
  const x=zeros(n*k);
  for(let c=0;c<k;c++) {
    for(let i=0;i<n;i++) {
      let s=0; for(let j=0;j<i;j++) s+=l[i*n+j]*x[j*k+c]; x[i*k+c]=(y[i*k+c]-s)/l[i*n+i];
    }
    for(let i=n-1;i>=0;i--) {
      let s=0; for(let j=i+1;j<n;j++) s+=l[j*n+i]*x[j*k+c]; x[i*k+c]=(x[i*k+c]-s)/l[i*n+i];
    }
  }
  return x;
}
const width=n=>7*n+4*n*n+20;
function model(n) {
  const f=zeros(n*n),h=zeros(4*n);
  for(let i=0;i<n;i++) for(let j=0;j<n;j++) f[i*n+j]=i===j?.6875-i/64:((i*3+j*5)%7-3)/128;
  for(let i=0;i<4;i++) for(let j=0;j<n;j++) h[i*n+j]=i===j?1:((i*5+j*3)%9-4)/16;
  return {n,f,h,q:eye(n,.125),r:eye(4,.375),p0:eye(n,.5)};
}
function filter(m,y,t) {
  const {n,f,h,q,r,p0}=m,p=4, tape=zeros(t*width(n)),ht=trans(h,p,n);
  let a=zeros(n),v=p0,ll=0,off=0;
  for(let i=0;i<t;i++) {
    const e=lin(y.subarray(p*i,p*(i+1)),mm(h,a,p,n,1),-1),ph=mm(v,ht,n,n,p);
    const innovation=sym(lin(congr(h,v,p,n),r),p);
    for(let row=0;row<p;row++) {
      let floor=1e-14*r[row*p+row];
      for(let j=0;j<n;j++) {const z=h[row*n+j]*(1e-7*Math.sqrt(Math.max(v[j*n+j],0))); floor+=z*z;}
      if(!(innovation[row*p+row]>floor)) throw new Error('singular innovation');
    }
    const l0=chol(innovation,p), gain=trans(solve(l0,trans(ph,n,p),p,n),p,n);
    const alpha=solve(l0,e,p,1),w=solve(l0,eye(p,1),p,p),g=mm(ht,alpha,n,p,1),u=mm(ht,solve(l0,h,p,n),n,p,n);
    const A=lin(eye(n,1),mm(gain,h,n,p,n),-1), L=mm(f,A,n,n,n),b=lin(a,mm(gain,e,n,p,1));
    const cov=sym(lin(congr(A,v,n,n),congr(gain,r,n,p)),n);
    let ld=0,z=0; for(let j=0;j<p;j++) {ld+=Math.log(l0[j*p+j]);z+=e[j]*alpha[j];}
    ll-=.5*(p*1.8378770664093453+(2*ld+z));
    for(const x of [a,v,b,cov,L,g,u,gain,w,alpha]) {tape.set(x,off);off+=x.length;}
    a=mm(f,b,n,n,1); v=sym(lin(congr(f,cov,n,n),q),n);
  }
  return {ll,tape,a,v};
}
function smooth(m,y,t) {
  const {ll,tape}=filter(m,y,t),{n,f}=m,nn=n*n;
  const means=zeros(t*n),covs=zeros(t*nn),lags=zeros((t-1)*nn);
  let score=zeros(n),info=zeros(nn),left=eye(n,1);
  for(let i=t-1;i>=0;i--) {
    let off=i*width(n)+n;
    const get=k=>{const x=tape.subarray(off,off+k);off+=k;return x;};
    const p=get(nn),b=get(n),v=get(nn),l=get(nn),g=get(n),u=get(nn);
    const r0=lin(g,mm(trans(l,n,n),score,n,n,1)), n0=sym(lin(u,quad(l,info,n,n)),n);
    const fv=mm(f,v,n,n,n);
    means.set(i===t-1?b:lin(b,mm(trans(fv,n,n),score,n,n,1)),i*n);
    covs.set(i===t-1?v:sym(lin(v,quad(fv,info,n,n),-1),n),i*nn);
    if(i<t-1) lags.set(mm(left,fv,n,n,n),i*nn);
    score=r0; info=n0; left=lin(eye(n,1),mm(p,info,n,n,n),-1);
  }
  return {ll,means,covs,lags};
}
const outer=(a,b)=>mm(a,b,a.length,1,b.length);
function mstep(m,z,y,t) {
  const {n,f,h}=m,nn=n*n,p=4;
  let q=zeros(nn),r=zeros(p*p),old=zeros(n),oldv=zeros(nn);
  for(let i=0;i<t;i++) {
    const x=z.means.subarray(i*n,(i+1)*n),v=z.covs.subarray(i*nn,(i+1)*nn),yi=y.subarray(i*p,(i+1)*p);
    if(i>0) {
      const e=lin(x,mm(f,old,n,n,1),-1);
      const lf=mm(z.lags.subarray((i-1)*nn,i*nn),trans(f,n,n),n,n,n);
      const cp=lin(lin(v,congr(f,oldv,n,n)),lin(lf,trans(lf,n,n)),-1);
      q=lin(q,lin(cp,outer(e,e)));
    }
    const ey=lin(yi,mm(h,x,p,n,1),-1);
    r=lin(r,lin(congr(h,v,p,n),outer(ey,ey)));
    old=x;oldv=v;
  }
  return {...m,q:sym(scale(q,1/(t-1)),n),r:sym(scale(r,1/t),p)};
}
function check(v,h) {
  const x=v*1e6;
  return (Math.imul(h,65599)+Math.trunc(x+(x<0?-.5:.5)))&2147483647;
}
function fold(a,h) {
  let s=0,v=0; for(let i=0;i<a.length;i++) {s+=a[i];v+=a[i]*(1+i%13);}
  return check(v,check(s,h));
}
function work(mode,m,y,t) {
  if(mode==='filter') {
    const {ll,tape,a,v}=filter(m,y,t);return fold(v,fold(a,fold(tape,check(ll,0))));
  }
  let z=smooth(m,y,t);
  if(mode==='smooth') return fold(z.lags,fold(z.covs,fold(z.means,check(z.ll,0))));
  const history=zeros(26); history[0]=z.ll;
  for(let i=1;i<=25;i++) {
    m=mstep(m,z,y,t); const z2=smooth(m,y,t);
    if(!(z2.ll>=z.ll)) throw new Error('EM decreased likelihood');
    z=z2;history[i]=z.ll;
  }
  return fold(m.r,fold(m.q,fold(history,m.n)));
}
const mode=process.argv[2];
if(!['filter','smooth','em'].includes(mode)) process.exit(2);
const t=mode==='em'?2000:10000,n=mode==='em'?6:8,y=zeros(t*4),m=model(n);
for(let i=0;i<t;i++) for(let c=0;c<4;c++) y[4*i+c]=((i*(11+c)+c*17)%113-56)/64+((i*(19+c*2)+c*11)%67-33)/128;
const warm=work(mode,m,y,t), begin=process.hrtime.bigint(), h=work(mode,m,y,t), ms=Number(process.hrtime.bigint()-begin)/1e6;
if(h!==warm) throw new Error('warmup checksum mismatch');
console.log(`CHECK ${h} ${ms.toFixed(8)}`);
