'use strict';
const fs = require('node:fs');
const {performance} = require('node:perf_hooks');
const pi = Math.PI;
const datum = i => 0.125 + ((313 * i + 17) % 997) / 997;
const angle = (s, i) => i * (pi / s.nv);
const coord = (i, n, d) => d * (i - 0.5 * (n - 1));
const fill = (n, f) => Float64Array.from({length:n}, (_, i) => f(i));
function load(dir, name) {
  const buf = fs.readFileSync(`${dir}/${name}.bin`);
  const u = (o,n) => new Uint32Array(buf.buffer,buf.byteOffset+o,n);
  const [nx,nd,nv,nz] = u(0,4), nr=nd*nv, n=nx*nx;
  const end = 16 + 4 * (nr+1+nz), at = end + (end%8 ? 4 : 0);
  return {nx,nd,nv,nr,n,off:u(16,nr+1),idx:u(16+4*(nr+1),nz),w:new Float64Array(buf.buffer,buf.byteOffset+at,nz)};
}
function validateInput(p,x) {
  for(let i=0;i<x.length;i++) if(!Number.isFinite(x[i])) throw new Error('data');
  if(p.off[0]!==0 || p.off[p.nr]!==p.w.length) throw new Error('offset');
}
function forward(p,x) {
  validateInput(p,x);
  const y=new Float64Array(p.nr);
  for(let i=0;i<p.nr;i++){
    let sum=0;
    if(p.off[i]>p.off[i+1] || p.off[i+1]>p.w.length) throw new Error('offset');
    for(let j=p.off[i];j<p.off[i+1];j++){
      const k=p.idx[j],w=p.w[j];
      if(k>=p.n || !(w>0) || !Number.isFinite(w)) throw new Error('weight');
      sum+=w*x[k];
    }
    if(!Number.isFinite(sum)) throw new Error('overflow');
    y[i]=sum;
  }
  return y;
}
function back(p,y) {
  validateInput(p,y);
  const x=new Float64Array(p.n);
  for(let i=0;i<p.nr;i++){
    if(p.off[i]>p.off[i+1] || p.off[i+1]>p.w.length) throw new Error('offset');
    for(let j=p.off[i];j<p.off[i+1];j++){
      const k=p.idx[j],w=p.w[j];
      if(k>=p.n || !(w>0) || !Number.isFinite(w)) throw new Error('weight');
      x[k]+=w*y[i];
    }
  }
  for(let i=0;i<x.length;i++) if(!Number.isFinite(x[i])) throw new Error('overflow');
  return x;
}
function mlem(p,y) {
  let x=new Float64Array(p.n).fill(1);
  const sens=back(p,new Float64Array(p.nr).fill(1));
  for(let k=0;k<20;k++){
    const pred=forward(p,x);
    for(let i=0;i<p.nr;i++){
      if(y[i]!==0 && !(pred[i]>0)) throw new Error('support');
      pred[i]=y[i]===0 ? 0 : y[i]/pred[i];
    }
    const g=back(p,pred);
    for(let i=0;i<p.n;i++) x[i]=sens[i]>0 ? x[i]*(g[i]/sens[i]) : 0;
  }
  return x;
}
function fft(re,im,cs,ss,inv) {
  const n=re.length;
  for(let i=1,j=0;i<n;i++){
    let b=n>>1;
    for(;j&b;b>>=1) j^=b;
    j^=b;
    if(i<j){let t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;}
  }
  for(let m=2;m<=n;m*=2) for(let i=0;i<n;i+=m) for(let j=0;j<m/2;j++){
    const a=i+j,b=a+m/2,k=j*(2*n/m),c=cs[k],s=inv?-ss[k]:ss[k];
    const x=c*re[b]-s*im[b],y=s*re[b]+c*im[b];
    re[b]=re[a]-x;im[b]=im[a]-y;re[a]+=x;im[a]+=y;
  }
  if(inv) for(let i=0;i<n;i++){re[i]/=n;im[i]/=n;}
}
// Pack alternating real lanes into m complex lanes; only m+1 Hermitian bins are stored.
function rfft(x,re,im,xr,xi,cs,ss) {
  const m=re.length;
  for(let j=0;j<m;j++) {re[j]=2*j<x.length?x[2*j]:0;im[j]=2*j+1<x.length?x[2*j+1]:0;}
  fft(re,im,cs,ss,false);
  xr[0]=re[0]+im[0];xr[m]=re[0]-im[0];xi[0]=xi[m]=0;
  for(let j=1;j<m;j++){
    const er=0.5*(re[j]+re[m-j]),ei=0.5*(im[j]-im[m-j]);
    const or0=0.5*(im[j]+im[m-j]),oi=0.5*(re[m-j]-re[j]);
    xr[j]=er+(cs[j]*or0-ss[j]*oi);xi[j]=ei+(ss[j]*or0+cs[j]*oi);
  }
}
function irfft(x,re,im,xr,xi,cs,ss) {
  const m=re.length;
  for(let j=0;j<m;j++){
    const er=0.5*(xr[j]+xr[m-j]),ei=0.5*(xi[j]-xi[m-j]);
    const dr=0.5*(xr[j]-xr[m-j]),di=0.5*(xi[j]+xi[m-j]);
    re[j]=er-(cs[j]*di-ss[j]*dr);im[j]=ei+(cs[j]*dr+ss[j]*di);
  }
  fft(re,im,cs,ss,true);
  for(let j=0;j<x.length;j++) x[j]=(j&1)?im[j>>1]:re[j>>1];
}
function fbp(s,input) {
  const d=2/s.nx; let n=4; while(n<2*s.nd)n*=2;
  const m=n/2,cs=fill(m+1,i=>Math.cos(-2*pi*i/n)),ss=fill(m+1,i=>Math.sin(-2*pi*i/n));
  const kernel=new Float64Array(n),h=new Float64Array(m+1),xr=new Float64Array(m+1),xi=new Float64Array(m+1);
  const re=new Float64Array(m),im=new Float64Array(m),v=new Float64Array(s.nr);
  const c=fill(s.nv,j=>Math.cos(angle(s,j))),z=fill(s.nv,j=>Math.sin(angle(s,j)));
  kernel[0]=0.25/d;
  for(let i=1;i<s.nd;i+=2){const q=pi*i;kernel[i]=kernel[n-i]=-1/(d*(q*q));}
  rfft(kernel,re,im,h,xi,cs,ss);
  for(let j=0;j<s.nv;j++){
    rfft(input.subarray(j*s.nd,(j+1)*s.nd),re,im,xr,xi,cs,ss);
    for(let i=0;i<=m;i++){xr[i]*=h[i];xi[i]*=h[i];}
    irfft(v.subarray(j*s.nd,(j+1)*s.nd),re,im,xr,xi,cs,ss);
  }
  return fill(s.n,i=>{
    const x=coord(i%s.nx,s.nx,d),y=coord(Math.floor(i/s.nx),s.nx,d);
    let a=0;
    for(let j=0;j<s.nv;j++){
      const q=0.5*(s.nd-1)+(x*c[j]+y*z[j])/d;
      if(q<=-1||q>=s.nd) continue;
      const k=Math.floor(q),f=q-k,u=k>=0?v[j*s.nd+k]:0,w=k+1<s.nd?v[j*s.nd+k+1]:0;
      a+=((1-f)*u+f*w)*(pi/s.nv);
    }
    return a;
  });
}
function checksum(x) {
  let h=2166136261;
  for(const v of x) h=Math.imul(h^Math.floor(v*8192+0.5),16777619)>>>0;
  return h;
}
const [dir,name]=process.argv.slice(2);
if(!['forward','fbp','mlem'].includes(name)) process.exit(2);
const s=name==='fbp'?{nx:128,nd:185,nv:180,nr:33300,n:16384}:load(dir,name);
const x=fill(s.n,datum),y=name==='mlem'?forward(s,x):fill(s.nr,datum);
const run=name==='fbp'?()=>fbp(s,y):name==='mlem'?()=>mlem(s,y):()=>forward(s,x);
const start=performance.now();for(let i=0;i<3;i++) run();
const warm=(performance.now()-start)/3<1 ? 500 : 12;
for(let i=0;i<warm;i++) run();
const t=performance.now(),out=run(),ns=Math.round((performance.now()-t)*1e6);
console.log(`CHECK ${checksum(out)} ${out.length} ${ns}`);
