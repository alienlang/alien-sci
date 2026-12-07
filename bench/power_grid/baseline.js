// V8 baseline. Binary64 state, signed Int32 topology, and native-word Math.imul checksums.
'use strict';
const { performance } = require('node:perf_hooks');
const N = 64, M = 100, R = N - 1, SEED = 2166136261;
const F = n => new Float64Array(n);
const mix = (h, x) => Math.imul(h ^ x, 16777619) >>> 0;
function hash(h, v) {
  for (let i = 0; i < v.length; ++i) {
    const q = v[i] * 10000000;
    h = mix(h, (q + (q < 0 ? -.5 : .5)) | 0);
  }
  return h;
}
function fixture(skip) {
  const m = skip < 0 ? M : M - 1;
  const f = new Int32Array(m), t = new Int32Array(m), br = F(5*m);
  for (let i = 0, j = 0; i < M; ++i) if (i !== skip) {
    f[j] = i < N ? i : (i*7)%N;
    t[j] = (f[j]+(i < N ? 1 : 13+i%7))%N;
    const k = j++*5;
    br[k] = .01+.001*(i%5); br[k+1] = .11+.01*(i%7); br[k+2] = .001*(1+i%4);
    br[k+3] = i%19 === 0 ? 1.02 : 1; br[k+4] = i%23 === 0 ? .015 : 0;
  }
  return {f,t,br};
}
function ybus({f,t,br}, grounded) {
  const y = F(2*N*N);
  if (grounded) for (let i=0; i<N; ++i) { const k=2*(i*N+i); y[k]=.2; y[k+1]=-.8; }
  for (let i=0; i<f.length; ++i) {
    const k=5*i, r=br[k], x=br[k+1], tap=br[k+3], shift=br[k+4];
    const m=Math.max(Math.abs(r),Math.abs(x)), u=r/m, v=x/m, den=u*u+v*v;
    const g=(u/den)/m, b=(-v/den)/m, bt=b+.5*br[k+2];
    const cs=Math.cos(shift)/tap, sn=Math.sin(shift)/tap, gc=g*cs, bc=b*cs, gs=g*sn, bs=b*sn;
    const ff=2*(f[i]*N+f[i]), ft=2*(f[i]*N+t[i]), tf=2*(t[i]*N+f[i]), tt=2*(t[i]*N+t[i]);
    y[ff]+=(g/tap)/tap; y[ff+1]+=(bt/tap)/tap;
    y[ft]+=bs-gc; y[ft+1]-=bc+gs;
    y[tf]-=gc+bs; y[tf+1]+=gs-bc;
    y[tt]+=g; y[tt+1]+=bt;
  }
  return y;
}
function solve(a,b,n,m) {
  const w=n+m, u=F(n*w), x=F(n*m);
  for (let i=0;i<n;++i) for(let j=0;j<w;++j) u[i*w+j]=j<n?a[i*n+j]:b?b[i*m+j-n]:+(j-n===i);
  for (let k=0;k<n;++k) {
    let p=k, scale=0;
    for (let i=0;i<n;++i) scale=Math.max(scale,Math.abs(a[i*n+k]));
    for (let i=k+1;i<n;++i) if (Math.abs(u[i*w+k])>Math.abs(u[p*w+k])) p=i;
    const den=u[p*w+k];
    if (!Number.isFinite(den)||Math.abs(den)<=1e-15*scale) throw Error('singular real matrix');
    if (p!==k) for (let j=k;j<w;++j) { const t=u[k*w+j];u[k*w+j]=u[p*w+j];u[p*w+j]=t; }
    for (let i=k+1;i<n;++i) {
      const s=u[i*w+k]/den;
      if (s!==0) for (let j=k+1;j<w;++j) u[i*w+j]-=s*u[k*w+j];
    }
  }
  for (let i=n-1;i>=0;--i) for (let j=0;j<m;++j) {
    let s=u[i*w+n+j];
    for(let k=i+1;k<n;++k) s-=u[i*w+k]*x[k*m+j];
    x[i*m+j]=s/u[i*w+i];
  }
  return x;
}
function powers(y,v,z,s) {
  for(let i=0;i<N;++i) { z[2*i]=v[N+i]*Math.cos(v[i]);z[2*i+1]=v[N+i]*Math.sin(v[i]); }
  for(let i=0;i<N;++i) {
    let x=0,w=0;
    for(let j=0;j<N;++j) {
      const k=2*(i*N+j), g=y[k], b=y[k+1];
      if (g!==0||b!==0) { const u=z[2*j],v0=z[2*j+1];x+=g*u-b*v0;w+=b*u+g*v0; }
    }
    s[i]=z[2*i]*x+z[2*i+1]*w; s[N+i]=z[2*i+1]*x-z[2*i]*w;
  }
}
function mismatch(target,s,idx,err) {
  let m=0;
  for(let j=0;j<err.length;++j) { err[j]=target[idx[j]]-s[idx[j]];m=Math.max(m,Math.abs(err[j])); }
  if (!Number.isFinite(m)) throw Error('nonfinite mismatch');
  return m;
}
function jacobian(y,z,v,s,idx,d) {
  const a=F(d*d);
  for (let r=0;r<d;++r) for (let q=0;q<d;++q) {
    const i=idx[r]%N,j=idx[q]%N,k=2*(i*N+j),g=y[k],b=y[k+1],m=v[N+i],qr=r>=R,qc=q>=R;
    if (i===j) a[r*d+q]=qr?(qc?s[N+i]/m-b*m:s[i]-g*(m*m)):(qc?s[i]/m+g*m:-s[N+i]-b*(m*m));
    else if (g!==0||b!==0) {
      const h=z[2*i]*z[2*j]+z[2*i+1]*z[2*j+1],w=z[2*i+1]*z[2*j]-z[2*i]*z[2*j+1];
      const p=h*g+w*b,t=w*g-h*b;
      a[r*d+q]=qr?(qc?t/v[N+j]:-p):(qc?p/v[N+j]:t);
    }
  }
  return a;
}
function nrCase(h,scenario) {
  const y=ybus(fixture(N+scenario),false), z=F(2*N), target=F(2*N), s=F(2*N), idx=new Int32Array(2*R);
  let v=F(2*N), d=R;
  for(let i=0;i<N;++i) {
    const p=.006*(1+(i*7+scenario*3)%13);
    v[N+i]=i===0?1.03:i%13===0?1.01:1;
    target[i]=i===0?0:i%13===0?.08:-p; target[N+i]=i%13===0?0:-.35*p;
    if (i>0) idx[i-1]=i;
    if (i%13!==0) idx[d++]=N+i;
  }
  const err=F(d);
  for(let it=0;it<=24;++it) {
    powers(y,v,z,s);
    const old=mismatch(target,s,idx,err);
    if (old<=7e-13) return hash(hash(h,v),s);
    const delta=solve(jacobian(y,z,v,s,idx,d),err,d,1);
    let step=1, accepted=false;
    for(let t=0;t<14;++t,step*=.5) {
      const w=v.slice();
      for(let j=0;j<d;++j) w[idx[j]]+=step*delta[j];
      let physical=true;
      for(let j=N;j<2*N;++j) if (!(w[j]>1e-8)) physical=false;
      if (!physical) continue;
      powers(y,w,z,s);
      if (mismatch(target,s,idx,err)<old) { v=w;accepted=true;break; }
    }
    if (!accepted) throw Error('Newton step failed');
  }
  throw Error('Newton did not converge');
}
function acRun() { let h=SEED; for(let i=0;i<20;++i) h=nrCase(h,i); return h; }
function root(p,i) { while (p[i]!==i) i=p[i]; return i; }
function connected(f,t,skip) {
  const p=new Int32Array(N); let left=N;
  for(let i=0;i<N;++i) p[i]=i;
  for(let i=0;i<M&&left>1;++i) if(i!==skip) {
    const a=root(p,f[i]),b=root(p,t[i]);
    if (a!==b) { if(a<b) p[b]=a;else p[a]=b;--left; }
  }
  return left===1;
}
const stamp=(a,i,j,x)=>{ if(i&&j) a[(i-1)*R+j-1]+=x; };
const sens=(a,i,j)=>i&&j?a[(i-1)*R+j-1]:0;
function dcRun() {
  const {f,t,br}=fixture(-1), a=F(R*R), k=F(M), h=F(M*N), l=F(M*M), bridge=new Int32Array(M);
  for(let i=0;i<M;++i) {
    const c=(1/br[5*i+1])/br[5*i+3];k[i]=c;
    stamp(a,f[i],f[i],c);stamp(a,t[i],t[i],c);stamp(a,f[i],t[i],-c);stamp(a,t[i],f[i],-c);
  }
  const inv=solve(a,null,R,R);
  for(let i=0;i<M;++i) for(let j=0;j<N;++j) h[i*N+j]=k[i]*(sens(inv,f[i],j)-sens(inv,t[i],j));
  for(let j=0;j<M;++j) {
    if (!connected(f,t,j)) { bridge[j]=1;continue; }
    const d=1-(h[j*N+f[j]]-h[j*N+t[j]]);
    if (Math.abs(d)<=1e-14) throw Error('singular contingency');
    for(let i=0;i<M;++i) l[i*M+j]=i===j?-1:(h[i*N+f[j]]-h[i*N+t[j]])/d;
  }
  let out=hash(hash(SEED,h),l);
  for(let i=0;i<M;++i) out=mix(out,bridge[i]);
  return out;
}
function zabs(u,k) { return Math.max(Math.abs(u[k]),Math.abs(u[k+1])); }
function inverse(a,scale) {
  const w=4*N, u=F(N*w), out=F(2*N*N);
  for(let i=0;i<N;++i) for(let j=0;j<N;++j) {
    const k=2*(i*N+j);u[i*w+2*j]=a[k]*scale;u[i*w+2*j+1]=a[k+1]*scale;u[i*w+2*(N+j)]=+(i===j);
  }
  for(let k=0;k<N;++k) {
    const off=2*k;let p=k,mx=0;
    for(let i=0;i<N;++i) mx=Math.max(mx,zabs(a,2*(i*N+k))*scale);
    for(let i=k+1;i<N;++i) if(zabs(u,i*w+off)>zabs(u,p*w+off)) p=i;
    const r=k*w, z=p*w+off, s=zabs(u,z), x=u[z]/s,y=u[z+1]/s, d=x*x+y*y;
    if (!(s>1e-15*mx)||!Number.isFinite(s)) throw Error('singular sequence system');
    if (p!==k) for(let j=off;j<w;++j) { const t=u[r+j];u[r+j]=u[p*w+j];u[p*w+j]=t; }
    for(let j=off+2;j<w;j+=2) {
      const a0=u[r+j]/s,b=u[r+j+1]/s;u[r+j]=(a0*x+b*y)/d;u[r+j+1]=(b*x-a0*y)/d;
    }
    for(let i=0;i<N;++i) if(i!==k) {
      const row=i*w, a0=u[row+off], b=u[row+off+1];
      if (!(a0||b)) continue;
      for(let j=off+2;j<w;j+=2) {
        const c=u[r+j], d0=u[r+j+1];u[row+j]-=a0*c-b*d0;u[row+j+1]-=a0*d0+b*c;
      }
    }
  }
  for(let i=0;i<N;++i) out.set(u.subarray(i*w+2*N,(i+1)*w),i*2*N);
  return out;
}
function phase(out,k,ax,ay,bx,by,cx,cy) {
  const x=bx+cx,y=by+cy, u=ax-.5*x,v=ay-.5*y, jx=.86602540378443864676*(by-cy),jy=-.86602540378443864676*(bx-cx);
  out[k]=ax+x;out[k+1]=ay+y;out[k+2]=u+jx;out[k+3]=v+jy;out[k+4]=u-jx;out[k+5]=v-jy;
}
function fault(h,z0,z1,z2,p,k,slg) {
  const j=2*(k*N+k), w=2*k;
  const a=slg?(z0[j]+z1[j])+(z2[j]+.045):z1[j]+.015;
  const b=slg?(z0[j+1]+z1[j+1])+(z2[j+1]+.06):z1[j+1]+.02;
  const div=Math.max(Math.abs(a),Math.abs(b)), u=a/div,v=b/div, den=u*u+v*v, x=p[w]/div,y=p[w+1]/div;
  const ix=(x*u+y*v)/den,iy=(y*u-x*v)/den,sx=slg?ix:0,sy=slg?iy:0;
  const cur=F(6), out=F(6*N);
  phase(cur,0,sx,sy,ix,iy,sx,sy);
  for(let i=0;i<N;++i) {
    const q=2*(i*N+k);
    phase(out,6*i,-(z0[q]*sx-z0[q+1]*sy),-(z0[q]*sy+z0[q+1]*sx),
      p[2*i]-(z1[q]*ix-z1[q+1]*iy),p[2*i+1]-(z1[q]*iy+z1[q+1]*ix),
      -(z2[q]*sx-z2[q+1]*sy),-(z2[q]*sy+z2[q+1]*sx));
  }
  return hash(hash(h,cur),out);
}
function scRun() {
  const a=ybus(fixture(-1),true), z0=inverse(a,.68), z1=inverse(a,1), z2=inverse(a,.88), p=F(2*N);
  for(let i=0;i<N;++i) { p[2*i]=1+.0005*(i%9);p[2*i+1]=.003*(i%5)-.005; }
  let h=hash(hash(hash(SEED,z0),z1),z2);
  for(let i=0;i<N;++i) { h=fault(h,z0,z1,z2,p,i,true);h=fault(h,z0,z1,z2,p,i,false); }
  return h;
}
let warm=0;
for(let i=0;i<500;++i) { warm^=nrCase(SEED,i%20);warm^=dcRun();warm^=scRun(); }
if (!Number.isFinite(warm)) throw Error('warmup failed');
const t0=performance.now(), a=acRun(), t1=performance.now(), b=dcRun(), t2=performance.now(), c=scRun(), t3=performance.now();
console.log(Math.round((t1-t0)*1e6),Math.round((t2-t1)*1e6),Math.round((t3-t2)*1e6),a,b,c);
