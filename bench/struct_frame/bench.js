// Native binary64 Number and Float64Array port of the structural benchmark.
'use strict';
const A = [[0,1,2],[1,0,2],[2,1,0]], S = [[1,1,1],[1,-1,1],[1,1,-1]];
const B = [[1,5,7,11],[2,4,8,10]], EK = [12,6,-12,6,6,4,-6,2,-12,-6,12,-6,6,2,-6,4];
const MT = [156,22,54,-13,22,4,13,-3,54,13,156,-22,-13,-3,-22,4];
const MR = [36,3,-36,3,3,4,-3,-1,-36,-3,36,-3,3,-1,-3,4];
const Q = [0,-1/128,1/256,0,-1/1536,-1/768,0,-1/128,1/256,0,1/1536,1/768];
const zero = n => new Float64Array(n);

function fixture(build) {
  const edges=[];
  if (build) {
    for(let i=0;i<64;i++) for(let j=0;j<3;j++) if(((i>>(2*j))&3)!==3) edges.push([i,i+(1<<(2*j)),j]);
  } else for(let i=0;i<20;i++) edges.push([i,i+1,i%3]);
  return {n:build?384:126, fixed:build?96:6, edges};
}
function pair(v,d,a,b) {
  v[d*13]=v[(d+6)*13]=a; v[d*13+6]=v[d*13+72]=b;
}
function local(v,mass) {
  pair(v,0,mass?1.875/3:12,mass?1.875/6:-12);
  pair(v,3,mass?0.3125/3:0.525,mass?0.3125/6:-0.525);
  for(let p=0;p<2;p++) for(let i=0;i<4;i++) for(let j=0;j<4;j++) {
    const k=i*4+j, x=mass?1.875*MT[k]/420+(p===0?0.1875:0.125)*MR[k]/30:(p===0?1.2:0.8)*EK[k];
    v[12*B[p][i]+B[p][j]]=(p===1&&((i^j)&1))?-x:x;
  }
}
function g([a,b,axis],i) { return 6*(i<6?a:b)+3*((i%6)/3|0)+A[axis][i%3]; }
function assemble(m,mass,loads) {
  const n=m.n, k=zero(n*n), z=zero(144);
  for(const e of m.edges) {
    local(z,mass);
    for(let i=0;i<12;i++) {
      const r=g(e,i), s=S[e[2]][i%3];
      if(loads) loads[r]+=s*Q[i];
      for(let j=0;j<12;j++) k[r*n+g(e,j)]+=s*S[e[2]][j%3]*z[12*i+j];
    }
  }
  return k;
}
function sub(a,m) {
  const n=m.n-m.fixed, b=zero(n*n);
  for(let i=0;i<n;i++) {
    const p=(i+m.fixed)*m.n+m.fixed;
    b.set(a.subarray(p,p+n),i*n);
  }
  return b;
}
function chol(a,n) {
  const l=zero(n*n);
  for(let i=0;i<n;i++) for(let j=0;j<=i;j++) {
    const x=a[i*n+j]-dot4(l,l,i*n,j*n,j);
    if(i===j&&!(x>1e-14*a[i*n+i])) throw Error('non-SPD');
    l[i*n+j]=i===j?Math.sqrt(x):x/l[j*n+j];
  }
  return l;
}
function transpose(a,n) {
  const t=zero(n*n);
  for(let i=0;i<n;i++) for(let j=0;j<n;j++) t[j*n+i]=a[i*n+j];
  return t;
}
function forward(l,b,x,n,bi=0,xi=0) {
  for(let i=0;i<n;i++) x[xi+i]=(b[bi+i]-dot4(l,x,i*n,xi,i))/l[i*n+i];
}
function backward(lt,x,n,p=0) {
  for(let i=n-1;i>=0;i--) x[p+i]=(x[p+i]-dot4(lt,x,i*n+i+1,p+i+1,n-i-1))/lt[i*n+i];
}
function solve(l,lt,b,x,n) {
  forward(l,b,x,n); backward(lt,x,n);
}
// Native Numbers avoid boxed big integers; unroll into independent accumulation lanes.
function dot4(a,b,p,q,n) {
  let s0=0,s1=0,s2=0,s3=0,j=0;
  for(;j+3<n;j+=4) {
    s0+=a[p+j]*b[q+j];s1+=a[p+j+1]*b[q+j+1];
    s2+=a[p+j+2]*b[q+j+2];s3+=a[p+j+3]*b[q+j+3];
  }
  let s=(s0+s1)+(s2+s3);
  for(;j<n;j++) s+=a[p+j]*b[q+j];
  return s;
}
function stat(m) {
  const {n,fixed}=m, f=zero(n), out=zero(2496), z=zero(144), u=zero(12);
  for(let i=fixed;i<n;i++) f[i]=(i%11-5)/128;
  const k=assemble(m,false,f), l=chol(sub(k,m),n-fixed);
  solve(l,transpose(l,n-fixed),f.subarray(fixed),out.subarray(fixed,n),n-fixed);
  for(let i=0;i<fixed;i++) out[n+i]=dot4(k,out,i*n,0,n)-f[i];
  let p=2*n;
  for(const e of m.edges) {
    local(z,false);
    for(let i=0;i<12;i++) u[i]=S[e[2]][i%3]*out[g(e,i)];
    for(let i=0;i<12;i++) out[p++]=dot4(z,u,12*i,0,12)-Q[i];
  }
  return out;
}
// Writes the transposed intermediate directly so both triangular sweeps see unit stride.
function reduce(l,a,n) {
  const x=zero(n*n), z=zero(n*n);
  for(let i=0;i<n;i++) forward(l,a,x,n,i*n,i*n);
  const xt=transpose(x,n);
  for(let i=0;i<n;i++) forward(l,xt,z,n,i*n,i*n);
  for(let i=0;i<n;i++) for(let j=0;j<i;j++) z[i*n+j]=z[j*n+i]=0.5*(z[i*n+j]+z[j*n+i]);
  return z;
}
function house(a,q,d,e,n) {
  const w=zero(n),p=zero(n);
  for(let i=0;i<n;i++) q[i*n+i]=1;
  for(let k=0;k<n-2;k++) {
    const h=k+1,cnt=n-h;
    for(let i=h;i<n;i++) w[i]=a[i*n+k];
    const norm=Math.sqrt(dot4(w,w,h,h,cnt));
    if(norm===0) continue;
    e[k]=w[h]<0?norm:-norm;
    w[h]-=e[k];
    const wn=Math.sqrt(dot4(w,w,h,h,cnt));
    for(let i=h;i<n;i++) w[i]/=wn;
    for(let i=h;i<n;i++) p[i]=dot4(a,w,i*n+h,h,cnt);
    const wp=dot4(w,p,h,h,cnt);
    for(let i=h;i<n;i++) p[i]-=wp*w[i];
    for(let i=h;i<n;i++) for(let j=h;j<=i;j++) a[i*n+j]=a[j*n+i]=a[i*n+j]-2*(w[i]*p[j]+p[i]*w[j]);
    for(let i=0;i<n;i++) {
      const s=2*dot4(q,w,i*n+h,h,cnt);
      for(let j=h;j<n;j++) q[i*n+j]-=s*w[j];
    }
  }
  e[n-2]=a[(n-1)*n+n-2];
  for(let i=0;i<n;i++) d[i]=a[i*n+i];
}
function ql(q,d,e,n) {
  for(let l=0;l<n;l++) for(let it=0;;it++) {
    let m=l;
    while(m+1<n&&Math.abs(e[m])>Number.EPSILON*(Math.abs(d[m])+Math.abs(d[m+1]))) m++;
    if(m===l) break;
    if(it===80) throw Error('QL did not converge');
    let g=(d[l+1]-d[l])/(2*e[l]), r=Math.sqrt(g*g+1), s=1,c=1,p=0,done=false;
    g=d[m]-d[l]+e[l]/(g+(g<0?-r:r));
    for(let i=m-1;i>=l;i--) {
      const f=s*e[i],b=c*e[i];
      r=Math.sqrt(f*f+g*g); e[i+1]=r;
      if(r===0) { d[i+1]-=p; e[m]=0; done=true; break; }
      s=f/r; c=g/r; g=d[i+1]-p;
      r=(d[i]-g)*s+2*c*b;
      p=s*r; d[i+1]=g+p; g=c*r-b;
      for(let j=0;j<n;j++) {
        const u=q[j*n+i],v=q[j*n+i+1];
        q[j*n+i+1]=s*u+c*v; q[j*n+i]=c*u-s*v;
      }
    }
    if(!done) { d[l]-=p; e[l]=g; e[m]=0; }
  }
}
function inertia(m,n) {
  const r=zero(n);
  for(let i=0;i<n;i++) for(let j=0;j<n;j+=6) r[i]+=m[i*n+j];
  return r;
}
function modal(m) {
  const n=m.n-m.fixed, k=sub(assemble(m,false,null),m), mass=sub(assemble(m,true,null),m);
  chol(k,n); // Reject an elastic mechanism before the pencil.
  const l=chol(mass,n),a=reduce(l,k,n),q=zero(n*n),d=zero(n),e=zero(n),out=zero(2*n);
  house(a,q,d,e,n); ql(q,d,e,n);
  const mr=inertia(mass,n), order=Array.from(d.keys()).sort((i,j)=>d[i]-d[j]);
  let den=0; for(let i=0;i<n;i+=6) den+=mr[i];
  const lt=transpose(l,n), qt=transpose(q,n);
  for(let j=0;j<n;j++) {
    const p=order[j];
    backward(lt,qt,n,p*n);
    const x=dot4(mr,qt,0,p*n,n);
    out[j]=Math.sqrt(d[p]); out[n+j]=x*x/den;
  }
  return out;
}
function dynamicInput(m) {
  const n=m.n-m.fixed, k=sub(assemble(m,false,null),m), mass=sub(assemble(m,true,null),m), f=zero(501*n);
  const mr=inertia(mass,n);
  for(let i=0;i<=500;i++) for(let j=0;j<n;j++) f[i*n+j]=((i*17%41-20)/2048)*mr[j];
  return [k,mass,f];
}
function dynamic(k,m,f) {
  const n=120, size=501*n, dt=0.01, bu=0.25*dt*dt, bv=0.5*dt;
  const c=zero(n*n),eff=zero(n*n),out=zero(3*size),u=out.subarray(0,size),v=out.subarray(size,2*size),a=out.subarray(2*size);
  for(let i=0;i<n*n;i++) { c[i]=0.015*m[i]+0.0002*k[i]; eff[i]=m[i]+(bv*c[i]+bu*k[i]); }
  const l0=chol(m,n),l=chol(eff,n),up=zero(n),vp=zero(n),b=zero(n);
  const lt0=transpose(l0,n),lt=transpose(l,n);
  solve(l0,lt0,f,a,n);
  for(let s=1;s<=500;s++) {
    const q=s*n,p=q-n;
    for(let j=0;j<n;j++) { up[j]=(u[p+j]+dt*v[p+j])+bu*a[p+j]; vp[j]=v[p+j]+bv*a[p+j]; }
    for(let j=0;j<n;j++) b[j]=(f[q+j]-dot4(k,up,j*n,0,n))-dot4(c,vp,j*n,0,n);
    solve(l,lt,b,a.subarray(q,q+n),n);
    for(let j=0;j<n;j++) { u[q+j]=up[j]+bu*a[q+j];v[q+j]=vp[j]+bv*a[q+j]; }
  }
  return out;
}
function hash(v,scale) {
  let h=2166136261;
  for(const x of v) {
    const k=Math.floor(x*scale+0.5);
    if(!Number.isFinite(k)||Math.abs(k)>2147483647) throw Error('bad digest lane');
    h=Math.imul(h^k,16777619);
  }
  return h>>>0;
}
const mode=process.argv[2], m=fixture(mode==='static');
if(!['static','modal','dynamic'].includes(mode)) process.exit(2);
const inputs=mode==='dynamic'?dynamicInput(m):null;
const work=mode==='static'?()=>stat(m):mode==='modal'?()=>modal(m):()=>dynamic(...inputs);
const scale=mode==='static'?1048576:mode==='modal'?65536:262144;
let trialStart=performance.now(); work();
const warm=performance.now()-trialStart<1?512:20;
for(let i=0;i<warm;i++) work();
trialStart=performance.now();
let out=work(), ns=Math.max(1,Math.round((performance.now()-trialStart)*1000000));
// Run a full warmup if the optimized code crosses below 1 ms after tier-up.
if(ns<1000000&&warm<512) {
  for(let i=warm;i<512;i++) work();
  trialStart=performance.now(); out=work(); ns=Math.max(1,Math.round((performance.now()-trialStart)*1000000));
}
console.log(`CHECK ${hash(out,scale)} ${out.length} ${ns}`);
