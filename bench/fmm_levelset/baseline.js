/* Typed-array reference. No BigInt in the solver, heap, timer or checksum. */
'use strict';
const { performance } = require('node:perf_hooks');
const INF = 1e100;
const sq = x => x*x;
function fixture(w, level) {
  const a = new Float64Array(w*w);
  for (let i=0; i<a.length; ++i) {
    const x=i%w, y=(i/w)|0;
    a[i]=level ? sq(1-sq((x-64)*0.015625))*sq(1-sq((y-64)*0.015625))-0.25 :
      x>0 && x%37===0 && y%56<40 ? 0 : 1+0.125*((13*x+7*y)&7);
  }
  return a;
}
function near(w,i,axis,d) {
  const c=(axis ? (i/w)|0 : i%w)+d;
  return c>=0 && c<w ? i+d*(axis?w:1) : -1;
}
function accepted(v,p,j) { return j<0 || (p!==null && p[j]!==-2) ? INF : v[j]; }
function update(v,p,w,i,f,second) {
  const l=accepted(v,p,near(w,i,0,-1)), r=accepted(v,p,near(w,i,0,1));
  const b=accepted(v,p,near(w,i,1,-1)), t=accepted(v,p,near(w,i,1,1));
  let x=l<=r?l:r, y=b<=t?b:t, wx=1.0, wy=1.0;
  if (second) {
    const ax=accepted(v,p,near(w,i,0,l<=r?-2:2)), ay=accepted(v,p,near(w,i,1,b<=t?-2:2));
    if (ax<x && x<INF) { x+=(x-ax)/3; wx=2.25; }
    if (ay<y && y<INF) { y+=(y-ay)/3; wy=2.25; }
  }
  if (x===INF && y===INF) return INF;
  if (y<x) { const a=x, w0=wx; x=y; y=a; wx=wy; wy=w0; }
  const s=(1/w)/f, d=y-x, c=sq(s)-wx*sq(d), q=wx*d;
  return c<=0 ? x+s/Math.sqrt(wx) : y+c/(q+Math.sqrt(sq(q)+(wx+wy)*c));
}
function prior(v,i,j) { return v[i]<v[j] || (v[i]===v[j] && i<j); }
function place(h,p,k,i) { h[k]=i; p[i]=k; }
function up(v,h,p,k,i) {
  while(k>0) {
    const j=(k-1)>>1, x=h[j];
    if (!prior(v,i,x)) break;
    place(h,p,k,x); k=j;
  }
  place(h,p,k,i);
}
function down(v,h,p,size,k,i) {
  for(let l=2*k+1;l<size;l=2*k+1) {
    const j=l+1<size && prior(v,h[l+1],h[l])?l+1:l, x=h[j];
    if (!prior(v,x,i)) break;
    place(h,p,k,x); k=j;
  }
  place(h,p,k,i);
}
function march(f,w) {
  const n=f.length, v=new Float64Array(n).fill(INF), h=new Int32Array(n), p=new Int32Array(n).fill(-1);
  v[0]=0.0; p[0]=0;
  let size=1;
  while(size>0) {
    const i=h[0], last=h[--size]; p[i]=-2;
    if(size>0) down(v,h,p,size,0,last);
    for(let k=0;k<4;++k) {
      const j=near(w,i,k>>1,k&1?1:-1);
      if(j<0 || p[j]===-2 || f[j]===0) continue;
      const a=update(v,p,w,j,f[j],true), old=v[j], pos=p[j];
      if(a===old) continue;
      v[j]=a;
      if(pos===-1) up(v,h,p,size++,j);
      else if(a<old) up(v,h,p,pos,j);
      else down(v,h,p,size,pos,j);
    }
  }
  return v;
}
function sweep(f,w) {
  const n=f.length, v=new Float64Array(n).fill(INF); v[0]=0;
  for(let pass=0;pass<2;++pass) {
    let changed=false;
    for(let d=0;d<4;++d) for(let k=0;k<n;++k) {
      const x=k%w,y=(k/w)|0, i=(d&2?w-1-y:y)*w+(d&1?w-1-x:x);
      if(i===0 || f[i]===0) continue;
      const a=update(v,null,w,i,f[i],false);
      if(a<v[i]) { v[i]=a; changed=true; }
    }
    if(!changed) break;
  }
  return v;
}
function weno(a,b,c,d,e) {
  const eps=1e-99+1e-6*Math.max(sq(a),sq(b),sq(c),sq(d),sq(e));
  const s0=eps+(1.0833333333333333*sq((a-2*b)+c)+0.25*sq((a-4*b)+3*c));
  const s1=eps+(1.0833333333333333*sq((b-2*c)+d)+0.25*sq(b-d));
  const s2=eps+(1.0833333333333333*sq((c-2*d)+e)+0.25*sq((3*c-4*d)+e));
  const m=Math.min(s0,s1,s2), w0=0.1*sq(m/s0),w1=0.6*sq(m/s1),w2=0.3*sq(m/s2);
  const p0=(2*a-7*b)+11*c,p1=(-b+5*c)+2*d,p2=(2*c+5*d)-e;
  return ((w0*p0+w1*p1)+w2*p2)/(6*((w0+w1)+w2));
}
function sample(u,i,j,s,w,d) { const k=j+d; return u[i+s*(k<0?d+w:k>=w?d-w:d)]; }
function flux(u,i,j,s,w,speed) {
  const d=speed>0?1:-1,m=d*w,a=sample(u,i,j,s,w,-3*d),b=sample(u,i,j,s,w,-2*d),c=sample(u,i,j,s,w,-d);
  const z=u[i],p=sample(u,i,j,s,w,d),q=sample(u,i,j,s,w,2*d);
  return speed*weno(m*(b-a),m*(c-b),m*(z-c),m*(p-z),m*(q-p));
}
function stage(b,u,w,mix) {
  const v=new Float64Array(u.length);
  for(let i=0;i<v.length;++i) {
    const f=0-(flux(u,i,i%w,1,w,0.625)+flux(u,i,(i/w)|0,w,w,-0.375));
    v[i]=b[i]+mix*((u[i]-b[i])+0.00390625*f);
  }
  return v;
}
function advect(v,w) {
  for(let j=0;j<40;++j) {
    const a=stage(v,v,w,1),b=stage(v,a,w,0.25);
    v=stage(v,b,w,0.6666666666666666);
  }
  return v;
}
function checksum(v) {
  let h=2166136261;
  for(const x of v) {
    if (!Number.isFinite(x)) throw Error('nonfinite output');
    h=Math.imul(h^(x===INF?-2147483648:Math.floor(1e6*x+0.5)),16777619);
  }
  return h>>>0;
}
const jobs={fmm:march,fsm:sweep,weno:advect};
const job=process.argv[2];
if (!Object.hasOwn(jobs,job)) process.exit(2);
const w=job==='weno'?128:256, f=fixture(w,w===128), solve=jobs[job];
const expected=checksum(solve(f,w));
for(let i=1;i<500;++i) if (checksum(solve(f,w))!==expected) throw Error('warmup drift');
const start=performance.now(), out=solve(f,w), elapsed=performance.now()-start, got=checksum(out);
if(got!==expected) throw Error('timed checksum drift');
console.log(`${job} ${elapsed.toFixed(9)} ${got}`);
