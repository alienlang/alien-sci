'use strict';
// Independent V8 scalar baseline with typed arrays and locally warmed numerical kernels.
const fs = require('node:fs');
const NB = 16384, NF = 8192, NY = 128, P = 11, SIDE = 32, NEAR = 4;
const EPS2 = .02 * .02;
const sq = x => x*x;
const norm2 = (x,y,z) => (sq(x)+sq(y))+sq(z);

function partition(x, ids, lo, hi, axis, mid) {
  while (lo < hi) {
    const j = ids[lo];
    if (x[3*j+axis] <= mid) lo++;
    else { --hi; ids[lo] = ids[hi]; ids[hi] = j; }
  }
  return lo;
}

function octree(x, m, ids, t, lo, hi, depth) {
  const j = t.used++;
  const a = [Infinity, Infinity, Infinity], b = [-Infinity, -Infinity, -Infinity];
  for (let i=lo; i<hi; i++) for (let d=0; d<3; d++) {
    const z=x[3*ids[i]+d]; a[d]=Math.min(a[d],z); b[d]=Math.max(b[d],z);
  }
  const mid=a.map((v,k)=>{ const z=v+0.5*(b[k]-v); return z<b[k] ? z : v; });
  const leaf=depth===0 || hi-lo<=8 || a.every((v,k)=>v===b[k]);
  if (!leaf) {
    const u=[lo,partition(x,ids,lo,hi,0,mid[0]),hi];
    for (let i=0;i<2;i++) {
      const v=[u[i],partition(x,ids,u[i],u[i+1],1,mid[1]),u[i+1]];
      for (let k=0;k<2;k++) {
        const z=partition(x,ids,v[k],v[k+1],2,mid[2]);
        if(v[k]<z) octree(x,m,ids,t,v[k],z,depth-1);
        if(z<v[k+1]) octree(x,m,ids,t,z,v[k+1],depth-1);
      }
    }
  }
  t.lo[j]=lo; t.hi[j]=hi; t.skip[j]=leaf ? -t.used : t.used;
  let mass=0;
  const c=[0,0,0];
  for (let i=lo;i<hi;i++) {
    const h=ids[i], q=m[h]; mass+=q;
    for (let d=0;d<3;d++) c[d]+=q*x[3*h+d];
  }
  const rad=c.map((v,k)=>{ v/=mass; t.geo[5*j+k]=v; return Math.max(v-a[k],b[k]-v); });
  t.geo[5*j+3]=mass; t.geo[5*j+4]=norm2(rad[0],rad[1],rad[2]);
}

function add(acc, i, x,y,z,m) {
  const s=norm2(x,y,z)+EPS2, u=m/Math.sqrt(s), k=u/s;
  acc[i]+=x*k; acc[i+1]+=y*k; acc[i+2]+=z*k; acc[i+3]-=u;
}

function barnesHut(x,m) {
  const n=m.length, output=new Float64Array(4*n), ids=Int32Array.from({length:n},(_,i)=>i);
  const t={used:0,lo:new Int32Array(2*n),hi:new Int32Array(2*n),skip:new Int32Array(2*n),geo:new Float64Array(10*n)};
  octree(x,m,ids,t,0,n,32);
  for (let i=0;i<n;i++) {
    const u=x[3*i],v=x[3*i+1],w=x[3*i+2];
    for (let j=0;j<t.used;) {
      if(t.skip[j]<0) {
        for(let k=t.lo[j];k<t.hi[j];k++) {
          const h=ids[k]; if(h!==i) add(output,4*i,x[3*h]-u,x[3*h+1]-v,x[3*h+2]-w,m[h]);
        }
        j=-t.skip[j];
      } else {
        const o=5*j, dx=t.geo[o]-u,dy=t.geo[o+1]-v,dz=t.geo[o+2]-w, r=t.geo[o+4],d=norm2(dx,dy,dz);
        if(d>r && 4*r<.25*d) { add(output,4*i,dx,dy,dz,t.geo[o+3]); j=t.skip[j]; }
        else j++;
      }
    }
  }
  return output;
}

function choose(n,k) {
  let a=1; for(let j=1;j<=k;j++) a=a*(n-k+j)/j; return a;
}

function matrix(mode,x,y,logd) {
  const w=new Float64Array(4*P-2), a=new Float64Array(2*P*P); w[0]=1;
  for(let j=2;j<w.length;j+=2) { w[j]=w[j-2]*x-w[j-1]*y; w[j+1]=w[j-2]*y+w[j-1]*x; }
  for(let k=0;k<P;k++) for(let j=0;j<P;j++) {
    const v=2*(k*P+j); let t,h;
    if(mode===0 && j<=k) { t=k-j; h=choose(k,j)/(1<<j); }
    else if(mode===1 && j>=k) { t=j-k; h=choose(j,k)/(1<<k); }
    else if(mode===2) {
      if(!k && !j) { a[v]=logd; continue; }
      t=k+j;h=(k%2?1:-1)*(j?choose(k+j-1,k)/j:1/k);
    } else continue;
    a[v]=h*w[2*t]; a[v+1]=h*w[2*t+1];
  }
  return a;
}

function translate(dst,a,src) {
  for(let k=0;k<2*P;k+=2) {
    let u=0,v=0;
    for(let j=0;j<2*P;j+=2) {
      const o=k*P+j, x=a[o],y=a[o+1], s=src[j],t=src[j+1];
      u+=x*s-y*t; v+=x*t+y*s;
    }
    dst[k]+=u;dst[k+1]+=v;
  }
}

const cell = x => Math.min(x|0,SIDE-1);
const empty = () => new Float64Array(2*P);

function upward(levels,up) {
  for(let d=4,s=SIDE/2;s;s>>=1,d--) for(let y=0;y<s;y++) for(let x=0;x<s;x++) {
    const cur=levels[d],child=levels[d+1]; let a=null;
    for(let k=0;k<4;k++) {
      const c=child[(2*y+(k>>1))*2*s+2*x+(k&1)];
      if(c) { if(!a)a=empty(); translate(a,up[k],c); }
    }
    cur[y*s+x]=a;
  }
}

function downward(levels,down,kern,width) {
  let prev=new Array(16).fill(null);
  for(let d=3,s=8;s<=SIDE;s*=2,d++) {
    const cur=levels[d],out=new Array(s*s).fill(null),logh=Math.log(width/s);
    for(let y=0;y<s;y++) for(let x=0;x<s;x++) {
      const j=y*s+x; if(!cur[j]) continue;
      const l=empty(),px=x>>1,py=y>>1,center=prev[py*(s/2)+px];
      if(center)translate(l,down[(x&1)+2*(y&1)],center);
      for(let yy=Math.max(0,2*(py-NEAR));yy<Math.min(s,2*(py+NEAR+1));yy++) {
        for(let xx=Math.max(0,2*(px-NEAR));xx<Math.min(s,2*(px+NEAR+1));xx++) {
          const a=cur[yy*s+xx],dx=x-xx,dy=y-yy;
          if(!a || (Math.abs(dx)<=NEAR && Math.abs(dy)<=NEAR))continue;
          translate(l,kern[(dy+9)*19+dx+9],a); l[0]+=a[0]*logh;
        }
      }
      out[j]=l;
    }
    prev=out;
  }
  return prev;
}

function multipole(xy,q) {
  let lx=Infinity,ly=Infinity,hx=-Infinity,hy=-Infinity;
  for(let j=0;j<q.length;j++) {
    lx=Math.min(lx,xy[2*j]); ly=Math.min(ly,xy[2*j+1]);
    hx=Math.max(hx,xy[2*j]); hy=Math.max(hy,xy[2*j+1]);
  }
  const w=Math.max(hx-lx,hy-ly), scale=SIDE/w;
  const levels=Array.from({length:6},(_,d)=>new Array(1<<(2*d)).fill(null)), leaves=levels[5];
  const buckets=Array.from({length:SIDE*SIDE},()=>[]);
  for(let i=0;i<q.length;i++) {
    const u=(xy[2*i]-lx)*scale,v=(xy[2*i+1]-ly)*scale,x=cell(u),y=cell(v),j=y*SIDE+x;
    buckets[j].push(i);
    const a=leaves[j] || (leaves[j]=empty()), dr=u-(x+0.5),di=v-(y+0.5);
    let r=q[i],b=0;
    for(let k=0;k<2*P;k+=2) {
      a[k]+=r; a[k+1]+=b;
      const t=r*dr-b*di; b=r*di+b*dr; r=t;
    }
  }
  const shifts=mode=>Array.from({length:4},(_,k)=>matrix(mode,0.5*(k&1)-.25,0.5*(k>>1)-.25,0));
  const kern=new Array(361);
  for(let y=-9;y<=9;y++)for(let x=-9;x<=9;x++) {
    if(Math.abs(x)<=NEAR && Math.abs(y)<=NEAR)continue;
    const r=x*x+y*y; kern[(y+9)*19+x+9]=matrix(2,x/r,-y/r,0.5*Math.log(r));
  }
  upward(levels,shifts(0)); const local=downward(levels,shifts(1),kern,w);
  const out=new Float64Array(3*q.length);
  for(let i=0;i<q.length;i++) {
    const tx=xy[2*i],ty=xy[2*i+1],u=(tx-lx)*scale,v=(ty-ly)*scale,x=cell(u),y=cell(v);
    const a=local[y*SIDE+x],zr=u-(x+0.5),zi=v-(y+0.5);
    let r=0,b=0,dx=0,dy=0;
    for(let k=2*(P-1);k>=0;k-=2) {
      const ndx=r+(zr*dx-zi*dy);dy=b+(zr*dy+zi*dx);dx=ndx;
      const nr=a[k]+(zr*r-zi*b);b=a[k+1]+(zr*b+zi*r);r=nr;
    }
    let ex=dx*scale,ey=-dy*scale,pot=r;
    for(let yy=Math.max(0,y-NEAR);yy<Math.min(SIDE,y+NEAR+1);yy++) {
      for(let xx=Math.max(0,x-NEAR);xx<Math.min(SIDE,x+NEAR+1);xx++) {
        for(const h of buckets[yy*SIDE+xx]) {
          if(h===i)continue;
          const a=tx-xy[2*h],b=ty-xy[2*h+1],s=sq(a)+sq(b),k=q[h]/s;
          ex+=a*k;ey+=b*k;pot+=q[h]*(0.5*Math.log(s));
        }
      }
    }
    out[3*i]=ex;out[3*i+1]=ey;out[3*i+2]=-pot;
  }
  return out;
}

function direct(x,m,g) {
  g.fill(0);
  for(let i=0;i<NY;i++) for(let j=0;j<NY;j++) {
    if(i!==j)add(g,4*i,x[3*j]-x[3*i],x[3*j+1]-x[3*i+1],x[3*j+2]-x[3*i+2],m[j]);
  }
}

function yoshida(x,v,m,steps) {
  const g=new Float64Array(4*NY), h1=1.3512071919596578*.001,h0=-1.7024143839193153*.001;
  const o=.5*h1,b=.5*(h1+h0),ks=[o,b,b],hs=[h1,h0,h1];
  direct(x,m,g);
  for(let j=0;j<steps;j++) {
    for(let s=0;s<3;s++) {
      for(let i=0;i<NY;i++) for(let d=0;d<3;d++) {
        const h=3*i+d; v[h]+=ks[s]*g[4*i+d];x[h]+=hs[s]*v[h];
      }
      direct(x,m,g);
    }
    for(let i=0;i<NY;i++) for(let d=0;d<3;d++) v[3*i+d]+=o*g[4*i+d];
  }
}

function energy(x,v,m) {
  let a=0,b=0;
  for(let i=0;i<NY;i++) {
    a+=.5*m[i]*norm2(v[3*i],v[3*i+1],v[3*i+2]);
    for(let j=i+1;j<NY;j++) b-=m[i]*m[j]/Math.sqrt(norm2(x[3*j]-x[3*i],x[3*j+1]-x[3*i+1],x[3*j+2]-x[3*i+2])+EPS2);
  }
  return a+b;
}

function digest(v,s) {
  let h=2166136261;
  for(const x of v) {
    if(!Number.isFinite(x))throw new Error('nonfinite output');
    h=Math.imul(h^(Math.trunc(x*s)|0),16777619);
  }
  return h>>>0;
}

const bytes=fs.readFileSync(process.argv[2]), n=4*NB+3*NF+7*NY;
if(bytes.length!==8*n)throw new Error('invalid fixture');
const words=Float64Array.from({length:n},(_,i)=>bytes.readDoubleLE(8*i));
const p=words.subarray(0,3*NB), mass=words.subarray(3*NB,4*NB);
const xy=words.subarray(4*NB,4*NB+2*NF), q=words.subarray(4*NB+2*NF,4*NB+3*NF);
const x=words.slice(4*NB+3*NF,4*NB+3*NF+3*NY), v=words.slice(4*NB+3*NF+3*NY,n-NY), m=words.subarray(n-NY);
// Warm V8 on the identical inputs, then measure using pristine integration state.
barnesHut(p,mass); multipole(xy,q); yoshida(x.slice(),v.slice(),m,32);
const clock=process.hrtime.bigint;
const t0=clock(), a=barnesHut(p,mass), t1=clock(), b=multipole(xy,q), t2=clock();
yoshida(x,v,m,500); const t3=clock();
console.log(`${t1-t0} ${t2-t1} ${t3-t2} ${digest(a,1e5)} ${digest(b,100)} ${Math.trunc(energy(x,v,m)*1e12)}`);
