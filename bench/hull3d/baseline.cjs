/* Standalone V8 port. All fixture determinant terms are exact binary64 integers. */
'use strict';
const assert = require('node:assert/strict');
const { hrtime } = require('node:process');
const step = s => (Math.imul(s, 1664525) + 1013904223) >>> 0;
function cloud(n, s, mix = false, query = false) {
  const p = [];
  const lane = () => ((s = step(s)) >>> 23) - 256;
  while (p.length < n) {
    const x = lane(), y = lane(), z = lane();
    const box = Math.abs(x) <= 212 && Math.abs(y) <= 130 && Math.abs(z) <= 100;
    if (mix && !(p.length % 4 === 0 ? box : 4*x*x + 9*y*y + 16*z*z <= 200000)) continue;
    p.push(query ? [x*.625+.03125, y*.625+.03125, z*.625+.03125] : [x,y,z]);
  }
  return p;
}
const sub = (a,b) => [a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const cross = (a,b) => [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const dot = (a,b) => (a[0]*b[0]+a[1]*b[1])+a[2]*b[2];
const det = (a,b,c) => a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
const ori = (p,a,b,c,q) => det(sub(p[b],p[a]),sub(p[c],p[a]),sub(q,p[a]));
const sign = x => (x>0)-(x<0);
function seed(p) {
  const b=p.findIndex((v,i)=>i>0 && dot(sub(v,p[0]),sub(v,p[0]))!==0);
  const c=p.findIndex((v,i)=>i>0 && cross(sub(p[b],p[0]),sub(v,p[0])).some(x=>x!==0));
  const d=p.findIndex((v,i)=>i>0 && ori(p,0,b,c,v)!==0);
  assert(b>0 && c>0 && d>0);
  return ori(p,0,b,c,p[d])>0?[0,b,c,d]:[0,c,b,d];
}
function side([a,b,c,d],i) {
  if(i===0)return [b,c,d,-1]; if(i===1)return [a,d,c,-1]; if(i===2)return [a,b,d,-1]; return [a,c,b,-1];
}
const edge = (a,b) => a*524288+b;
function face([a,b,c]) {
  const lo=Math.min(a,b,c), hi=Math.max(a,b,c);
  return lo*274877906944+edge(a+b+c-lo-hi,hi);
}
function sortedRim(map) { return [...map].sort((a,b)=>b[0]-a[0]).map(e=>e[1]); }
function hull(p) {
  const s=seed(p), link=new Int32Array(p.length);
  let fs=[side(s,3),side(s,2),side(s,1),side(s,0)], remaining=-1;
  for(let i=0;i<p.length;i++) if(!s.includes(i)) {link[i]=remaining;remaining=i;}
  function assign(xs, pivot) {
    for(const f of fs) {
      let rest=-1;
      while(xs>=0) {
        const i=xs;xs=link[i];if(i===pivot)continue;
        if(ori(p,f[0],f[1],f[2],p[i])>0){link[i]=f[3];f[3]=i;}
        else{link[i]=rest;rest=i;}
      }
      xs=rest;if(xs<0)break;
    }
    fs.reverse();
  }
  assign(remaining,-1);
  for (;;) {
    const pivot=fs.find(f=>f[3]>=0)?.[3]??-1;
    if(pivot<0)return fs;
    const keep=[], rim=new Map();let orphan=-1;
    function add(a,b) {if(!rim.delete(edge(b,a)))rim.set(edge(a,b),[a,b,pivot,-1]);}
    for(const f of fs) {
      const [a,b,c,d]=f;
      if(ori(p,a,b,c,p[pivot])<=0){keep.push(f);continue;}
      add(a,b);add(b,c);add(c,a);
      for(let i=d;i>=0;){const next=link[i];link[i]=orphan;orphan=i;i=next;}
    }
    fs=sortedRim(rim).concat(keep.reverse());assign(orphan,pivot);
  }
}
function priority(ids,v) {
  let best=Infinity,s=0;
  for(let i=0;i<ids.length;i++) if(v[i] && ids[i]<best){best=ids[i];s=v[i];}return s;
}
function disk(p,[i,j,k],q) {
  const a=sub(p[i],p[q]), b=sub(p[j],p[q]), c=sub(p[k],p[q]), n=cross(sub(b,a),sub(c,a));
  const axis=n[0]?0:n[1]?1:2;
  const ab=cross(a,b)[axis],bc=cross(b,c)[axis],ca=cross(c,a)[axis], t=sign(ab+bc+ca);
  return t*(sign(dot(a,a)*bc+dot(b,b)*ca+dot(c,c)*ab)||priority([i,j,k,q],[sign(bc),sign(ca),sign(ab),-t]));
}
function bad(p,[i,j,k,l],q) {
  const o=p[q];
  if(l<0){const s=ori(p,i,j,k,o);return s>0 || (s===0 && disk(p,[i,j,k],q)>0);}
  const a=sub(p[i],o),b=sub(p[j],o),c=sub(p[k],o),d=sub(p[l],o);
  const v=(dot(a,a)*det(b,c,d)-dot(b,b)*det(a,c,d))+(dot(c,c)*det(a,b,d)-dot(d,d)*det(a,b,c));
  return v ? v>0 : priority([i,j,k,l,q],[-sign(ori(p,j,k,l,o)),sign(ori(p,i,k,l,o)),
    -sign(ori(p,i,j,l,o)),sign(ori(p,i,j,k,o)),-sign(ori(p,i,j,k,p[l]))])>0;
}
function join(p,[a,b,c],q) {
  if(a<0)return [c,q,b,-1];if(b<0)return [q,c,a,-1];if(c<0)return [q,a,b,-1];
  assert(ori(p,a,c,b,p[q])>0);return [a,c,b,q];
}
function delaunay(p) {
  const s=seed(p), ids=[], seen=new Set();let state=73244475;
  for(let i=0;i<p.length;i++){const k=p[i].join(',');if(!seen.has(k)){seen.add(k);ids.push(i);}}
  for(let i=ids.length-1;i>0;i--){const j=(state=step(state))%(i+1);[ids[i],ids[j]]=[ids[j],ids[i]];}
  let ts=[s,...[0,1,2,3].map(i=>side(s,i))];
  for(const q of ids){
    if(s.includes(q))continue;
    const rim=new Map(),keep=[];
    for(const t of ts){
      if(!bad(p,t,q)){keep.push(t);continue;}
      for(let i=0;i<4;i++){const f=side(t,i),k=face(f);if(!rim.delete(k))rim.set(k,f);}
    }
    assert(rim.size>0);ts=sortedRim(rim).map(f=>join(p,f,q)).concat(keep.reverse());
  }
  ts=ts.reverse().filter(t=>t[3]>=0);
  const adj=new Int32Array(ts.length*4).fill(-1),rim=new Map();
  for(let j=0;j<adj.length;j++){
    const k=face(side(ts[j>>2],j&3)),i=rim.get(k);
    if(i===undefined)rim.set(k,j);else{adj[i]=j>>2;adj[j]=i>>2;}
  }
  return [ts,adj];
}
function exit(p,t,q){for(let i=0;i<4;i++){const [a,b,c]=side(t,i);if(ori(p,a,b,c,q)>0)return i;}return -1;}
function locate(p,ts,adj,q,i) {
  let prev=-2;
  for(let j=0;j<128&&j<ts.length;j++){
    const f=exit(p,ts[i],q);if(f<0)return i;
    const next=adj[i*4+f];if(next<0||next===i||next===prev)break;prev=i;i=next;
  }
  i=ts.findIndex(t=>exit(p,t,q)<0);assert(i>=0);return i;
}
const add=(s,x)=>Math.imul(s^x,16777619)>>>0;
function hashMesh(ts,adj){
  let s=2166136261;
  for(const t of ts) for(let j=0;j<(adj?4:3);j++)s=add(s,t[j]);
  if(adj)for(const a of adj)s=add(s,a);
  return `${ts.length}:${s}`;
}
function walk(p,ts,adj,qs){
  let i=0,h=2166136261;
  for(const q of qs){
    i=locate(p,ts,adj,q,i);const [a,b,c,d]=ts[i].map(j=>sub(p[j],q));h=add(h,i);
    const u=det(b,c,d),v=-det(a,c,d),w=det(a,b,d),x=-det(a,b,c),den=(u+v)+(w+x);
    for(const n of [u,v,w,x])h=add(h,Math.trunc(.5+1e6*(n/den)));
  }
  return h;
}
// Run the same functions on smaller fixtures first; cold JIT and input allocation are not timed.
for(let j=0;j<3;j++) {
  const p=cloud(320,12345);const [ts,a]=delaunay(p);hull(cloud(2000,1703019,true));walk(p,ts,a,cloud(2000,722228,false,true));
}
const a=cloud(20000,1703019,true),b=cloud(2000,12345),q=cloud(20000,722228,false,true);
const t=hrtime.bigint(),h=hull(a),u=hrtime.bigint(),[ts,adj]=delaunay(b),v=hrtime.bigint(),hq=walk(b,ts,adj,q),w=hrtime.bigint();
console.log(`${u-t} ${v-u} ${w-v} ${hashMesh(h)} ${hashMesh(ts,adj)} ${hq}`);
