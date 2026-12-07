'use strict';
const { performance } = require('node:perf_hooks');
const z = (re, im = 0) => [re, im];
const add = (a, b) => z(a[0] + b[0], a[1] + b[1]);
const sub = (a, b) => z(a[0] - b[0], a[1] - b[1]);
const scale = (a, k) => z(a[0] * k, a[1] * k);
const mul = (a, b) => z(a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]);
const mag = a => Math.max(Math.abs(a[0]), Math.abs(a[1]));
function div(a, b) {
  const m = mag(b), u = b[0]/m, v = b[1]/m, q = u*u+v*v, x = a[0]/m, y = a[1]/m;
  return z((x*u+y*v)/q, (y*u-x*v)/q);
}
function hash(h, a, j) {
  const x = Math.floor(a[0]*100000+0.5), y = Math.floor(a[1]*100000+0.5);
  return (h + Math.imul(x, 2*j%1021+1) + Math.imul(y, (2*j+1)%1021+1)) >>> 0;
}
function star(a, b) {
  const d = sub(z(1), mul(a[3], b[0])), u = div(a[2], d), v = div(b[1], d);
  return [add(a[0],mul(a[1],mul(b[0],u))),mul(a[1],v),mul(b[2],u),add(b[3],mul(b[2],mul(a[3],v)))];
}
function cascade(size) {
  let h = 0;
  for (let i=0;i<size;i++) {
    const a=.04*.14, b=(.3+.0004*i)*.14, e=Math.exp(-2*a), s=Math.sin(b), c=Math.cos(b), u=50/64;
    const g=(1-u)/(1+u), f=4*u/((1+u)*(1+u)), q=z(1-e+e*(2*(s*s)),e*(2*(s*c)));
    const d=add(z(f),scale(q,g*g)), p=z(Math.exp(-a)*c,-Math.exp(-a)*s);
    const r=div(scale(q,g),d), t=div(scale(p,f),d), base=[r,t,t,r];
    let cur=base;
    for (let j=0;j<9;j++) cur=star(cur,base);
    for (let j=0;j<4;j++) h=hash(h,cur[j],j);
  }
  return h;
}
const old=[40,50,60,70], now=[52,43,77,53];
function convert(s, mode) {
  const a=[new Array(8),new Array(8),new Array(8),new Array(8)];
  for (let i=0;i<4;i++) for (let j=0;j<4;j++) {
    let v=s[4*j+i]; const id=z(i===j?1:0);
    if (mode===0) { a[i][j]=sub(id,v); a[i][j+4]=add(v,id); }
    else if (mode===1) { a[i][j]=v; a[i][j+4]=id; }
    else if (mode===2) {
      v=scale(v,Math.sqrt(old[i])*Math.sqrt(old[j])); a[i][j]=add(v,id); a[i][j+4]=sub(id,v);
    } else {
      const q=Math.sqrt(old[j])/Math.sqrt(now[j]), c=.5*q+.5/q, d=.5*q-.5/q;
      a[i][j]=add(scale(id,c),scale(v,d)); a[i][j+4]=add(scale(id,d),scale(v,c));
    }
  }
  const scales = new Float64Array(4);
  for (let k=0;k<4;k++) for (let i=0;i<4;i++) scales[k]=Math.max(scales[k],mag(a[i][k]));
  for (let k=0;k<4;k++) {
    let p=k;
    for (let i=k+1;i<4;i++) if (mag(a[i][k])>mag(a[p][k])) p=i;
    if (!(mag(a[p][k])>1e-15*scales[k])) throw new Error('singular pivot');
    const t=a[k]; a[k]=a[p]; a[p]=t;
    const d=a[k][k];
    for (let j=k+1;j<8;j++) a[k][j]=div(a[k][j],d);
    for (let i=0;i<4;i++) if (i!==k && mag(a[i][k])!==0) {
      const m=a[i][k]; for (let j=k+1;j<8;j++) a[i][j]=sub(a[i][j],mul(m,a[k][j]));
    }
  }
  const out=new Array(16);
  for (let i=0;i<4;i++) for (let j=0;j<4;j++) {
    const v=a[j][i+4]; out[4*i+j]=mode===0?scale(v,Math.sqrt(old[i])*Math.sqrt(old[j])):v;
  }
  return out;
}
function matrix(size) {
  let h=0;
  for (let i=0;i<size;i++) {
    const a=new Array(16);
    for (let j=0;j<16;j++) {
      const u=(j/4)|0,v=j%4;
      a[j]=z(u===v?.21+.00002*i+.025*u:.012*(1+(u+2*v)%5), .006*(u-v)+.000003*i+.0000007);
    }
    const b=convert(a,0),y=convert(b,1),s=convert(y,2),r=convert(s,3);
    for (let j=0;j<16;j++) h=hash(hash(hash(hash(h,b[j],j),y[j],j),s[j],j),r[j],j);
  }
  return h;
}
const weights=Float64Array.from({length:256},(_,i)=>.8+.005*((i*29)%71));
const theta=Float64Array.from({length:8100},(_,i)=>Math.PI*(Math.floor(i/180)/44));
const phi=Float64Array.from({length:8100},(_,i)=>2*Math.PI*((i%180)/180));
function planar(size) {
  let h=0;
  for (let i=0;i<size;i++) {
    const s=Math.sin(theta[i]), x=(2*Math.PI*.47)*(s*Math.cos(phi[i])-.18), y=(2*Math.PI*.52)*(s*Math.sin(phi[i])+.13);
    const xr=Math.cos(x),xi=Math.sin(x),yr=Math.cos(y),yi=Math.sin(y);
    let u=0,v=0,rr=1,ri=0;
    for (let j=0;j<256;j+=16) {
      let re=rr, im=ri;
      for (let k=0;k<16;k++) {
        u+=re*weights[j+k]; v+=im*weights[j+k];
        const a=re*xr-im*xi; im=re*xi+im*xr; re=a;
      }
      const a=rr*yr-ri*yi; ri=rr*yi+ri*yr; rr=a;
    }
    h=hash(h,z(u,v),i);
  }
  return h;
}
// Train on 500 short calls per workload, then execute each full fixture once before timing.
let warm=0;
for (let i=0;i<500;i++) warm^=cascade(8)^matrix(4)^planar(16);
globalThis.warm=warm^cascade(5000)^matrix(2000)^planar(8100);
const t=performance.now(), a=cascade(5000), t1=performance.now(), b=matrix(2000), t2=performance.now();
const c=planar(8100), t3=performance.now();
console.log(Math.round((t1-t)*1e6),Math.round((t2-t1)*1e6),Math.round((t3-t2)*1e6),a,b,c);
