/* Independent V8 arm: typed-array UKF/PF and matrix-free edge-block graph PCG. */
'use strict';
const arr = n => new Float64Array(n);
const rows = (n, m) => Array.from({length: n}, () => arr(m));
const {sin, cos, sqrt, exp, abs, PI} = Math;
const dot = (a, b, n = a.length) => {
  let s = 0;
  for (let i = 0; i < n; i++) s += a[i] * b[i];
  return s;
};
function motion([x, y, u, v, a, b]) {
  return [x + (0.1*u + 0.005*a), y + (0.1*v + 0.005*b), 0.99*u + 0.1*a, 0.99*v + 0.1*b,
    0.98*a + 0.002*sin(0.1*y), 0.98*b - 0.002*sin(0.1*x)];
}
function observe([x, y]) { return [x + 0.03*(y*y), y + 0.015*sin(x)]; }
const spread = 0.7*0.7*6, off = 0.5/spread, mid = 1-6/spread+(1-0.7*0.7+2);
function points(x, p) {
  const l = rows(6, 6), a = rows(13, 6), scale = sqrt(spread);
  a[0].set(x);
  for (let i = 0; i < 6; i++) for (let j = 0; j <= i; j++) {
    const v = p[i][j] - dot(l[i], l[j], j);
    l[i][j] = i === j ? sqrt(v) : v/l[j][j];
  }
  for (let j = 0; j < 6; j++) for (let k = 0; k < 6; k++) {
    a[1+2*j][k] = x[k] + scale*l[k][j];
    a[2+2*j][k] = x[k] - scale*l[k][j];
  }
  return a;
}
function moments(xs, d, noise) {
  const mu = arr(d), cov = rows(d, d);
  for (let i = 0; i < d; i++) {
    let sum = 0;
    for (let j = 1; j < 13; j += 2) sum += off*((xs[j][i]-xs[0][i])+(xs[j+1][i]-xs[0][i]));
    mu[i] = xs[0][i] + sum;
  }
  for (let i = 0; i < d; i++) for (let j = 0; j < d; j++) {
    let sum = 0;
    for (let k = 0; k < 13; k++) sum += (k === 0 ? mid : off)*((xs[k][i]-mu[i])*(xs[k][j]-mu[j]));
    cov[i][j] = sum + (i === j ? noise : 0);
  }
  return [mu, cov];
}
function ukf() {
  let x = [0.1,-0.1,0.7,0.5,0,0], t = [0.2,-0.3,0.8,0.6,0.04,-0.03], p = rows(6, 6);
  for (let j=0; j<6; j++) p[j][j]=0.08;
  for (let i=0; i<500; i++) {
    t = motion(t);
    const z = observe(t); z[0] += 0.03*sin(0.17*i); z[1] += 0.025*cos(0.17*i);
    [x,p] = moments(points(x,p).map(motion),6,0.0004);
    const a=points(x,p), b=a.map(observe), [u,v]=moments(b,2,0.0064), c=rows(6,2), k=rows(6,2);
    const det=v[0][0]*v[1][1]-v[0][1]*v[1][0];
    for(let i=0;i<6;i++) {
      for(let j=0;j<2;j++) for(let h=1;h<13;h++) c[i][j]+=off*((a[h][i]-x[i])*(b[h][j]-u[j]));
      k[i][0]=(c[i][0]*v[1][1]-c[i][1]*v[0][1])/det;
      k[i][1]=(c[i][1]*v[0][0]-c[i][0]*v[1][0])/det;
      x[i]+=k[i][0]*(z[0]-u[0])+k[i][1]*(z[1]-u[1]);
    }
    for(let i=0;i<6;i++) for(let j=0;j<6;j++) p[i][j]-=dot(k[i],c[j]);
  }
  return [...x,...p.map((v,i)=>v[i])];
}
function range(x,y,a,b) { x-=a; y-=b; return sqrt(x*x+y*y); }
function pf() {
  const n=2000, w=arr(n); let seed=8391, x=arr(n), y=arr(n), u=arr(n), v=arr(n);
  const rand = () => (seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296;
  for(let j=0;j<n;j++) { x[j]=0.01*(j%50-25); y[j]=0.01*(Math.floor(j/50)-20); }
  for(let i=1;i<=200;i++) {
    const a=0.036*i,b=-0.021*i,z1=range(a,b,-1,-2)+0.025*sin(i*0.13),z2=range(a,b,9,2)+0.025*cos(i*0.17);
    let mx=-Infinity,total=0;
    for(let j=0;j<n;j++) {
      const p=rand()-0.5;
      x[j]+=0.036+0.08*p; y[j]+=-0.021+0.06*sin(7*p);
      const d1=range(x[j],y[j],-1,-2)-z1,d2=range(x[j],y[j],9,2)-z2;
      w[j]=-50*(d1*d1+d2*d2); if(w[j]>mx) mx=w[j];
    }
    for(let j=0;j<n;j++) { w[j]=exp(w[j]-mx); total+=w[j]; }
    if(i<200) {
      const p=rand(); let k=0,c=w[0];
      for(let j=0;j<n;j++) { while(k<n-1 && (j+p)/n*total>=c) c+=w[++k]; u[j]=x[k]; v[j]=y[k]; }
      [x,u]=[u,x]; [y,v]=[v,y];
    } else {
      let a0=0,b0=0,xx=0,xy=0,yy=0,q=0;
      for(let j=0;j<n;j++) { w[j]/=total; a0+=w[j]*x[j]; b0+=w[j]*y[j]; q+=w[j]*w[j]; }
      for(let j=0;j<n;j++) { const a=x[j]-a0,b=y[j]-b0; xx+=w[j]*(a*a); xy+=w[j]*(a*b); yy+=w[j]*(b*b); }
      return [a0,b0,xx,xy,xy,yy,1/q];
    }
  }
}
function wrap(x) { if(x>PI) x-=2*PI; if(x<=-PI) x+=2*PI; return x; }
function relative(p,q) {
  const x=q[0]-p[0],y=q[1]-p[1],c=cos(p[2]),s=sin(p[2]);
  return [c*x+s*y,c*y-s*x,wrap(q[2]-p[2])];
}
function perturb(p,i,n) { return [p[0]+n*sin(0.73*i),p[1]+n*cos(1.13*i),wrap(p[2]+0.4*n*sin(0.29*i))]; }
function linearize(x,e,b,d) {
  const {ids,z,h}=e, p=x.subarray(ids[0],ids[0]+3), q=x.subarray(ids[3],ids[3]+3), u=relative(p,q);
  const cz=cos(z[2]),sz=sin(z[2]),v=u[0]-z[0],w=u[1]-z[1],a=cz*v+sz*w,c=cz*w-sz*v;
  const th=wrap(u[2]-z[2]), hh=0.5*th, sq=th*th;
  let g,dg;
  if(abs(th)<0.01) { g=1-sq*(1/12+sq*(1/720+sq/30240)); dg=-th*(1/6+sq*(1/180+sq/5040)); }
  else {const s=sin(hh),ct=cos(hh)/s; g=hh*ct; dg=0.5*(ct-hh/(s*s));}
  const r=[g*a+hh*c,g*c-hh*a,th], weights=[4,4,16];
  if(b) {
    const ca=cos(p[2]+z[2]), sa=sin(p[2]+z[2]), a0=g*ca-hh*sa, b0=g*sa+hh*ca;
    const rx=dg*a+0.5*c,ry=dg*c-0.5*a,tx=cz*u[1]-sz*u[0],ty=-cz*u[0]-sz*u[1];
    const J=[[-a0,-b0,g*tx+hh*ty-rx,a0,b0,rx],[b0,-a0,g*ty-hh*tx-ry,-b0,a0,ry],[0,0,-1,0,0,1]];
    for(let i=0;i<6;i++) if(ids[i]>=3) {
      for(let k=0;k<3;k++) {b[ids[i]]-=weights[k]*J[k][i]*r[k]; d[ids[i]]+=weights[k]*J[k][i]*J[k][i];}
      for(let j=0;j<6;j++) if(ids[j]>=3) {
        let v=0; for(let k=0;k<3;k++) v+=weights[k]*J[k][i]*J[k][j]; h[6*i+j]=v;
      }
    }
  }
  return 4*(r[0]*r[0]+r[1]*r[1])+16*r[2]*r[2];
}
function objective(x,es,b,d) { let q=0; for(const e of es) q+=linearize(x,e,b,d); return q; }
function solve(es,b,d,l) {
  const n=b.length,x=arr(n),r=b.slice(),p=arr(n),q=arr(n),z=arr(n);
  for(let i=3;i<n;i++) p[i]=r[i]/((1+l)*d[i]);
  let rz=dot(r,p); const tol=1e-24*dot(b,b);
  for(let k=0;k<2048 && rz>0;k++) {
    for(let j=0;j<n;j++) q[j]=l*d[j]*p[j];
    for(const {ids,h} of es) for(let i=0;i<6;i++) if(ids[i]>=3) {
      let s=0; for(let j=0;j<6;j++) s+=h[6*i+j]*p[ids[j]]; q[ids[i]]+=s;
    }
    const a=rz/dot(p,q);
    for(let i=3;i<n;i++) { x[i]+=a*p[i]; r[i]-=a*q[i]; }
    if(dot(r,r)<=tol) break;
    for(let i=3;i<n;i++) z[i]=r[i]/((1+l)*d[i]);
    const nr=dot(r,z),beta=nr/rz; rz=nr;
    for(let i=3;i<n;i++) p[i]=z[i]+beta*p[i];
  }
  return x;
}
function graph() {
  const n=256,truth=[],es=[]; let x=arr(3*n),l=1e-5;
  for(let i=0;i<n;i++) {
    const a=2*PI*(i/n),t=[6*cos(a),6*sin(a),wrap(a+PI/2)];
    truth.push(t); x.set(i===0?t:perturb(t,i,0.55),3*i);
  }
  for(let i=0;i<400;i++) {
    const a=i%n,b=(a+(i<n?1:n/4))%n;
    es.push({ids:[3*a,3*a+1,3*a+2,3*b,3*b+1,3*b+2],z:perturb(relative(truth[a],truth[b]),i+1,0.005),h:arr(36)});
  }
  let chi=objective(x,es);
  for(let it=0;it<10;it++) {
    const b=arr(x.length),d=arr(x.length);
    objective(x,es,b,d);
    const dx=solve(es,b,d,l),trial=x.map((v,i)=>i%3===2?wrap(v+dx[i]):v+dx[i]);
    const c=objective(trial,es);
    if(c<chi) {x=trial;chi=c;l*=0.25;} else l*=8;
  }
  return [chi,...x];
}
const out = {ukf,pf,graph}[process.argv[2]]();
console.log('CHECK '+out.map(x=>Math.trunc(100000*x+(x<0?-0.5:0.5))).join(' '));
