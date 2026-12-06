// V8 comparison. Packed double arrays; no FFI or subprocesses.
'use strict';
const cx=[0,1,0,-1,0,1,-1,-1,1], cy=[0,0,1,0,-1,1,1,-1,-1], opp=[0,3,4,1,2,7,8,5,6];
function eq(q,d,b,p) {
  const w=q===0?4/9:q<5?1/9:1/36;
  return (w*d)*(b+p*(3+4.5*p));
}
function moment(f,n,i,z) {
  const a=f[i],e=f[n+i],b=f[2*n+i],w=f[3*n+i],c=f[4*n+i];
  const ne=f[5*n+i],nw=f[6*n+i],sw=f[7*n+i],se=f[8*n+i];
  z[0]=(a+((e+b)+(w+c)))+((ne+nw)+(sw+se));
  z[1]=((e+(ne+se))-(w+(nw+sw)))/z[0];
  z[2]=((b+(ne+nw))-(c+(sw+se)))/z[0];
}
function openX(z,x,width) {
  const cross=0.5*(z[2]-z[4]);
  if (x===0) {
    const d=((z[0]+(z[2]+z[4]))+2*(z[3]+(z[6]+z[7])))/(1-0.04),j=d*0.04;
    z[1]=z[3]+(2/3)*j; z[5]=z[7]+((1/6)*j-cross); z[8]=z[6]+((1/6)*j+cross);
  } else if (x===width-1) {
    const j=((z[0]+(z[2]+z[4]))+2*(z[1]+(z[5]+z[8])))-1;
    z[3]=z[1]-(2/3)*j; z[6]=z[8]-((1/6)*j+cross); z[7]=z[5]+(cross-(1/6)*j);
  }
}
function cylinder() {
  const w=192,h=96,n=w*h,f=new Float64Array(9*n),p=new Float64Array(9*n),solid=new Uint8Array(n);
  const m=new Float64Array(3),z=new Float64Array(9);
  for (let i=0;i<n;i++) {
    const x=i%w+0.5-48,y=Math.trunc(i/w)+0.5-48;
    solid[i]=x*x+y*y<=144?1:0;
    if (!solid[i]) for (let q=0;q<9;q++) f[q*n+i]=eq(q,1,1-1.5*(0.04*0.04),0.04*cx[q]);
  }
  for (let step=0;step<300;step++) {
    for (let i=0;i<n;i++) if (!solid[i]) {
      moment(f,n,i,m);
      const d=m[0],u=m[1],v=m[2],b=1-1.5*(u*u+v*v);
      for (let q=0;q<9;q++) {
        const e=eq(q,d,b,u*cx[q]+v*cy[q]);
        p[q*n+i]=e+(1-1/0.62)*(f[q*n+i]-e);
      }
    }
    for (let y=0;y<h;y++) for (let x=0;x<w;x++) {
      const i=y*w+x;
      if (solid[i]) continue;
      for (let q=0;q<9;q++) {
        const yy=y-cy[q],xx=(x-cx[q]+w)%w,j=yy*w+xx;
        z[q]=yy<0||yy>=h||solid[j]?p[opp[q]*n+i]:p[q*n+j];
      }
      openX(z,x,w);
      for (let q=0;q<9;q++) f[q*n+i]=z[q];
    }
  }
  let energy=0;
  for (let i=0;i<n;i++) if (!solid[i]) {
    moment(f,n,i,m);
    energy+=(0.5*m[0])*(m[1]*m[1]+m[2]*m[2]);
  }
  return [energy,f,null,0];
}
const N=64,W=N+2,S=W*W;
function halo(a,p,u) {
  for (let y=1;y<=N;y++) {
    const i=y*W;
    a[i]=p?a[i+N]:u?0:-a[i+1]; a[i+N+1]=p?a[i+1]:u?0:-a[i+N];
    if (!p&&u) a[i+N]=0;
  }
  for (let x=0;x<W;x++) {
    const i=N*W+x;
    a[x]=p?a[i]:u?-a[W+x]:0; a[i+W]=p?a[W+x]:u?2-a[i]:-a[i-W];
    if (!p&&!u) a[i]=0;
  }
}
function predict(a,i,x,y,diff,adv) {
  const m=a[i],l=a[i-1],r=a[i+1],b=a[i-W],t=a[i+W];
  return m+(diff*(((l+r)+(b+t))-4*m)-adv*(x*(0.5*(r-l))+y*(0.5*(t-b))));
}
function flux(u,v,i) { return (u[i]-u[i-1])+(v[i]-v[i-W]); }
function sweep(p,rhs,periodic,kind,omega) {
  let r=0;
  for (let y=1;y<=N;y++) {
    const yl=y===1&&periodic?(N-1)*W:-W,yr=y===N&&periodic?(1-N)*W:W;
    const d=4-(!periodic&&(y===1||y===N));
    for (let x=kind===2?1:1+((kind+y+1)&1);x<=N;x+=kind===2?1:2) {
      const i=y*W+x,xl=x===1&&periodic?N-1:-1,xr=x===N&&periodic?1-N:1;
      const diag=d-(!periodic&&(x===1||x===N));
      const sum=(p[i+xl]+p[i+xr])+(p[i+yl]+p[i+yr]);
      if (kind!==2) p[i]+=omega*((sum-rhs[i])/diag-p[i]);
      else r=Math.max(r,Math.abs((sum-diag*p[i])-rhs[i]));
    }
  }
  return r;
}
function mac(periodic) {
  const h=periodic?1:1/N,dt=periodic?1:0.002,nu=periodic?0.07:0.01,adv=dt/h,diff=(nu/h)*adv;
  const omega=2/(1+Math.PI/N), k=2*Math.PI/N;
  const [u,v,p,a,b,rhs]=Array.from({length:6},()=>new Float64Array(S));
  if (periodic) for (let y=1;y<=N;y++) for (let x=1;x<=N;x++) {
    const i=y*W+x;
    u[i]=0.01*(Math.sin(k*x)*Math.cos(k*(y-0.5)));
    v[i]=-0.01*(Math.cos(k*(x-0.5))*Math.sin(k*y));
  }
  halo(u,periodic,true); halo(v,periodic,false);
  for (let step=0;step<150;step++) {
    for (let y=1;y<=N;y++) for (let x=1;x<=N;x++) {
      const i=y*W+x;
      if (periodic||x<N) a[i]=predict(u,i,u[i],0.25*((v[i]+v[i+1])+(v[i-W]+v[i-W+1])),diff,adv);
      if (periodic||y<N) b[i]=predict(v,i,0.25*((u[i]+u[i-1])+(u[i+W]+u[i+W-1])),v[i],diff,adv);
    }
    halo(a,periodic,true); halo(b,periodic,false);
    for (let y=1;y<=N;y++) for (let x=1;x<=N;x++) {const i=y*W+x;rhs[i]=flux(a,b,i);}
    for (let iter=0;sweep(p,rhs,periodic,2,omega)>=2.5e-9*h;iter+=8) {
      if (iter>=20000) throw new Error('Poisson budget');
      for (let k0=0;k0<8;k0++) {sweep(p,rhs,periodic,0,omega);sweep(p,rhs,periodic,1,omega);}
    }
    for (let y=1;y<=N;y++) for (let x=1;x<=N;x++) {
      const i=y*W+x;
      if (periodic||x<N) u[i]=a[i]-(p[i+(x===N?1-N:1)]-p[i]);
      if (periodic||y<N) v[i]=b[i]-(p[i+(y===N?(1-N)*W:W)]-p[i]);
    }
    halo(u,periodic,true); halo(v,periodic,false);
  }
  let e=0,r=0;
  for (let y=1;y<=N;y++) for (let x=1;x<=N;x++) {
    const i=y*W+x,xx=0.5*(u[i]+u[i-1]),yy=0.5*(v[i]+v[i-W]);
    e+=xx*xx+yy*yy; r=Math.max(r,Math.abs(flux(u,v,i)));
  }
  return [(0.5*h)*(h*e),u,v,r/h];
}
function quant(x) {
  if (!Number.isFinite(x)) throw new Error('nonfinite result');
  return Math.trunc(x*1e7+(x<0?-0.5:0.5));
}
function checksum(a) {
  let s=0,w=0;
  for (let i=0;i<a.length;i++) {s+=a[i];w+=a[i]*(1+i%101);}
  return `${quant(s/a.length)}:${quant(w/a.length)}`;
}
const work=process.argv[2];
if (!['cylinder','cavity','taylor'].includes(work)) process.exit(2);
const solve=work==='cylinder'?cylinder:()=>mac(work==='taylor');
solve();
const start=performance.now(), [energy,a,b,r]=solve(), ms=performance.now()-start;
console.log(`${ms} ${quant(energy)}:${checksum(a)}${b?':'+checksum(b):''} ${r}`);
