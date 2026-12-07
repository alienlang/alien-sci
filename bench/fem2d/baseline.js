'use strict';
// Independent Node FEM: stable COO->CSR and Jacobi/SSOR PCG over typed buffers.
const Q = [
  [1/3,1/3,0.1125], [0.47014206410511509,0.47014206410511509,0.06619707639425309],
  [0.05971587178976982,0.47014206410511509,0.06619707639425309],
  [0.47014206410511509,0.05971587178976982,0.06619707639425309],
  [0.10128650732345634,0.10128650732345634,0.062969590272413576],
  [0.79742698535308732,0.10128650732345634,0.062969590272413576],
  [0.10128650732345634,0.79742698535308732,0.062969590272413576],
];
const T = [0.11270166537925831,0.5,0.88729833462074169], W = [5/18,4/9,5/18];

function counting(a, b, n, row) {
  const count = new Int32Array(n+1);
  for(let k=row;k<a.length;k+=3) count[a[k]+1]++;
  for(let i=0;i<n;i++) count[i+1]+=count[i];
  for(let k=0;k<a.length;k+=3) {
    const j=3*count[a[k+row]]++; b[j]=a[k]; b[j+1]=a[k+1]; b[j+2]=a[k+2];
  }
}

function compress(coo, fixed, rhs) {
  const n=rhs.length, tmp=new Float64Array(coo.length);
  counting(coo,tmp,n,1); counting(tmp,coo,n,0);
  const ptr=new Int32Array(n+1), col=new Int32Array(coo.length/3),
    diag=new Int32Array(n), val=new Float64Array(coo.length/3);
  let k=0,w=0;
  for(let i=0;i<n;i++) {
    diag[i]=-1;
    while(k<coo.length && coo[k]===i) {
      const j=coo[k+1]; let v=coo[k+2]; k+=3;
      while(k<coo.length && coo[k]===i && coo[k+1]===j) { v+=coo[k+2]; k+=3; }
      if(i===j) diag[i]=w;
      if(i===j || (!fixed[i]&&!fixed[j]&&v!==0)) { col[w]=j; val[w++]=fixed[i]?1:v; }
    }
    if(diag[i]<0 || !(val[diag[i]]>0)) throw new Error('invalid diagonal');
    if(fixed[i]) rhs[i]=0;
    ptr[i+1]=w;
  }
  return {ptr,col,diag,val,rhs};
}

function element(xy, ia, ib, ic, p2, elastic, a, b) {
  const ax=xy[2*ib]-xy[2*ia], ay=xy[2*ib+1]-xy[2*ia+1], bx=xy[2*ic]-xy[2*ia], by=xy[2*ic+1]-xy[2*ia+1];
  const det=ax*by-ay*bx;
  if(!(det>0)) throw new Error('nonpositive element');
  const gx=[(ay-by)/det,by/det,-ay/det], gy=[(bx-ax)/det,-bx/det,ax/det];
  a.fill(0); b.fill(0);
  if(elastic) {
    const e=1000, nu=0.3, d=e/((1+nu)*(1-nu)), mu=0.5*e/(1+nu), g=[gx,gy];
    for(let i=0;i<6;i++) for(let j=i;j<6;j++) {
      const p=i&1,q=j&1,s=i>>1,t=j>>1, u=g[p][s]*g[q][t], v=g[1-p][s]*g[1-q][t];
      a[6*i+j]=a[6*j+i]=0.5*det*((p===q?d:d*nu)*u+mu*v);
    }
  } else if(!p2) {
    let k=0;
    for(const [u,v,q] of Q) { const w=det*q; k+=w; b[0]+=w*(1-(u+v)); b[1]+=w*u; b[2]+=w*v; }
    for(let i=0;i<3;i++) for(let j=i;j<3;j++) a[3*i+j]=a[3*j+i]=k*(gx[i]*gx[j]+gy[i]*gy[j]);
  } else {
    const x=new Float64Array(6), y=new Float64Array(6), v=new Float64Array(6);
    for(const [r,s,q] of Q) {
      const w=det*q, l=[1-(r+s),r,s];
      for(let i=0;i<3;i++) {
        const j=(i+1)%3, z=4*l[i]-1;
        v[i]=l[i]*(2*l[i]-1); x[i]=z*gx[i]; y[i]=z*gy[i];
        v[i+3]=4*(l[i]*l[j]); x[i+3]=4*(l[j]*gx[i]+l[i]*gx[j]); y[i+3]=4*(l[j]*gy[i]+l[i]*gy[j]);
      }
      for(let i=0;i<6;i++) {
        b[i]+=w*v[i];
        for(let j=i;j<6;j++) { a[6*i+j]+=w*(x[i]*x[j]+y[i]*y[j]); a[6*j+i]=a[6*i+j]; }
      }
    }
  }
}

function assemble(work) {
  const p2=work==='p2', elastic=work==='elastic', nx=p2||elastic?64:128, ny=elastic?32:nx;
  const x1=elastic?4:1,y0=elastic?-0.5:0,y1=elastic?0.5:1;
  const n0=(nx+1)*(ny+1), nodes=p2?(2*nx+1)*(2*ny+1):n0, ne=2*nx*ny, width=p2?6:3, d=elastic?2:1;
  const w=width*d, ew=d*(p2?3:2), n=nodes*d;
  const xy=new Float64Array(2*nodes), tri=new Int32Array(ne*width), seen=new Int32Array(3*n0);
  for(let j=0;j<=ny;j++) for(let i=0;i<=nx;i++) {
    const k=2*(j*(nx+1)+i); xy[k]=i/nx*x1; xy[k+1]=j/ny+y0;
  }
  let next=n0;
  for(let j=0,e=0;j<ny;j++) for(let i=0;i<nx;i++) {
    const a=j*(nx+1)+i,c=a+nx+1;
    for(const ids of [[a,a+1,c+1],[a,c+1,c]]) {
      for(let q=0;q<3;q++) {
        const u=ids[q],v=ids[(q+1)%3]; tri[e*width+q]=u;
        if(p2) {
          const lo=Math.min(u,v), delta=Math.abs(u-v), pos=lo+n0*(delta===1?0:delta===nx+1?1:2);
          if(seen[pos]===0) {
            seen[pos]=next; xy[2*next]=0.5*(xy[2*u]+xy[2*v]); xy[2*next+1]=0.5*(xy[2*u+1]+xy[2*v+1]); next++;
          }
          tri[e*width+3+q]=seen[pos];
        }
      }
      e++;
    }
  }
  if(next!==nodes) throw new Error('midpoint count mismatch');
  const total=ne*w*w+2*(nx+ny)*ew*ew, coo=new Float64Array(3*total), rhs=new Float64Array(n), fixed=new Uint8Array(n);
  for(let i=0;i<nodes;i++) for(let c=0;c<d;c++) fixed[i*d+c]=xy[2*i]===0||(!elastic&&(xy[2*i]===x1||xy[2*i+1]===y0||xy[2*i+1]===y1));
  const local=new Float64Array(36), load=new Float64Array(6), id=new Int32Array(w);
  let k=0;
  for(let e=0;e<ne;e++) {
    const z=e*width;
    element(xy,tri[z],tri[z+1],tri[z+2],p2,elastic,local,load);
    for(let i=0;i<w;i++) id[i]=d*tri[z+Math.floor(i/d)]+i%d;
    for(let i=0;i<w;i++) {
      rhs[id[i]]+=load[i];
      for(let j=0;j<w;j++) { coo[k++]=id[i]; coo[k++]=id[j]; coo[k++]=local[w*i+j]; }
    }
  }
  for(let e=0;e<ne;e++) for(let q=0;q<3;q++) {
    const u=tri[e*width+q],v=tri[e*width+(q+1)%3],x=xy[2*u],y=xy[2*u+1],vx=xy[2*v],vy=xy[2*v+1];
    if(!((x===vx&&(x===0||x===x1))||(y===vy&&(y===y0||y===y1)))) continue;
    for(let i=0;i<ew;i++) { const j=Math.floor(i/d); id[i]=d*(j===0?u:j===1?v:tri[e*width+3+q])+i%d; }
    for(let i=0;i<ew;i++) for(let j=0;j<ew;j++) { coo[k++]=id[i];coo[k++]=id[j];coo[k++]=0; }
    if(elastic && x===x1 && vx===x1) for(let j=0;j<3;j++) {
      const yy=y+T[j]*(vy-y), w=Math.abs(vy-y)*W[j], h=-6*(0.25-yy*yy);
      rhs[id[1]]+=w*(h*(1-T[j])); rhs[id[3]]+=w*(h*T[j]);
    }
  }
  if(k!==coo.length) throw new Error('COO size mismatch');
  return compress(coo,fixed,rhs);
}

function dot(a,b) { let s=0; for(let i=0;i<a.length;i++) s+=a[i]*b[i]; return s; }
function mul({ptr,col,val},x,q) {
  for(let i=0;i<q.length;i++) { let s=0; for(let k=ptr[i];k<ptr[i+1];k++) s+=val[k]*x[col[k]]; q[i]=s; }
}
function pre({ptr,col,diag,val},r,z,ssor) {
  for(let i=0;i<r.length;i++) {
    let s=r[i]; if(ssor) for(let k=ptr[i];k<diag[i];k++) s-=val[k]*z[col[k]];
    z[i]=s/val[diag[i]];
  }
  if(ssor) for(let i=r.length-1;i>=0;i--) {
    const d=val[diag[i]]; let s=d*z[i]; for(let k=ptr[i+1]-1;k>diag[i];k--) s-=val[k]*z[col[k]];
    z[i]=s/d;
  }
}
function solve(work) {
  const a=assemble(work), n=a.rhs.length, ssor=work==='p1';
  const x=new Float64Array(n), r=a.rhs.slice(), p=new Float64Array(n), q=new Float64Array(n), z=new Float64Array(n);
  const nb=Math.sqrt(dot(r,r)); pre(a,r,p,ssor); let rz=dot(r,p);
  for(let it=0;it<10000;it++) {
    mul(a,p,q); const alpha=rz/dot(p,q);
    for(let i=0;i<n;i++) { x[i]+=alpha*p[i]; r[i]-=alpha*q[i]; }
    if(Math.sqrt(dot(r,r))/nb<=1e-10) {
      mul(a,x,q); for(let i=0;i<n;i++) r[i]=a.rhs[i]-q[i];
      const rel=Math.sqrt(dot(r,r))/nb;
      if(rel<=1e-10) return [x,rel];
      pre(a,r,p,ssor); rz=dot(r,p); continue;
    }
    pre(a,r,z,ssor); const next=dot(r,z),beta=next/rz;
    for(let i=0;i<n;i++) p[i]=z[i]+beta*p[i];
    rz=next;
  }
  throw new Error('PCG did not converge');
}
const work=process.argv[2];
if(!['p1','p2','elastic'].includes(work)) throw new Error('unknown workload');
solve(work); solve(work);
const start=process.hrtime.bigint(), [x,rel]=solve(work), ms=Number(process.hrtime.bigint()-start)*1e-6;
let a=0,b=0,c=0;
for(let i=0;i<x.length;i++) { const v=x[i]; a+=v; b+=v*(1+i%101); c+=v*v; }
const q=s=>{ const t=1e7*s/x.length; return Math.trunc(t+(t<0?-0.5:0.5)); };
console.log(`${ms} ${q(a)}:${q(b)}:${q(c)} ${rel}`);
