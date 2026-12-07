// Exact orthogonal specialization of the interval, slab and caliper sweeps.
'use strict';
const cmp = (a,b) => a[0]-b[0] || a[1]-b[1];
const key = a => `${a[0]},${a[1]}`;
const turn = (a,b,c) => (b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0]);
const heading = (a,b) => b[0]>a[0] ? 0 : b[0]<a[0] ? 2 : b[1]<a[1] ? 1 : 3;
const plus = (a,b) => [a[0]+b[0], a[1]+b[1]];
const eachEdge = (ring,f) => { for (let i=0; i<ring.length; ++i) f(ring[i],ring[(i+1)%ring.length],i); };

function gear(n, seed, dx=0, dy=0) {
  const ring=[];
  for (let side=0;side<4;++side) {
    const points=[[-80,-80]];
    for (let i=0;i<n-(side===3);++i) {
      const x=-68+18*i,z=x+7+(seed+side+i)%5,y=-83-(seed+side*3+i*5)%13;
      points.push([x,-80],[x,y],[z,y],[z,-80]);
    }
    for(const [x,y] of points) ring.push(plus([[x,y],[-y,x],[-x,-y],[y,-x]][side],[dx,dy]));
  }
  return ring;
}
const hole = (x,y,n) => [[x,y],[x,y+n],[x+n,y+n],[x+n,y]];

function edges(poly, group) {
  const out=[];
  for(const ring of poly) eachEdge(ring,(a,b)=>{
    const o=cmp(a,b);
    if(o!==0) out.push(o<0 ? [a,b,1,group] : [b,a,-1,group]);
  });
  return out;
}

function split(e,f,xs,ys) {
  const [a,b]=e,[c,d]=f,k=+(a[0]===b[0]),h=+(c[0]===d[0]);
  if(k===h) {
    if(a[1-k]===c[1-k]) {
      for(const p of [c,d]) if(cmp(a,p)<0 && cmp(p,b)<0) xs.push(p);
      for(const p of [a,b]) if(cmp(c,p)<0 && cmp(p,d)<0) ys.push(p);
    }
  } else {
    const z=k ? [a[0],c[1]] : [c[0],a[1]];
    const u=cmp(a,z),v=cmp(z,b),w=cmp(c,z),s=cmp(z,d);
    if(u<=0 && v<=0 && w<=0 && s<=0) {
      if(u<0 && v<0) xs.push(z);
      if(w<0 && s<0) ys.push(z);
    }
  }
}
const filled = (op,a,b) => op===0 ? !!(a||b) : op===1 ? !!(a&&b) : !!(a&&!b);

function boundary(atoms, es, op) {
  const out=[];
  let prev=null;
  atoms.sort((a,b)=>cmp(a[0],b[0])||cmp(a[1],b[1]));
  for(const e of atoms) {
    const [a,b]=e;
    if(prev && !cmp(a,prev[0]) && !cmp(b,prev[1])) continue;
    prev=e;
    const k=+(a[0]===b[0]),u=a[k]+b[k],v=a[1-k]+b[1-k];
    const w=[0,0],jump=[0,0];
    for(const [c,d,s,g] of es) if(2*c[k]<=u && u<2*d[k]) {
      const t=2*c[1-k];
      if(t===v) jump[g]+=s;
      else if((t<v)!==!!k) w[g]+=s;
    }
    const r=filled(op,w[0],w[1]),l=filled(op,w[0]+jump[0],w[1]+jump[1]);
    if(l!==r) out.push(l ? [a,b] : [b,a]);
  }
  return out;
}

function link(bs) {
  const graph=new Map(),out=[],seen=new Uint8Array(bs.length);
  bs.forEach(([a],i)=>{const k=key(a); if(!graph.has(k)) graph.set(k,[]); graph.get(k).push(i);});
  for(let i=0;i<bs.length;++i) {
    if(seen[i]) continue;
    const cycle=[];
    let j=i;
    while(!seen[j]) {
      seen[j]=1;
      const [a,b]=bs[j];
      cycle.push(a);
      const back=heading(b,a);
      let best=4;
      for(const s of graph.get(key(b))) {
        const k=(heading(b,bs[s][1])-back+4)%4;
        if(k<best) {best=k; j=s;}
      }
    }
    if(j!==i) throw new Error('broken ring');
    out.push(cycle.filter((p,k)=>turn(cycle[(k+cycle.length-1)%cycle.length],p,cycle[(k+1)%cycle.length])));
  }
  return out;
}

function overlay(p,q,op) {
  const es=edges(p,0).concat(edges(q,1)).sort((a,b)=>cmp(a[0],b[0])||cmp(a[1],b[1]));
  const cuts=es.map(([a,b])=>[a,b]);
  let active=[];
  for(let i=0;i<es.length;++i) {
    active=active.filter(j=>es[j][1][0]>=es[i][0][0]);
    for(const j of active) split(es[i],es[j],cuts[i],cuts[j]);
    active.push(i);
  }
  const ps=[];
  for(const list of cuts) {
    list.sort(cmp);
    for(let i=1;i<list.length;++i) if(cmp(list[i-1],list[i])) ps.push([list[i-1],list[i]]);
  }
  return link(boundary(ps,es,op));
}

function area2(p) {
  let a=0;
  for(const r of p) eachEdge(r,([x,y],[u,v])=>{a+=x*v-y*u;});
  return a;
}

function tri(p) {
  const es=edges(overlay(p,[],0),0),xs=[...new Set(es.flatMap(([a,b])=>[a[0],b[0]]))].sort((a,b)=>a-b),out=[];
  for(let i=1;i<xs.length;++i) {
    const a=xs[i-1],b=xs[i],m=a+b;
    const ys=es.filter(([c,d])=>2*c[0]<m && m<2*d[0]).map(([c])=>c[1]).sort((a,b)=>a-b);
    for(let j=0;j<ys.length;j+=2) {
      const c=ys[j],d=ys[j+1];
      out.push([[a,c],[b,c],[b,d]],[[a,c],[b,d],[a,d]]);
    }
  }
  return out;
}

function buffer(p,d) {
  p=overlay(p,[],0);
  const patches=[];
  for(const r of p) {
    const shifts=[];
    eachEdge(r,(a,b)=>shifts.push([[0,-d],[-d,0],[0,d],[d,0]][heading(a,b)]));
    eachEdge(r,(a,b,i)=>{
      const u=shifts[i],v=shifts[(i+1)%r.length],a0=plus(a,u),b0=plus(b,u);
      patches.push(d>0 ? [a,a0,b0,b] : [a,b,b0,a0]);
      if(d*(u[0]*v[1]-u[1]*v[0])>0) {
        const c=plus(b0,v),z=plus(b,v);
        patches.push(d>0 ? [b,b0,c,z] : [z,c,b0,b]);
      }
    });
  }
  return overlay(p,patches,d>0 ? 0 : 2);
}

function chain(ps) {
  const out=[];
  for(const p of ps) {
    if(out.length && !cmp(p,out.at(-1))) continue;
    while(out.length>=2 && turn(out.at(-2),out.at(-1),p)<=0) out.pop();
    out.push(p);
  }
  out.pop();
  return out;
}

function box(p) {
  const ps=p.flat().sort(cmp),h=chain(ps).concat(chain(ps.reverse())),n=h.length,pos=[0,0,0];
  let bn=0,bd=1;
  eachEdge(h,(a,b,i)=>{
    const x=b[0]-a[0],y=b[1]-a[1],values=[];
    for(const [j,[u,v]] of [[-x,-y],[x,y],[-y,x]].entries()) {
      const dot=k=>u*h[k][0]+v*h[k][1];
      let k=pos[j];
      if(i===0) for(let s=0;s<n;++s) if(dot(s)>dot(k)) k=s;
      while(dot((k+1)%n)>=dot(k)) k=(k+1)%n;
      pos[j]=k;
      values.push(dot(k));
    }
    const num=(values[0]+values[1])*(values[2]+y*a[0]-x*a[1]),den=x*x+y*y;
    if(i===0 || num*bd<bn*den) {bn=num; bd=den;}
  });
  return Math.floor((1000*bn+Math.floor(bd/2))/bd);
}

function measure() {
  const t0=process.hrtime.bigint();
  let a=0,b=0,c=0;
  for(let i=0;i<50;++i) {
    const p=[gear(4,i)],q=[gear(4,i+31,10+i%15,i%19-7)];
    a+=area2(overlay(p,q,0))+17*area2(overlay(p,q,1))+31*area2(overlay(p,q,2));
  }
  const t1=process.hrtime.bigint();
  for(let i=0;i<200;++i) {
    const n=9+i%6,v=tri([gear(7,i),hole(-44,-37,n),hole(-44,23,n),hole(29,-37,n),hole(29,23,n)]);
    b+=area2(v)+251*v.length;
  }
  const t2=process.hrtime.bigint();
  for(let i=0;i<200;++i) {
    const v=buffer([gear(4,i)],i%2 ? -1 : 1);
    c+=area2(v)+101*box(v);
  }
  return [t1-t0,t2-t1,process.hrtime.bigint()-t2,a,b,c].join(' ');
}
measure(); // Warm V8 using the same workload before measurement.
console.log(measure());
