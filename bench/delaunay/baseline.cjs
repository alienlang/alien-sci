// The runner assembles this suffix with the geo benchmark's radial sweep.
const nanos = () => process.hrtime.bigint();
function cloud32(n, seed) {
  const p = new Float64Array(2*n);
  for (let i = 0; i < p.length; i++) { seed = (Math.imul(seed,1664525)+1013904223)>>>0; p[i]=seed/4294967296; }
  return p;
}
const after = e => e%3 === 2 ? e-2 : e+1;
const quant = a => Math.floor(a*1e12+0.5);
function fingerprint(f,e) {
  const x=f[e],y=f[e+1],z=f[e+2],a=Math.min(x,y,z),c=Math.max(x,y,z);
  return (Math.imul(a,2654435761)+Math.imul(x+y+z-a-c,2246822519)+Math.imul(c,3266489917))>>>0;
}
function locate(p,f,h,q,ids) {
  let start=0;
  for (let i=0;i<ids.length;i++) {
    const x=q[2*i],y=q[2*i+1];let e=start,left=f.length/3;
    while (e>=0) {
      if (left--===0) throw Error('cycle');
      let side=-1;
      for(let j=e;j<e+3;j++) {
        const a=2*f[j],b=2*f[after(j)];
        if ((p[a]-x)*(p[b+1]-y)-(p[a+1]-y)*(p[b]-x)<0) {side=j;break;}
      }
      if (side<0) break;
      e=h[side];if(e>=0)e-=e%3;
    }
    ids[i]=e;if(e>=0)start=e;
  }
}
function clip(p,q,n,x,y) {
  const k=0.5*(x*x+y*y);let ax=p[2*n-2],ay=p[2*n-1],s=ax*x+ay*y-k,j=0;
  for(let i=0;i<2*n;i+=2) {
    const bx=p[i],by=p[i+1],t=bx*x+by*y-k;
    if ((s>0)!==(t>0)) {const u=s/(s-t);q[j++]=ax+u*(bx-ax);q[j++]=ay+u*(by-ay);}
    if(t<=0){q[j++]=bx;q[j++]=by;}
    ax=bx;ay=by;s=t;
  }
  if(j<6) throw Error('empty cell');
  return j/2;
}
const quad=(a,b)=>(a*a+a*b)+b*b;
function lloydPass(p) {
  const [f,h]=delaunayMesh(p),n=p.length/2;
  const head=new Int32Array(n).fill(-1), next=new Int32Array(2*f.length), other=new Int32Array(2*f.length);
  for(let i=0;i<f.length;i++) if(h[i]<i) {
    const a=f[i],b=f[after(i)],j=2*i;
    other[j]=b;next[j]=head[a];head[a]=j;
    other[j+1]=a;next[j+1]=head[b];head[b]=j+1;
  }
  let a=new Float64Array(2*(n+4)),b=new Float64Array(2*(n+4)),area=0,energy=0;
  const out=new Float64Array(p.length);
  for(let i=0;i<n;i++) {
    const x=p[2*i],y=p[2*i+1];let k=4;
    a[0]=-x;a[1]=-y;a[2]=1-x;a[3]=-y;a[4]=1-x;a[5]=1-y;a[6]=-x;a[7]=1-y;
    for(let j=head[i];j>=0;j=next[j]) {
      const u=2*other[j];k=clip(a,b,k,p[u]-x,p[u+1]-y);const tmp=a;a=b;b=tmp;
    }
    let ax=a[2*k-2],ay=a[2*k-1],z=0,mx=0,my=0,en=0;
    for(let j=0;j<2*k;j+=2) {const u=a[j],v=a[j+1],d=ax*v-ay*u;z+=d;mx+=d*(ax+u);my+=d*(ay+v);en+=d*(quad(ax,u)+quad(ay,v));ax=u;ay=v;}
    area+=z/2;energy+=en/12;out[2*i]=x+mx/(3*z);out[2*i+1]=y+my/(3*z);
  }
  return [out,area,energy];
}
function benchmark() {
  const n=50000,v=2000,p=cloud32(n,1207),q=cloud32(n,7769),ids=new Int32Array(n);
  let t=nanos();const [f,h]=delaunayMesh(p),a=nanos()-t;
  let tri=0;for(let i=0;i<f.length;i+=3)tri=(tri+fingerprint(f,i))>>>0;
  t=nanos();locate(p,f,h,q,ids);const b=nanos()-t;
  let hash=2166136261;for(const i of ids)hash=Math.imul(hash^(i<0?0:fingerprint(f,i)),16777619)>>>0;
  let state=[cloud32(v,9347),0,Infinity];t=nanos();
  for(let i=0;i<=10;i++){const next=lloydPass(state[0]);if(!(next[2]<state[2]))throw Error('Lloyd energy');state=next;}
  const c=nanos()-t;
  return `${a} ${b} ${c} ${f.length/3}:${tri} ${n}:${hash} ${v}:${quant(state[1])}:${quant(state[2])}`;
}
// Warm the same workload and keep only the following in-process sample.
benchmark();
console.log(benchmark());
