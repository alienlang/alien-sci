'use strict';
/* Standalone V8 reference. Interleaved timing is handled in run.aln. */
const P=(x,y,z)=>[x,y,z], add=(a,b)=>P(a[0]+b[0],a[1]+b[1],a[2]+b[2]),
  sub=(a,b)=>P(a[0]-b[0],a[1]-b[1],a[2]-b[2]), mul=(a,s)=>P(a[0]*s,a[1]*s,a[2]*s),
  dot=(a,b)=>(a[0]*b[0]+a[1]*b[1])+a[2]*b[2], norm=a=>Math.sqrt(dot(a,a)),
  cross=(a,b)=>P(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]);

function sign(a,b,c,d){
  const u=sub(b,a),v=sub(c,a),w=sub(d,a),s=dot(cross(u,v),w);
  if(Math.abs(s)>1e-12)return Math.sign(s);
  const [x,y,z]=u.map(t=>BigInt(t*8388608)),[q,r,h]=v.map(t=>BigInt(t*8388608)),[X,Y,Z]=w.map(t=>BigInt(t*8388608));
  const k=(y*h-z*r)*X+(z*q-x*h)*Y+(x*r-y*q)*Z;return k>0n?1:k<0n?-1:0;
}
function hull(ps){
  const face=(a,b,c,d)=>sign(ps[a],ps[b],ps[c],ps[d])>0?[b,a,c]:[a,b,c];
  let fs=[face(0,1,2,3),face(0,3,1,2),face(0,2,3,1),face(1,3,2,0)];
  for(let i=4;i<ps.length;i++){
    let rim=null;
    for(let j=0;j<fs.length;j++){
      const [a,b,c]=fs[j];
      if(sign(ps[a],ps[b],ps[c],ps[i])>0){
        if(rim===null)rim=new Map();
        for(const [u,v] of [[a,b],[b,c],[c,a]])rim.set(u*32768+v,[u,v]);
        fs[j]=null;
      }
    }
    if(rim!==null){
      fs=fs.filter(x=>x!==null);
      for(const [u,v] of rim.values())if(!rim.has(v*32768+u))fs.push([u,v,i]);
    }
  }
  return compact(ps,fs);
}
function compact(ps,fs){
  const ids=new Map(),out=[];
  const tris=fs.map(f=>f.map(v=>{if(!ids.has(v)){ids.set(v,out.length);out.push(ps[v]);}return ids.get(v);}));
  return [out,tris];
}
const N=65, PL=N*N, NN=PL*N, oa=[0,1,N+1,N,PL,PL+1,PL+N+1,PL+N];
const ca=[0,1,2,3,4,5,6,7,0,1,2,3],cb=[1,2,3,0,5,6,7,4,4,5,6,7];
const fc=[[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]];
const fe=[[3,2,1,0],[4,5,6,7],[0,9,4,8],[11,6,10,2],[8,7,11,3],[1,10,5,9]];
const fm=[5,33,9,17,6,34,10,18,20,36,40,24];
function point(i){return P(-1.403+(1.397+1.403)/64*(i%N),-1.391+(1.409+1.391)/64*(Math.floor(i/N)%N),-1.407+(1.393+1.407)/64*Math.floor(i/PL));}
function field(v){
  const [x,y,z]=[Math.abs(v[0])-1,Math.abs(v[1])-.45,Math.abs(v[2])-1];
  return Math.max(norm(P(Math.max(0,x),Math.max(0,y),Math.max(0,z)))+Math.min(0,Math.max(x,y,z)),.65-norm(v));
}
function contours(s,next){
  next.fill(-1);
  const arc=(i,j,enter)=>{if(enter)next[i]=j;else next[j]=i;};
  for(let f=0;f<6;f++){
    const c=fc[f],e=fe[f],a=s[c[0]]<0,b=s[c[1]]<0,d=s[c[2]]<0,h=s[c[3]]<0;
    if(a===d&&b===h&&a!==b){
      if(s[c[0]]*s[c[2]]>=s[c[1]]*s[c[3]]){arc(e[0],e[1],!a);arc(e[2],e[3],!d);}
      else{arc(e[3],e[0],!h);arc(e[1],e[2],!b);}
    }else{
      let start=-1,end=-1;
      for(let j=0;j<4;j++){
        const x=s[c[j]]<0,y=s[c[(j+1)&3]]<0;
        if(!x&&y)start=e[j];if(x&&!y)end=e[j];
      }
      if(start>=0)next[start]=end;
    }
  }
}
function fan(ps,fs,path,vs){
  const n=vs.length;
  for(let r=0;r<n;r++){
    let safe=true;
    for(let j=2;j<n-1;j++)if(fm[path[r]]&fm[path[(r+j)%n]])safe=false;
    if(safe){for(let j=1;j<n-1;j++)fs.push([vs[r],vs[(r+j)%n],vs[(r+j+1)%n]]);return;}
  }
  const c=ps.length;ps.push(mul(vs.reduce((p,v)=>add(p,ps[v]),P(0,0,0)),1/n));
  for(let j=0;j<n;j++)fs.push([c,vs[j],vs[(j+1)%n]]);
}
function cubes(){
  const s=new Float64Array(NN), ids=new Int32Array(NN*3).fill(-1),ps=[],fs=[];
  for(let i=0;i<NN;i++)s[i]=field(point(i));
  const weld=(a,b)=>{
    if(a>b)[a,b]=[b,a];
    const k=3*a+(b-a===1?0:b-a===N?1:2);
    if(ids[k]===-1){const u=point(a),v=point(b),x=Math.abs(s[a]);ids[k]=ps.length;ps.push(add(u,mul(sub(v,u),x/(x+Math.abs(s[b])))));}
    return ids[k];
  };
  const v=new Float64Array(8),next=new Int32Array(12);
  for(let z=0;z<64;z++)for(let y=0;y<64;y++)for(let x=0;x<64;x++){
    const i=z*PL+y*N+x;let mask=0;
    for(let j=0;j<8;j++){v[j]=s[i+oa[j]];mask|=(v[j]<0)<<j;}
    if(mask===0||mask===255)continue;
    contours(v,next);
    for(let j=0;j<12;j++)if(next[j]>=0){
      const path=[],vs=[];let k=j;
      do{path.push(k);vs.push(weld(i+oa[ca[k]],i+oa[cb[k]]));const l=next[k];next[k]=-1;k=l;}while(k!==j);
      fan(ps,fs,path,vs);
    }
  }
  return [ps,fs];
}

function sphere(){
  const t=(1+Math.sqrt(5))/2,a=1/Math.sqrt(1+t*t),b=t*a;
  const ps=[[-a,b,0],[a,b,0],[-a,-b,0],[a,-b,0],[0,-a,b],[0,a,b],[0,-a,-b],[0,a,-b],[b,0,-a],[b,0,a],[-b,0,-a],[-b,0,a]];
  let fs=[[0,11,5],[0,5,1],[0,1,7],[0,7,10],[0,10,11],[1,5,9],[5,11,4],[11,10,2],[10,7,6],[7,1,8],[3,9,4],[3,4,2],[3,2,6],[3,6,8],[3,8,9],[4,9,5],[2,4,11],[6,2,10],[8,6,7],[9,8,1]];
  for(let j=0;j<4;j++){
    const ids=new Map(), out=[];
    const mid=(a,b)=>{const k=Math.min(a,b)*4096+Math.max(a,b);if(!ids.has(k)){const v=add(ps[a],ps[b]);ids.set(k,ps.length);ps.push(mul(v,1/norm(v)));}return ids.get(k);};
    for(const [a,b,c] of fs){const u=mid(a,b),v=mid(b,c),w=mid(c,a);out.push([a,u,w],[b,v,u],[c,w,v],[u,v,w]);}
    fs=out;
  }
  return [ps,fs];
}
function plane(a,b,c){
  const n=cross(sub(b,a),sub(c,a)),[x,y,z]=mul(n,1/norm(n)),w=-dot(P(x,y,z),a);
  return [x*x,x*y,x*z,x*w,y*y,y*z,y*w,z*z,z*w,w*w];
}
function cost(t,[x,y,z]){
  const u=x*(t[0]*x+2*(t[3]+(t[1]*y+t[2]*z))),v=y*(t[4]*y+2*(t[6]+t[5]*z)),w=z*(t[7]*z+2*t[8]);
  return Math.max(0,(u+v)+(w+t[9]));
}
function optimum(t){
  const [a,b,c,g,d,e,h,f,i]=t,u=P(d*f-e*e,c*e-b*f,b*e-c*d),v=P(u[1],a*f-c*c,b*c-a*e),w=P(u[2],v[2],a*d-b*b),rhs=P(g,h,i);
  const s=dot(P(a,b,c),u),tr=(a+d)+f;
  return s>1e-13*((tr*tr)*tr)?mul(P(dot(u,rhs),dot(v,rhs),dot(w,rhs)),-1/s):null;
}
function line(q,a,b){
  const m=mul(add(a,b),.5),x=cost(q,a),y=cost(q,b),z=cost(q,m),d=2*((x+y)-2*z);
  return d<=0?(z<=Math.min(x,y)?m:x<y?a:b):add(a,mul(sub(b,a),Math.min(1,Math.max(0,(4*z-(3*x+y))/(-2*d)))));
}
function upright(p,ps,ring,u,v){
  for(const [a,b] of ring[u])if(a!==v&&b!==v){
    const n=cross(sub(ps[a],ps[u]),sub(ps[b],ps[u])),m=cross(sub(ps[a],p),sub(ps[b],p));
    if(!(dot(n,m)>1e-12*dot(n,n)))return false;
  }
  return true;
}
function qem([ps,fs]){
  const q=ps.map(()=>new Float64Array(10));
  for(const f of fs){const t=plane(ps[f[0]],ps[f[1]],ps[f[2]]);for(const u of f)for(let k=0;k<10;k++)q[u][k]+=t[k];}
  while(fs.length>512){
    const ring=ps.map(()=>[]), neighbors=ps.map(()=>new Set());
    for(const [a,b,c] of fs){ring[a].push([b,c]);ring[b].push([c,a]);ring[c].push([a,b]);neighbors[a].add(b);neighbors[b].add(c);neighbors[c].add(a);}
    const cand=[];
    for(let a=0;a<ps.length;a++)for(const b of neighbors[a])if(a<b){
      let shared=0;for(const v of neighbors[a])if(neighbors[b].has(v))shared++;
      if(shared!==2)continue;
      const t=q[a].map((x,i)=>x+q[b][i]),x=ps[a],y=ps[b];let best=Infinity,where=x;
      for(const p of [optimum(t),line(t,x,y),y,x])if(p!==null){const c=cost(t,p);if(c<best&&upright(p,ps,ring,a,b)&&upright(p,ps,ring,b,a)){best=c;where=p;}}
      if(Number.isFinite(best))cand.push([best,a,b,where,t]);
    }
    cand.sort((a,b)=>a[0]-b[0]);
    const blocked=new Uint8Array(ps.length), remap=new Int32Array(ps.length).fill(-1);let count=0,need=(fs.length-512)/2;
    for(const [,a,b,p,t] of cand){
      if(blocked[a]||blocked[b])continue;
      remap[b]=a;ps[a]=p;q[a]=t;
      for(const v of neighbors[a])blocked[v]=1;
      for(const v of neighbors[b])blocked[v]=1;
      if(++count===need)break;
    }
    if(count===0)throw Error('no valid edge');
    const out=[];
    for(const f of fs){const [a,b,c]=f.map(i=>remap[i]<0?i:remap[i]);if(a!==b&&b!==c&&a!==c)out.push([a,b,c]);}
    if(out.length!==fs.length-2*count)throw Error('edge-link invariant');
    fs=out;
  }
  return compact(ps,fs);
}
function metrics([ps,fs],scale){
  const o=ps[0];let v=0;
  for(const [a,b,c] of fs)v+=dot(sub(ps[a],o),cross(sub(ps[b],o),sub(ps[c],o)));
  return `${ps.length}:${fs.length}:${Math.floor(v/6*scale+.5)}`;
}
let seed=1703019;
const axis=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)/8388608-1;};
const cloud=Array.from({length:20000},()=>P(axis(),axis(),axis())),ico=sphere();
const ns=process.hrtime.bigint;
const t0=ns(),a=hull(cloud),t1=ns(),b=cubes(),t2=ns(),c=qem(ico),t3=ns();
console.log(`${t1-t0} ${t2-t1} ${t3-t2} ${metrics(a,1000000)} ${metrics(b,1000)} ${metrics(c,10)}`);
