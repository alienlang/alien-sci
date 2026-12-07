/* Native V8 arm. Timing excludes fixture creation and one complete JIT warmup. */
'use strict';
const F = n => new Float64Array(n), I = n => new Int32Array(n);
function hash(i, salt) {
  let x = (Math.imul(i, 1664525) + Math.imul(salt, 1013904223)) >>> 0;
  x = Math.imul(x ^ (x >>> 16), 1664525);
  return (x ^ (x >>> 13)) >>> 0;
}
function data(n, p, kind) {
  const t = F(n), e = I(n), g = I(n), x = F(n*p);
  for (let i=0;i<n;++i) {
    t[i] = kind===2 ? 1+hash(i,7)%10000/1000 : 1+hash(i,1)%(kind===0?32768:6250);
    e[i] = +(hash(i,2)%5<3); g[i] = hash(i,3)%2;
    for (let j=0;j<p;++j) x[i*p+j] = (hash(i*p+j,4)%2048-1024)/1024;
  }
  return {n,p,t,e,g,x};
}
function order(t) {
  const n=t.length; let a=I(n), b=I(n);
  for(let i=0;i<n;++i) a[i]=i;
  for(let w=1;w<n;w*=2) {
    for(let k=0;k<n;k+=2*w) {
      const mid=Math.min(k+w,n),end=Math.min(k+2*w,n); let i=k,j=mid;
      for(let u=k;u<end;++u) b[u]=(i<mid&&(j===end||t[a[i]]<=t[a[j]]))?a[i++]:a[j++];
    }
    [a,b]=[b,a];
  }
  return a;
}
function tieEnd(d,o,i) { const t=d.t[o[i++]]; while(i<d.n&&d.t[o[i]]===t) ++i; return i; }
function tieStart(d,o,i) { const t=d.t[o[--i]]; while(i>0&&d.t[o[i-1]]===t) --i; return i; }
function curve(d) {
  const o=order(d.t); let sv=1,v=0,sum=0,nr=0;
  for(let i=0;i<d.n;) {
    const end=tieEnd(d,o,i); let k=i;
    while(k<end&&!d.e[o[k]]) ++k;
    nr+=+(k<end); i=end;
  }
  const table=F(nr*7); let row=0;
  for(let i=0;i<d.n;) {
    const j=tieEnd(d,o,i); let de=0;
    for(let k=i;k<j;++k) de+=d.e[o[k]];
    if(de) {
      const n=d.n-i,f=de/n; sv*=1-f; v=de===n?0:v+f/(n-de);
      let lo=sv,hi=sv;
      if(sv>0&&sv<1) { const ls=-Math.log(sv),z=Math.log(ls),w=1.959963984540054*Math.sqrt(v)/ls;
        lo=Math.exp(-Math.exp(z+w)); hi=Math.exp(-Math.exp(z-w)); }
      const k=7*row++;
      table[k]=d.t[o[i]]; table[k+1]=n; table[k+2]=de; table[k+3]=sv;
      table[k+4]=sv*sv*v; table[k+5]=lo; table[k+6]=hi;
    }
    i=j;
  }
  for(let i=0;i<row*7;i+=7) sum+=table[i+3]+table[i+4]+table[i+5]+table[i+6];
  return sum/nr;
}
// Regularized gamma Q(1/2,x). Series at the origin, continued fraction in the upper tail.
function chi1(stat) {
  const x=stat*0.5;
  if(x===0) return 1;
  const a=.5, pref=Math.exp(a*Math.log(x)-x-0.5723649429247001);
  if(x<a+1) {
    let s=1/a,u=s;
    for(let i=1;i<256;++i) { u*=x/(a+i); s+=u; if(Math.abs(u)<Math.abs(s)*2e-16) break; }
    return 1-pref*s;
  }
  let b=x+1-a,c=1e100,d=1/b,h=d;
  for(let i=1;i<256;++i) {
    const an=-i*(i-a); b+=2; d=an*d+b; c=b+an/c;
    if(Math.abs(d)<1e-100) d=1e-100; if(Math.abs(c)<1e-100) c=1e-100;
    d=1/d; const q=d*c; h*=q; if(Math.abs(q-1)<3e-16) break;
  }
  return pref*h;
}
function logrank(d) {
  const o=order(d.t); let r=0,u=0,v=0;
  for(let i=0;i<d.n;++i) r+=1-d.g[i];
  for(let i=0;i<d.n;) {
    const j=tieEnd(d,o,i); let de=0,d0=0,r0=0;
    for(let k=i;k<j;++k) { const z=o[k],a=1-d.g[z]; de+=d.e[z]; r0+=a; d0+=d.e[z]*a; }
    const n=d.n-i;
    if(de&&de<n) { const f=r/n; u+=d0-f*de; v+=(de*((n-de)/(n-1)))*(f*(1-f)); }
    r-=r0; i=j;
  }
  const stat=u*u/v; return stat+chi1(stat);
}
function step(b,g,h,p) {
  const l=F(p*p),u=F(p),v=F(p);
  for(let i=0;i<p;++i) for(let j=0;j<=i;++j) {
    let s=h[i*p+j]; for(let k=0;k<j;++k) s-=l[i*p+k]*l[j*p+k];
    if(i===j) { if(!(s>0)) throw Error('indefinite Hessian'); l[i*p+j]=Math.sqrt(s); }
    else l[i*p+j]=s/l[j*p+j];
  }
  for(let i=0;i<p;++i) { let z=g[i]; for(let j=0;j<i;++j) z-=l[i*p+j]*u[j]; u[i]=z/l[i*p+i]; }
  for(let i=p-1;i>=0;--i) { let z=u[i]; for(let j=i+1;j<p;++j) z-=l[j*p+i]*v[j]; v[i]=z/l[i*p+i]; b[i]+=v[i]; }
}
function dot(x,off,b,b0,p,s) { for(let j=0;j<p;++j) s+=x[off+j]*b[b0+j]; return s; }
function moment(a,x,off,p,w) {
  a[0]+=w;
  for(let i=0;i<p;++i) { const z=w*x[off+i]; a[1+i]+=z; for(let j=0;j<=i;++j) a[1+p+i*p+j]+=z*x[off+j]; }
}
function cox(d) {
  const o=order(d.t),p=d.p,lanes=1+p+p*p,eta=F(d.n),b=F(p),death=F(lanes);
  for(let it=0;it<10;++it) {
    const g=F(p),h=F(p*p),risk=F(lanes); let ll=0;
    for(let i=0;i<d.n;++i) eta[i]=dot(d.x,i*p,b,0,p,0);
    let shift=eta[o[d.n-1]];
    for(let end=d.n;end>0;) {
      const beg=tieStart(d,o,end); death.fill(0); let de=0,s=shift;
      for(let k=beg;k<end;++k) if(eta[o[k]]>s) s=eta[o[k]];
      if(s!==shift) { const w=Math.exp(shift-s); for(let j=0;j<lanes;++j) risk[j]*=w; shift=s; }
      for(let k=beg;k<end;++k) {
        const id=o[k],off=id*p; moment(d.e[id]?death:risk,d.x,off,p,Math.exp(eta[id]-s));
        if(d.e[id]) { ++de; ll+=eta[id]-s; for(let i=0;i<p;++i) g[i]+=d.x[off+i]; }
      }
      for(let k=0;k<de;++k) {
        const f=(de-k)/de,den=risk[0]+f*death[0]; ll-=Math.log(den);
        for(let i=0;i<p;++i) {
          const x=(risk[1+i]+f*death[1+i])/den; g[i]-=x;
          for(let j=0;j<=i;++j) { const ix=1+p+i*p+j;
            h[i*p+j]+=(risk[ix]+f*death[ix])/den-x*((risk[1+j]+f*death[1+j])/den); }
        }
      }
      for(let j=0;j<lanes;++j) risk[j]+=death[j];
      end=beg;
    }
    for(let j=0;j<p;++j) { ll-=.25*b[j]*b[j]; g[j]-=.5*b[j]; h[j*p+j]+=.5; }
    if(!Number.isFinite(ll)) throw Error('non-finite Cox likelihood'); step(b,g,h,p);
  }
  return sum(b,0);
}
function insert(f,k) { for(;k<f.length;k+=k&-k) ++f[k]; }
function count(f,k) { let a=0; for(;k;k&=k-1) a+=f[k]; return a; }
function concordance(d,s) {
  let o=order(s),k=0,y=0,a=0,later=0; const r=I(d.n);
  for(let i=0;i<d.n;++i) { if(!i||s[o[i]]!==s[o[i-1]]) ++k; r[o[i]]=k; }
  o=order(d.t); const f=I(k+1);
  for(let end=d.n;end>0;) {
    const beg=tieStart(d,o,end); let de=0;
    for(let j=beg;j<end;++j) if(!d.e[o[j]]) { insert(f,r[o[j]]); ++later; }
    for(let j=beg;j<end;++j) if(d.e[o[j]]) { const z=r[o[j]]; y+=count(f,z)+count(f,z-1); ++de; }
    a+=de*later; later+=de;
    for(let j=beg;j<end;++j) if(d.e[o[j]]) insert(f,r[o[j]]);
    end=beg;
  }
  return y/(2*a);
}
function sum(b,a) { for(let j=0;j<b.length;++j) a+=(j+1)*b[j]; return a; }
function aft(d) {
  const p=d.p,q=p+2,y=F(d.n),b=F(q); let v=0;
  for(let i=0;i<d.n;++i) { y[i]=Math.log(d.t[i]); b[0]+=y[i]; }
  b[0]/=d.n;
  for(let i=0;i<d.n;++i) { const w=y[i]-b[0]; v+=w*w; }
  b[0]+=.4; b[q-1]=Math.log(Math.max(.25,Math.sqrt(v/d.n)));
  for(let it=0;it<10;++it) {
    const g=F(q),h=F(q*q),r=Math.exp(-b[q-1]); let ll=0;
    for(let i=0;i<d.n;++i) {
      const off=i*p,z=(y[i]-dot(d.x,off,b,1,p,b[0]))*r,e=d.e[i],w=Math.exp(z),u=e-w,a=u-w*z;
      const mm=r*w*r,ml=-r*a,ss=-z*a;
      ll+=e*z-w-e*(b[q-1]+y[i]);
      for(let j=0;j<q;++j) {
        const xj=j===0?1:j===q-1?0:d.x[off+j-1];
        g[j]+=j===q-1?-z*u-e:-r*u*xj;
        for(let k=0;k<=j;++k) {
          const xk=k===0?1:k===q-1?0:d.x[off+k-1];
          h[j*q+k]+=j===q-1?(k===q-1?ss:ml*xk):k===q-1?ml*xj:mm*(xj*xk);
        }
      }
    }
    if(!Number.isFinite(ll)) throw Error('non-finite AFT likelihood'); step(b,g,h,q);
  }
  for(let i=0;i<d.n;++i) y[i]=-dot(d.x,i*p,b,1,p,b[0]);
  return sum(b,concordance(d,y));
}
function run(a,b,c) {
  const ns=process.hrtime.bigint,t=ns(),v=curve(a)+logrank(a),k=ns(),u=cox(b),x=ns(),z=aft(c),y=ns();
  if(![v,u,z].every(Number.isFinite)) throw Error('invalid result');
  return [k-t,x-k,y-x,Math.round(v*1e8),Math.round(u*1e8),Math.round(z*1e8)];
}
const a=data(200000,0,0),b=data(50000,12,1),c=data(50000,8,2);
run(a,b,c);
console.log(run(a,b,c).join(' '));
