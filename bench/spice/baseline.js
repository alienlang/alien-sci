// Independent dense MNA reference using V8 Float64Arrays.
'use strict';
const tau = 2 * Math.PI;
const fold = (h, x) => (Math.imul(h, 65599) + Math.sign(x) * Math.round(Math.abs(x) * 1e7)) & 0x7fffffff;
class System {
  constructor(n) { this.n = n; this.s = n + 1; this.a = new Float64Array(n * this.s); }
  put(r,c,v) { this.a[r*this.s+c] += v; }
  coef(r,c,v) { if (r && c) this.put(r,c,v); }
  rhs(r,v) { if (r) this.put(r,this.n,v); }
  diff(r,p,m,g) { this.coef(r,p,g); this.coef(r,m,-g); }
  conduct(p,m,g) { this.diff(p,p,m,g); this.diff(m,p,m,-g); }
  branch(p,m,b) { this.coef(p,b,1); this.coef(m,b,-1); this.diff(b,p,m,1); }
  complex(r,c,re,im) {
    if (!r || !c) return;
    this.put(2*r,2*c,re); this.put(2*r+1,2*c+1,re);
    this.put(2*r,2*c+1,-im); this.put(2*r+1,2*c,im);
  }
  acBranch(p,m,b,z) {
    this.complex(p,b,1,0); this.complex(m,b,-1,0); this.complex(b,p,1,0);
    this.complex(b,m,-1,0); this.complex(b,b,0,-z);
  }
  solve() {
    const {a,n,s} = this;
    for (let k=0;k<n;k++) {
      let p=k;
      for (let i=k+1;i<n;i++) if (Math.abs(a[i*s+k])>Math.abs(a[p*s+k])) p=i;
      if (!Number.isFinite(a[p*s+k]) || a[p*s+k]===0) throw Error('singular MNA');
      const z=k*s, q=p*s;
      if (p!==k) for (let j=k;j<s;j++) { const v=a[z+j]; a[z+j]=a[q+j]; a[q+j]=v; }
      for (let i=k+1;i<n;i++) {
        const r=i*s;
        if (a[r+k]===0) continue;
        const f=a[r+k]/a[z+k];
        for (let j=k+1;j<s;j++) a[r+j]-=f*a[z+j];
      }
    }
    const x=new Float64Array(n);
    for (let i=n-1;i>=0;i--) {
      const r=i*s;
      let v=a[r+n];
      for (let j=i+1;j<n;j++) v-=a[r+j]*x[j];
      x[i]=v/a[r+i];
      if (!Number.isFinite(x[i])) throw Error('non-finite MNA');
    }
    return x;
  }
}
function mesh() {
  let h=0;
  for (let i=0;i<20;i++) {
    const a=new System(256); a.put(0,0,1);
    let b=226;
    for (let y=0;y<15;y++) for (let k=0;k<15;k++) {
      const p=1+y*15+k;
      if (!k || k===14) { a.branch(p,0,b); a.rhs(b,k===14?1:0); b++; }
      if (k) a.conduct(p,p-1,.001);
      if (y) a.conduct(p,p-15,.001);
    }
    const x=a.solve();
    for (let j=1;j<=225;j++) h=fold(h,x[j]);
  }
  return h;
}
function bridge() {
  const x=new Float64Array(9);
  let h=0, last=0, oldI=0;
  for (let i=1;i<=400;i++) {
    const now=i===400?.01:i*.000025, g=2e-5/(now-last), v0=x[2]-x[3], src=3*Math.sin(tau*100*now);
    for (let iter=0;iter<80;iter++) {
      const a=new System(9);
      a.put(0,0,1); a.branch(1,0,4); a.rhs(1,-x[4]); a.rhs(4,src-x[1]);
      for (const [p,m,b] of [[1,2,5],[0,2,6],[3,1,7],[3,0,8]]) {
        const z=(x[p]-x[m])/.025852;
        a.coef(p,b,1); a.coef(m,b,-1); a.rhs(p,-x[b]); a.rhs(m,x[b]);
        a.diff(b,p,m,-1e-12*Math.exp(z)/.025852); a.coef(b,b,1); a.rhs(b,1e-12*Math.expm1(z)-x[b]);
      }
      const v=x[2]-x[3], cur=.001*v+g*(v-v0)-oldI;
      a.conduct(2,3,g+.001); a.conduct(2,0,1e-7); a.conduct(3,0,1e-7);
      a.rhs(2,-cur-1e-7*x[2]); a.rhs(3,cur-1e-7*x[3]);
      const dx=a.solve();
      let d=0;
      for (let k=0;k<9;k++) { x[k]+=dx[k]; d=Math.max(d,Math.abs(dx[k])); }
      if (d<1e-12) break;
      if (iter===79) throw Error('Newton convergence');
    }
    const v=x[2]-x[3]; oldI=g*(v-v0)-oldI; last=now;
    h=fold(h,v);
  }
  return h;
}
function ladder() {
  let h=0;
  for (let i=1;i<=1000;i++) {
    const w=tau*(100*i), a=new System(50);
    a.put(0,0,1); a.put(1,1,1); a.acBranch(1,0,13,0); a.put(26,50,1);
    for (let j=1;j<=12;j++) {
      a.complex(j,j,j===12?.01:.0001,w*1e-8);
      if (j>1) a.acBranch(j-1,j,12+j,w*.001);
    }
    const x=a.solve(); h=fold(fold(h,x[24]),x[25]);
  }
  return h;
}
const f = {mesh,bridge,ladder}[process.argv[2]];
if (typeof f !== 'function') process.exit(2);
console.log('CHECK',f());
