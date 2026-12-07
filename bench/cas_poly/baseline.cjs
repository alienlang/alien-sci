'use strict';
// Matched fraction-free and sparse CAS workloads. Rational pairs use native BigInt.
const MOD = 2147483647n;
const abs = n => n < 0n ? -n : n;
function gcd(a, b) {
  a = abs(a); b = abs(b);
  while (b) [a, b] = [b, a % b];
  return a;
}
function Q(n, d = 1n) {
  if (!d) throw Error('zero denominator');
  if (d < 0n) { n = -n; d = -d; }
  const g = gcd(n, d);
  return [n / g, d / g];
}
const add = (a, b) => Q(a[0] * b[1] + b[0] * a[1], a[1] * b[1]);
const neg = a => [-a[0], a[1]];
const sub = (a, b) => add(a, neg(b));
const mul = (a, b) => Q(a[0] * b[0], a[1] * b[1]);
const div = (a, b) => Q(a[0] * b[1], a[1] * b[0]);
const cmp = (a, b) => a[0] * b[1] - b[0] * a[1];
const mix = (h, n) => ((h * 1009n + BigInt(n)) % MOD + MOD) % MOD;
const qr = (h, q) => mix(mix(h, q[0]), q[1]);
function primitive(p) {
  const d = p.reduce((a, b) => a === 1n ? a : gcd(a, b), 0n);
  return d <= 1n ? p : p.map(x => x / d);
}
function prem(a, b, signedPrimitive = false) {
  let left = len(a) - len(b) + 1;
  while (len(a) >= len(b)) {
    let u = b[0], v = a[0];
    if (signedPrimitive) {
      const d = gcd(u, v);
      v = (u > 0n ? v : -v) / d; u = abs(u) / d;
    }
    let next = a.slice(1).map((x, j) => u * x - v * (b[j + 1] ?? 0n));
    const i = next.findIndex(x => x !== 0n);
    next = i < 0 ? [] : next.slice(i);
    a = signedPrimitive ? primitive(next) : next;
    left--;
  }
  if (len(a) && !signedPrimitive) {
    const c = b[0] ** BigInt(left);
    a = a.map(x => x * c);
  }
  return a;
}
const len = a => a.length;
function subresGcd(a, b) {
  a = primitive(a); b = primitive(b);
  if (len(a) < len(b)) [a, b] = [b, a];
  if (!len(b)) return a;
  if (len(b) === 1) return [1n];
  let jump = len(a) - len(b), r = prem(a, b);
  if (jump % 2 === 0) r = r.map(x => -x);
  let lc = b[0], psi = -(lc ** BigInt(jump));
  a = b; b = r;
  while (len(b)) {
    if (len(b) === 1) return [1n];
    jump = len(a) - len(b); r = prem(a, b);
    if (!len(r)) return primitive(b);
    const beta = -lc * psi ** BigInt(jump);
    lc = b[0]; psi = (-lc) ** BigInt(jump) / psi ** BigInt(jump - 1);
    a = b; b = r.map(x => x / beta);
  }
  return primitive(a);
}
function sylvester(a, b) {
  const m = len(a) - 1, n = len(b) - 1, k = m + n;
  const rows = Array.from({length:k}, (_, i) => {
    const v = i < n ? a : b, j = i < n ? i : i - n;
    return Array.from({length:k}, (_, c) => v[c - j] ?? 0n);
  });
  let sign = 1n, prev = 1n;
  for (let i=0; i<k-1; i++) {
    if (!rows[i][i]) {
      let j = i + 1;
      while (j < k && !rows[j][i]) j++;
      if (j === k) return 0n;
      [rows[i],rows[j]] = [rows[j],rows[i]]; sign = -sign;
    }
    for (let j=i+1; j<k; j++) for (let c=i+1; c<k; c++)
      rows[j][c] = (rows[i][i] * rows[j][c] - rows[j][i] * rows[i][c]) / prev;
    prev = rows[i][i];
  }
  return k ? sign * rows[k-1][k-1] : 1n;
}
const deriv = a => a.slice(0,-1).map((x,i) => x * BigInt(len(a)-1-i));
const lcm = (a,b) => a / gcd(a,b) * b;
function quotient(a,b) {
  const r = a.map(x => Q(x)), q = [];
  for (let i=0; i<=len(a)-len(b); i++) {
    const t = div(r[i], Q(b[0])); q.push(t);
    for (let j=1; j<len(b); j++) r[i+j] = sub(r[i+j], mul(t,Q(b[j])));
  }
  const d = q.reduce((s,t) => lcm(s,t[1]),1n);
  return primitive(q.map(t => t[0]*(d/t[1])));
}
function chain(f) {
  let a = quotient(f,subresGcd(f,deriv(f))), b = primitive(deriv(a));
  const out = [a,b];
  for (;;) {
    const u = prem(a,b,true).map(x => -x);
    if (!len(u)) return out;
    out.push(u); a=b; b=u;
  }
}
function sample(seq,x) {
  let prev=0, ch=0, root=false;
  const [n,d] = x;
  seq.forEach((a,i) => {
    let acc=a[0], dp=d;
    for (let j=1; j<len(a); j++) { acc=acc*n+a[j]*dp; dp*=d; }
    const s=acc>0n ? 1 : acc<0n ? -1 : 0;
    if (!i) root = !s;
    if (s) { if (prev && s!==prev) ch++; prev=s; }
  });
  return [ch,root];
}
const count = (a,b) => a[0]-b[0]-Number(b[1]);
const mid = (a,b) => div(add(a,b),Q(2n));
function sampleInfinity(seq, negative) {
  let prev=0, ch=0;
  for (const f of seq) {
    let s=f[0]>0n?1:-1;
    if (negative && ((len(f)-1)&1)) s=-s;
    if (prev && prev!==s) ch++;
    prev=s;
  }
  return [ch,false];
}
function isolate(f) {
  const seq=chain(f), a=seq[0], lead=abs(a[0]);
  let bound=0n;
  for (const c of a.slice(1)) { const u=abs(c)/lead; if (u>bound) bound=u; }
  bound+=2n;
  const lo=Q(-bound),hi=Q(bound),out=[],todo=[[lo,hi,sampleInfinity(seq,true),sampleInfinity(seq,false),true,true]];
  while (len(todo)) {
    const [l,r,a,b,tl,tr]=todo.pop(), n=count(a,b);
    if (tl && tr && (n===1 || n===-1)) out.push([l,r]);
    else if (n>0) {
      const m=mid(l,r),s=sample(seq,m),one=n===1;
      if (count(s,b)>0) todo.push([m,r,s,b,one,tr]);
      if (s[1]) todo.push([m,m,s,s,true,true]);
      if (count(a,s)>0) todo.push([l,m,a,s,tl,one]);
    }
  }
  return out;
}
function refine(f,l,r) {
  const seq=chain(f), b=sample(seq,r), target=Q(1n,1n<<64n);
  let a=sample(seq,l);
  if (a[0]-b[0]+Number(a[1])!==1) throw Error('invalid isolator');
  if (a[1]) return [l,l];
  if (b[1]) return [r,r];
  while (cmp(sub(r,l),target)>0n) {
    const m=mid(l,r),s=sample(seq,m);
    if (s[1]) return [m,m];
    if (count(a,s)===1) r=m;
    else { l=m; a=s; }
  }
  return [l,r];
}
function sturm() {
  let f=[1n],h=17n;
  for (let n=20n; n>0n; n--) f=[...f,0n].map((x,i) => x-n*(f[i-1]??0n));
  for (const p of [f,[1n,0n,0n,0n,0n,0n,0n,0n,-10000n,200n,-1n]]) {
    const ivs=isolate(p); h=mix(h,len(ivs));
    for (const [l,r] of ivs) { const [a,b]=refine(p,l,r); h=qr(qr(h,a),b); }
  }
  return h;
}
function coeffs(s) {
  return Array.from({length:21},(_,i) => {
    s=(s*48271+19)%2147483647; const n=s%19-9;
    return BigInt(!i&&!n ? 1 : n);
  });
}
function gcdResultant() {
  let h=17n;
  for (let i=0;i<100;i++) {
    const a=coeffs(i+1),b=coeffs(i+200),g=subresGcd(a,b);
    h=mix(h,len(g));
    for (let j=len(g)-1;j>=0;j--) h=qr(h,Q(g[j],g[0]));
    h=qr(h,Q(sylvester(a,b)));
  }
  return h;
}
const degree = m => m.reduce((x,y)=>x+y,0);
const divides = (a,b) => a.every((x,i)=>x<=b[i]);
function order(a,b,lex) {
  if (!lex) {
    const d=degree(a)-degree(b);
    if (d) return d;
    for (let i=len(a)-1;i>=0;i--) if (a[i]!==b[i]) return b[i]-a[i];
  } else for (let i=0;i<len(a);i++) if (a[i]!==b[i]) return a[i]-b[i];
  return 0;
}
function merge(a,b,lex) {
  let i=0,j=0; const z=[];
  while (i<len(a)&&j<len(b)) {
    const x=a[i],y=b[j],d=order(x[0],y[0],lex);
    if (d>0) { z.push(x); i++; }
    else if (d<0) { z.push(y); j++; }
    else { const c=add(x[1],y[1]); if (c[0]) z.push([x[0],c]); i++; j++; }
  }
  return z.concat(a.slice(i),b.slice(j));
}
const delta = (a,b) => a.map((x,i)=>x-b[i]);
const shift = (p,m,c) => p.map(([n,q])=>[n.map((x,i)=>x+m[i]),mul(c,q)]);
function prim(p) {
  const l=p.reduce((a,t)=>lcm(a,t[1][1]),1n),
        z=primitive(p.map(([,q])=>q[0]*(l/q[1])));
  return p.map(([m],i)=>[m,Q(z[i])]);
}
function normal(f,bs,lex,sugar,skip=-1) {
  const rem=[];
  while (len(f)) {
    const head=f[0], [m,c]=head;
    f=f.slice(1);
    const i=bs.findIndex(([b],i)=>i!==skip&&divides(b[0][0],m));
    if (i<0) rem.push(head);
    else {
      const [b,s]=bs[i], [n,d]=b[0], md=delta(m,n);
      sugar=Math.max(sugar,s+degree(md)); f=merge(f,shift(b.slice(1),md,neg(div(c,d))),lex);
    }
  }
  return [rem,sugar];
}
const pairKey = (i,j) => Math.min(i,j)*256+Math.max(i,j);
function basis(gs,lex) {
  const bs=[],qs=[],done=new Set();
  function install(f,sugar) {
    const j=len(bs), v=f[0][0]; bs.push([prim(f),sugar]);
    for (let i=0;i<j;i++) {
      const [b,s]=bs[i], u=b[0][0], m=u.map((x,k)=>Math.max(x,v[k]));
      const h=degree(m)+Math.max(s-degree(u),sugar-degree(v));
      const k=qs.findIndex(job=>job[0]>h);
      qs.splice(k<0 ? len(qs) : k,0,[h,i,j,m]);
    }
  }
  for (const f of gs) install(f.sort((a,b)=>order(b[0],a[0],lex)),Math.max(...f.map(t=>degree(t[0]))));
  while (len(qs)) {
    const [s,i,j,m]=qs.shift(), x=bs[i][0], y=bs[j][0], [a,u]=x[0], [b,v]=y[0];
    const skip=degree(a)+degree(b)===degree(m)||bs.some(([p],k)=>k!==i&&k!==j&&done.has(pairKey(i,k))&&done.has(pairKey(j,k))&&divides(p[0][0],m));
    done.add(pairKey(i,j));
    if (skip) continue;
    const d=gcd(u[0],v[0]);
    const sp=merge(shift(x.slice(1),delta(m,a),Q(v[0]/d)),shift(y.slice(1),delta(m,b),Q(-u[0]/d)),lex);
    const [rem,h]=normal(prim(sp),bs,lex,s);
    if (!len(rem)) continue;
    if (!degree(rem[0][0])) return [[[rem[0][0],Q(1n)]]];
    install(rem,h);
  }
  const ms=bs.filter(([a],i)=>!bs.some(([b],j)=>i!==j&&divides(b[0][0],a[0][0])&&(j<i||order(a[0][0],b[0][0],lex)!==0)));
  return ms.map(([f,s],i)=> {
    const [r]=normal(f,ms,lex,s,i);
    return r.map(([m,c])=>[m,div(c,r[0][1])]);
  }).sort((a,b)=>order(b[0][0],a[0][0],lex));
}
const row = s => s.split(' ').map(t=>{const [m,c]=t.split(':');return [Array.from(m,Number),Q(BigInt(c))];});
function groebner() {
  let h=17n;
  const fixtures=[
    ['1000:1 0100:1 0010:1 0001:1','1100:1 0110:1 1001:1 0011:1','1110:1 1101:1 1011:1 0111:1','1111:1 0000:-1'],
    ['1000:1 0100:2 0010:2 0001:2 0000:-1','2000:1 0200:2 0020:2 0002:2 1000:-1','1100:2 0110:2 0011:2 0100:-1','0200:1 1010:2 0101:2 0010:-1'],
    ['20:1 02:1 00:-1','20:2 11:1 02:3 00:-2']];
  fixtures.forEach((f,i)=>{
    const bs=basis(f.map(row),i===2);h=mix(h,len(bs));
    for (const p of bs) {h=mix(h,len(p));for (const [m,c] of p) { for (const e of m) h=mix(h,e);h=qr(h,c); }}
  });
  return h;
}
const times=[],sums=[];
for (const f of [sturm,gcdResultant,groebner]) {
  const t=process.hrtime.bigint(); sums.push(f()); times.push(process.hrtime.bigint()-t);
}
console.log([...times,...sums].join(' '));
