'use strict';
const {performance} = require('node:perf_hooks');
const atoms = [[1,0,1,0,1,0,0,0],[0,2,0,2,4,0,0,3],[1,1,2,0,0,2,0,0],[0,0,0,0,0,0,2,1]];
const feed = [1,.5,0,0,.25,.2,.5,0], g0 = [-2,-3,-4,0,-2.8,-.1,.1,-1.2];
const lnP0 = 11.512925464970229, gasR = 8.31446261815324;

function solve(n, a, b) {
    for (let k=0;k<n;k++) {
        let p=k;
        for (let i=k+1;i<n;i++) if (Math.abs(a[i*n+k])>Math.abs(a[p*n+k])) p=i;
        if (!Number.isFinite(a[p*n+k]) || a[p*n+k]===0) throw Error('singular system');
        for (let j=k;j<n;j++) { const t=a[k*n+j]; a[k*n+j]=a[p*n+j]; a[p*n+j]=t; }
        const z=b[p]; b[p]=b[k]; b[k]=z;
        for (let i=k+1;i<n;i++) {
            const m=a[i*n+k]/a[k*n+k];
            for (let j=k+1;j<n;j++) a[i*n+j]-=m*a[k*n+j];
            b[i]-=m*b[k];
        }
    }
    for (let i=n-1;i>=0;i--) {
        for (let j=i+1;j<n;j++) b[i]-=a[i*n+j]*b[j];
        b[i]/=a[i*n+i];
    }
}

function residual(g,b,logp,z,x,r) {
    let s=0;
    for (let j=0;j<8;j++) {
        if (!(z[j]>-690 && z[j]<30)) return Infinity;
        x[j]=Math.exp(z[j]); s+=x[j];
    }
    const lp=logp-Math.log(s);
    for (let j=0;j<8;j++) {
        r[j]=g[j]+(z[j]+lp);
        for (let k=0;k<4;k++) r[j]+=z[8+k]*atoms[k][j];
    }
    for (let k=0;k<4;k++) {
        let v=0;
        for (let j=0;j<8;j++) v+=atoms[k][j]*x[j];
        r[8+k]=(v-b[k])/b[k];
    }
    return Math.max(...r.map(Math.abs));
}

function equilibrium(i, out) {
    const sum=feed.reduce((a,b)=>a+b,0), x=new Float64Array(8), g=new Float64Array(8), b=new Float64Array(4);
    const z=new Float64Array(12), f=new Float64Array(12), a=new Float64Array(144);
    const next=new Float64Array(12), w=new Float64Array(12);
    const t=650+(13*i)%501, lp=Math.log(90000+1000*(i%97))-lnP0;
    for (let j=0;j<8;j++) {
        const y=feed[j]/sum; z[j]=Math.log(Math.max(y,.125/8)); g[j]=g0[j]+.0005*(t-900)*(j-3);
        for (let k=0;k<4;k++) b[k]+=atoms[k][j]*y;
    }
    for (let it=0;it<=180;it++) {
        const err=residual(g,b,lp,z,x,f), s=x.reduce((a,b)=>a+b,0);
        if (err<2e-13) { for (let j=0;j<8;j++) out[j]=x[j]*sum; return; }
        for (let u=0;u<12;u++) for (let v=0;v<12;v++) {
            a[12*u+v]=u<8 ? (v<8 ? Number(u===v)-x[v]/s : atoms[v-8][u]) : (v<8 ? atoms[u-8][v]*x[v]/b[u-8] : 0);
        }
        for (let j=0;j<12;j++) f[j]=-f[j];
        solve(12,a,f);
        let accepted=false;
        for (let back=0,h=1;back<48;back++,h*=.5) {
            for (let j=0;j<12;j++) next[j]=z[j]+h*f[j];
            if (residual(g,b,lp,next,x,w)<err) { z.set(next); accepted=true; break; }
        }
        if (!accepted) throw Error('line search stalled');
    }
    throw Error('iteration limit');
}

const rx=Array.from({length:24},(_,i)=>{
    const l=new Int32Array(12), r=new Int32Array(12);
    l[i%12]=r[(i+1)%12]=1;
    if (i%4) l[(i+3)%12]=r[(i+7)%12]=1;
    return [l,r,i%2,.25+.0625*(i+1),i%3?0:.125,50*(i+1)];
});
const wgs=[[[1,1,0,0],[0,0,1,1],1,8,0,0]];
const rob=[[[1,0,0],[0,1,0],0,.04,0,0],[[0,1,1],[1,0,1],0,1e4,0,0],[[0,2,0],[0,1,1],0,3e7,0,0]];

function mono(n,x,a,d,p) {
    for (let j=0;j<n;j++) {
        let e=a[j];
        if (j===d) { if (!e) return 0; p*=e--; }
        for (let k=0;k<e;k++) p*=x[j];
    }
    return p;
}

function kinetics(n, reactions,t,g,x,progress,f,jac) {
    f.fill(0); jac.fill(0);
    const lt=Math.log(t), rt=gasR*t;
    for (let i=0;i<reactions.length;i++) {
        const [l,r,reversible,a,beta,ea]=reactions[i];
        const k=(beta===0 && ea===0) ? a : Math.exp(Math.log(a)+(beta*lt-ea/rt));
        let dg=0,dn=0,rev=0;
        if (reversible) {
            for (let j=0;j<n;j++) { const nu=r[j]-l[j]; dg+=nu*g[j]; dn+=nu; }
            rev=Math.exp(dg-dn*(lnP0-Math.log(rt)));
        }
        const omega=k*(mono(n,x,l,-1,1)-(rev!==0 ? mono(n,x,r,-1,rev) : 0));
        progress[i]=omega;
        for (let j=0;j<n;j++) f[j]+=(r[j]-l[j])*omega;
        for (let c=0;c<n;c++) {
            const d=k*(mono(n,x,l,c,1)-(rev!==0 ? mono(n,x,r,c,rev) : 0));
            for (let j=0;j<n;j++) jac[n*j+c]+=(r[j]-l[j])*d;
        }
    }
}

const gases=Float64Array.from({length:12},(_,j)=>(j-5)*.03125);
function rates(i,out) {
    const x=Float64Array.from({length:12},(_,j)=>.125+((3*i+5*j)%64)*.015625);
    kinetics(12,rx,500+(11*i)%400,gases,x,out.subarray(0,24),out.subarray(24,36),out.subarray(36,180));
}

function reactor(i,out) {
    const even=i%2===0, n=even?4:3, x=new Float64Array([1+(i%7)*.03125,even?.75:0,0,0]);
    const g=even?[.2,-.1,-.4,.3]:[0,0,0];
    const progress=new Float64Array(3), f=new Float64Array(n), a=new Float64Array(n*n);
    for (let step=0,h=.00001;step<56;step++,h*=1.22) {
        kinetics(n,even?wgs:rob,even?900:300,g,x,progress,f,a);
        for (let j=0;j<n;j++) { f[j]*=h; for (let k=0;k<n;k++) a[j*n+k]=Number(j===k)-h*a[j*n+k]; }
        solve(n,a,f);
        for (let j=0;j<n;j++) x[j]+=f[j];
    }
    out.set(x);
}

function digest(x) {
    let h=2166136261;
    for (const v of x) {
        if (!(Math.abs(v)<1e8)) throw Error('nonfinite output');
        const q=Math.trunc(100000*v+(v<0?-.5:.5));
        h=Math.imul(h^q,16777619);
    }
    return h>>>0;
}

const a=new Float64Array(4000), b=new Float64Array(900000), d=new Float64Array(200);
for (let i=0;i<512;i++) { equilibrium(i,a); rates(i,b); reactor(i,d); }
const t0=performance.now();
for (let i=0;i<500;i++) equilibrium(i,a.subarray(8*i,8*i+8));
const t1=performance.now();
for (let i=0;i<5000;i++) rates(i,b.subarray(180*i,180*i+180));
const t2=performance.now();
for (let i=0;i<50;i++) reactor(i,d.subarray(4*i,4*i+4));
const t3=performance.now();
console.log(Math.round((t1-t0)*1e6),Math.round((t2-t1)*1e6),Math.round((t3-t2)*1e6),digest(a),digest(b),digest(d));
