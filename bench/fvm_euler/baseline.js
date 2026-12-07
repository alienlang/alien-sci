'use strict';
// Scalar Node arm with contiguous field storage; warm the selected kernel before timing.
const {performance} = require('node:perf_hooks');
const {abs, min, max, sqrt, exp, pow, trunc} = Math;
const G = 1.4, GM = G-1;

function energy([d,u,v,p]) { return p/GM + (0.5*d)*(u*u+v*v); }
function physical([d,u,v,p],e) { const j=d*u; return [j,j*u+p,j*v,u*(e+p)]; }
function correction(q,e,s,sm,d,es) {
    const a=physical(q,e), m=s*(d-q[0]);
    return [a[0]+m,a[1]+s*(d*sm-a[0]),a[2]+m*q[2],a[3]+s*(es-e)];
}
function hllc(l,r) {
    const [dl,ul,vl,pl]=l, [dr,ur,vr,pr]=r, el=energy(l), er=energy(r);
    if (ul===ur && pl===pr) return ul>=0 ? physical(l,el) : physical(r,er);
    let a=sqrt(dl), b=sqrt(dr);
    const w=a/(a+b), z=b/(a+b), du=ur-ul, dv=vr-vl, u=w*ul+z*ur;
    const cl2=G*(pl/dl),cr2=G*(pr/dr),cl=sqrt(cl2),cr=sqrt(cr2);
    const c=sqrt((w*cl2+z*cr2)+(0.5*GM*(w*z))*(du*du+dv*dv));
    const sl=min(ul-cl,ur-cr,u-c),sr=max(ul+cl,ur+cr,u+c);
    if (sl>=0) return physical(l,el); if (sr<=0) return physical(r,er);
    a=dl*(sl-ul);b=dr*(sr-ur);
    const sm=((pr-pl)+(a*ul-b*ur))/(a-b),ps=pl+a*(sm-ul);
    if (sm>sl && sm<sr) {
        const ds=a/(sl-sm),dt=b/(sr-sm);
        const le=((sl-ul)*el+(ps*sm-pl*ul))/(sl-sm),re=((sr-ur)*er+(ps*sm-pr*ur))/(sr-sm);
        if (ds>0 && dt>0 && le>(0.5*ds)*(sm*sm+vl*vl) && re>(0.5*dt)*(sm*sm+vr*vr))
            return sm>=0 ? correction(l,el,sl,sm,ds,le) : correction(r,er,sr,sm,dt,re);
    }
    const fl=physical(l,el),fr=physical(r,er),dvq=[dr-dl,fr[0]-fl[0],dr*vr-dl*vl,er-el];
    a=sr/(sr-sl);b=-sl/(sr-sl);
    return [(a*fl[0]+b*fr[0])+(a*sl)*dvq[0],(a*fl[1]+b*fr[1])+(a*sl)*dvq[1],
            (a*fl[2]+b*fr[2])+(a*sl)*dvq[2],(a*fl[3]+b*fr[3])+(a*sl)*dvq[3]];
}
function good([d,u,v,p]) { return d>0 && p>0 && Number.isFinite(p) && Number.isFinite(u) && Number.isFinite(v); }
function p1(d,j,e) { const u=j/d; return [d,u,0,GM*(e-(0.5*u)*j)]; }
function p2(q,k,vert) {
    const d=q[k],j=q[k+1],h=q[k+2],e=q[k+3],u=j/d,v=h/d,p=GM*(e-0.5*(u*j+v*h));
    return vert ? [d,v,u,p] : [d,u,v,p];
}
function weno(a,b,c,d,e) {
    const s=max(abs(a),abs(b),abs(c),abs(d),abs(e));
    if (s===0) return 0;
    if (s!==1) {a/=s;b/=s;c/=s;d/=s;e/=s;}
    const ab=b-a,bc=c-b,cd=d-c,de=e-d,p=bc-ab,q=cd-bc,r=de-cd,x=3*bc-ab,y=bc+cd,z=de-3*cd;
    const b0=1e-6+(1.0833333333333333*(p*p)+0.25*(x*x));
    const b1=1e-6+(1.0833333333333333*(q*q)+0.25*(y*y));
    const b2=1e-6+(1.0833333333333333*(r*r)+0.25*(z*z));
    const w0=0.1/(b0*b0),w1=0.6/(b1*b1),w2=0.3/(b2*b2);
    return s*(c+((w0*((5*bc-2*ab)/6)+w1*((bc+2*cd)/6))+w2*((4*cd-de)/6))/((w0+w1)+w2));
}
function clamp(i,n) { return i<0 ? 0 : i>=n ? n-1 : i; }
function wrap(i,n) { return i<0 ? i+n : i>=n ? i-n : i; }
function trace1(q,n,i,dir) {
    const a=3*clamp(i-2*dir,n),b=3*clamp(i-dir,n),c=3*clamp(i,n),d=3*clamp(i+dir,n),e=3*clamp(i+2*dir,n);
    const p=p1(weno(q[a],q[b],q[c],q[d],q[e]),weno(q[a+1],q[b+1],q[c+1],q[d+1],q[e+1]),weno(q[a+2],q[b+2],q[c+2],q[d+2],q[e+2]));
    return good(p) ? p : p1(q[c],q[c+1],q[c+2]);
}
function face1(q,n,i) { return hllc(trace1(q,n,i-1,1),trace1(q,n,i,-1)); }
function blend(b,e,w) { return w===1 ? e : b+w*(e-b); }
function stage1(b,q,n,dt,w,out) {
    let l=face1(q,n,0);
    for (let i=0;i<n;i++) {
        const r=face1(q,n,i+1),j=3*i;
        out[j]=blend(b[j],q[j]+dt*(l[0]-r[0]),w);
        out[j+1]=blend(b[j+1],q[j+1]+dt*(l[1]-r[1]),w);
        out[j+2]=blend(b[j+2],q[j+2]+dt*(l[3]-r[3]),w);
        if (!good(p1(out[j],out[j+1],out[j+2]))) return false;
        l=r;
    }
    return true;
}
function sod(q,a,b,c,n) {
    const dx=1/n;
    for (let i=0;i<n;i++) { q[3*i]=i<n/2 ? 1 : 0.125; q[3*i+1]=0; q[3*i+2]=(i<n/2 ? 1 : 0.1)/GM; }
    for (let k=0;k<300;k++) {
        let s=0;
        for (let i=0;i<n;i++) { const j=3*i,p=p1(q[j],q[j+1],q[j+2]); s=max(s,abs(p[1])+sqrt(G*(p[3]/p[0]))); }
        let dt=dx*(0.45/s),j=0;
        for (;j<17;j++,dt*=0.5) {
            const d=dt/dx;
            if (stage1(q,q,n,d,1,a)&&stage1(q,a,n,d,0.25,b)&&stage1(q,b,n,d,2/3,c)) break;
        }
        if (j===17) throw new Error('invalid Sod stage');
        q.set(c);
    }
}
function extrap(l,c,r,s) {
    const a=c-l,b=r-c,m=a>0&&b>0 ? min(a,b) : a<0&&b<0 ? max(a,b) : 0;
    return c+s*(m===0 ? 0 : m*(2/(1+m/(m===a ? b : a))));
}
function sample(q,n,i,j,v) { const x=wrap(i,n); return p2(q,4*(v ? j+n*x : x+n*j),v); }
function trace2(q,n,i,j,v,s) {
    const l=sample(q,n,i-1,j,v),c=sample(q,n,i,j,v),r=sample(q,n,i+1,j,v);
    const p=[extrap(l[0],c[0],r[0],s),extrap(l[1],c[1],r[1],s),extrap(l[2],c[2],r[2],s),extrap(l[3],c[3],r[3],s)];
    return good(p) ? p : c;
}
function face2(q,n,i,j,v) { i=wrap(i,n);return hllc(trace2(q,n,i-1,j,v,0.5),trace2(q,n,i,j,v,-0.5)); }
function stage2(b,q,n,rx,ry,w,out) {
    const axes=[0,2,1,3];
    for (let y=0;y<n;y++) {
        let l=face2(q,n,0,y,false);
        for (let x=0;x<n;x++) {
            const r=face2(q,n,x+1,y,false),s=face2(q,n,y,x,true),t=face2(q,n,y+1,x,true),j=4*(y*n+x);
            for (let k=0;k<4;k++) { const v=axes[k];out[j+k]=blend(b[j+k],q[j+k]+(rx*(l[k]-r[k])+ry*(s[v]-t[v])),w); }
            if (!good(p2(out,j,false))) return false;
            l=r;
        }
    }
    return true;
}
function vortex(q,a,b,n) {
    const dx=10/n;
    for (let i=0;i<n*n;i++) {
        const x=dx*((i%n)+0.5)-5,y=dx*(trunc(i/n)+0.5)-5;
        const s=0.477464829275686*exp(0.5*(1-(x*x+y*y))),t=1-0.14285714285714285*(s*s);
        const d=pow(t,2.5),u=1-s*y,v=0.5+s*x,p=pow(t,3.5),j=d*u,h=d*v;
        q[4*i]=d;q[4*i+1]=j;q[4*i+2]=h;q[4*i+3]=p/GM+0.5*(u*j+v*h);
    }
    for (let k=0;k<80;k++) {
        let s=0;
        for (let i=0;i<n*n;i++) { const p=p2(q,4*i,false),c=sqrt(G*(p[3]/p[0]));s=max(s,(abs(p[1])+c)/dx+(abs(p[2])+c)/dx); }
        let dt=0.45/s,j=0;
        for (;j<17;j++,dt*=0.5) { const d=dt/dx; if (stage2(q,q,n,d,d,1,a)&&stage2(q,a,n,d,d,0.5,b)) break; }
        if (j===17) throw new Error('invalid vortex stage');
        q.set(b);
    }
}
function side(d,u,p) { return [d,u,p,sqrt(G*(p/d))]; }
function curve(p,q) {
    if (p>q[2]) { const den=p+(GM/(G+1))*q[2],w=sqrt((2/((G+1)*q[0]))/den),jump=p-q[2];return [jump*w,w*(1-0.5*(jump/den))]; }
    const x=(GM/(2*G))*Math.log(p/q[2]),z=exp(x);
    return [(2*q[3]/GM)*(x>-0.5 ? Math.expm1(x) : z-1),(q[3]*z)/(G*p)];
}
function exact(l,r) {
    const a=GM/(2*G),du=r[1]-l[1],z=2/GM,gap=z*(l[3]+r[3])-du;
    if (du===0&&l[2]===r[2]) return [l[2],l[1]];
    if (gap<=0) return [0,0.5*((l[1]+z*l[3])+(r[1]-z*r[3]))];
    let lo=min(l[2],r[2]),hi=max(l[2],r[2]);
    const den=l[3]*pow(lo/l[2],a)+r[3]*pow(lo/r[2],a);
    let p=lo*pow(((0.5*GM)*gap)/den,1/a);
    const flo=(curve(lo,l)[0]+curve(lo,r)[0])+du;
    if (flo<0) {
        while ((curve(hi,l)[0]+curve(hi,r)[0])+du<0) hi*=2;
        p=max(lo,min(p,hi));
    } else if (flo>0) {
        hi=lo;lo=0;p=p>0 ? min(p,hi) : 0.5*hi;
    } else p=lo;
    if (flo!==0) {
        for (let i=0;i<128;i++) {
            const fl=curve(p,l),fr=curve(p,r),f=(fl[0]+fr[0])+du;
            if (f===0||hi-lo<=1e-15*p) break;
            if (f<0) lo=p; if (f>0) hi=p;
            const v=p-f/(fl[1]+fr[1]), m=lo+0.5*(hi-lo);
            if (m===lo||m===hi) break;
            p=v>lo&&v<hi ? v : m;
        }
    }
    return [p,0.5*((l[1]+r[1])+(curve(p,r)[0]-curve(p,l)[0]))];
}
function batch(q) {
    for (let i=0;i<40000;i++) {
        const l=side(0.6+((67*i)%907)*0.005,((37*i)%1993-996)*0.003,0.08+((23*i)%991)*0.011);
        const r=side(0.9+((73*i)%911)*0.004,((91*i)%2003-1001)*0.003,0.12+((13*i)%983)*0.009);
        const s=exact(l,r); q[2*i]=s[0];q[2*i+1]=s[1];
    }
}
const work=process.argv[2];
const size={sod:[2048,3],vortex:[96*96,4],exact:[40000,2]}[work];
if (!size) process.exit(2);
const [n,k]=size,q=new Float64Array(n*k),a=new Float64Array(n*k),b=new Float64Array(n*k),c=new Float64Array(n*k);
function run() { if (work==='sod') sod(q,a,b,c,n); else if (work==='vortex') vortex(q,a,b,96); else batch(q); }
run();
const start=performance.now();run();const ms=performance.now()-start;
const parts=[];
for (let j=0;j<k;j++) {
    let s=0;
    for (let i=0;i<n;i++) {const x=q[i*k+j];if (!Number.isFinite(x)) throw new Error('nonfinite output');s+=x*(1+(13*i)%97);}
    const v=s*10000/n;parts.push(trunc(v+(v<0 ? -0.5 : 0.5)));
}
console.log(ms.toFixed(6),parts.join(':'));
