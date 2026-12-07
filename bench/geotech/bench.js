// Binary64, typed-array baseline. Native JS numbers suffice for the 32-bit digest.
'use strict';
const {abs, sqrt, max, min, tan, atan2} = Math;
const slopeKh = 0.025;
const phi = 0.4487989505128276;
const sq = x => x*x;
const ground = x => x <= 0 ? 10 : x >= 20 ? 0 : 10-0.5*x;
function build(x0, x1, sag) {
    const y0=ground(x0), dx=x1-x0, dy=ground(x1)-y0, len=dx*sqrt(1+sq(dy/dx));
    const t=sag/len, h=0.125/t-0.5*t, rr=h+t, r=len*rr, ux=dx/len, uy=dy/len;
    const c0=(h*ux+0.5*uy)/rr, c1=(h*ux-0.5*uy)/rr, cx=0.5*dx-h*dy, u0=-cx/r, width=dx/30;
    function bed(x) { const d=x-x0,u=(d-cx)/r; return y0+d*((u0+u)/(c0+sqrt((1-u)*(1+u)))); }
    if (!(c0>1e-8 && c1>1e-8 && abs(u0)<1 && 10>bed(0) && 0>bed(20))) return null;
    const a=new Float64Array(210), tau=tan(phi);
    for (let i=0;i<30;i++) {
        const x=x0+width*(i+0.5), u=((x-x0)-cx)/r, c=sqrt((1-u)*(1+u)), ht=ground(x)-bed(x), w=(20*ht)*width;
        if (!(c>0 && w>0)) return null;
        const j=7*i;
        a[j]=-u; a[j+1]=c; a[j+2]=w; a[j+3]=0.15*(w/c); a[j+4]=10*(width/c); a[j+5]=tau; a[j+6]=c-(0.5*ht)/r;
    }
    return a;
}
function scalar(a,f) {
    let sum=0,der=0;
    for (let i=0;i<a.length;i+=7) {
        const s=a[i],c=a[i+1],w=a[i+2],u=a[i+3],cl=a[i+4],t=a[i+5];
        const b=f*c+t*s;
        if (!(b>f*1e-14)) return [NaN,NaN];
        const net=w-u*c, active=f*net-cl*s>0;
        const q=active?(cl*c+net*t)/b:cl/f; sum+=q; der+=q*(active?c/b:1/f);
    }
    return [sum,der];
}
function bishop(a) {
    let w=0,d=0,ord=0,pole=0;
    for (let i=0;i<a.length;i+=7) {
        const s=a[i],c=a[i+1],wi=a[i+2],u=a[i+3],cl=a[i+4],t=a[i+5],h=slopeKh*wi;
        w+=wi; d+=wi*s+h*a[i+6]; ord+=cl+t*max(0,(wi*c-h*s)-u); pole=max(pole,(-t*s)/(c-1e-13));
    }
    if (!(d>0)) return [0,w];
    const seed=ord/d;
    let lo=max(1e-65,pole),hi=max(1,max(2*lo,seed));
    if (!(scalar(a,lo)[0]>d)) return [0,w];
    for(let i=0;scalar(a,hi)[0]>d && i<64;i++) hi*=2;
    let x=seed>lo && seed<hi ? seed : lo+0.5*(hi-lo);
    for(let i=0;i<=72;i++) {
        const [q,j]=scalar(a,x),f=d-q;
        if(abs(f)<=d*2e-15) return [x,w];
        if(f<0) lo=x; else hi=x;
        let y=x-f/j;
        if(!(j>0 && y>lo && y<hi)) y=lo+0.5*(hi-lo);
        if(y===x) break;
        x=y;
    }
    return [0,w];
}
function sweep(a,f,l,weight) {
    if(!(f>0 && Number.isFinite(f) && abs(l)<=4)) return [NaN,NaN];
    let e=0,m=0;
    for(let i=0;i<a.length;i+=7) {
        const s=a[i],c=a[i+1],w=a[i+2],u=a[i+3],cl=a[i+4],t=a[i+5],h=slopeKh*w;
        const active=(w+l*h)-(u*(c-l*s)+(cl/f)*(s+l*c))>0;
        const tp=active?t/f:0,k=(active?cl-u*t:cl)/f,aa=s-tp*c,b=c+tp*s,den=b-aa*l;
        if(!(den>1e-14 && b>1e-14)) return [NaN,NaN];
        const en=((e*den+(b*h+aa*w))-k)/den,n=((w-k*s)-e*l+en*l)/b;
        m+=(k+tp*n)-(w*s+h*a[i+6]); e=en;
    }
    return [e/weight,m/weight];
}
const norm = ([f,m]) => max(abs(f),abs(m));
function mp(a,f,w) {
    let l=0,r=sweep(a,f,l,w);
    for(let i=0;i<=36;i++) {
        const err=norm(r);
        if(err<=2e-14) return f;
        const hf=1e-5*f,hl=l>=0?-1e-5:1e-5, [sf,sm]=sweep(a,f+hf,l,w), [tf,tm]=sweep(a,f,l+hl,w);
        const aa=(sf-r[0])/hf,b=(tf-r[0])/hl,c=(sm-r[1])/hf,d=(tm-r[1])/hl,det=aa*d-b*c;
        const df=(b*r[1]-d*r[0])/det, dl=(c*r[0]-aa*r[1])/det;
        let moved=false;
        for(let scale=1;scale>=2**-14;scale*=0.5) {
            const x=f+scale*df,y=l+scale*dl,q=sweep(a,x,y,w);
            if(norm(q)<err) { f=x; l=y; r=q; moved=true; break; }
        }
        if(!moved) break;
    }
    return 0;
}
const hash=(h,x,k)=>(Math.imul(h,257)+Math.trunc(x*k+0.5))>>>0;
function slope() {
    const best=[Infinity,Infinity];
    for(let mode=0;mode<2;mode++) for(let i=0;i<500;i++) {
        const s=(i%10)/9,t=(Math.trunc(i/10)%10)/9,u=Math.trunc(i/100)/4;
        const x=build((1-s)*-6+s*-2,(1-t)*22+t*26,(1-u)*4+u*6);
        if(!x) continue;
        let [f,w]=bishop(x);
        if(mode && f>0) f=mp(x,f,w);
        if(f>0 && f<best[mode]) best[mode]=f;
    }
    if(!best.every(Number.isFinite)) throw Error('no admissible circle');
    return hash(hash(0,best[0],1e8),best[1],1e8);
}
function corner(a,b,z) {
    if(a===0 || b===0) return 0;
    const hi=max(a,b),lo=min(a,b),s=max(hi,z),x=hi/s,y=lo/s,w=z/s,r=sqrt(sq(x)+(sq(y)+sq(w))),d=x/r,e=y/r;
    const sl=max(lo,z),pl=lo/sl,ql=z/sl,sh=max(hi,z),ph=hi/sh,qh=z/sh;
    const t1=d*((pl*ql)/(sq(pl)+sq(ql))),t2=e*((ph*qh)/(sq(ph)+sq(qh)));
    return 0.15915494309189535*(atan2(d*pl,ql)+(t1+t2));
}
function orient(x,y) { const k=corner(abs(x),abs(y),2.5); return (x<0)===(y<0)?k:-k; }
function stress() {
    let h=0;
    for(let i=0;i<4096;i++) {
        const x=-2+(i%64)*0.15625,y=-2+(i>>6)*0.15625;
        let sum=0;
        for(let j=0;j<16;j++) {
            const a=1.75*(j%4)-x,b=1.5*(j>>2)-y,c=a+1.25,d=b+0.875;
            sum+=(40+j)*((orient(c,d)-orient(c,b))-(orient(a,d)-orient(a,b)));
        }
        h=hash(h,sum,1e5);
    }
    return h;
}
const load=i=>1+0.001*(i<=250?i:500-i);
const harmon=(a,b)=>{const l=min(a,b),h=max(a,b);return l/(0.5+0.5*(l/h));};
function column() {
    const n=128,q=new Float64Array(n),g=new Float64Array(n+1),p=new Float64Array(n),k=new Float64Array(n);
    const m=new Float64Array(n),z=new Float64Array(n),w=new Float64Array(n),fac=0.5*((0.000125/0.0078125)/0.0078125);
    for(let i=0;i<n;i++) { p[i]=i<48?1:i<96?1.5:0.75; k[i]=i<48?0.5:i<96?0.875:0.25; }
    g[0]=fac*(2*k[0]);
    for(let i=1;i<n;i++) g[i]=fac*harmon(k[i-1],k[i]);
    let anchor=-1;
    for(let t=1;t<=500;t++) {
        const src=(load(t-1)+anchor)-(load(t)-anchor);
        let margin=1,last=0;
        for(let i=0;i<n;i++) {
            const a=g[i]/p[i],b=g[i+1]/p[i],base=1+a*margin,den=base+b;
            last=((src+2*q[i])+a*last)/den; margin=base/den; z[i]=last; m[i]=b/den;
        }
        last=0;
        for(let i=n-1;i>=0;i--) { last=z[i]+m[i]*last; w[i]=last; }
        let accum=0,corr=0;
        for(let i=0;i<n;i++) {
            const y=p[i]*(w[i]-(src+2*q[i]))-corr,s=accum+y;
            corr=(s-accum)-y; accum=s; q[i]=w[i]-q[i];
        }
        const flux=-g[0]*w[0];
        if(abs(accum-flux)>1e-9*max(1,max(abs(accum),abs(flux)))) throw Error('consolidation balance');
        anchor=-anchor;
    }
    let h=0;
    for(let i=0;i<n;i++) h=hash(h,(load(500)+anchor)+q[i],1e8);
    return h;
}
const work={slope:[slope,15000,10],stress:[stress,65536,10],column:[column,64000,20]};
const [run,count,loops]=work[process.argv[2]] || [];
if(!run) process.exit(2);
const expected=run();
for(let i=0;i<512;i++) if(run()!==expected) throw Error('unstable checksum');
const start=performance.now();
for(let i=0;i<loops;i++) if(run()!==expected) throw Error('unstable checksum');
console.log('CHECK '+expected+' '+count+' '+Math.round(1e6*(performance.now()-start)/loops));
