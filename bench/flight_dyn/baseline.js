// Matched scalar USSA76 + pitot calibration baseline; digest uses Number and Math.imul.
'use strict';
const { performance } = require('node:perf_hooks');
const H=[0,11000,20000,32000,47000,51000,71000];
const T=[288.15,216.65,216.65,228.65,270.65,270.65,214.65];
const P=[101325,22632.06397346293,5474.88866967778,868.0186847552274,110.90630555496588,66.93887311868727,3.9564204280407287];
const L=[-.0065,0,.001,.0028,0,-.0028,-.002];
const MOL=[1,.999996,.999989,.999971,.999941,.999909,.999870,.999829,.999786,.999741,.999694,.999641,.999579];
const gas=8314.32/28.9644,r0=6356766,g0=9.80665;
function logOne(x) {
    if(Math.abs(x)>.25) return Math.log(1+x);
    const y=x/(2+x), yy=y*y;
    let p=0;for(let j=21;j>1;j-=2) p=1/j+yy*p;
    return (2*y)*(1+yy*p);
}
function expOne(x){
    if(Math.abs(x)>.25)return Math.exp(x)-1;
    let p=1;for(let j=16;j>1;--j) p=1+x*p/j;
    return x*p;
}
function p7(x){return ((x*x)*x)*Math.sqrt(x);}
function impact(m){
    const mm=m*m,sonic=p7(1.2)-1;
    if(m<1){const x=.2*mm,z=1+x;return Math.min(sonic,x*((1+z*(1+z))+z*(z*z)/(1+Math.sqrt(z))));}
    if(m===1)return sonic;
    if(m<1.00001){const x=(m-1)*(m+1);return sonic+(1+sonic)*expOne(3.5*logOne(x)-2.5*logOne(1.1666666666666667*x));}
    const s=7*mm-1;return (s/6)*p7(7.2*mm/s)-1;
}
function mach(q){
    const sonic=impact(1);
    if(q===sonic)return 1;
    if(q<sonic)return Math.sqrt(5*expOne(logOne(q)/3.5));
    let lo=1,hi=Math.sqrt(1+q);
    for(let k=80;;--k){
        const mid=.5*(lo+hi),p=impact(mid);
        if(!k || mid===lo || mid===hi || p===q)return mid;
        if(p<q)lo=mid;else hi=mid;
    }
}
function condition(h0,z,tas){
    const h=r0*z/(r0+z);let i=6;
    while(i && h<H[i]) --i;
    const dh=h-H[i],l=L[i],t0=T[i],dt=l*dh,tm=t0+dt,k=-g0/gas;
    const p=P[i]*Math.exp(l===0?k*dh/t0:(k/l)*logOne(dt/t0));
    let f=1;
    if(z>=86000) f=MOL[12];
    else if(z>80000){const x=(z-80000)*.002,j=x|0;f=MOL[j]+(MOL[j+1]-MOL[j])*(x-j);}
    const tk=tm*f,rt=gas*tm,a=Math.sqrt(1.4*rt),a0=Math.sqrt(1.4*(gas*288.15)),g=r0/(r0+z);
    const d=p/rt,mu=(1.458e-6*(tk*Math.sqrt(tk)))/(tk+110.4),m=tas/a,q=impact(m),ps=p/101325;
    const cas=a0*mach(q*ps),eas=m*(a0*Math.sqrt(ps));
    for(const x of [(h+6000)*100,tk*1000,tm*1000,p*.125,d*1e6,a*1000,mu*1e11,g0*(g*g)*1000,m*1e6,cas*1000,eas*1000,(p*q)*.125]){
        h0=(Math.imul(h0,1664525)+((x+.5)|0))>>>0;
    }
    return h0;
}
function run(n){let h=1;for(let i=0;i<n;i++)h=condition(h,-5000+(i*239)%91001,3+(i*191%119701)*.01);return h;}
const warm=run(50000); // Warm the per-condition path for both subsonic and supersonic cases.
if(!Number.isInteger(warm))throw new Error('invalid warmup digest');
const t=performance.now(),h=run(50000);
console.log(`${(performance.now()-t).toFixed(9)} ${h}`);
