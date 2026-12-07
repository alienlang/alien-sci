// Matched scalar turbomachinery workloads. Number and uint32 operations only.
'use strict';
const {performance} = require('node:perf_hooks');
const {abs, exp, log, max, pow, sqrt} = Math;
const g = 1.4, gas = 287.05;
function sq(x) { return x*x; }
function delta(x) { return (x-1)*(x+1); }
function ensure(x) { if (!x) throw new Error('nonphysical benchmark point'); }

function fan(i) {
    const pa=37000, ta=240, fpr=1.52, lhv=43000000;
    const m=.55+((i*37)%997)*.0003, opr=24+((i*73)%991)*.012;
    const bpr=5+((i*107)%983)*.006, t4=1550+((i*151)%977)*.25;
    const a=(g-1)/g, cp=gas/a, v0=m*sqrt(g*(gas*ta));
    const th=1+.5*(g-1)*sq(m), t2=ta*th, p2=.99*pow(th,1/a);
    const t13=t2*pow(fpr,a/.91), p13=p2*fpr, t3=t13*pow(opr/fpr,a/.90), p3=p2*opr, p4=p3*.95;
    const wc=cp*(t3-t13), wf=cp*(t13-t2), f=cp*(t4-t3)/(lhv-cp*t4);
    const wt=(wc+(1+bpr)*wf)/(1+f), t5=t4-wt/cp;
    const p5=p4*pow(t5/t4,1/(a*.92)), j9=cp*(t5*(1-pow(p5,-a))), j19=cp*(t13*(1-pow(p13,-a)));
    const v9=sqrt(2*j9), v19=sqrt(2*j19), t9=t5-j9/cp, t19=t13-j19/cp;
    const force=((1+f)*v9+bpr*v19)-(1+bpr)*v0;
    const heat=f*lhv, useful=force*v0;
    const jet=useful+.5*((1+f)*sq(v9-v0)+bpr*sq(v19-v0));
    const tsfc=f/force, eth=jet/heat, ep=useful/jet, eo=useful/heat;
    ensure(Number.isFinite(force) && force>0 && eth>0 && ep>0 && eo>0);
    return force+1e6*tsfc+100*f+100*(eth+ep+eo)+(t2+t3+t4+t5+t13+t9+t19)/32
        +(pa*p2+pa*p3+pa*p4+pa*p5+pa*p13)/1e5+(v0+v9+v19)/16+(wc+wf+wt)/1e3;
}

function stage(i) {
    const t00=290, u=220+((i*13)%997)*.04, cx=158+((i*11)%997)*.026;
    const ct1=.28*u, ct2=.72*u, turn=ct2-ct1, work=u*turn, cx2=sq(cx);
    const w1=sqrt(cx2+sq(ct1-u)), w2=sqrt(cx2+sq(ct2-u));
    const ke1=.5*(cx2+sq(ct1)), ke2=.5*(cx2+sq(ct2)), df=(1-w2/w1)+.5*((turn/w1)/1.2);
    const e=g/(g-1), cp=e*gas, gr=g*gas, dt=work/cp, rows=new Float64Array(48);
    let p=1, t0=t00;
    for (let j=0;j<12;++j) {
        const t=t00+(j+1)*dt, pi=pow(1+dt/t0,e*.91), k=4*j;
        const r1=w1/sqrt(gr*(t0-ke1/cp)), r2=w2/sqrt(gr*(t-ke2/cp));
        rows[k]=t; rows[k+1]=pi; rows[k+2]=r1; rows[k+3]=r2;
        ensure(t>0 && Number.isFinite(pi) && Number.isFinite(r1) && Number.isFinite(r2));
        p*=pi; t0=t;
    }
    const frac=12*dt/t00, x=((g-1)/g)*log(p);
    const dis=abs(x)<.0001 ? expOne(x) : exp(x)-1;
    let acc=0;
    for (let k=0;k<48;k+=4) acc+=rows[k]/64+8*rows[k+1]+rows[k+2]+rows[k+3];
    return acc+12*work/1e3+4*p+64*(dis/frac)+32*df;
}

function logOne(x) {
    const u=1+x;
    return u===1 ? x : log(u)-((u-1)-x)/u;
}
function expOne(x) { return x<.0001 ? x*(1+x*(.5+x*(1/6+x/24))) : exp(x)-1; }
function theta(m) { return 1+.5*(g-1)*sq(m); }
function pressure(m) { return exp(-g*(logOne((g-1)*(.5*sq(m)))/(g-1))); }
function sonic() { return pressure(1)*sqrt(theta(1)); }
function logArea(m) {
    const d=delta(m), k=(g-1)/(g+1);
    if (abs(d)>=.125) return .5*(logOne(k*d)/k)-log(m);
    let sum=0,kp=k,term=sq(d);
    for (let j=2;j<=18;++j) { sum+=term*((1-kp)/j); kp*=k; term*=-d; }
    return .5*sum;
}
function invert(target,sup,sf) {
    if (target<=0) return 1;
    const step=sqrt(target*(.5*(g+1)));
    let lo=sup?1:1e-12, hi=sup?10000:1;
    let m=sup ? 1+step : max(lo,step<.4 ? 1-step : sf*exp(-target));
    for (let j=80;;--j) {
        const err=logArea(m)-target, y=m-(err*m*theta(m))/delta(m);
        if (sup ? err<0 : err>0) lo=m; else hi=m;
        const mid=lo+.5*(hi-lo);
        if (j===0 || err===0 || m===y || mid===lo || mid===hi) return m;
        m=y>lo && y<hi ? y : mid;
    }
}
function shockLog(m) {
    const d=delta(m), a=.5*(g-1), k=a/(1+a), b=1+k;
    if (d<.1) {
        let sum=0,kp=sq(k),v=sq(b),powers=1+b+v,term=d*sq(d);
        for (let j=3;j<=18;++j) {
            const c=1-.5*((1+k)*kp+(1-k)*powers);
            sum+=term*(c/j); v*=1+k; kp*=k; powers+=v; term*=-d;
        }
        return sum;
    }
    const v=sq(m), dm2=(-d)*(1+g*v)/(g*v-a);
    return logOne(b*d)+(g/(g-1))*logOne((a*dm2)/theta(m));
}
function shockRoot(hi,goal) {
    let lo=1;
    for (let j=60;;--j) {
        const m=lo+.5*(hi-lo);
        if (j===0 || m===lo || m===hi) return m;
        const z=shockLog(m), d=((m-1)/m)*(m+1);
        const slope=(-2*g)*sq(d)/((theta(m)/m)*(2*g*sq(m)-(g-1)));
        const candidate=m-(z-goal)/slope;
        if (z>goal) lo=m; else hi=m;
        if (z===goal) return m;
        if (candidate>lo && candidate<hi) {
            const y=shockLog(candidate);
            if (y===goal || sq(y-goal)<2.5e-31) return candidate;
            if (y>goal) lo=candidate; else hi=candidate;
        }
    }
}
function nozzle(i) {
    const tf=450, area=.8;
    const ar=1+((i*91)%4093)*.0015, pb=.025+((i*157)%4091)*.000236;
    const sc=area*(sqrt(g)/(sqrt(gas)*sqrt(tf))), sf=sonic(), la=log(ar);
    const onset=pressure(invert(la,false,sf));
    let pe=pb, flow=sc*sf, total=1, mt=1, ms=0, as=0, me, kind;
    if (pb>=onset) {
        kind=1;
        me=sqrt(2*(expOne((-(g-1)/g)*log(pb))/(g-1)));
        if (pb!==onset) { mt=invert(logArea(me)-la,false,sf); flow=sc*((ar*pb)*(me*sqrt(theta(me)))); }
    } else {
        me=invert(la,true,sf); pe=pressure(me);
        const shockExit=pe*(1+(2*g/(g+1))*delta(me));
        if (pb>=shockExit) {
            kind=2;
            const x2=sq((sf/ar)/pb), mex=sqrt((2*x2)/(1+sqrt(1+2*(g-1)*x2)));
            const pp=pressure(mex);
            ms=shockRoot(me,log(pb/pp)); total=exp(shockLog(ms)); as=exp(logArea(ms));
            me=mex; pe=total*pp;
        } else { kind=pb>pe ? 3 : pb<pe ? 5 : 4; }
    }
    const te=tf/theta(me);
    ensure(pe>0 && mt>0 && me>0 && te>0 && Number.isFinite(flow));
    return kind+2*mt+4*me+8*pe+te/64+100*flow+as/8+4*ms+16*total;
}

function sweep(kernel,count) {
    let h=1;
    for (let i=0;i<count;++i) h=(Math.imul(h,1664525)+(1000*kernel(i)+.5|0))>>>0;
    return h;
}
// Warm the real kernels repeatedly before reading the timer, including every solver branch in the fixture.
for (let k=0;k<8;++k) ensure(sweep(fan,512)^sweep(stage,512)^sweep(nozzle,512));
let t=performance.now(); const f=sweep(fan,25000), a=performance.now()-t;
t=performance.now(); const s=sweep(stage,5000), b=performance.now()-t;
t=performance.now(); const n=sweep(nozzle,20000), c=performance.now()-t;
console.log(`${a.toFixed(9)} ${f} ${b.toFixed(9)} ${s} ${c.toFixed(9)} ${n}`);
