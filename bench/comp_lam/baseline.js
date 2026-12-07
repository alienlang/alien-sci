'use strict';
const {performance} = require('node:perf_hooks');
const {sqrt, sin, cos, min, abs, pow, PI} = Math;
const sq = x => x*x;

// Reuse the fixed numerical workspaces across all calls, including warmup.
const a = new Float64Array(36), b = new Float64Array(6), scale = new Float64Array(6);
const chol = new Float64Array(36), pack = new Float64Array(18), q = new Float64Array(6);
const ct = new Float64Array(8), st = new Float64Array(8);
const index = new Int8Array([0,2,4,2,1,5,4,5,3]);

function solve() {
    for (let i=0; i<6; ++i) scale[i]=sqrt(a[7*i]);
    for (let i=0; i<6; ++i) for (let j=0; j<=i; ++j) {
        let x=i===j?1:a[6*i+j]/scale[i]/scale[j];
        for (let k=0; k<j; ++k) x-=chol[6*i+k]*chol[6*j+k];
        chol[6*i+j]=i===j?sqrt(x):x/chol[7*j];
    }
    for (let i=0; i<6; ++i) {
        let x=b[i]/scale[i];
        for (let j=0; j<i; ++j) x-=chol[6*i+j]*b[j];
        b[i]=x/chol[7*i];
    }
    for (let i=5; i>=0; --i) {
        let x=b[i];
        for (let j=i+1; j<6; ++j) x-=chol[6*j+i]*b[j];
        b[i]=x/chol[7*i];
    }
    for (let i=0; i<6; ++i) b[i]/=scale[i];
}

function root(a, b) {
    const h=0.5*b, d=sqrt(sq(h)+a);
    return h<0?(d-h)/a:1/(d+h);
}

function laminate(i) {
    const e=12+0.01*(i%23), d=1-0.04*3/e, q1=e/d, q2=3/d, q12=0.2*q2, g=1.1;
    const u=q1-q12-2*g, v=q2-q12-2*g;
    pack.fill(0);
    for (let j=0; j<8; ++j) {
        const th=0.08*(j-3)+0.002*(i%37), c=cos(th), s=sin(th);
        ct[j]=c; st[j]=s;
        const x=sq(c), y=sq(s), z=c*s, w=(u+v)*sq(z), mid=(j-7.5)*0.05;
        q[0]=q1*x+q2*y-w; q[1]=q1*y+q2*x-w; q[2]=q12+w;
        q[3]=g+w; q[4]=z*(u*x-v*y); q[5]=z*(u*y-v*x);
        for (let k=0; k<6; ++k) {
            pack[k]+=0.1*q[k];
            pack[12+k]+=0.1*(sq(mid)+sq(0.05)/12)*q[k];
        }
    }
    for (let j=0; j<6; ++j) for (let k=0; k<6; ++k)
        a[6*j+k]=pack[6*((j/3|0)+(k/3|0))+index[3*(j%3)+(k%3)]];
    const th=0.025*(i%65), c=cos(th), s=sin(th);
    b[0]=sq(c); b[1]=sq(s); b[2]=c*s; b[3]=b[4]=b[5]=0;
    solve();
    let wu=1e100, hh=1e100;
    for (let j=0; j<16; ++j) {
        const k=j<8?j:15-j;
        const x=sq(ct[k]), y=sq(st[k]), z=ct[k]*st[k];
        const e1=x*b[0]+y*b[1]+z*b[2], e2=y*b[0]+x*b[1]-z*b[2];
        const s1=q1*e1+q12*e2, s2=q12*e1+q2*e2;
        const tau=g*(2*z*(b[1]-b[0])+(x-y)*b[2])/3;
        const a0=s1/sqrt(80), b0=s2/sqrt(35);
        const tw=root(sq(a0)+sq(b0)-0.8*a0*b0+sq(tau),-0.025*s1+(2/35)*s2);
        const ft=s1>=0?sqrt(sq(s1/10)+sq(tau)):-s1/8;
        const mc=s2<0?root(sq(s2/4)+sq(tau),(sq(7/4)-1)*(s2/7)):1/sqrt(sq(s2/5)+sq(tau));
        const hh0=ft>0?min(1/ft,mc):mc;
        wu=min(wu,tw); hh=min(hh,hh0);
    }
    return a[0]+a[21]+(wu+hh);
}

function plate(i) {
    const a=1+0.013*(i%23), b=1+0.009*(i%17), d1=1+0.03*(i%13), d2=0.8+0.02*(i%11), q=1+0.01*(i%31);
    let w=0,mx=0,my=0,mxy=0,cr=1e100;
    for (let m=1; m<=25; ++m) {
        const u=PI*m, kx=u/a, x=sq(kx), sx=sin(u*0.41), cx=cos(u*0.41);
        for (let n=1; n<=25; ++n) {
            const v=PI*n, ky=v/b, y=sq(ky), k=d1*sq(x)+1.68*x*y+d2*sq(y);
            cr=min(cr,k/(x+0.2*y));
            if (m%2 && n%2) {
                const g=((q*(4/u))*(4/v))/k, t=g*sx*sin(v*0.37);
                w+=t; mx+=(d1*x+0.22*y)*t; my+=(0.22*x+d2*y)*t;
                mxy-=0.62*g*kx*ky*cx*cos(v*0.37);
            }
        }
    }
    return (w+0.001*(mx+my+mxy))+0.01*cr;
}

const nodes=new Float64Array([.9956571630258081,.9739065285171717,.9301574913557082,.8650633666889845,
    .7808177265864169,.6794095682990244,.5627571346686047,.4333953941292472,.2943928627014602,.1488743389816312]);
const weights=new Float64Array([.011694638867371874,.03255816230796473,.054755896574352,.07503967481091995,
    .09312545458369761,.10938715880229764,.12349197626206585,.13470921731147333,.14277593857706008,.1477391049013385]);
const gauss=new Float64Array([.06667134430868814,.1494513491505806,.21908636251598204,.26926671930999635,.29552422471475287]);

function density(x,load,kind) {
    const u=1-x;
    const g=kind%2===0?(2+x)*(.886+x*(4.64+x*(-13.32+x*(14.72-5.6*x))))/(u*sqrt(u)):
        3*sqrt(x)*(1.99-x*u*(2.15+x*(-3.93+2.7*x)))/((2+4*x)*u*sqrt(u));
    const k=load*g, numerator=kind>=2?.82*(45-k):1;
    return numerator/(1e-8*pow(.82*k,2.7));
}

function fracture(i) {
    const a=.27+.001*(i%31), b=a+.07+.001*(i%17), load=1.8+.03*(i%19);
    const mid=(a+b)*.5, h=(b-a)*.5, kind=i%4;
    let k=.1494455540029169*density(mid,load,kind), g=0;
    for (let j=0; j<10; ++j) {
        const t=h*nodes[j], y=density(mid-t,load,kind)+density(mid+t,load,kind);
        k+=weights[j]*y;
        if (j%2) g+=gauss[j>>1]*y;
    }
    if (abs(k-g)>1.2e-14*k) throw Error('quadrature exceeded one panel');
    return (h*k)*1e-7;
}

function sweep(f,n) {
    let sum=0;
    for (let i=0; i<n; ++i) sum+=Math.trunc(1e7*f(i)+.123456789);
    if (!Number.isSafeInteger(sum)) throw Error('non-native checksum');
    return sum;
}

const ns=[], sums=[];
for (const [fn,n] of [[laminate,5000],[plate,400],[fracture,10000]]) {
    for (let k=0; k<500; ++k) sweep(fn,16);
    const warm=sweep(fn,n), start=performance.now(), sum=sweep(fn,n);
    ns.push(Math.round((performance.now()-start)*1e6));
    if (warm!==sum) throw Error('unstable checksum');
    sums.push(sum);
}
console.log(...ns,...sums);
