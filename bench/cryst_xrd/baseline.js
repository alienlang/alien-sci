'use strict';
// Matched binary64 baseline, with bounded native Number indices and no BigInt.
const {performance} = require('node:perf_hooks');
const {PI: pi, sin, cos, exp, sqrt, abs, hypot, atan2, trunc, round} = Math;
const sq = x => x*x;
const ff = [
  [6.2915,3.0353,1.9891,1.541,2.4386,32.3337,.6785,81.6937,1.1407],
  [13.338,7.1676,5.6158,1.6735,3.5828,.247,11.3966,64.8126,1.191],
  [6.4202,1.9002,1.5936,1.9646,3.0387,.7426,31.5472,85.0886,1.1151],
  [3.0485,2.2868,1.5463,.867,13.2771,5.7011,.3239,32.9089,.2508]
];
function sumErr(a,b,s) { const v=s-a; return (a-(s-v))+(b-v); }
const complement=(s,e)=>(pi/2-.5*s)+(6.123233995736766e-17-.5*e);
const gap=(a,b,c)=>.5*(a<b?a+(b-c):b+(a-c));
function cell(a,b,c,alpha,beta,gamma) {
  const sg=sin(gamma), cb=beta===pi/2?0:cos(beta), cg=gamma===pi/2?0:cos(gamma);
  const ab=alpha+beta, sum=ab+gamma, s=.5*sum, err=sumErr(alpha,beta,ab);
  const t=s<=pi/2?s:2*complement(s,.5*(err+sumErr(ab,gamma,sum)));
  const d=.5*(alpha-beta), gh=.5*gamma, ortho=alpha===pi/2&&beta===pi/2;
  const y=ortho?0:gamma===pi/2?(alpha===pi/2?0:cos(alpha)):gamma<pi/2?
    2*(cb*sq(sin(gh))-sin(.5*ab)*sin(d)):2*(sin(complement(ab,err))*cos(d)-cb*sq(cos(gh)));
  const z=ortho?c:c*(sqrt(4*sin(t)*sin(gap(beta,gamma,alpha))*(sin(gap(alpha,gamma,beta))*sin(gap(alpha,beta,gamma))))/sg);
  return [a,b*cg,b*sg,c*cb,c*(y/sg),z];
}
const fcc=[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]];
const al=[[0,0,.3522],[0,0,-.3522],[0,0,.8522],[0,0,.1478]];
const ox=[[.306,0,.25],[0,.306,.25],[-.306,-.306,.25],[-.306,0,.75],[0,-.306,.75],[.306,.306,.75]];
function motif(el,coords,[x,y,z],b) { return coords.map(a=>[el,a[0]+x,a[1]+y,a[2]+z,b]); }
const zero=[0,0,0], center=[zero,[2/3,1/3,1/3],[1/3,2/3,2/3]];
const phases=[
  [cell(5.431,5.431,5.431,pi/2,pi/2,pi/2),motif(0,fcc,zero,0).concat(motif(0,fcc,[.25,.25,.25],0))],
  [cell(3.615,3.615,3.615,pi/2,pi/2,pi/2),motif(1,fcc,zero,0)],
  [cell(4.759,4.759,12.991,pi/2,pi/2,2*pi/3),center.flatMap(t=>motif(2,al,t,.35).concat(motif(3,ox,t,.5)))],
];
const cells=Array.from({length:4},(_,i)=>cell(4.1+.1*i,5.3,6.7,1.02,1.28+.03*i,1.39));
function reciprocal([a,b,c,d,e,f]) {
  const ax=2*pi/a, by=2*pi/c, cz=2*pi/f, ay=-b*ax/c, az=-(d*ax+e*ay)/f, bz=-e*by/f;
  return [ax,ay,by,az,bz,cz];
}
const frac=x=>x-trunc(x);
function power(sites,h,k,l,s) {
  let re=0, im=0, er=0, ei=0;
  for(const [el,x,y,z,b] of sites) {
    let p=frac(frac(h*frac(x))+frac(k*frac(y))+frac(l*frac(z)));
    if(p>.5) p-=1;
    if(p<-.5) p+=1;
    const c=ff[el], f=(c[0]*exp(-c[4]*s)+c[1]*exp(-c[5]*s)+c[2]*exp(-c[6]*s)+c[3]*exp(-c[7]*s)+c[8])*exp(-b*s);
    const rr=p===0?1:abs(p)===.5?-1:abs(p)===.25?0:cos(2*pi*p);
    const ii=p===0||abs(p)===.5?0:p===.25?1:p===-.25?-1:sin(2*pi*p);
    const u=f*rr-er,v=f*ii-ei,nr=re+u,ni=im+v;
    er=(nr-re)-u; ei=(ni-im)-v; re=nr; im=ni;
  }
  return sq(re)+sq(im);
}
function mergeSort(a,tmp,l,r) {
  if(r-l<2) return;
  const m=(l+r)>>>1;
  mergeSort(a,tmp,l,m); mergeSort(a,tmp,m,r);
  let i=l,j=m;
  for(let k=l;k<r;k++) tmp[k]=(i<m&&(j===r||a[i][0]<=a[j][0]))?a[i++]:a[j++];
  for(let k=l;k<r;k++) a[k]=tmp[k];
}
function extent(len,s,w) { const x=2*s*len/w; return trunc(x+1e-12*(1+x)); }
function pattern([c,sites],wave,n) {
  const [ax,ay,by,az,bz,cz]=reciprocal(c), s=sin(50*pi/180);
  const hm=extent(c[0],s,wave),km=extent(sqrt(sq(c[1])+sq(c[2])),s,wave),lm=extent(sqrt(sq(c[3])+sq(c[4])+sq(c[5])),s,wave);
  const a=[];
  for(let h=0;h<=hm;h++) for(let k=-km;k<=km;k++) for(let l=-lm;l<=lm;l++) {
    if(h===0&&(k<0||(k===0&&l<=0))) continue;
    const v=sqrt(sq(ax*h)+sq(ay*h+by*k)+sq(az*h+bz*k+cz*l))/(4*pi),t=v*wave;
    if(t<=0||t>=1) continue;
    const ang=atan2(t,sqrt((1-t)*(1+t)))*(360/pi);
    if(ang<10||ang>100) continue;
    const f=power(sites,h,k,l,sq(v)),t2=sq(t);
    if(f>1e-26) a.push([ang,2*f*(1+sq(1-2*t2))/(t2*sqrt((1-t)*(1+t)))]);
  }
  mergeSort(a,Array(a.length),0,a.length);
  let m=0;
  for(let i=0;i<a.length;i++) {
    if(m>0&&a[i][0]-a[m-1][0]<=1e-9) a[m-1][1]+=a[i][1];
    else a[m++]=a[i];
  }
  const ga=.65*.9394372786996513/.17,lo=.35*.6366197723675814/.17;
  let sum=0;
  for(let i=0;i<n;i++) {
    const x=10+.0225*i;
    let y=0;
    for(let j=0;j<m;j++) {
      const u=sq((x-a[j][0])/.17);
      y+=a[j][1]*(ga*exp(-2.772588722239781*u)+lo/(1+4*u));
    }
    sum+=(1+i%17)*y;
  }
  return sum;
}
function powder(n,points) {
  let s=0;
  for(let i=0;i<n;i++) {
    const wave=1.540598+.00001*i;
    let v=0; for(const p of phases) v+=pattern(p,wave,points); s+=v;
  }
  return s;
}
function diff(i,a,b,c,d) { return ((i*a+b)%1009)/1009-((i*c+d)%1009)/1009; }
function image(c,x,y,z) {
  x-=round(x); y-=round(y); z-=round(z);
  let best=Infinity;
  for(let i=-1;i<=1;i++) for(let j=-1;j<=1;j++) for(let k=-1;k<=1;k++) {
    const u=x+i,v=y+j,w=z+k,d=sq(c[0]*u+c[1]*v+c[3]*w)+sq(c[2]*v+c[4]*w)+sq(c[5]*w);
    if(d<best) best=d;
  }
  return sqrt(best);
}
function pairs(n) {
  let s=0;
  for(let i=0;i<n;i++) {
    const c=cells[i&3],b=reciprocal(c),d=image(c,diff(i,17,29,37,11),diff(i,31,7,67,3),diff(i,41,5,73,19));
    s+=d+.125*(b[0]+b[1]+b[3]+b[2]+b[4]+b[5]);
  }
  return s;
}
function graphene(x,y) {
  const u=.8660254037844386*x,v=1.5*y,d=abs(u)-2.0943951023931953;
  const r=abs(d)<.125?-4*sin(.5*(abs(u)+2.0943951023931953))*sin(.5*d):1+2*cos(u);
  return hypot(r-2*sq(sin(.5*v)),sin(v));
}
const bin=x=>trunc((x+12.51)/.3967);
function dos(n) {
  const h=new Int32Array(320),step=2*pi/n;
  for(let i=0;i<n;i++) for(let j=0;j<n;j++) {
    const x=step*i-pi,y=step*j-pi,z=step*((i*31+j*17)%n)-pi;
    const g=graphene((x-y)*.5773502691896258,(x+y)/3),u=y+z,v=x+z,w=x+y;
    const a=cos(.5*(u-x)),b=cos(.5*(v-y)),c=cos(.5*(w-z));
    h[bin(-g)]++; h[64+bin(g)]++; h[128+bin(-2*(cos(x)+cos(y)+cos(z)))]++;
    h[192+bin(-8*(cos(.5*u)*cos(.5*v)*cos(.5*w)))]++; h[256+bin(-4*(a*b+b*c+c*a))]++;
  }
  let s=0; for(let i=0;i<320;i++) s+=(i+1)*h[i]; return s;
}
const gn=[.1252334085114689,.3678314989981802,.5873179542866175,.7699026741943047,.9041172563704749,.9815606342467192];
const gw=[.24914704581340277,.2334925365383548,.20316742672306592,.16007832854334622,.10693932599531843,.04717533638651183];
const scales=[.0001,.001,.01,.1,1,10,100,1000];
function cvNode(t,y) {
  const x=t*y,z=sq(x); let u;
  if(x<.5) u=1-.5*x+z*(.08333333333333333+z*(-.001388888888888889+z*(.00003306878306878307+z*(-8.267195767195768e-7+z*(2.08767569878681e-8+z*(-5.284190138687493e-10+z*1.338253653068468e-11))))));
  else { const e=exp(-x); u=x*e/(1-e); }
  return sq(t)*(u*(u+x));
}
function cv(y) {
  if(y>=50) { const z=1/y; return 233.78181848160585*(sq(z)*z); }
  if(y<.01) { const z=sq(y); return 3*(1+z*(-.05+z*(.0017857142857142857-z*.00005511463844797178))); }
  const n=trunc(1+.5*y), step=1/n,half=.5*step;
  let sum=0;
  for(let i=0;i<n;i++) {
    const m=step*(.5+i);
    let v=0;
    for(let j=0;j<6;j++) { const d=half*gn[j]; v+=gw[j]*(cvNode(m-d,y)+cvNode(m+d,y)); }
    sum+=v;
  }
  return 9*(half*sum);
}
function heat(n) {
  let s=0; for(let i=0;i<n;i++) s+=cv(1/(scales[trunc(i/1250)]*(1+.0072*(i%1250)))); return s;
}
// Exercise all hot branches, including quadrature, before taking the first measurement.
let warm=powder(1,4000)+pairs(500)+dos(20)+heat(500);
for(let i=0;i<500;i++) warm+=powder(1,4)+pairs(4)+dos(4)+cv(1+(i%47));
if(!(warm>0)) process.exit(1);
const ns=()=>round(performance.now()*1e6);
const t0=ns(), a=round(.01*powder(50,4000));
const t1=ns(), b=round(1000*pairs(25000));
const t2=ns(), d=dos(200)+round(1000*heat(10000)),t3=ns();
console.log(t1-t0,t2-t1,t3-t2,a,b,d);
