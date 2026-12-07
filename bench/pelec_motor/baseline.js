// Same binary64 algebra, event bracket and fixture order as the native baseline.
"use strict";
const {abs, min, max, sqrt, sin, cos, trunc, imul} = Math;
function mm(a,b,c,d,n,s) {
  const w = new Float64Array(n*n);
  for (let i=0;i<n;i++) for(let j=0;j<n;j++) {
    let z=0;
    for(let k=0;k<n;k++) z+=a[i*n+k]*b[k*n+j];
    w[i*n+j]=d[i*n+j]+(c[i*n+j]+s*z);
  }
  return w;
}
function flow(m,h,n) {
  const z=new Float64Array(n*n);
  if(h===0) return [z,z];
  let norm=0,scale=0;
  for(const v of m) norm=max(norm,abs(v));
  norm=n*(h*norm);
  while(norm>=.125) {norm*=.5;h*=.5;scale++;}
  const x=Float64Array.from(m,v=>v*h);
  let e=x.slice(),avg=x.map(v=>.5*v),term=x;
  for(let j=2;j<=12;j++) {
    term=mm(term,x,z,z,n,1/j);
    for(let i=0;i<n*n;i++) {e[i]+=term[i];avg[i]+=term[i]*(1/(j+1));}
  }
  for(let j=0;j<scale;j++) {
    avg=mm(avg,e,avg,e.map(v=>.5*v),n,.5);
    e=mm(e,e,e,e,n,1);
  }
  return [e,avg];
}
function solve(a,n) {
  const x=new Float64Array(n-1);
  for(let j=0;j<n-1;j++) {
    let p=j;
    for(let i=j+1;i<n-1;i++) if(abs(a[i*n+j])>abs(a[p*n+j]))p=i;
    for(let k=j;k<n;k++){const v=a[j*n+k];a[j*n+k]=a[p*n+k];a[p*n+k]=v;}
    for(let i=j+1;i<n-1;i++) {
      const f=a[i*n+j]/a[j*n+j];
      for(let k=j+1;k<n;k++)a[i*n+k]-=f*a[j*n+k];
    }
  }
  for(let i=n-2;i>=0;i--) {
    let v=-a[i*n+n-1];
    for(let j=i+1;j<n-1;j++)v-=a[i*n+j]*x[j];
    x[i]=v/a[i*n+i];
  }
  return x;
}
function adv(a,x,n) {
  const y=new Float64Array(n-1);
  for(let i=0;i<n-1;i++) {
    let v=x[i];
    for(let j=0;j<n-1;j++)v+=a[i*n+j]*x[j];
    y[i]=v+a[i*n+n-1];
  }
  return y;
}
function orbit(a,b,e,n,d,q,fs,dcm) {
  const dt=dcm?max(0,(1-d)-q):0,B=flow(b,q/fs,n),E=flow(e,dt/fs,n);
  let all=mm(B[0],a[0],a[0],B[0],n,1);
  if(dcm) {
    all=mm(E[0],all,all,E[0],n,1);
    const row=n===5?1:0;
    for(let i=0;i<n;i++) all[row*n+i]=i<=row?1:0;
  }
  const x=solve(all,n),y=adv(a[0],x,n),z=adv(B[0],y,n);
  return {q,f:z[0]+(n===5?z[1]:0),peak:y[0]+(n===5?y[1]:0),dt,x,y,z,B,E};
}
function mean(a,p,n,d) {
  const z=p.z.slice();
  if(n===5)z[1]=-z[0];else z[0]=0;
  const last=p.dt>0?adv(p.E[0],z,n):p.z;
  for(let j=0;j<n-1;j++)if(abs(last[j]-p.x[j])>=1e-13)throw Error("orbit closure");
  const v=n-2;
  return d*adv(a[1],p.x,n)[v]+(p.q*adv(p.B[1],p.y,n)[v]+p.dt*adv(p.E[1],z,n)[v]);
}
function dcmOrbit(a,b,e,n,d,fs) {
  let lo=0,hi=1-d,fl=orbit(a,b,e,n,d,lo,fs,true).f,fh=orbit(a,b,e,n,d,hi,fs,true).f;
  for(let left=64;left>=0;left--) {
    const g=lo+(hi-lo)*(fl/(fl-fh)),q=left%4!==0&&g>lo&&g<hi?g:lo+.5*(hi-lo);
    const v=orbit(a,b,e,n,d,q,fs,true), f=v.f;
    if(abs(f)<=1.5e-15*max(1,abs(v.peak)))return v;
    if(f>0){lo=q;fl=f;}else{hi=q;fh=f;}
  }
  throw Error("unresolved diode event");
}
function conv(i) {
  const k=i%4,n=k===3?5:3,vin=5+(i%13)*.0625,d=.25+(i%131)/512,fs=45000+(i%19)*250;
  const load=trunc(i/4)%5===0?240+i%31:8+(i%23)*.25,l=.00022,c=.00033,ct=.00015;
  const q=1-d,kk=2*((k===3?l/2:l)/load*fs),kc=k===0?q:k===1?d*(q*q):q*q;
  const m=kk>=kc?(k===0?d:k===1?1/q:d/q):(k===0?2/(1+sqrt(1+4*kk/(d*d))):k===1?.5*(1+sqrt(1+4*(d*d)/kk)):d/sqrt(kk));
  const inv=1/l,ic=1/c,g=-ic/load,u=vin/l;
  const a=k===3?[0,0,0,0,u,0,0,inv,0,0,0,-1/ct,0,0,0,0,0,0,g,0,0,0,0,0,0]:[0,k===0?-inv:0,u,k===0?ic:0,g,0,0,0,0];
  const b=k===3?[0,0,-inv,-inv,u,0,0,0,-inv,0,1/ct,0,0,0,0,ic,ic,0,g,0,0,0,0,0,0]:[0,-inv,k===1?u:0,ic,g,0,0,0,0];
  const e=k===3?[0,0,-1/(l+l),0,vin/(l+l),0,0,1/(l+l),0,-vin/(l+l),1/ct,0,0,0,0,0,0,0,g,0,0,0,0,0,0]:[0,0,0,0,g,0,0,0,0];
  const f=flow(a,d/fs,n);
  let p=orbit(f,b,e,n,d,q,fs,false);
  const continuous=p.f>=0;
  if(!continuous)p=dcmOrbit(f,b,e,n,d,fs);
  return m*vin+(2*mean(f,p,n,d)+(4*p.q+(abs(p.x[0])+Number(continuous))));
}
function pwm(i) {
  const t=6.283185307179586*((i+.25)/50000),amp=.25+.002*(i%127);
  const a=amp*cos(t), b=amp*sin(t),s=max(abs(a),abs(b)),x=a/s,y=.8660254037844386*(b/s),v=-.5*x+y,w=-.5*x-y;
  const hi=max(x,max(v,w)),lo=min(x,min(v,w)),span=hi-lo,gain=s>1/span?1/span:s,z0=.5*(1-gain*span);
  const u=z0+gain*(x-lo), j=z0+gain*(v-lo), k=z0+gain*(w-lo);
  const sector=x>=v?(v>=w?1:x>=w?6:5):(x>=w?2:v>=w?3:4),ra=u-.5,rb=j-.5,rc=k-.5;
  const al=(2/3)*ra-((1/3)*rb+(1/3)*rc),be=.5773502691896258*rb-.5773502691896258*rc,z=((1/3)*ra+(1/3)*rb)+(1/3)*rc;
  const co=cos(.2+.5*t),si=sin(.2+.5*t),d=co*al+si*be,q=co*be-si*al;
  const ial=co*d-si*q,ibe=co*q+si*d,back=z-.5*ial+.8660254037844386*ibe;
  const ba=z+ial,bc=z-.5*ial-.8660254037844386*ibe;
  if(abs(al-a)>=1e-14||abs(be-b)>=1e-14||abs(back-rb)>=1e-14||abs(ba-ra)>=1e-14||abs(bc-rc)>=1e-14)throw Error("inverse mismatch");
  return u+2*j+3*k+.08*sector+.3*d+.7*q+.03*back;
}
function hyp(x,y) {const a=abs(x),b=abs(y),h=max(a,b),r=min(a,b)/h;return h===0?0:h*sqrt(1+r*r);}
const volt=(w,d,q)=>hyp(.12*d-w*(.008*q),.12*q+w*(.004*d+.09));
const cq=d=>sqrt(max(0,30-abs(d)))*sqrt(30+abs(d));
const fac=d=>.09+(.004-.008)*d;
function avail(w,d) {
  const v=volt(w,d,0),s=hyp(.12,w*.008),j=((.12/s)*(w*abs(fac(d))))/50;
  const gap=max(0,((50-v)/50)*(1+v/50)),root=j+hyp(j,sqrt(gap));
  return min(cq(d),gap>0?(gap/root)*(50/s):0);
}
const obj=(w,d)=>abs(fac(d))*avail(w,d);
function golden(w,a,b) {
  const lo=.3819660112501051,hi=.6180339887498949;
  let c=a+lo*(b-a),d=a+hi*(b-a),fc=obj(w,c),fd=obj(w,d);
  for(let j=0;j<80&&a!==b&&c!==d;j++) {
    if(fc<fd){a=c;c=d;fc=fd;d=a+hi*(b-a);fd=obj(w,d);}
    else{b=d;d=c;fd=fc;c=a+lo*(b-a);fc=obj(w,c);}
  }
  return fc>fd?c:d;
}
function envelope(w) {
  const s=((.004-.008)*30)/.09;
  let d=30*((2*s)/(1+hyp(1,2.8284271247461903*s))),q=cq(d);
  if(volt(w,d,q)<=50)return [d,q];
  const ws=w*.004,wf=w*.09,k=hyp(.12,ws),bottom=wf*(.12/k),center=(wf/k)*(-ws/k);
  const rad=(50/k)*sqrt(((50-bottom)/50)*(1+bottom/50)),a=max(-30,center-rad),b=min(30,center+rad),z=-.09/(.004-.008);
  d=golden(w,a,z>a&&z<b?z:b);
  if(z>a&&z<b){const t=golden(w,z,b);if(obj(w,d)<=obj(w,t))d=t;}
  return [d,fac(d)<0?-avail(w,d):avail(w,d)];
}
function mtpa(goal) {
  const dl=.004-.008,base=(goal/6)/.09,a=abs((dl/.09)*base);
  let lo=0,hi=a<1?a*a:sqrt(a),y=0;
  for(let i=86;i>=0;i--) {
    y=lo+.5*(hi-lo);const z=1+y;
    if(i===0||y===lo||y===hi)break;
    if(sqrt(y)*(z*sqrt(z))<a)lo=y;else hi=y;
  }
  const q=base/(1+y);return [((dl*q)*q)/(.09*(1+y)),q];
}
function motor(i) {
  const speed=i%503,goal=1+(i%119)*.09375,w=4*speed,[d0,q0]=mtpa(goal),[d,q]=envelope(w);
  const t=6*q*fac(d),amps=hyp(d,q),v=volt(w,d,q),p=t*speed,loss=(1.5*.12)*(amps*amps);
  if(abs(6*q0*fac(d0)-goal)>1e-13||amps>30.0000000000001||v>50.0000000000001)throw Error("motor limits");
  return q0-.5*d0+t+.2*q+.3*(p/(p+loss));
}
function sweep(f,n) {
  let sum=0;
  for(let i=0;i<n;i++)sum=(sum+imul(1+i%1021,trunc(f(i)*10000+.123456789)))>>>0;
  return sum;
}
// 500 untimed short calls per kernel, then one full untimed call at the measured sizes.
let warm=0;
for(let j=0;j<500;j++) warm=(warm+sweep(conv,8)+sweep(pwm,64)+sweep(motor,64))>>>0;
if(!warm)throw Error("empty warmup");
const a0=sweep(conv,20000),b0=sweep(pwm,50000),c0=sweep(motor,15000);
const now=()=>Math.round(performance.now()*1e6);
const s=now(),a=sweep(conv,20000),m=now(),b=sweep(pwm,50000),e=now(),c=sweep(motor,15000),f=now();
if(a!==a0||b!==b0||c!==c0)throw Error("unstable checksum");
console.log(m-s,e-m,f-e,a,b,c);
