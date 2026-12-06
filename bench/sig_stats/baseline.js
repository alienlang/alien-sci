// Standalone V8 baseline. Uses the same scalar data layout as the C arm, with Float64Array.
'use strict';
const {performance} = require('node:perf_hooks');
const N=65536, S=1024, K=7, P=32, M=8192, C=8, PI=Math.PI;
const V = n => new Float64Array(n);
const step = s => (Math.imul(s,1664525)+1013904223) >>> 0;
const uniform = s => (s >>> 16)/32768 - 1;
function fixture(ica) {
    const x=V(N), a=V(C);
    let r=ica ? 731128 : 141087;
    if (!ica) {
        for (let i=0;i<N;i++) { r=step(r); x[i]=uniform(r)+((i&63)<32 ? .5 : -.5); }
    } else for (let i=0;i<N;i+=C) {
        let sum=0;
        for (let j=0;j<C;j++) {
            r=step(r); const u=uniform(r);
            a[j]=[u, u*(u*u), u<.1 ? -.9 : 1.1, u<-.8 ? -1.4 : u>.8 ? 1.4 : .1*u][j&3];
            sum+=a[j];
        }
        for(let j=0;j<C;j++) x[i+j]=a[j]+(.1+.0078125*j)*sum;
    }
    return x;
}
function dot(a,b,i,j,n) {
    let r=0; for(let k=0;k<n;k++) r+=a[i+k]*b[j+k]; return r;
}
function maxabs(x) {
    let r=0; for(let i=0;i<x.length;i++) r=Math.max(r,Math.abs(x[i])); return r;
}
function fold(h,x,s) {
    const v=x*s;
    if (!Number.isFinite(v)) throw Error('nonfinite checksum input');
    return (Math.imul(h,1664525)^Math.trunc(v+(v<0 ? -.5 : .5))) >>> 0;
}
function hash(h,x,s) {
    for(let i=0;i<x.length;i++) h=fold(h,x[i],s); return h;
}
function plan(n) {
    const c=V(n/2),s=V(n/2);
    for(let i=0;i<n/2;i++) { const p=2*PI*i/n;c[i]=Math.cos(p);s[i]=Math.sin(p); }
    return [c,s];
}
function fft(r,u,c,s,inv) {
    const n=r.length;
    for(let i=1,j=0;i<n;i++) {
        let b=n/2;while(j&b) {j^=b;b>>=1;} j^=b;
        if(i<j){let q=r[i];r[i]=r[j];r[j]=q;q=u[i];u[i]=u[j];u[j]=q;}
    }
    for(let k=1;k<n;k*=2) for(let i=0;i<n;i+=2*k) for(let j=0;j<k;j++) {
        const t=j*n/(2*k),a=i+j,b=a+k,si=inv?s[t]:-s[t];
        const re=c[t]*r[b]-si*u[b],im=c[t]*u[b]+si*r[b];
        r[b]=r[a]-re;u[b]=u[a]-im;r[a]+=re;u[a]+=im;
    }
}
function welch(x) {
    const w=V(S),r=V(S),u=V(S),p=V(S/2+1),[c,s]=plan(S),scale=maxabs(x);
    for(let i=0;i<S;i++)w[i]=.5-.5*Math.cos(2*PI*i/S);
    const norm=(N/(S/2)-1)*dot(w,w,0,0,S);
    for(let k=0;k+S<=N;k+=S/2) {
        let mean=0;
        for(let j=0;j<S;j++)mean+=x[k+j]/scale;
        mean/=S;
        for(let j=0;j<S;j++){r[j]=w[j]*(x[k+j]/scale-mean);u[j]=0;}
        fft(r,u,c,s,false);
        for(let j=0;j<=S/2;j++)p[j]+=r[j]*r[j]+u[j]*u[j];
    }
    for(let i=0;i<=S/2;i++)p[i]=scale*((p[i]*(i&&i!==S/2 ? 2 : 1)/norm)*scale);
    return p;
}
function bisect(d,e,rank) {
    let lo=-.5,hi=.5;
    for(let b=0;b<62;b++){
        const m=(lo+hi)*.5;if(m===lo||m===hi)return m;
        let q=1,count=0;
        for(let i=0;i<S;i++){q=d[i]-m-(i ? e[i-1]*e[i-1]/q : 0);if(Math.abs(q)<1e-100)q=-1e-100;if(q<0)count++;}
        if(count>rank)hi=m;else lo=m;
    }
    return (lo+hi)*.5;
}
function dpss() {
    const d=V(S),e=V(S-1),ker=V(S),v=V(K*S),ld=V(S),y=V(S),rat=V(K);
    for(let i=0;i<S;i++){
        const z=(S-1-2*i)/S,p=PI*i;
        d[i]=(z*z)*(.25*Math.cos(8*PI/S));
        if(i+1<S)e[i]=.5*((i+1)*(S-1-i)/(S*S));
        ker[i]=i?2*Math.sin(p*(8/S))/p:8/S;
    }
    for(let k=0;k<K;k++){
        const mu=bisect(d,e,S-1-k)+2e-15,x=v.subarray(k*S,(k+1)*S);
        for(let i=0;i<S;i++){
            const q=d[i]-mu-(i?e[i-1]*e[i-1]/ld[i-1]:0);
            ld[i]=Math.abs(q)<1e-30?(q<0?-1e-30:1e-30):q;
            x[i]=((i+1)*(k+257)%1009)/504-1;
        }
        for(let t=0;t<5;t++){
            for(let i=0;i<S;i++) y[i]=x[i]-(i?e[i-1]*(y[i-1]/ld[i-1]):0);
            for(let i=S-1;i>=0;i--)x[i]=(y[i]-(i+1<S?e[i]*x[i+1]:0))/ld[i];
            for(let i=0;i<S/2;i++){
                const j=S-1-i;x[i]=.5*(x[i]+(k&1?-x[j]:x[j]));x[j]=k&1?-x[i]:x[i];
            }
            for(let p=0;p<2;p++)for(let j=k&1;j<k;j+=2){
                const h=dot(x,v,0,j*S,S);for(let i=0;i<S;i++)x[i]-=h*v[j*S+i];
            }
            const q=1/Math.sqrt(dot(x,x,0,0,S));for(let i=0;i<S;i++)x[i]*=q;
        }
        let sum=0,c=0;
        for(let i=0;i<S;i++){const q=ker[i]*dot(x,x,0,i,S-i)-c,a=sum+q;c=(a-sum)-q;sum=a;}
        rat[k]=Math.min(sum,.9999999999999999);
    }
    return rat;
}
function burg(x) {
    const f=V(N),b=V(N),t=V(P),a=V(P),sc=maxabs(x);
    let mean=0;for(let i=0;i<N;i++)mean+=x[i]/sc;mean/=N;
    for(let i=0;i<N;i++)f[i]=b[i]=x[i]/sc-mean;
    let v=dot(f,f,0,0,N)/N;
    for(let m=0;m<P;m++){
        let cr=0,en=0;
        for(let i=m+1;i<N;i++){cr+=f[i]*b[i-1];en+=f[i]*f[i]+b[i-1]*b[i-1];}
        const k=-2*cr/en;v=(v*(1-k))*(1+k);
        for(let i=0;i<m;i++)t[i]=a[i]+k*a[m-1-i];for(let i=0;i<m;i++)a[i]=t[i];a[m]=k;
        if(m+1<P)for(let i=N-1;i>m;i--){const q=f[i],z=b[i-1];f[i]=q+k*z;b[i]=z+k*q;}
    }
    return [a,sc*(v*sc)];
}
function envelope(x) {
    const r=x.slice(),u=V(N),[c,s]=plan(N);fft(r,u,c,s,false);
    for(let i=1;i<N/2;i++){r[i]*=2;u[i]*=2;}
    for(let i=N/2+1;i<N;i++)r[i]=u[i]=0;
    fft(r,u,c,s,true);
    for(let i=0;i<N;i++)r[i]=Math.sqrt(r[i]*r[i]+u[i]*u[i])/N;
    return r;
}
function jacobi(a,v,s) {
    const n=a.length;v.fill(0);for(let i=0;i<C;i++)v[i*C+i]=1;
    for(let p=0;p<60;p++){
        let changed=false;
        for(let i=0;i<C;i++)for(let j=i+1;j<C;j++){
            let aa=0,bb=0,ab=0;
            for(let k=0;k<n;k+=C){const x=a[k+i],y=a[k+j];aa+=x*x;bb+=y*y;ab+=x*y;}
            if(Math.abs(ab)<=1e-15*Math.sqrt(aa*bb))continue;
            const tau=(bb-aa)/(2*ab),t=(tau<0?-1:1)/(Math.abs(tau)+Math.hypot(1,tau));
            const c=1/Math.sqrt(1+t*t),s0=t*c;
            for(let k=0;k<n;k+=C){const x=a[k+i],y=a[k+j];a[k+i]=c*x-s0*y;a[k+j]=s0*x+c*y;}
            for(let k=0;k<C*C;k+=C){const x=v[k+i],y=v[k+j];v[k+i]=c*x-s0*y;v[k+j]=s0*x+c*y;}
            changed=true;
        }
        if(!changed)break;
    }
    for(let j=0;j<C;j++){let e=0;for(let i=j;i<n;i+=C)e+=a[i]*a[i];s[j]=Math.sqrt(e);}
}
function pca(x,k,v,s) {
    const sc=maxabs(x),mean=V(C);
    for(let i=0;i<N;i++)mean[i%C]+=x[i]/sc;
    for(let j=0;j<C;j++)mean[j]/=M;
    for(let i=0;i<N;i++)x[i]=x[i]/sc-mean[i%C];
    jacobi(x,v,s);
    for(let j=0;j<C;j++){
        let p=j;for(let i=j+1;i<C;i++)if(s[i]>s[p])p=i;
        let q=s[p];s[p]=s[j];s[j]=q;const h=Math.sqrt(M)/q;
        for(let i=0;i<N;i+=C){q=x[i+p];x[i+p]=x[i+j];x[i+j]=q*h;}
        for(let i=0;i<C;i++){q=v[i*C+p];v[i*C+p]=v[i*C+j];v[i*C+j]=q;k[j*C+i]=(q*h)/sc;}
    }
}
function ica(z) {
    const w=V(C*C),k=V(C*C),u=V(C*C),v=V(C*C),s=V(C),y=V(N),h=V(C);
    pca(z,k,v,s);
    for(let i=0;i<C;i++)for(let j=0;j<C;j++)w[i*C+j]=i?Math.sqrt(2/C)*Math.cos(PI*i*(j+.5)/C):Math.sqrt(1/C);
    for(let it=0;it<25;it++){
        for(let i=0;i<C;i++){
            h.fill(0);let d=0;
            for(let j=0;j<N;j+=C){const g=Math.tanh(dot(w,z,i*C,j,C));d+=1-g*g;for(let q=0;q<C;q++)h[q]+=g*z[j+q];}
            for(let j=0;j<C;j++)u[i*C+j]=h[j]/M-(d/M)*w[i*C+j];
        }
        jacobi(u,v,s);
        for(let i=0;i<C;i++)for(let j=0;j<C;j++){
            let t=0;for(let q=0;q<C;q++)t+=(u[i*C+q]/s[q])*v[j*C+q];w[i*C+j]=t;
        }
    }
    for(let i=0;i<C;i++)for(let j=0;j<C;j++){
        let t=0;for(let q=0;q<C;q++)t+=w[i*C+q]*k[q*C+j];u[i*C+j]=t;
    }
    for(let i=0;i<N;i+=C)for(let j=0;j<C;j++)y[i+j]=dot(w,z,j*C,i,C);
    return [u,y];
}
function amari(g) {
    for(let i=0;i<C;i++){
        let sum=0;for(let j=0;j<C;j++)sum+=g[i*C+j]*(.1+.0078125*j);
        for(let j=0;j<C;j++)g[i*C+j]=Math.abs(g[i*C+j]+sum);
    }
    let a=0;
    for(let i=0;i<C;i++){
        let rm=0,cm=0,rs=0,cs=0;
        for(let j=0;j<C;j++){rm=Math.max(rm,g[i*C+j]);cm=Math.max(cm,g[j*C+i]);}
        for(let j=0;j<C;j++){rs+=g[i*C+j]/rm;cs+=g[j*C+i]/cm;}
        a+=(rs-1)+(cs-1);
    }
    return a/(2*C*(C-1));
}
function measure(kind) {
    const x=fixture(kind==='ica'), start=performance.now();
    let end,h;
    if(kind==='spectral'){const d=dpss(),p=welch(x);end=performance.now();h=hash(hash(1,d,1e6),p,1e6);}
    else if(kind==='ar'){const [a,v]=burg(x),y=envelope(x);end=performance.now();h=hash(hash(fold(1,v,1e6),a,1e6),y,1e5);}
    else if(kind==='ica'){const [u,y]=ica(x);end=performance.now();if(!Number.isFinite(y[N-1]))throw Error('nonfinite ICA');h=fold(1,amari(u),1e5);}
    else throw Error(`unknown workload: ${kind}`);
    return [h,end-start];
}
const kind=process.argv[2];
const [pin]=measure(kind);
for(let i=1;i<4;i++) {
    if (measure(kind)[0]!==pin) throw Error('checksum changed during warm-up');
}
const [h,ms]=measure(kind);
if (h!==pin) throw Error('checksum changed after warm-up');
console.log(`CHECK ${h} ${ms.toFixed(6)}`);
