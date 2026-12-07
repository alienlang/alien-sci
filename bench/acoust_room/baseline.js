/* Binary64 kernels and native 32-bit checksums; no integer emulation. */
'use strict';
const P = Math.PI;

function rir() {
    const l=[8,6,4], s=[1.27,2.31,1.89], m=[5.31,3.81,2.3];
    const walls=[[.71,.87],[.66,.74],[.70,.82]];
    const a=[], d=[];
    for(let ax=0;ax<3;ax++) {
        const [lo,hi]=walls[ax], low=[1], high=[1];
        for(let i=1;i<8;i++){low[i]=low[i-1]*lo;high[i]=high[i-1]*hi;}
        a[ax]=new Float64Array(25);d[ax]=new Float64Array(25);
        for(let i=-12;i<=12;i++) {
            const n=Math.abs(i), j=(n+(i<0?1:0))>>1;
            a[ax][i+12]=low[j]*high[n-j];
            d[ax][i+12]=(i&1)?(i+1)*l[ax]-(s[ax]+m[ax]):i*l[ax]+(s[ax]-m[ax]);
        }
    }
    const h=new Float64Array(16384);
    for(let i=-12;i<=12;i++) {
        const r1=12-Math.abs(i);
        for(let j=-r1;j<=r1;j++) {
            const r2=r1-Math.abs(j);
            for(let k=-r2;k<=r2;k++) {
                let x=d[0][i+12],y=d[1][j+12],z=d[2][k+12];
                const scale=Math.max(Math.abs(x),Math.abs(y),Math.abs(z));x/=scale;y/=scale;z/=scale;
                const dist=scale*Math.sqrt(x*x+y*y+z*z), delay=dist/343*48000;
                if(delay>16383)continue;
                const g=a[0][i+12]*a[1][j+12]*a[2][k+12]/(4*P*dist);
                const base=Math.floor(delay), u=delay-base, sn=Math.sin(P*Math.min(u,1-u))/P;
                if(u===0){h[base]+=g;continue;}
                for(let i=-7;i<=8;i++) if(base+i>=0&&base+i<16384){
                    const x=i-u;h[base+i]+=g*((i&1?sn:-sn)/x)*(.5*(1+Math.cos(P*x/8)));
                }
            }
        }
    }
    return h;
}

function duct() {
    const out=new Float64Array(4000), z0=343/.02;
    for(let i=0;i<4000;i++) {
        const f=50+.75*i;
        let a=1,b=0,c=0,d=1,s=1;
        for(let j=0;j<8;j++) {
            const stub=j===3, l=stub?.217:.075+.011*j, z=343/(stub?.009:.02+.001*j);
            const t=f/(343/(4*l))*(P/2), x=Math.cos(t), y=Math.sin(t);
            const aa=stub?Math.abs(x):x, bb=stub?0:z*y, cc=(stub&&x<0?-y:y)/z;
            const an=a*aa-b*cc, bn=a*bb+b*aa, cn=c*aa+d*cc, dn=-c*bb+d*aa;
            a=an;b=bn;c=cn;d=dn;if(stub)s*=aa;
        }
        out[i]=20*Math.log10(.5*Math.hypot(a+d,b/z0+c*z0)/s);
    }
    return out;
}

function fft(re,im,inv) {
    const n=re.length;
    for(let i=1,j=0;i<n;i++) {
        let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;
        if(i<j){const x=re[i],y=im[i];re[i]=re[j];im[i]=im[j];re[j]=x;im[j]=y;}
    }
    for(let l=2;l<=n;l*=2) {
        const angle=(inv?2:-2)*P/l, wr=Math.cos(angle),wi=Math.sin(angle);
        for(let j=0;j<n;j+=l) {
            let r=1,s=0;
            for(let k=0;k<l/2;k++) {
                const u=j+k,v=u+l/2,x=re[u],y=im[u],p=re[v]*r-im[v]*s,q=re[v]*s+im[v]*r;
                re[u]=x+p;im[u]=y+q;re[v]=x-p;im[v]=y-q;
                const z=r*wr-s*wi;s=r*wi+s*wr;r=z;
            }
        }
    }
}

function sample(i,f){return (((i*11939)^(i*i*733+f*517))&1023)/512-1;}

function gcc(f,ch) {
    const x=new Float64Array(1024),y=new Float64Array(1024),a=new Float64Array(1024),b=new Float64Array(1024);
    const p=new Float64Array(4096),q=new Float64Array(4096),d=5+(3*f+2*ch)%13;
    for(let i=0;i<1024;i++){x[i]=sample(i,f);y[i]=.74*sample((i-d)&1023,f)+.26*sample((i-d-1)&1023,f);}
    fft(x,a,false);fft(y,b,false);
    let mx=0;for(let j=0;j<=512;j++)mx=Math.max(mx,Math.hypot(x[j],a[j])*Math.hypot(y[j],b[j]));
    for(let j=0;j<=512;j++){
        const re=x[j]*y[j]+a[j]*b[j],im=x[j]*b[j]-a[j]*y[j],mag=Math.hypot(re,im);
        if(mag<=mx*1e-12)continue;
        p[j]=(j===512?.5:1)*re/mag;q[j]=(j===0||j===512)?0:im/mag;
        if(j>0){p[4096-j]=p[j];q[4096-j]=-q[j];}
    }
    fft(p,q,true);
    let j=-128;for(let i=-127;i<=128;i++)if(p[i&4095]>p[j&4095])j=i;
    if(Math.abs(j)===128)return j/4;
    const l=p[(j-1)&4095],v=p[j&4095],r=p[(j+1)&4095];
    return (j+.5*(l-r)/((l-v)+(r-v)))/4;
}

function steer(f,d) {
    const out=new Float64Array(16),k=2*P*(f/343);
    for(let i=0;i<8;i++){const a=k*(.085*i*d);out[i]=Math.cos(a);out[i+8]=Math.sin(a);}
    return out;
}

function orthogonalize(p,q) {
    let x=0,y=0;
    for(let i=0;i<8;i++){x+=p[i]*q[i]+p[i+8]*q[i+8];y+=p[i]*q[i+8]-p[i+8]*q[i];}
    for(let i=0;i<8;i++){q[i]-=p[i]*x-p[i+8]*y;q[i+8]-=p[i]*y+p[i+8]*x;}
}

function norm(x){let s=0;for(let i=0;i<16;i++)s+=x[i]*x[i];return s;}
function unit(x){const n=Math.sqrt(norm(x));for(let i=0;i<16;i++)x[i]/=n;}

function music(out,start,frame,f) {
    const a=steer(f,-.194+.001*(frame%7)),b=steer(f,.257-.001*(frame%5));
    const p=new Float64Array(16),q=new Float64Array(16);
    for(let i=0;i<16;i++){p[i]=a[i]+.25*b[i];q[i]=.4*a[i]-.7*b[i];}
    unit(p);orthogonalize(p,q);unit(q);
    for(let i=0;i<41;i++){
        const a=steer(f,-.5+.025*i);orthogonalize(p,a);orthogonalize(q,a);out[start+i]=1/Math.max(1e-28,norm(a));
    }
}

function frame(out,i,f){
    for(let ch=0;ch<7;ch++)out[i+ch]=gcc(f,ch);
    music(out,i+7,f,950);music(out,i+48,f,1700);
}
function array(){const out=new Float64Array(4450);for(let f=0;f<50;f++)frame(out,89*f,f);return out;}

const name=process.argv[2],work={rir,duct,array}[name];
if(!work)process.exit(2);
let keep=0;
if(name==='array'){
    const scratch=new Float64Array(89);
    for(let i=0;i<512;i++){frame(scratch,0,i%50);keep+=scratch[0];}
    for(let i=0;i<8;i++)keep+=array()[0];
}else{
    for(let i=0;i<512;i++)keep+=work()[0];
}
if(!Number.isFinite(keep))process.exit(3);
const begin=performance.now(),out=work(),elapsed=performance.now()-begin;
let h=2166136261;
for(const v of out){
    if(!Number.isFinite(v))process.exit(3);
    const x=v/(1+Math.abs(v))*1e7;
    const q=Math.trunc(x+(x<0?-.5:.5));h=Math.imul(h^q,16777619);
}
console.log(`${elapsed.toFixed(9)} ${h>>>0}`);
