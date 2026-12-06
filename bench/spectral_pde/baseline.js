// Node/V8 Fourier pseudospectral baseline, using interleaved Float64Array lanes.
"use strict";
const tau = 2 * Math.PI;
const {performance} = require('node:perf_hooks');

class Plan {
    constructor(n, ny) {
        this.n = n;
        this.ny = ny;
        this.rev = new Int32Array(n);
        this.re = new Float64Array(n / 2);
        this.im = [new Float64Array(n / 2), new Float64Array(n / 2)];
        this.scratch = new Float64Array(ny > 1 ? 2 * n * ny : 0);
        for (let i = 1; i < n; ++i) this.rev[i] = (this.rev[i >>> 1] >>> 1) | ((i & 1) * (n / 2));
        for (let i = 0; i < n / 2; ++i) {
            const a = -tau * i / n, b = Math.sin(a);
            this.re[i] = Math.cos(a);
            this.im[0][i] = b;
            this.im[1][i] = -b;
        }
    }
    axis(v, off, im, scale) {
        const n = this.n, re = this.re, rev = this.rev;
        for (let i = 0; i < n; ++i) {
            const j = rev[i];
            if (j > i) {
                const lo = off + 2*i, hi = off + 2*j;
                const r = v[lo], s = v[lo + 1];
                v[lo] = v[hi]; v[lo + 1] = v[hi + 1];
                v[hi] = r; v[hi + 1] = s;
            }
        }
        // A complex lane pair occupies two slots. Use integer offsets and advance twiddles by induction.
        const end = off + (n << 1);
        for (let half = 2, step = n >>> 1; half <= n; half <<= 1, step >>>= 1) {
            const span = half << 1;
            for (let base = off; base < end; base += span) {
                const limit = base + half;
                for (let lo = base, k = 0; lo < limit; lo += 2, k += step) {
                    const hi = lo + half, r = re[k], s = im[k];
                    const a = v[lo], b = v[lo + 1], x = v[hi], y = v[hi + 1];
                    const u = r * x - s * y, w = s * x + r * y;
                    v[lo] = a + u; v[lo + 1] = b + w;
                    v[hi] = a - u; v[hi + 1] = b - w;
                }
            }
        }
        if (scale !== 1) for (let i = off; i < off + 2*n; ++i) v[i] *= scale;
    }
    fft(v, inverse) {
        const n = this.n, im = this.im[inverse ? 1 : 0], scale = inverse ? 1/n : 1;
        for (let i = 0; i < this.ny; ++i) this.axis(v, 2*i*n, im, scale);
        if (this.ny > 1) {
            transpose(this.scratch, v, n);
            for (let i = 0; i < n; ++i) this.axis(this.scratch, 2*i*n, im, scale);
            transpose(v, this.scratch, n);
        }
    }
}

// Tile interleaved copies and reuse the same FFT kernel for both axes.
function transpose(out, input, n) {
    const tile=16;
    for (let y=0; y<n; y+=tile) for (let x=0; x<n; x+=tile) {
        const xEnd=Math.min(x+tile,n), yEnd=Math.min(y+tile,n);
        for (let i=y; i<yEnd; ++i) for (let j=x; j<xEnd; ++j) {
            const src=2*(i*n+j), dst=2*(j*n+i);
            out[dst]=input[src]; out[dst+1]=input[src+1];
        }
    }
}

function contour(z, dt, roots) {
    const w = [Math.exp(z), Math.exp(z / 2), 0, 0, 0, 0];
    if (z === 0) return [1, 1, dt/2, dt/6, dt/6, dt/6];
    for (const [a, b] of roots) {
        const x = z + a, y = b, d = x*x + y*y, u = x/d, v = -y/d;
        const e = Math.exp(x), eh = Math.exp(x/2);
        const r = e * Math.cos(y) - 1, s = e * Math.sin(y);
        const a1 = r*u-s*v, b1 = r*v+s*u;
        const a2 = (a1-1)*u-b1*v, b2 = (a1-1)*v+b1*u;
        const a3 = (a2-0.5)*u-b2*v;
        w[2] += (eh*Math.cos(y/2)-1)*u - eh*Math.sin(y/2)*v;
        w[3] += a1-3*a2+4*a3;
        w[4] += a2-2*a3;
        w[5] += 4*a3-a2;
    }
    for (let i=2; i<6; ++i) w[i] *= dt/16;
    return w;
}

function wave(i,n) { return i<n/2 ? i : i-n; }
function sech(x) { const a=Math.exp(-Math.abs(x)); return 2*a/(1+a*a); }
function initial(p, kind, length, dt) {
    const size = p.n * p.ny;
    const real = () => new Float64Array(size);
    const v = new Float64Array(2 * size), keep = new Uint8Array(size);
    const x = real(), y = real(), px = real(), py = real(), k2 = real();
    const weights = Array.from({length:6}, real);
    const roots = Array.from({length:16}, (_,i) => {
        const a = tau*(i+0.5)/32;
        return [Math.cos(a), Math.sin(a)];
    });
    for (let i=0; i<size; ++i) {
        const j=i%p.n,k=(i/p.n)|0,kx=wave(j,p.n),ky=p.ny===1?0:wave(k,p.ny);
        x[i]=(tau/length)*kx; y[i]=ky;
        k2[i]=x[i]*x[i]+ky*ky;
        if (i) { px[i]=x[i]/k2[i]; py[i]=ky/k2[i]; }
        keep[i]=(3*Math.abs(kx)<p.n && 3*Math.abs(ky)<p.ny)?1:0;
        const a=tau*j/p.n,b=tau*k/p.ny,t=length*j/p.n;
        if (kind==='nls') {
            const l=sech(t-0.375*length),r=sech(t-0.625*length);
            v[2*i]=(l+r)*Math.cos(4*t); v[2*i+1]=(l-r)*Math.sin(4*t);
        } else {
            v[2*i]=kind==='ns'?0.1*(Math.cos(a+b)+Math.sin(2*a-b)):Math.cos(a)+0.1*Math.sin(2*a);
            const z=!keep[i]?0:kind==='ns'?-0.01*k2[i]*dt:k2[i]*(1-k2[i])*dt;
            const w=contour(z,dt,roots);
            for (let j=0; j<6; ++j) weights[j][i]=w[j];
        }
    }
    return {v,keep,x,y,px,py,k2,weights};
}

function rhs(out,v,tmp,p,m) {
    if (p.ny===1) {
        out.set(v);
        p.fft(out,true);
        for (let i=0; i<out.length; i+=2) { out[i]*=out[i]; out[i+1]=0; }
        p.fft(out,false);
        for (let i=0; i<m.x.length; ++i) {
            const a=out[2*i],b=out[2*i+1],g=-0.5*m.x[i]*m.keep[i];
            out[2*i]=-g*b; out[2*i+1]=g*a;
        }
    } else {
        const {x,y,px,py,keep}=m;
        for (let i=0; i<x.length; ++i) {
            const a=v[2*i],b=v[2*i+1];
            out[2*i]=-y[i]*a-x[i]*b; out[2*i+1]=x[i]*a-y[i]*b;
            tmp[2*i]=-py[i]*a-px[i]*b; tmp[2*i+1]=px[i]*a-py[i]*b;
        }
        p.fft(out,true); p.fft(tmp,true);
        for (let i=0; i<out.length; i+=2) {
            out[i]=tmp[i]*out[i+1]-tmp[i+1]*out[i]; out[i+1]=0;
        }
        p.fft(out,false);
        out[0]=out[1]=0;
        for (let i=1; i<keep.length; ++i) if (!keep[i]) out[2*i]=out[2*i+1]=0;
    }
}

function etd(m,p,steps) {
    const {v,keep,weights:[e,eh,q,f1,f2,f3]}=m;
    const [a,b,c,nv,na,nb,nc,tmp]=Array.from({length:8},()=>new Float64Array(v.length));
    p.fft(v,false);
    for (let i=0; i<keep.length; ++i) if (!keep[i]) v[2*i]=v[2*i+1]=0;
    for (let step=0; step<steps; ++step) {
        rhs(nv,v,tmp,p,m);
        for (let j=0; j<v.length; ++j) a[j]=eh[j>>1]*v[j]+q[j>>1]*nv[j];
        rhs(na,a,tmp,p,m);
        for (let j=0; j<v.length; ++j) b[j]=eh[j>>1]*v[j]+q[j>>1]*na[j];
        rhs(nb,b,tmp,p,m);
        for (let j=0; j<v.length; ++j) c[j]=eh[j>>1]*a[j]+q[j>>1]*(2*nb[j]-nv[j]);
        rhs(nc,c,tmp,p,m);
        for (let j=0; j<v.length; ++j) {
            const i=j>>1;
            v[j]=(e[i]*v[j]+f1[i]*nv[j])+(f2[i]*2*(na[j]+nb[j])+f3[i]*nc[j]);
        }
    }
    p.fft(v,true);
}

function phase(v,d) {
    for (let i=0; i<v.length; i+=2) {
        const x=v[i],y=v[i+1],c=d[i],s=d[i+1];
        v[i]=c*x-s*y; v[i+1]=s*x+c*y;
    }
}

function nls({v,k2},p,dt,steps) {
    const h1=1.3512071919596578*dt,h0=-1.7024143839193153*dt;
    const a=new Float64Array(v.length),b=new Float64Array(v.length);
    for (let i=0; i<k2.length; ++i) {
        const s=-0.25*h1*k2[i],t=-0.25*(h1+h0)*k2[i];
        a[2*i]=Math.cos(s); a[2*i+1]=Math.sin(s);
        b[2*i]=Math.cos(t); b[2*i+1]=Math.sin(t);
    }
    p.fft(v,false);
    const sub=[[a,h1],[b,h0],[b,h1]];
    for (let t=0; t<steps; ++t) {
        for (const [d,h] of sub) {
            phase(v,d); p.fft(v,true);
            for (let i=0; i<v.length; i+=2) {
                const x=v[i],y=v[i+1],theta=h*(x*x+y*y),c=Math.cos(theta),s=Math.sin(theta);
                v[i]=c*x-s*y; v[i+1]=s*x+c*y;
            }
            p.fft(v,false);
        }
        phase(v,a);
    }
    p.fft(v,true);
}

function quantize(x) {
    if (!Number.isFinite(x) || Math.abs(x)>1e8) throw new Error('non-finite or oversized result');
    return Math.sign(x)*Math.floor(1e6*Math.abs(x)+0.5);
}

function report({v,k2},p,kind,length,ms) {
    let h=2166136261,a=0,b=0;
    for (let i=0; i<v.length; i+=2) {
        h=(Math.imul(h,16777619)+quantize(v[i]))>>>0;
        if (kind==='nls') {
            h=(Math.imul(h,16777619)+quantize(v[i+1]))>>>0;
            const d=v[i]*v[i]+v[i+1]*v[i+1]; a+=d*d;
        } else {
            a+=v[i]*v[i]; v[i+1]=0;
        }
    }
    if (kind!=='ks') {
        p.fft(v,false);
        for (let i=0; i<k2.length; ++i) {
            const d=v[2*i]*v[2*i]+v[2*i+1]*v[2*i+1];
            if (kind==='nls') b+=d*k2[i];
            else if (i) b+=d/k2[i];
        }
    }
    const n=k2.length;
    const e=kind==='ns'?length*tau/2*b/(n*n):kind==='ks'?length/2*a/n:length/2*(b/(n*n)-a/n);
    console.log(`${kind} ${ms.toFixed(9)} ${h} ${quantize(e)}`);
}

const kind=process.argv[2];
const spec={ns:[128,128,150,tau,0.01],ks:[1024,1,400,32,0.025],nls:[2048,1,400,80,0.0125]}[kind];
if (!spec) throw new Error('workload: ns, ks, or nls');
const [n,ny,steps,length,dt]=spec;
const start=performance.now(), p=new Plan(n,ny), m=initial(p,kind,length,dt);
if (kind==='nls') nls(m,p,dt,steps); else etd(m,p,steps);
report(m,p,kind,length,performance.now()-start);
