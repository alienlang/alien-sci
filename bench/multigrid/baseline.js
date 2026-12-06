// Standalone typed-array implementation of the shared multigrid workloads.
'use strict';
const vec = n => new Float64Array(n);
const ints = n => new Int32Array(n);
const div = (a, b) => Math.trunc(a / b);
function dot(a, b) { let s = 0; for (let i = 0; i < a.length; ++i) s += a[i] * b[i]; return s; }
function signal(n) { const x = vec(n); for (let i = 0; i < n; ++i) x[i] = ((i*173 + (i%191)*33)%71-32)*0.0625; return x; }
function checksum(x) {
    let h = 2166136261;
    for (let i = 0; i < x.length; ++i) {
        const s = x[i]*1e6, q = Math.trunc(s + (s<0 ? -0.5 : 0.5));
        for (let k = 0; k < 4; ++k) h = Math.imul(h ^ ((q >>> (8*k)) & 255), 16777619);
    }
    return h >>> 0;
}
function grid(n, z) { return {n, z, m:n*n*z, w:(n-1)**2, d:(z===1?4:6)*(n-1)**2}; }
function edge(g,x,y,z) { return x===0||y===0||x===g.n-1||y===g.n-1||(g.z>1&&(z===0||z===g.z-1)); }
function neighbors(g,x,i) {
    const n=g.n, xy=n*n, w=g.w;
    return ((w*x[i-1]+w*x[i+1])+(w*x[i-n]+w*x[i+n]))+(g.z===1?0:w*x[i-xy]+w*x[i+xy]);
}
function field(g,x,b) {
    const n=g.n, r=vec(g.m);
    for(let i=0;i<g.m;i++) {
        const a=edge(g,i%n,div(i,n)%n,div(i,n*n))?x[i]:g.d*x[i]-neighbors(g,x,i);
        r[i]=b===null?a:b[i]-a;
    }
    return r;
}
function smooth(g,b,x,first) {
    const n=g.n;
    for(let k=0;k<4;k++) for(let i=0;i<g.m;i++) {
        const a=i%n,y=div(i,n)%n,z=div(i,n*n);
        if(!edge(g,a,y,z)&&((a+y+z)&1)===(first^(k&1))) x[i]=(b[i]+neighbors(g,x,i))/g.d;
    }
}
function restrictFull(g,c,r) {
    const n=g.n, nc=c.n, b=vec(c.m);
    for(let i=0;i<g.m;i++) {
        const a=i%n,y=div(i,n)%n,z=div(i,n*n),v=r[i]*(g.z===1?0.25:0.125);
        const wx=(a&1)*0.5,wy=(y&1)*0.5,wz=(z&1)*0.5;
        for(let dz=0;dz<2;dz++) for(let dy=0;dy<2;dy++) for(let dx=0;dx<2;dx++) {
            const u=div(a,2)+dx,q=div(y,2)+dy,k=div(z,2)+dz;
            const w=((v*(dz?wz:1-wz))*(dy?wy:1-wy))*(dx?wx:1-wx);
            if(w!==0&&!edge(c,u,q,k)) b[u+nc*(q+nc*k)]+=w;
        }
    }
    return b;
}
function prolong(g,c,x,e) {
    const n=g.n,nc=c.n;
    for(let i=0;i<g.m;i++) {
        const a=i%n,y=div(i,n)%n,z=div(i,n*n),j=div(a,2)+nc*(div(y,2)+nc*div(z,2));
        const xs=a&1,ys=(y&1)*nc,zs=(z&1)*nc*nc,wx=(a&1)*0.5,wy=(y&1)*0.5,wz=(z&1)*0.5;
        const l=(1-wy)*((1-wx)*e[j]+wx*e[j+xs])+wy*((1-wx)*e[j+ys]+wx*e[j+ys+xs]);
        const u=(1-wy)*((1-wx)*e[j+zs]+wx*e[j+zs+xs])+wy*((1-wx)*e[j+zs+ys]+wx*e[j+zs+ys+xs]);
        x[i]+=(1-wz)*l+wz*u;
    }
}
function vcycle(g,b,x) {
    if(g.n===3) { const i=div(g.m,2);x[i]=b[i]/g.d;return; }
    const c=grid(1+div(g.n,2),g.z===1?1:1+div(g.z,2));
    smooth(g,b,x,0);
    const bc=restrictFull(g,c,field(g,x,b)),e=vec(c.m);
    vcycle(c,bc,e);prolong(g,c,x,e);smooth(g,b,x,1);
}
function gmg(g,b) {
    const n=g.n,lift=vec(g.m),x=vec(g.m),out=vec(g.m);
    for(let i=0;i<g.m;i++) if(edge(g,i%n,div(i,n)%n,div(i,n*n))) lift[i]=b[i];
    const rhs=field(g,lift,b),den=Math.sqrt(dot(rhs,rhs));
    for(let k=0;k<=60;k++) {
        for(let i=0;i<g.m;i++) out[i]=lift[i]+x[i];
        const r=field(g,out,b);if(Math.sqrt(dot(r,r))/den<=1e-10) return [out,k];
        if(k<60) vcycle(g,rhs,x);
    }
    throw new Error('geometric convergence');
}
function mat(n,m,cap) { return {n,m,nnz:0,p:ints(n+1),j:ints(cap),v:vec(cap)}; }
function add(a,j,v) { a.j[a.nnz]=j;a.v[a.nnz++]=v; }
function jump(n) {
    const a=mat(n*n,n*n,5*n*n-4*n),cross=1/(0.5+0.5/10000);
    for(let i=0;i<a.n;i++) {
        const x=i%n,y=div(i,n),m=x<n/2?1:10000,g=x===n/2?cross:m,h=x+1===n/2?cross:m;
        a.p[i]=a.nnz;
        if(y) add(a,i-n,-m);
        if(x) add(a,i-1,-g);
        add(a,i,(g+h)+(m+m));
        if(x+1<n) add(a,i+1,-h);
        if(y+1<n) add(a,i+n,-m);
    }
    a.p[a.n]=a.nnz;return a;
}
function transpose(a) {
    const t=mat(a.m,a.n,a.nnz),at=ints(a.m);t.nnz=a.nnz;
    for(let k=0;k<a.nnz;k++) t.p[a.j[k]+1]++;
    for(let i=0;i<a.m;i++) {t.p[i+1]+=t.p[i];at[i]=t.p[i];}
    for(let i=0;i<a.n;i++) for(let k=a.p[i];k<a.p[i+1];k++) {const q=at[a.j[k]]++;t.j[q]=i;t.v[q]=a.v[k];}
    return t;
}
function product(a,b) {
    const mark=ints(b.m).fill(-1),ids=ints(b.m),sum=vec(b.m);
    let cap=0;
    for(let i=0;i<a.n;i++) for(let k=a.p[i];k<a.p[i+1];k++) for(let q=b.p[a.j[k]];q<b.p[a.j[k]+1];q++) {
        if(mark[b.j[q]]!==i) {mark[b.j[q]]=i;cap++;}
    }
    const c=mat(a.n,b.m,cap);mark.fill(-1);
    for(let i=0;i<a.n;i++) {
        c.p[i]=c.nnz;let count=0;
        for(let k=a.p[i];k<a.p[i+1];k++) for(let q=b.p[a.j[k]];q<b.p[a.j[k]+1];q++) {
            const j=b.j[q],v=a.v[k]*b.v[q];
            if(mark[j]===i) sum[j]+=v;else {mark[j]=i;sum[j]=v;ids[count++]=j;}
        }
        ids.subarray(0,count).sort();
        for(let k=0;k<count;k++) if(sum[ids[k]]!==0) add(c,ids[k],sum[ids[k]]);
    }
    c.p[c.n]=c.nnz;return c;
}
function symmetrize(a) {
    const t=transpose(a),u=mat(a.n,a.m,2*a.nnz);
    for(let i=0;i<a.n;i++) {
        u.p[i]=u.nnz;let k=a.p[i],q=t.p[i];
        while(k<a.p[i+1]||q<t.p[i+1]) {
            let j=k<a.p[i+1]?a.j[k]:a.n,v;const h=q<t.p[i+1]?t.j[q]:a.n;
            if(j<h) v=0.5*a.v[k++];else if(h<j) {j=h;v=0.5*t.v[q++];}else v=0.5*a.v[k++]+0.5*t.v[q++];
            if(v!==0) add(u,j,v);
        }
    }
    u.p[u.n]=u.nnz;return u;
}
function strong(v,cut) { return cut>0?v<=-cut:cut<0&&v>=-cut; }
function strengths(a,cut) {
    const s=mat(a.n,a.n,a.nnz);
    for(let i=0;i<a.n;i++) {
        let neg=0,pos=0;s.p[i]=s.nnz;
        for(let k=a.p[i];k<a.p[i+1];k++) if(a.j[k]!==i) {if(a.v[k]<-neg) neg=-a.v[k];if(a.v[k]>pos) pos=a.v[k];}
        cut[i]=0.25*(neg>0?neg:-pos);
        for(let k=a.p[i];k<a.p[i+1];k++) if(a.j[k]!==i&&strong(a.v[k],cut[i])) add(s,a.j[k],1);
    }
    s.p[s.n]=s.nnz;return s;
}
function common(s,c,i,j) {
    let k=s.p[i],q=s.p[j];
    while(k<s.p[i+1]&&q<s.p[j+1]) {
        const a=s.j[k],b=s.j[q];if(a<b) k++;else if(b<a) q++;else {if(c[a]>0)return true;k++;q++;}
    }
    return false;
}
function split(s,c) {
    const n=s.n,head=ints(n).fill(-1),next=ints(n),st=transpose(s);let high=0,nc=0;
    for(let i=n-1;i>=0;i--) {const d=st.p[i+1]-st.p[i];next[i]=head[d];head[d]=i;if(d>high)high=d;}
    for(let d=high;d>=0;d--) for(let i=head[d];i>=0;i=next[i]) if(c[i]===0) {
        c[i]=1;for(let k=st.p[i];k<st.p[i+1];k++) if(c[st.j[k]]===0) c[st.j[k]]=-1;
    }
    const snap=c.slice();
    for(let i=0;i<n;i++) if(c[i]<0) for(let k=s.p[i];k<s.p[i+1];k++) {
        const j=s.j[k];if(c[j]<0&&!common(s,snap,i,j)) {c[i]=1;break;}
    }
    for(let i=0;i<n;i++) if(c[i]>0) c[i]=nc++;
    return nc;
}
function interpolate(a,d,cut,c,nc) {
    const p=mat(a.n,nc,a.nnz);
    for(let i=0;i<a.n;i++) {
        p.p[i]=p.nnz;
        if(c[i]>=0) {add(p,c[i],1);continue;}
        let neg=0,sel=0,pos=0;
        for(let k=a.p[i];k<a.p[i+1];k++) if(a.j[k]!==i) {
            const v=a.v[k];if(v<0) {neg+=v;if(c[a.j[k]]>=0&&strong(v,cut[i]))sel+=v;}else pos+=v;
        }
        const scale=cut[i]<0?1/d[i]:(neg/sel)/(d[i]+pos);
        for(let k=a.p[i];k<a.p[i+1];k++) if(c[a.j[k]]>=0&&strong(a.v[k],cut[i])) add(p,c[a.j[k]],-a.v[k]*scale);
    }
    p.p[p.n]=p.nnz;return p;
}
function lookup(a,i,j) {
    let l=a.p[i],h=a.p[i+1];while(l<h){const m=div(l+h,2);if(a.j[m]===j)return a.v[m];if(a.j[m]<j)l=m+1;else h=m;}
    return 0;
}
function setup(a) {
    const n=a.n,h={a,d:vec(n),l:null,p:null,pt:null,coarse:null};
    for(let i=0;i<n;i++) h.d[i]=lookup(a,i,i);
    if(n<=32) {
        h.l=vec(n*n);
        for(let i=0;i<n;i++) for(let j=0;j<=i;j++) {
            let s=lookup(a,i,j);for(let k=0;k<j;k++) s-=h.l[i*n+k]*h.l[j*n+k];
            h.l[i*n+j]=i===j?Math.sqrt(s):s/h.l[j*n+j];
        }
    } else {
        const cut=vec(n),c=ints(n),nc=split(strengths(a,cut),c);
        if(4*nc<3*n) {h.p=interpolate(a,h.d,cut,c,nc);h.pt=transpose(h.p);h.coarse=setup(symmetrize(product(h.pt,product(a,h.p))));}
    }
    return h;
}
function spmv(a,x) {
    const y=vec(a.n);for(let i=0;i<a.n;i++) {let s=0;for(let k=a.p[i];k<a.p[i+1];k++) s+=a.v[k]*x[a.j[k]];y[i]=s;}return y;
}
function residual(a,x,b) {
    const r=spmv(a,x);for(let i=0;i<a.n;i++) r[i]=b[i]-r[i];return r;
}
function cycle(h,b) {
    const a=h.a,n=a.n,x=vec(n),l=h.l;
    if(l!==null) {
        const y=vec(n);
        for(let i=0;i<n;i++){let s=b[i];for(let j=0;j<i;j++)s-=l[i*n+j]*y[j];y[i]=s/l[i*n+i];}
        for(let i=n-1;i>=0;i--){let s=y[i];for(let j=i+1;j<n;j++)s-=l[j*n+i]*x[j];x[i]=s/l[i*n+i];}
        return x;
    }
    for(let pass=0;pass<4;pass++) {
        if(pass===2&&h.coarse!==null) {
            const y=spmv(h.p,cycle(h.coarse,spmv(h.pt,residual(a,x,b))));
            for(let i=0;i<n;i++) x[i]+=y[i];
        }
        for(let k=0;k<n;k++) {
            const i=pass<2?k:n-1-k;let s=b[i];
            for(let q=a.p[i];q<a.p[i+1];q++) if(a.j[q]!==i) s-=a.v[q]*x[a.j[q]];
            x[i]=s/h.d[i];
        }
    }
    return x;
}
function pcg(h,b) {
    const a=h.a,n=a.n,den=Math.sqrt(dot(b,b)),x=vec(n),r=vec(n),solution=vec(n);
    for(let i=0;i<n;i++) r[i]=b[i]/den;
    const p=cycle(h,r);let rho=dot(r,p);
    for(let k=1;k<=60;k++) {
        const q=spmv(a,p),alpha=rho/dot(p,q);
        for(let i=0;i<n;i++) {x[i]+=p[i]*alpha;solution[i]=den*x[i];}
        const rt=residual(a,solution,b);if(Math.sqrt(dot(rt,rt))/den<=1e-10)return [solution,k];
        for(let i=0;i<n;i++)r[i]-=alpha*q[i];
        const restart=Math.sqrt(dot(r,r))<=1e-10;
        if(restart) for(let i=0;i<n;i++) r[i]=rt[i]/den;
        const z=cycle(h,r),rho1=dot(r,z),beta=rho1/rho;
        for(let i=0;i<n;i++)p[i]=restart?z[i]:z[i]+beta*p[i];rho=rho1;
    }
    throw new Error('algebraic convergence');
}
function run(key) {
    if(key==='amg2') {const a=jump(128),b=spmv(a,signal(a.n));return ()=>pcg(setup(a),b);}
    if(key!=='gmg2'&&key!=='gmg3') throw new Error('unknown workload');
    const g=key==='gmg2'?grid(257,1):grid(33,33),b=field(g,signal(g.m),null);return ()=>gmg(g,b);
}
const solve=run(process.argv[2]);
for(let i=0;i<3;i++) solve();
const t=process.hrtime.bigint(),[x,k]=solve(),elapsed=process.hrtime.bigint()-t;
console.log(`CHECK ${k} ${checksum(x)} ${elapsed}`);
