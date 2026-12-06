/* Standalone C reference: structured V(2,2), and classical CSR AMG + PCG. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void *zero(size_t n, size_t s) { void *p = calloc(n ? n : 1,s); if (!p) abort(); return p; }
static double *dv(int n) { return zero(n,sizeof(double)); }
static int *iv(int n) { return zero(n,sizeof(int)); }
static uint64_t now_ns(void) {
    struct timespec t; if (clock_gettime(CLOCK_MONOTONIC,&t)) abort();
    return (uint64_t)t.tv_sec*1000000000 + (uint64_t)t.tv_nsec;
}
static double dot(const double *a,const double *b,int n) { double s=0; for(int i=0;i<n;i++) s+=a[i]*b[i]; return s; }
static double *signal(int n) {
    double *x=dv(n); for(int i=0;i<n;i++) x[i]=((i*173+(i%191)*33)%71-32)*0.0625; return x;
}
static uint32_t checksum(const double *x,int n) {
    uint32_t h=2166136261u;
    for(int i=0;i<n;i++) {
        double s=x[i]*1e6;
        uint32_t q=(uint32_t)(int32_t)(s+(s<0?-0.5:0.5));
        for(int b=0;b<4;b++) h=(h^((q>>(8*b))&255u))*16777619u;
    }
    return h;
}

typedef struct { int n,z,m; double w,d; } Grid;
static Grid grid(int n,int z) { double h=n-1; return (Grid){n,z,n*n*z,h*h,(z==1?4:6)*h*h}; }
static int edge(Grid g,int x,int y,int z) {
    return !x||!y||x==g.n-1||y==g.n-1||(g.z>1&&(!z||z==g.z-1));
}
static double neighbors(Grid g,const double *x,int i) {
    int n=g.n,xy=n*n;
    double a=g.w*x[i-1]+g.w*x[i+1], b=g.w*x[i-n]+g.w*x[i+n];
    return (a+b)+(g.z==1?0:g.w*x[i-xy]+g.w*x[i+xy]);
}
static double *field(Grid g,const double *x,const double *b) {
    int n=g.n; double *r=dv(g.m);
    for(int i=0;i<g.m;i++) {
        double v=edge(g,i%n,(i/n)%n,i/(n*n))?x[i]:g.d*x[i]-neighbors(g,x,i);
        r[i]=b?b[i]-v:v;
    }
    return r;
}
static void smooth(Grid g,const double *b,double *x,int first) {
    int n=g.n;
    for(int pass=0;pass<4;pass++) for(int i=0;i<g.m;i++) {
        int a=i%n,c=(i/n)%n,d=i/(n*n);
        if(!edge(g,a,c,d)&&((a+c+d)&1)==(first^(pass&1))) x[i]=(b[i]+neighbors(g,x,i))/g.d;
    }
}
static void prolong(Grid g,Grid c,double *x,const double *e) {
    int n=g.n,nc=c.n;
    for(int i=0;i<g.m;i++) {
        int a=i%n,b=(i/n)%n,d=i/(n*n);
        int j=a/2+nc*(b/2+nc*(d/2));
        int xs=a&1,ys=(b&1)*nc,zs=(d&1)*nc*nc;
        double wx=(a&1)*0.5,wy=(b&1)*0.5,wz=(d&1)*0.5;
        double l=(1-wy)*((1-wx)*e[j]+wx*e[j+xs])+wy*((1-wx)*e[j+ys]+wx*e[j+ys+xs]);
        double u=(1-wy)*((1-wx)*e[j+zs]+wx*e[j+zs+xs])+wy*((1-wx)*e[j+zs+ys]+wx*e[j+zs+ys+xs]);
        x[i]+=(1-wz)*l+wz*u;
    }
}
static double *restrict_full(Grid g,Grid c,const double *r) {
    double *b=dv(c.m); int n=g.n,nc=c.n;
    for(int i=0;i<g.m;i++) {
        int a=i%n,y=(i/n)%n,z=i/(n*n);
        double wx=(a&1)*0.5,wy=(y&1)*0.5,wz=(z&1)*0.5;
        double v=r[i]*(g.z==1?0.25:0.125);
        for(int dz=0;dz<2;dz++) for(int dy=0;dy<2;dy++) for(int dx=0;dx<2;dx++) {
            int u=a/2+dx, q=y/2+dy, k=z/2+dz;
            double w=((v*(dz?wz:1-wz))*(dy?wy:1-wy))*(dx?wx:1-wx);
            if(w!=0&&!edge(c,u,q,k)) b[u+nc*(q+nc*k)]+=w;
        }
    }
    return b;
}
static void vcycle(Grid g,const double *b,double *x) {
    if(g.n==3) { int i=g.m/2; x[i]=b[i]/g.d; return; }
    Grid c=grid(1+g.n/2,g.z==1?1:1+g.z/2);
    smooth(g,b,x,0); double *r=field(g,x,b), *bc=restrict_full(g,c,r), *e=dv(c.m);
    vcycle(c,bc,e); prolong(g,c,x,e); smooth(g,b,x,1);
    free(r); free(bc); free(e);
}
static double *gmg(Grid g,const double *b,int *steps) {
    double *lift=dv(g.m),*x=dv(g.m),*z=dv(g.m);
    for(int i=0;i<g.m;i++) if(edge(g,i%g.n,(i/g.n)%g.n,i/(g.n*g.n))) lift[i]=b[i];
    double *rhs=field(g,lift,b), den=sqrt(dot(rhs,rhs,g.m));
    for(int k=0;k<=60;k++) {
        for(int i=0;i<g.m;i++) z[i]=x[i]+lift[i];
        double *r=field(g,z,b), rel=sqrt(dot(r,r,g.m))/den; free(r);
        if(rel<=1e-10) { free(rhs);free(lift);free(x);*steps=k;return z; }
        if(k<60) vcycle(g,rhs,x);
    }
    abort();
}

typedef struct { int n,m,nnz; int *p,*j; double *v; } Mat;
static Mat mat(int n,int m,int cap) { return (Mat){n,m,0,iv(n+1),iv(cap),dv(cap)}; }
static void drop(Mat a) { free(a.p);free(a.j);free(a.v); }
static void add(Mat *a,int j,double v) { a->j[a->nnz]=j; a->v[a->nnz++]=v; }
static Mat jump(int n) {
    Mat a=mat(n*n,n*n,5*n*n-4*n);
    double cross=1.0/(0.5+0.5/10000.0);
    for(int i=0;i<a.n;i++) {
        int x=i%n,y=i/n; double m=x<n/2?1:10000, g=x==n/2?cross:m, h=x+1==n/2?cross:m;
        a.p[i]=a.nnz;
        if(y) add(&a,i-n,-m);
        if(x) add(&a,i-1,-g);
        add(&a,i,(g+h)+(m+m));
        if(x+1<n) add(&a,i+1,-h);
        if(y+1<n) add(&a,i+n,-m);
    }
    a.p[a.n]=a.nnz; return a;
}
static Mat transpose(Mat a) {
    Mat t=mat(a.m,a.n,a.nnz); t.nnz=a.nnz; int *at=iv(a.m);
    for(int k=0;k<a.nnz;k++) t.p[a.j[k]+1]++;
    for(int i=0;i<a.m;i++) { t.p[i+1]+=t.p[i]; at[i]=t.p[i]; }
    for(int i=0;i<a.n;i++) for(int k=a.p[i];k<a.p[i+1];k++) { int q=at[a.j[k]]++; t.j[q]=i;t.v[q]=a.v[k]; }
    free(at); return t;
}
static double lookup(Mat a,int i,int j) {
    int l=a.p[i],h=a.p[i+1];
    while(l<h) { int m=(l+h)/2; if(a.j[m]==j) return a.v[m]; if(a.j[m]<j) l=m+1; else h=m; }
    return 0;
}
static int compare(const void *a,const void *b) { return (*(const int *)a>*(const int *)b)-(*(const int *)a<*(const int *)b); }
static Mat product(Mat a,Mat b) {
    int *mark=iv(b.m),*ids=iv(b.m); double *sum=dv(b.m);
    for(int j=0;j<b.m;j++) mark[j]=-1;
    int cap=0;
    for(int i=0;i<a.n;i++) for(int k=a.p[i];k<a.p[i+1];k++)
        for(int q=b.p[a.j[k]];q<b.p[a.j[k]+1];q++) if(mark[b.j[q]]!=i) { mark[b.j[q]]=i;cap++; }
    Mat c=mat(a.n,b.m,cap);
    for(int j=0;j<b.m;j++) mark[j]=-1;
    for(int i=0;i<a.n;i++) {
        c.p[i]=c.nnz; int count=0;
        for(int k=a.p[i];k<a.p[i+1];k++) for(int q=b.p[a.j[k]];q<b.p[a.j[k]+1];q++) {
            int j=b.j[q]; double v=a.v[k]*b.v[q];
            if(mark[j]==i) sum[j]+=v; else { mark[j]=i;sum[j]=v;ids[count++]=j; }
        }
        qsort(ids,(size_t)count,sizeof(int),compare);
        for(int k=0;k<count;k++) if(sum[ids[k]]!=0) add(&c,ids[k],sum[ids[k]]);
    }
    c.p[c.n]=c.nnz;free(mark);free(ids);free(sum);return c;
}
static Mat symmetrize(Mat a) {
    Mat t=transpose(a),u=mat(a.n,a.m,2*a.nnz);
    for(int i=0;i<a.n;i++) {
        u.p[i]=u.nnz;int k=a.p[i],q=t.p[i];
        while(k<a.p[i+1]||q<t.p[i+1]) {
            int j=k<a.p[i+1]?a.j[k]:a.n, h=q<t.p[i+1]?t.j[q]:a.n;
            double v;
            if(j<h) v=0.5*a.v[k++]; else if(h<j) {j=h;v=0.5*t.v[q++];} else v=0.5*a.v[k++]+0.5*t.v[q++];
            if(v!=0) add(&u,j,v);
        }
    }
    u.p[u.n]=u.nnz;drop(t);drop(a);return u;
}
static int strong(double v,double cut) { return cut>0?v<=-cut:cut<0&&v>=-cut; }
static Mat strengths(Mat a,double *cut) {
    Mat s=mat(a.n,a.n,a.nnz);
    for(int i=0;i<a.n;i++) {
        double neg=0,pos=0; s.p[i]=s.nnz;
        for(int k=a.p[i];k<a.p[i+1];k++) if(a.j[k]!=i) { if(a.v[k]<-neg) neg=-a.v[k]; if(a.v[k]>pos) pos=a.v[k]; }
        cut[i]=0.25*(neg>0?neg:-pos);
        for(int k=a.p[i];k<a.p[i+1];k++) if(a.j[k]!=i&&strong(a.v[k],cut[i])) add(&s,a.j[k],1);
    }
    s.p[s.n]=s.nnz;return s;
}
static int common(Mat s,const int *c,int i,int j) {
    int k=s.p[i],q=s.p[j];
    while(k<s.p[i+1]&&q<s.p[j+1]) {
        int a=s.j[k],b=s.j[q];if(a<b) k++;else if(b<a) q++;else {if(c[a]>0)return 1;k++;q++;}
    }
    return 0;
}
static int split(Mat s,int *c) {
    int n=s.n,*head=iv(n),*next=iv(n),*snap=iv(n),high=0,nc=0; Mat st=transpose(s);
    for(int i=0;i<n;i++) head[i]=-1;
    for(int i=n-1;i>=0;i--) { int d=st.p[i+1]-st.p[i];next[i]=head[d];head[d]=i;if(d>high)high=d; }
    for(int d=high;d>=0;d--) for(int i=head[d];i>=0;i=next[i]) if(!c[i]) {
        c[i]=1;for(int k=st.p[i];k<st.p[i+1];k++) if(!c[st.j[k]]) c[st.j[k]]=-1;
    }
    memcpy(snap,c,(size_t)n*sizeof(int));
    for(int i=0;i<n;i++) if(c[i]<0) for(int k=s.p[i];k<s.p[i+1];k++) {
        int j=s.j[k]; if(c[j]<0&&!common(s,snap,i,j)) { c[i]=1; break; }
    }
    for(int i=0;i<n;i++) if(c[i]>0) c[i]=nc++;
    drop(st);free(head);free(next);free(snap);return nc;
}
static Mat interpolate(Mat a,const double *d,const double *cut,const int *c,int nc) {
    Mat p=mat(a.n,nc,a.nnz);
    for(int i=0;i<a.n;i++) {
        p.p[i]=p.nnz;
        if(c[i]>=0) { add(&p,c[i],1);continue; }
        double neg=0,sel=0,pos=0;
        for(int k=a.p[i];k<a.p[i+1];k++) if(a.j[k]!=i) {
            double v=a.v[k];if(v<0) { neg+=v;if(c[a.j[k]]>=0&&strong(v,cut[i])) sel+=v; } else pos+=v;
        }
        double scale=cut[i]<0?1/d[i]:(neg/sel)/(d[i]+pos);
        for(int k=a.p[i];k<a.p[i+1];k++) if(c[a.j[k]]>=0&&strong(a.v[k],cut[i])) add(&p,c[a.j[k]],-a.v[k]*scale);
    }
    p.p[p.n]=p.nnz;return p;
}
static double *spmv(Mat a,const double *x) {
    double *y=dv(a.n);for(int i=0;i<a.n;i++) for(int k=a.p[i];k<a.p[i+1];k++) y[i]+=a.v[k]*x[a.j[k]];return y;
}
static double *residual(Mat a,const double *x,const double *b) {
    double *r=spmv(a,x); for(int i=0;i<a.n;i++) r[i]=b[i]-r[i]; return r;
}
typedef struct Level { Mat a,p,pt; double *d,*l; struct Level *coarse; } Level;
static Level *setup(Mat a) {
    int n=a.n; Level *h=zero(1,sizeof(Level));h->a=a;h->d=dv(n);
    for(int i=0;i<n;i++) { h->d[i]=lookup(a,i,i);assert(h->d[i]>0); }
    if(n<=32) {
        h->l=dv(n*n);
        for(int i=0;i<n;i++) for(int j=0;j<=i;j++) {
            double s=lookup(a,i,j);for(int k=0;k<j;k++)s-=h->l[i*n+k]*h->l[j*n+k];
            h->l[i*n+j]=i==j?sqrt(s):s/h->l[j*n+j];
        }
        return h;
    }
    double *cut=dv(n);int *c=iv(n);Mat s=strengths(a,cut);int nc=split(s,c);drop(s);
    if(4*nc<3*n) {
        h->p=interpolate(a,h->d,cut,c,nc);h->pt=transpose(h->p);
        Mat ap=product(a,h->p),ac=symmetrize(product(h->pt,ap));drop(ap);h->coarse=setup(ac);
    }
    free(cut);free(c);return h;
}
static void dispose(Level *h) {
    if(h->coarse){dispose(h->coarse);drop(h->p);drop(h->pt);drop(h->coarse->a);free(h->coarse);}
    free(h->d);free(h->l);
}
static double *cycle(const Level *h,const double *b) {
    Mat a=h->a;int n=a.n;double *x=dv(n);
    if(h->l) {
        double *y=dv(n);
        for(int i=0;i<n;i++){double s=b[i];for(int j=0;j<i;j++)s-=h->l[i*n+j]*y[j];y[i]=s/h->l[i*n+i];}
        for(int i=n-1;i>=0;i--){double s=y[i];for(int j=i+1;j<n;j++)s-=h->l[j*n+i]*x[j];x[i]=s/h->l[i*n+i];}
        free(y);return x;
    }
    for(int pass=0;pass<4;pass++) {
        if(pass==2&&h->coarse) {
            double *r=residual(a,x,b),*bc=spmv(h->pt,r),*e=cycle(h->coarse,bc),*y=spmv(h->p,e);
            for(int i=0;i<n;i++) x[i]+=y[i];
            free(r);free(bc);free(e);free(y);
        }
        for(int k=0;k<n;k++) {
            int i=pass<2?k:n-1-k;double s=b[i];
            for(int q=a.p[i];q<a.p[i+1];q++)if(a.j[q]!=i)s-=a.v[q]*x[a.j[q]];
            x[i]=s/h->d[i];
        }
    }
    return x;
}
static double *pcg(Level *h,const double *b,int *steps) {
    Mat a=h->a;int n=a.n;double den=sqrt(dot(b,b,n)),*x=dv(n),*r=dv(n),*solution=dv(n);
    for(int i=0;i<n;i++) r[i]=b[i]/den;
    double *p=cycle(h,r),rho=dot(r,p,n);
    for(int k=1;k<=60;k++) {
        double *q=spmv(a,p),alpha=rho/dot(p,q,n);
        for(int i=0;i<n;i++) { x[i]+=p[i]*alpha; solution[i]=den*x[i]; }
        double *rt=residual(a,solution,b);double rel=sqrt(dot(rt,rt,n))/den;
        if(rel<=1e-10){free(x);free(r);free(p);free(q);free(rt);*steps=k;return solution;}
        for(int i=0;i<n;i++)r[i]-=alpha*q[i];
        int restart=sqrt(dot(r,r,n))<=1e-10;
        if(restart) for(int i=0;i<n;i++) r[i]=rt[i]/den;
        double *z=cycle(h,r),rho1=dot(r,z,n),beta=rho1/rho;
        for(int i=0;i<n;i++)p[i]=restart?z[i]:z[i]+beta*p[i];
        rho=rho1;free(q);free(rt);free(z);
    }
    abort();
}
int main(int argc,char **argv) {
    if(argc!=2) return 2;
    double *x,*u,*b;int n,k=0;uint64_t begin,elapsed;
    if(!strcmp(argv[1],"amg2")) {
        Mat a=jump(128);n=a.n;u=signal(n);b=spmv(a,u);
        begin=now_ns();Level *h=setup(a);x=pcg(h,b,&k);elapsed=now_ns()-begin;dispose(h);free(h);drop(a);
    } else {
        Grid g;
        if(!strcmp(argv[1],"gmg2"))g=grid(257,1);else if(!strcmp(argv[1],"gmg3"))g=grid(33,33);else return 2;
        n=g.m;u=signal(n);b=field(g,u,NULL);
        begin=now_ns();x=gmg(g,b,&k);elapsed=now_ns()-begin;
    }
    printf("CHECK %d %u %llu\n",k,(unsigned)checksum(x,n),(unsigned long long)elapsed);
    free(u);free(b);free(x);return 0;
}
