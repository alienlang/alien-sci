#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Standalone binary64 baselines. The fixture encodes a Siddon plan, not a reconstruction. */
static const double pi = 3.141592653589793;
typedef struct { uint32_t nx, nd, nv, nz; } Shape;
typedef struct { Shape s; uint32_t *off, *idx; double *w; } Plan;
static void demand(int ok) { if (!ok) abort(); }
static void *alloc(size_t n, size_t z) { void *p = calloc(n, z); demand(p != NULL); return p; }
static uint32_t rows(Shape s) { return s.nd * s.nv; }
static uint32_t pixels(Shape s) { return s.nx * s.nx; }
static double pitch(Shape s) { return 2.0 / s.nx; }
static double angle(Shape s, uint32_t k) { return k * (pi / s.nv); }
static double coord(uint32_t i, uint32_t n, double h) { return h * (i - 0.5 * (n - 1)); }
static double datum(uint32_t i) { return 0.125 + (double)((313u * i + 17u) % 997u) / 997.0; }
static void io(FILE *f, void *p, size_t z, size_t n, int wr) {
    demand((wr ? fwrite(p,z,n,f) : fread(p,z,n,f)) == n);
}
static void transfer(const char *dir, const char *name, Plan *p, int wr) {
    char path[4096]; int chars = snprintf(path, sizeof(path), "%s/%s.bin", dir, name);
    demand(chars > 0 && (size_t)chars < sizeof(path));
    FILE *f = fopen(path, wr ? "wb" : "rb"); demand(f != NULL);
    uint32_t header[] = {p->s.nx,p->s.nd,p->s.nv,p->s.nz};
    io(f, header, sizeof(uint32_t), 4, wr);
    Shape s = {header[0],header[1],header[2],header[3]};
    demand(s.nx > 0 && s.nx <= 128 && s.nd > 0 && s.nd <= 185 && s.nv > 0 && s.nv <= 180 && s.nz <= 9000000);
    p->s = s;
    const uint32_t ro = rows(s)+1;
    if (!wr) { p->off = alloc(ro,4); p->idx = alloc(s.nz,4); p->w = alloc(s.nz,8); }
    io(f,p->off,4,ro,wr); io(f,p->idx,4,s.nz,wr);
    uint32_t pad = 0;
    if ((ro+s.nz)&1u) io(f,&pad,4,1,wr);
    io(f,p->w,8,s.nz,wr); demand(fclose(f) == 0);
}
static void release(Plan p) { free(p.off); free(p.idx); free(p.w); }
static void slab(double o,double d,uint32_t n,double *lo,double *hi) {
    if (d>0.0) { *lo=-o/d; *hi=(n-o)/d; }
    else if (d<0.0) { *lo=(n-o)/d; *hi=-o/d; }
    else if (o>=0.0 && o<n) { *lo=-1e100; *hi=1e100; }
    else { *lo=1.0; *hi=0.0; }
}
static int cell(double v, int sign, int n) {
    v=fmin(fmax(v,0.0),n); int k=(int)v;
    return k==0 ? 0 : k>=n ? n-1 : sign<0 && v==k ? k-1 : k;
}
static int entry(double o, double d, int sign, int n, double start) {
    int k=cell(o+start*d,sign,n);
    if (sign>0) { if (k>0 && start<(k-o)/d) return k-1; if (k+1<n && start>=(k+1-o)/d) return k+1; }
    else if (sign<0) { if (k+1<n && start<(k+1-o)/d) return k+1; if (k>0 && start>=(k-o)/d) return k-1; }
    return k;
}
static void trace(Plan *p, double c, double s, double offset) {
    int n=(int)p->s.nx, sx=(-s>0.0)-(-s<0.0), sy=(c>0.0)-(c<0.0);
    double ox=offset*c+0.5*n,oy=offset*s+0.5*n, lx,hx,ly,hy;
    slab(ox,-s,p->s.nx,&lx,&hx); slab(oy,c,p->s.nx,&ly,&hy);
    double start=fmax(lx,ly),stop=fmin(hx,hy);
    if (!(start<stop)) return;
    int x=entry(ox,-s,sx,n,start),y=entry(oy,c,sy,n,start);
    while (x>=0 && x<n && y>=0 && y<n) {
        double tx=sx ? (x+(sx>0)-ox)/(-s) : 1e100;
        double ty=sy ? (y+(sy>0)-oy)/c : 1e100;
        double next=fmin(stop,fmin(tx,ty));
        if (next>start) { uint32_t j=p->s.nz++; p->idx[j]=(uint32_t)(x+n*y); p->w[j]=pitch(p->s)*(next-start); }
        if (next>=stop) break;
        x+=(tx<=ty)*sx; y+=(ty<=tx)*sy; start=fmax(start,next);
    }
}
static void generate(const char *dir, const char *name, Shape s) {
    uint32_t n=rows(s), cap=(2*s.nx+1)*n;
    Plan p={s,alloc(n+1,4),alloc(cap,4),alloc(cap,8)};
    for (uint32_t a=0;a<s.nv;++a) {
        double c=cos(angle(s,a)), z=sin(angle(s,a));
        for (uint32_t d=0;d<s.nd;++d) {
            trace(&p,c,z,coord(d,s.nd,1.0));
            p.off[a*s.nd+d+1]=p.s.nz;
        }
    }
    transfer(dir,name,&p,1); release(p);
}
static void validate_input(Plan p, const double *x, uint32_t n) {
    for (uint32_t j=0;j<n;++j) demand(isfinite(x[j]));
    demand(p.off[0]==0 && p.off[rows(p.s)]==p.s.nz);
}
static void forward(Plan p,const double *x,double *y) {
    uint32_t n=pixels(p.s);
    validate_input(p,x,n);
    for (uint32_t i=0;i<rows(p.s);++i) {
        double sum=0.0;
        demand(p.off[i]<=p.off[i+1] && p.off[i+1]<=p.s.nz);
        for (uint32_t j=p.off[i];j<p.off[i+1];++j) {
            uint32_t k=p.idx[j]; double w=p.w[j];
            demand(k<n && w>0.0 && isfinite(w)); sum+=w*x[k];
        }
        demand(isfinite(sum)); y[i]=sum;
    }
}
static void back(Plan p,const double *y,double *x) {
    uint32_t n=pixels(p.s);
    validate_input(p,y,rows(p.s)); memset(x,0,n*sizeof(double));
    for (uint32_t i=0;i<rows(p.s);++i) {
        demand(p.off[i]<=p.off[i+1] && p.off[i+1]<=p.s.nz);
        for (uint32_t j=p.off[i];j<p.off[i+1];++j) {
            uint32_t k=p.idx[j]; double w=p.w[j];
            demand(k<n && w>0.0 && isfinite(w)); x[k]+=w*y[i];
        }
    }
    for (uint32_t j=0;j<n;++j) demand(isfinite(x[j]));
}
static void mlem(Plan p,const double *y,double *x) {
    uint32_t nr=rows(p.s),n=pixels(p.s);
    double *pred=alloc(nr,8),*grad=alloc(n,8),*sens=alloc(n,8);
    for (uint32_t i=0;i<n;++i) x[i]=1.0;
    for (uint32_t i=0;i<nr;++i) pred[i]=1.0;
    back(p,pred,sens);
    for (uint32_t k=0;k<20;++k) {
        forward(p,x,pred);
        for (uint32_t i=0;i<nr;++i) { demand(y[i]==0.0 || pred[i]>0.0); pred[i]=y[i]==0.0 ? 0.0 : y[i]/pred[i]; }
        back(p,pred,grad);
        for (uint32_t i=0;i<n;++i) x[i]=sens[i]>0.0 ? x[i]*(grad[i]/sens[i]) : 0.0;
    }
    free(pred); free(grad); free(sens);
}
static void fft(double *re,double *im,unsigned n,int inv,const double *cs,const double *ss) {
    for (unsigned i=1,j=0;i<n;++i) {
        unsigned b=n>>1; for (;j&b;b>>=1) j^=b; j^=b;
        if (i<j) { double t=re[i]; re[i]=re[j]; re[j]=t; t=im[i]; im[i]=im[j]; im[j]=t; }
    }
    for (unsigned m=2;m<=n;m*=2) for (unsigned i=0;i<n;i+=m) for (unsigned j=0;j<m/2;++j) {
        unsigned a=i+j,b=a+m/2,k=j*(2*n/m);
        double c=cs[k],s=inv ? -ss[k] : ss[k];
        double x=c*re[b]-s*im[b],y=s*re[b]+c*im[b];
        re[b]=re[a]-x; im[b]=im[a]-y; re[a]+=x; im[a]+=y;
    }
    if (inv) for (unsigned i=0;i<n;++i) { re[i]/=n; im[i]/=n; }
}
/* Pack even and odd lanes into a half-length transform, then separate the Hermitian bins. */
static void rfft(const double *x,unsigned count,unsigned m,double *re,double *im,double *xr,double *xi,
                 const double *cs,const double *ss) {
    for (unsigned j=0;j<m;++j) {
        re[j]=2*j<count ? x[2*j] : 0.0; im[j]=2*j+1<count ? x[2*j+1] : 0.0;
    }
    fft(re,im,m,0,cs,ss);
    xr[0]=re[0]+im[0]; xr[m]=re[0]-im[0]; xi[0]=xi[m]=0.0;
    for (unsigned j=1;j<m;++j) {
        double er=0.5*(re[j]+re[m-j]),ei=0.5*(im[j]-im[m-j]);
        double or0=0.5*(im[j]+im[m-j]),oi=0.5*(re[m-j]-re[j]);
        xr[j]=er+(cs[j]*or0-ss[j]*oi); xi[j]=ei+(ss[j]*or0+cs[j]*oi);
    }
}
static void irfft(double *x,unsigned count,unsigned m,double *re,double *im,const double *xr,const double *xi,
                  const double *cs,const double *ss) {
    for (unsigned j=0;j<m;++j) {
        double er=0.5*(xr[j]+xr[m-j]),ei=0.5*(xi[j]-xi[m-j]);
        double dr=0.5*(xr[j]-xr[m-j]),di=0.5*(xi[j]+xi[m-j]);
        re[j]=er-(cs[j]*di-ss[j]*dr); im[j]=ei+(cs[j]*dr+ss[j]*di);
    }
    fft(re,im,m,1,cs,ss);
    for (unsigned j=0;j<count;++j) x[j]=(j&1) ? im[j/2] : re[j/2];
}
static void fbp(Shape s,const double *in,double *out) {
    unsigned n=4; while(n<2*s.nd) n*=2;
    unsigned m=n/2;
    double *h=alloc(m+1,8),*re=alloc(m,8),*im=alloc(m,8),*cs=alloc(m+1,8),*ss=alloc(m+1,8);
    double *v=alloc(rows(s),8),*c=alloc(s.nv,8),*z=alloc(s.nv,8),*kernel=alloc(n,8);
    double *xr=alloc(m+1,8),*xi=alloc(m+1,8),d=pitch(s);
    for(unsigned i=0;i<=m;++i){ cs[i]=cos(-2*pi*i/n); ss[i]=sin(-2*pi*i/n); }
    kernel[0]=0.25/d;
    for(unsigned i=1;i<s.nd;i+=2){ double q=pi*i; kernel[i]=kernel[n-i]=-1.0/(d*(q*q)); }
    rfft(kernel,n,m,re,im,h,xi,cs,ss);
    for(unsigned j=0;j<s.nv;++j){
        rfft(in+j*s.nd,s.nd,m,re,im,xr,xi,cs,ss);
        for(unsigned i=0;i<=m;++i){ xr[i]*=h[i]; xi[i]*=h[i]; }
        irfft(v+j*s.nd,s.nd,m,re,im,xr,xi,cs,ss);
        c[j]=cos(angle(s,j)); z[j]=sin(angle(s,j));
    }
    for(unsigned i=0;i<pixels(s);++i){
        double x=coord(i%s.nx,s.nx,d),y=coord(i/s.nx,s.nx,d),a=0.0;
        for(unsigned j=0;j<s.nv;++j){
            double q=0.5*(s.nd-1)+(x*c[j]+y*z[j])/d;
            if(q<=-1 || q>=s.nd) continue;
            int k=(int)floor(q); double f=q-k;
            double u=k>=0 ? v[j*s.nd+(unsigned)k] : 0.0;
            double w=k+1<(int)s.nd ? v[j*s.nd+(unsigned)(k+1)] : 0.0;
            a+=((1-f)*u+f*w)*(pi/s.nv);
        }
        out[i]=a;
    }
    free(h); free(re); free(im); free(cs); free(ss); free(v); free(c); free(z); free(kernel); free(xr); free(xi);
}
static uint32_t checksum(const double *x,uint32_t n) {
    uint32_t h=2166136261u;
    for(uint32_t i=0;i<n;++i) h=(h^(uint32_t)(int32_t)floor(x[i]*8192+0.5))*16777619u;
    return h;
}
static uint64_t now(void) {
    struct timespec t; demand(clock_gettime(CLOCK_MONOTONIC,&t)==0);
    return (uint64_t)t.tv_sec*1000000000u+(uint64_t)t.tv_nsec;
}
int main(int argc,char **argv) {
    if(argc!=3) return 2;
    if(strcmp(argv[1],"gen")==0){
        generate(argv[2],"forward",(Shape){128,185,180,0});
        generate(argv[2],"mlem",(Shape){64,95,90,0}); return 0;
    }
    const int b=strcmp(argv[2],"fbp")==0, em=strcmp(argv[2],"mlem")==0;
    if(!b && !em && strcmp(argv[2],"forward")!=0) return 2;
    Plan p={{128,185,180,0},NULL,NULL,NULL}; if(!b) transfer(argv[1],argv[2],&p,0);
    uint32_t nr=rows(p.s), n=pixels(p.s), outn=b||em ? n : nr;
    double *x=alloc(n,8),*y=alloc(nr,8),*out=alloc(outn,8);
    for(uint32_t i=0;i<n;++i) x[i]=datum(i);
    if(em) forward(p,x,y); else if(b) for(uint32_t i=0;i<nr;++i) y[i]=datum(i);
    uint64_t start=0,elapsed=0;
    for(unsigned i=0;i<2;++i){
        if(i) start=now();
        if(b) fbp(p.s,y,out); else if(em) mlem(p,y,out); else forward(p,x,out);
        if(i) elapsed=now()-start;
    }
    printf("CHECK %u %u %llu\n",checksum(out,outn),outn,(unsigned long long)elapsed);
    free(x); free(y); free(out); release(p); return 0;
}
