#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { double x[64]; } Mat;
typedef struct { Mat f, h, q, r, p0; int n; } Model;
typedef struct { double ll; double *tape; Mat a, p; } Filter;
typedef struct { double ll; double *means, *covs, *lags; } Smooth;

static Mat eye(int n, double v) {
    Mat a = {0}; for (int i=0;i<n;i++) a.x[i*n+i]=v; return a;
}
static Mat trans(Mat a,int m,int n) {
    Mat b={0}; for(int i=0;i<m;i++) for(int j=0;j<n;j++) b.x[j*m+i]=a.x[i*n+j]; return b;
}
static Mat lin(Mat a,Mat b,int n,double scale) {
    for(int i=0;i<n;i++) a.x[i]+=scale*b.x[i];
    return a;
}
static Mat scale(Mat a,int n,double v) {
    for(int i=0;i<n;i++) a.x[i]*=v;
    return a;
}
static Mat mm(Mat a,Mat b,int m,int k,int n) {
    Mat c={0};
    for(int i=0;i<m;i++) for(int j=0;j<n;j++) {
        double s=0; for(int h=0;h<k;h++) s+=a.x[i*k+h]*b.x[h*n+j]; c.x[i*n+j]=s;
    }
    return c;
}
static Mat sym(Mat a,int n) {
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) {
        double x=a.x[i*n+j],y=a.x[j*n+i]; a.x[i*n+j]=a.x[j*n+i]=(x==y?x:.5*x+.5*y);
    }
    return a;
}
static Mat congr(Mat a,Mat b,int m,int n) { return mm(mm(a,b,m,n,n),trans(a,m,n),m,n,m); }
static Mat quad(Mat a,Mat b,int m,int n) { return mm(trans(a,m,n),mm(b,a,m,m,n),n,m,n); }
static Mat chol(Mat a,int n) {
    Mat l={0}; double d[8];
    for(int i=0;i<n;i++) d[i]=sqrt(a.x[i*n+i]);
    for(int i=0;i<n;i++) for(int j=0;j<=i;j++) {
        double s=0; for(int k=0;k<j;k++) s+=l.x[i*n+k]*l.x[j*n+k];
        double x=i==j?1:a.x[i*n+j]/fmax(d[i],d[j])/fmin(d[i],d[j]);
        l.x[i*n+j]=i==j?sqrt(x-s):(x-s)/l.x[j*n+j];
    }
    for(int i=0;i<n;i++) for(int j=0;j<=i;j++) l.x[i*n+j]*=d[i];
    return l;
}
static Mat solve(Mat l,Mat y,int n,int k) {
    Mat x={0};
    for(int col=0;col<k;col++) {
        for(int i=0;i<n;i++) {
            double s=0; for(int j=0;j<i;j++) s+=l.x[i*n+j]*x.x[j*k+col];
            x.x[i*k+col]=(y.x[i*k+col]-s)/l.x[i*n+i];
        }
        for(int i=n-1;i>=0;i--) {
            double s=0; for(int j=i+1;j<n;j++) s+=l.x[j*n+i]*x.x[j*k+col];
            x.x[i*k+col]=(x.x[i*k+col]-s)/l.x[i*n+i];
        }
    }
    return x;
}
static Model model(int n) {
    Model m={.q=eye(n,.125),.r=eye(4,.375),.p0=eye(n,.5),.n=n};
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) m.f.x[i*n+j]=i==j?.6875-i/64.:( (i*3+j*5)%7-3)/128.;
    for(int i=0;i<4;i++) for(int j=0;j<n;j++) m.h.x[i*n+j]=i==j?1:((i*5+j*3)%9-4)/16.;
    return m;
}
static int width(int n) { return 7*n+4*n*n+20; }
static Mat take(const double *p,int n) { Mat a={0}; memcpy(a.x,p,(size_t)n*sizeof(double)); return a; }
static void store(double **p,Mat a,int n) { memcpy(*p,a.x,(size_t)n*sizeof(double)); *p+=n; }
static double *alloc(size_t n) { double *p=calloc(n,sizeof(double)); if(!p) abort(); return p; }
static Filter filter(Model m,const double *y,int t) {
    const int n=m.n, nn=n*n, p=4; Mat a={0},v=m.p0; double ll=0;
    double *tape=alloc((size_t)width(n)*t), *dst=tape;
    for(int i=0;i<t;i++) {
        Mat residual=lin(take(y+i*p,p),mm(m.h,a,p,n,1),p,-1);
        Mat ph=mm(v,trans(m.h,p,n),n,n,p);
        Mat innovation=sym(lin(congr(m.h,v,p,n),m.r,p*p,1),p);
        for (int row=0;row<p;row++) {
            double floor=1e-14*m.r.x[row*p+row];
            for (int j=0;j<n;j++) {
                double z=m.h.x[row*n+j]*(1e-7*sqrt(fmax(v.x[j*n+j],0.0)));
                floor+=z*z;
            }
            assert(innovation.x[row*p+row]>floor);
        }
        Mat root=chol(innovation,p);
        Mat gain=trans(solve(root,trans(ph,n,p),p,n),p,n);
        Mat alpha=solve(root,residual,p,1), w=solve(root,eye(p,1),p,p);
        Mat g=mm(trans(m.h,p,n),alpha,n,p,1), u=mm(trans(m.h,p,n),solve(root,m.h,p,n),n,p,n);
        Mat pending=lin(eye(n,1),mm(gain,m.h,n,p,n),nn,-1);
        Mat l=mm(m.f,pending,n,n,n), b=lin(a,mm(gain,residual,n,p,1),n,1);
        Mat cov=sym(lin(congr(pending,v,n,n),congr(gain,m.r,n,p),nn,1),n);
        double ld=0, q=0;
        for(int j=0;j<p;j++) { ld+=log(root.x[j*p+j]); q+=residual.x[j]*alpha.x[j]; }
        ll-=.5*(p*1.8378770664093453+(ld*2+q));
        store(&dst,a,n); store(&dst,v,nn); store(&dst,b,n); store(&dst,cov,nn); store(&dst,l,nn);
        store(&dst,g,n); store(&dst,u,nn); store(&dst,gain,n*p); store(&dst,w,p*p); store(&dst,alpha,p);
        a=mm(m.f,b,n,n,1); v=sym(lin(congr(m.f,cov,n,n),m.q,nn,1),n);
    }
    return (Filter){ll,tape,a,v};
}
static Smooth smooth(Model m,const double *y,int t) {
    Filter z=filter(m,y,t); int n=m.n, nn=n*n; Mat r={0},info={0},left=eye(n,1);
    double *means=alloc((size_t)t*n), *covs=alloc((size_t)t*nn), *lags=alloc((size_t)(t-1)*nn);
    for(int i=t-1;i>=0;i--) {
        const double *row=z.tape+(size_t)i*width(n);
        Mat p=take(row+n,nn), b=take(row+n+nn,n), v=take(row+2*n+nn,nn);
        Mat l=take(row+2*n+2*nn,nn),g=take(row+2*n+3*nn,n),u=take(row+3*n+3*nn,nn);
        Mat r0=lin(g,mm(trans(l,n,n),r,n,n,1),n,1), n0=sym(lin(u,quad(l,info,n,n),nn,1),n);
        Mat fv=mm(m.f,v,n,n,n), mean=b, cov=v;
        double *out=means+i*n,*outc=covs+i*nn;
        if(i<t-1) {
            mean=lin(b,mm(trans(fv,n,n),r,n,n,1),n,1); cov=sym(lin(v,quad(fv,info,n,n),nn,-1),n);
            double *pl=lags+i*nn; store(&pl,mm(left,fv,n,n,n),nn);
        }
        store(&out,mean,n); store(&outc,cov,nn);
        r=r0; info=n0; left=lin(eye(n,1),mm(p,info,n,n,n),nn,-1);
    }
    free(z.tape);
    return (Smooth){z.ll,means,covs,lags};
}
static void release(Smooth s) { free(s.means); free(s.covs); free(s.lags); }
static Model mstep(Model m,Smooth z,const double *y,int t) {
    int n=m.n, nn=n*n,p=4; Mat q={0},r={0},old={0},oldv={0};
    for(int i=0;i<t;i++) {
        Mat x=take(z.means+i*n,n), v=take(z.covs+i*nn,nn), yi=take(y+i*p,p);
        if(i>0) {
            Mat e=lin(x,mm(m.f,old,n,n,1),n,-1);
            Mat lf=mm(take(z.lags+(i-1)*nn,nn),trans(m.f,n,n),n,n,n);
            Mat cp=lin(lin(v,congr(m.f,oldv,n,n),nn,1),lin(lf,trans(lf,n,n),nn,1),nn,-1);
            q=lin(q,lin(cp,mm(e,e,n,1,n),nn,1),nn,1);
        }
        Mat ey=lin(yi,mm(m.h,x,p,n,1),p,-1);
        r=lin(r,lin(congr(m.h,v,p,n),mm(ey,ey,p,1,p),p*p,1),p*p,1);
        old=x; oldv=v;
    }
    m.q=sym(scale(q,nn,1./(t-1)),n); m.r=sym(scale(r,p*p,1./t),p);
    return m;
}
static uint32_t checksum(double v,uint32_t h) {
    return (uint32_t)((uint64_t)h*65599u+(uint64_t)llround(v*1e6))&UINT32_C(2147483647);
}
static uint32_t fold(const double *a,size_t n,uint32_t h) {
    double s=0,v=0; for(size_t i=0;i<n;i++) { s+=a[i]; v+=a[i]*(1+i%13); }
    return checksum(v,checksum(s,h));
}
static uint32_t work(const char *mode,Model m,const double *y,int t) {
    int n=m.n; uint32_t h;
    if(!strcmp(mode,"filter")) {
        Filter z=filter(m,y,t);
        h=fold(z.p.x,n*n,fold(z.a.x,n,fold(z.tape,(size_t)t*width(n),checksum(z.ll,0)))); free(z.tape);
    } else {
        Smooth z=smooth(m,y,t);
        if(!strcmp(mode,"smooth")) h=fold(z.lags,(size_t)(t-1)*n*n,fold(z.covs,(size_t)t*n*n,fold(z.means,(size_t)t*n,checksum(z.ll,0))));
        else {
            double history[26]; history[0]=z.ll;
            for(int i=1;i<=25;i++) {
                Model m2=mstep(m,z,y,t); Smooth z2=smooth(m2,y,t);
                assert(z2.ll>=z.ll); release(z); z=z2; m=m2; history[i]=z.ll;
            }
            h=fold(m.r.x,16,fold(m.q.x,n*n,fold(history,26,(uint32_t)n)));
        }
        release(z);
    }
    return h;
}
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec*1000.+t.tv_nsec/1e6; }
int main(int argc,char **argv) {
    if(argc!=2 || (strcmp(argv[1],"filter") && strcmp(argv[1],"smooth") && strcmp(argv[1],"em"))) return 2;
    int is_em=!strcmp(argv[1],"em"),t=is_em?2000:10000,n=is_em?6:8;
    double *y=alloc((size_t)t*4);
    for(int i=0;i<t;i++) for(int c=0;c<4;c++) y[4*i+c]=((i*(11+c)+c*17)%113-56)/64.+((i*(19+c*2)+c*11)%67-33)/128.;
    Model m=model(n); uint32_t warm=work(argv[1],m,y,t); double begin=now(); uint32_t h=work(argv[1],m,y,t); double ms=now()-begin;
    assert(h==warm); free(y); printf("CHECK %u %.8f\n",h,ms); return 0;
}
