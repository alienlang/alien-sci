/* Independent MNA reference for the SPICE benchmark fixtures. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double tau = 6.283185307179586;
static uint32_t fold(uint32_t h, double v) {
    return (h * UINT32_C(65599) + (uint32_t)llround(v * 1e7)) & UINT32_C(2147483647);
}
static void put(double *a, int n, int r, int c, double v) { a[r*(n+1)+c] += v; }
static void coef(double *a, int n, int r, int c, double v) {
    if (r && c) put(a,n,r,c,v);
}
static void dc_rhs(double *a,int n,int r,double v) { if (r) put(a,n,r,n,v); }
static void diff(double *a,int n,int r,int p,int m,double g) {
    coef(a,n,r,p,g); coef(a,n,r,m,-g);
}
static void conduct(double *a,int n,int p,int m,double g) {
    diff(a,n,p,p,m,g); diff(a,n,m,p,m,-g);
}
static void branch(double *a,int n,int p,int m,int b) {
    coef(a,n,p,b,1); coef(a,n,m,b,-1); diff(a,n,b,p,m,1);
}
static void solve(double *a, double *x, int n) {
    int s=n+1;
    for (int k=0;k<n;++k) {
        int p=k;
        for (int i=k+1;i<n;++i) if (fabs(a[i*s+k])>fabs(a[p*s+k])) p=i;
        if (!isfinite(a[p*s+k]) || a[p*s+k]==0) abort();
        for (int j=k;p!=k && j<s;++j) { double t=a[k*s+j]; a[k*s+j]=a[p*s+j]; a[p*s+j]=t; }
        for (int i=k+1;i<n;++i) {
            if (a[i*s+k]==0) continue;
            double q=a[i*s+k]/a[k*s+k];
            for (int j=k+1;j<s;++j) a[i*s+j]-=q*a[k*s+j];
        }
    }
    for (int i=n-1;i>=0;--i) {
        double v=a[i*s+n];
        for (int j=i+1;j<n;++j) v-=a[i*s+j]*x[j];
        x[i]=v/a[i*s+i];
        if (!isfinite(x[i])) abort();
    }
}
static uint32_t mesh(void) {
    enum { n=256 };
    double *a=calloc(n*(n+1),sizeof(*a)), x[n];
    if (!a) abort();
    uint32_t h=0;
    for (int i=0;i<20;++i) {
        memset(a,0,n*(n+1)*sizeof(*a)); a[0]=1;
        int b=226;
        for (int y=0;y<15;++y) for (int k=0;k<15;++k) {
            int p=1+y*15+k;
            if (!k || k==14) { branch(a,n,p,0,b); dc_rhs(a,n,b,k==14); ++b; }
            if (k) conduct(a,n,p,p-1,.001);
            if (y) conduct(a,n,p,p-15,.001);
        }
        solve(a,x,n);
        for (int j=1;j<=225;++j) h=fold(h,x[j]);
    }
    free(a);
    return h;
}
static void diode(double *a,const double *x,int n,int p,int m,int b) {
    double z=(x[p]-x[m])/.025852, i=1e-12*expm1(z), gd=1e-12*exp(z)/.025852;
    coef(a,n,p,b,1); coef(a,n,m,b,-1);
    dc_rhs(a,n,p,-x[b]); dc_rhs(a,n,m,x[b]);
    diff(a,n,b,p,m,-gd); coef(a,n,b,b,1); dc_rhs(a,n,b,i-x[b]);
}
static uint32_t bridge(void) {
    enum { n=9 };
    double x[n]={0}, a[n*(n+1)], dx[n], old_i=0, last=0;
    uint32_t h=0;
    for (int i=1;i<=400;++i) {
        double now=i==400?.01:i*.000025, g=2*1e-5/(now-last), v0=x[2]-x[3];
        double src=3*sin(tau*100*now), v;
        int j;
        for (j=0;j<80;++j) {
            memset(a,0,sizeof(a)); a[0]=1;
            branch(a,n,1,0,4); dc_rhs(a,n,1,-x[4]); dc_rhs(a,n,4,src-x[1]);
            diode(a,x,n,1,2,5); diode(a,x,n,0,2,6); diode(a,x,n,3,1,7); diode(a,x,n,3,0,8);
            v=x[2]-x[3];
            double cur=.001*v+g*(v-v0)-old_i;
            conduct(a,n,2,3,g+.001); conduct(a,n,2,0,1e-7); conduct(a,n,3,0,1e-7);
            dc_rhs(a,n,2,-cur-1e-7*x[2]); dc_rhs(a,n,3,cur-1e-7*x[3]);
            solve(a,dx,n);
            double d=0;
            for (int k=1;k<n;++k) { x[k]+=dx[k]; d=fmax(d,fabs(dx[k])); }
            if (d<1e-12) break;
        }
        if (j==80) abort();
        v=x[2]-x[3]; old_i=g*(v-v0)-old_i; last=now;
        h=fold(h,v);
    }
    return h;
}
static void complex_coef(double *a,int n,int r,int c,double re,double im) {
    if (!r || !c) return;
    put(a,n,2*r,2*c,re); put(a,n,2*r+1,2*c+1,re);
    put(a,n,2*r,2*c+1,-im); put(a,n,2*r+1,2*c,im);
}
static void ac_branch(double *a,int n,int p,int m,int b,double impedance) {
    complex_coef(a,n,p,b,1,0); complex_coef(a,n,m,b,-1,0);
    complex_coef(a,n,b,p,1,0); complex_coef(a,n,b,m,-1,0);
    complex_coef(a,n,b,b,0,-impedance);
}
static uint32_t ladder(void) {
    enum { n=50 };
    double a[n*(n+1)], x[n];
    uint32_t h=0;
    for (int i=1;i<=1000;++i) {
        double w=tau*(100.0*i);
        memset(a,0,sizeof(a)); a[0]=1; a[n+2]=1;
        ac_branch(a,n,1,0,13,0); put(a,n,26,n,1);
        for (int j=1;j<=12;++j) {
            complex_coef(a,n,j,j,j==12?.01:.0001,w*1e-8);
            if (j>1) ac_branch(a,n,j-1,j,12+j,w*.001);
        }
        solve(a,x,n); h=fold(fold(h,x[24]),x[25]);
    }
    return h;
}
int main(int argc,char **argv) {
    if (argc!=2) return 2;
    uint32_t h;
    if (!strcmp(argv[1],"mesh")) h=mesh();
    else if (!strcmp(argv[1],"bridge")) h=bridge();
    else if (!strcmp(argv[1],"ladder")) h=ladder();
    else return 2;
    printf("CHECK %u\n",(unsigned)h);
    return 0;
}
