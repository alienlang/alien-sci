#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef struct { double re, im; } Z;
static Z real(double x) { return (Z){x, 0}; }
static Z add(Z a, Z b) { return (Z){a.re + b.re, a.im + b.im}; }
static Z sub(Z a, Z b) { return (Z){a.re - b.re, a.im - b.im}; }
static Z scale(Z a, double x) { return (Z){a.re*x, a.im*x}; }
static Z mul(Z a, Z b) { return (Z){a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re}; }
static double mag(Z a) { return fmax(fabs(a.re), fabs(a.im)); }
static Z divz(Z a, Z b) {
    double m = mag(b), u = b.re/m, v = b.im/m, q = u*u + v*v, x = a.re/m, y = a.im/m;
    return (Z){(x*u+y*v)/q, (y*u-x*v)/q};
}
static uint32_t hash(uint32_t h, Z a, unsigned j) {
    uint32_t x = (uint32_t)(int64_t)floor(a.re*100000 + 0.5);
    uint32_t y = (uint32_t)(int64_t)floor(a.im*100000 + 0.5);
    return h + x*(2*j%1021+1) + y*((2*j+1)%1021+1);
}
static void star(const Z a[4], const Z b[4], Z o[4]) {
    Z d = sub(real(1), mul(a[3], b[0])), u = divz(a[2],d), v = divz(b[1],d);
    Z q[4] = {add(a[0],mul(a[1],mul(b[0],u))),mul(a[1],v),mul(b[2],u),add(b[3],mul(b[2],mul(a[3],v)))};
    for (int j=0; j<4; j++) o[j] = q[j];
}
static uint32_t cascade(int size) {
    uint32_t h = 0;
    for (int i=0; i<size; i++) {
        double a=.04*.14, b=(.3+.0004*i)*.14, x=2*a, e=exp(-x), s=sin(b), c=cos(b), u=50.0/64.0;
        double g=(1-u)/(1+u), f=4*u/((1+u)*(1+u));
        Z q = {1-e+e*(2*(s*s)), e*(2*(s*c))};
        Z d=add(real(f),scale(q,g*g)), p={exp(-a)*c,-exp(-a)*s};
        Z rr=divz(scale(q,g),d), t=divz(scale(p,f),d);
        Z base[4]={rr,t,t,rr}, cur[4]={rr,t,t,rr};
        for (int j=0;j<9;j++) star(cur,base,cur);
        for (unsigned j=0;j<4;j++) h=hash(h,cur[j],j);
    }
    return h;
}
enum { SZ, INV, YS, RENORM };
static void convert(const Z in[16], const double old[4], const double new0[4], int mode, Z out[16]) {
    Z aug[4][8];
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        Z a=in[4*j+i], id=real(i==j);
        switch (mode) {
        case SZ: aug[i][j]=sub(id,a); aug[i][j+4]=add(a,id); break;
        case INV: aug[i][j]=a; aug[i][j+4]=id; break;
        case YS:
            a=scale(a,sqrt(old[i])*sqrt(old[j]));
            aug[i][j]=add(a,id); aug[i][j+4]=sub(id,a); break;
        default: {
            double q=sqrt(old[j])/sqrt(new0[j]), c=.5*q+.5/q, d=.5*q-.5/q;
            aug[i][j]=add(scale(id,c),scale(a,d)); aug[i][j+4]=add(scale(id,d),scale(a,c));
            break;
        }
        }
    }
    double scales[4]={0};
    for (int k=0;k<4;k++) for (int i=0;i<4;i++) scales[k]=fmax(scales[k],mag(aug[i][k]));
    for (int k=0;k<4;k++) {
        int idx=k;
        for (int i=k+1;i<4;i++) if (mag(aug[i][k])>mag(aug[idx][k])) idx=i;
        Z p=aug[idx][k];
        if (!(mag(p)>1e-15*scales[k])) abort();
        for (int j=k;j<8;j++) { Z tmp=aug[k][j]; aug[k][j]=aug[idx][j]; aug[idx][j]=tmp; }
        for (int j=k+1;j<8;j++) aug[k][j]=divz(aug[k][j],p);
        for (int i=0;i<4;i++) if (i!=k && mag(aug[i][k])!=0) {
            Z m=aug[i][k];
            for (int j=k+1;j<8;j++) aug[i][j]=sub(aug[i][j],mul(m,aug[k][j]));
        }
    }
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        Z a=aug[j][i+4];
        out[4*i+j]=mode==SZ ? scale(a,sqrt(old[i])*sqrt(old[j])) : a;
    }
}
static uint32_t matrix(int size) {
    const double old[4]={40,50,60,70}, new0[4]={52,43,77,53};
    uint32_t h=0;
    for (int i=0;i<size;i++) {
        Z a[16], z[16], y[16], s[16], r[16];
        for (int j=0;j<16;j++) {
            int u=j/4,v=j%4;
            a[j]=(Z){u==v?.21+.00002*i+.025*u:.012*(1+(u+2*v)%5),.006*(u-v)+.000003*i+.0000007};
        }
        convert(a,old,new0,SZ,z); convert(z,old,new0,INV,y);
        convert(y,old,new0,YS,s); convert(s,old,new0,RENORM,r);
        for (unsigned j=0;j<16;j++) { h=hash(h,z[j],j); h=hash(h,y[j],j); h=hash(h,s[j],j); h=hash(h,r[j],j); }
    }
    return h;
}
static double weights[256], theta[8100], phi[8100];
static void setup(void) {
    for (int i=0;i<256;i++) weights[i]=.8+.005*((i*29)%71);
    for (int i=0;i<8100;i++) { theta[i]=3.141592653589793*((i/180)/44.0); phi[i]=6.283185307179586*((i%180)/180.0); }
}
static uint32_t planar(void) {
    uint32_t h=0;
    for (unsigned i=0;i<8100;i++) {
        double s=sin(theta[i]), x=(6.283185307179586*.47)*(s*cos(phi[i])-.18), y=(6.283185307179586*.52)*(s*sin(phi[i])+.13);
        Z px={cos(x),sin(x)}, py={cos(y),sin(y)}, row=real(1), a=real(0);
        for (int j=0;j<256;j+=16) {
            Z p=row;
            for (int k=0;k<16;k++) { a=add(a,scale(p,weights[j+k])); p=mul(p,px); }
            row=mul(row,py);
        }
        h=hash(h,a,i);
    }
    return h;
}
static uint64_t nano(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return (uint64_t)t.tv_sec*UINT64_C(1000000000)+(uint64_t)t.tv_nsec;
}
int main(void) {
    setup();
    volatile int cascade_size = 5000, matrix_size = 2000;
    volatile uint32_t warm=cascade(cascade_size)+matrix(matrix_size)+planar();
    (void)warm;
    uint64_t t0=nano(); uint32_t a=cascade(cascade_size);
    uint64_t t1=nano(); uint32_t b=matrix(matrix_size);
    uint64_t t2=nano(); uint32_t c=planar();
    uint64_t t3=nano();
    printf("%"PRIu64" %"PRIu64" %"PRIu64" %"PRIu32" %"PRIu32" %"PRIu32"\n",t1-t0,t2-t1,t3-t2,a,b,c);
    return 0;
}
