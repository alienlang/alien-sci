/* Matched scalar USSA76 + pitot calibration baseline. C11, no external deps beyond libm. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <inttypes.h>
#include <stdio.h>
#include <time.h>

static const double heights[] = {0,11000,20000,32000,47000,51000,71000};
static const double temp[] = {288.15,216.65,216.65,228.65,270.65,270.65,214.65};
static const double base[] = {101325,22632.06397346293,5474.88866967778,868.0186847552274,110.90630555496588,66.93887311868727,3.9564204280407287};
static const double lapse[] = {-.0065,0,.001,.0028,0,-.0028,-.002};
static const double mol[] = {1,.999996,.999989,.999971,.999941,.999909,.999870,.999829,.999786,.999741,.999694,.999641,.999579};
static const double gas = 8314.32 / 28.9644, r0 = 6356766, g0 = 9.80665, p0 = 101325;

static double log_one(double x) {
    if (fabs(x) > .25) return log(1+x);
    double y=x/(2+x), yy=y*y, a=0;
    for (int j=21; j>1; j-=2) a=1.0/j+yy*a;
    return (2*y)*(1+yy*a);
}
static double exp_one(double x) {
    if (fabs(x) > .25) return exp(x)-1;
    double a=1;
    for (int j=16; j>1; --j) a=1+x*a/j;
    return x*a;
}
static double p7(double x) { return ((x*x)*x)*sqrt(x); }
static double impact(double m) {
    double mm=m*m,sonic=p7(1.2)-1;
    if (m<1) { double x=.2*mm,z=1+x; return fmin(sonic,x*((1+z*(1+z))+(z*(z*z))/(1+sqrt(z)))); }
    if (m==1) return sonic;
    if (m<1.00001) { double x=(m-1)*(m+1); return sonic+(1+sonic)*exp_one(3.5*log_one(x)-2.5*log_one(1.1666666666666667*x)); }
    double s=7*mm-1;
    return (s/6)*p7((7.2*mm)/s)-1;
}
static double mach(double q) {
    double sonic=impact(1);
    if (q==sonic) return 1;
    if (q<sonic) return sqrt(5*exp_one(log_one(q)/3.5));
    double lo=1,hi=sqrt(1+q);
    for (int k=80;;--k) {
        double mid=.5*(lo+hi),p=impact(mid);
        if (!k || mid==lo || mid==hi || p==q) return mid;
        if (p<q) lo=mid; else hi=mid;
    }
}
static uint32_t mix(uint32_t h, double x) { return h*UINT32_C(1664525)+(uint32_t)(x+.5); }
static uint32_t condition(uint32_t hash, double z, double tas) {
    double h=(r0*z)/(r0+z);
    int i=6; while(i && h<heights[i]) --i;
    double dh=h-heights[i], l=lapse[i], t0=temp[i], dt=l*dh, tm=t0+dt;
    double k=-g0/gas, p=base[i]*exp(l==0 ? (k*dh)/t0 : (k/l)*log_one(dt/t0));
    double f=1;
    if (z>=86000) f=mol[12];
    else if (z>80000) { double x=(z-80000)*.002; int j=(int)x; f=mol[j]+(mol[j+1]-mol[j])*(x-j); }
    double tk=tm*f, rt=gas*tm, a=sqrt(1.4*rt), a0=sqrt(1.4*(gas*288.15)), g=r0/(r0+z);
    double d=p/rt, mu=(1.458e-6*(tk*sqrt(tk)))/(tk+110.4), m=tas/a, q=impact(m), pscale=p/p0;
    double cas=a0*mach(q*pscale), eas=m*(a0*sqrt(pscale));
    hash=mix(hash,(h+6000)*100); hash=mix(hash,tk*1000); hash=mix(hash,tm*1000);
    hash=mix(hash,p*.125); hash=mix(hash,d*1e6); hash=mix(hash,a*1000);
    hash=mix(hash,mu*1e11); hash=mix(hash,(g0*(g*g))*1000); hash=mix(hash,m*1e6);
    hash=mix(hash,cas*1000); hash=mix(hash,eas*1000); return mix(hash,(p*q)*.125);
}
static double now(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC,&ts)) return NAN;
    return 1000.0*ts.tv_sec+1.0e-6*ts.tv_nsec;
}
int main(void) {
    uint32_t h=1; double t=now();
    for (int i=0;i<50000;++i) h=condition(h,-5000.0+(i*239)%91001,3.0+((i*191)%119701)*.01);
    printf("%.9f %" PRIu32 "\n",now()-t,h);
    return 0;
}
