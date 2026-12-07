#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

static const double pi = 3.141592653589793;
static double sq(double x) { return x*x; }

/* Diagonally equilibrated 6x6 Cholesky, then forward and backward solves. */
static void solve(const double *a, double *b) {
    double s[6], l[36] = {0};
    for (int i=0; i<6; ++i) s[i]=sqrt(a[7*i]);
    for (int i=0; i<6; ++i) for (int j=0; j<=i; ++j) {
        double x=i==j?1:a[6*i+j]/s[i]/s[j];
        for (int k=0; k<j; ++k) x-=l[6*i+k]*l[6*j+k];
        l[6*i+j]=i==j?sqrt(x):x/l[7*j];
    }
    for (int i=0; i<6; ++i) {
        double x=b[i]/s[i];
        for (int j=0; j<i; ++j) x-=l[6*i+j]*b[j];
        b[i]=x/l[7*i];
    }
    for (int i=5; i>=0; --i) {
        double x=b[i];
        for (int j=i+1; j<6; ++j) x-=l[6*j+i]*b[j];
        b[i]=x/l[7*i];
    }
    for (int i=0; i<6; ++i) b[i]/=s[i];
}

/* Positive root of the signed strength polynomial. */
static double root(double a, double b) {
    double h=0.5*b, d=sqrt(sq(h)+a);
    return h<0?(d-h)/a:1/(d+h);
}

static double laminate(int i) {
    const int index[9]={0,2,4,2,1,5,4,5,3};
    double e=12+0.01*(i%23), d=1-0.04*3/e, q1=e/d, q2=3/d, q12=0.2*q2, g=1.1;
    double u=q1-q12-2*g, v=q2-q12-2*g, pack[18]={0}, a[36];
    double ct[8], st[8];
    for (int j=0; j<8; ++j) {
        double th=0.08*(j-3)+0.002*(i%37), c=cos(th), s=sin(th);
        ct[j]=c; st[j]=s;
        double x=sq(c), y=sq(s), z=c*s, w=(u+v)*sq(z), mid=(j-7.5)*0.05;
        double q[6]={q1*x+q2*y-w,q1*y+q2*x-w,q12+w,g+w,z*(u*x-v*y),z*(u*y-v*x)};
        for (int k=0; k<6; ++k) {
            pack[k]+=0.1*q[k];
            pack[12+k]+=0.1*(sq(mid)+sq(0.05)/12)*q[k];
        }
    }
    for (int j=0; j<6; ++j) for (int k=0; k<6; ++k)
        a[6*j+k]=pack[6*(j/3+k/3)+index[3*(j%3)+(k%3)]];
    double th=0.025*(i%65), c=cos(th), s=sin(th), b[6]={sq(c),sq(s),c*s,0,0,0};
    solve(a,b);
    double wu=1e100, hh=1e100;
    for (int j=0; j<16; ++j) {
        int k=j<8?j:15-j;
        double x=sq(ct[k]), y=sq(st[k]), z=ct[k]*st[k];
        double e1=x*b[0]+y*b[1]+z*b[2], e2=y*b[0]+x*b[1]-z*b[2];
        double s1=q1*e1+q12*e2, s2=q12*e1+q2*e2;
        double tau=g*(2*z*(b[1]-b[0])+(x-y)*b[2])/3;
        double a0=s1/sqrt(80), b0=s2/sqrt(35);
        double tw=root(sq(a0)+sq(b0)-0.8*a0*b0+sq(tau),-0.025*s1+(2.0/35)*s2);
        double ft=s1>=0?sqrt(sq(s1/10)+sq(tau)):-s1/8;
        double mc=s2<0?root(sq(s2/4)+sq(tau),(sq(7.0/4)-1)*(s2/7)):1/sqrt(sq(s2/5)+sq(tau));
        double hh0=ft>0?fmin(1/ft,mc):mc;
        wu=fmin(wu,tw); hh=fmin(hh,hh0);
    }
    return a[0]+a[21]+(wu+hh);
}

static double plate(int i) {
    double a=1+0.013*(i%23), b=1+0.009*(i%17), d1=1+0.03*(i%13), d2=0.8+0.02*(i%11), q=1+0.01*(i%31);
    double w=0,mx=0,my=0,mxy=0,cr=1e100;
    for (int m=1; m<=25; ++m) {
        double u=pi*m, kx=u/a, x=sq(kx), sx=sin(u*0.41), cx=cos(u*0.41);
        for (int n=1; n<=25; ++n) {
            double v=pi*n, ky=v/b, y=sq(ky), k=d1*sq(x)+1.68*x*y+d2*sq(y);
            cr=fmin(cr,k/(x+0.2*y));
            if (m%2 && n%2) {
                double g=((q*(4/u))*(4/v))/k, t=g*sx*sin(v*0.37);
                w+=t; mx+=(d1*x+0.22*y)*t; my+=(0.22*x+d2*y)*t;
                mxy-=0.62*g*kx*ky*cx*cos(v*0.37);
            }
        }
    }
    return (w+0.001*(mx+my+mxy))+0.01*cr;
}

/* Nonzero abscissas and weights of the K21 rule, largest abscissa first. */
static const double nodes[10]={.9956571630258081,.9739065285171717,.9301574913557082,.8650633666889845,
    .7808177265864169,.6794095682990244,.5627571346686047,.4333953941292472,.2943928627014602,.1488743389816312};
static const double weights[10]={.011694638867371874,.03255816230796473,.054755896574352,.07503967481091995,
    .09312545458369761,.10938715880229764,.12349197626206585,.13470921731147333,.14277593857706008,.1477391049013385};
static const double gauss[5]={.06667134430868814,.1494513491505806,.21908636251598204,.26926671930999635,.29552422471475287};

static double density(double x, double load, int kind) {
    double u=1-x, g;
    if (kind%2==0) g=(2+x)*(.886+x*(4.64+x*(-13.32+x*(14.72-5.6*x))))/(u*sqrt(u));
    else g=3*sqrt(x)*(1.99-x*u*(2.15+x*(-3.93+2.7*x)))/((2+4*x)*u*sqrt(u));
    double k=load*g, numerator=kind>=2?.82*(45-k):1;
    return numerator/(1e-8*pow(.82*k,2.7));
}

static double fracture(int i) {
    double a=.27+.001*(i%31), b=a+.07+.001*(i%17), load=1.8+.03*(i%19);
    double mid=(a+b)*.5, h=(b-a)*.5, center=density(mid,load,i%4), k=.1494455540029169*center, g=0;
    for (int j=0; j<10; ++j) {
        double t=h*nodes[j], y=density(mid-t,load,i%4)+density(mid+t,load,i%4);
        k+=weights[j]*y;
        if (j%2) g+=gauss[j/2]*y;
    }
    /* Smooth fixtures converge on panel one; reject a change that invalidates that assumption. */
    if (fabs(k-g)>1.2e-14*k) return NAN;
    return (h*k)*1e-7;
}

static uint64_t now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)!=0) return 0;
    return (uint64_t)t.tv_sec*1000000000+(uint64_t)t.tv_nsec;
}

static int64_t sweep(double (*f)(int), int n) {
    int64_t sum=0;
    for (int i=0; i<n; ++i) {
        double q=1e7*f(i)+.123456789;
        if (!(q>=0 && q<1e12)) return -1;
        sum+=(int64_t)q;
    }
    return sum;
}

int main(void) {
    double (*work[3])(int)={laminate,plate,fracture};
    const int n[3]={5000,400,10000};
    uint64_t ns[3];
    int64_t sum[3];
    for (int j=0; j<3; ++j) {
        int64_t warm=sweep(work[j],n[j]);
        uint64_t start=now();
        sum[j]=sweep(work[j],n[j]);
        ns[j]=now()-start;
        if (sum[j]<0 || sum[j]!=warm) return 1;
    }
    printf("%llu %llu %llu %lld %lld %lld\n",(unsigned long long)ns[0],(unsigned long long)ns[1],(unsigned long long)ns[2],
        (long long)sum[0],(long long)sum[1],(long long)sum[2]);
    return 0;
}
