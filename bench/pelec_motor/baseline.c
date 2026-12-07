/* Matched native binary64 baselines for switched affine converters, SVPWM and IPMSM. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Uses fixed storage with the same row-major stride as the Alien kernel. */
typedef struct { double v[25]; } Mat;
typedef struct { double v[4]; } Vec;
typedef struct { Mat e, avg; } Flow;
typedef struct { double q, f, peak, dt; Vec x, y, z; Flow b, e; } Orbit;
typedef struct { double d, q; } Dq;

/* Fixed-order dense product with optional increment terms. */
static Mat mm(Mat a, Mat b, Mat c, Mat d, int n, double s) {
    Mat w = {0};
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        double z = 0;
        for (int k = 0; k < n; ++k) z += a.v[i*n+k] * b.v[k*n+j];
        w.v[i*n+j] = d.v[i*n+j] + (c.v[i*n+j] + s*z);
    }
    return w;
}

/* expm1 and mean increment: 12 Taylor terms followed by doubling. */
static Flow flow(Mat m, double h, int n) {
    Mat z = {0}, x = {0};
    if (h == 0) return (Flow){z,z};
    double norm = 0;
    for (int i=0; i<n*n; ++i) norm=fmax(norm,fabs(m.v[i]));
    norm=n*(h*norm);
    int scale=0;
    while (norm>=.125) { norm*=.5; h*=.5; ++scale; }
    Flow f={z,z};
    for(int i=0;i<n*n;++i) { x.v[i]=m.v[i]*h; f.e.v[i]=x.v[i]; f.avg.v[i]=.5*x.v[i]; }
    Mat term=x;
    for(int j=2;j<=12;++j) {
        term=mm(term,x,z,z,n,1.0/j);
        for(int i=0;i<n*n;++i) { f.e.v[i]+=term.v[i]; f.avg.v[i]+=term.v[i]*(1.0/(j+1)); }
    }
    for(int j=0;j<scale;++j) {
        Mat half=f.e;
        for(int i=0;i<n*n;++i) half.v[i]*=.5;
        Mat avg=mm(f.avg,f.e,f.avg,half,n,.5);
        f=(Flow){mm(f.e,f.e,f.e,f.e,n,1),avg};
    }
    return f;
}

/* Solves M[x;1]=0 with partial pivoting. */
static Vec solve(Mat a,int n) {
    Vec x={0};
    for(int j=0;j<n-1;++j) {
        int p=j;
        for(int i=j+1;i<n-1;++i) if(fabs(a.v[i*n+j])>fabs(a.v[p*n+j])) p=i;
        for(int k=j;k<n;++k) { double v=a.v[j*n+k]; a.v[j*n+k]=a.v[p*n+k]; a.v[p*n+k]=v; }
        for(int i=j+1;i<n-1;++i) {
            double f=a.v[i*n+j]/a.v[j*n+j];
            for(int k=j+1;k<n;++k) a.v[i*n+k]-=f*a.v[j*n+k];
        }
    }
    for(int i=n-2;i>=0;--i) {
        double v=-a.v[i*n+n-1];
        for(int j=i+1;j<n-1;++j) v-=a.v[i*n+j]*x.v[j];
        x.v[i]=v/a.v[i*n+i];
    }
    return x;
}

/* Evaluates the affine increment from a full-size homogeneous matrix. */
static Vec adv(Mat a,Vec x,int n) {
    Vec y={0};
    for(int i=0;i<n-1;++i) {
        double v=x.v[i];
        for(int j=0;j<n-1;++j) v+=a.v[i*n+j]*x.v[j];
        y.v[i]=v+a.v[i*n+n-1];
    }
    return y;
}

/* Closes the two- or three-interval orbit; the DCM endpoint is projected onto zero diode current. */
static Orbit orbit(Flow a,Mat off,Mat idle,int n,double d,double q,double fs,int dcm) {
    double dt=dcm?fmax(0,(1-d)-q):0;
    Flow b=flow(off,q/fs,n), e=flow(idle,dt/fs,n);
    Mat all=mm(b.e,a.e,a.e,b.e,n,1);
    if(dcm) {
        all=mm(e.e,all,all,e.e,n,1);
        int row=n==5?1:0;
        for(int i=0;i<n;++i) all.v[row*n+i]=i<=row?1:0;
    }
    Vec x=solve(all,n), y=adv(a.e,x,n), z=adv(b.e,y,n);
    return (Orbit){q,z.v[0]+(n==5?z.v[1]:0),y.v[0]+(n==5?y.v[1]:0),dt,x,y,z,b,e};
}

/* Integrates and checks the final orbit only once; rejected root candidates need no mean. */
static double mean(Flow a, Orbit p, int n, double d) {
    Vec z=p.z, last=z;
    if(n==5) z.v[1]=-z.v[0]; else z.v[0]=0;
    if(p.dt>0) last=adv(p.e.e,z,n);
    for(int j=0;j<n-1;++j) if(fabs(last.v[j]-p.x.v[j])>=1e-13) abort();
    int k=n-2;
    return d*adv(a.avg,p.x,n).v[k]+(p.q*adv(p.b.avg,p.y,n).v[k]+p.dt*adv(p.e.avg,z,n).v[k]);
}

/* Sharp DCM diode bracket with a periodic bisection safeguard. */
static Orbit dcm_orbit(Flow a,Mat b,Mat e,int n,double d,double fs) {
    double lo=0,hi=1-d;
    double fl=orbit(a,b,e,n,d,lo,fs,1).f, fh=orbit(a,b,e,n,d,hi,fs,1).f;
    for(int left=64;left>=0;--left) {
        double g=lo+(hi-lo)*(fl/(fl-fh));
        double q=(left%4!=0&&g>lo&&g<hi)?g:lo+.5*(hi-lo);
        Orbit v=orbit(a,b,e,n,d,q,fs,1);
        double tol=1.5e-15*fmax(1,fabs(v.peak));
        if(fabs(v.f)<=tol) return v;
        if(v.f>0) {lo=q;fl=v.f;} else {hi=q;fh=v.f;}
    }
    abort();
}

/* Contains the same ideal on/off/idle component equations as the library. */
static double conv(int i) {
    int k=i%4,n=k==3?5:3;
    double vin=5+(i%13)*.0625,d=.25+(i%131)/512.0,fs=45000+(i%19)*250;
    double load=i/4%5==0?240+i%31:8+(i%23)*.25;
    const double l=.00022,c=.00033,ct=.00015;
    double q=1-d,kk=2*((k==3?l/2:l)/load*fs),kc=k==0?q:k==1?d*(q*q):q*q;
    double m=kk>=kc?(k==0?d:k==1?1/q:d/q):(k==0?2/(1+sqrt(1+4*kk/(d*d))):k==1?.5*(1+sqrt(1+4*(d*d)/kk)):d/sqrt(kk));
    double v=m*vin,inv=1/l,ic=1/c,g=-ic/load, u=vin/l;
    Mat a,b,e;
    if(k==3) {
        a=(Mat){{0,0,0,0,u, 0,0,inv,0,0, 0,-1/ct,0,0,0, 0,0,0,g,0, 0,0,0,0,0}};
        b=(Mat){{0,0,-inv,-inv,u, 0,0,0,-inv,0, 1/ct,0,0,0,0, ic,ic,0,g,0, 0,0,0,0,0}};
        e=(Mat){{0,0,-1/(l+l),0,vin/(l+l), 0,0,1/(l+l),0,-vin/(l+l), 1/ct,0,0,0,0, 0,0,0,g,0, 0,0,0,0,0}};
    } else {
        a=(Mat){{0,k==0?-inv:0,u, k==0?ic:0,g,0, 0,0,0}};
        b=(Mat){{0,-inv,k==1?u:0, ic,g,0, 0,0,0}};
        e=(Mat){{0,0,0, 0,g,0, 0,0,0}};
    }
    Flow f=flow(a,d/fs,n); Orbit p=orbit(f,b,e,n,d,q,fs,0);
    int continuous=p.f>=0;
    if(!continuous) p=dcm_orbit(f,b,e,n,d,fs);
    return v+(2*mean(f,p,n,d)+(4*p.q+(fabs(p.x.v[0])+continuous)));
}

/* Uses centered duties, amplitude Clarke, Park and both inverse transforms, with per-vector checks. */
static double pwm(int i) {
    double t=6.283185307179586*((i+.25)/50000),amp=.25+.002*(i%127);
    double a=amp*cos(t), b=amp*sin(t),s=fmax(fabs(a),fabs(b));
    double x=a/s,y=.8660254037844386*(b/s),v=-.5*x+y,w=-.5*x-y;
    double hi=fmax(x,fmax(v,w)),lo=fmin(x,fmin(v,w)),span=hi-lo;
    double gain=s>1/span?1/span:s, offset=.5*(1-gain*span);
    double u=offset+gain*(x-lo), j=offset+gain*(v-lo), k=offset+gain*(w-lo);
    int sector=x>=v?(v>=w?1:x>=w?6:5):(x>=w?2:v>=w?3:4);
    double ra=u-.5, rb=j-.5,rc=k-.5;
    double al=(2.0/3)*ra-((1.0/3)*rb+(1.0/3)*rc),be=.5773502691896258*rb-.5773502691896258*rc;
    double z=((1.0/3)*ra+(1.0/3)*rb)+(1.0/3)*rc;
    double co=cos(.2+.5*t),si=sin(.2+.5*t);
    double d=co*al+si*be,q=co*be-si*al;
    double ial=co*d+(-si)*q,ibe=co*q-(-si)*d;
    double back=z-.5*ial+.8660254037844386*ibe;
    double ba=z+ial, bc=z-.5*ial-.8660254037844386*ibe;
    if(fabs(al-a)>=1e-14 || fabs(be-b)>=1e-14 || fabs(back-rb)>=1e-14 || fabs(ba-ra)>=1e-14 || fabs(bc-rc)>=1e-14) abort();
    return u+2*j+3*k+.08*sector+.3*d+.7*q+.03*back;
}

/* Same scaled Euclidean norm and resistive voltage equations as Alien. */
static double hyp(double x,double y) {
    double a=fabs(x),b=fabs(y),h=fmax(a,b),r=fmin(a,b)/h;
    return h==0?0:h*sqrt(1+r*r);
}
static double volt(double w,double d,double q) { return hyp(.12*d-w*(.008*q),.12*q+w*(.004*d+.09)); }
static double cq(double d) { return sqrt(fmax(0,30-fabs(d)))*sqrt(30+fabs(d)); }
static double fac(double d) { return .09+(.004-.008)*d; }
static double avail(double w,double d) {
    double v=volt(w,d,0),s=hyp(.12,w*.008),j=((.12/s)*(w*fabs(fac(d))))/50;
    double gap=fmax(0,((50-v)/50)*(1+v/50)),root=j+hyp(j,sqrt(gap));
    return fmin(cq(d),gap>0?(gap/root)*(50/s):0);
}
static double obj(double w,double d) { return fabs(fac(d))*avail(w,d); }

/* The voltage and current upper arcs are concave in each torque-factor sign interval. */
static double golden(double w,double a,double b) {
    const double lo=.3819660112501051,hi=.6180339887498949;
    double c=a+lo*(b-a),d=a+hi*(b-a),fc=obj(w,c),fd=obj(w,d);
    for(int j=0;j<80&&a!=b&&c!=d;++j) {
        if(fc<fd) {a=c;c=d;fc=fd;d=a+hi*(b-a);fd=obj(w,d);}
        else {b=d;d=c;fd=fc;c=a+lo*(b-a);fc=obj(w,c);}
    }
    return fc>fd?c:d;
}

/* Analytical MTPA on the current circle followed by the voltage ellipse search if needed. */
static Dq envelope(double w) {
    double s=((.004-.008)*30)/.09,d=30*((2*s)/(1+hyp(1,2.8284271247461903*s))),q=cq(d);
    if(volt(w,d,q)<=50) return (Dq){d,q};
    double ws=w*.004,wf=w*.09,k=hyp(.12,ws),bottom=wf*(.12/k),center=(wf/k)*(-ws/k);
    double rad=(50/k)*sqrt(((50-bottom)/50)*(1+bottom/50));
    double a=fmax(-30,center-rad),b=fmin(30,center+rad),zero=-.09/(.004-.008);
    d=golden(w,a,zero>a&&zero<b?zero:b);
    if(zero>a&&zero<b) {double t=golden(w,zero,b);if(obj(w,d)<=obj(w,t)) d=t;}
    return (Dq){d,fac(d)<0?-avail(w,d):avail(w,d)};
}

/* Solves the monotone torque-demand quartic; MTPA and the constrained peak share one fixture. */
static Dq mtpa(double goal) {
    double dl=.004-.008,base=(goal/6)/.09,a=fabs((dl/.09)*base),lo=0,hi=a<1?a*a:sqrt(a),y=0;
    for(int i=86;i>=0;--i) {
        y=lo+.5*(hi-lo); double z=1+y;
        if(i==0||y==lo||y==hi) break;
        if(sqrt(y)*(z*sqrt(z))<a) lo=y; else hi=y;
    }
    double q=base/(1+y);
    return (Dq){((dl*q)*q)/(.09*(1+y)),q};
}

/* Checks the requested torque and the returned envelope point before evaluating peak efficiency. */
static double motor(int i) {
    double speed=i%503,goal=1+(i%119)*.09375,w=4*speed;
    Dq a=mtpa(goal),b=envelope(w);
    double t=6*b.q*fac(b.d),amps=hyp(b.d,b.q),vm=volt(w,b.d,b.q);
    if(fabs(6*a.q*fac(a.d)-goal)>1e-13 || amps>30.0000000000001 || vm>50.0000000000001) abort();
    double p=t*speed,loss=(1.5*.12)*(amps*amps);
    return a.q-.5*a.d+t+.2*b.q+.3*(p/(p+loss));
}

/* Quantizes each point before a weighted native-word rolling sum. */
static uint32_t sweep(double (*f)(int),int n) {
    uint32_t sum=0;
    for(int i=0;i<n;++i) sum+=(uint32_t)(1+i%1021)*(uint32_t)(f(i)*10000+.123456789);
    return sum;
}

/* Clock calls bracket the workload, never interpreter or process startup. */
static uint64_t ns(void) { struct timespec t; if(clock_gettime(CLOCK_MONOTONIC,&t)) abort(); return (uint64_t)t.tv_sec*1000000000+t.tv_nsec; }
int main(void) {
    unsigned a0=sweep(conv,20000),b0=sweep(pwm,50000),c0=sweep(motor,15000);
    uint64_t s=ns(); unsigned a=sweep(conv,20000); uint64_t m=ns(); unsigned b=sweep(pwm,50000);
    uint64_t e=ns(); unsigned c=sweep(motor,15000); uint64_t f=ns();
    if(a!=a0||b!=b0||c!=c0) return 1;
    printf("%llu %llu %llu %u %u %u\n",(unsigned long long)(m-s),(unsigned long long)(e-m),(unsigned long long)(f-e),a,b,c);
    return 0;
}
