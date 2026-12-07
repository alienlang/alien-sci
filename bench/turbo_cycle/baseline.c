/* Matched scalar civil turbomachinery workloads. All external math is C11 libm. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

static const double gamma0 = 1.4, gas = 287.05;
static double sq(double x) { return x*x; }
static double delta(double m) { return (m-1)*(m+1); }

static double fan(int i) {
    const double pa=37000, ta=240, fpr=1.52, lhv=43000000;
    double m=.55+((i*37)%997)*.0003, opr=24+((i*73)%991)*.012;
    double bpr=5+((i*107)%983)*.006, t4=1550+((i*151)%977)*.25;
    double a=(gamma0-1)/gamma0, cp=gas/a, v0=m*sqrt(gamma0*(gas*ta));
    double th=1+.5*(gamma0-1)*(m*m), t2=ta*th, p2=.99*pow(th,1/a);
    double t13=t2*pow(fpr,a/.91), p13=p2*fpr, t3=t13*pow(opr/fpr,a/.90), p3=p2*opr, p4=p3*.95;
    double wc=cp*(t3-t13), wf=cp*(t13-t2), f=(cp*(t4-t3))/(lhv-cp*t4);
    double tw=wc+(1+bpr)*wf, wt=tw/(1+f), dt=wt/cp, t5=t4-dt;
    double p5=p4*pow(t5/t4,1/(a*.92)), j9=cp*(t5*(1-pow(p5,-a))), j19=cp*(t13*(1-pow(p13,-a)));
    double v9=sqrt(2*j9), v19=sqrt(2*j19), t9=t5-j9/cp, t19=t13-j19/cp;
    double force=((1+f)*v9+bpr*v19)-(1+bpr)*v0;
    double heat=f*lhv, useful=force*v0;
    double jet=useful+.5*((1+f)*sq(v9-v0)+bpr*sq(v19-v0));
    double tsfc=f/force, eth=jet/heat, ep=useful/jet, eo=useful/heat;
    assert(isfinite(force) && force>0 && eth>0 && ep>0 && eo>0);
    return force+1e6*tsfc+100*f+100*(eth+ep+eo)+(t2+t3+t4+t5+t13+t9+t19)/32
        +(pa*p2+pa*p3+pa*p4+pa*p5+pa*p13)/1e5+(v0+v9+v19)/16+(wc+wf+wt)/1e3;
}

static double stage(int i) {
    const double t00=290;
    double u=220+((i*13)%997)*.04, cx=158+((i*11)%997)*.026;
    double ct1=.28*u, ct2=.72*u, turn=ct2-ct1, work=u*turn, cx2=sq(cx);
    double w1=sqrt(cx2+sq(ct1-u)), w2=sqrt(cx2+sq(ct2-u));
    double ke1=.5*(cx2+sq(ct1)), ke2=.5*(cx2+sq(ct2)), df=(1-w2/w1)+.5*((turn/w1)/1.2);
    double e=gamma0/(gamma0-1), cp=e*gas, gr=gamma0*gas, dt=work/cp, p=1, t0=t00, rows[12][4];
    for (int j=0;j<12;++j) {
        double t=t00+(j+1)*dt, pi=pow(1+dt/t0,e*.91);
        rows[j][0]=t; rows[j][1]=pi;
        rows[j][2]=w1/sqrt(gr*(t0-ke1/cp)); rows[j][3]=w2/sqrt(gr*(t-ke2/cp));
        assert(t>0 && isfinite(pi) && isfinite(rows[j][2]) && isfinite(rows[j][3]));
        p*=pi; t0=t;
    }
    double frac=12*dt/t00, x=((gamma0-1)/gamma0)*log(p);
    double dis=fabs(x)<.0001 ? x*(1+x*(.5+x*(1./6+x/24))) : exp(x)-1;
    double acc=0; for (int j=0;j<12;++j) acc+=rows[j][0]/64+8*rows[j][1]+rows[j][2]+rows[j][3];
    return acc+12*work/1e3+4*p+64*(dis/frac)+32*df;
}

static double log_one(double x) {
    double u=1+x;
    return u==1 ? x : log(u)-((u-1)-x)/u;
}
static double exp_one(double x) {
    return x<.0001 ? x*(1+x*(.5+x*(1./6+x/24))) : exp(x)-1;
}
static double theta(double m) { return 1+.5*(gamma0-1)*sq(m); }
static double pressure(double m) { return exp(-gamma0*(log_one((gamma0-1)*(.5*sq(m)))/(gamma0-1))); }
static double sonic(void) { return pressure(1)*sqrt(theta(1)); }
static double log_area(double m) {
    double d=delta(m), k=(gamma0-1)/(gamma0+1);
    if (fabs(d)>=.125) return .5*(log_one(k*d)/k)-log(m);
    double sum=0,kp=k,term=d*d;
    for (int j=2;j<=18;++j) { sum+=term*((1-kp)/j); kp*=k; term*=-d; }
    return .5*sum;
}
static double invert(double target,int sup,double sf) {
    if (!(target>0)) return 1;
    double step=sqrt(target*(.5*(gamma0+1))), lo=sup ? 1 : 1e-12, hi=sup ? 10000 : 1;
    double m=sup ? 1+step : fmax(lo,step<.4 ? 1-step : sf*exp(-target));
    for (int j=80;;--j) {
        double err=log_area(m)-target, y=m-(err*m*theta(m))/delta(m);
        if (sup ? err<0 : err>0) lo=m; else hi=m;
        double mid=lo+.5*(hi-lo);
        if (!j || err==0 || m==y || mid==lo || mid==hi) return m;
        m=y>lo && y<hi ? y : mid;
    }
}
static double shock_log(double m) {
    double d=delta(m), a=.5*(gamma0-1), k=a/(1+a), b=1+k;
    if (d<.1) {
        double sum=0,kp=k*k,v=b*b,powers=1+b+v,term=d*(d*d);
        for (int j=3;j<=18;++j) {
            double c=1-.5*((1+k)*kp+(1-k)*powers);
            sum+=term*(c/j); v*=1+k; kp*=k; powers+=v; term*=-d;
        }
        return sum;
    }
    double v=sq(m), j=gamma0*v-a, dm2=(-d)*(1+gamma0*v)/j;
    return log_one(b*d)+(gamma0/(gamma0-1))*log_one((a*dm2)/theta(m));
}
static double shock_root(double hi,double goal) {
    double lo=1;
    for (int j=60;;--j) {
        double m=lo+.5*(hi-lo);
        if (!j || m==lo || m==hi) return m;
        double z=shock_log(m), d=((m-1)/m)*(m+1);
        double slope=(-2*gamma0)*sq(d)/((theta(m)/m)*(2*gamma0*sq(m)-(gamma0-1)));
        double candidate=m-(z-goal)/slope;
        if (z>goal) lo=m; else hi=m;
        if (z==goal) return m;
        if (candidate>lo && candidate<hi) {
            double y=shock_log(candidate);
            if (y==goal || sq(y-goal)<2.5e-31) return candidate;
            if (y>goal) lo=candidate; else hi=candidate;
        }
    }
}
static double nozzle(int i) {
    const double tf=450, area=.8;
    double ar=1+((i*91)%4093)*.0015, pb=.025+((i*157)%4091)*.000236;
    double sc=area*(sqrt(gamma0)/(sqrt(gas)*sqrt(tf))), sf=sonic(), choked=sc*sf;
    double la=log(ar), sub=invert(la,0,sf), onset=pressure(sub), pe=pb, flow=choked, total=1, mt=1, ms=0, as=0, me;
    int kind;
    if (pb>=onset) {
        kind=1;
        me=sqrt(2*(exp_one((-(gamma0-1)/gamma0)*log(pb))/(gamma0-1)));
        if (pb!=onset) { mt=invert(log_area(me)-la,0,sf); flow=sc*((ar*pb)*(me*sqrt(theta(me)))); }
    } else {
        me=invert(la,1,sf); pe=pressure(me);
        double shock_exit=pe*(1+((2*gamma0)/(gamma0+1))*delta(me));
        if (pb>=shock_exit) {
            kind=2;
            double x=(sf/ar)/pb, x2=sq(x);
            double mex=sqrt((2*x2)/(1+sqrt(1+2*(gamma0-1)*x2)));
            double pp=pressure(mex), goal=log(pb/pp);
            ms=shock_root(me,goal); total=exp(shock_log(ms)); as=exp(log_area(ms));
            me=mex; pe=total*pp;
        } else { kind=pb>pe ? 3 : pb<pe ? 5 : 4; }
    }
    double te=tf/theta(me);
    assert(pe>0 && mt>0 && me>0 && te>0 && isfinite(flow));
    return kind+mt*2+me*4+pe*8+te/64+flow*100+as/8+ms*4+total*16;
}

static uint32_t sweep(double (*kernel)(int), int count) {
    uint32_t h=1;
    for (int i=0;i<count;++i) h=h*UINT32_C(1664525)+(uint32_t)(1000*kernel(i)+.5);
    return h;
}
static double now(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC,&ts)) return NAN;
    return 1000.0*ts.tv_sec+1e-6*ts.tv_nsec;
}
int main(void) {
    if (!(sweep(fan,512)^sweep(stage,512)^sweep(nozzle,512))) return 1;
    double t=now(); uint32_t f=sweep(fan,25000); double a=now()-t;
    t=now(); uint32_t s=sweep(stage,5000); double b=now()-t;
    t=now(); uint32_t n=sweep(nozzle,20000); double c=now()-t;
    printf("%.9f %" PRIu32 " %.9f %" PRIu32 " %.9f %" PRIu32 "\n",a,f,b,s,c,n);
    return 0;
}
