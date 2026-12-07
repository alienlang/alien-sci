#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Matched scalar algorithms; timed kernels use binary64 and native integer indices. */
static const double pi = 3.141592653589793;
typedef struct { double ax, bx, by, cx, cy, cz; } Cell;
typedef struct { double a[4], b[4], c; } Coeff;
typedef struct { int elem; double x,y,z,b; } Site;
typedef struct { Cell c; Site s[30]; int n; } Phase;
typedef struct { double angle, weight; } Peak;
static const Coeff ff[] = {
    {{6.2915,3.0353,1.9891,1.541},{2.4386,32.3337,.6785,81.6937},1.1407},
    {{13.338,7.1676,5.6158,1.6735},{3.5828,.2470,11.3966,64.8126},1.191},
    {{6.4202,1.9002,1.5936,1.9646},{3.0387,.7426,31.5472,85.0886},1.1151},
    {{3.0485,2.2868,1.5463,.867},{13.2771,5.7011,.3239,32.9089},.2508}
};
static const double fcc[][3]={{0,0,0},{0,.5,.5},{.5,0,.5},{.5,.5,0}};
static const double al[][3]={{0,0,.3522},{0,0,-.3522},{0,0,.8522},{0,0,.1478}};
static const double ox[][3]={{.306,0,.25},{0,.306,.25},{-.306,-.306,.25},{-.306,0,.75},{0,-.306,.75},{.306,.306,.75}};
static const double center[][3]={{0,0,0},{2./3,1./3,1./3},{1./3,2./3,2./3}};
static double sq(double x) { return x*x; }
static double sum_err(double a,double b,double s) {
    double v=s-a; return (a-(s-v))+(b-v);
}
static double complement(double s,double e) { return (pi/2-.5*s)+(6.123233995736766e-17-.5*e); }
static double gap(double a,double b,double c) { return .5*(a<b?a+(b-c):b+(a-c)); }
static Cell cell(double a,double b,double c,double al0,double be,double ga) {
    double sg=sin(ga), cb=be==pi/2?0:cos(be), cg=ga==pi/2?0:cos(ga);
    double ab=al0+be, sum=ab+ga, s=.5*sum, aberr=sum_err(al0,be,ab);
    double t=s<=pi/2?s:2*complement(s,.5*(aberr+sum_err(ab,ga,sum)));
    int orthogonal=al0==pi/2 && be==pi/2;
    double z=orthogonal?c:c*(sqrt((4*sin(t)*sin(gap(be,ga,al0)))*(sin(gap(al0,ga,be))*sin(gap(al0,be,ga))))/sg);
    double diff=.5*(al0-be), gh=.5*ga, y=0;
    if(!orthogonal) {
        if(ga==pi/2) y=al0==pi/2?0:cos(al0);
        else if(ga<pi/2) y=2*(cb*sq(sin(gh))-sin(.5*ab)*sin(diff));
        else y=2*(sin(complement(ab,aberr))*cos(diff)-cb*sq(cos(gh)));
    }
    return (Cell){a,b*cg,b*sg,c*cb,c*(y/sg),z};
}
static void motif(Phase *p,int el,const double xyz[][3],int n,double x,double y,double z,double b) {
    for(int i=0;i<n;i++) p->s[p->n++]=(Site){el, xyz[i][0]+x, xyz[i][1]+y, xyz[i][2]+z,b};
}
static void fixtures(Phase p[3],Cell c[4]) {
    p[0].c=cell(5.431,5.431,5.431,pi/2,pi/2,pi/2);
    p[1].c=cell(3.615,3.615,3.615,pi/2,pi/2,pi/2);
    p[2].c=cell(4.759,4.759,12.991,pi/2,pi/2,2*pi/3);
    motif(p,0,fcc,4,0,0,0,0); motif(p,0,fcc,4,.25,.25,.25,0);
    motif(p+1,1,fcc,4,0,0,0,0);
    for(int j=0;j<3;j++) {
        const double *t=center[j];
        motif(p+2,2,al,4,t[0],t[1],t[2],.35); motif(p+2,3,ox,6,t[0],t[1],t[2],.5);
    }
    for(int i=0;i<4;i++) c[i]=cell(4.1+.1*i,5.3,6.7,1.02,1.28+.03*i,1.39);
}
static Cell reciprocal(Cell c) {
    const double tau=2*pi;
    double ax=tau/c.ax, by=tau/c.by, cz=tau/c.cz;
    double ay=-c.bx*ax/c.by, az=-(c.cx*ax+c.cy*ay)/c.cz, bz=-c.cy*by/c.cz;
    return (Cell){ax,ay,by,az,bz,cz};
}
static double frac(double x) { return x-trunc(x); }
static double form(int e,double s2) {
    const Coeff *f=&ff[e];
    return f->a[0]*exp(-f->b[0]*s2)+f->a[1]*exp(-f->b[1]*s2)+f->a[2]*exp(-f->b[2]*s2)+f->a[3]*exp(-f->b[3]*s2)+f->c;
}
static double power(const Phase *p,int h,int k,int l,double s2) {
    double re=0,im=0,er=0,ei=0;
    for(int i=0;i<p->n;i++) {
        const Site a=p->s[i];
        double phase=frac(frac(h*frac(a.x))+frac(k*frac(a.y))+frac(l*frac(a.z)));
        if(phase>.5) phase-=1;
        if(phase<-.5) phase+=1;
        double r=phase==0?1:fabs(phase)==.5?-1:fabs(phase)==.25?0:cos(2*pi*phase);
        double j=phase==0||fabs(phase)==.5?0:phase==.25?1:phase==-.25?-1:sin(2*pi*phase);
        double f=form(a.elem,s2)*exp(-a.b*s2), u=f*r-er,v=f*j-ei;
        double nr=re+u,ni=im+v; er=(nr-re)-u; ei=(ni-im)-v; re=nr; im=ni;
    }
    return sq(re)+sq(im);
}
static void sort(Peak *a,Peak *tmp,int n) {
    if(n<2) return;
    int m=n/2; sort(a,tmp,m); sort(a+m,tmp+m,n-m);
    int i=0,j=m;
    for(int k=0;k<n;k++) tmp[k]=(i<m&&(j==n||a[i].angle<=a[j].angle))?a[i++]:a[j++];
    for(int k=0;k<n;k++) a[k]=tmp[k];
}
static int extent(double norm,double s,double wave) {
    double x=2*s*norm/wave; return (int)(x+1e-12*(1+x));
}
static double pattern(const Phase *p,double wave,int points) {
    Cell c=p->c,b=reciprocal(c);
    double s=sin(50*pi/180);
    int hmax=extent(c.ax,s,wave),kmax=extent(sqrt(sq(c.bx)+sq(c.by)),s,wave);
    int lmax=extent(sqrt(sq(c.cx)+sq(c.cy)+sq(c.cz)),s,wave);
    Peak a[2048],tmp[2048]; int n=0,m=0;
    for(int h=0;h<=hmax;h++) for(int k=-kmax;k<=kmax;k++) for(int l=-lmax;l<=lmax;l++) {
        if(h==0&&(k<0||(k==0&&l<=0))) continue;
        double s0=sqrt(sq(b.ax*h)+sq(b.bx*h+b.by*k)+sq(b.cx*h+b.cy*k+b.cz*l))/(4*pi), t=s0*wave;
        if(t<=0||t>=1) continue;
        double angle=atan2(t,sqrt((1-t)*(1+t)))*(360/pi);
        if(angle<10||angle>100) continue;
        double f=power(p,h,k,l,sq(s0)), t2=sq(t);
        if(f<=1e-26) continue;
        double lp=(1+sq(1-2*t2))/(t2*sqrt((1-t)*(1+t)));
        assert(n<2048); a[n++]=(Peak){angle,2*f*lp};
    }
    sort(a,tmp,n);
    for(int i=0;i<n;i++) {
        if(m>0&&a[i].angle-a[m-1].angle<=1e-9) a[m-1].weight+=a[i].weight;
        else a[m++]=a[i];
    }
    double ga=.65*.9394372786996513/.17, lo=.35*.6366197723675814/.17, sum=0;
    for(int i=0;i<points;i++) {
        double t=10+.0225*i,y=0;
        for(int j=0;j<m;j++) {
            double u=sq((t-a[j].angle)/.17);
            y+=a[j].weight*(ga*exp(-2.772588722239781*u)+lo/(1+4*u));
        }
        sum+=(1+i%17)*y;
    }
    return sum;
}
static double powder(const Phase p[3],int rounds,int points) {
    double s=0;
    for(int i=0;i<rounds;i++) {
        double w=1.540598+.00001*i, v=0;
        for(int j=0;j<3;j++) v+=pattern(p+j,w,points);
        s+=v;
    }
    return s;
}
static double diff(int i,int a,int b,int c,int d) { return ((i*a+b)%1009)/1009.-((i*c+d)%1009)/1009.; }
static double image(Cell c,double x,double y,double z) {
    x-=round(x); y-=round(y); z-=round(z);
    double a=INFINITY;
    for(int i=-1;i<=1;i++) for(int j=-1;j<=1;j++) for(int k=-1;k<=1;k++) {
        double u=x+i,v=y+j,w=z+k;
        double d=sq(c.ax*u+c.bx*v+c.cx*w)+sq(c.by*v+c.cy*w)+sq(c.cz*w);
        if(d<a) a=d;
    }
    return sqrt(a);
}
static double pairs(const Cell cs[4],int n) {
    double s=0;
    for(int i=0;i<n;i++) {
        Cell c=cs[i&3],b=reciprocal(c);
        double d=image(c,diff(i,17,29,37,11),diff(i,31,7,67,3),diff(i,41,5,73,19));
        s+=d+.125*(b.ax+b.bx+b.cx+b.by+b.cy+b.cz);
    }
    return s;
}
static double graphene(double x,double y) {
    double u=.8660254037844386*x,v=1.5*y,d=fabs(u)-2.0943951023931953;
    double real=fabs(d)<.125?-4*sin(.5*(fabs(u)+2.0943951023931953))*sin(.5*d):1+2*cos(u);
    return hypot(real-2*sq(sin(.5*v)),sin(v));
}
static int bin(double x) { return (int)((x+12.51)/.3967); }
static int64_t dos(int n) {
    int counts[320]={0};
    double step=2*pi/n;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double x=step*i-pi,y=step*j-pi,z=step*((i*31+j*17)%n)-pi;
        double g=graphene((x-y)*.5773502691896258,(x+y)/3);
        double u=y+z,v=x+z,w=x+y;
        double a=cos(.5*(u-x)),b=cos(.5*(v-y)),c=cos(.5*(w-z));
        double sc=-2*(cos(x)+cos(y)+cos(z)),bcc=-8*(cos(.5*u)*cos(.5*v)*cos(.5*w)),fcc0=-4*(a*b+b*c+c*a);
        counts[bin(-g)]++; counts[64+bin(g)]++; counts[128+bin(sc)]++; counts[192+bin(bcc)]++; counts[256+bin(fcc0)]++;
    }
    int64_t s=0;
    for(int i=0;i<320;i++) s+=(i+1)*counts[i];
    return s;
}
static const double gn[]={.1252334085114689,.3678314989981802,.5873179542866175,.7699026741943047,.9041172563704749,.9815606342467192};
static const double gw[]={.24914704581340277,.2334925365383548,.20316742672306592,.16007832854334622,.10693932599531843,.04717533638651183};
static const double decades[]={.0001,.001,.01,.1,1,10,100,1000};
static double cv_node(double t,double y) {
    double x=t*y,z=sq(x),u;
    if(x<.5) u=1-.5*x+z*(.08333333333333333+z*(-.001388888888888889+z*(.00003306878306878307+
        z*(-8.267195767195768e-7+z*(2.08767569878681e-8+z*(-5.284190138687493e-10+z*1.338253653068468e-11))))));
    else { double e=exp(-x); u=x*e/(1-e); }
    return sq(t)*(u*(u+x));
}
static double cv(double y) {
    if(y>=50) { double r=1/y; return 233.78181848160585*(sq(r)*r); }
    if(y<.01) { double z=sq(y); return 3*(1+z*(-.05+z*(.0017857142857142857+z*(-.00005511463844797178)))); }
    int n=(int)(1+.5*y); double step=1.0/n,half=.5*step,s=0;
    for(int i=0;i<n;i++) {
        double m=step*(.5+i),v=0;
        for(int k=0;k<6;k++) { double dt=half*gn[k]; v+=gw[k]*(cv_node(m-dt,y)+cv_node(m+dt,y)); }
        s+=v;
    }
    return 9*(half*s);
}
static double heat(int n) {
    double s=0; for(int i=0;i<n;i++) s+=cv(1/(decades[i/1250]*(1+.0072*(i%1250)))); return s;
}
static int64_t ns(void) {
    struct timespec t;
    if(clock_gettime(CLOCK_MONOTONIC,&t)!=0) abort();
    return (int64_t)t.tv_sec*1000000000+t.tv_nsec;
}
int main(void) {
    Phase p[3]={0}; Cell c[4]; fixtures(p,c);
    volatile double warm=powder(p,1,4000)+pairs(c,500)+dos(20)+heat(500); assert(warm>0);
    int64_t t0=ns(); int64_t a=llround(.01*powder(p,50,4000));
    int64_t t1=ns(); int64_t b=llround(1000*pairs(c,25000));
    int64_t t2=ns(); int64_t d=dos(200)+llround(1000*heat(10000)); int64_t t3=ns();
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",t1-t0,t2-t1,t3-t2,a,b,d);
}
