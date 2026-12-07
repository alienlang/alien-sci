/* Independent scalar baseline: C11, no dependencies beyond libm. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const double g = 1.4;
typedef struct { double d, u, v, p; } Prim;
typedef struct { double f[4]; } Flux;

static double energy(Prim q) {
    return q.p/(g-1) + 0.5*q.d*(q.u*q.u+q.v*q.v);
}
static Flux physical(Prim q, double e) {
    double j = q.d*q.u;
    return (Flux){{j, j*q.u+q.p, j*q.v, q.u*(e+q.p)}};
}
static Flux correction(Prim q, double e, double s, double sm, double d, double es) {
    Flux a = physical(q,e);
    double dm = s*(d-q.d);
    return (Flux){{a.f[0]+dm, a.f[1]+s*(d*sm-a.f[0]), a.f[2]+dm*q.v, a.f[3]+s*(es-e)}};
}
static Flux hllc(Prim l, Prim r) {
    double el = energy(l), er = energy(r);
    if (l.u==r.u && l.p==r.p) return l.u>=0 ? physical(l,el) : physical(r,er);
    double a=sqrt(l.d), b=sqrt(r.d), w=a/(a+b), z=b/(a+b);
    double du=r.u-l.u, dv=r.v-l.v, u=w*l.u+z*r.u;
    double cl2=g*(l.p/l.d), cr2=g*(r.p/r.d), cl=sqrt(cl2), cr=sqrt(cr2);
    double c=sqrt((w*cl2+z*cr2)+(0.5*(g-1)*(w*z))*(du*du+dv*dv));
    double sl=fmin(fmin(l.u-cl,r.u-cr),u-c), sr=fmax(fmax(l.u+cl,r.u+cr),u+c);
    if (sl>=0) return physical(l,el);
    if (sr<=0) return physical(r,er);
    a=l.d*(sl-l.u); b=r.d*(sr-r.u);
    double sm=((r.p-l.p)+(a*l.u-b*r.u))/(a-b), ps=l.p+a*(sm-l.u);
    if (sm>sl && sm<sr) {
        double dl=a/(sl-sm), dr=b/(sr-sm);
        double le=((sl-l.u)*el+(ps*sm-l.p*l.u))/(sl-sm);
        double re=((sr-r.u)*er+(ps*sm-r.p*r.u))/(sr-sm);
        if (dl>0 && dr>0 && le>(0.5*dl)*(sm*sm+l.v*l.v) && re>(0.5*dr)*(sm*sm+r.v*r.v))
            return sm>=0 ? correction(l,el,sl,sm,dl,le) : correction(r,er,sr,sm,dr,re);
    }
    Flux fl=physical(l,el), fr=physical(r,er), q;
    double v[4]={r.d-l.d,fr.f[0]-fl.f[0],r.d*r.v-l.d*l.v,er-el};
    a=sr/(sr-sl); b=-sl/(sr-sl);
    for (int k=0;k<4;k++) q.f[k]=(a*fl.f[k]+b*fr.f[k])+(a*sl)*v[k];
    return q;
}
static int admissible(Prim a) { return isfinite(a.p) && isfinite(a.u) && isfinite(a.v) && a.d>0 && a.p>0; }
static Prim p1(double d, double j, double e) {
    double u=j/d;
    return (Prim){d,u,0,(g-1)*(e-(0.5*u)*j)};
}
static Prim p2(const double *q, int vert) {
    double u=q[1]/q[0], v=q[2]/q[0];
    return (Prim){q[0],vert?v:u,vert?u:v,(g-1)*(q[3]-0.5*(u*q[1]+v*q[2]))};
}
static double weno(double a,double b,double c,double d,double e) {
    double s=fmax(fmax(fabs(a),fabs(b)),fmax(fabs(c),fmax(fabs(d),fabs(e))));
    if (s==0) return 0;
    if (s!=1) { a/=s; b/=s; c/=s; d/=s; e/=s; }
    double ab=b-a, bc=c-b, cd=d-c, de=e-d;
    double p=bc-ab, q=cd-bc, r=de-cd, x=3*bc-ab, y=bc+cd, z=de-3*cd;
    double b0=1e-6+(1.0833333333333333*(p*p)+0.25*(x*x));
    double b1=1e-6+(1.0833333333333333*(q*q)+0.25*(y*y));
    double b2=1e-6+(1.0833333333333333*(r*r)+0.25*(z*z));
    double w0=0.1/(b0*b0), w1=0.6/(b1*b1), w2=0.3/(b2*b2);
    return s*(c+((w0*((5*bc-2*ab)/6)+w1*((bc+2*cd)/6))+w2*((4*cd-de)/6))/((w0+w1)+w2));
}
static int clamp(int i,int n) { return i<0 ? 0 : i>=n ? n-1 : i; }
static int wrap(int i,int n) { return i<0 ? i+n : i>=n ? i-n : i; }
static Prim trace1(const double *q,int n,int i,int dir) {
    double a[3];
    for (int k=0;k<3;k++)
        a[k]=weno(q[3*clamp(i-2*dir,n)+k],q[3*clamp(i-dir,n)+k],q[3*clamp(i,n)+k],
                  q[3*clamp(i+dir,n)+k],q[3*clamp(i+2*dir,n)+k]);
    Prim p=p1(a[0],a[1],a[2]);
    if (admissible(p)) return p;
    const double *b=q+3*clamp(i,n);
    return p1(b[0],b[1],b[2]);
}
static Flux face1(const double *q,int n,int i) { return hllc(trace1(q,n,i-1,1),trace1(q,n,i,-1)); }
static double blend(double base,double euler,double w) { return w==1 ? euler : base+w*(euler-base); }
static int stage1(const double *base,const double *q,int n,double dt,double w,double *out) {
    Flux f=face1(q,n,0);
    for (int i=0;i<n;i++) {
        Flux r=face1(q,n,i+1);
        out[3*i]=blend(base[3*i],q[3*i]+dt*(f.f[0]-r.f[0]),w);
        out[3*i+1]=blend(base[3*i+1],q[3*i+1]+dt*(f.f[1]-r.f[1]),w);
        out[3*i+2]=blend(base[3*i+2],q[3*i+2]+dt*(f.f[3]-r.f[3]),w);
        if (!admissible(p1(out[3*i],out[3*i+1],out[3*i+2]))) return 0;
        f=r;
    }
    return 1;
}
static void sod(double *q, double *a, double *b, double *c, int n) {
    double dx=1.0/n;
    for (int i=0;i<n;i++) { q[3*i]=i<n/2?1:0.125; q[3*i+1]=0; q[3*i+2]=(i<n/2?1:0.1)/(g-1); }
    for (int j=0;j<300;j++) {
        double s=0;
        for (int i=0;i<n;i++) {
            Prim p=p1(q[3*i],q[3*i+1],q[3*i+2]);
            s=fmax(s,fabs(p.u)+sqrt(g*(p.p/p.d)));
        }
        double dt=dx*(0.45/s);
        int i=0;
        for (;i<17;i++,dt*=0.5)
            if (stage1(q,q,n,dt/dx,1,a) && stage1(q,a,n,dt/dx,0.25,b) && stage1(q,b,n,dt/dx,2.0/3.0,c)) break;
        if (i==17) abort();
        memcpy(q,c,(size_t)3*n*sizeof *q);
    }
}
static double extrap(double l,double c,double r,double s) {
    double a=c-l,b=r-c,m=0;
    if (a>0 && b>0) m=fmin(a,b);
    else if (a<0 && b<0) m=fmax(a,b);
    return c+s*(m==0?0:m*(2/(1+m/(m==a?b:a))));
}
static Prim sample(const double *q,int n,int i,int j,int vert) {
    i=wrap(i,n);
    return p2(q+4*(vert?j+n*i:i+n*j),vert);
}
static Prim trace2(const double *q,int n,int i,int j,int vert,double s) {
    Prim l=sample(q,n,i-1,j,vert), c=sample(q,n,i,j,vert), r=sample(q,n,i+1,j,vert);
    Prim p={extrap(l.d,c.d,r.d,s),extrap(l.u,c.u,r.u,s),extrap(l.v,c.v,r.v,s),extrap(l.p,c.p,r.p,s)};
    return admissible(p)?p:c;
}
static Flux face2(const double *q,int n,int i,int j,int vert) {
    i=wrap(i,n);
    return hllc(trace2(q,n,i-1,j,vert,0.5),trace2(q,n,i,j,vert,-0.5));
}
static int stage2(const double *base,const double *q,int n,double rx,double ry,double w,double *out) {
    for (int y=0;y<n;y++) {
        Flux l=face2(q,n,0,y,0);
        for (int x=0;x<n;x++) {
            Flux r=face2(q,n,x+1,y,0), b=face2(q,n,y,x,1), t=face2(q,n,y+1,x,1);
            int j=4*(y*n+x);
            for (int k=0;k<4;k++) {
                int v=k==1?2:k==2?1:k;
                out[j+k]=blend(base[j+k],q[j+k]+(rx*(l.f[k]-r.f[k])+ry*(b.f[v]-t.f[v])),w);
            }
            if (!admissible(p2(out+j,0))) return 0;
            l=r;
        }
    }
    return 1;
}
static void vortex(double *q,double *a,double *b,int n) {
    double dx=10.0/n;
    for (int y=0;y<n;y++) for (int x=0;x<n;x++) {
        double xx=dx*(x+0.5)-5, yy=dx*(y+0.5)-5;
        double s=0.477464829275686*exp(0.5*(1-(xx*xx+yy*yy)));
        double temp=1-0.14285714285714285*(s*s), d=pow(temp,2.5), u=1-s*yy, v=0.5+s*xx, p=pow(temp,3.5);
        double mx=d*u,my=d*v;
        int j=4*(y*n+x);
        q[j]=d; q[j+1]=mx; q[j+2]=my; q[j+3]=p/(g-1)+0.5*(u*mx+v*my);
    }
    for (int j=0;j<80;j++) {
        double s=0;
        for (int i=0;i<n*n;i++) {
            Prim p=p2(q+4*i,0);
            double c=sqrt(g*(p.p/p.d));
            s=fmax(s,((fabs(p.u)+c)/dx)+((fabs(p.v)+c)/dx));
        }
        double dt=0.45/s;
        int i=0;
        for (;i<17;i++,dt*=0.5)
            if (stage2(q,q,n,dt/dx,dt/dx,1,a) && stage2(q,a,n,dt/dx,dt/dx,0.5,b)) break;
        if (i==17) abort();
        memcpy(q,b,(size_t)4*n*n*sizeof *q);
    }
}

typedef struct { double p, u, c, d; } Side;
typedef struct { double p, u; } Star;
typedef struct { double f, df; } Curve;
static Curve curve(double p,Side q) {
    double gm=g-1,gp=g+1;
    if (p>q.p) {
        double den=p+(gm/gp)*q.p,w=sqrt((2/(gp*q.d))/den),jump=p-q.p;
        return (Curve){jump*w,w*(1-0.5*(jump/den))};
    }
    double x=(gm/(2*g))*log(p/q.p),z=exp(x);
    return (Curve){(2*q.c/gm)*(x>-0.5 ? expm1(x) : z-1),(q.c*z)/(g*p)};
}
static Star exact(Side l,Side r) {
    double gm=g-1, a=gm/(2*g), du=r.u-l.u, z=2/gm, gap=z*(l.c+r.c)-du;
    if (du==0 && l.p==r.p) return (Star){l.p,l.u};
    if (gap<=0) return (Star){0,0.5*((l.u+z*l.c)+(r.u-z*r.c))};
    double lo=fmin(l.p,r.p),hi=fmax(l.p,r.p);
    double den=l.c*pow(lo/l.p,a)+r.c*pow(lo/r.p,a), p=lo*pow(((0.5*gm)*gap)/den,1/a);
    double flo=(curve(lo,l).f+curve(lo,r).f)+du;
    if (flo<0) {
        while ((curve(hi,l).f+curve(hi,r).f)+du<0) hi*=2;
        p=fmax(lo,fmin(p,hi));
    } else if (flo>0) {
        hi=lo; lo=0;
        p=p>0 ? fmin(p,hi) : 0.5*hi;
    } else p=lo;
    if (flo!=0) {
        for (int i=0;i<128;i++) {
            Curve fl=curve(p,l),fr=curve(p,r);
            double f=(fl.f+fr.f)+du;
            if (f==0 || hi-lo<=1e-15*p) break;
            if (f<0) lo=p;
            if (f>0) hi=p;
            double v=p-f/(fl.df+fr.df), mid=lo+0.5*(hi-lo);
            if (mid==lo || mid==hi) break;
            p=v>lo&&v<hi?v:mid;
        }
    }
    return (Star){p,0.5*((l.u+r.u)+(curve(p,r).f-curve(p,l).f))};
}
static void riemann(double *out) {
    for (int i=0;i<40000;i++) {
        Side l={0.08+((23*i)%991)*0.011,((37*i)%1993-996)*0.003,0.0,0.6+((67*i)%907)*0.005};
        Side r={0.12+((13*i)%983)*0.009,((91*i)%2003-1001)*0.003,0.0,0.9+((73*i)%911)*0.004};
        l.c=sqrt(g*(l.p/l.d)); r.c=sqrt(g*(r.p/r.d));
        Star s=exact(l,r);
        out[2*i]=s.p; out[2*i+1]=s.u;
    }
}
static double ms(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) abort();
    return ((double)t.tv_sec)*1000+t.tv_nsec*1e-6;
}
static void checksum(const double *q,int n,int lanes) {
    for (int k=0;k<lanes;k++) {
        double s=0;
        for (int i=0;i<n;i++) {
            double x=q[lanes*i+k];
            if (!isfinite(x)) abort();
            s+=x*(1+((13*i)%97));
        }
        printf("%s%lld",k?":":"",llround(s*10000/n));
    }
    puts("");
}
int main(int argc,char **argv) {
    if (argc!=2) return 2;
    int mode=!strcmp(argv[1],"sod") ? 1 : !strcmp(argv[1],"vortex") ? 2 : !strcmp(argv[1],"exact") ? 3 : 0;
    if (!mode) return 2;
    int n=mode==1?2048:mode==2?96*96:40000, lanes=mode==1?3:mode==2?4:2;
    double *x=calloc((size_t)4*n*lanes,sizeof *x);
    if (!x) return 1;
    double *a=x+n*lanes,*b=a+n*lanes,*c=b+n*lanes, start=ms();
    if (mode==1) sod(x,a,b,c,n);
    else if (mode==2) vortex(x,a,b,96);
    else riemann(x);
    printf("%.6f ",ms()-start);
    checksum(x,n,lanes);
    free(x);
    return 0;
}
