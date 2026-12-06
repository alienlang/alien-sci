/* Independent C11 Fourier PDE baseline. Build with gcc -O3 -march=native -fcx-limited-range -lm. */
#define _POSIX_C_SOURCE 200809L
#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef double complex Z;
static const double tau = 6.283185307179586;

static void *alloc(size_t n, size_t size) {
    void *p = calloc(n, size);
    if (!p) exit(2);
    return p;
}

struct Plan { int n, *rev; Z *roots[2]; };

static struct Plan plan(int n) {
    struct Plan p = {n, alloc(n, sizeof(int)), {alloc(n/2, sizeof(Z)), alloc(n/2, sizeof(Z))}};
    for (int i = 1; i < n; ++i) p.rev[i] = (p.rev[i/2] >> 1) | ((i & 1) * (n/2));
    for (int i = 0; i < n/2; ++i) {
        p.roots[0][i] = cexp(-I * (tau*i/n));
        p.roots[1][i] = conj(p.roots[0][i]);
    }
    return p;
}

static void close_plan(struct Plan p) { free(p.rev); free(p.roots[0]); free(p.roots[1]); }

/* Both axes use the same contiguous radix-2 kernel and preselected twiddles. */
static void fft1(Z *v, int n, const int *rev, const Z *roots, double scale) {
    for (int i = 0; i < n; ++i) {
        int j = rev[i];
        if (j > i) { Z a=v[i]; v[i]=v[j]; v[j]=a; }
    }
    for (int m=2; m<=n; m*=2) {
        int h=m/2, step=n/m;
        for (int i=0; i<n; i+=m) for (int j=0; j<h; ++j) {
            Z a=v[i+j], b=roots[j*step]*v[i+j+h];
            v[i+j]=a+b; v[i+j+h]=a-b;
        }
    }
    if (scale!=1.0) for (int i=0; i<n; ++i) v[i]*=scale;
}

/* Tile the transpose so the column pass never walks a cache-conflicting stride. */
static void transpose(Z *out, const Z *in, int n) {
    const int tile=16;
    for (int y=0; y<n; y+=tile) for (int x=0; x<n; x+=tile)
        for (int i=y; i<y+tile && i<n; ++i) for (int j=x; j<x+tile && j<n; ++j)
            out[j*n+i]=in[i*n+j];
}

struct Grid { int n, ny, size; struct Plan fft; Z *scratch; };

static void fft(Z *v, struct Grid g, int inverse) {
    const Z *roots=g.fft.roots[inverse];
    double scale=inverse?1.0/g.n:1.0;
    for (int i=0; i<g.ny; ++i) fft1(v+i*g.n,g.n,g.fft.rev,roots,scale);
    if (g.ny>1) {
        transpose(g.scratch,v,g.n);
        for (int i=0; i<g.n; ++i) fft1(g.scratch+i*g.n,g.n,g.fft.rev,roots,scale);
        transpose(v,g.scratch,g.n);
    }
}

static int mode(int i, int n) { return i<n/2 ? i : i-n; }
static double norm2(Z z) { return creal(z)*creal(z)+cimag(z)*cimag(z); }
static double sech(double x) { double a=exp(-fabs(x)); return 2*a/(1+a*a); }

struct Weights { double e, eh, q, f1, f2, f3; };

static struct Weights weights(double z, double dt, const Z *roots) {
    struct Weights w={exp(z),exp(z*0.5),0,0,0,0};
    if (z==0) { w.q=dt*0.5; w.f1=w.f2=w.f3=dt/6; return w; }
    for (int j=0;j<16;++j) {
        Z x=z+roots[j], inv=1.0/x, p1=(cexp(x)-1.0)*inv;
        Z p2=(p1-1.0)*inv, p3=(p2-0.5)*inv;
        w.q+=creal((cexp(0.5*x)-1.0)*inv);
        w.f1+=creal(p1-3.0*p2+4.0*p3);
        w.f2+=creal(p2-2.0*p3);
        w.f3+=creal(4.0*p3-p2);
    }
    w.q*=dt/16; w.f1*=dt/16; w.f2*=dt/16; w.f3*=dt/16;
    return w;
}

struct Mode { double x,y,px,py,k2; int keep; struct Weights w; };

static void rhs(Z *out, const Z *v, Z *scratch, const struct Mode *m, struct Grid g) {
    if (g.ny==1) {
        memcpy(out,v,g.size*sizeof(Z));
        fft(out,g,1);
        for (int i=0;i<g.size;++i) { double x=creal(out[i]); out[i]=x*x; }
        fft(out,g,0);
        for (int i=0;i<g.size;++i) out[i]=m[i].keep ? (-0.5*I*m[i].x)*out[i] : 0;
    } else {
        for (int i=0;i<g.size;++i) {
            out[i]=(-m[i].y+I*m[i].x)*v[i];
            scratch[i]=(-m[i].py+I*m[i].px)*v[i];
        }
        fft(out,g,1);
        fft(scratch,g,1);
        for (int i=0;i<g.size;++i)
            out[i]=creal(scratch[i])*cimag(out[i])-cimag(scratch[i])*creal(out[i]);
        fft(out,g,0);
        out[0]=0;
        for (int i=1;i<g.size;++i) if (!m[i].keep) out[i]=0;
    }
}

static void etd(Z *v, const struct Mode *m, struct Grid g, int steps) {
    Z *buf=alloc(8*g.size,sizeof(Z));
    Z *a=buf, *b=a+g.size, *c=b+g.size, *nv=c+g.size, *na=nv+g.size, *nb=na+g.size, *nc=nb+g.size, *tmp=nc+g.size;
    fft(v,g,0);
    for (int i=0;i<g.size;++i) if (!m[i].keep) v[i]=0;
    for (int t=0;t<steps;++t) {
        rhs(nv,v,tmp,m,g);
        for (int i=0;i<g.size;++i) a[i]=m[i].w.eh*v[i]+m[i].w.q*nv[i];
        rhs(na,a,tmp,m,g);
        for (int i=0;i<g.size;++i) b[i]=m[i].w.eh*v[i]+m[i].w.q*na[i];
        rhs(nb,b,tmp,m,g);
        for (int i=0;i<g.size;++i) c[i]=m[i].w.eh*a[i]+m[i].w.q*(2.0*nb[i]-nv[i]);
        rhs(nc,c,tmp,m,g);
        for (int i=0;i<g.size;++i) {
            struct Weights w=m[i].w;
            v[i]=(w.e*v[i]+w.f1*nv[i])+(w.f2*(2.0*(na[i]+nb[i]))+w.f3*nc[i]);
        }
    }
    free(buf);
    fft(v,g,1);
}

static void nls(Z *v, const struct Mode *m, struct Grid g, double dt, int steps) {
    const double h1=1.3512071919596578*dt,h0=-1.7024143839193153*dt;
    Z *a=alloc(g.n,sizeof(Z)),*b=alloc(g.n,sizeof(Z));
    for (int i=0;i<g.n;++i) {
        a[i]=cexp(I*(-0.25*h1*m[i].k2));
        b[i]=cexp(I*(-0.25*(h1+h0)*m[i].k2));
    }
    fft(v,g,0);
    for (int t=0;t<steps;++t) {
        for (int j=0;j<3;++j) {
            for (int i=0;i<g.n;++i) v[i]*=(j==0?a[i]:b[i]);
            fft(v,g,1);
            for (int i=0;i<g.n;++i) v[i]*=cexp(I*((j==1?h0:h1)*norm2(v[i])));
            fft(v,g,0);
        }
        for (int i=0;i<g.n;++i) v[i]*=a[i];
    }
    fft(v,g,1);
    free(a); free(b);
}

static void initialize(Z *v, struct Mode *m, struct Grid g, int kind, double length, double dt) {
    Z roots[16];
    for (int j=0;j<16;++j) roots[j]=cexp(I*(tau*(j+0.5)/32));
    for (int i=0;i<g.size;++i) {
        int j=i%g.n,k=i/g.n,kx=mode(j,g.n),ky=g.ny==1?0:mode(k,g.n);
        double theta=tau*j/g.n,phi=tau*k/g.ny,x=length*j/g.n;
        m[i].x=tau/length*kx; m[i].y=ky;
        m[i].k2=m[i].x*m[i].x+m[i].y*m[i].y;
        m[i].keep=3*abs(kx)<g.n && (g.ny==1 || 3*abs(ky)<g.ny);
        if (i!=0) { m[i].px=m[i].x/m[i].k2; m[i].py=m[i].y/m[i].k2; }
        if (kind==0) {
            v[i]=0.1*(cos(theta+phi)+sin(2.0*theta-phi));
            m[i].w=weights(m[i].keep?-0.01*m[i].k2*dt:0.0,dt,roots);
        } else if (kind==1) {
            v[i]=cos(theta)+0.1*sin(2.0*theta);
            m[i].w=weights(m[i].keep?m[i].k2*(1-m[i].k2)*dt:0.0,dt,roots);
        } else {
            v[i]=sech(x-0.375*length)*cexp(4.0*I*x)+sech(x-0.625*length)*cexp(-4.0*I*x);
        }
    }
}

static uint32_t hash(uint32_t h, double x) {
    if (!isfinite(x) || fabs(x)>1e8) exit(3);
    return h*UINT32_C(16777619)+(uint32_t)llround(1e6*x);
}

static void report(const char *name, Z *v, const struct Mode *m, struct Grid g, int kind, double length, double ms) {
    uint32_t h=2166136261u;
    double x=0,y=0,energy;
    for (int i=0;i<g.size;++i) {
        h=hash(h,creal(v[i]));
        if (kind==2) h=hash(h,cimag(v[i]));
        double a=kind==2 ? norm2(v[i]) : creal(v[i])*creal(v[i]);
        x+=kind==2?a*a:a;
    }
    if (kind!=1) {
        if (kind==0) for (int i=0;i<g.size;++i) v[i]=creal(v[i]);
        fft(v,g,0);
        for (int i=0;i<g.size;++i) {
            double k2=m[i].k2;
            if (kind==2) y+=k2*norm2(v[i]);
            else if (i!=0) y+=norm2(v[i])/k2;
        }
    }
    if (kind==0) energy=length*tau*0.5*y/g.size/g.size;
    else if (kind==1) energy=length*0.5*x/g.size;
    else energy=length*0.5*(y/g.size/g.size-x/g.size);
    if (!isfinite(energy)) exit(3);
    printf("%s %.9f %u %lld\n",name,ms,h,llround(1e6*energy));
}

static double millis(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)) exit(4);
    return 1000.0*t.tv_sec+1e-6*t.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc!=2) return 2;
    int kind=strcmp(argv[1],"ns")==0?0:strcmp(argv[1],"ks")==0?1:strcmp(argv[1],"nls")==0?2:-1;
    if (kind<0) return 2;
    int n=kind==0?128:kind==1?1024:2048,ny=kind==0?n:1,steps=kind==0?150:400;
    double length=kind==0?tau:kind==1?32.0:80.0,dt=kind==0?0.01:kind==1?0.025:0.0125;
    double start=millis();
    struct Grid g={n,ny,n*ny,plan(n),ny>1?alloc(n*ny,sizeof(Z)):NULL};
    Z *v=alloc(g.size,sizeof(Z)); struct Mode *m=alloc(g.size,sizeof(struct Mode));
    initialize(v,m,g,kind,length,dt);
    if (kind==2) nls(v,m,g,dt,steps); else etd(v,m,g,steps);
    double ms=millis()-start;
    report(argv[1],v,m,g,kind,length,ms);
    close_plan(g.fft); free(g.scratch); free(v); free(m);
    return 0;
}
