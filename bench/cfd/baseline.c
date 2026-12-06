/* Scalar C comparison: D2Q9 BGK cylinder and centered MAC with red-black SOR. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const int cx[9] = {0,1,0,-1,0,1,-1,-1,1};
static const int cy[9] = {0,0,1,0,-1,1,1,-1,-1};
static const int opp[9] = {0,3,4,1,2,7,8,5,6};

static double *plane(int n) {
    double *a = calloc((size_t)n, sizeof(*a));
    if (!a) abort();
    return a;
}
static double eq(int q, double d, double b, double p) {
    double w = q == 0 ? 4.0/9.0 : q < 5 ? 1.0/9.0 : 1.0/36.0;
    return (w*d) * (b + p*(3.0 + 4.5*p));
}
static void moment(const double *f, int n, int i, double *d, double *u, double *v) {
    double a=f[i], e=f[n+i], b=f[2*n+i], w=f[3*n+i], c=f[4*n+i];
    double ne=f[5*n+i], nw=f[6*n+i], sw=f[7*n+i], se=f[8*n+i];
    *d = (a + ((e+b)+(w+c))) + ((ne+nw)+(sw+se));
    *u = ((e+(ne+se))-(w+(nw+sw))) / *d;
    *v = ((b+(ne+nw))-(c+(sw+se))) / *d;
}
static void open_x(double *z, int x, int width) {
    double cross = 0.5*(z[2]-z[4]);
    if (x == 0) {
        double d = ((z[0]+(z[2]+z[4]))+2.0*(z[3]+(z[6]+z[7])))/(1.0-0.04);
        double j = d*0.04;
        z[1]=z[3]+(2.0/3.0)*j; z[5]=z[7]+((1.0/6.0)*j-cross); z[8]=z[6]+((1.0/6.0)*j+cross);
    } else if (x == width-1) {
        double j = ((z[0]+(z[2]+z[4]))+2.0*(z[1]+(z[5]+z[8])))-1.0;
        z[3]=z[1]-(2.0/3.0)*j; z[6]=z[8]-((1.0/6.0)*j+cross); z[7]=z[5]+(cross-(1.0/6.0)*j);
    }
}
static double cylinder(double **out, int *count) {
    enum {W=192,H=96,N=W*H};
    double *f=plane(9*N), *p=plane(9*N);
    unsigned char solid[N];
    for (int i=0; i<N; ++i) {
        double x=i%W+0.5-48.0, y=i/W+0.5-48.0;
        solid[i]=x*x+y*y<=144.0;
        if (!solid[i]) for (int q=0; q<9; ++q) f[q*N+i]=eq(q,1.0,1.0-1.5*(0.04*0.04),0.04*cx[q]);
    }
    for (int step=0; step<300; ++step) {
        for (int i=0; i<N; ++i) if (!solid[i]) {
            double d,u,v; moment(f,N,i,&d,&u,&v);
            double b=1.0-1.5*(u*u+v*v);
            for (int q=0; q<9; ++q) {
                double e=eq(q,d,b,u*cx[q]+v*cy[q]);
                p[q*N+i]=e+(1.0-1.0/0.62)*(f[q*N+i]-e);
            }
        }
        for (int y=0; y<H; ++y) for (int x=0; x<W; ++x) {
            int i=y*W+x;
            if (solid[i]) continue;
            double z[9];
            for (int q=0; q<9; ++q) {
                int yy=y-cy[q], xx=(x-cx[q]+W)%W;
                int k=yy*W+xx;
                z[q]=(yy<0 || yy>=H || solid[k]) ? p[opp[q]*N+i] : p[q*N+k];
            }
            open_x(z,x,W);
            for (int q=0; q<9; ++q) f[q*N+i]=z[q];
        }
    }
    double energy=0.0;
    for (int i=0; i<N; ++i) if (!solid[i]) {
        double d,u,v; moment(f,N,i,&d,&u,&v);
        energy += (0.5*d)*(u*u+v*v);
    }
    free(p); *out=f; *count=9*N;
    return energy;
}

enum {N=64,W=N+2,S=W*W};
static void halo(double *a, int periodic, int is_u) {
    for (int y=1; y<=N; ++y) {
        int i=y*W;
        a[i]=periodic?a[i+N]:is_u?0.0:-a[i+1];
        a[i+N+1]=periodic?a[i+1]:is_u?0.0:-a[i+N];
        if (!periodic && is_u) a[i+N]=0;
    }
    for (int x=0; x<W; ++x) {
        int i=N*W+x;
        a[x]=periodic?a[i]:is_u?-a[W+x]:0.0;
        a[i+W]=periodic?a[W+x]:is_u?2.0-a[i]:-a[i-W];
        if (!periodic && !is_u) a[i]=0;
    }
}
static double predict(const double *a, int i, double x, double y, double diff, double adv) {
    double mid=a[i], l=a[i-1], r=a[i+1], b=a[i-W], t=a[i+W];
    double lap=((l+r)+(b+t))-4.0*mid;
    return mid+(diff*lap-adv*(x*(0.5*(r-l))+y*(0.5*(t-b))));
}
static double flux(const double *u, const double *v, int i) {
    return (u[i]-u[i-1])+(v[i]-v[i-W]);
}
static void p_sweep(double *p, const double *rhs, int periodic, int kind, double omega, double *max_r) {
    for (int y=1; y<=N; ++y) {
        int yl=y==1 && periodic ? (N-1)*W : -W, yr=y==N && periodic ? (1-N)*W : W;
        int d=4-(!periodic && (y==1 || y==N));
        int start=kind==2 ? 1 : 1+((kind+y+1)&1), hop=kind==2 ? 1 : 2;
        for (int x=start; x<=N; x+=hop) {
            int i=y*W+x, xl=x==1 && periodic ? N-1 : -1, xr=x==N && periodic ? 1-N : 1;
            double diag=d-(!periodic && (x==1 || x==N));
            double sum=(p[i+xl]+p[i+xr])+(p[i+yl]+p[i+yr]);
            if (kind!=2) p[i]+=omega*((sum-rhs[i])/diag-p[i]);
            else *max_r=fmax(*max_r,fabs((sum-diag*p[i])-rhs[i]));
        }
    }
}
static double mac(int periodic, double **oa, double **ob, double *div) {
    double h=periodic?1.0:1.0/N, dt=periodic?1.0:0.002, nu=periodic?0.07:0.01;
    double adv=dt/h, diff=(nu/h)*adv, omega=2.0/(1.0+3.141592653589793/N);
    double *u=plane(S),*v=plane(S),*p=plane(S),*a=plane(S),*b=plane(S),*rhs=plane(S);
    if (periodic) {
        double k=6.283185307179586/N;
        for (int y=1; y<=N; ++y) for (int x=1; x<=N; ++x) {
            int i=y*W+x;
            u[i]=0.01*(sin(k*x)*cos(k*(y-0.5)));
            v[i]=-0.01*(cos(k*(x-0.5))*sin(k*y));
        }
    }
    halo(u,periodic,1); halo(v,periodic,0);
    for (int step=0; step<150; ++step) {
        for (int y=1; y<=N; ++y) for (int x=1; x<=N; ++x) {
            int i=y*W+x;
            if (periodic || x<N) a[i]=predict(u,i,u[i],0.25*((v[i]+v[i+1])+(v[i-W]+v[i-W+1])),diff,adv);
            if (periodic || y<N) b[i]=predict(v,i,0.25*((u[i]+u[i-1])+(u[i+W]+u[i+W-1])),v[i],diff,adv);
        }
        halo(a,periodic,1); halo(b,periodic,0);
        for (int y=1; y<=N; ++y) for (int x=1; x<=N; ++x) {int i=y*W+x; rhs[i]=flux(a,b,i);}
        for (int iter=0;; iter+=8) {
            double res=0;
            p_sweep(p,rhs,periodic,2,omega,&res);
            if (res<2.5e-9*h) break;
            if (iter>=20000) abort();
            for (int k=0;k<8;++k) {p_sweep(p,rhs,periodic,0,omega,&res);p_sweep(p,rhs,periodic,1,omega,&res);}
        }
        for (int y=1; y<=N; ++y) for (int x=1; x<=N; ++x) {
            int i=y*W+x;
            if (periodic || x<N) u[i]=a[i]-(p[i+(x==N?1-N:1)]-p[i]);
            if (periodic || y<N) v[i]=b[i]-(p[i+(y==N?(1-N)*W:W)]-p[i]);
        }
        halo(u,periodic,1); halo(v,periodic,0);
    }
    double e=0,r=0;
    for (int y=1; y<=N; ++y) for (int x=1; x<=N; ++x) {
        int i=y*W+x;
        double xx=0.5*(u[i]+u[i-1]), yy=0.5*(v[i]+v[i-W]);
        e += xx*xx+yy*yy; r=fmax(r,fabs(flux(u,v,i)));
    }
    free(a); free(b); free(rhs); free(p);
    *oa=u; *ob=v; *div=r/h;
    return (0.5*h)*(h*e);
}
static long long quant(double x) {if (!isfinite(x)) abort();return llround(x*10000000.0);}
static void checksum(const double *a,int n) {
    double s=0,w=0;
    for (int i=0;i<n;++i) {s+=a[i];w+=a[i]*(1+i%101);}
    printf(":%lld:%lld",quant(s/n),quant(w/n));
}
static double now(void) {struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);return 1000.0*t.tv_sec+1e-6*t.tv_nsec;}
static void run(const char *work, int report) {
    double *a=0,*b=0,div=0,start=now(),energy; int count=S;
    if (strcmp(work,"cylinder")==0) energy=cylinder(&a,&count);
    else energy=mac(strcmp(work,"taylor")==0,&a,&b,&div);
    double ms=now()-start;
    if (report) {
        printf("%.9f %lld",ms,quant(energy)); checksum(a,count);
        if (b) checksum(b,count);
        printf(" %.10g\n",div);
    }
    free(a); free(b);
}
int main(int argc, char **argv) {
    if (argc!=2 || (strcmp(argv[1],"cylinder") && strcmp(argv[1],"cavity") && strcmp(argv[1],"taylor"))) return 2;
    run(argv[1],0);run(argv[1],1);return 0;
}
