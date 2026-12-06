/* Independent C reference for closed icosphere fixtures, C11 and libm. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { double x, y, z; } Vec;
typedef struct { int n, f; Vec *p; uint32_t *t; } Mesh;
typedef struct { int n, *row, *len, *col; double *val, *mass, *angle; double time; } Lap;
typedef struct { Lap l; double *h, *k1, *k2; } Geometry;
static const double tau = 6.283185307179586;

static void *mem(size_t n, size_t s) { void *p = calloc(n, s); if (!p) abort(); return p; }
static Vec plus(Vec a, Vec b) { return (Vec){a.x+b.x, a.y+b.y, a.z+b.z}; }
static Vec sub(Vec a, Vec b) { return (Vec){a.x-b.x, a.y-b.y, a.z-b.z}; }
static Vec mul(Vec a, double s) { return (Vec){a.x*s, a.y*s, a.z*s}; }
static double dot(Vec a, Vec b) { return (a.x*b.x + a.y*b.y) + a.z*b.z; }
static Vec cross(Vec a, Vec b) { return (Vec){a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
static double norm(Vec a) { return sqrt(dot(a,a)); }
static double *lane(int n) { return mem((size_t)n, sizeof(double)); }

static Mesh load(const char *path) {
    FILE *fp = fopen(path, "rb"); uint32_t d[2];
    if (!fp || fread(d, sizeof(*d), 2, fp) != 2 || d[0] > 20000 || d[1] > 40000) abort();
    Mesh m = {(int)d[0], (int)d[1], mem(d[0], sizeof(Vec)), mem(3*d[1], sizeof(uint32_t))};
    if (fread(m.p, sizeof(Vec), d[0], fp) != d[0] || fread(m.t, sizeof(*m.t), 3*d[1], fp) != 3*d[1] || fclose(fp)) abort();
    for (int i=0; i<3*m.f; ++i) if (m.t[i]>=d[0]) abort();
    return m;
}

/* Overallocated row stripes are bounded by the number of incident triangle corners. */
static void entry(Lap l, int i, int j, double v) {
    int start=l.row[i], end=start+l.len[i], k=start;
    while (k<end && l.col[k]<j) ++k;
    if (k<end && l.col[k]==j) { l.val[k]+=v; return; }
    if (end>=l.row[i+1]) abort();
    memmove(l.col+k+1,l.col+k,(size_t)(end-k)*sizeof(int));
    memmove(l.val+k+1,l.val+k,(size_t)(end-k)*sizeof(double));
    l.col[k]=j; l.val[k]=v; ++l.len[i];
}

static Lap assemble(Mesh m) {
    Lap l={.n=m.n,.row=mem((size_t)m.n+1,sizeof(int)),.len=mem(m.n,sizeof(int)),.mass=lane(m.n),.angle=lane(m.n)};
    for (int h=0; h<3*m.f; ++h) l.row[m.t[h]+1]+=2;
    for (int i=0; i<m.n; ++i) l.row[i+1]+=l.row[i]+1;
    l.col=mem(l.row[m.n],sizeof(int)); l.val=lane(l.row[m.n]);
    double length=0;
    for (int i=0; i<3*m.f; i+=3) {
        int ids[]={m.t[i],m.t[i+1],m.t[i+2]};
        Vec a=m.p[ids[0]], b=m.p[ids[1]], c=m.p[ids[2]];
        Vec u=sub(b,a), v=sub(c,a), w=sub(c,b);
        double area=norm(cross(u,v)), d[]={dot(u,v),-dot(u,w),dot(v,w)};
        double ss[]={dot(w,w),dot(v,v),dot(u,u)}, q[]={d[0]/area,d[1]/area,d[2]/area};
        length+=sqrt(ss[2])+sqrt(ss[0])+sqrt(ss[1]);
        for (int k=0; k<3; ++k) {
            int j=(k+1)%3, h=(k+2)%3, ii=ids[k];
            l.mass[ii]+=d[k]<0 ? area*.25 : (d[j]<0||d[h]<0) ? area*.125 : (ss[j]*.125)*q[j]+(ss[h]*.125)*q[h];
            l.angle[ii]+=atan2(area,d[k]);
            entry(l,ii,ii,.5*(q[j]+q[h])); entry(l,ids[j],ids[h],-.5*q[k]); entry(l,ids[h],ids[j],-.5*q[k]);
        }
    }
    length/=3*m.f; l.time=length*length;
    return l;
}

static void clear(Lap l) { free(l.row); free(l.len); free(l.col); free(l.val); free(l.mass); free(l.angle); }

static Geometry curvature(Mesh m) {
    Lap l=assemble(m); Geometry g={l,lane(m.n),lane(m.n),lane(m.n)};
    for (int i=0;i<m.n;++i) {
        Vec z={0};
        for(int k=l.row[i]; k<l.row[i]+l.len[i]; ++k) z=plus(z,mul(sub(m.p[l.col[k]],m.p[i]),l.val[k]));
        double h=norm(z)/(2*l.mass[i]), delta=h*h-(tau-l.angle[i])/l.mass[i], root=sqrt(fmax(0,delta));
        g.h[i]=h; g.k1[i]=h+root; g.k2[i]=h-root;
    }
    return g;
}

static double inner(const double *a, const double *b, int n) {
    double v=0; for(int i=0;i<n;++i) v+=a[i]*b[i]; return v;
}
static void apply(Lap l, const double *x, double *out, double alpha, double beta, int pin) {
    for (int i=0;i<l.n;++i) {
        if (i==pin) { out[i]=x[i]; continue; }
        double y=0;
        for (int k=l.row[i]; k<l.row[i]+l.len[i]; ++k) {
            int j=l.col[k]; if (j==pin) continue;
            double a=alpha*l.val[k]; if (i==j) a+=beta*l.mass[i]; y+=a*x[j];
        }
        out[i]=y;
    }
}
static void solve(Lap l, double *x, const double *b, double alpha, double beta, int pin) {
    int n=l.n; double *p=lane(n), *r=lane(n), *q=lane(n), *di=lane(n);
    apply(l,x,q,alpha,beta,pin);
    double rz=0, threshold=1e-26*inner(b,b,n);
    for (int i=0;i<n;++i) {
        double v=0;
        for (int k=l.row[i]; k<l.row[i]+l.len[i]; ++k) if (l.col[k]==i) v=l.val[k];
        di[i]=i==pin ? 1 : 1/(alpha*v+beta*l.mass[i]);
        r[i]=b[i]-q[i]; p[i]=r[i]*di[i]; rz+=r[i]*p[i];
    }
    for (int it=0; inner(r,r,n)>threshold; ++it) {
        if (it==10000) abort();
        apply(l,p,q,alpha,beta,pin);
        double s=rz/inner(p,q,n), next=0;
        for (int i=0;i<n;++i) { x[i]+=s*p[i]; r[i]-=s*q[i]; next+=r[i]*(di[i]*r[i]); }
        double z=next/rz; rz=next;
        for (int i=0;i<n;++i) p[i]=di[i]*r[i]+z*p[i];
    }
    free(p); free(r); free(q); free(di);
}

static double *heat(Mesh m) {
    Lap l=assemble(m); double *u=lane(m.n), *b=lane(m.n), *d=lane(m.n);
    b[0]=1; solve(l,u,b,l.time,1,-1); b[0]=0;
    for(int k=0;k<3*m.f;k+=3) {
        int i=m.t[k], j=m.t[k+1], h=m.t[k+2];
        Vec a=sub(m.p[j],m.p[i]), c=sub(m.p[h],m.p[i]), n=cross(a,c); n=mul(n,1/norm(n));
        Vec g=cross(c,n), q=cross(n,a), v=plus(mul(g,u[j]-u[i]),mul(q,u[h]-u[i]));
        double mag=norm(v); if (mag==0) continue;
        v=mul(v,-1/mag); double y=.5*dot(g,v), z=.5*dot(q,v);
        b[i]-=y+z; b[j]+=y; b[h]+=z;
    }
    b[0]=0; solve(l,d,b,1,0,0);
    for(int i=0;i<m.n;++i) d[i]=fmax(0,d[i]);
    free(b); free(u); clear(l); return d;
}

static Vec *flow(Mesh m) {
    double *b=lane(m.n), *x=lane(m.n); Vec *p=mem(m.n,sizeof(Vec));
    memcpy(p,m.p,(size_t)m.n*sizeof(Vec)); m.p=p;
    for(int it=0;it<5;++it) {
        Lap l=assemble(m);
        for(int ax=0;ax<3;++ax) {
            for(int i=0;i<m.n;++i) { x[i]=ax==0?p[i].x:ax==1?p[i].y:p[i].z; b[i]=l.mass[i]*x[i]; }
            solve(l,x,b,.0007,1,-1);
            for(int i=0;i<m.n;++i) { if(ax==0)p[i].x=x[i]; else if(ax==1)p[i].y=x[i]; else p[i].z=x[i]; }
        }
        clear(l);
    }
    free(x); free(b); return p;
}

static int64_t tick(void) { struct timespec t; if(clock_gettime(CLOCK_MONOTONIC,&t))abort(); return (int64_t)t.tv_sec*1000000000+t.tv_nsec; }
static long long quant(double x, double scale) { return llround(x*scale); }
static void run(Mesh large, Mesh small, int report) {
    int64_t a=tick(); Geometry g=curvature(large); int64_t b=tick(); double *d=heat(small); int64_t c=tick(); Vec *p=flow(small); int64_t e=tick();
    double mass=0, trace=0, k=0, h=0, k1=0, k2=0, dist=0, xyz=0;
    for (int i=0;i<large.n;++i) {
        int w=1+i%17; mass+=g.l.mass[i]; k+=tau-g.l.angle[i]; h+=w*g.h[i]; k1+=w*g.k1[i]; k2+=w*g.k2[i];
        for (int j=g.l.row[i];j<g.l.row[i]+g.l.len[i];++j) if(g.l.col[j]==i) trace+=g.l.val[j];
    }
    for (int i=0;i<small.n;++i) { dist+=(1+i%17)*d[i]; xyz+=(1+(3*i)%17)*fabs(p[i].x); xyz+=(1+(3*i+1)%17)*fabs(p[i].y); xyz+=(1+(3*i+2)%17)*fabs(p[i].z); }
    if (report) printf("%lld %lld %lld %lld:%lld:%lld:%lld:%lld:%lld %lld %lld\n",(long long)(b-a),(long long)(c-b),(long long)(e-c),
        quant(mass,1e8),quant(trace,1e5),quant(k,1e8),quant(h,1e4),quant(k1,1e4),quant(k2,1e4),quant(dist,1e5),quant(xyz,1e5));
    clear(g.l); free(g.h); free(g.k1); free(g.k2); free(d); free(p);
}
int main(int argc,char **argv) {
    if (argc!=3) return 2;
    Mesh a=load(argv[1]), b=load(argv[2]); run(a,b,0); run(a,b,1);
    free(a.t); free(a.p); free(b.t); free(b.p); return 0;
}
