/* Dense row-major two-phase primal and warm dual simplex benchmark arm. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define EPS 1e-12
#define MAX_W 100
#define MAX_H 256
#define MAX_JOBS 4096

typedef struct { int h, w; double *d; int *basic, *free; } Dict;
typedef struct { int col, sign; double cap; } Face;
typedef struct Path { Face f; const struct Path *prev; } Path;
typedef struct { Dict *dict; Path path; } State;
typedef struct { double lb; int ticket; const State *parent; Face face; } Job;
typedef struct { int h, w, k; double *a, *b, *c; } Model;
typedef struct { long objective; int nodes; } Answer;

static void require(int ok, const char *why) {
    if (!ok) { fprintf(stderr, "%s\n", why); exit(1); }
}

static void *allocate(size_t n, size_t size) {
    void *p = calloc(n, size);
    require(p != NULL, "allocation failed");
    return p;
}

static double *row(const Dict *d, int i) {
    return d->d + (size_t)i * (d->w + 2);
}

static Dict *dictionary(int h, int w) {
    Dict *d = allocate(1, sizeof *d);
    *d = (Dict){h, w, allocate((size_t)(h+2)*(w+2), sizeof(double)),
        allocate(h, sizeof(int)), allocate(w+1, sizeof(int))};
    return d;
}

static void release(Dict *d) {
    if (d) { free(d->d); free(d->basic); free(d->free); free(d); }
}

static void pivot(Dict *d, int r, int s) {
    int w = d->w + 2;
    double *src = row(d, r), z = src[s];
    for (int i = 0; i < d->h+2; ++i) {
        if (i == r) continue;
        double *dst = row(d, i);
        if (dst[s] == 0.0) continue;
        double f = dst[s]/z;
        for (int j = 0; j < w; ++j) if (j != s) dst[j] -= f*src[j];
        dst[s] = -f;
    }
    src[s] = 1.0;
    for (int j = 0; j < w; ++j) src[j] /= z;
    int i = d->basic[r]; d->basic[r] = d->free[s]; d->free[s] = i;
}

static int precedes(const int *labels, int i, int j) {
    return j < 0 || labels[i] < labels[j];
}

static void primal(Dict *d, int obj, int left) {
    int h = d->h, w = d->w, rhs = w+1;
    for (; left >= 0; --left) {
        int s = -1;
        for (int j = 0; j <= w; ++j)
            if (d->free[j] >= 0 && row(d,obj)[j] < -EPS && precedes(d->free,j,s)) s = j;
        if (s < 0) return;
        require(left != 0, "primal pivot budget");
        int r = -1;
        double theta = INFINITY, pick = 0.0, dust = 1.0;
        for (int i = 0; i < h; ++i) dust = fmax(dust, fabs(row(d,i)[s]));
        dust *= EPS;
        for (int i = 0; i < h; ++i) if (row(d,i)[s] > dust)
            theta = fmin(theta, fmax(0.0,row(d,i)[rhs]+EPS)/row(d,i)[s]);
        for (int i = 0; i < h; ++i) {
            double z = row(d,i)[s];
            if (z <= dust) continue;
            double q = fmax(0.0,row(d,i)[rhs])/z;
            if (left & 63) {
                if (q <= theta && (z > pick || (z == pick && precedes(d->basic,i,r)))) { r=i; pick=z; }
            } else if (r < 0 || q < pick || (q == pick && precedes(d->basic,i,r))) { r=i; pick=q; }
        }
        require(r >= 0, "unexpected primal ray");
        pivot(d,r,s);
    }
}

static int dual(Dict *d) {
    int h = d->h, w = d->w;
    for (int left=10000; left >= 0; --left) {
        int r=-1,s=-1;
        for (int i=0;i<h;++i) if (row(d,i)[w+1] < -EPS && precedes(d->basic,i,r)) r=i;
        if (r < 0) return 1;
        double q0=0.0, dust=1.0;
        for (int j=0;j<=w;++j) if (d->free[j]>=0) dust=fmax(dust,fabs(row(d,r)[j]));
        dust*=EPS;
        for (int j=0;j<=w;++j) if (d->free[j]>=0 && row(d,r)[j] < -dust) {
            double q=fmax(0.0,row(d,h)[j])/-row(d,r)[j];
            if (s<0 || q<q0 || (q==q0 && precedes(d->free,j,s))) { s=j; q0=q; }
        }
        if (s<0 || left==0) return 0;
        pivot(d,r,s);
    }
    return 0;
}

static Dict *cold(const Model *m, const Path *path) {
    int w=m->w, h=m->h;
    for (const Path *p=path;p;p=p->prev) ++h;
    require(h <= MAX_H, "row limit");
    Dict *d=dictionary(h,w);
    for(int i=0;i<m->h;++i) {
        memcpy(row(d,i),m->a+(size_t)i*w,w*sizeof(double));
        row(d,i)[w+1]=m->b[i];
    }
    for (const Path *p=path;p;p=p->prev) {
        int i=--h; Face f=p->f;
        row(d,i)[f.col]=f.sign; row(d,i)[w+1]=f.sign*f.cap;
    }
    h=d->h;
    memcpy(row(d,h),m->c,w*sizeof(double)); row(d,h+1)[w]=1.0;
    int r=0;
    for(int i=0;i<h;++i) {
        d->basic[i]=w+i; row(d,i)[w]=-1.0;
        if(row(d,i)[w+1]<row(d,r)[w+1]) r=i;
    }
    for(int j=0;j<w;++j) d->free[j]=j;
    d->free[w]=-1;
    if(row(d,r)[w+1] < 0.0) {
        pivot(d,r,w); primal(d,h+1,9999);
        if (row(d,h+1)[w+1] < -EPS) { release(d); return NULL; }
        for (int i=0;i<h;++i) if (d->basic[i]==-1) {
            int s=-1; double v=0.0;
            for (int j=0;j<=w;++j) if (d->free[j]>=0 && fabs(row(d,i)[j])>v) { s=j; v=fabs(row(d,i)[j]); }
            if(s>=0) { row(d,i)[w+1]=0.0; pivot(d,i,s); }
        }
    }
    primal(d,h,10000);
    return d;
}

static Dict *append(const Dict *old, Face f) {
    int h=old->h,w=old->w;
    for(int i=0;i<h;++i) if(old->basic[i]==-1) return NULL;
    Dict *d=dictionary(h+1,w);
    memcpy(d->d,old->d,(size_t)h*(w+2)*sizeof(double));
    memcpy(row(d,h+1),row(old,h),(w+2)*sizeof(double));
    memcpy(d->basic,old->basic,h*sizeof(int)); memcpy(d->free,old->free,(w+1)*sizeof(int));
    d->basic[h]=w+h; row(d,h)[w+1]=f.sign*f.cap;
    for(int j=0;j<=w;++j) if(d->free[j]==f.col) row(d,h)[j]=f.sign;
    for(int i=0;i<h;++i) if(d->basic[i]==f.col)
        for(int j=0;j<=w+1;++j) if(j==w+1 || d->free[j]>=0) row(d,h)[j]-=f.sign*row(old,i)[j];
    if(dual(d)) return d;
    release(d); return NULL;
}

static int earlier(Job a, Job b) {
    return a.lb < b.lb || (a.lb == b.lb && a.ticket < b.ticket);
}

static void push(Job *q, int *n, Job j) {
    require(*n < MAX_JOBS, "frontier limit");
    int i=(*n)++;
    for (;i>0 && earlier(j,q[(i-1)/2]);i=(i-1)/2) q[i]=q[(i-1)/2];
    q[i]=j;
}

static Job pop(Job *q,int *n) {
    Job j=q[0], end=q[--*n]; int i=0;
    for (int k=1;k<*n;k=2*i+1) {
        if(k+1<*n && earlier(q[k+1],q[k])) ++k;
        if(!earlier(q[k],end)) break;
        q[i]=q[k]; i=k;
    }
    q[i]=end; return j;
}

static double dot(const double *a,const double *b,int w) {
    double z=0.0;
    for(int j=0;j<w;++j) z+=a[j]*b[j];
    return z;
}

static Answer solve(const Model *m) {
    Job *q=allocate(MAX_JOBS,sizeof *q);
    State *states=allocate(MAX_JOBS,sizeof *states);
    int count=0,nodes=0,ticket=1;
    double best=INFINITY;
    push(q,&count,(Job){-INFINITY,0,NULL,{0,0,0}});
    while(count) {
        Job j=pop(q,&count);
        if(best-j.lb <= 1e-9*fmax(1.0,fabs(best)) && isfinite(best)) continue;
        require(nodes < MAX_JOBS,"node limit");
        State *s=&states[nodes++];
        s->path=(Path){j.face,j.parent && j.parent->path.f.sign ? &j.parent->path : NULL};
        Dict *d=j.parent ? append(j.parent->dict,j.face) : NULL;
        if(!d) d=cold(m,j.parent ? &s->path : NULL);
        s->dict=d;
        if(!d) continue;
        double x[MAX_W]={0}, z[MAX_W]={0}; int kind=-1; double fraction=0.0;
        for(int i=0;i<d->h;++i) if(d->basic[i]>=0 && d->basic[i]<m->w)
            x[d->basic[i]]=fmax(0.0,row(d,i)[m->w+1]);
        for(int k=0;k<m->w;++k) {
            z[k]=k<m->k ? floor(x[k]+0.5) : x[k];
            if(k<m->k) {
                double t=fmin(x[k]-floor(x[k]),ceil(x[k])-x[k]);
                if(t>fraction) { fraction=t; kind=k; }
            }
        }
        int ok=1;
        for(int i=0;i<m->h && ok;++i) ok=dot(m->a+(size_t)i*m->w,z,m->w)<=m->b[i]+1e-7;
        if(ok) best=fmin(best,dot(m->c,z,m->w));
        double lb=fmax(j.lb,dot(m->c,x,m->w));
        if(isfinite(best) && best-lb<=1e-9*fmax(1.0,fabs(best))) continue;
        require(kind>=0,"invalid integral candidate");
        double f=floor(x[kind]);
        Face a={kind,1,f},b={kind,-1,f+1.0};
        if(x[kind]-f>0.5) { Face t=a; a=b; b=t; }
        push(q,&count,(Job){lb,ticket++,s,a}); push(q,&count,(Job){lb,ticket++,s,b});
    }
    for(int i=0;i<nodes;++i) release(states[i].dict);
    free(states); free(q);
    require(isfinite(best) && fabs(best-round(best))<=1e-9,"nonintegral or absent objective");
    return (Answer){lround(best),nodes};
}

static Model load(const char *name) {
    FILE *f=fopen(name,"r"); require(f!=NULL,"fixture open failed");
    Model m={0}; int h;
    require(fscanf(f," ( %d%d%d",&h,&m.w,&m.k)==3,"fixture header");
    require(h>0 && h<=MAX_H && m.w>0 && m.w<=MAX_W && m.k>0 && m.k<=m.w && h+m.w<=MAX_H,"fixture size");
    m.h=h+m.w;
    m.a=allocate((size_t)m.h*m.w,sizeof(double)); m.b=allocate(m.h,sizeof(double)); m.c=allocate(m.w,sizeof(double));
    for(int i=0;i<m.w;++i) require(fscanf(f,"%lf",&m.c[i])==1,"cost vector");
    for(int i=0;i<h;++i) require(fscanf(f,"%lf",&m.b[i])==1,"RHS vector");
    for(int i=0;i<h*m.w;++i) require(fscanf(f,"%lf",&m.a[i])==1,"matrix vector");
    for(int j=0;j<m.w;++j) { m.a[(size_t)(h+j)*m.w+j]=1.0; m.b[h+j]=1.0; }
    fclose(f); return m;
}

static double now(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return 1000.0*t.tv_sec+1e-6*t.tv_nsec;
}

int main(int argc,char **argv) {
    require(argc==3,"usage: baseline fixture repetitions");
    int reps=atoi(argv[2]); require(reps>0 && reps<=10000,"repetitions");
    Model m=load(argv[1]); Answer a={0};
    Answer warm={0};
    for(int i=0;i<12;++i) warm=solve(&m);
    double start=now();
    for(int i=0;i<reps;++i) {
        a=solve(&m);
        require(a.objective==warm.objective && a.nodes==warm.nodes,"unstable solve");
    }
    printf("%.6f %ld:%d\n",(now()-start)/reps,a.objective,a.nodes);
    free(m.a); free(m.b); free(m.c);
    return 0;
}
