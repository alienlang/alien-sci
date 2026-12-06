/* Independent scalar C11 baseline: equivalent tight octree and order-10 FMM. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { NB = 16384, NF = 8192, NY = 128, P = 11, SIDE = 32, NEAR = 4 };
static const double eps2 = 0.02 * 0.02;
static void *alloc(size_t n, size_t s) {
    void *p = calloc(n, s); if (!p) abort(); return p;
}
static int low(int x, int y) { return x < y ? x : y; }
static int high(int x, int y) { return x > y ? x : y; }
static double sq(double x) { return x * x; }
static uint64_t ns(void) {
    struct timespec t; if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return (uint64_t)t.tv_sec * 1000000000 + (uint64_t)t.tv_nsec;
}
static uint32_t digest(const double *v, int n, double scale) {
    uint32_t h = 2166136261u;
    for (int i = 0; i < n; i++) {
        assert(isfinite(v[i]));
        h = (h ^ (uint32_t)(int64_t)(v[i] * scale)) * 16777619u;
    }
    return h;
}
static void add_gravity(double x, double y, double z, double m, double *a) {
    double s = (sq(x) + sq(y)) + sq(z) + eps2, u = m / sqrt(s), k = u / s;
    a[0] += x * k; a[1] += y * k; a[2] += z * k; a[3] -= u;
}
typedef struct { int lo, hi, skip; double c[3], mass, r2; } Node;
static int partition(const double *p, int *ids, int lo, int hi, int d, double m) {
    while (lo < hi) {
        int j = ids[lo];
        if (p[3*j + d] <= m) lo++;
        else { hi--; ids[lo] = ids[hi]; ids[hi] = j; }
    }
    return lo;
}
static void octree(const double *p, const double *m, int *ids, Node *tree, int *used,
                   int lo, int hi, int depth) {
    Node *o = tree + (*used)++;
    double a[3] = {INFINITY, INFINITY, INFINITY}, b[3] = {-INFINITY, -INFINITY, -INFINITY}, mid[3];
    for (int i = lo; i < hi; i++) {
        const double *v = p + 3*ids[i];
        for (int d = 0; d < 3; d++) { a[d] = fmin(a[d], v[d]); b[d] = fmax(b[d], v[d]); }
    }
    for (int d = 0; d < 3; d++) {
        mid[d] = a[d] + 0.5 * (b[d] - a[d]);
        if (mid[d] >= b[d]) mid[d] = a[d];
    }
    int leaf = !depth || hi - lo <= 8 || (a[0] == b[0] && a[1] == b[1] && a[2] == b[2]);
    if (!leaf) {
        int cut[3] = {lo, partition(p, ids, lo, hi, 0, mid[0]), hi};
        for (int i = 0; i < 2; i++) {
            int y[3] = {cut[i], partition(p, ids, cut[i], cut[i+1], 1, mid[1]), cut[i+1]};
            for (int j = 0; j < 2; j++) {
                int z = partition(p, ids, y[j], y[j+1], 2, mid[2]);
                if (y[j] < z) octree(p, m, ids, tree, used, y[j], z, depth-1);
                if (z < y[j+1]) octree(p, m, ids, tree, used, z, y[j+1], depth-1);
            }
        }
    }
    o->lo = lo; o->hi = hi; o->skip = leaf ? -*used : *used;
    for (int i = lo; i < hi; i++) {
        const double *v = p + 3*ids[i]; double w = m[ids[i]];
        o->mass += w;
        for (int d = 0; d < 3; d++) o->c[d] += w*v[d];
    }
    double radius[3];
    for (int d = 0; d < 3; d++) {
        o->c[d] /= o->mass;
        radius[d] = fmax(o->c[d] - a[d], b[d] - o->c[d]);
    }
    o->r2 = (sq(radius[0]) + sq(radius[1])) + sq(radius[2]);
}
static double *barnes_hut(const double *p, const double *m) {
    Node *tree = alloc(2*NB, sizeof(*tree));
    int *ids = alloc(NB, sizeof(*ids)), used = 0;
    double *out = alloc(4*NB, sizeof(*out));
    for (int j = 0; j < NB; j++) ids[j] = j;
    octree(p, m, ids, tree, &used, 0, NB, 32);
    for (int i = 0; i < NB; i++) {
        const double *v = p + 3*i; double *a = out + 4*i;
        for (int j = 0; j < used;) {
            const Node *o = tree + j;
            if (o->skip < 0) {
                for (int k = o->lo; k < o->hi; k++) {
                    int h = ids[k]; if (h == i) continue;
                    const double *w = p + 3*h;
                    add_gravity(w[0]-v[0], w[1]-v[1], w[2]-v[2], m[h], a);
                }
                j = -o->skip;
            } else {
                double x = o->c[0]-v[0], y = o->c[1]-v[1], z = o->c[2]-v[2];
                double s = (sq(x)+sq(y))+sq(z);
                if (s > o->r2 && 4.0*o->r2 < 0.25*s) {
                    add_gravity(x,y,z,o->mass,a); j = o->skip;
                } else j++;
            }
        }
    }
    free(tree); free(ids); return out;
}

typedef double complex Cx;
typedef struct { Cx m[P], l[P]; int occupied; } Box;
static double choose(int n, int k) {
    double a = 1; for (int j = 1; j <= k; j++) a = a * (n-k+j) / j; return a;
}
/* p includes the constant coefficient. Precompute the three translation operators. */
static void matrix(Cx *a, int mode, Cx shift, double logd) {
    Cx powers[2*P-1]; powers[0] = 1;
    for (int j = 1; j < 2*P-1; j++) powers[j] = powers[j-1] * shift;
    for (int k = 0; k < P; k++) for (int j = 0; j < P; j++) {
        Cx z = 0;
        if (mode == 0 && j <= k) z = (choose(k,j)/(1<<j))*powers[k-j];
        if (mode == 1 && j >= k) z = (choose(j,k)/(1<<k))*powers[j-k];
        if (mode == 2) {
            if (!k && !j) z = logd;
            else z = ((k%2 ? 1.0 : -1.0) * (j ? choose(j+k-1,k)/j : 1.0/k)) * powers[j+k];
        }
        a[k*P+j] = z;
    }
}
static void translate(Cx *out, const Cx *a, const Cx *src) {
    for (int k = 0; k < P; k++) {
        Cx c = 0; for (int j = 0; j < P; j++) c += a[k*P+j]*src[j];
        out[k] += c;
    }
}
static int cell(double x) { return low((int)x, SIDE-1); }
static void upward(Box **levels, Cx up[4][P*P]) {
    for (int depth = 4, s = SIDE/2; s; s /= 2, depth--) {
        Box *cur = levels[depth], *child = levels[depth+1];
        for (int y = 0; y < s; y++) for (int x = 0; x < s; x++) {
            Box *b = cur + y*s+x;
            for (int k = 0; k < 4; k++) {
                const Box *c = child + (2*y+k/2)*2*s+2*x+k%2;
                if (c->occupied) { b->occupied = 1; translate(b->m, up[k], c->m); }
            }
        }
    }
}
static void downward(Box **levels, Cx down[4][P*P], Cx (*kern)[P*P], double width) {
    for (int depth = 3, s = 8; s <= SIDE; s *= 2, depth++) {
        Box *cur = levels[depth]; const Box *prev = levels[depth-1];
        double logh = log(width/s);
        for (int y = 0; y < s; y++) for (int x = 0; x < s; x++) {
            Box *b = cur + y*s+x; if (!b->occupied) continue;
            int px = x/2, py = y/2;
            if (s > 8) translate(b->l, down[(x%2)+2*(y%2)], prev[py*(s/2)+px].l);
            for (int j = high(0,2*(py-NEAR)); j < low(s,2*(py+NEAR+1)); j++)
                for (int i = high(0,2*(px-NEAR)); i < low(s,2*(px+NEAR+1)); i++) {
                    const Box *a = cur + j*s+i; int dx = x-i, dy = y-j;
                    if (!a->occupied || (abs(dx) <= NEAR && abs(dy) <= NEAR)) continue;
                    translate(b->l, kern[(dy+9)*19+dx+9], a->m);
                    b->l[0] += creal(a->m[0])*logh;
                }
        }
    }
}
static double *multipole(const double *xy, const double *q) {
    Box *levels[6];
    for (int d = 0; d < 6; d++) levels[d] = alloc(1u<<(2*d), sizeof(Box));
    double *out = alloc(3*NF, sizeof(*out));
    Cx (*kern)[P*P] = alloc(361, sizeof(*kern));
    Cx up[4][P*P], down[4][P*P];
    int heads[SIDE*SIDE], next[NF];
    for (int j = 0; j < SIDE*SIDE; j++) heads[j] = -1;
    double x0 = INFINITY, y0 = INFINITY, x1 = -INFINITY, y1 = -INFINITY;
    for (int j = 0; j < NF; j++) {
        x0 = fmin(x0,xy[2*j]); y0 = fmin(y0,xy[2*j+1]);
        x1 = fmax(x1,xy[2*j]); y1 = fmax(y1,xy[2*j+1]);
    }
    double width = fmax(x1-x0,y1-y0), scale = SIDE/width;
    for (int i = NF-1; i >= 0; i--) {
        int x = cell((xy[2*i]-x0)*scale), y = cell((xy[2*i+1]-y0)*scale), j = y*SIDE+x;
        next[i] = heads[j]; heads[j] = i;
    }
    Box *leaf = levels[5];
    for (int j = 0; j < SIDE*SIDE; j++) for (int i = heads[j]; i >= 0; i = next[i]) {
        Cx z = ((xy[2*i]-x0)*scale-(j%SIDE+0.5)) + I*((xy[2*i+1]-y0)*scale-(j/SIDE+0.5));
        Cx a = q[i]; leaf[j].occupied = 1;
        for (int k = 0; k < P; k++, a *= z) leaf[j].m[k] += a;
    }
    for (int k = 0; k < 4; k++) {
        Cx z = (k%2 ? 0.25 : -0.25) + I*(k/2 ? 0.25 : -0.25);
        matrix(up[k], 0, z, 0); matrix(down[k], 1, z, 0);
    }
    for (int y = -9; y <= 9; y++) for (int x = -9; x <= 9; x++) {
        if (abs(x) <= NEAR && abs(y) <= NEAR) continue;
        double s = x*x+y*y;
        matrix(kern[(y+9)*19+x+9], 2, x/s - I*(y/s), 0.5*log(s));
    }
    upward(levels, up); downward(levels, down, kern, width);
    for (int id = 0; id < NF; id++) {
        double tx = xy[2*id], ty = xy[2*id+1], u=(tx-x0)*scale, v=(ty-y0)*scale;
        int x=cell(u), y=cell(v); Cx z=(u-(x+0.5))+I*(v-(y+0.5)), val=0, diff=0;
        const Cx *a=leaf[y*SIDE+x].l;
        for (int k=P-1;k>=0;k--) { diff=val+z*diff; val=a[k]+z*val; }
        double ex=creal(diff)*scale, ey=-cimag(diff)*scale, pot=creal(val);
        for (int j=high(0,y-NEAR);j<low(SIDE,y+NEAR+1);j++)
            for (int i=high(0,x-NEAR);i<low(SIDE,x+NEAR+1);i++)
                for (int h=heads[j*SIDE+i];h>=0;h=next[h]) if (h!=id) {
                    double dx=tx-xy[2*h],dy=ty-xy[2*h+1],s=sq(dx)+sq(dy),k=q[h]/s;
                    ex+=dx*k; ey+=dy*k; pot+=q[h]*(0.5*log(s));
                }
        out[3*id]=ex; out[3*id+1]=ey; out[3*id+2]=-pot;
    }
    for (int i=0;i<6;i++) free(levels[i]);
    free(kern); return out;
}

static void direct(const double *p, const double *m, double *g) {
    for (int i=0;i<NY;i++) {
        double a[4]={0}; const double *x=p+3*i;
        for (int j=0;j<NY;j++) if (j!=i) {
            const double *y=p+3*j;
            add_gravity(y[0]-x[0],y[1]-x[1],y[2]-x[2],m[j],a);
        }
        for (int k=0;k<3;k++) g[3*i+k]=a[k];
    }
}
static void yoshida(double *p, double *v, const double *m) {
    double g[3*NY], h1=1.3512071919596578*0.001, h0=-1.7024143839193153*0.001;
    double o=0.5*h1, in=0.5*(h1+h0); direct(p,m,g);
    for (int i=0;i<500;i++) {
        double kick[]={o,in,in}, drift[]={h1,h0,h1};
        for (int j=0;j<3;j++) {
            for (int k=0;k<3*NY;k++) { v[k]+=kick[j]*g[k]; p[k]+=drift[j]*v[k]; }
            direct(p,m,g);
        }
        for (int k=0;k<3*NY;k++) v[k]+=o*g[k];
    }
}
static double energy(const double *p, const double *v, const double *m) {
    double a=0,b=0;
    for(int i=0;i<NY;i++) {
        a+=0.5*m[i]*((sq(v[3*i])+sq(v[3*i+1]))+sq(v[3*i+2]));
        for(int j=i+1;j<NY;j++) {
            double x=p[3*j]-p[3*i],y=p[3*j+1]-p[3*i+1],z=p[3*j+2]-p[3*i+2];
            b-=m[i]*m[j]/sqrt((sq(x)+sq(y))+sq(z)+eps2);
        }
    }
    return a+b;
}
int main(int argc,char **argv) {
    enum { LANES=4*NB+3*NF+7*NY };
    if(argc!=2) return 2;
    FILE *f=fopen(argv[1],"rb"); if(!f) return 2;
    double *p=alloc(LANES,sizeof(*p));
    if(fread(p,sizeof(*p),LANES,f)!=LANES || fgetc(f)!=EOF) abort();
    fclose(f);
    double *q=p+4*NB+3*NF, *v=q+3*NY, *m=v+3*NY;
    uint64_t t0=ns(); double *a=barnes_hut(p,p+3*NB);
    uint64_t t1=ns(); double *b=multipole(p+4*NB,p+4*NB+2*NF);
    uint64_t t2=ns(); yoshida(q,v,m); uint64_t t3=ns();
    printf("%llu %llu %llu %u %u %lld\n",(unsigned long long)(t1-t0),(unsigned long long)(t2-t1),
           (unsigned long long)(t3-t2),digest(a,4*NB,1e5),digest(b,3*NF,100.0),(long long)(energy(q,v,m)*1e12));
    free(p); free(a); free(b); return 0;
}
