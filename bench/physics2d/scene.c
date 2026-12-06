/* Portable comparison kernel for the lane fixture in scene.aln, not a general-purpose engine. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>

enum { N = 500, LANES = 124, STEPS = 500 };
typedef struct { double x, y, a, vx, vy, w, hx, hy; int movable; } Body;
typedef struct { double x0, x1, y0, y1; int id; } Bound;
static const double dt = 1.0 / 60.0;

static void scene(Body *b) {
    b[0] = (Body){.x=992, .y=-.5, .hx=1000, .hy=.5};
    b[1] = (Body){.x=992, .y=900.5, .hx=1000, .hy=.5};
    b[2] = (Body){.x=-8.5, .y=450, .hx=.5, .hy=450};
    b[3] = (Body){.x=1992.5, .y=450, .hx=.5, .hy=450};
    for (int i=0; i<LANES; ++i) {
        const int j=4+4*i;
        const double x=8+16*i;
        b[j] = (Body){.x=x, .y=.5+.3*(i%7), .hx=.5, .hy=.5, .movable=1};
        b[j+1] = (Body){.x=x+3, .y=400, .w=.5+.125*(i%9), .hx=.7, .hy=.45, .movable=1};
        b[j+2] = (Body){.x=x+6, .y=90, .hx=.5, .hy=.5};
        b[j+3] = (Body){.x=x+6, .y=80, .hx=.5, .hy=.5, .movable=1};
    }
}

static int compare(const void *va, const void *vb) {
    const Bound *a=va, *b=vb;
    return a->x0 < b->x0 ? -1 : a->x0 > b->x0 ? 1 : a->id-b->id;
}

/* Sweep-and-prune over AABBs. Contacts outside the fixture's disk-floor path are errors. */
static int broadphase(const Body *b, int *ids) {
    Bound bounds[N];
    for (int i=0; i<N; ++i) {
        const Body p=b[i];
        double x=p.hx, y=p.hy;
        if (p.w != 0.0) {
            double c=fabs(cos(p.a)), s=fabs(sin(p.a));
            x=c*p.hx+s*p.hy; y=s*p.hx+c*p.hy;
        }
        bounds[i]=(Bound){p.x-x, p.x+x, p.y-y, p.y+y, i};
    }
    qsort(bounds,N,sizeof(*bounds),compare);
    int n=0;
    for (int i=0; i<N; ++i) for (int j=i+1; j<N && bounds[j].x0<=bounds[i].x1; ++j) {
        Bound a=bounds[i], c=bounds[j];
        if (a.y0>c.y1 || c.y0>a.y1 || (!b[a.id].movable && !b[c.id].movable)) continue;
        int other=a.id==0 ? c.id : c.id==0 ? a.id : -1;
        if (other<4 || (other-4)%4!=0) abort();
        ids[n++]=other;
    }
    return n;
}

/* Center anchors have unit effective mass and no torque arm on the movable body. */
static void joints(Body *b, int position) {
    for (int i=0; i<LANES; ++i) {
        const Body a=b[6+4*i];
        Body *p=&b[7+4*i];
        const double x=p->x-a.x, y=p->y-a.y;
        if (i%2==0) {
            const double d=sqrt(x*x+y*y), nx=x/d, ny=y/d;
            const double e=position ? .5*(d-10) : nx*p->vx+ny*p->vy;
            if (position) { p->x-=nx*e; p->y-=ny*e; }
            else { p->vx-=nx*e; p->vy-=ny*e; }
        } else if (position) { p->x-=.5*x; p->y-=.5*(y+10); }
        else { p->vx=0; p->vy=0; }
    }
}

static void step(Body *b, double *cache) {
    int ids[N];
    double impulses[N]={0};
    for (int i=0; i<N; ++i) if (b[i].movable) b[i].vy+=-10*dt;
    const int n=broadphase(b,ids);
    for (int j=0; j<n; ++j) { const int i=ids[j]; impulses[i]=cache[i]; b[i].vy+=impulses[i]; }
    for (int k=0; k<8; ++k) {
        for (int j=0; j<n; ++j) {
            const int i=ids[j]; const double old=impulses[i];
            impulses[i]=fmax(0.0,old-b[i].vy); b[i].vy+=impulses[i]-old;
        }
        joints(b,0);
    }
    for (int i=0; i<N; ++i) {
        b[i].x+=b[i].vx*dt; b[i].y+=b[i].vy*dt; b[i].a+=b[i].w*dt;
        cache[i]=impulses[i];
    }
    for (int k=0; k<4; ++k) {
        for (int j=0; j<n; ++j) {
            Body *p=&b[ids[j]];
            p->y+=fmin(.2,fmax(0.0,-.35*((p->y-.5)+.002)));
        }
        joints(b,1);
    }
}

static uint32_t fold(uint32_t h, double v) {
    return h*UINT32_C(65599)+(uint32_t)(int64_t)(v*1000000+(v<0 ? -.5 : .5));
}

int main(void) {
    Body b[N]; double cache[N]={0};
    scene(b);
    for (int i=0; i<STEPS; ++i) step(b,cache);
    uint32_t h=0;
    for (int i=0; i<N; ++i) {
        Body p=b[i];
        h=fold(fold(fold(fold(fold(fold(h,p.x),p.y),p.a),p.vx),p.vy),p.w);
    }
    printf("CHECKSUM=%" PRIu32 " BODY_COUNT=%d STEPS=%d\n",h,N,STEPS);
    return 0;
}
