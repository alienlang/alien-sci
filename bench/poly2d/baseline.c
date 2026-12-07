/* Exact orthogonal specialization of the interval, slab and caliper sweeps. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <stdbool.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef int64_t I;
typedef struct { I x, y; } Point;
typedef struct { Point a, b; } Piece;
typedef struct { Point a, b; int dir, group; } Edge;
/* Each vector owns its allocation; embedded rings are moved into their polygon. */
#define VECTOR(Name, T) \
    typedef struct { T *p; size_t n, cap; } Name; \
    static void Name##_push(Name *v, T x) { \
        if (v->n == v->cap) { \
            v->cap = v->cap ? 2 * v->cap : 16; \
            T *p = realloc(v->p, v->cap * sizeof(*p)); \
            assert(p); v->p = p; \
        } \
        v->p[v->n++] = x; \
    }
VECTOR(Ring, Point)
VECTOR(Poly, Ring)
VECTOR(Pieces, Piece)
VECTOR(Edges, Edge)
VECTOR(Lanes, I)

static Point point(I x, I y) { return (Point){x,y}; }
static Point add(Point a, Point b) { return point(a.x+b.x,a.y+b.y); }
static I lane(Point p, int k) { return k ? p.y : p.x; }
static int order(I a, I b) { return (a>b)-(a<b); }
static int cmp(Point a, Point b) { return a.x==b.x ? order(a.y,b.y) : order(a.x,b.x); }
static int cmp_point(const void *a,const void *b) { return cmp(*(const Point *)a,*(const Point *)b); }
static int cmp_lane(const void *a,const void *b) { return order(*(const I *)a,*(const I *)b); }
static int cmp_piece(const void *a,const void *b) {
    const Piece *p=a,*q=b; const int d=cmp(p->a,q->a); return d ? d : cmp(p->b,q->b);
}
static int cmp_edge(const void *a,const void *b) {
    const Edge *p=a,*q=b; const int d=cmp(p->a,q->a); return d ? d : cmp(p->b,q->b);
}
static I cross(Point a, Point b) { return a.x*b.y-a.y*b.x; }
static Point sub(Point a, Point b) { return point(a.x-b.x,a.y-b.y); }
static I turn(Point a,Point b,Point c) { return cross(sub(b,a),sub(c,b)); }
static I dot(Point a,Point b) { return a.x*b.x+a.y*b.y; }
static int heading(Point a,Point b) { return b.x>a.x ? 0 : b.x<a.x ? 2 : b.y<a.y ? 1 : 3; }
static size_t after(size_t k,size_t n) { return k+1==n ? 0 : k+1; }

static Point rotate(Point p,int k) {
    switch (k) { case 0: return p; case 1: return point(-p.y,p.x);
    case 2: return point(-p.x,-p.y); default: return point(p.y,-p.x); }
}
static Ring gear(int n,int seed,I dx,I dy) {
    Ring r={0};
    for (int side=0;side<4;++side) {
        const Point d=point(dx,dy);
        Ring_push(&r,add(d,rotate(point(-80,-80),side)));
        for (int i=0;i<n-(side==3);++i) {
            const I x=-68+18*i,z=x+7+(seed+side+i)%5,y=-83-(seed+side*3+i*5)%13;
            const Point pts[]={point(x,-80),point(x,y),point(z,y),point(z,-80)};
            for (size_t k=0;k<4;++k) Ring_push(&r,add(d,rotate(pts[k],side)));
        }
    }
    return r;
}
static Ring ring_of(const Point *xs,size_t n) {
    Ring r={0}; for (size_t i=0;i<n;++i) Ring_push(&r,xs[i]); return r;
}
static Ring hole(I x,I y,I n) {
    const Point p[]={point(x,y),point(x,y+n),point(x+n,y+n),point(x+n,y)}; return ring_of(p,4);
}
static void drop(Poly p) { for (size_t i=0;i<p.n;++i) free(p.p[i].p); free(p.p); }
static void emit_edges(Poly p,int group,Edges *out) {
    for (size_t k=0;k<p.n;++k) {
        const Ring r=p.p[k];
        for (size_t i=0;i<r.n;++i) {
            const Point a=r.p[i],b=r.p[after(i,r.n)]; const int d=cmp(a,b);
            if (d) Edges_push(out,d<0 ? (Edge){a,b,1,group} : (Edge){b,a,-1,group});
        }
    }
}

static void interior(Edge e,Point p,Ring *s) {
    if (cmp(e.a,p)<0 && cmp(p,e.b)<0) Ring_push(s,p);
}
static void split(Edge e,Edge f,Ring *xs,Ring *ys) {
    const int a=e.a.x==e.b.x,b=f.a.x==f.b.x;
    if (a==b) {
        if (lane(e.a,1-a)==lane(f.a,1-a)) {
            interior(e,f.a,xs); interior(e,f.b,xs); interior(f,e.a,ys); interior(f,e.b,ys);
        }
    } else {
        const Point p=a ? point(e.a.x,f.a.y) : point(f.a.x,e.a.y);
        if (cmp(e.a,p)<=0 && cmp(p,e.b)<=0 && cmp(f.a,p)<=0 && cmp(p,f.b)<=0) {
            interior(e,p,xs); interior(f,p,ys);
        }
    }
}
static Pieces sweep(Edges es) {
    Pieces ps={0};
    if (!es.n) return ps;
    Ring *s=calloc(es.n,sizeof(*s)); size_t *active=malloc(es.n*sizeof(*active));
    assert(s && active);
    size_t live=0;
    for (size_t i=0;i<es.n;++i) {
        const Edge e=es.p[i];
        Ring_push(&s[i],e.a); Ring_push(&s[i],e.b);
        size_t k=0;
        for (size_t a=0;a<live;++a) {
            const size_t j=active[a];
            if (es.p[j].b.x>=e.a.x) { active[k++]=j; split(e,es.p[j],&s[i],&s[j]); }
        }
        active[k]=i; live=k+1;
    }
    for (size_t i=0;i<es.n;++i) {
        const Ring c=s[i]; qsort(c.p,c.n,sizeof(*c.p),cmp_point);
        for (size_t j=1;j<c.n;++j) if (cmp(c.p[j-1],c.p[j])) Pieces_push(&ps,(Piece){c.p[j-1],c.p[j]});
        free(c.p);
    }
    free(s); free(active); return ps;
}
static bool filled(int op,I a,I b) { return op==0 ? a||b : op==1 ? a&&b : a&&!b; }
static Pieces boundary(Pieces ps,Edges es,int op) {
    Pieces bs={0};
    if (ps.n>1) qsort(ps.p,ps.n,sizeof(*ps.p),cmp_piece);
    for (size_t i=0;i<ps.n;++i) {
        if (i && !cmp_piece(&ps.p[i-1],&ps.p[i])) continue;
        const Piece p=ps.p[i]; const int k=p.a.x==p.b.x;
        const I u=lane(p.a,k)+lane(p.b,k),v=lane(p.a,1-k)+lane(p.b,1-k);
        I w[2]={0},j[2]={0};
        for (size_t e=0;e<es.n;++e) {
            const Edge f=es.p[e];
            if (2*lane(f.a,k)<=u && u<2*lane(f.b,k)) {
                const I t=2*lane(f.a,1-k);
                if (t==v) j[f.group]+=f.dir;
                else if ((t<v)!=k) w[f.group]+=f.dir;
            }
        }
        const bool a=filled(op,w[0],w[1]),b=filled(op,w[0]+j[0],w[1]+j[1]);
        if (a!=b) Pieces_push(&bs,b ? p : (Piece){p.b,p.a});
    }
    return bs;
}

/* Open-addressed index of outgoing edges, with linked IDs for shared vertices. */
typedef struct { Point p; size_t head; } Adj;
static size_t slot(Adj *table,size_t cap,Point p) {
    const uint64_t h=(uint64_t)p.x*UINT64_C(11400714819323198485) ^ (uint64_t)p.y*UINT64_C(14029467366897019727);
    size_t i=(size_t)(h^(h>>32))&(cap-1);
    while (table[i].head && cmp(table[i].p,p)) i=(i+1)&(cap-1);
    return i;
}
static Poly link_edges(Pieces bs) {
    Poly out={0};
    if (!bs.n) return out;
    size_t cap=16; while (cap<2*bs.n) cap*=2;
    Adj *table=calloc(cap,sizeof(*table)); size_t *next=malloc(bs.n*sizeof(*next));
    bool *seen=calloc(bs.n,sizeof(*seen)); assert(table && next && seen);
    for (size_t i=0;i<bs.n;++i) {
        const Point p=bs.p[i].a; const size_t j=slot(table,cap,p);
        next[i]=table[j].head; table[j]=(Adj){p,i+1};
    }
    for (size_t i=0;i<bs.n;++i) {
        if (seen[i]) continue;
        Ring c={0},r={0}; size_t j=i;
        while (!seen[j]) {
            seen[j]=true; const Piece p=bs.p[j]; Ring_push(&c,p.a);
            int best=4; const int back=heading(p.b,p.a);
            for (size_t q=table[slot(table,cap,p.b)].head;q;q=next[q-1]) {
                const int d=(heading(p.b,bs.p[q-1].b)-back+4)%4;
                if (d<best) { best=d; j=q-1; }
            }
            assert(best<4);
        }
        assert(j==i);
        for (size_t k=0;k<c.n;++k)
            if (turn(c.p[k ? k-1 : c.n-1],c.p[k],c.p[after(k,c.n)])) Ring_push(&r,c.p[k]);
        Poly_push(&out,r); free(c.p);
    }
    free(seen); free(next); free(table); return out;
}
static Poly overlay(Poly a,Poly b,int op) {
    Edges es={0}; emit_edges(a,0,&es); emit_edges(b,1,&es);
    if (es.n>1) qsort(es.p,es.n,sizeof(*es.p),cmp_edge);
    const Pieces ps=sweep(es),bs=boundary(ps,es,op); const Poly out=link_edges(bs);
    free(es.p); free(ps.p); free(bs.p); return out;
}
static I area2(Poly p) {
    I a=0;
    for (size_t k=0;k<p.n;++k) {
        const Ring r=p.p[k]; for (size_t i=0;i<r.n;++i) a+=cross(r.p[i],r.p[after(i,r.n)]);
    }
    return a;
}
static Poly tri(Poly a) {
    const Poly p=overlay(a,(Poly){0},0); Edges es={0}; emit_edges(p,0,&es); drop(p);
    Lanes xs={0},ys={0}; Poly out={0};
    for (size_t i=0;i<es.n;++i) { Lanes_push(&xs,es.p[i].a.x); Lanes_push(&xs,es.p[i].b.x); }
    if (xs.n>1) qsort(xs.p,xs.n,sizeof(*xs.p),cmp_lane);
    for (size_t i=1;i<xs.n;++i) {
        const I u=xs.p[i-1],v=xs.p[i]; if (u==v) continue; ys.n=0;
        for (size_t j=0;j<es.n;++j) if (2*es.p[j].a.x<u+v && u+v<2*es.p[j].b.x) Lanes_push(&ys,es.p[j].a.y);
        if (ys.n>1) qsort(ys.p,ys.n,sizeof(*ys.p),cmp_lane);
        assert(ys.n%2==0);
        for (size_t j=0;j<ys.n;j+=2) {
            const I c=ys.p[j],d=ys.p[j+1];
            const Point t[]={point(u,c),point(v,c),point(v,d),point(u,d)};
            const Point s[]={t[0],t[2],t[3]};
            Poly_push(&out,ring_of(t,3)); Poly_push(&out,ring_of(s,3));
        }
    }
    free(xs.p); free(ys.p); free(es.p); return out;
}
static Poly buffer(Poly a,I d) {
    const Poly p=overlay(a,(Poly){0},0); Poly patches={0};
    const Point normal[]={point(0,-d),point(-d,0),point(0,d),point(d,0)};
    for (size_t j=0;j<p.n;++j) {
        const Ring r=p.p[j]; Ring shifts={0};
        for (size_t i=0;i<r.n;++i) Ring_push(&shifts,normal[heading(r.p[i],r.p[after(i,r.n)])]);
        for (size_t i=0;i<r.n;++i) {
            const size_t k=after(i,r.n); const Point x=r.p[i],y=r.p[k],u=shifts.p[i],v=shifts.p[k];
            const Point x0=add(x,u),y0=add(y,u),z=add(y0,v),w=add(y,v);
            const Point ps[4]={x,d>0?x0:y,y0,d>0?y:x0};
            Poly_push(&patches,ring_of(ps,4));
            if (d*cross(u,v)>0) {
                const Point js[4]={d>0?y:w,d>0?y0:z,d>0?z:y0,d>0?w:y};
                Poly_push(&patches,ring_of(js,4));
            }
        }
        free(shifts.p);
    }
    const Poly out=overlay(p,patches,d>0 ? 0 : 2); drop(patches); drop(p); return out;
}
static void chain(Ring pts,bool reverse,Ring *h) {
    const size_t start=h->n;
    for (size_t i=0;i<pts.n;++i) {
        const Point p=pts.p[reverse ? pts.n-1-i : i];
        if (h->n>start && !cmp(p,h->p[h->n-1])) continue;
        while (h->n>=start+2 && turn(h->p[h->n-2],h->p[h->n-1],p)<=0) --h->n;
        Ring_push(h,p);
    }
    --h->n;
}
static I box(Poly p) {
    Ring pts={0},h={0};
    for (size_t k=0;k<p.n;++k) for (size_t j=0;j<p.p[k].n;++j) Ring_push(&pts,p.p[k].p[j]);
    assert(pts.n>=3); qsort(pts.p,pts.n,sizeof(*pts.p),cmp_point);
    chain(pts,false,&h); chain(pts,true,&h); free(pts.p);
    size_t pos[3]={0}; I bn=0,bd=1;
    for (size_t i=0;i<h.n;++i) {
        const Point a=h.p[i],u=sub(h.p[after(i,h.n)],a),v=point(-u.y,u.x);
        const Point ds[3]={point(-u.x,-u.y),u,v}; I s[3];
        for (size_t j=0;j<3;++j) {
            size_t k=pos[j];
            if (!i) for (size_t z=0;z<h.n;++z) if (dot(ds[j],h.p[z])>dot(ds[j],h.p[k])) k=z;
            while (dot(ds[j],h.p[after(k,h.n)])>=dot(ds[j],h.p[k])) k=after(k,h.n);
            pos[j]=k; s[j]=dot(ds[j],h.p[k]);
        }
        const I n=(s[0]+s[1])*(s[2]-dot(v,a)),d=dot(u,u);
        if (!i || n*bd<bn*d) { bn=n; bd=d; }
    }
    free(h.p); return (1000*bn+bd/2)/bd;
}
static I now(void) {
    struct timespec t; const int rc=clock_gettime(CLOCK_MONOTONIC,&t); assert(rc==0);
    return (I)t.tv_sec*INT64_C(1000000000)+t.tv_nsec;
}
int main(void) {
    I a=0,b=0,c=0; const I t0=now();
    for (int i=0;i<50;++i) {
        Ring x=gear(4,i,0,0),y=gear(4,i+31,10+i%15,i%19-7);
        const int ws[]={1,17,31};
        for (int j=0;j<3;++j) {
            const Poly z=overlay((Poly){&x,1,1},(Poly){&y,1,1},j); a+=ws[j]*area2(z); drop(z);
        }
        free(x.p); free(y.p);
    }
    const I t1=now();
    for (int i=0;i<200;++i) {
        const I n=9+i%6;
        Ring x[]={gear(7,i,0,0),hole(-44,-37,n),hole(-44,23,n),hole(29,-37,n),hole(29,23,n)};
        const Poly z=tri((Poly){x,5,5}); b+=area2(z)+251*(I)z.n; drop(z);
        for (size_t j=0;j<5;++j) free(x[j].p);
    }
    const I t2=now();
    for (int i=0;i<200;++i) {
        Ring x=gear(4,i,0,0); const Poly z=buffer((Poly){&x,1,1},i%2 ? -1 : 1);
        c+=area2(z)+101*box(z); drop(z); free(x.p);
    }
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",t1-t0,t2-t1,now()-t2,a,b,c);
    return 0;
}
