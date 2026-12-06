/* Standalone native C reference for the three fixed benchmark fixtures. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef struct { double x,y,z; } P;
typedef struct { int a,b,c; } F;
typedef struct { P *p; F *f; int nv,nf; } Mesh;
static P p(double x,double y,double z){return (P){x,y,z};}
static P add(P a,P b){return p(a.x+b.x,a.y+b.y,a.z+b.z);}
static P sub(P a,P b){return p(a.x-b.x,a.y-b.y,a.z-b.z);}
static P mul(P a,double s){return p(a.x*s,a.y*s,a.z*s);}
static double dot(P a,P b){return (a.x*b.x+a.y*b.y)+a.z*b.z;}
static P cross(P a,P b){return p(a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x);}
static double norm(P a){return sqrt(dot(a,a));}
static void *mem(size_t n,size_t size){void *x=calloc(n,size); if(!x) abort(); return x;}
static Mesh mesh(int nv,int nf){return (Mesh){mem((size_t)nv,sizeof(P)),mem((size_t)nf,sizeof(F)),0,0};}
static void destroy(Mesh m){free(m.p); free(m.f);}
static uint64_t ns(void){struct timespec t; if(clock_gettime(CLOCK_MONOTONIC,&t)) abort(); return (uint64_t)t.tv_sec*1000000000u+(uint64_t)t.tv_nsec;}
static double volume(Mesh m){
    double s=0; P o=m.p[0];
    for(int i=0;i<m.nf;i++){F f=m.f[i]; s+=dot(sub(m.p[f.a],o),cross(sub(m.p[f.b],o),sub(m.p[f.c],o)));}
    return s/6;
}
static void report(Mesh m,double scale){printf(" %d:%d:%lld",m.nv,m.nf,(long long)floor(volume(m)*scale+.5));}

/* Incremental hull. A 128-bit fallback resolves inconclusive signs exactly on
 * the fixed fixture's dyadic coordinates. */
static int sign(P a,P b,P c,P d){
    P u=sub(b,a),v=sub(c,a),w=sub(d,a); double det=dot(cross(u,v),w);
    if(fabs(det)>1e-12) return det>0?1:-1;
    __int128 x=(int64_t)(u.x*8388608),y=(int64_t)(u.y*8388608),z=(int64_t)(u.z*8388608);
    __int128 q=(int64_t)(v.x*8388608),r=(int64_t)(v.y*8388608),s=(int64_t)(v.z*8388608);
    __int128 X=(int64_t)(w.x*8388608),Y=(int64_t)(w.y*8388608),Z=(int64_t)(w.z*8388608);
    __int128 value=(y*s-z*r)*X+(z*q-x*s)*Y+(x*r-y*q)*Z;
    return (value>0)-(value<0);
}
static F face(const P *xs,int a,int b,int c,int d){return sign(xs[a],xs[b],xs[c],xs[d])>0?(F){b,a,c}:(F){a,b,c};}
typedef struct { int a,b; } Edge;
static Mesh hull(const P *xs,int n){
    assert(sign(xs[0],xs[1],xs[2],xs[3]));
    Mesh out=mesh(n,2*n);
    F *f=out.f;
    f[0]=face(xs,0,1,2,3);f[1]=face(xs,0,3,1,2);f[2]=face(xs,0,2,3,1);f[3]=face(xs,1,3,2,0);
    Edge *rim=mem((size_t)6*n,sizeof(Edge));
    int nf=4;
    for(int i=4;i<n;i++){
        int keep=0,nr=0;
        for(int j=0;j<nf;j++){
            F t=f[j];
            if(sign(xs[t.a],xs[t.b],xs[t.c],xs[i])>0){rim[nr++]=(Edge){t.a,t.b};rim[nr++]=(Edge){t.b,t.c};rim[nr++]=(Edge){t.c,t.a};}
            else f[keep++]=t;
        }
        for(int j=0;j<nr;j++){
            Edge e=rim[j]; int k=0; while(k<nr&&(rim[k].a!=e.b||rim[k].b!=e.a)) k++;
            if(k==nr){assert(keep<2*n);f[keep++]=(F){e.a,e.b,i};}
        }
        nf=keep;
    }
    int *ids=mem((size_t)n,sizeof(int));
    for(int j=0;j<n;j++)ids[j]=-1;
    for(int j=0;j<nf;j++){
        F t=f[j]; int v[3]={t.a,t.b,t.c};
        for(int k=0;k<3;k++)if(ids[v[k]]<0){ids[v[k]]=out.nv;out.p[out.nv++]=xs[v[k]];}
        f[j]=(F){ids[t.a],ids[t.b],ids[t.c]};
    }
    out.nf=nf;
    free(ids);free(rim);return out;
}

/* Fixed-grid, welded cube contours. Identical corner numbering and face decider. */
enum { N=65, PL=N*N, NODES=N*PL };
static const int ca[12]={0,1,2,3,4,5,6,7,0,1,2,3},cb[12]={1,2,3,0,5,6,7,4,4,5,6,7};
static const int fc[6][4]={{0,3,2,1},{4,5,6,7},{0,1,5,4},{3,7,6,2},{0,4,7,3},{1,2,6,5}};
static const int fe[6][4]={{3,2,1,0},{4,5,6,7},{0,9,4,8},{11,6,10,2},{8,7,11,3},{1,10,5,9}};
static const int fm[12]={5,33,9,17,6,34,10,18,20,36,40,24};
static P point(int i){return p(-1.403+(1.397+1.403)/64*(i%N),-1.391+(1.409+1.391)/64*((i/N)%N),-1.407+(1.393+1.407)/64*(i/PL));}
static double field(P v){
    P a=p(fabs(v.x)-1,fabs(v.y)-.45,fabs(v.z)-1);
    double box=norm(p(fmax(a.x,0),fmax(a.y,0),fmax(a.z,0)))+fmin(0,fmax(a.x,fmax(a.y,a.z)));
    return fmax(box,.65-norm(v));
}
static void arc(int *next,int i,int j,int enter){if(enter)next[i]=j;else next[j]=i;}
static void contours(double *v,int *next){
    for(int i=0;i<12;i++)next[i]=-1;
    for(int q=0;q<6;q++){
        const int *f=fc[q],*e=fe[q]; int a=v[f[0]]<0,b=v[f[1]]<0,c=v[f[2]]<0,d=v[f[3]]<0;
        if(a==c&&b==d&&a!=b){
            if(v[f[0]]*v[f[2]]>=v[f[1]]*v[f[3]]){arc(next,e[0],e[1],!a);arc(next,e[2],e[3],!c);}
            else {arc(next,e[3],e[0],!d);arc(next,e[1],e[2],!b);}
        }else{
            int enter=-1,exit=-1;
            for(int i=0;i<4;i++){int x=v[f[i]]<0,y=v[f[(i+1)&3]]<0;if(!x&&y)enter=e[i];if(x&&!y)exit=e[i];}
            if(enter>=0) next[enter]=exit;
        }
    }
}
static int weld(Mesh *out,int *ids,int a,int b,const double *s){
    if(a>b){int t=a;a=b;b=t;}
    int k=3*a+(b-a==1?0:b-a==N?1:2);
    if(ids[k]<0){
        double x=fabs(s[a]),y=fabs(s[b]); P u=point(a),v=point(b);
        assert(x>0&&y>0&&out->nv<3*NODES); ids[k]=out->nv;out->p[out->nv++]=add(u,mul(sub(v,u),x/(x+y)));
    }
    return ids[k];
}
static void fans(Mesh *out,const int *edges,const int *ids,int n){
    assert(n>=3 && out->nf+n<3*NODES);
    for(int r=0;r<n;r++){
        int ok=1; for(int j=2;j<n-1;j++) if(fm[edges[r]]&fm[edges[(r+j)%n]])ok=0;
        if(ok){for(int j=1;j<n-1;j++)out->f[out->nf++]=(F){ids[r],ids[(r+j)%n],ids[(r+j+1)%n]};return;}
    }
    P center=p(0,0,0); for(int j=0;j<n;j++)center=add(center,out->p[ids[j]]);
    assert(out->nv<3*NODES); int k=out->nv;out->p[out->nv++]=mul(center,1./n);
    for(int j=0;j<n;j++)out->f[out->nf++]=(F){k,ids[j],ids[(j+1)%n]};
}
static Mesh cubes(void){
    double *s=mem(NODES,sizeof(double)); int *ids=mem(3*NODES,sizeof(int));
    for(int i=0;i<NODES;i++)s[i]=field(point(i));
    for(int i=0;i<3*NODES;i++)ids[i]=-1;
    Mesh out=mesh(3*NODES,3*NODES);
    const int off[8]={0,1,1+N,N,PL,PL+1,PL+1+N,PL+N};
    for(int z=0;z<64;z++)for(int y=0;y<64;y++)for(int x=0;x<64;x++){
        int i=z*PL+y*N+x,mask=0; double v[8];
        for(int j=0;j<8;j++){v[j]=s[i+off[j]];mask|=(v[j]<0)<<j;}
        if(!mask||mask==255)continue;
        int next[12];contours(v,next);
        for(int j=0;j<12;j++)if(next[j]>=0){
            int path[12],cut[12],k=j,n=0;
            do{assert(n<12&&next[k]>=0);path[n]=k;cut[n++]=weld(&out,ids,i+off[ca[k]],i+off[cb[k]],s);int b=next[k];next[k]=-1;k=b;}while(k!=j);
            fans(&out,path,cut,n);
        }
    }
    free(ids);free(s);return out;
}

/* Original normalized plane quadrics, an exact adjacency link test for this sphere fixture,
 * and independent batches of non-flipping collapses in error order. */
typedef struct { double q[10]; } Q;
typedef struct { int u,v,order; P p; Q q; double cost; } Move;
static Q plus(Q a,Q b){for(int i=0;i<10;i++)a.q[i]+=b.q[i];return a;}
static Q plane(P a,P b,P c){
    P t=cross(sub(b,a),sub(c,a));P n=mul(t,1/norm(t));double x=n.x,y=n.y,z=n.z,w=-dot(n,a);
    return (Q){{x*x,x*y,x*z,x*w,y*y,y*z,y*w,z*z,z*w,w*w}};
}
static double eval(Q q,P p0){
    const double *a=q.q;double x=p0.x,y=p0.y,z=p0.z;
    double u=x*(a[0]*x+2*(a[3]+(a[1]*y+a[2]*z))),v=y*(a[4]*y+2*(a[6]+a[5]*z)),w=z*(a[7]*z+2*a[8]);
    return fmax(0,(u+v)+(w+a[9]));
}
static int optimal(Q q,P *out){
    double *t=q.q,a=t[0],b=t[1],c=t[2],d=t[4],e=t[5],f=t[7];
    P u=p(d*f-e*e,c*e-b*f,b*e-c*d),v=p(u.y,a*f-c*c,b*c-a*e),w=p(u.z,v.z,a*d-b*b),rhs=p(t[3],t[6],t[8]);
    double s=dot(p(a,b,c),u),tr=(a+d)+f;if(s<=1e-13*((tr*tr)*tr))return 0;
    *out=mul(p(dot(u,rhs),dot(v,rhs),dot(w,rhs)),-1/s);return 1;
}
static P line_min(Q q,P a,P b){
    P m=mul(add(a,b),.5);double x=eval(q,a),y=eval(q,b),z=eval(q,m),d=2*((x+y)-2*z);
    if(d<=0)return z<=fmin(x,y)?m:x<y?a:b;
    return add(a,mul(sub(b,a),fmin(1,fmax(0,(4*z-(3*x+y))/(-2*d)))));
}
static int has(int a,int b,const int *head,const int *next,const int *corn){
    for(int j=head[a];j>=0;j=next[j])if(corn[j/3*3+(j+1)%3]==b)return 1;
    return 0;
}
static int legal(int a,int b,const int *head,const int *next,const int *corn){
    int shared=0;
    for(int j=head[a];j>=0;j=next[j]) if(has(b,corn[j/3*3+(j+1)%3],head,next,corn)&&++shared>2)return 0;
    return shared==2;
}
static int upright(P x,int u,int v,const int *head,const int *next,const int *corn,const P *ps){
    for(int j=head[u];j>=0;j=next[j]){
        int a=corn[j/3*3+(j+1)%3],b=corn[j/3*3+(j+2)%3];if(a==v||b==v)continue;
        P n=cross(sub(ps[a],ps[u]),sub(ps[b],ps[u])),m=cross(sub(ps[a],x),sub(ps[b],x));
        if(!(dot(n,m)>1e-12*dot(n,n)))return 0;
    }
    return 1;
}
static int compare(const void *a,const void *b){
    const Move *x=a,*y=b;if(x->cost<y->cost)return -1;if(x->cost>y->cost)return 1;return x->order-y->order;
}
static void qem(Mesh *m){
    int nv=m->nv,nf=m->nf,*head=mem((size_t)nv,sizeof(int)),*next=mem((size_t)3*nf,sizeof(int));
    int *corn=mem((size_t)3*nf,sizeof(int)),*dest=mem((size_t)nv,sizeof(int)),*blocked=mem((size_t)nv,sizeof(int));
    Q *q=mem((size_t)nv,sizeof(Q));Move *cand=mem((size_t)3*nf,sizeof(Move));
    for(int i=0;i<nf;i++){F t=m->f[i]; Q f=plane(m->p[t.a],m->p[t.b],m->p[t.c]);q[t.a]=plus(q[t.a],f);q[t.b]=plus(q[t.b],f);q[t.c]=plus(q[t.c],f);}
    while(m->nf>512){
        for(int i=0;i<nv;i++){head[i]=-1;dest[i]=i;blocked[i]=0;}
        for(int i=0;i<m->nf;i++){F t=m->f[i];corn[3*i]=t.a;corn[3*i+1]=t.b;corn[3*i+2]=t.c;}
        for(int i=0;i<3*m->nf;i++){int u=corn[i];next[i]=head[u];head[u]=i;}
        int n=0;
        for(int i=0;i<3*m->nf;i++){
            int a=corn[i],b=corn[i/3*3+(i+1)%3];if(a>=b||!legal(a,b,head,next,corn))continue;
            Q qt=plus(q[a],q[b]);P x=m->p[a],y=m->p[b],options[4];
            int j=optimal(qt,&options[0])?0:1;options[1]=line_min(qt,x,y);options[2]=y;options[3]=x;
            double best=INFINITY;P site=x;
            for(;j<4;j++){double cost=eval(qt,options[j]);if(cost<best&&upright(options[j],a,b,head,next,corn,m->p)&&upright(options[j],b,a,head,next,corn,m->p)){best=cost;site=options[j];}}
            if(isfinite(best))cand[n++]=(Move){a,b,i,site,qt,best};
        }
        qsort(cand,(size_t)n,sizeof(Move),compare);
        int count=0,need=(m->nf-512)/2;
        for(int i=0;i<n&&count<need;i++){
            Move c=cand[i];int a=c.u,b=c.v;if(blocked[a]||blocked[b])continue;
            dest[b]=a;count++;
            for(int j=head[a];j>=0;j=next[j])blocked[corn[j/3*3+(j+1)%3]]=1;
            for(int j=head[b];j>=0;j=next[j])blocked[corn[j/3*3+(j+1)%3]]=1;
        }
        assert(count>0);
        for(int i=0;i<n;i++){Move c=cand[i];if(dest[c.v]==c.u){m->p[c.u]=c.p;q[c.u]=c.q;}}
        int write=0;
        for(int i=0;i<m->nf;i++){F t=m->f[i];int a=dest[t.a],b=dest[t.b],c=dest[t.c];if(a!=b&&b!=c&&c!=a)m->f[write++]=(F){a,b,c};}
        assert(write==m->nf-2*count);m->nf=write;m->nv-=count;
    }
    free(head);free(next);free(corn);free(dest);free(blocked);free(q);free(cand);
}

/* Build a unit-sphere input before entering the clocked QEM workload. */
static int midpoint(Mesh *out,int *tab,int width,int a,int b){
    if(a>b){int z=a;a=b;b=z;}int k=a*width+b;
    if(tab[k]<0){P v=add(out->p[a],out->p[b]);tab[k]=out->nv;out->p[out->nv++]=mul(v,1/norm(v));}
    return tab[k];
}
static Mesh sphere(void){
    Mesh out=mesh(2562,5120);double t=(1+sqrt(5))/2,a=1/sqrt(1+t*t),b=t*a;
    P v[12]={{-a,b,0},{a,b,0},{-a,-b,0},{a,-b,0},{0,-a,b},{0,a,b},{0,-a,-b},{0,a,-b},{b,0,-a},{b,0,a},{-b,0,-a},{-b,0,a}};
    F f[20]={{0,11,5},{0,5,1},{0,1,7},{0,7,10},{0,10,11},{1,5,9},{5,11,4},{11,10,2},{10,7,6},{7,1,8},{3,9,4},{3,4,2},{3,2,6},{3,6,8},{3,8,9},{4,9,5},{2,4,11},{6,2,10},{8,6,7},{9,8,1}};
    for(int i=0;i<12;i++)out.p[i]=v[i];
    for(int i=0;i<20;i++)out.f[i]=f[i];
    out.nv=12;out.nf=20;
    for(int l=0;l<4;l++){
        int w=out.nv,len=out.nf,*mids=mem((size_t)w*w,sizeof(int));F *input=mem((size_t)len,sizeof(F));
        for(int i=0;i<w*w;i++)mids[i]=-1;
        for(int i=0;i<len;i++)input[i]=out.f[i];
        for(int i=0;i<len;i++){
            F s=input[i];int u=midpoint(&out,mids,w,s.a,s.b),v0=midpoint(&out,mids,w,s.b,s.c),w0=midpoint(&out,mids,w,s.c,s.a);
            out.f[4*i]=(F){s.a,u,w0};out.f[4*i+1]=(F){s.b,v0,u};out.f[4*i+2]=(F){s.c,w0,v0};out.f[4*i+3]=(F){u,v0,w0};
        }
        out.nf*=4;free(mids);free(input);
    }
    return out;
}
static double random_axis(uint32_t *s){*s=*s*1664525u+1013904223u;return (double)(*s>>8)/8388608-1;}
int main(void){
    P *xs=mem(20000,sizeof(P));Mesh m=sphere();uint32_t seed=1703019;
    for(int i=0;i<20000;i++){double x=random_axis(&seed),y=random_axis(&seed),z=random_axis(&seed);xs[i]=p(x,y,z);}
    uint64_t t0=ns();Mesh a=hull(xs,20000);uint64_t t1=ns();Mesh b=cubes();uint64_t t2=ns();qem(&m);uint64_t t3=ns();
    printf("%llu %llu %llu",(unsigned long long)(t1-t0),(unsigned long long)(t2-t1),(unsigned long long)(t3-t2));
    report(a,1000000);report(b,1000);report(m,10);putchar('\n');
    destroy(a);destroy(b);destroy(m);free(xs);return 0;
}
