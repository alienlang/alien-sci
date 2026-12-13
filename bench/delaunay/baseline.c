/* Radial sweep, chained half-edge walks and clipped-cell Lloyd reference. */
#define _POSIX_C_SOURCE 200809L
#define main geo_reference_main
#include "../geo/geo_bench.c"
#undef main
#include <inttypes.h>
#include <time.h>

typedef struct { double x, y; } Pt;
static double det(Pt a, Pt b) { return a.x*b.y-a.y*b.x; }
static Pt subp(Pt a, Pt b) { return (Pt){a.x-b.x,a.y-b.y}; }
static double dotp(Pt a, Pt b) { return a.x*b.x+a.y*b.y; }
static Pt point(const double *p, int i) { return (Pt){p[2*i],p[2*i+1]}; }
static int after(int e) { return e%3==2?e-2:e+1; }
static long long quant(double a) { return (long long)floor(a*1e12+0.5); }
static long long ns(void) {
  struct timespec t; if (clock_gettime(CLOCK_MONOTONIC,&t)) abort();
  return t.tv_sec*1000000000LL+t.tv_nsec;
}
static double *cloud32(int n, uint32_t s) {
  double *p=xmalloc((size_t)n*2*sizeof(*p));
  for(int j=0;j<2*n;j++) { s=s*1664525u+1013904223u; p[j]=s*0x1p-32; }
  return p;
}
/* Canonical face fingerprint is independent of slot number and cyclic rotation. */
static uint32_t fingerprint(const int *f) {
  int a=f[0], b=f[1], c=f[2], t;
  if(a>b){t=a;a=b;b=t;} if(b>c){t=b;b=c;c=t;} if(a>b){t=a;a=b;b=t;}
  return (uint32_t)a*2654435761u+(uint32_t)b*2246822519u+(uint32_t)c*3266489917u;
}
static void locate_batch(const double *p,const int *f,const int *h,int nf,const double *q,int n,int *ids) {
  int start=0;
  for(int i=0;i<n;i++) {
    int e=start, left=nf; Pt x=point(q,i);
    if(e>=0) {
      if(left--==0) abort();
      Pt v0=subp(point(p,f[e]),x), v1=subp(point(p,f[e+1]),x), v2=subp(point(p,f[e+2]),x);
      int side=-1; Pt ax, bx;
      if(det(v0,v1)<0) { side=e; ax=v0; bx=v1; }
      else if(det(v1,v2)<0) { side=e+1; ax=v1; bx=v2; }
      else if(det(v2,v0)<0) { side=e+2; ax=v2; bx=v0; }
      while(side>=0) {
        int entry=h[side];
        if(entry<0) { e=-1; break; }
        if(left--==0) abort();
        int r=entry%3; e=entry-r;
        int w=r==0?e+2:(r==1?e:e+1);
        Pt cx=subp(point(p,f[w]),x);
        if(r==0) {
          if(det(ax,cx)<0) { side=e+1; bx=cx; }
          else if(det(cx,bx)<0) { side=e+2; ax=cx; }
          else { side=-1; }
        } else if(r==1) {
          if(det(cx,bx)<0) { side=e; ax=cx; }
          else if(det(ax,cx)<0) { side=e+2; bx=cx; }
          else { side=-1; }
        } else {
          if(det(ax,cx)<0) { side=e; bx=cx; }
          else if(det(cx,bx)<0) { side=e+1; ax=cx; }
          else { side=-1; }
        }
      }
    }
    ids[i]=e; if(e>=0) start=e;
  }
}
static uint32_t ordered_hash(const int *f,const int *ids,int n) {
  uint32_t hash=2166136261u;
  for(int i=0;i<n;i++) hash=(hash^(ids[i]<0?0:fingerprint(f+ids[i])))*16777619u;
  return hash;
}
static int clip_poly(const Pt *p,Pt *out,int n,Pt m) {
  int j=0; Pt a=p[n-1]; double k=0.5*dotp(m,m),s=dotp(m,a)-k;
  for(int i=0;i<n;i++) {
    Pt b=p[i]; double t=dotp(m,b)-k;
    if((s>0)!=(t>0)) {double u=s/(s-t);out[j++]=(Pt){a.x+u*(b.x-a.x),a.y+u*(b.y-a.y)};}
    if(t<=0) out[j++]=b;
    a=b;s=t;
  }
  if(j<3) abort();
  return j;
}
static double quad(double a,double b) { return (a*a+a*b)+b*b; }
/* Clip by unique Delaunay neighbors in reverse half-edge order. */
static void lloyd_pass(double *p,int n,double *area,double *energy) {
  int *f,*h,nf=delaunay_mesh(p,n,&f,&h); if(nf<=0) abort();
  int *head=xmalloc((size_t)n*sizeof(*head)),*next=xmalloc((size_t)6*nf*sizeof(*next));
  int *other=xmalloc((size_t)6*nf*sizeof(*other)),max=0;
  for(int i=0;i<n;i++) head[i]=-1;
  for(int i=0;i<3*nf;i++) if(h[i]<i) {
    int a=f[i],b=f[after(i)],j=2*i;
    other[j]=b;next[j]=head[a];head[a]=j;
    other[j+1]=a;next[j+1]=head[b];head[b]=j+1;
  }
  for(int i=0;i<n;i++) { int d=0;for(int j=head[i];j>=0;j=next[j]) d++;if(d>max)max=d; }
  Pt *a=xmalloc((size_t)(max+4)*sizeof(*a)),*b=xmalloc((size_t)(max+4)*sizeof(*b));
  double *out=xmalloc((size_t)2*n*sizeof(*out));
  *area=0;*energy=0;
  for(int i=0;i<n;i++) {
    Pt x=point(p,i);int k=4;
    a[0]=(Pt){-x.x,-x.y};a[1]=(Pt){1-x.x,-x.y};a[2]=(Pt){1-x.x,1-x.y};a[3]=(Pt){-x.x,1-x.y};
    for(int j=head[i];j>=0;j=next[j]) { k=clip_poly(a,b,k,subp(point(p,other[j]),x));Pt *tmp=a;a=b;b=tmp; }
    double z=0,mx=0,my=0,en=0;Pt u=a[k-1];
    for(int j=0;j<k;j++) { Pt v=a[j];double d=det(u,v);z+=d;mx+=d*(u.x+v.x);my+=d*(u.y+v.y);en+=d*(quad(u.x,v.x)+quad(u.y,v.y));u=v; }
    *area+=0.5*z;*energy+=en/12;
    out[2*i]=x.x+mx/(3*z);out[2*i+1]=x.y+my/(3*z);
  }
  memcpy(p,out,(size_t)2*n*sizeof(*p));
  free(out);free(a);free(b);free(next);free(other);free(head);free(h);free(f);
}
int main(void) {
  enum {N=50000,V=2000};
  double *p=cloud32(N,1207),*q=cloud32(N,7769);int *f,*h,*ids=xmalloc(N*sizeof(*ids));
  long long a=ns();int nf=delaunay_mesh(p,N,&f,&h);a=ns()-a;
  uint32_t tri=0;for(int i=0;i<nf;i++)tri+=fingerprint(f+3*i);
  long long b=ns();locate_batch(p,f,h,nf,q,N,ids);b=ns()-b;
  uint32_t locate=ordered_hash(f,ids,N);free(ids);free(f);free(h);free(p);free(q);
  p=cloud32(V,9347);double va=0,ve=0,prior=INFINITY;
  long long c=ns();
  for(int i=0;i<=10;i++){lloyd_pass(p,V,&va,&ve);if(!(ve<prior))abort();prior=ve;}
  c=ns()-c;free(p);
  printf("%lld %lld %lld %d:%" PRIu32 " %d:%" PRIu32 " %d:%lld:%lld\n",a,b,c,nf,tri,N,locate,V,quant(va),quant(ve));
  return 0;
}
