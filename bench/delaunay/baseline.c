/* Numerical references for the three fixed workloads. Reuse the existing radial sweep. */
#define _POSIX_C_SOURCE 200809L
#define main geo_reference_main
#include "../geo/geo_bench.c"
#undef main
#include <time.h>

typedef struct { double x, y; } Pt;
static double det(Pt a, Pt b) { return a.x * b.y - a.y * b.x; }
static Pt subp(Pt a, Pt b) { return (Pt){a.x - b.x, a.y - b.y}; }
static double dp(Pt a, Pt b) { return a.x * b.x + a.y * b.y; }
static Pt point(const double *p, int k) { return (Pt){p[2*k], p[2*k+1]}; }
static long long qnum(double a, double scale) { return (long long)floor(a * scale + 0.5); }
static long long ns(void) {
  struct timespec t; if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
  return t.tv_sec * 1000000000LL + t.tv_nsec;
}
static double *cloud32(int n, uint32_t s) {
  double *p = xmalloc((size_t)n * 2 * sizeof(*p));
  for (int j=0;j<2*n;j++) { s = s*1664525u + 1013904223u; p[j] = s * 0x1p-32; }
  return p;
}
static double triangle_area(const double *p, int a, int b, int c) {
  Pt x=point(p,a); return 0.5*det(subp(point(p,b),x), subp(point(p,c),x));
}
static double total_area(const double *p, const int *f, int nf) {
  double a=0; for(int i=0;i<nf;i++) a+=triangle_area(p,f[3*i],f[3*i+1],f[3*i+2]); return a;
}
static int clip_poly(const Pt *p, Pt *out, int n, Pt m, double k) {
  int j=0; Pt a=p[n-1]; double s=dp(m,a)-k;
  for(int i=0;i<n;i++) {
    Pt b=p[i]; double t=dp(m,b)-k;
    if ((s>0)!=(t>0)) { double u=s/(s-t); out[j++]=(Pt){a.x+u*(b.x-a.x),a.y+u*(b.y-a.y)}; }
    if(t<=0) out[j++]=b;
    a=b; s=t;
  }
  return j;
}
static double qm(double a,double b) { return (a*a + a*b) + b*b; }
/* Directed incidences may repeat an interior neighbor. Parallel half-planes are idempotent. */
static void voronoi_step(double *p,int n,double *area,double *energy) {
  int *f, nf=delaunay(p,n,&f);
  if(nf<=0) abort();
  int *head=xmalloc((size_t)n*sizeof(*head)),*next=xmalloc((size_t)6*nf*sizeof(*next));
  int *other=xmalloc((size_t)6*nf*sizeof(*other));
  for(int i=0;i<n;i++) head[i]=-1;
  for(int i=0;i<3*nf;i++) {
    int a=f[i], b=f[i%3==2?i-2:i+1], j=2*i;
    other[j]=b; next[j]=head[a]; head[a]=j;
    other[j+1]=a; next[j+1]=head[b]; head[b]=j+1;
  }
  Pt *a=xmalloc((size_t)(6*nf+4)*sizeof(*a)),*b=xmalloc((size_t)(6*nf+4)*sizeof(*b));
  double *out=xmalloc((size_t)2*n*sizeof(*out));
  *area=0; *energy=0;
  for(int i=0;i<n;i++) {
    Pt x=point(p,i); int k=4;
    a[0]=(Pt){-x.x,-x.y}; a[1]=(Pt){1-x.x,-x.y};
    a[2]=(Pt){1-x.x,1-x.y}; a[3]=(Pt){-x.x,1-x.y};
    for(int j=head[i];j>=0;j=next[j]) {
      Pt m=subp(point(p,other[j]),x);
      k=clip_poly(a,b,k,m,0.5*dp(m,m)); Pt *tmp=a;a=b;b=tmp;
      if(k<3) abort();
    }
    double z=0,mx=0,my=0,en=0; Pt u=a[k-1];
    for(int j=0;j<k;j++) {
      Pt v=a[j];double d=det(u,v); z+=d;mx+=d*(u.x+v.x);my+=d*(u.y+v.y);
      en+=d*(qm(u.x,v.x)+qm(u.y,v.y)); u=v;
    }
    *area+=0.5*z;*energy+=en/12;
    out[2*i]=x.x+mx/(3*z);out[2*i+1]=x.y+my/(3*z);
  }
  memcpy(p,out,(size_t)2*n*sizeof(*p));
  free(out);free(a);free(b);free(next);free(other);free(head);free(f);
}
static int void_at(double x,double y) {
  return (y>6 && x>6 && x<8) || (y>2 && y<4 && ((x>2 && x<4) || (x>8 && x<10)));
}
static int boundary(Pt a,Pt b) {
  if (fabs(a.x-b.x)+fabs(a.y-b.y)!=0.25) return 0;
  Pt c={(a.x+b.x)*0.5,(a.y+b.y)*0.5};
  if(a.x==b.x) return c.x==0 || c.x==12 || ((c.x==6 || c.x==8) && c.y>6) ||
       ((c.x==2 || c.x==4 || c.x==8 || c.x==10) && c.y>2 && c.y<4);
  return c.y==0 || (c.y==8 && (c.x<6 || c.x>8)) || (c.y==6 && c.x>6 && c.x<8) ||
       ((c.y==2 || c.y==4) && ((c.x>2 && c.x<4) || (c.x>8 && c.x<10)));
}
static int plate_seed(double *p) {
  int n=0;
  for(int y=0;y<=32;y++) for(int x=0;x<=48;x++) {
    if(void_at(x*0.25,y*0.25) || ((x==4 || x==20 || x==44) && y%8==4)) continue;
    p[2*n]=x*0.25;p[2*n+1]=y*0.25;n++;
  }
  return n;
}
/* For this conforming seed, all unit PSLG edges already occur. Verify rather than recover them. */
static int refine_plate(double *p,int n,double *area,int *barrier) {
  for(int pass=0;pass<4;pass++) {
    int *f,nf=delaunay(p,n,&f), count=0,k=n; *area=0; *barrier=0;
    for(int j=0;j<nf;j++) {
      Pt a=point(p,f[3*j]),b=point(p,f[3*j+1]),c=point(p,f[3*j+2]);
      if(void_at((a.x+b.x+c.x)/3,(a.y+b.y+c.y)/3)) continue;
      Pt u=subp(b,a),v=subp(c,a); double d=det(u,v); if(d<=0) abort();
      *area+=d/2; count++; *barrier+=boundary(a,b)+boundary(b,c)+boundary(c,a);
      if(d/2>0.04) {
        double bl=dp(u,u), cl=dp(v,v), x=a.x+(v.y*bl-u.y*cl)/(2*d), y=a.y+(u.x*cl-v.x*bl)/(2*d);
        int i=0; while(i<k && (p[2*i]!=x || p[2*i+1]!=y)) i++;
        if(i==k) { if(k>=1617 || void_at(x,y)) abort(); p[2*k]=x;p[2*k+1]=y;k++; }
      } else {
        Pt w=subp(c,b);double longest=fmax(dp(u,u),fmax(dp(v,v),dp(w,w)));
        if(d<0.3420201433256687*longest) abort();
      }
    }
    free(f); if(*barrier!=240) abort();
    if(k==n) return count;
    n=k;
  }
  abort();
}
int main(void) {
  double *p=cloud32(20000,1207);int *f;
  long long a=ns();int nf=delaunay(p,20000,&f); a=ns()-a;
  long long ar=qnum(total_area(p,f,nf),1e9);free(f);free(p);
  p=cloud32(2000,9347);double va=0,ve=0;
  long long b=ns();for(int i=0;i<6;i++) voronoi_step(p,2000,&va,&ve);b=ns()-b;free(p);
  double plate[3234],pa;int n=plate_seed(plate), edges;
  long long c=ns();int refined=refine_plate(plate,n,&pa,&edges);c=ns()-c;
  printf("%lld %lld %lld %d:%lld 2000:%lld:%lld %d:%lld:%d\n",a,b,c,nf,ar,qnum(va,1e12),qnum(ve,1e12),refined,qnum(pa,1e9),edges);
  return 0;
}
