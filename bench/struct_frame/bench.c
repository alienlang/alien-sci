/* Binary64 reference arm: elastic assembly, Householder/QL modes, and Newmark. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { MAX_N = 384, MAX_E = 144, STEPS = 500, DN = 120 };
typedef struct { int a, b, axis; } Edge;
typedef struct { int n, fixed, count; Edge edges[MAX_E]; } Model;
static const int AXIS[3][3] = {{0,1,2},{1,0,2},{2,1,0}};
static const double SIGN[3][3] = {{1,1,1},{1,-1,1},{1,1,-1}};
static const int BEND[2][4] = {{1,5,7,11},{2,4,8,10}};
static const double EK[16] = {12,6,-12,6,6,4,-6,2,-12,-6,12,-6,6,2,-6,4};
static const double MT[16] = {156,22,54,-13,22,4,13,-3,54,13,156,-22,-13,-3,-22,4};
static const double MR[16] = {36,3,-36,3,3,4,-3,-1,-36,-3,36,-3,3,-1,-3,4};
static const double Q[12] = {0,-1.0/128,1.0/256,0,-1.0/1536,-1.0/768,
                             0,-1.0/128,1.0/256,0,1.0/1536,1.0/768};

static double *zeros(size_t n) {
  double *p = calloc(n, sizeof(*p));
  if (!p) abort();
  return p;
}
static uint64_t now_ns(void) {
  struct timespec t;
  if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
  return (uint64_t)t.tv_sec * 1000000000u + (uint64_t)t.tv_nsec;
}
static uint32_t hash(const double *x, int n, double scale, uint32_t h) {
  for (int i=0; i<n; ++i) {
    double q = floor(x[i]*scale + 0.5);
    if (!isfinite(q) || fabs(q)>2147483647.0) abort();
    h = (h ^ (uint32_t)(int32_t)q) * UINT32_C(16777619);
  }
  return h;
}
static Model fixture(int building) {
  Model m = {.n=126,.fixed=6,.count=0};
  if (!building) {
    for (int i=0; i<20; ++i) m.edges[m.count++] = (Edge){i,i+1,i%3};
  } else {
    m.n=384; m.fixed=96;
    for (int i=0; i<64; ++i) for (int j=0; j<3; ++j) {
      int shift=2*j;
      if (((i>>shift)&3)!=3) m.edges[m.count++] = (Edge){i,i+(1<<shift),j};
    }
  }
  return m;
}
static void pair(double *v, int d, double a, double b) {
  v[d*13]=a; v[(d+6)*13]=a; v[d*13+6]=b; v[d*13+72]=b;
}
static void local(double *v, int mass) {
  pair(v,0,mass ? 1.875/3 : 12,mass ? 1.875/6 : -12);
  pair(v,3,mass ? 0.3125/3 : 0.525,mass ? 0.3125/6 : -0.525);
  for(int p=0;p<2;++p) for(int a=0;a<4;++a) for(int b=0;b<4;++b) {
    int ij=a*4+b;
    double x=mass ? 1.875*MT[ij]/420 + (p==0 ? 0.1875 : 0.125)*MR[ij]/30
                  : (p==0 ? 1.2 : 0.8)*EK[ij];
    v[12*BEND[p][a]+BEND[p][b]]=(p==1 && ((a^b)&1)) ? -x : x;
  }
}
static int global(Edge e, int j) {
  return 6*(j<6 ? e.a : e.b) + 3*((j%6)/3) + AXIS[e.axis][j%3];
}
static double *assemble(const Model *m, int mass, double *loads, double *mat) {
  int n=m->n;
  for (int k=0;k<m->count;++k) {
    Edge e=m->edges[k];
    local(mat,mass);
    for (int a=0;a<12;++a) {
      int i=global(e,a);
      double si=SIGN[e.axis][a%3];
      if (loads) loads[i]+=si*Q[a];
      for (int b=0;b<12;++b) {
        int j=global(e,b);
        mat[144+n*i+j]+=si*SIGN[e.axis][b%3]*mat[a*12+b];
      }
    }
  }
  return mat+144;
}
static double *submatrix(const double *a, const Model *m) {
  int n=m->n-m->fixed;
  double *b=zeros(n*n);
  for(int i=0;i<n;++i) memcpy(b+i*n,a+(i+m->fixed)*m->n+m->fixed,(size_t)n*sizeof(*a));
  return b;
}
/* Four independent lanes admit SIMD and avoid a loop-carried scalar sum. */
static double dot4(const double *a,const double *b,int n) {
  double s0=0,s1=0,s2=0,s3=0;
  int j=0;
  for(;j+3<n;j+=4) {
    s0+=a[j]*b[j]; s1+=a[j+1]*b[j+1]; s2+=a[j+2]*b[j+2]; s3+=a[j+3]*b[j+3];
  }
  double s=(s0+s1)+(s2+s3);
  for(;j<n;++j) s+=a[j]*b[j];
  return s;
}
static double *transpose(const double *a,int n) {
  double *t=zeros(n*n);
  for(int i=0;i<n;++i) for(int j=0;j<n;++j) t[j*n+i]=a[i*n+j];
  return t;
}
static double *chol(const double *a, int n) {
  double *l=zeros(n*n);
  for(int i=0;i<n;++i) for(int j=0;j<=i;++j) {
    double x=a[i*n+j]-dot4(l+i*n,l+j*n,j);
    if(i==j && !(x>1e-14*a[i*n+i])) abort();
    l[i*n+j]=i==j ? sqrt(x) : x/l[j*n+j];
  }
  return l;
}
static void forward(const double *l,const double *b,double *x,int n) {
  for(int i=0;i<n;++i) x[i]=(b[i]-dot4(l+i*n,x,i))/l[i*n+i];
}
static void backward(const double *lt,double *x,int n) {
  for(int i=n-1;i>=0;--i) x[i]=(x[i]-dot4(lt+i*n+i+1,x+i+1,n-i-1))/lt[i*n+i];
}
static void solve(const double *l,const double *lt,const double *b,double *x,int n) {
  forward(l,b,x,n); backward(lt,x,n);
}
static uint64_t static_run(const Model *m, double *out) {
  uint64_t t=now_ns();
  int n=m->n, nf=n-m->fixed;
  double f[MAX_N]={0};
  for(int i=m->fixed;i<n;++i) f[i]=(i%11-5)/128.0;
  double *mem=zeros(n*n+144), *k=assemble(m,0,f,mem);
  double *a=submatrix(k,m), *l=chol(a,nf), *lt=transpose(l,nf);
  solve(l,lt,f+m->fixed,out+m->fixed,nf);
  for(int i=0;i<m->fixed;++i) out[n+i]=dot4(k+i*n,out,n)-f[i];
  for(int i=0;i<m->count;++i) {
    local(mem,0);
    Edge e=m->edges[i]; double u[12];
    for(int j=0;j<12;++j) u[j]=SIGN[e.axis][j%3]*out[global(e,j)];
    for(int j=0;j<12;++j) out[2*n+i*12+j]=dot4(mem+j*12,u,12)-Q[j];
  }
  free(lt); free(l); free(a); free(mem);
  return now_ns()-t;
}
/* Each column solve produces a contiguous row of the transposed intermediate. */
static double *reduce(const double *l,const double *a,int n) {
  double *x=zeros(n*n),*z=zeros(n*n);
  /* The elastic input is symmetric, so its rows are also the sought columns. */
  for(int i=0;i<n;++i) forward(l,a+i*n,x+i*n,n);
  double *xt=transpose(x,n);
  for(int i=0;i<n;++i) forward(l,xt+i*n,z+i*n,n);
  free(xt); free(x);
  for(int i=0;i<n;++i) for(int j=0;j<i;++j) z[i*n+j]=z[j*n+i]=0.5*(z[i*n+j]+z[j*n+i]);
  return z;
}
static void householder(double *a,double *q,double *d,double *e,int n) {
  double w[MAX_N],p[MAX_N];
  for(int i=0;i<n;++i) q[i*n+i]=1;
  for(int k=0;k<n-2;++k) {
    int h=k+1;
    for(int i=h;i<n;++i) w[i]=a[i*n+k];
    double norm=sqrt(dot4(w+h,w+h,n-h));
    if(norm==0) continue;
    e[k]=w[h]<0 ? norm : -norm;
    w[h]-=e[k];
    double wn=sqrt(dot4(w+h,w+h,n-h));
    for(int i=h;i<n;++i) w[i]/=wn;
    for(int i=h;i<n;++i) p[i]=dot4(a+i*n+h,w+h,n-h);
    double wp=dot4(w+h,p+h,n-h);
    for(int i=h;i<n;++i) p[i]-=wp*w[i];
    for(int i=h;i<n;++i) for(int j=h;j<=i;++j)
      a[i*n+j]=a[j*n+i]=a[i*n+j]-2*(w[i]*p[j]+p[i]*w[j]);
    for(int i=0;i<n;++i) {
      double s=2*dot4(q+i*n+h,w+h,n-h);
      for(int j=h;j<n;++j) q[i*n+j]-=s*w[j];
    }
  }
  e[n-2]=a[(n-1)*n+n-2];
  for(int i=0;i<n;++i) d[i]=a[i*n+i];
}
static void ql(double *q,double *d,double *e,int n) {
  for(int l=0;l<n;++l) for(int it=0;;++it) {
    int m=l;
    while(m+1<n && fabs(e[m])>2.220446049250313e-16*(fabs(d[m])+fabs(d[m+1]))) ++m;
    if(m==l) break;
    if(it==80) abort();
    double g=(d[l+1]-d[l])/(2*e[l]);
    double r=sqrt(g*g+1);
    g=d[m]-d[l]+e[l]/(g+(g<0 ? -r : r));
    double s=1,c=1,p=0;
    int done=0;
    for(int i=m-1;i>=l;--i) {
      double f=s*e[i],b=c*e[i];
      r=sqrt(f*f+g*g); e[i+1]=r;
      if(r==0) { d[i+1]-=p; e[m]=0; done=1; break; }
      s=f/r; c=g/r; g=d[i+1]-p;
      r=(d[i]-g)*s+2*c*b;
      p=s*r; d[i+1]=g+p; g=c*r-b;
      for(int j=0;j<n;++j) {
        double u=q[j*n+i],v=q[j*n+i+1];
        q[j*n+i+1]=s*u+c*v; q[j*n+i]=c*u-s*v;
      }
    }
    if(!done) { d[l]-=p; e[l]=g; e[m]=0; }
  }
}
static void mass_direction(const double *m,double *v,int n) {
  for(int i=0;i<n;++i) { v[i]=0; for(int j=0;j<n;j+=6) v[i]+=m[i*n+j]; }
}
static uint64_t modal_run(const Model *m,double *out) {
  uint64_t t=now_ns();
  int n=m->n-m->fixed;
  double *mem=zeros(m->n*m->n+144);
  double *k=submatrix(assemble(m,0,NULL,mem),m);
  /* Match the structural package's elastic-mechanism preflight. */
  free(chol(k,n));
  memset(mem,0,(size_t)(m->n*m->n+144)*sizeof(*mem));
  double *mass=submatrix(assemble(m,1,NULL,mem),m);
  double *l=chol(mass,n),*a=reduce(l,k,n),*q=zeros(n*n);
  double d[MAX_N],e[MAX_N]={0},mr[MAX_N],den=0;
  int order[MAX_N];
  householder(a,q,d,e,n); ql(q,d,e,n);
  mass_direction(mass,mr,n);
  for(int i=0;i<n;i+=6) den+=mr[i];
  for(int i=0;i<n;++i) order[i]=i;
  for(int i=0;i<n;++i) {
    int p=i; for(int j=i+1;j<n;++j) if(d[order[j]]<d[order[p]]) p=j;
    int tmp=order[i]; order[i]=order[p]; order[p]=tmp;
  }
  double *lt=transpose(l,n),*qt=transpose(q,n);
  for(int j=0;j<n;++j) {
    int p=order[j]; double *mode=qt+p*n;
    backward(lt,mode,n);
    double s=dot4(mr,mode,n);
    out[j]=sqrt(d[p]); out[n+j]=s*s/den;
  }
  free(qt); free(lt); free(q); free(a); free(l); free(mass); free(k); free(mem);
  return now_ns()-t;
}
static void dynamic_inputs(const Model *m,double *k,double *mass,double *force) {
  double *mem=zeros(m->n*m->n+144);
  double *tmp=submatrix(assemble(m,0,NULL,mem),m);
  memcpy(k,tmp,DN*DN*sizeof(*tmp)); free(tmp);
  memset(mem,0,(size_t)(m->n*m->n+144)*sizeof(*mem));
  tmp=submatrix(assemble(m,1,NULL,mem),m);
  memcpy(mass,tmp,DN*DN*sizeof(*tmp)); free(tmp); free(mem);
  double mr[DN]; mass_direction(mass,mr,DN);
  for(int i=0;i<=STEPS;++i) for(int j=0;j<DN;++j) force[i*DN+j]=((i*17%41-20)/2048.0)*mr[j];
}
static uint64_t dynamic_run(const double *k,const double *m,const double *f,double *out) {
  uint64_t t=now_ns();
  const double dt=0.01,bu=0.25*dt*dt,bv=0.5*dt;
  const int size=(STEPS+1)*DN;
  double *c=zeros(DN*DN),*eff=zeros(DN*DN),*u=out,*v=out+size,*a=out+2*size;
  for(int i=0;i<DN*DN;++i) { c[i]=0.015*m[i]+0.0002*k[i]; eff[i]=m[i]+(bv*c[i]+bu*k[i]); }
  double *l0=chol(m,DN),*l=chol(eff,DN),up[DN],vp[DN],b[DN];
  double *lt0=transpose(l0,DN),*lt=transpose(l,DN);
  solve(l0,lt0,f,a,DN);
  for(int step=1;step<=STEPS;++step) {
    int p=(step-1)*DN, q=step*DN;
    for(int j=0;j<DN;++j) { up[j]=(u[p+j]+dt*v[p+j])+bu*a[p+j]; vp[j]=v[p+j]+bv*a[p+j]; }
    for(int j=0;j<DN;++j) b[j]=(f[q+j]-dot4(k+j*DN,up,DN))-dot4(c+j*DN,vp,DN);
    solve(l,lt,b,a+q,DN);
    for(int j=0;j<DN;++j) { u[q+j]=up[j]+bu*a[q+j]; v[q+j]=vp[j]+bv*a[q+j]; }
  }
  free(lt); free(lt0); free(l); free(l0); free(eff); free(c);
  return now_ns()-t;
}
int main(int argc,char **argv) {
  if(argc!=2) return 2;
  const char *s=argv[1];
  int kind=!strcmp(s,"static") ? 0 : (!strcmp(s,"modal") ? 1 : (!strcmp(s,"dynamic") ? 2 : -1));
  if(kind<0) return 2;
  int n=kind==0 ? 2496 : (kind==1 ? 240 : 180360);
  double scale=kind==0 ? 1048576 : (kind==1 ? 65536 : 262144);
  Model m=fixture(kind==0);
  double *out=zeros(n),*k=NULL,*mass=NULL,*force=NULL;
  if(kind==2){ k=zeros(DN*DN); mass=zeros(DN*DN); force=zeros((STEPS+1)*DN); dynamic_inputs(&m,k,mass,force); }
  uint64_t dt=0;
  for(int i=0;i<2;++i) dt=kind==0 ? static_run(&m,out) : (kind==1 ? modal_run(&m,out) : dynamic_run(k,mass,force,out));
  printf("CHECK %u %d %llu\n",hash(out,n,scale,UINT32_C(2166136261)),n,(unsigned long long)dt);
  free(force); free(mass); free(k); free(out);
  return 0;
}
