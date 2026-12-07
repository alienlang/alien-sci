/* Independent C arm for the survival workloads. All designs and workspaces are packed row-major. */
#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define P 14
#define NML 50000
#define NKM 200000

typedef struct { int n,p; double *t,*x; int *e,*g; } Data;
static void *buf(size_t n, size_t w) { void *x=calloc(n,w); assert(x); return x; }
static uint32_t hash(uint32_t i,uint32_t salt) {
    uint32_t x=i*1664525u+salt*1013904223u;
    x=(x^(x>>16))*1664525u;
    return x^(x>>13);
}
static Data data(int n,int p,int kind) {
    Data d={n,p,buf(n,sizeof(double)),buf((size_t)n*(p?p:1),sizeof(double)),buf(n,sizeof(int)),buf(n,sizeof(int))};
    for(int i=0;i<n;++i) {
        d.t[i]=kind==2 ? 1.+(double)(hash(i,7)%10000)/1000. : 1.+hash(i,1)%(kind==0?32768:6250);
        d.e[i]=hash(i,2)%5<3; d.g[i]=hash(i,3)%2;
        for(int j=0;j<p;++j) d.x[i*p+j]=((int)(hash(i*p+j,4)%2048)-1024)/1024.;
    }
    return d;
}
static void drop(Data d) { free(d.t); free(d.x); free(d.e); free(d.g); }
static int min(int a,int b) { return a<b?a:b; }
static int *order(const double *t,int n) {
    int *a=buf(n,sizeof(int)),*b=buf(n,sizeof(int));
    for(int i=0;i<n;++i) a[i]=i;
    for(int w=1;w<n;w*=2) {
        for(int k=0;k<n;k+=2*w) {
            int mid=min(k+w,n),end=min(k+2*w,n),i=k,j=mid;
            for(int u=k;u<end;++u) b[u]=(i<mid&&(j==end||t[a[i]]<=t[a[j]]))?a[i++]:a[j++];
        }
        int *q=a; a=b; b=q;
    }
    free(b); return a;
}
static int tie_end(Data d,const int *o,int i) {
    double t=d.t[o[i++]];
    while(i<d.n&&d.t[o[i]]==t) ++i;
    return i;
}
static int tie_start(Data d,const int *o,int i) {
    double t=d.t[o[--i]];
    while(i>0&&d.t[o[i-1]]==t) --i;
    return i;
}
static int64_t rounded(double x) { assert(isfinite(x)); return (int64_t)floor(1.e8*x+0.5); }
static double curve(Data d) {
    int *o=order(d.t,d.n);
    double sv=1.,v=0.,sum=0.; int nr=0;
    for(int i=0;i<d.n;) {
        int end=tie_end(d,o,i),k=i;
        while(k<end&&!d.e[o[k]]) ++k;
        nr+=k<end; i=end;
    }
    double *table=buf((size_t)nr*7,sizeof(double)); int row=0;
    for(int i=0;i<d.n;) {
        int j=tie_end(d,o,i),de=0;
        for(int k=i;k<j;++k) de+=d.e[o[k]];
        if(de) {
            double n=d.n-i,f=de/n;
            sv*=1.-f; v=de==n ? 0. : v+f/(n-de);
            double lo=sv,hi=sv;
            if(sv>0.&&sv<1.) {
                double ls=-log(sv),z=log(ls),w=1.959963984540054*sqrt(v)/ls;
                lo=exp(-exp(z+w)); hi=exp(-exp(z-w));
            }
            int k=7*row++;
            table[k]=d.t[o[i]]; table[k+1]=n; table[k+2]=de; table[k+3]=sv;
            table[k+4]=sv*sv*v; table[k+5]=lo; table[k+6]=hi;
        }
        i=j;
    }
    for(int i=0;i<row*7;i+=7) sum+=table[i+3]+table[i+4]+table[i+5]+table[i+6];
    free(o); free(table); return sum/nr;
}
static double logrank(Data d) {
    int *o=order(d.t,d.n),r=0;
    for(int i=0;i<d.n;++i) r+=!d.g[i];
    double u=0.,v=0.;
    for(int i=0;i<d.n;) {
        int j=tie_end(d,o,i),de=0,d0=0,r0=0;
        for(int k=i;k<j;++k) { int z=o[k]; de+=d.e[z]; r0+=!d.g[z]; d0+=d.e[z]&&!d.g[z]; }
        double n=d.n-i;
        if(de&&de<n) { double f=r/n; u+=d0-f*de; v+=(de*((n-de)/(n-1.)))*(f*(1.-f)); }
        r-=r0; i=j;
    }
    free(o); const double stat=u*u/v; return stat+erfc(sqrt(stat*.5));
}
static void step(double *b,const double *g,const double *h,int p) {
    double l[P*P]={0.},u[P],v[P];
    for(int i=0;i<p;++i) for(int j=0;j<=i;++j) {
        double s=h[i*p+j];
        for(int k=0;k<j;++k) s-=l[i*p+k]*l[j*p+k];
        if(i==j) { assert(s>0.); l[i*p+j]=sqrt(s); }
        else l[i*p+j]=s/l[j*p+j];
    }
    for(int i=0;i<p;++i) { double z=g[i]; for(int j=0;j<i;++j) z-=l[i*p+j]*u[j]; u[i]=z/l[i*p+i]; }
    for(int i=p-1;i>=0;--i) { double z=u[i]; for(int j=i+1;j<p;++j) z-=l[j*p+i]*v[j]; v[i]=z/l[i*p+i]; b[i]+=v[i]; }
}
static double dot(const double *a,const double *b,int p,double s) {
    for(int j=0;j<p;++j) s+=a[j]*b[j];
    return s;
}
static void moment(double *a,const double *x,int p,double w) {
    a[0]+=w;
    for(int i=0;i<p;++i) { double z=w*x[i]; a[1+i]+=z; for(int j=0;j<=i;++j) a[1+p+i*p+j]+=z*x[j]; }
}
static double mixture(const double *a,const double *b,int i,double f) { return a[i]+f*b[i]; }
static double cox(Data d) {
    int *o=order(d.t,d.n),p=d.p,lanes=1+p+p*p;
    double *eta=buf(d.n,sizeof(double)),b[P]={0.};
    for(int it=0;it<10;++it) {
        double g[P]={0.},h[P*P]={0.},risk[1+P+P*P]={0.},ll=0.;
        for(int i=0;i<d.n;++i) eta[i]=dot(d.x+i*p,b,p,0.);
        double shift=eta[o[d.n-1]];
        for(int end=d.n;end>0;) {
            int beg=tie_start(d,o,end),de=0;
            double s=shift,death[1+P+P*P]={0.};
            for(int k=beg;k<end;++k) if(eta[o[k]]>s) s=eta[o[k]];
            if(s!=shift) { double w=exp(shift-s); for(int j=0;j<lanes;++j) risk[j]*=w; shift=s; }
            for(int k=beg;k<end;++k) {
                int id=o[k]; const double *x=d.x+id*p;
                moment(d.e[id]?death:risk,x,p,exp(eta[id]-s));
                if(d.e[id]) { ++de; ll+=eta[id]-s; for(int i=0;i<p;++i) g[i]+=x[i]; }
            }
            for(int k=0;k<de;++k) {
                double f=(double)(de-k)/de,den=mixture(risk,death,0,f);
                ll-=log(den);
                for(int i=0;i<p;++i) {
                    double x=mixture(risk,death,1+i,f)/den; g[i]-=x;
                    for(int j=0;j<=i;++j) h[i*p+j]+=mixture(risk,death,1+p+i*p+j,f)/den-x*(mixture(risk,death,1+j,f)/den);
                }
            }
            for(int j=0;j<lanes;++j) risk[j]+=death[j];
            end=beg;
        }
        for(int j=0;j<p;++j) { ll-=.25*b[j]*b[j]; g[j]-=.5*b[j]; h[j*p+j]+=.5; }
        assert(isfinite(ll)); step(b,g,h,p);
    }
    free(eta); free(o);
    double sum=0.; for(int i=0;i<p;++i) sum+=(i+1)*b[i]; return sum;
}
static void insert(int *f,int k,int n) { for(;k<n;k+=k&-k) ++f[k]; }
static int count(const int *f,int k) { int a=0; for(;k;k&=k-1) a+=f[k]; return a; }
static double concordance(Data d,const double *s) {
    int *o=order(s,d.n),*r=buf(d.n,sizeof(int)),k=0;
    for(int i=0;i<d.n;++i) { if(!i||s[o[i]]!=s[o[i-1]]) ++k; r[o[i]]=k; }
    free(o); o=order(d.t,d.n); int *f=buf(k+1,sizeof(int));
    int64_t y=0,a=0; int later=0;
    for(int end=d.n;end>0;) {
        int beg=tie_start(d,o,end),de=0;
        for(int j=beg;j<end;++j) if(!d.e[o[j]]) { insert(f,r[o[j]],k+1); ++later; }
        for(int j=beg;j<end;++j) if(d.e[o[j]]) { int z=r[o[j]]; y+=count(f,z)+count(f,z-1); ++de; }
        a+=(int64_t)de*later; later+=de;
        for(int j=beg;j<end;++j) if(d.e[o[j]]) insert(f,r[o[j]],k+1);
        end=beg;
    }
    free(o); free(r); free(f); assert(a); return (double)y/(2.*(double)a);
}
static double aft(Data d) {
    int p=d.p,q=p+2;
    double *y=buf(d.n,sizeof(double)),b[P]={0.},v=0.;
    for(int i=0;i<d.n;++i) { y[i]=log(d.t[i]); b[0]+=y[i]; }
    b[0]/=d.n;
    for(int i=0;i<d.n;++i) { double w=y[i]-b[0]; v+=w*w; }
    b[0]+=.4; b[q-1]=log(fmax(.25,sqrt(v/d.n)));
    for(int it=0;it<10;++it) {
        double g[P]={0.},h[P*P]={0.},ll=0.,r=exp(-b[q-1]);
        for(int i=0;i<d.n;++i) {
            const double *x=d.x+i*p;
            double z=(y[i]-dot(x,b+1,p,b[0]))*r,e=d.e[i],w=exp(z),u=e-w,a=u-w*z;
            double mm=r*w*r,ml=-r*a,ss=-z*a;
            ll+=e*z-w-e*(b[q-1]+y[i]);
            for(int j=0;j<q;++j) {
                double xj=j==0?1.:j==q-1?0.:x[j-1];
                g[j]+=j==q-1?-z*u-e:-r*u*xj;
                for(int k=0;k<=j;++k) {
                    double xk=k==0?1.:k==q-1?0.:x[k-1];
                    h[j*q+k]+=j==q-1?(k==q-1?ss:ml*xk):k==q-1?ml*xj:mm*(xj*xk);
                }
            }
        }
        assert(isfinite(ll)); step(b,g,h,q);
    }
    for(int i=0;i<d.n;++i) y[i]=-dot(d.x+i*p,b+1,p,b[0]);
    double sum=concordance(d,y); free(y);
    for(int i=0;i<q;++i) sum+=(i+1)*b[i];
    return sum;
}
static int64_t ns(void) { struct timespec t; assert(!clock_gettime(CLOCK_MONOTONIC,&t)); return 1000000000LL*t.tv_sec+t.tv_nsec; }
int main(void) {
    Data a=data(NKM,0,0),b=data(NML,12,1),c=data(NML,8,2);
    int64_t t=ns(); double v=curve(a),r=logrank(a); int64_t k=ns();
    double u=cox(b); int64_t x=ns(); double z=aft(c); int64_t y=ns();
    printf("%lld %lld %lld %lld %lld %lld\n",(long long)(k-t),(long long)(x-k),(long long)(y-x),
           (long long)rounded(v+r),(long long)rounded(u),(long long)rounded(z));
    drop(a); drop(b); drop(c); return 0;
}
