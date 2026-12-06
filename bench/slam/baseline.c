/* Independent scalar C reference. Row-major dense UKF; matrix-free edge-block graph PCG. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { N = 256, E = 400, D = 3*N, P = 2000 };
static const double pi = 3.141592653589793;
static void emit(double x) { printf(" %ld", lround(x*100000)); }
static double wrap(double x) { if (x > pi) x -= 2*pi; if (x <= -pi) x += 2*pi; return x; }
static double dot(const double *a, const double *b, int n) {
    double s=0; for(int i=0;i<n;i++) s+=a[i]*b[i]; return s;
}
static void motion(const double *v, double *o) {
    o[0]=v[0]+(0.1*v[2]+0.005*v[4]); o[1]=v[1]+(0.1*v[3]+0.005*v[5]);
    o[2]=0.99*v[2]+0.1*v[4]; o[3]=0.99*v[3]+0.1*v[5];
    o[4]=0.98*v[4]+0.002*sin(0.1*v[1]); o[5]=0.98*v[5]-0.002*sin(0.1*v[0]);
}
static void observe(const double *v, double *o) { o[0]=v[0]+0.03*(v[1]*v[1]); o[1]=v[1]+0.015*sin(v[0]); }
static void points(const double *x, double p[6][6], double a[13][6]) {
    double l[6][6]={{0}}, scale=sqrt(0.7*0.7*6);
    for(int i=0;i<6;i++) for(int j=0;j<=i;j++) {
        double v=p[i][j]-dot(l[i],l[j],j); l[i][j]=i==j?sqrt(v):v/l[j][j];
    }
    for(int i=0;i<6;i++) {
        a[0][i]=x[i];
        for(int j=0;j<6;j++) { a[1+2*j][i]=x[i]+scale*l[i][j]; a[2+2*j][i]=x[i]-scale*l[i][j]; }
    }
}
static void moments(double a[13][6], int d, double noise, double *u, double cov[6][6]) {
    double off=0.5/(0.7*0.7*6), mid=1-12*off+(1-0.7*0.7+2);
    for(int j=0;j<d;j++) {
        double sum=0; for(int k=1;k<13;k+=2) sum+=off*((a[k][j]-a[0][j])+(a[k+1][j]-a[0][j]));
        u[j]=a[0][j]+sum;
    }
    for(int i=0;i<d;i++) for(int j=0;j<d;j++) {
        double v=0; for(int k=0;k<13;k++) v+=(k==0?mid:off)*((a[k][i]-u[i])*(a[k][j]-u[j]));
        cov[i][j]=v+(i==j?noise:0);
    }
}
static void ukf(void) {
    double x[6]={0.1,-0.1,0.7,0.5,0,0}, t[6]={0.2,-0.3,0.8,0.6,0.04,-0.03}, p[6][6]={{0}};
    for(int j=0;j<6;j++) p[j][j]=0.08;
    for(int i=0;i<500;i++) {
        double o[2],t1[6],a[13][6],b[13][6],u[2],v[6][6],c[6][2],k[6][2];
        motion(t,t1); memcpy(t,t1,sizeof(t)); observe(t,o); o[0]+=0.03*sin(0.17*i); o[1]+=0.025*cos(0.17*i);
        points(x,p,a); for(int j=0;j<13;j++) motion(a[j],b[j]); moments(b,6,0.0004,x,p);
        points(x,p,a); for(int j=0;j<13;j++) observe(a[j],b[j]); moments(b,2,0.0064,u,v);
        double det=v[0][0]*v[1][1]-v[0][1]*v[1][0], off=0.5/(0.7*0.7*6);
        for(int l=0;l<6;l++) {
            for(int j=0;j<2;j++) {
                c[l][j]=0; for(int h=1;h<13;h++) c[l][j]+=off*((a[h][l]-x[l])*(b[h][j]-u[j]));
            }
            k[l][0]=(c[l][0]*v[1][1]-c[l][1]*v[0][1])/det;
            k[l][1]=(c[l][1]*v[0][0]-c[l][0]*v[1][0])/det;
            x[l]+=k[l][0]*(o[0]-u[0])+k[l][1]*(o[1]-u[1]);
        }
        for(int l=0;l<6;l++) for(int j=0;j<6;j++) p[l][j]-=dot(k[l],c[j],2);
    }
    for(int j=0;j<6;j++) emit(x[j]);
    for(int j=0;j<6;j++) emit(p[j][j]);
}
static double uniform(uint32_t *s) { *s=*s*UINT32_C(1664525)+UINT32_C(1013904223); return *s/4294967296.0; }
static double range_to(double x,double y,double a,double b) { x-=a; y-=b; return sqrt(x*x+y*y); }
static void pf(void) {
    double x[P][2],y[P][2],w[P]; uint32_t seed=8391;
    for(int j=0;j<P;j++) { x[j][0]=0.01*(j%50-25); x[j][1]=0.01*(j/50-20); }
    for(int i=1;i<=200;i++) {
        double a=0.036*i,b=-0.021*i,z1=range_to(a,b,-1,-2)+0.025*sin(i*0.13),z2=range_to(a,b,9,2)+0.025*cos(i*0.17);
        double mx=-INFINITY,sum=0;
        for(int j=0;j<P;j++) {
            double u=uniform(&seed)-0.5; x[j][0]+=0.036+0.08*u; x[j][1]+=-0.021+0.06*sin(7*u);
            double d1=range_to(x[j][0],x[j][1],-1,-2)-z1,d2=range_to(x[j][0],x[j][1],9,2)-z2;
            w[j]=-50*(d1*d1+d2*d2); if(w[j]>mx) mx=w[j];
        }
        for(int j=0;j<P;j++) { w[j]=exp(w[j]-mx); sum+=w[j]; }
        if(i<200) {
            double u=uniform(&seed), c=w[0]; int k=0;
            for(int j=0;j<P;j++) { while(k<P-1 && (j+u)/P*sum>=c) c+=w[++k]; memcpy(y[j],x[k],sizeof(y[j])); }
            memcpy(x,y,sizeof(x));
        } else {
            double mean[2]={0},cov[2][2]={{0}},q=0;
            for(int j=0;j<P;j++) { w[j]/=sum; mean[0]+=w[j]*x[j][0]; mean[1]+=w[j]*x[j][1]; q+=w[j]*w[j]; }
            for(int j=0;j<P;j++) for(int u=0;u<2;u++) for(int v=0;v<2;v++) cov[u][v]+=w[j]*((x[j][u]-mean[u])*(x[j][v]-mean[v]));
            for(int j=0;j<2;j++) emit(mean[j]);
            for(int u=0;u<2;u++) for(int v=0;v<2;v++) emit(cov[u][v]);
            emit(1/q);
        }
    }
}
static void relative(const double *x,const double *y,double *z) {
    double a=y[0]-x[0],b=y[1]-x[1],c=cos(x[2]),s=sin(x[2]);
    z[0]=c*a+s*b; z[1]=c*b-s*a; z[2]=wrap(y[2]-x[2]);
}
static void perturb(double *p,int j,double noise) {
    p[0]+=noise*sin(0.73*j); p[1]+=noise*cos(1.13*j); p[2]=wrap(p[2]+0.4*noise*sin(0.29*j));
}
typedef struct { int ids[6]; double z[3], h[6][6]; } Edge;
static double linearize(const double *x, Edge *e, double *rhs, double *diag) {
    const double *p=x+e->ids[0], *q=x+e->ids[3], *z=e->z;
    double u[3]; relative(p,q,u);
    double cz=cos(z[2]),sz=sin(z[2]),v=u[0]-z[0],w=u[1]-z[1];
    double a=cz*v+sz*w,b=cz*w-sz*v,d=wrap(u[2]-z[2]),h=0.5*d,t=d*d;
    double c,dc;
    if(fabs(d)<0.01) { c=1-t*(1./12+t*(1./720+t/30240)); dc=-d*(1./6+t*(1./180+t/5040)); }
    else { double s=sin(h),cot=cos(h)/s; c=h*cot; dc=0.5*(cot-h/(s*s)); }
    double r[]={c*a+h*b,c*b-h*a,d}, weight[]={4,4,16};
    if(rhs) {
        double cp=cos(p[2]+z[2]),sp=sin(p[2]+z[2]);
        double g=c*cp-h*sp,j=c*sp+h*cp,k=dc*a+0.5*b,l=dc*b-0.5*a;
        double tx=cz*u[1]-sz*u[0],ty=-cz*u[0]-sz*u[1];
        double J[3][6]={{-g,-j,c*tx+h*ty-k,g,j,k},{j,-g,c*ty-h*tx-l,-j,g,l},{0,0,-1,0,0,1}};
        for(int i=0;i<6;i++) if(e->ids[i]>=3) {
            for(int s=0;s<3;s++) { rhs[e->ids[i]]-=weight[s]*J[s][i]*r[s]; diag[e->ids[i]]+=weight[s]*J[s][i]*J[s][i]; }
            for(int j0=0;j0<6;j0++) {
                double v0=0;
                if(e->ids[j0]>=3) for(int s=0;s<3;s++) v0+=weight[s]*J[s][i]*J[s][j0];
                e->h[i][j0]=v0;
            }
        }
    }
    return 4*(r[0]*r[0]+r[1]*r[1])+16*r[2]*r[2];
}
static double objective(const double *x, Edge *edges, double *b, double *d) {
    double chi=0; for(int j=0;j<E;j++) chi+=linearize(x,&edges[j],b,d); return chi;
}
static void apply(const Edge *es, const double *p, const double *d, double *q, double l) {
    for(int i=0;i<D;i++) q[i]=l*d[i]*p[i];
    for(int k=0;k<E;k++) for(int i=0;i<6;i++) if(es[k].ids[i]>=3) {
        double sum=0; for(int j=0;j<6;j++) sum+=es[k].h[i][j]*p[es[k].ids[j]]; q[es[k].ids[i]]+=sum;
    }
}
static void solve(const Edge *e, const double *b, const double *d, double l, double *x) {
    double r[D]={0},p[D]={0},q[D],v[D]={0};
    for(int i=3;i<D;i++) { r[i]=b[i]; p[i]=r[i]/((1+l)*d[i]); }
    double rz=dot(r,p,D), tol=1e-24*dot(b,b,D);
    for(int k=0;k<2048 && rz>0;k++) {
        apply(e,p,d,q,l); double a=rz/dot(p,q,D);
        for(int i=3;i<D;i++) { x[i]+=a*p[i]; r[i]-=a*q[i]; }
        if(dot(r,r,D)<=tol) break;
        for(int i=3;i<D;i++) v[i]=r[i]/((1+l)*d[i]);
        double nr=dot(r,v,D), beta=nr/rz; rz=nr;
        for(int i=3;i<D;i++) p[i]=v[i]+beta*p[i];
    }
}
static void graph(void) {
    double truth[D],x[D],lambda=1e-5; Edge edges[E]={0};
    for(int i=0;i<N;i++) {
        double a=2*pi*((double)i/N); truth[3*i]=6*cos(a); truth[3*i+1]=6*sin(a); truth[3*i+2]=wrap(a+pi/2);
        memcpy(x+3*i,truth+3*i,3*sizeof(double)); if(i) perturb(x+3*i,i,0.55);
    }
    for(int i=0;i<E;i++) {
        int a=i%N,b=(a+(i<N?1:N/4))%N;
        for(int j=0;j<3;j++) { edges[i].ids[j]=3*a+j; edges[i].ids[j+3]=3*b+j; }
        relative(truth+3*a,truth+3*b,edges[i].z); perturb(edges[i].z,i+1,0.005);
    }
    double cost=objective(x,edges,NULL,NULL);
    for(int k=0;k<10;k++) {
        double b[D]={0},d[D]={0},dx[D]={0},trial[D];
        objective(x,edges,b,d); solve(edges,b,d,lambda,dx);
        for(int i=0;i<D;i++) trial[i]=i%3==2?wrap(x[i]+dx[i]):x[i]+dx[i];
        double c=objective(trial,edges,NULL,NULL);
        if(c<cost) { memcpy(x,trial,sizeof x); cost=c; lambda*=0.25; } else lambda*=8;
    }
    emit(cost); for(int i=0;i<D;i++) emit(x[i]);
}
int main(int argc,char **argv) {
    if(argc!=2) return 2;
    printf("CHECK");
    if(!strcmp(argv[1],"ukf")) ukf(); else if(!strcmp(argv[1],"pf")) pf(); else if(!strcmp(argv[1],"graph")) graph(); else return 2;
    puts(""); return 0;
}
