/* Independent reference: stable counting COO->CSR, zero-trace elimination, Jacobi/SSOR PCG. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const double Q[7][3] = {
    {1./3,1./3,0.1125}, {0.47014206410511509,0.47014206410511509,0.06619707639425309},
    {0.05971587178976982,0.47014206410511509,0.06619707639425309},
    {0.47014206410511509,0.05971587178976982,0.06619707639425309},
    {0.10128650732345634,0.10128650732345634,0.062969590272413576},
    {0.79742698535308732,0.10128650732345634,0.062969590272413576},
    {0.10128650732345634,0.79742698535308732,0.062969590272413576},
};
static const double T[3] = {0.11270166537925831,0.5,0.88729833462074169};
static const double W[3] = {5./18,4./9,5./18};

typedef struct { int64_t i,j; double v; } Triplet;
typedef struct { int32_t *ptr,*col,*diag; double *val,*rhs; int n; } System;
typedef struct { double *x, rel; int n; } Answer;

static void *mem(size_t n, size_t w) {
    void *p=calloc(n,w); if (!p) abort(); return p;
}
#define NEW(n,T) ((T *)mem((size_t)(n),sizeof(T)))

/* Stable indirect counting sort, first by column, then by row. */
static void count_sort(const Triplet *a, Triplet *dst, int nz, int n, int row) {
    int32_t *count=NEW(n+1,int32_t);
    for(int k=0;k<nz;k++) count[(row?a[k].i:a[k].j)+1]++;
    for(int i=0;i<n;i++) count[i+1]+=count[i];
    for(int k=0;k<nz;k++) dst[count[row?a[k].i:a[k].j]++]=a[k];
    free(count);
}

/* Merges duplicates and eliminates homogeneous constraints, retaining identity rows. */
static System compress(Triplet *coo, int nz, int n, const uint8_t *fixed, double *rhs) {
    Triplet *tmp=NEW(nz,Triplet);
    count_sort(coo,tmp,nz,n,0); count_sort(tmp,coo,nz,n,1); free(tmp);
    System a={NEW(n+1,int32_t),NEW(nz,int32_t),NEW(n,int32_t),NEW(nz,double),rhs,n};
    int k=0,w=0;
    for(int i=0;i<n;i++) {
        a.diag[i]=-1;
        while(k<nz && coo[k].i==i) {
            int j=(int)coo[k].j; double v=coo[k++].v;
            while(k<nz && coo[k].i==i && coo[k].j==j) v+=coo[k++].v;
            if(i==j) a.diag[i]=w;
            if(i==j || (!fixed[i] && !fixed[j] && v!=0.0)) {
                a.col[w]=j; a.val[w++]=fixed[i]?1.0:v;
            }
        }
        if(a.diag[i]<0 || !(a.val[a.diag[i]]>0)) abort();
        if(fixed[i]) rhs[i]=0;
        a.ptr[i+1]=w;
    }
    return a;
}

/* Rotated reference gradients and the shared seven-point integration. */
static void element(double xy[6][2], int p2, int elastic, double *mat, double *load) {
    double ax=xy[1][0]-xy[0][0], ay=xy[1][1]-xy[0][1], bx=xy[2][0]-xy[0][0], by=xy[2][1]-xy[0][1];
    double det=ax*by-ay*bx;
    if(!(det>0)) abort();
    double gx[6]={(ay-by)/det,by/det,-ay/det}, gy[6]={(bx-ax)/det,-bx/det,ax/det};
    if(elastic) {
        const double e=1000.0, nu=0.3, d=e/((1+nu)*(1-nu)), mu=(0.5*e)/(1+nu);
        for(int i=0;i<6;i++) for(int j=i;j<6;j++) {
            int a=i/2,b=j/2,p=i%2,q=j%2;
            double u=(p?gy:gx)[a]*(q?gy:gx)[b], v=(p?gx:gy)[a]*(q?gx:gy)[b];
            mat[i*6+j]=mat[j*6+i]=0.5*det*((p==q?d:d*nu)*u+mu*v);
        }
    } else if(!p2) {
        double k=0;
        for(int q=0;q<7;q++) {
            double r=Q[q][0],s=Q[q][1],w=det*Q[q][2];
            k+=w; load[0]+=w*(1-(r+s)); load[1]+=w*r; load[2]+=w*s;
        }
        for(int i=0;i<3;i++) for(int j=i;j<3;j++)
            mat[i*3+j]=mat[j*3+i]=k*(gx[i]*gx[j]+gy[i]*gy[j]);
    } else {
        for(int q=0;q<7;q++) {
            double r=Q[q][0],s=Q[q][1],w=det*Q[q][2], l[3]={1-(r+s),r,s};
            double x[6],y[6],v[6];
            for(int i=0;i<3;i++) {
                int j=(i+1)%3; double z=4*l[i]-1;
                v[i]=l[i]*(2*l[i]-1); x[i]=z*gx[i]; y[i]=z*gy[i];
                v[i+3]=4*(l[i]*l[j]); x[i+3]=4*(l[j]*gx[i]+l[i]*gx[j]); y[i+3]=4*(l[j]*gy[i]+l[i]*gy[j]);
            }
            for(int i=0;i<6;i++) {
                load[i]+=w*v[i];
                for(int j=i;j<6;j++) { mat[i*6+j]+=w*(x[i]*x[j]+y[i]*y[j]); mat[j*6+i]=mat[i*6+j]; }
            }
        }
    }
}

/* Builds the same ordered mesh, creates one midpoint on first edge incidence, and emits the element blocks. */
static System assemble(int work) {
    int p2=work==1, elastic=work==2, nx=p2||elastic?64:128, ny=elastic?32:nx;
    int w=p2||elastic?6:3, d=elastic?2:1, n0=(nx+1)*(ny+1), nodes=p2?(2*nx+1)*(2*ny+1):n0;
    int n=nodes*d, k=0, next=n0, ne=2*nx*ny;
    int edge_width=d*(p2?3:2), total=ne*w*w+2*(nx+ny)*edge_width*edge_width;
    double (*xy)[2]=mem(nodes,sizeof(*xy));
    int32_t *tri=NEW(ne*(p2?6:3),int32_t), *seen=NEW(3*n0,int32_t);
    uint8_t *fixed=NEW(n,uint8_t); double *b=NEW(n,double);
    Triplet *coo=NEW(total,Triplet);
    int width=p2?6:3;
    for(int j=0;j<=ny;j++) for(int i=0;i<=nx;i++) {
        int a=j*(nx+1)+i;
        xy[a][0]=(double)i/nx*(elastic?4.0:1.0); xy[a][1]=(double)j/ny-(elastic?0.5:0.0);
    }
    for(int j=0,e=0;j<ny;j++) for(int i=0;i<nx;i++) {
        int a=j*(nx+1)+i,b=a+1,c=b+nx,v=c+1;
        int ids[2][3]={{a,b,v},{a,v,c}};
        for(int t=0;t<2;t++,e++) for(int q=0;q<3;q++) {
            int u=ids[t][q],v=ids[t][(q+1)%3]; tri[e*width+q]=u;
            if(p2) {
                int lo=u<v?u:v, hi=u<v?v:u, delta=hi-lo;
                int pos=lo+n0*(delta==1?0:delta==nx+1?1:2);
                if(!seen[pos]) { seen[pos]=next; xy[next][0]=0.5*(xy[u][0]+xy[v][0]); xy[next++][1]=0.5*(xy[u][1]+xy[v][1]); }
                tri[e*width+3+q]=seen[pos];
            }
        }
    }
    if(next!=nodes) abort();
    for(int i=0;i<nodes;i++) for(int c=0;c<d;c++)
        fixed[d*i+c]=xy[i][0]==0.0||(!elastic&&(xy[i][0]==1.0||xy[i][1]==0.0||xy[i][1]==1.0));
    for(int e=0;e<ne;e++) {
        double coords[6][2]={{0}}, a[36]={0}, r[6]={0}; int id[6];
        for(int q=0;q<3;q++) memcpy(coords[q],xy[tri[e*width+q]],sizeof(coords[q]));
        for(int i=0;i<w;i++) id[i]=tri[e*width+i/d]*d+i%d;
        element(coords,p2,elastic,a,r);
        for(int i=0;i<w;i++) { b[id[i]]+=r[i]; for(int j=0;j<w;j++) coo[k++]=(Triplet){id[i],id[j],a[i*w+j]}; }
    }
    for(int e=0;e<ne;e++) for(int q=0;q<3;q++) {
        int u=tri[e*width+q],v=tri[e*width+(q+1)%3],id[4];
        double x=xy[u][0],y=xy[u][1],vx=xy[v][0],vy=xy[v][1];
        if(!((x==vx&&(x==0||x==(elastic?4:1)))||(y==vy&&(y==(elastic?-0.5:0)||y==(elastic?0.5:1))))) continue;
        for(int i=0;i<edge_width;i++) {
            int h=i/d, z=h==0?u:h==1?v:tri[e*width+3+q]; id[i]=d*z+i%d;
        }
        for(int i=0;i<edge_width;i++) for(int j=0;j<edge_width;j++) coo[k++]=(Triplet){id[i],id[j],0};
        if(elastic && x==4 && vx==4) for(int j=0;j<3;j++) {
            double yy=y+T[j]*(vy-y), ww=fabs(vy-y)*W[j], load=-6*(0.25-yy*yy);
            b[id[1]]+=ww*(load*(1-T[j])); b[id[3]]+=ww*(load*T[j]);
        }
    }
    if(k!=total) abort();
    System a=compress(coo,k,n,fixed,b);
    free(coo);free(xy);free(tri);free(seen);free(fixed); return a;
}

static double dot(const double *a,const double *b,int n) {
    double s=0; for(int i=0;i<n;i++) s+=a[i]*b[i]; return s;
}
static void mul(const System *a,const double *x,double *q) {
    for(int i=0;i<a->n;i++) { double s=0; for(int k=a->ptr[i];k<a->ptr[i+1];k++) s+=a->val[k]*x[a->col[k]]; q[i]=s; }
}
static void pre(const System *a,const double *r,double *z,int ssor) {
    for(int i=0;i<a->n;i++) {
        double s=r[i];
        if(ssor) for(int k=a->ptr[i];k<a->diag[i];k++) s-=a->val[k]*z[a->col[k]];
        z[i]=s/a->val[a->diag[i]];
    }
    if(ssor) for(int i=a->n-1;i>=0;i--) {
        double d=a->val[a->diag[i]],s=d*z[i];
        for(int k=a->ptr[i+1]-1;k>a->diag[i];k--) s-=a->val[k]*z[a->col[k]];
        z[i]=s/d;
    }
}

/* Zero start. Restart on the true residual if the recursive norm understates it. */
static Answer solve(int work) {
    System a=assemble(work); int n=a.n, ssor=work==0;
    double *x=NEW(n,double),*r=NEW(n,double),*p=NEW(n,double),*q=NEW(n,double),*z=NEW(n,double);
    memcpy(r,a.rhs,(size_t)n*sizeof(double));
    double nb=sqrt(dot(r,r,n)), rel=1;
    pre(&a,r,p,ssor); double rz=dot(r,p,n);
    for(int it=0;it<10000;it++) {
        mul(&a,p,q); double alpha=rz/dot(p,q,n);
        for(int i=0;i<n;i++) { x[i]+=alpha*p[i]; r[i]-=alpha*q[i]; }
        if(sqrt(dot(r,r,n))/nb<=1e-10) {
            mul(&a,x,q); for(int i=0;i<n;i++) r[i]=a.rhs[i]-q[i];
            rel=sqrt(dot(r,r,n))/nb; if(rel<=1e-10) break;
            pre(&a,r,p,ssor); rz=dot(r,p,n); continue;
        }
        pre(&a,r,z,ssor); double next=dot(r,z,n), beta=next/rz;
        for(int i=0;i<n;i++) p[i]=z[i]+beta*p[i];
        rz=next;
    }
    if(!(rel<=1e-10)) abort();
    free(a.ptr);free(a.col);free(a.diag);free(a.val);free(a.rhs);free(r);free(p);free(q);free(z);
    return (Answer){x,rel,n};
}
static double milliseconds(void) {
    struct timespec ts; if(clock_gettime(CLOCK_MONOTONIC,&ts)) abort(); return 1e3*ts.tv_sec+1e-6*ts.tv_nsec;
}
int main(int argc,char **argv) {
    if(argc!=2) return 2;
    int w=!strcmp(argv[1],"p1")?0:!strcmp(argv[1],"p2")?1:!strcmp(argv[1],"elastic")?2:-1;
    if(w<0) return 2;
    for(int i=0;i<2;i++) { Answer z=solve(w); free(z.x); }
    double start=milliseconds(); Answer z=solve(w); double ms=milliseconds()-start;
    double s=0,t=0,q=0;
    for(int i=0;i<z.n;i++) { double x=z.x[i]; s+=x; t+=x*(1+i%101); q+=x*x; }
    printf("%.9f %lld:%lld:%lld %.17g\n",ms,llround(1e7*s/z.n),llround(1e7*t/z.n),llround(1e7*q/z.n),z.rel);
    free(z.x);return 0;
}
