/* Matched binary64 image-source, transfer-matrix, and array kernels. */
#define _POSIX_C_SOURCE 200809L
#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const double pi = 3.141592653589793;
static int abs_i(int x) { return x < 0 ? -x : x; }

static void rir(double *h) {
    const double L[3] = {8,6,4}, src[3] = {1.27,2.31,1.89}, mic[3] = {5.31,3.81,2.3};
    const double r[3][2] = {{.71,.87},{.66,.74},{.70,.82}};
    double p[3][2][8], a[3][25], delta[3][25];
    for (int d=0; d<3; ++d) {
        for (int side=0; side<2; ++side) {
            p[d][side][0]=1;
            for (int j=1;j<8;++j) p[d][side][j]=p[d][side][j-1]*r[d][side];
        }
        for (int j=-12;j<=12;++j) {
            const int n=abs_i(j), low=(n+(j<0 ? 1 : 0))/2;
            a[d][j+12]=p[d][0][low]*p[d][1][n-low];
            delta[d][j+12]=(j&1) ? (j+1)*L[d]-(src[d]+mic[d]) : j*L[d]+(src[d]-mic[d]);
        }
    }
    for (int i=-12;i<=12;++i) {
        int r1=12-abs_i(i);
        for(int j=-r1;j<=r1;++j) {
            int r2=r1-abs_i(j);
            for(int k=-r2;k<=r2;++k) {
                double x=delta[0][i+12],y=delta[1][j+12],z=delta[2][k+12];
                double scale=fmax(fabs(x),fmax(fabs(y),fabs(z)));
                x/=scale;y/=scale;z/=scale;
                const double d=scale*sqrt(x*x+y*y+z*z), delay=(d/343)*48000;
                if (delay>16383) continue;
                const double gain=(a[0][i+12]*a[1][j+12]*a[2][k+12])/(4*pi*d);
                const int base=(int)delay;
                const double u=delay-base, s=sin(pi*fmin(u,1-u))/pi;
                if(u==0) { h[base]+=gain;continue; }
                for(int n=base-7;n<=base+8;++n) if(n>=0&&n<16384) {
                    int t=n-base; double v=t-u;
                    h[n]+=gain*((t&1 ? s : -s)/v)*(.5*(1+cos(pi*v/8)));
                }
            }
        }
    }
}

typedef struct {double a,b,c,d,s;} Matrix;

static Matrix compose(Matrix x,Matrix y) {
    return (Matrix){x.a*y.a-x.b*y.c,x.a*y.b+x.b*y.d,x.c*y.a+x.d*y.c,-x.c*y.b+x.d*y.d,x.s*y.s};
}

static void sweep(double *out) {
    const double z0=343/.02;
    for(int i=0;i<4000;++i) {
        const double freq=50+.75*i;
        Matrix m={1,0,0,1,1};
        for(int j=0;j<8;++j) {
            const int stub=(j==3);
            const double len=stub?.217:(.075+.011*j), area=stub?.009:(.02+.001*j), z=343/area;
            const double x=(freq/(343/(4*len)))*(pi/2), c=cos(x), s=sin(x);
            Matrix b=stub?(Matrix){fabs(c),0,(c<0?-s:s)/z,fabs(c),fabs(c)}:(Matrix){c,z*s,s/z,c,1};
            m=compose(m,b);
        }
        out[i]=20*log10(.5*hypot(m.a+m.d,m.b/z0+m.c*z0)/m.s);
    }
}

static void fft(double complex *x,int n,int inv) {
    for(int i=1,j=0;i<n;++i) {
        int b=n>>1;for(;j&b;b>>=1) j^=b;j^=b;
        if(i<j){double complex tmp=x[i];x[i]=x[j];x[j]=tmp;}
    }
    for(int l=2;l<=n;l*=2) {
        double z=(inv?2:-2)*pi/l;const double complex w=cos(z)+I*sin(z);
        for(int j=0;j<n;j+=l) {
            double complex t=1;
            for(int k=0;k<l/2;++k) {
                const int p=j+k,q=p+l/2;const double complex a=x[p],b=x[q]*t;
                x[p]=a+b;x[q]=a-b;t*=w;
            }
        }
    }
}

static double sample(int n,int frame) {
    return (((n*11939)^(n*n*733+frame*517))&1023)/512.0-1;
}

static double gcc(int f,int ch) {
    double complex x[1024],y[1024],p[4096]={0};const int d=5+(3*f+2*ch)%13;
    for(int i=0;i<1024;++i){x[i]=sample(i,f);y[i]=.74*sample((i-d)&1023,f)+.26*sample((i-d-1)&1023,f);}
    fft(x,1024,0);fft(y,1024,0);
    double mx=0;for(int j=0;j<=512;++j) mx=fmax(mx,cabs(x[j])*cabs(y[j]));
    for(int j=0;j<=512;++j) {
        double complex z=conj(x[j])*y[j]; const double a=cabs(z);
        if(a<=mx*1e-12) continue;
        p[j]=z/a;if(j==512) p[j]=.5*creal(p[j]);
        if(j>0) p[4096-j]=conj(p[j]);
    }
    fft(p,4096,1);
    int j=-128;for(int i=-127;i<=128;++i) if(creal(p[i&4095])>creal(p[j&4095])) j=i;
    if(abs_i(j)==128)return j/4.0;
    const double l=creal(p[(j-1)&4095]),mid=creal(p[j&4095]),r=creal(p[(j+1)&4095]);
    return (j+.5*(l-r)/((l-mid)+(r-mid)))/4;
}

static double complex hdot(const double complex *x,const double complex *y) {
    double complex z=0;for(int i=0;i<8;++i)z+=conj(x[i])*y[i];return z;
}

static void steer(double complex *x,double f,double dir) {
    for(int i=0;i<8;++i){double p=(2*pi*(f/343))*(.085*i*dir);x[i]=cos(p)+I*sin(p);}
}

static void music(double *out,int frame,double freq) {
    double complex a[8],b[8],p[8],q[8];
    steer(a,freq,-.194+.001*(frame%7));steer(b,freq,.257-.001*(frame%5));
    for(int j=0;j<8;++j){p[j]=a[j]+.25*b[j];q[j]=.4*a[j]-.7*b[j];}
    double s=sqrt(creal(hdot(p,p)));for(int j=0;j<8;++j)p[j]/=s;
    double complex c=hdot(p,q);for(int j=0;j<8;++j)q[j]-=p[j]*c;
    s=sqrt(creal(hdot(q,q)));for(int j=0;j<8;++j)q[j]/=s;
    for(int i=0;i<41;++i) {
        steer(a,freq,-.5+.025*i);c=hdot(p,a);for(int j=0;j<8;++j)a[j]-=p[j]*c;
        c=hdot(q,a);for(int j=0;j<8;++j)a[j]-=q[j]*c;
        out[i]=1/fmax(1e-28,creal(hdot(a,a)));
    }
}

static void array(double *out) {
    for(int f=0;f<50;++f){
        for(int ch=0;ch<7;++ch) out[89*f+ch]=gcc(f,ch);
        music(out+89*f+7,f,950);music(out+89*f+48,f,1700);
    }
}

static double ms(void){struct timespec t; if(clock_gettime(CLOCK_MONOTONIC,&t)!=0) abort(); return 1e3*t.tv_sec+1e-6*t.tv_nsec;}

int main(int argc,char **argv) {
    if(argc!=2) return 2;
    double out[16384]={0};int n;double begin=ms();
    if(!strcmp(argv[1],"rir")){n=16384;rir(out);}
    else if(!strcmp(argv[1],"duct")){n=4000;sweep(out);}
    else if(!strcmp(argv[1],"array")){n=4450;array(out);}
    else return 2;
    const double t=ms()-begin;uint32_t h=UINT32_C(2166136261);
    for(int i=0;i<n;++i){double v=out[i];if(!isfinite(v))return 3;int32_t q=(int32_t)round(v/(1+fabs(v))*1e7);h=(h^(uint32_t)q)*UINT32_C(16777619);}
    printf("%.9f %u\n",t,(unsigned)h);return 0;
}
