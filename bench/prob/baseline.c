/* Independent probability-space/splitmix reference for the six-language benchmark. */
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { K = 32, T = 50000, D = 10, DRAWS = 5000, MAXF = 128 };
static long long quant(double x) { return (long long)(x * 100000.0); }
static int obs(int t) { return (7*t + t/13) % 8; }
static void table(double *out, int n, int em) {
    for (int i=0; i<K; ++i) {
        int sum=0;
        for (int j=0; j<n; ++j) {
            int z=1+(i*17+j*13)%31+(em ? (i%8==j)*100 : (i==j)*200);
            out[i*n+j]=z; sum+=z;
        }
        for (int j=0; j<n; ++j) out[i*n+j]/=sum;
    }
}
static void hmm(void) {
    double a[K*K], e[K*8], la[K*K], le[K*8], score[K], next[K], beta[K], bn[K], ll=0, gamma=0;
    double *alpha=calloc(T*K, sizeof(*alpha));
    uint8_t *w=calloc(T*K, sizeof(*w)), *path=calloc(T, sizeof(*path));
    if (!alpha || !w || !path) abort();
    table(a,K,0); table(e,8,1);
    for (int i=0;i<K*K;++i) la[i]=log(a[i]);
    for (int i=0;i<K*8;++i) le[i]=log(e[i]);
    for (int t=0;t<T;++t) {
        int y=obs(t); double z=0;
        for (int j=0;j<K;++j) {
            double sum=1.0/K, best=log(1.0/K); int old=0;
            if (t) {
                sum=0; best=-INFINITY;
                for (int i=0;i<K;++i) {
                    sum += alpha[(t-1)*K+i]*a[i*K+j];
                    double s=score[i]+la[i*K+j];
                    if (s>best) { best=s; old=i; }
                }
            }
            alpha[t*K+j]=sum*e[j*8+y]; z+=alpha[t*K+j];
            next[j]=best+le[j*8+y]; w[t*K+j]=(uint8_t)old;
        }
        for (int j=0;j<K;++j) { alpha[t*K+j]/=z; score[j]=next[j]; }
        ll+=log(z);
    }
    int max=0;
    for (int j=1;j<K;++j) if (score[j]>score[max]) max=j;
    double best=score[max];
    for (int j=0;j<K;++j) beta[j]=1;
    for (int t=T-1;t>=0;--t) {
        path[t]=(uint8_t)max; max=w[t*K+max];
        if (t%127==0) {
            double z=0;
            for (int j=0;j<K;++j) z+=alpha[t*K+j]*beta[j];
            gamma+=alpha[t*K+t%K]*beta[t%K]/z;
        }
        if (t) {
            int y=obs(t); double z=0;
            for (int i=0;i<K;++i) {
                bn[i]=0;
                for (int j=0;j<K;++j) bn[i]+=a[i*K+j]*e[j*8+y]*beta[j];
                z+=bn[i];
            }
            for (int i=0;i<K;++i) beta[i]=bn[i]/z;
        }
    }
    uint64_t ph=0;
    for(int t=0;t<T;++t) ph=(131*ph+path[t])%1000000007;
    printf("CHECK %lld:%lld:%lld:%" PRIu64 "\n",quant(ll),quant(best),quant(gamma),ph);
    free(alpha); free(w); free(path);
}

typedef struct { unsigned mask; double cells[MAXF]; } Factor;
static int count(unsigned mask) { int n=1<<__builtin_popcount(mask); assert(n<=MAXF); return n; }
static unsigned spread(unsigned idx,unsigned mask) {
    unsigned out=0;
    for (;mask;mask&=mask-1,idx>>=1) if(idx&1) out|=mask&-mask;
    return out;
}
static unsigned pack(unsigned idx,unsigned mask) {
    unsigned out=0,b=1;
    for (;mask;mask&=mask-1,b<<=1) if(idx&(mask&-mask)) out|=b;
    return out;
}
static Factor family(int i,int pos,int val) {
    unsigned child=1u<<i,p=i?child>>1:0,q=i%4==3?child>>3:0,e=1u<<pos;
    Factor f={.mask=(child|p|q)&~e};
    for (int j=0;j<count(f.mask);++j) {
        unsigned s=spread((unsigned)j,f.mask)|(val?e:0);
        int k=!!(s&p)+2*!!(s&q);
        double z=(4+(i*11+k*7)%25)/32.0;
        f.cells[j]=s&child?z:1.0-z;
    }
    return f;
}
static void bn(void) {
    double sum=0, mass=0;
    for (int qi=0;qi<200;++qi) {
        int x=qi%20, pos=(7*qi+13)%20, val=(qi/3)%2, n=20;
        Factor fs[20];
        for (int i=0;i<n;++i) fs[i]=family(i,pos,val);
        for (int v=0;v<20;++v) if (v!=x && v!=pos) {
            unsigned bit=1u<<v, scope=0;
            Factor bucket[20]; int nb=0, left=0;
            for (int j=0;j<n;++j) {
                if (fs[j].mask&bit) { scope|=fs[j].mask; bucket[nb++]=fs[j]; }
                else fs[left++]=fs[j];
            }
            Factor f={.mask=scope&~bit};
            for (int j=0;j<count(f.mask);++j) for(int d=0;d<2;++d) {
                unsigned s=spread((unsigned)j,f.mask)|(d?bit:0); double w=1;
                for (int k=0;k<nb;++k) w*=bucket[k].cells[pack(s,bucket[k].mask)];
                f.cells[j]+=w;
            }
            fs[left]=f; n=left+1;
        }
        double a=1,b=1;
        for (int j=0;j<n;++j) { a*=fs[j].cells[0]; b*=fs[j].cells[fs[j].mask!=0]; }
        mass+=log(a+b); sum+=b/(a+b);
    }
    printf("CHECK %lld:%lld\n",quant(sum),quant(mass));
}

static const uint64_t gamma64=UINT64_C(0x9e3779b97f4a7c15);
static uint64_t mix(uint64_t z) {
    z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);
    return z^(z>>31);
}
static double unit(uint64_t *s) { *s+=gamma64; return 1.0-(double)(mix(*s)>>11)/9007199254740992.0; }
static double eval(const double *q,double *g) {
    double lp=0;
    for (int j=0;j<D;++j) {
        double l=j?q[j-1]:0,r=j<D-1?q[j+1]:0,d=(j==0||j==D-1)?1:1.2025;
        g[j]=(0.45*(l+r)-d*q[j])/0.7975; lp+=(0.5*q[j])*g[j];
    }
    return lp;
}
static double kinetic(const double *p) {
    double e=0;
    for (int j=0;j<D;++j) e+=(0.5*p[j])*p[j];
    return e;
}
typedef struct { int id, yes; double sum; } Chain;
static void *chain(void *arg) {
    Chain *c=arg; uint64_t s=mix(713+gamma64*(uint64_t)(c->id+1));
    double x[D], q[D], g[D], gg[D], p[D], v[D];
    double *draws=malloc(D*DRAWS*sizeof(*draws));
    if (!draws) abort();
    for (int j=0;j<D;++j) x[j]=c->id-1;
    double lp=eval(x,g);
    for (int i=0;i<5200;++i) {
        for (int j=0;j<D;++j) {
            double u=unit(&s), w=unit(&s);
            v[j]=sqrt(-2*log(u))*cos(6.283185307179586*w);
            p[j]=v[j]+(0.5*0.29)*g[j]; q[j]=x[j];
        }
        double next=0;
        for (int k=0;k<5;++k) {
            for (int j=0;j<D;++j) q[j]+=0.29*p[j];
            next=eval(q,gg);
            for (int j=0;j<D;++j) p[j]+=(k==4?0.5*0.29:0.29)*gg[j];
        }
        double delta=(next-lp)+(kinetic(v)-kinetic(p)), u=unit(&s);
        if (delta>=0 || log(u)<delta) {
            if (i>=200) ++c->yes;
            lp=next; memcpy(x,q,sizeof(x)); memcpy(g,gg,sizeof(g));
        }
        if (i>=200) memcpy(draws+(i-200)*D,x,sizeof(x));
    }
    for (int i=0;i<D*DRAWS;++i) c->sum+=(1+i%D)*draws[i];
    free(draws);
    return NULL;
}
static void hmc(int parallel) {
    Chain cs[4]={0}; pthread_t ts[4];
    for(int i=0;i<4;++i) {
        cs[i].id=i;
        if(parallel) { if(pthread_create(&ts[i],NULL,chain,&cs[i])) abort(); }
        else chain(&cs[i]);
    }
    if(parallel) for(int i=0;i<4;++i) { if(pthread_join(ts[i],NULL)) abort(); }
    printf("CHECK HMC");
    for(int i=0;i<4;++i) printf(":%d:%lld",cs[i].yes,quant(cs[i].sum));
    puts("");
}
int main(int argc,char **argv) {
    if(argc!=2) return 2;
    if(!strcmp(argv[1],"hmm")) hmm();
    else if(!strcmp(argv[1],"bn")) bn();
    else if(!strcmp(argv[1],"hmc1")) hmc(0);
    else if(!strcmp(argv[1],"hmc4")) hmc(1);
    else return 2;
}
