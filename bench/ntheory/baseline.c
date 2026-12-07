#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* One byte per mod-30 wheel turn, eight constant-stride lanes per crossing prime. */
static const int wheel[] = {1,7,11,13,17,19,23,29};
static const int mask[] = {0,1,0,0,0,0,0,2,0,0,0,4,0,8,0,0,0,16,0,32,0,0,0,64,0,0,0,0,0,128};
static int root(uint64_t x) {
    uint64_t r = (uint64_t)sqrt((double)x);
    return (int)(r*r > x ? r-1 : (r+1)*(r+1) <= x ? r+1 : r);
}
static int cube_root(uint64_t x) {
    int bits = 0;
    for (uint64_t u=x;u;u>>=1) bits++;
    int r=1<<((bits+2)/3);
    /* Integer Newton from the same power-of-two start as the Alien implementation. */
    while (1) { int y = (int)((2*(uint64_t)r+x/((uint64_t)r*r))/3); if (y>=r) return r; r=y; }
}
static int *base_primes(int n, int *count) {
    uint8_t *odd = calloc((size_t)(n/2+1), 1);
    assert(odd);
    for (int p=3;p*p<=n;p+=2) if (!odd[p/2])
        for (int i=p*p/2;i<=n/2;i+=p) odd[i]=1;
    int k=1;
    for (int i=1;i<(n+1)/2;i++) k+=!odd[i];
    int *out=malloc((size_t)k*sizeof *out); assert(out);
    out[0]=2; k=1;
    for (int i=1;i<(n+1)/2;i++) if (!odd[i]) out[k++]=2*i+1;
    free(odd); *count=k; return out;
}
static int pop8(int x) {
    x -= (x>>1)&85; x=(x&51)+((x>>2)&51); return (x+(x>>4))&15;
}
static int sieve_pass(int n, const int *ps, int count, int *out) {
    int pos=3;
    if (out) out[0]=2,out[1]=3,out[2]=5;
    for (int base=0,end=n/30+1;base<end;) {
        int len=end-base<4096?end-base:4096;
        uint8_t v[4096]={0};
        for (int i=3;i<count && ps[i]*ps[i]<=n;i++) {
            int p=ps[i], first=(base*30+p-1)/p;
            if (first<p) first=p;
            for (int k=0;k<8;k++) {
                int d=wheel[k]-first%30;
                int x=p*(first+d+(d<0?30:0)), b=mask[x%30];
                for (int j=x/30-base;j<len;j+=p) v[j]|=(uint8_t)b;
            }
        }
        for (int k=0;k<8;k++) {
            if (base==0 && wheel[k]<7) v[0]|=(uint8_t)(1<<k);
            if (base+len==end && (end-1)*30+wheel[k]>n) v[len-1]|=(uint8_t)(1<<k);
        }
        for (int j=0;j<len;j++) {
            int b=v[j];
            if (!out) pos+=8-pop8(b);
            else if (b!=255) for (int k=0;k<8;k++) if (!(b&(1<<k))) out[pos++]=(base+j)*30+wheel[k];
        }
        base+=len;
    }
    return pos;
}
static int *sieve(int n,int *size) {
    int count,*ps=base_primes(root((uint64_t)n),&count);
    *size=sieve_pass(n,ps,count,NULL);
    int *v=malloc((size_t)*size*sizeof *v); assert(v);
    int k=sieve_pass(n,ps,count,v); assert(k==*size);
    free(ps); return v;
}

enum {BOUND=500000, PERIOD=30030};
struct tables { int *ps,*pi,*ph; };
static uint64_t phi(uint64_t x,int a,struct tables t) {
    if (x<=1 || a==0) return x;
    if (a<=6) return (uint64_t)t.ph[a*PERIOD+PERIOD-1]*(x/PERIOD)+(uint64_t)t.ph[a*PERIOD+x%PERIOD];
    uint64_t p=(uint64_t)t.ps[a-1];
    if (x<=p) return 1;
    if (x<=BOUND && x<p*p) return (uint64_t)(t.pi[x]-a+1);
    return phi(x,a-1,t)-phi(x/p,a-1,t);
}
static uint64_t lehmer(uint64_t x,struct tables t) {
    if (x<=BOUND) return (uint64_t)t.pi[x];
    int r=root(x),a=t.pi[root((uint64_t)r)],b=t.pi[r],c=t.pi[cube_root(x)];
    uint64_t z=phi(x,a,t)+(uint64_t)(b+a-2)*(uint64_t)(b-a+1)/2;
    for (int i=a;i<b;i++) {
        uint64_t w=x/(uint64_t)t.ps[i]; z-=lehmer(w,t);
        if (i<c) { int stop=t.pi[root(w)]; for (int j=i;j<stop;j++) z-=lehmer(w/(uint64_t)t.ps[j],t)-(uint64_t)j; }
    }
    return z;
}
static uint64_t prime_pi(uint64_t n) {
    struct tables t;
    int count; t.ps=base_primes(BOUND,&count);
    t.pi=calloc(BOUND+1,sizeof *t.pi); t.ph=malloc(7*PERIOD*sizeof *t.ph); assert(t.pi && t.ph);
    for (int i=2,k=0;i<=BOUND;i++) { if (k<count && i==t.ps[k]) k++; t.pi[i]=k; }
    for (int x=0;x<PERIOD;x++) t.ph[x]=x;
    for (int a=1;a<=6;a++) for (int x=0;x<PERIOD;x++) {
        int off=(a-1)*PERIOD; t.ph[off+PERIOD+x]=t.ph[off+x]-t.ph[off+x/t.ps[a-1]];
    }
    uint64_t v=lehmer(n,t); free(t.ph); free(t.pi); free(t.ps); return v;
}

static uint64_t mul(uint64_t a,uint64_t b,uint64_t n) {return (uint64_t)(((__uint128_t)a*b)%n);}
static uint64_t gcd(uint64_t a,uint64_t b) {while(b){uint64_t t=a%b;a=b;b=t;}return a;}
static uint64_t step(uint64_t y,uint64_t c,uint64_t n){uint64_t z=mul(y,y,n)+c;return z>=n?z-n:z;}
static uint64_t diff(uint64_t x,uint64_t y){return x>y?x-y:y-x;}
static uint64_t rho(uint64_t n,uint64_t seed) {
    uint64_t y=(seed+1)%n,c=(2*seed+1)%n;
    int fuel=131072;
    for (int span=1;span<fuel;span*=2) {
        uint64_t x=y;
        for (int i=0;i<span;i++) y=step(y,c,n);
        fuel-=span;
        for (int left=span;left>0 && fuel>0;) {
            int k=left<64?left:64; if(k>fuel) k=fuel;
            uint64_t saved=y,q=1;
            for(int i=0;i<k;i++){y=step(y,c,n);q=mul(q,diff(x,y),n);}
            fuel-=k; left-=k;
            uint64_t d=gcd(q,n);
            if(d==n){for(int i=0;i<k && i<fuel;i++){saved=step(saved,c,n);d=gcd(diff(x,saved),n);if(d==n)return 0;if(d>1)return d;}return 0;}
            if(d>1)return d;
        }
    }
    return 0;
}
static uint64_t factors(uint64_t n,const uint64_t *r) {
    assert(n>1);
    if(n==r[1] || n==r[2] || n==r[3]) return n;
    for(uint64_t s=1;s<=16;s++){uint64_t d=rho(n,s);if(d>1 && d<n && n%d==0)return factors(d,r)+factors(n/d,r);}
    abort();
}
static uint64_t ns(void) {struct timespec t; if(clock_gettime(CLOCK_MONOTONIC,&t))abort();return (uint64_t)t.tv_sec*1000000000+(uint64_t)t.tv_nsec;}
int main(int argc,char **argv) {
    assert(argc==2);
    FILE *fp=fopen(argv[1],"r"); assert(fp);
    uint64_t v[200][4];
    for(int i=0;i<200;i++) {
        int k=fscanf(fp,"%"SCNu64" %"SCNu64" %"SCNu64" %"SCNu64,&v[i][0],&v[i][1],&v[i][2],&v[i][3]);
        assert(k==4 && v[i][0]==v[i][1]*v[i][2]*v[i][3]);
    }
    fclose(fp);
    int count; uint64_t start=ns(); int *pr=sieve(10000000,&count); uint64_t a=ns()-start;
    uint64_t sum=0; for(int i=0;i<count;i++)sum+=(uint64_t)pr[i]; free(pr);
    start=ns(); uint64_t pi=prime_pi(1000000000);uint64_t b=ns()-start;
    uint64_t check=0;start=ns();for(int i=0;i<200;i++)check+=factors(v[i][0],v[i]);uint64_t c=ns()-start;
    printf("%"PRIu64" %"PRIu64" %"PRIu64" %d:%"PRIu64" %"PRIu64" %"PRIu64"\n",a,b,c,count,sum,pi,check);
}
