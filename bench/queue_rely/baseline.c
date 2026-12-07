/* Matched binary64 algorithms for the queueing/reliability benchmark. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static double min(double a, double b) { return a < b ? a : b; }
static double max(double a, double b) { return a > b ? a : b; }
static void add(double x, double *s, double *e) {
    double y = x - *e, t = *s + y;
    *e = (t - *s) - y;
    *s = t;
}
static double step(int c, double a, double b) { double u = a*b; return u/(c + u); }
static double erlang_b(int c, double a) {
    double b = 1;
    for (int i = 1; i <= c; ++i) b = step(i, a, b);
    return b;
}
static double erlang_c(int c, double a, double b) { return c*b/((c-a) + a*b); }
static int staff(double a) {
    double b = 1;
    for (int i = 1; i <= 201; ++i) {
        b = step(i, a, b);
        if (i > a && 1-erlang_c(i, a, b) >= .8) return i;
    }
    return 0;
}
static double markov(int i) {
    int c = 1+i%200, k = c+1+i%27;
    double a = (c-.25)*.75, lam = c*(.4+(i%7)*.27), mu = 1.25, pi[228] = {0};
    int lo = 0, hi = k;
    while (lo < hi) {
        int mid = (lo+hi)/2;
        if (lam > mu*min(mid+1,c)) lo = mid+1; else hi = mid;
    }
    pi[lo] = 1;
    for (int j=lo; j>0 && pi[j] != 0; --j) pi[j-1] = pi[j]*(mu*min(j,c)/lam);
    for (int j=lo; j<k && pi[j] != 0; ++j) pi[j+1] = pi[j]*(lam/(mu*min(j+1,c)));
    double z=0, ez=0, l=0, el=0, lq=0, eq=0, b=0, eb=0, t=0, et=0;
    for (int j=0; j<=k; ++j) add(pi[j], &z, &ez);
    for (int j=0; j<=k; ++j) {
        pi[j] /= z;
        add(j*pi[j], &l, &el);
        if (j<c) add(j*pi[j], &b, &eb);
        else { add((j-c)*pi[j], &lq, &eq); add(pi[j], &t, &et); }
    }
    double x = mu*(b+c*t);
    return erlang_b(c,a*.875)+erlang_c(c,a,erlang_b(c,a))+staff(a)+pi[k]+l+lq+l/x+lq/x+x;
}
static double network(int i) {
    double s[16], d[16], q[16]={0}, r[16], scale=0, x=0;
    for (int j=0; j<16; ++j) {
        s[j]=.6+((i*17+j*13)%64)/64.;
        d[j]=s[j]*(1+(j%3)*.25);
        scale=max(scale,d[j]);
    }
    for (int j=0; j<16; ++j) d[j] /= scale;
    for (int pop=1; pop<=200; ++pop) {
        double total=0, e=0;
        for (int j=0; j<16; ++j) add(d[j]*(j%5 ? 1+q[j] : 1),&total,&e);
        x=pop/total;
        for (int j=0; j<16; ++j) {
            double factor=j%5 ? 1+q[j] : 1;
            if (pop == 200) r[j]=s[j]*factor;
            q[j]=x*(d[j]*factor);
        }
    }
    return x/scale+q[i%16]+r[i%16];
}
static void mass(double *v, double s) {
    for (int j=17; j>0; --j) v[j]=s*v[j]+(1-s)*v[j-1];
    v[0] *= s;
}
static double reliability(int i) {
    double prefix[49][18]={{1}}, p[48], v[18]={1};
    for (int j=0; j<48; ++j) {
        p[j]=.5+((i*13+j*17)%32)/64.;
        memcpy(prefix[j+1], prefix[j], sizeof prefix[j]);
        mass(prefix[j+1],p[j]);
    }
    for (int j=0; j<48; ++j) mass(v,p[j]);
    double a=0;
    for (int j=0; j<18; ++j) a += v[j];
    memset(v,0,sizeof v);
    v[0]=1;
    for (int j=47; j>=0; --j) {
        double b=0;
        for (int h=0; h<18; ++h) b += prefix[j][h]*v[17-h];
        a += (j+1)*b;
        mass(v,p[j]);
    }
    return a;
}
static double survival(double z) { return .5*erfc(z*.7071067811865475244); }
static double loss(double z, double p) {
    if (z>40) return 0;
    if (z< -40) return -z;
    double pdf=.39894228040143267794*exp(-.5*z*z);
    if (z<8) return pdf-z*p;
    double u=0;
    for (int i=32; i>0; --i) u=i/(z+u);
    return pdf*(u/(z+u));
}
static double inventory(int i) {
    double d=800+i%600, order=25+i%31, h=2+(i%4)*.25, p=12+i%13, mean=100+i%40, sig=12+(i%19)*.5;
    double c=(p/h)*d, b=2*(sig/c), sa=sqrt(((2*order)*h)/d)/p, sb=sqrt(b);
    double lo=-sqrt(2*(log(.7978845608028654)-log(b))), hi=40, z=0;
    for (int n=0; n<=64; ++n) {
        z=.5*(lo+hi);
        if (z==lo || z==hi || n==64) break;
        double t=survival(z);
        double term=sb*sqrt(max(0,loss(z,t))), top=max(sa,term), ratio=min(sa,term)/top;
        if (t > top*sqrt(1+ratio*ratio)) lo=z; else hi=z;
    }
    double t=survival(z), shortage=sig*loss(z,t);
    return sqrt((2*d/h)*(order+p*shortage))+(mean+sig*z)+shortage+t;
}
static int64_t now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) return -1;
    return (int64_t)t.tv_sec*INT64_C(1000000000)+t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc!=2) return 2;
    int arm=!strcmp(argv[1],"markov") ? 0 : !strcmp(argv[1],"network") ? 1 : !strcmp(argv[1],"design") ? 2 : -1;
    if (arm<0) return 2;
    double sum=0;
    int64_t start=now();
    if (arm==0) for (int i=0;i<10000;++i) sum+=markov(i);
    if (arm==1) for (int i=0;i<200;++i) sum+=network(i);
    if (arm==2) {
        for (int i=0;i<2000;++i) sum+=reliability(i);
        for (int i=0;i<10000;++i) sum+=inventory(i);
    }
    int64_t elapsed=now()-start;
    if (!isfinite(sum) || elapsed<=0) return 1;
    printf("CHECK %lld %lld\n",(long long)(sum*10000+.5),(long long)elapsed);
    return 0;
}
