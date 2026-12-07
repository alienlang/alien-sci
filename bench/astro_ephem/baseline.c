/* Matched scalar astronomy baseline. See README.md for workloads and coefficient sources. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define PI 3.141592653589793
#define TAU 6.283185307179586
#define D2R 0.017453292519943295

typedef struct { double v[9]; } V;

static double weight(V v, size_t n) {
  double acc = 0;
  for (size_t i=0; i<n; ++i) acc += (double)(i+1)*v.v[i];
  return acc;
}
static double escale(V v, double c) { return v.v[(size_t)fabs(c)]; }

static double wrap(double x) {
  return x - TAU * floor(x / TAU);
}

static double asrad(double x) {
  return x * 4.84813681109536e-6;
}

static double fa(double u, double a, double b, double c, double d, double e) {
  return TAU * ((((a*u+b)*u+c)*u+d)*u+e) / 1296000.0;
}

static V nutation(const double * tb, double u) {
  double l = wrap(asrad(485868.249036+1717915923.2178*u));
  double lp = wrap(asrad(1287104.79305+129596581.0481*u));
  double f = wrap(asrad(335779.526232+1739527262.8478*u));
  double d = wrap(asrad(1072260.70369+1602961601.2090*u));
  double om = wrap(asrad(450160.398036-6962890.5431*u));
  double p = 0.0;
  double e = 0.0;
  for (size_t j=0; j<77; ++j) {
    size_t i = (76-j)*11;
    double a = (((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om;
    double s = sin(a);
    double c = cos(a);
    p += (tb[i+5]+tb[i+6]*u)*s+tb[i+7]*c;
    e += (tb[i+8]+tb[i+9]*u)*c+tb[i+10]*s;
  }
  return ((V){{asrad(p*1e-7-0.000135),asrad(e*1e-7+0.000388)}});
}

static double obliquity(double u) {
  return asrad(((((-0.0000000434*u-0.000000576)*u+0.00200340)*u-0.0001831)*u-46.836769)*u+84381.406);
}

static V matrix(double u, V n) {
  double ga = asrad(((((0.0000000260*u-0.000002788)*u-0.00031238)*u+0.4932044)*u+10.556378)*u-0.052928);
  double ph = asrad(((((-0.0000000176*u-0.000000440)*u+0.00053289)*u+0.0511268)*u-46.811016)*u+84381.412819);
  double ps = n.v[0]+asrad(((((-0.0000000148*u-0.000026452)*u-0.00018522)*u+1.5584175)*u+5038.481484)*u-0.041775);
  double eps = obliquity(u)+n.v[1];
  double cg = cos(ga);
  double sg = sin(ga);
  double cp = cos(ph);
  double sp = sin(ph);
  double cs = cos(ps);
  double ss = sin(ps);
  double q = cos(eps);
  double s = sin(eps);
  double k = cp*sg;
  double l = cp*cg;
  double a = cs*cg+ss*k;
  double b = cs*sg-ss*l;
  double c = -ss*sp;
  double d = ss*cg-cs*k;
  double e = ss*sg+cs*l;
  double f = cs*sp;
  double g = sp*sg;
  double h = -sp*cg;
  return ((V){{a,b,c,q*d-s*g,q*e-s*h,q*f-s*cp,s*d+q*g,s*e+q*h,s*f+q*cp}});
}

static double gast(const double * tb, double days, double u, V n) {
  double l = wrap(fa(u,-0.00024470,0.051635,31.8792,1717915923.2178,485868.249036));
  double lp = wrap(fa(u,-0.00001149,0.000136,-0.5532,129596581.0481,1287104.793048));
  double f = wrap(fa(u,0.00000417,-0.001037,-12.7512,1739527262.8478,335779.526232));
  double d = wrap(fa(u,-0.00003169,0.006593,-6.3706,1602961601.2090,1072260.703692));
  double om = wrap(fa(u,-0.00005939,0.0077022,7.4722,-6962890.5431,450160.398036));
  double ve = 3.176146697+1021.3285546211*u;
  double ea = 1.753470314+628.3075849991*u;
  double pa = u*(0.024381750+0.00000538691*u);
  double eq = 0.0;
  for (size_t j=0; j<33; ++j) {
    size_t i = 847+(32-j)*10;
    double a = ((((((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om)+tb[i+5]*ve)+tb[i+6]*ea)+tb[i+7]*pa;
    eq += tb[i+8]*sin(a)+tb[i+9]*cos(a);
  }
  double corr = asrad(eq-0.00000087*u*sin(om))+n.v[0]*cos(obliquity(u));
  double gm = ((((-0.0000000368*u-0.000029956)*u-0.00000044)*u+1.3915817)*u+4612.156534)*u+0.014506;
  double era = days-floor(days)+0.7790572732640+0.00273781191135448*days;
  return wrap(TAU*(era+gm/1296000.0)+corr);
}

static double vsop(const double * tb, size_t off, size_t count, double tau) {
  double acc = 0.0;
  for (size_t j=0; j<count; ++j) {
    size_t i = off+3*(count-1-j);
    acc += tb[i]*cos(tb[i+1]+tb[i+2]*tau);
  }
  return acc;
}

static double sun_l(const double * tb, double tau) {
  return (vsop(tb,1837,95,tau)+vsop(tb,2122,95,tau)+vsop(tb,2407,95,tau)+vsop(tb,2692,31,tau))+tau*((vsop(tb,2785,32,tau))+tau*((vsop(tb,2881,2,tau))));
}

static double sun_b(const double * tb, double tau) {
  return vsop(tb,2887,61,tau);
}

static double sun_r(const double * tb, double tau) {
  return (vsop(tb,3070,95,tau)+vsop(tb,3355,95,tau)+vsop(tb,3640,57,tau))+tau*((vsop(tb,3811,9,tau))+tau*((vsop(tb,3838,1,tau))));
}

static V sun(const double * tb, double days) {
  double tau = days/365250.0;
  double radius = sun_r(tb,tau);
  double lon = wrap(sun_l(tb,tau)+PI-asrad(0.09033+20.4898/radius));
  double q = lon-D2R*tau*(13.97+0.031*tau);
  double lat = -sun_b(tb,tau)+1.8980311632237755e-7*(cos(q)-sin(q));
  return ((V){{lon,lat,radius}});
}

static V moon(const double * tb, double u) {
  double ll = wrap(D2R*((((-1.5338834862103876e-8*u+0.0000018558350236893465)*u-0.0015786)*u+481267.88123421)*u+218.3164477));
  double d = wrap(D2R*((((-8.8444699951351e-9*u+0.0000018319447192367393)*u-0.0018819)*u+445267.1114034)*u+297.8501921));
  double sm = wrap(D2R*(((4.083299306104533e-8*u-0.0001535)*u+35999.0502909)*u+357.5291092));
  double mm = wrap(D2R*((((-6.797172376291463e-8*u+0.000014347406705978565)*u+0.0087414)*u+477198.8675055)*u+134.9633964));
  double f = wrap(D2R*((((1.1583324641197253e-9*u-0.0000002836074872376631)*u-0.0036539)*u+483202.0175233)*u+93.272095));
  double a1 = D2R*(119.75+131.849*u);
  double a2 = D2R*(53.09+479264.29*u);
  double a3 = D2R*(313.45+481266.484*u);
  double ecc = (-0.0000074*u-0.002516)*u+1.0;
  V es = ((V){{1.0,ecc,ecc*ecc}});
  double sl = 3958.0*sin(a1)+1962.0*sin(ll-f)+318.0*sin(a2);
  double sr = 0.0;
  double sb = (-2235.0*sin(ll)+382.0*sin(a3))+(175.0*sin(a1-f)+175.0*sin(a1+f))+(127.0*sin(ll-mm)-115.0*sin(ll+mm));
  for (size_t j=0; j<60; ++j) {
    size_t i = 1177+j*6;
    double a = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f;
    double e = escale(es,tb[i+1]);
    sl += e*(tb[i+4]*sin(a));
    sr += e*(tb[i+5]*cos(a));
  }
  for (size_t j=0; j<60; ++j) {
    size_t i = 1537+j*5;
    double a = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f;
    sb += escale(es,tb[i+1])*(tb[i+4]*sin(a));
  }
  return ((V){{wrap(ll+D2R*(1e-6*sl)),D2R*(1e-6*sb),385000.56+1e-3*sr}});
}

static V apparent(double u, V p, V n) {
  double lon = wrap(p.v[0]+n.v[0]);
  double b = p.v[1];
  double eps = obliquity(u)+n.v[1];
  double x = cos(b)*cos(lon);
  double y0 = cos(b)*sin(lon);
  double z0 = sin(b);
  double y = cos(eps)*y0-sin(eps)*z0;
  double z = cos(eps)*z0+sin(eps)*y0;
  return ((V){{lon,b,p.v[2],wrap(atan2(y,x)),atan2(z,sqrt(x*x+y*y))}});
}

static double orient_checksum(const double * tb, double days) {
  double u = days/36525.0;
  V n = nutation(tb,u);
  V p = matrix(u,nutation(tb,u));
  return 10000.0*(n.v[0]+2.0*n.v[1])+weight(p,9);
}

static double ephem_checksum(const double * tb, double days) {
  double u = days/36525.0;
  V s = apparent(u,sun(tb,days),nutation(tb,u));
  V l = apparent(u,moon(tb,u),nutation(tb,u));
  return weight(s,5)+(weight(l,5)-2.999997*l.v[2]);
}

static double bend(double x) {
  double d = x*57.29577951308232;
  double a = D2R*(d+10.3/(d+5.11));
  return 0.000296705972839036*(cos(a)/sin(a));
}

static V horizontal(double ra, double dec, V p, V site) {
  double x = cos(dec)*cos(ra);
  double y = cos(dec)*sin(ra);
  double z = sin(dec);
  double xx = (p.v[0]*x+p.v[1]*y)+p.v[2]*z;
  double yy = (p.v[3]*x+p.v[4]*y)+p.v[5]*z;
  double zz = (p.v[6]*x+p.v[7]*y)+p.v[8]*z;
  double mer = site.v[1]*xx+site.v[0]*yy;
  double e = site.v[1]*yy-site.v[0]*xx;
  double n = site.v[3]*zz-site.v[2]*mer;
  double u = site.v[3]*mer+site.v[2]*zz;
  double a = atan2(u,sqrt(n*n+e*e));
  if (a <= -0.05235987755982989 || a == 1.5707963267948966) return ((V){{wrap(atan2(e,n)),a}});
  double w = fmin(1.0,fmax(0.0,(a+0.05235987755982989)/0.03490658503988659));
  double b = bend(fmax(a,-0.017453292519943295))-bend(1.5707963267948966);
  return ((V){{wrap(atan2(e,n)),a+w*b}});
}

static double orient_sweep(const double * tb, size_t count) {
  double acc = 0.0;
  for (size_t i=0; i<count; ++i) {
    acc += orient_checksum(tb,((double)(i)-25000.0)*1.375+0.125);
  }
  return acc;
}

static double ephem_sweep(const double * tb, size_t count) {
  double acc = 0.0;
  for (size_t i=0; i<count; ++i) {
    acc += ephem_checksum(tb,(double)(i)*4.0-70000.0+0.25);
  }
  return acc;
}

static double horiz_sweep(const double * tb, const double * rows, size_t count) {
  for (size_t i=0; i<count; ++i) {
    if (!(rows[2*i]>=-TAU && rows[2*i]<=TAU && rows[2*i+1]>=-PI/2 && rows[2*i+1]<=PI/2)) abort();
  }
  double *out = malloc(2*count*sizeof(double));
  if (!out) abort();
  double days = 8000.125;
  double u = days/36525.0;
  V pn = matrix(u,nutation(tb,u));
  double lst = gast(tb,days,u,nutation(tb,u))-1.2;
  V site = ((V){{sin(lst),cos(lst),sin(0.73),cos(0.73)}});
  for (size_t i=0; i<count; ++i) {
    V v = horizontal(rows[2*i],rows[2*i+1],pn,site);
    out[2*i] = v.v[0];
    out[2*i+1] = v.v[1];
  }
  double acc = 0.0;
  for (size_t i=0; i<count; ++i) {
    acc += out[2*i]+2.0*out[2*i+1];
  }
  free(out);
  return acc;
}

static uint64_t ns(void) {
  struct timespec t;
  if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
  return UINT64_C(1000000000)*(uint64_t)t.tv_sec+(uint64_t)t.tv_nsec;
}
static uint32_t quant(double sum, double n) { return (uint32_t)(0.5+1e6*(sum/n)); }
int main(int argc, char **argv) {
  if (argc != 2) return 2;
  FILE *f = fopen(argv[1], "r");
  if (!f) return 2;
  double tb[3841];
  for (size_t i=0; i<3841; ++i) {
    if (fscanf(f,"%lf",tb+i)!=1) { fclose(f); return 2; }
  }
  fclose(f);
  double *rows = malloc(200000*sizeof(double));
  if (!rows) return 2;
  for (size_t i=0; i<100000; ++i) {
    rows[2*i]=(double)((i*73)%628318)/100000.0;
    rows[2*i+1]=((double)((i*137)%314150)-157075.0)/100000.0;
  }
  volatile double warm = orient_sweep(tb,50000)+ephem_sweep(tb,20000)+horiz_sweep(tb,rows,100000);
  (void)warm;
  uint64_t t0=ns(); uint32_t a=quant(orient_sweep(tb,50000),50000.0); uint64_t t1=ns();
  uint32_t b=quant(ephem_sweep(tb,20000),20000.0); uint64_t t2=ns();
  uint32_t c=quant(horiz_sweep(tb,rows,100000),100000.0); uint64_t t3=ns();
  printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n",t1-t0,t2-t1,t3-t2,a,b,c);
  free(rows);
  return 0;
}
