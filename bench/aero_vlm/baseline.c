#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Same pivot search, active-suffix swaps, elimination and back substitution as Alien. */
static double d(int x) { return (double)x; }

static double sq(double x) { return x*x; }

static double weight(int i) { return d(1 + i*13%97); }

static void dense(double *a, double *x, int n, int nr) {
    int s = n + nr;
    for (int k = 0; k < n; ++k) {
        int p = k;
        double best = 0.0;
        for (int i = k; i < n; ++i) {
            double q = fabs(a[i*s+k]);
            if (q > best) {
                best = q;
                p = i;
            }
        }
        if (best == 0.0 || !isfinite(best)) { abort(); }
        if (p != k) {
            for (int j = k; j < s; ++j) {
                double r = a[k*s+j];
                a[k*s+j] = a[p*s+j];
                a[p*s+j] = r;
            }
        }
        for (int i = k+1; i < n; ++i) {
            double f = a[i*s+k]/a[k*s+k];
            for (int j = k+1; j < s; ++j) {
                a[i*s+j] = a[i*s+j]-f*a[k*s+j];
            }
        }
    }
    for (int k = 0; k < n; ++k) {
        int i = n-1-k;
        for (int j = 0; j < nr; ++j) {
            double sum = a[i*s+n+j];
            for (int c = i+1; c < n; ++c) {
                sum = sum-a[i*s+c]*x[c*nr+j];
            }
            x[i*nr+j] = sum/a[i*s+i];
        }
    }
}

/* NACA 2412, closed cusp. The bound sheet basis is linearly interpolated between nodes. */
static void foil_geometry(double *g, int n) {
    double xy[400];
    xy[0] = 1.0;
    xy[1] = 0.0;
    for (int i = 1; i < n; ++i) {
        int j = i;
        double sign = 5.0;
        if (i > n/2) {
            j = n-i;
            sign = -5.0;
        }
        double x = 0.5*(1.0+cos(6.283185307179586*(d(j)/d(n))));
        double q = 0.6;
        if (x < 0.4) { q = 0.4; }
        double dx = x-0.4;
        double cam = 0.02/sq(q);
        double yc = 0.02-cam*sq(dx);
        double slope = -2.0*(cam*dx);
        double yt = sign*(0.12*(0.2969*sqrt(x)+x*(-0.126+x*(-0.3516+x*(0.2843+x*-0.1036)))));
        double yn = yt/sqrt(1.0+sq(slope));
        xy[2*i] = x-slope*yn;
        xy[2*i+1] = yc+yn;
    }
    for (int i = 0; i < n; ++i) {
        int j = (i+1)%n;
        double x = xy[2*i];
        double y = xy[2*i+1];
        double dx = xy[2*j]-x;
        double dy = xy[2*j+1]-y;
        double l = sqrt(sq(dx)+sq(dy));
        int k = 7*i;
        g[k] = x;
        g[k+1] = y;
        g[k+2] = dx/l;
        g[k+3] = dy/l;
        g[k+4] = l;
        g[k+5] = x+0.5*dx;
        g[k+6] = y+0.5*dy;
    }
}

static void influence(const double *g, int p, double x, double y, double a, double b, bool own, double *out) {
    double u = 0.0;
    double w = -0.5;
    double u1 = -0.15915494309189535;
    double w1 = -0.25;
    double tx = g[p+2];
    double ty = g[p+3];
    if (!own) {
        double dx = x-g[p];
        double dy = y-g[p+1];
        double s = dx*tx+dy*ty;
        double h = dy*tx-dx*ty;
        double l = g[p+4];
        double e = s-l;
        u = 0.07957747154594767*log((sq(s)+sq(h))/(sq(e)+sq(h)));
        w = 0.15915494309189535*atan2(h*l,s*e+sq(h));
        u1 = (s/l)*u+(h/l)*w-0.15915494309189535;
        w1 = (s/l)*w-(h/l)*u;
    }
    double t0 = a*tx+b*ty;
    double z = b*tx-a*ty;
    out[1] = z*u1-t0*w1;
    out[0] = (z*u-t0*w)-out[1];
}

static void panel(double *out) {
    double g[1400];
    int n = 200;
    int s = n+2;
    foil_geometry(g,n);
    for (int k = 0; k < 20; ++k) {
        double a[40602] = {0.0};
        double z[201];
        double basis[2];
        double alpha = -0.12+0.012*d(k);
        double ca = cos(alpha);
        double sa = sin(alpha);
        for (int i = 0; i < n; ++i) {
            int p = 7*i;
            double nx = g[p+3];
            double ny = -g[p+2];
            double prev = 0.0;
            for (int j = 0; j < n; ++j) {
                influence(g,7*j,g[p+5],g[p+6],nx,ny,j==i,basis);
                a[i*s+j] = prev+basis[0];
                prev = basis[1];
            }
            a[i*s+n] = prev;
            a[i*s+n+1] = -(ca*nx+sa*ny);
        }
        a[n*s] = 1.0;
        a[n*s+n] = 1.0;
        dense(a,z,n+1,1);
        double cl = 0.0;
        double cm = 0.0;
        double circ = 0.0;
        double cp_sum = 0.0;
        double vt_sum = 0.0;
        for (int i = 0; i < n; ++i) {
            int p = 7*i;
            double tx = g[p+2];
            double ty = g[p+3];
            double x = g[p+5];
            double y = g[p+6];
            double u = ca*tx+sa*ty;
            for (int j = 0; j < n; ++j) {
                influence(g,7*j,x,y,tx,ty,j==i,basis);
                u = u+(basis[0]*z[j]+basis[1]*z[j+1]);
            }
            double cp = 1.0-sq(u);
            double f = cp*g[p+4];
            double fx = f*-ty;
            double fy = f*tx;
            cl = cl+(fy*ca-fx*sa);
            cm = cm+(y*fx-(x-0.25)*fy);
            circ = circ+0.5*g[p+4]*(z[i]+z[i+1]);
            cp_sum = cp_sum+weight(i)*cp;
            vt_sum = vt_sum+weight(i)*u;
        }
        out[0] = out[0]+weight(k)*(cl-4.0*circ+5.0*cm)/20.0;
        out[1] = out[1]+cp_sum/4000.0;
        out[2] = out[2]+vt_sum/4000.0;
    }
}

/* The planform uses projected span 8, taper 0.5, washout -0.05, sweep 0.18 and dihedral 0.10. */
static double station(int i, int n) {
    if (2*i == n) { return 0.0; }
    if (i == 0) { return -1.0; }
    if (i == n) { return 1.0; }
    if (2*i < n) { return -sin(1.5707963267948966*d(n-2*i)/d(n)); }
    return sin(1.5707963267948966*d(2*i-n)/d(n));
}

static void point(double *g, int k, double y, double frac, double sweep, double dih) {
    double a = fabs(y);
    double twist = -0.05*a;
    double chord = frac*(1.0-0.5*a);
    double b = 4.0*a;
    g[k] = b*sweep+chord*cos(twist);
    g[k+1] = 4.0*y;
    g[k+2] = b*dih-chord*sin(twist);
}

static double leg(double x, double y, double z, double rn, double core) {
    double l = rn;
    if (sq(rn) <= core) { l = sqrt(core); }
    return (1.0+x/l)/(core+(sq(y)+sq(z)));
}

static double horse(const double *g, int j, double px, double py, double pz, double nx, double ny, double nz, double core) {
    double ux = px-g[j];
    double uy = py-g[j+1];
    double uz = pz-g[j+2];
    double vx = px-g[j+3];
    double vy = py-g[j+4];
    double vz = pz-g[j+5];
    double dx = g[j+3]-g[j];
    double dy = g[j+4]-g[j+1];
    double dz = g[j+5]-g[j+2];
    double x = uy*vz-uz*vy;
    double y = uz*vx-ux*vz;
    double z = ux*vy-uy*vx;
    double l1 = sqrt((sq(ux)+sq(uy))+sq(uz));
    double l2 = sqrt((sq(vx)+sq(vy))+sq(vz));
    double a = l1;
    double b = l2;
    if (sq(l1) <= core) { a = sqrt(core); }
    if (sq(l2) <= core) { b = sqrt(core); }
    double den = ((sq(x)+sq(y))+sq(z))+core*((sq(dx)+sq(dy))+sq(dz));
    double bound = (((dx*ux+dy*uy)+dz*uz)/a-((dx*vx+dy*vy)+dz*vz)/b)/den;
    double la = leg(ux,uy,uz,l1,core);
    double lb = leg(vx,vy,vz,l2,core);
    return 0.07957747154594767*(((x*nx+y*ny)+z*nz)*bound+(lb*(nz*vy-ny*vz)-la*(nz*uy-ny*uz)));
}

static void lattice(double *g, int ns, int nc) {
    double sweep = sin(0.18)/cos(0.18);
    double dih = sin(0.10)/cos(0.10);
    for (int i = 0; i < ns*nc; ++i) {
        int k = 12*i;
        double lo = station(i/nc,ns);
        double hi = station(i/nc+1,ns);
        double mid = station(2*(i/nc)+1,2*ns);
        double bound = (d(i%nc)+0.25)/d(nc);
        double coll = (d(i%nc)+0.75)/d(nc);
        double t[6];
        point(g,k,lo,bound,sweep,dih);
        point(g,k+3,hi,bound,sweep,dih);
        point(g,k+6,mid,coll,sweep,dih);
        point(t,0,lo,coll,sweep,dih);
        point(t,3,hi,coll,sweep,dih);
        double a = -0.05*fabs(mid);
        double tx = cos(a);
        double tz = -sin(a);
        double dx = t[3]-t[0];
        double dy = t[4]-t[1];
        double dz = t[5]-t[2];
        double nx = -tz*dy;
        double ny = tz*dx-tx*dz;
        double nz = tx*dy;
        double l = sqrt((sq(nx)+sq(ny))+sq(nz));
        g[k+9] = nx/l;
        g[k+10] = ny/l;
        g[k+11] = nz/l;
    }
}

static void wake(const double *g, const double *x, int n, double y, double z, double core, double *out) {
    double wy = 0.0;
    double wz = 0.0;
    for (int i = 0; i < n; ++i) {
        int k = 12*i;
        double ay = y-g[k+1];
        double az = z-g[k+2];
        double by = y-g[k+4];
        double bz = z-g[k+5];
        double a = x[2*i]/(core+(sq(ay)+sq(az)));
        double b = x[2*i]/(core+(sq(by)+sq(bz)));
        wy = wy+(a*az-b*bz);
        wz = wz+(b*by-a*ay);
    }
    out[0] = 0.15915494309189535*wy;
    out[1] = 0.15915494309189535*wz;
}

static void vlm(double *out) {
    int ns = 32;
    int nc = 8;
    int n = ns*nc;
    double g[3072];
    double a[66048];
    double x[512];
    double wr[2];
    double ca = cos(0.07);
    double sa = sin(0.07);
    double core = sq(1e-7);
    lattice(g,ns,nc);
    for (int i = 0; i < n; ++i) {
        int k = 12*i;
        int o = i*(n+2);
        double nx = g[k+9];
        double ny = g[k+10];
        double nz = g[k+11];
        for (int j = 0; j < n; ++j) {
            a[o+j] = horse(g,12*j,g[k+6],g[k+7],g[k+8],nx,ny,nz,core);
        }
        a[o+n] = -(ca*nx+sa*nz);
        a[o+n+1] = sa*nx-ca*nz;
    }
    dense(a,x,n,2);
    double cl = 0.0;
    double cm = 0.0;
    double roll = 0.0;
    double cla = 0.0;
    double cma = 0.0;
    double drag = 0.0;
    double cirsum = 0.0;
    double strips = 0.0;
    for (int s = 0; s < ns; ++s) {
        double strip_d = 0.0;
        double strip_c = 0.0;
        double strip_w = 0.0;
        double mid = station(2*s+1,2*ns);
        double lo = station(s,ns);
        double hi = station(s+1,ns);
        double tau = (mid-lo)/(hi-lo);
        for (int j = 0; j < nc; ++j) {
            int i = s*nc+j;
            int k = 12*i;
            double y = 0.5*(g[k+1]+g[k+4]);
            double z = 0.5*(g[k+2]+g[k+5]);
            double xx = 0.5*(g[k]+g[k+3])-0.25;
            double dx = g[k+3]-g[k];
            double dy = g[k+4]-g[k+1];
            double dz = g[k+5]-g[k+2];
            double gam = x[2*i];
            double da = x[2*i+1];
            double m0 = -dy*(z*sa+xx*ca);
            double m1 = dy*(xx*sa-z*ca);
            cl = cl+gam*dy;
            cm = cm+gam*m0;
            roll = roll+gam*(y*(ca*dy)-z*(sa*dx-ca*dz));
            cla = cla+da*dy;
            cma = cma+(gam*m1+da*m0);
            wake(g,x,n,g[k+1]+tau*dy,g[k+2]+tau*dz,core,wr);
            strip_d = strip_d+gam*(wr[0]*dz-wr[1]*dy);
            strip_w = strip_w+wr[1];
            strip_c = strip_c+gam;
            cirsum = cirsum+weight(i)*gam;
        }
        drag = drag+strip_d;
        strips = strips+weight(s)*(2.0*strip_c/(1.0-0.5*fabs(mid))+3.0*strip_w/d(nc));
    }
    double c = cl*(2.0/6.0);
    double cd = drag/6.0;
    double den = 3.141592653589793*((64.0/6.0)*cd);
    double e = 0.0;
    if (den > 0.0) { e = sq(c)/den; }
    double scale = (2.0/6.0)/(7.0/9.0);
    out[0] = c+3.0*cd+5.0*(cm*scale)+0.2*(cla*(2.0/6.0))+0.4*(cma*scale)+e+roll*((2.0/6.0)/8.0);
    out[1] = cirsum/d(n);
    out[2] = strips/d(ns);
}

/* Shock-angle bisection and safeguarded PM Newton, with the same tight brackets as Alien. */
static double theta_tan(double z, double k, double c, double d0) {
    return ((2.0*z)/(c+d0*sq(z)))*(1.0-k*(1.0+sq(z)));
}

static double beta_theta(double beta, double k, double c, double d0) {
    double sn = sin(beta);
    double cs = cos(beta);
    double s2 = sq(sn);
    return ((2.0*(sn*cs))/(c*s2+d0*sq(cs)))*(1.0-k/s2);
}

static void shock(double mach, double theta, bool weak, double *out) {
    double k = 1.0/sq(mach);
    double gm = 1.4-1.0;
    double c = gm+2.0*k;
    double d0 = c+2.0;
    double a = 1.0-k;
    double b = a*(d0/c)+3.0*k;
    double q = 4.0*(k*((d0/c)*a));
    double peak = sqrt((2.0*a)/(b+sqrt(sq(b)+q)));
    double beta_peak = atan2(1.0,peak);
    double tgt = sin(theta)/cos(theta);
    double lo = beta_peak;
    double hi = 1.5707963267948966;
    if (weak) {
        lo = atan2(1.0,sqrt((mach-1.0)*(mach+1.0)));
        for (int i = 0; i < 512; ++i) {
            hi = 2.0*lo;
            if (hi >= beta_peak) { hi = beta_peak; }
            if (hi == beta_peak || tgt <= beta_theta(hi,k,c,d0)) { break; }
            lo = hi;
        }
    }
    double beta = 0.0;
    for (int i = 0; i < 65; ++i) {
        beta = 0.5*(lo+hi);
        double turn = beta_theta(beta,k,c,d0);
        if (beta == lo || beta == hi || turn == tgt) { break; }
        if ((turn < tgt) == weak) { lo = beta; } else { hi = beta; }
    }
    double mn = mach*sin(beta);
    double dm = (mn-1.0)*(mn+1.0);
    double r = gm/(1.4+1.0);
    double dp = (1.0+r)*dm;
    double p = 1.0+dp;
    double den = 1.0+r*dm;
    double rho = sq(mn)/den;
    double ent = log1p((r*(dm/(1.0+dm)))*(2.0+dp))/gm-log1p(((2.0/(1.4+1.0))*dm)/den);
    double down = sqrt(den/p)/sin(beta-theta);
    out[0] = beta+atan(theta_tan(peak,k,c,d0))+down;
    out[1] = 0.01*p+rho+p/rho+ent+exp(-ent);
}

static double pm(double mach) {
    double y = sqrt((mach-1.0)*(mach+1.0));
    double a = sqrt((1.4-1.0)/(1.4+1.0));
    double b = (2.0/(1.4+1.0))/(1.0+a);
    return (b/a)*atan(a*y)-atan(b/(1.0/y+a*y));
}

static double pm_inv(double nu) {
    double hi = 2.0;
    for (int i = 0; i < 9; ++i) {
        if (nu <= pm(hi)) { break; }
        hi = 2.0*hi;
    }
    double lo = 0.5*hi;
    double x = 0.5*(lo+hi);
    for (int i = 0; i < 81; ++i) {
        double err = pm(x)-nu;
        if (err < 0.0) { lo = x; } else { hi = x; }
        double mid = 0.5*(lo+hi);
        if (err == 0.0) { return x; }
        if (lo == mid || hi == mid) {
            double other = lo;
            if (err < 0.0) { other = hi; }
            if (fabs(pm(other)-nu) < fabs(err)) { return other; }
            return x;
        }
        double slope = (sqrt((x-1.0)*(x+1.0))/x)/(1.0+0.5*(1.4-1.0)*sq(x));
        double next = x-err/slope;
        x = mid;
        if (next > lo && next < hi) { x = next; }
    }
    return x;
}

static void gas(double *out) {
    double q[2];
    for (int i = 0; i < 50000; ++i) {
        double mach = 1.5+d((37*i)%4096)/128.0;
        double theta = 0.04+d((11*i)%91)*0.0005;
        shock(mach,theta,i%2==0,q);
        double nu = pm(mach);
        double x = pm_inv(nu);
        out[0] = out[0]+weight(i)*q[0];
        out[1] = out[1]+weight(i)*q[1];
        out[2] = out[2]+weight(i)*x;
    }
    for (int i = 0; i < 3; ++i) { out[i] = out[i]/50000.0; }
}

/* Timing, output checks and workload dispatch are not included in the kernels above. */
static double now(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t) != 0) { abort(); }
    return (double)t.tv_sec*1000.0+(double)t.tv_nsec*1e-6;
}

int main(int argc, char **argv) {
    if (argc != 2) { return 2; }
    double out[3] = {0.0};
    void (*run)(double *);
    if (!strcmp(argv[1],"vlm")) { run = vlm; }
    else if (!strcmp(argv[1],"panel")) { run = panel; }
    else if (!strcmp(argv[1],"gas")) { run = gas; }
    else { return 2; }
    double t0 = now();
    run(out);
    double ms = now()-t0;
    if (!isfinite(out[0]) || !isfinite(out[1]) || !isfinite(out[2])) { return 1; }
    printf("%.9f %.0f:%.0f:%.0f\n",ms,round(1e7*out[0]),round(1e7*out[1]),round(1e7*out[2]));
    return 0;
}
