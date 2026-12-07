'use strict';
const { performance } = require('node:perf_hooks');
const fail = message => { throw new Error(message); };

function sq(x) {
    return x*x;
}

function weight(i) {
    return (1 + i*13%97);
}

// Pivoted row LU, with active-row swaps and all right-hand sides in the augmented columns.
function dense(a, x, n, nr) {
    let s = n + nr;
    for (let k = 0; k < n; ++k) {
        let p = k;
        let best = 0.0;
        for (let i = k; i < n; ++i) {
            let q = Math.abs(a[i*s+k]);
            if (q > best) {
                best = q;
                p = i;
            }
        }
        if (best == 0.0 || !Number.isFinite(best)) { fail("singular pivot"); }
        if (p != k) {
            for (let j = k; j < s; ++j) {
                let r = a[k*s+j];
                a[k*s+j] = a[p*s+j];
                a[p*s+j] = r;
            }
        }
        for (let i = k+1; i < n; ++i) {
            let f = a[i*s+k]/a[k*s+k];
            for (let j = k+1; j < s; ++j) {
                a[i*s+j] = a[i*s+j]-f*a[k*s+j];
            }
        }
    }
    for (let k = 0; k < n; ++k) {
        let i = n-1-k;
        for (let j = 0; j < nr; ++j) {
            let sum = a[i*s+n+j];
            for (let c = i+1; c < n; ++c) {
                sum = sum-a[i*s+c]*x[c*nr+j];
            }
            x[i*nr+j] = sum/a[i*s+i];
        }
    }
}

// Cosine-clustered NACA 2412 and midpoint geometry.
function foil_geometry(g, n) {
    const xy = new Float64Array(400);
    xy[0] = 1.0;
    xy[1] = 0.0;
    for (let i = 1; i < n; ++i) {
        let j = i;
        let sign = 5.0;
        if (i > n/2) {
            j = n-i;
            sign = -5.0;
        }
        let x = 0.5*(1.0+Math.cos(6.283185307179586*((j)/(n))));
        let q = 0.6;
        if (x < 0.4) { q = 0.4; }
        let dx = x-0.4;
        let cam = 0.02/sq(q);
        let yc = 0.02-cam*sq(dx);
        let slope = -2.0*(cam*dx);
        let yt = sign*(0.12*(0.2969*Math.sqrt(x)+x*(-0.126+x*(-0.3516+x*(0.2843+x*-0.1036)))));
        let yn = yt/Math.sqrt(1.0+sq(slope));
        xy[2*i] = x-slope*yn;
        xy[2*i+1] = yc+yn;
    }
    for (let i = 0; i < n; ++i) {
        let j = (i+1)%n;
        let x = xy[2*i];
        let y = xy[2*i+1];
        let dx = xy[2*j]-x;
        let dy = xy[2*j+1]-y;
        let l = Math.sqrt(sq(dx)+sq(dy));
        let k = 7*i;
        g[k] = x;
        g[k+1] = y;
        g[k+2] = dx/l;
        g[k+3] = dy/l;
        g[k+4] = l;
        g[k+5] = x+0.5*dx;
        g[k+6] = y+0.5*dy;
    }
}

// Exterior linear vortex endpoint influences from analytic source moments.
function influence(g, p, x, y, a, b, own, out) {
    let u = 0.0;
    let w = -0.5;
    let u1 = -0.15915494309189535;
    let w1 = -0.25;
    let tx = g[p+2];
    let ty = g[p+3];
    if (!own) {
        let dx = x-g[p];
        let dy = y-g[p+1];
        let s = dx*tx+dy*ty;
        let h = dy*tx-dx*ty;
        let l = g[p+4];
        let e = s-l;
        u = 0.07957747154594767*Math.log((sq(s)+sq(h))/(sq(e)+sq(h)));
        w = 0.15915494309189535*Math.atan2(h*l, s*e+sq(h));
        u1 = (s/l)*u+(h/l)*w-0.15915494309189535;
        w1 = (s/l)*w-(h/l)*u;
    }
    let t0 = a*tx+b*ty;
    let z = b*tx-a*ty;
    out[1] = z*u1-t0*w1;
    out[0] = (z*u-t0*w)-out[1];
}

// Twenty full factorizations and surface pressure integrations.
function panel(out) {
    const g = new Float64Array(1400);
    let n = 200;
    let s = n+2;
    foil_geometry(g, n);
    for (let k = 0; k < 20; ++k) {
        const a = new Float64Array(40602);
        const z = new Float64Array(201);
        const basis = new Float64Array(2);
        let alpha = -0.12+0.012*(k);
        let ca = Math.cos(alpha);
        let sa = Math.sin(alpha);
        for (let i = 0; i < n; ++i) {
            let p = 7*i;
            let nx = g[p+3];
            let ny = -g[p+2];
            let prev = 0.0;
            for (let j = 0; j < n; ++j) {
                influence(g, 7*j, g[p+5], g[p+6], nx, ny, j==i, basis);
                a[i*s+j] = prev+basis[0];
                prev = basis[1];
            }
            a[i*s+n] = prev;
            a[i*s+n+1] = -(ca*nx+sa*ny);
        }
        a[n*s] = 1.0;
        a[n*s+n] = 1.0;
        dense(a, z, n+1, 1);
        let cl = 0.0;
        let cm = 0.0;
        let circ = 0.0;
        let cp_sum = 0.0;
        let vt_sum = 0.0;
        for (let i = 0; i < n; ++i) {
            let p = 7*i;
            let tx = g[p+2];
            let ty = g[p+3];
            let x = g[p+5];
            let y = g[p+6];
            let u = ca*tx+sa*ty;
            for (let j = 0; j < n; ++j) {
                influence(g, 7*j, x, y, tx, ty, j==i, basis);
                u = u+(basis[0]*z[j]+basis[1]*z[j+1]);
            }
            let cp = 1.0-sq(u);
            let f = cp*g[p+4];
            let fx = f*-ty;
            let fy = f*tx;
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

// Exactly reflected cosine span grid.
function station(i, n) {
    if (2*i == n) { return 0.0; }
    if (i == 0) { return -1.0; }
    if (i == n) { return 1.0; }
    if (2*i < n) { return -Math.sin(1.5707963267948966*(n-2*i)/(n)); }
    return Math.sin(1.5707963267948966*(2*i-n)/(n));
}

function point(g, k, y, frac, sweep, dih) {
    let a = Math.abs(y);
    let twist = -0.05*a;
    let chord = frac*(1.0-0.5*a);
    let b = 4.0*a;
    g[k] = b*sweep+chord*Math.cos(twist);
    g[k+1] = 4.0*y;
    g[k+2] = b*dih-chord*Math.sin(twist);
}

function leg(x, y, z, rn, core) {
    let l = rn;
    if (sq(rn) <= core) { l = Math.sqrt(core); }
    return (1.0+x/l)/(core+(sq(y)+sq(z)));
}

// Regularized finite segment plus both semi-infinite legs.
function horse(g, j, px, py, pz, nx, ny, nz, core) {
    let ux = px-g[j];
    let uy = py-g[j+1];
    let uz = pz-g[j+2];
    let vx = px-g[j+3];
    let vy = py-g[j+4];
    let vz = pz-g[j+5];
    let dx = g[j+3]-g[j];
    let dy = g[j+4]-g[j+1];
    let dz = g[j+5]-g[j+2];
    let x = uy*vz-uz*vy;
    let y = uz*vx-ux*vz;
    let z = ux*vy-uy*vx;
    let l1 = Math.sqrt((sq(ux)+sq(uy))+sq(uz));
    let l2 = Math.sqrt((sq(vx)+sq(vy))+sq(vz));
    let a = l1;
    let b = l2;
    if (sq(l1) <= core) { a = Math.sqrt(core); }
    if (sq(l2) <= core) { b = Math.sqrt(core); }
    let den = ((sq(x)+sq(y))+sq(z))+core*((sq(dx)+sq(dy))+sq(dz));
    let bound = (((dx*ux+dy*uy)+dz*uz)/a-((dx*vx+dy*vy)+dz*vz)/b)/den;
    let la = leg(ux, uy, uz, l1, core);
    let lb = leg(vx, vy, vz, l2, core);
    return 0.07957747154594767*(((x*nx+y*ny)+z*nz)*bound+(lb*(nz*vy-ny*vz)-la*(nz*uy-ny*uz)));
}

function lattice(g, ns, nc) {
    let sweep = Math.sin(0.18)/Math.cos(0.18);
    let dih = Math.sin(0.10)/Math.cos(0.10);
    for (let i = 0; i < ns*nc; ++i) {
        let k = 12*i;
        let lo = station(Math.trunc(Math.trunc(i/nc)), ns);
        let hi = station(Math.trunc(Math.trunc(i/nc))+1, ns);
        let mid = station(2*(Math.trunc(Math.trunc(i/nc)))+1, 2*ns);
        let bound = ((i%nc)+0.25)/(nc);
        let coll = ((i%nc)+0.75)/(nc);
        const t = new Float64Array(6);
        point(g, k, lo, bound, sweep, dih);
        point(g, k+3, hi, bound, sweep, dih);
        point(g, k+6, mid, coll, sweep, dih);
        point(t, 0, lo, coll, sweep, dih);
        point(t, 3, hi, coll, sweep, dih);
        let a = -0.05*Math.abs(mid);
        let tx = Math.cos(a);
        let tz = -Math.sin(a);
        let dx = t[3]-t[0];
        let dy = t[4]-t[1];
        let dz = t[5]-t[2];
        let nx = -tz*dy;
        let ny = tz*dx-tx*dz;
        let nz = tx*dy;
        let l = Math.sqrt((sq(nx)+sq(ny))+sq(nz));
        g[k+9] = nx/l;
        g[k+10] = ny/l;
        g[k+11] = nz/l;
    }
}

function wake(g, x, n, y, z, core, out) {
    let wy = 0.0;
    let wz = 0.0;
    for (let i = 0; i < n; ++i) {
        let k = 12*i;
        let ay = y-g[k+1];
        let az = z-g[k+2];
        let by = y-g[k+4];
        let bz = z-g[k+5];
        let a = x[2*i]/(core+(sq(ay)+sq(az)));
        let b = x[2*i]/(core+(sq(by)+sq(bz)));
        wy = wy+(a*az-b*bz);
        wz = wz+(b*by-a*ay);
    }
    out[0] = 0.15915494309189535*wy;
    out[1] = 0.15915494309189535*wz;
}

// Full AIC, two right-hand sides, moments and Trefftz-plane drag.
function vlm(out) {
    let ns = 32;
    let nc = 8;
    let n = ns*nc;
    const g = new Float64Array(3072);
    const a = new Float64Array(66048);
    const x = new Float64Array(512);
    const wr = new Float64Array(2);
    let ca = Math.cos(0.07);
    let sa = Math.sin(0.07);
    let core = sq(1e-7);
    lattice(g, ns, nc);
    for (let i = 0; i < n; ++i) {
        let k = 12*i;
        let o = i*(n+2);
        let nx = g[k+9];
        let ny = g[k+10];
        let nz = g[k+11];
        for (let j = 0; j < n; ++j) {
            a[o+j] = horse(g, 12*j, g[k+6], g[k+7], g[k+8], nx, ny, nz, core);
        }
        a[o+n] = -(ca*nx+sa*nz);
        a[o+n+1] = sa*nx-ca*nz;
    }
    dense(a, x, n, 2);
    let cl = 0.0;
    let cm = 0.0;
    let roll = 0.0;
    let cla = 0.0;
    let cma = 0.0;
    let drag = 0.0;
    let cirsum = 0.0;
    let strips = 0.0;
    for (let s = 0; s < ns; ++s) {
        let strip_d = 0.0;
        let strip_c = 0.0;
        let strip_w = 0.0;
        let mid = station(2*s+1, 2*ns);
        let lo = station(s, ns);
        let hi = station(s+1, ns);
        let tau = (mid-lo)/(hi-lo);
        for (let j = 0; j < nc; ++j) {
            let i = s*nc+j;
            let k = 12*i;
            let y = 0.5*(g[k+1]+g[k+4]);
            let z = 0.5*(g[k+2]+g[k+5]);
            let xx = 0.5*(g[k]+g[k+3])-0.25;
            let dx = g[k+3]-g[k];
            let dy = g[k+4]-g[k+1];
            let dz = g[k+5]-g[k+2];
            let gam = x[2*i];
            let da = x[2*i+1];
            let m0 = -dy*(z*sa+xx*ca);
            let m1 = dy*(xx*sa-z*ca);
            cl = cl+gam*dy;
            cm = cm+gam*m0;
            roll = roll+gam*(y*(ca*dy)-z*(sa*dx-ca*dz));
            cla = cla+da*dy;
            cma = cma+(gam*m1+da*m0);
            wake(g, x, n, g[k+1]+tau*dy, g[k+2]+tau*dz, core, wr);
            strip_d = strip_d+gam*(wr[0]*dz-wr[1]*dy);
            strip_w = strip_w+wr[1];
            strip_c = strip_c+gam;
            cirsum = cirsum+weight(i)*gam;
        }
        drag = drag+strip_d;
        strips = strips+weight(s)*(2.0*strip_c/(1.0-0.5*Math.abs(mid))+3.0*strip_w/(nc));
    }
    let c = cl*(2.0/6.0);
    let cd = drag/6.0;
    let den = 3.141592653589793*((64.0/6.0)*cd);
    let e = 0.0;
    if (den > 0.0) { e = sq(c)/den; }
    let scale = (2.0/6.0)/(7.0/9.0);
    out[0] = c+3.0*cd+5.0*(cm*scale)+0.2*(cla*(2.0/6.0))+0.4*(cma*scale)+e+roll*((2.0/6.0)/8.0);
    out[1] = cirsum/(n);
    out[2] = strips/(ns);
}

function theta_tan(z, k, c, d0) {
    return ((2.0*z)/(c+d0*sq(z)))*(1.0-k*(1.0+sq(z)));
}

function beta_theta(beta, k, c, d0) {
    let sn = Math.sin(beta);
    let cs = Math.cos(beta);
    let s2 = sq(sn);
    return ((2.0*(sn*cs))/(c*s2+d0*sq(cs)))*(1.0-k/s2);
}

// Attached branches in cotangent space, and equivalent normal shock ratios.
function shock(mach, theta, weak, out) {
    let k = 1.0/sq(mach);
    let gm = 1.4-1.0;
    let c = gm+2.0*k;
    let d0 = c+2.0;
    let a = 1.0-k;
    let b = a*(d0/c)+3.0*k;
    let q = 4.0*(k*((d0/c)*a));
    let peak = Math.sqrt((2.0*a)/(b+Math.sqrt(sq(b)+q)));
    let beta_peak = Math.atan2(1.0, peak);
    let tgt = Math.sin(theta)/Math.cos(theta);
    let lo = beta_peak;
    let hi = 1.5707963267948966;
    if (weak) {
        lo = Math.atan2(1.0, Math.sqrt((mach-1.0)*(mach+1.0)));
        for (let i = 0; i < 512; ++i) {
            hi = 2.0*lo;
            if (hi >= beta_peak) { hi = beta_peak; }
            if (hi == beta_peak || tgt <= beta_theta(hi, k, c, d0)) { break; }
            lo = hi;
        }
    }
    let beta = 0.0;
    for (let i = 0; i < 65; ++i) {
        beta = 0.5*(lo+hi);
        let turn = beta_theta(beta, k, c, d0);
        if (beta == lo || beta == hi || turn == tgt) { break; }
        if ((turn < tgt) == weak) { lo = beta; } else { hi = beta; }
    }
    let mn = mach*Math.sin(beta);
    let dm = (mn-1.0)*(mn+1.0);
    let r = gm/(1.4+1.0);
    let dp = (1.0+r)*dm;
    let p = 1.0+dp;
    let den = 1.0+r*dm;
    let rho = sq(mn)/den;
    let ent = Math.log1p((r*(dm/(1.0+dm)))*(2.0+dp))/gm-Math.log1p(((2.0/(1.4+1.0))*dm)/den);
    let down = Math.sqrt(den/p)/Math.sin(beta-theta);
    out[0] = beta+Math.atan(theta_tan(peak, k, c, d0))+down;
    out[1] = 0.01*p+rho+p/rho+ent+Math.exp(-ent);
}

function pm(mach) {
    let y = Math.sqrt((mach-1.0)*(mach+1.0));
    let a = Math.sqrt((1.4-1.0)/(1.4+1.0));
    let b = (2.0/(1.4+1.0))/(1.0+a);
    return (b/a)*Math.atan(a*y)-Math.atan(b/(1.0/y+a*y));
}

// Bracketed Newton inversion using the analytic derivative.
function pm_inv(nu) {
    let hi = 2.0;
    for (let i = 0; i < 9; ++i) {
        if (nu <= pm(hi)) { break; }
        hi = 2.0*hi;
    }
    let lo = 0.5*hi;
    let x = 0.5*(lo+hi);
    for (let i = 0; i < 81; ++i) {
        let err = pm(x)-nu;
        if (err < 0.0) { lo = x; } else { hi = x; }
        let mid = 0.5*(lo+hi);
        if (err == 0.0) { return x; }
        if (lo == mid || hi == mid) {
            let other = lo;
            if (err < 0.0) { other = hi; }
            if (Math.abs(pm(other)-nu) < Math.abs(err)) { return other; }
            return x;
        }
        let slope = (Math.sqrt((x-1.0)*(x+1.0))/x)/(1.0+0.5*(1.4-1.0)*sq(x));
        let next = x-err/slope;
        x = mid;
        if (next > lo && next < hi) { x = next; }
    }
    return x;
}

function gas(out) {
    const q = new Float64Array(2);
    for (let i = 0; i < 50000; ++i) {
        let mach = 1.5+((37*i)%4096)/128.0;
        let theta = 0.04+((11*i)%91)*0.0005;
        shock(mach, theta, i%2==0, q);
        let nu = pm(mach);
        let x = pm_inv(nu);
        out[0] = out[0]+weight(i)*q[0];
        out[1] = out[1]+weight(i)*q[1];
        out[2] = out[2]+weight(i)*x;
    }
    for (let i = 0; i < 3; ++i) { out[i] = out[i]/50000.0; }
}

const workload = process.argv[2];
const run = { vlm, panel, gas }[workload];
if (typeof run !== 'function') fail('unknown workload');
const out = new Float64Array(3);
// Full workloads are millisecond-scale. Run 500 untimed full VLM solves even on faster hosts.
const warm = workload === 'vlm' ? 500 : 15;
for (let i = 0; i < warm; ++i) { out.fill(0); run(out); }
out.fill(0);
const t0 = performance.now();
run(out);
const ms = performance.now() - t0;
if (!out.every(Number.isFinite)) fail('nonfinite workload result');
const sig = Array.from(out, x => Math.sign(x) * Math.round(Math.abs(x) * 1e7));
console.log(`${ms.toFixed(9)} ${sig.join(':')}`);
