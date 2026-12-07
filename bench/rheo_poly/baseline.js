"use strict";

// Reuse bounded Float64Array storage. Fewer than 12 states or 3 pairs are live at once.
const states = Array.from({length: 32}, () => new Float64Array(4));
const pairs = Array.from({length: 8}, () => new Float64Array(2));
let si = 0, pi = 0;
function state(x, y, z, s) {
    const v = states[si++ & 31];
    v[0] = x; v[1] = y; v[2] = z; v[3] = s;
    return v;
}
function pair(a,b) {
    const v = pairs[pi++ & 7];
    v[0] = a; v[1] = b;
    return v;
}

function langevin(z) {
    if (z < 0.6) {
        let q = z * z;
        let u = -2.3411706819824882e-12 + q * 2.3721017400233653e-13;
        let v = -2.2805151204592183e-10 + q * (2.3106432599002624e-11 + q * u);
        let a = -2.2214608789979678e-8 + q * (2.2507846516808994e-9 + q * v);
        let b = -0.0000021644042808063972 + q * (0.00000021925947851873778 + q * a);
        let c = -0.00021164021164021165 + q * (0.000021377799155576934 + q * b);
        let d = -0.022222222222222223 + q * (0.0021164021164021165 + q * c);
        return z * (0.33333333333333333 + q * d);
    }
    if (z < 2.0) {
        let q = z * z;
        let den = 25.0;
        for (let i = 0; i < 11; i++) {
            den = (23 - 2 * i) + q / den;
        }
        return z / den;
    }
    if (z >= 22.0) {
        return 1.0 - 1.0 / z;
    }
    let x = -2.0 * z;
    let e = Math.exp(x);
    return (1.0 - 1.0 / z) + 2.0 * e / (-Math.expm1(x));
}

function inverse(r) {
    let gap = 1.0 - r;
    let lo = 3.0 * r;
    if (r < 1e-8) {
        return lo;
    }
    if (r >= 0.9545454545454546) {
        return 1.0 / gap;
    }
    let hi = lo / gap;
    let z = r * (3.0 - r * r) / (gap * (1.0 + r));
    for (let i = 0; i <= 80; i++) {
        let err = langevin(z) - r;
        if (err == 0.0 || i == 80) {
            return z;
        }
        if (err < 0.0) {
            lo = z;
        } else {
            hi = z;
        }
        let q = z * z;
        let d;
        if (z < 0.6) {
            d = 0.33333333333333333 + q * (-0.06666666666666667 + q * 0.010582010582010582);
        } else {
            let e = Math.exp(-2.0 * z);
            let v = 1.0 - e;
            d = 1.0 / q - 4.0 * e / (v * v);
        }
        let p = z - err / d;
        let n = (p > lo && p < hi ? p : lo + 0.5 * (hi - lo));
        if (p == z || n == lo || n == hi) {
            return z;
        }
        z = n;
    }
    throw new Error("rheology baseline rejected fixture");
}

function saos(w, tube) {
    let g = 0.0;
    let l = 0.0;
    for (let p = 128; p > 0; p--) {
        let j = (tube ? 2 * p - 1 : p);
        let q = j * j;
        let tau = (tube ? 1.4 / q : 1.1 / (9.869604401089358 * q));
        let weight = (tube ? (0.8105694691387022 * 2.3) / q : 1.5);
        let x = w * tau;
        let z = (x <= 1.0 ? x : 1.0 / x);
        let den = 1.0 + z * z;
        g += weight * (((x <= 1.0 ? z * z : 1.0)) / den);
        l += weight * (z / den);
    }
    return pair(g, l);
}

function chains(count) {
    let sum = 0.0;
    for (let i = 0; i < count; i++) {
        let w = 0.05 + 0.00390625 * ((i * 37) & 1023);
        let r = 0.01 + 0.000953125 * ((i * 11) & 1023);
        let a = saos(w, 0);
        let b = saos(w, 1);
        sum += ((inverse(r) + a[0]) + 3.0 * a[1]) + (5.0 * b[0] + 7.0 * b[1]);
    }
    return sum;
}

function law(q) {
    let y = 0.9 * q;
    let d = 1.0 + y * y;
    let e = (8.0 - 0.7) / Math.sqrt(Math.sqrt(d));
    return pair(q * (0.7 + e), 0.7 + e * (0.5 + 0.5 / d));
}

function gamma_wall(target) {
    let q = target / 8.0;
    let lo = 0.0;
    let hi = 0.0;
    for (let i = 0; i < 96; i++) {
        let v = law(q);
        let e = v[0] - target;
        if (Math.abs(e) <= 2e-15 * target) {
            return q;
        }
        if (e < 0.0) {
            lo = q;
        } else {
            hi = q;
        }
        let p = q - e / v[1];
        q = (p > lo && (hi == 0.0 || p < hi) ? p : ((hi == 0.0 ? lo * 4.0 : lo + 0.5 * (hi - lo))));
    }
    throw new Error("rheology baseline rejected fixture");
}

function integrand(s, w, tau) {
    let v = law(s * w);
    let u = v[0] / tau;
    return (s * (u * u)) * (v[1] * (w / tau));
}

function node(w, tau, mid, half, x, weight) {
    let d = half * x;
    return weight * (integrand(mid - d, w, tau) + integrand(mid + d, w, tau));
}

function gauss(w, tau, a, b) {
    let h = 0.5 * (b - a);
    let m = a + h;
    let p = node(w, tau, m, h, 0.1834346424956498, 0.3626837833783620);
    let q = node(w, tau, m, h, 0.5255324099163290, 0.3137066458778873);
    let s = node(w, tau, m, h, 0.7966664774136267, 0.2223810344533745);
    let u = node(w, tau, m, h, 0.9602898564975363, 0.1012285362903763);
    return h * ((p + q) + (s + u));
}

function quad(w, tau, a, b, old, tol, depth) {
    let mid = 0.5 * (a + b);
    let u = gauss(w, tau, a, mid);
    let v = gauss(w, tau, mid, b);
    let sum = u + v;
    if (Math.abs(sum - old) <= tol) {
        return sum;
    }
    if (depth == 0) {
        throw new Error("rheology baseline rejected fixture");
    }
    return quad(w, tau, a, mid, u, 0.5 * tol, depth - 1) + quad(w, tau, mid, b, v, 0.5 * tol, depth - 1);
}

function cy_integral(w, tw) {
    let knee = (1.0 / 0.9) / w;
    let rel = 1.5e-14;
    let g = gauss(w, tw, 0.0, 1.0);
    if (!((knee > 0.0 && knee < 0.015625))) {
        return quad(w, tw, 0.0, 1.0, g, rel * g, 16);
    }
    let a = 0.0;
    let sum = 0.0;
    let floor = (rel * 0.0009765625) * g;
    for (let j = 0; j < 384; j++) {
        if (a >= 1.0) {
            return sum;
        }
        let next = (a < knee ? knee : 8.0 * a);
        let b = (next < 1.0 ? next : 1.0);
        let q = gauss(w, tw, a, b);
        let tol = rel * q;
        sum += quad(w, tw, a, b, q, (tol > floor ? tol : floor), 16);
        a = b;
    }
    throw new Error("rheology baseline rejected fixture");
}

function flux(tw, hb) {
    if (hb) {
        if (tw <= 0.7) {
            return pair(0.0, 0.0);
        }
        let x = (tw - 0.7) / 1.1;
        let w = x * x;
        let a = 0.7 / tw;
        let d = (tw - 0.7) / tw;
        let v = d * ((a * a / 3.0 + (2.0 * a) * (d / 4.0)) + d * d / 5.0);
        return pair(w, w * v);
    }
    let w = gamma_wall(tw);
    return pair(w, w * cy_integral(w, tw));
}

function pressure(goal, hb) {
    let y = (hb ? 0.7 : 0.0);
    let w = goal * 4.0;
    let x = (hb ? 1.1 * Math.sqrt(w) : 8.0 * w);
    let lo = 0.0;
    let hi = 0.0;
    if (hb) {
        let first = 0.7000000000000001;
        if (flux(first, hb)[1] >= goal) {
            return first;
        }
        lo = first - y;
        if (x < lo) {
            x = lo;
        }
    }
    if (!(hb) && (!(Number.isFinite(x)) || x <= 0.0)) {
        let alt = (0.7 * goal) * 4.0;
        x = (Number.isFinite(alt) && alt > 0.0 ? alt : 1.1235582092889473e307);
    }
    for (let i = 0; i < 96; i++) {
        let tw = x + y;
        let v = flux(tw, hb);
        let e = v[1] - goal;
        if (Math.abs(e) <= 4e-15 * goal) {
            return tw;
        }
        if (e < 0.0) {
            lo = x;
        } else {
            hi = x;
        }
        let den = v[0] - 3.0 * v[1];
        let p = x - tw * (e / den);
        let u = (p > lo && (hi == 0.0 || p < hi) ? p : ((hi == 0.0 ? x * 4.0 : lo + 0.5 * (hi - lo))));
        if (u == lo || u == hi || u + y == tw) {
            if (den > 0.0 && Math.abs(e) <= 2e-15 * den) {
                return tw;
            }
            throw new Error("rheology baseline rejected fixture");
        }
        x = u;
    }
    throw new Error("rheology baseline rejected fixture");
}

function flows(count) {
    let sum = 0.0;
    for (let i = 0; i < count; i++) {
        let hb = i & 1;
        let r = 0.33 + 0.001953125 * (i & 31);
        let dp = 10.0 + 0.0625 * ((i * 13) & 1023);
        let rad = 0.5 * r;
        let geom = 3.141592653589793 * ((r * r) * r);
        let q = geom * flux(rad * dp, hb)[1];
        sum += pressure(q / geom, hb) / rad + 9.0 * q;
    }
    return sum;
}

function extra(v) {
    let t = (v[0] + v[1]) + v[2];
    return t / (45.0 - t);
}

function admissible(v, fene) {
    let ax = 1.0 + v[0];
    let ay = 1.0 + v[1];
    let az = 1.0 + v[2];
    return Number.isFinite(ax) && Number.isFinite(ay) && Number.isFinite(az) && ax > 0.0 && ay > 0.0 && az > 0.0 && v[3] * (v[3] / ax) < ay && (!(fene) || ((v[0] + v[1]) + v[2] < 45.0 && (ax + ay) + az < 48.0));
}

function rhs(v, w, fene, ext) {
    let ax = 1.0 + v[0];
    let ay = 1.0 + v[1];
    let az = 1.0 + v[2];
    let dx = (ext ? (2.0 * w) * ax : (2.0 * w) * v[3]);
    let dy = (ext ? -w * ay : 0.0);
    let dz = (ext ? -w * az : 0.0);
    let ds = (ext ? (0.5 * w) * v[3] : w * ay);
    if (fene) {
        let f = extra(v);
        return state(dx - v[0] - f * ax, dy - v[1] - f * ay, dz - v[2] - f * az, ds - v[3] - f * v[3]);
    }
    let a = 0.275;
    let ss = v[3] * v[3];
    return state(dx - v[0] - a * (ss + v[0] * v[0]), dy - v[1] - a * (ss + v[1] * v[1]), dz - v[2] - a * (v[2] * v[2]), ds - v[3] - a * (v[3] * (v[0] + v[1])));
}

function axpy(v, s, a) {
    return state(v[0] + s * a[0], v[1] + s * a[1], v[2] + s * a[2], v[3] + s * a[3]);
}

function rk4(v, w, fene, ext, h) {
    if (!(admissible(v, fene))) {
        throw new Error("rheology baseline rejected fixture");
    }
    let a = rhs(v, w, fene, ext);
    let p = axpy(v, 0.5 * h, a);
    if (!(admissible(p, fene))) {
        throw new Error("rheology baseline rejected fixture");
    }
    let b = rhs(p, w, fene, ext);
    let q = axpy(v, 0.5 * h, b);
    if (!(admissible(q, fene))) {
        throw new Error("rheology baseline rejected fixture");
    }
    let c = rhs(q, w, fene, ext);
    let z = axpy(v, h, c);
    if (!(admissible(z, fene))) {
        throw new Error("rheology baseline rejected fixture");
    }
    let k = rhs(z, w, fene, ext);
    let sum = axpy(axpy(a, 1.0, k), 2.0, axpy(b, 1.0, c));
    let result = axpy(v, h / 6.0, sum);
    if (!(admissible(result, fene))) {
        throw new Error("rheology baseline rejected fixture");
    }
    return result;
}

function startups(count) {
    let sum = 0.0;
    for (let i = 0; i < count; i++) {
        let fene = i & 1;
        let ext = (i & 2) != 0;
        let w = 0.2 + 0.00390625 * ((i * 7) & 255);
        let t = 0.9 + 0.00390625 * ((i * 23) & 127);
        let h = t / 200.0;
        let v = state(0.0, 0.0, 0.0, 0.0);
        for (let j = 0; j < 200; j++) {
            v = rk4(v, w, fene, ext, h);
        }
        let g = 1.4 * (1.0 + ((fene ? extra(v) : 0.0)));
        let eta = (ext ? 0.0 : 0.2 + g * (v[3] / w));
        let ee = (ext ? 3.0 * 0.2 + g * ((v[0] - v[1]) / w) : 0.0);
        let shear = (ext ? 0.0 : 0.2 * w + g * v[3]);
        let n1 = (ext ? w * ee : g * (v[0] - v[1]));
        let n2 = g * (v[1] - v[2]);
        sum += (shear + 3.0 * n1) + (5.0 * n2 + (7.0 * eta + 11.0 * ee));
    }
    return sum;
}

if (!(chains(640)>0 && flows(640)>0 && startups(640)>0)) throw new Error("invalid warmup");
const ns = () => performance.now() * 1e6;
const start=ns();
const a=Math.trunc(0.5+10000.0*chains(50000)), t1=ns();
const b=Math.trunc(0.5+10000.0*flows(10000)), t2=ns();
const c=Math.trunc(0.5+10000.0*startups(500)), t3=ns();
console.log(Math.round(t1-start),Math.round(t2-t1),Math.round(t3-t2),a,b,c);
