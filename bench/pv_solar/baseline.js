// Matched scalar photovoltaic benchmark baseline. See README.md for the fixture contract.
'use strict';

// Multi-return scratch is shared: every caller consumes both lanes before the next call.
const scratch = new Float64Array(2);
function pair(x, y) { scratch[0] = x; scratch[1] = y; return scratch; }
// The work loops reuse the two model slots selected by call order.
const models = [{il:0,i0:0,rs:0,g:0,a:0}, {il:0,i0:0,rs:0,g:0,a:0}];
let slot = 0;
function cell(il, i0, rs, g, a) {
    const p = models[slot];
    slot ^= 1;
    p.il = il; p.i0 = i0; p.rs = rs; p.g = g; p.a = a;
    return p;
}

// Newton in the log domain; no exponentiation of large positive inputs.
function omega(y) {
    if ((y < (-38.0))) {
        return Math.exp(y);
    }
    let w = ((y < 1.0) ? Math.exp(y) : (y - Math.log(y)));
    let j = 0;
    while ((j <= 7)) {
        const r = ((y - w) - Math.log(w));
        const v = (w + (r * (w / (w + 1.0))));
        if ((w === v)) {
            return v;
        }
        w = v;
        j += 1;
    }
    return w;
}

// Inversion of x + exp(x+l) = b without subtracting large, nearly equal values.
function elin(b, l) {
    const y = (b + l);
    const w = omega(y);
    return ((y > 1.0) ? (Math.log(w) - l) : (b - w));
}

// Photocurrent less dark diode and shunt loss, and minus dI/dx.
function junction(p, x) {
    const ga = (p.g * p.a);
    return pair(((p.il - (p.i0 * Math.expm1(x))) - (ga * x)), (ga + (p.i0 * Math.exp(x))));
}

// Lambert solution followed by one junction-residual correction.
function direct(p, v) {
    const den = (p.a * (1.0 + (p.rs * p.g)));
    const l = ((Math.log(p.rs) + Math.log(p.i0)) - Math.log(den));
    const b = ((v + (p.rs * (p.il + p.i0))) / den);
    const x = elin(b, l);
    const j = junction(p, x);
    return (x + (((v - (p.a * x)) + (p.rs * j[0])) / (p.a + (p.rs * j[1]))));
}

// Select the less cancellation-prone equation for terminal current.
function terminal(p, v, x) {
    const j = junction(p, x);
    if (((p.rs * j[1]) > p.a)) {
        return (((p.a * x) - v) / p.rs);
    }
    return j[0];
}

// Inverse voltage and analytic slope along the single-diode curve.
function vslope(p, i) {
    const d = (p.il - i);
    const ga = (p.g * p.a);
    let x = elin(((d + p.i0) / ga), (Math.log(p.i0) - Math.log(ga)));
    const z = ((d - (p.i0 * Math.expm1(x))) - (ga * x));
    x += (z / (ga + (p.i0 * Math.exp(x))));
    const v = ((p.a * x) - (p.rs * i));
    return pair(v, (((-p.a) / (ga + (p.i0 * Math.exp(x)))) - p.rs));
}

// Bisect terminal power stationarity in the junction coordinate.
function sde_mpp(p) {
    const oc = vslope(p, 0.0)[0];
    let lo = direct(p, 0.0);
    const sc = terminal(p, 0.0, lo);
    let hi = (oc / p.a);
    let n = 90;
    let x = lo;
    while ((n >= 0)) {
        x = (lo + (0.5 * (hi - lo)));
        if (((n === 0) || (x === lo) || (x === hi))) {
            break;
        }
        const j = junction(p, x);
        const v = ((p.a * x) - (p.rs * j[0]));
        const sign = (j[0] - (v * (j[1] / (p.a + (p.rs * j[1])))));
        if ((sign > 0.0)) {
            lo = x;
        } else {
            if ((sign < 0.0)) {
                hi = x;
            } else {
                break;
            }
        }
        n -= 1;
    }
    const i = junction(p, x)[0];
    return ((((p.a * x) - (p.rs * i)) * i) + (oc + sc));
}

// Five terminal voltages and one MPP per operating point.
function diode(k) {
    const u = ((k % 257) / 256.0);
    const q = ((k % 97) / 96.0);
    const p = cell((4.3 + (4.6 * u)), 2e-09, (0.15 + (0.3 * q)), (1.0 / 250.0), 0.9);
    let total = sde_mpp(p);
    let j = 0;
    while ((j < 5)) {
        const v = (4.0 + (4.0 * j));
        total += terminal(p, v, direct(p, v));
        j += 1;
    }
    return total;
}

// Spencer sun position, Kasten-Young absolute mass and Hay-Davies POA.
function solar(k) {
    const site = Math.trunc(k / 8760);
    const j = (k % 8760);
    const x = (0.01721420632103996 * Math.trunc(j / 24));
    const hour = (j % 24);
    const lat = ((-37.6) + (16.4 * site));
    const lon = ((-121.4) + (50.3 * site));
    const c = Math.cos(x);
    const s = Math.sin(x);
    const c2 = Math.cos((2.0 * x));
    const s2 = Math.sin((2.0 * x));
    const e = (229.1831180523293 * (7.5e-06 + ((0.001868 * c) + (((-0.032077) * s) + (((-0.014615) * c2) - (0.040849 * s2))))));
    const decl = (0.006918 + (((-0.399912) * c) + ((0.070257 * s) + (((-0.006758) * c2) + ((0.000907 * s2) + (((-0.002697) * Math.cos((3.0 * x))) + (0.00148 * Math.sin((3.0 * x)))))))));
    let ha = (((15.0 * (hour - 12.0)) + lon) + (0.25 * e));
    if ((ha > 180.0)) {
        ha -= 360.0;
    } else {
        if ((ha < (-180.0))) {
            ha += 360.0;
        }
    }
    const rad = 0.017453292519943295;
    const deg = 57.29577951308232;
    const sl = Math.sin((rad * lat));
    const cl = Math.cos((rad * lat));
    const sd = Math.sin(decl);
    const cd = Math.cos(decl);
    const east = ((-Math.sin((rad * ha))) * cd);
    const h = (Math.cos((rad * ha)) * cd);
    const north = ((cl * sd) - (sl * h));
    const up = ((sl * sd) + (cl * h));
    const z = (deg * Math.atan2(Math.sqrt(((east * east) + (north * north))), up));
    let az = (deg * Math.atan2(east, north));
    if ((az < 0.0)) {
        az += 360.0;
    }
    const out = (z + (0.1 * az));
    if ((z >= 90.0)) {
        return out;
    }
    const cz = Math.cos((rad * z));
    const am = ((1.0 / (cz + (0.50572 * Math.pow((96.07995 - z), (-1.6364))))) * (100000.0 / 101325.0));
    const extra = (1366.1 * (1.00011 + ((0.034221 * c) + ((0.00128 * s) + ((0.000719 * c2) + (7.7e-05 * s2))))));
    const tilt = (rad * (18.0 + (4.0 * site)));
    let mu = ((cz * Math.cos(tilt)) + ((Math.sin((rad * z)) * Math.sin(tilt)) * Math.cos((rad * (az - 179.0)))));
    if ((mu < 0.0)) {
        mu = 0.0;
    }
    if ((mu > 1.0)) {
        mu = 1.0;
    }
    const ai = (740.0 / extra);
    const rb = (mu / ((cz > 0.0174524064372836) ? cz : 0.0174524064372836));
    const sky = (0.5 * (1.0 + Math.cos(tilt)));
    const poa = (((740.0 * mu) + (140.0 * ((ai * rb) + ((1.0 - ai) * sky)))) + ((((740.0 * cz) + 140.0) * 0.22) * (1.0 - sky)));
    return (out + (am + poa));
}

// Evaluate both active groups, including one-sided tangents at activation.
function curve(p, q, kp, kq, i, right) {
    let vb = (-0.5);
    let db = 0.0;
    let vd = (-0.5);
    let dd = 0.0;
    if (((i < kp) || ((i === kp) && (!right)))) {
        const b = vslope(p, i);
        vb = b[0];
        db = b[1];
    }
    if (((i < kq) || ((i === kq) && (!right)))) {
        const d = vslope(q, i);
        vd = d[0];
        dd = d[1];
    }
    return pair(((vb + vb) + vd), ((db + db) + dd));
}

// Bracketed Newton for the short-circuit current under bypass clamping.
function string_sc(p, q, kp, kq, hi0) {
    let lo = 0.0;
    let hi = hi0;
    let x = (0.5 * hi);
    let n = 100;
    while (((n > 0) && (x !== lo) && (x !== hi))) {
        const z = curve(p, q, kp, kq, x, false);
        const v = z[0];
        const d = z[1];
        if (((v === 0.0) && (d < 0.0))) {
            return x;
        }
        if ((v > 0.0)) {
            lo = x;
        } else {
            hi = x;
        }
        const nx = ((d !== 0.0) ? (x - (v / d)) : lo);
        x = (((nx > lo) && (nx < hi) && (Math.abs((nx - x)) < (0.75 * (hi - lo)))) ? nx : (lo + (0.5 * (hi - lo))));
        n -= 1;
    }
    return hi;
}

// Power stationarity on the selected string active set.
function d_power(p, q, kp, kq, i, right) {
    const j = curve(p, q, kp, kq, i, right);
    return (j[0] + (i * j[1]));
}

// Identify and bisect the unique local peak on an active set.
function peak(p, q, kp, kq, low, high) {
    if (((d_power(p, q, kp, kq, low, true) <= 0.0) || (d_power(p, q, kp, kq, high, false) >= 0.0))) {
        return 0.0;
    }
    let x = low;
    let lo = low;
    let hi = high;
    let n = 82;
    while ((n >= 0)) {
        x = (lo + (0.5 * (hi - lo)));
        if (((n === 0) || (x === lo) || (x === hi))) {
            break;
        }
        if ((d_power(p, q, kp, kq, x, false) > 0.0)) {
            lo = x;
        } else {
            hi = x;
        }
        n -= 1;
    }
    return (x * curve(p, q, kp, kq, x, false)[0]);
}

// Geometric Planck tail and its derivative for the fixture domain (z >= 0.5).
function photons(x, z) {
    const e = Math.exp((-z));
    let t = e;
    let s = 0.0;
    let ds = 0.0;
    let j = 1;
    while ((j <= 88)) {
        const n = (1.0 / j);
        const d = (t * ((x * x) + ((2.0 * n) * (x + n))));
        const u = (s + (d * n));
        const du = (ds + d);
        if (((u === s) && (du === ds))) {
            return pair(u, du);
        }
        s = u;
        ds = du;
        t *= e;
        j += 1;
    }
    return pair(s, ds);
}

// Generalized Bose-Einstein detailed balance at 6000 K and 300 K.
function sq(eg) {
    const kc = (8.617333262145179e-05 * 300.0);
    const area = (2.16e-05 * (20.0 * (20.0 * 20.0)));
    const x = (eg / kc);
    const xs = (x / 20.0);
    const sun = photons(xs, xs)[0];
    const dark = photons(x, x)[0];
    const light = (2.16e-05 * ((8000.0 * sun) - dark));
    let lo = 0.0;
    let hi = x;
    let n = 64;
    while ((n > 0)) {
        const v = (lo + (0.5 * (hi - lo)));
        if (((v === lo) || (v === hi))) {
            break;
        }
        const p = photons(x, (x - v));
        if (((light - (p[0] - dark)) > (v * p[1]))) {
            lo = v;
        } else {
            hi = v;
        }
        n -= 1;
    }
    const emit = photons(x, (x - lo))[0];
    return (((lo * (light - (emit - dark))) / ((area * 20.0) * 6.493939402266829)) + (lo * kc));
}

// Three 20-cell groups; the bright bypass knees are above short circuit.
function shade(k) {
    const u = ((k % 251) / 250.0);
    const il = (7.0 + (1.2 * u));
    const g = (0.32 + (0.12 * u));
    const p = cell(il, 2e-09, 0.12, (1.0 / 300.0), 0.8);
    const q = cell((il * g), 2e-09, 0.12, (1.0 / (300.0 / g)), 0.8);
    const kp = terminal(p, (-0.5), direct(p, (-0.5)));
    const kq = terminal(q, (-0.5), direct(q, (-0.5)));
    const ip = terminal(p, 0.0, direct(p, 0.0));
    const iq = terminal(q, 0.0, direct(q, 0.0));
    const oc = ((vslope(p, 0.0)[0] + vslope(p, 0.0)[0]) + vslope(q, 0.0)[0]);
    let hi = string_sc(p, q, kp, kq, ((ip > iq) ? ip : iq));
    if ((oc === 0.0)) {
        hi = 0.0;
    }
    const a = peak(p, q, kp, kq, 0.0, kq);
    const b = peak(p, q, kp, kq, kq, hi);
    return (((a > b) ? a : b) + (100.0 * sq((0.5 + (1.5 * u)))));
}

function work(k, n) {
    let sum = 0.0;
    for (let i = 0; i < n; ++i) sum += k(i);
    return Math.trunc(0.5 + sum * 1000.0);
}

const job = process.argv[2];
const workloads = {solar: [solar, 52560], diode: [diode, 20000], 'shade-sq': [shade, 500]};
if (!Object.hasOwn(workloads, job)) process.exit(2);
const [k, n] = workloads[job];
let warm = 0.0;
for (let i = 0; i < 500; ++i) warm += k(i);
if (!Number.isFinite(warm)) throw new Error('nonfinite warmup');
const w = work(k, n);
const start = performance.now();
const hash = work(k, n);
const ns = Math.round(1e6 * (performance.now() - start));
if (hash !== w || !Number.isSafeInteger(hash)) throw new Error('unstable checksum');
console.log(`${job} ${ns} ${hash}`);
