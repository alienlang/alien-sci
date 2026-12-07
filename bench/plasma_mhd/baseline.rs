// Scalar binary64 comparison arm for the plasma workloads.
use std::time::Instant;
type Grid = [Row; 401];
fn hash_value(h: i64, x: f64) -> i64 {
    ((h ^ ((x*1000000.0+0.25) as i64))*16777619) & 0xffffffff
}
fn fail() { panic!("nonphysical benchmark state or unconverged root"); }

type Row = [f64; 7];
type State = [f64; 6];
type Cx = [f64; 2];
type Jet = [f64; 4];
const COEFF: [f64; 48] = [
    -3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17,
    4.336469876763116e-17, 2.10357809007448e-17, 7.068313479639792e-20,
    3.859105048166247e-16, 7.253797548522926e-16, -1.8792328220691556e-15,
    -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14,
    2.2154187772000165e-12, 3.4253340904418414e-12, -1.1935451266839411e-11,
    -4.386586767527037e-11, 2.162200234796574e-11, 3.8794220773032034e-10,
    5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07,
    1.949433746724146e-07, -1.9445657790098968e-06, -9.475638240450828e-06,
    -1.905446161911202e-05, 1.7506316371117585e-05, 0.0003078691364088904,
    0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
    0.03586136998337668, 0.07895589553470005, 0.1578633044338047,
    0.2897998907960481, 0.49225702391399057, 0.7780624191484228,
    1.149220464539778, 1.5913084691178003, 2.0707599716742915,
    2.5370484874446904, 2.9304498956237564, 3.194064589395071,
];

fn zero_row() -> Row {
    return [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
}

fn dot(x: f64, y: f64, z: f64, a: f64, b: f64, c: f64) -> f64 {
    return ((x * a) + (y * b)) + (z * c);
}

fn encode(q: Row) -> Row {
    let d: f64 = q[0];
    let e: f64 = (q[6] + ((0.5 * d) * dot(q[1], q[2], q[3], q[1], q[2], q[3]))) + (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5]));
    return [d, (d * q[1]), (d * q[2]), (d * q[3]), q[4], q[5], e];
}

fn decode(q: Row) -> Row {
    let d: f64 = q[0];
    let u: f64 = q[1] / d;
    let v: f64 = q[2] / d;
    let w: f64 = q[3] / d;
    let p: f64 = (q[6] - (0.5 * dot(u, v, w, q[1], q[2], q[3]))) - (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5]));
    if !((d > 0.0) && (p > 0.0) && f64::is_finite(p)) {
        fail();
    }
    return [d, u, v, w, q[4], q[5], p];
}

fn fast(q: Row) -> f64 {
    let d: f64 = f64::sqrt(q[0]);
    let x: f64 = 0.75 / d;
    let y: f64 = q[4] / d;
    let z: f64 = q[5] / d;
    let aa: f64 = 2.0 * (q[6] / q[0]);
    let bt: f64 = (y * y) + (z * z);
    let bb: f64 = (x * x) + bt;
    let scale: f64 = f64::max(aa, bb);
    let a: f64 = aa / scale;
    let b: f64 = bb / scale;
    let diff: f64 = a - b;
    let disc: f64 = f64::sqrt((diff * diff) + (4.0 * (a * (bt / scale))));
    return f64::max(f64::abs(x), f64::sqrt(scale) * f64::sqrt(0.5 * ((a + b) + disc)));
}

fn pt(q: Row) -> f64 {
    return q[6] + (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5]));
}

fn flux(q: Row, c: Row, p: f64) -> Row {
    let u: f64 = q[1];
    return [c[1], ((u * c[1]) + (p - 0.5625)), ((u * c[2]) - (0.75 * q[4])), ((u * c[3]) - (0.75 * q[5])), ((u * q[4]) - (0.75 * q[2])), ((u * q[5]) - (0.75 * q[3])), ((u * (c[6] + p)) - (0.75 * dot(u, q[2], q[3], 0.75, q[4], q[5])))];
}

fn star(q: Row, e: f64, p: f64, s: f64, rm: f64, sm: f64, ps: f64) -> Row {
    let u: f64 = q[1];
    let gap: f64 = s - sm;
    let d: f64 = rm / gap;
    let mg: f64 = rm * gap;
    let den: f64 = mg - 0.5625;
    let mut fv: f64 = 0.0;
    let mut fb: f64 = 1.0;
    if (den != 0.0) && (f64::abs(den) >= (1e-12 * f64::max(f64::abs(mg), 0.5625))) {
        fv = (0.75 * (sm - u)) / den;
        fb = 1.0 + ((rm * (sm - u)) / den);
    }
    let v: f64 = q[2] - (q[4] * fv);
    let w: f64 = q[3] - (q[5] * fv);
    let y: f64 = q[4] * fb;
    let z: f64 = q[5] * fb;
    let es: f64 = (((((s - u) * e) - (p * u)) + (ps * sm)) + (0.75 * (dot(u, q[2], q[3], 0.75, q[4], q[5]) - dot(sm, v, w, 0.75, y, z)))) / gap;
    return [d, sm, v, w, y, z, es];
}

fn inner(l: Row, r: Row, left: bool, a: f64, b: f64) -> Row {
    let sm: f64 = l[1];
    let q: Row = if left { l } else { r };
    let m: f64 = if left { a } else { -b };
    let den: f64 = a + b;
    let v: f64 = (((a * l[2]) + (b * r[2])) + (r[4] - l[4])) / den;
    let w: f64 = (((a * l[3]) + (b * r[3])) + (r[5] - l[5])) / den;
    let y: f64 = (((a * r[4]) + (b * l[4])) + ((a * b) * (r[2] - l[2]))) / den;
    let z: f64 = (((a * r[5]) + (b * l[5])) + ((a * b) * (r[3] - l[3]))) / den;
    let e: f64 = q[6] - (m * (dot(sm, q[2], q[3], 0.75, q[4], q[5]) - dot(sm, v, w, 0.75, y, z)));
    let d: f64 = q[0];
    return [d, (d * sm), (d * v), (d * w), y, z, e];
}

fn fan_con(q: Row) -> Row {
    let d: f64 = q[0];
    return [d, (d * q[1]), (d * q[2]), (d * q[3]), q[4], q[5], q[6]];
}

fn jump(f: Row, a: Row, q: Row, s: f64) -> Row {
    let mut out: Row = zero_row();
    for j in 0..7 {
        out[(j) as usize] = f[(j) as usize] + (s * (q[(j) as usize] - a[(j) as usize]));
    }
    return out;
}

fn same_row(a: Row, b: Row) -> bool {
    for j in 0..7 {
        if a[(j) as usize] != b[(j) as usize] {
            return false;
        }
    }
    return true;
}

fn hlld(l: Row, r: Row) -> Row {
    let ul: Row = encode(l);
    let p0: f64 = pt(l);
    let p1: f64 = pt(r);
    if same_row(l, r) {
        return flux(l, ul, p0);
    }
    let ur: Row = encode(r);
    let c: f64 = f64::max(fast(l), fast(r));
    let u: f64 = l[1];
    let v: f64 = r[1];
    let sl: f64 = f64::min(u, v) - c;
    let sr: f64 = f64::max(u, v) + c;
    let fl: Row = flux(l, ul, p0);
    let fr: Row = flux(r, ur, p1);
    if sl >= 0.0 {
        return fl;
    }
    if sr <= 0.0 {
        return fr;
    }
    let ml: f64 = l[0] * (sl - u);
    let mr: f64 = r[0] * (sr - v);
    let sm: f64 = (((mr * v) - (ml * u)) + (p0 - p1)) / (mr - ml);
    let ps: f64 = p0 + (ml * (sm - u));
    let ql: Row = star(l, ul[6], p0, sl, ml, sm, ps);
    let qr: Row = star(r, ur[6], p1, sr, mr, sm, ps);
    if !((ql[0] > 0.0) && (qr[0] > 0.0)) {
        let mut out: Row = zero_row();
        let sa: f64 = sr / (sr - sl);
        let sb: f64 = sl / (sr - sl);
        for j in 0..7 {
            out[(j) as usize] = ((sa * fl[(j) as usize]) - (sb * fr[(j) as usize])) + ((sa * sl) * (ur[(j) as usize] - ul[(j) as usize]));
        }
        return out;
    }
    let a: f64 = f64::sqrt(ql[0]);
    let b: f64 = f64::sqrt(qr[0]);
    let left: bool = sm >= 0.0;
    let si: f64 = if left { sm - (0.75 / a) } else { sm + (0.75 / b) };
    let q: Row = fan_con(if left { ql } else { qr });
    let f1: Row = jump(if left { fl } else { fr }, if left { ul } else { ur }, q, if left { sl } else { sr });
    if (left && (si >= 0.0)) || ((!left) && (si <= 0.0)) {
        return f1;
    }
    return jump(f1, q, inner(ql, qr, left, a, b), si);
}

fn limited(l: f64, c: f64, r: f64, sign: f64) -> f64 {
    let a: f64 = c - l;
    let b: f64 = r - c;
    if (a > 0.0) && (b > 0.0) {
        return c + (sign * f64::min(f64::min(a, b), 0.25 * (a + b)));
    }
    if (a < 0.0) && (b < 0.0) {
        return c + (sign * f64::max(f64::max(a, b), 0.25 * (a + b)));
    }
    return c + 0.0;
}

fn clamp_cell(i: i64) -> i64 {
    if i < 0 {
        return 0;
    }
    if i >= 400 {
        return 399;
    }
    return i;
}

fn recon(g: &Grid, i: i64, sign: f64) -> Row {
    let j: i64 = clamp_cell(i);
    let a: i64 = clamp_cell(i - 1);
    let b: i64 = clamp_cell(i + 1);
    let mut q: Row = zero_row();
    for k in 0..7 {
        q[(k) as usize] = limited(g[(a) as usize][(k) as usize], g[(j) as usize][(k) as usize], g[(b) as usize][(k) as usize], sign);
    }
    if (q[0] <= 0.0) || (q[6] <= 0.0) {
        return g[(j) as usize];
    }
    return q;
}

fn prepare(u: &Grid, out: &mut Grid) {
    for i in 0..400 {
        out[(i) as usize] = decode(u[(i) as usize]);
    }
}

fn faces(q: &Grid, out: &mut Grid) {
    for i in 0..401 {
        out[(i) as usize] = hlld(recon(q, i - 1, 1.0), recon(q, i, -1.0));
    }
}

fn brio() -> i64 {
    let mut u: Grid = [[0.0; 7]; 401];
    let mut q: Grid = [[0.0; 7]; 401];
    let mut mid: Grid = [[0.0; 7]; 401];
    let mut f: Grid = [[0.0; 7]; 401];
    let l: Row = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    let r: Row = [0.125, 0.0, 0.0, 0.0, (-1.0), 0.0, 0.1];
    for i in 0..400 {
        u[(i) as usize] = encode(if i < 200 { l } else { r });
    }
    let lam: f64 = 0.00025 / 0.0025;
    for _step in 0..250 {
        prepare(&u, &mut q);
        faces(&q, &mut f);
        for i in 0..400 {
            for j in 0..7 {
                mid[(i) as usize][(j) as usize] = u[(i) as usize][(j) as usize] + (lam * (f[(i) as usize][(j) as usize] - f[((i + 1)) as usize][(j) as usize]));
            }
        }
        prepare(&mid, &mut q);
        faces(&q, &mut f);
        for i in 0..400 {
            for j in 0..7 {
                let e: f64 = mid[(i) as usize][(j) as usize] + (lam * (f[(i) as usize][(j) as usize] - f[((i + 1)) as usize][(j) as usize]));
                u[(i) as usize][(j) as usize] = (0.5 * u[(i) as usize][(j) as usize]) + (0.5 * e);
            }
            decode(u[(i) as usize]);
        }
    }
    let mut s: i64 = 2166136261;
    for i in 0..400 {
        for j in 0..7 {
            s = hash_value(s, u[(i) as usize][(j) as usize]);
        }
    }
    return s;
}

fn cross(a: f64, b: f64, y: f64, z: f64) -> f64 {
    return (a * z) - (b * y);
}

fn vay(s: State) -> State {
    let mut x: f64 = s[3];
    let mut y: f64 = s[4];
    let mut z: f64 = s[5];
    let mut g: f64 = f64::sqrt(1.0 + dot(x, y, z, x, y, z));
    let vx: f64 = x / g;
    let vy: f64 = y / g;
    let vz: f64 = z / g;
    let grad: f64 = 0.015 * s[2];
    let bx: f64 = s[0] * (-grad);
    let by: f64 = s[1] * (-grad);
    let bz: f64 = 1.0 + (grad * s[2]);
    let mut ax: f64 = cross(vy, vz, by, bz);
    let mut ay: f64 = cross(vz, vx, bz, bx);
    let mut az: f64 = cross(vx, vy, bx, by);
    let k: f64 = 0.00625;
    ax = x + (k * (0.012 + (0.012 + ax)));
    ay = y + (k * ((-0.008) + ((-0.008) + ay)));
    az = z + (k * (0.005 + (0.005 + az)));
    let mut a: f64 = k * bx;
    let mut b: f64 = k * by;
    let mut c: f64 = k * bz;
    let b2: f64 = dot(a, b, c, a, b, c);
    let sigma: f64 = 0.5 * ((1.0 + dot(ax, ay, az, ax, ay, az)) - b2);
    let mut d: f64 = dot(ax, ay, az, a, b, c);
    let det: f64 = b2 + (d * d);
    let root: f64 = f64::sqrt((sigma * sigma) + det);
    g = f64::sqrt(if sigma < 0.0 { det / (root - sigma) } else { root + sigma });
    a = a / g;
    b = b / g;
    c = c / g;
    d = dot(ax, ay, az, a, b, c);
    let scale: f64 = 1.0 / (1.0 + dot(a, b, c, a, b, c));
    x = scale * ((ax + cross(ay, az, b, c)) + (a * d));
    y = scale * ((ay + cross(az, ax, c, a)) + (b * d));
    z = scale * ((az + cross(ax, ay, a, b)) + (c * d));
    g = 1.0 / f64::sqrt(1.0 + dot(x, y, z, x, y, z));
    return [(s[0] + (0.0125 * (x * g))), (s[1] + (0.0125 * (y * g))), (s[2] + (0.0125 * (z * g))), x, y, z];
}

fn particle(i: i64) -> State {
    return [((((i % 17) - 8) as f64) / 32.0), ((((i % 19) - 9) as f64) / 32.0), ((((i % 23) - 11) as f64) / 16.0), (0.2 + (((i % 31) as f64) / 32.0)), ((((i % 29) - 14) as f64) / 32.0), (0.3 + (((i % 37) as f64) / 32.0))];
}

fn ensemble() -> i64 {
    let mut h: i64 = 2166136261;
    for i in 0..1000 {
        let mut s: State = particle(i);
        for _step in 0..500 {
            s = vay(s);
        }
        for j in 0..6 {
            h = hash_value(h, s[(j) as usize]);
        }
    }
    return h;
}

fn cdiv(x: f64, y: f64, a: f64, b: f64) -> Cx {
    if f64::abs(a) < f64::abs(b) {
        let r: f64 = a / b;
        let u: f64 = x / b;
        let v: f64 = y / b;
        let s: f64 = 1.0 + (r * r);
        return [(((u * r) + v) / s), (((v * r) - u) / s)];
    }
    let r0: f64 = b / a;
    let u0: f64 = x / a;
    let v0: f64 = y / a;
    let s0: f64 = 1.0 + (r0 * r0);
    return [((u0 + (v0 * r0)) / s0), ((v0 - (u0 * r0)) / s0)];
}

fn upper(x: f64, y: f64) -> Cx {
    let d: Cx = cdiv(1.0, 0.0, 5.825901260487881 + y, -x);
    let a: f64 = d[0];
    let b: f64 = d[1];
    let u: f64 = (11.651802520975762 * a) - 1.0;
    let v: f64 = 11.651802520975762 * b;
    let mut p: f64 = 0.0;
    let mut q: f64 = 0.0;
    for i in 0..48 {
        let nr: f64 = ((u * p) - (v * q)) + COEFF[(i) as usize];
        q = (v * p) + (u * q);
        p = nr;
    }
    let s: f64 = (a * a) - (b * b);
    let t: f64 = 2.0 * (a * b);
    let wr: f64 = (p * s) - (q * t);
    let wi: f64 = (p * t) + (q * s);
    return [((-b) - (3.544907701811032 * wi)), (a + (3.544907701811032 * wr))];
}

fn zeta(x: f64, y: f64) -> Cx {
    if (f64::abs(x) < 8.0) && (f64::abs(y) < 0.00390625) {
        let a: f64 = upper(x, 0.0)[0];
        let b: f64 = 1.772453850905516 * f64::exp((-x) * x);
        let mut tr: f64 = (2.0 * y) * (x * b);
        let mut ti: f64 = ((-2.0) * y) * (1.0 + (x * a));
        let mut sr: f64 = a + tr;
        let mut si: f64 = b + ti;
        let mut pr: f64 = a;
        let mut pi: f64 = b;
        for n in 1..11 {
            let scale: f64 = (2.0 * y) / ((n + 1) as f64);
            let ar: f64 = scale * ((x * ti) + (y * pr));
            let ai: f64 = scale * ((y * pi) - (x * tr));
            pr = tr;
            pi = ti;
            tr = ar;
            ti = ai;
            sr = sr + ar;
            si = si + ai;
        }
        return [sr, si];
    }
    let d: Cx = upper(x, f64::abs(y));
    if y == 0.0 {
        return [d[0], (1.772453850905516 * f64::exp((-x) * x))];
    }
    if y < 0.0 {
        let ex: f64 = (f64::abs(y) - f64::abs(x)) * (f64::abs(y) + f64::abs(x));
        let angle: f64 = (-2.0) * (x * y);
        let amp: f64 = 3.544907701811032 * f64::exp(ex);
        return [(d[0] + (amp * (-f64::sin(angle)))), ((amp * f64::cos(angle)) - d[1])];
    }
    return d;
}

fn jet(x: f64, y: f64) -> Jet {
    let z: Cx = zeta(x, y);
    let r: f64 = 1.0 + ((x * z[0]) - (y * z[1]));
    let i: f64 = (x * z[1]) + (y * z[0]);
    return [r, i, (z[0] - (2.0 * ((x * r) - (y * i)))), (z[1] - (2.0 * ((x * i) + (y * r))))];
}

fn root(k: f64) -> Cx {
    let k2: f64 = k * k;
    let a: f64 = 0.7071067811865475 / k;
    let mut x: f64 = f64::sqrt(1.0 + (3.0 * k2));
    let mut y: f64 = (-0.85) * k2;
    for _step in 0..49 {
        let f: Jet = jet(x * a, y * a);
        let r: f64 = k2 + f[0];
        let i: f64 = f[1];
        let dx: Cx = cdiv(r, i, a * f[2], a * f[3]);
        if (y <= 0.0) && ((f64::abs(r) + f64::abs(i)) < (9e-14 * k2)) && (f64::abs(dx[0]) < (x * 2e-13)) {
            if (dx[1] == 0.0) || (f64::abs(dx[1]) < (1e-09 * f64::abs(y))) || ((y < (-1e-12)) && (f64::abs(dx[1]) < 1e-15)) {
                return [x, y];
            }
        }
        let drift: f64 = f64::abs(dx[0]) + f64::abs(dx[1]);
        let radius: f64 = 0.5 * x;
        let s: f64 = if drift > radius { radius / drift } else { 1.0 };
        x = x - (dx[0] * s);
        y = y - (dx[1] * s);
    }
    fail();
    return [0.0, 0.0];
}

fn dispersion() -> i64 {
    let mut h: i64 = 2166136261;
    for i in 0..20000 {
        let x: f64 = (((i % 257) - 128) as f64) / 32.0;
        let y: f64 = ((((i / 257) % 47) - 20) as f64) / 10.0;
        let z: Cx = zeta(x, y);
        h = hash_value(hash_value(h, z[0]), z[1]);
    }
    for i in 0..200 {
        let w: Cx = root(0.16 + ((i as f64) * 0.004));
        h = hash_value(hash_value(h, w[0]), w[1]);
    }
    return h;
}


fn main() {
    let arg = std::env::args().nth(1).unwrap_or_default();
    let work = match arg.as_str() { "brio" => brio, "vay" => ensemble, "disp" => dispersion, _ => { std::process::exit(2); } };
    let start = Instant::now(); let digest = work();
    println!("{:.9} {}", start.elapsed().as_secs_f64()*1000.0, digest);
}
