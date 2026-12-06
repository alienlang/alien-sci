// Scalar Rust reference for the rational CAD benchmark.
#![allow(unused_parens, unused_mut)]
use std::time::Instant;
const N: i64 = 4096;
const EVALS: i64 = 16384;
const MASK: i64 = 4294967295;
const SEED: i64 = 2166136261;
static BEZIER: [f64; 8] = [0., 0., 0., 0., 1., 1., 1., 1.];
static DU: [i64; 6] = [0, 1, 0, 2, 1, 0];
static DV: [i64; 6] = [0, 0, 1, 0, 1, 2];

fn term(x: f64, a: f64, d: f64) -> f64 {
    return (if ((d == 0.0) || (a == 0.0)) { 0.0 } else { ((x / d) * a) });
}

fn basis(k: &[f64], n: i64, u: f64, order: i64, out: &mut [f64]) -> i64 {
    let mut lo: i64 = 3;
    let mut hi: i64 = n;
    while ((hi - lo) > 1) {
        let mut mid: i64 = ((lo + hi) / 2);
        if (if (u == k[n as usize]) { (k[mid as usize] < u) } else { (k[mid as usize] <= u) }) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let mut first: i64 = (lo - 3);
    for i in 0..(4 * (order + 1)) {
        out[i as usize] = 0.0;
    }
    out[3 as usize] = 1.0;
    for d in 1..4 {
        for j in (-(1)+1..=std::cmp::min(d, order)).rev() {
            let mut src: i64 = (4 * (if (j == 0) { 0 } else { (j - 1) }));
            for t in (3 - d)..4 {
                let mut i: i64 = (first + t);
                let mut left: f64 = (if (t == (3 - d)) { 0.0 } else { out[(src + t) as usize] });
                let mut right: f64 = (if (t == 3) { 0.0 } else { out[((src + t) + 1) as usize] });
                let mut x: f64 = k[i as usize];
                let mut y: f64 = k[(i + 1) as usize];
                let mut a: f64 = k[(i + d) as usize];
                let mut z: f64 = k[((i + d) + 1) as usize];
                let mut val: f64 = (if (j == 0) { (term((u - x), left, (a - x)) + term((z - u), right, (z - y))) } else { (term((d as f64), left, (a - x)) - term((d as f64), right, (z - y))) });
                out[((4 * j) + t) as usize] = val;
            }
        }
    }
    return first;
}

fn contract(b: &[f64], h: &[f64], row: i64, lane: i64, step: i64) -> f64 {
    if (row != 0) {
        let mut x: f64 = h[lane as usize];
        if ((x == h[(lane + step) as usize]) && (x == h[(lane + (2 * step)) as usize]) && (x == h[(lane + (3 * step)) as usize])) {
            return 0.0;
        }
    }
    let mut total: f64 = 0.0;
    for i in 0..4 {
        let mut a: f64 = b[((4 * row) + i) as usize];
        if (a != 0.0) {
            total = (total + (a * h[(lane + (i * step)) as usize]));
        }
    }
    return total;
}

fn surface(h: &[f64], u: f64, v: f64, order: i64, d: &mut [f64]) {
    let mut bu = [0.0f64; 12 as usize];
    let mut bv = [0.0f64; 12 as usize];
    let mut mid = [0.0f64; 48 as usize];
    let mut jet = [0.0f64; 24 as usize];
    basis(&BEZIER[..], 4, u, order, &mut bu[..]);
    basis(&BEZIER[..], 4, v, order, &mut bv[..]);
    for b in 0..(order + 1) {
        for j in 0..16 {
            mid[((16 * b) + j) as usize] = contract(&bv[..], &h[..], b, ((16 * (j / 4)) + (j % 4)), 4);
        }
    }
    let mut blocks: i64 = (if (order == 0) { 1 } else { 6 });
    for i in 0..blocks {
        for c in 0..4 {
            jet[((4 * i) + c) as usize] = contract(&bu[..], &mid[..], DU[i as usize], ((16 * DV[i as usize]) + c), 4);
        }
    }
    for i in 0..blocks {
        for c in 0..3 {
            let mut a: f64 = jet[((4 * i) + c) as usize];
            if (i > 0) {
                a = (a - (jet[((4 * i) + 3) as usize] * d[c as usize]));
            }
            if (i == 3) {
                a = (a - ((2.0 * jet[7 as usize]) * d[(3 + c) as usize]));
            }
            if (i == 4) {
                a = (a - (jet[7 as usize] * d[(6 + c) as usize]));
                a = (a - (jet[11 as usize] * d[(3 + c) as usize]));
            }
            if (i == 5) {
                a = (a - ((2.0 * jet[11 as usize]) * d[(6 + c) as usize]));
            }
            d[((3 * i) + c) as usize] = (a / jet[3 as usize]);
        }
    }
}

fn dot(x: f64, y: f64, z: f64, v: &[f64], i: i64) -> f64 {
    return (((x * v[i as usize]) + (y * v[(i + 1) as usize])) + (z * v[(i + 2) as usize]));
}

fn jetdot(d: &[f64], i: i64, j: i64) -> f64 {
    return dot(d[i as usize], d[(i + 1) as usize], d[(i + 2) as usize], &d[..], j);
}

fn norm(x: f64, y: f64, z: f64) -> f64 {
    return (((x * x) + (y * y)) + (z * z)).sqrt();
}

fn distance(p: &[f64], a: i64, q: &[f64], b: i64) -> f64 {
    return norm((p[a as usize] - q[b as usize]), (p[(a + 1) as usize] - q[(b + 1) as usize]), (p[(a + 2) as usize] - q[(b + 2) as usize]));
}

fn forms(d: &[f64], o: &mut [f64]) {
    let mut lu: f64 = norm(d[3 as usize], d[4 as usize], d[5 as usize]);
    let mut lv: f64 = norm(d[6 as usize], d[7 as usize], d[8 as usize]);
    let mut x: f64 = (d[3 as usize] / lu);
    let mut y: f64 = (d[4 as usize] / lu);
    let mut z: f64 = (d[5 as usize] / lu);
    let mut a: f64 = (d[6 as usize] / lv);
    let mut b: f64 = (d[7 as usize] / lv);
    let mut c: f64 = (d[8 as usize] / lv);
    let mut nx: f64 = ((y * c) - (z * b));
    let mut ny: f64 = ((z * a) - (x * c));
    let mut nz: f64 = ((x * b) - (y * a));
    let mut n: f64 = norm(nx, ny, nz);
    nx = (nx / n);
    ny = (ny / n);
    nz = (nz / n);
    o[0 as usize] = nx;
    o[1 as usize] = ny;
    o[2 as usize] = nz;
    o[3 as usize] = jetdot(&d[..], 3, 3);
    o[4 as usize] = jetdot(&d[..], 3, 6);
    o[5 as usize] = jetdot(&d[..], 6, 6);
    o[6 as usize] = (0.0 - dot(nx, ny, nz, &d[..], 9));
    o[7 as usize] = (0.0 - dot(nx, ny, nz, &d[..], 12));
    o[8 as usize] = (0.0 - dot(nx, ny, nz, &d[..], 15));
    let mut aa: f64 = ((o[6 as usize] / lu) / lu);
    let mut bb: f64 = ((o[7 as usize] / lu) / lv);
    let mut cc: f64 = ((o[8 as usize] / lv) / lv);
    let mut co: f64 = ((o[4 as usize] / lu) / lv);
    let mut den: f64 = (n * n);
    o[9 as usize] = (((aa * cc) - (bb * bb)) / den);
    o[10 as usize] = ((0.5 * ((aa + cc) - (2.0 * (bb * co)))) / den);
}

fn clamp(x: f64) -> f64 {
    return (if (x < 0.0) { 0.0 } else { (if (x > 1.0) { 1.0 } else { x }) });
}

fn locked(x: f64, g: f64) -> bool {
    return (((x == 0.0) && (g > 0.0)) || ((x == 1.0) && (g < 0.0)));
}

fn project_local(h: &[f64], q: &[f64], i: i64, start_distance: f64, out: &mut [f64]) {
    let mut u: f64 = (((i / 5) as f64) / 4.0);
    let mut v: f64 = (((i % 5) as f64) / 4.0);
    let mut best: f64 = start_distance;
    let mut p = [0.0f64; 3 as usize];
    let mut d = [0.0f64; 18 as usize];
    for _it in 0..32 {
        surface(&h[..], u, v, 2, &mut d[..]);
        let mut x: f64 = (d[0 as usize] - q[0 as usize]);
        let mut y: f64 = (d[1 as usize] - q[1 as usize]);
        let mut z: f64 = (d[2 as usize] - q[2 as usize]);
        let mut gu: f64 = dot(x, y, z, &d[..], 3);
        let mut gv: f64 = dot(x, y, z, &d[..], 6);
        let mut e: f64 = jetdot(&d[..], 3, 3);
        let mut f: f64 = jetdot(&d[..], 3, 6);
        let mut g: f64 = jetdot(&d[..], 6, 6);
        let mut h0: f64 = (e + dot(x, y, z, &d[..], 9));
        let mut h1: f64 = (f + dot(x, y, z, &d[..], 12));
        let mut h2: f64 = (g + dot(x, y, z, &d[..], 15));
        let mut lu: bool = locked(u, gu);
        let mut lv: bool = locked(v, gv);
        let mut good: bool = ((h0 > 0.0) && (h2 > 0.0) && (((h0 * h2) - (h1 * h1)) > 0.0));
        let mut damp: f64 = (1e-08 * (e + g));
        let mut aa: f64 = (if good { h0 } else { (e + damp) });
        let mut bb: f64 = (if good { h1 } else { f });
        let mut cc: f64 = (if good { h2 } else { (g + damp) });
        let mut det: f64 = ((aa * cc) - (bb * bb));
        let mut du: f64 = (if lu { 0.0 } else { (if lv { (gu / aa) } else { (((cc * gu) - (bb * gv)) / det) }) });
        let mut dv: f64 = (if lv { 0.0 } else { (if lu { (gv / cc) } else { (((aa * gv) - (bb * gu)) / det) }) });
        let mut eps: f64 = 8.881784197001252e-16;
        let mut resolved: bool = ((du >= -(eps)) && (du <= eps) && (dv >= -(eps)) && (dv <= eps));
        if (!(du.is_finite()) || !(dv.is_finite()) || resolved) {
            break;
        }
        let mut moved: bool = false;
        for _j in 0..16 {
            let mut nu: f64 = clamp((u - du));
            let mut nv: f64 = clamp((v - dv));
            if ((nu == u) && (nv == v)) {
                break;
            }
            surface(&h[..], nu, nv, 0, &mut p[..]);
            let mut err: f64 = distance(&p[..], 0, &q[..], 0);
            if (err.is_finite() && ((err - best) <= (eps * best))) {
                best = err;
                u = nu;
                v = nv;
                moved = true;
                break;
            }
            du = (du * 0.5);
            dv = (dv * 0.5);
        }
        if !(moved) {
            break;
        }
    }
    out[0 as usize] = u;
    out[1 as usize] = v;
    surface(&h[..], u, v, 0, &mut p[..]);
    for i in 0..3 {
        out[(2 + i) as usize] = p[i as usize];
    }
    out[5 as usize] = best;
}

fn in_region(i: i64, group: i64) -> bool {
    let mut u: i64 = (i / 5);
    let mut v: i64 = (i % 5);
    if (group == 1) {
        return ((u > 0) && (u < 4) && (v > 0) && (v < 4));
    }
    if (group == 2) {
        return (u == 0);
    }
    if (group == 3) {
        return (u == 4);
    }
    if (group == 4) {
        return (v == 0);
    }
    return (v == 4);
}

fn refine(h: &[f64], q: &[f64], i: i64, d: f64, out: &mut [f64], scratch: &mut [f64]) {
    project_local(&h[..], &q[..], i, d, &mut scratch[..]);
    if (scratch[5 as usize] < out[5 as usize]) {
        for j in 0..6 {
            out[j as usize] = scratch[j as usize];
        }
    }
}

fn project(h: &[f64], q: &[f64], out: &mut [f64]) {
    let mut distances = [0.0f64; 25 as usize];
    let mut seen = [0.0f64; 25 as usize];
    let mut p = [0.0f64; 3 as usize];
    let mut scratch = [0.0f64; 6 as usize];
    let mut scale: f64 = 1e+100;
    for i in 0..25 {
        let mut u: f64 = (((i / 5) as f64) / 4.0);
        let mut v: f64 = (((i % 5) as f64) / 4.0);
        surface(&h[..], u, v, 0, &mut p[..]);
        let mut d: f64 = distance(&p[..], 0, &q[..], 0);
        distances[i as usize] = d;
        if (d < scale) {
            scale = d;
        }
    }
    out[5 as usize] = 1e+100;
    for group in 1..6 {
        let mut chosen: i64 = -(1);
        let mut lowest: f64 = 1e+100;
        for i in 0..25 {
            if (in_region(i, group) && (distances[i as usize] < lowest)) {
                lowest = distances[i as usize];
                chosen = i;
            }
        }
        if ((chosen >= 0) && (seen[chosen as usize] == 0.0)) {
            seen[chosen as usize] = 1.0;
            refine(&h[..], &q[..], chosen, lowest, &mut out[..], &mut scratch[..]);
        }
    }
    for i in 0..25 {
        if ((seen[i as usize] == 0.0) && ((distances[i as usize] - scale) <= (8.881784197001252e-16 * scale))) {
            refine(&h[..], &q[..], i, distances[i as usize], &mut out[..], &mut scratch[..]);
        }
    }
}

fn slot(row: i64, col: i64) -> i64 {
    return ((7 * row) + ((col - row) + 3));
}

fn interpolate(points: &[f64], knots: &mut [f64], out: &mut [f64]) {
    let mut sites = [0.0f64; N as usize];
    let mut a = [0.0f64; (7 * N) as usize];
    let mut rhs = [0.0f64; (3 * N) as usize];
    let mut v = [0.0f64; 4 as usize];
    for i in 1..N {
        sites[i as usize] = (sites[(i - 1) as usize] + distance(&points[..], (3 * i), &points[..], (3 * (i - 1))));
    }
    let mut total: f64 = sites[(N - 1) as usize];
    for i in 1..N {
        sites[i as usize] = (sites[i as usize] / total);
    }
    for i in 0..(N + 4) {
        knots[i as usize] = (if (i < 4) { 0.0 } else { (if (i >= N) { 1.0 } else { (((sites[(i - 3) as usize] + sites[(i - 2) as usize]) + sites[(i - 1) as usize]) / 3.0) }) });
    }
    for i in 0..N {
        let mut first: i64 = basis(&knots[..], N, sites[i as usize], 0, &mut v[..]);
        assert!((((i - 3) <= first) && (first <= i)));
        for j in 0..4 {
            a[slot(i, (first + j)) as usize] = v[j as usize];
        }
        for c in 0..3 {
            rhs[((3 * i) + c) as usize] = points[((3 * i) + c) as usize];
        }
    }
    for k in 0..N {
        let mut pivot: f64 = a[slot(k, k) as usize];
        assert!((pivot.is_finite() && (pivot != 0.0)));
        for i in (k + 1)..std::cmp::min(N, (k + 4)) {
            let mut m: f64 = (a[slot(i, k) as usize] / pivot);
            for j in (k + 1)..std::cmp::min(N, (k + 4)) {
                a[slot(i, j) as usize] = (a[slot(i, j) as usize] - (m * a[slot(k, j) as usize]));
            }
            for c in 0..3 {
                rhs[((3 * i) + c) as usize] = (rhs[((3 * i) + c) as usize] - (m * rhs[((3 * k) + c) as usize]));
            }
        }
    }
    for k in (-(1)+1..=(N - 1)).rev() {
        for c in 0..3 {
            rhs[((3 * k) + c) as usize] = (rhs[((3 * k) + c) as usize] / a[slot(k, k) as usize]);
        }
        for i in (std::cmp::max(-(1), (k - 4))+1..=(k - 1)).rev() {
            for c in 0..3 {
                rhs[((3 * i) + c) as usize] = (rhs[((3 * i) + c) as usize] - (a[slot(i, k) as usize] * rhs[((3 * k) + c) as usize]));
            }
        }
        for c in 0..3 {
            out[((4 * k) + c) as usize] = rhs[((3 * k) + c) as usize];
        }
        out[((4 * k) + 3) as usize] = 1.0;
    }
}

fn quant(h: i64, x: f64) -> i64 {
    assert!((x.is_finite() && (x > -(1000.0)) && (x < 1000.0)));
    return (((65599 * h) + ((0.5 + (100000.0 * x)).floor() as i64)) & MASK);
}

fn digest(h: i64, v: &[f64], lo: i64, hi: i64) -> i64 {
    let mut total: i64 = h;
    for i in lo..hi {
        total = quant(total, v[i as usize]);
    }
    return total;
}

fn eval_grid(patch: &[f64]) -> i64 {
    let mut total: i64 = SEED;
    let mut p = [0.0f64; 3 as usize];
    let mut d = [0.0f64; 18 as usize];
    let mut f = [0.0f64; 11 as usize];
    for i in 0..128 {
        for j in 0..128 {
            let mut u: f64 = ((i as f64) / 127.0);
            let mut v: f64 = ((j as f64) / 127.0);
            surface(&patch[..], u, v, 0, &mut p[..]);
            surface(&patch[..], u, v, 2, &mut d[..]);
            forms(&d[..], &mut f[..]);
            total = digest(digest(digest(total, &p[..], 0, 3), &f[..], 0, 3), &f[..], 9, 11);
        }
    }
    return total;
}

fn interpolate_grid(points: &[f64]) -> i64 {
    let mut total: i64 = SEED;
    let mut knots = [0.0f64; (N + 4) as usize];
    let mut h = [0.0f64; (4 * N) as usize];
    let mut b = [0.0f64; 4 as usize];
    let mut d = [0.0f64; 3 as usize];
    interpolate(&points[..], &mut knots[..], &mut h[..]);
    for i in 0..EVALS {
        let mut j: i64 = (4 * basis(&knots[..], N, ((i as f64) / 16383.0), 0, &mut b[..]));
        let mut w: f64 = contract(&b[..], &h[..], 0, (j + 3), 4);
        for c in 0..3 {
            d[c as usize] = (contract(&b[..], &h[..], 0, (j + c), 4) / w);
        }
        total = digest(total, &d[..], 0, 3);
    }
    return total;
}

fn project_grid(h: &[f64]) -> i64 {
    let mut total: i64 = SEED;
    let mut q = [0.0f64; 3 as usize];
    let mut d = [0.0f64; 6 as usize];
    for i in 0..1000 {
        q[0 as usize] = (0.15 + (0.7 * (((i % 997) as f64) / 997.0)));
        q[1 as usize] = (0.15 + (0.7 * ((((i * 67) % 991) as f64) / 991.0)));
        q[2 as usize] = 0.55;
        project(&h[..], &q[..], &mut d[..]);
        total = digest(total, &d[..], 0, 6);
    }
    return total;
}

fn control_net() -> Vec<f64> {
    let mut patch = vec![0.0; 64 as usize];
    for i in 0..16 {
        let mut x: f64 = (((i / 4) as f64) / 3.0);
        let mut y: f64 = (((i % 4) as f64) / 3.0);
        let mut z: f64 = (0.2 * ((x * x) + (y * y)));
        let mut w: f64 = (1.0 + (0.05 * ((i % 5) as f64)));
        patch[(4 * i) as usize] = (w * x);
        patch[((4 * i) + 1) as usize] = (w * y);
        patch[((4 * i) + 2) as usize] = (w * z);
        patch[((4 * i) + 3) as usize] = w;
    }
    return patch;
}

fn interpolation_input() -> Vec<f64> {
    let mut points = vec![0.0; (3 * N) as usize];
    for i in 0..N {
        let mut x: f64 = ((i as f64) / 4095.0);
        let mut y: f64 = (x * x);
        points[(3 * i) as usize] = x;
        points[((3 * i) + 1) as usize] = y;
        points[((3 * i) + 2) as usize] = (x * y);
    }
    return points;
}

fn main() {
    let patch = control_net();
    let points = interpolation_input();
    let t0 = Instant::now();
    let a = eval_grid(&patch);
    let t1 = Instant::now();
    let b = interpolate_grid(&points);
    let t2 = Instant::now();
    let c = project_grid(&patch);
    let t3 = Instant::now();
    println!("{} {} {} {} {} {}", (t1-t0).as_nanos(), (t2-t1).as_nanos(), (t3-t2).as_nanos(), a, b, c);
}
