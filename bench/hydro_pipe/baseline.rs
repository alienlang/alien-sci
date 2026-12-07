//! Reference arm: dense GGA, subdivided GL8, and modified Picard/Thomas in f64.
#![allow(unused_mut, unused_parens)]

fn require(ok: bool) { assert!(ok, "hydrology reference did not converge"); }

fn mix(h: i64, x: f64) -> i64 {
    return (((h * 65599) + ((0.5 + (1000000.0 * (x + 1000.0))) as i64)) % 1000000007);
}

fn lanes(h: i64, a: &[f64], n: i64) -> i64 {
    let mut v: i64 = h;
    for i in 0..n {
        v = mix(v, a[(i) as usize]);
    }
    return v;
}

fn nodes(d: &mut [f64], step: i64) {
    let mut hour: i64 = step;
    if step >= 25 {
        hour = (49 - step);
    }
    for i in 1..63 {
        d[(i) as usize] = ((0.001 + (2e-05 * ((i % 9) as f64))) * (0.85 + (0.02 * (hour as f64))));
    }
}

fn edge_setup(ends: &mut [i64], geom: &mut [f64]) {
    let mut k: i64 = 0;
    for i in 0..64 {
        if (i % 8) < 7 {
            ends[((2 * k)) as usize] = i;
            ends[(((2 * k) + 1)) as usize] = (i + 1);
            geom[((2 * k)) as usize] = 150.0;
            geom[(((2 * k) + 1)) as usize] = 0.2;
            k = (k + 1);
        }
        if i < 56 {
            ends[((2 * k)) as usize] = i;
            ends[(((2 * k) + 1)) as usize] = (i + 8);
            geom[((2 * k)) as usize] = 180.0;
            geom[(((2 * k) + 1)) as usize] = 0.18;
            k = (k + 1);
        }
    }
}

fn hazen_g(geom: &[f64], k: i64, q: f64) -> f64 {
    return (((10.67 * geom[((2 * k)) as usize]) / (f64::powf(130.0, 1.852) * f64::powf(geom[(((2 * k) + 1)) as usize], 4.871))) * f64::powf(f64::abs(q), 0.852));
}

fn audit(ends: &[i64], geom: &[f64], demand: &[f64], h: &[f64], q: &[f64], err: &mut [f64]) {
    let mut accum = [0.0; 64];
    err[(0) as usize] = 0.0;
    err[(1) as usize] = 0.0;
    for k in 0..112 {
        let mut i: i64 = ends[((2 * k)) as usize];
        let mut j: i64 = ends[(((2 * k) + 1)) as usize];
        let mut flow: f64 = q[(k) as usize];
        let mut e: f64 = f64::abs(((hazen_g(&*geom, k, flow) * flow) - (h[(i) as usize] - h[(j) as usize])));
        require(f64::is_finite(e));
        if e > err[(1) as usize] {
            err[(1) as usize] = e;
        }
        accum[(i) as usize] = (accum[(i) as usize] + flow);
        accum[(j) as usize] = (accum[(j) as usize] - flow);
    }
    for i in 1..63 {
        let mut e: f64 = f64::abs((accum[(i) as usize] + demand[(i) as usize]));
        require(f64::is_finite(e));
        if e > err[(0) as usize] {
            err[(0) as usize] = e;
        }
    }
}

fn root(parent: &[i64], start: i64) -> i64 {
    let mut i: i64 = start;
    while parent[(i) as usize] != i {
        i = parent[(i) as usize];
    }
    return i;
}

fn certify(ends: &[i64]) {
    let mut parent = [0; 65];
    for i in 1..63 {
        parent[(i) as usize] = i;
    }
    parent[(0) as usize] = 64;
    parent[(63) as usize] = 64;
    parent[(64) as usize] = 64;
    for k in 0..112 {
        let mut a: i64 = root(&parent, ends[((2 * k)) as usize]);
        let mut b: i64 = root(&parent, ends[(((2 * k) + 1)) as usize]);
        if a < b {
            parent[(a) as usize] = b;
        } else {
            parent[(b) as usize] = a;
        }
    }
    for i in 0..64 {
        require((root(&parent, i) == 64));
    }
}

fn stamp(ends: &[i64], geom: &[f64], demand: &[f64], h: &[f64], q: &[f64], a: &mut [f64]) {
    a[(0) as usize] = 1.0;
    a[(((63 * 65) + 63)) as usize] = 1.0;
    for i in 1..63 {
        a[(((i * 65) + 64)) as usize] = (-demand[(i) as usize]);
    }
    for k in 0..112 {
        let mut i: i64 = ends[((2 * k)) as usize];
        let mut j: i64 = ends[(((2 * k) + 1)) as usize];
        let mut flow: f64 = q[(k) as usize];
        let mut g: f64 = hazen_g(&*geom, k, flow);
        let mut slope: f64 = (1.852 * g);
        if slope < 1e-10 {
            slope = 1e-10;
        }
        let mut w: f64 = (1.0 / slope);
        let mut v: f64 = (flow - (w * ((g * flow) - (h[(i) as usize] - h[(j) as usize]))));
        a[((4160 + (2 * k))) as usize] = w;
        a[((4161 + (2 * k))) as usize] = v;
        if (i != 0) && (i != 63) {
            a[(((i * 65) + i)) as usize] = (a[(((i * 65) + i)) as usize] + w);
            a[(((i * 65) + 64)) as usize] = (a[(((i * 65) + 64)) as usize] - v);
        }
        if (j != 0) && (j != 63) {
            a[(((j * 65) + j)) as usize] = (a[(((j * 65) + j)) as usize] + w);
            a[(((j * 65) + 64)) as usize] = (a[(((j * 65) + 64)) as usize] + v);
        }
        if (i != 0) && (i != 63) && (j != 0) && (j != 63) {
            a[(((i * 65) + j)) as usize] = (a[(((i * 65) + j)) as usize] - w);
            a[(((j * 65) + i)) as usize] = (a[(((j * 65) + i)) as usize] - w);
        }
    }
}

fn subrow(a: &mut [f64], dst: i64, src: i64, n: i64, f: f64) {
    for i in 0..n as usize { a[dst as usize + i] -= f * a[src as usize + i]; }
}

fn schur(a: &mut [f64], dh: &mut [f64]) {
    for k in 0..64 {
        let mut off: i64 = ((k * 65) + k);
        let mut p: f64 = a[(off) as usize];
        require(((p > 0.0) && f64::is_finite(p)));
        for row in (k + 1)..64 {
            let mut dst: i64 = ((row * 65) + k);
            let mut f: f64 = (a[(dst) as usize] / p);
            if f != 0.0 {
                subrow(&mut *a, (dst + 1), (off + 1), (64 - k), f);
            }
        }
    }
    let mut i: i64 = 63;
    while i >= 0 {
        let mut off: i64 = (i * 65);
        let mut v: f64 = a[((off + 64)) as usize];
        for j in (i + 1)..64 {
            v = (v - (a[((off + j)) as usize] * dh[(j) as usize]));
        }
        dh[(i) as usize] = (v / a[((off + i)) as usize]);
        i = (i - 1);
    }
}

fn pipe_step(ends: &[i64], geom: &[f64], d: &[f64], h: &mut [f64], q: &mut [f64]) {
    let mut nh = [0.0; 64];
    let mut nq = [0.0; 112];
    let mut err = [0.0; 2];
    for i in 0..64 {
        h[(i) as usize] = 60.0;
    }
    h[(0) as usize] = 61.0;
    h[(63) as usize] = 58.0;
    for k in 0..112 {
        q[(k) as usize] = 0.001;
    }
    audit(&*ends, &*geom, &*d, &*h, &*q, &mut err);
    for it in 0..201 {
        let mut a = [0.0; 4384];
        stamp(&*ends, &*geom, &*d, &*h, &*q, &mut a);
        certify(&*ends);
        if (err[(0) as usize] < 2e-13) && (err[(1) as usize] < 2e-13) {
            return;
        }
        require((it < 200));
        let mut dh = [0.0; 64];
        schur(&mut a, &mut dh);
        let mut scale: f64 = 1.0;
        let mut prev: f64 = (err[(0) as usize] + err[(1) as usize]);
        for trial in 0..25 {
            require((trial < 24));
            for i in 0..64 {
                nh[(i) as usize] = (h[(i) as usize] + (scale * dh[(i) as usize]));
            }
            for k in 0..112 {
                let mut i: i64 = ends[((2 * k)) as usize];
                let mut j: i64 = ends[(((2 * k) + 1)) as usize];
                let mut fresh: f64 = (a[((4161 + (2 * k))) as usize] + (a[((4160 + (2 * k))) as usize] * (dh[(i) as usize] - dh[(j) as usize])));
                nq[(k) as usize] = (q[(k) as usize] + (scale * (fresh - q[(k) as usize])));
            }
            audit(&*ends, &*geom, &*d, &nh, &nq, &mut err);
            if (err[(0) as usize] + err[(1) as usize]) < prev {
                for i in 0..64 {
                    h[(i) as usize] = nh[(i) as usize];
                }
                for k in 0..112 {
                    q[(k) as usize] = nq[(k) as usize];
                }
                break;
            }
            scale = (scale * 0.5);
        }
    }
    require(false);
}

fn pipe() -> i64 {
    let mut ends = [0; 224];
    let mut geom = [0.0; 224];
    edge_setup(&mut ends, &mut geom);
    let mut a = [0.0; 64];
    let mut b = [0.0; 112];
    let mut d = [0.0; 64];
    let mut ck: i64 = 0;
    for i in 0..50 {
        nodes(&mut d, i);
        pipe_step(&ends, &geom, &d, &mut a, &mut b);
        ck = lanes(lanes(ck, &a, 64), &b, 112);
    }
    return ck;
}

fn exp_offset(s: f64) -> f64 {
    if f64::abs(s) < 0.015625 {
        return (s * (1.0 + (s * (0.5 + (s * (0.16666666666666666 + (s * (0.041666666666666664 + (s * (0.008333333333333333 + (s * (0.001388888888888889 + (s * 0.0001984126984126984)))))))))))));
    }
    return (f64::exp(s) - 1.0);
}

fn density(g: &[f64], s: f64) -> f64 {
    let mut delta: f64 = 0.0;
    if f64::abs(s) < 1.0 {
        let mut v: f64 = exp_offset(s);
        delta = (v * ((g[(0) as usize] - g[(1) as usize]) + (g[(1) as usize] * (v / (1.0 + v)))));
    } else {
        delta = ((f64::exp((g[(2) as usize] + s)) + f64::exp((g[(3) as usize] - s))) - g[(4) as usize]);
    }
    return f64::exp((-delta));
}

fn quad_pair(g: &[f64], c: f64, h: f64, x: f64, w: f64) -> f64 {
    let mut d: f64 = (h * x);
    return (w * (density(&*g, (c - d)) + density(&*g, (c + d))));
}

fn gauss8(g: &[f64], a: f64, b: f64) -> f64 {
    let mut c: f64 = (0.5 * (a + b));
    let mut v: f64 = (0.5 * (b - a));
    return (v * (((quad_pair(&*g, c, v, 0.1834346424956498, 0.362683783378362) + quad_pair(&*g, c, v, 0.525532409916329, 0.3137066458778873)) + quad_pair(&*g, c, v, 0.7966664774136267, 0.2223810344533745)) + quad_pair(&*g, c, v, 0.9602898564975363, 0.1012285362903763)));
}

fn adaptive(g: &[f64], lo: f64, hi: f64, whole: f64, tol: f64, depth: i64) -> f64 {
    let mut mid: f64 = (0.5 * (lo + hi));
    let mut p: f64 = gauss8(&*g, lo, mid);
    let mut q: f64 = gauss8(&*g, mid, hi);
    let mut two: f64 = (p + q);
    if f64::abs((two - whole)) <= (tol + (4e-15 * f64::abs(two))) {
        return two;
    }
    require((depth > 0));
    return (adaptive(&*g, lo, mid, p, (0.5 * tol), (depth - 1)) + adaptive(&*g, mid, hi, q, (0.5 * tol), (depth - 1)));
}

fn hantush(u: f64, rho: f64) -> f64 {
    let mut half: f64 = (rho * 0.5);
    let mut a: f64 = half;
    let mut b: f64 = half;
    if u > half {
        a = u;
        b = (half * (half / a));
    }
    let mut peak: f64 = (a + b);
    if peak > 745.1332191019412 {
        return 0.0;
    }
    let mut lh: f64 = (f64::ln(rho) - 0.6931471805599453);
    let mut la: f64 = lh;
    let mut lb: f64 = lh;
    if u > half {
        la = f64::ln(u);
        lb = ((2.0 * lh) - la);
    }
    let mut g = [a, b, la, lb, peak];
    let mut cut: f64 = (peak + 42.0);
    let mut lhi: f64 = f64::ln((0.5 * (cut + f64::sqrt(((cut - rho) * (cut + rho))))));
    let mut lo: f64 = (lb - lhi);
    let mut hi: f64 = (lhi - la);
    if u > 0.0 {
        let mut start: f64 = (f64::ln(u) - la);
        if start > lo {
            lo = start;
        }
    }
    let mut acc: f64 = 0.0;
    let mut err: f64 = 0.0;
    while lo < hi {
        let mut right: f64 = (lo + 2.0);
        if right > hi {
            right = hi;
        }
        let mut y: f64 = (adaptive(&g, lo, right, gauss8(&g, lo, right), 2e-17, 14) - err);
        let mut sum_next: f64 = (acc + y);
        err = ((sum_next - acc) - y);
        acc = sum_next;
        lo = right;
    }
    if peak > 700.0 {
        return f64::exp((f64::ln(acc) - peak));
    }
    return (f64::exp((-peak)) * acc);
}

fn well() -> i64 {
    let mut rows = [55.0, 130.0, 0.004, 0.0, (-80.0), (-30.0), 0.006, 15.0, 110.0, 220.0, 0.005, 30.0];
    let mut ck: i64 = 0;
    for i in 0..5000 {
        let mut x: f64 = (0.25 + (2.0 * ((i % 100) as f64)));
        let mut y: f64 = (0.75 + (2.0 * ((i / 100) as f64)));
        let mut total: f64 = 0.0;
        let mut err: f64 = 0.0;
        for j in 0..3 {
            let mut off: i64 = (4 * j);
            let mut dx: f64 = (x - rows[(off) as usize]);
            let mut dy: f64 = (y - rows[((off + 1)) as usize]);
            let mut d2: f64 = ((dx * dx) + (dy * dy));
            let mut u: f64 = ((d2 / (1200.0 - rows[((off + 3)) as usize])) * ((0.25 * 0.0015) / 0.02));
            let mut v: f64 = ((((rows[((off + 2)) as usize] / 0.02) * 0.07957747154594767) * hantush(u, (0.007 * f64::sqrt(d2)))) - err);
            let mut nxt: f64 = (total + v);
            err = ((nxt - total) - v);
            total = nxt;
        }
        ck = mix(ck, total);
    }
    return ck;
}

fn log1p_small(x: f64) -> f64 {
    let mut y: f64 = (1.0 + x);
    if y == 1.0 {
        return x;
    }
    return (f64::ln(y) * (x / (y - 1.0)));
}

fn minus_exp(x: f64) -> f64 {
    if x < 0.001 {
        return (x * (1.0 - (x * (0.5 - (x * (0.16666666666666666 - (x * (0.041666666666666664 - (x * (0.008333333333333333 - (x * 0.001388888888888889)))))))))));
    }
    return (1.0 - f64::exp((-x)));
}

fn retention(psi: f64, p: &mut [f64], i: i64) {
    if psi >= 0.0 {
        p[(i) as usize] = 0.41;
        p[((i + 1)) as usize] = 1e-05;
        p[((i + 2)) as usize] = 0.0;
        return;
    }
    let mut n: f64 = 2.2;
    let mut m: f64 = ((n - 1.0) / n);
    let mut lp: f64 = f64::ln((-psi));
    let mut u: f64 = (n * (f64::ln(2.4) + lp));
    let mut z: f64 = log1p_small(f64::exp((-f64::abs(u))));
    let mut wet: f64 = z;
    let mut dry: f64 = z;
    if u > 0.0 {
        wet = (u + z);
    }
    if u < 0.0 {
        dry = (z - u);
    }
    let mut lse: f64 = ((-m) * wet);
    let mut se: f64 = f64::exp(lse);
    let mut d: f64 = (0.41 - 0.065);
    let mut shape: f64 = minus_exp((m * dry));
    p[(i) as usize] = (0.065 + (d * se));
    p[((i + 1)) as usize] = ((1e-05 * f64::sqrt(se)) * (shape * shape));
    p[((i + 2)) as usize] = (d * f64::exp(((f64::ln((n - 1.0)) + lse) - (dry + lp))));
}

fn face(ka: f64, kb: f64, a: f64, b: f64, dz: f64, f: &mut [f64], i: i64) {
    let mut g: f64 = (((0.5 * ka) + (0.5 * kb)) / dz);
    f[(i) as usize] = ((-g) * ((b - a) + dz));
    f[((i + 1)) as usize] = g;
}

fn richards_step(x: &mut [f64], flux: &mut [f64]) {
    let mut base = [0.0; 300];
    let mut prop = [0.0; 300];
    let mut f = [0.0; 202];
    let mut tri = [0.0; 200];
    let mut boundary = [0.0; 3];
    for k in 0..100 {
        retention(x[(k) as usize], &mut base, (k * 3));
    }
    for it in 0..201 {
        for k in 0..100 {
            retention(x[(k) as usize], &mut prop, (k * 3));
        }
        for i in 1..100 {
            face(prop[(((3 * i) - 2)) as usize], prop[(((3 * i) + 1)) as usize], x[((i - 1)) as usize], x[(i) as usize], 0.02, &mut f, (2 * i));
        }
        retention((-0.2), &mut boundary, 0);
        face(prop[(298) as usize], boundary[(1) as usize], x[(99) as usize], (-0.2), 0.01, &mut f, 200);
        let mut stored: f64 = 0.0;
        let mut err: f64 = 0.0;
        let mut local: f64 = 0.0;
        for i in 0..100 {
            let mut dv: f64 = ((prop[((3 * i)) as usize] - base[((3 * i)) as usize]) * 0.02);
            let mut e: f64 = f64::abs((dv - (2.0 * (f[((2 * i)) as usize] - f[(((2 * i) + 2)) as usize]))));
            if e > local {
                local = e;
            }
            let mut y: f64 = (dv - err);
            let mut nxt: f64 = (stored + y);
            err = ((nxt - stored) - y);
            stored = nxt;
        }
        if (f64::abs((stored - (2.0 * (f[(0) as usize] - f[(200) as usize])))) < 1e-13) && (local < 1e-13) {
            for i in 0..101 {
                flux[(i) as usize] = f[((2 * i)) as usize];
            }
            return;
        }
        require((it < 200));
        let mut prev_g: f64 = 0.0;
        let mut prev_x: f64 = 0.0;
        for i in 0..100 {
            let mut j: i64 = (2 * i);
            let mut k: i64 = (3 * i);
            let mut gl: f64 = f[((j + 1)) as usize];
            let mut gu: f64 = f[((j + 3)) as usize];
            let mut rhs: f64 = ((f[(j) as usize] - f[((j + 2)) as usize]) - (0.01 * (prop[(k) as usize] - base[(k) as usize])));
            let mut diag: f64 = (((0.01 * prop[((k + 2)) as usize]) + gu) + (gl * (1.0 - prev_g)));
            require(((diag > 0.0) && f64::is_finite(diag)));
            prev_x = ((rhs + (gl * prev_x)) / diag);
            prev_g = (gu / diag);
            if i == 99 {
                prev_g = 0.0;
            }
            tri[(j) as usize] = prev_g;
            tri[((j + 1)) as usize] = prev_x;
        }
        let mut i: i64 = 99;
        let mut nxt: f64 = 0.0;
        while i >= 0 {
            nxt = (tri[(((2 * i) + 1)) as usize] + (tri[((2 * i)) as usize] * nxt));
            x[(i) as usize] = (x[(i) as usize] + nxt);
            i = (i - 1);
        }
    }
    require(false);
}

fn richards() -> i64 {
    let mut p = [0.0; 100];
    let mut q = [0.0; 101];
    for i in 0..100 {
        p[(i) as usize] = (-0.5);
    }
    let mut ck: i64 = 0;
    for _i in 0..500 {
        richards_step(&mut p, &mut q);
        ck = lanes(lanes(ck, &p, 100), &q, 101);
    }
    return ck;
}

fn main() {
    let name = std::env::args().nth(1).expect("expected workload");
    let work: fn() -> i64 = match name.as_str() {
        "pipe" => pipe,
        "well" => well,
        "richards" => richards,
        _ => panic!("unknown workload"),
    };
    let warm = work();
    let start = std::time::Instant::now();
    let check = work();
    let elapsed = start.elapsed().as_nanos();
    require(check == warm);
    println!("{name} {elapsed} {check}");
}
