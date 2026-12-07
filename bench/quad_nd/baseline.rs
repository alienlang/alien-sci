// bench/quad_nd/baseline.rs -- Rust arm for 6-language QAGS / QAWO / HCubature benchmark.
use std::time::Instant;

const EPS: f64 = 2.220446049250313e-16;
const UFLOW: f64 = 2.2250738585072014e-308;
const OFLOW: f64 = 1.7976931348623157e308;
const GM_L2: f64 = 0.3585685828003181;
const GM_L4: f64 = 0.9486832980505138;
const GM_L5: f64 = 0.6882472016116853;

const COS24: [f64; 13] = [
    1.0, 0.9914448613738104, 0.9659258262890683, 0.9238795325112867,
    0.8660254037844387, 0.7933533402912352, 0.7071067811865476, 0.6087614290087207,
    0.5, 0.38268343236508984, 0.25881904510252074, 0.13052619222005157, 0.0,
];

fn fnv_vec(v: &[f64]) -> u32 {
    let mut h: u32 = 2166136261;
    for &x in v {
        let s = x * 1048576.0;
        let q = (if s < 0.0 { s - 0.5 } else { s + 0.5 }) as i64;
        h = (h ^ (q as u32)).wrapping_mul(16777619);
    }
    h
}

fn qk_error(err0: f64, resasc: f64, resabs: f64) -> f64 {
    let mut e1 = err0;
    if resasc != 0.0 && err0 != 0.0 {
        let q = (200.0 * err0) / resasc;
        e1 = resasc * if q < 1.0 { q * q.sqrt() } else { 1.0 };
    }
    let fl = 50.0 * EPS * resabs;
    if resabs > UFLOW / (50.0 * EPS) && fl > e1 { e1 = fl; }
    e1
}

fn gk15_raw<F: Fn(f64) -> f64>(f: &F, a: f64, b: f64) -> (f64, f64, f64, f64) {
    const XG: [f64; 7] = [
        0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
        0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
        0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
        0.207784955007898467600689403773245,
    ];
    const WK: [f64; 7] = [
        0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
        0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
        0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
        0.204432940075298892414161999234649,
    ];
    const WG: [f64; 4] = [
        0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
        0.381830050505118944950369775488975, 0.417959183673469387755102040816327,
    ];
    let c = 0.5 * a + 0.5 * b;
    let h = 0.5 * b - 0.5 * a;
    let dh = h.abs();
    let fc = f(c);
    let mut fv1 = [0.0; 7];
    let mut fv2 = [0.0; 7];
    let mut resk = fc * 0.209482141084727828012999174891714;
    let mut resg = fc * WG[3];
    let mut rabs = fc.abs() * 0.209482141084727828012999174891714;
    for j in 0..7 {
        let u = h * XG[j];
        fv1[j] = f(c - u); fv2[j] = f(c + u);
        let s = fv1[j] + fv2[j];
        resk += WK[j] * s;
        rabs += WK[j] * (fv1[j].abs() + fv2[j].abs());
        if (j & 1) != 0 { resg += WG[j >> 1] * s; }
    }
    let mean = 0.5 * resk;
    let mut rasc = 0.209482141084727828012999174891714 * (fc - mean).abs();
    for j in 0..7 { rasc += WK[j] * ((fv1[j] - mean).abs() + (fv2[j] - mean).abs()); }
    rabs *= dh; rasc *= dh;
    (resk * h, qk_error(((resk - resg) * h).abs(), rasc, rabs), rabs, rasc)
}

fn gk21_raw<F: Fn(f64) -> f64>(f: &F, a: f64, b: f64) -> (f64, f64, f64, f64) {
    const XG: [f64; 10] = [
        0.995657163025808080735527280689003, 0.973906528517171720077964012084452,
        0.930157491355708226001207180059508, 0.865063366688984510732096688423493,
        0.780817726586416897063717578345042, 0.679409568299024406234327365114874,
        0.562757134668604683339000099272694, 0.433395394129247190799265943165784,
        0.294392862701460198131126603103866, 0.148874338981631210884826001129720,
    ];
    const WK: [f64; 10] = [
        0.011694638867371874278064396062192, 0.032558162307964727478818972459390,
        0.054755896574351996031381300244580, 0.075039674810919952767043140916190,
        0.093125454583697605535065465083366, 0.109387158802297641899210590325805,
        0.123491976262065851077958109831074, 0.134709217311473325928054001771707,
        0.142775938577060080797094273138717, 0.147739104901338491374841515972068,
    ];
    const WG: [f64; 5] = [
        0.066671344308688137593568809893332, 0.149451349150580593145776339657697,
        0.219086362515982043995534934228163, 0.269266719309996355091226921569469,
        0.295524224714752870173892994651338,
    ];
    let c = 0.5 * a + 0.5 * b;
    let h = 0.5 * b - 0.5 * a;
    let dh = h.abs();
    let fc = f(c);
    let mut fv1 = [0.0; 10];
    let mut fv2 = [0.0; 10];
    let mut resk = fc * 0.149445554002916905664936468389821;
    let mut resg = 0.0;
    let mut rabs = fc.abs() * 0.149445554002916905664936468389821;
    for j in 0..10 {
        let u = h * XG[j];
        fv1[j] = f(c - u); fv2[j] = f(c + u);
        let s = fv1[j] + fv2[j];
        resk += WK[j] * s;
        rabs += WK[j] * (fv1[j].abs() + fv2[j].abs());
        if (j & 1) != 0 { resg += WG[j >> 1] * s; }
    }
    let mean = 0.5 * resk;
    let mut rasc = 0.149445554002916905664936468389821 * (fc - mean).abs();
    for j in 0..10 { rasc += WK[j] * ((fv1[j] - mean).abs() + (fv2[j] - mean).abs()); }
    rabs *= dh; rasc *= dh;
    (resk * h, qk_error(((resk - resg) * h).abs(), rasc, rabs), rabs, rasc)
}

fn wynn_step(ep: &mut [f64; 52], r3: &mut [f64; 3], n: &mut usize, nres: &mut usize) -> (f64, f64) {
    let mut nn = *n;
    let cur = ep[nn - 1];
    if nn < 3 { return (cur, OFLOW); }
    *nres += 1;
    let newelm = (nn - 1) / 2;
    ep[nn + 1] = cur; ep[nn - 1] = OFLOW;
    let num = nn;
    let mut k1 = nn - 1;
    let mut best_r = cur;
    let mut best_e = OFLOW;
    let mut early = false;
    for i in 1..=newelm {
        let k2 = k1 - 1; let k3 = k1 - 2;
        let res = ep[k1 + 2]; let e0 = ep[k3]; let e1 = ep[k2]; let e2 = res;
        let e1abs = e1.abs();
        let d2 = e2 - e1; let err2 = d2.abs(); let tol2 = e2.abs().max(e1abs) * EPS;
        let d3 = e1 - e0; let err3 = d3.abs(); let tol3 = e1abs.max(e0.abs()) * EPS;
        if err2 <= tol2 && err3 <= tol3 { best_r = res; best_e = err2 + err3; early = true; break; }
        let e3 = ep[k1]; ep[k1] = e1;
        let d1 = e1 - e3; let err1 = d1.abs(); let tol1 = e1abs.max(e3.abs()) * EPS;
        if err1 <= tol1 || err2 <= tol2 || err3 <= tol3 { nn = i + i - 1; break; }
        let ss = 1.0 / d1 + 1.0 / d2 - 1.0 / d3;
        if !ss.is_finite() || (ss * e1).abs() <= 1.0e-4 { nn = i + i - 1; break; }
        let rn = e1 + 1.0 / ss;
        ep[k1] = rn;
        if k1 >= 2 { k1 -= 2; }
        let er = err2 + (rn - e2).abs() + err3;
        if er <= best_e { best_e = er; best_r = rn; }
    }
    if early { *n = nn; return (best_r, best_e.max(5.0 * EPS * best_r.abs())); }
    if nn == 50 { nn = 49; }
    let mut ib = if (num & 1) == 0 { 1 } else { 0 };
    let ie = newelm + 1;
    for _ in 0..ie { ep[ib] = ep[ib + 2]; ib += 2; }
    if num != nn {
        let off = num - nn;
        for i in 0..nn { ep[i] = ep[off + i]; }
    }
    let e0 = if *nres < 4 {
        r3[*nres - 1] = best_r; OFLOW
    } else {
        let v = (best_r - r3[2]).abs() + (best_r - r3[1]).abs() + (best_r - r3[0]).abs();
        r3[0] = r3[1]; r3[1] = r3[2]; r3[2] = best_r; v
    };
    *n = nn;
    (best_r, e0.max(5.0 * EPS * best_r.abs()))
}

fn heap_push4(buf: &mut [f64], sz: usize, a: f64, b: f64, v: f64, e: f64) {
    let mut pos = sz;
    buf[4 * pos] = a; buf[4 * pos + 1] = b; buf[4 * pos + 2] = v; buf[4 * pos + 3] = e;
    while pos > 0 {
        let par = (pos - 1) / 2;
        if buf[4 * pos + 3] > buf[4 * par + 3] {
            for k in 0..4 { buf.swap(4 * pos + k, 4 * par + k); }
            pos = par;
        } else { break; }
    }
}

fn heap_pop4(buf: &mut [f64], sz: &mut usize) -> (f64, f64, f64, f64) {
    let res = (buf[0], buf[1], buf[2], buf[3]);
    *sz -= 1;
    let nsz = *sz;
    if nsz == 0 { return res; }
    for k in 0..4 { buf[k] = buf[4 * nsz + k]; }
    let mut pos = 0;
    loop {
        let l = 2 * pos + 1; let r = l + 1;
        if l >= nsz { break; }
        let best = if r < nsz && buf[4 * r + 3] > buf[4 * l + 3] { r } else { l };
        if buf[4 * best + 3] > buf[4 * pos + 3] {
            for k in 0..4 { buf.swap(4 * pos + k, 4 * best + k); }
            pos = best;
        } else { break; }
    }
    res
}

fn quad_qags<F: Fn(f64) -> f64>(f: &F, a: f64, b: f64, atol: f64, rtol: f64, cap: usize) -> f64 {
    let (v0, e0, _, _) = gk21_raw(f, a, b);
    let mut ebnd = atol.max(rtol * v0.abs());
    if e0 <= ebnd || cap <= 1 { return v0; }
    let mut buf = vec![0.0; cap * 4];
    let mut ep = [0.0; 52]; let mut r3 = [0.0; 3];
    buf[0] = a; buf[1] = b; buf[2] = v0; buf[3] = e0; ep[0] = v0;
    let (mut area, mut errsum, mut res_best, mut err_best) = (v0, e0, v0, OFLOW);
    let (mut erlarg, mut ertest, mut small) = (e0, ebnd, (b - a).abs() * 0.375);
    let (mut n, mut hsz, mut dsz, mut ep_n, mut nres, mut ktmin) = (1usize, 1usize, 0usize, 1usize, 0usize, 0usize);
    let (mut ir1, mut ir2, mut ir3, mut ierro) = (0usize, 0usize, 0usize, 0usize);
    let (mut extrap, mut noext) = (false, false);
    loop {
        let (a1, b2, r_old, e_old);
        if !noext && extrap {
            let mut do_ext = ierro >= 3 || erlarg <= ertest;
            let mut picked = (0.0, 0.0, 0.0, 0.0);
            if !do_ext {
                let mut found = false;
                while hsz > 0 {
                    let item = heap_pop4(&mut buf, &mut hsz);
                    if (item.1 - item.0).abs() > small { picked = item; found = true; break; }
                    let dst = cap - dsz - 1;
                    buf[4 * dst] = item.0; buf[4 * dst + 1] = item.1; buf[4 * dst + 2] = item.2; buf[4 * dst + 3] = item.3;
                    dsz += 1;
                }
                if !found { do_ext = true; }
            }
            if do_ext {
                ep[ep_n] = area; ep_n += 1;
                let (reseps, abseps) = wynn_step(&mut ep, &mut r3, &mut ep_n, &mut nres);
                ktmin += 1;
                if ktmin > 5 && err_best < 1.0e-3 * errsum { break; }
                if reseps.is_finite() && abseps.is_finite() && abseps < err_best {
                    ktmin = 0; res_best = reseps; err_best = abseps;
                    ertest = atol.max(rtol * reseps.abs());
                    if err_best <= ertest { return res_best; }
                }
                if ep_n == 1 { noext = true; }
                while dsz > 0 {
                    let src = cap - dsz;
                    let (sa, sb, sv, se) = (buf[4 * src], buf[4 * src + 1], buf[4 * src + 2], buf[4 * src + 3]);
                    heap_push4(&mut buf, hsz, sa, sb, sv, se); hsz += 1; dsz -= 1;
                }
                small *= 0.5; erlarg = errsum; extrap = false;
                continue;
            }
            a1 = picked.0; b2 = picked.1; r_old = picked.2; e_old = picked.3;
        } else {
            if hsz == 0 { break; }
            let item = heap_pop4(&mut buf, &mut hsz);
            if !noext && n > 1 && (item.1 - item.0).abs() <= small {
                let dst = cap - dsz - 1;
                buf[4 * dst] = item.0; buf[4 * dst + 1] = item.1; buf[4 * dst + 2] = item.2; buf[4 * dst + 3] = item.3;
                dsz += 1; extrap = true; continue;
            }
            a1 = item.0; b2 = item.1; r_old = item.2; e_old = item.3;
        }
        let mid = 0.5 * a1 + 0.5 * b2;
        if mid == a1 || mid == b2 || (b2 - a1).abs() <= 100.0 * EPS * (a1.abs() + b2.abs()) + 1000.0 * UFLOW {
            heap_push4(&mut buf, hsz, a1, b2, r_old, e_old); hsz += 1; break;
        }
        let (v1, e1, _, sc1) = gk21_raw(f, a1, mid);
        let (v2, e2, _, sc2) = gk21_raw(f, mid, b2);
        let a12 = v1 + v2; let e12 = e1 + e2;
        area += a12 - r_old; errsum = (errsum + e12 - e_old).max(0.0);
        if sc1 != e1 && sc2 != e2 && (r_old - a12).abs() <= 1.0e-5 * a12.abs() && e12 >= 0.99 * e_old {
            if extrap { ir2 += 1; } else { ir1 += 1; }
        }
        if n > 10 && e12 > e_old { ir3 += 1; }
        if ir2 >= 5 { ierro = 3; }
        ebnd = atol.max(rtol * area.abs()); ertest = ebnd;
        erlarg = (erlarg - e_old).max(0.0);
        if (mid - a1).abs() > small { erlarg += e12; }
        heap_push4(&mut buf, hsz, a1, mid, v1, e1); hsz += 1;
        heap_push4(&mut buf, hsz, mid, b2, v2, e2); hsz += 1;
        n += 1;
        if errsum <= ebnd || ir1 + ir2 >= 10 || ir3 >= 20 || n >= cap { break; }
    }
    let (mut sv, mut se) = (0.0, 0.0);
    for i in 0..hsz { sv += buf[4 * i + 2]; se += buf[4 * i + 3]; }
    for i in (cap - dsz)..cap { sv += buf[4 * i + 2]; se += buf[4 * i + 3]; }
    if res_best.is_finite() && err_best.is_finite() && err_best < se { res_best } else { sv }
}

fn cos24_at(idx: usize) -> f64 {
    let r = idx % 48;
    if r <= 12 { COS24[r] }
    else if r <= 24 { -COS24[24 - r] }
    else if r <= 36 { -COS24[r - 24] }
    else { COS24[48 - r] }
}

fn solve_tri_anchor(ap: f64, p2: f64, sp: f64, cp: f64, m1: f64, m2: f64, start_m: usize, vout: &mut [f64; 48]) -> f64 {
    let sz = 49 - start_m;
    let (mut asub, mut d0, mut u1, mut u2, mut rhs) = ([0.0; 48], [0.0; 48], [0.0; 48], [0.0; 48], [0.0; 48]);
    for idx in 0..sz {
        let m = idx + start_m; let k = (2 * m) as f64;
        if m == 1 {
            d0[idx] = 2.0 - p2 / 12.0; u1[idx] = p2 / 24.0;
            rhs[idx] = -4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0;
        } else {
            asub[idx] = p2 / (2.0 * (k - 1.0) * (k - 2.0));
            d0[idx] = 2.0 - p2 / (k * k - 1.0);
            u1[idx] = p2 / (2.0 * (k + 1.0) * (k + 2.0));
            rhs[idx] = -4.0 * cp / (k * k - 1.0)
                - 2.0 * ap * sp / ((k + 1.0) * ((k + 1.0) * (k + 1.0) - 1.0))
                + 2.0 * ap * sp / ((k - 1.0) * ((k - 1.0) * (k - 1.0) - 1.0));
        }
    }
    if start_m == 2 { rhs[0] -= asub[0] * m2; }
    rhs[sz - 1] -= u1[sz - 1] * (-2.0 * cp / (98.0 * 98.0 - 1.0));
    let mut mpiv = OFLOW;
    for i in 0..(sz - 1) {
        if asub[i + 1].abs() > d0[i].abs() {
            std::mem::swap(&mut d0[i], &mut asub[i + 1]);
            std::mem::swap(&mut u1[i], &mut d0[i + 1]);
            std::mem::swap(&mut u2[i], &mut u1[i + 1]);
            rhs.swap(i, i + 1);
        }
        mpiv = mpiv.min(d0[i].abs());
        let fac = if d0[i] == 0.0 { 0.0 } else { asub[i + 1] / d0[i] };
        d0[i + 1] -= fac * u1[i]; u1[i + 1] -= fac * u2[i]; rhs[i + 1] -= fac * rhs[i];
    }
    mpiv = mpiv.min(d0[sz - 1].abs());
    vout[sz - 1] = rhs[sz - 1] / d0[sz - 1];
    vout[sz - 2] = (rhs[sz - 2] - u1[sz - 2] * vout[sz - 1]) / d0[sz - 2];
    for i in (0..(sz - 2)).rev() {
        vout[i] = (rhs[i] - u1[i] * vout[i + 1] - u2[i] * vout[i + 2]) / d0[i];
    }
    mpiv
}

fn qawo_moments(p: f64) -> [f64; 25] {
    let ap = p.abs(); let sp = ap.sin(); let cp = ap.cos(); let p2 = ap * ap;
    let m0 = 2.0 * sp / ap; let m1 = 2.0 * (sp - ap * cp) / p2;
    let m2 = (2.0 * (p2 - 4.0) * sp + 8.0 * ap * cp) / (p2 * ap);
    let mut m = [0.0; 25];
    m[0] = m0; m[1] = m1; m[2] = m2;
    if ap > 24.0 {
        for k in 2..24 {
            let kf = k as f64; let k2m1 = kf * kf - 1.0;
            m[k + 1] = if (k & 1) != 0 {
                (kf + 1.0) * (m[k - 1] / (kf - 1.0) - (2.0 * m[k] + 4.0 * sp / k2m1) / ap)
            } else {
                (kf + 1.0) * (m[k - 1] / (kf - 1.0) + (2.0 * m[k] + 4.0 * cp / k2m1) / ap)
            };
        }
    } else {
        let (mut v2, mut v1) = ([0.0; 48], [0.0; 48]);
        let piv2 = solve_tri_anchor(ap, p2, sp, cp, m1, m2, 2, &mut v2);
        let res2 = ((2.0 - p2 / 12.0) * m2 + (p2 / 24.0) * v2[0] - (-4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0)).abs();
        let mut sm = 2usize;
        if !(res2 <= 1.0e-10 && piv2 >= 1.0e-3) {
            solve_tri_anchor(ap, p2, sp, cp, m1, m2, 1, &mut v1);
            if (v1[0] - m2).abs() <= res2 { sm = 1; }
        }
        let vsel = if sm == 1 { &v1 } else { &v2 };
        for i in 1..=12 { m[2 * i] = if i == 1 && sm == 2 { m2 } else { vsel[i - sm] }; }
        for i in 1..12 {
            let k = (2 * i + 1) as f64;
            m[2 * i + 1] = -2.0 * sp / (k * k - 1.0) - 0.5 * ap * (m[2 * i + 2] / (k + 1.0) - m[2 * i] / (k - 1.0));
        }
    }
    if p < 0.0 { for k in (1..25).step_by(2) { m[k] = -m[k]; } }
    m
}

fn qawo_panel(a: f64, b: f64, aa: f64, bb: f64, omega: f64, is_cos: bool) -> (f64, f64) {
    let c = 0.5 * a + 0.5 * b; let h = 0.5 * b - 0.5 * a;
    let pp = omega * h; let ap = pp.abs();
    if ap <= 4.0 {
        let f = |x: f64| {
            let d = x - 0.6;
            let fv = (-aa * x).exp() / (1.0 + bb * d * d);
            if is_cos { fv * (omega * x).cos() } else { fv * (omega * x).sin() }
        };
        let (v, e, _, _) = gk15_raw(&f, a, b);
        return (v, e);
    }
    let (mut fe, mut fo) = ([0.0; 13], [0.0; 12]);
    for j in 0..12 {
        let d = h * COS24[j];
        let xp = c + d; let xm = c - d;
        let dp = xp - 0.6; let dm = xm - 0.6;
        let fp = (-aa * xp).exp() / (1.0 + bb * dp * dp);
        let fm = (-aa * xm).exp() / (1.0 + bb * dm * dm);
        fe[j] = 0.5 * (fp + fm); fo[j] = 0.5 * (fp - fm);
    }
    let dc = c - 0.6; fe[12] = (-aa * c).exp() / (1.0 + bb * dc * dc);
    let (mut c24, mut c12) = ([0.0; 25], [0.0; 13]);
    for k in 0..=24 {
        if (k & 1) == 0 {
            let mut s = 0.5 * fe[0] + if ((k >> 1) & 1) != 0 { -0.5 } else { 0.5 } * fe[12];
            for j in 1..12 { s += fe[j] * cos24_at(k * j); }
            let v = s * (2.0 / 12.0);
            c24[k] = if k == 0 || k == 24 { 0.5 * v } else { v };
        } else {
            let mut s = 0.5 * fo[0];
            for j in 1..12 { s += fo[j] * cos24_at(k * j); }
            c24[k] = s * (2.0 / 12.0);
        }
    }
    for k in 0..=12 {
        if (k & 1) == 0 {
            let mut s = 0.5 * fe[0] + if ((k >> 1) & 1) != 0 { -0.5 } else { 0.5 } * fe[12];
            for j in 1..6 { s += fe[2 * j] * cos24_at(k * j * 2); }
            let v = s * (2.0 / 6.0);
            c12[k] = if k == 0 || k == 12 { 0.5 * v } else { v };
        } else {
            let mut s = 0.5 * fo[0];
            for j in 1..6 { s += fo[2 * j] * cos24_at(k * j * 2); }
            c12[k] = s * (2.0 / 6.0);
        }
    }
    let ms = qawo_moments(pp);
    let (mut ev24, mut od24, mut ev12, mut od12) = (0.0, 0.0, 0.0, 0.0);
    for k in (0..=24).step_by(2) { ev24 += c24[k] * ms[k]; }
    for k in (1..24).step_by(2) { od24 += c24[k] * ms[k]; }
    for k in (0..=12).step_by(2) { ev12 += c12[k] * ms[k]; }
    for k in (1..12).step_by(2) { od12 += c12[k] * ms[k]; }
    let co = (omega * c).cos(); let si = (omega * c).sin();
    let v24 = h * if is_cos { co * ev24 - si * od24 } else { si * ev24 + co * od24 };
    let v12 = h * if is_cos { co * ev12 - si * od12 } else { si * ev12 + co * od12 };
    let tail = c24[22].abs() + c24[23].abs() + c24[24].abs();
    (v24, (v24 - v12).abs().max(h.abs() * tail * (2.0 / ap)).max(50.0 * EPS * v24.abs()))
}

fn quad_qawo(a: f64, b: f64, aa: f64, bb: f64, omega: f64, is_cos: bool, atol: f64, rtol: f64, cap: usize) -> f64 {
    let (v0, e0) = qawo_panel(a, b, aa, bb, omega, is_cos);
    if e0 <= atol.max(rtol * v0.abs()) || cap <= 1 { return v0; }
    let mut buf = vec![0.0; cap * 4];
    buf[0] = a; buf[1] = b; buf[2] = v0; buf[3] = e0;
    let (mut n, mut hsz, mut stall) = (1usize, 1usize, 0usize);
    let (mut area, mut errsum) = (v0, e0);
    loop {
        let (a1, b2, r0, e_old) = heap_pop4(&mut buf, &mut hsz);
        let mid = 0.5 * a1 + 0.5 * b2;
        if mid == a1 || mid == b2 { heap_push4(&mut buf, hsz, a1, b2, r0, e_old); hsz += 1; break; }
        let (v1, e1) = qawo_panel(a1, mid, aa, bb, omega, is_cos);
        let (v2, e2) = qawo_panel(mid, b2, aa, bb, omega, is_cos);
        let a12 = v1 + v2; let e12 = e1 + e2;
        area += a12 - r0; errsum = (errsum + e12 - e_old).max(0.0);
        if (r0 - a12).abs() <= 1.0e-5 * a12.abs() && e12 >= 0.99 * e_old { stall += 1; }
        heap_push4(&mut buf, hsz, a1, mid, v1, e1); hsz += 1;
        heap_push4(&mut buf, hsz, mid, b2, v2, e2); hsz += 1;
        n += 1;
        if errsum <= atol.max(rtol * area.abs()) || stall >= 15 || n >= cap { break; }
    }
    let mut sv = 0.0;
    for i in 0..hsz { sv += buf[4 * i + 2]; }
    sv
}

fn gm7_eval<F: Fn(&[f64]) -> f64>(f: &F, c: &[f64], h: &[f64], d: usize) -> (f64, f64, i32) {
    let mut pt = [0.0; 12];
    pt[..d].copy_from_slice(&c[..d]);
    let s1 = f(&pt[..d]);
    let (mut s2, mut s3) = (0.0, 0.0);
    let (mut best_ax, mut best_d4, mut best_hw) = (-1i32, -1.0, -1.0);
    for i in 0..d {
        let ci = c[i]; let hi = h[i]; let ahi = hi.abs();
        let d2 = GM_L2 * hi; let d3 = GM_L4 * hi;
        pt[i] = ci + d2; let f2p = f(&pt[..d]);
        pt[i] = ci - d2; let f2m = f(&pt[..d]);
        pt[i] = ci + d3; let f3p = f(&pt[..d]);
        pt[i] = ci - d3; let f3m = f(&pt[..d]);
        pt[i] = ci;
        let v2 = f2p + f2m; let v3 = f3p + f3m;
        s2 += v2; s3 += v3;
        let d4 = ((v3 - 2.0 * s1) - 7.0 * (v2 - 2.0 * s1)).abs();
        let can = ahi > 100.0 * EPS * (ci.abs() + ahi) + 1000.0 * UFLOW && ci - 0.5 * ahi != ci && ci + 0.5 * ahi != ci;
        if can && (best_ax < 0 || d4 > 1.1 * best_d4 || (d4 >= 0.9 * best_d4 && ahi > best_hw)) {
            best_ax = i as i32; best_d4 = d4; best_hw = ahi;
        }
    }
    let mut s4 = 0.0;
    for i in 0..(d - 1) {
        let ci = c[i]; let di = GM_L4 * h[i];
        for j in (i + 1)..d {
            let cj = c[j]; let dj = GM_L4 * h[j];
            pt[i] = ci + di; pt[j] = cj + dj; s4 += f(&pt[..d]);
            pt[j] = cj - dj; s4 += f(&pt[..d]);
            pt[i] = ci - di; pt[j] = cj + dj; s4 += f(&pt[..d]);
            pt[j] = cj - dj; s4 += f(&pt[..d]);
            pt[j] = cj;
        }
        pt[i] = ci;
    }
    for i in 0..d { pt[i] = c[i] - GM_L5 * h[i]; }
    let mut s5 = 0.0;
    let ncorn = 1usize << d;
    let mut gcur = 0usize;
    for step in 0..ncorn {
        s5 += f(&pt[..d]);
        let nxt = step + 1;
        if nxt < ncorn {
            let gnxt = nxt ^ (nxt >> 1);
            let diff = gcur ^ gnxt;
            let bit = diff.trailing_zeros() as usize;
            pt[bit] = if (gnxt & diff) != 0 { c[bit] + GM_L5 * h[bit] } else { c[bit] - GM_L5 * h[bit] };
            gcur = gnxt;
        }
    }
    let mut vol = 1.0;
    for i in 0..d { vol *= 2.0 * h[i]; }
    let df = d as f64;
    let w1 = (12824.0 - 9120.0 * df + 400.0 * df * df) / 19683.0;
    let w2 = 980.0 / 6561.0; let w3 = (1820.0 - 400.0 * df) / 19683.0;
    let w4 = 200.0 / 19683.0; let w5 = 6859.0 / (19683.0 * (ncorn as f64));
    let wp1 = (729.0 - 950.0 * df + 50.0 * df * df) / 729.0;
    let wp2 = 245.0 / 486.0; let wp3 = (265.0 - 100.0 * df) / 1458.0; let wp4 = 25.0 / 729.0;
    let i7 = vol * (w1 * s1 + w2 * s2 + w3 * s3 + w4 * s4 + w5 * s5);
    let i5 = vol * (wp1 * s1 + wp2 * s2 + wp3 * s3 + wp4 * s4);
    (i7, (i7 - i5).abs(), best_ax)
}

fn bheap_push(buf: &mut [f64], sz: usize, d: usize, stride: usize, c: &[f64], h: &[f64], val: f64, err: f64, ax: i32) {
    let mut pos = sz; let eoff = 2 * d + 1;
    let base = pos * stride;
    buf[base..(base + d)].copy_from_slice(&c[..d]);
    buf[(base + d)..(base + 2 * d)].copy_from_slice(&h[..d]);
    buf[base + 2 * d] = val; buf[base + eoff] = err; buf[base + 2 * d + 2] = ax as f64;
    while pos > 0 {
        let par = (pos - 1) / 2;
        if buf[pos * stride + eoff] > buf[par * stride + eoff] {
            for k in 0..stride { buf.swap(pos * stride + k, par * stride + k); }
            pos = par;
        } else { break; }
    }
}

fn bheap_drop(buf: &mut [f64], sz: &mut usize, d: usize, stride: usize) {
    *sz -= 1; let nsz = *sz; let eoff = 2 * d + 1;
    if nsz == 0 { return; }
    for k in 0..stride { buf[k] = buf[nsz * stride + k]; }
    let mut pos = 0;
    loop {
        let l = 2 * pos + 1; let r = l + 1;
        if l >= nsz { break; }
        let best = if r < nsz && buf[r * stride + eoff] > buf[l * stride + eoff] { r } else { l };
        if buf[best * stride + eoff] > buf[pos * stride + eoff] {
            for k in 0..stride { buf.swap(pos * stride + k, best * stride + k); }
            pos = best;
        } else { break; }
    }
}

fn quad_hcubature<F: Fn(&[f64]) -> f64>(f: &F, d: usize, atol: f64, rtol: f64, cap: usize) -> f64 {
    let c0 = [0.5; 12]; let h0 = [0.5; 12];
    let (v0, e0, ax0) = gm7_eval(f, &c0[..d], &h0[..d], d);
    if e0 <= atol.max(rtol * v0.abs()) || cap <= 1 { return v0; }
    let stride = 2 * d + 3;
    let mut buf = vec![0.0; cap * stride];
    bheap_push(&mut buf, 0, d, stride, &c0[..d], &h0[..d], v0, e0, ax0);
    let mut n = 1usize; let (mut area, mut errsum) = (v0, e0);
    loop {
        let ax = buf[2 * d + 2] as i32;
        if ax < 0 { break; }
        let axu = ax as usize;
        let mut cc = [0.0; 12]; let mut hh = [0.0; 12];
        cc[..d].copy_from_slice(&buf[..d]);
        hh[..d].copy_from_slice(&buf[d..(2 * d)]);
        let vo = buf[2 * d]; let eo = buf[2 * d + 1];
        bheap_drop(&mut buf, &mut n, d, stride);
        let hhalf = 0.5 * hh[axu]; let ca = cc[axu];
        hh[axu] = hhalf;
        let mut cl = cc; let mut cr = cc;
        cl[axu] = ca - hhalf; cr[axu] = ca + hhalf;
        let (vl, el, axl) = gm7_eval(f, &cl[..d], &hh[..d], d);
        let (vr, er, axr) = gm7_eval(f, &cr[..d], &hh[..d], d);
        area += (vl + vr) - vo; errsum = (errsum + (el + er) - eo).max(0.0);
        bheap_push(&mut buf, n, d, stride, &cl[..d], &hh[..d], vl, el, axl); n += 1;
        bheap_push(&mut buf, n, d, stride, &cr[..d], &hh[..d], vr, er, axr); n += 1;
        if errsum <= atol.max(rtol * area.abs()) {
            let (mut sv, mut se) = (0.0, 0.0);
            for i in 0..n { sv += buf[i * stride + 2 * d]; se += buf[i * stride + 2 * d + 1]; }
            if se <= atol.max(rtol * sv.abs()) || n >= cap { return sv; }
            area = sv; errsum = se;
        } else if n >= cap { break; }
    }
    let mut sv = 0.0;
    for i in 0..n { sv += buf[i * stride + 2 * d]; }
    sv
}

fn main() {
    let mut out1 = [0.0; 500];
    let mut out2 = [0.0; 200];
    let mut out3 = [0.0; 6];
    let t0 = Instant::now();
    for i in 0..500usize {
        match i % 3 {
            0 => {
                let alpha = 0.2 + 0.72 * ((i / 3) as f64 / 167.0);
                let beta = 0.25 + 0.01 * ((i % 29) as f64);
                out1[i] = quad_qags(&|x| x.powf(-alpha) * (-beta * x).exp(), 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
            }
            1 => {
                let om = 6.0 + (i % 25) as f64;
                let cc = 20.0 + 2.0 * (i % 31) as f64;
                let pk = 0.2 + 0.6 * ((i % 17) as f64 / 17.0);
                out1[i] = quad_qags(&|x| { let d = x - pk; (om * x).cos() / (1.0 + cc * d * d) }, 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
            }
            _ => {
                let aa = 0.5 + 0.02 * (i % 41) as f64;
                let bb = 0.5 + 0.1 * (i % 19) as f64;
                out1[i] = quad_qags(&|t| {
                    let u = (1.0 - t) / t;
                    let fx = 2.0 * (-aa * u * u).exp() * (bb * u).cos();
                    if fx == 0.0 { 0.0 } else { (fx / t) / t }
                }, 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
            }
        }
    }
    let ns1 = t0.elapsed().as_nanos();
    let t1 = Instant::now();
    for i in 0..200usize {
        let omega = 100.0 + 49900.0 * (i as f64 / 199.0);
        let aa = 0.3 + 0.02 * (i % 37) as f64;
        let bb = 10.0 + 1.5 * (i % 23) as f64;
        out2[i] = quad_qawo(0.0, 1.5, aa, bb, omega, (i & 1) == 0, 1.0e-11, 1.0e-11, 200);
    }
    let ns2 = t1.elapsed().as_nanos();
    let t2 = Instant::now();
    out3[0] = quad_hcubature(&|x| { let (d0, d1, d2) = (x[0] - 0.35, x[1] - 0.52, x[2] - 0.68); 1.0 / ((0.25 + d0 * d0) * (0.25 + d1 * d1) * (0.25 + d2 * d2)) }, 3, 1.0e-8, 1.0e-8, 4000);
    out3[1] = quad_hcubature(&|x| { let s = 1.0 + 0.6 * x[0] + 0.5 * x[1] + 0.4 * x[2]; let s2 = s * s; 1.0 / (s2 * s2) }, 3, 1.0e-8, 1.0e-8, 4000);
    out3[2] = quad_hcubature(&|x| (-(1.5 * x[0] * x[0] + 2.5 * x[1] * x[1] + 3.5 * x[2] * x[2])).exp(), 3, 1.0e-8, 1.0e-8, 4000);
    out3[3] = quad_hcubature(&|x| { let (d0, d1, d2, d3) = (x[0] - 0.3, x[1] - 0.45, x[2] - 0.55, x[3] - 0.7); 1.0 / ((0.36 + d0 * d0) * (0.36 + d1 * d1) * (0.36 + d2 * d2) * (0.36 + d3 * d3)) }, 4, 1.0e-8, 1.0e-8, 6000);
    out3[4] = quad_hcubature(&|x| { let s = 1.0 + 0.35 * x[0] + 0.3 * x[1] + 0.25 * x[2] + 0.2 * x[3]; let s2 = s * s; 1.0 / (s2 * s2 * s) }, 4, 1.0e-8, 1.0e-8, 6000);
    out3[5] = quad_hcubature(&|x| (-(0.5 * x[0] * x[0] + x[1] * x[1] + 1.5 * x[2] * x[2] + 2.0 * x[3] * x[3])).exp(), 4, 1.0e-8, 1.0e-8, 6000);
    let ns3 = t2.elapsed().as_nanos();
    println!("{} {} {} {} {} {}", ns1, ns2, ns3, fnv_vec(&out1), fnv_vec(&out2), fnv_vec(&out3));
}
