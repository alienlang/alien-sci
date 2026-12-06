// Independent Rust reference for the six-language Control Theory, DARE/LQR & ADMM MPC benchmark.
use std::env;

fn fold_q(h: u32, x: f64, scale: f64) -> u32 {
    let v = x * scale;
    let q = (v + if v < 0.0 { -0.5 } else { 0.5 }) as i64 as u64;
    ((h as u64).wrapping_mul(65599).wrapping_add(q) & 0x7fff_ffff) as u32
}

fn fold_vec(mut h: u32, v: &[f64], scale: f64) -> u32 {
    for &x in v { h = fold_q(h, x, scale); }
    h
}

fn mat_mul(a: &[f64], b: &[f64], c: &mut [f64], r: usize, k: usize, cols: usize) {
    for i in 0..r {
        for j in 0..cols {
            let mut s = 0.0;
            for t in 0..k { s += a[i * k + t] * b[t * cols + j]; }
            c[i * cols + j] = s;
        }
    }
}

fn mat_mul_t(a: &[f64], b: &[f64], c: &mut [f64], r: usize, k: usize, cols: usize) {
    for i in 0..r {
        for j in 0..cols {
            let mut s = 0.0;
            for t in 0..k { s += a[i * k + t] * b[j * k + t]; }
            c[i * cols + j] = s;
        }
    }
}

fn mat_t_mul(a: &[f64], b: &[f64], c: &mut [f64], r: usize, k: usize, cols: usize) {
    for i in 0..r {
        for j in 0..cols {
            let mut s = 0.0;
            for t in 0..k { s += a[t * r + i] * b[t * cols + j]; }
            c[i * cols + j] = s;
        }
    }
}

fn mat_vec(a: &[f64], x: &[f64], y: &mut [f64], r: usize, c: usize) {
    for i in 0..r {
        let mut s = 0.0;
        for j in 0..c { s += a[i * c + j] * x[j]; }
        y[i] = s;
    }
}

fn mat_t_vec(a: &[f64], x: &[f64], y: &mut [f64], r: usize, c: usize) {
    for j in 0..c {
        let mut s = 0.0;
        for i in 0..r { s += a[i * c + j] * x[i]; }
        y[j] = s;
    }
}

fn symmetrize(a: &mut [f64], n: usize) {
    for i in 0..n {
        for j in 0..i {
            let v = 0.5 * a[i * n + j] + 0.5 * a[j * n + i];
            a[i * n + j] = v;
            a[j * n + i] = v;
        }
    }
}

fn norm_inf(a: &[f64], r: usize, c: usize) -> f64 {
    let mut mx = 0.0_f64;
    for i in 0..r {
        let mut s = 0.0;
        for j in 0..c { s += a[i * c + j].abs(); }
        if s > mx { mx = s; }
    }
    mx
}

fn norm_1(a: &[f64], r: usize, c: usize) -> f64 {
    let mut mx = 0.0_f64;
    for j in 0..c {
        let mut s = 0.0;
        for i in 0..r { s += a[i * c + j].abs(); }
        if s > mx { mx = s; }
    }
    mx
}

fn chol_factor(a: &[f64], n: usize) -> Vec<f64> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for t in 0..j { s -= l[i * n + t] * l[j * n + t]; }
            if i == j { l[i * n + j] = s.sqrt(); } else { l[i * n + j] = s / l[j * n + j]; }
        }
    }
    l
}

fn chol_solve_vec(l: &[f64], b: &[f64], x: &mut [f64], n: usize) {
    for i in 0..n {
        let mut s = b[i];
        for j in 0..i { s -= l[i * n + j] * x[j]; }
        x[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        for j in (i + 1)..n { s -= l[j * n + i] * x[j]; }
        x[i] = s / l[i * n + i];
    }
}

fn chol_solve_mat(l: &[f64], b: &[f64], x: &mut [f64], n: usize, k: usize) {
    let mut bc = vec![0.0; n];
    let mut xc = vec![0.0; n];
    for c in 0..k {
        for i in 0..n { bc[i] = b[i * k + c]; }
        chol_solve_vec(l, &bc, &mut xc, n);
        for i in 0..n { x[i * k + c] = xc[i]; }
    }
}

fn lu_solve_mat(a: &[f64], b: &[f64], x: &mut [f64], n: usize, k: usize) {
    let s = n + k;
    let mut aug = vec![0.0; n * s];
    let mut sc = vec![0.0; n];
    for r in 0..n {
        let mut mx = 0.0_f64;
        for c in 0..n {
            let v = a[r * n + c];
            aug[r * s + c] = v;
            if v.abs() > mx { mx = v.abs(); }
        }
        sc[r] = mx;
        for c in 0..k { aug[r * s + n + c] = b[r * k + c]; }
    }
    for p0 in 0..n {
        let mut piv = p0;
        let mut best = -1.0;
        for i in p0..n {
            let v = aug[i * s + p0].abs() / sc[i];
            if v > best { best = v; piv = i; }
        }
        if piv != p0 {
            for j in p0..s { aug.swap(p0 * s + j, piv * s + j); }
            sc.swap(p0, piv);
        }
        let pv = aug[p0 * s + p0];
        for i in (p0 + 1)..n {
            let f = aug[i * s + p0];
            if f == 0.0 { continue; }
            let q = f / pv;
            for j in (p0 + 1)..s { aug[i * s + j] -= q * aug[p0 * s + j]; }
        }
    }
    for i in (0..n).rev() {
        for c in 0..k {
            let mut v = aug[i * s + n + c];
            for j in (i + 1)..n { v -= aug[i * s + j] * x[j * k + c]; }
            x[i * k + c] = v / aug[i * s + i];
        }
    }
}

fn solve_dare(a: &[f64], b: &[f64], q: &[f64], r: &[f64], n: usize, m: usize) -> (Vec<f64>, Vec<f64>) {
    let nn = n * n;
    let n2 = 2 * n;
    let lr = chol_factor(r, m);
    let mut bt = vec![0.0; m * n];
    for i in 0..n { for j in 0..m { bt[j * n + i] = b[i * m + j]; } }
    let mut rbt = vec![0.0; m * n];
    chol_solve_mat(&lr, &bt, &mut rbt, m, n);
    let mut gk = vec![0.0; nn];
    mat_mul(b, &rbt, &mut gk, n, m, n);
    symmetrize(&mut gk, n);
    let mut ak = a.to_vec();
    let mut hk = q.to_vec();
    let (mut wk, mut rhs, mut x12) = (vec![0.0; nn], vec![0.0; n * n2], vec![0.0; n * n2]);
    let (mut x1, mut x2, mut t1, mut t2) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]);
    let (mut an, mut gn, mut hn) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]);
    for it in 0..60 {
        mat_mul(&gk, &hk, &mut wk, n, n, n);
        for i in 0..n { wk[i * n + i] += 1.0; }
        for i in 0..n {
            rhs[i * n2..i * n2 + n].copy_from_slice(&ak[i * n..(i + 1) * n]);
            rhs[i * n2 + n..i * n2 + n2].copy_from_slice(&gk[i * n..(i + 1) * n]);
        }
        lu_solve_mat(&wk, &rhs, &mut x12, n, n2);
        for i in 0..n {
            x1[i * n..(i + 1) * n].copy_from_slice(&x12[i * n2..i * n2 + n]);
            x2[i * n..(i + 1) * n].copy_from_slice(&x12[i * n2 + n..i * n2 + n2]);
        }
        mat_mul(&ak, &x1, &mut an, n, n, n);
        mat_mul_t(&x2, &ak, &mut t1, n, n, n);
        mat_mul(&ak, &t1, &mut t2, n, n, n);
        for i in 0..nn { gn[i] = gk[i] + t2[i]; }
        symmetrize(&mut gn, n);
        mat_mul(&hk, &x1, &mut t1, n, n, n);
        mat_t_mul(&ak, &t1, &mut t2, n, n, n);
        for i in 0..nn { hn[i] = hk[i] + t2[i]; }
        symmetrize(&mut hn, n);
        for i in 0..nn { t1[i] = hn[i] - hk[i]; }
        let diff = norm_inf(&t1, n, n);
        let hnorm = 1.0_f64.max(norm_inf(&hn, n, n));
        let anorm = norm_inf(&an, n, n);
        ak.copy_from_slice(&an); gk.copy_from_slice(&gn); hk.copy_from_slice(&hn);
        if diff <= 1e-13 * hnorm && (anorm < 1e-10 || (it >= 4 && diff == 0.0)) { break; }
    }
    let mut pb = vec![0.0; n * m];
    mat_mul(&hk, b, &mut pb, n, n, m);
    let mut smat = vec![0.0; m * m];
    mat_t_mul(b, &pb, &mut smat, m, n, m);
    for i in 0..(m * m) { smat[i] += r[i]; }
    symmetrize(&mut smat, m);
    let ls = chol_factor(&smat, m);
    let mut pa = vec![0.0; nn];
    mat_mul(&hk, a, &mut pa, n, n, n);
    let mut btpa = vec![0.0; m * n];
    mat_t_mul(b, &pa, &mut btpa, m, n, n);
    let mut k_out = vec![0.0; m * n];
    chol_solve_mat(&ls, &btpa, &mut k_out, m, n);
    (hk, k_out)
}

fn expm_pade6(a: &[f64], n: usize) -> Vec<f64> {
    let nn = n * n;
    let n1 = norm_1(a, n, n);
    let mut out = vec![0.0; nn];
    if n1 == 0.0 { for i in 0..n { out[i * n + i] = 1.0; } return out; }
    let mut s = 0usize;
    let mut pow2 = 1.0_f64;
    while n1 > 0.25 * pow2 && s < 60 { s += 1; pow2 *= 2.0; }
    let mut x: Vec<f64> = a.iter().map(|&v| v / pow2).collect();
    let (mut x2, mut x4, mut x6) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]);
    mat_mul(&x, &x, &mut x2, n, n, n);
    mat_mul(&x2, &x2, &mut x4, n, n, n);
    mat_mul(&x2, &x4, &mut x6, n, n, n);
    let (mut tm, mut v, mut u) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]);
    for i in 0..n {
        for j in 0..n {
            let idx = i * n + j;
            tm[idx] = (if i == j { 332640.0 } else { 0.0 }) + 10080.0 * x2[idx] + 42.0 * x4[idx];
            v[idx] = (if i == j { 665280.0 } else { 0.0 }) + 75600.0 * x2[idx] + 840.0 * x4[idx] + x6[idx];
        }
    }
    mat_mul(&x, &tm, &mut u, n, n, n);
    let d6: Vec<f64> = (0..nn).map(|i| v[i] - u[i]).collect();
    let u2: Vec<f64> = u.iter().map(|&z| 2.0 * z).collect();
    let mut rd = vec![0.0; nn];
    lu_solve_mat(&d6, &u2, &mut rd, n, n);
    for i in 0..n { for j in 0..n { out[i * n + j] = (if i == j { 1.0 } else { 0.0 }) + rd[i * n + j]; } }
    for _ in 0..s { mat_mul(&out, &out, &mut x, n, n, n); out.copy_from_slice(&x); }
    out
}

fn c2d_zoh(a: &[f64], b: &[f64], n: usize, m: usize, dt: f64) -> (Vec<f64>, Vec<f64>) {
    let q = n + m;
    let mut mat = vec![0.0; q * q];
    for r in 0..n {
        for c in 0..n { mat[r * q + c] = a[r * n + c] * dt; }
        for c in 0..m { mat[r * q + n + c] = b[r * m + c] * dt; }
    }
    let em = expm_pade6(&mat, q);
    let (mut ad, mut bd) = (vec![0.0; n * n], vec![0.0; n * m]);
    for r in 0..n {
        for c in 0..n { ad[r * n + c] = em[r * q + c]; }
        for c in 0..m { bd[r * m + c] = em[r * q + n + c]; }
    }
    (ad, bd)
}

fn run_dare() -> u32 {
    let mut h = 0u32;
    for t in 0..100usize {
        let (mut a, mut b, mut q, mut r) = (vec![0.0; 64], vec![0.0; 24], vec![0.0; 64], vec![0.0; 9]);
        let s = 0.002 * (t as f64);
        for j in 0..4usize {
            let (r0, r1) = (j * 2, j * 2 + 1);
            let ang = 0.12 + 0.05 * (j as f64) + s;
            let rad = if j == 0 { 1.03 + 0.0004 * (t as f64) } else { 0.96 - 0.02 * (j as f64) };
            let (ca, sa) = (rad * ang.cos(), rad * ang.sin());
            a[r0 * 8 + r0] = ca; a[r0 * 8 + r1] = sa;
            a[r1 * 8 + r0] = -sa; a[r1 * 8 + r1] = ca;
            if j < 3 { a[r0 * 8 + (j + 1) * 2] = 0.04 + 0.0005 * (t as f64); }
            let (c0, c1) = (j % 3, (j + 1) % 3);
            let g = 0.20 + 0.001 * (t as f64);
            b[r0 * 3 + c0] = 0.25 * g; b[r1 * 3 + c0] = g; b[r1 * 3 + c1] = 0.35 * g;
        }
        for i in 0..8usize { q[i * 8 + i] = 1.0 + 0.25 * (i as f64) + 0.01 * (t as f64); }
        r[0] = 0.20 + s; r[4] = 0.30 + s; r[8] = 0.25 + s;
        let (_, k) = solve_dare(&a, &b, &q, &r, 8, 3);
        h = fold_vec(h, &k, 1e6);
    }
    h
}

fn run_mpc() -> u32 {
    let (n, m, nh, nu, nx, nc) = (4usize, 1usize, 15usize, 15usize, 60usize, 45usize);
    let ac = [0.0,1.0,0.0,0.0, 0.0,-0.1,-0.981,0.0, 0.0,0.0,0.0,1.0, 0.0,0.2,21.582,0.0];
    let bc = [0.0, 1.0, 0.0, -2.0];
    let (ad, bd) = c2d_zoh(&ac, &bc, n, m, 0.05);
    let q = [2.0,0.0,0.0,0.0, 0.0,0.2,0.0,0.0, 0.0,0.0,15.0,0.0, 0.0,0.0,0.0,0.5];
    let r = [0.05];
    let (_, kinf) = solve_dare(&ad, &bd, &q, &r, n, m);
    let mut acl = [0.0; 16];
    for row in 0..n { for col in 0..n { acl[row * n + col] = ad[row * n + col] - bd[row] * kinf[col]; } }

    let (mut sx, mut sv) = (vec![0.0; nx * n], vec![0.0; nx * nu]);
    let mut apow = [1.0,0.0,0.0,0.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0];
    let mut apb = vec![[0.0; 4]; nh];
    for k in 0..nh {
        mat_mul(&apow, &bd, &mut apb[k], n, n, m);
        let mut an = [0.0; 16];
        mat_mul(&apow, &acl, &mut an, n, n, n);
        apow = an;
        sx[k * 16..(k + 1) * 16].copy_from_slice(&apow);
    }
    for k in 0..nh { for j in 0..=k { for row in 0..n { sv[(k * n + row) * nu + j] = apb[k - j][row]; } } }

    let (mut ux, mut uv) = (vec![0.0; nu * n], vec![0.0; nu * nu]);
    for j in 0..nu { uv[j * nu + j] = 1.0; }
    for c in 0..n { ux[c] = -kinf[c]; }
    for k in 1..nh {
        for c in 0..n {
            let mut s = 0.0;
            for row in 0..n { s += kinf[row] * sx[((k - 1) * n + row) * n + c]; }
            ux[k * n + c] = -s;
        }
        for j in 0..nu {
            let mut s = 0.0;
            for row in 0..n { s += kinf[row] * sv[((k - 1) * n + row) * nu + j]; }
            uv[k * nu + j] -= s;
        }
    }
    let mut hs = vec![0.0; nu * nu];
    for k in 0..nu { hs[k * nu + k] = 1.0; }

    let (mut acm, mut offm, mut scales, mut clo, mut chi) =
        (vec![0.0; nc * nu], vec![0.0; nc * n], vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]);
    let mut smap = vec![0usize; nc];
    for k in 0..nh {
        let s2: f64 = (0..nu).map(|j| uv[k * nu + j] * uv[k * nu + j]).sum();
        let sc = 1.0 / s2.sqrt();
        for j in 0..nu { acm[k * nu + j] = uv[k * nu + j] * sc; }
        for c in 0..n { offm[k * n + c] = ux[k * n + c]; }
        scales[k] = sc; clo[k] = -4.5; chi[k] = 4.5;
        smap[k] = if k + 1 < nh { k + 1 } else { k };
    }
    let mut row = nh;
    for k in 0..nh {
        for &(coord, bnd) in &[(0usize, 0.6_f64), (2usize, 0.30_f64)] {
            let qi = k * n + coord;
            let s2: f64 = (0..nu).map(|j| sv[qi * nu + j] * sv[qi * nu + j]).sum();
            let sc = 1.0 / s2.sqrt();
            for j in 0..nu { acm[row * nu + j] = sv[qi * nu + j] * sc; }
            for c in 0..n { offm[row * n + c] = sx[qi * n + c]; }
            scales[row] = sc; clo[row] = -bnd; chi[row] = bnd;
            smap[row] = if k + 1 < nh { row + 2 } else { row };
            row += 1;
        }
    }
    let mut gram = vec![0.0; nu * nu];
    mat_t_mul(&acm, &acm, &mut gram, nu, nc, nu);
    symmetrize(&mut gram, nu);
    let rho0 = ((nu as f64) / (nc as f64)).clamp(0.05, 1e4);
    let mut mmat = vec![0.0; nu * nu];
    for i in 0..nu { for j in 0..nu { mmat[i * nu + j] = hs[i * nu + j] + (if i == j { 1e-6 } else { 0.0 }) + rho0 * gram[i * nu + j]; } }
    let lm0 = chol_factor(&mmat, nu);

    let mut x = [-0.15, 0.0, 0.06, 0.0];
    let (mut vw, mut zw, mut yw) = (vec![0.0; nu], vec![0.0; nc], vec![0.0; nc]);
    let mut has_warm = false;
    let mut h = 0u32;
    let (mut off, mut lsc, mut hsc, mut av) = (vec![0.0; nc], vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]);
    let (mut wbuf, mut atw, mut rhs, mut vt, mut avt) = (vec![0.0; nc], vec![0.0; nu], vec![0.0; nu], vec![0.0; nu], vec![0.0; nc]);
    let (mut hv, mut aty) = (vec![0.0; nu], vec![0.0; nu]);
    for step in 0..400usize {
        if step % 40 == 0 {
            let sgn = if ((step / 40) & 1) == 0 { 1.0 } else { -1.0 };
            x[1] += sgn * 0.12; x[2] += sgn * 0.14; x[3] += sgn * 0.18;
        }
        mat_vec(&offm, &x, &mut off, nc, n);
        let mut v_unc = 0.0_f64;
        for i in 0..nc {
            lsc[i] = scales[i] * (clo[i] - off[i]);
            hsc[i] = scales[i] * (chi[i] - off[i]);
            let e = (0.0_f64.clamp(lsc[i], hsc[i])).abs() / scales[i];
            if e > v_unc { v_unc = e; }
        }
        let (v, z, y) = if v_unc == 0.0 {
            (vec![0.0; nu], vec![0.0; nc], vec![0.0; nc])
        } else {
            let (mut v, mut z, mut y) = if has_warm { (vw.clone(), zw.clone(), yw.clone()) } else {
                (vec![0.0; nu], (0..nc).map(|i| 0.0_f64.clamp(lsc[i], hsc[i])).collect(), vec![0.0; nc])
            };
            let mut rho = rho0;
            let mut inv_rho = 1.0 / rho;
            let mut lm = lm0.clone();
            let mut adapts = 0usize;
            for it in 1..=10000usize {
                for i in 0..nc { wbuf[i] = rho * z[i] - y[i]; }
                mat_t_vec(&acm, &wbuf, &mut atw, nc, nu);
                for i in 0..nu { rhs[i] = 1e-6 * v[i] + atw[i]; }
                chol_solve_vec(&lm, &rhs, &mut vt, nu);
                for i in 0..nu { v[i] = 1.6 * vt[i] - 0.6 * v[i]; }
                mat_vec(&acm, &vt, &mut avt, nc, nu);
                for i in 0..nc {
                    let zhat = 1.6 * avt[i] - 0.6 * z[i];
                    let znew = (zhat + inv_rho * y[i]).clamp(lsc[i], hsc[i]);
                    y[i] += rho * (zhat - znew);
                    z[i] = znew;
                }
                if it <= 3 || it % 5 == 0 || it == 10000 {
                    mat_vec(&acm, &v, &mut av, nc, nu);
                    let (mut rp, mut ps) = (0.0_f64, 1.0_f64);
                    for i in 0..nc {
                        let e1 = (av[i] - av[i].clamp(lsc[i], hsc[i])).abs() / scales[i];
                        let e2 = (av[i] - z[i]).abs() / scales[i];
                        let s1 = av[i].abs().max(z[i].abs()) / scales[i];
                        rp = rp.max(e1).max(e2);
                        ps = ps.max(s1);
                    }
                    mat_vec(&hs, &v, &mut hv, nu, nu);
                    mat_t_vec(&acm, &y, &mut aty, nc, nu);
                    let (mut rd, mut ds) = (0.0_f64, 1.0_f64);
                    for i in 0..nu {
                        rd = rd.max((hv[i] + aty[i]).abs());
                        ds = ds.max(hv[i].abs().max(aty[i].abs()));
                    }
                    let (rpn, rdn) = (rp / ps, rd / ds);
                    if rpn <= 1e-8 && rdn <= 1e-8 { break; }
                    if it >= 50 && it % 50 == 0 && adapts < 40 {
                        let ratio = (rpn.max(1e-15) / rdn.max(1e-15)).sqrt();
                        let cand = (rho * ratio).clamp(1e-6, 1e6);
                        if cand > 2.5 * rho || cand < 0.4 * rho {
                            rho = cand;
                            inv_rho = 1.0 / rho;
                            for i in 0..nu { for j in 0..nu { mmat[i * nu + j] = hs[i * nu + j] + (if i == j { 1e-6 } else { 0.0 }) + rho * gram[i * nu + j]; } }
                            lm = chol_factor(&mmat, nu);
                        }
                        adapts += 1;
                    }
                }
            }
            (v, z, y)
        };
        let mut u0 = 0.0_f64;
        for c in 0..n { u0 += ux[c] * x[c]; }
        for j in 0..nu { u0 += uv[j] * v[j]; }
        for k in 0..nh - 1 { vw[k] = v[k + 1]; }
        vw[nh - 1] = 0.0;
        for i in 0..nc {
            let j = smap[i];
            zw[i] = z[j] * (scales[i] / scales[j]);
            yw[i] = y[j] * (scales[j] / scales[i]);
        }
        has_warm = true;
        let mut xn = [0.0; 4];
        for r in 0..4 {
            let mut s = bd[r] * u0;
            for c in 0..4 { s += ad[r * 4 + c] * x[c]; }
            xn[r] = s;
        }
        x = xn;
        h = fold_q(h, u0, 1e5);
        h = fold_vec(h, &x, 1e5);
    }
    h
}

fn cdiv(ar: f64, ai: f64, br: f64, bi: f64) -> (f64, f64) {
    if br.abs() >= bi.abs() {
        let q = bi / br; let d = br + bi * q;
        ((ar + ai * q) / d, (ai - ar * q) / d)
    } else {
        let q = br / bi; let d = bi + br * q;
        ((ar * q + ai) / d, (ai * q - ar) / d)
    }
}

fn run_bode() -> u32 {
    let (n, m, p, s) = (8usize, 3usize, 3usize, 11usize);
    let (mut a, mut b, mut c) = (vec![0.0; 64], vec![0.0; 24], vec![0.0; 24]);
    let d = [0.05,0.0,0.0, 0.0,0.05,0.0, 0.0,0.0,0.05];
    for k in 0..4usize {
        let (r0, r1) = (k * 2, k * 2 + 1);
        let (wn, zeta) = (1.5 + 2.2 * (k as f64), 0.18 + 0.06 * (k as f64));
        a[r0 * 8 + r1] = 1.0; a[r1 * 8 + r0] = -wn * wn; a[r1 * 8 + r1] = -2.0 * zeta * wn;
        if k < 3 { a[r1 * 8 + (k + 1) * 2] = 0.6; }
        b[r1 * 3 + (k % 3)] = 1.0; b[r1 * 3 + ((k + 1) % 3)] = 0.3;
    }
    for i in 0..3usize { c[i * 8 + i * 2] = 1.0; c[i * 8 + i * 2 + 2] = 0.4; }
    let mut h = 0u32;
    for i in 0..10usize {
        let (ad, bd) = c2d_zoh(&a, &b, n, m, 0.01 * ((i + 1) as f64));
        h = fold_vec(h, &ad, 1e6);
        h = fold_vec(h, &bd, 1e6);
    }
    let (lw0, dlw) = (0.1_f64.ln(), (1000.0_f64.ln() - 0.1_f64.ln()) / 999.0);
    let (mut aug, mut xr, mut xi, mut gre, mut gim) = (vec![0.0; 2 * n * s], vec![0.0; n * m], vec![0.0; n * m], vec![0.0; p * m], vec![0.0; p * m]);
    for f in 0..1000usize {
        let w = (lw0 + (f as f64) * dlw).exp();
        aug.fill(0.0);
        for r in 0..n {
            for col in 0..n {
                let idx = 2 * (r * s + col);
                aug[idx] = -a[r * n + col];
                if r == col { aug[idx + 1] = w; }
            }
            for col in 0..m { aug[2 * (r * s + n + col)] = b[r * m + col]; }
        }
        for k in 0..n {
            let (mut piv, mut best) = (k, -1.0_f64);
            for i in k..n {
                let idx = 2 * (i * s + k);
                let mag = aug[idx].hypot(aug[idx + 1]);
                if mag > best { best = mag; piv = i; }
            }
            if piv != k {
                for j in k..s {
                    let (i1, i2) = (2 * (k * s + j), 2 * (piv * s + j));
                    aug.swap(i1, i2); aug.swap(i1 + 1, i2 + 1);
                }
            }
            let (pr, pi) = (aug[2 * (k * s + k)], aug[2 * (k * s + k) + 1]);
            for i in (k + 1)..n {
                let ik = 2 * (i * s + k);
                let (ar, ai) = (aug[ik], aug[ik + 1]);
                if ar == 0.0 && ai == 0.0 { continue; }
                let (qr, qi) = cdiv(ar, ai, pr, pi);
                for j in (k + 1)..s {
                    let (ij, kj) = (2 * (i * s + j), 2 * (k * s + j));
                    let (kr, ki) = (aug[kj], aug[kj + 1]);
                    aug[ij] -= qr * kr - qi * ki;
                    aug[ij + 1] -= qr * ki + qi * kr;
                }
            }
        }
        for i in (0..n).rev() {
            let (dr, di) = (aug[2 * (i * s + i)], aug[2 * (i * s + i) + 1]);
            for col in 0..m {
                let (mut sr, mut si) = (0.0, 0.0);
                for j in (i + 1)..n {
                    let ij = 2 * (i * s + j);
                    let (ar, ai) = (aug[ij], aug[ij + 1]);
                    let (br, bi) = (xr[j * m + col], xi[j * m + col]);
                    sr += ar * br - ai * bi; si += ar * bi + ai * br;
                }
                let rb = 2 * (i * s + n + col);
                let (vr, vi) = cdiv(aug[rb] - sr, aug[rb + 1] - si, dr, di);
                xr[i * m + col] = vr; xi[i * m + col] = vi;
            }
        }
        mat_mul(&c, &xr, &mut gre, p, n, m);
        for i in 0..(p * m) { gre[i] += d[i]; }
        mat_mul(&c, &xi, &mut gim, p, n, m);
        h = fold_vec(h, &gre, 1e6);
        h = fold_vec(h, &gim, 1e6);
    }
    h
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 { std::process::exit(2); }
    let h = match args[1].as_str() {
        "dare" => run_dare(),
        "mpc" => run_mpc(),
        "bode" => run_bode(),
        _ => std::process::exit(2),
    };
    println!("CHECK {}", h);
}
