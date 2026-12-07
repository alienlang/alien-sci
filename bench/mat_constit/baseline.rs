use std::time::Instant;

#[inline]
fn mix32(h: u32, q: i64) -> u32 {
    (h ^ (q as u32)).wrapping_mul(16777619)
}

fn hash_vec(v: &[f64], sc: f64, mut h: u32) -> u32 {
    for &val in v {
        let x = val * sc;
        let q = (x + if x < 0.0 { -0.5 } else { 0.5 }) as i64;
        h = mix32(h, q);
    }
    h
}

#[inline]
fn tri_wave(p: usize) -> f64 {
    if p < 10 {
        0.1 * (p as f64)
    } else if p < 30 {
        0.1 * ((20 - p as isize) as f64)
    } else {
        0.1 * ((p as isize - 40) as f64)
    }
}

#[inline]
fn expm1_k(x: f64) -> f64 {
    if x.abs() < 0.02 {
        x * (1.0
            + x * (0.5
                + x * (0.16666666666666666
                    + x * (0.041666666666666664
                        + x * (0.008333333333333333
                            + x * (0.001388888888888889 + x * 0.0001984126984126984))))))
    } else {
        x.exp() - 1.0
    }
}

#[inline]
fn log1p_k(x: f64) -> f64 {
    let u = 1.0 + x;
    if u == 1.0 {
        x
    } else if x.abs() < 0.5 {
        u.ln() - ((u - 1.0) - x) / u
    } else {
        u.ln()
    }
}

#[inline]
fn sym_slot(i: usize, j: usize) -> usize {
    if i == j {
        i
    } else {
        let s = i + j;
        if s == 1 { 3 } else if s == 2 { 5 } else { 4 }
    }
}

fn sym3_eigen(a: &mut [f64; 6], q: &mut [f64; 9]) {
    *q = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    for _ in 0..36 {
        let xy = a[3].abs();
        let yz = a[4].abs();
        let xz = a[5].abs();
        let sc = a[0].abs() + a[1].abs() + a[2].abs() + xy + yz + xz;
        let tol = 1e-16 * sc;
        if xy <= tol && yz <= tol && xz <= tol {
            break;
        }
        let (i, j, k, p) = if yz <= xy && xz <= xy {
            (0, 1, 2, 3)
        } else if xz <= yz {
            (1, 2, 0, 4)
        } else {
            (0, 2, 1, 5)
        };
        let off = a[p];
        let ai = a[i];
        let aj = a[j];
        let dif = 0.5 * (aj - ai);
        let ad = dif.abs();
        let ao = off.abs();
        let m = if ad > ao { ad } else { ao };
        let uu = off / m;
        let dd = dif / m;
        let t0 = if dif == 0.0 {
            1.0
        } else {
            let h = (dd * dd + uu * uu).sqrt();
            uu / (dd + if dd < 0.0 { -h } else { h })
        };
        let cs = 1.0 / (1.0 + t0 * t0).sqrt();
        let sn = t0 * cs;
        let ik = sym_slot(i, k);
        let jk = sym_slot(j, k);
        let aik = a[ik];
        let ajk = a[jk];
        let del = t0 * off;
        a[i] = ai - del;
        a[j] = aj + del;
        a[p] = 0.0;
        a[ik] = cs * aik - sn * ajk;
        a[jk] = sn * aik + cs * ajk;
        for r in 0..3 {
            let u = q[3 * r + i];
            let v = q[3 * r + j];
            q[3 * r + i] = cs * u - sn * v;
            q[3 * r + j] = sn * u + cs * v;
        }
    }
    for &(i, j) in &[(0, 1), (1, 2), (0, 1)] {
        if a[i] < a[j] {
            a.swap(i, j);
            for r in 0..3 {
                q.swap(3 * r + i, 3 * r + j);
            }
        }
    }
}

fn ogden_gab(
    mus: &[f64; 3],
    als: &[f64; 3],
    lama: f64,
    lamb: f64,
    lba: f64,
    sa: f64,
    sb: f64,
    tvma: f64,
) -> f64 {
    let diff = lamb - lama;
    let sc = if lama > lamb { lama } else { lamb };
    if diff.abs() >= 1e-2 * sc {
        return 2.0 * (sa - sb) / (lama - lamb);
    }
    let u = diff / lama;
    let mut s0 = 0.0;
    for p in 0..3 {
        let q = 0.5 * als[p] - 1.0;
        let dd = if u == 0.0 { q } else { expm1_k(q * log1p_k(u)) / u };
        s0 += mus[p] * (als[p] * lba).exp() * dd;
    }
    2.0 * (s0 / (lama * lama) - tvma / (lama * lamb))
}

fn bench_ogden() -> u32 {
    const N: usize = 5000;
    const MUS: [f64; 3] = [0.63, 0.012, -0.01];
    const ALS: [f64; 3] = [1.3, 5.0, -2.0];
    const KP: f64 = 12.0;

    let mut fs = vec![0.0f64; N * 9];
    let mut psis = vec![0.0f64; N];
    let mut pk2s = vec![0.0f64; N * 6];
    let mut caus = vec![0.0f64; N * 6];
    let mut tans = vec![0.0f64; N * 36];

    for g in 0..N {
        let f = &mut fs[g * 9..g * 9 + 9];
        if g % 50 == 0 {
            let lam = 1.25 + 0.001 * ((g % 37) as f64);
            f[0] = lam;
            f[4] = lam;
            f[8] = 0.85;
        } else {
            let u = 0.008 * ((g % 97) as isize - 48) as f64;
            let v = 0.006 * (((g * 13) % 89) as isize - 44) as f64;
            let w = 0.005 * (((g * 29) % 83) as isize - 41) as f64;
            f[0] = 1.0 + u;
            f[1] = 0.4 * v;
            f[2] = -0.3 * w;
            f[3] = -0.25 * v;
            f[4] = 1.0 + 0.3 * w - 0.5 * u;
            f[5] = 0.35 * u;
            f[6] = 0.2 * w;
            f[7] = -0.3 * v;
            f[8] = 1.0 + 0.4 * v - 0.2 * u;
        }
    }

    for g in 0..N {
        let f = &fs[g * 9..g * 9 + 9];
        let (f00, f01, f02) = (f[0], f[1], f[2]);
        let (f10, f11, f12) = (f[3], f[4], f[5]);
        let (f20, f21, f22) = (f[6], f[7], f[8]);
        let j = f00 * (f11 * f22 - f12 * f21)
            + f02 * (f10 * f21 - f11 * f20)
            - f01 * (f10 * f22 - f12 * f20);
        let mut a = [
            f00 * f00 + f10 * f10 + f20 * f20,
            f01 * f01 + f11 * f11 + f21 * f21,
            f02 * f02 + f12 * f12 + f22 * f22,
            f00 * f01 + f10 * f11 + f20 * f21,
            f01 * f02 + f11 * f12 + f21 * f22,
            f00 * f02 + f10 * f12 + f20 * f22,
        ];
        let mut q = [0.0f64; 9];
        sym3_eigen(&mut a, &mut q);
        let (l0, l1, l2) = (a[0], a[1], a[2]);
        let (ln0, ln1, ln2) = (0.5 * l0.ln(), 0.5 * l1.ln(), 0.5 * l2.ln());
        let lnj = ln0 + ln1 + ln2;
        let mean = lnj / 3.0;
        let lb0 = ln0 - mean;
        let lb1 = ln1 - mean;
        let mut psi_iso = 0.0;
        let (mut a0, mut a1, mut a2) = (0.0, 0.0, 0.0);
        let (mut b0, mut b1, mut b2) = (0.0, 0.0, 0.0);
        for p in 0..3 {
            let mu = MUS[p];
            let al = ALS[p];
            let ma = mu * al;
            let e0 = (al * lb0).exp();
            let e1 = (al * lb1).exp();
            let e2 = 1.0 / (e0 * e1);
            psi_iso += (mu / al) * (e0 + e1 + e2 - 3.0);
            a0 += mu * e0;
            a1 += mu * e1;
            a2 += mu * e2;
            b0 += ma * e0;
            b1 += ma * e1;
            b2 += ma * e2;
        }
        let abar = (a0 + a1 + a2) / 3.0;
        let bbar = (b0 + b1 + b2) / 3.0;
        let j2 = j * j;
        let tv = 0.5 * KP * (j2 - 1.0);
        let tvma = tv - abar;
        let (t0, t1, t2) = ((a0 - abar) + tv, (a1 - abar) + tv, (a2 - abar) + tv);
        let (s0, s1, s2) = (t0 / l0, t1 / l1, t2 / l2);
        let kv = bbar / 3.0 + KP * j2;
        let (c00, c11, c22) = (b0 / 3.0 + kv, b1 / 3.0 + kv, b2 / 3.0 + kv);
        let (c01, c12, c02) = (
            kv - (b0 + b1) / 3.0,
            kv - (b1 + b2) / 3.0,
            kv - (b0 + b2) / 3.0,
        );
        let gm = [
            (c00 - 2.0 * t0) / (l0 * l0),
            c01 / (l0 * l1),
            c02 / (l0 * l2),
            c01 / (l1 * l0),
            (c11 - 2.0 * t1) / (l1 * l1),
            c12 / (l1 * l2),
            c02 / (l2 * l0),
            c12 / (l2 * l1),
            (c22 - 2.0 * t2) / (l2 * l2),
        ];
        let mut m = [[0.0f64; 6]; 3];
        for c in 0..3 {
            let (n0, n1, n2) = (q[c], q[3 + c], q[6 + c]);
            m[c] = [n0 * n0, n1 * n1, n2 * n2, n0 * n1, n1 * n2, n0 * n2];
        }
        let mut e = [[0.0f64; 6]; 3];
        for (c, &(ca, cb)) in [(0, 1), (1, 2), (0, 2)].iter().enumerate() {
            let (ax, ay, az) = (q[ca], q[3 + ca], q[6 + ca]);
            let (bx, by, bz) = (q[cb], q[3 + cb], q[6 + cb]);
            e[c] = [
                2.0 * ax * bx,
                2.0 * ay * by,
                2.0 * az * bz,
                ax * by + ay * bx,
                ay * bz + az * by,
                ax * bz + az * bx,
            ];
        }
        let pk = &mut pk2s[g * 6..g * 6 + 6];
        for k in 0..6 {
            pk[k] = s0 * m[0][k] + s1 * m[1][k] + s2 * m[2][k];
        }
        let g01 = ogden_gab(&MUS, &ALS, l0, l1, lb0, s0, s1, tvma);
        let g12 = ogden_gab(&MUS, &ALS, l1, l2, lb1, s1, s2, tvma);
        let g02 = ogden_gab(&MUS, &ALS, l0, l2, lb0, s0, s2, tvma);
        let tn = &mut tans[g * 36..g * 36 + 36];
        for i in 0..6 {
            for r in 0..6 {
                let p0 = gm[0] * m[0][r] + gm[1] * m[1][r] + gm[2] * m[2][r];
                let p1 = gm[3] * m[0][r] + gm[4] * m[1][r] + gm[5] * m[2][r];
                let p2 = gm[6] * m[0][r] + gm[7] * m[1][r] + gm[8] * m[2][r];
                let diag = m[0][i] * p0 + m[1][i] * p1 + m[2][i] * p2;
                let sh = 0.5
                    * (g01 * e[0][i] * e[0][r] + g12 * e[1][i] * e[1][r] + g02 * e[2][i] * e[2][r]);
                tn[i * 6 + r] = diag + sh;
            }
        }
        psis[g] = psi_iso + 0.25 * KP * (j2 - 1.0 - 2.0 * lnj);
        let (s00, s11, s22, s01, s12, s02) = (pk[0], pk[1], pk[2], pk[3], pk[4], pk[5]);
        let (p00, p01, p02) = (
            f00 * s00 + f01 * s01 + f02 * s02,
            f00 * s01 + f01 * s11 + f02 * s12,
            f00 * s02 + f01 * s12 + f02 * s22,
        );
        let (p10, p11, p12) = (
            f10 * s00 + f11 * s01 + f12 * s02,
            f10 * s01 + f11 * s11 + f12 * s12,
            f10 * s02 + f11 * s12 + f12 * s22,
        );
        let (p20, p21, p22) = (
            f20 * s00 + f21 * s01 + f22 * s02,
            f20 * s01 + f21 * s11 + f22 * s12,
            f20 * s02 + f21 * s12 + f22 * s22,
        );
        let ij = 1.0 / j;
        let ca = &mut caus[g * 6..g * 6 + 6];
        ca[0] = ij * (p00 * f00 + p01 * f01 + p02 * f02);
        ca[1] = ij * (p10 * f10 + p11 * f11 + p12 * f12);
        ca[2] = ij * (p20 * f20 + p21 * f21 + p22 * f22);
        ca[3] = ij * (p00 * f10 + p01 * f11 + p02 * f12);
        ca[4] = ij * (p10 * f20 + p11 * f21 + p12 * f22);
        ca[5] = ij * (p00 * f20 + p01 * f21 + p02 * f22);
    }

    let mut h = 2166136261u32;
    h = hash_vec(&psis, 100000.0, h);
    h = hash_vec(&pk2s, 100000.0, h);
    h = hash_vec(&caus, 100000.0, h);
    hash_vec(&tans, 100000.0, h)
}

fn bench_j2() -> u32 {
    const E: f64 = 210000.0;
    const NU: f64 = 0.3;
    const SY0: f64 = 250.0;
    const H: f64 = 1500.0;
    const Q: f64 = 180.0;
    const DEL: f64 = 15.0;
    const CK: f64 = 12000.0;
    const GK: f64 = 60.0;
    const K: f64 = E / (3.0 * (1.0 - 2.0 * NU));
    const G: f64 = E / (2.0 * (1.0 + NU));
    const S15: f64 = 1.224744871391589;
    const S6: f64 = 2.449489742783178;
    const S23: f64 = 0.816496580927726;
    const NG: usize = 50;
    const NT: usize = 200;

    let mut eps = vec![0.0f64; NT * 6];
    let mut sigs = vec![0.0f64; NT * 6];
    let mut tans = vec![0.0f64; NT * 36];
    let mut eqs = vec![0.0f64; NT];
    let mut diss = vec![0.0f64; NT];
    let mut h = 2166136261u32;

    for g in 0..NG {
        let a = 0.004 + 0.00015 * ((g % 25) as f64);
        for t in 0..NT {
            let w1 = tri_wave((t + (g * 7) % 40) % 40);
            let w2 = tri_wave((t + 10 + (g * 11) % 40) % 40);
            let e = &mut eps[t * 6..t * 6 + 6];
            e[0] = a * w1;
            e[1] = a * (-0.35 * w1 + 0.3 * w2);
            e[2] = a * (-0.35 * w1 - 0.3 * w2);
            e[3] = 0.7 * a * w2;
            e[4] = 0.25 * a * w1;
            e[5] = -0.2 * a * w2;
        }
        let mut ep = [0.0f64; 6];
        let mut al = [0.0f64; 6];
        let mut eqp = 0.0f64;
        for t in 0..NT {
            let e = &eps[t * 6..t * 6 + 6];
            let mut et = [0.0f64; 6];
            for k in 0..6 {
                et[k] = e[k] - ep[k];
            }
            let ev = et[0] + et[1] + et[2];
            let em = ev / 3.0;
            let p = K * ev;
            let d0 = et[0] - em;
            let d1 = et[1] - em;
            let d2 = -(d0 + d1);
            let st = [2.0 * G * d0, 2.0 * G * d1, 2.0 * G * d2, G * et[3], G * et[4], G * et[5]];
            let ss = st[0] * st[0] + st[1] * st[1] + st[2] * st[2] + 2.0 * (st[3] * st[3] + st[4] * st[4] + st[5] * st[5]);
            let sa = st[0] * al[0] + st[1] * al[1] + st[2] * al[2] + 2.0 * (st[3] * al[3] + st[4] * al[4] + st[5] * al[5]);
            let aa = al[0] * al[0] + al[1] * al[1] + al[2] * al[2] + 2.0 * (al[3] * al[3] + al[4] * al[4] + al[5] * al[5]);
            let et2 = ss + aa - 2.0 * sa;
            let qtr = (1.5 * if et2 > 0.0 { et2 } else { 0.0 }).sqrt();
            let om0 = -expm1_k(-DEL * eqp);
            let sy_cur = SY0 + H * eqp + Q * om0;
            let syp0 = H + Q * DEL * (1.0 - om0);
            let ftr = qtr - sy_cur;
            let sg = &mut sigs[t * 6..t * 6 + 6];
            let tn = &mut tans[t * 36..t * 36 + 36];
            if ftr <= 0.0 {
                sg[0] = p + st[0];
                sg[1] = p + st[1];
                sg[2] = p + st[2];
                sg[3] = st[3];
                sg[4] = st[4];
                sg[5] = st[5];
                tn.fill(0.0);
                let diag = K + (4.0 / 3.0) * G;
                let off = K - (2.0 / 3.0) * G;
                tn[0] = diag; tn[1] = off; tn[2] = off;
                tn[6] = off; tn[7] = diag; tn[8] = off;
                tn[12] = off; tn[13] = off; tn[14] = diag;
                tn[21] = G; tn[28] = G; tn[35] = G;
                eqs[t] = eqp;
                diss[t] = 0.0;
            } else {
                let sc = if qtr > SY0 { qtr } else { SY0 };
                let tol = 1e-15 * sc;
                let mut lo = 0.0;
                let mut hi = S15 * (ss.sqrt() + aa.sqrt()) / (3.0 * G);
                let mut dg = ftr / (3.0 * G + CK + syp0);
                if !(dg > lo && dg < hi) {
                    dg = 0.5 * hi;
                }
                for _ in 0..64 {
                    let th = 1.0 / (1.0 + GK * dg);
                    let th2 = th * th;
                    let xi2 = ss + th2 * aa - 2.0 * th * sa;
                    let xi = if xi2 > 0.0 { xi2.sqrt() } else { 0.0 };
                    let ep1 = eqp + dg;
                    let om = -expm1_k(-DEL * ep1);
                    let sy = SY0 + H * ep1 + Q * om;
                    let syp = H + Q * DEL * (1.0 - om);
                    let res = S15 * xi - (3.0 * G + CK * th) * dg - sy;
                    if res.abs() <= tol || (hi - lo) <= 1e-15 * (1.0 + dg) {
                        break;
                    }
                    if res > 0.0 { lo = dg; } else { hi = dg; }
                    let xia = sa - th * aa;
                    let dxi = if xi > 0.0 { S15 * GK * th2 * xia / xi } else { 0.0 };
                    let dres = dxi - (3.0 * G + CK * th2 + syp);
                    let cand = if dres < -1e-30 { dg - res / dres } else { 0.5 * (lo + hi) };
                    dg = if cand > lo && cand < hi { cand } else { 0.5 * (lo + hi) };
                }
                let th = 1.0 / (1.0 + GK * dg);
                let th2 = th * th;
                let x = [
                    st[0] - th * al[0],
                    st[1] - th * al[1],
                    -(st[0] - th * al[0] + st[1] - th * al[1]),
                    st[3] - th * al[3],
                    st[4] - th * al[4],
                    st[5] - th * al[5],
                ];
                let xi = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] + 2.0 * (x[3] * x[3] + x[4] * x[4] + x[5] * x[5])).sqrt();
                let ixi = 1.0 / xi;
                let n = [x[0] * ixi, x[1] * ixi, x[2] * ixi, x[3] * ixi, x[4] * ixi, x[5] * ixi];
                let na = n[0] * al[0] + n[1] * al[1] + n[2] * al[2] + 2.0 * (n[3] * al[3] + n[4] * al[4] + n[5] * al[5]);
                let ap = [
                    al[0] - na * n[0], al[1] - na * n[1], al[2] - na * n[2],
                    al[3] - na * n[3], al[4] - na * n[4], al[5] - na * n[5],
                ];
                let ep1 = eqp + dg;
                let om1 = -expm1_k(-DEL * ep1);
                let sy1 = SY0 + H * ep1 + Q * om1;
                let syp1 = H + Q * DEL * (1.0 - om1);
                let den = 3.0 * G + CK * th2 + syp1 - S15 * GK * th2 * na;
                let fac = S6 * G * dg / xi;
                let b1 = 2.0 * G * (1.0 - fac);
                let b2 = 2.0 * G * (fac - 3.0 * G / den);
                let b3 = -6.0 * G * G * dg * GK * th2 / (xi * den);
                for i in 0..6 {
                    for j in 0..6 {
                        let base = if i < 3 && j < 3 {
                            K + b1 * if i == j { 0.6666666666666666 } else { -0.3333333333333333 }
                        } else if i == j {
                            0.5 * b1
                        } else {
                            0.0
                        };
                        tn[i * 6 + j] = base + b2 * n[i] * n[j] + b3 * ap[i] * n[j];
                    }
                }
                let c15 = S15 * dg;
                let c6 = S6 * dg;
                ep[0] += c15 * n[0]; ep[1] += c15 * n[1]; ep[2] = -(ep[0] + ep[1]);
                ep[3] += c6 * n[3]; ep[4] += c6 * n[4]; ep[5] += c6 * n[5];
                let ckd = S23 * CK * dg;
                al[0] = th * (al[0] + ckd * n[0]); al[1] = th * (al[1] + ckd * n[1]); al[2] = -(al[0] + al[1]);
                al[3] = th * (al[3] + ckd * n[3]); al[4] = th * (al[4] + ckd * n[4]); al[5] = th * (al[5] + ckd * n[5]);
                eqp = ep1;
                let ds = S6 * G * dg;
                sg[0] = p + st[0] - ds * n[0]; sg[1] = p + st[1] - ds * n[1]; sg[2] = p + st[2] - ds * n[2];
                sg[3] = st[3] - ds * n[3]; sg[4] = st[4] - ds * n[4]; sg[5] = st[5] - ds * n[5];
                let aln2 = al[0] * al[0] + al[1] * al[1] + al[2] * al[2] + 2.0 * (al[3] * al[3] + al[4] * al[4] + al[5] * al[5]);
                eqs[t] = eqp;
                diss[t] = dg * (sy1 + 1.5 * GK * aln2 / CK);
            }
        }
        h = hash_vec(&sigs, 1000.0, h);
        h = hash_vec(&tans, 10.0, h);
        h = hash_vec(&eqs, 10000000.0, h);
        h = hash_vec(&diss, 1000.0, h);
    }
    h
}

#[inline]
fn diss_cbb(x: f64, e1: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else if x < 0.05 {
        x * (0.3333333333333333
            + x * (-0.25
                + x * (0.11666666666666667
                    + x * (-0.041666666666666664
                        + x * (0.012301587301587301
                            + x * (-0.003125
                                + x * (0.0006999559082892416
                                    + x * -0.00014054232804232805)))))))
    } else {
        (x - e1 - 0.5 * e1 * e1) / (x * x)
    }
}

fn bench_visco() -> u32 {
    const G0: f64 = 1000.0;
    const K0: f64 = 2500.0;
    const GI: f64 = 0.27;
    const WS: [f64; 6] = [0.18, 0.16, 0.14, 0.11, 0.08, 0.06];
    const TS: [f64; 6] = [0.005, 0.02, 0.08, 0.35, 1.5, 6.0];
    const NG: usize = 100;
    const NT: usize = 500;

    let mut eps = vec![0.0f64; NT * 6];
    let mut dts = vec![0.0f64; NT];
    let mut sigs = vec![0.0f64; NT * 6];
    let mut tans = vec![0.0f64; NT * 36];
    let mut diss = vec![0.0f64; NT];
    let mut h = 2166136261u32;

    for g in 0..NG {
        let a = 0.005 + 0.0002 * ((g % 20) as f64);
        for t in 0..NT {
            let w1 = tri_wave((t + (g * 5) % 40) % 40);
            let w2 = tri_wave((t + 13 + (g * 9) % 40) % 40);
            let e = &mut eps[t * 6..t * 6 + 6];
            e[0] = a * w1;
            e[1] = -0.4 * a * w1;
            e[2] = 0.25 * a * w2;
            e[3] = 0.8 * a * w2;
            e[4] = -0.35 * a * w1;
            e[5] = 0.45 * a * w2;
            dts[t] = 0.004 + 0.001 * (((t + g) % 7) as f64);
        }
        let mut s0_prev = [0.0f64; 6];
        let mut hb = [[0.0f64; 6]; 6];
        tans.fill(0.0);
        for t in 0..NT {
            let e = &eps[t * 6..t * 6 + 6];
            let dt = dts[t];
            let ev = e[0] + e[1] + e[2];
            let em = ev / 3.0;
            let p = K0 * ev;
            let d0 = e[0] - em;
            let d1 = e[1] - em;
            let d2 = -(d0 + d1);
            let ns = [2.0 * G0 * d0, 2.0 * G0 * d1, 2.0 * G0 * d2, G0 * e[3], G0 * e[4], G0 * e[5]];
            let mut ds = [0.0f64; 6];
            for k in 0..6 {
                ds[k] = ns[k] - s0_prev[k];
                s0_prev[k] = ns[k];
            }
            let mut sg = [
                p + GI * ns[0], p + GI * ns[1], p + GI * ns[2],
                GI * ns[3], GI * ns[4], GI * ns[5],
            ];
            let mut geff = G0 * GI;
            let mut dstep = 0.0;
            let dsd = ds[0] * ds[0] + ds[1] * ds[1] + ds[2] * ds[2] + 2.0 * (ds[3] * ds[3] + ds[4] * ds[4] + ds[5] * ds[5]);
            for m in 0..6 {
                let gm = WS[m];
                let x = dt / TS[m];
                let e1 = -expm1_k(-x);
                let al = 1.0 - e1;
                let bt = e1 / x;
                let gb = gm * bt;
                let hm = &mut hb[m];
                let (h0, h1, h2, h3, h4, h5) = (hm[0], hm[1], hm[2], hm[3], hm[4], hm[5]);
                let aa = h0 * h0 + h1 * h1 + h2 * h2 + 2.0 * (h3 * h3 + h4 * h4 + h5 * h5);
                let ab = gm * (h0 * ds[0] + h1 * ds[1] + h2 * ds[2] + 2.0 * (h3 * ds[3] + h4 * ds[4] + h5 * ds[5]));
                let bb = gm * gm * dsd;
                let caa = 0.5 * e1 * (2.0 - e1);
                let cab = (e1 * e1) / (2.0 * x);
                let cbb = diss_cbb(x, e1);
                let dm = (caa * aa + 2.0 * cab * ab + cbb * bb) / (2.0 * G0 * gm);
                if dm > 0.0 {
                    dstep += dm;
                }
                hm[0] = al * h0 + gb * ds[0];
                hm[1] = al * h1 + gb * ds[1];
                hm[2] = -(hm[0] + hm[1]);
                hm[3] = al * h3 + gb * ds[3];
                hm[4] = al * h4 + gb * ds[4];
                hm[5] = al * h5 + gb * ds[5];
                for k in 0..6 {
                    sg[k] += hm[k];
                }
                geff += G0 * gb;
            }
            sigs[t * 6..t * 6 + 6].copy_from_slice(&sg);
            let tn = &mut tans[t * 36..t * 36 + 36];
            let diag = K0 + 1.3333333333333333 * geff;
            let off = K0 - 0.6666666666666666 * geff;
            tn[0] = diag; tn[1] = off; tn[2] = off;
            tn[6] = off; tn[7] = diag; tn[8] = off;
            tn[12] = off; tn[13] = off; tn[14] = diag;
            tn[21] = geff; tn[28] = geff; tn[35] = geff;
            diss[t] = dstep;
        }
        h = hash_vec(&sigs, 10000.0, h);
        h = hash_vec(&tans, 100.0, h);
        h = hash_vec(&diss, 100000.0, h);
    }
    h
}

fn main() {
    let warm = bench_ogden() ^ bench_j2() ^ bench_visco();
    std::hint::black_box(warm);
    let t0 = Instant::now();
    let h1 = bench_ogden();
    let d1 = t0.elapsed().as_nanos();
    let t1 = Instant::now();
    let h2 = bench_j2();
    let d2 = t1.elapsed().as_nanos();
    let t2 = Instant::now();
    let h3 = bench_visco();
    let d3 = t2.elapsed().as_nanos();
    println!("{} {} {} {} {} {}", d1, d2, d3, h1, h2, h3);
}
