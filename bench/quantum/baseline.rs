use std::env;
use std::thread;
use std::time::Instant;

const PI: f64 = 3.141592653589793;
const INV_SQRT2: f64 = 0.7071067811865476;

fn q6(x: f64) -> i64 {
    (if x < 0.0 { x * 1.0e6 - 0.5 } else { x * 1.0e6 + 0.5 }) as i64
}

#[inline(always)]
fn prng_step(s: u32) -> u32 { s.wrapping_add(2654435769) }

#[inline(always)]
fn mix32(mut a: u32) -> u32 {
    a = (a ^ (a >> 16)).wrapping_mul(2246822519);
    a = (a ^ (a >> 13)).wrapping_mul(3266489917);
    a ^ (a >> 16)
}

#[derive(Clone, Copy)]
enum GateKind { H, Ry, Rz, Cnot, Cp, Swap }

#[derive(Clone, Copy)]
struct Gate { kind: GateKind, q0: usize, q1: usize, a0: f64 }

fn build_sv_circuit() -> Vec<Gate> {
    let n = 18usize;
    let mut gs = Vec::with_capacity(256);
    for q in 0..n { gs.push(Gate { kind: GateKind::Ry, q0: q, q1: 0, a0: 0.13 * (q + 1) as f64 }); }
    for q in 0..n - 1 { gs.push(Gate { kind: GateKind::Cnot, q0: q, q1: q + 1, a0: 0.0 }); }
    gs.push(Gate { kind: GateKind::Rz, q0: 0, q1: 0, a0: 0.37 });
    for j in (0..n).rev() {
        gs.push(Gate { kind: GateKind::H, q0: j, q1: 0, a0: 0.0 });
        let mut ang = 0.5 * PI;
        for k in (0..j).rev() {
            gs.push(Gate { kind: GateKind::Cp, q0: k, q1: j, a0: ang });
            ang *= 0.5;
        }
    }
    for j in 0..n / 2 { gs.push(Gate { kind: GateKind::Swap, q0: j, q1: n - 1 - j, a0: 0.0 }); }
    for q in 0..n { gs.push(Gate { kind: GateKind::Rz, q0: q, q1: 0, a0: 0.07 * (q + 1) as f64 }); }
    for q in 0..n { gs.push(Gate { kind: GateKind::Cnot, q0: q, q1: (q + 1) % n, a0: 0.0 }); }
    gs
}

fn sv_exec_range(re: &mut [f64], im: &mut [f64], local_n: usize, blk_id: usize, gs: &[Gate]) {
    let dim = re.len();
    for &g in gs {
        match g.kind {
            GateKind::H => {
                let s = 1usize << g.q0;
                let step = s << 1;
                let mut base = 0;
                while base < dim {
                    for i0 in base..base + s {
                        let i1 = i0 + s;
                        let (ar, br, ai, bi) = (re[i0], re[i1], im[i0], im[i1]);
                        re[i0] = (ar + br) * INV_SQRT2; re[i1] = (ar - br) * INV_SQRT2;
                        im[i0] = (ai + bi) * INV_SQRT2; im[i1] = (ai - bi) * INV_SQRT2;
                    }
                    base += step;
                }
            }
            GateKind::Ry => {
                let (c, sn) = ((0.5 * g.a0).cos(), (0.5 * g.a0).sin());
                let s = 1usize << g.q0;
                let step = s << 1;
                let mut base = 0;
                while base < dim {
                    for i0 in base..base + s {
                        let i1 = i0 + s;
                        let (ar, br, ai, bi) = (re[i0], re[i1], im[i0], im[i1]);
                        re[i0] = c * ar - sn * br; re[i1] = sn * ar + c * br;
                        im[i0] = c * ai - sn * bi; im[i1] = sn * ai + c * bi;
                    }
                    base += step;
                }
            }
            GateKind::Rz => {
                let (c, sn) = ((0.5 * g.a0).cos(), (0.5 * g.a0).sin());
                if g.q0 >= local_n {
                    let ss = if ((blk_id >> (g.q0 - local_n)) & 1) != 0 { sn } else { -sn };
                    for i in 0..dim {
                        let (r0, x0) = (re[i], im[i]);
                        re[i] = c * r0 - ss * x0; im[i] = ss * r0 + c * x0;
                    }
                } else {
                    let s = 1usize << g.q0;
                    let step = s << 1;
                    let mut base = 0;
                    while base < dim {
                        for i0 in base..base + s {
                            let i1 = i0 + s;
                            let (r0, x0, r1, x1) = (re[i0], im[i0], re[i1], im[i1]);
                            re[i0] = c * r0 + sn * x0; im[i0] = c * x0 - sn * r0;
                            re[i1] = c * r1 - sn * x1; im[i1] = sn * r1 + c * x1;
                        }
                        base += step;
                    }
                }
            }
            GateKind::Cnot => {
                if g.q0 >= local_n {
                    if ((blk_id >> (g.q0 - local_n)) & 1) != 0 {
                        let s = 1usize << g.q1;
                        let step = s << 1;
                        let mut base = 0;
                        while base < dim {
                            for i0 in base..base + s {
                                re.swap(i0, i0 + s); im.swap(i0, i0 + s);
                            }
                            base += step;
                        }
                    }
                } else {
                    let (hi, lo) = if g.q0 > g.q1 { (g.q0, g.q1) } else { (g.q1, g.q0) };
                    let (shi, slo, st) = (1usize << hi, 1usize << lo, 1usize << g.q1);
                    let off_hi = if g.q0 == hi { shi } else { 0 };
                    let off_lo = if g.q0 == lo { slo } else { 0 };
                    let mut bhi = off_hi;
                    while bhi < dim {
                        let mut blo = bhi + off_lo;
                        while blo < bhi + shi {
                            for i in blo..blo + slo { re.swap(i, i + st); im.swap(i, i + st); }
                            blo += slo << 1;
                        }
                        bhi += shi << 1;
                    }
                }
            }
            GateKind::Swap => {
                let (hi, lo) = if g.q0 > g.q1 { (g.q0, g.q1) } else { (g.q1, g.q0) };
                let (shi, slo) = (1usize << hi, 1usize << lo);
                let delta = shi - slo;
                let mut bhi = 0;
                while bhi < dim {
                    let mut blo = bhi + slo;
                    while blo < bhi + shi {
                        for i in blo..blo + slo { re.swap(i, i + delta); im.swap(i, i + delta); }
                        blo += slo << 1;
                    }
                    bhi += shi << 1;
                }
            }
            GateKind::Cp => {
                let (c, sn) = (g.a0.cos(), g.a0.sin());
                if g.q0 >= local_n && g.q1 >= local_n {
                    if (((blk_id >> (g.q0 - local_n)) & 1) != 0) && (((blk_id >> (g.q1 - local_n)) & 1) != 0) {
                        for i in 0..dim {
                            let (r0, x0) = (re[i], im[i]);
                            re[i] = c * r0 - sn * x0; im[i] = sn * r0 + c * x0;
                        }
                    }
                } else if g.q0 >= local_n || g.q1 >= local_n {
                    let (hiq, loq) = if g.q0 >= local_n { (g.q0, g.q1) } else { (g.q1, g.q0) };
                    if ((blk_id >> (hiq - local_n)) & 1) != 0 {
                        let s = 1usize << loq;
                        let step = s << 1;
                        let mut base = 0;
                        while base < dim {
                            for i in base + s..base + step {
                                let (r0, x0) = (re[i], im[i]);
                                re[i] = c * r0 - sn * x0; im[i] = sn * r0 + c * x0;
                            }
                            base += step;
                        }
                    }
                } else {
                    let (hi, lo) = if g.q0 > g.q1 { (g.q0, g.q1) } else { (g.q1, g.q0) };
                    let (shi, slo) = (1usize << hi, 1usize << lo);
                    let mut bhi = shi;
                    while bhi < dim {
                        let mut blo = bhi + slo;
                        while blo < bhi + shi {
                            for i in blo..blo + slo {
                                let (r0, x0) = (re[i], im[i]);
                                re[i] = c * r0 - sn * x0; im[i] = sn * r0 + c * x0;
                            }
                            blo += slo << 1;
                        }
                        bhi += shi << 1;
                    }
                }
            }
        }
    }
}

fn gate_block_local(g: Gate, local_n: usize) -> bool {
    match g.kind {
        GateKind::Rz | GateKind::Cp => true,
        GateKind::H | GateKind::Ry => g.q0 < local_n,
        GateKind::Cnot => g.q1 < local_n,
        GateKind::Swap => g.q0 < local_n && g.q1 < local_n,
    }
}

fn sv_run_par8(re: &mut [f64], im: &mut [f64], n: usize, gs: &[Gate]) {
    let dim = 1usize << n;
    let local_n = n - 3;
    let blk = dim >> 3;
    let mut bre: Vec<Vec<f64>> = (0..8).map(|b| re[b * blk..(b + 1) * blk].to_vec()).collect();
    let mut bim: Vec<Vec<f64>> = (0..8).map(|b| im[b * blk..(b + 1) * blk].to_vec()).collect();
    let mut tre: Vec<Vec<f64>> = (0..8).map(|_| vec![0.0; blk]).collect();
    let mut tim: Vec<Vec<f64>> = (0..8).map(|_| vec![0.0; blk]).collect();
    let mut gi = 0;
    while gi < gs.len() {
        let mut run_end = gi;
        while run_end < gs.len() && gate_block_local(gs[run_end], local_n) { run_end += 1; }
        if run_end > gi {
            let slice = &gs[gi..run_end];
            thread::scope(|s| {
                for (b, (rb, ib)) in bre.iter_mut().zip(bim.iter_mut()).enumerate() {
                    s.spawn(move || sv_exec_range(rb, ib, local_n, b, slice));
                }
            });
            gi = run_end;
        } else {
            let g = gs[gi];
            let bre_ref: &[Vec<f64>] = &bre;
            let bim_ref: &[Vec<f64>] = &bim;
            thread::scope(|s| {
                for (b, (ore, oim)) in tre.iter_mut().zip(tim.iter_mut()).enumerate() {
                    s.spawn(move || match g.kind {
                        GateKind::H | GateKind::Ry => {
                            let hi_bit = 1usize << (g.q0 - local_n);
                            let hi = (b & hi_bit) != 0;
                            let (b0, b1) = (b & !hi_bit, b | hi_bit);
                            let (r0, x0, r1, x1) = (&bre_ref[b0], &bim_ref[b0], &bre_ref[b1], &bim_ref[b1]);
                            if let GateKind::H = g.kind {
                                if !hi {
                                    for i in 0..blk { ore[i] = (r0[i] + r1[i]) * INV_SQRT2; oim[i] = (x0[i] + x1[i]) * INV_SQRT2; }
                                } else {
                                    for i in 0..blk { ore[i] = (r0[i] - r1[i]) * INV_SQRT2; oim[i] = (x0[i] - x1[i]) * INV_SQRT2; }
                                }
                            } else {
                                let (c, sn) = ((0.5 * g.a0).cos(), (0.5 * g.a0).sin());
                                let (ca, cb) = if hi { (sn, c) } else { (c, -sn) };
                                for i in 0..blk { ore[i] = ca * r0[i] + cb * r1[i]; oim[i] = ca * x0[i] + cb * x1[i]; }
                            }
                        }
                        GateKind::Cnot => {
                            let part = b ^ (1usize << (g.q1 - local_n));
                            if g.q0 >= local_n {
                                let src = if ((b >> (g.q0 - local_n)) & 1) != 0 { part } else { b };
                                ore.copy_from_slice(&bre_ref[src]); oim.copy_from_slice(&bim_ref[src]);
                            } else {
                                let cm = 1usize << g.q0;
                                let (sr, si, pr, pi) = (&bre_ref[b], &bim_ref[b], &bre_ref[part], &bim_ref[part]);
                                for i in 0..blk {
                                    if (i & cm) != 0 { ore[i] = pr[i]; oim[i] = pi[i]; }
                                    else { ore[i] = sr[i]; oim[i] = si[i]; }
                                }
                            }
                        }
                        GateKind::Swap => {
                            if g.q0 >= local_n && g.q1 >= local_n {
                                let (b0, b1) = ((b >> (g.q0 - local_n)) & 1, (b >> (g.q1 - local_n)) & 1);
                                let src = if b0 == b1 { b } else { b ^ (1 << (g.q0 - local_n)) ^ (1 << (g.q1 - local_n)) };
                                ore.copy_from_slice(&bre_ref[src]); oim.copy_from_slice(&bim_ref[src]);
                            } else {
                                let (hiq, loq) = if g.q0 >= local_n { (g.q0, g.q1) } else { (g.q1, g.q0) };
                                let part = b ^ (1usize << (hiq - local_n));
                                let hi_on = ((b >> (hiq - local_n)) & 1) != 0;
                                let lbit = 1usize << loq;
                                let (sr, si, pr, pi) = (&bre_ref[b], &bim_ref[b], &bre_ref[part], &bim_ref[part]);
                                for i in 0..blk {
                                    let lon = (i & lbit) != 0;
                                    if !hi_on && lon { ore[i] = pr[i - lbit]; oim[i] = pi[i - lbit]; }
                                    else if hi_on && !lon { ore[i] = pr[i + lbit]; oim[i] = pi[i + lbit]; }
                                    else { ore[i] = sr[i]; oim[i] = si[i]; }
                                }
                            }
                        }
                        _ => {}
                    });
                }
            });
            std::mem::swap(&mut bre, &mut tre);
            std::mem::swap(&mut bim, &mut tim);
            gi += 1;
        }
    }
    for b in 0..8 {
        re[b * blk..(b + 1) * blk].copy_from_slice(&bre[b]);
        im[b * blk..(b + 1) * blk].copy_from_slice(&bim[b]);
    }
}

fn run_sv_bench(wl: &str, par: bool, reps: usize) {
    let n = 18usize;
    let dim = 1usize << n;
    let gs = build_sv_circuit();
    let mut re = vec![0.0; dim];
    let mut im = vec![0.0; dim];
    re[0] = 1.0;
    if par { sv_run_par8(&mut re, &mut im, n, &gs); } else { sv_exec_range(&mut re, &mut im, n, 0, &gs); }
    let mut ts = Vec::with_capacity(reps);
    let (mut n2, mut sr, mut si, mut plo) = (0.0, 0.0, 0.0, 0.0);
    for rep in 0..reps {
        re.fill(0.0); im.fill(0.0); re[0] = 1.0;
        let t0 = Instant::now();
        if par { sv_run_par8(&mut re, &mut im, n, &gs); } else { sv_exec_range(&mut re, &mut im, n, 0, &gs); }
        ts.push(t0.elapsed().as_nanos() as i64);
        if rep == 0 {
            for i in 0..dim {
                let p = re[i] * re[i] + im[i] * im[i];
                n2 += p;
                sr += re[i] * ((i % 7) as i64 - 3) as f64;
                si += im[i] * ((i % 11) as i64 - 5) as f64;
                if i < 4096 { plo += p; }
            }
        }
    }
    ts.sort();
    println!("RESULT {} {:.6} {}:{}:{}:{}", wl, ts[reps / 2] as f64 / 1.0e6, q6(n2), q6(sr), q6(si), q6(plo));
}

#[inline(always)]
fn prefix_xor64(zw: u64) -> u64 {
    let mut p = zw << 1;
    p ^= p << 1; p ^= p << 2; p ^= p << 4; p ^= p << 8; p ^= p << 16; p ^= p << 32;
    p
}

fn run_stab_once(ops: &[(u8, usize, usize)], n: usize, seed: u32, outs: &mut [u32]) {
    let hw = n / 64;
    let rw = hw * 2;
    let mut xc = vec![0u64; n * rw];
    let mut zc = vec![0u64; n * rw];
    let mut rv = vec![0u64; rw];
    let mut c_xy = Vec::with_capacity(n);
    let mut c_x = Vec::with_capacity(n);
    let mut c_z = Vec::with_capacity(n);
    for q in 0..n {
        xc[q * rw + (q >> 6)] = 1u64 << (q & 63);
        zc[q * rw + hw + (q >> 6)] = 1u64 << (q & 63);
    }
    let mut out_idx = 0usize;
    let mut rng = seed;
    for &(kind, q0, q1) in ops {
        if kind == 0 {
            let b = q0 * rw;
            for w in 0..rw { let (xv, zv) = (xc[b + w], zc[b + w]); rv[w] ^= xv & zv; xc[b + w] = zv; zc[b + w] = xv; }
        } else if kind == 1 {
            let b = q0 * rw;
            for w in 0..rw { let (xv, zv) = (xc[b + w], zc[b + w]); rv[w] ^= xv & zv; zc[b + w] = zv ^ xv; }
        } else if kind == 2 {
            let (ba, bb) = (q0 * rw, q1 * rw);
            for w in 0..rw {
                let (a, b, c, d) = (xc[ba + w], zc[ba + w], xc[bb + w], zc[bb + w]);
                rv[w] ^= a & d & !(c ^ b);
                xc[bb + w] = c ^ a; zc[ba + w] = b ^ d;
            }
        } else {
            let ba = q0 * rw;
            let mut kw: isize = -1;
            let mut pb = 0u32;
            for w in 0..hw {
                let word = xc[ba + hw + w];
                if word != 0 { kw = w as isize; pb = word.trailing_zeros(); break; }
            }
            if kw < 0 {
                let (mut rpar, mut cpar, mut ycnt) = (0u32, 0u32, 0u32);
                for w in 0..hw { rpar ^= (xc[ba + w] & rv[hw + w]).count_ones() & 1; }
                for j in 0..n {
                    let mut zpref = 0u32;
                    let bj = j * rw + hw;
                    for w in 0..hw {
                        let sw = xc[ba + w];
                        if sw == 0 { continue; }
                        let (xw, zw) = (sw & xc[bj + w], sw & zc[bj + w]);
                        ycnt += (xw & zw).count_ones();
                        let xp = xw.count_ones() & 1;
                        let zp = zw.count_ones() & 1;
                        if zpref != 0 { cpar ^= xp; }
                        cpar ^= (prefix_xor64(zw) & xw).count_ones() & 1;
                        zpref ^= zp;
                    }
                }
                outs[out_idx] = (rpar ^ cpar ^ (ycnt >> 1)) & 1;
                out_idx += 1;
            } else {
                let kwu = kw as usize;
                let pbit = 1u64 << pb;
                c_xy.clear(); c_x.clear(); c_z.clear();
                for j in 0..n {
                    let bj = j * rw;
                    let xp = (xc[bj + hw + kwu] >> pb) & 1;
                    let zp = (zc[bj + hw + kwu] >> pb) & 1;
                    if xp != 0 && zp != 0 { c_xy.push(bj); }
                    else if xp != 0 { c_x.push(bj); }
                    else if zp != 0 { c_z.push(bj); }
                }
                let rp = (rv[hw + kwu] >> pb) & 1;
                let rpm = if rp != 0 { !0u64 } else { 0u64 };
                for w in 0..rw {
                    let mut mw = xc[ba + w];
                    if w == kwu || w == hw + kwu { mw &= !pbit; }
                    if mw == 0 { continue; }
                    let (mut lv, mut hv) = (0u64, 0u64);
                    for &bj in &c_xy {
                        let ix = bj + w;
                        let (xi, zi) = (xc[ix], zc[ix]);
                        let (pos, neg) = (!xi & zi, xi & !zi);
                        hv ^= (lv & pos) ^ (!lv & neg);
                        lv ^= pos | neg;
                        xc[ix] = xi ^ mw; zc[ix] = zi ^ mw;
                    }
                    for &bj in &c_x {
                        let ix = bj + w;
                        let (xi, zi) = (xc[ix], zc[ix]);
                        let (pos, neg) = (xi & zi, !xi & zi);
                        hv ^= (lv & pos) ^ (!lv & neg);
                        lv ^= pos | neg;
                        xc[ix] = xi ^ mw;
                    }
                    for &bj in &c_z {
                        let ix = bj + w;
                        let (xi, zi) = (xc[ix], zc[ix]);
                        let (pos, neg) = (xi & !zi, xi & zi);
                        hv ^= (lv & pos) ^ (!lv & neg);
                        lv ^= pos | neg;
                        zc[ix] = zi ^ mw;
                    }
                    rv[w] ^= mw & (hv ^ rpm);
                }
                rng = prng_step(rng);
                let outcome = mix32(rng) & 1;
                rv[kwu] = (rv[kwu] & !pbit) | if rp != 0 { pbit } else { 0 };
                rv[hw + kwu] = (rv[hw + kwu] & !pbit) | if outcome != 0 { pbit } else { 0 };
                for j in 0..n {
                    let bj = j * rw;
                    let (sx, sz) = (xc[bj + hw + kwu] & pbit, zc[bj + hw + kwu] & pbit);
                    xc[bj + kwu] = (xc[bj + kwu] & !pbit) | sx; xc[bj + hw + kwu] &= !pbit;
                    zc[bj + kwu] = (zc[bj + kwu] & !pbit) | sz;
                    zc[bj + hw + kwu] = if j == q0 { zc[bj + hw + kwu] | pbit } else { zc[bj + hw + kwu] & !pbit };
                }
                outs[out_idx] = outcome;
                out_idx += 1;
            }
        }
    }
}

fn run_stab_bench(reps: usize) {
    let (n, ng) = (512usize, 5000usize);
    let mut ops = Vec::with_capacity(ng + n);
    let mut rng = 20261206u32;
    for _ in 0..ng {
        let r1 = prng_step(rng); let m1 = mix32(r1);
        let r2 = prng_step(r1); let m2 = mix32(r2);
        let r3 = prng_step(r2); let m3 = mix32(r3);
        let k = (m1 % 3) as u8;
        let q0 = (m2 as usize) % n;
        let q10 = (m3 as usize) % (n - 1);
        let q1 = if q10 >= q0 { q10 + 1 } else { q10 };
        ops.push((k, q0, q1));
        rng = r3;
    }
    for q in 0..n { ops.push((3, q, 0)); }
    let mut outs = [0u32; 512];
    run_stab_once(&ops, n, 1234567, &mut outs);
    let mut ts = Vec::with_capacity(reps);
    let (mut h, mut ones) = (2166136261u32, 0u32);
    for rep in 0..reps {
        let t0 = Instant::now();
        run_stab_once(&ops, n, 1234567, &mut outs);
        ts.push(t0.elapsed().as_nanos() as i64);
        if rep == 0 {
            for &b in &outs { h = (h ^ b).wrapping_mul(16777619); ones += b; }
        }
    }
    ts.sort();
    println!("RESULT stab_512 {:.6} {}:{}", ts[reps / 2] as f64 / 1.0e6, ones, h);
}

fn dm_apply_1q(re: &mut [f64], im: &mut [f64], d: usize, q: usize,
               u00r: f64, u00i: f64, u01r: f64, u01i: f64,
               u10r: f64, u10i: f64, u11r: f64, u11i: f64) {
    let s = 1usize << q; let step = s << 1;
    let mut base = 0;
    while base < d {
        for j in 0..s {
            let (o0, o1) = ((base + j) * d, (base + j + s) * d);
            for c in 0..d {
                let (i0, i1) = (o0 + c, o1 + c);
                let (r0, x0, r1, x1) = (re[i0], im[i0], re[i1], im[i1]);
                re[i0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1);
                im[i0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1);
                re[i1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1);
                im[i1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1);
            }
        }
        base += step;
    }
    let (u00i, u01i, u10i, u11i) = (-u00i, -u01i, -u10i, -u11i);
    for r in 0..d {
        let rd = r * d;
        let mut base = 0;
        while base < d {
            for j in 0..s {
                let (i0, i1) = (rd + base + j, rd + base + j + s);
                let (r0, x0, r1, x1) = (re[i0], im[i0], re[i1], im[i1]);
                re[i0] = (u00r * r0 - u00i * x0) + (u01r * r1 - u01i * x1);
                im[i0] = (u00r * x0 + u00i * r0) + (u01r * x1 + u01i * r1);
                re[i1] = (u10r * r0 - u10i * x0) + (u11r * r1 - u11i * x1);
                im[i1] = (u10r * x0 + u10i * r0) + (u11r * x1 + u11i * r1);
            }
            base += step;
        }
    }
}

fn dm_apply_cnot(re: &mut [f64], im: &mut [f64], d: usize, ctrl: usize, targ: usize) {
    let (cb, tb) = (1usize << ctrl, 1usize << targ);
    for i in 0..d {
        if (i & cb) != 0 && (i & tb) == 0 {
            let (o0, o1) = (i * d, (i ^ tb) * d);
            for c in 0..d { re.swap(o0 + c, o1 + c); im.swap(o0 + c, o1 + c); }
        }
    }
    for i in 0..d {
        if (i & cb) != 0 && (i & tb) == 0 {
            let j = i ^ tb;
            for r in 0..d { let rd = r * d; re.swap(rd + i, rd + j); im.swap(rd + i, rd + j); }
        }
    }
}

fn dm_apply_depol(re: &mut [f64], im: &mut [f64], d: usize, q: usize, p: f64) {
    let (s, step) = (1usize << q, 2usize << q);
    let (a, b, f) = (1.0 - 0.5 * p, 0.5 * p, 1.0 - p);
    let mut rb = 0;
    while rb < d {
        for rj in 0..s {
            let (r0d, r1d) = ((rb + rj) * d, (rb + rj + s) * d);
            let mut cb = 0;
            while cb < d {
                for cj in 0..s {
                    let (c0, c1) = (cb + cj, cb + cj + s);
                    let (i00, i01, i10, i11) = (r0d + c0, r0d + c1, r1d + c0, r1d + c1);
                    let (r00, r11) = (re[i00], re[i11]);
                    re[i00] = a * r00 + b * r11; re[i11] = b * r00 + a * r11; re[i01] *= f; re[i10] *= f;
                    let (x00, x11) = (im[i00], im[i11]);
                    im[i00] = a * x00 + b * x11; im[i11] = b * x00 + a * x11; im[i01] *= f; im[i10] *= f;
                }
                cb += step;
            }
        }
        rb += step;
    }
}

fn dm_apply_amp_damp(re: &mut [f64], im: &mut [f64], d: usize, q: usize, g: f64) {
    let (s, step) = (1usize << q, 2usize << q);
    let (om, sg) = (1.0 - g, (1.0 - g).sqrt());
    let mut rb = 0;
    while rb < d {
        for rj in 0..s {
            let (r0d, r1d) = ((rb + rj) * d, (rb + rj + s) * d);
            let mut cb = 0;
            while cb < d {
                for cj in 0..s {
                    let (c0, c1) = (cb + cj, cb + cj + s);
                    let (i00, i01, i10, i11) = (r0d + c0, r0d + c1, r1d + c0, r1d + c1);
                    re[i00] += g * re[i11]; re[i11] *= om; re[i01] *= sg; re[i10] *= sg;
                    im[i00] += g * im[i11]; im[i11] *= om; im[i01] *= sg; im[i10] *= sg;
                }
                cb += step;
            }
        }
        rb += step;
    }
}

fn run_dm_once(re: &mut [f64], im: &mut [f64]) {
    re.fill(0.0); im.fill(0.0); re[0] = 1.0;
    for l in 0..30 {
        for q in 0..6 {
            let th = 0.11 * (l + 1) as f64 + 0.17 * q as f64;
            let (c, sn) = ((0.5 * th).cos(), (0.5 * th).sin());
            dm_apply_1q(re, im, 64, q, c, 0.0, -sn, 0.0, sn, 0.0, c, 0.0);
        }
        for q in 0..6 {
            let th = 0.09 * (l + 1) as f64 - 0.13 * q as f64;
            let (c, sn) = ((0.5 * th).cos(), (0.5 * th).sin());
            dm_apply_1q(re, im, 64, q, c, -sn, 0.0, 0.0, 0.0, 0.0, c, sn);
        }
        for q in 0..6 { dm_apply_cnot(re, im, 64, q, (q + 1) % 6); }
        for q in 0..6 { dm_apply_depol(re, im, 64, q, 0.015); }
        for q in 0..6 { dm_apply_amp_damp(re, im, 64, q, 0.010); }
    }
}

fn run_dm_bench(reps: usize) {
    let mut re = vec![0.0; 4096];
    let mut im = vec![0.0; 4096];
    run_dm_once(&mut re, &mut im);
    let mut ts = Vec::with_capacity(reps);
    let (mut tr, mut pur, mut sr, mut si) = (0.0, 0.0, 0.0, 0.0);
    for rep in 0..reps {
        let t0 = Instant::now();
        run_dm_once(&mut re, &mut im);
        ts.push(t0.elapsed().as_nanos() as i64);
        if rep == 0 {
            for i in 0..64 { tr += re[i * 64 + i]; }
            for r in 0..64 {
                for c in 0..64 { pur += re[r * 64 + c] * re[c * 64 + r] - im[r * 64 + c] * im[c * 64 + r]; }
            }
            for i in 0..4096 {
                sr += re[i] * ((i % 7) as i64 - 3) as f64;
                si += im[i] * ((i % 11) as i64 - 5) as f64;
            }
        }
    }
    ts.sort();
    println!("RESULT dm_noisy6 {:.6} {}:{}:{}:{}", ts[reps / 2] as f64 / 1.0e6, q6(tr), q6(pur), q6(sr), q6(si));
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 { std::process::exit(2); }
    let reps: usize = args[2].parse().unwrap_or(1).max(1);
    match args[1].as_str() {
        "sv_qft18" => run_sv_bench("sv_qft18", false, reps),
        "sv_qft18_8c" => run_sv_bench("sv_qft18_8c", true, reps),
        "stab_512" => run_stab_bench(reps),
        "dm_noisy6" => run_dm_bench(reps),
        _ => std::process::exit(2),
    }
}
