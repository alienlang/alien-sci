// Apples-to-apples Rust 2021 baseline for bench/stoch.
// Build: rustc --edition=2021 -C opt-level=3 -C target-cpu=native -D warnings baseline.rs -o rs_arm

use std::env;
use std::sync::Arc;
use std::thread;
use std::time::Instant;

fn quant(x: f64, scale: f64) -> i64 {
    let y = x * scale;
    (if y < 0.0 { y - 0.5 } else { y + 0.5 }) as i64
}

#[inline(always)]
fn sm64_mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

#[derive(Clone, Copy)]
struct Rng {
    s: [u64; 4],
}

impl Rng {
    #[inline(always)]
    fn seed(seed: i64, stream: i64) -> Self {
        const GAMMA: u64 = 0x9E3779B97F4A7C15;
        let m0 = sm64_mix((seed as u64).wrapping_add(GAMMA));
        let mut st = sm64_mix(m0 ^ (stream as u64).wrapping_add(GAMMA));
        let mut s = [0u64; 4];
        for slot in &mut s {
            st = st.wrapping_add(GAMMA);
            *slot = sm64_mix(st);
        }
        if (s[0] | s[1] | s[2] | s[3]) == 0 {
            s[0] = 1;
        }
        Self { s }
    }

    #[inline(always)]
    fn next_u64(&mut self) -> u64 {
        let res = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        res
    }
}

#[inline(always)]
fn u01(w: u64) -> f64 {
    ((w >> 11) as f64) * 1.1102230246251565e-16
}

#[inline(always)]
fn u01_pos(w: u64) -> f64 {
    (((w >> 11) + 1) as f64) * 1.1102230246251565e-16
}

struct ZigTables {
    ki: [u64; 256],
    wi: [f64; 256],
    fi: [f64; 257],
}

impl ZigTables {
    fn new() -> Self {
        const R_CUT: f64 = 3.6541528853610092;
        const V_AREA: f64 = 0.0049286732339746484;
        let mut xs = [0.0f64; 257];
        let mut fi = [0.0f64; 257];
        let fr = (-0.5 * R_CUT * R_CUT).exp();
        xs[0] = V_AREA / fr;
        xs[1] = R_CUT;
        fi[0] = 0.0;
        fi[1] = fr;
        for i in 2..256 {
            let fn_v = fi[i - 1] + V_AREA / xs[i - 1];
            xs[i] = if fn_v >= 1.0 { 0.0 } else { (-2.0 * fn_v.ln()).sqrt() };
            fi[i] = (-0.5 * xs[i] * xs[i]).exp();
        }
        xs[256] = 0.0;
        fi[256] = 1.0;
        let mut ki = [0u64; 256];
        let mut wi = [0.0f64; 256];
        for i in 0..256 {
            let xnext = if i == 0 { R_CUT } else { xs[i + 1] };
            let ratio = (xnext / xs[i]) * 9007199254740992.0;
            ki[i] = if ratio > 0.0 && ratio < 9007199254740992.0 { ratio as u64 } else { 0 };
            wi[i] = xs[i] * 1.1102230246251565e-16;
        }
        Self { ki, wi, fi }
    }

    #[cold]
    fn slow(&self, rng: &mut Rng, mut i: usize, mut neg: u64, mut u53: u64) -> f64 {
        let mut tries = 0;
        loop {
            if i == 0 {
                let mut t = 0;
                loop {
                    let u1 = u01_pos(rng.next_u64());
                    let u2 = u01_pos(rng.next_u64());
                    let tx = -u1.ln() / 3.6541528853610092;
                    let ty = -u2.ln();
                    if 2.0 * ty >= tx * tx || t >= 64 {
                        let mag = 3.6541528853610092 + tx;
                        return if neg != 0 { -mag } else { mag };
                    }
                    t += 1;
                }
            }
            let x = (u53 as f64) * self.wi[i];
            let u = u01(rng.next_u64());
            let y0 = self.fi[i];
            let y1 = self.fi[i + 1];
            if y0 + u * (y1 - y0) < (-0.5 * x * x).exp() || tries >= 64 {
                return if neg != 0 { -x } else { x };
            }
            let w = rng.next_u64();
            u53 = w >> 11;
            i = (w & 255) as usize;
            neg = (w >> 8) & 1;
            if u53 < self.ki[i] {
                let mag = (u53 as f64) * self.wi[i];
                return if neg != 0 { -mag } else { mag };
            }
            tries += 1;
        }
    }

    #[inline(always)]
    fn normal(&self, rng: &mut Rng) -> f64 {
        let w = rng.next_u64();
        let u53 = w >> 11;
        let i = (w & 255) as usize;
        let neg = (w >> 8) & 1;
        if u53 < self.ki[i] {
            let mag = (u53 as f64) * self.wi[i];
            return if neg != 0 { -mag } else { mag };
        }
        self.slow(rng, i, neg, u53)
    }
}

fn sorted_q(s: &[f64], q: f64) -> f64 {
    let n = s.len();
    if n <= 1 {
        return s[0];
    }
    let pos = q * ((n - 1) as f64);
    let lo = pos as usize;
    let hi = if lo + 1 < n { lo + 1 } else { lo };
    let frac = pos - (lo as f64);
    s[lo] + frac * (s[hi] - s[lo])
}

fn sde4d_slice(zt: &ZigTables, l: &[f64; 16], dt: f64, lo: usize, hi: usize) -> Vec<f64> {
    let p1 = [0.05, 0.03, 1.8, 1.2];
    let p2 = [0.0, 0.0, 0.2, -0.1];
    let sig = [0.22, 0.28, 0.45, 0.40];
    let mut out = vec![0.0f64; (hi - lo) * 4];
    for p in lo..hi {
        let mut r = Rng::seed(20261206, p as i64);
        let (mut x0, mut x1, mut x2, mut x3) = (1.0, 1.0, 0.5, -0.5);
        for _ in 0..200 {
            let z0 = zt.normal(&mut r);
            let z1 = zt.normal(&mut r);
            let z2 = zt.normal(&mut r);
            let z3 = zt.normal(&mut r);
            let dw0 = l[0] * z0;
            let dw1 = l[4] * z0 + l[5] * z1;
            let dw2 = (l[8] * z0 + l[9] * z1) + l[10] * z2;
            let dw3 = ((l[12] * z0 + l[13] * z1) + l[14] * z2) + l[15] * z3;
            x0 = (x0 + (p1[0] * x0) * dt) + (sig[0] * x0) * dw0 + (0.5 * (sig[0] * sig[0])) * x0 * (dw0 * dw0 - dt);
            x1 = (x1 + (p1[1] * x1) * dt) + (sig[1] * x1) * dw1 + (0.5 * (sig[1] * sig[1])) * x1 * (dw1 * dw1 - dt);
            x2 = (x2 + (p1[2] * (p2[2] - x2)) * dt) + sig[2] * dw2;
            x3 = (x3 + (p1[3] * (p2[3] - x3)) * dt) + sig[3] * dw3;
        }
        let idx = (p - lo) * 4;
        out[idx] = x0;
        out[idx + 1] = x1;
        out[idx + 2] = x2;
        out[idx + 3] = x3;
    }
    out
}

fn run_sde4d(threads: usize) -> String {
    const N: usize = 32768;
    let dt = 0.005f64;
    let sdt = dt.sqrt();
    let corr = [
        1.0, 0.65, -0.25, 0.15,
        0.65, 1.0, -0.15, 0.35,
        -0.25, -0.15, 1.0, -0.55,
        0.15, 0.35, -0.55, 1.0,
    ];
    let mut chol = [0.0f64; 16];
    for j in 0..4 {
        let mut s = 0.0;
        for k in 0..j {
            s += chol[j * 4 + k] * chol[j * 4 + k];
        }
        chol[j * 4 + j] = (corr[j * 4 + j] - s).sqrt();
        for i in (j + 1)..4 {
            let mut s2 = 0.0;
            for k in 0..j {
                s2 += chol[i * 4 + k] * chol[j * 4 + k];
            }
            chol[i * 4 + j] = (corr[i * 4 + j] - s2) / chol[j * 4 + j];
        }
    }
    let mut ldt = [0.0f64; 16];
    for i in 0..16 {
        ldt[i] = chol[i] * sdt;
    }
    let zt = Arc::new(ZigTables::new());
    let term: Vec<f64> = if threads <= 1 {
        sde4d_slice(&zt, &ldt, dt, 0, N)
    } else {
        let nt = threads.min(64);
        let mut handles = Vec::with_capacity(nt);
        for c in 0..nt {
            let lo = (N * c) / nt;
            let hi = (N * (c + 1)) / nt;
            let zc = Arc::clone(&zt);
            handles.push(thread::spawn(move || sde4d_slice(&zc, &ldt, dt, lo, hi)));
        }
        let mut all = Vec::with_capacity(N * 4);
        for h in handles {
            all.extend_from_slice(&h.join().unwrap());
        }
        all
    };
    let mut parts = Vec::with_capacity(12);
    let mut col = vec![0.0f64; N];
    for d in 0..4 {
        let mut s = 0.0;
        for p in 0..N {
            let v = term[p * 4 + d];
            col[p] = v;
            s += v;
        }
        let mean = s / (N as f64);
        let mut sq = 0.0;
        for &v in &col {
            let e = v - mean;
            sq += e * e;
        }
        let var = sq / ((N - 1) as f64);
        col.sort_by(|a, b| a.total_cmp(b));
        let q50 = sorted_q(&col, 0.5);
        parts.push(quant(mean, 1e6).to_string());
        parts.push(quant(var, 1e6).to_string());
        parts.push(quant(q50, 1e6).to_string());
    }
    parts.join(":")
}

#[inline(always)]
fn gb_less(ta: f64, ra: usize, tb: f64, rb: usize) -> bool {
    ta < tb || (ta == tb && ra < rb)
}

#[inline(always)]
fn gb_swap(hr: &mut [usize], rp: &mut [usize], p1: usize, p2: usize) {
    let r1 = hr[p1];
    let r2 = hr[p2];
    hr[p1] = r2;
    hr[p2] = r1;
    rp[r2] = p1;
    rp[r1] = p2;
}

fn gb_sift_down(hr: &mut [usize], rp: &mut [usize], tau: &[f64], mut pos: usize, m: usize) {
    loop {
        let l = (pos << 1) + 1;
        if l >= m {
            return;
        }
        let r = l + 1;
        let best = if r < m && gb_less(tau[hr[r]], hr[r], tau[hr[l]], hr[l]) { r } else { l };
        if gb_less(tau[hr[best]], hr[best], tau[hr[pos]], hr[pos]) {
            gb_swap(hr, rp, pos, best);
            pos = best;
        } else {
            return;
        }
    }
}

fn gb_sift_up(hr: &mut [usize], rp: &mut [usize], tau: &[f64], mut pos: usize) {
    while pos > 0 {
        let par = (pos - 1) >> 1;
        if gb_less(tau[hr[pos]], hr[pos], tau[hr[par]], hr[par]) {
            gb_swap(hr, rp, pos, par);
            pos = par;
        } else {
            return;
        }
    }
}

fn run_ssa200() -> String {
    const NS: usize = 100;
    const M: usize = 200;
    const MAX_EV: usize = 250000;
    let mut pop = [10i64; NS];
    let mut r_kind = [0u8; M];
    let mut r_s1 = [0usize; M];
    let mut stoich_sp = [0usize; M];
    let mut stoich_dv = [0i64; M];
    let mut rate = [0.0f64; M];
    let mut prop = [0.0f64; M];
    let mut tau = [0.0f64; M];
    let mut dep_off = [0usize; M + 1];
    let mut dep_rxn = Vec::with_capacity(400);
    let mut hr = [0usize; M];
    let mut rp = [0usize; M];

    for s in 0..NS {
        let r0 = 2 * s;
        let r1 = 2 * s + 1;
        r_kind[r0] = if s == 0 { 0 } else { 1 };
        r_s1[r0] = if s == 0 { 0 } else { s - 1 };
        rate[r0] = if s == 0 { 12.0 } else { 1.0 };
        stoich_sp[r0] = s;
        stoich_dv[r0] = 1;
        r_kind[r1] = 1;
        r_s1[r1] = s;
        rate[r1] = 1.0;
        stoich_sp[r1] = s;
        stoich_dv[r1] = -1;
    }
    for j in 0..M {
        dep_off[j] = dep_rxn.len();
        let s = stoich_sp[j];
        let deg_rxn = 2 * s + 1;
        if deg_rxn != j {
            dep_rxn.push(deg_rxn);
        }
        if s + 1 < NS {
            let act_rxn = 2 * (s + 1);
            if act_rxn != j {
                dep_rxn.push(act_rxn);
            }
        }
    }
    dep_off[M] = dep_rxn.len();

    let mut rng = Rng::seed(20261206, 0);
    for r in 0..M {
        let a = if r_kind[r] == 0 {
            rate[r]
        } else if pop[r_s1[r]] > 0 {
            rate[r] * (pop[r_s1[r]] as f64)
        } else {
            0.0
        };
        prop[r] = a;
        tau[r] = if a > 0.0 { -u01_pos(rng.next_u64()).ln() / a } else { f64::INFINITY };
        hr[r] = r;
        rp[r] = r;
    }
    for i in (0..(M >> 1)).rev() {
        gb_sift_down(&mut hr, &mut rp, &tau, i, M);
    }
    let mut t_cur = 0.0f64;
    let mut events = 0usize;
    while events < MAX_EV {
        let mu = hr[0];
        let t_next = tau[mu];
        if !t_next.is_finite() || t_next > 1.0e9 {
            break;
        }
        t_cur = t_next;
        events += 1;
        pop[stoich_sp[mu]] += stoich_dv[mu];
        let anew = if r_kind[mu] == 0 {
            rate[mu]
        } else if pop[r_s1[mu]] > 0 {
            rate[mu] * (pop[r_s1[mu]] as f64)
        } else {
            0.0
        };
        prop[mu] = anew;
        tau[mu] = if anew > 0.0 { t_cur + (-u01_pos(rng.next_u64()).ln() / anew) } else { f64::INFINITY };
        gb_sift_down(&mut hr, &mut rp, &tau, 0, M);
        for &r in &dep_rxn[dep_off[mu]..dep_off[mu + 1]] {
            let aold = prop[r];
            let an = if r_kind[r] == 0 {
                rate[r]
            } else if pop[r_s1[r]] > 0 {
                rate[r] * (pop[r_s1[r]] as f64)
            } else {
                0.0
            };
            if an == aold {
                continue;
            }
            let told = tau[r];
            prop[r] = an;
            let tf = if an <= 0.0 {
                f64::INFINITY
            } else if aold > 0.0 && told.is_finite() {
                let rem = (told - t_cur).max(0.0);
                let tn = t_cur + (aold / an) * rem;
                if tn.is_finite() { tn } else { f64::INFINITY }
            } else {
                t_cur + (-u01_pos(rng.next_u64()).ln() / an)
            };
            tau[r] = tf;
            let pos = rp[r];
            if tf < told {
                gb_sift_up(&mut hr, &mut rp, &tau, pos);
            } else {
                gb_sift_down(&mut hr, &mut rp, &tau, pos, M);
            }
        }
    }
    let sum_pop: i64 = pop.iter().sum();
    format!("{}:{}:{}:{}:{}:{}:{}:{}", events, sum_pop, pop[0], pop[25], pop[50], pop[75], pop[99], quant(t_cur, 1e4))
}

fn oufpt_slice(zt: &ZigTables, lo: usize, hi: usize) -> (Vec<f64>, usize) {
    let theta = 1.5f64;
    let mu = 0.0f64;
    let dt = 0.005f64;
    let sig_sdt = dt.sqrt();
    let bar = 1.0f64;
    let mut fpts = vec![-1.0f64; hi - lo];
    let mut hits = 0usize;
    for p in lo..hi {
        let mut r = Rng::seed(20261206, p as i64);
        let mut x = 0.0f64;
        let mut k = 0usize;
        loop {
            if x >= bar {
                fpts[p - lo] = (k as f64) * dt;
                hits += 1;
                break;
            }
            if k == 400 {
                break;
            }
            let z = zt.normal(&mut r);
            x = (x + (theta * (mu - x)) * dt) + sig_sdt * z;
            k += 1;
        }
    }
    (fpts, hits)
}

fn run_oufpt(threads: usize) -> String {
    const N: usize = 65536;
    let t_max = 400.0 * 0.005;
    let zt = Arc::new(ZigTables::new());
    let (fpts, hits): (Vec<f64>, usize) = if threads <= 1 {
        oufpt_slice(&zt, 0, N)
    } else {
        let nt = threads.min(64);
        let mut handles = Vec::with_capacity(nt);
        for c in 0..nt {
            let lo = (N * c) / nt;
            let hi = (N * (c + 1)) / nt;
            let zc = Arc::clone(&zt);
            handles.push(thread::spawn(move || oufpt_slice(&zc, lo, hi)));
        }
        let mut all = Vec::with_capacity(N);
        let mut tot_hits = 0usize;
        for h in handles {
            let (v, hc) = h.join().unwrap();
            all.extend_from_slice(&v);
            tot_hits += hc;
        }
        (all, tot_hits)
    };
    let mut sum_h = 0.0f64;
    let mut sum_c = 0.0f64;
    let mut hbuf = Vec::with_capacity(hits);
    for &v in &fpts {
        if v >= 0.0 {
            sum_h += v;
            sum_c += v;
            hbuf.push(v);
        } else {
            sum_c += t_max;
        }
    }
    let hprob = (hits as f64) / (N as f64);
    let mfpt = if hits > 0 { sum_h / (hits as f64) } else { 0.0 };
    let mut sq = 0.0f64;
    for &v in &hbuf {
        let e = v - mfpt;
        sq += e * e;
    }
    let vfpt = if hits > 1 { sq / ((hits - 1) as f64) } else { 0.0 };
    let mcens = sum_c / (N as f64);
    let q50 = if hits > 0 {
        hbuf.sort_by(|a, b| a.total_cmp(b));
        sorted_q(&hbuf, 0.5)
    } else {
        t_max
    };
    format!(
        "{}:{}:{}:{}:{}:{}",
        hits,
        quant(hprob, 1e6),
        quant(mfpt, 1e6),
        quant(vfpt, 1e6),
        quant(mcens, 1e6),
        quant(q50, 1e6)
    )
}

fn dispatch(work: &str, threads: usize) -> String {
    match work {
        "sde4d" => run_sde4d(threads),
        "ssa200" => run_ssa200(),
        "oufpt" => run_oufpt(threads),
        _ => panic!("unknown workload: {}", work),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: {} <work> <threads> <reps>", args[0]);
        std::process::exit(1);
    }
    let work = &args[1];
    let threads: usize = args[2].parse().unwrap();
    let reps: usize = args[3].parse().unwrap();
    let chk = dispatch(work, threads);
    let mut best = -1.0f64;
    for _ in 0..reps {
        let t0 = Instant::now();
        let cur = dispatch(work, threads);
        let dt = t0.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(cur, chk, "checksum drift");
        if best < 0.0 || dt < best {
            best = dt;
        }
    }
    println!("{:.3} {}", best, chk);
}
