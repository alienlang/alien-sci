//! Rust reference arm for the same fixed-sweep and exact transport workloads.
use std::time::Instant;

const S: usize = 256;
const E: usize = 96;
const G: usize = 64;
const Z: usize = G * G;
const K: usize = 4;

type Solution = (Vec<f64>, Option<f64>);

fn mass(v: &[f64]) -> f64 {
    let (mut s, mut e) = (0.0, 0.0);
    for &x in v {
        let y = x - e;
        let t = s + y;
        e = (t - s) - y;
        s = t;
    }
    s
}

fn update(mat: &[f64], w: &[f64], op: &[f64], out: &mut [f64]) {
    for (i, row) in mat.chunks_exact(S).enumerate() {
        let mut peak = f64::NEG_INFINITY;
        for (&a, &b) in op.iter().zip(row) { let d = a - b; if d > peak { peak = d; } }
        let sum = op.iter().zip(row).fold(0.0, |s, (&a, &b)| s + (((a - b) - peak) / 0.05).exp());
        out[i] = 0.05 * w[i].ln() - (peak + 0.05 * sum.ln());
    }
}

fn sinkhorn(a: &[f64], b: &[f64], c: &[f64]) -> Solution {
    let (mut ct, mut p) = (vec![0.0; S*S], vec![0.0; S*S]);
    let (mut f, mut g, mut cols) = ([0.0; S], [0.0; S], [0.0; S]);
    for i in 0..S { for j in 0..S { ct[j*S+i] = c[i*S+j]; } }
    for _ in 0..100 { update(c,a,&g,&mut f); update(&ct,b,&f,&mut g); }
    let (mut cost, mut ent, mut er, mut ec) = (0.0,0.0,0.0,0.0);
    for i in 0..S {
        let mut row = 0.0;
        for j in 0..S {
            let k = i*S+j;
            let z = ((f[i]-c[k])+g[j])/0.05;
            let v = z.exp();
            p[k] = v; row += v; cols[j] += v; cost += v*c[k];
            if v != 0.0 { ent += v*(z-1.0); }
        }
        er += (row-a[i]).abs();
    }
    for j in 0..S { ec += (cols[j]-b[j]).abs(); }
    assert!((cost+0.05*ent).is_finite() && er.is_finite() && ec.is_finite());
    (p, Some(cost))
}

fn emd(a: &[f64], b: &[f64], c: &[f64]) -> Solution {
    let scale = c.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    let normalized;
    let c = if scale > 0.0 && scale != 1.0 {
        normalized = c.iter().map(|&x| x / scale).collect::<Vec<_>>();
        normalized.as_slice()
    } else {
        c
    };
    const V: usize = 2*E;
    const L: usize = V-1;
    let (mut ids, mut flow) = ([0; L], [0.0; L]);
    let (mut i, mut j, mut u, mut v) = (0,0,a[0],b[0]);
    for k in 0..L {
        let x = u.min(v);
        ids[k] = i*E+j; flow[k] = x;
        if k+1 == L { break; }
        if i+1 < E && (j+1 == E || u <= v) { i += 1; u = a[i]; v -= x; }
        else { j += 1; u -= x; v = b[j]; }
    }
    let (mut parent, mut slots, mut depth, mut dual) = ([V; V], [0; V], [0; V], [0.0; V]);
    let (mut next, mut queue, mut path) = ([usize::MAX; 2*L], [0; V], [(0, false); V]);
    let mut bland = false;
    for it in 0..=20000 {
        let mut head = [usize::MAX; V];
        for (k, &h) in ids.iter().enumerate() {
            let (i,j) = (h/E,E+h%E);
            next[2*k] = head[i]; head[i] = 2*k;
            next[2*k+1] = head[j]; head[j] = 2*k+1;
        }
        let (mut front, mut tail) = (0,1);
        while front < tail {
            let v = queue[front]; front += 1;
            let mut arc = head[v];
            while arc != usize::MAX {
                let k = arc/2;
                let h = ids[k];
                let w = if v < E { E+h%E } else { h/E };
                if w != parent[v] {
                    parent[w] = v; slots[w] = k; depth[w] = depth[v]+1; dual[w] = c[h]-dual[v];
                    queue[tail] = w; tail += 1;
                }
                arc = next[arc];
            }
        }
        let mut enter = None;
        let mut best = -2.5e-14;
        'price: for i in 0..E { for j in 0..E {
            let (k,v) = (i*E+j,E+j);
            let rc = c[k]-(dual[i]+dual[v]);
            if rc < best && parent[i] != v && parent[v] != i {
                enter = Some(k); best = rc; if bland { break 'price; }
            }
        } }
        let enter = match enter { Some(v) => v, None => break };
        assert!(it < 20000);
        let (mut i, mut j, mut np, mut leave, mut step) = (enter/E, E+enter%E, 0, L, 0.0);
        while i != j {
            let left = depth[i] >= depth[j];
            let v = if left { i } else { j };
            let (k, minus) = (slots[v], if left { v < E } else { v >= E });
            path[np] = (k, minus); np += 1;
            if minus && (leave == L || flow[k] < step || (flow[k] == step && ids[k] < ids[leave])) {
                leave = k; step = flow[k];
            }
            if left { i = parent[v]; } else { j = parent[v]; }
        }
        for &(k, minus) in &path[..np] { if minus { flow[k] -= step; } else { flow[k] += step; } }
        ids[leave] = enter; flow[leave] = step; bland = step < 1e-16;
    }
    let mut p = vec![0.0; E*E];
    let (mut sums, mut terms, mut du, mut dv) = ([0.0;V], [0.0;L], [0.0;E], [0.0;E]);
    for k in 0..L {
        let h = ids[k]; p[h] = flow[k]; sums[h/E] += flow[k]; sums[E+h%E] += flow[k]; terms[k] = flow[k]*c[h];
    }
    let (mut er, mut ec) = (0.0,0.0);
    for i in 0..E {
        er += (sums[i]-a[i]).abs(); ec += (sums[E+i]-b[i]).abs(); du[i] = a[i]*dual[i]; dv[i] = b[i]*dual[E+i];
        for j in 0..E { assert!(dual[i]+dual[E+j]-c[i*E+j] < 1e-12); }
    }
    let cost = mass(&terms);
    assert!(er < 1e-12 && ec < 1e-12 && (cost-(mass(&du)+mass(&dv))).abs() < 1e-11);
    (p, Some(cost * scale))
}

fn filter(k: &[f64], v: &[f64], tmp: &mut [f64], out: &mut [f64]) {
    for y in 0..G { for x in 0..G {
        let mut s = 0.0;
        for j in 0..G { s += k[j.abs_diff(x)]*v[y*G+j]; }
        tmp[y*G+x] = s;
    } }
    for y in 0..G { for x in 0..G {
        let mut s = 0.0;
        for j in 0..G { s += k[j.abs_diff(y)]*tmp[j*G+x]; }
        out[y*G+x] = s;
    } }
}
fn barycenter(a: &[Vec<f64>]) -> Solution {
    let mut k = [0.0; G];
    for (i,x) in k.iter_mut().enumerate() { *x = (-((i*i) as f64)/48.0).exp(); }
    let (mut v, mut z) = (vec![1.0; K*Z], vec![0.0; K*Z]);
    let (mut tmp, mut u, mut q) = (vec![0.0; Z], vec![0.0; Z], vec![0.0; Z]);
    for it in 0..40 {
        q.fill(0.0);
        for j in 0..K {
            filter(&k,&v[j*Z..(j+1)*Z],&mut tmp,&mut u);
            for i in 0..Z { u[i] = a[j][i]/u[i]; }
            let z = &mut z[j*Z..(j+1)*Z];
            filter(&k,&u,&mut tmp,z);
            for i in 0..Z { q[i] += 0.25*z[i].ln(); }
        }
        for x in &mut q { *x = x.exp(); }
        let s = mass(&q); assert!(s.is_finite() && s > 0.0);
        if it == 39 {
            let inv = 1.0/s;
            for x in &mut q { *x *= inv; }
            assert!((mass(&q)-1.0).abs() < 5e-14);
        } else {
            for j in 0..K { for i in 0..Z { v[j*Z+i] = q[i]/z[j*Z+i]; } }
        }
    }
    (q,None)
}

fn fixture(mode: &str) -> Box<dyn Fn() -> Solution> {
    match mode {
        "sinkhorn" => {
            let a = vec![1.0 / S as f64; S];
            let mut c = vec![0.0; S*S];
            for i in 0..S { for j in 0..S {
                let d = i.abs_diff(j); c[i*S+j] = (d*d + (17*i+13*j)%29) as f64 / 65536.0;
            } }
            Box::new(move || sinkhorn(&a,&a,&c))
        }
        "emd" => {
            let (mut a, mut b, mut c) = (vec![0.0; E], vec![0.0; E], vec![0.0; E*E]);
            for i in 0..E {
                a[i] = (i+1) as f64/4656.0; b[i] = (1+13*(i+83)%E) as f64/4656.0;
                for j in 0..E { c[i*E+j] = j.abs_diff((37*i+13)%E) as f64 + ((11*i+7*j)%31) as f64/256.0; }
            }
            Box::new(move || emd(&a,&b,&c))
        }
        "barycenter" => {
            let a: Vec<_> = [(19,22),(39,25),(27,43),(46,40)].iter().map(|&(cx,cy)| {
                let mut v: Vec<_> = (0..Z).map(|i| {
                    let (x,y) = ((i%G) as i32-cx,(i/G) as i32-cy);
                    (-((x*x+y*y) as f64)/24.0).exp()
                }).collect();
                let inv = 1.0/mass(&v); for x in &mut v { *x *= inv; } v
            }).collect();
            Box::new(move || barycenter(&a))
        }
        _ => panic!("unknown workload"),
    }
}
fn digest((p,cost): Solution) -> u32 {
    p.into_iter().chain(cost).fold(2166136261_u32, |h,x| (h ^ ((x*1e9+0.5) as u64 as u32)).wrapping_mul(16777619))
}
fn main() {
    let solve = fixture(&std::env::args().nth(1).unwrap());
    let want = digest(solve());
    let mut best = u128::MAX;
    for _ in 0..3 {
        let start = Instant::now(); let r = solve(); best = best.min(start.elapsed().as_nanos());
        assert_eq!(digest(r),want);
    }
    println!("CHECK {} {}",want,best);
}
