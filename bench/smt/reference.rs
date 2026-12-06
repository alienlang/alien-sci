// Six-language SMT workload reference. See README.md for shared case generation.
fn root(p: &[usize; 400], mut x: usize) -> usize {
    while p[x] != x { x = p[x]; }
    x
}
fn merge(p: &mut [usize; 400], x: usize, y: usize) -> bool {
    let (a, b) = (root(p, x), root(p, y));
    p[b] = a;
    a != b
}
fn euf(k: i32) -> bool {
    let mut p = [0; 400];
    for (i, x) in p.iter_mut().enumerate() { *x = i; }
    merge(&mut p, 0, 1);
    let mut sig = [(0, 0, 0); 132];
    let mut prev = 0;
    for i in 0..66 {
        let x = 4 + 6*i;
        merge(&mut p, x, x+1); merge(&mut p, x, x+2);
        if !(k%2 == 1 && i == 65) { merge(&mut p, x+1, x+3); merge(&mut p, x+2, x+3); }
        sig[2*i] = (x, prev, x+4); sig[2*i+1] = (x+3, prev+1, x+5);
        prev = x+4;
    }
    loop {
        let mut changed = false;
        for (i, &(a, b, v)) in sig.iter().enumerate() {
            for &(c, d, w) in &sig[..i] {
                if root(&p, a) == root(&p, c) && root(&p, b) == root(&p, d) {
                    changed |= merge(&mut p, v, w);
                }
            }
        }
        if !changed { return root(&p, 398) != root(&p, 399); }
    }
}
fn step(s: &mut u32) -> u32 {
    *s = s.wrapping_mul(1664525).wrapping_add(1013904223);
    *s
}
fn pot(i: usize, k: i32) -> i32 { (19*i as i32+k)%11-5 }
fn lra(k: i32) -> bool {
    let mut s = k as u32+1;
    let mut es = [(0, 0, 0); 24];
    for (i, edge) in es.iter_mut().enumerate() {
        *edge = if k%2 == 1 && i >= 22 {
            if i == 22 { (0, 1, 0) } else { (1, 0, -1) }
        } else {
            let u = ((step(&mut s)>>16)%12) as usize;
            let v = (u+1+((step(&mut s)>>16)%11) as usize)%12;
            let c = step(&mut s);
            let extra = ((c>>16)&3) as i32;
            (u, v, 65536*(pot(v,k)-pot(u,k)+extra)-i32::from(extra>0 && (c>>20)&1==1))
        };
    }
    let mut d = [0; 12];
    for _ in 0..12 {
        let mut changed = false;
        for &(u, v, w) in &es {
            if d[u]+w < d[v] { d[v] = d[u]+w; changed = true; }
        }
        if !changed { return true; }
    }
    false
}
fn combined(k: i32) -> bool {
    let (a, c, gap) = (k%7, (5*k)%11, (k/3)%4);
    let (b, d) = (a+2+(k/4)%3, c+1+(k/5)%4);
    [d-b,c-b,d-a].iter().any(|&x| x>0 && x>=gap)
}
fn main() {
    let phase = std::env::args().nth(1).unwrap_or_default();
    let (n, solve): (i32, fn(i32) -> bool) = match phase.as_str() {
        "euf" => (50, euf), "lra" => (100, lra), "combined" => (40, combined),
        _ => std::process::exit(2),
    };
    let mut total = 0;
    let mut h: u32 = 2166136261;
    for i in 0..n {
        let yes = u32::from(solve(i));
        total += yes;
        h = (h^yes).wrapping_mul(16777619);
    }
    println!("{} {} {} {}", phase, n, total, h);
}
