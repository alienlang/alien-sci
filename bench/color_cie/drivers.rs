// Standalone Rust trial driver. Kernels are emitted above this driver.
fn lane_hash(h: u32, x: f64, scale: f64) -> u32 {
    assert!(x.is_finite() && x.abs() * scale < 2147483647.0);
    let q = (x.abs() * scale + 0.5) as u32;
    (h ^ if x < 0.0 { q.wrapping_neg() } else { q }).wrapping_mul(16777619)
}
fn lab_batch(a: &[f64]) -> Vec<T3> {
    a.chunks_exact(3).map(|v| rgb_lab(v[0], v[1], v[2])).collect()
}
fn main() {
    let data = fs::read(env::args_os().nth(1).unwrap()).unwrap();
    assert_eq!(data.len(), 29_600_000);
    let a: Vec<f64> = data.chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect();
    let (a, rest) = a.split_at(1_500_000);
    let (b, rest) = rest.split_at(1_500_000);
    let (xyz, uv) = rest.split_at(600_000);
    let t0 = Instant::now();
    let p = lab_batch(a);
    let q = lab_batch(b);
    let d: Vec<f64> = p.into_iter().zip(q).map(|(x, y)| de(x, y)).collect();
    let t1 = Instant::now();
    let ctx = context();
    let app: Vec<T3> = xyz.chunks_exact(3).map(|v| xyz_ucs(v[0], v[1], v[2], ctx)).collect();
    let back: Vec<T3> = app.iter().map(|&v| ucs_xyz(v, ctx)).collect();
    let t2 = Instant::now();
    let k: Vec<T2> = uv.chunks_exact(2).map(|v| cct(v[0], v[1])).collect();
    let t3 = Instant::now();
    let h1 = d.into_iter().fold(2166136261, |h, x| lane_hash(h, x, 16384.0));
    let h2 = app.into_iter().flatten().fold(2166136261, |h, x| lane_hash(h, x, 4096.0));
    let h3 = back.into_iter().flatten().fold(2166136261, |h, x| lane_hash(h, x, 1048576.0));
    let h4 = k.into_iter().fold(2166136261, |h, x| {
        assert!((1000.0..=40000.0).contains(&x[0]));
        lane_hash(lane_hash(h, x[0], 128.0), x[1], 1048576.0)
    });
    println!("{} {} {} {h1} {h2} {h3} {h4}", (t1-t0).as_nanos(), (t2-t1).as_nanos(), (t3-t2).as_nanos());
}
