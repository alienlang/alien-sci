mod kernels;
use geographiclib_rs::{Geodesic, InverseGeodesic, PolygonArea, Winding};
use kernels::{ecef_value, utm_value};
use std::{env, fs, time::Instant};

fn load(path: &str, n: usize) -> Vec<f64> {
    let b = fs::read(path).expect("read fixture");
    assert_eq!(b.len(), n * 8);
    b.chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect()
}

fn scan(wgs: &Geodesic, points: &[f64], mode: &str, step: usize) -> f64 {
    let mut total = 0.0;
    for v in points.chunks_exact(step) {
        total += match mode {
            "inverse" => {
                let (s, a, b, m, k1, k2, area, _): (f64, f64, f64, f64, f64, f64, f64, f64) =
                    wgs.inverse(v[0], v[1], v[2], v[3]);
                s + 0.25*m + 0.125*(a+2.0*b) + 3.0*(k1+k2) + 1e-9*area
            }
            "utm" => utm_value(v[0], v[1]),
            _ => ecef_value(v[0], v[1], v[2]),
        }
    }
    total
}

fn quantize(x: f64) -> i64 { assert!(x.is_finite()); (x/16.0) as i64 }

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args[1].as_str();
    let (n, step) = match mode { "inverse" => (50000, 4), "utm" => (250000, 2),
                                  "ecef" => (250000, 3), _ => panic!("invalid mode") };
    let points = load(&args[2], n*step);
    let ring = if mode == "ecef" { load(&args[3], 20000) } else { vec![] };
    let wgs = Geodesic::wgs84();
    let k = 4096*step;
    assert!((scan(&wgs, &points[..k], mode, step)+scan(&wgs, &points[k..2*k], mode, step)).is_finite());
    let t0 = Instant::now();
    let s = scan(&wgs, &points, mode, step);
    let (perimeter, area) = if mode == "ecef" {
        let mut p = PolygonArea::new(&wgs, Winding::CounterClockwise);
        for x in ring.chunks_exact(2) { p.add_point(x[0], x[1]); }
        let (p, a, _) = p.compute(true);
        (p, a)
    } else { (0.0, 0.0) };
    let ns = t0.elapsed().as_nanos();
    let poly = if mode == "ecef" { format!("{}:{}", quantize(area*0.001), quantize(perimeter)) } else { "-".into() };
    println!("RESULT {} {} {}", ns, quantize(s), poly);
}
