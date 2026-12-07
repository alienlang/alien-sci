// Apples-to-apples Rust baseline for the 6-language EM & acoustic FDTD benchmark.
use std::env;
use std::time::Instant;

fn ricker(amp: f64, t0: f64, f0: f64, t: f64) -> f64 {
    let u = 3.141592653589793_f64 * f0 * (t - t0);
    let u2 = u * u;
    amp * (1.0 - 2.0 * u2) * (-u2).exp()
}

fn cpml_coeffs(n: usize, pml: usize, d: f64, dt: f64, c_ref: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let kap_max = 1.5_f64;
    let sig_max = 3.2 * kap_max * c_ref / d;
    let alp_max = 0.04 * c_ref / d;
    let pf = pml as f64;
    let mut be = vec![0.0; n];
    let mut ae = vec![0.0; n];
    let mut kei = vec![1.0; n];
    let mut bh = vec![0.0; n];
    let mut ah = vec![0.0; n];
    let mut khi = vec![1.0; n];
    for i in 0..n {
        let xie = if i < pml {
            (pml - i) as f64 / pf
        } else if i >= n - pml {
            (i - (n - 1 - pml)) as f64 / pf
        } else {
            0.0
        };
        if xie > 0.0 {
            let x3 = xie * xie * xie;
            let sig = sig_max * x3;
            let kap = 1.0 + (kap_max - 1.0) * x3;
            let alp = alp_max * (1.0 - xie);
            let b = (-(sig / kap + alp) * dt).exp();
            let den = sig * kap + kap * kap * alp;
            be[i] = b;
            ae[i] = if den > 0.0 { (sig / den) * (b - 1.0) } else { 0.0 };
            kei[i] = 1.0 / kap;
        }
        let xih = if i < n - 1 {
            if i < pml {
                (pf - (i as f64 + 0.5)) / pf
            } else if i >= n - 1 - pml {
                ((i as f64 + 0.5) - (n - 1 - pml) as f64) / pf
            } else {
                0.0
            }
        } else {
            0.0
        };
        if xih > 0.0 {
            let x3 = xih * xih * xih;
            let sig = sig_max * x3;
            let kap = 1.0 + (kap_max - 1.0) * x3;
            let alp = alp_max * (1.0 - xih);
            let b = (-(sig / kap + alp) * dt).exp();
            let den = sig * kap + kap * kap * alp;
            bh[i] = b;
            ah[i] = if den > 0.0 { (sig / den) * (b - 1.0) } else { 0.0 };
            khi[i] = 1.0 / kap;
        }
    }
    (be, ae, kei, bh, ah, khi)
}

fn quant(x: f64, scale: f64) -> i64 {
    (x * scale + if x < 0.0 { -0.5 } else { 0.5 }) as i64
}

fn print_result(ms: f64, v: &[f64]) {
    let mut sq = 0.0_f64;
    let mut w = 0.0_f64;
    for (i, &x) in v.iter().enumerate() {
        sq += x * x;
        w += x * ((1 + (i % 101)) as f64);
    }
    let rms = (sq / (v.len() as f64)).sqrt();
    let wm = w / (v.len() as f64);
    println!("{:.6} {}:{}:{}", ms, quant(rms, 1e7), quant(wm, 1e7), quant(sq, 1e4));
}

fn run_maxwell2d() -> Vec<f64> {
    let (nx, ny, pml, steps) = (256usize, 256usize, 12usize, 300usize);
    let (n, px2) = (nx * ny, 2 * pml);
    let dt = 0.707_f64 / 2.0_f64.sqrt();
    let (inv_dx, inv_dy, c0_dt) = (1.0_f64, 1.0_f64, dt);
    let (chx, chy) = (dt, dt);

    let mut cb = vec![0.0; n];
    for j in 0..ny {
        for i in 0..nx {
            cb[j * nx + i] = c0_dt / if i < 148 { 1.0 } else { 2.25 };
        }
    }
    let mut ez = vec![0.0; n];
    let mut hx = vec![0.0; n];
    let mut hy = vec![0.0; n];
    let mut pez_x = vec![0.0; px2 * ny];
    let mut phy_x = vec![0.0; px2 * ny];
    let mut pez_y = vec![0.0; 2 * pml * nx];
    let mut phx_y = vec![0.0; 2 * pml * nx];
    let (be_x, ae_x, kei_x, bh_x, ah_x, khi_x) = cpml_coeffs(nx, pml, 1.0, dt, 1.0);
    let (be_y, ae_y, kei_y, bh_y, ah_y, khi_y) = cpml_coeffs(ny, pml, 1.0, dt, 1.0);
    let rstart_h = nx - 1 - pml;
    let rstart_e = nx - pml;

    for s in 0..steps {
        for j in 0..ny - 1 {
            if j < pml || j >= ny - 1 - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - 1 - pml)) };
                let (bh, ah) = (bh_y[j], ah_y[j]);
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dez = (ez[row + i + nx] - ez[row + i]) * inv_dy;
                    phx_y[prow + i] = bh * phx_y[prow + i] + ah * dez;
                }
            }
        }
        for k in 0..(ny - 1) * nx {
            hx[k] -= chy * (ez[k + nx] - ez[k]);
        }
        for j in 0..ny - 1 {
            if j < pml || j >= ny - 1 - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - 1 - pml)) };
                let dk = khi_y[j] - 1.0;
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dez = (ez[row + i + nx] - ez[row + i]) * inv_dy;
                    hx[row + i] -= c0_dt * (dk * dez + phx_y[prow + i]);
                }
            }
        }
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 0..pml {
                let dez = (ez[row + q + 1] - ez[row + q]) * inv_dx;
                phy_x[prow + q] = bh_x[q] * phy_x[prow + q] + ah_x[q] * dez;
            }
            for q in 0..pml {
                let i = rstart_h + q;
                let dez = (ez[row + i + 1] - ez[row + i]) * inv_dx;
                phy_x[prow + pml + q] = bh_x[i] * phy_x[prow + pml + q] + ah_x[i] * dez;
            }
        }
        for k in nx..(ny - 1) * nx - 1 {
            hy[k] += chx * (ez[k + 1] - ez[k]);
        }
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 0..pml {
                let dez = (ez[row + q + 1] - ez[row + q]) * inv_dx;
                hy[row + q] += c0_dt * ((khi_x[q] - 1.0) * dez + phy_x[prow + q]);
            }
            for q in 0..pml {
                let i = rstart_h + q;
                let dez = (ez[row + i + 1] - ez[row + i]) * inv_dx;
                hy[row + i] += c0_dt * ((khi_x[i] - 1.0) * dez + phy_x[prow + pml + q]);
            }
        }
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 1..pml {
                let dhy = (hy[row + q] - hy[row + q - 1]) * inv_dx;
                pez_x[prow + q] = be_x[q] * pez_x[prow + q] + ae_x[q] * dhy;
            }
            for q in 0..pml - 1 {
                let i = rstart_e + q;
                let dhy = (hy[row + i] - hy[row + i - 1]) * inv_dx;
                pez_x[prow + pml + q] = be_x[i] * pez_x[prow + pml + q] + ae_x[i] * dhy;
            }
        }
        for j in 1..ny - 1 {
            if j < pml || j >= ny - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - pml)) };
                let (be, ae) = (be_y[j], ae_y[j]);
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dhx = (hx[row + i] - hx[row + i - nx]) * inv_dy;
                    pez_y[prow + i] = be * pez_y[prow + i] + ae * dhx;
                }
            }
        }
        for k in (nx + 1)..((ny - 1) * nx - 1) {
            let dhy = (hy[k] - hy[k - 1]) * inv_dx;
            let dhx = (hx[k] - hx[k - nx]) * inv_dy;
            ez[k] += cb[k] * (dhy - dhx);
        }
        for j in 1..ny - 1 {
            ez[j * nx] = 0.0;
            ez[j * nx + nx - 1] = 0.0;
        }
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 1..pml {
                let dhy = (hy[row + q] - hy[row + q - 1]) * inv_dx;
                ez[row + q] += cb[row + q] * ((kei_x[q] - 1.0) * dhy + pez_x[prow + q]);
            }
            for q in 0..pml - 1 {
                let i = rstart_e + q;
                let dhy = (hy[row + i] - hy[row + i - 1]) * inv_dx;
                ez[row + i] += cb[row + i] * ((kei_x[i] - 1.0) * dhy + pez_x[prow + pml + q]);
            }
        }
        for j in 1..ny - 1 {
            if j < pml || j >= ny - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - pml)) };
                let dk = kei_y[j] - 1.0;
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dhx = (hx[row + i] - hx[row + i - nx]) * inv_dy;
                    ez[row + i] -= cb[row + i] * (dk * dhx + pez_y[prow + i]);
                }
            }
        }
        ez[128 * nx + 96] += ricker(1.0, 20.0, 0.08, ((s + 1) as f64) * dt);
    }
    ez
}

fn run_maxwell3d() -> Vec<f64> {
    let (nx, ny, nz, steps) = (48usize, 48usize, 48usize, 100usize);
    let (nxy, n) = (nx * ny, nx * ny * nz);
    let dt = 0.55_f64 / 3.0_f64.sqrt();
    let (rx, ry, rz) = (dt, dt, dt);
    let mut ie = vec![1.0_f64; n];
    for k in 16..32 {
        for j in 16..32 {
            for i in 28..40 {
                ie[(k * ny + j) * nx + i] = 1.0 / 2.25;
            }
        }
    }
    let mut ex = vec![0.0; n];
    let mut ey = vec![0.0; n];
    let mut ez = vec![0.0; n];
    let mut hx = vec![0.0; n];
    let mut hy = vec![0.0; n];
    let mut hz = vec![0.0; n];

    for s in 0..steps {
        for k in 0..nz - 1 {
            let p0 = k * nxy;
            for idx in p0..(p0 + (ny - 1) * nx) {
                hx[idx] = hx[idx] - ry * (ez[idx + nx] - ez[idx]) + rz * (ey[idx + nxy] - ey[idx]);
            }
            for idx in (p0 + nx)..(p0 + (ny - 1) * nx - 1) {
                hy[idx] = hy[idx] - rz * (ex[idx + nxy] - ex[idx]) + rx * (ez[idx + 1] - ez[idx]);
            }
        }
        for k in 1..nz - 1 {
            let p0 = k * nxy;
            for idx in p0..(p0 + (ny - 1) * nx - 1) {
                hz[idx] = hz[idx] - rx * (ey[idx + 1] - ey[idx]) + ry * (ex[idx + nx] - ex[idx]);
            }
        }
        for k in 1..nz - 1 {
            let p0 = k * nxy;
            for idx in (p0 + nx)..(p0 + (ny - 1) * nx) {
                ex[idx] += ie[idx] * (ry * (hz[idx] - hz[idx - nx]) - rz * (hy[idx] - hy[idx - nxy]));
            }
            for idx in (p0 + 1)..(p0 + (ny - 1) * nx - 1) {
                ey[idx] += ie[idx] * (rz * (hx[idx] - hx[idx - nxy]) - rx * (hz[idx] - hz[idx - 1]));
            }
            for j in 0..ny - 1 {
                ey[p0 + j * nx] = 0.0;
                ey[p0 + j * nx + nx - 1] = 0.0;
            }
        }
        for k in 0..nz - 1 {
            let p0 = k * nxy;
            for idx in (p0 + nx + 1)..(p0 + (ny - 1) * nx - 1) {
                ez[idx] += ie[idx] * (rx * (hy[idx] - hy[idx - 1]) - ry * (hx[idx] - hx[idx - nx]));
            }
            for j in 1..ny - 1 {
                ez[p0 + j * nx] = 0.0;
                ez[p0 + j * nx + nx - 1] = 0.0;
            }
        }
        ez[(24 * ny + 24) * nx + 18] += ricker(1.0, 10.0, 0.1, ((s + 1) as f64) * dt);
    }
    ez
}

fn run_acoustic2d() -> Vec<f64> {
    let (nx, ny, pml, steps) = (256usize, 256usize, 12usize, 300usize);
    let (n, px2) = (nx * ny, 2 * pml);
    let dt = 0.65_f64 / (1.5_f64 * 2.0_f64.sqrt());
    let (inv_dx, inv_dy) = (1.0_f64, 1.0_f64);

    let mut rho = vec![0.0; n];
    let mut kdt = vec![0.0; n];
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            let c = if i < 148 { 1.0 } else { 1.5 };
            let r = if i < 148 { 1.0 } else { 2.0 };
            rho[k] = r;
            kdt[k] = r * c * c * dt;
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            let i1 = if i + 1 < nx { i + 1 } else { i };
            let j1 = if j + 1 < ny { j + 1 } else { j };
            bx[k] = dt / (0.5 * (rho[k] + rho[j * nx + i1]));
            by[k] = dt / (0.5 * (rho[k] + rho[j1 * nx + i]));
        }
    }
    let mut p = vec![0.0; n];
    let mut vx = vec![0.0; n];
    let mut vy = vec![0.0; n];
    let mut pp_x = vec![0.0; px2 * ny];
    let mut pvx_x = vec![0.0; px2 * ny];
    let mut pp_y = vec![0.0; 2 * pml * nx];
    let mut pvy_y = vec![0.0; 2 * pml * nx];
    let (be_x, ae_x, kei_x, bh_x, ah_x, khi_x) = cpml_coeffs(nx, pml, 1.0, dt, 1.5);
    let (be_y, ae_y, kei_y, bh_y, ah_y, khi_y) = cpml_coeffs(ny, pml, 1.0, dt, 1.5);
    let rstart_v = nx - 1 - pml;
    let rstart_p = nx - pml;

    for s in 0..steps {
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 0..pml {
                let dp = (p[row + q + 1] - p[row + q]) * inv_dx;
                pvx_x[prow + q] = bh_x[q] * pvx_x[prow + q] + ah_x[q] * dp;
            }
            for q in 0..pml {
                let i = rstart_v + q;
                let dp = (p[row + i + 1] - p[row + i]) * inv_dx;
                pvx_x[prow + pml + q] = bh_x[i] * pvx_x[prow + pml + q] + ah_x[i] * dp;
            }
        }
        for k in nx..(ny - 1) * nx - 1 {
            vx[k] -= bx[k] * inv_dx * (p[k + 1] - p[k]);
        }
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 0..pml {
                let dp = (p[row + q + 1] - p[row + q]) * inv_dx;
                vx[row + q] -= bx[row + q] * ((khi_x[q] - 1.0) * dp + pvx_x[prow + q]);
            }
            for q in 0..pml {
                let i = rstart_v + q;
                let dp = (p[row + i + 1] - p[row + i]) * inv_dx;
                vx[row + i] -= bx[row + i] * ((khi_x[i] - 1.0) * dp + pvx_x[prow + pml + q]);
            }
        }
        for j in 0..ny - 1 {
            if j < pml || j >= ny - 1 - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - 1 - pml)) };
                let (bh, ah) = (bh_y[j], ah_y[j]);
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dp = (p[row + i + nx] - p[row + i]) * inv_dy;
                    pvy_y[prow + i] = bh * pvy_y[prow + i] + ah * dp;
                }
            }
        }
        for k in 0..(ny - 1) * nx {
            vy[k] -= by[k] * inv_dy * (p[k + nx] - p[k]);
        }
        for j in 0..ny - 1 {
            if j < pml || j >= ny - 1 - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - 1 - pml)) };
                let dk = khi_y[j] - 1.0;
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dp = (p[row + i + nx] - p[row + i]) * inv_dy;
                    vy[row + i] -= by[row + i] * (dk * dp + pvy_y[prow + i]);
                }
            }
        }
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 1..pml {
                let dvx = (vx[row + q] - vx[row + q - 1]) * inv_dx;
                pp_x[prow + q] = be_x[q] * pp_x[prow + q] + ae_x[q] * dvx;
            }
            for q in 0..pml - 1 {
                let i = rstart_p + q;
                let dvx = (vx[row + i] - vx[row + i - 1]) * inv_dx;
                pp_x[prow + pml + q] = be_x[i] * pp_x[prow + pml + q] + ae_x[i] * dvx;
            }
        }
        for j in 1..ny - 1 {
            if j < pml || j >= ny - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - pml)) };
                let (be, ae) = (be_y[j], ae_y[j]);
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dvy = (vy[row + i] - vy[row + i - nx]) * inv_dy;
                    pp_y[prow + i] = be * pp_y[prow + i] + ae * dvy;
                }
            }
        }
        for k in (nx + 1)..((ny - 1) * nx - 1) {
            let dvx = (vx[k] - vx[k - 1]) * inv_dx;
            let dvy = (vy[k] - vy[k - nx]) * inv_dy;
            p[k] -= kdt[k] * (dvx + dvy);
        }
        for j in 1..ny - 1 {
            p[j * nx] = 0.0;
            p[j * nx + nx - 1] = 0.0;
        }
        for j in 1..ny - 1 {
            let (row, prow) = (j * nx, j * px2);
            for q in 1..pml {
                let dvx = (vx[row + q] - vx[row + q - 1]) * inv_dx;
                p[row + q] -= kdt[row + q] * ((kei_x[q] - 1.0) * dvx + pp_x[prow + q]);
            }
            for q in 0..pml - 1 {
                let i = rstart_p + q;
                let dvx = (vx[row + i] - vx[row + i - 1]) * inv_dx;
                p[row + i] -= kdt[row + i] * ((kei_x[i] - 1.0) * dvx + pp_x[prow + pml + q]);
            }
        }
        for j in 1..ny - 1 {
            if j < pml || j >= ny - pml {
                let pr = if j < pml { j } else { pml + (j - (ny - pml)) };
                let dk = kei_y[j] - 1.0;
                let (row, prow) = (j * nx, pr * nx);
                for i in 1..nx - 1 {
                    let dvy = (vy[row + i] - vy[row + i - nx]) * inv_dy;
                    p[row + i] -= kdt[row + i] * (dk * dvy + pp_y[prow + i]);
                }
            }
        }
        p[128 * nx + 96] += ricker(1.0, 20.0, 0.08, ((s + 1) as f64) * dt);
    }
    p
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: baseline <maxwell2d|maxwell3d|acoustic2d>");
        std::process::exit(2);
    }
    match args[1].as_str() {
        "maxwell2d" => {
            let _ = run_maxwell2d();
            let t0 = Instant::now();
            let res = run_maxwell2d();
            print_result(t0.elapsed().as_secs_f64() * 1e3, &res);
        }
        "maxwell3d" => {
            let _ = run_maxwell3d();
            let t0 = Instant::now();
            let res = run_maxwell3d();
            print_result(t0.elapsed().as_secs_f64() * 1e3, &res);
        }
        "acoustic2d" => {
            let _ = run_acoustic2d();
            let t0 = Instant::now();
            let res = run_acoustic2d();
            print_result(t0.elapsed().as_secs_f64() * 1e3, &res);
        }
        other => {
            eprintln!("unknown workload: {}", other);
            std::process::exit(2);
        }
    }
}
