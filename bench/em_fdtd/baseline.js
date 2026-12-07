// Apples-to-apples Node.js (V8 Float64Array) baseline for the 6-language EM & acoustic FDTD benchmark.
'use strict';

function ricker(amp, t0, f0, t) {
  const u = 3.141592653589793 * f0 * (t - t0);
  const u2 = u * u;
  return amp * (1.0 - 2.0 * u2) * Math.exp(-u2);
}

function cpmlCoeffs(n, pml, d, dt, cRef) {
  const kapMax = 1.5;
  const sigMax = 3.2 * kapMax * cRef / d;
  const alpMax = 0.04 * cRef / d;
  const pf = pml;
  const be = new Float64Array(n), ae = new Float64Array(n), kei = new Float64Array(n);
  const bh = new Float64Array(n), ah = new Float64Array(n), khi = new Float64Array(n);
  kei.fill(1.0);
  khi.fill(1.0);
  for (let i = 0; i < n; i++) {
    let xie = 0.0;
    if (i < pml) xie = (pml - i) / pf;
    else if (i >= n - pml) xie = (i - (n - 1 - pml)) / pf;
    if (xie > 0.0) {
      const x3 = xie * xie * xie;
      const sig = sigMax * x3;
      const kap = 1.0 + (kapMax - 1.0) * x3;
      const alp = alpMax * (1.0 - xie);
      const b = Math.exp(-(sig / kap + alp) * dt);
      const den = sig * kap + kap * kap * alp;
      be[i] = b;
      ae[i] = den > 0.0 ? (sig / den) * (b - 1.0) : 0.0;
      kei[i] = 1.0 / kap;
    }
    let xih = 0.0;
    if (i < n - 1) {
      if (i < pml) xih = (pf - (i + 0.5)) / pf;
      else if (i >= n - 1 - pml) xih = ((i + 0.5) - (n - 1 - pml)) / pf;
    }
    if (xih > 0.0) {
      const x3 = xih * xih * xih;
      const sig = sigMax * x3;
      const kap = 1.0 + (kapMax - 1.0) * x3;
      const alp = alpMax * (1.0 - xih);
      const b = Math.exp(-(sig / kap + alp) * dt);
      const den = sig * kap + kap * kap * alp;
      bh[i] = b;
      ah[i] = den > 0.0 ? (sig / den) * (b - 1.0) : 0.0;
      khi[i] = 1.0 / kap;
    }
  }
  return { be, ae, kei, bh, ah, khi };
}

function quant(x, scale) {
  return Math.trunc(x * scale + (x < 0.0 ? -0.5 : 0.5));
}

function printResult(ms, v) {
  let sq = 0.0, w = 0.0;
  const n = v.length;
  for (let i = 0; i < n; i++) {
    const x = v[i];
    sq += x * x;
    w += x * (1 + (i % 101));
  }
  const rms = Math.sqrt(sq / n);
  const wm = w / n;
  console.log(`${ms.toFixed(6)} ${quant(rms, 1e7)}:${quant(wm, 1e7)}:${quant(sq, 1e4)}`);
}

function runMaxwell2D() {
  const nx = 256, ny = 256, pml = 12, steps = 300;
  const n = nx * ny, px2 = 2 * pml;
  const dt = 0.707 / Math.sqrt(2.0);
  const invDx = 1.0, invDy = 1.0, c0Dt = dt, chx = dt, chy = dt;
  const cb = new Float64Array(n);
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) cb[j * nx + i] = i < 148 ? c0Dt : c0Dt / 2.25;
  }
  const ez = new Float64Array(n), hx = new Float64Array(n), hy = new Float64Array(n);
  const pezX = new Float64Array(px2 * ny), phyX = new Float64Array(px2 * ny);
  const pezY = new Float64Array(2 * pml * nx), phxY = new Float64Array(2 * pml * nx);
  const cx = cpmlCoeffs(nx, pml, 1.0, dt, 1.0);
  const cy = cpmlCoeffs(ny, pml, 1.0, dt, 1.0);
  const rstartH = nx - 1 - pml, rstartE = nx - pml;

  for (let s = 0; s < steps; s++) {
    for (let j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        const pr = j < pml ? j : pml + (j - (ny - 1 - pml));
        const bh = cy.bh[j], ah = cy.ah[j], row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dez = (ez[row + i + nx] - ez[row + i]) * invDy;
          phxY[prow + i] = bh * phxY[prow + i] + ah * dez;
        }
      }
    }
    const hEnd = (ny - 1) * nx;
    for (let k = 0; k < hEnd; k++) hx[k] -= chy * (ez[k + nx] - ez[k]);
    for (let j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        const pr = j < pml ? j : pml + (j - (ny - 1 - pml));
        const dk = cy.khi[j] - 1.0, row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dez = (ez[row + i + nx] - ez[row + i]) * invDy;
          hx[row + i] -= c0Dt * (dk * dez + phxY[prow + i]);
        }
      }
    }
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 0; q < pml; q++) {
        const dez = (ez[row + q + 1] - ez[row + q]) * invDx;
        phyX[prow + q] = cx.bh[q] * phyX[prow + q] + cx.ah[q] * dez;
      }
      for (let q = 0; q < pml; q++) {
        const i = rstartH + q;
        const dez = (ez[row + i + 1] - ez[row + i]) * invDx;
        phyX[prow + pml + q] = cx.bh[i] * phyX[prow + pml + q] + cx.ah[i] * dez;
      }
    }
    for (let k = nx; k < hEnd - 1; k++) hy[k] += chx * (ez[k + 1] - ez[k]);
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 0; q < pml; q++) {
        const dez = (ez[row + q + 1] - ez[row + q]) * invDx;
        hy[row + q] += c0Dt * ((cx.khi[q] - 1.0) * dez + phyX[prow + q]);
      }
      for (let q = 0; q < pml; q++) {
        const i = rstartH + q;
        const dez = (ez[row + i + 1] - ez[row + i]) * invDx;
        hy[row + i] += c0Dt * ((cx.khi[i] - 1.0) * dez + phyX[prow + pml + q]);
      }
    }
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 1; q < pml; q++) {
        const dhy = (hy[row + q] - hy[row + q - 1]) * invDx;
        pezX[prow + q] = cx.be[q] * pezX[prow + q] + cx.ae[q] * dhy;
      }
      for (let q = 0; q < pml - 1; q++) {
        const i = rstartE + q;
        const dhy = (hy[row + i] - hy[row + i - 1]) * invDx;
        pezX[prow + pml + q] = cx.be[i] * pezX[prow + pml + q] + cx.ae[i] * dhy;
      }
    }
    for (let j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        const pr = j < pml ? j : pml + (j - (ny - pml));
        const be = cy.be[j], ae = cy.ae[j], row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dhx = (hx[row + i] - hx[row + i - nx]) * invDy;
          pezY[prow + i] = be * pezY[prow + i] + ae * dhx;
        }
      }
    }
    for (let k = nx + 1; k < hEnd - 1; k++) {
      const dhy = (hy[k] - hy[k - 1]) * invDx;
      const dhx = (hx[k] - hx[k - nx]) * invDy;
      ez[k] += cb[k] * (dhy - dhx);
    }
    for (let j = 1; j < ny - 1; j++) { ez[j * nx] = 0.0; ez[j * nx + nx - 1] = 0.0; }
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 1; q < pml; q++) {
        const dhy = (hy[row + q] - hy[row + q - 1]) * invDx;
        ez[row + q] += cb[row + q] * ((cx.kei[q] - 1.0) * dhy + pezX[prow + q]);
      }
      for (let q = 0; q < pml - 1; q++) {
        const i = rstartE + q;
        const dhy = (hy[row + i] - hy[row + i - 1]) * invDx;
        ez[row + i] += cb[row + i] * ((cx.kei[i] - 1.0) * dhy + pezX[prow + pml + q]);
      }
    }
    for (let j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        const pr = j < pml ? j : pml + (j - (ny - pml));
        const dk = cy.kei[j] - 1.0, row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dhx = (hx[row + i] - hx[row + i - nx]) * invDy;
          ez[row + i] -= cb[row + i] * (dk * dhx + pezY[prow + i]);
        }
      }
    }
    ez[128 * nx + 96] += ricker(1.0, 20.0, 0.08, (s + 1) * dt);
  }
  return ez;
}

function runMaxwell3D() {
  const nx = 48, ny = 48, nz = 48, steps = 100;
  const nxy = nx * ny, n = nxy * nz;
  const dt = 0.55 / Math.sqrt(3.0);
  const rx = dt, ry = dt, rz = dt;
  const ie = new Float64Array(n);
  ie.fill(1.0);
  for (let k = 16; k < 32; k++) {
    for (let j = 16; j < 32; j++) {
      for (let i = 28; i < 40; i++) ie[(k * ny + j) * nx + i] = 1.0 / 2.25;
    }
  }
  const ex = new Float64Array(n), ey = new Float64Array(n), ez = new Float64Array(n);
  const hx = new Float64Array(n), hy = new Float64Array(n), hz = new Float64Array(n);
  const span = (ny - 1) * nx;

  for (let s = 0; s < steps; s++) {
    for (let k = 0; k < nz - 1; k++) {
      const p0 = k * nxy;
      for (let idx = p0, end = p0 + span; idx < end; idx++) {
        hx[idx] = hx[idx] - ry * (ez[idx + nx] - ez[idx]) + rz * (ey[idx + nxy] - ey[idx]);
      }
      for (let idx = p0 + nx, end = p0 + span - 1; idx < end; idx++) {
        hy[idx] = hy[idx] - rz * (ex[idx + nxy] - ex[idx]) + rx * (ez[idx + 1] - ez[idx]);
      }
    }
    for (let k = 1; k < nz - 1; k++) {
      const p0 = k * nxy;
      for (let idx = p0, end = p0 + span - 1; idx < end; idx++) {
        hz[idx] = hz[idx] - rx * (ey[idx + 1] - ey[idx]) + ry * (ex[idx + nx] - ex[idx]);
      }
    }
    for (let k = 1; k < nz - 1; k++) {
      const p0 = k * nxy;
      for (let idx = p0 + nx, end = p0 + span; idx < end; idx++) {
        ex[idx] += ie[idx] * (ry * (hz[idx] - hz[idx - nx]) - rz * (hy[idx] - hy[idx - nxy]));
      }
      for (let idx = p0 + 1, end = p0 + span - 1; idx < end; idx++) {
        ey[idx] += ie[idx] * (rz * (hx[idx] - hx[idx - nxy]) - rx * (hz[idx] - hz[idx - 1]));
      }
      for (let j = 0; j < ny - 1; j++) { ey[p0 + j * nx] = 0.0; ey[p0 + j * nx + nx - 1] = 0.0; }
    }
    for (let k = 0; k < nz - 1; k++) {
      const p0 = k * nxy;
      for (let idx = p0 + nx + 1, end = p0 + span - 1; idx < end; idx++) {
        ez[idx] += ie[idx] * (rx * (hy[idx] - hy[idx - 1]) - ry * (hx[idx] - hx[idx - nx]));
      }
      for (let j = 1; j < ny - 1; j++) { ez[p0 + j * nx] = 0.0; ez[p0 + j * nx + nx - 1] = 0.0; }
    }
    ez[(24 * ny + 24) * nx + 18] += ricker(1.0, 10.0, 0.1, (s + 1) * dt);
  }
  return ez;
}

function runAcoustic2D() {
  const nx = 256, ny = 256, pml = 12, steps = 300;
  const n = nx * ny, px2 = 2 * pml;
  const dt = 0.65 / (1.5 * Math.sqrt(2.0));
  const invDx = 1.0, invDy = 1.0;
  const rho = new Float64Array(n), kdt = new Float64Array(n);
  const bx = new Float64Array(n), by = new Float64Array(n);
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      const c = i < 148 ? 1.0 : 1.5, r = i < 148 ? 1.0 : 2.0;
      rho[k] = r; kdt[k] = r * c * c * dt;
    }
  }
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      const i1 = i + 1 < nx ? i + 1 : i, j1 = j + 1 < ny ? j + 1 : j;
      bx[k] = dt / (0.5 * (rho[k] + rho[j * nx + i1]));
      by[k] = dt / (0.5 * (rho[k] + rho[j1 * nx + i]));
    }
  }
  const p = new Float64Array(n), vx = new Float64Array(n), vy = new Float64Array(n);
  const ppX = new Float64Array(px2 * ny), pvxX = new Float64Array(px2 * ny);
  const ppY = new Float64Array(2 * pml * nx), pvyY = new Float64Array(2 * pml * nx);
  const cx = cpmlCoeffs(nx, pml, 1.0, dt, 1.5);
  const cy = cpmlCoeffs(ny, pml, 1.0, dt, 1.5);
  const rstartV = nx - 1 - pml, rstartP = nx - pml, hEnd = (ny - 1) * nx;

  for (let s = 0; s < steps; s++) {
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 0; q < pml; q++) {
        const dp = (p[row + q + 1] - p[row + q]) * invDx;
        pvxX[prow + q] = cx.bh[q] * pvxX[prow + q] + cx.ah[q] * dp;
      }
      for (let q = 0; q < pml; q++) {
        const i = rstartV + q;
        const dp = (p[row + i + 1] - p[row + i]) * invDx;
        pvxX[prow + pml + q] = cx.bh[i] * pvxX[prow + pml + q] + cx.ah[i] * dp;
      }
    }
    for (let k = nx; k < hEnd - 1; k++) vx[k] -= bx[k] * invDx * (p[k + 1] - p[k]);
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 0; q < pml; q++) {
        const dp = (p[row + q + 1] - p[row + q]) * invDx;
        vx[row + q] -= bx[row + q] * ((cx.khi[q] - 1.0) * dp + pvxX[prow + q]);
      }
      for (let q = 0; q < pml; q++) {
        const i = rstartV + q;
        const dp = (p[row + i + 1] - p[row + i]) * invDx;
        vx[row + i] -= bx[row + i] * ((cx.khi[i] - 1.0) * dp + pvxX[prow + pml + q]);
      }
    }
    for (let j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        const pr = j < pml ? j : pml + (j - (ny - 1 - pml));
        const bh = cy.bh[j], ah = cy.ah[j], row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dp = (p[row + i + nx] - p[row + i]) * invDy;
          pvyY[prow + i] = bh * pvyY[prow + i] + ah * dp;
        }
      }
    }
    for (let k = 0; k < hEnd; k++) vy[k] -= by[k] * invDy * (p[k + nx] - p[k]);
    for (let j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        const pr = j < pml ? j : pml + (j - (ny - 1 - pml));
        const dk = cy.khi[j] - 1.0, row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dp = (p[row + i + nx] - p[row + i]) * invDy;
          vy[row + i] -= by[row + i] * (dk * dp + pvyY[prow + i]);
        }
      }
    }
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 1; q < pml; q++) {
        const dvx = (vx[row + q] - vx[row + q - 1]) * invDx;
        ppX[prow + q] = cx.be[q] * ppX[prow + q] + cx.ae[q] * dvx;
      }
      for (let q = 0; q < pml - 1; q++) {
        const i = rstartP + q;
        const dvx = (vx[row + i] - vx[row + i - 1]) * invDx;
        ppX[prow + pml + q] = cx.be[i] * ppX[prow + pml + q] + cx.ae[i] * dvx;
      }
    }
    for (let j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        const pr = j < pml ? j : pml + (j - (ny - pml));
        const be = cy.be[j], ae = cy.ae[j], row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dvy = (vy[row + i] - vy[row + i - nx]) * invDy;
          ppY[prow + i] = be * ppY[prow + i] + ae * dvy;
        }
      }
    }
    for (let k = nx + 1; k < hEnd - 1; k++) {
      const dvx = (vx[k] - vx[k - 1]) * invDx;
      const dvy = (vy[k] - vy[k - nx]) * invDy;
      p[k] -= kdt[k] * (dvx + dvy);
    }
    for (let j = 1; j < ny - 1; j++) { p[j * nx] = 0.0; p[j * nx + nx - 1] = 0.0; }
    for (let j = 1; j < ny - 1; j++) {
      const row = j * nx, prow = j * px2;
      for (let q = 1; q < pml; q++) {
        const dvx = (vx[row + q] - vx[row + q - 1]) * invDx;
        p[row + q] -= kdt[row + q] * ((cx.kei[q] - 1.0) * dvx + ppX[prow + q]);
      }
      for (let q = 0; q < pml - 1; q++) {
        const i = rstartP + q;
        const dvx = (vx[row + i] - vx[row + i - 1]) * invDx;
        p[row + i] -= kdt[row + i] * ((cx.kei[i] - 1.0) * dvx + ppX[prow + pml + q]);
      }
    }
    for (let j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        const pr = j < pml ? j : pml + (j - (ny - pml));
        const dk = cy.kei[j] - 1.0, row = j * nx, prow = pr * nx;
        for (let i = 1; i < nx - 1; i++) {
          const dvy = (vy[row + i] - vy[row + i - nx]) * invDy;
          p[row + i] -= kdt[row + i] * (dk * dvy + ppY[prow + i]);
        }
      }
    }
    p[128 * nx + 96] += ricker(1.0, 20.0, 0.08, (s + 1) * dt);
  }
  return p;
}

const work = process.argv[2];
const fns = { maxwell2d: runMaxwell2D, maxwell3d: runMaxwell3D, acoustic2d: runAcoustic2D };
if (!fns[work]) {
  console.error('usage: node baseline.js <maxwell2d|maxwell3d|acoustic2d>');
  process.exit(2);
}
// Warm V8 TurboFan JIT before timing.
fns[work]();
const t0 = process.hrtime.bigint();
const res = fns[work]();
const ms = Number(process.hrtime.bigint() - t0) * 1e-6;
printResult(ms, res);
