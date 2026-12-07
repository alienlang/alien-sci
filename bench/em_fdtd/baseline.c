/* Apples-to-apples C11 baseline for the 6-language EM & acoustic FDTD benchmark. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_ms(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1e3 + (double)ts.tv_nsec * 1e-6;
}

static double ricker(double amp, double t0, double f0, double t) {
  double u = 3.141592653589793 * f0 * (t - t0);
  double u2 = u * u;
  return amp * (1.0 - 2.0 * u2) * exp(-u2);
}

static void cpml_coeffs(int n, int pml, double d, double dt, double c_ref,
                        double *be, double *ae, double *kei,
                        double *bh, double *ah, double *khi) {
  double kap_max = 1.5;
  double sig_max = 3.2 * kap_max * c_ref / d;
  double alp_max = 0.04 * c_ref / d;
  double pf = (double)pml;
  for (int i = 0; i < n; i++) {
    be[i] = ae[i] = bh[i] = ah[i] = 0.0;
    kei[i] = khi[i] = 1.0;
    double xie = 0.0;
    if (i < pml) xie = (double)(pml - i) / pf;
    else if (i >= n - pml) xie = (double)(i - (n - 1 - pml)) / pf;
    if (xie > 0.0) {
      double x3 = xie * xie * xie;
      double sig = sig_max * x3;
      double kap = 1.0 + (kap_max - 1.0) * x3;
      double alp = alp_max * (1.0 - xie);
      double b = exp(-(sig / kap + alp) * dt);
      double den = sig * kap + kap * kap * alp;
      be[i] = b;
      ae[i] = den > 0.0 ? (sig / den) * (b - 1.0) : 0.0;
      kei[i] = 1.0 / kap;
    }
    double xih = 0.0;
    if (i < n - 1) {
      if (i < pml) xih = (pf - ((double)i + 0.5)) / pf;
      else if (i >= n - 1 - pml) xih = (((double)i + 0.5) - (double)(n - 1 - pml)) / pf;
    }
    if (xih > 0.0) {
      double x3 = xih * xih * xih;
      double sig = sig_max * x3;
      double kap = 1.0 + (kap_max - 1.0) * x3;
      double alp = alp_max * (1.0 - xih);
      double b = exp(-(sig / kap + alp) * dt);
      double den = sig * kap + kap * kap * alp;
      bh[i] = b;
      ah[i] = den > 0.0 ? (sig / den) * (b - 1.0) : 0.0;
      khi[i] = 1.0 / kap;
    }
  }
}

static long long quant_ll(double x, double scale) {
  return (long long)(x * scale + (x < 0.0 ? -0.5 : 0.5));
}

static void print_result(double ms, const double *v, int n) {
  double sq = 0.0, w = 0.0;
  for (int i = 0; i < n; i++) {
    double x = v[i];
    sq += x * x;
    w += x * (double)(1 + (i % 101));
  }
  double rms = sqrt(sq / (double)n);
  double wm = w / (double)n;
  printf("%.6f %lld:%lld:%lld\n", ms,
         quant_ll(rms, 1e7), quant_ll(wm, 1e7), quant_ll(sq, 1e4));
}

static double *run_maxwell2d(int *out_n) {
  const int nx = 256, ny = 256, pml = 12, steps = 300;
  const int n = nx * ny, px2 = 2 * pml;
  const double dx = 1.0, dy = 1.0, c0 = 1.0;
  const double dt = 0.707 / sqrt(2.0);
  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, c0_dt = c0 * dt;
  const double chx = c0_dt * inv_dx, chy = c0_dt * inv_dy;

  double *cb = (double *)malloc((size_t)n * sizeof(double));
  double *ez = (double *)calloc((size_t)n, sizeof(double));
  double *hx = (double *)calloc((size_t)n, sizeof(double));
  double *hy = (double *)calloc((size_t)n, sizeof(double));
  double *pez_x = (double *)calloc((size_t)(px2 * ny), sizeof(double));
  double *phy_x = (double *)calloc((size_t)(px2 * ny), sizeof(double));
  double *pez_y = (double *)calloc((size_t)(2 * pml * nx), sizeof(double));
  double *phx_y = (double *)calloc((size_t)(2 * pml * nx), sizeof(double));
  double be_x[256], ae_x[256], kei_x[256], bh_x[256], ah_x[256], khi_x[256];
  double be_y[256], ae_y[256], kei_y[256], bh_y[256], ah_y[256], khi_y[256];

  for (int j = 0; j < ny; j++) {
    for (int i = 0; i < nx; i++) {
      double eps = (i < 148) ? 1.0 : 2.25;
      cb[j * nx + i] = c0_dt / eps;
    }
  }
  cpml_coeffs(nx, pml, dx, dt, c0, be_x, ae_x, kei_x, bh_x, ah_x, khi_x);
  cpml_coeffs(ny, pml, dy, dt, c0, be_y, ae_y, kei_y, bh_y, ah_y, khi_y);

  for (int s = 0; s < steps; s++) {
    /* psi_hx_y & Hx (flat Yee + y-PML correction) */
    for (int j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - 1 - pml));
        double bh = bh_y[j], ah = ah_y[j];
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dez = (ez[row + i + nx] - ez[row + i]) * inv_dy;
          phx_y[prow + i] = bh * phx_y[prow + i] + ah * dez;
        }
      }
    }
    for (int k = 0; k < (ny - 1) * nx; k++) {
      hx[k] -= chy * (ez[k + nx] - ez[k]);
    }
    for (int j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - 1 - pml));
        double dk = khi_y[j] - 1.0;
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dez = (ez[row + i + nx] - ez[row + i]) * inv_dy;
          hx[row + i] -= c0_dt * (dk * dez + phx_y[prow + i]);
        }
      }
    }
    /* psi_hy_x & Hy (flat Yee + x-PML correction) */
    int rstart_h = nx - 1 - pml;
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 0; q < pml; q++) {
        double dez = (ez[row + q + 1] - ez[row + q]) * inv_dx;
        phy_x[prow + q] = bh_x[q] * phy_x[prow + q] + ah_x[q] * dez;
      }
      for (int q = 0; q < pml; q++) {
        int i = rstart_h + q;
        double dez = (ez[row + i + 1] - ez[row + i]) * inv_dx;
        phy_x[prow + pml + q] = bh_x[i] * phy_x[prow + pml + q] + ah_x[i] * dez;
      }
    }
    for (int k = nx; k < (ny - 1) * nx - 1; k++) {
      hy[k] += chx * (ez[k + 1] - ez[k]);
    }
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 0; q < pml; q++) {
        double dez = (ez[row + q + 1] - ez[row + q]) * inv_dx;
        hy[row + q] += c0_dt * ((khi_x[q] - 1.0) * dez + phy_x[prow + q]);
      }
      for (int q = 0; q < pml; q++) {
        int i = rstart_h + q;
        double dez = (ez[row + i + 1] - ez[row + i]) * inv_dx;
        hy[row + i] += c0_dt * ((khi_x[i] - 1.0) * dez + phy_x[prow + pml + q]);
      }
    }
    /* psi_ez_x & psi_ez_y & Ez */
    int rstart_e = nx - pml;
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 1; q < pml; q++) {
        double dhy = (hy[row + q] - hy[row + q - 1]) * inv_dx;
        pez_x[prow + q] = be_x[q] * pez_x[prow + q] + ae_x[q] * dhy;
      }
      for (int q = 0; q < pml - 1; q++) {
        int i = rstart_e + q;
        double dhy = (hy[row + i] - hy[row + i - 1]) * inv_dx;
        pez_x[prow + pml + q] = be_x[i] * pez_x[prow + pml + q] + ae_x[i] * dhy;
      }
    }
    for (int j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - pml));
        double be = be_y[j], ae = ae_y[j];
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dhx = (hx[row + i] - hx[row + i - nx]) * inv_dy;
          pez_y[prow + i] = be * pez_y[prow + i] + ae * dhx;
        }
      }
    }
    for (int k = nx + 1; k < (ny - 1) * nx - 1; k++) {
      double dhy = (hy[k] - hy[k - 1]) * inv_dx;
      double dhx = (hx[k] - hx[k - nx]) * inv_dy;
      ez[k] += cb[k] * (dhy - dhx);
    }
    for (int j = 1; j < ny - 1; j++) {
      ez[j * nx] = 0.0;
      ez[j * nx + nx - 1] = 0.0;
    }
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 1; q < pml; q++) {
        double dhy = (hy[row + q] - hy[row + q - 1]) * inv_dx;
        ez[row + q] += cb[row + q] * ((kei_x[q] - 1.0) * dhy + pez_x[prow + q]);
      }
      for (int q = 0; q < pml - 1; q++) {
        int i = rstart_e + q;
        double dhy = (hy[row + i] - hy[row + i - 1]) * inv_dx;
        ez[row + i] += cb[row + i] * ((kei_x[i] - 1.0) * dhy + pez_x[prow + pml + q]);
      }
    }
    for (int j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - pml));
        double dk = kei_y[j] - 1.0;
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dhx = (hx[row + i] - hx[row + i - nx]) * inv_dy;
          ez[row + i] -= cb[row + i] * (dk * dhx + pez_y[prow + i]);
        }
      }
    }
    ez[128 * nx + 96] += ricker(1.0, 20.0, 0.08, (double)(s + 1) * dt);
  }

  free(cb); free(hx); free(hy); free(pez_x); free(phy_x); free(pez_y); free(phx_y);
  *out_n = n;
  return ez;
}

static double *run_maxwell3d(int *out_n) {
  const int nx = 48, ny = 48, nz = 48, steps = 100;
  const int nxy = nx * ny, n = nxy * nz;
  const double dt = 0.55 / sqrt(3.0);
  const double rx = dt, ry = dt, rz = dt;

  double *ie = (double *)malloc((size_t)n * sizeof(double));
  double *ex = (double *)calloc((size_t)n, sizeof(double));
  double *ey = (double *)calloc((size_t)n, sizeof(double));
  double *ez = (double *)calloc((size_t)n, sizeof(double));
  double *hx = (double *)calloc((size_t)n, sizeof(double));
  double *hy = (double *)calloc((size_t)n, sizeof(double));
  double *hz = (double *)calloc((size_t)n, sizeof(double));

  for (int k = 0; k < nz; k++) {
    for (int j = 0; j < ny; j++) {
      for (int i = 0; i < nx; i++) {
        int in_b = (i >= 28 && i < 40 && j >= 16 && j < 32 && k >= 16 && k < 32);
        ie[(k * ny + j) * nx + i] = in_b ? (1.0 / 2.25) : 1.0;
      }
    }
  }

  for (int s = 0; s < steps; s++) {
    for (int k = 0; k < nz - 1; k++) {
      int p0 = k * nxy;
      for (int idx = p0; idx < p0 + (ny - 1) * nx; idx++) {
        hx[idx] = hx[idx] - ry * (ez[idx + nx] - ez[idx]) + rz * (ey[idx + nxy] - ey[idx]);
      }
      for (int idx = p0 + nx; idx < p0 + (ny - 1) * nx - 1; idx++) {
        hy[idx] = hy[idx] - rz * (ex[idx + nxy] - ex[idx]) + rx * (ez[idx + 1] - ez[idx]);
      }
    }
    for (int k = 1; k < nz - 1; k++) {
      int p0 = k * nxy;
      for (int idx = p0; idx < p0 + (ny - 1) * nx - 1; idx++) {
        hz[idx] = hz[idx] - rx * (ey[idx + 1] - ey[idx]) + ry * (ex[idx + nx] - ex[idx]);
      }
    }
    for (int k = 1; k < nz - 1; k++) {
      int p0 = k * nxy;
      for (int idx = p0 + nx; idx < p0 + (ny - 1) * nx; idx++) {
        ex[idx] += ie[idx] * (ry * (hz[idx] - hz[idx - nx]) - rz * (hy[idx] - hy[idx - nxy]));
      }
      for (int idx = p0 + 1; idx < p0 + (ny - 1) * nx - 1; idx++) {
        ey[idx] += ie[idx] * (rz * (hx[idx] - hx[idx - nxy]) - rx * (hz[idx] - hz[idx - 1]));
      }
      for (int j = 0; j < ny - 1; j++) {
        ey[p0 + j * nx] = 0.0;
        ey[p0 + j * nx + nx - 1] = 0.0;
      }
    }
    for (int k = 0; k < nz - 1; k++) {
      int p0 = k * nxy;
      for (int idx = p0 + nx + 1; idx < p0 + (ny - 1) * nx - 1; idx++) {
        ez[idx] += ie[idx] * (rx * (hy[idx] - hy[idx - 1]) - ry * (hx[idx] - hx[idx - nx]));
      }
      for (int j = 1; j < ny - 1; j++) {
        ez[p0 + j * nx] = 0.0;
        ez[p0 + j * nx + nx - 1] = 0.0;
      }
    }
    ez[(24 * ny + 24) * nx + 18] += ricker(1.0, 10.0, 0.1, (double)(s + 1) * dt);
  }

  free(ie); free(ex); free(ey); free(hx); free(hy); free(hz);
  *out_n = n;
  return ez;
}

static double *run_acoustic2d(int *out_n) {
  const int nx = 256, ny = 256, pml = 12, steps = 300;
  const int n = nx * ny, px2 = 2 * pml;
  const double dx = 1.0, dy = 1.0;
  const double dt = 0.65 / (1.5 * sqrt(2.0));
  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy;

  double *rho = (double *)malloc((size_t)n * sizeof(double));
  double *kdt = (double *)malloc((size_t)n * sizeof(double));
  double *bx = (double *)malloc((size_t)n * sizeof(double));
  double *by = (double *)malloc((size_t)n * sizeof(double));
  double *p = (double *)calloc((size_t)n, sizeof(double));
  double *vx = (double *)calloc((size_t)n, sizeof(double));
  double *vy = (double *)calloc((size_t)n, sizeof(double));
  double *pp_x = (double *)calloc((size_t)(px2 * ny), sizeof(double));
  double *pvx_x = (double *)calloc((size_t)(px2 * ny), sizeof(double));
  double *pp_y = (double *)calloc((size_t)(2 * pml * nx), sizeof(double));
  double *pvy_y = (double *)calloc((size_t)(2 * pml * nx), sizeof(double));
  double be_x[256], ae_x[256], kei_x[256], bh_x[256], ah_x[256], khi_x[256];
  double be_y[256], ae_y[256], kei_y[256], bh_y[256], ah_y[256], khi_y[256];

  for (int j = 0; j < ny; j++) {
    for (int i = 0; i < nx; i++) {
      int k = j * nx + i;
      double c = (i < 148) ? 1.0 : 1.5;
      double r = (i < 148) ? 1.0 : 2.0;
      rho[k] = r;
      kdt[k] = r * c * c * dt;
    }
  }
  for (int j = 0; j < ny; j++) {
    for (int i = 0; i < nx; i++) {
      int k = j * nx + i;
      int i1 = (i + 1 < nx) ? (i + 1) : i;
      int j1 = (j + 1 < ny) ? (j + 1) : j;
      bx[k] = dt / (0.5 * (rho[k] + rho[j * nx + i1]));
      by[k] = dt / (0.5 * (rho[k] + rho[j1 * nx + i]));
    }
  }
  cpml_coeffs(nx, pml, dx, dt, 1.5, be_x, ae_x, kei_x, bh_x, ah_x, khi_x);
  cpml_coeffs(ny, pml, dy, dt, 1.5, be_y, ae_y, kei_y, bh_y, ah_y, khi_y);

  for (int s = 0; s < steps; s++) {
    int rstart_v = nx - 1 - pml;
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 0; q < pml; q++) {
        double dp = (p[row + q + 1] - p[row + q]) * inv_dx;
        pvx_x[prow + q] = bh_x[q] * pvx_x[prow + q] + ah_x[q] * dp;
      }
      for (int q = 0; q < pml; q++) {
        int i = rstart_v + q;
        double dp = (p[row + i + 1] - p[row + i]) * inv_dx;
        pvx_x[prow + pml + q] = bh_x[i] * pvx_x[prow + pml + q] + ah_x[i] * dp;
      }
    }
    for (int k = nx; k < (ny - 1) * nx - 1; k++) {
      vx[k] -= bx[k] * inv_dx * (p[k + 1] - p[k]);
    }
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 0; q < pml; q++) {
        double dp = (p[row + q + 1] - p[row + q]) * inv_dx;
        vx[row + q] -= bx[row + q] * ((khi_x[q] - 1.0) * dp + pvx_x[prow + q]);
      }
      for (int q = 0; q < pml; q++) {
        int i = rstart_v + q;
        double dp = (p[row + i + 1] - p[row + i]) * inv_dx;
        vx[row + i] -= bx[row + i] * ((khi_x[i] - 1.0) * dp + pvx_x[prow + pml + q]);
      }
    }
    for (int j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - 1 - pml));
        double bh = bh_y[j], ah = ah_y[j];
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dp = (p[row + i + nx] - p[row + i]) * inv_dy;
          pvy_y[prow + i] = bh * pvy_y[prow + i] + ah * dp;
        }
      }
    }
    for (int k = 0; k < (ny - 1) * nx; k++) {
      vy[k] -= by[k] * inv_dy * (p[k + nx] - p[k]);
    }
    for (int j = 0; j < ny - 1; j++) {
      if (j < pml || j >= ny - 1 - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - 1 - pml));
        double dk = khi_y[j] - 1.0;
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dp = (p[row + i + nx] - p[row + i]) * inv_dy;
          vy[row + i] -= by[row + i] * (dk * dp + pvy_y[prow + i]);
        }
      }
    }
    int rstart_p = nx - pml;
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 1; q < pml; q++) {
        double dvx = (vx[row + q] - vx[row + q - 1]) * inv_dx;
        pp_x[prow + q] = be_x[q] * pp_x[prow + q] + ae_x[q] * dvx;
      }
      for (int q = 0; q < pml - 1; q++) {
        int i = rstart_p + q;
        double dvx = (vx[row + i] - vx[row + i - 1]) * inv_dx;
        pp_x[prow + pml + q] = be_x[i] * pp_x[prow + pml + q] + ae_x[i] * dvx;
      }
    }
    for (int j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - pml));
        double be = be_y[j], ae = ae_y[j];
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dvy = (vy[row + i] - vy[row + i - nx]) * inv_dy;
          pp_y[prow + i] = be * pp_y[prow + i] + ae * dvy;
        }
      }
    }
    for (int k = nx + 1; k < (ny - 1) * nx - 1; k++) {
      double dvx = (vx[k] - vx[k - 1]) * inv_dx;
      double dvy = (vy[k] - vy[k - nx]) * inv_dy;
      p[k] -= kdt[k] * (dvx + dvy);
    }
    for (int j = 1; j < ny - 1; j++) {
      p[j * nx] = 0.0;
      p[j * nx + nx - 1] = 0.0;
    }
    for (int j = 1; j < ny - 1; j++) {
      int row = j * nx, prow = j * px2;
      for (int q = 1; q < pml; q++) {
        double dvx = (vx[row + q] - vx[row + q - 1]) * inv_dx;
        p[row + q] -= kdt[row + q] * ((kei_x[q] - 1.0) * dvx + pp_x[prow + q]);
      }
      for (int q = 0; q < pml - 1; q++) {
        int i = rstart_p + q;
        double dvx = (vx[row + i] - vx[row + i - 1]) * inv_dx;
        p[row + i] -= kdt[row + i] * ((kei_x[i] - 1.0) * dvx + pp_x[prow + pml + q]);
      }
    }
    for (int j = 1; j < ny - 1; j++) {
      if (j < pml || j >= ny - pml) {
        int pr = (j < pml) ? j : pml + (j - (ny - pml));
        double dk = kei_y[j] - 1.0;
        int row = j * nx, prow = pr * nx;
        for (int i = 1; i < nx - 1; i++) {
          double dvy = (vy[row + i] - vy[row + i - nx]) * inv_dy;
          p[row + i] -= kdt[row + i] * (dk * dvy + pp_y[prow + i]);
        }
      }
    }
    p[128 * nx + 96] += ricker(1.0, 20.0, 0.08, (double)(s + 1) * dt);
  }

  free(rho); free(kdt); free(bx); free(by); free(vx); free(vy);
  free(pp_x); free(pvx_x); free(pp_y); free(pvy_y);
  *out_n = n;
  return p;
}

int main(int argc, char **argv) {
  if (argc < 2) {
    fprintf(stderr, "usage: baseline <maxwell2d|maxwell3d|acoustic2d>\n");
    return 2;
  }
  int n = 0;
  double *warm = NULL, *res = NULL;
  if (strcmp(argv[1], "maxwell2d") == 0) {
    warm = run_maxwell2d(&n); free(warm);
    double t0 = now_ms(); res = run_maxwell2d(&n); double ms = now_ms() - t0;
    print_result(ms, res, n); free(res);
  } else if (strcmp(argv[1], "maxwell3d") == 0) {
    warm = run_maxwell3d(&n); free(warm);
    double t0 = now_ms(); res = run_maxwell3d(&n); double ms = now_ms() - t0;
    print_result(ms, res, n); free(res);
  } else if (strcmp(argv[1], "acoustic2d") == 0) {
    warm = run_acoustic2d(&n); free(warm);
    double t0 = now_ms(); res = run_acoustic2d(&n); double ms = now_ms() - t0;
    print_result(ms, res, n); free(res);
  } else {
    fprintf(stderr, "unknown workload: %s\n", argv[1]);
    return 2;
  }
  return 0;
}
