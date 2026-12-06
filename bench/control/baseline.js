// Independent Node.js (V8) reference for the six-language Control Theory, DARE/LQR & ADMM MPC benchmark.
"use strict";

function foldQ(h, x, scale) {
  const v = x * scale;
  const q = Math.trunc(v + (v < 0 ? -0.5 : 0.5));
  return (Math.imul(h, 65599) + q) & 0x7fffffff;
}

function foldVec(h, v, scale) {
  for (let i = 0; i < v.length; i++) h = foldQ(h, v[i], scale);
  return h;
}

function matMul(a, b, c, r, k, cols) {
  for (let i = 0; i < r; i++) {
    const io = i * k, co = i * cols;
    for (let j = 0; j < cols; j++) {
      let s = 0.0;
      for (let t = 0; t < k; t++) s += a[io + t] * b[t * cols + j];
      c[co + j] = s;
    }
  }
}

function matMulT(a, b, c, r, k, cols) {
  for (let i = 0; i < r; i++) {
    const io = i * k, co = i * cols;
    for (let j = 0; j < cols; j++) {
      const jo = j * k;
      let s = 0.0;
      for (let t = 0; t < k; t++) s += a[io + t] * b[jo + t];
      c[co + j] = s;
    }
  }
}

function matTMul(a, b, c, r, k, cols) {
  for (let i = 0; i < r; i++) {
    const co = i * cols;
    for (let j = 0; j < cols; j++) {
      let s = 0.0;
      for (let t = 0; t < k; t++) s += a[t * r + i] * b[t * cols + j];
      c[co + j] = s;
    }
  }
}

function matVec(a, x, y, r, c) {
  for (let i = 0; i < r; i++) {
    const io = i * c;
    let s = 0.0;
    for (let j = 0; j < c; j++) s += a[io + j] * x[j];
    y[i] = s;
  }
}

function matTVec(a, x, y, r, c) {
  for (let j = 0; j < c; j++) {
    let s = 0.0;
    for (let i = 0; i < r; i++) s += a[i * c + j] * x[i];
    y[j] = s;
  }
}

function symmetrize(a, n) {
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < i; j++) {
      const v = 0.5 * a[i * n + j] + 0.5 * a[j * n + i];
      a[i * n + j] = v;
      a[j * n + i] = v;
    }
  }
}

function normInf(a, r, c) {
  let mx = 0.0;
  for (let i = 0; i < r; i++) {
    let s = 0.0;
    for (let j = 0; j < c; j++) s += Math.abs(a[i * c + j]);
    if (s > mx) mx = s;
  }
  return mx;
}

function norm1(a, r, c) {
  let mx = 0.0;
  for (let j = 0; j < c; j++) {
    let s = 0.0;
    for (let i = 0; i < r; i++) s += Math.abs(a[i * c + j]);
    if (s > mx) mx = s;
  }
  return mx;
}

function cholFactor(a, n) {
  const l = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let s = a[i * n + j];
      for (let t = 0; t < j; t++) s -= l[i * n + t] * l[j * n + t];
      l[i * n + j] = (i === j) ? Math.sqrt(s) : s / l[j * n + j];
    }
  }
  return l;
}

function cholSolveVec(l, b, x, n) {
  for (let i = 0; i < n; i++) {
    let s = b[i];
    for (let j = 0; j < i; j++) s -= l[i * n + j] * x[j];
    x[i] = s / l[i * n + i];
  }
  for (let i = n - 1; i >= 0; i--) {
    let s = x[i];
    for (let j = i + 1; j < n; j++) s -= l[j * n + i] * x[j];
    x[i] = s / l[i * n + i];
  }
}

function cholSolveMat(l, b, x, n, k) {
  const bc = new Float64Array(n), xc = new Float64Array(n);
  for (let c = 0; c < k; c++) {
    for (let i = 0; i < n; i++) bc[i] = b[i * k + c];
    cholSolveVec(l, bc, xc, n);
    for (let i = 0; i < n; i++) x[i * k + c] = xc[i];
  }
}

function luSolveMat(a, b, x, n, k) {
  const s = n + k;
  const aug = new Float64Array(n * s), sc = new Float64Array(n);
  for (let r = 0; r < n; r++) {
    let mx = 0.0;
    for (let c = 0; c < n; c++) {
      const v = a[r * n + c];
      aug[r * s + c] = v;
      if (Math.abs(v) > mx) mx = Math.abs(v);
    }
    sc[r] = mx;
    for (let c = 0; c < k; c++) aug[r * s + n + c] = b[r * k + c];
  }
  for (let p0 = 0; p0 < n; p0++) {
    let piv = p0, best = -1.0;
    for (let i = p0; i < n; i++) {
      const v = Math.abs(aug[i * s + p0]) / sc[i];
      if (v > best) { best = v; piv = i; }
    }
    if (piv !== p0) {
      for (let j = p0; j < s; j++) {
        const t = aug[p0 * s + j]; aug[p0 * s + j] = aug[piv * s + j]; aug[piv * s + j] = t;
      }
      const t = sc[p0]; sc[p0] = sc[piv]; sc[piv] = t;
    }
    const pv = aug[p0 * s + p0];
    for (let i = p0 + 1; i < n; i++) {
      const f = aug[i * s + p0];
      if (f === 0.0) continue;
      const q = f / pv;
      for (let j = p0 + 1; j < s; j++) aug[i * s + j] -= q * aug[p0 * s + j];
    }
  }
  for (let i = n - 1; i >= 0; i--) {
    for (let c = 0; c < k; c++) {
      let v = aug[i * s + n + c];
      for (let j = i + 1; j < n; j++) v -= aug[i * s + j] * x[j * k + c];
      x[i * k + c] = v / aug[i * s + i];
    }
  }
}

function solveDare(a, b, q, r, n, m) {
  const nn = n * n, n2 = 2 * n;
  const lr = cholFactor(r, m);
  const bt = new Float64Array(m * n), rbt = new Float64Array(m * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) bt[j * n + i] = b[i * m + j];
  cholSolveMat(lr, bt, rbt, m, n);
  const gk = new Float64Array(nn);
  matMul(b, rbt, gk, n, m, n);
  symmetrize(gk, n);
  const ak = new Float64Array(a), hk = new Float64Array(q);
  const wk = new Float64Array(nn), rhs = new Float64Array(n * n2), x12 = new Float64Array(n * n2);
  const x1 = new Float64Array(nn), x2 = new Float64Array(nn), t1 = new Float64Array(nn), t2 = new Float64Array(nn);
  const an = new Float64Array(nn), gn = new Float64Array(nn), hn = new Float64Array(nn);
  for (let it = 0; it < 60; it++) {
    matMul(gk, hk, wk, n, n, n);
    for (let i = 0; i < n; i++) wk[i * n + i] += 1.0;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) { rhs[i * n2 + j] = ak[i * n + j]; rhs[i * n2 + n + j] = gk[i * n + j]; }
    }
    luSolveMat(wk, rhs, x12, n, n2);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) { x1[i * n + j] = x12[i * n2 + j]; x2[i * n + j] = x12[i * n2 + n + j]; }
    }
    matMul(ak, x1, an, n, n, n);
    matMulT(x2, ak, t1, n, n, n);
    matMul(ak, t1, t2, n, n, n);
    for (let i = 0; i < nn; i++) gn[i] = gk[i] + t2[i];
    symmetrize(gn, n);
    matMul(hk, x1, t1, n, n, n);
    matTMul(ak, t1, t2, n, n, n);
    for (let i = 0; i < nn; i++) hn[i] = hk[i] + t2[i];
    symmetrize(hn, n);
    for (let i = 0; i < nn; i++) t1[i] = hn[i] - hk[i];
    const diff = normInf(t1, n, n), hnorm = Math.max(1.0, normInf(hn, n, n)), anorm = normInf(an, n, n);
    ak.set(an); gk.set(gn); hk.set(hn);
    if (diff <= 1e-13 * hnorm && (anorm < 1e-10 || (it >= 4 && diff === 0.0))) break;
  }
  const pb = new Float64Array(n * m), smat = new Float64Array(m * m);
  matMul(hk, b, pb, n, n, m);
  matTMul(b, pb, smat, m, n, m);
  for (let i = 0; i < m * m; i++) smat[i] += r[i];
  symmetrize(smat, m);
  const ls = cholFactor(smat, m);
  const pa = new Float64Array(nn), btpa = new Float64Array(m * n), kOut = new Float64Array(m * n);
  matMul(hk, a, pa, n, n, n);
  matTMul(b, pa, btpa, m, n, n);
  cholSolveMat(ls, btpa, kOut, m, n);
  return [hk, kOut];
}

function expmPade6(a, n) {
  const nn = n * n, n1 = norm1(a, n, n), out = new Float64Array(nn);
  if (n1 === 0.0) { for (let i = 0; i < n; i++) out[i * n + i] = 1.0; return out; }
  let s = 0, pow2 = 1.0;
  while (n1 > 0.25 * pow2 && s < 60) { s++; pow2 *= 2.0; }
  const x = new Float64Array(nn), x2 = new Float64Array(nn), x4 = new Float64Array(nn), x6 = new Float64Array(nn);
  for (let i = 0; i < nn; i++) x[i] = a[i] / pow2;
  matMul(x, x, x2, n, n, n);
  matMul(x2, x2, x4, n, n, n);
  matMul(x2, x4, x6, n, n, n);
  const tm = new Float64Array(nn), v = new Float64Array(nn), u = new Float64Array(nn);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      const idx = i * n + j;
      tm[idx] = (i === j ? 332640.0 : 0.0) + 10080.0 * x2[idx] + 42.0 * x4[idx];
      v[idx] = (i === j ? 665280.0 : 0.0) + 75600.0 * x2[idx] + 840.0 * x4[idx] + x6[idx];
    }
  }
  matMul(x, tm, u, n, n, n);
  const d6 = new Float64Array(nn), u2 = new Float64Array(nn), rd = new Float64Array(nn);
  for (let i = 0; i < nn; i++) { d6[i] = v[i] - u[i]; u2[i] = 2.0 * u[i]; }
  luSolveMat(d6, u2, rd, n, n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) out[i * n + j] = (i === j ? 1.0 : 0.0) + rd[i * n + j];
  for (let k = 0; k < s; k++) { matMul(out, out, x, n, n, n); out.set(x); }
  return out;
}

function c2dZoh(a, b, n, m, dt) {
  const q = n + m, mat = new Float64Array(q * q);
  for (let r = 0; r < n; r++) {
    for (let c = 0; c < n; c++) mat[r * q + c] = a[r * n + c] * dt;
    for (let c = 0; c < m; c++) mat[r * q + n + c] = b[r * m + c] * dt;
  }
  const em = expmPade6(mat, q);
  const ad = new Float64Array(n * n), bd = new Float64Array(n * m);
  for (let r = 0; r < n; r++) {
    for (let c = 0; c < n; c++) ad[r * n + c] = em[r * q + c];
    for (let c = 0; c < m; c++) bd[r * m + c] = em[r * q + n + c];
  }
  return [ad, bd];
}

function clampBox(x, lo, hi) { return x < lo ? lo : (x > hi ? hi : x); }

function runDare() {
  let h = 0;
  for (let t = 0; t < 100; t++) {
    const a = new Float64Array(64), b = new Float64Array(24), q = new Float64Array(64), r = new Float64Array(9);
    const s = 0.002 * t;
    for (let j = 0; j < 4; j++) {
      const r0 = j * 2, r1 = r0 + 1;
      const ang = 0.12 + 0.05 * j + s;
      const rad = (j === 0) ? (1.03 + 0.0004 * t) : (0.96 - 0.02 * j);
      const ca = rad * Math.cos(ang), sa = rad * Math.sin(ang);
      a[r0 * 8 + r0] = ca; a[r0 * 8 + r1] = sa; a[r1 * 8 + r0] = -sa; a[r1 * 8 + r1] = ca;
      if (j < 3) a[r0 * 8 + (j + 1) * 2] = 0.04 + 0.0005 * t;
      const c0 = j % 3, c1 = (j + 1) % 3, g = 0.20 + 0.001 * t;
      b[r0 * 3 + c0] = 0.25 * g; b[r1 * 3 + c0] = g; b[r1 * 3 + c1] = 0.35 * g;
    }
    for (let i = 0; i < 8; i++) q[i * 8 + i] = 1.0 + 0.25 * i + 0.01 * t;
    r[0] = 0.20 + s; r[4] = 0.30 + s; r[8] = 0.25 + s;
    const [, k] = solveDare(a, b, q, r, 8, 3);
    h = foldVec(h, k, 1e6);
  }
  return h;
}

function runMpc() {
  const n = 4, m = 1, N = 15, nu = 15, nx = 60, nc = 45;
  const ac = Float64Array.from([0,1,0,0, 0,-0.1,-0.981,0, 0,0,0,1, 0,0.2,21.582,0]);
  const bc = Float64Array.from([0,1,0,-2]);
  const [ad, bd] = c2dZoh(ac, bc, n, m, 0.05);
  const Q = Float64Array.from([2,0,0,0, 0,0.2,0,0, 0,0,15,0, 0,0,0,0.5]);
  const R = Float64Array.from([0.05]);
  const [, Kinf] = solveDare(ad, bd, Q, R, n, m);
  const acl = new Float64Array(16);
  for (let r = 0; r < n; r++) for (let c = 0; c < n; c++) acl[r * n + c] = ad[r * n + c] - bd[r] * Kinf[c];

  const Sx = new Float64Array(nx * n), Sv = new Float64Array(nx * nu);
  let apow = Float64Array.from([1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1]);
  const apb = [];
  for (let k = 0; k < N; k++) {
    const ab = new Float64Array(4); matMul(apow, bd, ab, n, n, m); apb.push(ab);
    const an = new Float64Array(16); matMul(apow, acl, an, n, n, n); apow = an;
    Sx.set(apow, k * 16);
  }
  for (let k = 0; k < N; k++) for (let j = 0; j <= k; j++) for (let r = 0; r < n; r++) Sv[(k * n + r) * nu + j] = apb[k - j][r];

  const Ux = new Float64Array(nu * n), Uv = new Float64Array(nu * nu);
  for (let j = 0; j < nu; j++) Uv[j * nu + j] = 1.0;
  for (let c = 0; c < n; c++) Ux[c] = -Kinf[c];
  for (let k = 1; k < N; k++) {
    for (let c = 0; c < n; c++) {
      let s = 0.0;
      for (let r = 0; r < n; r++) s += Kinf[r] * Sx[((k - 1) * n + r) * n + c];
      Ux[k * n + c] = -s;
    }
    for (let j = 0; j < nu; j++) {
      let s = 0.0;
      for (let r = 0; r < n; r++) s += Kinf[r] * Sv[((k - 1) * n + r) * nu + j];
      Uv[k * nu + j] -= s;
    }
  }
  const Hs = new Float64Array(nu * nu);
  for (let k = 0; k < nu; k++) Hs[k * nu + k] = 1.0;

  const Ac = new Float64Array(nc * nu), Off = new Float64Array(nc * n);
  const scales = new Float64Array(nc), clo = new Float64Array(nc), chi = new Float64Array(nc);
  const smap = new Int32Array(nc);
  for (let k = 0; k < N; k++) {
    let s2 = 0.0;
    for (let j = 0; j < nu; j++) s2 += Uv[k * nu + j] * Uv[k * nu + j];
    const sc = 1.0 / Math.sqrt(s2);
    for (let j = 0; j < nu; j++) Ac[k * nu + j] = Uv[k * nu + j] * sc;
    for (let c = 0; c < n; c++) Off[k * n + c] = Ux[k * n + c];
    scales[k] = sc; clo[k] = -4.5; chi[k] = 4.5;
    smap[k] = (k + 1 < N) ? k + 1 : k;
  }
  let row = N;
  const coords = [0, 2], bnds = [0.6, 0.30];
  for (let k = 0; k < N; k++) {
    for (let t = 0; t < 2; t++) {
      const q = k * n + coords[t];
      let s2 = 0.0;
      for (let j = 0; j < nu; j++) s2 += Sv[q * nu + j] * Sv[q * nu + j];
      const sc = 1.0 / Math.sqrt(s2);
      for (let j = 0; j < nu; j++) Ac[row * nu + j] = Sv[q * nu + j] * sc;
      for (let c = 0; c < n; c++) Off[row * n + c] = Sx[q * n + c];
      scales[row] = sc; clo[row] = -bnds[t]; chi[row] = bnds[t];
      smap[row] = (k + 1 < N) ? row + 2 : row;
      row++;
    }
  }
  const gram = new Float64Array(nu * nu);
  matTMul(Ac, Ac, gram, nu, nc, nu);
  symmetrize(gram, nu);
  const rho0 = clampBox(nu / nc, 0.05, 1e4);
  const Mmat = new Float64Array(nu * nu);
  for (let i = 0; i < nu; i++) for (let j = 0; j < nu; j++) Mmat[i * nu + j] = Hs[i * nu + j] + (i === j ? 1e-6 : 0.0) + rho0 * gram[i * nu + j];
  const LM0 = cholFactor(Mmat, nu);

  const x = Float64Array.from([-0.15, 0.0, 0.06, 0.0]);
  const vw = new Float64Array(nu), zw = new Float64Array(nc), yw = new Float64Array(nc);
  let hasWarm = false, h = 0;
  const off = new Float64Array(nc), lsc = new Float64Array(nc), hsc = new Float64Array(nc), av = new Float64Array(nc);
  const v = new Float64Array(nu), z = new Float64Array(nc), y = new Float64Array(nc);
  const wbuf = new Float64Array(nc), atw = new Float64Array(nu), rhs = new Float64Array(nu), vt = new Float64Array(nu), avt = new Float64Array(nc);
  const hv = new Float64Array(nu), aty = new Float64Array(nu), xn = new Float64Array(4);

  for (let step = 0; step < 400; step++) {
    if (step % 40 === 0) {
      const sgn = (((step / 40) | 0) & 1) === 0 ? 1.0 : -1.0;
      x[1] += sgn * 0.12; x[2] += sgn * 0.14; x[3] += sgn * 0.18;
    }
    matVec(Off, x, off, nc, n);
    let vUnc = 0.0;
    for (let i = 0; i < nc; i++) {
      lsc[i] = scales[i] * (clo[i] - off[i]);
      hsc[i] = scales[i] * (chi[i] - off[i]);
      const e = Math.abs(clampBox(0.0, lsc[i], hsc[i])) / scales[i];
      if (e > vUnc) vUnc = e;
    }
    if (vUnc === 0.0) {
      v.fill(0.0); z.fill(0.0); y.fill(0.0);
    } else {
      if (hasWarm) { v.set(vw); z.set(zw); y.set(yw); }
      else { v.fill(0.0); for (let i = 0; i < nc; i++) { z[i] = clampBox(0.0, lsc[i], hsc[i]); y[i] = 0.0; } }
      let rho = rho0, invRho = 1.0 / rho, LM = LM0, adapts = 0;
      for (let it = 1; it <= 10000; it++) {
        for (let i = 0; i < nc; i++) wbuf[i] = rho * z[i] - y[i];
        matTVec(Ac, wbuf, atw, nc, nu);
        for (let i = 0; i < nu; i++) rhs[i] = 1e-6 * v[i] + atw[i];
        cholSolveVec(LM, rhs, vt, nu);
        for (let i = 0; i < nu; i++) v[i] = 1.6 * vt[i] - 0.6 * v[i];
        matVec(Ac, vt, avt, nc, nu);
        for (let i = 0; i < nc; i++) {
          const zhat = 1.6 * avt[i] - 0.6 * z[i];
          const znew = clampBox(zhat + invRho * y[i], lsc[i], hsc[i]);
          y[i] += rho * (zhat - znew);
          z[i] = znew;
        }
        if (it <= 3 || it % 5 === 0 || it === 10000) {
          matVec(Ac, v, av, nc, nu);
          let rp = 0.0, ps = 1.0;
          for (let i = 0; i < nc; i++) {
            const e1 = Math.abs(av[i] - clampBox(av[i], lsc[i], hsc[i])) / scales[i];
            const e2 = Math.abs(av[i] - z[i]) / scales[i];
            const s1 = Math.max(Math.abs(av[i]), Math.abs(z[i])) / scales[i];
            if (e1 > rp) rp = e1;
            if (e2 > rp) rp = e2;
            if (s1 > ps) ps = s1;
          }
          matVec(Hs, v, hv, nu, nu);
          matTVec(Ac, y, aty, nc, nu);
          let rd = 0.0, ds = 1.0;
          for (let i = 0; i < nu; i++) {
            const e = Math.abs(hv[i] + aty[i]);
            const d1 = Math.max(Math.abs(hv[i]), Math.abs(aty[i]));
            if (e > rd) rd = e;
            if (d1 > ds) ds = d1;
          }
          const rpn = rp / ps, rdn = rd / ds;
          if (rpn <= 1e-8 && rdn <= 1e-8) break;
          if (it >= 50 && it % 50 === 0 && adapts < 40) {
            const ratio = Math.sqrt(Math.max(rpn, 1e-15) / Math.max(rdn, 1e-15));
            const cand = clampBox(rho * ratio, 1e-6, 1e6);
            if (cand > 2.5 * rho || cand < 0.4 * rho) {
              rho = cand; invRho = 1.0 / rho;
              for (let i = 0; i < nu; i++) for (let j = 0; j < nu; j++) Mmat[i * nu + j] = Hs[i * nu + j] + (i === j ? 1e-6 : 0.0) + rho * gram[i * nu + j];
              LM = cholFactor(Mmat, nu);
            }
            adapts++;
          }
        }
      }
    }
    let u0 = 0.0;
    for (let c = 0; c < n; c++) u0 += Ux[c] * x[c];
    for (let j = 0; j < nu; j++) u0 += Uv[j] * v[j];
    for (let k = 0; k < N - 1; k++) vw[k] = v[k + 1];
    vw[N - 1] = 0.0;
    for (let i = 0; i < nc; i++) {
      const j = smap[i];
      zw[i] = z[j] * (scales[i] / scales[j]);
      yw[i] = y[j] * (scales[j] / scales[i]);
    }
    hasWarm = true;
    for (let r = 0; r < 4; r++) {
      let s = bd[r] * u0;
      for (let c = 0; c < 4; c++) s += ad[r * 4 + c] * x[c];
      xn[r] = s;
    }
    x.set(xn);
    h = foldQ(h, u0, 1e5);
    h = foldVec(h, x, 1e5);
  }
  return h;
}

function runBode() {
  const n = 8, m = 3, p = 3, s = 11;
  const a = new Float64Array(64), b = new Float64Array(24), c = new Float64Array(24);
  const d = Float64Array.from([0.05,0,0, 0,0.05,0, 0,0,0.05]);
  for (let k = 0; k < 4; k++) {
    const r0 = k * 2, r1 = r0 + 1, wn = 1.5 + 2.2 * k, zeta = 0.18 + 0.06 * k;
    a[r0 * 8 + r1] = 1.0; a[r1 * 8 + r0] = -wn * wn; a[r1 * 8 + r1] = -2.0 * zeta * wn;
    if (k < 3) a[r1 * 8 + (k + 1) * 2] = 0.6;
    b[r1 * 3 + (k % 3)] = 1.0; b[r1 * 3 + ((k + 1) % 3)] = 0.3;
  }
  for (let i = 0; i < 3; i++) { c[i * 8 + i * 2] = 1.0; c[i * 8 + i * 2 + 2] = 0.4; }
  let h = 0;
  for (let i = 0; i < 10; i++) {
    const [ad, bd] = c2dZoh(a, b, n, m, 0.01 * (i + 1));
    h = foldVec(h, ad, 1e6);
    h = foldVec(h, bd, 1e6);
  }
  const lw0 = Math.log(0.1), dlw = (Math.log(1000.0) - lw0) / 999.0;
  const aug = new Float64Array(2 * n * s), xr = new Float64Array(n * m), xi = new Float64Array(n * m);
  const gre = new Float64Array(p * m), gim = new Float64Array(p * m);
  for (let f = 0; f < 1000; f++) {
    const w = Math.exp(lw0 + f * dlw);
    aug.fill(0.0);
    for (let r = 0; r < n; r++) {
      for (let col = 0; col < n; col++) {
        const idx = 2 * (r * s + col);
        aug[idx] = -a[r * n + col];
        if (r === col) aug[idx + 1] = w;
      }
      for (let col = 0; col < m; col++) aug[2 * (r * s + n + col)] = b[r * m + col];
    }
    for (let k = 0; k < n; k++) {
      let piv = k, best = -1.0;
      for (let i = k; i < n; i++) {
        const idx = 2 * (i * s + k), mag = Math.hypot(aug[idx], aug[idx + 1]);
        if (mag > best) { best = mag; piv = i; }
      }
      if (piv !== k) {
        for (let j = k; j < s; j++) {
          const i1 = 2 * (k * s + j), i2 = 2 * (piv * s + j);
          const tr = aug[i1], ti = aug[i1 + 1];
          aug[i1] = aug[i2]; aug[i1 + 1] = aug[i2 + 1]; aug[i2] = tr; aug[i2 + 1] = ti;
        }
      }
      const pr = aug[2 * (k * s + k)], pi = aug[2 * (k * s + k) + 1];
      for (let i = k + 1; i < n; i++) {
        const ik = 2 * (i * s + k), ar = aug[ik], ai = aug[ik + 1];
        if (ar === 0.0 && ai === 0.0) continue;
        let qr, qi;
        if (Math.abs(pr) >= Math.abs(pi)) {
          const q = pi / pr, den = pr + pi * q; qr = (ar + ai * q) / den; qi = (ai - ar * q) / den;
        } else {
          const q = pr / pi, den = pi + pr * q; qr = (ar * q + ai) / den; qi = (ai * q - ar) / den;
        }
        for (let j = k + 1; j < s; j++) {
          const ij = 2 * (i * s + j), kj = 2 * (k * s + j), kr = aug[kj], ki = aug[kj + 1];
          aug[ij] -= qr * kr - qi * ki;
          aug[ij + 1] -= qr * ki + qi * kr;
        }
      }
    }
    for (let i = n - 1; i >= 0; i--) {
      const dr = aug[2 * (i * s + i)], di = aug[2 * (i * s + i) + 1];
      for (let col = 0; col < m; col++) {
        let sr = 0.0, si = 0.0;
        for (let j = i + 1; j < n; j++) {
          const ij = 2 * (i * s + j), ar = aug[ij], ai = aug[ij + 1];
          const br = xr[j * m + col], bi = xi[j * m + col];
          sr += ar * br - ai * bi; si += ar * bi + ai * br;
        }
        const rb = 2 * (i * s + n + col), rr = aug[rb] - sr, ri = aug[rb + 1] - si;
        if (Math.abs(dr) >= Math.abs(di)) {
          const q = di / dr, den = dr + di * q;
          xr[i * m + col] = (rr + ri * q) / den; xi[i * m + col] = (ri - rr * q) / den;
        } else {
          const q = dr / di, den = di + dr * q;
          xr[i * m + col] = (rr * q + ri) / den; xi[i * m + col] = (ri * q - rr) / den;
        }
      }
    }
    matMul(c, xr, gre, p, n, m);
    for (let i = 0; i < p * m; i++) gre[i] += d[i];
    matMul(c, xi, gim, p, n, m);
    h = foldVec(h, gre, 1e6);
    h = foldVec(h, gim, 1e6);
  }
  return h;
}

const w = process.argv[2];
if (w === "dare") console.log("CHECK " + runDare());
else if (w === "mpc") console.log("CHECK " + runMpc());
else if (w === "bode") console.log("CHECK " + runBode());
else process.exit(2);
