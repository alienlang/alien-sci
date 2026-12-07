'use strict';

function hashVec(v, n, sc, h) {
  for (let i = 0; i < n; ++i) {
    const x = v[i] * sc;
    const q = Math.trunc(x + (x < 0.0 ? -0.5 : 0.5)) | 0;
    h = Math.imul(h ^ q, 16777619) >>> 0;
  }
  return h;
}

function triWave(p) {
  if (p < 10) return 0.1 * p;
  if (p < 30) return 0.1 * (20 - p);
  return 0.1 * (p - 40);
}

function expm1K(x) {
  if (Math.abs(x) < 0.02) {
    return x * (1.0 + x * (0.5 + x * (0.16666666666666666 +
      x * (0.041666666666666664 + x * (0.008333333333333333 +
      x * (0.001388888888888889 + x * 0.0001984126984126984))))));
  }
  return Math.exp(x) - 1.0;
}

function log1pK(x) {
  const u = 1.0 + x;
  if (u === 1.0) return x;
  if (Math.abs(x) < 0.5) return Math.log(u) - ((u - 1.0) - x) / u;
  return Math.log(u);
}

function symSlot(i, j) {
  if (i === j) return i;
  const s = i + j;
  return s === 1 ? 3 : (s === 2 ? 5 : 4);
}

function sym3Eigen(a, q) {
  q[0] = 1; q[1] = 0; q[2] = 0;
  q[3] = 0; q[4] = 1; q[5] = 0;
  q[6] = 0; q[7] = 0; q[8] = 1;
  for (let iter = 0; iter < 36; ++iter) {
    const xy = Math.abs(a[3]), yz = Math.abs(a[4]), xz = Math.abs(a[5]);
    const sc = Math.abs(a[0]) + Math.abs(a[1]) + Math.abs(a[2]) + xy + yz + xz;
    const tol = 1e-16 * sc;
    if (xy <= tol && yz <= tol && xz <= tol) break;
    let i, j, k, p;
    if (yz <= xy && xz <= xy) { i = 0; j = 1; k = 2; p = 3; }
    else if (xz <= yz)        { i = 1; j = 2; k = 0; p = 4; }
    else                      { i = 0; j = 2; k = 1; p = 5; }
    const off = a[p], ai = a[i], aj = a[j];
    const dif = 0.5 * (aj - ai);
    const ad = Math.abs(dif), ao = Math.abs(off);
    const m = ad > ao ? ad : ao;
    const uu = off / m, dd = dif / m;
    let t0;
    if (dif === 0.0) {
      t0 = 1.0;
    } else {
      const hh = Math.sqrt(dd * dd + uu * uu);
      t0 = uu / (dd + (dd < 0.0 ? -hh : hh));
    }
    const cs = 1.0 / Math.sqrt(1.0 + t0 * t0), sn = t0 * cs;
    const ik = symSlot(i, k), jk = symSlot(j, k);
    const aik = a[ik], ajk = a[jk], del = t0 * off;
    a[i] = ai - del; a[j] = aj + del; a[p] = 0.0;
    a[ik] = cs * aik - sn * ajk;
    a[jk] = sn * aik + cs * ajk;
    for (let r = 0; r < 3; ++r) {
      const ri = 3 * r + i, rj = 3 * r + j;
      const u = q[ri], v = q[rj];
      q[ri] = cs * u - sn * v;
      q[rj] = sn * u + cs * v;
    }
  }
  const swaps = [0, 1, 1, 2, 0, 1];
  for (let s = 0; s < 6; s += 2) {
    const i = swaps[s], j = swaps[s + 1];
    if (a[i] < a[j]) {
      let tmp = a[i]; a[i] = a[j]; a[j] = tmp;
      for (let r = 0; r < 3; ++r) {
        const ri = 3 * r + i, rj = 3 * r + j;
        tmp = q[ri]; q[ri] = q[rj]; q[rj] = tmp;
      }
    }
  }
}

const MUS = new Float64Array([0.63, 0.012, -0.01]);
const ALS = new Float64Array([1.3, 5.0, -2.0]);

function ogdenGab(lama, lamb, lba, sa, sb, tvma) {
  const diff = lamb - lama;
  const sc = lama > lamb ? lama : lamb;
  if (Math.abs(diff) >= 1e-2 * sc) return 2.0 * (sa - sb) / (lama - lamb);
  const u = diff / lama;
  let s0 = 0.0;
  for (let p = 0; p < 3; ++p) {
    const q = 0.5 * ALS[p] - 1.0;
    const dd = u === 0.0 ? q : expm1K(q * log1pK(u)) / u;
    s0 += MUS[p] * Math.exp(ALS[p] * lba) * dd;
  }
  return 2.0 * (s0 / (lama * lama) - tvma / (lama * lamb));
}

function ogdenBatch(N) {
  const kp = 12.0;
  const fs = new Float64Array(N * 9);
  const psis = new Float64Array(N);
  const pk2s = new Float64Array(N * 6);
  const caus = new Float64Array(N * 6);
  const tans = new Float64Array(N * 36);

  for (let g = 0; g < N; ++g) {
    const o = g * 9;
    if (g % 50 === 0) {
      const lam = 1.25 + 0.001 * (g % 37);
      fs[o] = lam; fs[o + 4] = lam; fs[o + 8] = 0.85;
    } else {
      const u = 0.008 * ((g % 97) - 48);
      const v = 0.006 * (((g * 13) % 89) - 44);
      const w = 0.005 * (((g * 29) % 83) - 41);
      fs[o] = 1.0 + u; fs[o + 1] = 0.4 * v; fs[o + 2] = -0.3 * w;
      fs[o + 3] = -0.25 * v; fs[o + 4] = 1.0 + 0.3 * w - 0.5 * u; fs[o + 5] = 0.35 * u;
      fs[o + 6] = 0.2 * w; fs[o + 7] = -0.3 * v; fs[o + 8] = 1.0 + 0.4 * v - 0.2 * u;
    }
  }

  const a = new Float64Array(6), q = new Float64Array(9);
  const M = new Float64Array(18), E = new Float64Array(18), Gm = new Float64Array(9);
  const pairs = [0, 1, 1, 2, 0, 2];

  for (let g = 0; g < N; ++g) {
    const o = g * 9;
    const f00 = fs[o], f01 = fs[o + 1], f02 = fs[o + 2];
    const f10 = fs[o + 3], f11 = fs[o + 4], f12 = fs[o + 5];
    const f20 = fs[o + 6], f21 = fs[o + 7], f22 = fs[o + 8];
    const j = f00 * (f11 * f22 - f12 * f21)
            + f02 * (f10 * f21 - f11 * f20)
            - f01 * (f10 * f22 - f12 * f20);
    a[0] = f00*f00 + f10*f10 + f20*f20;
    a[1] = f01*f01 + f11*f11 + f21*f21;
    a[2] = f02*f02 + f12*f12 + f22*f22;
    a[3] = f00*f01 + f10*f11 + f20*f21;
    a[4] = f01*f02 + f11*f12 + f21*f22;
    a[5] = f00*f02 + f10*f12 + f20*f22;
    sym3Eigen(a, q);
    const l0 = a[0], l1 = a[1], l2 = a[2];
    const ln0 = 0.5 * Math.log(l0), ln1 = 0.5 * Math.log(l1), ln2 = 0.5 * Math.log(l2);
    const lnj = ln0 + ln1 + ln2, mean = lnj / 3.0;
    const lb0 = ln0 - mean, lb1 = ln1 - mean;
    let psiIso = 0.0, a0 = 0.0, a1 = 0.0, a2 = 0.0, b0 = 0.0, b1 = 0.0, b2 = 0.0;
    for (let p = 0; p < 3; ++p) {
      const mu = MUS[p], al = ALS[p], ma = mu * al;
      const e0 = Math.exp(al * lb0), e1 = Math.exp(al * lb1), e2 = 1.0 / (e0 * e1);
      psiIso += (mu / al) * (e0 + e1 + e2 - 3.0);
      a0 += mu * e0; a1 += mu * e1; a2 += mu * e2;
      b0 += ma * e0; b1 += ma * e1; b2 += ma * e2;
    }
    const abar = (a0 + a1 + a2) / 3.0, bbar = (b0 + b1 + b2) / 3.0;
    const j2 = j * j, tv = 0.5 * kp * (j2 - 1.0), tvma = tv - abar;
    const t0 = (a0 - abar) + tv, t1 = (a1 - abar) + tv, t2 = (a2 - abar) + tv;
    const s0 = t0 / l0, s1 = t1 / l1, s2 = t2 / l2;
    const kv = bbar / 3.0 + kp * j2;
    const c00 = b0 / 3.0 + kv, c11 = b1 / 3.0 + kv, c22 = b2 / 3.0 + kv;
    const c01 = kv - (b0 + b1) / 3.0, c12 = kv - (b1 + b2) / 3.0, c02 = kv - (b0 + b2) / 3.0;
    Gm[0] = (c00 - 2 * t0) / (l0 * l0); Gm[1] = c01 / (l0 * l1); Gm[2] = c02 / (l0 * l2);
    Gm[3] = c01 / (l1 * l0); Gm[4] = (c11 - 2 * t1) / (l1 * l1); Gm[5] = c12 / (l1 * l2);
    Gm[6] = c02 / (l2 * l0); Gm[7] = c12 / (l2 * l1); Gm[8] = (c22 - 2 * t2) / (l2 * l2);
    for (let c = 0; c < 3; ++c) {
      const n0 = q[c], n1 = q[3 + c], n2 = q[6 + c], mo = c * 6;
      M[mo] = n0*n0; M[mo+1] = n1*n1; M[mo+2] = n2*n2;
      M[mo+3] = n0*n1; M[mo+4] = n1*n2; M[mo+5] = n0*n2;
    }
    for (let c = 0; c < 3; ++c) {
      const ca = pairs[2 * c], cb = pairs[2 * c + 1], eo = c * 6;
      const ax = q[ca], ay = q[3 + ca], az = q[6 + ca];
      const bx = q[cb], by = q[3 + cb], bz = q[6 + cb];
      E[eo] = 2*ax*bx; E[eo+1] = 2*ay*by; E[eo+2] = 2*az*bz;
      E[eo+3] = ax*by + ay*bx; E[eo+4] = ay*bz + az*by; E[eo+5] = ax*bz + az*bx;
    }
    const po = g * 6;
    for (let k = 0; k < 6; ++k) pk2s[po + k] = s0 * M[k] + s1 * M[6 + k] + s2 * M[12 + k];
    const g01 = ogdenGab(l0, l1, lb0, s0, s1, tvma);
    const g12 = ogdenGab(l1, l2, lb1, s1, s2, tvma);
    const g02 = ogdenGab(l0, l2, lb0, s0, s2, tvma);
    const to = g * 36;
    for (let i = 0; i < 6; ++i) {
      for (let r = 0; r < 6; ++r) {
        const p0 = Gm[0]*M[r] + Gm[1]*M[6+r] + Gm[2]*M[12+r];
        const p1 = Gm[3]*M[r] + Gm[4]*M[6+r] + Gm[5]*M[12+r];
        const p2 = Gm[6]*M[r] + Gm[7]*M[6+r] + Gm[8]*M[12+r];
        const diag = M[i]*p0 + M[6+i]*p1 + M[12+i]*p2;
        const sh = 0.5 * (g01*E[i]*E[r] + g12*E[6+i]*E[6+r] + g02*E[12+i]*E[12+r]);
        tans[to + i * 6 + r] = diag + sh;
      }
    }
    psis[g] = psiIso + 0.25 * kp * (j2 - 1.0 - 2.0 * lnj);
    const s00 = pk2s[po], s11 = pk2s[po+1], s22 = pk2s[po+2];
    const s01 = pk2s[po+3], s12 = pk2s[po+4], s02 = pk2s[po+5];
    const p00 = f00*s00 + f01*s01 + f02*s02, p01 = f00*s01 + f01*s11 + f02*s12, p02 = f00*s02 + f01*s12 + f02*s22;
    const p10 = f10*s00 + f11*s01 + f12*s02, p11 = f10*s01 + f11*s11 + f12*s12, p12 = f10*s02 + f11*s12 + f12*s22;
    const p20 = f20*s00 + f21*s01 + f22*s02, p21 = f20*s01 + f21*s11 + f22*s12, p22 = f20*s02 + f21*s12 + f22*s22;
    const ij = 1.0 / j;
    caus[po]   = ij * (p00*f00 + p01*f01 + p02*f02);
    caus[po+1] = ij * (p10*f10 + p11*f11 + p12*f12);
    caus[po+2] = ij * (p20*f20 + p21*f21 + p22*f22);
    caus[po+3] = ij * (p00*f10 + p01*f11 + p02*f12);
    caus[po+4] = ij * (p10*f20 + p11*f21 + p12*f22);
    caus[po+5] = ij * (p00*f20 + p01*f21 + p02*f22);
  }
  let h = 2166136261 >>> 0;
  h = hashVec(psis, N, 100000.0, h);
  h = hashVec(pk2s, N * 6, 100000.0, h);
  h = hashVec(caus, N * 6, 100000.0, h);
  return hashVec(tans, N * 36, 100000.0, h);
}

function j2Run(NG, NT) {
  const E = 210000.0, nu = 0.3, sy0 = 250.0, H = 1500.0, Q = 180.0, del = 15.0, ck = 12000.0, gk = 60.0;
  const K = E / (3.0 * (1.0 - 2.0 * nu)), G = E / (2.0 * (1.0 + nu));
  const s15 = 1.224744871391589, s6 = 2.449489742783178, s23 = 0.816496580927726;
  const eps = new Float64Array(NT * 6), sigs = new Float64Array(NT * 6);
  const tans = new Float64Array(NT * 36), eqs = new Float64Array(NT), diss = new Float64Array(NT);
  const ep = new Float64Array(6), al = new Float64Array(6), et = new Float64Array(6);
  const st = new Float64Array(6), x = new Float64Array(6), n = new Float64Array(6), ap = new Float64Array(6);
  let h = 2166136261 >>> 0;

  for (let g = 0; g < NG; ++g) {
    const a = 0.004 + 0.00015 * (g % 25);
    for (let t = 0; t < NT; ++t) {
      const w1 = triWave((t + (g * 7) % 40) % 40);
      const w2 = triWave((t + 10 + (g * 11) % 40) % 40);
      const o = t * 6;
      eps[o] = a * w1; eps[o+1] = a * (-0.35 * w1 + 0.3 * w2); eps[o+2] = a * (-0.35 * w1 - 0.3 * w2);
      eps[o+3] = 0.7 * a * w2; eps[o+4] = 0.25 * a * w1; eps[o+5] = -0.2 * a * w2;
    }
    ep.fill(0); al.fill(0);
    let eqp = 0.0;
    for (let t = 0; t < NT; ++t) {
      const o = t * 6, to = t * 36;
      for (let k = 0; k < 6; ++k) et[k] = eps[o + k] - ep[k];
      const ev = et[0] + et[1] + et[2], em = ev / 3.0, p = K * ev;
      const d0 = et[0] - em, d1 = et[1] - em, d2 = -(d0 + d1);
      st[0] = 2*G*d0; st[1] = 2*G*d1; st[2] = 2*G*d2;
      st[3] = G*et[3]; st[4] = G*et[4]; st[5] = G*et[5];
      const ss = st[0]*st[0] + st[1]*st[1] + st[2]*st[2] + 2*(st[3]*st[3] + st[4]*st[4] + st[5]*st[5]);
      const sa = st[0]*al[0] + st[1]*al[1] + st[2]*al[2] + 2*(st[3]*al[3] + st[4]*al[4] + st[5]*al[5]);
      const aa = al[0]*al[0] + al[1]*al[1] + al[2]*al[2] + 2*(al[3]*al[3] + al[4]*al[4] + al[5]*al[5]);
      const et2 = ss + aa - 2 * sa;
      const qtr = Math.sqrt(1.5 * (et2 > 0 ? et2 : 0));
      const om0 = -expm1K(-del * eqp);
      const syCur = sy0 + H * eqp + Q * om0;
      const syp0 = H + Q * del * (1.0 - om0);
      const ftr = qtr - syCur;
      if (ftr <= 0.0) {
        sigs[o] = p + st[0]; sigs[o+1] = p + st[1]; sigs[o+2] = p + st[2];
        sigs[o+3] = st[3]; sigs[o+4] = st[4]; sigs[o+5] = st[5];
        tans.fill(0, to, to + 36);
        const diag = K + (4.0 / 3.0) * G, off = K - (2.0 / 3.0) * G;
        tans[to] = diag; tans[to+1] = off; tans[to+2] = off;
        tans[to+6] = off; tans[to+7] = diag; tans[to+8] = off;
        tans[to+12] = off; tans[to+13] = off; tans[to+14] = diag;
        tans[to+21] = G; tans[to+28] = G; tans[to+35] = G;
        eqs[t] = eqp; diss[t] = 0.0;
      } else {
        const sc = qtr > sy0 ? qtr : sy0, tol = 1e-15 * sc;
        let lo = 0.0, hi = s15 * (Math.sqrt(ss) + Math.sqrt(aa)) / (3.0 * G);
        let dg = ftr / (3.0 * G + ck + syp0);
        if (!(dg > lo && dg < hi)) dg = 0.5 * hi;
        for (let it = 0; it < 64; ++it) {
          const th = 1.0 / (1.0 + gk * dg), th2 = th * th;
          const xi2 = ss + th2 * aa - 2.0 * th * sa;
          const xi = xi2 > 0 ? Math.sqrt(xi2) : 0.0;
          const ep1 = eqp + dg, om = -expm1K(-del * ep1);
          const sy = sy0 + H * ep1 + Q * om, syp = H + Q * del * (1.0 - om);
          const res = s15 * xi - (3.0 * G + ck * th) * dg - sy;
          if (Math.abs(res) <= tol || (hi - lo) <= 1e-15 * (1.0 + dg)) break;
          if (res > 0) lo = dg; else hi = dg;
          const xia = sa - th * aa;
          const dxi = xi > 0 ? s15 * gk * th2 * xia / xi : 0.0;
          const dres = dxi - (3.0 * G + ck * th2 + syp);
          const cand = dres < -1e-30 ? dg - res / dres : 0.5 * (lo + hi);
          dg = (cand > lo && cand < hi) ? cand : 0.5 * (lo + hi);
        }
        const th = 1.0 / (1.0 + gk * dg), th2 = th * th;
        x[0] = st[0] - th * al[0]; x[1] = st[1] - th * al[1]; x[2] = -(x[0] + x[1]);
        x[3] = st[3] - th * al[3]; x[4] = st[4] - th * al[4]; x[5] = st[5] - th * al[5];
        const xi = Math.sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2] + 2*(x[3]*x[3] + x[4]*x[4] + x[5]*x[5]));
        const ixi = 1.0 / xi;
        for (let k = 0; k < 6; ++k) n[k] = x[k] * ixi;
        const na = n[0]*al[0] + n[1]*al[1] + n[2]*al[2] + 2*(n[3]*al[3] + n[4]*al[4] + n[5]*al[5]);
        for (let k = 0; k < 6; ++k) ap[k] = al[k] - na * n[k];
        const ep1 = eqp + dg, om1 = -expm1K(-del * ep1);
        const sy1 = sy0 + H * ep1 + Q * om1, syp1 = H + Q * del * (1.0 - om1);
        const den = 3.0 * G + ck * th2 + syp1 - s15 * gk * th2 * na;
        const fac = s6 * G * dg / xi;
        const b1 = 2.0 * G * (1.0 - fac), b2 = 2.0 * G * (fac - 3.0 * G / den);
        const b3 = -6.0 * G * G * dg * gk * th2 / (xi * den);
        for (let i = 0; i < 6; ++i) {
          for (let j = 0; j < 6; ++j) {
            let base = 0.0;
            if (i < 3 && j < 3) base = K + b1 * (i === j ? 0.6666666666666666 : -0.3333333333333333);
            else if (i === j) base = 0.5 * b1;
            tans[to + i * 6 + j] = base + b2 * n[i] * n[j] + b3 * ap[i] * n[j];
          }
        }
        const c15 = s15 * dg, c6 = s6 * dg;
        ep[0] += c15 * n[0]; ep[1] += c15 * n[1]; ep[2] = -(ep[0] + ep[1]);
        ep[3] += c6 * n[3]; ep[4] += c6 * n[4]; ep[5] += c6 * n[5];
        const ckd = s23 * ck * dg;
        al[0] = th * (al[0] + ckd * n[0]); al[1] = th * (al[1] + ckd * n[1]); al[2] = -(al[0] + al[1]);
        al[3] = th * (al[3] + ckd * n[3]); al[4] = th * (al[4] + ckd * n[4]); al[5] = th * (al[5] + ckd * n[5]);
        eqp = ep1;
        const ds = s6 * G * dg;
        sigs[o] = p + st[0] - ds * n[0]; sigs[o+1] = p + st[1] - ds * n[1]; sigs[o+2] = p + st[2] - ds * n[2];
        sigs[o+3] = st[3] - ds * n[3]; sigs[o+4] = st[4] - ds * n[4]; sigs[o+5] = st[5] - ds * n[5];
        const aln2 = al[0]*al[0] + al[1]*al[1] + al[2]*al[2] + 2*(al[3]*al[3] + al[4]*al[4] + al[5]*al[5]);
        eqs[t] = eqp;
        diss[t] = dg * (sy1 + 1.5 * gk * aln2 / ck);
      }
    }
    h = hashVec(sigs, NT * 6, 1000.0, h);
    h = hashVec(tans, NT * 36, 10.0, h);
    h = hashVec(eqs, NT, 10000000.0, h);
    h = hashVec(diss, NT, 1000.0, h);
  }
  return h;
}

function dissCbb(x, e1) {
  if (x === 0.0) return 0.0;
  if (x < 0.05) {
    return x * (0.3333333333333333 + x * (-0.25 + x * (0.11666666666666667 +
      x * (-0.041666666666666664 + x * (0.012301587301587301 + x * (-0.003125 +
      x * (0.0006999559082892416 + x * -0.00014054232804232805)))))));
  }
  return (x - e1 - 0.5 * e1 * e1) / (x * x);
}

const VWS = new Float64Array([0.18, 0.16, 0.14, 0.11, 0.08, 0.06]);
const VTS = new Float64Array([0.005, 0.02, 0.08, 0.35, 1.5, 6.0]);

function viscoRun(NG, NT) {
  const G0 = 1000.0, K0 = 2500.0, gi = 0.27;
  const eps = new Float64Array(NT * 6), dts = new Float64Array(NT);
  const sigs = new Float64Array(NT * 6), tans = new Float64Array(NT * 36), diss = new Float64Array(NT);
  const s0Prev = new Float64Array(6), hb = new Float64Array(36), ns = new Float64Array(6), ds = new Float64Array(6);
  let h = 2166136261 >>> 0;

  for (let g = 0; g < NG; ++g) {
    const a = 0.005 + 0.0002 * (g % 20);
    for (let t = 0; t < NT; ++t) {
      const w1 = triWave((t + (g * 5) % 40) % 40);
      const w2 = triWave((t + 13 + (g * 9) % 40) % 40);
      const o = t * 6;
      eps[o] = a * w1; eps[o+1] = -0.4 * a * w1; eps[o+2] = 0.25 * a * w2;
      eps[o+3] = 0.8 * a * w2; eps[o+4] = -0.35 * a * w1; eps[o+5] = 0.45 * a * w2;
      dts[t] = 0.004 + 0.001 * ((t + g) % 7);
    }
    s0Prev.fill(0); hb.fill(0); tans.fill(0);
    for (let t = 0; t < NT; ++t) {
      const o = t * 6, to = t * 36, dt = dts[t];
      const e0 = eps[o], e1v = eps[o+1], e2v = eps[o+2], e3 = eps[o+3], e4 = eps[o+4], e5 = eps[o+5];
      const ev = e0 + e1v + e2v, em = ev / 3.0, p = K0 * ev;
      const d0 = e0 - em, d1 = e1v - em, d2 = -(d0 + d1);
      ns[0] = 2*G0*d0; ns[1] = 2*G0*d1; ns[2] = 2*G0*d2;
      ns[3] = G0*e3; ns[4] = G0*e4; ns[5] = G0*e5;
      for (let k = 0; k < 6; ++k) { ds[k] = ns[k] - s0Prev[k]; s0Prev[k] = ns[k]; }
      let s0 = p + gi*ns[0], s1 = p + gi*ns[1], s2 = p + gi*ns[2];
      let s3 = gi*ns[3], s4 = gi*ns[4], s5 = gi*ns[5];
      let geff = G0 * gi, dstep = 0.0;
      const dsd = ds[0]*ds[0] + ds[1]*ds[1] + ds[2]*ds[2] + 2*(ds[3]*ds[3] + ds[4]*ds[4] + ds[5]*ds[5]);
      for (let m = 0; m < 6; ++m) {
        const gm = VWS[m], x = dt / VTS[m];
        const e1 = -expm1K(-x), al = 1.0 - e1, bt = e1 / x, gb = gm * bt;
        const mo = m * 6;
        const h0 = hb[mo], h1 = hb[mo+1], h2 = hb[mo+2], h3 = hb[mo+3], h4 = hb[mo+4], h5 = hb[mo+5];
        const aa = h0*h0 + h1*h1 + h2*h2 + 2*(h3*h3 + h4*h4 + h5*h5);
        const ab = gm * (h0*ds[0] + h1*ds[1] + h2*ds[2] + 2*(h3*ds[3] + h4*ds[4] + h5*ds[5]));
        const bb = gm * gm * dsd;
        const caa = 0.5 * e1 * (2.0 - e1);
        const cab = (e1 * e1) / (2.0 * x);
        const cbb = dissCbb(x, e1);
        const dm = (caa * aa + 2.0 * cab * ab + cbb * bb) / (2.0 * G0 * gm);
        if (dm > 0.0) dstep += dm;
        const nh0 = al*h0 + gb*ds[0], nh1 = al*h1 + gb*ds[1], nh2 = -(nh0 + nh1);
        const nh3 = al*h3 + gb*ds[3], nh4 = al*h4 + gb*ds[4], nh5 = al*h5 + gb*ds[5];
        hb[mo] = nh0; hb[mo+1] = nh1; hb[mo+2] = nh2; hb[mo+3] = nh3; hb[mo+4] = nh4; hb[mo+5] = nh5;
        s0 += nh0; s1 += nh1; s2 += nh2; s3 += nh3; s4 += nh4; s5 += nh5;
        geff += G0 * gb;
      }
      sigs[o] = s0; sigs[o+1] = s1; sigs[o+2] = s2; sigs[o+3] = s3; sigs[o+4] = s4; sigs[o+5] = s5;
      const diag = K0 + 1.3333333333333333 * geff, off = K0 - 0.6666666666666666 * geff;
      tans[to] = diag; tans[to+1] = off; tans[to+2] = off;
      tans[to+6] = off; tans[to+7] = diag; tans[to+8] = off;
      tans[to+12] = off; tans[to+13] = off; tans[to+14] = diag;
      tans[to+21] = geff; tans[to+28] = geff; tans[to+35] = geff;
      diss[t] = dstep;
    }
    h = hashVec(sigs, NT * 6, 10000.0, h);
    h = hashVec(tans, NT * 36, 100.0, h);
    h = hashVec(diss, NT, 100000.0, h);
  }
  return h;
}

// Warm up V8 TurboFan with >= 500 invocations per kernel before timing.
let warm = 0;
for (let i = 0; i < 500; ++i) {
  warm ^= ogdenBatch(10);
  warm ^= j2Run(1, 20);
  warm ^= viscoRun(1, 20);
}
warm ^= ogdenBatch(5000) ^ j2Run(50, 200) ^ viscoRun(100, 500);
warm ^= ogdenBatch(5000) ^ j2Run(50, 200) ^ viscoRun(100, 500);
warm ^= ogdenBatch(5000) ^ j2Run(50, 200) ^ viscoRun(100, 500);
if (!Number.isFinite(warm)) throw Error('warmup failed');

const t0 = performance.now();
const h1 = ogdenBatch(5000);
const t1 = performance.now();
const h2 = j2Run(50, 200);
const t2 = performance.now();
const h3 = viscoRun(100, 500);
const t3 = performance.now();
console.log(
  Math.round((t1 - t0) * 1e6),
  Math.round((t2 - t1) * 1e6),
  Math.round((t3 - t2) * 1e6),
  h1 >>> 0, h2 >>> 0, h3 >>> 0
);
