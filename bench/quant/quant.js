'use strict';
// bench/quant/quant.js: Node.js arm of bench/quant, a line-by-line port of the exp.sobol, exp.pde_fd and exp.quant
// algorithms with the same operation order as the Alien and C arms (Sobol integers stay below 2^32 via >>> 0).
// Usage: node quant.js asian|psor|iv
const maxF = (x, y) => (x > y ? x : y);
const minF = (x, y) => (x < y ? x : y);
const absF = (x) => (x < 0.0 ? 0.0 - x : x);
const finiteF = (x) => x - x === 0.0;

function pow2(n) {
  let acc = 1.0;
  for (;;) {
    if (n > 59) { acc = acc * 5.764607523034235e+17; n -= 59; }
    else if (n < -59) { acc = acc * 1.734723475976807e-18; n += 59; }
    else if (n >= 0) return acc * 2 ** n;
    else return acc / 2 ** (-n);
  }
}
function scale2(y, k) {
  if (y === 0.0 || !(y - y === 0.0)) return y;
  for (let left = 2; ; left--) {
    if (k > 1023 && left > 0) { y = y * 8.98846567431158e+307; k -= 1023; }
    else if (k < -1022 && left > 0) { y = y * 2.004168360008973e-292; k += 969; }
    else if (k > 1023) return y * pow2(1023);
    else if (k < -1022) return y * pow2(-1022);
    else return y * pow2(k);
  }
}
function expKernel(hi, lo) {
  const r = hi - lo;
  const t2 = r * r;
  const p = (1.66666666666666019037e-01 + (t2 * (-2.77777777770155933842e-03 + (t2 * (6.61375632143793436117e-05 + (t2 * (-1.65339022054652515390e-06 + (t2 * 4.13813679705723846039e-08))))))));
  const c = r - t2 * p;
  return 1.0 - ((lo - (r * c) / (2.0 - c)) - hi);
}
function expReduced(x) {
  if (!(x === x)) return x;
  if (x > 7.09782712893383973096e+02) return Infinity;
  if (x < -7.45133219101941108420e+02) return 0.0;
  const u = x * 1.4426950408889634;
  const k = x < 0.0 ? Math.trunc(u - 0.5) : Math.trunc(u + 0.5);
  return scale2(expKernel(x - k * 6.93147180369123816490e-01, k * 1.90821492927058770002e-10), k);
}
function qexp(x) {
  const a = absF(x);
  if (!(a < 0.3465)) return expReduced(x);
  if (a < 3.725290298461914e-09) return 1.0 + x;
  return expKernel(x, 0.0);
}
function logPoly(m, dk) {
  const f = m - 1.0;
  const s = f / (2.0 + f);
  const s2 = s * s;
  const s4 = s2 * s2;
  const t1 = s2 * (6.666666666666735130e-01 + s4 * (2.857142874366239149e-01 + s4 * (1.818357216161805012e-01 + s4 * 1.479819860511658591e-01)));
  const t2 = s4 * (3.999999999940941908e-01 + s4 * (2.222219843214978396e-01 + s4 * 1.531383769920937332e-01));
  const hfsq = (0.5 * f) * f;
  return dk * 6.93147180369123816490e-01 - ((hfsq - (s * (hfsq + (t1 + t2)) + dk * 1.90821492927058770002e-10)) - f);
}
function logScale(m, dk) {
  for (;;) {
    if (!(m < 4294967296.0)) { m = m * 2.3283064365386963e-10; dk = dk + 32.0; }
    else if (m < 2.3283064365386963e-10) { m = m * 4294967296.0; dk = dk - 32.0; }
    else if (!(m < 256.0)) { m = m * 0.00390625; dk = dk + 8.0; }
    else if (m < 0.00390625) { m = m * 256.0; dk = dk - 8.0; }
    else if (!(m < 2.0)) { m = m * 0.5; dk = dk + 1.0; }
    else if (m < 1.0) { m = m * 2.0; dk = dk - 1.0; }
    else if (!(m < 1.4142135623730951)) return logPoly(m * 0.5, dk + 1.0);
    else return logPoly(m, dk);
  }
}
function qlog(x) {
  if (!(x > 0.0)) return x === 0.0 ? -Infinity : NaN;
  if (x > 1.7976931348623157e+308) return x;
  if (x === 1.0) return 0.0;
  return logScale(x, 0.0);
}
function vhi(x) { const c = 134217729.0 * x; return c - (c - x); }

function erfSmallRatio(z) { return ((1.28379167095512558561e-01 + (z * (-3.25042107247001499370e-01 + (z * (-2.84817495755985104766e-02 + (z * (-5.77027029648944159157e-03 + (z * -2.37630166566501626084e-05)))))))) / (1.0 + (z * (3.97917223959155352819e-01 + (z * (6.50222499887672944485e-02 + (z * (5.08130628187576562776e-03 + (z * (1.32494738004321644526e-04 + (z * -3.96022827877536812320e-06))))))))))); }
function erfMidRatio(s) { return ((-2.36211856075265944077e-03 + (s * (4.14856118683748331666e-01 + (s * (-3.72207876035701323847e-01 + (s * (3.18346619901161753674e-01 + (s * (-1.10894694282396677476e-01 + (s * (3.54783043256182359371e-02 + (s * -2.16637559486879084300e-03)))))))))))) / (1.0 + (s * (1.06420880400844228286e-01 + (s * (5.40397917702171048937e-01 + (s * (7.18286544141962662868e-02 + (s * (1.26171219808761642112e-01 + (s * (1.36370839120290507362e-02 + (s * 1.19844998467991074170e-02))))))))))))); }
function erfcNearRatio(s) { return ((-9.86494403484714822705e-03 + (s * (-6.93858572707181764372e-01 + (s * (-1.05586262253232909814e+01 + (s * (-6.23753324503260060396e+01 + (s * (-1.62396669462573470355e+02 + (s * (-1.84605092906711035994e+02 + (s * (-8.12874355063065934246e+01 + (s * -9.81432934416914548592e+00)))))))))))))) / (1.0 + (s * (1.96512716674392571292e+01 + (s * (1.37657754143519042600e+02 + (s * (4.34565877475229228821e+02 + (s * (6.45387271733267880336e+02 + (s * (4.29008140027567833386e+02 + (s * (1.08635005541779435134e+02 + (s * (6.57024977031928170135e+00 + (s * -6.04244152148580987438e-02))))))))))))))))); }
function erfcFarRatio(s) { return ((-9.86494292470009928597e-03 + (s * (-7.99283237680523006574e-01 + (s * (-1.77579549177547519889e+01 + (s * (-1.60636384855821916062e+02 + (s * (-6.37566443368389627722e+02 + (s * (-1.02509513161107724954e+03 + (s * -4.83519191608651397019e+02)))))))))))) / (1.0 + (s * (3.03380607434824582924e+01 + (s * (3.25792512996573918826e+02 + (s * (1.53672958608443695994e+03 + (s * (3.19985821950859553908e+03 + (s * (2.55305040643316442583e+03 + (s * (4.74528541206955367215e+02 + (s * -2.24409524465858183362e+01))))))))))))))); }
function erfSmall(t) { return t + t * erfSmallRatio(t * t); }
function erfcSmall(x) {
  if (x < 1.3877787807814457e-17) return 1.0 - x;
  if (x < 0.25) return 1.0 - erfSmall(x);
  if (x < 0.84375) return 0.5 - (x * erfSmallRatio(x * x) + (x - 0.5));
  return (1.0 - 8.45062911510467529297e-01) - erfMidRatio(x - 1.0);
}
function tailRatio(a) {
  const s = 2.0 / (a * a);
  return a < 4.040610178208843 ? erfcNearRatio(s) : erfcFarRatio(s);
}
function lowerTailFar(a) {
  const ah = vhi(a);
  const al = a - ah;
  const b = 0.0 - al * (ah + 0.5 * al);
  const e1 = qexp((-0.5 * ah) * ah - 0.5625);
  const e2 = qexp(tailRatio(a) + b);
  return ((0.7071067811865476 / a) * e1) * e2;
}
function lowerTail(a) {
  if (!(a < 1.7677669529663689)) return a > 38.5 ? 0.0 : lowerTailFar(a);
  return 0.5 * erfcSmall(a * 0.7071067811865476);
}
function normPdf(x) {
  const a = absF(x);
  if (!(x === x)) return x;
  if (a > 40.0) return 0.0;
  if (a < 1.0) return 0.3989422804014327 * qexp((-0.5 * a) * a);
  const ah = vhi(a);
  const al = a - ah;
  const b = 0.0 - al * (ah + 0.5 * al);
  const eb = 1.0 + b * (1.0 + b * (0.5 + b * 0.16666666666666666));
  return (0.3989422804014327 * qexp((-0.5 * ah) * ah)) * eb;
}
function normCdf(x) {
  if (!(x === x)) return x;
  if (x < 0.0) return lowerTail(0.0 - x);
  return 1.0 - lowerTail(x);
}
function acklamCenter(q) {
  const u = q - 0.5;
  const r = u * u;
  return (((2.506628277459239e+00 + (r * (-3.066479806614716e+01 + (r * (1.383577518672690e+02 + (r * (-2.759285104469687e+02 + (r * (2.209460984245205e+02 + (r * -3.969683028665376e+01)))))))))) * u) / (1.0 + (r * (-1.328068155288572e+01 + (r * (6.680131188771972e+01 + (r * (-1.556989798598866e+02 + (r * (1.615858368580409e+02 + (r * -5.447609879822406e+01)))))))))));
}
function acklamTail(r) { return ((2.938163982698783e+00 + (r * (4.374664141464968e+00 + (r * (-2.549732539343734e+00 + (r * (-2.400758277161838e+00 + (r * (-3.223964580411365e-01 + (r * -7.784894002430293e-03)))))))))) / (1.0 + (r * (3.754408661907416e+00 + (r * (2.445134137142996e+00 + (r * (3.224671290700398e-01 + (r * 7.784695709041462e-03))))))))); }
function halleyTail(x, lq) {
  const a = 0.0 - x;
  const ah = vhi(a);
  const al = a - ah;
  const b = 0.0 - al * (ah + 0.5 * al);
  const pre = 0.7071067811865476 / a;
  const rs = tailRatio(a);
  const lphi = (-0.5 * ah) * ah + ((qlog(pre) - 0.5625) + (rs + b));
  const g = lphi - lq;
  const m = (pre / 0.3989422804014327) * qexp(rs - 0.5625);
  return x - (g * m) / (1.0 + (g * (x * m + 1.0)) * 0.5);
}
function halleyCenter(x, q) {
  const e = q < 0.25 ? lowerTail(0.0 - x) - q : -0.5 * erfSmall((0.0 - x) * 0.7071067811865476) - (q - 0.5);
  const u = e / normPdf(x);
  return x - u / (1.0 + (x * u) * 0.5);
}
function lowerQuantile(q) {
  if (q < 0.02425) {
    const lq = qlog(q);
    return halleyTail(acklamTail(Math.sqrt(-2.0 * lq)), lq);
  }
  return halleyCenter(acklamCenter(q), q);
}
function normInvCdf(p) {
  if (!(p > 0.0 && p < 1.0)) return p === 0.0 ? -Infinity : (p === 1.0 ? Infinity : NaN);
  if (!(p > 0.5)) return lowerQuantile(p);
  return 0.0 - lowerQuantile(1.0 - p);
}

const JK = [1, 0, 1, 2, 1, 1, 3, 3, 1, 1, 3, 1, 3, 2, 1, 1, 1, 4, 1, 1, 1, 3, 3, 4, 4, 1, 3, 5, 13,
  5, 2, 1, 1, 5, 5, 17, 5, 4, 1, 1, 5, 5, 5, 5, 7, 1, 1, 7, 11, 19, 5, 11, 1, 1, 5, 1, 1, 5, 13, 1, 1, 1, 3, 11,
  5, 14, 1, 3, 5, 5, 31, 6, 1, 1, 3, 3, 9, 7, 49, 6, 13, 1, 1, 1, 15, 21, 21, 6, 16, 1, 3, 1, 13, 27, 49,
  6, 19, 1, 1, 1, 15, 7, 5, 6, 22, 1, 3, 1, 15, 13, 25, 6, 25, 1, 1, 5, 5, 19, 61, 7, 1, 1, 3, 7, 11, 23, 15, 103,
  7, 4, 1, 3, 7, 13, 13, 15, 69];
function sobolDirs(dim) {
  const v = new Array(dim * 32).fill(0);
  for (let k = 1; k <= 32; k++) v[k - 1] = 2 ** (32 - k);
  let off = 0;
  for (let j = 1; j < dim; j++) {
    const s = JK[off], a = JK[off + 1], base = j * 32;
    for (let k = 1; k <= 32; k++) {
      if (k <= s) { v[base + k - 1] = JK[off + 2 + k - 1] * 2 ** (32 - k); continue; }
      const w = v[base + (k - s) - 1];
      let acc = (w ^ (w >>> s)) >>> 0;
      for (let i = 1; i < s; i++) if (((a >> ((s - 1) - i)) & 1) === 1) acc = (acc ^ v[base + k - (i + 1)]) >>> 0;
      v[base + k - 1] = acc;
    }
    off += 2 + s;
  }
  return v;
}
function grayBit(n) { let c = 0; while ((n & 1) === 1) { n = n >>> 1; c++; } return c; }
function stateAt(dirs, dim, index, x) {
  const g = (index ^ (index >>> 1)) >>> 0;
  for (let j = 0; j < dim; j++) {
    let acc = 0, gg = g;
    for (let k = 0; gg !== 0; k++, gg = gg >>> 1) if ((gg & 1) === 1) acc = (acc ^ dirs[j * 32 + k]) >>> 0;
    x[j] = acc;
  }
}
const sliceStart = (c, nc, n) => Math.floor(n / nc) * c + Math.floor(((n % nc) * c) / nc);
function runSlices(fn, n, nc) {
  let a = 0.0, b = 0.0;
  for (let c = 0; c < nc; c++) {
    const r = fn(sliceStart(c, nc, n), sliceStart(c + 1, nc, n));
    a = a + r[0]; b = b + r[1];
  }
  return [a, b];
}

function bridgePlan(n) {
  const mp = new Array(21).fill(0), ints = new Array(63).fill(0), reals = new Float64Array(63);
  mp[n - 1] = 1;
  ints[0] = n - 1;
  reals[2] = Math.sqrt(n);
  let j0 = 0;
  for (let i = 1; i < n; i++) {
    let j = j0; while (mp[j] !== 0) j++;
    let k = j; while (mp[k] === 0) k++;
    const l = j + (((k - 1) - j) >> 1);
    const tl = l + 1, tk = k + 1, tj = j;
    const lw = (tk - tl) / (tk - tj), rw = (tl - tj) / (tk - tj), sd = Math.sqrt(((tl - tj) * (tk - tl)) / (tk - tj));
    j0 = k + 1 >= n ? 0 : k + 1;
    mp[l] = i;
    ints[3 * i] = l; ints[3 * i + 1] = j; ints[3 * i + 2] = k;
    reals[3 * i] = lw; reals[3 * i + 1] = rw; reals[3 * i + 2] = sd;
  }
  return { ints, reals };
}
function asianSlice(A, a, b) {
  const n = A.n, st = new Array(n).fill(0), ws = new Float64Array(2 * n);
  let s1 = 0.0, s2 = 0.0;
  if (a >= b) return [0.0, 0.0];
  stateAt(A.dirs, n, a, st);
  for (let idx = a; idx < b; idx++) {
    for (let j = 0; j < n; j++) ws[j] = normInvCdf((st[j] + A.half) * 2.3283064365386963e-10);
    for (let i = 0; i < n; i++) {
      const l = A.ints[3 * i], j = A.ints[3 * i + 1], k = A.ints[3 * i + 2];
      const zi = A.reals[3 * i + 2] * ws[i];
      const w = i === 0 ? zi : (j === 0 ? A.reals[3 * i + 1] * ws[n + k] + zi
        : (A.reals[3 * i] * ws[n + (j - 1)] + A.reals[3 * i + 1] * ws[n + k]) + zi);
      ws[n + l] = w;
    }
    let x = A.s, ax = 0.0, wprev = 0.0;
    for (let j = 0; j < n; j++) {
      const w = ws[n + j];
      const dw = A.vdt * (w - wprev);
      x = x * qexp(A.mdt + dw);
      ax = ax + x;
      wprev = w;
    }
    const val = maxF(ax / n - A.k, 0.0);
    s1 = s1 + val; s2 = s2 + val * val;
    if (idx + 1 < b) { const c = grayBit(idx); for (let j = 0; j < n; j++) st[j] = (st[j] ^ A.dirs[j * 32 + c]) >>> 0; }
  }
  return [s1, s2];
}
function asian() {
  const s = 100.0, k = 100.0, tau = 1.0, r = 0.05, q = 0.02, sigma = 0.2, steps = 12, paths = 524288;
  const dt = tau / steps;
  let m = 0, p = 1; while (p < paths) { m++; p *= 2; }
  const plan = bridgePlan(steps);
  const A = { n: steps, s, k, mdt: ((r - q) - 0.5 * (sigma * sigma)) * dt, vdt: sigma * Math.sqrt(dt), half: 2 ** (31 - m),
    dirs: sobolDirs(steps), ints: plan.ints, reals: plan.reals };
  const sums = runSlices((a, b) => asianSlice(A, a, b), paths, paths < 64 ? paths : 64);
  return qexp(0.0 - r * tau) * (sums[0] / paths);
}

function psor() {
  const s = 100.0, k = 100.0, tau = 1.0, r = 0.05, q = 0.02, sigma = 0.2, space = 200, steps = 2000;
  const m = space + space % 2, i0 = m / 2;
  const sdv = sigma * Math.sqrt(tau);
  const drift = absF(((r - q) - 0.5 * (sigma * sigma)) * tau);
  const z = maxF(maxF(5.0 * sdv, absF(qlog(k / s)) + 3.0 * sdv), drift + 4.0 * sdv);
  const dx = (2.0 * z) / m, xmin = qlog(s) - z;
  const nu = 0.5 * (sigma * sigma), mu = (r - q) - nu;
  const halfMu = 0.5 * (absF(mu) * dx);
  let nf = nu;
  if (halfMu > nu) { const e = qexp((-2.0 * halfMu) / nu); nf = halfMu * ((1.0 + e) / (1.0 - e)); }
  const fit = nf > nu;
  const lo = nf / (dx * dx) - mu / (2.0 * dx), up = nf / (dx * dx) + mu / (2.0 * dx);
  const di = fit ? (0.0 - (lo + up)) - r : (-2.0 * nu) / (dx * dx) - r;
  const tol = 1e-12 * maxF(1.0, k), dt = tau / steps, theta = fit ? 1.0 : 0.5;
  if (!((theta * dt) * (0.0 - r) < 1.0)) throw new Error('pde: time step too large for the negative rate');
  const v = new Float64Array(m + 1), ob = new Float64Array(m + 1), wk = new Float64Array(m + 1), sv = new Float64Array(m + 1);
  const eh = qexp(0.5 * dx), lk = qlog(k);
  for (let i = 0; i <= m; i++) sv[i] = s * qexp((i - i0) * dx);
  for (let i = 0; i <= m; i++) {
    const si = sv[i], x = xmin + i * dx, xl = x - 0.5 * dx, xr = x + 0.5 * dx, sl = si / eh, sr = si * eh;
    let c;
    if (!(xl < lk)) c = 0.0; else if (!(xr > lk)) c = k - (sr - sl) / dx; else c = ((k * (lk - xl)) - (k - sl)) / dx;
    v[i] = c;
    ob[i] = maxF(k - si, 0.0);
  }
  const s0 = sv[0];
  const thetas = [theta, 1.0], hs = [dt, 0.5 * dt], sub = [0, 0], dia = [0, 0], sup = [0, 0], w = [0, 0], om = [0, 0];
  for (let t = 0; t < 2; t++) {
    const th = thetas[t], h = hs[t];
    sub[t] = 0.0 - (th * h) * lo; dia[t] = 1.0 - (th * h) * di; sup[t] = 0.0 - (th * h) * up;
    const rho = sub[t] * sup[t] > 0.0 ? (2.0 * Math.sqrt(sub[t] * sup[t])) / dia[t] : 0.0;
    om[t] = (rho > 0.0 && rho < 1.0) ? 2.0 / (1.0 + Math.sqrt(1.0 - rho * rho)) : 1.0;
    w[t] = (1.0 - th) * h;
  }
  let sweeps = 0;
  for (let n = 0; n < steps; n++) {
    const cap = 64 * steps + 1000, lim = Math.floor(268435456 / m);
    const budget = (cap < lim ? cap : lim) - sweeps;
    const taun = (n + 1) * dt, half = taun - 0.5 * dt;
    const parts = n < 2 ? 2 : 1, t = n < 2 ? 1 : 0;
    let used = 0.0;
    for (let ph = 0; ph < parts; ph++) {
      const tt = parts === 2 ? (ph === 0 ? half : taun) : taun;
      for (let i = 1; i < m; i++) wk[i] = v[i] + w[t] * ((lo * v[i - 1] + di * v[i]) + up * v[i + 1]);
      const fwd = maxF(k * qexp(0.0 - r * tt) - s0 * qexp(0.0 - q * tt), 0.0);
      v[0] = maxF(fwd, k - s0);
      v[m] = 0.0;
      let it = 0, u;
      for (;;) {
        let err = 0.0;
        for (let i = 1; i < m; i++) {
          const vi = v[i];
          const gs = ((wk[i] - sub[t] * v[i - 1]) - sup[t] * v[i + 1]) / dia[t];
          const vn = maxF(ob[i], vi + om[t] * (gs - vi));
          const d = absF(vn - vi);
          v[i] = vn;
          err = (d > err || !(d === d)) ? d : err;
        }
        if (!(err === err)) { u = -1.0; break; }
        if (!(err > tol)) { u = it + 1; break; }
        if (it + 1 >= budget || it >= 1000) { u = -1.0; break; }
        it++;
      }
      if (u < 0.0) throw new Error('PSOR budget exhausted');
      used = used + u;
    }
    sweeps += used;
  }
  return maxF(v[i0], 0.0);
}

function logRatio(a, b) {
  const x = a / b;
  return (x > 2.2250738585072014e-308 && x < 1.7976931348623157e+308) ? qlog(x) : qlog(a) - qlog(b);
}
// erf for |x| < 0.84375, the only range black reaches (|d| < 0.25, so |d / sqrt 2| < 0.18).
function erfQ(x) { return erfSmall(x); }
function otmCall(a, b, d1, d2) { return maxF(a * normCdf(d1) - b * normCdf(d2), 0.0); }
function otmPut(a, b, d1, d2) { return maxF(b * normCdf(0.0 - d2) - a * normCdf(0.0 - d1), 0.0); }
function atmCall(a, b, d1, d2) {
  return 0.5 * (a - b) + 0.5 * (a * erfQ(d1 * 0.7071067811865476) - b * erfQ(d2 * 0.7071067811865476));
}
function black(call, a, b, lnfk, sd) {
  const d1 = lnfk / sd + 0.5 * sd, d2 = d1 - sd;
  if (absF(d1) < 0.25 && absF(d2) < 0.25) {
    const c = atmCall(a, b, d1, d2);
    return call ? maxF(c, maxF(a - b, 0.0)) : maxF(c - (a - b), maxF(b - a, 0.0));
  }
  if (a > b) return call ? (a - b) + otmPut(a, b, d1, d2) : otmPut(a, b, d1, d2);
  if (call) return otmCall(a, b, d1, d2);
  return (b - a) + otmCall(a, b, d1, d2);
}
function blackScale(a, b, lnfk, sd) {
  const d1 = lnfk / sd + 0.5 * sd, d2 = d1 - sd;
  if (absF(d1) < 0.25 && absF(d2) < 0.25) {
    return 0.5 * absF(a - b) + 0.5 * (absF(a * erfQ(d1 * 0.7071067811865476)) + absF(b * erfQ(d2 * 0.7071067811865476)));
  }
  if (a > b) return (a - b) + (b * normCdf(0.0 - d2) + a * normCdf(0.0 - d1));
  return (b - a) + (a * normCdf(d1) + b * normCdf(d2));
}
function residual(p, sigma) {
  const sd = sigma * p.rt;
  const v = sd > 0.0 ? black(p.call, p.a, p.b, p.lnfk, sd) : (p.call ? maxF(p.a - p.b, 0.0) : maxF(p.b - p.a, 0.0));
  return v - p.target;
}
function brent(p, a, fa, b, fb, c, fc, d, e) {
  for (let n = 0; ; n++) {
    if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) { c = a; fc = fa; d = b - a; e = b - a; }
    if (absF(fc) < absF(fb)) { a = b; fa = fb; b = c; fb = fc; c = a; fc = fa; }
    const tol1 = 4.440892098500626e-16 * absF(b) + 1e-320, xm = 0.5 * (c - b);
    if (!(absF(xm) > tol1) || fb === 0.0 || n >= 200) return b;
    const interp = !(absF(e) < tol1) && absF(fa) > absF(fb);
    let pp = 0.0, qq = 1.0;
    if (interp) {
      const s = fb / fa;
      if (a === c) { pp = (2.0 * xm) * s; qq = 1.0 - s; }
      else {
        const qf = fa / fc, rf = fb / fc;
        pp = s * (((2.0 * xm) * qf) * (qf - rf) - (b - a) * (rf - 1.0));
        qq = ((qf - 1.0) * (rf - 1.0)) * (s - 1.0);
      }
    }
    const q0 = pp > 0.0 ? 0.0 - qq : qq, p0 = absF(pp);
    const accept = interp && (2.0 * p0 < minF((3.0 * xm) * q0 - absF(tol1 * q0), absF(e * q0)));
    const d2 = accept ? p0 / q0 : xm, e2 = accept ? d : xm;
    const bn = b + (absF(d2) > tol1 ? d2 : (xm < 0.0 ? 0.0 - tol1 : tol1));
    a = b; fa = fb; b = bn; fb = residual(p, bn); d = d2; e = e2;
  }
}
function halley(p, sigma, lo, hi) {
  for (let n = 0; ; n++) {
    const sd = sigma * p.rt;
    const d1 = p.lnfk / sd + 0.5 * sd, d2 = d1 - sd;
    const f = residual(p, sigma);
    const vega = (p.a * normPdf(d1)) * p.rt;
    const lo2 = f < 0.0 ? sigma : lo, hi2 = f > 0.0 ? sigma : hi;
    const dn = f / vega;
    const corr = 1.0 - (0.5 * dn) * ((d1 * d2) / sigma);
    const step = (corr > 0.5 && corr < 2.0) ? dn / corr : dn;
    const cand = sigma - step;
    const next = (cand > lo2 && cand < hi2) ? cand : 0.5 * (lo2 + hi2);
    if (f === 0.0) return sigma;
    if (!(absF(next - sigma) > 1e-15 * next)) return next;
    if (n >= 60) {
      const flo = residual(p, lo2), fhi = residual(p, hi2);
      return brent(p, lo2, flo, hi2, fhi, lo2, flo, hi2 - lo2, hi2 - lo2);
    }
    sigma = next; lo = lo2; hi = hi2;
  }
}
function impliedVol(call, s, k, tau, r, q, price) {
  const a = s * qexp(0.0 - q * tau), b = k * qexp(0.0 - r * tau);
  const lower = call ? maxF(a - b, 0.0) : maxF(b - a, 0.0), upper = call ? a : b;
  if (!(finiteF(a) && finiteF(b) && a > 0.0 && b > 0.0) || price < lower || !(price < upper) || price === lower) return 0.0;
  const p = { call, a, b, lnfk: logRatio(a, b), rt: Math.sqrt(tau), target: price };
  const x = absF(p.lnfk);
  const g0 = x > 1e-12 ? Math.sqrt((2.0 * x) / tau) : p.target / ((0.3989422804014327 * p.a) * p.rt);
  const g = !(g0 > 1e-300) ? 1e-300 : (g0 > 10.0 ? 10.0 : g0);
  let lo, hi;
  if (residual(p, g) > 0.0) { lo = 0.0; hi = g; }
  else { lo = g; hi = 2.0 * g; while (!(residual(p, hi) > 0.0 || hi > 16384.0)) { lo = hi; hi = 2.0 * hi; } }
  if (!(residual(p, hi) > 0.0)) return 0.0;
  const sigma = halley(p, (!(g < lo) && !(g > hi)) ? g : 0.5 * (lo + hi), lo, hi);
  if (!(finiteF(sigma) && sigma > 0.0)) return 0.0;
  if (absF(residual(p, sigma)) > 1e-9 * p.target + 1.4210854715202004e-14 * blackScale(p.a, p.b, p.lnfk, sigma * p.rt)) return 0.0;
  return sigma;
}
function bsValue(call, s, k, tau, r, q, sigma) {
  const a = s * qexp(0.0 - q * tau), b = k * qexp(0.0 - r * tau), sd = sigma * Math.sqrt(tau);
  if (!(tau > 0.0)) return call ? maxF(s - k, 0.0) : maxF(k - s, 0.0);
  if (!(sd > 0.0) || a === 0.0 || b === 0.0) return call ? maxF(a - b, 0.0) : maxF(b - a, 0.0);
  return black(call, a, b, logRatio(a, b), sd);
}
function ivCase(i) {
  const u = (((i * 7919) % 100000) + 0.5) / 100000.0;
  const v = (((i * 104729) % 99991) + 0.5) / 99991.0;
  const w = (((i * 15485863) % 99989) + 0.5) / 99989.0;
  const call = i % 2 === 0;
  const k = 100.0 * qexp(0.8 * u - 0.4), tau = 0.25 + 1.75 * v, sig = 0.1 + 0.5 * w;
  let price = bsValue(call, 100.0, k, tau, 0.03, 0.01, sig);
  if (!finiteF(price)) price = 0.0;
  return impliedVol(call, 100.0, k, tau, 0.03, 0.01, price);
}
function iv() {
  return runSlices((a, b) => { let acc = 0.0; for (let i = a; i < b; i++) acc = acc + ivCase(i); return [acc, 0.0]; }, 100000, 64)[0];
}

const wl = process.argv[2] || 'asian';
const t0 = process.hrtime.bigint();
const x = wl === 'psor' ? psor() : (wl === 'iv' ? iv() : asian());
const ms = Number(process.hrtime.bigint() - t0) / 1e6;
const dv = new DataView(new ArrayBuffer(8));
dv.setFloat64(0, x);
const bits = dv.getBigUint64(0).toString(16).padStart(16, '0');
const hwm = /VmHWM:\s*(\d+)/.exec(require('fs').readFileSync('/proc/self/status', 'utf8'));
console.log(`ms=${ms.toFixed(3)} sum=${bits} value=${x.toPrecision(17)} rss_kb=${hwm ? hwm[1] : 0}`);
