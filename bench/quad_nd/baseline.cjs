// bench/quad_nd/baseline.cjs -- Warmed Node.js arm for 6-language QAGS / QAWO / HCubature benchmark.
'use strict';

const EPS = 2.220446049250313e-16;
const UFLOW = 2.2250738585072014e-308;
const OFLOW = 1.7976931348623157e308;
const GM_L2 = 0.3585685828003181;
const GM_L4 = 0.9486832980505138;
const GM_L5 = 0.6882472016116853;

const COS24 = new Float64Array([
  1.0, 0.9914448613738104, 0.9659258262890683, 0.9238795325112867,
  0.8660254037844387, 0.7933533402912352, 0.7071067811865476, 0.6087614290087207,
  0.5, 0.38268343236508984, 0.25881904510252074, 0.13052619222005157, 0.0
]);
const XG15 = new Float64Array([
  0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
  0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
  0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
  0.207784955007898467600689403773245
]);
const WK15 = new Float64Array([
  0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
  0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
  0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
  0.204432940075298892414161999234649
]);
const WG15 = new Float64Array([
  0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
  0.381830050505118944950369775488975, 0.417959183673469387755102040816327
]);
const XG21 = new Float64Array([
  0.995657163025808080735527280689003, 0.973906528517171720077964012084452,
  0.930157491355708226001207180059508, 0.865063366688984510732096688423493,
  0.780817726586416897063717578345042, 0.679409568299024406234327365114874,
  0.562757134668604683339000099272694, 0.433395394129247190799265943165784,
  0.294392862701460198131126603103866, 0.148874338981631210884826001129720
]);
const WK21 = new Float64Array([
  0.011694638867371874278064396062192, 0.032558162307964727478818972459390,
  0.054755896574351996031381300244580, 0.075039674810919952767043140916190,
  0.093125454583697605535065465083366, 0.109387158802297641899210590325805,
  0.123491976262065851077958109831074, 0.134709217311473325928054001771707,
  0.142775938577060080797094273138717, 0.147739104901338491374841515972068
]);
const WG21 = new Float64Array([
  0.066671344308688137593568809893332, 0.149451349150580593145776339657697,
  0.219086362515982043995534934228163, 0.269266719309996355091226921569469,
  0.295524224714752870173892994651338
]);

function fnvVec(v) {
  let h = 2166136261 >>> 0;
  for (let i = 0; i < v.length; i++) {
    const s = v[i] * 1048576.0;
    const q = Math.trunc(s < 0.0 ? s - 0.5 : s + 0.5);
    const u = (q & 0xffffffff) >>> 0;
    h = Math.imul((h ^ u) >>> 0, 16777619) >>> 0;
  }
  return h >>> 0;
}

function qkError(err0, resasc, resabs) {
  let e1 = err0;
  if (resasc !== 0.0 && err0 !== 0.0) {
    const q = (200.0 * err0) / resasc;
    e1 = resasc * (q < 1.0 ? q * Math.sqrt(q) : 1.0);
  }
  const fl = 50.0 * EPS * resabs;
  if (resabs > UFLOW / (50.0 * EPS) && fl > e1) e1 = fl;
  return e1;
}

const gFV1 = new Float64Array(10);
const gFV2 = new Float64Array(10);
const gOut4 = new Float64Array(4);

function gk15Raw(f, a, b) {
  const c = 0.5 * a + 0.5 * b, h = 0.5 * b - 0.5 * a, dh = Math.abs(h);
  const fc = f(c);
  let resk = fc * 0.209482141084727828012999174891714;
  let resg = fc * WG15[3];
  let rabs = Math.abs(fc) * 0.209482141084727828012999174891714;
  for (let j = 0; j < 7; j++) {
    const u = h * XG15[j];
    const f1 = f(c - u), f2 = f(c + u);
    gFV1[j] = f1; gFV2[j] = f2;
    const s = f1 + f2;
    resk += WK15[j] * s;
    rabs += WK15[j] * (Math.abs(f1) + Math.abs(f2));
    if (j & 1) resg += WG15[j >> 1] * s;
  }
  const mean = 0.5 * resk;
  let rasc = 0.209482141084727828012999174891714 * Math.abs(fc - mean);
  for (let j = 0; j < 7; j++) rasc += WK15[j] * (Math.abs(gFV1[j] - mean) + Math.abs(gFV2[j] - mean));
  rabs *= dh; rasc *= dh;
  gOut4[0] = resk * h;
  gOut4[1] = qkError(Math.abs((resk - resg) * h), rasc, rabs);
  gOut4[2] = rabs; gOut4[3] = rasc;
}

function gk21Raw(f, a, b) {
  const c = 0.5 * a + 0.5 * b, h = 0.5 * b - 0.5 * a, dh = Math.abs(h);
  const fc = f(c);
  let resk = fc * 0.149445554002916905664936468389821;
  let resg = 0.0;
  let rabs = Math.abs(fc) * 0.149445554002916905664936468389821;
  for (let j = 0; j < 10; j++) {
    const u = h * XG21[j];
    const f1 = f(c - u), f2 = f(c + u);
    gFV1[j] = f1; gFV2[j] = f2;
    const s = f1 + f2;
    resk += WK21[j] * s;
    rabs += WK21[j] * (Math.abs(f1) + Math.abs(f2));
    if (j & 1) resg += WG21[j >> 1] * s;
  }
  const mean = 0.5 * resk;
  let rasc = 0.149445554002916905664936468389821 * Math.abs(fc - mean);
  for (let j = 0; j < 10; j++) rasc += WK21[j] * (Math.abs(gFV1[j] - mean) + Math.abs(gFV2[j] - mean));
  rabs *= dh; rasc *= dh;
  gOut4[0] = resk * h;
  gOut4[1] = qkError(Math.abs((resk - resg) * h), rasc, rabs);
  gOut4[2] = rabs; gOut4[3] = rasc;
}

const gWynn = new Float64Array(4); // [n, nres, res, err]
function wynnStep(ep, r3, n, nres) {
  const cur = ep[n - 1];
  if (n < 3) { gWynn[0] = n; gWynn[1] = nres; gWynn[2] = cur; gWynn[3] = OFLOW; return; }
  nres++;
  const newelm = (n - 1) >> 1;
  ep[n + 1] = cur; ep[n - 1] = OFLOW;
  const num = n; let k1 = n - 1;
  let bestR = cur, bestE = OFLOW, early = false;
  for (let i = 1; i <= newelm; i++) {
    const k2 = k1 - 1, k3 = k1 - 2;
    const res = ep[k1 + 2], e0 = ep[k3], e1 = ep[k2], e2 = res;
    const e1abs = Math.abs(e1);
    const d2 = e2 - e1, err2 = Math.abs(d2), tol2 = Math.max(Math.abs(e2), e1abs) * EPS;
    const d3 = e1 - e0, err3 = Math.abs(d3), tol3 = Math.max(e1abs, Math.abs(e0)) * EPS;
    if (err2 <= tol2 && err3 <= tol3) { bestR = res; bestE = err2 + err3; early = true; break; }
    const e3 = ep[k1]; ep[k1] = e1;
    const d1 = e1 - e3, err1 = Math.abs(d1), tol1 = Math.max(e1abs, Math.abs(e3)) * EPS;
    if (err1 <= tol1 || err2 <= tol2 || err3 <= tol3) { n = i + i - 1; break; }
    const ss = 1.0 / d1 + 1.0 / d2 - 1.0 / d3;
    if (!Number.isFinite(ss) || Math.abs(ss * e1) <= 1.0e-4) { n = i + i - 1; break; }
    const rn = e1 + 1.0 / ss;
    ep[k1] = rn; k1 -= 2;
    const er = err2 + Math.abs(rn - e2) + err3;
    if (er <= bestE) { bestE = er; bestR = rn; }
  }
  if (early) {
    gWynn[0] = n; gWynn[1] = nres; gWynn[2] = bestR; gWynn[3] = Math.max(bestE, 5.0 * EPS * Math.abs(bestR)); return;
  }
  if (n === 50) n = 49;
  let ib = (num & 1) === 0 ? 1 : 0;
  const ie = newelm + 1;
  for (let i = 0; i < ie; i++) { ep[ib] = ep[ib + 2]; ib += 2; }
  if (num !== n) { const off = num - n; for (let i = 0; i < n; i++) ep[i] = ep[off + i]; }
  let e0;
  if (nres < 4) { r3[nres - 1] = bestR; e0 = OFLOW; }
  else {
    e0 = Math.abs(bestR - r3[2]) + Math.abs(bestR - r3[1]) + Math.abs(bestR - r3[0]);
    r3[0] = r3[1]; r3[1] = r3[2]; r3[2] = bestR;
  }
  gWynn[0] = n; gWynn[1] = nres; gWynn[2] = bestR; gWynn[3] = Math.max(e0, 5.0 * EPS * Math.abs(bestR));
}

function heapPush4(buf, sz, a, b, v, e) {
  let pos = sz;
  buf[4 * pos] = a; buf[4 * pos + 1] = b; buf[4 * pos + 2] = v; buf[4 * pos + 3] = e;
  while (pos > 0) {
    const par = (pos - 1) >> 1;
    if (buf[4 * pos + 3] > buf[4 * par + 3]) {
      for (let k = 0; k < 4; k++) { const t = buf[4 * pos + k]; buf[4 * pos + k] = buf[4 * par + k]; buf[4 * par + k] = t; }
      pos = par;
    } else break;
  }
}

function heapDrop4(buf, sz) {
  const nsz = sz - 1;
  if (nsz === 0) return;
  for (let k = 0; k < 4; k++) buf[k] = buf[4 * nsz + k];
  let pos = 0;
  for (;;) {
    const l = 2 * pos + 1, r = l + 1;
    if (l >= nsz) break;
    const best = (r < nsz && buf[4 * r + 3] > buf[4 * l + 3]) ? r : l;
    if (buf[4 * best + 3] > buf[4 * pos + 3]) {
      for (let k = 0; k < 4; k++) { const t = buf[4 * pos + k]; buf[4 * pos + k] = buf[4 * best + k]; buf[4 * best + k] = t; }
      pos = best;
    } else break;
  }
}

function quadQags(f, a, b, atol, rtol, cap) {
  gk21Raw(f, a, b);
  const v0 = gOut4[0], e0 = gOut4[1];
  let ebnd = Math.max(atol, rtol * Math.abs(v0));
  if (e0 <= ebnd || cap <= 1) return v0;
  const buf = new Float64Array(cap * 4);
  const ep = new Float64Array(52), r3 = new Float64Array(3);
  buf[0] = a; buf[1] = b; buf[2] = v0; buf[3] = e0; ep[0] = v0;
  let area = v0, errsum = e0, resBest = v0, errBest = OFLOW;
  let erlarg = e0, ertest = ebnd, small = Math.abs(b - a) * 0.375;
  let n = 1, hsz = 1, dsz = 0, epN = 1, nres = 0, ktmin = 0, ir1 = 0, ir2 = 0, ir3 = 0, ierro = 0;
  let extrap = false, noext = false;
  for (;;) {
    let a1, b2, rOld, eOld;
    if (!noext && extrap) {
      let doExt = ierro >= 3 || erlarg <= ertest;
      if (!doExt) {
        let found = false;
        while (hsz > 0) {
          a1 = buf[0]; b2 = buf[1]; rOld = buf[2]; eOld = buf[3];
          heapDrop4(buf, hsz--);
          if (Math.abs(b2 - a1) > small) { found = true; break; }
          const dst = cap - dsz - 1;
          buf[4 * dst] = a1; buf[4 * dst + 1] = b2; buf[4 * dst + 2] = rOld; buf[4 * dst + 3] = eOld;
          dsz++;
        }
        if (!found) doExt = true;
      }
      if (doExt) {
        ep[epN++] = area;
        wynnStep(ep, r3, epN, nres);
        epN = gWynn[0]; nres = gWynn[1]; const reseps = gWynn[2], abseps = gWynn[3];
        ktmin++;
        if (ktmin > 5 && errBest < 1.0e-3 * errsum) break;
        if (Number.isFinite(reseps) && Number.isFinite(abseps) && abseps < errBest) {
          ktmin = 0; resBest = reseps; errBest = abseps;
          ertest = Math.max(atol, rtol * Math.abs(reseps));
          if (errBest <= ertest) return resBest;
        }
        if (epN === 1) noext = true;
        while (dsz > 0) {
          const src = cap - dsz;
          heapPush4(buf, hsz++, buf[4 * src], buf[4 * src + 1], buf[4 * src + 2], buf[4 * src + 3]);
          dsz--;
        }
        small *= 0.5; erlarg = errsum; extrap = false;
        continue;
      }
    } else {
      if (hsz === 0) break;
      a1 = buf[0]; b2 = buf[1]; rOld = buf[2]; eOld = buf[3];
      heapDrop4(buf, hsz--);
      if (!noext && n > 1 && Math.abs(b2 - a1) <= small) {
        const dst = cap - dsz - 1;
        buf[4 * dst] = a1; buf[4 * dst + 1] = b2; buf[4 * dst + 2] = rOld; buf[4 * dst + 3] = eOld;
        dsz++; extrap = true; continue;
      }
    }
    const mid = 0.5 * a1 + 0.5 * b2;
    if (mid === a1 || mid === b2 || Math.abs(b2 - a1) <= 100.0 * EPS * (Math.abs(a1) + Math.abs(b2)) + 1000.0 * UFLOW) {
      heapPush4(buf, hsz++, a1, b2, rOld, eOld); break;
    }
    gk21Raw(f, a1, mid); const v1 = gOut4[0], e1 = gOut4[1], sc1 = gOut4[3];
    gk21Raw(f, mid, b2); const v2 = gOut4[0], e2 = gOut4[1], sc2 = gOut4[3];
    const a12 = v1 + v2, e12 = e1 + e2;
    area += a12 - rOld; errsum = Math.max(0.0, errsum + e12 - eOld);
    if (sc1 !== e1 && sc2 !== e2 && Math.abs(rOld - a12) <= 1.0e-5 * Math.abs(a12) && e12 >= 0.99 * eOld) {
      if (extrap) ir2++; else ir1++;
    }
    if (n > 10 && e12 > eOld) ir3++;
    if (ir2 >= 5) ierro = 3;
    ebnd = Math.max(atol, rtol * Math.abs(area)); ertest = ebnd;
    erlarg = Math.max(0.0, erlarg - eOld);
    if (Math.abs(mid - a1) > small) erlarg += e12;
    heapPush4(buf, hsz++, a1, mid, v1, e1);
    heapPush4(buf, hsz++, mid, b2, v2, e2);
    n++;
    if (errsum <= ebnd || ir1 + ir2 >= 10 || ir3 >= 20 || n >= cap) break;
  }
  let sv = 0.0, se = 0.0;
  for (let i = 0; i < hsz; i++) { sv += buf[4 * i + 2]; se += buf[4 * i + 3]; }
  for (let i = cap - dsz; i < cap; i++) { sv += buf[4 * i + 2]; se += buf[4 * i + 3]; }
  return (Number.isFinite(resBest) && Number.isFinite(errBest) && errBest < se) ? resBest : sv;
}

function cos24At(idx) {
  const r = idx % 48;
  if (r <= 12) return COS24[r];
  if (r <= 24) return -COS24[24 - r];
  if (r <= 36) return -COS24[r - 24];
  return COS24[48 - r];
}

const tA = new Float64Array(48), tD = new Float64Array(48), tU1 = new Float64Array(48), tU2 = new Float64Array(48), tR = new Float64Array(48);
const tV2 = new Float64Array(48), tV1 = new Float64Array(48), gM = new Float64Array(25);
const gFE = new Float64Array(13), gFO = new Float64Array(12), gC24 = new Float64Array(25), gC12 = new Float64Array(13);

function solveTriAnchor(ap, p2, sp, cp, m1, m2, startM, vout) {
  const sz = 49 - startM;
  for (let idx = 0; idx < sz; idx++) {
    const m = idx + startM, k = 2 * m;
    tU2[idx] = 0.0;
    if (m === 1) {
      tA[idx] = 0.0; tD[idx] = 2.0 - p2 / 12.0; tU1[idx] = p2 / 24.0;
      tR[idx] = -4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0;
    } else {
      tA[idx] = p2 / (2.0 * (k - 1.0) * (k - 2.0));
      tD[idx] = 2.0 - p2 / (k * k - 1.0);
      tU1[idx] = p2 / (2.0 * (k + 1.0) * (k + 2.0));
      tR[idx] = -4.0 * cp / (k * k - 1.0) - 2.0 * ap * sp / ((k + 1.0) * ((k + 1.0) * (k + 1.0) - 1.0)) + 2.0 * ap * sp / ((k - 1.0) * ((k - 1.0) * (k - 1.0) - 1.0));
    }
  }
  if (startM === 2) tR[0] -= tA[0] * m2;
  tR[sz - 1] -= tU1[sz - 1] * (-2.0 * cp / (98.0 * 98.0 - 1.0));
  let mpiv = OFLOW;
  for (let i = 0; i < sz - 1; i++) {
    if (Math.abs(tA[i + 1]) > Math.abs(tD[i])) {
      let t = tD[i]; tD[i] = tA[i + 1]; tA[i + 1] = t;
      t = tU1[i]; tU1[i] = tD[i + 1]; tD[i + 1] = t;
      t = tU2[i]; tU2[i] = tU1[i + 1]; tU1[i + 1] = t;
      t = tR[i]; tR[i] = tR[i + 1]; tR[i + 1] = t;
    }
    if (Math.abs(tD[i]) < mpiv) mpiv = Math.abs(tD[i]);
    const fac = tD[i] === 0.0 ? 0.0 : tA[i + 1] / tD[i];
    tD[i + 1] -= fac * tU1[i]; tU1[i + 1] -= fac * tU2[i]; tR[i + 1] -= fac * tR[i];
  }
  if (Math.abs(tD[sz - 1]) < mpiv) mpiv = Math.abs(tD[sz - 1]);
  vout[sz - 1] = tR[sz - 1] / tD[sz - 1];
  vout[sz - 2] = (tR[sz - 2] - tU1[sz - 2] * vout[sz - 1]) / tD[sz - 2];
  for (let i = sz - 3; i >= 0; i--) vout[i] = (tR[i] - tU1[i] * vout[i + 1] - tU2[i] * vout[i + 2]) / tD[i];
  return mpiv;
}

function qawoMoments(p) {
  const ap = Math.abs(p), sp = Math.sin(ap), cp = Math.cos(ap), p2 = ap * ap;
  const m0 = 2.0 * sp / ap, m1 = 2.0 * (sp - ap * cp) / p2;
  const m2 = (2.0 * (p2 - 4.0) * sp + 8.0 * ap * cp) / (p2 * ap);
  gM[0] = m0; gM[1] = m1; gM[2] = m2;
  if (ap > 24.0) {
    for (let k = 2; k < 24; k++) {
      const k2m1 = k * k - 1.0;
      gM[k + 1] = (k & 1) ? (k + 1) * (gM[k - 1] / (k - 1) - (2.0 * gM[k] + 4.0 * sp / k2m1) / ap)
                          : (k + 1) * (gM[k - 1] / (k - 1) + (2.0 * gM[k] + 4.0 * cp / k2m1) / ap);
    }
  } else {
    const piv2 = solveTriAnchor(ap, p2, sp, cp, m1, m2, 2, tV2);
    const res2 = Math.abs((2.0 - p2 / 12.0) * m2 + (p2 / 24.0) * tV2[0] - (-4.0 * cp / 3.0 - ap * m1 - ap * sp / 12.0));
    let vsel = tV2, sm = 2;
    if (!(res2 <= 1.0e-10 && piv2 >= 1.0e-3)) {
      solveTriAnchor(ap, p2, sp, cp, m1, m2, 1, tV1);
      if (Math.abs(tV1[0] - m2) <= res2) { vsel = tV1; sm = 1; }
    }
    for (let i = 1; i <= 12; i++) gM[2 * i] = (i === 1 && sm === 2) ? m2 : vsel[i - sm];
    for (let i = 1; i < 12; i++) {
      const k = 2 * i + 1;
      gM[k] = -2.0 * sp / (k * k - 1.0) - 0.5 * ap * (gM[k + 1] / (k + 1.0) - gM[k - 1] / (k - 1.0));
    }
  }
  if (p < 0.0) for (let k = 1; k < 25; k += 2) gM[k] = -gM[k];
}

function qawoPanel(a, b, aa, bb, omega, isCos) {
  const c = 0.5 * a + 0.5 * b, h = 0.5 * b - 0.5 * a, pp = omega * h, ap = Math.abs(pp);
  if (ap <= 4.0) {
    gk15Raw((x) => {
      const d = x - 0.6, fv = Math.exp(-aa * x) / (1.0 + bb * d * d);
      return isCos ? fv * Math.cos(omega * x) : fv * Math.sin(omega * x);
    }, a, b);
    return;
  }
  for (let j = 0; j < 12; j++) {
    const d = h * COS24[j], xp = c + d, xm = c - d, dp = xp - 0.6, dm = xm - 0.6;
    const fp = Math.exp(-aa * xp) / (1.0 + bb * dp * dp);
    const fm = Math.exp(-aa * xm) / (1.0 + bb * dm * dm);
    gFE[j] = 0.5 * (fp + fm); gFO[j] = 0.5 * (fp - fm);
  }
  const dc = c - 0.6; gFE[12] = Math.exp(-aa * c) / (1.0 + bb * dc * dc);
  for (let k = 0; k <= 24; k++) {
    if ((k & 1) === 0) {
      let s = 0.5 * gFE[0] + (((k >> 1) & 1) ? -0.5 : 0.5) * gFE[12];
      for (let j = 1; j < 12; j++) s += gFE[j] * cos24At(k * j);
      const v = s * (2.0 / 12.0);
      gC24[k] = (k === 0 || k === 24) ? 0.5 * v : v;
    } else {
      let s = 0.5 * gFO[0];
      for (let j = 1; j < 12; j++) s += gFO[j] * cos24At(k * j);
      gC24[k] = s * (2.0 / 12.0);
    }
  }
  for (let k = 0; k <= 12; k++) {
    if ((k & 1) === 0) {
      let s = 0.5 * gFE[0] + (((k >> 1) & 1) ? -0.5 : 0.5) * gFE[12];
      for (let j = 1; j < 6; j++) s += gFE[2 * j] * cos24At(k * j * 2);
      const v = s * (2.0 / 6.0);
      gC12[k] = (k === 0 || k === 12) ? 0.5 * v : v;
    } else {
      let s = 0.5 * gFO[0];
      for (let j = 1; j < 6; j++) s += gFO[2 * j] * cos24At(k * j * 2);
      gC12[k] = s * (2.0 / 6.0);
    }
  }
  qawoMoments(pp);
  let ev24 = 0.0, od24 = 0.0, ev12 = 0.0, od12 = 0.0;
  for (let k = 0; k <= 24; k += 2) ev24 += gC24[k] * gM[k];
  for (let k = 1; k < 24; k += 2) od24 += gC24[k] * gM[k];
  for (let k = 0; k <= 12; k += 2) ev12 += gC12[k] * gM[k];
  for (let k = 1; k < 12; k += 2) od12 += gC12[k] * gM[k];
  const co = Math.cos(omega * c), si = Math.sin(omega * c);
  const v24 = h * (isCos ? (co * ev24 - si * od24) : (si * ev24 + co * od24));
  const v12 = h * (isCos ? (co * ev12 - si * od12) : (si * ev12 + co * od12));
  const tail = Math.abs(gC24[22]) + Math.abs(gC24[23]) + Math.abs(gC24[24]);
  gOut4[0] = v24;
  gOut4[1] = Math.max(Math.max(Math.abs(v24 - v12), Math.abs(h) * tail * (2.0 / ap)), 50.0 * EPS * Math.abs(v24));
}

function quadQawo(a, b, aa, bb, omega, isCos, atol, rtol, cap) {
  qawoPanel(a, b, aa, bb, omega, isCos);
  const v0 = gOut4[0], e0 = gOut4[1];
  if (e0 <= Math.max(atol, rtol * Math.abs(v0)) || cap <= 1) return v0;
  const buf = new Float64Array(cap * 4);
  buf[0] = a; buf[1] = b; buf[2] = v0; buf[3] = e0;
  let n = 1, hsz = 1, stall = 0, area = v0, errsum = e0;
  for (;;) {
    const a1 = buf[0], b2 = buf[1], r0 = buf[2], eOld = buf[3];
    heapDrop4(buf, hsz--);
    const mid = 0.5 * a1 + 0.5 * b2;
    if (mid === a1 || mid === b2) { heapPush4(buf, hsz++, a1, b2, r0, eOld); break; }
    qawoPanel(a1, mid, aa, bb, omega, isCos); const v1 = gOut4[0], e1 = gOut4[1];
    qawoPanel(mid, b2, aa, bb, omega, isCos); const v2 = gOut4[0], e2 = gOut4[1];
    const a12 = v1 + v2, e12 = e1 + e2;
    area += a12 - r0; errsum = Math.max(0.0, errsum + e12 - eOld);
    if (Math.abs(r0 - a12) <= 1.0e-5 * Math.abs(a12) && e12 >= 0.99 * eOld) stall++;
    heapPush4(buf, hsz++, a1, mid, v1, e1);
    heapPush4(buf, hsz++, mid, b2, v2, e2);
    n++;
    if (errsum <= Math.max(atol, rtol * Math.abs(area)) || stall >= 15 || n >= cap) break;
  }
  let sv = 0.0;
  for (let i = 0; i < hsz; i++) sv += buf[4 * i + 2];
  return sv;
}

const gPt = new Float64Array(12);
function ctz32(x) { let b = 0; while ((x & 1) === 0) { x >>= 1; b++; } return b; }

function gm7Eval(f, c, h, d) {
  for (let i = 0; i < d; i++) gPt[i] = c[i];
  const s1 = f(gPt);
  let s2 = 0.0, s3 = 0.0, bestAx = -1, bestD4 = -1.0, bestHw = -1.0;
  for (let i = 0; i < d; i++) {
    const ci = c[i], hi = h[i], ahi = Math.abs(hi), d2 = GM_L2 * hi, d3 = GM_L4 * hi;
    gPt[i] = ci + d2; const f2p = f(gPt);
    gPt[i] = ci - d2; const f2m = f(gPt);
    gPt[i] = ci + d3; const f3p = f(gPt);
    gPt[i] = ci - d3; const f3m = f(gPt);
    gPt[i] = ci;
    const v2 = f2p + f2m, v3 = f3p + f3m;
    s2 += v2; s3 += v3;
    const d4 = Math.abs((v3 - 2.0 * s1) - 7.0 * (v2 - 2.0 * s1));
    const can = ahi > 100.0 * EPS * (Math.abs(ci) + ahi) + 1000.0 * UFLOW && ci - 0.5 * ahi !== ci && ci + 0.5 * ahi !== ci;
    if (can && (bestAx < 0 || d4 > 1.1 * bestD4 || (d4 >= 0.9 * bestD4 && ahi > bestHw))) {
      bestAx = i; bestD4 = d4; bestHw = ahi;
    }
  }
  let s4 = 0.0;
  for (let i = 0; i < d - 1; i++) {
    const ci = c[i], di = GM_L4 * h[i];
    for (let j = i + 1; j < d; j++) {
      const cj = c[j], dj = GM_L4 * h[j];
      gPt[i] = ci + di; gPt[j] = cj + dj; s4 += f(gPt);
      gPt[j] = cj - dj; s4 += f(gPt);
      gPt[i] = ci - di; gPt[j] = cj + dj; s4 += f(gPt);
      gPt[j] = cj - dj; s4 += f(gPt);
      gPt[j] = cj;
    }
    gPt[i] = ci;
  }
  for (let i = 0; i < d; i++) gPt[i] = c[i] - GM_L5 * h[i];
  let s5 = 0.0; const ncorn = 1 << d; let gcur = 0;
  for (let step = 0; step < ncorn; step++) {
    s5 += f(gPt);
    const nxt = step + 1;
    if (nxt < ncorn) {
      const gnxt = nxt ^ (nxt >> 1), diff = gcur ^ gnxt, bit = ctz32(diff);
      gPt[bit] = (gnxt & diff) ? (c[bit] + GM_L5 * h[bit]) : (c[bit] - GM_L5 * h[bit]);
      gcur = gnxt;
    }
  }
  let vol = 1.0; for (let i = 0; i < d; i++) vol *= 2.0 * h[i];
  const w1 = (12824.0 - 9120.0 * d + 400.0 * d * d) / 19683.0;
  const w2 = 980.0 / 6561.0, w3 = (1820.0 - 400.0 * d) / 19683.0;
  const w4 = 200.0 / 19683.0, w5 = 6859.0 / (19683.0 * ncorn);
  const wp1 = (729.0 - 950.0 * d + 50.0 * d * d) / 729.0;
  const wp2 = 245.0 / 486.0, wp3 = (265.0 - 100.0 * d) / 1458.0, wp4 = 25.0 / 729.0;
  const i7 = vol * (w1 * s1 + w2 * s2 + w3 * s3 + w4 * s4 + w5 * s5);
  const i5 = vol * (wp1 * s1 + wp2 * s2 + wp3 * s3 + wp4 * s4);
  gOut4[0] = i7; gOut4[1] = Math.abs(i7 - i5); gOut4[2] = bestAx;
}

function bheapPush(buf, sz, d, stride, c, h, val, err, ax) {
  let pos = sz; const eoff = 2 * d + 1, base = pos * stride;
  for (let i = 0; i < d; i++) { buf[base + i] = c[i]; buf[base + d + i] = h[i]; }
  buf[base + 2 * d] = val; buf[base + eoff] = err; buf[base + 2 * d + 2] = ax;
  while (pos > 0) {
    const par = (pos - 1) >> 1;
    if (buf[pos * stride + eoff] > buf[par * stride + eoff]) {
      for (let k = 0; k < stride; k++) { const t = buf[pos * stride + k]; buf[pos * stride + k] = buf[par * stride + k]; buf[par * stride + k] = t; }
      pos = par;
    } else break;
  }
}

function bheapDrop(buf, sz, d, stride) {
  const nsz = sz - 1, eoff = 2 * d + 1;
  if (nsz === 0) return;
  for (let k = 0; k < stride; k++) buf[k] = buf[nsz * stride + k];
  let pos = 0;
  for (;;) {
    const l = 2 * pos + 1, r = l + 1;
    if (l >= nsz) break;
    const best = (r < nsz && buf[r * stride + eoff] > buf[l * stride + eoff]) ? r : l;
    if (buf[best * stride + eoff] > buf[pos * stride + eoff]) {
      for (let k = 0; k < stride; k++) { const t = buf[pos * stride + k]; buf[pos * stride + k] = buf[best * stride + k]; buf[best * stride + k] = t; }
      pos = best;
    } else break;
  }
}

function quadHcubature(f, d, atol, rtol, cap) {
  const c0 = new Float64Array(d).fill(0.5), h0 = new Float64Array(d).fill(0.5);
  gm7Eval(f, c0, h0, d);
  const v0 = gOut4[0], e0 = gOut4[1], ax0 = gOut4[2] | 0;
  if (e0 <= Math.max(atol, rtol * Math.abs(v0)) || cap <= 1) return v0;
  const stride = 2 * d + 3;
  const buf = new Float64Array(cap * stride);
  bheapPush(buf, 0, d, stride, c0, h0, v0, e0, ax0);
  const cc = new Float64Array(d), hh = new Float64Array(d), cl = new Float64Array(d), cr = new Float64Array(d);
  let n = 1, area = v0, errsum = e0;
  for (;;) {
    const ax = buf[2 * d + 2] | 0;
    if (ax < 0) break;
    for (let i = 0; i < d; i++) { cc[i] = buf[i]; hh[i] = buf[d + i]; cl[i] = cc[i]; cr[i] = cc[i]; }
    const vo = buf[2 * d], eo = buf[2 * d + 1];
    bheapDrop(buf, n--, d, stride);
    const hhalf = 0.5 * hh[ax], ca = cc[ax];
    hh[ax] = hhalf; cl[ax] = ca - hhalf; cr[ax] = ca + hhalf;
    gm7Eval(f, cl, hh, d); const vl = gOut4[0], el = gOut4[1], axl = gOut4[2] | 0;
    gm7Eval(f, cr, hh, d); const vr = gOut4[0], er = gOut4[1], axr = gOut4[2] | 0;
    area += (vl + vr) - vo; errsum = Math.max(0.0, errsum + (el + er) - eo);
    bheapPush(buf, n++, d, stride, cl, hh, vl, el, axl);
    bheapPush(buf, n++, d, stride, cr, hh, vr, er, axr);
    if (errsum <= Math.max(atol, rtol * Math.abs(area))) {
      let sv = 0.0, se = 0.0;
      for (let i = 0; i < n; i++) { sv += buf[i * stride + 2 * d]; se += buf[i * stride + 2 * d + 1]; }
      if (se <= Math.max(atol, rtol * Math.abs(sv)) || n >= cap) return sv;
      area = sv; errsum = se;
    } else if (n >= cap) break;
  }
  let sv = 0.0;
  for (let i = 0; i < n; i++) sv += buf[i * stride + 2 * d];
  return sv;
}

function runAll(out1, out2, out3) {
  const t0 = process.hrtime.bigint();
  for (let i = 0; i < 500; i++) {
    const kind = i % 3;
    if (kind === 0) {
      const alpha = 0.2 + 0.72 * (((i / 3) | 0) / 167.0);
      const beta = 0.25 + 0.01 * (i % 29);
      out1[i] = quadQags((x) => Math.pow(x, -alpha) * Math.exp(-beta * x), 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
    } else if (kind === 1) {
      const om = 6.0 + (i % 25), cc = 20.0 + 2.0 * (i % 31), pk = 0.2 + 0.6 * ((i % 17) / 17.0);
      out1[i] = quadQags((x) => { const d = x - pk; return Math.cos(om * x) / (1.0 + cc * d * d); }, 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
    } else {
      const aa = 0.5 + 0.02 * (i % 41), bb = 0.5 + 0.1 * (i % 19);
      out1[i] = quadQags((t) => { const u = (1.0 - t) / t; const fx = 2.0 * Math.exp(-aa * u * u) * Math.cos(bb * u); return fx === 0.0 ? 0.0 : (fx / t) / t; }, 0.0, 1.0, 1.0e-11, 1.0e-11, 200);
    }
  }
  const t1 = process.hrtime.bigint();
  for (let i = 0; i < 200; i++) {
    const omega = 100.0 + 49900.0 * (i / 199.0);
    const aa = 0.3 + 0.02 * (i % 37), bb = 10.0 + 1.5 * (i % 23);
    out2[i] = quadQawo(0.0, 1.5, aa, bb, omega, (i & 1) === 0, 1.0e-11, 1.0e-11, 200);
  }
  const t2 = process.hrtime.bigint();
  out3[0] = quadHcubature((x) => { const d0 = x[0] - 0.35, d1 = x[1] - 0.52, d2 = x[2] - 0.68; return 1.0 / ((0.25 + d0 * d0) * (0.25 + d1 * d1) * (0.25 + d2 * d2)); }, 3, 1.0e-8, 1.0e-8, 4000);
  out3[1] = quadHcubature((x) => { const s = 1.0 + 0.6 * x[0] + 0.5 * x[1] + 0.4 * x[2], s2 = s * s; return 1.0 / (s2 * s2); }, 3, 1.0e-8, 1.0e-8, 4000);
  out3[2] = quadHcubature((x) => Math.exp(-(1.5 * x[0] * x[0] + 2.5 * x[1] * x[1] + 3.5 * x[2] * x[2])), 3, 1.0e-8, 1.0e-8, 4000);
  out3[3] = quadHcubature((x) => { const d0 = x[0] - 0.3, d1 = x[1] - 0.45, d2 = x[2] - 0.55, d3 = x[3] - 0.7; return 1.0 / ((0.36 + d0 * d0) * (0.36 + d1 * d1) * (0.36 + d2 * d2) * (0.36 + d3 * d3)); }, 4, 1.0e-8, 1.0e-8, 6000);
  out3[4] = quadHcubature((x) => { const s = 1.0 + 0.35 * x[0] + 0.3 * x[1] + 0.25 * x[2] + 0.2 * x[3], s2 = s * s; return 1.0 / (s2 * s2 * s); }, 4, 1.0e-8, 1.0e-8, 6000);
  out3[5] = quadHcubature((x) => Math.exp(-(0.5 * x[0] * x[0] + x[1] * x[1] + 1.5 * x[2] * x[2] + 2.0 * x[3] * x[3])), 4, 1.0e-8, 1.0e-8, 6000);
  const t3 = process.hrtime.bigint();
  return [t1 - t0, t2 - t1, t3 - t2];
}

const out1 = new Float64Array(500), out2 = new Float64Array(200), out3 = new Float64Array(6);
runAll(out1, out2, out3); // warm V8 JIT before measuring
const [ns1, ns2, ns3] = runAll(out1, out2, out3);
console.log(`${ns1} ${ns2} ${ns3} ${fnvVec(out1)} ${fnvVec(out2)} ${fnvVec(out3)}`);
