// bench/cas/baseline.js -- Node (BigInt) arm of the exact-arithmetic benchmark: w1 (28-digit HALF_EVEN decimal
// accounting following Python's decimal algorithms) and w3 (exact Hilbert H_12 solve on BigInt fractions and
// Fraction.limit_denominator). Prints the same result lines as bench/cas/bench_cas.aln and kernel_ns=<best>.
// Usage: node baseline.js <w1|w3> [reps]
"use strict";

const P10 = [1n];
for (let i = 1; i < 120; i++) P10.push(P10[i - 1] * 10n);
const pow10 = (k) => (k < 120 ? P10[k] : 10n ** BigInt(k));
const nd = (c) => (c === 0n ? 1 : c.toString().length);

// Rounds the coefficient c down by drop digits with ties to even.
function rhe(c, drop) {
  const p = pow10(drop);
  let q = c / p;
  const r = c - q * p;
  if (r === 0n) return q;
  const t = 2n * r;
  if (t > p || (t === p && (q & 1n) === 1n)) q += 1n;
  return q;
}

// A decimal is [neg, coef, exp]; fix rounds it to prec digits.
function fix(d, prec) {
  const n = nd(d[1]);
  if (n <= prec) return d;
  let q = rhe(d[1], n - prec);
  let e = d[2] + n - prec;
  if (nd(q) > prec) { q /= 10n; e += 1; }
  return [d[0], q, e];
}

function parse(s) {
  const neg = s.startsWith("-");
  if (neg) s = s.slice(1);
  let e = 0;
  const i = s.indexOf(".");
  if (i >= 0) { e = -(s.length - i - 1); s = s.slice(0, i) + s.slice(i + 1); }
  return [neg, BigInt(s), e];
}

const sv = (d) => (d[0] ? -d[1] : d[1]);
const fromSigned = (v, e) => [v < 0n, v < 0n ? -v : v, e];

function add(a, b, prec) {
  const e = Math.min(a[2], b[2]);
  return fix(fromSigned(sv(a) * pow10(a[2] - e) + sv(b) * pow10(b[2] - e), e), prec);
}

const mul = (a, b, prec) => fix([a[0] !== b[0], a[1] * b[1], a[2] + b[2]], prec);

// Python's Decimal.__truediv__ for nonzero operands.
function div(a, b, prec) {
  const shift = nd(b[1]) - nd(a[1]) + prec + 1;
  let e = a[2] - b[2] - shift;
  let num = a[1], den = b[1];
  if (shift >= 0) num *= pow10(shift); else den *= pow10(-shift);
  let q = num / den;
  const r = num - q * den;
  if (r !== 0n) { if (q % 5n === 0n) q += 1n; }
  else { const ideal = a[2] - b[2]; while (e < ideal && q % 10n === 0n) { q /= 10n; e += 1; } }
  return fix([a[0] !== b[0], q, e], prec);
}

function quantize(a, e) {
  if (a[2] >= e) return [a[0], a[1] * pow10(a[2] - e), e];
  return [a[0], rhe(a[1], e - a[2]), e];
}

// Python's str(Decimal).
function sci(d) {
  const ds = d[1].toString();
  const left = d[2] + ds.length;
  const sign = d[0] ? "-" : "";
  if (d[2] <= 0 && left > -6) {
    if (left <= 0) return sign + "0." + "0".repeat(-left) + ds;
    if (left >= ds.length) return sign + ds;
    return sign + ds.slice(0, left) + "." + ds.slice(left);
  }
  const m = ds.length > 1 ? ds[0] + "." + ds.slice(1) : ds;
  const x = left - 1;
  return sign + m + "E" + (x >= 0 ? "+" : "") + x;
}

function w1() {
  const rate = parse("0.0825"), three = parse("3");
  let total = parse("0"), share = parse("0");
  for (let i = 0; i < 71429; i++) {
    const cents = (i * 31) % 100;
    const price = parse(String((i * 7919) % 100000) + "." + (cents < 10 ? "0" : "") + cents);
    const qty = [false, BigInt((i % 50) + 1), 0];
    const line = mul(price, qty, 28);
    const tax = quantize(mul(line, rate, 28), -2);
    share = div(add(line, tax, 28), three, 28);
    total = add(total, quantize(share, -2), 28);
  }
  return "W1 total=" + sci(total) + " last=" + sci(share);
}

function gcd(a, b) { if (a < 0n) a = -a; if (b < 0n) b = -b; while (b) { [a, b] = [b, a % b]; } return a; }
// A reduced fraction [num, den] with den > 0.
function fr(n, d) { if (d < 0n) { n = -n; d = -d; } const g = gcd(n, d) || 1n; return [n / g, d / g]; }
const fadd = (a, b) => fr(a[0] * b[1] + b[0] * a[1], a[1] * b[1]);
const fsub = (a, b) => fr(a[0] * b[1] - b[0] * a[1], a[1] * b[1]);
const fmul = (a, b) => fr(a[0] * b[0], a[1] * b[1]);
const fdiv = (a, b) => fr(a[0] * b[1], a[1] * b[0]);
const fstr = (a) => (a[1] === 1n ? a[0].toString() : a[0] + "/" + a[1]);

function solve(a, b) {
  const n = a.length;
  const m = a.map((row, i) => row.concat([b[i]]));
  for (let c = 0; c < n; c++) {
    let p = c;
    while (m[p][c][0] === 0n) p++;
    [m[c], m[p]] = [m[p], m[c]];
    const piv = m[c][c];
    m[c] = m[c].map((v) => fdiv(v, piv));
    for (let r = 0; r < n; r++) {
      if (r !== c && m[r][c][0] !== 0n) { const f = m[r][c]; m[r] = m[r].map((v, k) => fsub(v, fmul(f, m[c][k]))); }
    }
  }
  return m.map((row) => row[n]);
}

function det(a) {
  const n = a.length;
  const m = a.map((row) => row.slice());
  let d = [1n, 1n];
  for (let c = 0; c < n; c++) {
    let p = c;
    while (m[p][c][0] === 0n) p++;
    if (p !== c) { [m[c], m[p]] = [m[p], m[c]]; d = [-d[0], d[1]]; }
    d = fmul(d, m[c][c]);
    for (let r = c + 1; r < n; r++) {
      const f = fdiv(m[r][c], m[c][c]);
      m[r] = m[r].map((v, k) => (k < c ? v : fsub(v, fmul(f, m[c][k]))));
    }
  }
  return d;
}

// Python's Fraction.limit_denominator (floor division on non-negative operands here).
function limitDenom(n0, d0, maxd) {
  if (d0 <= maxd) return [n0, d0];
  let p0 = 0n, q0 = 1n, p1 = 1n, q1 = 0n, n = n0, d = d0;
  for (;;) {
    const a = n / d;
    const q2 = q0 + a * q1;
    if (q2 > maxd) break;
    [p0, q0, p1, q1] = [p1, q1, p0 + a * p1, q2];
    [n, d] = [d, n - a * d];
  }
  const k = (maxd - q0) / q1;
  const bq = q0 + k * q1;
  if (2n * d * bq <= d0) return [p1, q1];
  return [p0 + k * p1, bq];
}

function w3() {
  const h = [], b = [];
  for (let i = 0; i < 12; i++) {
    h.push([]);
    let s = [0n, 1n];
    for (let j = 0; j < 12; j++) { h[i].push([1n, BigInt(i + j + 1)]); s = fadd(s, fmul(h[i][j], [BigInt(j + 1), 1n])); }
    b.push(s);
  }
  let x = null;
  for (let r = 0; r < 20; r++) x = solve(h, b);
  const base = 31415926535897932384626433832795n, scale = 10n ** 31n;
  let sn = 0n, sd = 0n;
  for (let i = 1; i <= 10000; i++) {
    const f = fr(base + BigInt(i) * 1000003n, scale + BigInt(i));
    const g = limitDenom(f[0], f[1], BigInt(1000000 + i));
    sn += g[0]; sd += g[1];
  }
  return "W3 x=" + x.map(fstr).join(" ") + " det=" + fstr(det(h)) + " ld-num=" + sn + " ld-den=" + sd;
}

const w = process.argv[2] || "w1";
const reps = parseInt(process.argv[3] || "3", 10);
const fn = { w1, w3 }[w];
if (!fn) { console.log("SKIP unsupported workload"); } else {
  let best = -1n, out = "";
  for (let r = 0; r < reps; r++) {
    const t0 = process.hrtime.bigint();
    out = fn();
    const dt = process.hrtime.bigint() - t0;
    if (best < 0n || dt < best) best = dt;
  }
  console.log(out);
  console.log("kernel_ns=" + best);
}
