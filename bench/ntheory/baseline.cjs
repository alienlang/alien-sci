'use strict';
const fs = require('node:fs');
const W = [1, 7, 11, 13, 17, 19, 23, 29];
const MASK = new Uint8Array(30);
W.forEach((r, i) => { MASK[r] = 1 << i; });
const BOUND = 500000, PERIOD = 30030, mul = Math.imul;
const ns = process.hrtime.bigint;
function root(x) {
    let r = Math.sqrt(x) | 0;
    if (mul(r, r) > x) return r - 1;
    if (mul(r + 1, r + 1) <= x) return r + 1;
    return r;
}
function cube(x) {
    let r = 1 << (((34 - Math.clz32(x)) / 3) | 0);
    for (;;) {
        const y = ((2 * r + ((x / mul(r, r)) | 0)) / 3) | 0;
        if (y >= r) return r;
        r = y;
    }
}
function basePrimes(n) {
    const odd = new Uint8Array((n >>> 1) + 1);
    for (let p = 3; mul(p, p) <= n; p += 2) if (!odd[p >>> 1]) {
        for (let i = mul(p, p) >>> 1; i < odd.length; i += p) odd[i] = 1;
    }
    const end = (n + 1) >>> 1;
    let count = 1;
    for (let i = 1; i < end; ++i) count += 1 - odd[i];
    const ps = new Int32Array(count);
    ps[0] = 2;
    for (let k = 1, i = 1; i < end; ++i) if (!odd[i]) ps[k++] = 2 * i + 1;
    return ps;
}
function pop8(x) {
    x -= (x >>> 1) & 85; x = (x & 51) + ((x >>> 2) & 51);
    return (x + (x >>> 4)) & 15;
}
function sievePass(n, ps, out) {
    let pos = 3;
    if (out) { out[0] = 2; out[1] = 3; out[2] = 5; }
    const end = ((n / 30) | 0) + 1;
    for (let base = 0; base < end; base += 4096) {
        const len = Math.min(4096, end - base), v = new Uint8Array(len);
        for (let i = 3; i < ps.length; ++i) {
            const p = ps[i], first = Math.max(p, ((mul(base, 30) + p - 1) / p) | 0);
            const residue = first % 30;
            for (let k = 0; k < 8; ++k) {
                const d = W[k] - residue, x = mul(p, first + d + (d < 0 ? 30 : 0)), b = MASK[x % 30];
                for (let j = ((x / 30) | 0) - base; j < len; j += p) v[j] |= b;
            }
        }
        if (base === 0) v[0] |= 1;
        if (base + len === end) for (let i = 0; i < 8; ++i) {
            if (mul(end - 1, 30) + W[i] > n) v[len - 1] |= 1 << i;
        }
        if (!out) for (let j = 0; j < len; ++j) pos += 8 - pop8(v[j]);
        else for (let j = 0; j < len; ++j) {
            const b = v[j];
            if (b !== 255) for (let k = 0; k < 8; ++k) if (!(b & (1 << k))) out[pos++] = mul(base + j, 30) + W[k];
        }
    }
    return pos;
}
function sieve(n) {
    const ps = basePrimes(root(n)), out = new Int32Array(sievePass(n, ps, null));
    if (sievePass(n, ps, out) !== out.length) throw Error('sieve size mismatch');
    return out;
}
function primePi(n) {
    const ps = basePrimes(BOUND), pi = new Int32Array(BOUND + 1), ph = new Int32Array(7 * PERIOD);
    for (let i = 2, k = 0; i <= BOUND; ++i) { if (k < ps.length && i === ps[k]) ++k; pi[i] = k; }
    for (let x = 0; x < PERIOD; ++x) ph[x] = x;
    for (let a = 1; a <= 6; ++a) {
        const p = ps[a - 1], b = mul(a - 1, PERIOD);
        for (let x = 0; x < PERIOD; ++x) ph[b + PERIOD + x] = ph[b + x] - ph[b + ((x / p) | 0)];
    }
    function phi(x, a) {
        if (x <= 1 || a === 0) return x;
        if (a <= 6) { const b = mul(a, PERIOD); return mul(ph[b + PERIOD - 1], (x / PERIOD) | 0) + ph[b + x % PERIOD]; }
        const p = ps[a - 1];
        if (x <= p) return 1;
        if (x <= BOUND && x < mul(p, p)) return pi[x] - a + 1;
        return phi(x, a - 1) - phi((x / p) | 0, a - 1);
    }
    function lehmer(x) {
        if (x <= BOUND) return pi[x];
        const r = root(x), a = pi[root(r)], b = pi[r], c = pi[cube(x)];
        let out = phi(x, a) + (mul(b + a - 2, b - a + 1) >>> 1);
        for (let i = a; i < b; ++i) {
            const w = (x / ps[i]) | 0;
            out -= lehmer(w);
            if (i < c) for (let j = i, end = pi[root(w)]; j < end; ++j) out -= lehmer((w / ps[j]) | 0) - j;
        }
        return out;
    }
    return lehmer(n);
}
function gcd(a, b) { while (b) [a, b] = [b, a % b]; return a; }
function rho(n, seed) {
    let y = (seed + 1n) % n, c = (2n * seed + 1n) % n, fuel = 131072;
    for (let span = 1; span < fuel; span <<= 1) {
        const x = y;
        for (let i = 0; i < span; ++i) y = (y*y+c) % n;
        fuel -= span;
        for (let left = span; left && fuel;) {
            const k = Math.min(left, fuel, 64);
            let saved = y, q = 1n;
            for (let i = 0; i < k; ++i) { y = (y*y+c) % n; q = q * (x > y ? x-y : y-x) % n; }
            fuel -= k; left -= k;
            let d = gcd(q, n);
            if (d === n) {
                for (let i = 0; i < k && i < fuel; ++i) {
                    saved = (saved*saved+c) % n; d = gcd(x > saved ? x-saved : saved-x, n);
                    if (d === n) return 0n;
                    if (d > 1n) return d;
                }
                return 0n;
            }
            if (d > 1n) return d;
        }
    }
    return 0n;
}
function factors(n, row) {
    if (n > 1n && (n === row[1] || n === row[2] || n === row[3])) return n;
    for (let s = 1n; s <= 16n; ++s) {
        const d = rho(n, s);
        if (1n < d && d < n && n % d === 0n) return factors(d, row) + factors(n/d, row);
    }
    throw Error(`unsplit composite ${n}`);
}
const rows = fs.readFileSync(process.argv[2], 'utf8').trim().split('\n').map(line => line.split(' ').map(BigInt));
if (rows.length !== 200 || !rows.every(([n,a,b,c]) => n === a*b*c)) throw Error('bad corpus');
function run() {
    let t = ns(); const ps = sieve(10000000), a = ns() - t;
    let sum = 0; for (let i = 0; i < ps.length; ++i) sum += ps[i];
    t = ns(); const pi = primePi(1000000000), b = ns() - t;
    let f = 0n; t = ns(); for (const row of rows) f += factors(row[0], row);
    return `${a} ${b} ${ns() - t} ${ps.length}:${sum} ${pi} ${f}`;
}
for (let i = 0; i < 3; ++i) run();
console.log(run());
