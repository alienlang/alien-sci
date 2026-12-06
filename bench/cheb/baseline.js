// V8 reference: bracketed zeros, typed-array Aberth, and nodal collocation.
'use strict';
const bin = x => Math.sign(x) * Math.floor(Math.abs(x) * 1e8 + .5);
const f = x => Math.sin(100*x) + .3*Math.cos(37*x) - .1*x;

function real() {
    let a = -1, v = f(a), n = 0, s = 0;
    for (let i = 1; i <= 512; ++i) {
        const b = i / 256 - 1, w = f(b);
        if ((v < 0) !== (w < 0)) {
            let lo = a, hi = b;
            for (let j = 0; j < 48; ++j) {
                const m = (lo + hi) * .5;
                if ((f(m) < 0) === (v < 0)) lo = m; else hi = m;
            }
            s += ++n * bin((lo + hi) * .5);
        }
        a = b; v = w;
    }
    if (n !== 63) throw Error('root count');
    return s;
}

function complex() {
    const n = 64, ar = new Float64Array(n+1), ai = new Float64Array(n+1);
    ar[0] = -.8; ai[0] = -.3; ar[17] = .05; ai[17] = .04; ar[n] = 1;
    let xr = new Float64Array(n), xi = new Float64Array(n);
    let nr = new Float64Array(n), ni = new Float64Array(n);
    const rho = (Math.hypot(.8, .3)) ** (1/n);
    for (let i = 0; i < n; ++i) {
        const t = .89 + 2*Math.PI*i/n;
        xr[i] = rho*Math.cos(t); xi[i] = rho*Math.sin(t);
    }
    for (let k = 0; k < 40; ++k) {
        let max = 0;
        for (let j = 0; j < n; ++j) {
            const x = xr[j], y = xi[j];
            let p = 1, q = 0, u = 0, v = 0, s = 0, t = 0;
            for (let i = n-1; i >= 0; --i) {
                const dr = u*x - v*y + p, di = u*y + v*x + q;
                const pr = p*x - q*y + ar[i], pi = p*y + q*x + ai[i];
                p = pr; q = pi; u = dr; v = di;
            }
            for (let i = 0; i < n; ++i) if (i !== j) {
                const a = x-xr[i], b = y-xi[i], c = 1/(a*a+b*b);
                s += a*c; t -= b*c;
            }
            const a = u-(p*s-q*t), b = v-(p*t+q*s), c = 1/(a*a+b*b);
            const re = (p*a+q*b)*c, im = (q*a-p*b)*c;
            nr[j] = x-re; ni[j] = y-im;
            max = Math.max(max, Math.abs(re), Math.abs(im));
        }
        [xr, nr] = [nr, xr]; [xi, ni] = [ni, xi];
        if (max < 2e-15) break;
    }
    const order = Array.from({length: n}, (_, i) => i).sort((i, j) => xr[i]-xr[j] || xi[i]-xi[j]);
    let total = 0;
    for (let j = 0; j < n; ++j) {
        const i = order[j], x = xr[i], y = xi[i];
        let p = 1, q = 0;
        for (let k = n-1; k >= 0; --k) {
            const v = p*x - q*y + ar[k], w = p*y + q*x + ai[k];
            p = v; q = w;
        }
        if (!(Math.hypot(p, q) < 1e-12)) throw Error('residual');
        total += (j+1)*(2*bin(x)+3*bin(y));
    }
    return total;
}

function bvp() {
    const n = 96, m = n+1;
    const x = Float64Array.from({length:m}, (_, i) => Math.cos(Math.PI*i/n));
    const d = Array.from({length:m}, () => new Float64Array(m));
    const a = Array.from({length:m}, () => new Float64Array(m+1));
    const u = new Float64Array(m);
    for (let i = 0; i < m; ++i) for (let j = 0; j < m; ++j) if (i !== j) {
        const ci = i === 0 || i === n ? 2 : 1, cj = j === 0 || j === n ? 2 : 1;
        d[i][j] = (((i+j)&1) ? -ci : ci) / cj / (x[i]-x[j]);
        d[i][i] -= d[i][j];
    }
    a[0][0] = 1; a[n][n] = 1; a[0][m] = Math.exp(1); a[n][m] = Math.exp(-1);
    for (let i = 1; i < n; ++i) {
        const v = x[i];
        let acc = 0;
        for (let j = 0; j < m; ++j) if (i !== j) {
            const d2 = 2*d[i][j]*(d[i][i]-1/(v-x[j]));
            acc -= d2;
            a[i][j] = (1+v*v)*d2 + 2*v*d[i][j];
        }
        a[i][i] = (1+v*v)*acc + 2*v*d[i][i]-1;
        a[i][m] = (v*v+2*v)*Math.exp(v);
    }
    for (let k = 0; k < m; ++k) {
        let pivot = k;
        for (let i = k+1; i < m; ++i) if (Math.abs(a[i][k]) > Math.abs(a[pivot][k])) pivot = i;
        [a[k], a[pivot]] = [a[pivot], a[k]];
        const row = a[k], p = row[k];
        for (let i = k+1; i < m; ++i) {
            const r = a[i], s = r[k]/p;
            for (let j = k+1; j <= m; ++j) r[j] -= s*row[j];
        }
    }
    let total = 0;
    for (let i = m-1; i >= 0; --i) {
        let t = a[i][m];
        for (let j = i+1; j < m; ++j) t -= a[i][j]*u[j];
        u[i] = t/a[i][i];
        if (!(Math.abs(u[i]-Math.exp(x[i])) < 1e-8)) throw Error('BVP residual');
        total += (i+1)*bin(u[i]);
    }
    return total;
}

const name = process.argv[2], solve = {real, complex, bvp}[name];
if (!solve) process.exit(2);
let total = 0;
for (let i = 0; i < (name === 'real' ? 10 : 50); ++i) total += solve();
console.log('CHECK', total);
