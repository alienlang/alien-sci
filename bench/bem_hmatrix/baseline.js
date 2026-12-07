'use strict';
// Native Number and typed-array baseline; no arbitrary-precision arithmetic.
const {performance} = require('node:perf_hooks');
const newv = n => new Float64Array(n);
const newi = n => new Int32Array(n);
const trim = (a,n) => a.slice(0,n);
const absi = Math.abs, absd = Math.abs, mini = Math.min, maxi = Math.max;
const dropv = () => {}, dropi = () => {};
const addblock = (out,r0,c0,nr,nc,rank,uv) => out.push({r0,c0,nr,nc,rank,uv});
const make3 = (val,gx,gy) => ({val,gx,gy});
// Match the bounded square-root fast path and scaled fallback.
function fastHypot(x,y) {
    const ss = x*x + y*y;
    return ss > 1e-290 && ss < 1e290 ? Math.sqrt(ss) : Math.hypot(x,y);
}
function dotat(a,ai,b,bi,n) {
    let s=0;
    for(let i=0;i<n;++i) s += a[ai+i] * b[bi+i];
    return s;
}
function axpyat(y,yi,a,ai,n,c) {
    for(let i=0;i<n;++i) y[yi+i] += c * a[ai+i];
}

// Exact analytic single-layer kernel at dyadic on-line panel centers.
function kernel_row(n) {
    let row = newv(n);
    let h = (1.0 / n);
    for (let i = 0; i < n; i++) {
        let x = (i * h);
        let u = (x + (0.5 * h));
        let v = (x - (0.5 * h));
        row[i] = ((-0.15915494309189535) * (((u * Math.log(absd(u))) - (v * Math.log(absd(v)))) - h));
    }
    return row;
}

// One output of the rank-major [column factor, row factor] product.
function factor(uv, nr, nc, i, j, rank) {
    let s = 0.0;
    for (let k = 0; k < rank; k++) {
        let off = (k * (nr + nc));
        s += (uv[(off + i)] * uv[((off + nr) + j)]);
    }
    return s;
}

// Verifies the relative Frobenius error using a scaled sum of squares.
function certificate(row, uv, r0, c0, nr, nc, rank) {
    let a = 0.0;
    let a2 = 0.0;
    let b = 0.0;
    let b2 = 0.0;
    for (let i = 0; i < nr; i++) {
        for (let j = 0; j < nc; j++) {
            let v = row[absi(((r0 + i) - (c0 + j)))];
            let av = absd(v);
            let bv = absd((v - factor(uv, nr, nc, i, j, rank)));
            if (av > a) {
                let ua = (a / av);
                a2 = (1.0 + (a2 * (ua * ua)));
                a = av;
            } else if (av !== 0.0) {
                let fa = (av / a);
                a2 += (fa * fa);
            }
            if (bv > b) {
                let ub = (b / bv);
                b2 = (1.0 + (b2 * (ub * ub)));
                b = bv;
            } else if (bv !== 0.0) {
                let fb = (bv / b);
                b2 += (fb * fb);
            }
        }
    }
    return ((b === 0.0) || ((a > 0.0) && (((b / a) * Math.sqrt((b2 / a2))) <= 1e-08)));
}

// Partially pivoted cross; zero rank or failed norm test requests dense storage.
function aca(row, r0, c0, nr, nc, cap) {
    let stride = (nr + nc);
    let uv = newv((stride * cap));
    let used = newi(nr);
    let rank = 0;
    let i = 0;
    let first = 0.0;
    let keep = 0;
    while (rank < cap) {
        let off = (stride * rank);
        let jmax = 0;
        let mag = 0.0;
        for (let j = 0; j < nc; j++) {
            let v = (row[absi(((r0 + i) - (c0 + j)))] - factor(uv, nr, nc, i, j, rank));
            uv[((off + nr) + j)] = v;
            if (absd(v) > mag) {
                mag = absd(v);
                jmax = j;
            }
        }
        if (mag === 0.0) {
            if ((rank > 0) && certificate(row, uv, r0, c0, nr, nc, rank)) {
                keep = rank;
            }
            break;
        }
        let pivot = uv[((off + nr) + jmax)];
        used[i] = 1;
        let next_i = (-1);
        let nextmag = 0.0;
        for (let q = 0; q < nr; q++) {
            let w = (row[absi(((r0 + q) - (c0 + jmax)))] - factor(uv, nr, nc, q, jmax, rank));
            uv[(off + q)] = w;
            if ((used[q] === 0) && (absd(w) > nextmag)) {
                nextmag = absd(w);
                next_i = q;
            }
        }
        for (let j = 0; j < nc; j++) {
            uv[((off + nr) + j)] /= pivot;
        }
        rank += 1;
        if (rank === 1) {
            first = mag;
        }
        let stop = ((rank === cap) || (next_i < 0));
        if ((stop || ((mag / first) < 8e-08)) && certificate(row, uv, r0, c0, nr, nc, rank)) {
            keep = rank;
            break;
        }
        if (stop) {
            break;
        }
        i = next_i;
    }
    let result = trim(uv, (keep * stride));
    dropv(uv);
    dropi(used);
    return result;
}

// Geometric split; dyadic points are already in their spatial-median order.
function tree(row, out, r0, c0, nr, nc) {
    let gap = maxi(0, maxi((c0 - ((r0 + nr) - 1)), (r0 - ((c0 + nc) - 1))));
    let far = ((gap > 0) && (mini((nr - 1), (nc - 1)) <= gap));
    if (far || ((nr <= 16) && (nc <= 16))) {
        let cap = mini(32, Math.trunc(((nr * nc) - 1) / (nr + nc)));
        if (far && (cap > 0)) {
            let uv = aca(row, r0, c0, nr, nc, cap);
            if (uv.length !== 0) {
                addblock(out, r0, c0, nr, nc, Math.trunc(uv.length / (nr + nc)), uv);
                return;
            }
            dropv(uv);
        }
        let dense = newv((nr * nc));
        for (let i = 0; i < nr; i++) {
            for (let j = 0; j < nc; j++) {
                dense[((i * nc) + j)] = row[absi(((r0 + i) - (c0 + j)))];
            }
        }
        addblock(out, r0, c0, nr, nc, (-1), dense);
    } else if ((nr > 16) && ((nc <= 16) || (nr >= nc))) {
        let a = Math.trunc(nr / 2);
        addblock(out, r0, c0, nr, nc, (-2), newv(0));
        tree(row, out, r0, c0, a, nc);
        tree(row, out, (r0 + a), c0, (nr - a), nc);
    } else {
        let b = Math.trunc(nc / 2);
        addblock(out, r0, c0, nr, nc, (-3), newv(0));
        tree(row, out, r0, c0, nr, b);
        tree(row, out, r0, (c0 + b), nr, (nc - b));
    }
}

// Applies dense leaves with contiguous dots and ACA leaves as UV, never expanding them.
function multiply(h, x, n) {
    let out = newv(n);
    for (let k = 0; k < h.length; k++) {
        let b = h[k];
        if (b.rank === (-1)) {
            for (let i = 0; i < b.nr; i++) {
                out[(b.r0 + i)] += dotat(b.uv, (i * b.nc), x, b.c0, b.nc);
            }
        } else if (b.rank > 0) {
            for (let j = 0; j < b.rank; j++) {
                let base = (j * (b.nr + b.nc));
                let z = dotat(b.uv, (base + b.nr), x, b.c0, b.nc);
                axpyat(out, b.r0, b.uv, base, b.nr, z);
            }
        }
    }
    return out;
}

// Constant-panel exact double layer and Cartesian target derivatives.
function panel(a, j, x, y, selfp) {
    let q = (2 * j);
    let b = (2 * ((j + 1) % 256));
    let dx = (a[b] - a[q]);
    let dy = (a[(b + 1)] - a[(q + 1)]);
    let ell = fastHypot(dx, dy);
    let tx = (dx / ell);
    let ty = (dy / ell);
    let px = (x - a[q]);
    let py = (y - a[(q + 1)]);
    let h = (selfp ? 0.0 : (((px * dy) - (py * dx)) / ell));
    let u = ((px * tx) + (py * ty));
    let v = (((x - a[b]) * tx) + ((y - a[(b + 1)]) * ty));
    let p = fastHypot(u, h);
    let qd = fastHypot(v, h);
    let d = ((h === 0.0) ? 0.0 : (0.15915494309189535 * Math.atan2((h * ell), ((h * h) + (u * v)))));
    let scale = (0.15915494309189535 * ((ell / p) / qd));
    let ua = (u / p);
    let vb = (v / qd);
    let ha = (h / p);
    let hb = (h / qd);
    let dt = ((-scale) * ((ua * hb) + (ha * vb)));
    let dn = (scale * ((ua * vb) - (ha * hb)));
    return make3(d, ((tx * dt) + (ty * dn)), ((ty * dt) - (tx * dn)));
}

// Left-looking partial-pivot LU, with columns indexed in original row order.
function lu(a, rhs, n) {
    let lm = newv((n * n));
    let um = newv((n * n));
    let piv = newi(n);
    let used = newi(n);
    let col = newv(n);
    let x = newv(n);
    for (let j = 0; j < n; j++) {
        for (let i = 0; i < n; i++) {
            col[i] = a[((i * n) + j)];
        }
        for (let k = 0; k < j; k++) {
            let b = col[piv[k]];
            if (b !== 0.0) {
                axpyat(col, 0, lm, (k * n), n, (-b));
            }
        }
        let p = (-1);
        let best = 0.0;
        for (let i = 0; i < n; i++) {
            let c = absd(col[i]);
            if ((used[i] === 0) && ((p < 0) || (c > best))) {
                p = i;
                best = c;
            }
        }
        piv[j] = p;
        used[p] = 1;
        for (let i = 0; i < (j + 1); i++) {
            let r = piv[i];
            um[((j * n) + i)] = col[r];
            col[r] = 0.0;
        }
        let inv = (1.0 / um[((j * n) + j)]);
        for (let i = 0; i < n; i++) {
            lm[((j * n) + i)] = (col[i] * inv);
        }
    }
    for (let k = 0; k < n; k++) {
        let s = rhs[piv[k]];
        x[k] = s;
        axpyat(rhs, 0, lm, (k * n), n, (-s));
    }
    for (let j = (n - 1); j > (-1); j--) {
        let d = (x[j] / um[((j * n) + j)]);
        x[j] = d;
        axpyat(x, 0, um, (j * n), j, (-d));
    }
    dropv(lm);
    dropv(um);
    dropv(col);
    dropi(piv);
    dropi(used);
    return x;
}

// Computes the complete direct double-layer assembly, solve and target evaluations.
function solve(a) {
    let n = 256;
    let mat = newv((n * n));
    let rhs = newv(n);
    for (let i = 0; i < n; i++) {
        let b = (2 * ((i + 1) % n));
        let x = (0.5 * (a[(2 * i)] + a[b]));
        let y = (0.5 * (a[((2 * i) + 1)] + a[(b + 1)]));
        rhs[i] = ((1.0 + x) + (0.5 * ((x * x) - (y * y))));
        for (let j = 0; j < n; j++) {
            let ent = panel(a, j, x, y, (i === j));
            mat[((i * n) + j)] = (ent.val - ((i === j) ? 0.5 : 0.0));
        }
    }
    let density = lu(mat, rhs, n);
    let out = newv(600);
    for (let i = 0; i < 200; i++) {
        let tx = ((-0.59375) + (0.0625 * (i % 20)));
        let ty = ((-0.5625) + (0.125 * Math.trunc(i / 20)));
        for (let j = 0; j < n; j++) {
            let d = panel(a, j, tx, ty, false);
            let v = density[j];
            out[(3 * i)] += (v * d.val);
            out[((3 * i) + 1)] += (v * d.gx);
            out[((3 * i) + 2)] += (v * d.gy);
        }
    }
    dropv(density);
    dropv(mat);
    dropv(rhs);
    return out;
}

// Generates the same exactly representable geometry as the Alien fixture.
function square() {
    let a = newv(512);
    for (let i = 0; i < 256; i++) {
        let side = Math.trunc(i / 64);
        let v = (((i % 64) * 0.03125) - 1.0);
        if (side === 0) {
            a[(2 * i)] = v;
            a[((2 * i) + 1)] = (-1.0);
        } else if (side === 1) {
            a[(2 * i)] = 1.0;
            a[((2 * i) + 1)] = v;
        } else if (side === 2) {
            a[(2 * i)] = (-v);
            a[((2 * i) + 1)] = 1.0;
        } else {
            a[(2 * i)] = (-1.0);
            a[((2 * i) + 1)] = (-v);
        }
    }
    return a;
}

// Fixed signal avoids arithmetic library dependencies in the input itself.
function signal(n) {
    let a = newv(n);
    for (let i = 0; i < n; i++) {
        a[i] = ((1 + ((i * 37) % 101)) * 0.03125);
    }
    return a;
}

function build(row) {
    const h=[];
    tree(row,h,0,0,row.length,row.length);
    return h;
}
function mv50(h,x,n) {
    let out;
    for(let i=0;i<n;++i) {
        x[0]=i*0.03125;
        out=multiply(h,x,x.length);
    }
    return out;
}
function quant(v,n) {
    const z=v*1e7/n;
    return Math.trunc(z+(z<0?-0.5:0.5));
}
function report(t,v) {
    let a=0,b=0,c=0;
    for(let i=0;i<v.length;++i) {
        const d=v[i];
        if(!Number.isFinite(d)) throw new Error('nonfinite output');
        a+=d;
        b+=d*(1+i%101);
        c+=d*d;
    }
    console.log(`${t.toFixed(9)} ${quant(a,v.length)}:${quant(b,v.length)}:${quant(c,v.length)}`);
}
const which=process.argv[2];
let out,t0,t;
if(which==='solve') {
    const a=square();
    for (let warm = 0; warm < 10; ++warm) solve(a);
    t0=performance.now();
    out=solve(a);
    t=performance.now()-t0;
} else if(which==='build') {
    const row=kernel_row(1024),x=signal(1024);
    for (let warm = 0; warm < 10; ++warm) build(row);
    t0=performance.now();
    const h=build(row);
    t=performance.now()-t0;
    out=multiply(h,x,1024);
} else if(which==='matvec') {
    const h=build(kernel_row(1024)),x=signal(1024);
    mv50(h,x,500);
    t0=performance.now();
    out=mv50(h,x,50);
    t=performance.now()-t0;
} else throw new Error('unknown benchmark case');
report(t,out);
