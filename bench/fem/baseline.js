// P1 FEM baseline for V8, using packed typed arrays and compact structured CSR.
'use strict';
const d11 = 1000 / (1 - 0.3 * 0.3), d12 = 0.3 * d11, mu = 500 / 1.3;
const offsets = [[-1, -1], [0, -1], [-1, 0], [0, 0], [1, 0], [0, 1], [1, 1]];
const points = [[0.11270166537925831, 5 / 18], [0.5, 4 / 9], [0.88729833462074169, 5 / 18]];

class Grid {
  constructor(nx, ny, d, l) {
    this.nx = nx; this.ny = ny; this.d = d; this.hx = l / nx; this.hy = 1 / ny;
    this.n = (nx + 1) * (ny + 1) * d;
    this.p = new Int32Array(this.n + 1);
    this.col = new Int32Array(this.n * 7 * d);
    this.fixed = new Uint8Array(this.n);
    let nnz = 0;
    for (let i = 0; i < this.n; i++) {
      const x = Math.floor(i / d) % (nx + 1), y = Math.floor(i / (d * (nx + 1)));
      this.fixed[i] = x === 0 || (d === 1 && (y === 0 || x === nx || y === ny));
      for (const [dx, dy] of offsets) {
        const a = x + dx, b = y + dy;
        if (a >= 0 && a <= nx && b >= 0 && b <= ny) {
          const j = (b * (nx + 1) + a) * d;
          for (let c = 0; c < d; c++) this.col[nnz++] = j + c;
        }
      }
      this.p[i + 1] = nnz;
    }
    this.a = new Float64Array(nnz); this.b = new Float64Array(nnz);
  }
  tri(x, y, half) {
    const w = this.nx + 1, p = y * w + x, ix = 1 / this.hx, iy = 1 / this.hy;
    return half ? [[p, p + w + 1, p + w], [0, ix, -ix], [-iy, 0, iy]]
                : [[p, p + 1, p + w + 1], [-ix, ix, 0], [0, -iy, iy]];
  }
  slot(row, j) {
    for (let k = this.p[row]; k < this.p[row + 1]; k++) if (this.col[k] === j) return k;
    throw new Error('missing CSR entry');
  }
  assemble(heat) {
    const rhs = new Float64Array(this.n), area = 0.5 * this.hx * this.hy, d = this.d;
    for (let y = 0; y < this.ny; y++) for (let x = 0; x < this.nx; x++) for (let h = 0; h < 2; h++) {
      const [v, dx, dy] = this.tri(x, y, h);
      for (let i = 0; i < 3 * d; i++) {
        const u = Math.floor(i / d), a = i % d, row = v[u] * d + a;
        if (!heat && d === 1) rhs[row] += area / 3;
        for (let j = 0; j < 3 * d; j++) {
          const z = Math.floor(j / d), b = j % d, k = this.slot(row, v[z] * d + b);
          let stiff = area * (dx[u] * dx[z] + dy[u] * dy[z]);
          if (d === 2) {
            const p = a ? dy[u] : dx[u], s = a ? dx[u] : dy[u];
            const q = b ? dy[z] : dx[z], t = b ? dx[z] : dy[z];
            stiff = area * ((a === b ? d11 : d12) * p * q + mu * s * t);
          }
          if (heat) {
            const mass = area / (i === j ? 6 : 12);
            this.a[k] += mass + 0.0005 * stiff; this.b[k] += mass - 0.0005 * stiff;
          } else this.a[k] += stiff;
        }
      }
    }
    if (d === 2) for (let y = 0; y < this.ny; y++) {
      const j = 2 * (y * (this.nx + 1) + this.nx) + 1;
      for (const [s, w] of points) {
        const p = -0.5 + (y + s) * this.hy, f = -6 * (0.25 - p * p) * w * this.hy;
        rhs[j] += (1 - s) * f; rhs[j + 2 * (this.nx + 1)] += s * f;
      }
    }
    for (let i = 0; i < this.n; i++) {
      if (this.fixed[i]) rhs[i] = 0;
      for (let k = this.p[i]; k < this.p[i + 1]; k++) {
        const j = this.col[k];
        if (this.fixed[i] || this.fixed[j]) this.a[k] = +(i === j);
      }
    }
    return rhs;
  }
  mul(a, x, y) {
    for (let i = 0; i < this.n; i++) {
      let s = 0;
      for (let k = this.p[i]; k < this.p[i + 1]; k++) s += a[k] * x[this.col[k]];
      y[i] = s;
    }
  }
  pcg(b, x) {
    const n = x.length;
    const r = new Float64Array(n), p = new Float64Array(n), q = new Float64Array(n), d = new Float64Array(n);
    this.mul(this.a, x, q);
    let rho = 0, b2 = 0, r2 = 0;
    for (let i = 0; i < n; i++) {
      d[i] = 1 / this.a[this.slot(i, i)]; r[i] = b[i] - q[i]; p[i] = d[i] * r[i];
      rho += r[i] * p[i]; r2 += r[i] * r[i]; b2 += b[i] * b[i];
    }
    const target = 1e-20;
    for (let it = 0; r2 > target * b2; it++) {
      if (it === 20000) throw new Error('PCG did not converge');
      this.mul(this.a, p, q);
      let pq = 0, next = 0; r2 = 0;
      for (let i = 0; i < n; i++) pq += p[i] * q[i];
      const alpha = rho / pq;
      for (let i = 0; i < n; i++) {
        x[i] += alpha * p[i]; r[i] -= alpha * q[i]; r2 += r[i] * r[i]; next += d[i] * r[i] * r[i];
      }
      const beta = next / rho; rho = next;
      for (let i = 0; i < n; i++) p[i] = d[i] * r[i] + beta * p[i];
    }
    this.mul(this.a, x, q); r2 = 0;
    for (let i = 0; i < n; i++) { const a = b[i] - q[i]; r2 += a * a; }
    if (!(r2 <= (this.d === 2 ? 1e-16 : 1.21e-20) * b2)) throw new Error('true residual too large');
    return Math.sqrt(r2);
  }
  stress(u) {
    const s = new Float64Array(8 * this.nx * this.ny);
    let k = 0;
    for (let y = 0; y < this.ny; y++) for (let x = 0; x < this.nx; x++) for (let h = 0; h < 2; h++) {
      const [v, dx, dy] = this.tri(x, y, h);
      let ex = 0, ey = 0, t = 0;
      for (let i = 0; i < 3; i++) {
        const a = u[2 * v[i]], b = u[2 * v[i] + 1]; ex += dx[i] * a; ey += dy[i] * b; t += dy[i] * a + dx[i] * b;
      }
      const xx = d11 * ex + d12 * ey, yy = d12 * ex + d11 * ey, xy = mu * t;
      s[k++] = xx; s[k++] = yy; s[k++] = xy; s[k++] = Math.sqrt(xx * xx - xx * yy + yy * yy + 3 * xy * xy);
    }
    return s;
  }
}

function solve(name) {
  const heat = name === 'heat', elastic = name === 'elastic';
  if (!heat && !elastic && name !== 'poisson') throw new Error('unknown workload');
  const nx = heat ? 60 : elastic ? 80 : 120;
  const g = new Grid(nx, elastic ? 20 : nx, elastic ? 2 : 1, elastic ? 8 : 1);
  const rhs = g.assemble(heat), u = new Float64Array(g.n);
  let r;
  if (heat) {
    for (let i = 0; i < u.length; i++) {
      const x = (i % (nx + 1)) * g.hx, y = Math.floor(i / (nx + 1)) * g.hy;
      u[i] = x * (1 - x) * y * (1 - y);
    }
    for (let i = 0; i < 50; i++) {
      g.mul(g.b, u, rhs);
      for (let j = 0; j < u.length; j++) if (g.fixed[j]) rhs[j] = 0;
      r = g.pcg(rhs, u);
    }
  } else r = g.pcg(rhs, u);
  return [u, elastic ? g.stress(u) : [], r];
}

function checksum(v) {
  let a = 0, b = 0, c = 0;
  for (let i = 0; i < v.length; i++) { const x = v[i]; a += x; b += x * (i % 101 + 1); c += x * x; }
  const k = 1e5 / Math.max(1, v.length);
  return [a, b, c].map(x => Math.trunc(x * k + (x < 0 ? -0.5 : 0.5))).join(':');
}

const name = process.argv[2];
solve(name);
const start = performance.now();
const [u, s, r] = solve(name);
console.log(`${(performance.now() - start).toFixed(6)} ${checksum(u)}:${checksum(s)} ${r.toExponential(17)}`);
