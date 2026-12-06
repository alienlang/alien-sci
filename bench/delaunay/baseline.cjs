// This benchmark suffix is assembled with the sibling geo benchmark's radial sweep.
const nanos = () => process.hrtime.bigint();
function cloud32(n, seed) {
  return Float64Array.from({length: 2 * n}, () => {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    return seed / 4294967296;
  });
}
const pt = (p, i) => [p[2 * i], p[2 * i + 1]];
const subp = ([x, y], [u, v]) => [x - u, y - v];
const crossp = ([x, y], [u, v]) => x * v - y * u;
const dotp = ([x, y], [u, v]) => x * u + y * v;
const quad = (a, b) => a * a + a * b + b * b;
function clipPoly(poly, normal, rhs) {
  const q = [];
  let a = poly.at(-1), sa = dotp(a, normal) - rhs;
  for (const b of poly) {
    const sb = dotp(b, normal) - rhs;
    if ((sa > 0) !== (sb > 0)) {
      const t = sa / (sa - sb);
      q.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
    }
    if (sb <= 0) q.push(b);
    a = b; sa = sb;
  }
  if (q.length < 3) throw Error('empty cell');
  return q;
}
function lloydPass(p) {
  const f = delaunay(p), n = p.length / 2;
  const near = Array.from({length: n}, () => new Set());
  for (let j = 0; j < f.length; j++) {
    const a = f[j], b = f[j % 3 === 2 ? j - 2 : j + 1];
    near[a].add(b); near[b].add(a);
  }
  let area = 0, energy = 0;
  const out = new Float64Array(p.length);
  for (let i = 0; i < n; i++) {
    const [x, y] = pt(p, i);
    let poly = [[-x, -y], [1 - x, -y], [1 - x, 1 - y], [-x, 1 - y]];
    for (const j of near[i]) {
      const delta = subp(pt(p, j), [x, y]);
      poly = clipPoly(poly, delta, 0.5 * dotp(delta, delta));
    }
    let a = poly.at(-1), z = 0, mx = 0, my = 0, en = 0;
    for (const b of poly) {
      const d = crossp(a, b);
      z += d; mx += d * (a[0] + b[0]); my += d * (a[1] + b[1]);
      en += d * (quad(a[0], b[0]) + quad(a[1], b[1])); a = b;
    }
    area += z / 2; energy += en / 12;
    out[2 * i] = x + mx / (3 * z); out[2 * i + 1] = y + my / (3 * z);
  }
  return [out, area, energy];
}
const voidAt = (x, y) => y > 6 && x > 6 && x < 8 || y > 2 && y < 4 && (x > 2 && x < 4 || x > 8 && x < 10);
function boundaries(a,b) {
  if (Math.abs(a[0] - b[0]) + Math.abs(a[1] - b[1]) !== 0.25) return 0;
  const x = (a[0] + b[0]) / 2, y = (a[1] + b[1]) / 2;
  if (a[0] === b[0]) return +(x === 0 || x === 12 || (x === 6 || x === 8) && y > 6 ||
    [2, 4, 8, 10].includes(x) && y > 2 && y < 4);
  return +(y === 0 || y === 8 && (x < 6 || x > 8) || y === 6 && x > 6 && x < 8 ||
    (y === 2 || y === 4) && (x > 2 && x < 4 || x > 8 && x < 10));
}
function plateSeed() {
  const p = [];
  for (let y = 0; y <= 32; y++) for (let x = 0; x <= 48; x++) {
    if (!(voidAt(x/4, y/4) || [4,20,44].includes(x) && y%8 === 4)) p.push(x/4, y/4);
  }
  return p;
}
// Verify the fixed conforming PSLG and insert genuine circumcenters, not precomputed sites.
function plateRefine(p) {
  for (let pass = 0; pass < 4; pass++) {
    const f = delaunay(p), n = p.length;
    let count = 0, area = 0, locked = 0;
    for (let j = 0; j < f.length; j += 3) {
      const a = pt(p, f[j]), b = pt(p, f[j+1]), c = pt(p, f[j+2]);
      if (voidAt((a[0] + b[0] + c[0])/3, (a[1] + b[1] + c[1])/3)) continue;
      const u = subp(b,a), v = subp(c,a), d = crossp(u,v);
      if (d <= 0) throw Error('non-CCW triangle');
      count++; area += d/2; locked += boundaries(a,b) + boundaries(b,c) + boundaries(c,a);
      const bl = dotp(u,u), cl = dotp(v,v);
      if (d/2 > 0.04) {
        const x = a[0] + (v[1]*bl - u[1]*cl)/(2*d), y = a[1] + (u[0]*cl - v[0]*bl)/(2*d);
        let i = 0; while (i < p.length && (p[i] !== x || p[i+1] !== y)) i += 2;
        if (i === p.length) { if (voidAt(x,y)) throw Error('exterior center'); p.push(x,y); }
      } else {
        const w = subp(c,b);
        if (d < 0.3420201433256687 * Math.max(bl,cl,dotp(w,w))) throw Error('quality bound');
      }
    }
    if (locked !== 240) throw Error('missing PSLG edge');
    if (p.length === n) return `${count}:${Math.round(area * 1e9)}:${locked}`;
  }
  throw Error('refinement did not terminate');
}
function benchmark() {
  const p = cloud32(20000,1207); let t = nanos(); const f = delaunay(p), dt = nanos() - t;
  let a = 0;
  for (let j = 0; j < f.length; j += 3) {
    const u = pt(p,f[j]); a += 0.5*crossp(subp(pt(p,f[j+1]),u),subp(pt(p,f[j+2]),u));
  }
  let vv = [cloud32(2000,9347), 0, 0]; t = nanos();
  for (let step = 0; step < 6; step++) vv = lloydPass(vv[0]);
  const vt = nanos() - t, pl = plateSeed(); t = nanos(); const pr = plateRefine(pl), rt = nanos()-t;
  console.log(`${dt} ${vt} ${rt} ${f.length/3}:${Math.round(a*1e9)} 2000:${Math.round(vv[1]*1e12)}:${Math.round(vv[2]*1e12)} ${pr}`);
}
benchmark();
