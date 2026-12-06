// Six-language SMT workload reference. See README.md for shared case generation.
'use strict';
function root(p, x) { while (p[x] !== x) x = p[x]; return x; }
function merge(p, a, b) {
  const x = root(p, a), y = root(p, b);
  p[y] = x;
  return x !== y;
}
function euf(k) {
  const p = Int32Array.from({length: 400}, (_, i) => i);
  const sig = [];
  merge(p, 0, 1);
  for (let i = 0, prev = 0; i < 66; i++) {
    const x = 4 + 6 * i;
    merge(p, x, x + 1); merge(p, x, x + 2);
    if (!(k % 2 && i === 65)) { merge(p, x + 1, x + 3); merge(p, x + 2, x + 3); }
    sig.push([x, prev, x + 4], [x + 3, prev + 1, x + 5]);
    prev = x + 4;
  }
  for (;;) {
    let changed = false;
    for (let i = 0; i < sig.length; i++) {
      const [a, b, v] = sig[i];
      for (let j = 0; j < i; j++) {
        const [c, d, w] = sig[j];
        if (root(p, a) === root(p, c) && root(p, b) === root(p, d)) changed = merge(p, v, w) || changed;
      }
    }
    if (!changed) return root(p, 398) !== root(p, 399);
  }
}
function lra(k) {
  let s = k + 1;
  const step = () => (s = (Math.imul(s, 1664525) + 1013904223) >>> 0);
  const pot = i => (19 * i + k) % 11 - 5;
  const es = [];
  for (let i = 0; i < 24; i++) {
    if (k % 2 && i >= 22) es.push(i === 22 ? [0, 1, 0] : [1, 0, -1]);
    else {
      const u = (step() >>> 16) % 12, v = (u + 1 + (step() >>> 16) % 11) % 12;
      const c = step(), extra = (c >>> 16) & 3;
      es.push([u, v, 65536 * (pot(v) - pot(u) + extra) - Number(extra > 0 && ((c >>> 20) & 1) === 1)]);
    }
  }
  const d = new Int32Array(12);
  for (let i = 0; i < 12; i++) {
    let changed = false;
    for (const [u, v, w] of es) {
      if (d[u] + w < d[v]) { d[v] = d[u] + w; changed = true; }
    }
    if (!changed) return true;
  }
  return false;
}
function combined(k) {
  const a = k % 7, c = (5 * k) % 11, gap = Math.floor(k / 3) % 4;
  const b = a + 2 + Math.floor(k / 4) % 3, d = c + 1 + Math.floor(k / 5) % 4;
  return [d-b, c-b, d-a].some(x => x > 0 && x >= gap);
}
const phase = process.argv[2];
const choices = new Map([['euf', [50, euf]], ['lra', [100, lra]], ['combined', [40, combined]]]);
if (!choices.has(phase)) process.exit(2);
const [n, solve] = choices.get(phase);
let count = 0, h = 2166136261;
for (let i = 0; i < n; i++) {
  const yes = Number(solve(i)); count += yes; h = Math.imul(h ^ yes, 16777619) >>> 0;
}
console.log(`${phase} ${n} ${count} ${h}`);
