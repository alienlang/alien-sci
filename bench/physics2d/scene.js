// Node.js comparison kernel for the lane fixture in scene.aln.
'use strict';
const N = 500, lanes = 124, steps = 500, dt = 1 / 60;
const body = (x, y, hx, hy, movable = false, w = 0) =>
  ({ x, y, hx, hy, movable, w, a: 0, vx: 0, vy: 0 });
const b = [body(992, -.5, 1000, .5), body(992, 900.5, 1000, .5),
  body(-8.5, 450, .5, 450), body(1992.5, 450, .5, 450)];
for (let i = 0; i < lanes; ++i) {
  const x = 8 + 16 * i;
  b.push(body(x, .5 + .3 * (i % 7), .5, .5, true),
    body(x + 3, 400, .7, .45, true, .5 + .125 * (i % 9)),
    body(x + 6, 90, .5, .5), body(x + 6, 80, .5, .5, true));
}

function broadphase() {
  const bounds = b.map((p, id) => {
    const c = p.w ? Math.abs(Math.cos(p.a)) : 1;
    const s = p.w ? Math.abs(Math.sin(p.a)) : 0;
    const x = c * p.hx + s * p.hy, y = s * p.hx + c * p.hy;
    return { x0: p.x - x, x1: p.x + x, y0: p.y - y, y1: p.y + y, id };
  }).sort((a, c) => a.x0 - c.x0 || a.id - c.id);
  const hits = [];
  for (let i = 0; i < N; ++i) {
    const a = bounds[i];
    for (let j = i + 1; j < N && bounds[j].x0 <= a.x1; ++j) {
      const c = bounds[j];
      if (a.y0 > c.y1 || c.y0 > a.y1 || (!b[a.id].movable && !b[c.id].movable)) continue;
      const id = a.id === 0 ? c.id : c.id === 0 ? a.id : -1;
      if (id < 4 || (id - 4) % 4 !== 0) throw Error('unexpected contact');
      hits.push(id);
    }
  }
  return hits;
}

function joints(position) {
  for (let i = 0; i < lanes; ++i) {
    const a = b[6 + 4 * i], p = b[7 + 4 * i];
    const x = p.x - a.x, y = p.y - a.y;
    if (i % 2 === 0) {
      const d = Math.sqrt(x * x + y * y), nx = x / d, ny = y / d;
      const e = position ? .5 * (d - 10) : nx * p.vx + ny * p.vy;
      if (position) { p.x -= nx * e; p.y -= ny * e; }
      else { p.vx -= nx * e; p.vy -= ny * e; }
    } else if (position) { p.x -= .5 * x; p.y -= .5 * (y + 10); }
    else { p.vx = 0; p.vy = 0; }
  }
}

let cache = new Float64Array(N);
for (let it = 0; it < steps; ++it) {
  for (const p of b) if (p.movable) p.vy += -10 * dt;
  const ids = broadphase();
  const impulses = new Float64Array(N);
  for (const id of ids) { impulses[id] = cache[id]; b[id].vy += impulses[id]; }
  for (let k = 0; k < 8; ++k) {
    for (const id of ids) {
      const old = impulses[id];
      impulses[id] = Math.max(0, old - b[id].vy);
      b[id].vy += impulses[id] - old;
    }
    joints(false);
  }
  for (const p of b) { p.x += p.vx * dt; p.y += p.vy * dt; p.a += p.w * dt; }
  for (let k = 0; k < 4; ++k) {
    for (const id of ids) b[id].y += Math.min(.2, Math.max(0, -.35 * ((b[id].y - .5) + .002)));
    joints(true);
  }
  cache = impulses;
}
let h = 0;
for (const p of b) for (const x of [p.x, p.y, p.a, p.vx, p.vy, p.w]) {
  h = (Math.imul(h, 65599) + Math.trunc(x * 1000000 + (x < 0 ? -.5 : .5))) >>> 0;
}
console.log(`CHECKSUM=${h} BODY_COUNT=${N} STEPS=${steps}`);
