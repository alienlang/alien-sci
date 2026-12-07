// DLX over the same packed node records used in the other benchmark arms.
'use strict';
const fs = require('node:fs');
const L = 0, R = 1, U = 2, D = 3, C = 4, S = 6;
const WIDTH = 7;

function solve(q) {
  const a = new Int32Array((q.c + q.cols.length + 1) * WIDTH);
  const at = (i, f) => a[i * WIDTH + f];
  const set = (i, f, x) => { a[i * WIDTH + f] = x; };
  for (let i = 0; i <= q.c; i++) {
    set(i, L, i === 0 ? q.p : i <= q.p ? i - 1 : i);
    set(i, R, i < q.p ? i + 1 : i === q.p ? 0 : i);
    set(i, U, i); set(i, D, i);
  }
  let x = q.c + 1;
  for (let i = 1; i < q.off.length; i++) {
    const base = x, start = q.off[i - 1], n = q.off[i] - start;
    for (let j = 0; j < n; j++, x++) {
      const c = q.cols[start + j] + 1, u = at(c, U);
      set(x, L, j === 0 ? base + n - 1 : x - 1);
      set(x, R, j === n - 1 ? base : x + 1);
      set(x, U, u); set(x, D, c); set(x, C, c); set(x, 5, i - 1);
      set(u, D, x); set(c, U, x); set(c, S, at(c, S) + 1);
    }
  }

  function cover(c) {
    set(at(c, L), R, at(c, R)); set(at(c, R), L, at(c, L));
    for (let i = at(c, D); i !== c; i = at(i, D)) {
      for (let j = at(i, R); j !== i; j = at(j, R)) {
        const u = at(j, U), d = at(j, D), h = at(j, C);
        set(u, D, d); set(d, U, u); set(h, S, at(h, S) - 1);
      }
    }
  }

  function uncover(c) {
    for (let i = at(c, U); i !== c; i = at(i, U)) {
      for (let j = at(i, L); j !== i; j = at(j, L)) {
        const u = at(j, U), d = at(j, D), h = at(j, C);
        set(u, D, j); set(d, U, j); set(h, S, at(h, S) + 1);
      }
    }
    set(at(c, L), R, c); set(at(c, R), L, c);
  }

  function search() {
    let c = at(0, R);
    if (c === 0) return 1;
    for (let h = at(c, R); h !== 0 && at(c, S) !== 0; h = at(h, R)) {
      if (at(h, S) < at(c, S)) c = h;
    }
    if (at(c, S) === 0) return 0;
    let total = 0;
    cover(c);
    for (let row = at(c, D); row !== c; row = at(row, D)) {
      for (let j = at(row, R); j !== row; j = at(j, R)) cover(at(j, C));
      total += search();
      for (let j = at(row, L); j !== row; j = at(j, L)) uncover(at(j, C));
    }
    uncover(c);
    return total;
  }

  return search();
}

function main() {
  const input = fs.readFileSync(process.argv[2], 'utf8').trim().split(/\s+/).map(Number);
  let i = 0;
  const n = input[i++], qs = [];
  for (let j = 0; j < n; j++) {
    const p = input[i++], c = input[i++], rows = input[i++], used = input[i++];
    const off = new Int32Array(rows + 1), cols = new Int32Array(used);
    let k = 0;
    for (let row = 0; row < rows; row++) {
      const width = input[i++];
      for (let l = 0; l < width; l++) cols[k++] = input[i++];
      off[row + 1] = k;
    }
    if (k !== used) throw new Error('invalid DLX fixture');
    qs.push({ p, c, off, cols });
  }
  // Exercise exactly the measured paths in the same VM before taking the timer.
  for (let k = 0; k < 2; k++) qs.map(solve);
  const start = process.hrtime.bigint();
  const answers = qs.map(solve);
  console.log(`${process.hrtime.bigint() - start}\n${answers.join(' ')}`);
}

main();
