// Specialized reference kernels for the CP benchmark (no dependencies).
'use strict';
const fs = require('node:fs');
const assert = require('node:assert/strict');
const MASK = (1 << 30) - 1;
const mix = (h, x) => Math.imul(h ^ (x + 17), 65599) & MASK;
const boxOf = i => 3 * (i / 27 | 0) + (i % 9 / 3 | 0);
const ctz = bit => 31 - Math.clz32(bit);
const pop = new Uint8Array(512);
for (let i = 1; i < 512; i++) pop[i] = pop[i >>> 1] + (i & 1);

function sudokus() {
    const puzzles = fs.readFileSync('bench/cp/sudoku.txt', 'ascii').trimEnd().split('\n');
    assert.equal(puzzles.length, 200);
    let h = 1;
    for (const puzzle of puzzles) {
        assert.match(puzzle, /^[0-9]{81}$/);
        const x = Array.from(puzzle, Number);
        const r = new Uint16Array(9), c = new Uint16Array(9), b = new Uint16Array(9);
        for (let i = 0; i < 81; i++) if (x[i]) {
            const bit = 1 << (x[i] - 1);
            r[i / 9 | 0] |= bit;
            c[i % 9] |= bit;
            b[boxOf(i)] |= bit;
        }
        function visit() {
            let v = -1, best = 10, opts = 0;
            for (let i = 0; i < 81; i++) if (!x[i]) {
                const m = 511 & ~(r[i / 9 | 0] | c[i % 9] | b[boxOf(i)]);
                if (!m) return false;
                if (pop[m] < best) { v = i; best = pop[m]; opts = m; }
            }
            if (v < 0) return true;
            const rr = v / 9 | 0, cc = v % 9, bb = boxOf(v);
            while (opts) {
                const bit = opts & -opts;
                opts ^= bit;
                x[v] = ctz(bit) + 1;
                r[rr] ^= bit; c[cc] ^= bit; b[bb] ^= bit;
                if (visit()) return true;
                r[rr] ^= bit; c[cc] ^= bit; b[bb] ^= bit;
                x[v] = 0;
            }
            return false;
        }
        assert(visit());
        for (let i = 0; i < 81; i++) {
            assert(x[i] >= 1 && x[i] <= 9 && (puzzle[i] === '0' || Number(puzzle[i]) === x[i]));
            for (let j = 0; j < i; j++) {
                assert(x[i] !== x[j] || ((i / 9 | 0) !== (j / 9 | 0) && i % 9 !== j % 9 && boxOf(i) !== boxOf(j)));
            }
            h = mix(h, x[i]);
        }
    }
    console.log('sudoku 200 ' + h);
}

function checkQueens(x) {
    for (let i = 0; i < x.length; i++) {
        assert(x[i] >= 0 && x[i] < x.length);
        for (let j = 0; j < i; j++) assert(x[i] !== x[j] && Math.abs(x[i] - x[j]) !== i - j);
    }
}

function queens() {
    checkQueens(Array.from({length: 100}, (_, i) => i < 50 ? 2 * i + 1 : 2 * (i - 50)));
    const x = new Int32Array(11);
    let count = 0, total = 0;
    function visit(i, rows, left, right) {
        if (i === 11) {
            checkQueens(x);
            let h = 1;
            for (const v of x) h = mix(h, v);
            count++;
            total = (total + h) & MASK;
            return;
        }
        let opts = 2047 & ~(rows | left | right);
        while (opts) {
            const bit = opts & -opts;
            opts ^= bit;
            x[i] = ctz(bit);
            visit(i + 1, rows | bit, (left | bit) << 1, (right | bit) >>> 1);
        }
    }
    visit(0, 0, 0, 0);
    assert.equal(count, 2680);
    console.log(`queens 100 ${count} ${total}`);
}

function jobs() {
    let h = 1;
    for (let i = 0; i < 200; i++) {
        const [a, b, c, d] = [1, 3, 9, 27].map(p => 1 + (i / p | 0) % 3);
        let best = 11;
        for (let w = 0; w <= 6; w++) for (let x = w + a; x <= 6; x++) {
            for (let y = 0; y <= 6; y++) for (let z = y + c; z <= 6; z++) {
                const end = Math.max(x + b, z + d);
                if (end < best && (w + a <= z || z + d <= w) && (x + b <= y || y + c <= x)) best = end;
            }
        }
        assert(best <= 10);
        h = mix(h, best);
    }
    console.log('job 200 ' + h);
}

({sudoku: sudokus, queens, job: jobs})[process.argv[2]]();
