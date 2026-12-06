// Single-threaded Node/V8 baselines with packed residual and assignment arrays.
import {readFileSync} from 'node:fs';

class Queue {
    constructor(capacity) {
        this.keys = new Float64Array(capacity);
        this.ids = new Int32Array(capacity);
        this.count = 0;
        this.key = 0;
    }
    less(key, id, at) {
        const other = this.keys[at];
        return key < other || (key === other && id < this.ids[at]);
    }
    copy(to, from) {
        this.keys[to] = this.keys[from];
        this.ids[to] = this.ids[from];
    }
    push(key, id) {
        let i = this.count++;
        while (i > 0) {
            const parent = (i - 1) >> 1;
            if (!this.less(key, id, parent)) break;
            this.copy(i, parent);
            i = parent;
        }
        this.keys[i] = key;
        this.ids[i] = id;
    }
    pop() {
        const answer = this.ids[0];
        this.key = this.keys[0];
        const end = --this.count;
        const key = this.keys[end], id = this.ids[end];
        let i = 0;
        while (2 * i + 1 < end) {
            let j = 2 * i + 1;
            if (j + 1 < end && this.less(this.keys[j + 1], this.ids[j + 1], j)) j++;
            if (!this.less(this.keys[j], this.ids[j], end)) break;
            this.copy(i, j);
            i = j;
        }
        this.keys[i] = key;
        this.ids[i] = id;
        return answer;
    }
}

function residual(n, input) {
    const m = input.length / 4;
    const head = new Int32Array(n).fill(-1);
    const next = new Int32Array(2 * m), to = new Int32Array(2 * m);
    const cap = new Int32Array(2 * m), cost = new Int32Array(2 * m);
    for (let i = m - 1; i >= 0; i--) {
        const k = 4 * i, u = input[k], v = input[k + 1], a = 2 * i;
        to[a + 1] = u;
        cost[a + 1] = -input[k + 3];
        next[a + 1] = head[v];
        head[v] = a + 1;
        to[a] = v;
        cap[a] = input[k + 2];
        cost[a] = input[k + 3];
        next[a] = head[u];
        head[u] = a;
    }
    return {head, next, to, cap, cost};
}

function dinic(n, input) {
    const {head, next, to, cap} = residual(n, input);
    const level = new Int32Array(n), cursor = new Int32Array(n), bfs = new Int32Array(n);
    const sink = n - 1;
    let total = 0;
    function send(u, bound) {
        if (u === sink) return bound;
        for (let i = cursor[u]; i >= 0; i = next[i]) {
            cursor[u] = i;
            if (cap[i] && level[to[i]] === level[u] + 1) {
                const delta = send(to[i], Math.min(bound, cap[i]));
                if (delta) {
                    cap[i] -= delta;
                    cap[i ^ 1] += delta;
                    return delta;
                }
            }
        }
        cursor[u] = -1;
        return 0;
    }
    for (;;) {
        level.fill(-1);
        level[0] = bfs[0] = 0;
        for (let i = 0, tail = 1; i < tail; i++) {
            const u = bfs[i];
            for (let a = head[u]; a >= 0; a = next[a]) {
                const v = to[a];
                if (cap[a] && level[v] === -1) {
                    level[v] = level[u] + 1;
                    bfs[tail++] = v;
                }
            }
        }
        if (level[sink] === -1) return total;
        cursor.set(head);
        for (let d = send(0, 1 << 29); d > 0; d = send(0, 1 << 29)) total += d;
    }
}

function minCost(n, input) {
    const {head, next, to, cap, cost} = residual(n, input);
    const p = new Int32Array(n), d = new Int32Array(n), parent = new Int32Array(n);
    for (let k = 0; k < n; k++) {
        let changed = false;
        for (let i = 0; i < to.length; i += 2) {
            const v = to[i], q = p[to[i + 1]] + cost[i];
            if (cap[i] && q < p[v]) {
                p[v] = q;
                changed = true;
            }
        }
        if (!changed) break;
        if (k === n - 1) throw new Error('negative cycle');
    }
    const queue = new Queue(to.length + 1), sink = n - 1, inf = 1 << 29;
    let value = 0, total = 0;
    for (;;) {
        queue.count = 0;
        d.fill(inf);
        d[0] = 0;
        queue.push(0, 0);
        while (queue.count) {
            const u = queue.pop();
            if (queue.key !== d[u]) continue;
            if (u === sink) break;
            const k = d[u] + p[u];
            for (let a = head[u]; a >= 0; a = next[a]) {
                const v = to[a], q = k + cost[a] - p[v];
                if (cap[a] && q < d[v]) {
                    d[v] = q;
                    parent[v] = a;
                    queue.push(q, v);
                }
            }
        }
        if (d[sink] === inf) return [value, total];
        for (let v = 0; v < n; v++) p[v] += Math.min(d[v], d[sink]);
        let delta = inf;
        for (let v = sink; v !== 0; v = to[parent[v] ^ 1]) delta = Math.min(delta, cap[parent[v]]);
        for (let v = sink; v !== 0; v = to[parent[v] ^ 1]) {
            const a = parent[v];
            cap[a] -= delta;
            cap[a ^ 1] += delta;
            total += delta * cost[a];
        }
        value += delta;
    }
}

function hungarian(n, cost) {
    const [u, v, p, way, slack, used] = Array.from({length: 6}, () => new Int32Array(n + 1));
    for (let i = 1; i <= n; i++) {
        let j = 0;
        p[0] = i;
        do {
            used[j] = i;
            const r = p[j], off = (r - 1) * n - 1, ur = u[r];
            let delta = 1 << 30, k = 0;
            for (let c = 1; c <= n; c++) if (used[c] !== i) {
                const x = cost[off + c] - ur - v[c];
                if (j === 0 || x < slack[c]) {
                    slack[c] = x;
                    way[c] = j;
                }
                if (slack[c] < delta) {
                    delta = slack[c];
                    k = c;
                }
            }
            for (let c = 0; c <= n; c++) {
                if (used[c] === i) {
                    u[p[c]] += delta;
                    v[c] -= delta;
                } else slack[c] -= delta;
            }
            j = k;
        } while (p[j] !== 0);
        while (j !== 0) {
            const k = way[j];
            p[j] = p[k];
            j = k;
        }
    }
    let value = 0;
    for (let j = 1; j <= n; j++) value += cost[(p[j] - 1) * n + j - 1];
    return value;
}

const EPS = 1e-9;
function relax({n, m: rows, a, b, c}, zeros, ones) {
    const m = rows + n, rhs = n + 1;
    const d = Array.from({length: m + 2}, () => new Float64Array(n + 2));
    const basic = new Int32Array(m), non = new Int32Array(n + 1), x = new Float64Array(n);
    for (let j = 0; j < n; j++) {
        x[j] = (ones >> j) & 1;
        d[m][j] = c[j];
        non[j] = j;
    }
    non[n] = -1;
    d[m + 1][n] = 1;
    let r = 0;
    for (let i = 0; i < m; i++) {
        const row = d[i];
        basic[i] = n + i;
        row[n] = -1;
        if (i < rows) {
            row[rhs] = b[i];
            for (let j = 0; j < n; j++) {
                row[j] = a[i * n + j];
                row[rhs] -= row[j] * x[j];
            }
        } else {
            const j = i - rows;
            row[j] = 1;
            row[rhs] = 1 - (((zeros | ones) >> j) & 1);
        }
        if (row[rhs] < d[r][rhs]) r = i;
    }
    function pivot(i, s) {
        const row = d[i], inv = 1 / row[s];
        for (let k = 0; k < m + 2; k++) if (k !== i && d[k][s] !== 0) {
            const other = d[k], f = other[s] * inv;
            for (let j = 0; j <= rhs; j++) if (j !== s) other[j] -= row[j] * f;
            other[s] = -f;
        }
        for (let j = 0; j <= rhs; j++) if (j !== s) row[j] *= inv;
        row[s] = inv;
        const old = basic[i];
        basic[i] = non[s];
        non[s] = old;
    }
    function simplex(phase) {
        const obj = d[phase === 1 ? m + 1 : m];
        for (let steps = 0; steps < 10000; steps++) {
            let s = -1;
            for (let j = 0; j <= n; j++) {
                if ((phase === 1 || non[j] >= 0) && obj[j] < -EPS && (s < 0 || non[j] < non[s])) s = j;
            }
            if (s < 0) return true;
            let i = -1, ratio = Infinity;
            for (let k = 0; k < m; k++) if (d[k][s] > EPS) {
                const q = d[k][rhs] / d[k][s];
                if (i < 0 || q < ratio - EPS || (Math.abs(q - ratio) <= EPS && basic[k] < basic[i])) {
                    i = k;
                    ratio = q;
                }
            }
            if (i < 0) return false;
            pivot(i, s);
        }
        throw new Error('pivot budget');
    }
    if (d[r][rhs] < -EPS) {
        pivot(r, n);
        if (!simplex(1) || d[m + 1][rhs] < -EPS) return null;
        for (let i = 0; i < m; i++) if (basic[i] < 0) {
            for (let j = 0; j <= n; j++) if (Math.abs(d[i][j]) > EPS) {
                pivot(i, j);
                break;
            }
        }
    }
    if (!simplex(2)) throw new Error('unbounded binary relaxation');
    for (let i = 0; i < m; i++) if (basic[i] >= 0 && basic[i] < n) x[basic[i]] += d[i][rhs];
    let value = 0;
    for (let j = 0; j < n; j++) value += x[j] * c[j];
    return [x, value];
}

function branchAndBound(model) {
    const capacity = (2 << model.n) + 1;
    const bits = new Int32Array(2 * capacity), queue = new Queue(capacity);
    queue.push(-Infinity, 0);
    let ticket = 1, best = Infinity;
    while (queue.count) {
        const id = queue.pop();
        if (queue.key > best + EPS) break;
        const zeros = bits[2 * id], ones = bits[2 * id + 1];
        const sol = relax(model, zeros, ones);
        if (sol === null || sol[1] > best + EPS) continue;
        const [x, bound] = sol;
        let frac = EPS, j = -1;
        for (let k = 0; k < x.length; k++) {
            const gap = Math.abs(x[k] - Math.round(x[k]));
            if (gap > frac) { j = k; frac = gap; }
        }
        if (j < 0) best = Math.min(best, Math.round(bound));
        else {
            bits[2 * ticket] = zeros | (1 << j);
            bits[2 * ticket + 1] = ones;
            queue.push(bound, ticket++);
            bits[2 * ticket] = zeros;
            bits[2 * ticket + 1] = ones | (1 << j);
            queue.push(bound, ticket++);
        }
    }
    if (!Number.isInteger(best)) throw new Error('missing binary optimum');
    return best;
}

const [, , kind, path] = process.argv;
const data = Int32Array.from(readFileSync(path, 'utf8').trim().split(/\s+/), Number);
let value, start;
if (kind === 'assignment') {
    const costs = data.subarray(1);
    start = process.hrtime.bigint();
    value = [hungarian(data[0], costs)];
} else if (kind === 'milp') {
    const models = [];
    let k = 1;
    for (let i = 0; i < data[0]; i++) {
        const n = data[k++], m = data[k++];
        const a = data.subarray(k, k += n * m), b = data.subarray(k, k += m), c = data.subarray(k, k += n);
        models.push({n, m, a, b, c});
    }
    start = process.hrtime.bigint();
    value = models.map(branchAndBound);
} else {
    const edges = data.subarray(2), n = data[0];
    start = process.hrtime.bigint();
    value = kind === 'min-cost' ? minCost(n, edges) : [dinic(n, edges)];
}
const elapsed = process.hrtime.bigint() - start;
console.log(`${elapsed} ${value.join(',')}`);
