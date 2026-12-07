// Standalone JavaScript trial driver. Kernels are emitted above this driver.
function laneHash(h, x, scale) {
    if (!(Math.abs(x) * scale < 2147483647.0)) throw new Error('invalid output lane');
    const q = Math.trunc(Math.abs(x) * scale + 0.5);
    return Math.imul(h ^ (x < 0 ? -q : q), 16777619) >>> 0;
}
function labBatch(a) {
    const out = new Float64Array(a.length);
    for (let i = 0; i < a.length; i += 3) out.set(rgb_lab(a[i], a[i+1], a[i+2]), i);
    return out;
}
function distances(p, q) {
    const out = new Float64Array(p.length / 3);
    for (let i = 0; i < out.length; i++) {
        const j = i * 3;
        out[i] = de([p[j], p[j+1], p[j+2]], [q[j], q[j+1], q[j+2]]);
    }
    return out;
}
function camBatch(xyz) {
    const ctx = context();
    const app = new Float64Array(xyz.length), back = new Float64Array(xyz.length);
    for (let i = 0; i < xyz.length; i += 3) app.set(xyz_ucs(xyz[i], xyz[i+1], xyz[i+2], ctx), i);
    for (let i = 0; i < xyz.length; i += 3) back.set(ucs_xyz([app[i], app[i+1], app[i+2]], ctx), i);
    return [app, back];
}
function cctBatch(uv) {
    const out = new Float64Array(uv.length);
    for (let i = 0; i < uv.length; i += 2) out.set(cct(uv[i], uv[i+1]), i);
    return out;
}
const data = fs.readFileSync(process.argv[2]);
if (data.length !== 29600000) throw new Error('bad fixture');
const a = new Float64Array(data.buffer, data.byteOffset, data.length / 8);
const first = a.subarray(0, 1500000), second = a.subarray(1500000, 3000000);
const xyz = a.subarray(3000000, 3600000), uv = a.subarray(3600000);
let warm = 0;
for (let i = 0; i < 640; i++) {
    const j = i * 48, k = i * 32;
    warm += distances(labBatch(first.subarray(j, j+48)), labBatch(second.subarray(j, j+48)))[0];
    warm += camBatch(xyz.subarray(j, j+48))[1][0];
    warm += cctBatch(uv.subarray(k, k+32))[0];
}
if (!(warm > 0)) throw new Error('warmup did not execute');
const t0 = performance.now(), d = distances(labBatch(first), labBatch(second));
const t1 = performance.now(), [app, back] = camBatch(xyz);
const t2 = performance.now(), k = cctBatch(uv);
const t3 = performance.now();
let h1 = 2166136261, h2 = h1, h3 = h1, h4 = h1;
for (const x of d) h1 = laneHash(h1, x, 16384.0);
for (let i = 0; i < app.length; i++) { h2 = laneHash(h2, app[i], 4096.0); h3 = laneHash(h3, back[i], 1048576.0); }
for (let i = 0; i < k.length; i += 2) {
    if (!(k[i] >= 1000.0 && k[i] <= 40000.0)) throw new Error('invalid CCT');
    h4 = laneHash(laneHash(h4, k[i], 128.0), k[i+1], 1048576.0);
}
console.log(Math.round((t1-t0)*1e6), Math.round((t2-t1)*1e6), Math.round((t3-t2)*1e6), h1, h2, h3, h4);
