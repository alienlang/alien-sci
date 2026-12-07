"use strict";
const fs = require("node:fs");
const {utm_value, ecef_value} = require("./kernels.cjs");
const lib = require("./geographiclib-geodesic.js");
const wgs = lib.Geodesic.WGS84;

function load(path, n) {
    const b = fs.readFileSync(path);
    if (b.byteLength !== 8*n || b.byteOffset % 8 !== 0) throw new Error("invalid fixture");
    return new Float64Array(b.buffer, b.byteOffset, n);
}

function scan(v, mode, step) {
    let s = 0;
    for (let i = 0; i < v.length; i += step) {
        if (mode === "inverse") {
            const d = wgs.Inverse(v[i], v[i+1], v[i+2], v[i+3], lib.Geodesic.ALL);
            s += d.s12 + 0.25*d.m12 + 0.125*(d.azi1+2.0*d.azi2) + 3.0*(d.M12+d.M21) + 1e-9*d.S12;
        } else if (mode === "utm") {
            s += utm_value(v[i], v[i+1]);
        } else {
            s += ecef_value(v[i], v[i+1], v[i+2]);
        }
    }
    return s;
}

function quantize(x) {
    if (!Number.isFinite(x)) throw new Error("nonfinite result");
    return Math.trunc(x/16.0);
}

const [, , mode, fixture, polygon] = process.argv;
const step = {inverse:4, utm:2, ecef:3}[mode];
if (!step) throw new Error("invalid mode");
const points = load(fixture, (mode === "inverse" ? 50000 : 250000)*step);
const ring = mode === "ecef" ? load(polygon, 20000) : null;
const k = step*4096;
const warm = scan(points.subarray(0,k), mode, step) + scan(points.subarray(k,k*2), mode, step);
if (!Number.isFinite(warm)) throw new Error("invalid warmup");
const start = process.hrtime.bigint();
const sum = scan(points, mode, step);
let area = 0, perimeter = 0;
if (ring) {
    const p = wgs.Polygon(false);
    for (let i = 0; i < ring.length; i += 2) p.AddPoint(ring[i],ring[i+1]);
    ({area, perimeter} = p.Compute(false,true));
}
const elapsed = process.hrtime.bigint() - start;
const poly = ring ? `${quantize(area*0.001)}:${quantize(perimeter)}` : "-";
console.log(`RESULT ${elapsed} ${quantize(sum)} ${poly}`);
