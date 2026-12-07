"use strict";
// Native binary64 Number arithmetic throughout; no BigInt or typed-array integer conversion.
const quant = x => Math.floor(x * 10000 + .5);

function pk() {
    let sum = 0;
    const doses = [10, 12, 9, 11];
    for (let i = 0; i < 2000; ++i) {
        const v1 = 6 + .05*(i%31), v2 = 12 + .1*(i%37);
        const cl = .9 + .025*(i%19), q = 1.6 + .03*(i%23);
        const k = cl/v1, scale = Math.max(k,q/v1,q/v2), x = k/scale, u = (q/v1)/scale, v = (q/v2)/scale;
        const y = x+u-v, r = Math.sqrt(u)*Math.sqrt(v), d2 = 2*r;
        const gap = Math.sqrt(y*y+d2*d2), ar = .5*(x+u+v+gap), a = scale*ar, b = k*(v/ar);
        const small = (d2/gap)*(r/(gap+Math.abs(y))), w = y < 0 ? small : 1-small, w2 = y < 0 ? 1-small : small;
        for (let j = 0; j < 64; ++j) {
            let c = 0;
            for (let z = 0; z < 4 && 16*z <= j; ++z) {
                const t = .25*j-4*z;
                c += doses[z]/v1*(w*Math.exp(-a*t)+w2*Math.exp(-b*t));
            }
            const above = c >= .7, ratio = above ? .7/c : c/.7, e = ratio*ratio;
            sum += quant(c+(above ? 1/(1+e) : e/(1+e)));
        }
    }
    return sum;
}

function flow(j) { return .07 + (j < 128 ? j : j < 256 ? 256-j : 0)/128; }

function wind() {
    const dt = 1/512;
    let sum = 0;
    for (let i = 0; i < 500; ++i) {
        const rd = 1.8+.002*(i%65), c = .75+.005*(i%57), rp = .15+.002*(i%17);
        const d = Math.expm1(-(dt/c)/rd);
        let p = 0;
        for (let j = 0; j < 512; ++j) p += d*(p-rd*flow(j));
        p /= -Math.expm1(-(1/c)/rd);
        let avg = 0, carry = 0;
        for (let j = 0; j < 512; ++j) {
            const q = flow(j), add = q/512-carry, next = avg+add;
            carry = (next-avg)-add;
            avg = next;
            sum += quant(p+rp*q);
            p += d*(p-rd*q);
        }
        sum += quant(p+rp*flow(0))+quant((rp+rd)*avg);
    }
    return sum;
}

function trap(x) { return x === 0 ? 1 : x/-Math.expm1(-x); }
function gate(x,a,b) { const k = a+b; return x-Math.expm1(-.005*k)*(a/k-x); }
function half(s) {
    const v = s[0];
    s[1] = gate(s[1],trap(.1*(v+40)),4*Math.exp((-65-v)/18));
    s[2] = gate(s[2],.07*Math.exp(.05*(-65-v)),1/(1+Math.exp(.1*(-35-v))));
    s[3] = gate(s[3],.1*trap(.1*(v+55)),.125*Math.exp(.0125*(-65-v)));
}
function hh() {
    let sum = 0;
    for (let i = 0; i < 40; ++i) {
        const s = new Float64Array([-64.99637933119206,.052955086813008125,.5959941247398638,.31773239976086576]);
        sum += quant(s[0]+100);
        for (let j = 0; j < 4000; ++j) {
            const v = s[0];
            half(s);
            const na = 120*s[2]*(s[1]*(s[1]*s[1])), n2 = s[3]*s[3], k = 36*n2*n2;
            const ion = na*(v-50)+k*(v+77)+.3*(v+54.387);
            s[0] += (.5*i-ion)/(100+.5*(na+k+.3));
            half(s);
            sum += quant(s[0]+100) + (v < 0 && s[0] >= 0 ? 1e7 : 0);
        }
    }
    return sum;
}

const [job,r,w] = process.argv.slice(2);
const fn = {pk,wind,hh}[job], reps = Number(r), warm = Number(w);
if (!fn || !Number.isInteger(reps) || !Number.isInteger(warm) || reps < 1 || warm < 0) process.exit(2);
let sum = 0;
// Each invocation also executes the internal subject/segment/gate kernels many times.
for (let i = 0; i < warm; ++i) sum = fn();
const start = performance.now();
for (let i = 0; i < reps; ++i) sum = fn();
console.log(`WORKLOAD ${job} MS ${(performance.now()-start)/reps} CHECKSUM ${sum}`);
