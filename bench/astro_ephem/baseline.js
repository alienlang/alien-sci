// Matched scalar astronomy baseline. See README.md for workloads and coefficient sources.
'use strict';
const fs = require('node:fs');
const PI = Math.PI, TAU = 2 * PI, D2R = PI / 180;
function weight(v, n) {
  let acc = 0;
  for (let i=0; i<n; ++i) acc += (i+1)*v[i];
  return acc;
}
function escale(v, c) { return v[Math.abs(c)]; }

function wrap(x) {
  return x - TAU * Math.floor(x / TAU);
}

function asrad(x) {
  return x * 4.84813681109536e-6;
}

function fa(u, a, b, c, d, e) {
  return TAU * ((((a*u+b)*u+c)*u+d)*u+e) / 1296000.0;
}

function nutation(tb, u) {
  let l = wrap(asrad(485868.249036+1717915923.2178*u));
  let lp = wrap(asrad(1287104.79305+129596581.0481*u));
  let f = wrap(asrad(335779.526232+1739527262.8478*u));
  let d = wrap(asrad(1072260.70369+1602961601.2090*u));
  let om = wrap(asrad(450160.398036-6962890.5431*u));
  let p = 0.0;
  let e = 0.0;
  for (let j=0; j<77; ++j) {
    let i = (76-j)*11;
    let a = (((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om;
    let s = Math.sin(a);
    let c = Math.cos(a);
    p += (tb[i+5]+tb[i+6]*u)*s+tb[i+7]*c;
    e += (tb[i+8]+tb[i+9]*u)*c+tb[i+10]*s;
  }
  return [asrad(p*1e-7-0.000135),asrad(e*1e-7+0.000388)];
}

function obliquity(u) {
  return asrad(((((-0.0000000434*u-0.000000576)*u+0.00200340)*u-0.0001831)*u-46.836769)*u+84381.406);
}

function matrix(u, n) {
  let ga = asrad(((((0.0000000260*u-0.000002788)*u-0.00031238)*u+0.4932044)*u+10.556378)*u-0.052928);
  let ph = asrad(((((-0.0000000176*u-0.000000440)*u+0.00053289)*u+0.0511268)*u-46.811016)*u+84381.412819);
  let ps = n[0]+asrad(((((-0.0000000148*u-0.000026452)*u-0.00018522)*u+1.5584175)*u+5038.481484)*u-0.041775);
  let eps = obliquity(u)+n[1];
  let cg = Math.cos(ga);
  let sg = Math.sin(ga);
  let cp = Math.cos(ph);
  let sp = Math.sin(ph);
  let cs = Math.cos(ps);
  let ss = Math.sin(ps);
  let q = Math.cos(eps);
  let s = Math.sin(eps);
  let k = cp*sg;
  let l = cp*cg;
  let a = cs*cg+ss*k;
  let b = cs*sg-ss*l;
  let c = -ss*sp;
  let d = ss*cg-cs*k;
  let e = ss*sg+cs*l;
  let f = cs*sp;
  let g = sp*sg;
  let h = -sp*cg;
  return [a,b,c,q*d-s*g,q*e-s*h,q*f-s*cp,s*d+q*g,s*e+q*h,s*f+q*cp];
}

function gast(tb, days, u, n) {
  let l = wrap(fa(u,-0.00024470,0.051635,31.8792,1717915923.2178,485868.249036));
  let lp = wrap(fa(u,-0.00001149,0.000136,-0.5532,129596581.0481,1287104.793048));
  let f = wrap(fa(u,0.00000417,-0.001037,-12.7512,1739527262.8478,335779.526232));
  let d = wrap(fa(u,-0.00003169,0.006593,-6.3706,1602961601.2090,1072260.703692));
  let om = wrap(fa(u,-0.00005939,0.0077022,7.4722,-6962890.5431,450160.398036));
  let ve = 3.176146697+1021.3285546211*u;
  let ea = 1.753470314+628.3075849991*u;
  let pa = u*(0.024381750+0.00000538691*u);
  let eq = 0.0;
  for (let j=0; j<33; ++j) {
    let i = 847+(32-j)*10;
    let a = ((((((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om)+tb[i+5]*ve)+tb[i+6]*ea)+tb[i+7]*pa;
    eq += tb[i+8]*Math.sin(a)+tb[i+9]*Math.cos(a);
  }
  let corr = asrad(eq-0.00000087*u*Math.sin(om))+n[0]*Math.cos(obliquity(u));
  let gm = ((((-0.0000000368*u-0.000029956)*u-0.00000044)*u+1.3915817)*u+4612.156534)*u+0.014506;
  let era = days-Math.floor(days)+0.7790572732640+0.00273781191135448*days;
  return wrap(TAU*(era+gm/1296000.0)+corr);
}

function vsop(tb, off, count, tau) {
  let acc = 0.0;
  for (let j=0; j<count; ++j) {
    let i = off+3*(count-1-j);
    acc += tb[i]*Math.cos(tb[i+1]+tb[i+2]*tau);
  }
  return acc;
}

function sun_l(tb, tau) {
  return (vsop(tb,1837,95,tau)+vsop(tb,2122,95,tau)+vsop(tb,2407,95,tau)+vsop(tb,2692,31,tau))+tau*((vsop(tb,2785,32,tau))+tau*((vsop(tb,2881,2,tau))));
}

function sun_b(tb, tau) {
  return vsop(tb,2887,61,tau);
}

function sun_r(tb, tau) {
  return (vsop(tb,3070,95,tau)+vsop(tb,3355,95,tau)+vsop(tb,3640,57,tau))+tau*((vsop(tb,3811,9,tau))+tau*((vsop(tb,3838,1,tau))));
}

function sun(tb, days) {
  let tau = days/365250.0;
  let radius = sun_r(tb,tau);
  let lon = wrap(sun_l(tb,tau)+PI-asrad(0.09033+20.4898/radius));
  let q = lon-D2R*tau*(13.97+0.031*tau);
  let lat = -sun_b(tb,tau)+1.8980311632237755e-7*(Math.cos(q)-Math.sin(q));
  return [lon,lat,radius];
}

function moon(tb, u) {
  let ll = wrap(D2R*((((-1.5338834862103876e-8*u+0.0000018558350236893465)*u-0.0015786)*u+481267.88123421)*u+218.3164477));
  let d = wrap(D2R*((((-8.8444699951351e-9*u+0.0000018319447192367393)*u-0.0018819)*u+445267.1114034)*u+297.8501921));
  let sm = wrap(D2R*(((4.083299306104533e-8*u-0.0001535)*u+35999.0502909)*u+357.5291092));
  let mm = wrap(D2R*((((-6.797172376291463e-8*u+0.000014347406705978565)*u+0.0087414)*u+477198.8675055)*u+134.9633964));
  let f = wrap(D2R*((((1.1583324641197253e-9*u-0.0000002836074872376631)*u-0.0036539)*u+483202.0175233)*u+93.272095));
  let a1 = D2R*(119.75+131.849*u);
  let a2 = D2R*(53.09+479264.29*u);
  let a3 = D2R*(313.45+481266.484*u);
  let ecc = (-0.0000074*u-0.002516)*u+1.0;
  let es = [1.0,ecc,ecc*ecc];
  let sl = 3958.0*Math.sin(a1)+1962.0*Math.sin(ll-f)+318.0*Math.sin(a2);
  let sr = 0.0;
  let sb = (-2235.0*Math.sin(ll)+382.0*Math.sin(a3))+(175.0*Math.sin(a1-f)+175.0*Math.sin(a1+f))+(127.0*Math.sin(ll-mm)-115.0*Math.sin(ll+mm));
  for (let j=0; j<60; ++j) {
    let i = 1177+j*6;
    let a = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f;
    let e = escale(es,tb[i+1]);
    sl += e*(tb[i+4]*Math.sin(a));
    sr += e*(tb[i+5]*Math.cos(a));
  }
  for (let j=0; j<60; ++j) {
    let i = 1537+j*5;
    let a = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f;
    sb += escale(es,tb[i+1])*(tb[i+4]*Math.sin(a));
  }
  return [wrap(ll+D2R*(1e-6*sl)),D2R*(1e-6*sb),385000.56+1e-3*sr];
}

function apparent(u, p, n) {
  let lon = wrap(p[0]+n[0]);
  let b = p[1];
  let eps = obliquity(u)+n[1];
  let x = Math.cos(b)*Math.cos(lon);
  let y0 = Math.cos(b)*Math.sin(lon);
  let z0 = Math.sin(b);
  let y = Math.cos(eps)*y0-Math.sin(eps)*z0;
  let z = Math.cos(eps)*z0+Math.sin(eps)*y0;
  return [lon,b,p[2],wrap(Math.atan2(y,x)),Math.atan2(z,Math.sqrt(x*x+y*y))];
}

function orient_checksum(tb, days) {
  let u = days/36525.0;
  let n = nutation(tb,u);
  let p = matrix(u,nutation(tb,u));
  return 10000.0*(n[0]+2.0*n[1])+weight(p,9);
}

function ephem_checksum(tb, days) {
  let u = days/36525.0;
  let s = apparent(u,sun(tb,days),nutation(tb,u));
  let l = apparent(u,moon(tb,u),nutation(tb,u));
  return weight(s,5)+(weight(l,5)-2.999997*l[2]);
}

function bend(x) {
  let d = x*57.29577951308232;
  let a = D2R*(d+10.3/(d+5.11));
  return 0.000296705972839036*(Math.cos(a)/Math.sin(a));
}

function horizontal(ra, dec, p, site) {
  let x = Math.cos(dec)*Math.cos(ra);
  let y = Math.cos(dec)*Math.sin(ra);
  let z = Math.sin(dec);
  let xx = (p[0]*x+p[1]*y)+p[2]*z;
  let yy = (p[3]*x+p[4]*y)+p[5]*z;
  let zz = (p[6]*x+p[7]*y)+p[8]*z;
  let mer = site[1]*xx+site[0]*yy;
  let e = site[1]*yy-site[0]*xx;
  let n = site[3]*zz-site[2]*mer;
  let u = site[3]*mer+site[2]*zz;
  let a = Math.atan2(u,Math.sqrt(n*n+e*e));
  if (a <= -0.05235987755982989 || a === 1.5707963267948966) return [wrap(Math.atan2(e,n)),a];
  let w = Math.min(1.0,Math.max(0.0,(a+0.05235987755982989)/0.03490658503988659));
  let b = bend(Math.max(a,-0.017453292519943295))-bend(1.5707963267948966);
  return [wrap(Math.atan2(e,n)),a+w*b];
}

function orient_sweep(tb, count) {
  let acc = 0.0;
  for (let i=0; i<count; ++i) {
    acc += orient_checksum(tb,(i-25000.0)*1.375+0.125);
  }
  return acc;
}

function ephem_sweep(tb, count) {
  let acc = 0.0;
  for (let i=0; i<count; ++i) {
    acc += ephem_checksum(tb,i*4.0-70000.0+0.25);
  }
  return acc;
}

function horiz_sweep(tb, rows, count) {
  for (let i=0; i<count; ++i) {
    if (!(rows[2*i]>=-TAU && rows[2*i]<=TAU && rows[2*i+1]>=-PI/2 && rows[2*i+1]<=PI/2)) throw new Error('invalid star');
  }
  const out = new Float64Array(2*count);
  let days = 8000.125;
  let u = days/36525.0;
  let pn = matrix(u,nutation(tb,u));
  let lst = gast(tb,days,u,nutation(tb,u))-1.2;
  let site = [Math.sin(lst),Math.cos(lst),Math.sin(0.73),Math.cos(0.73)];
  for (let i=0; i<count; ++i) {
    let v = horizontal(rows[2*i],rows[2*i+1],pn,site);
    out[2*i] = v[0];
    out[2*i+1] = v[1];
  }
  let acc = 0.0;
  for (let i=0; i<count; ++i) {
    acc += out[2*i]+2.0*out[2*i+1];
  }
  return acc;
}

const tb = Float64Array.from(fs.readFileSync(process.argv[2], 'utf8').trim().split(/\s+/), Number);
if (tb.length !== 3841) throw new Error('coefficient table length');
const rows = new Float64Array(200000);
for (let i=0; i<100000; ++i) {
  rows[2*i]=((i*73)%628318)/100000;
  rows[2*i+1]=(((i*137)%314150)-157075)/100000;
}
function quant(sum,n) { return Math.trunc(0.5+1e6*(sum/n)); }
function ns() { return performance.now()*1e6; }
let warm = 0;
for (let i=0; i<500; ++i) warm += orient_sweep(tb,8)+ephem_sweep(tb,8)+horiz_sweep(tb,rows,16);
warm += orient_sweep(tb,50000)+ephem_sweep(tb,20000)+horiz_sweep(tb,rows,100000);
if (!Number.isFinite(warm)) throw new Error('invalid warmup');
const t0=ns(), a=quant(orient_sweep(tb,50000),50000), t1=ns();
const b=quant(ephem_sweep(tb,20000),20000), t2=ns();
const c=quant(horiz_sweep(tb,rows,100000),100000), t3=ns();
console.log(Math.round(t1-t0),Math.round(t2-t1),Math.round(t3-t2),a,b,c);
