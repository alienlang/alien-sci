// Matched scalar astronomy baseline. See README.md for workloads and coefficient sources.
#![allow(unused_mut)]
use std::{env, fs, time::Instant};

const PI: f64 = 3.141592653589793;
const TAU: f64 = 6.283185307179586;
const D2R: f64 = 0.017453292519943295;

fn weight(v: [f64;9], n: usize) -> f64 {
  let mut acc = 0.0;
  for i in 0..n { acc += (i+1) as f64*v[i]; }
  acc
}
fn escale(v:[f64;9],c:f64)->f64 {v[c.abs() as usize]}

fn wrap(x: f64) -> f64 {
  return x - TAU * f64::floor(x / TAU);
}

fn asrad(x: f64) -> f64 {
  return x * 4.84813681109536e-6;
}

fn fa(u: f64, a: f64, b: f64, c: f64, d: f64, e: f64) -> f64 {
  return TAU * ((((a*u+b)*u+c)*u+d)*u+e) / 1296000.0;
}

fn nutation(tb: &[f64], u: f64) -> [f64; 9] {
  let mut l: f64 = wrap(asrad(485868.249036+1717915923.2178*u));
  let mut lp: f64 = wrap(asrad(1287104.79305+129596581.0481*u));
  let mut f: f64 = wrap(asrad(335779.526232+1739527262.8478*u));
  let mut d: f64 = wrap(asrad(1072260.70369+1602961601.2090*u));
  let mut om: f64 = wrap(asrad(450160.398036-6962890.5431*u));
  let mut p: f64 = 0.0;
  let mut e: f64 = 0.0;
  for j in 0..77 {
    let mut i: usize = (76-j)*11;
    let mut a: f64 = (((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om;
    let mut s: f64 = f64::sin(a);
    let mut c: f64 = f64::cos(a);
    p += (tb[i+5]+tb[i+6]*u)*s+tb[i+7]*c;
    e += (tb[i+8]+tb[i+9]*u)*c+tb[i+10]*s;
  }
  return [asrad(p*1e-7-0.000135),asrad(e*1e-7+0.000388),0.0,0.0,0.0,0.0,0.0,0.0,0.0];
}

fn obliquity(u: f64) -> f64 {
  return asrad(((((-0.0000000434*u-0.000000576)*u+0.00200340)*u-0.0001831)*u-46.836769)*u+84381.406);
}

fn matrix(u: f64, n: [f64; 9]) -> [f64; 9] {
  let mut ga: f64 = asrad(((((0.0000000260*u-0.000002788)*u-0.00031238)*u+0.4932044)*u+10.556378)*u-0.052928);
  let mut ph: f64 = asrad(((((-0.0000000176*u-0.000000440)*u+0.00053289)*u+0.0511268)*u-46.811016)*u+84381.412819);
  let mut ps: f64 = n[0]+asrad(((((-0.0000000148*u-0.000026452)*u-0.00018522)*u+1.5584175)*u+5038.481484)*u-0.041775);
  let mut eps: f64 = obliquity(u)+n[1];
  let mut cg: f64 = f64::cos(ga);
  let mut sg: f64 = f64::sin(ga);
  let mut cp: f64 = f64::cos(ph);
  let mut sp: f64 = f64::sin(ph);
  let mut cs: f64 = f64::cos(ps);
  let mut ss: f64 = f64::sin(ps);
  let mut q: f64 = f64::cos(eps);
  let mut s: f64 = f64::sin(eps);
  let mut k: f64 = cp*sg;
  let mut l: f64 = cp*cg;
  let mut a: f64 = cs*cg+ss*k;
  let mut b: f64 = cs*sg-ss*l;
  let mut c: f64 = -ss*sp;
  let mut d: f64 = ss*cg-cs*k;
  let mut e: f64 = ss*sg+cs*l;
  let mut f: f64 = cs*sp;
  let mut g: f64 = sp*sg;
  let mut h: f64 = -sp*cg;
  return [a,b,c,q*d-s*g,q*e-s*h,q*f-s*cp,s*d+q*g,s*e+q*h,s*f+q*cp];
}

fn gast(tb: &[f64], days: f64, u: f64, n: [f64; 9]) -> f64 {
  let mut l: f64 = wrap(fa(u,-0.00024470,0.051635,31.8792,1717915923.2178,485868.249036));
  let mut lp: f64 = wrap(fa(u,-0.00001149,0.000136,-0.5532,129596581.0481,1287104.793048));
  let mut f: f64 = wrap(fa(u,0.00000417,-0.001037,-12.7512,1739527262.8478,335779.526232));
  let mut d: f64 = wrap(fa(u,-0.00003169,0.006593,-6.3706,1602961601.2090,1072260.703692));
  let mut om: f64 = wrap(fa(u,-0.00005939,0.0077022,7.4722,-6962890.5431,450160.398036));
  let mut ve: f64 = 3.176146697+1021.3285546211*u;
  let mut ea: f64 = 1.753470314+628.3075849991*u;
  let mut pa: f64 = u*(0.024381750+0.00000538691*u);
  let mut eq: f64 = 0.0;
  for j in 0..33 {
    let mut i: usize = 847+(32-j)*10;
    let mut a: f64 = ((((((tb[i]*l+tb[i+1]*lp)+tb[i+2]*f)+tb[i+3]*d)+tb[i+4]*om)+tb[i+5]*ve)+tb[i+6]*ea)+tb[i+7]*pa;
    eq += tb[i+8]*f64::sin(a)+tb[i+9]*f64::cos(a);
  }
  let mut corr: f64 = asrad(eq-0.00000087*u*f64::sin(om))+n[0]*f64::cos(obliquity(u));
  let mut gm: f64 = ((((-0.0000000368*u-0.000029956)*u-0.00000044)*u+1.3915817)*u+4612.156534)*u+0.014506;
  let mut era: f64 = days-f64::floor(days)+0.7790572732640+0.00273781191135448*days;
  return wrap(TAU*(era+gm/1296000.0)+corr);
}

fn vsop(tb: &[f64], off: usize, count: usize, tau: f64) -> f64 {
  let mut acc: f64 = 0.0;
  for j in 0..count {
    let mut i: usize = off+3*(count-1-j);
    acc += tb[i]*f64::cos(tb[i+1]+tb[i+2]*tau);
  }
  return acc;
}

fn sun_l(tb: &[f64], tau: f64) -> f64 {
  return (vsop(tb,1837,95,tau)+vsop(tb,2122,95,tau)+vsop(tb,2407,95,tau)+vsop(tb,2692,31,tau))+tau*((vsop(tb,2785,32,tau))+tau*((vsop(tb,2881,2,tau))));
}

fn sun_b(tb: &[f64], tau: f64) -> f64 {
  return vsop(tb,2887,61,tau);
}

fn sun_r(tb: &[f64], tau: f64) -> f64 {
  return (vsop(tb,3070,95,tau)+vsop(tb,3355,95,tau)+vsop(tb,3640,57,tau))+tau*((vsop(tb,3811,9,tau))+tau*((vsop(tb,3838,1,tau))));
}

fn sun(tb: &[f64], days: f64) -> [f64; 9] {
  let mut tau: f64 = days/365250.0;
  let mut radius: f64 = sun_r(tb,tau);
  let mut lon: f64 = wrap(sun_l(tb,tau)+PI-asrad(0.09033+20.4898/radius));
  let mut q: f64 = lon-D2R*tau*(13.97+0.031*tau);
  let mut lat: f64 = -sun_b(tb,tau)+1.8980311632237755e-7*(f64::cos(q)-f64::sin(q));
  return [lon,lat,radius,0.0,0.0,0.0,0.0,0.0,0.0];
}

fn moon(tb: &[f64], u: f64) -> [f64; 9] {
  let mut ll: f64 = wrap(D2R*((((-1.5338834862103876e-8*u+0.0000018558350236893465)*u-0.0015786)*u+481267.88123421)*u+218.3164477));
  let mut d: f64 = wrap(D2R*((((-8.8444699951351e-9*u+0.0000018319447192367393)*u-0.0018819)*u+445267.1114034)*u+297.8501921));
  let mut sm: f64 = wrap(D2R*(((4.083299306104533e-8*u-0.0001535)*u+35999.0502909)*u+357.5291092));
  let mut mm: f64 = wrap(D2R*((((-6.797172376291463e-8*u+0.000014347406705978565)*u+0.0087414)*u+477198.8675055)*u+134.9633964));
  let mut f: f64 = wrap(D2R*((((1.1583324641197253e-9*u-0.0000002836074872376631)*u-0.0036539)*u+483202.0175233)*u+93.272095));
  let mut a1: f64 = D2R*(119.75+131.849*u);
  let mut a2: f64 = D2R*(53.09+479264.29*u);
  let mut a3: f64 = D2R*(313.45+481266.484*u);
  let mut ecc: f64 = (-0.0000074*u-0.002516)*u+1.0;
  let mut es: [f64; 9] = [1.0,ecc,ecc*ecc,0.0,0.0,0.0,0.0,0.0,0.0];
  let mut sl: f64 = 3958.0*f64::sin(a1)+1962.0*f64::sin(ll-f)+318.0*f64::sin(a2);
  let mut sr: f64 = 0.0;
  let mut sb: f64 = (-2235.0*f64::sin(ll)+382.0*f64::sin(a3))+(175.0*f64::sin(a1-f)+175.0*f64::sin(a1+f))+(127.0*f64::sin(ll-mm)-115.0*f64::sin(ll+mm));
  for j in 0..60 {
    let mut i: usize = 1177+j*6;
    let mut a: f64 = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f;
    let mut e: f64 = escale(es,tb[i+1]);
    sl += e*(tb[i+4]*f64::sin(a));
    sr += e*(tb[i+5]*f64::cos(a));
  }
  for j in 0..60 {
    let mut i: usize = 1537+j*5;
    let mut a: f64 = ((tb[i]*d+tb[i+1]*sm)+tb[i+2]*mm)+tb[i+3]*f;
    sb += escale(es,tb[i+1])*(tb[i+4]*f64::sin(a));
  }
  return [wrap(ll+D2R*(1e-6*sl)),D2R*(1e-6*sb),385000.56+1e-3*sr,0.0,0.0,0.0,0.0,0.0,0.0];
}

fn apparent(u: f64, p: [f64; 9], n: [f64; 9]) -> [f64; 9] {
  let mut lon: f64 = wrap(p[0]+n[0]);
  let mut b: f64 = p[1];
  let mut eps: f64 = obliquity(u)+n[1];
  let mut x: f64 = f64::cos(b)*f64::cos(lon);
  let mut y0: f64 = f64::cos(b)*f64::sin(lon);
  let mut z0: f64 = f64::sin(b);
  let mut y: f64 = f64::cos(eps)*y0-f64::sin(eps)*z0;
  let mut z: f64 = f64::cos(eps)*z0+f64::sin(eps)*y0;
  return [lon,b,p[2],wrap(f64::atan2(y,x)),f64::atan2(z,f64::sqrt(x*x+y*y)),0.0,0.0,0.0,0.0];
}

fn orient_checksum(tb: &[f64], days: f64) -> f64 {
  let mut u: f64 = days/36525.0;
  let mut n: [f64; 9] = nutation(tb,u);
  let mut p: [f64; 9] = matrix(u,nutation(tb,u));
  return 10000.0*(n[0]+2.0*n[1])+weight(p,9);
}

fn ephem_checksum(tb: &[f64], days: f64) -> f64 {
  let mut u: f64 = days/36525.0;
  let mut s: [f64; 9] = apparent(u,sun(tb,days),nutation(tb,u));
  let mut l: [f64; 9] = apparent(u,moon(tb,u),nutation(tb,u));
  return weight(s,5)+(weight(l,5)-2.999997*l[2]);
}

fn bend(x: f64) -> f64 {
  let mut d: f64 = x*57.29577951308232;
  let mut a: f64 = D2R*(d+10.3/(d+5.11));
  return 0.000296705972839036*(f64::cos(a)/f64::sin(a));
}

fn horizontal(ra: f64, dec: f64, p: [f64; 9], site: [f64; 9]) -> [f64; 9] {
  let mut x: f64 = f64::cos(dec)*f64::cos(ra);
  let mut y: f64 = f64::cos(dec)*f64::sin(ra);
  let mut z: f64 = f64::sin(dec);
  let mut xx: f64 = (p[0]*x+p[1]*y)+p[2]*z;
  let mut yy: f64 = (p[3]*x+p[4]*y)+p[5]*z;
  let mut zz: f64 = (p[6]*x+p[7]*y)+p[8]*z;
  let mut mer: f64 = site[1]*xx+site[0]*yy;
  let mut e: f64 = site[1]*yy-site[0]*xx;
  let mut n: f64 = site[3]*zz-site[2]*mer;
  let mut u: f64 = site[3]*mer+site[2]*zz;
  let mut a: f64 = f64::atan2(u,f64::sqrt(n*n+e*e));
  if a <= -0.05235987755982989 || a == 1.5707963267948966 { return [wrap(f64::atan2(e,n)),a,0.0,0.0,0.0,0.0,0.0,0.0,0.0]; }
  let mut w: f64 = f64::min(1.0,f64::max(0.0,(a+0.05235987755982989)/0.03490658503988659));
  let mut b: f64 = bend(f64::max(a,-0.017453292519943295))-bend(1.5707963267948966);
  return [wrap(f64::atan2(e,n)),a+w*b,0.0,0.0,0.0,0.0,0.0,0.0,0.0];
}

fn orient_sweep(tb: &[f64], count: usize) -> f64 {
  let mut acc: f64 = 0.0;
  for i in 0..count {
    acc += orient_checksum(tb,((i as f64)-25000.0)*1.375+0.125);
  }
  return acc;
}

fn ephem_sweep(tb: &[f64], count: usize) -> f64 {
  let mut acc: f64 = 0.0;
  for i in 0..count {
    acc += ephem_checksum(tb,(i as f64)*4.0-70000.0+0.25);
  }
  return acc;
}

fn horiz_sweep(tb: &[f64], rows: &[f64], count: usize) -> f64 {
  for i in 0..count {
    assert!((-TAU..=TAU).contains(&rows[2*i]) && (-PI/2.0..=PI/2.0).contains(&rows[2*i+1]));
  }
  let mut out = vec![0.0; 2*count];
  let mut days: f64 = 8000.125;
  let mut u: f64 = days/36525.0;
  let mut pn: [f64; 9] = matrix(u,nutation(tb,u));
  let mut lst: f64 = gast(tb,days,u,nutation(tb,u))-1.2;
  let mut site: [f64; 9] = [f64::sin(lst),f64::cos(lst),f64::sin(0.73),f64::cos(0.73),0.0,0.0,0.0,0.0,0.0];
  for i in 0..count {
    let mut v: [f64; 9] = horizontal(rows[2*i],rows[2*i+1],pn,site);
    out[2*i] = v[0];
    out[2*i+1] = v[1];
  }
  let mut acc: f64 = 0.0;
  for i in 0..count {
    acc += out[2*i]+2.0*out[2*i+1];
  }
  return acc;
}

fn quant(sum:f64,n:f64) -> u32 {(0.5+1e6*(sum/n)) as u32}
fn main() {
  let tb: Vec<f64> = fs::read_to_string(env::args().nth(1).expect("coefficient path")).unwrap()
    .split_ascii_whitespace().map(|x| x.parse::<f64>().unwrap()).collect();
  assert_eq!(tb.len(),3841);
  let mut rows=vec![0.0;200000];
  for i in 0..100000 {
    rows[2*i]=((i*73)%628318) as f64/100000.0;
    rows[2*i+1]=(((i*137)%314150) as f64-157075.0)/100000.0;
  }
  std::hint::black_box(orient_sweep(&tb,50000)+ephem_sweep(&tb,20000)+horiz_sweep(&tb,&rows,100000));
  let t0=Instant::now(); let a=quant(orient_sweep(&tb,50000),50000.0); let t1=Instant::now();
  let b=quant(ephem_sweep(&tb,20000),20000.0); let t2=Instant::now();
  let c=quant(horiz_sweep(&tb,&rows,100000),100000.0); let t3=Instant::now();
  println!("{} {} {} {} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),a,b,c);
}
