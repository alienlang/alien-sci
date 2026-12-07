use std::time::Instant;

fn sq(x: f64) -> f64 { x*x }

// Same diagonal equilibration and fixed-size Cholesky as the other native arms.
fn solve(a: &[f64;36], b: &mut [f64;6]) {
    let mut s = [0.0;6];
    let mut l = [0.0;36];
    for i in 0..6 { s[i]=a[7*i].sqrt(); }
    for i in 0..6 {
        for j in 0..=i {
            let mut x=if i==j {1.0} else {a[6*i+j]/s[i]/s[j]};
            for k in 0..j { x-=l[6*i+k]*l[6*j+k]; }
            l[6*i+j]=if i==j {x.sqrt()} else {x/l[7*j]};
        }
    }
    for i in 0..6 {
        let mut x=b[i]/s[i];
        for j in 0..i { x-=l[6*i+j]*b[j]; }
        b[i]=x/l[7*i];
    }
    for i in (0..6).rev() {
        let mut x=b[i];
        for j in i+1..6 { x-=l[6*j+i]*b[j]; }
        b[i]=x/l[7*i];
    }
    for i in 0..6 { b[i]/=s[i]; }
}

fn root(a: f64,b: f64) -> f64 {
    let h=0.5*b;
    let d=(sq(h)+a).sqrt();
    if h<0.0 {(d-h)/a} else {1.0/(d+h)}
}

fn laminate(i: usize) -> f64 {
    let index=[0,2,4,2,1,5,4,5,3];
    let e=12.0+0.01*(i%23) as f64;
    let d=1.0-0.04*3.0/e;
    let (q1,q2,g)=(e/d,3.0/d,1.1);
    let q12=0.2*q2;
    let (u,v)=(q1-q12-2.0*g,q2-q12-2.0*g);
    let mut pack=[0.0;18];
    let mut trig=[(0.0,0.0);8];
    for (j, t) in trig.iter_mut().enumerate() {
        let th=0.08*(j as f64-3.0)+0.002*(i%37) as f64;
        let (s,c)=th.sin_cos();
        *t=(c,s);
        let (x,y,z)=(sq(c),sq(s),c*s);
        let (w,mid)=((u+v)*sq(z),(j as f64-7.5)*0.05);
        let q=[q1*x+q2*y-w,q1*y+q2*x-w,q12+w,g+w,z*(u*x-v*y),z*(u*y-v*x)];
        for k in 0..6 { pack[k]+=0.1*q[k]; pack[12+k]+=0.1*(sq(mid)+sq(0.05)/12.0)*q[k]; }
    }
    let mut a=[0.0;36];
    for j in 0..6 { for k in 0..6 { a[6*j+k]=pack[6*(j/3+k/3)+index[3*(j%3)+k%3]]; } }
    let (s,c)=(0.025*(i%65) as f64).sin_cos();
    let mut b=[sq(c),sq(s),c*s,0.0,0.0,0.0];
    solve(&a,&mut b);
    let (mut wu,mut hh)=(1e100_f64,1e100_f64);
    for j in 0..16 {
        let (c,s)=trig[if j<8 {j} else {15-j}];
        let (x,y,z)=(sq(c),sq(s),c*s);
        let (e1,e2)=(x*b[0]+y*b[1]+z*b[2],y*b[0]+x*b[1]-z*b[2]);
        let (s1,s2)=(q1*e1+q12*e2,q12*e1+q2*e2);
        let tau=g*(2.0*z*(b[1]-b[0])+(x-y)*b[2])/3.0;
        let (a0,b0)=(s1/80.0_f64.sqrt(),s2/35.0_f64.sqrt());
        let tw=root(sq(a0)+sq(b0)-0.8*a0*b0+sq(tau),-0.025*s1+(2.0/35.0)*s2);
        let ft=if s1>=0.0 {(sq(s1/10.0)+sq(tau)).sqrt()} else {-s1/8.0};
        let mc=if s2<0.0 {root(sq(s2/4.0)+sq(tau),(sq(7.0/4.0)-1.0)*(s2/7.0))}
               else {1.0/(sq(s2/5.0)+sq(tau)).sqrt()};
        wu=wu.min(tw);
        hh=hh.min(if ft>0.0 {(1.0/ft).min(mc)} else {mc});
    }
    a[0]+a[21]+(wu+hh)
}

fn plate(i: usize) -> f64 {
    let (a,b)=(1.0+0.013*(i%23) as f64,1.0+0.009*(i%17) as f64);
    let (d1,d2,q)=(1.0+0.03*(i%13) as f64,0.8+0.02*(i%11) as f64,1.0+0.01*(i%31) as f64);
    let (mut w,mut mx,mut my,mut mxy,mut cr)=(0.0,0.0,0.0,0.0,1e100_f64);
    for m in 1..=25 {
        let u=std::f64::consts::PI*m as f64;
        let kx=u/a;
        let x=sq(kx);
        let (sx,cx)=(u*0.41).sin_cos();
        for n in 1..=25 {
            let v=std::f64::consts::PI*n as f64;
            let ky=v/b;
            let y=sq(ky);
            let k=d1*sq(x)+1.68*x*y+d2*sq(y);
            cr=cr.min(k/(x+0.2*y));
            if m%2!=0 && n%2!=0 {
                let g=((q*(4.0/u))*(4.0/v))/k;
                let (sy,cy)=(v*0.37).sin_cos();
                let t=g*sx*sy;
                w+=t; mx+=(d1*x+0.22*y)*t; my+=(0.22*x+d2*y)*t; mxy-=0.62*g*kx*ky*cx*cy;
            }
        }
    }
    (w+0.001*(mx+my+mxy))+0.01*cr
}

const NODES: [f64;10]=[0.9956571630258081,0.9739065285171717,0.9301574913557082,0.8650633666889845,
    0.7808177265864169,0.6794095682990244,0.5627571346686047,0.4333953941292472,0.2943928627014602,0.1488743389816312];
const WEIGHTS: [f64;10]=[0.011694638867371874,0.03255816230796473,0.054755896574352,0.07503967481091995,
    0.09312545458369761,0.10938715880229764,0.12349197626206585,0.13470921731147333,0.14277593857706008,0.1477391049013385];
const GAUSS: [f64;5]=[0.06667134430868814,0.1494513491505806,0.21908636251598204,0.26926671930999635,0.29552422471475287];

fn density(x: f64,load: f64,kind: usize) -> f64 {
    let u=1.0-x;
    let g=if kind%2==0 {(2.0+x)*(0.886+x*(4.64+x*(-13.32+x*(14.72-5.6*x))))/(u*u.sqrt())}
        else {3.0*x.sqrt()*(1.99-x*u*(2.15+x*(-3.93+2.7*x)))/((2.0+4.0*x)*u*u.sqrt())};
    let k=load*g;
    let num=if kind>=2 {0.82*(45.0-k)} else {1.0};
    num/(1e-8*(0.82*k).powf(2.7))
}

fn fracture(i: usize) -> f64 {
    let a=0.27+0.001*(i%31) as f64;
    let (b,load)=(a+0.07+0.001*(i%17) as f64,1.8+0.03*(i%19) as f64);
    let (m,h)=((a+b)*0.5,(b-a)*0.5);
    let (mut k,mut g)=(0.1494455540029169*density(m,load,i%4),0.0);
    for j in 0..10 {
        let t=h*NODES[j];
        let y=density(m-t,load,i%4)+density(m+t,load,i%4);
        k+=WEIGHTS[j]*y;
        if j%2!=0 { g+=GAUSS[j/2]*y; }
    }
    assert!((k-g).abs()<=1.2e-14*k,"quadrature exceeded one panel");
    (h*k)*1e-7
}

fn sweep(f: fn(usize)->f64,n: usize) -> i64 {
    (0..n).map(|i| (1e7*f(i)+0.123456789) as i64).sum()
}

fn main() {
    let work: [(fn(usize)->f64,usize);3]=[(laminate,5000),(plate,400),(fracture,10000)];
    let mut ns=[0;3];
    let mut sum=[0;3];
    for (j,(f,n)) in work.into_iter().enumerate() {
        let warm=sweep(f,n);
        let start=Instant::now();
        sum[j]=sweep(f,n);
        ns[j]=start.elapsed().as_nanos();
        assert_eq!(warm,sum[j]);
    }
    println!("{} {} {} {} {} {}",ns[0],ns[1],ns[2],sum[0],sum[1],sum[2]);
}
