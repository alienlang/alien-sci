//! Standalone base-2^64 arithmetic for the Rust benchmark, with no crates or FFI.
use std::cmp::Ordering;

#[derive(Clone, PartialEq, Eq)]
pub enum Z {
    Small(i64),
    Big(i8, Vec<u64>),
}

impl Z {
    pub fn new(value: i64) -> Self { Self::Small(value) }
    fn from_word(sign: i8, value: u64) -> Self {
        if value == 0 { return Self::Small(0); }
        if sign < 0 && value == 1 << 63 { return Self::Small(i64::MIN); }
        if let Ok(v) = i64::try_from(value) { return Self::Small(v * i64::from(sign)); }
        Self::Big(sign, vec![value])
    }
    fn from_double(n: i128) -> Self {
        if let Ok(v) = i64::try_from(n) { return Self::Small(v); }
        let a = n.unsigned_abs();
        let s = n.signum() as i8;
        if a <= u64::MAX as u128 { Self::from_word(s, a as u64) }
        else { Self::Big(s, vec![a as u64, (a >> 64) as u64]) }
    }
    fn norm(sign: i8, mut limbs: Vec<u64>) -> Self {
        while limbs.last() == Some(&0) { limbs.pop(); }
        match limbs.as_slice() {
            [] => Self::Small(0),
            [a] if *a <= i64::MAX as u64 || (sign < 0 && *a == 1 << 63) => Self::from_word(sign, *a),
            _ => Self::Big(sign, limbs),
        }
    }
    pub fn sign(&self) -> i8 { match self { Self::Small(n) => n.signum() as i8, Self::Big(s, _) => *s } }
    fn len(&self) -> usize { match self { Self::Small(n) => usize::from(*n != 0), Self::Big(_, x) => x.len() } }
    fn lane(&self, i:usize) -> u64 {
        match self { Self::Small(n) => if i == 0 { n.unsigned_abs() } else { 0 }, Self::Big(_, a) => a.get(i).copied().unwrap_or(0) }
    }
    fn magcmp(&self, rhs:&Self) -> Ordering {
        self.len().cmp(&rhs.len()).then_with(|| (0..self.len()).rev().map(|i|self.lane(i))
                                                .cmp((0..rhs.len()).rev().map(|i|rhs.lane(i))))
    }
    pub fn cmp(&self, rhs:&Self) -> Ordering {
        if let (Self::Small(a),Self::Small(b))=(self,rhs) {return a.cmp(b);}
        self.sign().cmp(&rhs.sign()).then_with(|| if self.sign()<0 {rhs.magcmp(self)} else {self.magcmp(rhs)})
    }
    pub fn neg(&self) -> Self {
        match self {
            Self::Small(i64::MIN) => Self::Big(1, vec![1 << 63]),
            Self::Small(x) => Self::Small(-x),
            Self::Big(s, a) if *s > 0 && a.as_slice() == [1 << 63] => Self::Small(i64::MIN),
            Self::Big(s,a) => Self::Big(-s, a.clone()),
        }
    }
    pub fn abs(&self) -> Self { if self.sign()<0 {self.neg()} else {self.clone()} }
    pub fn zero(&self) -> bool { matches!(self,Self::Small(0)) }
    pub fn one(&self) -> bool { matches!(self,Self::Small(1)) }
    fn magadd(&self,rhs:&Self) -> Self {
        let n=self.len().max(rhs.len());let mut out=Vec::with_capacity(n+1);let mut carry=0u128;
        for i in 0..n {
            let s=self.lane(i) as u128+rhs.lane(i) as u128+carry;
            out.push(s as u64);carry=s>>64;
        }
        if carry!=0 {out.push(carry as u64);}
        Self::norm(self.sign(),out)
    }
    fn magsub(&self,rhs:&Self,sign:i8) -> Self {
        let mut out=Vec::with_capacity(self.len());let mut borrow=0u128;
        for i in 0..self.len() {
            let w=self.lane(i) as u128;let r=rhs.lane(i) as u128+borrow;
            out.push(w.wrapping_sub(r) as u64);borrow=u128::from(w<r);
        }
        debug_assert_eq!(borrow,0);
        Self::norm(sign,out)
    }
    pub fn add(&self,rhs:&Self) -> Self {
        if let (Self::Small(a),Self::Small(b))=(self,rhs) {return Self::from_double(*a as i128+*b as i128);}
        if self.zero() {return rhs.clone();}
        if rhs.zero() {return self.clone();}
        if self.sign()==rhs.sign(){self.magadd(rhs)}
        else if self.magcmp(rhs)==Ordering::Less {rhs.magsub(self,rhs.sign())}
        else{self.magsub(rhs,self.sign())}
    }
    pub fn sub(&self,rhs:&Self) -> Self {
        if let (Self::Small(a),Self::Small(b))=(self,rhs) {Self::from_double(*a as i128-*b as i128)}
        else if self.sign()==rhs.sign() {
            if self.magcmp(rhs)==Ordering::Less {rhs.magsub(self,-self.sign())} else {self.magsub(rhs,self.sign())}
        } else {self.add(&rhs.neg())}
    }
    pub fn mul(&self,rhs:&Self) -> Self {
        if let (Self::Small(a),Self::Small(b))=(self,rhs) {return Self::from_double((*a as i128) * (*b as i128));}
        if self.zero()||rhs.zero(){return Self::Small(0);}
        if self.one(){return rhs.clone();}
        if rhs.one(){return self.clone();}
        let mut out=vec![0u64;self.len()+rhs.len()];
        for i in 0..self.len(){
            let mut carry=0u128;let a=self.lane(i) as u128;
            for j in 0..rhs.len(){
                let v=a*rhs.lane(j) as u128+out[i+j] as u128+carry;
                out[i+j]=v as u64;carry=v>>64;
            }
            out[i+rhs.len()]=carry as u64;
        }
        Self::norm(self.sign()*rhs.sign(),out)
    }
    fn divrem(&self,rhs:&Self,rem:bool) -> (Self,Self) {
        assert!(!rhs.zero());
        if let (Self::Small(a),Self::Small(b))=(self,rhs) {
            let (x,y)=(*a as i128,*b as i128);
            return (Self::from_double(x/y),Self::Small((x%y) as i64));
        }
        if self.magcmp(rhs)==Ordering::Less {return (Self::Small(0),self.clone());}
        let mut q=vec![0u64;self.len()-rhs.len()+1];
        if rhs.len()==1 {
            let d=rhs.lane(0) as u128;let mut r=0u128;
            for i in (0..self.len()).rev(){let v=(r<<64) | self.lane(i) as u128;q[i]=(v/d) as u64;r=v%d;}
            return (Self::norm(self.sign()*rhs.sign(),q),Self::from_word(self.sign(),r as u64));
        }
        // Normalize the divisor to bound trial-digit corrections.
        let n=rhs.len();let shift=rhs.lane(n-1).leading_zeros();
        let norm=|x:&Self,extra:bool| {
            let mut a=Vec::with_capacity(x.len()+usize::from(extra));let mut c=0u128;
            for i in 0..x.len(){let v=((x.lane(i) as u128)<<shift)|c;a.push(v as u64);c=v>>64;}
            if extra{a.push(c as u64);}a
        };
        let mut u=norm(self,true);let v=norm(rhs,false);let top=v[n-1] as u128;let base=1u128<<64;
        for j in (0..q.len()).rev(){
            let hi=u[j+n] as u128;let hh=(hi<<64)|u[j+n-1] as u128;
            let mut d=if hi>=top {u64::MAX as u128} else {hh/top};let mut r=hh-d*top;
            while r<base&&d*v[n-2] as u128>((r<<64)|u[j+n-2] as u128){d-=1;r+=top;}
            let (mut carry,mut borrow)=(0u128,0u128);
            for i in 0..n {
                let p=d*v[i] as u128+carry;let b=(p as u64) as u128+borrow;let old=u[j+i] as u128;
                u[j+i]=old.wrapping_sub(b) as u64; borrow=u128::from(old<b);carry=p>>64;
            }
            let b=carry+borrow;u[j+n]=hi.wrapping_sub(b) as u64;
            if hi<b {
                d-=1;carry=0;
                for i in 0..n {carry+=u[j+i] as u128+v[i] as u128;u[j+i]=carry as u64;carry>>=64;}
                u[j+n]=u[j+n].wrapping_add(carry as u64);
            }
            q[j]=d as u64;
        }
        let r=if rem {
            for i in 0..n{u[i]=((((u[i+1] as u128)<<64)|u[i] as u128)>>shift) as u64;}
            u.truncate(n);Self::norm(self.sign(),u)
        } else {Self::Small(0)};
        (Self::norm(self.sign()*rhs.sign(),q),r)
    }
    pub fn div(&self,rhs:&Self) -> Self {if rhs.one(){self.clone()}else{self.divrem(rhs,false).0}}
    pub fn gcd(&self,rhs:&Self) -> Self {
        if let (Self::Small(a),Self::Small(b))=(self,rhs){
            let(mut u,mut v)=(a.unsigned_abs(),b.unsigned_abs());
            while v!=0{let r=u%v;u=v;v=r;}
            return Self::from_word(1,u);
        }
        let(mut a,mut b)=(self.abs(),rhs.abs());
        while !b.zero(){if b.one(){return b;}let r=a.divrem(&b,true).1;a=b;b=r;}a
    }
    pub fn lcm(&self,rhs:&Self) -> Self {self.div(&self.gcd(rhs)).mul(rhs)}
    pub fn pow(&self,mut n:usize) -> Self {
        let mut a=self.clone();let mut r=Self::new(1);
        while n!=0{if n&1!=0{r=r.mul(&a);}n>>=1;if n!=0{a=a.mul(&a);}}r
    }
    pub fn mod_word(&self,m:i64) -> i64 {
        if let Self::Small(n)=self{return n.rem_euclid(m);}
        let a=(0..self.len()).rev().fold(0u128,|r,i|((r<<64)|self.lane(i) as u128)%m as u128);
        (a as i64*i64::from(self.sign())).rem_euclid(m)
    }
}

#[derive(Clone)]
pub struct Q {pub n:Z,pub d:Z}
impl Q {
    pub fn from(n:Z) -> Self {Self{n,d:Z::new(1)}}
    pub fn int(n:i64) -> Self {Self::from(Z::new(n))}
    pub fn new(mut n:Z,mut d:Z) -> Self {
        assert!(!d.zero());if d.one()||n.zero(){return Self::from(n);}
        if d.sign()<0{n=n.neg();d=d.neg();}
        let g=n.gcd(&d);Self{n:n.div(&g),d:d.div(&g)}
    }
    pub fn neg(&self) -> Self {Self{n:self.n.neg(),d:self.d.clone()}}
    pub fn add(&self,x:&Self) -> Self {
        if self.d.one()&&x.d.one(){return Self::from(self.n.add(&x.n));}
        let g=self.d.gcd(&x.d);let u=self.d.div(&g);let v=x.d.div(&g);
        Self::new(self.n.mul(&v).add(&x.n.mul(&u)),u.mul(&x.d))
    }
    pub fn sub(&self,x:&Self) -> Self {self.add(&x.neg())}
    pub fn mul(&self,x:&Self) -> Self {
        if self.d.one()&&x.d.one(){return Self::from(self.n.mul(&x.n));}
        let g=self.n.gcd(&x.d);let h=x.n.gcd(&self.d);
        Self{n:self.n.div(&g).mul(&x.n.div(&h)),d:self.d.div(&h).mul(&x.d.div(&g))}
    }
    pub fn div(&self,x:&Self) -> Self {self.mul(&Self::new(x.d.clone(),x.n.clone()))}
    pub fn cmp(&self,x:&Self) -> Ordering {self.n.mul(&x.d).cmp(&x.n.mul(&self.d))}
}
