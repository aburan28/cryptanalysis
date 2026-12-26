//! Frozen component screen for the Boolean-hypercube six-summand base.
//! Compile as the suite example or directly with rustc and the suite's sha2 dependency.
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};

const MASTER: &str = "c8b7ab6745eb9f062551c53fa2ad8cdf4f0e9e174eb2c9fc735268fa51b3acde";

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Point { O, P(i64, i64) }

#[derive(Clone, Copy)]
struct Curve { p: i64, a: i64, b: i64, r: u64, d: usize }

#[derive(Clone, Copy, Default)]
struct Ops { a: u64, m: u64, s: u64, i: u64, leg: u64, sqrt: u64, ga: u64, dbl: u64, inverse: u64, identity: u64 }

impl Ops {
    fn total(self) -> u64 { self.a + self.m + self.s }
    fn minus(self, other: Self) -> Self {
        Self { a: self.a-other.a, m:self.m-other.m, s:self.s-other.s,
            i:self.i-other.i, leg:self.leg-other.leg, sqrt:self.sqrt-other.sqrt,
            ga:self.ga-other.ga, dbl:self.dbl-other.dbl, inverse:self.inverse-other.inverse,
            identity:self.identity-other.identity }
    }
}

fn norm(x:i64,p:i64)->i64 {x.rem_euclid(p)}
fn fa(x:i64,y:i64,p:i64,o:&mut Ops)->i64 {o.a+=1;norm(x+y,p)}
fn fs(x:i64,p:i64,o:&mut Ops)->i64 {o.s+=1;norm(x*x,p)}
fn fm(x:i64,y:i64,p:i64,o:&mut Ops)->i64 {o.m+=1;norm(x*y,p)}
fn fpow(mut x:i64,mut e:u64,p:i64,o:&mut Ops)->i64 {
    let mut z=1;
    while e>0 {if e&1!=0 {z=fm(z,x,p,o);} e>>=1; if e>0 {x=fs(x,p,o);}}
    z
}
fn fi(x:i64,p:i64,o:&mut Ops)->i64 {assert_ne!(x,0);o.i+=1;fpow(x,(p-2) as u64,p,o)}
fn neg(x:Point,p:i64)->Point {match x {Point::O=>Point::O,Point::P(a,b)=>Point::P(a,norm(-b,p))}}

fn add(c:Curve,x:Point,y:Point,o:&mut Ops)->Point {
    o.ga+=1;
    match (x,y) {
        (Point::O,z)|(z,Point::O)=>{o.identity+=1;z}
        (Point::P(x1,y1),Point::P(x2,y2))=>{
            if x1==x2 && norm(y1+y2,c.p)==0 {o.inverse+=1;return Point::O;}
            let slope=if x1==x2 {
                o.dbl+=1;
                let x1s=fs(x1,c.p,o);
                let num=fa(fm(3,x1s,c.p,o),c.a,c.p,o);
                let den=fm(2,y1,c.p,o);
                fm(num,fi(den,c.p,o),c.p,o)
            } else {
                let num=fa(y2,-y1,c.p,o);
                let den=fa(x2,-x1,c.p,o);
                fm(num,fi(den,c.p,o),c.p,o)
            };
            let x3=fa(fa(fs(slope,c.p,o),-x1,c.p,o),-x2,c.p,o);
            let y3=fa(fm(slope,fa(x1,-x3,c.p,o),c.p,o),-y1,c.p,o);
            Point::P(x3,y3)
        }
    }
}
fn mul(c:Curve,mut k:u64,mut x:Point,o:&mut Ops)->Point {
    let mut z=Point::O;
    while k>0 {if k&1!=0 {z=add(c,z,x,o);}k>>=1;if k>0{x=add(c,x,x,o);}}
    z
}
fn point_at_x(c:Curve,x:i64,o:&mut Ops)->Option<Point> {
    let x2=fs(x,c.p,o);
    let x3=fm(x2,x,c.p,o);
    let rhs=fa(fa(x3,fm(c.a,x,c.p,o),c.p,o),c.b,c.p,o);
    if rhs==0 {return Some(Point::P(x,0));}
    o.leg+=1;
    if fpow(rhs,((c.p-1)/2) as u64,c.p,o)!=1 {return None;}
    o.sqrt+=1;
    let mut y=fpow(rhs,((c.p+1)/4) as u64,c.p,o);
    assert_eq!(fs(y,c.p,o),rhs);
    if y&1!=0 {y=c.p-y;}
    Some(Point::P(x,y))
}
fn hmac(key:&[u8],msg:&[u8])->[u8;32] {
    let mut inner=[0x36u8;64];let mut outer=[0x5cu8;64];
    for (j,v) in key.iter().enumerate(){inner[j]^=v;outer[j]^=v;}
    let mut h=Sha256::new();h.update(inner);h.update(msg);let ih=h.finalize();
    let mut h=Sha256::new();h.update(outer);h.update(ih);
    h.finalize().into()
}
fn child(rung:usize,phase:&str,case:usize)->[u8;32] {
    let key=hex_bytes(MASTER);
    let label=format!("prime-m6-hypercube-20261221/v1|rung={rung}|phase={phase}|case={case}");
    hmac(&key,label.as_bytes())
}
fn hex_bytes(s:&str)->Vec<u8> {
    s.as_bytes().chunks_exact(2).map(|b|u8::from_str_radix(std::str::from_utf8(b).unwrap(),16).unwrap()).collect()
}
fn draw(n:u64,key:&[u8],counter:&mut u64)->u64 {
    assert!(n>0);
    // Rejection of values >= floor(2^256/n)*n. The cutoff is in the final
    // n values of the 256-bit range, so only an all-ones 192-bit prefix can
    // reach it on this panel (n < 2^64).
    let mut limit_remainder=1u128;
    for _ in 0..256 {limit_remainder=(limit_remainder*2)%u128::from(n);}
    loop {
        let block=hmac(key,&counter.to_be_bytes());*counter+=1;
        let mut rem=0u128;
        for b in block {rem=(rem*256+u128::from(b))%u128::from(n);}
        let all_ones=block[..24].iter().all(|&b|b==255);
        let low=u64::from_be_bytes(block[24..32].try_into().unwrap());
        if limit_remainder==0 || !all_ones || low < (u64::MAX-(limit_remainder as u64)+1) {return rem as u64;}
    }
}
fn list(c:Curve,basis:&[Point],o:&mut Ops)->Vec<(Point,Vec<u8>)> {
    let mut v=vec![(Point::O,Vec::new())];
    for &p in basis {
        let mut w=Vec::with_capacity(v.len()*7);
        for (q,coeff) in &v {
            let mut t=*q;
            for k in 0..=6 {
                let mut cc=coeff.clone();cc.push(k);
                w.push((t,cc));
                if k<6 {t=add(c,t,p,o);}
            }
        }
        v=w;
    }
    v
}
fn canonical_six(c:Curve,atomic:&[Point],coeff:&[u8],o:&mut Ops)->[Point;6] {
    let mut out=[Point::O;6];
    for j in 0..6 {for (i,&k) in coeff.iter().enumerate() {if (j as u8)<k {out[j]=add(c,out[j],atomic[i],o);}}}
    out
}
fn find(c:Curve,source:Point,left:&HashMap<Point,Vec<Vec<u8>>>,right:&[(Point,Vec<u8>)],o:&mut Ops)->(Option<Vec<u8>>,usize) {
    for (idx,(v,rc)) in right.iter().enumerate() {
        let need=add(c,source,neg(*v,c.p),o);
        if let Some(bucket)=left.get(&need) {
            let mut coeff=bucket[0].clone();coeff.extend(rc);
            return (Some(coeff),idx+1);
        }
    }
    (None,right.len())
}

pub fn run() {
    let curves=[Curve{p:2579,a:983,b:1748,r:2621,d:4},Curve{p:33647,a:24268,b:14204,r:33547,d:5},Curve{p:63211,a:54713,b:13500,r:63647,d:6},Curve{p:1000003,a:484738,b:561450,r:999377,d:7}];
    println!("rung,p,r,d,n,s,support,p_exact,hits,tests,setup_fp,test_fp,target_setup_fp,verify_fp,setup_ga,test_ga,target_setup_ga,verify_ga,probes,duplicate_vectors,atomic_rejects,peak_stored_points");
    for (rung,c) in curves.into_iter().enumerate() {
        assert_eq!(c.p%4,3);
        let mut op=Ops::default();
        let g=(0..c.p).find_map(|x|point_at_x(c,x,&mut op)).unwrap();
        assert_eq!(mul(c,c.r,g,&mut op),Point::O);
        let mut atoms=Vec::new();let mut rejects=0usize;
        for i in 0..c.d {
            let key=child(rung,"atomic",i);let mut ctr=0u64;
            loop {
                let x=draw(c.p as u64,&key,&mut ctr) as i64;
                let Some(p)=point_at_x(c,x,&mut op) else {rejects+=1;continue};
                if p==Point::O||p==g||atoms.contains(&p)||atoms.contains(&neg(p,c.p)) {rejects+=1;continue;}
                atoms.push(p);break;
            }
        }
        let mut fb=vec![Point::O];
        for &p in &atoms {let old=fb.clone();for q in old {fb.push(add(c,q,p,&mut op));}}
        let fset:HashSet<Point>=fb.iter().copied().collect();
        assert_eq!(fb.len(),fset.len(),"factor-base collision");
        let cut=c.d/2;
        let ll=list(c,&atoms[..cut],&mut op);
        let rr=list(c,&atoms[cut..],&mut op);
        let mut hm:HashMap<Point,Vec<Vec<u8>>>=HashMap::new();
        for (p,v) in &ll {hm.entry(*p).or_default().push(v.clone());}
        let setup=op;
        let mut qs=Vec::new();
        for x in (2*c.p/3)..c.p {
            if let Some(q)=point_at_x(c,x,&mut op) {if !fset.contains(&q)&&q!=g {qs.push(q);if qs.len()==4{break;}}}
        }
        assert_eq!(qs.len(),4);
        let qsetup=op;
        let mut hits=0usize;let mut probes=0usize;let mut verify=Ops::default();
        for (qi,&q) in qs.iter().enumerate() {for si in 0..32 {
            let key=child(rung,"source",qi*32+si);let mut ctr=0;
            let a=draw(c.r,&key,&mut ctr);let b=1+draw(c.r-1,&key,&mut ctr);
            let source=add(c,mul(c,a,g,&mut op),mul(c,b,q,&mut op),&mut op);
            let (answer,k)=find(c,source,&hm,&rr,&mut op);probes+=k;
            if let Some(coeff)=answer {
                hits+=1;
                let six=canonical_six(c,&atoms,&coeff,&mut verify);
                assert!(six.iter().all(|p|fset.contains(p)));
                let sum=six.into_iter().fold(Point::O,|acc,p|add(c,acc,p,&mut verify));
                assert_eq!(sum,source);
            }
        }}
        let candidate=op.minus(qsetup);
        let mut diag=Ops::default();let mut support=HashSet::new();
        for (l,_) in &ll {for (r,_) in &rr {support.insert(add(c,*l,*r,&mut diag));}}
        let duplicate_vectors=ll.len()*rr.len()-support.len();
        let peak_stored_points=fb.len()+ll.len()+rr.len()+support.len();
        println!("{rung},{},{},{},{},{},{},{:.9},{hits},128,{},{},{},{},{},{},{},{},{probes},{duplicate_vectors},{rejects},{peak_stored_points}",
            c.p,c.r,c.d,fb.len(),ll.len()*rr.len(),support.len(),support.len() as f64/c.r as f64,
            setup.total(),candidate.total(),qsetup.minus(setup).total(),verify.total(),
            setup.ga,candidate.ga,qsetup.minus(setup).ga,verify.ga);
        eprintln!("rung={rung} exact-support-enumeration excluded fp={} ga={} ; candidate details M={} S={} A={} I={} leg={} sqrt={} inverse={} dbl={}",diag.total(),diag.ga,candidate.m,candidate.s,candidate.a,candidate.i,candidate.leg,candidate.sqrt,candidate.inverse,candidate.dbl);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hmac_known_vector() {
        assert_eq!(hex_of(&hmac(&[0x0b;20],b"Hi There")),"b0344c61d8db38535ca8afceaf0bf12b881dc200c9833da726e9376c2e32cff7");
    }
    fn hex_of(bytes:&[u8])->String {bytes.iter().map(|b|format!("{b:02x}")).collect()}
    #[test]
    fn six_witness_all_coefficients() {
        let c=Curve{p:2579,a:983,b:1748,r:2621,d:2};let mut o=Ops::default();
        let p=(0..c.p).find_map(|x|point_at_x(c,x,&mut o)).unwrap();let q=(0..c.p).filter_map(|x|point_at_x(c,x,&mut o)).find(|&x|x!=p).unwrap();
        for a in 0..=6 {for b in 0..=6 {
            let six=canonical_six(c,&[p,q],&[a,b],&mut o);
            let sum=six.into_iter().fold(Point::O,|x,y|add(c,x,y,&mut o));
            let direct=add(c,mul(c,a as u64,p,&mut o),mul(c,b as u64,q,&mut o),&mut o);
            assert_eq!(sum,direct);
        }}
    }
    #[test]
    fn curve_orders_and_cyclic_support_replay() {
        let curves=[Curve{p:2579,a:983,b:1748,r:2621,d:4},Curve{p:33647,a:24268,b:14204,r:33547,d:5},Curve{p:63211,a:54713,b:13500,r:63647,d:6},Curve{p:1000003,a:484738,b:561450,r:999377,d:7}];
        let expected_support=[1479,12797,44055,558261];
        for (rung,c) in curves.into_iter().enumerate() {
            let mut o=Ops::default();
            let mut cardinality=1usize;
            let mut g=Point::O;
            for x in 0..c.p {
                if let Some(p)=point_at_x(c,x,&mut o) {
                    cardinality+=if matches!(p,Point::P(_,0)){1}else{2};
                    if g==Point::O {g=p;}
                }
            }
            assert_eq!(cardinality,c.r as usize);
            assert_ne!(c.r,c.p as u64); // trace is nonzero, so the curve is ordinary.
            let mut labels=HashMap::new();let mut point=Point::O;
            for k in 0..c.r {assert!(labels.insert(point,k).is_none());point=add(c,point,g,&mut o);}
            assert_eq!(point,Point::O);
            let mut atoms=Vec::new();
            for i in 0..c.d {
                let key=child(rung,"atomic",i);let mut ctr=0;
                loop {
                    let x=draw(c.p as u64,&key,&mut ctr) as i64;
                    let Some(p)=point_at_x(c,x,&mut o) else {continue};
                    if p!=Point::O&&p!=g&&!atoms.contains(&p)&&!atoms.contains(&neg(p,c.p)) {atoms.push(p);break;}
                }
            }
            let scalar_atoms:Vec<_>=atoms.iter().map(|p|labels[p]).collect();
            let mut residues=vec![0u64];
            for &u in &scalar_atoms {
                let mut next=Vec::with_capacity(residues.len()*7);
                for &base in &residues {for k in 0..=6 {next.push((base+k*u)%c.r);}}
                residues=next;
            }
            let scalar_set:HashSet<_>=residues.into_iter().collect();
            assert_eq!(scalar_set.len(),expected_support[rung]);
            let left=list(c,&atoms[..c.d/2],&mut o);
            let right=list(c,&atoms[c.d/2..],&mut o);
            let mut direct=HashSet::new();
            for (l,_) in &left {for (r,_) in &right {direct.insert(labels[&add(c,*l,*r,&mut o)]);}}
            assert_eq!(scalar_set,direct);
        }
    }
}
