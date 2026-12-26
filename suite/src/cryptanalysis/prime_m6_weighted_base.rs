//! Frozen component screen for the scalar-weighted six-list base.
//! Compile as the suite example or directly with rustc and the suite's sha2 dependency.
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};

const MASTER: &str = "d3863eebc8ab91b7d5c4e05239e064bfc88ea99d392d3ad7ceeff25c5da92926";

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Point { O, P(i64, i64) }

#[derive(Clone, Copy)]
struct Curve { p: i64, a: i64, b: i64, r: u64, n: usize }

#[derive(Clone, Copy, Default)]
struct Ops { a: u64, m: u64, s: u64, i: u64, leg: u64, sqrt: u64, ga: u64, dbl: u64, inverse: u64, identity: u64 }

impl Ops {
    fn total(self) -> u64 { self.a + self.m + self.s }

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
    let label=format!("prime-m6-weighted-base-20261221/v1|rung={rung}|phase={phase}|case={case}");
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
fn triples(c:Curve, lists:&[Vec<Point>;3], ordered:bool, o:&mut Ops)->Vec<(Point,[usize;3])> {
    let mut out=Vec::new();
    for i in 0..c.n {for j in 0..c.n {for k in 0..c.n {
        if !ordered && (i>j || j>k) {continue;}
        out.push((add(c,add(c,lists[0][i],lists[1][j],o),lists[2][k],o),[i,j,k]));
    }}}out
}
fn modmul(a:u64,b:u64,r:u64)->u64 {((a as u128*b as u128)%r as u128) as u64}
fn modpow(mut x:u64,mut e:u64,r:u64)->u64 {let mut z=1;while e>0 {if e&1!=0 {z=modmul(z,x,r);}e>>=1;if e>0{x=modmul(x,x,r);}}z}
fn rank(mut rows:Vec<Vec<u64>>,r:u64)->usize {
    if rows.is_empty(){return 0;}let cols=rows[0].len();let mut piv=0;
    for j in 0..cols {if piv==rows.len(){break;}
        let Some(t)=(piv..rows.len()).find(|&k|rows[k][j]!=0) else {continue};
        rows.swap(piv,t);let inv=modpow(rows[piv][j],r-2,r);
        for k in j..cols {rows[piv][k]=modmul(rows[piv][k],inv,r);}
        for i in 0..rows.len() {if i==piv {continue;}let f=rows[i][j];
            for k in j..cols {rows[i][k]=(rows[i][k]+r-modmul(f,rows[piv][k],r))%r;}
        }piv+=1;
    }piv
}
fn labels(c:Curve,g:Point,o:&mut Ops)->HashMap<Point,u64> {
    let mut m=HashMap::new();let mut q=Point::O;
    for i in 0..c.r {assert!(m.insert(q,i).is_none());q=add(c,q,g,o);}
    assert_eq!(q,Point::O);m
}
fn direct_support(c:Curve,f:&[Point],weights:[u64;6],lab:&HashMap<Point,u64>)->usize {
    let v:Vec<u64>=f.iter().map(|p|lab[p]).collect();let mut seen=HashSet::new();
    for i in 0..c.n {for j in 0..c.n {for k in 0..c.n {for l in 0..c.n {for m in 0..c.n {for n in 0..c.n {
        let ix=[i,j,k,l,m,n];if weights[1]==1 && ix.windows(2).any(|w|w[0]>w[1]) {continue;}
        let z=ix.iter().enumerate().fold(0u64,|s,(a,&b)|(s+weights[a]*v[b])%c.r);seen.insert(z);
    }}}}}}seen.len()
}
fn base(c:Curve,o:&mut Ops)->(Point,Vec<Point>,Point,usize) {
    let g=(0..c.p).find_map(|x|point_at_x(c,x,o)).unwrap();let mut f=Vec::new();let mut reject=0;
    for x in 0..c.p/3 {if f.len()==c.n {break;}
        if let Some(p)=point_at_x(c,x,o) {if p==g||f.contains(&p)||f.contains(&neg(p,c.p)){reject+=1;}else{f.push(p);}}
        else{reject+=1;}
    }assert_eq!(f.len(),c.n);
    let q=(2*c.p/3..c.p).filter_map(|x|point_at_x(c,x,o)).find(|&p|p!=g&&p!=neg(g,c.p)&&!f.contains(&p)&&!f.contains(&neg(p,c.p))).unwrap();
    (g,f,q,reject)
}
pub fn run() {
    use std::io::Write;
    let curves=[Curve{p:2579,a:983,b:1748,r:2621,n:4},Curve{p:33647,a:24268,b:14204,r:33547,n:6},Curve{p:63211,a:54713,b:13500,r:63647,n:7},Curve{p:1000003,a:484738,b:561450,r:999377,n:10}];
    println!("rung,arm,p,r,n,support,p_rel,hits,rank,left,right,probes,setup_fp,source_fp,probe_fp,verify_fp,setup_ga,source_ga,probe_ga,verify_ga,probe_m,probe_s,probe_a,probe_i,peak_entries,rejected_base,diag_fp");
    let mut detail=std::fs::File::create("research/prime_m6_weighted_base_20261221/raw_rows.csv").unwrap();
    writeln!(detail,"rung,arm,case,a,b,hit,probes,row").unwrap();
    for (rung,c) in curves.into_iter().enumerate() {
        let mut baseop=Ops::default();let (g,f,q,rejected)=base(c,&mut baseop);
        assert_eq!(mul(c,c.r,g,&mut baseop),Point::O);
        for &p in &f {assert_eq!(mul(c,c.r,p,&mut baseop),Point::O);}
        assert_eq!(mul(c,c.r,q,&mut baseop),Point::O);
        let mut sources=Vec::new();let mut sourceop=Ops::default();
        for case in 0..128 {let key=child(rung,"source",case);let mut ctr=0;
            let a=draw(c.r,&key,&mut ctr);let b=1+draw(c.r-1,&key,&mut ctr);
            sources.push((a,b,add(c,mul(c,a,g,&mut sourceop),mul(c,b,q,&mut sourceop),&mut sourceop)));
        }
        let mut diag=Ops::default();let lab=labels(c,g,&mut diag);
        for weighted in [false,true] {
            let arm=if weighted{"weighted"}else{"unweighted"};let weights=if weighted{[1,2,4,8,16,32]}else{[1;6]};
            let mut setup=baseop;let mut lists:[Vec<Point>;6]=std::array::from_fn(|_|Vec::new());
            for j in 0..6 {for &p in &f {lists[j].push(mul(c,weights[j],p,&mut setup));}}
            let left=triples(c,&[lists[0].clone(),lists[1].clone(),lists[2].clone()],weighted,&mut setup);
            let right=triples(c,&[lists[3].clone(),lists[4].clone(),lists[5].clone()],weighted,&mut setup);
            let mut map:HashMap<Point,[usize;3]>=HashMap::new();for &(p,ix) in &left {map.entry(p).or_insert(ix);}
            let mut probe=Ops::default();let mut verify=Ops::default();let mut hits=0;let mut probes=0;let mut rows=Vec::new();
            for (case,&(a,b,s)) in sources.iter().enumerate() {
                let mut found=None;let mut count=0;
                for &(p,ri) in &right {count+=1;let need=add(c,s,neg(p,c.p),&mut probe);
                    if let Some(&li)=map.get(&need) {found=Some([li[0],li[1],li[2],ri[0],ri[1],ri[2]]);break;}
                }probes+=count;let mut row=Vec::new();
                if let Some(ix)=found {hits+=1;let mut sum=Point::O;row=vec![0u64;c.n+1];
                    for j in 0..6 {sum=add(c,sum,lists[j][ix[j]],&mut verify);row[ix[j]]=(row[ix[j]]+weights[j])%c.r;}
                    assert_eq!(sum,s);row[c.n]=c.r-b;
                    let lhs=(0..c.n).fold(modmul(row[c.n],lab[&q],c.r),|acc,i|(acc+modmul(row[i],lab[&f[i]],c.r))%c.r);
                    assert_eq!(lhs,a,"independent discrete-log row verification");rows.push(row.clone());
                }
                writeln!(detail,"{rung},{arm},{case},{a},{b},{},{count},{}",u8::from(found.is_some()),row.iter().map(u64::to_string).collect::<Vec<_>>().join(":" )).unwrap();
            }
            let mut support=HashSet::new();let mut localdiag=Ops::default();
            for &(l,_) in &left {for &(r,_) in &right {support.insert(add(c,l,r,&mut localdiag));}}
            assert_eq!(support.len(),direct_support(c,&f,weights,&lab),"scalar replay");
            let rk=rank(rows,c.r);let peak=lists.iter().map(Vec::len).sum::<usize>()+left.len()+right.len()+map.len()+support.len();
            println!("{rung},{arm},{},{},{},{},{:.9},{hits},{rk},{},{},{probes},{},{},{},{},{},{},{},{},{},{},{},{},{peak},{rejected},{}",c.p,c.r,c.n,support.len(),support.len() as f64/c.r as f64,left.len(),right.len(),setup.total(),sourceop.total(),probe.total(),verify.total(),setup.ga,sourceop.ga,probe.ga,verify.ga,probe.m,probe.s,probe.a,probe.i,localdiag.total()+diag.total());
        }
    }
}
#[cfg(test)]mod tests {use super::*;
    #[test]fn hmac_vector(){let x=hmac(&[0x0b;20],b"Hi There");assert_eq!(x[0..4],[0xb0,0x34,0x4c,0x61]);}
    #[test]fn branch_and_rows(){let c=Curve{p:2579,a:983,b:1748,r:2621,n:4};let mut o=Ops::default();let(g,f,q,_)=base(c,&mut o);assert_eq!(add(c,g,neg(g,c.p),&mut o),Point::O);assert_eq!(add(c,g,Point::O,&mut o),g);assert_eq!(add(c,g,g,&mut o),mul(c,2,g,&mut o));assert_ne!(q,g);assert_eq!(add(c,g,neg(g,c.p),&mut o),Point::O);
        let l=labels(c,g,&mut o);assert!(direct_support(c,&f,[1;6],&l)>0);
        let mut seen=HashSet::new();for i in 0..c.n {for j in 0..c.n {for k in 0..c.n {for m in 0..c.n {for n in 0..c.n {for t in 0..c.n {let ix=[i,j,k,m,n,t];let mut row=vec![0u64;c.n];for (arm,&b) in ix.iter().enumerate(){row[b]+=1<<arm;}assert!(seen.insert(row));}}}}}}
        for x in 0..c.p {if let Some(Point::P(_,y))=point_at_x(c,x,&mut o){assert_ne!(y,0,"prime order forbids rational 2-torsion");}}}
}
