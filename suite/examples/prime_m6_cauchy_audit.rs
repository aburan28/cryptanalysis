//! Separate full-point replay of the Cauchy selector transcript.
#![forbid(unsafe_code)]
use std::collections::HashMap;
use std::fs::{read_to_string,File};
use std::io::Write;

#[derive(Clone,Copy,Debug,Eq,Hash,PartialEq)]
enum Pt { O, P(i64,i64) }
#[derive(Clone,Copy)]
struct Case { p:i64,a:i64,b:i64,r:i64,n:usize }
const CASES:[Case;4]=[
    Case{p:4099,a:3368,b:1303,r:4073,n:11},
    Case{p:65519,a:35217,b:65113,r:65831,n:17},
    Case{p:131071,a:35095,b:108302,r:131009,n:19},
    Case{p:524287,a:45093,b:323012,r:524497,n:24},
];
fn red(x:i64,p:i64)->i64 { x.rem_euclid(p) }
fn powmod(mut x:i64,mut e:i64,p:i64)->i64 {
    let mut z=1;
    while e>0 { if e&1!=0 {z=red(z*x,p)} e>>=1; x=red(x*x,p); }
    z
}
fn inverse(x:i64,p:i64)->i64 {
    let (mut a,mut b)=(red(x,p),p);
    let (mut u,mut v)=(1,0);
    while b!=0 { let q=a/b; (a,b)=(b,a-q*b); (u,v)=(v,u-q*v); }
    assert_eq!(a,1);
    red(u,p)
}
fn plus(c:Case,left:Pt,right:Pt)->Pt {
    match (left,right) {
        (Pt::O,z)|(z,Pt::O)=>z,
        (Pt::P(x,y),Pt::P(u,v))=>{
            if x==u && red(y+v,c.p)==0 {return Pt::O}
            let slope=if x==u {
                red((3*x*x+c.a)*inverse(2*y,c.p),c.p)
            } else {red((v-y)*inverse(u-x,c.p),c.p)};
            let xx=red(slope*slope-x-u,c.p);
            Pt::P(xx,red(slope*(x-xx)-y,c.p))
        }
    }
}
fn order(c:Case)->i64 {
    let mut total=1;
    for x in 0..c.p {
        let rhs=red(x*x*x+c.a*x+c.b,c.p);
        if rhs==0 {total+=1}
        else if powmod(rhs,(c.p-1)/2,c.p)==1 {total+=2}
    }
    total
}
fn base(c:Case)->(Vec<Pt>,i64) {
    let mut found=Vec::new();
    for x in 0..c.p/3 {
        let rhs=red(x*x*x+c.a*x+c.b,c.p);
        let y=if rhs==0 {Some(0)}
              else if powmod(rhs,(c.p-1)/2,c.p)==1 {
                  let z=powmod(rhs,(c.p+1)/4,c.p);
                  Some(if z&1==0 {z} else {c.p-z})
              } else {None};
        if let Some(y)=y { found.push(Pt::P(x,y)); }
        if found.len()==c.n+1 {return (found[1..].to_vec(),x+1)}
    }
    panic!("base scan exhausted")
}
fn words(c:Case,base:&[Pt],start:usize,depth:usize,sum:Pt,mask:u64,
         support:&mut HashMap<Pt,u64>) {
    if depth==6 { *support.entry(sum).or_default()|=mask; return; }
    for i in start..=base.len()-(6-depth) {
        words(c,base,i+1,depth+1,plus(c,sum,base[i]),mask|(1u64<<i),support)
    }
}
fn candidate(c:Case,base:&[Pt],q:Pt)->usize {
    let Pt::P(qx,_)=q else {panic!("target at infinity")};
    (0..base.len()).map(|i| {
        let mut z=0;
        for j in 0..base.len() {
            if i==j {continue}
            let Pt::P(xj,_)=base[j] else {unreachable!()};
            let den=red(xj-qx,c.p);
            if den!=0 {
                let Pt::P(xsum,_)=plus(c,base[i],base[j]) else {panic!("inverse pair")};
                z=red(z+xsum*inverse(den,c.p),c.p)
            }
        }
        (z.min(c.p-z),i)
    }).min().unwrap().1
}
fn replay(c:Case,rows:&[Vec<i64>])->String {
    assert_eq!(order(c),c.r);
    assert_ne!(red(c.p+1-c.r,c.p),0);
    assert_ne!(red(4*c.a*c.a*c.a+27*c.b*c.b,c.p),0);
    let (base,scans)=base(c);
    assert_eq!(plus(c,base[0],Pt::O),base[0]);
    let Pt::P(x0,y0)=base[0] else {unreachable!()};
    assert_eq!(plus(c,base[0],Pt::P(x0,red(-y0,c.p))),Pt::O);
    assert_ne!(plus(c,base[0],base[0]),Pt::O);
    let mut identity_checks=0;
    for i in 0..base.len() {
        let Pt::P(xi,yi)=base[i] else {unreachable!()};
        for &other in base.iter().skip(i+1) {
            let Pt::P(xj,yj)=other else {unreachable!()};
            assert_ne!(xi,xj);
            let Pt::P(xsum,_)=plus(c,base[i],other) else {panic!("inverse pair")};
            assert_eq!(red((xj-xi).pow(2)*xsum,c.p),
                       red(xi*xi*xj+xi*xj*xj+c.a*(xi+xj)+2*c.b-2*yi*yj,c.p));
            identity_checks+=1;
        }
    }
    let mut support=HashMap::new();
    words(c,&base,0,0,Pt::O,0,&mut support);
    let planted=base.iter().take(6).fold(Pt::O,|z,&pt|plus(c,z,pt));
    assert_eq!(support[&planted]&63,63);
    let mut any=0;
    let mut selected=0;
    let mut control=0;
    let mut poles=0;
    assert_eq!(rows.len(),256);
    for row in rows {
        assert_eq!(row[0],c.r);
        let q=Pt::P(row[2],row[3]);
        assert!(!base.contains(&q));
        assert_eq!(red(row[3]*row[3]-row[2]*row[2]*row[2]-c.a*row[2]-c.b,c.p),0);
        let mask=*support.get(&q).unwrap_or(&0);
        assert_eq!(mask,row[5] as u64);
        let chosen=candidate(c,&base,q);
        assert_eq!(chosen,row[6] as usize);
        poles+=base.iter().filter(|&&pt| matches!(pt,Pt::P(x,_) if x==row[2])).count();
        any+=usize::from(mask!=0);
        selected+=usize::from(mask&(1u64<<chosen)!=0);
        control+=usize::from(mask&(1u64<<(row[7] as usize))!=0);
    }
    let auxiliary=Case{p:4099,a:1,b:4097,r:0,n:0};
    assert_eq!(plus(auxiliary,Pt::P(1,0),Pt::P(1,0)),Pt::O);
    format!("{{\"r\":{},\"n\":{},\"order\":{},\"base_scans\":{},\"identity_checks\":{},\"six_support_size\":{},\"targets\":{},\"any_hits\":{},\"selected_hits\":{},\"control_hits\":{},\"poles\":{}}}",
            c.r,c.n,c.r,scans,identity_checks,support.len(),rows.len(),any,selected,control,poles)
}
fn main() {
    let args:Vec<String>=std::env::args().collect();
    assert_eq!(args.len(),3,"usage: AUDIT TARGETS.csv AUDIT.jsonl");
    let raw=read_to_string(&args[1]).unwrap();
    let mut groups:HashMap<i64,Vec<Vec<i64>>>=HashMap::new();
    for line in raw.lines().skip(1) {
        let row:Vec<i64>=line.split(',').map(|x|x.parse().unwrap()).collect();
        assert_eq!(row.len(),15);
        groups.entry(row[0]).or_default().push(row);
    }
    let mut out=File::create(&args[2]).unwrap();
    for c in CASES { let report=replay(c,&groups[&c.r]); writeln!(out,"{report}").unwrap(); println!("{report}"); }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn inverse_and_torsion() {
        assert_eq!(red(3*inverse(3,4099),4099),1);
        let c=Case{p:4099,a:1,b:4097,r:0,n:0};
        assert_eq!(plus(c,Pt::P(1,0),Pt::P(1,0)),Pt::O);
    }
}
