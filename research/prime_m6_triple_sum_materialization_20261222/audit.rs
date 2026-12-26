//! Separate affine-law replay; no harness group-operation code is imported.
use std::collections::{HashMap, HashSet};
type Point = Option<(u64,u64)>;
fn power(mut x:u64,mut e:u64,p:u64)->u64 {
    let mut z=1;
    while e>0 {if e&1==1 {z=z*x%p;} x=x*x%p; e>>=1;}
    z
}
fn inverse(x:u64,p:u64)->u64 {
    let (mut t,mut nt,mut r,mut nr)=(0i128,1i128,p as i128,x as i128);
    while nr!=0 {let q=r/nr;(t,nt)=(nt,t-q*nt);(r,nr)=(nr,r-q*nr);}
    assert_eq!(r,1);
    t.rem_euclid(p as i128) as u64
}
fn at_x(x:u64,p:u64,a:u64,b:u64)->Point {
    let z=((x as u128*x as u128%p as u128*x as u128
        +a as u128*x as u128+b as u128)%p as u128) as u64;
    if z!=0 && power(z,(p-1)/2,p)!=1 {return None;}
    let y=if z==0 {0} else {power(z,(p+1)/4,p)};
    Some((x,if y&1==0 {y} else {p-y}))
}
fn add(u:Point,v:Point,p:u64,a:u64)->Point {
    match (u,v) {
        (None,z)|(z,None)=>z,
        (Some((x,y)),Some((xx,yy)))=>{
            if x==xx && (y+yy)%p==0 {return None;}
            let num=if x==xx {(3*x*x+a)%p} else {(yy+p-y)%p};
            let den=if x==xx {2*y%p} else {(xx+p-x)%p};
            let s=num*inverse(den,p)%p;
            let x3=(s*s+2*p-x-xx)%p;
            Some((x3,(s*((x+p-x3)%p)+p-y)%p))
        }
    }
}
fn neg(u:Point,p:u64)->Point {u.map(|(x,y)|(x,(p-y)%p))}
fn sum(f:&[Point],idx:&[usize],p:u64,a:u64)->Point {
    idx.iter().fold(None,|z,&i|add(z,f[i],p,a))
}
fn subsets<F:FnMut(&[usize])>(n:usize,k:usize,mut f:F) {
    fn go<F:FnMut(&[usize])>(n:usize,k:usize,start:usize,idx:&mut Vec<usize>,f:&mut F) {
        if idx.len()==k {f(idx);return;}
        for i in start..=n-(k-idx.len()) {idx.push(i);go(n,k,i+1,idx,f);idx.pop();}
    }
    go(n,k,0,&mut Vec::new(),&mut f);
}
fn main() {
    let curves=[(4099,3368,1303,4073,9,84,84,1),
        (65519,35217,65113,65831,14,363,2926,3),
        (131071,35095,108302,131009,15,455,4972,1),
        (524287,45093,323012,524497,19,967,26007,3)];
    println!("p,arm,triple_records,distinct_triple_sums,six_support,query_hits,query_flags");
    for (p,a,b,r,n,three,six_count,flat_hits) in curves {
        let g=(0..p).find_map(|x|at_x(x,p,a,b)).unwrap();
        let flat:Vec<Point>=(0..p/3).filter_map(|x|at_x(x,p,a,b))
            .filter(|&q|q!=g).take(n).map(Some).collect();
        let mut q=None;
        let progression:Vec<Point>=(0..n).map(|_|{q=add(q,Some(g),p,a);q}).collect();
        let targets:Vec<Point>=(2*p/3..p).filter_map(|x|at_x(x,p,a,b))
            .take(32).map(Some).collect();
        assert_eq!(targets.len(),32);
        for (arm,base,t_expected,s_expected,h_expected) in [
            ("flat",&flat,three,six_count,flat_hits),
            ("progression",&progression,3*n-8,6*n-35,0)] {
            let mut table:HashMap<Point,Vec<u64>>=HashMap::new();
            let mut records=0;
            subsets(n,3,|idx|{
                let mask=idx.iter().fold(0,|z,&i|z|(1u64<<i));
                table.entry(sum(base,idx,p,a)).or_default().push(mask);
                records+=1;
            });
            let mut support=HashSet::new();
            subsets(n,6,|idx|{support.insert(sum(base,idx,p,a));});
            assert_eq!(table.len(),t_expected);
            assert_eq!(support.len(),s_expected);
            let mut flags=String::new();
            for &target in &targets {
                let mut hit=false;
                for (&left,masks) in &table {
                    let complement=add(target,neg(left,p),p,a);
                    if let Some(other)=table.get(&complement) {
                        for &m in masks {for &v in other {if m&v==0 {hit=true;}}}
                    }
                }
                assert_eq!(hit,support.contains(&target));
                flags.push(if hit {'1'} else {'0'});
            }
            let hits=flags.bytes().filter(|&b|b==b'1').count();
            assert_eq!(hits,h_expected);
            assert!(r>support.len() as u64);
            println!("{p},{arm},{records},{},{},{hits},{flags}",table.len(),support.len());
        }
    }
}
