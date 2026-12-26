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

fn sum(base:&[Point],idx:&[usize],p:u64,a:u64)->Point {
    idx.iter().fold(None,|z,&i|add(z,base[i],p,a))
}
fn combinations<F:FnMut(&[usize])>(n:usize,k:usize,mut f:F) {
    fn visit<F:FnMut(&[usize])>(n:usize,k:usize,start:usize,idx:&mut Vec<usize>,f:&mut F) {
        if idx.len()==k {f(idx);return;}
        for i in start..=n-(k-idx.len()) {idx.push(i);visit(n,k,i+1,idx,f);idx.pop();}
    }
    visit(n,k,0,&mut Vec::new(),&mut f);
}
fn word(idx:&[usize],h:usize,l:usize,coset:bool)->Vec<u8> {
    let n=if coset {h} else {h*l};
    let mut out=vec![0;n+1];
    for &i in idx {
        let j=if coset {i/l} else {i};
        out[j]+=1;
        if coset {out[n]+=(i%l) as u8;}
    }
    out
}
fn rank(words:&HashMap<Vec<u8>,usize>,r:u64)->usize {
    let mut rows:Vec<Vec<u64>>=words.keys().map(|w|{
        let mut x:Vec<u64>=w[..w.len()-1].iter().map(|&v|v as u64).collect();
        x.push(1);x
    }).collect();
    let mut pivot=0;
    let cols=rows[0].len();
    for j in 0..cols {
        if let Some(k)=(pivot..rows.len()).find(|&i|rows[i][j]!=0) {
            rows.swap(pivot,k);
            let inv=inverse(rows[pivot][j],r);
            for cell in rows[pivot].iter_mut().skip(j) {*cell=*cell*inv%r;}
            let pivot_row=rows[pivot].clone();
            for row in rows.iter_mut().skip(pivot+1) {
                let v=row[j];
                for (cell,&pivot_cell) in row.iter_mut().skip(j).zip(pivot_row.iter().skip(j)) {
                    *cell=(*cell+r-v*pivot_cell%r)%r;
                }
            }
            pivot+=1;
            if pivot==rows.len(){break;}
        }
    }
    pivot
}
fn main() {
    let curves=[(4099,3368,1303,4073,3,3),
        (65519,35217,65113,65831,4,4),
        (131071,35095,108302,131009,4,4),
        (524287,45093,323012,524497,5,4)];
    println!("p,arm,triple_support,free_triple_classes,six_support,free_six_classes,raw_duplicate_rows,max_raw_rows_per_source,max_canonical_rows_per_source,multi_canonical_sources,sum_source_rank,query_hits,query_flags");
    for (p,a,b,r,h,l) in curves {
        let n=h*l;
        let g=(0..p).find_map(|x|at_x(x,p,a,b)).unwrap();
        let flat:Vec<Point>=(0..p/3).filter_map(|x|at_x(x,p,a,b))
            .filter(|&q|q!=g).take(n).map(Some).collect();
        let seeds:Vec<Point>=(0..p/3).filter_map(|x|at_x(x,p,a,b))
            .filter(|&q|q!=g).take(h).map(Some).collect();
        let mut offsets=vec![None];
        for _ in 1..l {offsets.push(add(*offsets.last().unwrap(),Some(g),p,a));}
        let coset:Vec<Point>=seeds.iter().flat_map(|&seed|
            offsets.iter().map(move |&shift|add(seed,shift,p,a))).collect();
        let targets:Vec<Point>=(2*p/3..p).filter_map(|x|at_x(x,p,a,b))
            .take(32).map(Some).collect();
        assert_eq!(flat.len(),n);
        assert_eq!(coset.len(),n);
        assert_eq!(targets.len(),32);
        for (arm,base,is_coset) in [("coset",&coset,true),("flat",&flat,false)] {
            let mut triple=HashSet::new();
            let mut free_triple=HashSet::new();
            combinations(n,3,|idx|{
                triple.insert(sum(base,idx,p,a));
                free_triple.insert(word(idx,h,l,is_coset));
            });
            let mut six:HashMap<Point,HashMap<Vec<u8>,usize>>=HashMap::new();
            let mut subsets=0;
            combinations(n,6,|idx|{
                *six.entry(sum(base,idx,p,a)).or_default()
                    .entry(word(idx,h,l,is_coset)).or_default()+=1;
                subsets+=1;
            });
            let free_six:usize=six.values().map(HashMap::len).sum();
            let max_raw=six.values().map(|v|v.values().sum::<usize>()).max().unwrap();
            let max_canonical=six.values().map(HashMap::len).max().unwrap();
            let multi=six.values().filter(|v|v.len()>1).count();
            let rank_sum:usize=six.values().map(|v|rank(v,r)).sum();
            let flags:String=targets.iter().map(|q|if six.contains_key(q){'1'}else{'0'}).collect();
            let hits=flags.bytes().filter(|&v|v==b'1').count();
            println!("{p},{arm},{},{},{},{},{},{max_raw},{max_canonical},{multi},{rank_sum},{hits},{flags}",
                triple.len(),free_triple.len(),six.len(),free_six,subsets-free_six);
        }
    }
}
