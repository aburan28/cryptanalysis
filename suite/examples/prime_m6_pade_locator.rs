//! Moment and Pade locator micro-benchmark for full-point triple sums.
use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Point {
    O,
    P(u64, u64),
}
#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    n: usize,
}
#[derive(Default)]
struct Ops {
    m: u64,
    s: u64,
    a: u64,
    i: u64,
    leg: u64,
    sqrt: u64,
    reject: u64,
    ga: u64,
}
fn addf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 {
    o.a += 1;
    (x + y) % p
}
fn subf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 {
    o.a += 1;
    (x + p - y) % p
}
fn mulf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 {
    o.m += 1;
    x * y % p
}
fn sqrf(x: u64, p: u64, o: &mut Ops) -> u64 {
    o.s += 1;
    x * x % p
}
fn pow(mut x: u64, mut e: u64, p: u64, o: &mut Ops) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = mulf(z, x, p, o);
        }
        e >>= 1;
        if e > 0 {
            x = sqrf(x, p, o);
        }
    }
    z
}
fn inv(x: u64, p: u64, o: &mut Ops) -> u64 {
    assert_ne!(x, 0);
    o.i += 1;
    pow(x, p - 2, p, o)
}
fn point_at_x(c: Curve, x: u64, o: &mut Ops) -> Option<Point> {
    let x2 = sqrf(x, c.p, o);
    let x3 = mulf(x2, x, c.p, o);
    let ax = mulf(c.a, x, c.p, o);
    let v = addf(addf(x3, ax, c.p, o), c.b, c.p, o);
    if v == 0 {
        return Some(Point::P(x, 0));
    }
    o.leg += 1;
    if pow(v, (c.p - 1) / 2, c.p, o) != 1 {
        return None;
    }
    o.sqrt += 1;
    let mut y = pow(v, (c.p + 1) / 4, c.p, o);
    assert_eq!(sqrf(y, c.p, o), v);
    if y & 1 != 0 {
        y = c.p - y;
    }
    Some(Point::P(x, y))
}
fn ec_add(c: Curve, q: Point, z: Point, o: &mut Ops) -> Point {
    o.ga += 1;
    match (q, z) {
        (Point::O, v) | (v, Point::O) => v,
        (Point::P(x, y), Point::P(u, v)) => {
            if x == u && (y + v) % c.p == 0 {
                return Point::O;
            }
            let slope = if x == u {
                let x2 = sqrf(x, c.p, o);
                let num = addf(mulf(3, x2, c.p, o), c.a, c.p, o);
                let den = mulf(2, y, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            } else {
                let num = subf(v, y, c.p, o);
                let den = subf(u, x, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            };
            let xx = subf(subf(sqrf(slope, c.p, o), x, c.p, o), u, c.p, o);
            let yy = subf(mulf(slope, subf(x, xx, c.p, o), c.p, o), y, c.p, o);
            Point::P(xx, yy)
        }
    }
}
fn scalar(c: Curve, mut k: u64, mut q: Point, o: &mut Ops) -> Point {
    let mut z = Point::O;
    while k > 0 {
        if k & 1 != 0 {
            z = ec_add(c, z, q, o)
        }
        k >>= 1;
        if k > 0 {
            q = ec_add(c, q, q, o)
        }
    }
    z
}
fn negate(c: Curve, q: Point) -> Point {
    match q { Point::O => Point::O, Point::P(x,y) => Point::P(x,(c.p-y)%c.p) }
}
fn disjoint(a: [usize;3], b: [usize;3]) -> bool {
    a.iter().all(|x| !b.contains(x))
}
fn run(c: Curve) {
    let mut base_ops=Ops::default();
    let mut found=Vec::new();
    for x in 0..c.p/3 {
        if found.len()==c.n+1 { break; }
        match point_at_x(c,x,&mut base_ops) { Some(q)=>found.push(q), None=>base_ops.reject+=1 }
    }
    assert_eq!(found.len(),c.n+1);
    let g=found.remove(0);
    let mut membership_ops=Ops::default();
    assert_eq!(scalar(c,c.r,g,&mut membership_ops),Point::O);
    let base=found;
    let mut source_ops=Ops::default();
    let mut source_support=HashSet::new();
    let mut six_words=0u64;
    for a in 0..c.n { for b in a+1..c.n { for d in b+1..c.n {
      for e in d+1..c.n { for f in e+1..c.n { for h in f+1..c.n {
        let mut s=Point::O;
        for id in [a,b,d,e,f,h] { s=ec_add(c,s,base[id],&mut source_ops); }
        source_support.insert(s); six_words+=1;
    }}}}}}
    let mut pair_ops=Ops::default();
    let mut pairs=vec![vec![Point::O;c.n];c.n];
    for i in 0..c.n { for j in i+1..c.n {
        pairs[i][j]=ec_add(c,base[i],base[j],&mut pair_ops);
    }}
    let mut triple_ops=Ops::default();
    let mut triples=Vec::new();
    let mut full_labels:HashMap<Point,Vec<[usize;3]>>=HashMap::new();
    let mut weights:HashMap<u64,u64>=HashMap::new();
    let mut infinity_triples=0u64;
    for i in 0..c.n { for j in i+1..c.n { for k in j+1..c.n {
        let s=ec_add(c,pairs[i][j],base[k],&mut triple_ops);
        let ids=[i,j,k];
        full_labels.entry(s).or_default().push(ids);
        if let Point::P(x,_) = s { *weights.entry(x).or_default()+=1; }
        else { infinity_triples+=1; }
        triples.push((s,ids));
    }}}
    let m=triples.len();
    let d=weights.len();
    let max_weight=weights.values().copied().max().unwrap_or(0);
    assert!(max_weight<c.p);
    let mut roots:Vec<u64>=weights.keys().copied().collect();
    roots.sort_unstable();
    let mut poly=vec![1u64];
    let mut poly_ops=Ops::default();
    for root in roots {
        let mut next=vec![0u64;poly.len()+1];
        for (j,&v) in poly.iter().enumerate() {
            next[j]=subf(next[j],mulf(v,root,c.p,&mut poly_ops),c.p,&mut poly_ops);
            next[j+1]=addf(next[j+1],v,c.p,&mut poly_ops);
        }
        poly=next;
    }
    assert_eq!(poly.len(),d+1);
    assert_eq!(poly[d],1);
    let mut target_ops=Ops::default();
    let q=(c.p/2..c.p).find_map(|x|point_at_x(c,x,&mut target_ops)).unwrap();
    let Point::P(qx,qy)=q else { unreachable!() };
    assert!(!base.contains(&q));
    let mut query_ops=Ops::default();
    let mut eval_ops=Ops::default();
    let mut verify_ops=Ops::default();
    let mut x_hits=0u64;
    let mut wrong_sign_hits=0u64;
    let mut overlap_hits=0u64;
    let mut full_hits=0u64;
    let mut residual_infinity=0u64;
    for &(s,right) in &triples {
        let need=ec_add(c,q,negate(c,s),&mut query_ops);
        let Point::P(z,_) = need else {
            residual_infinity+=1;
            if let Some(lefts)=full_labels.get(&need) {
                for &left in lefts { if disjoint(left,right) { full_hits+=1; } else { overlap_hits+=1; } }
            }
            continue;
        };
        let mut val=poly[d];
        for j in (0..d).rev() {
            val=addf(mulf(val,z,c.p,&mut eval_ops),poly[j],c.p,&mut eval_ops);
        }
        if val==0 {
            x_hits+=1;
            if let Some(lefts)=full_labels.get(&need) {
                for &left in lefts {
                    if !disjoint(left,right) { overlap_hits+=1; continue; }
                    let mut sum=Point::O;
                    for &idx in left.iter().chain(right.iter()) {sum=ec_add(c,sum,base[idx],&mut verify_ops);}
                    assert_eq!(sum,q);
                    full_hits+=1;
                }
            } else { wrong_sign_hits+=1; }
        }
    }
    let scan_floor=(c.n as f64)*(m as f64)*(c.r as f64)/(source_support.len() as f64);
    println!("{{\"p\":{},\"r\":{},\"n\":{},\"six_words\":{},\"source_support\":{},\"m_triples\":{},\"infinity_triples\":{},\"d_x_roots\":{},\"max_weight\":{},\"target_x\":{},\"target_y\":{},\"scan_floor_n_rows\":{:.3},\"x_hits\":{},\"wrong_sign_hits\":{},\"overlap_hits\":{},\"verified_full_hits\":{},\"residual_infinity\":{},\"base_rejected\":{},\"base_legendre\":{},\"base_sqrt\":{},\"base_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"pair_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"triple_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"poly_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"query_point_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"horner_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"verify_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"source_census_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}}}}",
      c.p,c.r,c.n,six_words,source_support.len(),m,infinity_triples,d,max_weight,qx,qy,scan_floor,x_hits,wrong_sign_hits,overlap_hits,full_hits,residual_infinity,base_ops.reject,base_ops.leg,base_ops.sqrt,
      base_ops.m,base_ops.s,base_ops.a,base_ops.i,pair_ops.m,pair_ops.s,pair_ops.a,pair_ops.i,triple_ops.m,triple_ops.s,triple_ops.a,triple_ops.i,
      poly_ops.m,poly_ops.s,poly_ops.a,poly_ops.i,query_ops.m,query_ops.s,query_ops.a,query_ops.i,eval_ops.m,eval_ops.s,eval_ops.a,eval_ops.i,
      verify_ops.m,verify_ops.s,verify_ops.a,verify_ops.i,source_ops.m,source_ops.s,source_ops.a,source_ops.i);
}
fn main() {
    for c in [
        Curve{p:4099,a:3368,b:1303,r:4073,n:20},
        Curve{p:65519,a:35217,b:65113,r:65831,n:24},
        Curve{p:131071,a:35095,b:108302,r:131009,n:28},
        Curve{p:524287,a:45093,b:323012,r:524497,n:30},
    ] { run(c); }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exceptional_branches() {
        let c=Curve{p:4099,a:3368,b:1303,r:4073,n:20};
        let mut o=Ops::default();
        let q=(0..c.p).find_map(|x|point_at_x(c,x,&mut o)).unwrap();
        assert_eq!(ec_add(c,q,Point::O,&mut o),q);
        assert_eq!(ec_add(c,q,negate(c,q),&mut o),Point::O);
        assert_eq!(ec_add(c,q,q,&mut o),scalar(c,2,q,&mut o));
        let c2=Curve{p:4099,a:1,b:0,r:0,n:0};
        assert_eq!(ec_add(c2,Point::P(0,0),Point::P(0,0),&mut o),Point::O);
        assert!(!disjoint([0,1,2],[2,3,4]));
        assert!(disjoint([0,1,2],[3,4,5]));
    }
}
