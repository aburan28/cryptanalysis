//! Random L(7O) function sampling for six-distinct full-point relations.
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
fn basis(c: Curve, q: Point, o: &mut Ops) -> [u64;7] {
    let Point::P(x,y)=q else { panic!("basis requires finite point") };
    let x2=sqrf(x,c.p,o);
    [1,x,y,x2,mulf(x,y,c.p,o),mulf(x2,x,c.p,o),mulf(x2,y,c.p,o)]
}
fn projective_count(p:u64)->u128 {
    let mut total=0u128;
    let mut power=1u128;
    for _ in 0..6 {total+=power; power*=p as u128;}
    total
}
fn splitmix_next(state:&mut u64)->u64 {
    *state=state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z=*state;
    z=(z^(z>>30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z=(z^(z>>27)).wrapping_mul(0x94d049bb133111eb);
    z^(z>>31)
}
fn unbiased_field(state:&mut u64,p:u64,reject:&mut u64)->u64 {
    let lim=((1u128<<64)/p as u128)*(p as u128);
    loop {
        let z=splitmix_next(state) as u128;
        if z<lim {return (z%(p as u128)) as u64;}
        *reject+=1;
    }
}
fn run(c:Curve,seed:u64) {
    let mut base_ops=Ops::default();
    let mut found=Vec::new();
    for x in 0..c.p/3 {
        if found.len()==c.n+1 {break;}
        match point_at_x(c,x,&mut base_ops) {Some(q)=>found.push(q),None=>base_ops.reject+=1}
    }
    assert_eq!(found.len(),c.n+1);
    let g=found.remove(0);
    let mut membership_ops=Ops::default();
    assert_eq!(scalar(c,c.r,g,&mut membership_ops),Point::O);
    let base=found;
    let mut target_ops=Ops::default();
    let mut target_rejected=0u64;
    let mut q=None;
    for x in c.p/2..c.p {
        match point_at_x(c,x,&mut target_ops) {Some(v)=>{q=Some(v);break},None=>target_rejected+=1}
    }
    let q=q.expect("coordinate target");
    assert!(!base.contains(&q));
    let rpoint=negate(c,q);
    assert!(!base.contains(&rpoint));
    let mut basis_ops=Ops::default();
    let rphi=basis(c,rpoint,&mut basis_ops);
    let phis:Vec<_>=base.iter().map(|&v|basis(c,v,&mut basis_ops)).collect();
    let mut census_ops=Ops::default();
    let mut sources:HashMap<Point,u64>=HashMap::new();
    let mut words=0u64;
    for a in 0..c.n {for b in a+1..c.n {for d in b+1..c.n {
      for e in d+1..c.n {for f in e+1..c.n {for h in f+1..c.n {
        let mut sum=Point::O;
        for id in [a,b,d,e,f,h] {sum=ec_add(c,sum,base[id],&mut census_ops);}
        *sources.entry(sum).or_default()+=1;
        words+=1;
    }}}}}}
    let wq=sources.get(&q).copied().unwrap_or(0);
    let excluded: HashSet<Point> = std::iter::once(Point::O)
        .chain(base.iter().map(|&v| negate(c, v))).collect();
    assert_eq!(excluded.len(), c.n + 1);
    let eligible_words: u64 = sources.iter()
        .filter(|(s, _)| !excluded.contains(s))
        .map(|(_, &count)| count).sum();
    let eligible_sources = sources.keys()
        .filter(|s| !excluded.contains(s)).count();
    let eligible_targets = c.r - excluded.len() as u64;
    let total=projective_count(c.p);
    let draws=4096u64;
    let mut state=seed;
    let mut rng_reject=0u64;
    let mut zero_vector_redraw=0u64;
    let mut trial_ops=Ops::default();
    let mut check_ops=Ops::default();
    let mut verify_ops=Ops::default();
    let mut zero_hist=[0u64;7];
    let mut actual_hits=0u64;
    for _ in 0..draws {
        let coeff=loop {
            let mut v=[0u64;6];
            for z in &mut v {*z=unbiased_field(&mut state,c.p,&mut rng_reject);}
            if v.iter().any(|&z|z!=0) {break v;}
            zero_vector_redraw+=1;
        };
        let mut c0=0u64;
        for j in 0..6 {c0=addf(c0,mulf(coeff[j],rphi[j+1],c.p,&mut trial_ops),c.p,&mut trial_ops);}
        c0=subf(0,c0,c.p,&mut trial_ops);
        let mut check=c0;
        for j in 0..6 {check=addf(check,mulf(coeff[j],rphi[j+1],c.p,&mut check_ops),c.p,&mut check_ops);}
        assert_eq!(check,0);
        let mut roots=[0usize;6];
        let mut nroots=0usize;
        for (i,phi) in phis.iter().enumerate() {
            let mut v=c0;
            for j in 0..6 {v=addf(v,mulf(coeff[j],phi[j+1],c.p,&mut trial_ops),c.p,&mut trial_ops);}
            if v==0 {
                assert!(nroots<6,"nonzero f has >6 base zeros plus -Q");
                roots[nroots]=i; nroots+=1;
            }
        }
        zero_hist[nroots]+=1;
        if nroots==6 {
            let mut sum=Point::O;
            for &i in &roots {sum=ec_add(c,sum,base[i],&mut verify_ops);}
            assert_eq!(sum,q);
            actual_hits+=1;
        }
    }
    let (Point::P(qx,qy),Point::P(rx,ry))=(q,rpoint) else {unreachable!()};
    let pavg=(eligible_words as f64)/((c.r as f64)*(total as f64));
    let pfixed=(wq as f64)/(total as f64);
    let mean_trial=(trial_ops.m+trial_ops.s+trial_ops.a) as f64/draws as f64;
    println!("{{\"p\":{},\"r\":{},\"n\":{},\"seed\":{},\"draws\":{},\"projective_classes\":\"{}\",\"six_words\":{},\"source_support\":{},\"eligible_words\":{},\"eligible_sources\":{},\"eligible_targets\":{},\"w_q\":{},\"target_x\":{},\"target_y\":{},\"minus_target_x\":{},\"minus_target_y\":{},\"p_func_avg\":{:.16e},\"p_func_fixed\":{:.16e},\"n_row_optimistic_trials\":{:.16e},\"actual_hits\":{},\"zero_hist\":{:?},\"rng_reject\":{},\"zero_vector_redraw\":{},\"base_rejected\":{},\"base_legendre\":{},\"base_sqrt\":{},\"target_rejected\":{},\"target_legendre\":{},\"target_sqrt\":{},\"trial_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"mean_trial_msa\":{:.3},\"basis_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"verify_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}},\"census_ops\":{{\"m\":{},\"s\":{},\"a\":{},\"i\":{}}}}}",
      c.p,c.r,c.n,seed,draws,total,words,sources.len(),eligible_words,eligible_sources,eligible_targets,wq,qx,qy,rx,ry,pavg,pfixed,(c.n as f64)/pavg,actual_hits,zero_hist,rng_reject,zero_vector_redraw,
      base_ops.reject,base_ops.leg,base_ops.sqrt,target_rejected,target_ops.leg,target_ops.sqrt,
      trial_ops.m,trial_ops.s,trial_ops.a,trial_ops.i,mean_trial,basis_ops.m,basis_ops.s,basis_ops.a,basis_ops.i,
      verify_ops.m,verify_ops.s,verify_ops.a,verify_ops.i,census_ops.m,census_ops.s,census_ops.a,census_ops.i);
}
fn main(){
    for (c,seed) in [
      (Curve{p:4099,a:3368,b:1303,r:4073,n:20},13617393071271760207),
      (Curve{p:65519,a:35217,b:65113,r:65831,n:24},4439787794057614698),
      (Curve{p:131071,a:35095,b:108302,r:131009,n:28},14239759232334803832),
      (Curve{p:524287,a:45093,b:323012,r:524497,n:30},1726476628292138258),
    ] {run(c,seed);}
}
#[cfg(test)] mod tests {
    use super::*;
    #[test] fn exceptional_branches(){
        let c=Curve{p:4099,a:3368,b:1303,r:4073,n:20};
        let mut o=Ops::default();
        let q=(0..c.p).find_map(|x|point_at_x(c,x,&mut o)).unwrap();
        assert_eq!(ec_add(c,q,Point::O,&mut o),q);
        assert_eq!(ec_add(c,q,negate(c,q),&mut o),Point::O);
        assert_eq!(ec_add(c,q,q,&mut o),scalar(c,2,q,&mut o));
        let c2=Curve{p:4099,a:1,b:0,r:0,n:0};
        assert_eq!(ec_add(c2,Point::P(0,0),Point::P(0,0),&mut o),Point::O);
        assert_eq!(projective_count(3),364);
        let mut st=1u64;let mut reject=0u64;
        assert!(unbiased_field(&mut st,c.p,&mut reject)<c.p);
    }
}
