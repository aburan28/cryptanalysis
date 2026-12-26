//! Binary scalar-orbit low-weight six-summand component gate.
//! Exact support and lookup costs only; no discrete-log solver is implemented.
use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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
    h: usize,
    l: usize,
}
#[derive(Clone, Copy, Default)]
struct Ops {
    m: u64,
    s: u64,
    a: u64,
    i: u64,
    leg: u64,
    sqrt: u64,
    rejected: u64,
    ga: u64,
}
impl Ops {
    fn fp(self) -> u64 {
        self.m + self.s + self.a
    }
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
        if e & 1 == 1 {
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
fn neg(q: Point, p: u64) -> Point {
    match q {
        Point::O => Point::O,
        Point::P(x, 0) => Point::P(x, 0),
        Point::P(x, y) => Point::P(x, p - y),
    }
}
fn point_at_x(c: Curve, x: u64, o: &mut Ops) -> Option<Point> {
    let x2 = sqrf(x, c.p, o);
    let x3 = mulf(x2, x, c.p, o);
    let ax = mulf(c.a, x, c.p, o);
    let rhs = addf(addf(x3, ax, c.p, o), c.b, c.p, o);
    if rhs == 0 {
        return Some(Point::P(x, 0));
    }
    o.leg += 1;
    if pow(rhs, (c.p - 1) / 2, c.p, o) != 1 {
        return None;
    }
    o.sqrt += 1;
    let mut y = pow(rhs, (c.p + 1) / 4, c.p, o);
    assert_eq!(sqrf(y, c.p, o), rhs);
    if y & 1 == 1 {
        y = c.p - y;
    }
    Some(Point::P(x, y))
}
fn ec_add(c: Curve, q: Point, r: Point, o: &mut Ops) -> Point {
    o.ga += 1;
    match (q, r) {
        (Point::O, z) | (z, Point::O) => z,
        (Point::P(x1, y1), Point::P(x2, y2)) => {
            if x1 == x2 && (y1 + y2) % c.p == 0 {
                return Point::O;
            }
            let slope = if x1 == x2 {
                let x1s = sqrf(x1, c.p, o);
                let num = addf(mulf(3, x1s, c.p, o), c.a, c.p, o);
                let den = mulf(2, y1, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            } else {
                let num = subf(y2, y1, c.p, o);
                let den = subf(x2, x1, c.p, o);
                mulf(num, inv(den, c.p, o), c.p, o)
            };
            let x3 = subf(subf(sqrf(slope, c.p, o), x1, c.p, o), x2, c.p, o);
            let y3 = subf(mulf(slope, subf(x1, x3, c.p, o), c.p, o), y1, c.p, o);
            Point::P(x3, y3)
        }
    }
}
fn scalar(c: Curve, mut k: u64, mut q: Point, o: &mut Ops) -> Point {
    let mut z = Point::O;
    while k > 0 {
        if k & 1 == 1 {
            z = ec_add(c, z, q, o);
        }
        k >>= 1;
        if k > 0 {
            q = ec_add(c, q, q, o);
        }
    }
    z
}
#[derive(Clone, Copy)]
struct Tri { p: Point, mask: u32 }
#[derive(Default)]
struct Query { ops: Ops, probes: u64, masks: u64, candidates: u64 }
#[derive(Default)]
struct Supports {
    all: HashSet<Point>, half: HashSet<Point>, even: HashSet<Point>,
    classes: HashMap<Point,u64>, raw: u64, duplicate_words: u64,
}
fn points(c: Curve) -> (Point, Vec<Point>, Vec<Point>, Vec<Point>, Ops, Ops, Ops) {
    let n = c.h*c.l;
    let mut base_ops=Ops::default(); let mut found=Vec::new();
    for x in 0..c.p/3 {
        if found.len()==n+1 {break}
        match point_at_x(c,x,&mut base_ops) {
            Some(q) => found.push(q), None => base_ops.rejected+=1,
        }
    }
    assert_eq!(found.len(),n+1);
    let g=found[0]; let h=found[1]; let flat=found[1..].to_vec();
    let mut orbit_ops=Ops::default(); let mut orbit=vec![h];
    while orbit.len()<n {orbit.push(ec_add(c,*orbit.last().unwrap(),*orbit.last().unwrap(),&mut orbit_ops));}
    assert_eq!(orbit.iter().copied().collect::<HashSet<_>>().len(),n);
    let mut target_ops=Ops::default();let mut targets=Vec::new();
    for x in 2*c.p/3..c.p {
        if targets.len()==32 {break}
        match point_at_x(c,x,&mut target_ops) {Some(q)=>targets.push(q),None=>target_ops.rejected+=1}
    }
    assert_eq!(targets.len(),32);
    let mut check_ops=Ops::default();assert_eq!(scalar(c,c.r,g,&mut check_ops),Point::O);assert_eq!(scalar(c,c.r,h,&mut check_ops),Point::O);
    (g,orbit,flat,targets,base_ops,orbit_ops,target_ops)
}
fn support(c:Curve,base:&[Point],orbit:bool,o:&mut Ops)->Supports {
    let n=base.len();let mut out=Supports::default();let mut powers=Vec::new();let mut z=1u64;
    for _ in 0..n {powers.push(z);z=2*z%c.r;}
    for a in 0..n {for b in a+1..n {for d in b+1..n {for e in d+1..n {for f in e+1..n {for g in f+1..n {
        let ids=[a,b,d,e,f,g];let mut s=Point::O;for &i in &ids{s=ec_add(c,s,base[i],o)}
        out.raw+=1;out.all.insert(s);
        if ids.iter().filter(|&&i|i<n/2).count()==3 {out.half.insert(s);}
        if ids.iter().filter(|&&i|i%2==0).count()==3 {out.even.insert(s);}
        if orbit {let coeff=ids.iter().map(|&i|powers[i]).sum::<u64>()%c.r;
            if let Some(prev)=out.classes.insert(s,coeff){assert_eq!(prev,coeff);out.duplicate_words+=1}
        }
    }}}}}}
    out
}
fn triples(c:Curve,base:&[Point],side:u8,o:&mut Ops)->Vec<Tri> {
    let mut out=Vec::new();let n=base.len();
    for i in 0..n {for j in i+1..n {for k in j+1..n {
        let in_side=|x:usize|match side {0=>true,1=>x<n/2,2=>x>=n/2,3=>x.is_multiple_of(2),4=>!x.is_multiple_of(2),_=>panic!("bad side")};
        if !in_side(i)||!in_side(j)||!in_side(k){continue}
        let p=ec_add(c,ec_add(c,base[i],base[j],o),base[k],o);
        out.push(Tri{p,mask:(1<<i)|(1<<j)|(1<<k)});
    }}}
    out
}
fn query(c:Curve,table:&HashMap<Point,Vec<Tri>>,right:&[Tri],r:Point,disjoint:bool,q:&mut Query)->bool {
    let mut ok=false;
    for t in right {
        let want=ec_add(c,r,neg(t.p,c.p),&mut q.ops);q.probes+=1;
        if let Some(xs)=table.get(&want) {for x in xs {q.candidates+=1;
            if !disjoint {q.masks+=1;if x.mask&t.mask!=0{continue}}
            ok=true;
        }}
    }
    ok
}
fn index(tris:&[Tri])->HashMap<Point,Vec<Tri>> {
    let mut map=HashMap::new();for &t in tris {map.entry(t.p).or_insert_with(Vec::new).push(t)}map
}
macro_rules! csv_row { ($($x:expr),* $(,)?) => { println!("{}", [$($x.to_string()),*].join(",")); } }
fn run(c:Curve) {
    let n=c.h*c.l;
    let (_g,orbit,flat,targets,base_ops,orbit_ops,target_ops)=points(c);
    let mut support_ops=Ops::default();let so=support(c,&orbit,true,&mut support_ops);let sf=support(c,&flat,false,&mut support_ops);
    assert_eq!(so.classes.len(),so.all.len());
    let mut full_setup=Ops::default();let all=triples(c,&orbit,0,&mut full_setup);
    let mut flat_setup=Ops::default();let flat_tri=triples(c,&flat,0,&mut flat_setup);
    let mut half_setup=Ops::default();let hl=triples(c,&orbit,1,&mut half_setup);let hr=triples(c,&orbit,2,&mut half_setup);
    let mut even_setup=Ops::default();let el=triples(c,&orbit,3,&mut even_setup);let er=triples(c,&orbit,4,&mut even_setup);
    let af=index(&all);let ff=index(&flat_tri);let hf=index(&hl);let ef=index(&el);
    let mut qfull=Query::default();let mut qflat=Query::default();let mut qhalf=Query::default();let mut qeven=Query::default();
    let mut target_hits=[0;4];
    for &r in &targets {
        let found=query(c,&af,&all,r,false,&mut qfull);assert_eq!(found,so.all.contains(&r));if found{target_hits[0]+=1}
        let found=query(c,&hf,&hr,r,true,&mut qhalf);assert_eq!(found,so.half.contains(&r));if found{target_hits[1]+=1}
        let found=query(c,&ef,&er,r,true,&mut qeven);assert_eq!(found,so.even.contains(&r));if found{target_hits[2]+=1}
        let found=query(c,&ff,&flat_tri,r,false,&mut qflat);assert_eq!(found,sf.all.contains(&r));if found{target_hits[3]+=1}
    }
    csv_row!(
        c.p,c.r,n,so.raw,so.all.len(),so.half.len(),so.even.len(),sf.all.len(),so.duplicate_words,
        all.len(),af.len(),hl.len(),hf.len(),el.len(),ef.len(),
        base_ops.fp(),orbit_ops.fp(),target_ops.fp(),support_ops.fp(),full_setup.fp(),flat_setup.fp(),half_setup.fp(),even_setup.fp(),
        qfull.ops.fp()/32,qhalf.ops.fp()/32,qeven.ops.fp()/32,qflat.ops.fp()/32,
        qfull.probes/32,qhalf.probes/32,qeven.probes/32,qflat.probes/32,
        qfull.masks,qflat.masks,qfull.candidates,qhalf.candidates,qeven.candidates,
        base_ops.leg,base_ops.sqrt,base_ops.rejected,target_ops.leg,target_ops.sqrt,target_ops.rejected,
        target_hits[0],target_hits[1],target_hits[2],target_hits[3]);
}
fn main(){
    println!("p,r,n,raw_six,orbit_support,half_support,even_support,flat_support,duplicate_words,full_triples,full_keys,half_triples,half_keys,even_triples,even_keys,base_fp,orbit_fp,target_fp,support_census_fp,full_setup_fp,flat_setup_fp,half_setup_fp,even_setup_fp,full_trial_fp,half_trial_fp,even_trial_fp,flat_trial_fp,full_probes,half_probes,even_probes,flat_probes,full_mask_tests,flat_mask_tests,full_candidates,half_candidates,even_candidates,base_legendre,base_sqrt,base_reject,target_legendre,target_sqrt,target_reject,full_target_hits,half_target_hits,even_target_hits,flat_target_hits");
    for c in [
        Curve{p:4099,a:3368,b:1303,r:4073,h:10,l:1},
        Curve{p:65519,a:35217,b:65113,r:65831,h:12,l:1},
        Curve{p:131071,a:35095,b:108302,r:131009,h:16,l:1},
        Curve{p:524287,a:45093,b:323012,r:524497,h:20,l:1},
    ]{run(c)}
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exceptional_group_and_mask_paths() {
        let c=Curve{p:4099,a:3368,b:1303,r:4073,h:10,l:1};
        let mut o=Ops::default();
        let p=(0..c.p).find_map(|x|point_at_x(c,x,&mut o)).unwrap();
        assert_eq!(ec_add(c,p,Point::O,&mut o),p);
        assert_eq!(ec_add(c,p,neg(p,c.p),&mut o),Point::O);
        assert_ne!(ec_add(c,p,p,&mut o),Point::O);
        let two_torsion=Curve{p:4099,a:0,b:1,r:1,h:0,l:0};
        let t=Point::P(4098,0);
        assert_eq!(ec_add(two_torsion,t,t,&mut o),Point::O);
        let tr=Tri{p,mask:0b111};let table=index(&[tr]);
        let source=ec_add(c,p,p,&mut o);let mut q=Query::default();
        assert!(!query(c,&table,&[tr],source,false,&mut q));
        assert_eq!(q.masks,1);
        let mut q2=Query::default();
        assert!(query(c,&table,&[tr],source,true,&mut q2));
    }
}
