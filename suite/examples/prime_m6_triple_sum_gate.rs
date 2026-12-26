//! Deduplicated triple-sum materialization gate for six-point relations.
//! Component diagnostic only: no list decoder or DLP solver is implemented.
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
    n: usize,
    expected_support: usize,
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
type Constructed = (Point, Vec<Point>, Vec<Point>, Vec<Point>, Ops, Ops, Ops, Ops);
fn construct(c: Curve) -> Constructed {
    assert_eq!(c.p % 4, 3);
    let mut gen_ops = Ops::default();
    let g = (0..c.p).find_map(|x| point_at_x(c, x, &mut gen_ops)).unwrap();
    let mut flat_ops = Ops::default();
    let mut flat = Vec::new();
    for x in 0..c.p / 3 {
        if flat.len() == c.n { break; }
        match point_at_x(c, x, &mut flat_ops) {
            Some(q) if q != g => flat.push(q),
            _ => flat_ops.rejected += 1,
        }
    }
    assert_eq!(flat.len(), c.n);
    let mut prog_ops = Ops::default();
    let mut prog = Vec::new();
    let mut current = Point::O;
    for _ in 0..c.n {
        current = ec_add(c, current, g, &mut prog_ops);
        prog.push(current);
    }
    assert_eq!(prog.iter().copied().collect::<HashSet<_>>().len(), c.n);
    let mut target_ops = Ops::default();
    let mut targets = Vec::new();
    for x in 2 * c.p / 3..c.p {
        if targets.len() == 32 { break; }
        if let Some(q) = point_at_x(c, x, &mut target_ops) { targets.push(q); }
        else { target_ops.rejected += 1; }
    }
    assert_eq!(targets.len(), 32);
    (g, flat, prog, targets, gen_ops, flat_ops, prog_ops, target_ops)
}
fn choose(n: usize, k: usize) -> usize {
    (0..k).fold(1usize, |z, j| z * (n-j) / (j+1))
}
fn triple_table(c: Curve, f: &[Point], pair_ops: &mut Ops, triple_ops: &mut Ops)
    -> HashMap<Point, Vec<u64>> {
    assert!(f.len() <= 64);
    let mut table: HashMap<Point, Vec<u64>> = HashMap::new();
    for i in 0..f.len()-2 {
        for j in i+1..f.len()-1 {
            let pair = ec_add(c, f[i], f[j], pair_ops);
            for (k, &point) in f.iter().enumerate().skip(j+1) {
                let sum = ec_add(c, pair, point, triple_ops);
                let mask = (1u64<<i) | (1u64<<j) | (1u64<<k);
                table.entry(sum).or_default().push(mask);
            }
        }
    }
    assert_eq!(table.values().map(Vec::len).sum::<usize>(), choose(f.len(),3));
    table
}
fn six_support(c: Curve, f: &[Point], o: &mut Ops) -> HashSet<Point> {
    fn visit(c: Curve, f: &[Point], start: usize, depth: usize, sum: Point,
             result: &mut (HashSet<Point>, usize), o: &mut Ops) {
        if depth == 6 { result.0.insert(sum); result.1 += 1; return; }
        for i in start..f.len()-(6-depth)+1 {
            visit(c,f,i+1,depth+1,ec_add(c,sum,f[i],o),result,o);
        }
    }
    let mut result = (HashSet::new(), 0);
    visit(c,f,0,0,Point::O,&mut result,o);
    assert_eq!(result.1,choose(f.len(),6));
    result.0
}
fn scan(c: Curve, table: &HashMap<Point,Vec<u64>>, target: Point,
        o: &mut Ops) -> (bool,usize,usize) {
    let mut hit = false;
    let mut probes = 0;
    let mut mask_tests = 0;
    for (&left, left_masks) in table {
        let comp = ec_add(c,target,neg(left,c.p),o);
        probes += 1;
        if let Some(right_masks) = table.get(&comp) {
            for &a in left_masks {
                for &b in right_masks {
                    mask_tests += 1;
                    if a & b == 0 { hit = true; }
                }
            }
        }
    }
    (hit,probes,mask_tests)
}
fn panel() -> [Curve;4] {
    [
        Curve {p:4099,a:3368,b:1303,r:4073,n:9,expected_support:84},
        Curve {p:65519,a:35217,b:65113,r:65831,n:14,expected_support:2926},
        Curve {p:131071,a:35095,b:108302,r:131009,n:15,expected_support:4972},
        Curve {p:524287,a:45093,b:323012,r:524497,n:19,expected_support:26007},
    ]
}
fn main() {
    println!("p,r,n_base,arm,triple_records,distinct_triple_sums,triple_collisions,six_subsets,six_support,six_collisions,p_rel,table_bound_sqrt_support,table_bound_pass,base_setup_fp,target_selection_fp,base_rejected,target_rejected,base_leg,target_leg,base_sqrt,target_sqrt,pair_fp,triple_fp,table_fp,six_diagnostic_fp,query_targets,query_hits,query_fp_total,query_fp_min,query_fp_max,query_group_calls,hash_probes,mask_tests,retained_point_words,retained_mask_words,operational_field_cells,diagnostic_field_cells,expected_trials_for_nplus1,expected_query_fp_for_nplus1,zero_triple_sum,zero_six_sum,order_check_fp");
    for c in panel() {
        let (g,flat,prog,targets,gen_ops,flat_ops,prog_ops,target_ops) = construct(c);
        let mut order_ops = Ops::default();
        assert_eq!(scalar(c,c.r,g,&mut order_ops),Point::O);
        for (arm,f,base_ops) in [("flat",flat,&flat_ops),("progression",prog,&prog_ops)] {
            let mut pair_ops=Ops::default();
            let mut triple_ops=Ops::default();
            let table=triple_table(c,&f,&mut pair_ops,&mut triple_ops);
            let mut six_ops=Ops::default();
            let support=six_support(c,&f,&mut six_ops);
            if arm=="flat" { assert_eq!(support.len(),c.expected_support); }
            else {
                assert_eq!(table.len(),3*c.n-8);
                assert_eq!(support.len(),6*c.n-35);
            }
            assert!(table.len()*table.len()>=support.len());
            let mut query_total=Ops::default();
            let mut min_fp=u64::MAX;
            let mut max_fp=0u64;
            let mut hits=0;
            let mut probes=0;
            let mut masks=0;
            for &q in &targets {
                let mut one=Ops::default();
                let (hit,pr,ma)=scan(c,&table,q,&mut one);
                assert_eq!(hit,support.contains(&q));
                hits+=usize::from(hit);
                probes+=pr; masks+=ma;
                min_fp=min_fp.min(one.fp()); max_fp=max_fp.max(one.fp());
                query_total.m+=one.m;query_total.s+=one.s;query_total.a+=one.a;
                query_total.i+=one.i;query_total.ga+=one.ga;
            }
            assert_eq!(probes,32*table.len());
            let p_rel=support.len() as f64/c.r as f64;
            let q=(c.n+1) as f64;
            let expected_trials=q/p_rel;
            let expected_query_fp=expected_trials*(query_total.fp() as f64/32.0);
            let base_setup_fp=gen_ops.fp()+base_ops.fp();
            let operational_cells=2*c.n+2*table.len()+2;
            let diagnostic_cells=operational_cells+2*targets.len()+2*support.len();
            let fields=vec![
                c.p.to_string(),c.r.to_string(),c.n.to_string(),arm.to_string(),
                choose(c.n,3).to_string(),table.len().to_string(),(choose(c.n,3)-table.len()).to_string(),
                choose(c.n,6).to_string(),support.len().to_string(),(choose(c.n,6)-support.len()).to_string(),
                format!("{:.9}",p_rel),format!("{:.6}",(support.len() as f64).sqrt()),
                (table.len()*table.len()>=support.len()).to_string(),
                base_setup_fp.to_string(),target_ops.fp().to_string(),base_ops.rejected.to_string(),target_ops.rejected.to_string(),
                base_ops.leg.to_string(),target_ops.leg.to_string(),base_ops.sqrt.to_string(),target_ops.sqrt.to_string(),
                pair_ops.fp().to_string(),triple_ops.fp().to_string(),(pair_ops.fp()+triple_ops.fp()).to_string(),six_ops.fp().to_string(),
                targets.len().to_string(),hits.to_string(),query_total.fp().to_string(),min_fp.to_string(),max_fp.to_string(),query_total.ga.to_string(),
                probes.to_string(),masks.to_string(),table.len().to_string(),choose(c.n,3).to_string(),
                operational_cells.to_string(),diagnostic_cells.to_string(),format!("{:.3}",expected_trials),
                format!("{:.3}",expected_query_fp),table.contains_key(&Point::O).to_string(),support.contains(&Point::O).to_string(),order_ops.fp().to_string(),
            ];
            println!("{}",fields.join(","));
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn panel_is_ordinary_and_nonanomalous() {
        for c in panel() {
            let trace=c.r.abs_diff(c.p+1);
            assert!(trace*trace<=4*c.p);
            assert_ne!(c.r,c.p);
            assert_ne!(c.r,c.p+1);
        }
    }
    #[test]
    fn masks_reject_overlap_and_accept_disjointness() {
        let a=(1u64<<0)|(1u64<<2)|(1u64<<4);
        let b=(1u64<<1)|(1u64<<3)|(1u64<<5);
        assert_eq!(a&b,0);
        assert_ne!(a&a,0);
    }
    #[test]
    fn exceptional_point_branches() {
        let c=Curve{p:5,a:0,b:1,r:0,n:0,expected_support:0};
        let mut o=Ops::default();
        let t=Point::P(4,0);
        assert_eq!(ec_add(c,t,t,&mut o),Point::O);
        assert_eq!(ec_add(c,t,neg(t,5),&mut o),Point::O);
        assert_eq!(ec_add(c,Point::O,t,&mut o),t);
        assert_eq!(neg(Point::O,5),Point::O);
    }
    #[test]
    fn progression_support_formula_small() {
        assert_eq!(choose(9,3),84);
        assert_eq!(choose(9,6),84);
        assert_eq!(3*9-8,19);
        assert_eq!(6*9-35,19);
    }
}
