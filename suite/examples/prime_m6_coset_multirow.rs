//! Translated seed-coset multirow gate for six-point relations.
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
    fn combine(&mut self, other: Ops) {
        self.m += other.m; self.s += other.s; self.a += other.a;
        self.i += other.i; self.leg += other.leg; self.sqrt += other.sqrt;
        self.rejected += other.rejected; self.ga += other.ga;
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
    let n = c.h * c.l;
    let mut gen_ops = Ops::default();
    let g = (0..c.p).find_map(|x| {
        let point = point_at_x(c, x, &mut gen_ops);
        if point.is_none() { gen_ops.rejected += 1; }
        point
    }).unwrap();
    let mut flat_ops = Ops::default();
    let mut flat = Vec::new();
    for x in 0..c.p / 3 {
        if flat.len() == n { break; }
        match point_at_x(c, x, &mut flat_ops) {
            Some(q) if q != g => flat.push(q),
            _ => flat_ops.rejected += 1,
        }
    }
    assert_eq!(flat.len(), n);
    let mut seed_ops = Ops::default();
    let mut seeds = Vec::new();
    for x in 0..c.p / 3 {
        if seeds.len() == c.h { break; }
        match point_at_x(c, x, &mut seed_ops) {
            Some(q) if q != g => seeds.push(q),
            _ => seed_ops.rejected += 1,
        }
    }
    assert_eq!(seeds.len(), c.h);
    let mut coset_ops = Ops::default();
    let mut offsets = vec![Point::O];
    for _ in 1..c.l {
        offsets.push(ec_add(c, *offsets.last().unwrap(), g, &mut coset_ops));
    }
    let mut coset = Vec::new();
    for &seed in &seeds {
        for &offset in &offsets { coset.push(ec_add(c, seed, offset, &mut coset_ops)); }
    }
    assert_eq!(coset.iter().copied().collect::<HashSet<_>>().len(), n);
    seed_ops.combine(coset_ops);
    let mut target_ops = Ops::default();
    let mut targets = Vec::new();
    for x in 2 * c.p / 3..c.p {
        if targets.len() == 32 { break; }
        if let Some(q) = point_at_x(c, x, &mut target_ops) { targets.push(q); }
        else { target_ops.rejected += 1; }
    }
    assert_eq!(targets.len(), 32);
    (g, flat, coset, targets, gen_ops, flat_ops, seed_ops, target_ops)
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

fn signature(idx: &[usize], c: Curve, coset: bool) -> Vec<u8> {
    let columns = if coset { c.h } else { c.h * c.l };
    let mut row = vec![0u8; columns + 1];
    for &i in idx {
        let seed = if coset { i / c.l } else { i };
        row[seed] += 1;
        if coset { row[columns] += (i % c.l) as u8; }
    }
    row
}
struct Census {
    by_source: HashMap<Point, HashMap<Vec<u8>, usize>>,
    subsets: usize,
    coset: bool,
}
fn six_census(c: Curve, f: &[Point], coset: bool, o: &mut Ops) -> Census {
    fn visit(c: Curve, f: &[Point], start: usize, sum: Point, idx: &mut Vec<usize>,
             out: &mut Census, o: &mut Ops) {
        if idx.len() == 6 {
            let sig = signature(idx,c,out.coset);
            *out.by_source.entry(sum).or_default().entry(sig).or_default() += 1;
            out.subsets += 1;
            return;
        }
        let end=f.len()-(6-idx.len())+1;
        for i in start..end {
            idx.push(i);
            visit(c,f,i+1,ec_add(c,sum,f[i],o),idx,out,o);
            idx.pop();
        }
    }
    let mut out=Census{by_source:HashMap::new(),subsets:0,coset};
    visit(c,f,0,Point::O,&mut Vec::new(),&mut out,o);
    assert_eq!(out.subsets,choose(f.len(),6));
    out
}
fn scalar_pow(mut x:u64,mut e:u64,r:u64)->u64 {
    let mut z=1;
    while e>0 {
        if e&1==1 {z=z*x%r;}
        e>>=1;
        if e>0 {x=x*x%r;}
    }
    z
}
fn row_rank(rows: &HashMap<Vec<u8>,usize>, r:u64) -> (usize,u64) {
    let mut keys:Vec<_>=rows.keys().collect();
    keys.sort();
    let mut m:Vec<Vec<u64>>=keys.into_iter().map(|sig|{
        let mut row:Vec<u64>=sig[..sig.len()-1].iter().map(|&x|x as u64).collect();
        row.push(1); row
    }).collect();
    let cols=m[0].len();
    let mut rank=0usize;
    let mut ops=0u64;
    for j in 0..cols {
        if let Some(pivot)=(rank..m.len()).find(|&i|m[i][j]!=0) {
            m.swap(rank,pivot);
            let inv=scalar_pow(m[rank][j],r-2,r);
            ops+=1;
            for cell in m[rank].iter_mut().skip(j) {*cell=*cell*inv%r;ops+=1;}
            let pivot_row=m[rank].clone();
            for row in m.iter_mut().skip(rank+1) {
                let factor=row[j];
                if factor!=0 {
                    for (cell,&pivot_cell) in row.iter_mut().skip(j).zip(pivot_row.iter().skip(j)) {
                        *cell=(*cell+r-factor*pivot_cell%r)%r;
                        ops+=2;
                    }
                }
            }
            rank+=1;
            if rank==m.len(){break;}
        }
    }
    (rank,ops)
}
fn triple_free_classes(c:Curve,table:&HashMap<Point,Vec<u64>>,coset:bool)->usize {
    let mut signatures=HashSet::new();
    for masks in table.values() {
        for &mask in masks {
            let idx:Vec<usize>=(0..c.h*c.l).filter(|&i|mask&(1u64<<i)!=0).collect();
            signatures.insert(signature(&idx,c,coset));
        }
    }
    signatures.len()
}
fn panel() -> [Curve;4] {
    [
        Curve{p:4099,a:3368,b:1303,r:4073,h:3,l:3},
        Curve{p:65519,a:35217,b:65113,r:65831,h:4,l:4},
        Curve{p:131071,a:35095,b:108302,r:131009,h:4,l:4},
        Curve{p:524287,a:45093,b:323012,r:524497,h:5,l:4},
    ]
}
fn main() {
    println!("p,r,h,l,n,arm,triple_records,free_triple_classes,triple_support,six_subsets,free_six_classes,six_support,p_rel,raw_duplicate_rows,group_signature_collisions,max_raw_rows_per_source,max_canonical_rows_per_source,multi_canonical_sources,multi_rank_sources,max_source_rank,sum_source_rank,rank_mod_ops,needed_rank,base_fp,base_rejected,base_leg,base_sqrt,target_selection_fp,target_rejected,table_pair_fp,table_triple_fp,table_fp,six_diagnostic_fp,query_targets,query_hits,query_fp_total,query_fp_min,query_fp_max,query_group_calls,hash_probes,mask_tests,point_words,mask_words,signature_words,operational_field_cells,diagnostic_field_cells,expected_trials_one_row,expected_query_fp_one_row,expected_trials_rank_weighted,expected_query_fp_rank_weighted,zero_triple_sum,zero_six_sum,order_check_fp,base_m,base_s,base_a,base_i,base_ga,table_m,table_s,table_a,table_i,table_ga,query_m,query_s,query_a,query_i,target_m,target_s,target_a,target_i,target_leg,target_sqrt,six_m,six_s,six_a,six_i,six_ga");
    for c in panel() {
        let n=c.h*c.l;
        let (g,flat,coset,targets,gen_ops,flat_ops,coset_ops,target_ops)=construct(c);
        let mut order_ops=Ops::default();
        assert_eq!(scalar(c,c.r,g,&mut order_ops),Point::O);
        for (arm,f,base_ops,is_coset) in [
            ("coset",coset,coset_ops,true),("flat",flat,flat_ops,false)] {
            let mut pair_ops=Ops::default();
            let mut triple_ops=Ops::default();
            let table=triple_table(c,&f,&mut pair_ops,&mut triple_ops);
            let free_three=triple_free_classes(c,&table,is_coset);
            let mut six_ops=Ops::default();
            let census=six_census(c,&f,is_coset,&mut six_ops);
            let support=census.by_source.len();
            let free_six:usize=census.by_source.values().map(HashMap::len).sum();
            assert!(free_three>=table.len());
            assert!(free_six>=support);
            assert!(table.len()*table.len()>=support);
            let mut max_raw=0;
            let mut max_classes=0;
            let mut multi_classes=0;
            let mut multi_rank=0;
            let mut max_rank=0;
            let mut sum_rank=0;
            let mut rank_ops=0u64;
            for rows in census.by_source.values() {
                let raw:usize=rows.values().sum();
                max_raw=max_raw.max(raw);
                max_classes=max_classes.max(rows.len());
                if rows.len()>1 {multi_classes+=1;}
                let (rank,ops)=row_rank(rows,c.r);
                rank_ops+=ops;
                sum_rank+=rank;
                max_rank=max_rank.max(rank);
                if rank>1 {multi_rank+=1;}
            }
            let mut query_total=Ops::default();
            let mut query_min=u64::MAX;
            let mut query_max=0;
            let mut hits=0;
            let mut probes=0;
            let mut masks=0;
            for &target in &targets {
                let mut one=Ops::default();
                let (hit,pr,ma)=scan(c,&table,target,&mut one);
                assert_eq!(hit,census.by_source.contains_key(&target));
                hits+=usize::from(hit);
                probes+=pr;masks+=ma;
                query_min=query_min.min(one.fp());query_max=query_max.max(one.fp());
                query_total.combine(one);
            }
            assert_eq!(probes,targets.len()*table.len());
            let p_rel=support as f64/c.r as f64;
            let needed=if is_coset {c.h+1} else {n+1};
            let one_trials=needed as f64/p_rel;
            let rank_trials=needed as f64*c.r as f64/sum_rank as f64;
            let trial_fp=query_total.fp() as f64/targets.len() as f64;
            let mut base_total=gen_ops;
            base_total.combine(base_ops);
            let mut table_total=pair_ops;
            table_total.combine(triple_ops);
            let base_fp=base_total.fp();
            let operational_cells=(2*(n+c.h+c.l+1)).max(2*(n+table.len()+1));
            let diagnostic_cells=operational_cells+2*targets.len()+2*support;
            let fields=vec![
                c.p.to_string(),c.r.to_string(),c.h.to_string(),c.l.to_string(),n.to_string(),arm.to_string(),
                choose(n,3).to_string(),free_three.to_string(),table.len().to_string(),
                census.subsets.to_string(),free_six.to_string(),support.to_string(),
                format!("{p_rel:.9}"),(census.subsets-free_six).to_string(),(free_six-support).to_string(),
                max_raw.to_string(),max_classes.to_string(),multi_classes.to_string(),multi_rank.to_string(),
                max_rank.to_string(),sum_rank.to_string(),rank_ops.to_string(),needed.to_string(),
                base_fp.to_string(),base_total.rejected.to_string(),base_total.leg.to_string(),base_total.sqrt.to_string(),
                target_ops.fp().to_string(),target_ops.rejected.to_string(),pair_ops.fp().to_string(),
                triple_ops.fp().to_string(),(pair_ops.fp()+triple_ops.fp()).to_string(),six_ops.fp().to_string(),
                targets.len().to_string(),hits.to_string(),query_total.fp().to_string(),query_min.to_string(),
                query_max.to_string(),query_total.ga.to_string(),probes.to_string(),masks.to_string(),
                table.len().to_string(),choose(n,3).to_string(),free_six.to_string(),
                operational_cells.to_string(),diagnostic_cells.to_string(),
                format!("{one_trials:.3}"),format!("{:.3}",one_trials*trial_fp),
                format!("{rank_trials:.3}"),format!("{:.3}",rank_trials*trial_fp),
                table.contains_key(&Point::O).to_string(),census.by_source.contains_key(&Point::O).to_string(),
                order_ops.fp().to_string(),
                base_total.m.to_string(),base_total.s.to_string(),base_total.a.to_string(),base_total.i.to_string(),base_total.ga.to_string(),
                table_total.m.to_string(),table_total.s.to_string(),table_total.a.to_string(),table_total.i.to_string(),table_total.ga.to_string(),
                query_total.m.to_string(),query_total.s.to_string(),query_total.a.to_string(),query_total.i.to_string(),
                target_ops.m.to_string(),target_ops.s.to_string(),target_ops.a.to_string(),target_ops.i.to_string(),target_ops.leg.to_string(),target_ops.sqrt.to_string(),
                six_ops.m.to_string(),six_ops.s.to_string(),six_ops.a.to_string(),six_ops.i.to_string(),six_ops.ga.to_string(),
            ];
            println!("{}",fields.join(","));
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn panel_ordinary_prime_order_controls() {
        for c in panel() {
            let trace=c.r.abs_diff(c.p+1);
            assert!(trace*trace<=4*c.p);
            assert_ne!(c.r,c.p);
            assert_ne!(c.r,c.p+1);
            assert!(6*c.l < c.r as usize);
        }
    }
    #[test]
    fn canonical_offsets_collapse_raw_labels() {
        let c=Curve{p:4099,a:3368,b:1303,r:4073,h:3,l:3};
        assert_eq!(signature(&[0,1,2,3,4,7],c,true),
                   signature(&[0,1,2,3,5,6],c,true));
        assert_ne!(signature(&[0,1,2,3,4,7],c,false),
                   signature(&[0,1,2,3,5,6],c,false));
        assert_ne!(signature(&[0,1,2,3,4,7],c,true),vec![2,3,1,5]);
    }
    #[test]
    fn point_and_rank_exception_controls() {
        let c=Curve{p:5,a:0,b:1,r:0,h:1,l:1};
        let mut o=Ops::default();
        let t=Point::P(4,0);
        assert_eq!(ec_add(c,t,t,&mut o),Point::O);
        assert_eq!(ec_add(c,t,neg(t,5),&mut o),Point::O);
        assert_eq!(ec_add(c,Point::O,t,&mut o),t);
        let mut rows=HashMap::new();
        rows.insert(vec![1,0],1);
        rows.insert(vec![2,0],1);
        assert_eq!(row_rank(&rows,4073).0,2);
    }
    #[test]
    fn wrong_sign_overlap_and_coincident_source() {
        let c=panel()[0];
        let (g,_,f,_,_,_,_,_)=construct(c);
        let mut ops=Ops::default();
        let two_g=ec_add(c,g,g,&mut ops);
        assert_ne!(two_g,Point::O);
        assert_ne!(ec_add(c,f[0],g,&mut ops),ec_add(c,f[0],neg(g,c.p),&mut ops));
        let mut fake=HashMap::new();
        fake.insert(g,vec![0b000111]);
        assert!(!scan(c,&fake,two_g,&mut ops).0);
        fake.get_mut(&g).unwrap().push(0b111000);
        assert!(scan(c,&fake,two_g,&mut ops).0);
        let mut pair=Ops::default();
        let mut triple=Ops::default();
        let table=triple_table(c,&f,&mut pair,&mut triple);
        let census=six_census(c,&f,true,&mut ops);
        let target=*census.by_source.keys().next().unwrap();
        assert!(scan(c,&table,target,&mut ops).0);
    }
}
