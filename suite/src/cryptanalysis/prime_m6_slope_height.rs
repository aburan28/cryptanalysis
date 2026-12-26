//! Frozen component screen for bounded-height modular chord slopes.
//! Compile as the suite example or directly with rustc and the suite's sha2 dependency.
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};

const MASTER: &str = "70d5cc88cb2892d9981a566c0d9817b62bd7c7b69223376c3f93a6c4cb07b0cf";

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Point { O, P(i64, i64) }

#[derive(Clone, Copy)]
struct Curve { p: i64, a: i64, b: i64, r: u64, n: usize, heights: [i64;2] }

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
    let label=format!("prime-m6-slope-height-20261221/v1|rung={rung}|phase={phase}|case={case}");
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

fn gcd(mut a:i64,mut b:i64)->i64 {while b!=0 {let t=a%b;a=b;b=t;}a.abs()}
fn slope_set(c:Curve,h:i64,o:&mut Ops)->HashSet<i64> {
    let mut out=HashSet::new();
    for b in 1..=h {
        let inv=fi(b,c.p,o);
        for a in -h..=h {
            if gcd(a,b)==1 {out.insert(fm(norm(a,c.p),inv,c.p,o));}
        }
    }
    out
}
fn direct_slope(c:Curve,x:Point,y:Point,o:&mut Ops)->Option<i64> {
    match (x,y) {
        (Point::P(x1,y1),Point::P(x2,y2))=>{
            if x1==x2 && norm(y1+y2,c.p)==0 {return None;}
            if x1==x2 {
                let num=fa(fm(3,fs(x1,c.p,o),c.p,o),c.a,c.p,o);
                let den=fm(2,y1,c.p,o);
                Some(fm(num,fi(den,c.p,o),c.p,o))
            } else {
                let num=fa(y2,-y1,c.p,o);
                let den=fa(x2,-x1,c.p,o);
                Some(fm(num,fi(den,c.p,o),c.p,o))
            }
        },
        _=>None,
    }
}
fn line_roots(c:Curve,anchor:Point,m:i64,o:&mut Ops)->(Vec<Point>,bool,bool) {
    let Point::P(x0,y0)=anchor else {panic!("affine anchor required")};
    // (x^3+A*x+B)-(m*x+t)^2 = (x-x0)*(x^2+u*x+v).
    let t=fa(y0,-fm(m,x0,c.p,o),c.p,o);
    let m2=fs(m,c.p,o);
    let u=fa(x0,-m2,c.p,o);
    let v=fa(fa(fa(fs(x0,c.p,o),-fm(m2,x0,c.p,o),c.p,o),c.a,c.p,o),-fm(2,fm(m,t,c.p,o),c.p,o),c.p,o);
    let disc=fa(fs(u,c.p,o),-fm(4,v,c.p,o),c.p,o);
    if disc!=0 {
        o.leg+=1;
        if fpow(disc,((c.p-1)/2) as u64,c.p,o)!=1 {return (Vec::new(),false,true);}
    }
    let root=if disc==0 {0} else {o.sqrt+=1;fpow(disc,((c.p+1)/4) as u64,c.p,o)};
    let mut out=Vec::new();
    for z in [root,norm(-root,c.p)] {
        let x=fm(fa(-u,z,c.p,o),(c.p+1)/2,c.p,o);
        let y=fa(fm(m,x,c.p,o),t,c.p,o);
        let p=Point::P(x,y);
        if !out.contains(&p) {out.push(p);}
    }
    (out,disc==0,false)
}
#[derive(Default)]
struct PairStats {lines:usize,nonresidue:usize,double_root:usize,root_matches:usize,duplicate_matches:usize}
fn selected_pairs(c:Curve,f:&[Point],slopes:&HashSet<i64>,o:&mut Ops)->(Vec<(usize,usize)>,PairStats) {
    let index:HashMap<Point,usize>=f.iter().enumerate().map(|(i,&p)|(p,i)).collect();
    let mut ms:Vec<_>=slopes.iter().copied().collect();ms.sort_unstable();
    let mut pairs=HashSet::new();let mut stats=PairStats::default();
    for m in ms {for (i,&p) in f.iter().enumerate() {
        stats.lines+=1;
        let (roots,double,miss)=line_roots(c,p,m,o);
        if double {stats.double_root+=1;}if miss {stats.nonresidue+=1;}
        for q in roots {if let Some(&j)=index.get(&q) {
            if i<=j {
                stats.root_matches+=1;
                if !pairs.insert((i,j)) {stats.duplicate_matches+=1;}
            }
        }}
    }}
    let mut out:Vec<_>=pairs.into_iter().collect();out.sort_unstable();
    (out,stats)
}
fn triple_table(c:Curve,f:&[Point],o:&mut Ops)->HashMap<Point,Vec<[usize;3]>> {
    let mut table:HashMap<Point,Vec<[usize;3]>>=HashMap::new();
    for i in 0..f.len() {for j in i..f.len() {for k in j..f.len() {
        let p=add(c,add(c,f[i],f[j],o),f[k],o);
        table.entry(p).or_default().push([i,j,k]);
    }}}
    table
}
fn four_sums(c:Curve,f:&[Point],o:&mut Ops)->Vec<Point> {
    let mut out=Vec::new();
    for i in 0..f.len(){for j in i..f.len(){for k in j..f.len(){for l in k..f.len(){
        let a=add(c,f[i],f[j],o);let b=add(c,f[k],f[l],o);out.push(add(c,a,b,o));
    }}}}
    out
}
fn support_from_pair_four(c:Curve,f:&[Point],pairs:&[(usize,usize)],four:&[Point],o:&mut Ops)->HashSet<Point> {
    let mut out=HashSet::new();
    for &(i,j) in pairs {let p=add(c,f[i],f[j],o);for &q in four {out.insert(add(c,p,q,o));}}
    out
}
fn support_six_replay(c:Curve,f:&[Point],pairs:&HashSet<(usize,usize)>,o:&mut Ops)->HashSet<Point> {
    let mut out=HashSet::new();
    for a in 0..f.len(){for b in a..f.len(){for d in b..f.len(){for e in d..f.len(){for g in e..f.len(){for h in g..f.len(){
        let idx=[a,b,d,e,g,h];
        if !(0..6).any(|i|((i+1)..6).any(|j|pairs.contains(&(idx[i],idx[j])))) {continue;}
        let mut sum=Point::O;for &k in &idx {sum=add(c,sum,f[k],o);}out.insert(sum);
    }}}}}}
    out
}
fn hex_of(bytes:&[u8])->String {bytes.iter().map(|b|format!("{b:02x}")).collect()}

pub fn run() {
    let curves=[
        Curve{p:2579,a:983,b:1748,r:2621,n:4,heights:[8,14]},
        Curve{p:33647,a:24268,b:14204,r:33547,n:6,heights:[14,33]},
        Curve{p:63211,a:54713,b:13500,r:63647,n:7,heights:[16,40]},
        Curve{p:1000003,a:484738,b:561450,r:999377,n:10,heights:[32,100]},
    ];
    println!("rung,h,p,r,n,slopes,lines,nonresidue,double_root,pairs,support,p_exact,hits,tests,base_fp,setup_fp,source_fp,probe_fp,verify_fp,base_ga,setup_ga,source_ga,probe_ga,verify_ga,probes,triple_entries,triple_buckets,peak_points,source_sha256");
    for (rung,c) in curves.into_iter().enumerate() {
        assert_eq!(c.p%4,3);
        let mut base=Ops::default();
        let g=(0..c.p).find_map(|x|point_at_x(c,x,&mut base)).unwrap();
        assert_eq!(mul(c,c.r,g,&mut base),Point::O);
        let mut f=Vec::new();
        for x in 0..c.p/3 {
            if let Some(p)=point_at_x(c,x,&mut base) {if p!=g&&p!=neg(g,c.p) {f.push(p);if f.len()==c.n{break;}}}
        }
        assert_eq!(f.len(),c.n);
        let mut qs=Vec::new();
        for x in 2*c.p/3..c.p {
            if let Some(q)=point_at_x(c,x,&mut base) {if q!=g&&q!=neg(g,c.p)&&!f.contains(&q) {qs.push(q);if qs.len()==4{break;}}}
        }
        assert_eq!(qs.len(),4);
        let mut source_ops=Ops::default();let mut sources=Vec::new();let mut source_hash=Sha256::new();
        for (qi,&q) in qs.iter().enumerate(){for si in 0..32 {
            let key=child(rung,"source",qi*32+si);let mut counter=0;
            let a=draw(c.r,&key,&mut counter);let b=1+draw(c.r-1,&key,&mut counter);
            let r=add(c,mul(c,a,g,&mut source_ops),mul(c,b,q,&mut source_ops),&mut source_ops);
            if let Point::P(x,y)=r {source_hash.update(x.to_be_bytes());source_hash.update(y.to_be_bytes());}else{source_hash.update([255u8;16]);}
            source_hash.update(a.to_be_bytes());source_hash.update(b.to_be_bytes());
            sources.push(r);
        }}
        let source_digest=hex_of(&source_hash.finalize());
        let mut diag=Ops::default();let four=four_sums(c,&f,&mut diag);
        for &h in &c.heights {
            let mut setup=base;
            let slopes=slope_set(c,h,&mut setup);
            let (pairs,stats)=selected_pairs(c,&f,&slopes,&mut setup);
            let triple=triple_table(c,&f,&mut setup);
            let triple_entries:usize=triple.values().map(Vec::len).sum();
            let mut pair_single=Vec::new();
            for &(i,j) in &pairs {
                let pair=add(c,f[i],f[j],&mut setup);
                for k in 0..f.len() {pair_single.push((add(c,pair,f[k],&mut setup),[i,j,k]));}
            }
            let mut replay=Ops::default();
            let mut direct_pairs=HashSet::new();
            for i in 0..f.len() {for j in i..f.len() {
                if direct_slope(c,f[i],f[j],&mut replay).is_some_and(|m|slopes.contains(&m)) {direct_pairs.insert((i,j));}
            }}
            assert_eq!(direct_pairs,pairs.iter().copied().collect());
            let support=support_from_pair_four(c,&f,&pairs,&four,&mut diag);
            let exact=support_six_replay(c,&f,&direct_pairs,&mut replay);
            assert_eq!(support,exact);
            let mut probe=Ops::default();let mut verify=Ops::default();let mut hits=0usize;let mut probes=0usize;
            for &source in &sources {
                for &(half,first) in &pair_single {
                    probes+=1;
                    let need=add(c,source,neg(half,c.p),&mut probe);
                    if let Some(bucket)=triple.get(&need) {
                        let other=bucket[0];
                        let ids=[first[0],first[1],first[2],other[0],other[1],other[2]];
                        let mut sum=Point::O;for &id in &ids {sum=add(c,sum,f[id],&mut verify);}
                        assert_eq!(sum,source);
                        hits+=1;break;
                    }
                }
            }
            let setup_only=setup.minus(base);
            let peak_points=f.len()+qs.len()+four.len()+triple_entries+pair_single.len()+support.len();
            let fields=vec![rung.to_string(),h.to_string(),c.p.to_string(),c.r.to_string(),c.n.to_string(),
                slopes.len().to_string(),stats.lines.to_string(),stats.nonresidue.to_string(),stats.double_root.to_string(),
                pairs.len().to_string(),support.len().to_string(),format!("{:.9}",support.len() as f64/c.r as f64),
                hits.to_string(),"128".to_string(),base.total().to_string(),setup_only.total().to_string(),
                source_ops.total().to_string(),probe.total().to_string(),verify.total().to_string(),
                base.ga.to_string(),setup_only.ga.to_string(),source_ops.ga.to_string(),probe.ga.to_string(),verify.ga.to_string(),
                probes.to_string(),triple_entries.to_string(),triple.len().to_string(),peak_points.to_string(),source_digest.clone()];
            println!("{}",fields.join(","));
            eprintln!("rung={rung} h={h} root_matches={} duplicate_matches={} diagnostic_fp={} replay_fp={} setup_M={} setup_S={} setup_A={} setup_I={} setup_leg={} setup_sqrt={}",stats.root_matches,stats.duplicate_matches,diag.total(),replay.total(),setup_only.m,setup_only.s,setup_only.a,setup_only.i,setup_only.leg,setup_only.sqrt);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hmac_vector() {
        assert_eq!(hex_of(&hmac(&[0x0b;20],b"Hi There")),"b0344c61d8db38535ca8afceaf0bf12b881dc200c9833da726e9376c2e32cff7");
    }
    #[test]
    fn exceptional_lines() {
        let c=Curve{p:5,a:1,b:0,r:0,n:0,heights:[0,0]};let mut o=Ops::default();
        let t=Point::P(0,0);assert_eq!(direct_slope(c,t,t,&mut o),None);
        assert_eq!(add(c,t,t,&mut o),Point::O);
        let p=Point::P(2,0);assert_eq!(direct_slope(c,p,neg(p,c.p),&mut o),None);
    }
    #[test]
    fn curve_orders() {
        let curves=[(2579,983,1748,2621),(33647,24268,14204,33547),(63211,54713,13500,63647),(1000003,484738,561450,999377)];
        for (p,a,b,r) in curves {
            let c=Curve{p,a,b,r,n:0,heights:[0,0]};let mut o=Ops::default();let mut count=1usize;
            for x in 0..p {if let Some(pt)=point_at_x(c,x,&mut o){count+=if matches!(pt,Point::P(_,0)){1}else{2};}}
            assert_eq!(count,r as usize);assert_ne!(p as u64,r);
        }
    }
}
