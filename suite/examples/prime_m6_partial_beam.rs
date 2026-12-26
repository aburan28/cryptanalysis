//! Residual-nearest-base partial-sum beam on ordinary prime-field toys.
#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};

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
const PANEL: [Curve; 4] = [
    Curve { p: 4099, a: 3368, b: 1303, r: 4073, n: 11 },
    Curve { p: 65519, a: 35217, b: 65113, r: 65831, n: 17 },
    Curve { p: 131071, a: 35095, b: 108302, r: 131009, n: 19 },
    Curve { p: 524287, a: 45093, b: 323012, r: 524497, n: 24 },
];
const BASE_SEED: &str = "004c5a024a8edc6f1d23399e98c73124777890ec51b2fe826bd93b44b066de58";
const TARGET_SEED: &str = "78e0aababcdc4a2c3abe5bd2f011048a69ee776953747a30a192ca595b0e9f3e";
const BLIND_SEED: &str = "0663715cd52fcaff1a68b4e7a3000908209960b0f1b4029e15527324f4874596";
const CONTROL_SEED: &str = "52d3fb9d2cfbe389b792068044cf2ac68fd3b5fbd01713da294b8620af0e131b";

#[derive(Clone, Copy, Default)]
struct Ops {
    m: u64,
    s: u64,
    a: u64,
    i: u64,
    leg: u64,
    sqrt: u64,
    add: u64,
    double: u64,
    infinity: u64,
    pole: u64,
}
impl Ops {
    fn total(self) -> u64 { self.m + self.s + self.a }
    fn plus(self, other: Self) -> Self {
        Self { m: self.m + other.m, s: self.s + other.s, a: self.a + other.a,
            i: self.i + other.i, leg: self.leg + other.leg,
            sqrt: self.sqrt + other.sqrt, add: self.add + other.add,
            double: self.double + other.double,
            infinity: self.infinity + other.infinity, pole: self.pole + other.pole }
    }
}
fn addf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 { o.a += 1; (x + y) % p }
fn subf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 { o.a += 1; (x + p - y) % p }
fn mulf(x: u64, y: u64, p: u64, o: &mut Ops) -> u64 { o.m += 1; x * y % p }
fn sqrf(x: u64, p: u64, o: &mut Ops) -> u64 { o.s += 1; x * x % p }
fn power(mut x: u64, mut e: u64, p: u64, o: &mut Ops) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 { z = mulf(z, x, p, o); }
        e >>= 1;
        if e > 0 { x = sqrf(x, p, o); }
    }
    z
}
fn inv(x: u64, p: u64, o: &mut Ops) -> u64 {
    assert_ne!(x, 0);
    o.i += 1;
    power(x, p - 2, p, o)
}
fn point_at_x(c: Curve, x: u64, sign: u64, o: &mut Ops) -> Option<Point> {
    let x2 = sqrf(x, c.p, o);
    let rhs = addf(addf(mulf(x2, x, c.p, o), mulf(c.a, x, c.p, o), c.p, o), c.b, c.p, o);
    if rhs == 0 { return (sign == 0).then_some(Point::P(x, 0)); }
    o.leg += 1;
    if power(rhs, (c.p - 1) / 2, c.p, o) != 1 { return None; }
    o.sqrt += 1;
    let mut y = power(rhs, (c.p + 1) / 4, c.p, o);
    assert_eq!(sqrf(y, c.p, o), rhs);
    if y & 1 != sign { y = c.p - y; }
    Some(Point::P(x, y))
}
fn ec_add(c: Curve, left: Point, right: Point, o: &mut Ops) -> Point {
    match (left, right) {
        (Point::O, v) | (v, Point::O) => { o.infinity += 1; v }
        (Point::P(x, y), Point::P(u, v)) => {
            if x == u && (y + v) % c.p == 0 { o.infinity += 1; return Point::O; }
            let (num, den) = if x == u {
                o.double += 1;
                (addf(mulf(3, sqrf(x, c.p, o), c.p, o), c.a, c.p, o), mulf(2, y, c.p, o))
            } else {
                o.add += 1;
                (subf(v, y, c.p, o), subf(u, x, c.p, o))
            };
            let slope = mulf(num, inv(den, c.p, o), c.p, o);
            let xx = subf(subf(sqrf(slope, c.p, o), x, c.p, o), u, c.p, o);
            let yy = subf(mulf(slope, subf(x, xx, c.p, o), c.p, o), y, c.p, o);
            Point::P(xx, yy)
        }
    }
}
fn hex_seed(src: &str) -> [u8; 32] {
    assert_eq!(src.len(), 64);
    let mut out = [0u8; 32];
    for (i, byte) in out.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&src[2*i..2*i+2], 16).expect("seed hex");
    }
    out
}
const SHA_K: [u32; 64] = [
    0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
    0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
    0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
    0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
    0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
    0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
    0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
    0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2,
];
fn sha256(input: &[u8]) -> [u8; 32] {
    let mut h: [u32; 8] = [0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                            0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19];
    let mut msg = input.to_vec();
    let bit_len = (msg.len() as u64) * 8;
    msg.push(0x80);
    while msg.len() % 64 != 56 { msg.push(0); }
    msg.extend_from_slice(&bit_len.to_be_bytes());
    for block in msg.chunks_exact(64) {
        let mut w = [0u32; 64];
        for i in 0..16 { w[i] = u32::from_be_bytes(block[4*i..4*i+4].try_into().unwrap()); }
        for i in 16..64 {
            let s0 = w[i-15].rotate_right(7) ^ w[i-15].rotate_right(18) ^ (w[i-15] >> 3);
            let s1 = w[i-2].rotate_right(17) ^ w[i-2].rotate_right(19) ^ (w[i-2] >> 10);
            w[i] = w[i-16].wrapping_add(s0).wrapping_add(w[i-7]).wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let choose = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(choose).wrapping_add(SHA_K[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let majority = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(majority);
            v = [t1.wrapping_add(t2),v[0],v[1],v[2],v[3].wrapping_add(t1),v[4],v[5],v[6]];
        }
        for i in 0..8 { h[i] = h[i].wrapping_add(v[i]); }
    }
    let mut out = [0u8; 32];
    for i in 0..8 { out[4*i..4*i+4].copy_from_slice(&h[i].to_be_bytes()); }
    out
}
fn digest(seed: &[u8; 32], domain: &[u8], ci: usize, ti: u32, bi: u32, counter: u32, extra: &[u8]) -> [u8;32] {
    let mut bytes = Vec::with_capacity(32+domain.len()+2+4+4+4+extra.len());
    bytes.extend_from_slice(seed);
    bytes.extend_from_slice(domain);
    bytes.extend_from_slice(&(ci as u16).to_be_bytes());
    bytes.extend_from_slice(&ti.to_be_bytes());
    bytes.extend_from_slice(&bi.to_be_bytes());
    bytes.extend_from_slice(&counter.to_be_bytes());
    bytes.extend_from_slice(extra);
    sha256(&bytes)
}
fn draw_mod(raw: [u8;32], modulus: u64) -> Option<u64> {
    let word = u64::from_be_bytes(raw[..8].try_into().expect("eight bytes"));
    let limit = ((u128::from(u64::MAX)+1)/u128::from(modulus))*u128::from(modulus);
    (u128::from(word)<limit).then_some(word % modulus)
}

fn neg(c:Curve,pt:Point,o:&mut Ops)->Point {
    match pt { Point::O=>Point::O, Point::P(x,y)=>Point::P(x,subf(0,y,c.p,o)) }
}
fn mul_point(c:Curve,pt:Point,mut scalar:u64,o:&mut Ops)->Point {
    let mut acc=Point::O;
    let mut power_pt=pt;
    while scalar!=0 {
        if scalar&1!=0 {acc=ec_add(c,acc,power_pt,o);}
        scalar>>=1;
        if scalar!=0 {power_pt=ec_add(c,power_pt,power_pt,o);}
    }
    acc
}
fn base(c:Curve,ci:usize,seed:&[u8;32],o:&mut Ops)->(Point,Vec<Point>,u64) {
    let generator=(0..c.p/3).find_map(|x|point_at_x(c,x,0,o)).expect("generator");
    let mut b=Vec::with_capacity(c.n);
    let mut draws=0u64;
    for slot in 0..c.n {
        let mut found=false;
        for counter in 0..u32::MAX {
            draws+=1;
            let Some(x)=draw_mod(digest(seed,b"base-x/v1",ci,slot as u32,0,counter,&[]),c.p) else {continue};
            if x>=c.p.div_ceil(2) {continue;}
            if matches!(generator,Point::P(gx,_) if gx==x) {continue;}
            if b.iter().any(|pt|matches!(pt,Point::P(bx,_) if *bx==x)) {continue;}
            if let Some(pt)=point_at_x(c,x,0,o) {b.push(pt);found=true;break;}
        }
        assert!(found,"base stream exhausted");
    }
    (generator,b,draws)
}
fn target(c:Curve,ci:usize,ti:u32,prior:&[Point],b:&[Point],seed:&[u8;32],o:&mut Ops)->(Point,u32) {
    for counter in 0..u32::MAX {
        let Some(x)=draw_mod(digest(seed,b"target-x/v1",ci,ti,0,counter,&[]),c.p) else {continue};
        if x<c.p.div_ceil(2) {continue;}
        let sign=u64::from(digest(seed,b"target-sign/v1",ci,ti,0,counter,&[])[0]&1);
        if let Some(q)=point_at_x(c,x,sign,o) {
            if !prior.contains(&q) && !b.contains(&q) {return (q,counter+1);}
        }
    }
    panic!("target stream exhausted")
}
fn blind(c:Curve,ci:usize,ti:u32,bi:u32,seed:&[u8;32])->(u64,u32) {
    for counter in 0..u32::MAX {
        if let Some(u)=draw_mod(digest(seed,b"blind/v1",ci,ti,bi,counter,&[]),c.r) {return (u,counter+1);}
    }
    panic!("blind stream exhausted")
}
#[derive(Clone,Copy,Eq,Ord,PartialEq,PartialOrd)]
enum Rank { Distance(u64), Hash([u8;32]) }
#[derive(Clone,Copy)]
struct BeamState { mask:u64, residual:Point, rank:Rank }
#[derive(Clone,Copy)]
enum Arm { Score, Control }
#[derive(Clone,Copy)]
struct BeamInput<'a> {
    c:Curve,
    ci:usize,
    b:&'a [Point],
    neg_b:&'a [Point],
    sorted_x:&'a [(u64,usize)],
    pairs:&'a HashMap<Point, Vec<(usize,usize)>>,
    s:Point,
    control_seed:&'a [u8;32],
}
#[derive(Clone,Copy,Default)]
struct Outcome {
    hit:bool,
    mask:u64,
    children:u64,
    duplicate_masks:u64,
    integer_ops:u64,
    hashes:u64,
    pair_lookups:u64,
    pair_candidates:u64,
    overlap_rejects:u64,
    max_live_children:usize,
    ops:Ops,
}
fn nearest_score(c:Curve,residual:Point,mask:u64,sorted_x:&[(u64,usize)],integer_ops:&mut u64)->u64 {
    let Point::P(rx,_)=residual else {return c.p+1};
    let pos=sorted_x.partition_point(|&(bx,_)|{*integer_ops+=1;bx<rx});
    let len=sorted_x.len();
    let mut best=c.p+1;
    for right in [false,true] {
        let mut at=if right {pos%len} else {(pos+len-1)%len};
        for _ in 0..=6 {
            let (bx,j)=sorted_x[at];
            *integer_ops+=1;
            if mask&(1u64<<j)==0 {
                let diff=rx.abs_diff(bx);
                best=best.min(diff.min(c.p-diff));
                break;
            }
            at=if right {(at+1)%len} else {(at+len-1)%len};
        }
    }
    assert!(best<=c.p,"an unused base point must exist");
    best
}
fn control_rank(ci:usize,depth:u32,mask:u64,residual:Point,seed:&[u8;32])->[u8;32] {
    let mut extra=Vec::with_capacity(25);
    extra.extend_from_slice(&mask.to_be_bytes());
    match residual {
        Point::O=>extra.push(0),
        Point::P(x,y)=>{extra.push(1);extra.extend_from_slice(&x.to_be_bytes());extra.extend_from_slice(&y.to_be_bytes());}
    }
    digest(seed,b"control/v1",ci,depth,0,0,&extra)
}
fn sum_mask(c:Curve,b:&[Point],mask:u64,o:&mut Ops)->Point {
    let mut acc=Point::O;
    for (i,&pt) in b.iter().enumerate() {if mask&(1u64<<i)!=0 {acc=ec_add(c,acc,pt,o);}}
    acc
}
fn beam(input:BeamInput<'_>,width:usize,arm:Arm)->Outcome {
    let BeamInput{c,ci,b,neg_b,sorted_x,pairs,s,control_seed}=input;
    assert!(width>=1 && width<=b.len());
    let mut result=Outcome::default();
    let mut states=vec![BeamState{mask:0,residual:s,rank:Rank::Distance(0)}];
    for depth in 0..4u32 {
        let mut seen=HashSet::new();
        let mut next=Vec::new();
        for state in &states {
            for (j,&neg_pt) in neg_b.iter().enumerate() {
                if state.mask&(1u64<<j)!=0 {continue;}
                let child_mask=state.mask|(1u64<<j);
                if !seen.insert(child_mask) {result.duplicate_masks+=1;continue;}
                let residual=ec_add(c,state.residual,neg_pt,&mut result.ops);
                result.children+=1;
                if depth==3 {
                    result.pair_lookups+=1;
                    if let Some(completions)=pairs.get(&residual) {
                        for &(k,l) in completions {
                            result.pair_candidates+=1;
                            let pair_mask=(1u64<<k)|(1u64<<l);
                            if child_mask&pair_mask!=0 {
                                result.overlap_rejects+=1;
                                continue;
                            }
                            let full_mask=child_mask|pair_mask;
                            assert_eq!(full_mask.count_ones(),6);
                            assert_eq!(sum_mask(c,b,full_mask,&mut result.ops),s,"full-point witness");
                            result.hit=true;
                            result.mask=full_mask;
                            return result;
                        }
                    }
                } else {
                    let rank=match arm {
                        Arm::Score=>Rank::Distance(nearest_score(c,residual,child_mask,sorted_x,&mut result.integer_ops)),
                        Arm::Control=>{
                            result.hashes+=1;
                            Rank::Hash(control_rank(ci,depth+1,child_mask,residual,control_seed))
                        }
                    };
                    next.push(BeamState{mask:child_mask,residual,rank});
                }
            }
        }
        if depth<3 {
            result.max_live_children=result.max_live_children.max(next.len());
            next.sort_unstable_by(|a,b|{
                result.integer_ops+=1;
                (a.rank,a.mask).cmp(&(b.rank,b.mask))
            });
            next.truncate(width);
            assert!(!next.is_empty());
            states=next;
        }
    }
    result
}
#[derive(Clone,Copy,Default)]
struct Acc {
    hits:u64,
    children:u64,
    duplicate_masks:u64,
    integer_ops:u64,
    hashes:u64,
    pair_lookups:u64,
    pair_candidates:u64,
    overlap_rejects:u64,
    max_live_children:usize,
    ops:Ops,
}
impl Acc {
    fn add(&mut self,outcome:Outcome) {
        self.hits+=u64::from(outcome.hit);
        self.children+=outcome.children;
        self.duplicate_masks+=outcome.duplicate_masks;
        self.integer_ops+=outcome.integer_ops;
        self.hashes+=outcome.hashes;
        self.pair_lookups+=outcome.pair_lookups;
        self.pair_candidates+=outcome.pair_candidates;
        self.overlap_rejects+=outcome.overlap_rejects;
        self.max_live_children=self.max_live_children.max(outcome.max_live_children);
        self.ops=self.ops.plus(outcome.ops);
    }
}
fn run(ci:usize,c:Curve,summary:&mut impl Write,rows:&mut impl Write) {
    let base_seed=hex_seed(BASE_SEED);
    let target_seed=hex_seed(TARGET_SEED);
    let blind_seed=hex_seed(BLIND_SEED);
    let control_seed=hex_seed(CONTROL_SEED);
    let mut setup=Ops::default();
    let (g,b,base_draws)=base(c,ci,&base_seed,&mut setup);
    let neg_b=b.iter().map(|&pt|neg(c,pt,&mut setup)).collect::<Vec<_>>();
    let mut sorted_x=b.iter().enumerate().map(|(i,&pt)|{
        let Point::P(x,_)=pt else {unreachable!()}; (x,i)
    }).collect::<Vec<_>>();
    sorted_x.sort_unstable();
    let mut pairs:HashMap<Point,Vec<(usize,usize)>>=HashMap::new();
    let mut pair_collisions=0u64;
    for i in 0..c.n {
        for j in i+1..c.n {
            let sum=ec_add(c,b[i],b[j],&mut setup);
            let bucket=pairs.entry(sum).or_default();
            if !bucket.is_empty() {pair_collisions+=1;}
            bucket.push((i,j));
        }
    }
    let pair_entries=c.n*(c.n-1)/2;
    let pair_logical_words=2*pairs.len()+2*pair_entries;
    let mut prior=Vec::new();
    let mut target_ops=Ops::default();
    let mut source_ops=Ops::default();
    let mut target_draws=0u64;
    let mut blind_draws=0u64;
    let mut stats=[Acc::default();4];
    for ti in 0..32u32 {
        let (q,q_draws)=target(c,ci,ti,&prior,&b,&target_seed,&mut target_ops);
        target_draws+=u64::from(q_draws);
        prior.push(q);
        for bi in 0..128u32 {
            let (u,u_draws)=blind(c,ci,ti,bi,&blind_seed);
            blind_draws+=u64::from(u_draws);
            let mut source_trial_ops=Ops::default();
            let s=ec_add(c,q,mul_point(c,g,u,&mut source_trial_ops),&mut source_trial_ops);
            source_ops=source_ops.plus(source_trial_ops);
            let input=BeamInput{c,ci,b:&b,neg_b:&neg_b,sorted_x:&sorted_x,pairs:&pairs,s,control_seed:&control_seed};
            let outcomes=[
                beam(input,1,Arm::Score),beam(input,1,Arm::Control),
                beam(input,c.n,Arm::Score),beam(input,c.n,Arm::Control),
            ];
            if bi==0 {
                for &(width,idx) in &[(1usize,0usize),(c.n,2usize)] {
                    let repeat=beam(input,width,Arm::Score);
                    assert_eq!((repeat.hit,repeat.mask,repeat.children,repeat.ops.total()),
                               (outcomes[idx].hit,outcomes[idx].mask,outcomes[idx].children,outcomes[idx].ops.total()),"score A/A");
                }
            }
            for (stat,outcome) in stats.iter_mut().zip(outcomes) {stat.add(outcome);}
            let Point::P(qx,qy)=q else {unreachable!()};
            let (sx,sy)=match s {Point::O=>(c.p,c.p),Point::P(x,y)=>(x,y)};
            let mut cells=vec![ci.to_string(),ti.to_string(),bi.to_string(),qx.to_string(),qy.to_string(),u.to_string(),sx.to_string(),sy.to_string(),q_draws.to_string(),u_draws.to_string(),source_trial_ops.m.to_string(),source_trial_ops.s.to_string(),source_trial_ops.a.to_string(),source_trial_ops.i.to_string()];
            for out in outcomes {
                cells.extend([u8::from(out.hit).to_string(),out.mask.to_string(),out.children.to_string(),out.duplicate_masks.to_string(),out.ops.m.to_string(),out.ops.s.to_string(),out.ops.a.to_string(),out.ops.i.to_string(),out.integer_ops.to_string(),out.hashes.to_string(),out.pair_lookups.to_string(),out.pair_candidates.to_string(),out.overlap_rejects.to_string()]);
            }
            writeln!(rows,"{}",cells.join(",")).unwrap();
        }
    }
    for (arm_index,stat) in stats.iter().enumerate() {
        let width=if arm_index<2 {1} else {c.n};
        let arm=if arm_index%2==0 {"score"} else {"control"};
        let cold=if stat.hits==0 {"null".to_string()} else {
            (setup.total() as f64+target_ops.total() as f64+c.n as f64*(source_ops.total()+stat.ops.total()) as f64/stat.hits as f64).to_string()
        };
        let cells=vec![
            ci.to_string(),c.p.to_string(),c.r.to_string(),c.n.to_string(),width.to_string(),arm.to_string(),
            stat.hits.to_string(),stat.children.to_string(),stat.duplicate_masks.to_string(),
            stat.integer_ops.to_string(),stat.hashes.to_string(),stat.pair_lookups.to_string(),stat.pair_candidates.to_string(),stat.overlap_rejects.to_string(),stat.max_live_children.to_string(),
            pair_entries.to_string(),pairs.len().to_string(),pair_collisions.to_string(),pair_logical_words.to_string(),
            base_draws.to_string(),target_draws.to_string(),blind_draws.to_string(),
            setup.m.to_string(),setup.s.to_string(),setup.a.to_string(),setup.i.to_string(),
            target_ops.total().to_string(),source_ops.total().to_string(),
            stat.ops.m.to_string(),stat.ops.s.to_string(),stat.ops.a.to_string(),stat.ops.i.to_string(),cold,
        ];
        writeln!(summary,"{}",cells.join(",")).unwrap();
    }
    println!("r={} n={} hits w1={}/{} wN={}/{}",c.r,c.n,stats[0].hits,stats[1].hits,stats[2].hits,stats[3].hits);
}
fn main() {
    let args:Vec<String>=std::env::args().collect();
    assert_eq!(args.len(),3,"usage: prime_m6_partial_beam SUMMARY.csv ROWS.csv");
    let mut summary=BufWriter::new(File::create(&args[1]).expect("summary file"));
    let mut rows=BufWriter::new(File::create(&args[2]).expect("rows file"));
    writeln!(summary,"ci,p,r,n,width,arm,hits,children,duplicate_masks,integer_ops,hashes,pair_lookups,pair_candidates,overlap_rejects,max_live_children,pair_entries,pair_keys,pair_collisions,pair_logical_words,base_draws,target_draws,blind_draws,setup_m,setup_s,setup_a,setup_i,target_msa,source_msa,walk_m,walk_s,walk_a,walk_i,optimistic_cold_msa").unwrap();
    let mut header=String::from("ci,ti,bi,qx,qy,u,sx,sy,q_draws,u_draws,source_m,source_s,source_a,source_i");
    for arm in ["score1","control1","scoreN","controlN"] {
        for field in ["hit","mask","children","duplicates","m","s","a","i","integer","hashes","pair_lookups","pair_candidates","overlap_rejects"] {
            header.push_str(&format!(",{arm}_{field}"));
        }
    }
    writeln!(rows,"{header}").unwrap();
    for (ci,c) in PANEL.iter().copied().enumerate() {run(ci,c,&mut summary,&mut rows);}
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sha_vector() {
        let h=sha256(b"abc");
        let s:String=h.iter().map(|x|format!("{x:02x}")).collect();
        assert_eq!(s,"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    }
    #[test]
    fn planted_beam_and_distinct_mask() {
        let c=PANEL[0];let mut o=Ops::default();
        let (_,all,_)=base(c,0,&hex_seed(BASE_SEED),&mut o);
        let b=all[..6].to_vec();
        let neg_b=b.iter().map(|&pt|neg(c,pt,&mut o)).collect::<Vec<_>>();
        let mut pairs:HashMap<Point,Vec<(usize,usize)>>=HashMap::new();
        for i in 0..b.len() {for j in i+1..b.len() {pairs.entry(ec_add(c,b[i],b[j],&mut o)).or_default().push((i,j));}}
        let mut sorted_x=b.iter().enumerate().map(|(i,&pt)|{let Point::P(x,_)=pt else {unreachable!()};(x,i)}).collect::<Vec<_>>();
        sorted_x.sort_unstable();
        let s=sum_mask(c,&b,63,&mut o);
        let seed=hex_seed(CONTROL_SEED);
        let input=BeamInput{c,ci:0,b:&b,neg_b:&neg_b,sorted_x:&sorted_x,pairs:&pairs,s,control_seed:&seed};
        let out=beam(input,b.len(),Arm::Score);
        assert!(out.hit);
        assert_eq!(out.mask.count_ones(),6);
    }
    #[test]
    fn exceptional_group_law() {
        let c=Curve{p:4099,a:1,b:4097,r:0,n:0};let mut o=Ops::default();
        let t=point_at_x(c,1,0,&mut o).expect("2-torsion");
        assert_eq!(point_at_x(c,1,1,&mut o),None);
        assert_eq!(ec_add(c,t,t,&mut o),Point::O);
        assert_eq!(ec_add(c,Point::O,t,&mut o),t);
    }
}
