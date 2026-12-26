//! Target-coordinate local six-sum replacement screen on ordinary prime-field toys.
#![forbid(unsafe_code)]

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
const TARGET_SEED: &str = "09ce9b7626daef6bc46b0d918fca9b3bebaffa38b2435f68088087ae0c8aabe5";
const BLIND_SEED: &str = "d3e5a97ff012bb607893af9793afd4896ce1577bf474137fdf00ac4c7fcdf32a";
const CONTROL_SEED: &str = "89f6a6c1e22083d0f821f7fb385fb8074f60f7746439d8b11cf42b4770a67f35";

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
fn base(c: Curve, o: &mut Ops) -> (Vec<Point>, u64) {
    let mut all = Vec::new();
    let mut scanned = 0;
    for x in 0..c.p/3 {
        scanned += 1;
        if let Some(pt) = point_at_x(c,x,0,o) { all.push(pt); }
        if all.len() == c.n+1 { return (all[1..].to_vec(),scanned); }
    }
    panic!("base scan exhausted")
}

fn neg(c: Curve, point: Point, o: &mut Ops) -> Point {
    match point {
        Point::O => Point::O,
        Point::P(x,y) => Point::P(x,subf(0,y,c.p,o)),
    }
}
fn mul_point(c: Curve, point: Point, mut scalar: u64, o: &mut Ops) -> Point {
    let mut acc = Point::O;
    let mut power_point = point;
    while scalar != 0 {
        if scalar & 1 != 0 { acc = ec_add(c,acc,power_point,o); }
        scalar >>= 1;
        if scalar != 0 { power_point = ec_add(c,power_point,power_point,o); }
    }
    acc
}
fn target(c: Curve, ci: usize, ti: u32, base_points: &[Point], previous: &[Point], seed: &[u8;32], o: &mut Ops) -> (Point,u32) {
    for counter in 0..u32::MAX {
        let Some(x) = draw_mod(digest(seed,b"target-x/v1",ci,ti,0,counter,&[]),c.p) else { continue };
        if x < c.p.div_ceil(2) { continue; }
        let sign = u64::from(digest(seed,b"target-sign/v1",ci,ti,0,counter,&[])[0]&1);
        if let Some(q) = point_at_x(c,x,sign,o) {
            if !previous.contains(&q) && !base_points.contains(&q) {
                return (q,counter+1);
            }
        }
    }
    panic!("target stream exhausted")
}
fn blind(c: Curve, ci: usize, ti: u32, bi: u32, seed: &[u8;32]) -> (u64,u32) {
    for counter in 0..u32::MAX {
        if let Some(v) = draw_mod(digest(seed,b"blind/v1",ci,ti,bi,counter,&[]),c.r) {
            return (v,counter+1);
        }
    }
    panic!("blind stream exhausted")
}
fn selected_mask(indices: [usize;6]) -> u64 {
    indices.iter().fold(0u64,|mask,&i|mask|(1u64<<i))
}
fn sum_set(c: Curve, b: &[Point], indices: [usize;6], o: &mut Ops) -> Point {
    indices.iter().fold(Point::O,|acc,&i|ec_add(c,acc,b[i],o))
}
fn binom(n: u64,k: u64) -> u64 {
    (0..k).fold(1u64,|v,i|v*(n-i)/(i+1))
}
fn radius_three(n: usize) -> u64 {
    (0..=3).map(|k|binom(6,k)*binom((n-6) as u64,k)).sum()
}
#[derive(Clone,Copy)]
enum Mode { Score, Control }
#[derive(Clone,Copy)]
struct WalkInput<'a> {
    c: Curve,
    ci: usize,
    b: &'a [Point],
    neg_b: &'a [Point],
    start: Point,
    s: Point,
    control_seed: &'a [u8;32],
}
struct Walk {
    hit: bool,
    mask: u64,
    evals: u32,
    hashes: u32,
    ops: Ops,
}
fn cyclic_distance(c: Curve, left: Point, right: Point, o: &mut Ops) -> u64 {
    match (left,right) {
        (Point::P(x,_),Point::P(y,_)) => {
            let delta = subf(x,y,c.p,o);
            delta.min(c.p-delta)
        }
        _ => c.p,
    }
}
fn control_digest(ci: usize, s: Point, depth: u32, removed: usize, added: usize, seed: &[u8;32]) -> [u8;32] {
    let mut extra = Vec::with_capacity(17);
    match s {
        Point::O => extra.push(0),
        Point::P(x,y) => { extra.push(1); extra.extend_from_slice(&x.to_be_bytes()); extra.extend_from_slice(&y.to_be_bytes()); }
    }
    digest(seed,b"control/v1",ci,depth,removed as u32,added as u32,&extra)
}
fn walk(input: WalkInput<'_>, mode: Mode) -> Walk {
    let WalkInput { c,ci,b,neg_b,start,s,control_seed } = input;
    let mut o = Ops::default();
    let mut indices = [0,1,2,3,4,5];
    let mut current = start;
    let mut evals = 0;
    let mut hashes = 0;
    if current == s { return Walk { hit:true, mask:selected_mask(indices), evals, hashes, ops:o }; }
    for depth in 0..3u32 {
        let mut best_score: Option<(u64,[usize;6],Point)> = None;
        let mut best_hash: Option<([u8;32],[usize;6],Point)> = None;
        for slot in 0..6 {
            let residual = ec_add(c,current,neg_b[indices[slot]],&mut o);
            for added in 0..b.len() {
                if indices.contains(&added) { continue; }
                let candidate = ec_add(c,residual,b[added],&mut o);
                evals += 1;
                let mut next = indices;
                next[slot] = added;
                next.sort_unstable();
                if candidate == s {
                    assert_eq!(sum_set(c,b,next,&mut o),s,"full-point witness verification");
                    return Walk { hit:true, mask:selected_mask(next), evals, hashes, ops:o };
                }
                match mode {
                    Mode::Score => {
                        let score = cyclic_distance(c,candidate,s,&mut o);
                        if best_score.as_ref().is_none_or(|(old,tuple,_)| (score,next)<(*old,*tuple)) {
                            best_score = Some((score,next,candidate));
                        }
                    }
                    Mode::Control => {
                        let hash = control_digest(ci,s,depth,indices[slot],added,control_seed);
                        hashes += 1;
                        if best_hash.as_ref().is_none_or(|(old,tuple,_)| (hash,next)<(*old,*tuple)) {
                            best_hash = Some((hash,next,candidate));
                        }
                    }
                }
            }
        }
        (indices,current) = match mode {
            Mode::Score => { let (_,tuple,point) = best_score.expect("nonempty neighborhood"); (tuple,point) }
            Mode::Control => { let (_,tuple,point) = best_hash.expect("nonempty neighborhood"); (tuple,point) }
        };
    }
    Walk { hit:false, mask:selected_mask(indices), evals, hashes, ops:o }
}
fn run(ci: usize, c: Curve, summary: &mut impl Write, rows: &mut impl Write) {
    let mut setup = Ops::default();
    let (b,base_scanned) = base(c,&mut setup);
    assert_eq!(b.len(),c.n);
    let mut neg_b = Vec::with_capacity(c.n);
    for &point in &b { neg_b.push(neg(c,point,&mut setup)); }
    let start = sum_set(c,&b,[0,1,2,3,4,5],&mut setup);
    let generator = {
        let mut ops = Ops::default();
        let mut all = Vec::new();
        for x in 0..c.p/3 {
            if let Some(point) = point_at_x(c,x,0,&mut ops) { all.push(point); break; }
        }
        all[0]
    };
    let target_seed = hex_seed(TARGET_SEED);
    let blind_seed = hex_seed(BLIND_SEED);
    let control_seed = hex_seed(CONTROL_SEED);
    let mut selected_q = Vec::with_capacity(32);
    let mut target_ops = Ops::default();
    let mut source_ops = Ops::default();
    let mut score_ops = Ops::default();
    let mut control_ops = Ops::default();
    let mut score_hits = 0u64;
    let mut control_hits = 0u64;
    let mut score_evals = 0u64;
    let mut control_evals = 0u64;
    let mut control_hashes = 0u64;
    let mut target_draws = 0u64;
    let mut blind_draws = 0u64;
    for ti in 0..32u32 {
        let (q,tries) = target(c,ci,ti,&b,&selected_q,&target_seed,&mut target_ops);
        target_draws += u64::from(tries);
        selected_q.push(q);
        for bi in 0..32u32 {
            let (u,draws) = blind(c,ci,ti,bi,&blind_seed);
            blind_draws += u64::from(draws);
            let mut so = Ops::default();
            let s = ec_add(c,q,mul_point(c,generator,u,&mut so),&mut so);
            source_ops = source_ops.plus(so);
            let input = WalkInput { c,ci,b:&b,neg_b:&neg_b,start,s,control_seed:&control_seed };
            let score = walk(input,Mode::Score);
            let control = walk(input,Mode::Control);
            let repeat = walk(input,Mode::Score);
            assert_eq!((score.hit,score.mask,score.evals,score.ops.total()),
                       (repeat.hit,repeat.mask,repeat.evals,repeat.ops.total()),"score A/A replay");
            score_hits += u64::from(score.hit);
            control_hits += u64::from(control.hit);
            score_evals += u64::from(score.evals);
            control_evals += u64::from(control.evals);
            control_hashes += u64::from(control.hashes);
            score_ops = score_ops.plus(score.ops);
            control_ops = control_ops.plus(control.ops);
            let Point::P(qx,qy) = q else { unreachable!() };
            let (sx,sy) = match s { Point::O => (c.p,c.p), Point::P(x,y) => (x,y) };
            writeln!(rows,"{ci},{ti},{bi},{qx},{qy},{u},{sx},{sy},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                u8::from(score.hit),u8::from(control.hit),score.mask,control.mask,score.evals,control.evals,
                so.m,so.s,so.a,so.i,score.ops.m,score.ops.s,score.ops.a,score.ops.i,
                control.ops.m,control.ops.s,control.ops.a,control.ops.i,score.hashes,control.hashes,tries,draws).unwrap();
        }
    }
    let count = 1024.0;
    let p_score = score_hits as f64 / count;
    let p_control = control_hits as f64 / count;
    let floor = |hits:u64,walk_cost:u64| -> Option<f64> {
        (hits != 0).then_some(setup.total() as f64 + c.n as f64 * (source_ops.total()+walk_cost) as f64 / hits as f64)
    };
    writeln!(summary,"{{\"ci\":{ci},\"p\":{},\"r\":{},\"n\":{},\"base_scanned\":{base_scanned},\"target_draws\":{target_draws},\"blind_draws\":{blind_draws},\"radius3_words\":{},\"radius3_p_upper\":{},\"score_hits\":{score_hits},\"control_hits\":{control_hits},\"score_evals\":{score_evals},\"control_evals\":{control_evals},\"score_hashes\":{},\"control_hashes\":{control_hashes},\"setup_msa\":{},\"target_msa\":{},\"source_msa\":{},\"score_msa\":{},\"control_msa\":{},\"setup_inv\":{},\"target_inv\":{},\"source_inv\":{},\"score_inv\":{},\"control_inv\":{},\"target_leg\":{},\"target_sqrt\":{},\"score_p_rel\":{p_score},\"control_p_rel\":{p_control},\"score_cold_floor\":{},\"control_cold_floor\":{}}}",
        c.p,c.r,c.n,radius_three(c.n),radius_three(c.n) as f64/c.r as f64,
        0,setup.total(),target_ops.total(),source_ops.total(),score_ops.total(),control_ops.total(),
        setup.i,target_ops.i,source_ops.i,score_ops.i,control_ops.i,target_ops.leg,target_ops.sqrt,
        floor(score_hits,score_ops.total()).map_or("null".to_string(),|v|v.to_string()),
        floor(control_hits,control_ops.total()).map_or("null".to_string(),|v|v.to_string())).unwrap();
    println!("r={} n={} hits={}/{} evals={}/{}",c.r,c.n,score_hits,control_hits,score_evals,control_evals);
}
fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(),3,"usage: prime_m6_local_swap SUMMARY.jsonl ROWS.csv");
    let mut summary = BufWriter::new(File::create(&args[1]).expect("summary output"));
    let mut rows = BufWriter::new(File::create(&args[2]).expect("rows output"));
    writeln!(rows,"ci,ti,bi,qx,qy,u,sx,sy,score_hit,control_hit,score_mask,control_mask,score_evals,control_evals,source_m,source_s,source_a,source_i,score_m,score_s,score_a,score_i,control_m,control_s,control_a,control_i,score_hashes,control_hashes,target_draws,blind_draws").unwrap();
    for (ci,c) in PANEL.iter().copied().enumerate() { run(ci,c,&mut summary,&mut rows); }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sha_known_vector() {
        let h = sha256(b"abc");
        let actual: String = h.iter().map(|x| format!("{x:02x}")).collect();
        assert_eq!(actual,"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    }
    #[test]
    fn radius_and_planted() {
        assert_eq!(radius_three(11),381);
        let c=PANEL[0];
        let mut o=Ops::default();
        let (b,_)=base(c,&mut o);
        let neg_b=b.iter().map(|&pt|neg(c,pt,&mut o)).collect::<Vec<_>>();
        let s=sum_set(c,&b,[0,1,2,3,4,5],&mut o);
        let seed=hex_seed(CONTROL_SEED);
        let a=walk(WalkInput{c,ci:0,b:&b,neg_b:&neg_b,start:s,s,control_seed:&seed},Mode::Score);
        assert!(a.hit);
        assert_eq!(a.mask,63);
    }
    #[test]
    fn exceptional_branches() {
        let c=Curve {p:4099,a:1,b:4097,r:0,n:0};
        let mut o=Ops::default();
        let t=point_at_x(c,1,0,&mut o).expect("2-torsion");
        assert_eq!(t,Point::P(1,0));
        assert_eq!(point_at_x(c,1,1,&mut o),None);
        assert_eq!(ec_add(c,t,t,&mut o),Point::O);
        assert_eq!(ec_add(c,Point::O,t,&mut o),t);
        let p=point_at_x(c,2,0,&mut o).unwrap_or(t);
        assert_eq!(ec_add(c,p,neg(c,p,&mut o),&mut o),Point::O);
    }
}
