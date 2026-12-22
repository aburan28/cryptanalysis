//! Target-coordinate Cauchy first-pin screen on ordinary prime-field toys.
#![forbid(unsafe_code)]

use std::collections::HashMap;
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
const TARGET_SEED: &str = "c0a6c4e39dba5d285b564af4518408a8a319a65b172cb4e66a1434c7ec84162a";
const CONTROL_SEED: &str = "54e51e122ec84706b40f1418091d6e1ca68ae26658d42292850304e859773a40";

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
fn digest(seed: &[u8; 32], domain: &[u8], ci: usize, ti: u32, counter: u32, extra: &[u8]) -> [u8;32] {
    let mut bytes = Vec::with_capacity(32+domain.len()+2+4+4+extra.len());
    bytes.extend_from_slice(seed);
    bytes.extend_from_slice(domain);
    bytes.extend_from_slice(&(ci as u16).to_be_bytes());
    bytes.extend_from_slice(&ti.to_be_bytes());
    bytes.extend_from_slice(&counter.to_be_bytes());
    bytes.extend_from_slice(extra);
    sha256(&bytes)
}
fn mod_digest(raw: &[u8;32], p: u64) -> u64 {
    raw.iter().fold(0u64, |z, &byte| (z*256+u64::from(byte)) % p)
}
fn below_rejection_limit(raw: &[u8;32], p: u64) -> bool {
    let rem = (0..256).fold(1u64, |z,_| (2*z) % p);
    if rem == 0 { return true; }
    let mut limit = [255u8;32];
    limit[24..].copy_from_slice(&(!(rem-1)).to_be_bytes());
    raw < &limit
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
fn target(c: Curve, ci: usize, ti: u32, seed: &[u8;32], base: &[Point], o: &mut Ops) -> (Point,u32) {
    for counter in 0..u32::MAX {
        let raw = digest(seed,b"target-x-v1",ci,ti,counter,&[]);
        if !below_rejection_limit(&raw,c.p) { continue; }
        let x = mod_digest(&raw,c.p);
        let sign = u64::from(digest(seed,b"target-sign-v1",ci,ti,counter,&[])[0]&1);
        if let Some(pt) = point_at_x(c,x,sign,o) {
            if !base.contains(&pt) { return (pt,counter+1); }
        }
    }
    panic!("target scan exhausted")
}
struct Support<'a> {
    curve: Curve,
    base: &'a [Point],
    out: &'a mut HashMap<Point,u64>,
    ops: &'a mut Ops,
}
impl Support<'_> {
    fn visit(&mut self, start: usize, depth: usize, sum: Point, mask: u64) {
        if depth == 6 { *self.out.entry(sum).or_insert(0) |= mask; return; }
        for i in start..=self.base.len()-(6-depth) {
            let next = ec_add(self.curve,sum,self.base[i],self.ops);
            self.visit(i+1,depth+1,next,mask|(1u64<<i));
        }
    }
}
fn kernel(c: Curve, base: &[Point], o: &mut Ops) -> (Vec<Vec<u64>>,usize) {
    let n = base.len();
    let mut out = vec![vec![0u64;n];n];
    let mut checks = 0;
    for i in 0..n {
        let Point::P(xi,yi) = base[i] else { unreachable!() };
        for j in i+1..n {
            let Point::P(xj,yj) = base[j] else { unreachable!() };
            assert_ne!(xi,xj);
            let Point::P(xsum,_) = ec_add(c,base[i],base[j],o) else { panic!("inverse pair") };
            out[i][j] = xsum;
            out[j][i] = xsum;
            let p = c.p as i128;
            let lhs = ((xj as i128-xi as i128).pow(2)*xsum as i128).rem_euclid(p);
            let rhs = ((xi*xi*xj+xi*xj*xj+c.a*(xi+xj)+2*c.b) as i128-2*(yi*yj) as i128).rem_euclid(p);
            assert_eq!(lhs,rhs);
            checks += 1;
        }
    }
    (out,checks)
}
fn score(c: Curve, base: &[Point], k: &[Vec<u64>], q: Point, o: &mut Ops) -> usize {
    let Point::P(qx,_) = q else { unreachable!() };
    let mut weight = Vec::new();
    for &pt in base {
        let Point::P(x,_) = pt else { unreachable!() };
        let den = subf(x,qx,c.p,o);
        if den == 0 { o.pole += 1; weight.push(0); }
        else { weight.push(inv(den,c.p,o)); }
    }
    (0..base.len()).map(|i| {
        let mut value = 0;
        for (j,&w) in weight.iter().enumerate() {
            if i != j { value = addf(value,mulf(k[i][j],w,c.p,o),c.p,o); }
        }
        (value.min(c.p-value),i)
    }).min().unwrap().1
}
fn control(ci: usize, q: Point, n: usize, seed: &[u8;32]) -> usize {
    let Point::P(qx,qy) = q else { unreachable!() };
    let mut extra = Vec::new();
    extra.extend_from_slice(&qx.to_be_bytes());
    extra.extend_from_slice(&qy.to_be_bytes());
    (0..n).min_by_key(|&i| (digest(seed,b"control-rank-v1",ci,0,i as u32,&extra),i)).unwrap()
}
fn binom(n: u64, k: u64) -> u64 { (0..k).fold(1u64,|v,i| v*(n-i)/(i+1)) }
fn point_order(c: Curve) -> u64 {
    let mut count = 1;
    let mut o = Ops::default();
    for x in 0..c.p {
        let rhs = (x*x%c.p*x+c.a*x+c.b)%c.p;
        if rhs == 0 { count += 1; }
        else if power(rhs,(c.p-1)/2,c.p,&mut o) == 1 { count += 2; }
    }
    count
}
fn run(ci: usize, c: Curve, out: &mut impl Write, targets: &mut impl Write) {
    assert_eq!(point_order(c),c.r);
    let trace = c.p as i64 + 1 - c.r as i64;
    assert_ne!(trace % c.p as i64,0);
    let mut setup = Ops::default();
    let (base,scanned) = base(c,&mut setup);
    let (k,checks) = kernel(c,&base,&mut setup);
    let mut labels = HashMap::new();
    let mut label_ops = Ops::default();
    Support { curve:c, base:&base, out:&mut labels, ops:&mut label_ops }
        .visit(0,0,Point::O,0);
    let target_seed = hex_seed(TARGET_SEED);
    let control_seed = hex_seed(CONTROL_SEED);
    let mut any_hits = 0;
    let mut selected_hits = 0;
    let mut control_hits = 0;
    let mut trial_ops = Ops::default();
    for ti in 0..256 {
        let mut ops = Ops::default();
        let (q,tries) = target(c,ci,ti,&target_seed,&base,&mut ops);
        let chosen = score(c,&base,&k,q,&mut ops);
        let other = control(ci,q,c.n,&control_seed);
        let mask = *labels.get(&q).unwrap_or(&0);
        any_hits += usize::from(mask != 0);
        selected_hits += usize::from(mask & (1<<chosen) != 0);
        control_hits += usize::from(mask & (1<<other) != 0);
        let Point::P(qx,qy) = q else { unreachable!() };
        writeln!(targets,"{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                 c.r,ti,qx,qy,tries,mask,chosen,other,ops.m,ops.s,ops.a,
                 ops.i,ops.leg,ops.sqrt,ops.pole).unwrap();
        trial_ops = trial_ops.plus(ops);
    }
    let mean_trial = trial_ops.total() as f64 / 256.0;
    let p_sel = selected_hits as f64 / 256.0;
    let triples = binom((c.n-1) as u64,3);
    let floor = if selected_hits == 0 { f64::INFINITY }
        else { setup.total() as f64 + c.n as f64 * (mean_trial+triples as f64*(1.0-p_sel))/p_sel };
    let words = binom(c.n as u64,6);
    writeln!(out,"{{\"p\":{},\"a\":{},\"b\":{},\"r\":{},\"n\":{},\"base_scanned\":{},\"identity_checks\":{},\"six_words\":{},\"six_support_size\":{},\"any_hits\":{},\"selected_hits\":{},\"control_hits\":{},\"setup_msa\":{},\"setup_inv\":{},\"setup_leg\":{},\"setup_sqrt\":{},\"trial_msa\":{},\"trial_inv\":{},\"trial_leg\":{},\"trial_sqrt\":{},\"poles\":{},\"mean_trial_msa\":{},\"failed_trial_triple_probes\":{},\"optimistic_cold_floor\":{},\"label_work_msa\":{}}}",
             c.p,c.a,c.b,c.r,c.n,scanned,checks,words,labels.len(),any_hits,
             selected_hits,control_hits,setup.total(),setup.i,setup.leg,setup.sqrt,
             trial_ops.total(),trial_ops.i,trial_ops.leg,trial_ops.sqrt,trial_ops.pole,
             mean_trial,triples,floor,label_ops.total()).unwrap();
    println!("{} {} {} {} {} {:.0}",c.r,c.n,any_hits,selected_hits,control_hits,floor);
}
fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(),3,"usage: prime_m6_cauchy_selector RESULTS.jsonl TARGETS.csv");
    let mut out = BufWriter::new(File::create(&args[1]).unwrap());
    let mut targets = BufWriter::new(File::create(&args[2]).unwrap());
    writeln!(targets,"r,i,qx,qy,tries,mask,chosen,control,m,s,a,inv,leg,sqrt,pole").unwrap();
    for (ci,c) in PANEL.iter().copied().enumerate() { run(ci,c,&mut out,&mut targets); }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sha256_known_vector() {
        let h = sha256(b"abc");
        let actual: String = h.iter().map(|x| format!("{x:02x}")).collect();
        assert_eq!(actual,"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    }
    #[test]
    fn group_exceptional_branches() {
        let c = Curve { p: 4099,a:1,b:4097,r:0,n:0 };
        let mut o = Ops::default();
        assert_eq!(point_at_x(c,1,0,&mut o),Some(Point::P(1,0)));
        assert_eq!(point_at_x(c,1,1,&mut o),None);
        assert_eq!(ec_add(c,Point::P(1,0),Point::P(1,0),&mut o),Point::O);
        assert_eq!(ec_add(c,Point::O,Point::P(1,0),&mut o),Point::P(1,0));
    }
}
