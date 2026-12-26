//! Independent Euclidean-inversion replay of the local-swap transcript.
#![forbid(unsafe_code)]
use std::collections::HashSet;
use std::fs::{read_to_string,File};
use std::io::Write;

#[derive(Clone,Copy,Debug,Eq,Hash,PartialEq)]
enum Pt { O, P(i64,i64) }
#[derive(Clone,Copy)]
struct Case { p:i64,a:i64,b:i64,r:i64,n:usize }
const CASES:[Case;4]=[
    Case{p:4099,a:3368,b:1303,r:4073,n:11},
    Case{p:65519,a:35217,b:65113,r:65831,n:17},
    Case{p:131071,a:35095,b:108302,r:131009,n:19},
    Case{p:524287,a:45093,b:323012,r:524497,n:24},
];
fn red(x:i64,p:i64)->i64 { x.rem_euclid(p) }
fn powmod(mut x:i64,mut e:i64,p:i64)->i64 {
    let mut z=1;
    while e>0 { if e&1!=0 {z=red(z*x,p)} e>>=1; x=red(x*x,p); }
    z
}
fn inverse(x:i64,p:i64)->i64 {
    let (mut a,mut b)=(red(x,p),p);
    let (mut u,mut v)=(1,0);
    while b!=0 { let q=a/b; (a,b)=(b,a-q*b); (u,v)=(v,u-q*v); }
    assert_eq!(a,1);
    red(u,p)
}
fn plus(c:Case,left:Pt,right:Pt)->Pt {
    match (left,right) {
        (Pt::O,z)|(z,Pt::O)=>z,
        (Pt::P(x,y),Pt::P(u,v))=>{
            if x==u && red(y+v,c.p)==0 {return Pt::O}
            let slope=if x==u {
                red((3*x*x+c.a)*inverse(2*y,c.p),c.p)
            } else {red((v-y)*inverse(u-x,c.p),c.p)};
            let xx=red(slope*slope-x-u,c.p);
            Pt::P(xx,red(slope*(x-xx)-y,c.p))
        }
    }
}
fn order(c:Case)->i64 {
    let mut total=1;
    for x in 0..c.p {
        let rhs=red(x*x*x+c.a*x+c.b,c.p);
        if rhs==0 {total+=1}
        else if powmod(rhs,(c.p-1)/2,c.p)==1 {total+=2}
    }
    total
}
fn base(c:Case)->(Vec<Pt>,i64) {
    let mut found=Vec::new();
    for x in 0..c.p/3 {
        let rhs=red(x*x*x+c.a*x+c.b,c.p);
        let y=if rhs==0 {Some(0)}
              else if powmod(rhs,(c.p-1)/2,c.p)==1 {
                  let z=powmod(rhs,(c.p+1)/4,c.p);
                  Some(if z&1==0 {z} else {c.p-z})
              } else {None};
        if let Some(y)=y { found.push(Pt::P(x,y)); }
        if found.len()==c.n+1 {return (found[1..].to_vec(),x+1)}
    }
    panic!("base scan exhausted")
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

const TARGET_SEED: &str = "09ce9b7626daef6bc46b0d918fca9b3bebaffa38b2435f68088087ae0c8aabe5";
const BLIND_SEED: &str = "d3e5a97ff012bb607893af9793afd4896ce1577bf474137fdf00ac4c7fcdf32a";
const CONTROL_SEED: &str = "89f6a6c1e22083d0f821f7fb385fb8074f60f7746439d8b11cf42b4770a67f35";
fn at_x(c:Case,x:i64,sign:i64)->Option<Pt> {
    let rhs=red(x*x*x+c.a*x+c.b,c.p);
    if rhs==0 {return (sign==0).then_some(Pt::P(x,0))}
    if powmod(rhs,(c.p-1)/2,c.p)!=1 {return None}
    let y=powmod(rhs,(c.p+1)/4,c.p);
    assert_eq!(red(y*y,c.p),rhs);
    Some(Pt::P(x,if y&1==sign {y} else {c.p-y}))
}
fn generator(c:Case)->Pt {
    (0..c.p/3).find_map(|x|at_x(c,x,0)).expect("generator")
}
fn scalar(c:Case,pt:Pt,mut k:i64)->Pt {
    let mut out=Pt::O;
    let mut power=pt;
    while k>0 {
        if k&1!=0 {out=plus(c,out,power)}
        k>>=1;
        if k>0 {power=plus(c,power,power)}
    }
    out
}
fn expected_q(c:Case,ci:usize,ti:u32,prior:&[Pt],base_points:&[Pt],seed:&[u8;32])->(Pt,i64) {
    for counter in 0..u32::MAX {
        let Some(x)=draw_mod(digest(seed,b"target-x/v1",ci,ti,0,counter,&[]),c.p as u64) else {continue};
        if x < ((c.p+1)/2) as u64 {continue}
        let sign=i64::from(digest(seed,b"target-sign/v1",ci,ti,0,counter,&[])[0]&1);
        if let Some(q)=at_x(c,x as i64,sign) {
            if !prior.contains(&q) && !base_points.contains(&q) {return (q,i64::from(counter+1))}
        }
    }
    panic!("target generation exhausted")
}
fn expected_u(c:Case,ci:usize,ti:u32,bi:u32,seed:&[u8;32])->(i64,i64) {
    for counter in 0..u32::MAX {
        if let Some(u)=draw_mod(digest(seed,b"blind/v1",ci,ti,bi,counter,&[]),c.r as u64) {
            return (u as i64,i64::from(counter+1))
        }
    }
    panic!("blind generation exhausted")
}
fn mask(tuple:[usize;6])->i64 {tuple.iter().fold(0i64,|v,&i|v|(1i64<<i))}
fn sum_tuple(c:Case,b:&[Pt],tuple:[usize;6])->Pt {
    tuple.iter().fold(Pt::O,|v,&i|plus(c,v,b[i]))
}
fn dist(c:Case,pt:Pt,s:Pt)->i64 {
    match (pt,s) {
        (Pt::P(x,_),Pt::P(y,_))=>{let d=red(x-y,c.p);d.min(c.p-d)},
        _=>c.p,
    }
}
fn control_hash(ci:usize,s:Pt,depth:u32,removed:usize,added:usize,seed:&[u8;32])->[u8;32] {
    let mut extra=Vec::with_capacity(17);
    match s {
        Pt::O=>extra.push(0),
        Pt::P(x,y)=>{extra.push(1);extra.extend_from_slice(&(x as u64).to_be_bytes());extra.extend_from_slice(&(y as u64).to_be_bytes())}
    }
    digest(seed,b"control/v1",ci,depth,removed as u32,added as u32,&extra)
}
#[derive(Clone,Copy)]
enum Arm {Score,Control}
fn replay_walk(c:Case,ci:usize,b:&[Pt],s:Pt,arm:Arm,seed:&[u8;32])->(i64,i64,i64,i64) {
    let mut tuple=[0,1,2,3,4,5];
    let mut current=sum_tuple(c,b,tuple);
    let mut evals=0;
    let mut hashes=0;
    if current==s {return (1,mask(tuple),evals,hashes)}
    for depth in 0..3u32 {
        let mut score_best:Option<(i64,[usize;6],Pt)>=None;
        let mut hash_best:Option<([u8;32],[usize;6],Pt)>=None;
        for slot in 0..6 {
            let Pt::P(x,y)=b[tuple[slot]] else {unreachable!()};
            let remainder=plus(c,current,Pt::P(x,red(-y,c.p)));
            for added in 0..b.len() {
                if tuple.contains(&added) {continue}
                let candidate=plus(c,remainder,b[added]);
                evals+=1;
                let mut next=tuple;
                next[slot]=added;
                next.sort_unstable();
                if candidate==s {
                    assert_eq!(sum_tuple(c,b,next),s);
                    return (1,mask(next),evals,hashes)
                }
                match arm {
                    Arm::Score=>{
                        let d=dist(c,candidate,s);
                        if score_best.as_ref().is_none_or(|(old,t,_)|(d,next)<(*old,*t)) {
                            score_best=Some((d,next,candidate));
                        }
                    }
                    Arm::Control=>{
                        let h=control_hash(ci,s,depth,tuple[slot],added,seed);
                        hashes+=1;
                        if hash_best.as_ref().is_none_or(|(old,t,_)|(h,next)<(*old,*t)) {
                            hash_best=Some((h,next,candidate));
                        }
                    }
                }
            }
        }
        (tuple,current)=match arm {
            Arm::Score=>{let (_,t,p)=score_best.unwrap();(t,p)},
            Arm::Control=>{let (_,t,p)=hash_best.unwrap();(t,p)},
        };
    }
    (0,mask(tuple),evals,hashes)
}
fn support_recurse(c:Case,b:&[Pt],start:usize,depth:usize,tuple:&mut [usize;6],support:&mut HashSet<Pt>,words:&mut u64) {
    if depth==6 {
        let kept=tuple.iter().filter(|&&i|i<6).count();
        if kept>=3 {*words+=1;support.insert(sum_tuple(c,b,*tuple));}
        return
    }
    for i in start..=b.len()-(6-depth) {
        tuple[depth]=i;
        support_recurse(c,b,i+1,depth+1,tuple,support,words);
    }
}
fn replay(c:Case,ci:usize,rows:&[Vec<i64>])->String {
    assert_eq!(order(c),c.r);
    assert_ne!(red(c.p+1-c.r,c.p),0);
    assert_ne!(red(4*c.a*c.a*c.a+27*c.b*c.b,c.p),0);
    assert_eq!(rows.len(),1024);
    let (b,scans)=base(c);
    let g=generator(c);
    assert_eq!(scalar(c,g,c.r),Pt::O);
    let mut support=HashSet::new();
    let mut words=0;
    support_recurse(c,&b,0,0,&mut [0;6],&mut support,&mut words);
    let target_seed=hex_seed(TARGET_SEED);
    let blind_seed=hex_seed(BLIND_SEED);
    let control_seed=hex_seed(CONTROL_SEED);
    let mut prior=Vec::new();
    let mut score_hits=0;
    let mut control_hits=0;
    let mut score_evals=0;
    let mut control_evals=0;
    for ti in 0..32u32 {
        let (q,tries)=expected_q(c,ci,ti,&prior,&b,&target_seed);
        prior.push(q);
        for bi in 0..32u32 {
            let row=&rows[(ti*32+bi) as usize];
            assert_eq!(row.len(),30);
            assert_eq!((row[0],row[1],row[2]),(ci as i64,i64::from(ti),i64::from(bi)));
            let Pt::P(qx,qy)=q else {unreachable!()};
            assert_eq!((row[3],row[4],row[28]),(qx,qy,tries));
            let (u,draws)=expected_u(c,ci,ti,bi,&blind_seed);
            assert_eq!((row[5],row[29]),(u,draws));
            let s=plus(c,q,scalar(c,g,u));
            assert_eq!((row[6],row[7]),match s {Pt::O=>(c.p,c.p),Pt::P(x,y)=>(x,y)});
            let scored=replay_walk(c,ci,&b,s,Arm::Score,&control_seed);
            let controlled=replay_walk(c,ci,&b,s,Arm::Control,&control_seed);
            assert_eq!((row[8],row[10],row[12],row[26]),scored);
            assert_eq!((row[9],row[11],row[13],row[27]),controlled);
            if scored.0!=0 {assert!(support.contains(&s));}
            if controlled.0!=0 {assert!(support.contains(&s));}
            score_hits+=scored.0;
            control_hits+=controlled.0;
            score_evals+=scored.2;
            control_evals+=controlled.2;
        }
    }
    format!("{{\"r\":{},\"n\":{},\"order\":{},\"base_scans\":{},\"radius3_words\":{},\"radius3_support\":{},\"rows\":{},\"score_hits\":{},\"control_hits\":{},\"score_evals\":{},\"control_evals\":{}}}",
        c.r,c.n,c.r,scans,words,support.len(),rows.len(),score_hits,control_hits,score_evals,control_evals)
}
fn main() {
    let args:Vec<String>=std::env::args().collect();
    assert_eq!(args.len(),3,"usage: audit ROWS.csv AUDIT.jsonl");
    let raw=read_to_string(&args[1]).expect("rows");
    let mut by_curve=vec![Vec::<Vec<i64>>::new();4];
    for line in raw.lines().skip(1) {
        let row:Vec<i64>=line.split(',').map(|x|x.parse().expect("integer cell")).collect();
        let ci=row[0] as usize;
        by_curve[ci].push(row);
    }
    let mut out=File::create(&args[2]).expect("audit output");
    for (ci,c) in CASES.iter().copied().enumerate() {
        let report=replay(c,ci,&by_curve[ci]);
        writeln!(out,"{report}").unwrap();
        println!("{report}");
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn euclid_and_sha() {
        assert_eq!(red(3*inverse(3,4099),4099),1);
        let h=sha256(b"abc");
        let actual:String=h.iter().map(|x|format!("{x:02x}")).collect();
        assert_eq!(actual,"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
        let c=Case{p:4099,a:1,b:4097,r:0,n:0};
        assert_eq!(plus(c,Pt::P(1,0),Pt::P(1,0)),Pt::O);
    }
}
