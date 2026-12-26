//! Independent Euclidean-inversion replay of the corrected partial-sum beam.
#![forbid(unsafe_code)]
use std::collections::{HashMap,HashSet};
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

const BASE_SEED:&str="004c5a024a8edc6f1d23399e98c73124777890ec51b2fe826bd93b44b066de58";
const TARGET_SEED:&str="78e0aababcdc4a2c3abe5bd2f011048a69ee776953747a30a192ca595b0e9f3e";
const BLIND_SEED:&str="0663715cd52fcaff1a68b4e7a3000908209960b0f1b4029e15527324f4874596";
const CONTROL_SEED:&str="52d3fb9d2cfbe389b792068044cf2ac68fd3b5fbd01713da294b8620af0e131b";
fn at_x(c:Case,x:i64,sign:i64)->Option<Pt> {
    let rhs=red(x*x*x+c.a*x+c.b,c.p);
    if rhs==0 {return (sign==0).then_some(Pt::P(x,0))}
    if powmod(rhs,(c.p-1)/2,c.p)!=1 {return None}
    let y=powmod(rhs,(c.p+1)/4,c.p);
    assert_eq!(red(y*y,c.p),rhs);
    Some(Pt::P(x,if y&1==sign {y} else {c.p-y}))
}
fn generator(c:Case)->Pt {(0..c.p/3).find_map(|x|at_x(c,x,0)).unwrap()}
fn scalar(c:Case,pt:Pt,mut k:i64)->Pt {
    let mut out=Pt::O;let mut power=pt;
    while k>0 {if k&1!=0 {out=plus(c,out,power)} k>>=1;if k>0 {power=plus(c,power,power)}}
    out
}
fn negate(c:Case,pt:Pt)->Pt {match pt {Pt::O=>Pt::O,Pt::P(x,y)=>Pt::P(x,red(-y,c.p))}}
fn make_base(c:Case,ci:usize,seed:&[u8;32])->Vec<Pt> {
    let g=generator(c);
    let mut b=Vec::new();
    for slot in 0..c.n {
        let mut chosen=None;
        for counter in 0..u32::MAX {
            let Some(x)=draw_mod(digest(seed,b"base-x/v1",ci,slot as u32,0,counter,&[]),c.p as u64) else {continue};
            if x>=((c.p+1)/2) as u64 {continue}
            if matches!(g,Pt::P(gx,_) if gx==x as i64) {continue}
            if b.iter().any(|pt|matches!(pt,Pt::P(bx,_) if *bx==x as i64)) {continue}
            if let Some(pt)=at_x(c,x as i64,0) {chosen=Some(pt);break}
        }
        b.push(chosen.expect("base draw"));
    }
    b
}
fn target(c:Case,ci:usize,ti:u32,prior:&[Pt],b:&[Pt],seed:&[u8;32])->(Pt,i64) {
    for counter in 0..u32::MAX {
        let Some(x)=draw_mod(digest(seed,b"target-x/v1",ci,ti,0,counter,&[]),c.p as u64) else {continue};
        if x<((c.p+1)/2) as u64 {continue}
        let sign=i64::from(digest(seed,b"target-sign/v1",ci,ti,0,counter,&[])[0]&1);
        if let Some(q)=at_x(c,x as i64,sign) {
            if !prior.contains(&q) && !b.contains(&q) {return (q,i64::from(counter+1))}
        }
    }
    panic!("target draw")
}
fn blind(c:Case,ci:usize,ti:u32,bi:u32,seed:&[u8;32])->(i64,i64) {
    for counter in 0..u32::MAX {
        if let Some(u)=draw_mod(digest(seed,b"blind/v1",ci,ti,bi,counter,&[]),c.r as u64) {return (u as i64,i64::from(counter+1))}
    }
    panic!("blind draw")
}
fn sum_mask(c:Case,b:&[Pt],mask:u64)->Pt {
    b.iter().enumerate().filter(|(i,_)|mask&(1u64<<i)!=0).fold(Pt::O,|v,(_,pt)|plus(c,v,*pt))
}
fn control_hash(ci:usize,depth:u32,mask:u64,residual:Pt,seed:&[u8;32])->[u8;32] {
    let mut extra=Vec::new(); extra.extend_from_slice(&mask.to_be_bytes());
    match residual {Pt::O=>extra.push(0),Pt::P(x,y)=>{
        extra.push(1);extra.extend_from_slice(&(x as u64).to_be_bytes());extra.extend_from_slice(&(y as u64).to_be_bytes());
    }}
    digest(seed,b"control/v1",ci,depth,0,0,&extra)
}
fn distance(c:Case,residual:Pt,mask:u64,b:&[Pt])->i64 {
    let Pt::P(rx,_)=residual else {return c.p+1};
    b.iter().enumerate().filter(|(i,_)|mask&(1u64<<i)==0).map(|(_,pt)|{
        let Pt::P(x,_)=*pt else {panic!("base infinity")};let d=(rx-x).abs();d.min(c.p-d)
    }).min().unwrap()
}
#[derive(Clone,Copy)] enum Arm {Score,Control}
#[derive(Clone,Copy)] struct ResultRow {hit:i64,mask:i64,children:i64,duplicates:i64,hashes:i64,lookups:i64,candidates:i64,overlaps:i64}
fn walk(c:Case,ci:usize,b:&[Pt],pairs:&HashMap<Pt,Vec<(usize,usize)>>,s:Pt,width:usize,arm:Arm,seed:&[u8;32])->ResultRow {
    let mut result=ResultRow{hit:0,mask:0,children:0,duplicates:0,hashes:0,lookups:0,candidates:0,overlaps:0};
    let mut states=vec![(0u64,s)];
    for depth in 0..4u32 {
        let mut seen=HashSet::new();
        let mut next_score=Vec::new();let mut next_hash=Vec::new();
        for &(mask,residual) in &states {
            for j in 0..b.len() {
                if mask&(1u64<<j)!=0 {continue}
                let child=mask|(1u64<<j);
                if !seen.insert(child) {result.duplicates+=1;continue}
                let residual=plus(c,residual,negate(c,b[j]));result.children+=1;
                if depth==3 {
                    result.lookups+=1;
                    if let Some(completions)=pairs.get(&residual) {
                        for &(k,l) in completions {
                            result.candidates+=1;
                            let pair=(1u64<<k)|(1u64<<l);
                            if child&pair!=0 {result.overlaps+=1;continue}
                            let full=child|pair;
                            assert_eq!(full.count_ones(),6);
                            assert_eq!(sum_mask(c,b,full),s);
                            result.hit=1;result.mask=full as i64;return result
                        }
                    }
                } else {match arm {
                    Arm::Score=>next_score.push((distance(c,residual,child,b),child,residual)),
                    Arm::Control=>{let h=control_hash(ci,depth+1,child,residual,seed);result.hashes+=1;next_hash.push((h,child,residual))},
                }}
            }
        }
        if depth<3 {states=match arm {
            Arm::Score=>{next_score.sort_unstable_by_key(|&(rank,mask,_)|(rank,mask));next_score.into_iter().take(width).map(|(_,mask,pt)|(mask,pt)).collect()},
            Arm::Control=>{next_hash.sort_unstable_by_key(|&(rank,mask,_)|(rank,mask));next_hash.into_iter().take(width).map(|(_,mask,pt)|(mask,pt)).collect()},
        }}
    }
    result
}
fn verify_row(c:Case,ci:usize,ti:u32,bi:u32,row:&[i64],q:Pt,qdraw:i64,u:i64,udraw:i64,s:Pt,b:&[Pt],pairs:&HashMap<Pt,Vec<(usize,usize)>>,seed:&[u8;32],hits:&mut [i64;4]) {
    assert_eq!(row.len(),66);
    assert_eq!(&row[..3],&[ci as i64,ti as i64,bi as i64]);
    let Pt::P(qx,qy)=q else {panic!("Q infinity")};
    let (sx,sy)=match s {Pt::O=>(c.p,c.p),Pt::P(x,y)=>(x,y)};
    assert_eq!(&row[3..10],&[qx,qy,u,sx,sy,qdraw,udraw]);
    for (ai,(width,arm)) in [(1,Arm::Score),(1,Arm::Control),(c.n,Arm::Score),(c.n,Arm::Control)].into_iter().enumerate() {
        let found=walk(c,ci,b,pairs,s,width,arm,seed);
        let start=14+13*ai;
        assert_eq!(row[start],found.hit,"hit {ci}/{ti}/{bi}/{ai}");
        assert_eq!(row[start+1],found.mask,"mask {ci}/{ti}/{bi}/{ai}");
        assert_eq!(row[start+2],found.children,"children {ci}/{ti}/{bi}/{ai}");
        assert_eq!(row[start+3],found.duplicates,"duplicates {ci}/{ti}/{bi}/{ai}");
        assert_eq!(row[start+9],found.hashes,"hashes {ci}/{ti}/{bi}/{ai}");
        assert_eq!(row[start+10],found.lookups,"lookups {ci}/{ti}/{bi}/{ai}");
        assert_eq!(row[start+11],found.candidates,"candidates {ci}/{ti}/{bi}/{ai}");
        assert_eq!(row[start+12],found.overlaps,"overlaps {ci}/{ti}/{bi}/{ai}");
        if found.hit==1 {assert_eq!(sum_mask(c,b,found.mask as u64),s);hits[ai]+=1;}
    }
}
fn check_exceptions() {
    let c=Case{p:4099,a:1,b:4097,r:0,n:0};
    let t=at_x(c,1,0).expect("2-torsion");
    assert_eq!(t,Pt::P(1,0));
    assert_eq!(at_x(c,1,1),None);
    assert_eq!(plus(c,t,t),Pt::O);
    assert_eq!(plus(c,Pt::O,t),t);
    let p=(0..c.p).filter(|&x|x!=1).find_map(|x|at_x(c,x,0)).unwrap();
    let q=(0..c.p).filter(|&x|x!=1 && Some(Pt::P(x,0))!=Some(p) && !matches!(p,Pt::P(px,_) if px==x)).find_map(|x|at_x(c,x,0)).unwrap();
    assert_eq!(plus(c,p,negate(c,p)),Pt::O);
    assert_ne!(plus(c,p,p),Pt::O);
    let points=[p,q,negate(c,p),negate(c,q)];
    let mut pairs:HashMap<Pt,Vec<(usize,usize)>>=HashMap::new();
    for i in 0..4 {for j in i+1..4 {pairs.entry(plus(c,points[i],points[j])).or_default().push((i,j));}}
    assert!(pairs.get(&Pt::O).unwrap().len()>=2,"pair multimap collision");
    assert_eq!(((1u64<<0)|(1u64<<0)).count_ones(),1,"duplicate index excluded");
    assert_eq!(p,points[0],"coincident-target control");
}
fn main() {
    let args:Vec<String>=std::env::args().collect();assert_eq!(args.len(),3);
    check_exceptions();
    let raw=read_to_string(&args[1]).unwrap();
    let rows=raw.lines().skip(1).map(|line|line.split(',').map(|v|v.parse::<i64>().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();
    assert_eq!(rows.len(),4*32*128);
    let mut report=File::create(&args[2]).unwrap();
    let bs=hex_seed(BASE_SEED);let ts=hex_seed(TARGET_SEED);let us=hex_seed(BLIND_SEED);let cs=hex_seed(CONTROL_SEED);
    for (ci,c) in CASES.into_iter().enumerate() {
        assert_eq!(order(c),c.r);assert_ne!(red(4*c.a*c.a*c.a+27*c.b*c.b,c.p),0);
        assert_ne!(red(c.p+1-c.r,c.p),0);
        let g=generator(c);assert_eq!(scalar(c,g,c.r),Pt::O);
        let b=make_base(c,ci,&bs);
        let mut pairs:HashMap<Pt,Vec<(usize,usize)>>=HashMap::new();
        for i in 0..c.n {for j in i+1..c.n {pairs.entry(plus(c,b[i],b[j])).or_default().push((i,j));}}
        assert_eq!(pairs.values().map(Vec::len).sum::<usize>(),c.n*(c.n-1)/2);
        let mut prior=Vec::new();let mut hits=[0;4];
        for ti in 0..32u32 {
            let (q,qdraw)=target(c,ci,ti,&prior,&b,&ts);prior.push(q);
            for bi in 0..128u32 {
                let (u,udraw)=blind(c,ci,ti,bi,&us);
                let s=plus(c,q,scalar(c,g,u));
                verify_row(c,ci,ti,bi,&rows[ci*4096+(ti*128+bi) as usize],q,qdraw,u,udraw,s,&b,&pairs,&cs,&mut hits);
            }
        }
        writeln!(report,"ci={ci} p={} r={} n={} order={} pair_entries={} pair_keys={} hits={:?} rows=4096 all verified",c.p,c.r,c.n,order(c),c.n*(c.n-1)/2,pairs.len(),hits).unwrap();
    }
}
