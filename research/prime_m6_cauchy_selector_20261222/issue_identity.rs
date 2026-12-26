//! Issue an evaluated identity.certificate/v1 for the prior displacement formula.
#![forbid(unsafe_code)]
use std::fs::File;
use std::io::Write;
use std::process::{Command,Stdio};

const P:u64=(1u64<<61)-1;
fn var(s:&str)->String {format!(r#"{{"args":"{s}","op":"var"}}"#)}
fn con(x:i64)->String {format!(r#"{{"args":{x},"op":"const"}}"#)}
fn add(xs:Vec<String>)->String {format!(r#"{{"args":[{}],"op":"add"}}"#,xs.join(","))}
fn mul(xs:Vec<String>)->String {format!(r#"{{"args":[{}],"op":"mul"}}"#,xs.join(","))}
fn neg(x:String)->String {format!(r#"{{"args":{x},"op":"neg"}}"#)}
fn sub(x:String,y:String)->String {add(vec![x,neg(y)])}
fn sq(x:String)->String {mul(vec![x.clone(),x])}
fn cube(x:String)->String {mul(vec![x.clone(),x.clone(),x])}
fn statement()->String {
    let (xi,xj,yi,yj,a,b)=(var("xi"),var("xj"),var("yi"),var("yj"),var("a"),var("b"));
    let lhs=sub(sq(sub(yj.clone(),yi.clone())),
                mul(vec![add(vec![xi.clone(),xj.clone()]),sq(sub(xj.clone(),xi.clone()))]));
    let numerator=add(vec![
        mul(vec![add(vec![sq(xi.clone()),a.clone()]),xj.clone()]),
        mul(vec![xi.clone(),sq(xj.clone())]),
        add(vec![mul(vec![a.clone(),xi.clone()]),mul(vec![con(2),b.clone()])]),
        neg(mul(vec![con(2),yi.clone(),yj.clone()])),
    ]);
    let ri=sub(sq(yi),add(vec![cube(xi.clone()),mul(vec![a.clone(),xi]),b.clone()]));
    let rj=sub(sq(yj),add(vec![cube(xj.clone()),mul(vec![a,xj]),b]));
    let rhs=add(vec![numerator,ri,rj]);
    format!(r#"{{"degree_bound":3,"lhs":{lhs},"name":"elliptic-addition-squared-cauchy-numerator","rhs":{rhs},"source":"research/prime_m6_cauchy_selector_20261222/REPORT.md","variables":["xi","xj","yi","yj","a","b"]}}"#)
}
fn sha256(data:&[u8])->[u8;32] {
    let mut child=Command::new("shasum").args(["-a","256"])
        .stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().expect("shasum");
    child.stdin.take().unwrap().write_all(data).unwrap();
    let out=child.wait_with_output().unwrap();
    assert!(out.status.success());
    let line=std::str::from_utf8(&out.stdout).unwrap();
    let mut result=[0u8;32];
    for (i,byte) in result.iter_mut().enumerate() {
        *byte=u8::from_str_radix(&line[2*i..2*i+2],16).unwrap();
    }
    result
}
fn hex(bytes:&[u8])->String {bytes.iter().map(|b|format!("{b:02x}")).collect()}
fn splitmix(state:&mut u64)->u64 {
    *state=state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z=*state;
    z=(z^(z>>30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z=(z^(z>>27)).wrapping_mul(0x94d049bb133111eb);
    z^(z>>31)
}
fn plus(x:u64,y:u64)->u64 { ((x as u128+y as u128)%P as u128) as u64 }
fn times(x:u64,y:u64)->u64 { ((x as u128*y as u128)%P as u128) as u64 }
fn minus(x:u64,y:u64)->u64 { if x>=y {x-y} else {P-(y-x)} }
fn square(x:u64)->u64 {times(x,x)}
fn value(v:[u64;6])->(u64,u64) {
    let [xi,xj,yi,yj,a,b]=v;
    let delta=minus(xj,xi);
    let lhs=minus(square(minus(yj,yi)),times(plus(xi,xj),square(delta)));
    let n0=plus(times(plus(square(xi),a),xj),times(xi,square(xj)));
    let n1=plus(n0,plus(times(a,xi),times(2,b)));
    let n2=minus(n1,times(2,times(yi,yj)));
    let ri=minus(square(yi),plus(plus(times(square(xi),xi),times(a,xi)),b));
    let rj=minus(square(yj),plus(plus(times(square(xj),xj),times(a,xj)),b));
    (lhs,plus(plus(n2,ri),rj))
}
fn main() {
    let path=std::env::args().nth(1).expect("certificate path");
    let statement=statement();
    let digest=sha256(statement.as_bytes());
    let id=format!("IDC1h{}",hex(&digest[..8]));
    let seed=20261222u64;
    let mut input=Vec::new();
    input.extend_from_slice(id.as_bytes());
    input.extend_from_slice(&seed.to_le_bytes());
    input.extend_from_slice(b"cert");
    let stream=sha256(&input);
    let mut state=u64::from_le_bytes(stream[..8].try_into().unwrap());
    let mut values=Vec::new();
    for _ in 0..64 {
        let mut assignment=[0u64;6];
        for x in &mut assignment {*x=splitmix(&mut state)%P;}
        let (left,right)=value(assignment);
        assert_eq!(left,right);
        values.extend_from_slice(&left.to_le_bytes());
    }
    let value_digest=hex(&sha256(&values));
    let cert=format!(r#"{{"schema":"identity.certificate/v1","id":"{id}","statement":{statement},"modulus":{P},"points":64,"seed":{seed},"value_digest":"{value_digest}","independence":"Issued by this PR's Rust generator; native independent checker sign-off pending","proof":null}}"#);
    File::create(path).unwrap().write_all(cert.as_bytes()).unwrap();
    println!("{id} {value_digest}");
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn polynomial_identity_examples() {
        for v in [[0,0,0,0,0,0],[1,2,3,4,5,6],[P-1,P-2,P-3,P-4,P-5,P-6]] {
            let (l,r)=value(v); assert_eq!(l,r);
        }
    }
}
