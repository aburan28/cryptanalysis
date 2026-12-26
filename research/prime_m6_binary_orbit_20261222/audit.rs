//! Independent Euclidean-affine replay of orbit and coordinate support.
use std::collections::{HashMap,HashSet};
#[derive(Clone,Copy,Debug,Hash,Eq,PartialEq)]enum P{O,C(i64,i64)}
#[derive(Clone,Copy)]struct E{p:i64,a:i64,b:i64,r:i64,n:usize}
fn md(x:i64,p:i64)->i64{x.rem_euclid(p)}
fn inv(x:i64,p:i64)->i64{let(mut a,mut b,mut u,mut v)=(md(x,p),p,1,0);while b!=0{let q=a/b;(a,b)=(b,a-q*b);(u,v)=(v,u-q*v)}assert_eq!(a,1);md(u,p)}
fn add(e:E,s:P,t:P)->P{match(s,t){(P::O,q)|(q,P::O)=>q,(P::C(x,y),P::C(z,w))=>{
 if x==z&&md(y+w,e.p)==0{return P::O}
 let m=if x==z{md((3*x*x+e.a)*inv(2*y,e.p),e.p)}else{md((w-y)*inv(z-x,e.p),e.p)};
 let xx=md(m*m-x-z,e.p);P::C(xx,md(m*(x-xx)-y,e.p))
}}}
fn times(e:E,mut k:i64,mut p:P)->P{let mut q=P::O;while k>0{if k&1==1{q=add(e,q,p)}k>>=1;if k>0{p=add(e,p,p)}}q}
fn roots(e:E)->HashMap<i64,i64>{let mut out=HashMap::new();for y in 0..e.p{out.entry(md(y*y,e.p)).or_insert(if y%2==0{y}else{e.p-y});}out}
fn point(e:E,x:i64,roots:&HashMap<i64,i64>)->Option<P>{let rhs=md(x*x*x+e.a*x+e.b,e.p);roots.get(&rhs).copied().map(|y|P::C(x,y))}
#[derive(Default)]struct S{full:HashSet<P>,half:HashSet<P>,even:HashSet<P>,coeff:HashMap<P,i64>,raw:usize,duplicate:usize}
fn support(e:E,base:&[P],orbit:bool)->S{let mut out=S::default();let n=base.len();let mut powers=Vec::new();let mut pow=1;for _ in 0..n{powers.push(pow);pow=md(2*pow,e.r)}
 for a in 0..n{for b in a+1..n{for c in b+1..n{for d in c+1..n{for f in d+1..n{for g in f+1..n{
 let ids=[a,b,c,d,f,g];let p=ids.iter().fold(P::O,|z,&i|add(e,z,base[i]));out.full.insert(p);out.raw+=1;
 if ids.iter().filter(|&&i|i<n/2).count()==3{out.half.insert(p);}
 if ids.iter().filter(|&&i|i%2==0).count()==3{out.even.insert(p);}
 if orbit{let k=md(ids.iter().map(|&i|powers[i]).sum(),e.r);if let Some(old)=out.coeff.insert(p,k){assert_eq!(old,k);out.duplicate+=1}}
 }}}}}}out}
fn run(e:E){let roots=roots(e);let mut order=1;for x in 0..e.p{let rhs=md(x*x*x+e.a*x+e.b,e.p);if let Some(&y)=roots.get(&rhs){order+=if y==0{1}else{2}}}assert_eq!(order,e.r);
 let mut low=Vec::new();for x in 0..e.p/3{if low.len()==e.n+1{break}if let Some(q)=point(e,x,&roots){low.push(q)}}assert_eq!(low.len(),e.n+1);
 let g=low[0];let h=low[1];assert_eq!(times(e,e.r,g),P::O);assert_eq!(times(e,e.r,h),P::O);
 let flat=low[1..].to_vec();let mut orbit=vec![h];while orbit.len()<e.n{orbit.push(add(e,*orbit.last().unwrap(),*orbit.last().unwrap()))}
 assert_eq!(orbit.iter().copied().collect::<HashSet<_>>().len(),e.n);
 let so=support(e,&orbit,true);let sf=support(e,&flat,false);assert_eq!(so.coeff.len(),so.full.len());
 for (p,k) in &so.coeff{assert_eq!(*p,times(e,*k,h));}
 let mut hits=[0usize;4];let mut count=0;for x in 2*e.p/3..e.p{if count==32{break}if let Some(p)=point(e,x,&roots){count+=1;
 if so.full.contains(&p){hits[0]+=1}if so.half.contains(&p){hits[1]+=1}if so.even.contains(&p){hits[2]+=1}if sf.full.contains(&p){hits[3]+=1}
 }}assert_eq!(count,32);
 println!("{},{},{},{},{},{},{},{},{},{},{},{},{}",e.p,e.r,e.n,so.raw,so.full.len(),so.half.len(),so.even.len(),sf.full.len(),so.duplicate,hits[0],hits[1],hits[2],hits[3]);
}
fn main(){println!("p,r,n,raw_six,orbit_support,half_support,even_support,flat_support,duplicate_words,full_target_hits,half_target_hits,even_target_hits,flat_target_hits");
 for e in [E{p:4099,a:3368,b:1303,r:4073,n:10},E{p:65519,a:35217,b:65113,r:65831,n:12},E{p:131071,a:35095,b:108302,r:131009,n:16},E{p:524287,a:45093,b:323012,r:524497,n:20}]{run(e)}
}
