//! Independent affine replay: Euclidean inverses and square-table roots.
use std::collections::{HashMap,HashSet};
#[derive(Clone,Copy,Hash,Eq,PartialEq,Debug)]enum P{O,C(i64,i64)}
#[derive(Clone,Copy)]struct E{p:i64,a:i64,b:i64,r:i64,n:usize}
fn md(x:i64,p:i64)->i64{x.rem_euclid(p)}
fn inv(x:i64,p:i64)->i64{let(mut a,mut b,mut u,mut v)=(md(x,p),p,1,0);while b!=0{let q=a/b;(a,b)=(b,a-q*b);(u,v)=(v,u-q*v)}assert_eq!(a,1);md(u,p)}
fn neg(e:E,p:P)->P{match p{P::O=>P::O,P::C(x,y)=>P::C(x,md(-y,e.p))}}
fn add(e:E,s:P,t:P)->P{match(s,t){(P::O,q)|(q,P::O)=>q,(P::C(x,y),P::C(z,w))=>{
 if x==z&&md(y+w,e.p)==0{return P::O}
 let m=if x==z{md((3*x*x+2*e.a*x+e.b)*inv(2*y,e.p),e.p)}else{md((w-y)*inv(z-x,e.p),e.p)};
 let xx=md(m*m-e.a-x-z,e.p);P::C(xx,md(m*(x-xx)-y,e.p))
}}}
fn dbl(e:E,p:P)->P{add(e,p,p)}
fn times(e:E,mut k:i64,mut p:P)->P{let mut q=P::O;while k>0{if k&1==1{q=add(e,q,p)}k>>=1;if k>0{p=dbl(e,p)}}q}
fn image(e:E,p:P)->P{match p{P::O|P::C(0,_)=>P::O,P::C(x,y)=>{let ix=inv(x,e.p);P::C(md(x+e.a+e.b*ix,e.p),md(y*(1-e.b*ix*ix),e.p))}}}
fn on(e:E,q:P)->bool{match q{P::O=>true,P::C(x,y)=>md(y*y-x*x*x-e.a*x*x-e.b*x,e.p)==0}}
fn support(e:E,base:&[P],paired:bool)->(HashMap<P,HashSet<Vec<u8>>>,usize){let mut out:HashMap<P,HashSet<Vec<u8>>>=HashMap::new();let mut count=0;
 for a in 0..base.len(){for b in a+1..base.len(){for c in b+1..base.len(){for d in c+1..base.len(){for f in d+1..base.len(){for g in f+1..base.len(){
 let ids=[a,b,c,d,f,g];let sum=ids.iter().fold(P::O,|s,&i|add(e,s,base[i]));let mut sig=vec![0;if paired{base.len()/2}else{base.len()}];
 for &i in &ids{sig[if paired{i%(base.len()/2)}else{i}]+=1}out.entry(sum).or_default().insert(sig);count+=1
 }}}}}} (out,count)}
fn run(e:E){let mut roots=HashMap::new();for y in 0..e.p{roots.entry(md(y*y,e.p)).or_insert(y.min(e.p-y));}
 let mut order=1;let mut raw=Vec::new();for x in 0..e.p{let rhs=md(x*x*x+e.a*x*x+e.b*x,e.p);if let Some(&y)=roots.get(&rhs){order+=if y==0{1}else{2};if x>0{raw.push(P::C(x,y))}}}
 assert_eq!(order,2*e.r);let t=P::C(0,0);assert!(on(e,t));assert_eq!(add(e,t,t),P::O);
 let mut seeds=Vec::new();let mut seen=HashSet::new();for p in raw{let q=dbl(e,p);if q!=P::O&&seen.insert(q){assert_eq!(times(e,e.r,q),P::O);seeds.push(q);if seeds.len()==e.n{break}}}
 let mut pair=seeds[..e.n/2].to_vec();for &q in &seeds[..e.n/2]{pair.push(add(e,q,t))}
 let (sp,rawp)=support(e,&pair,true);let (sf,rawf)=support(e,&seeds,false);
 let ed=E{a:md(-2*e.a,e.p),b:md(e.a*e.a-4*e.b,e.p),..e};let mut is=HashSet::new();for &s in sp.keys(){is.insert(image(e,s));}
 for &q in &pair{assert!(on(ed,image(e,q)));assert_eq!(image(e,add(e,q,t)),image(e,q));assert_eq!(image(e,neg(e,q)),neg(ed,image(e,q)))}
 let mut matched=0;let mut img_match=0;let mut wrong=0;let mut q=P::O;for _ in 0..e.r{if sp.contains_key(&q){matched+=1}if is.contains(&image(e,q)){img_match+=1;if !sp.contains_key(&q){wrong+=1}}q=add(e,q,seeds[0])}
 assert_eq!(q,P::O);assert_eq!(img_match,is.len());let max_rows=sp.values().map(HashSet::len).max().unwrap_or(0);
 println!("{},{},{},{},{},{},{},{},{},{}",e.p,e.r,order,rawp,rawf,matched,sf.len(),is.len(),wrong,max_rows)
}
fn main(){println!("p,r,order,paired_raw,flat_raw,paired_support,flat_support,image_support,image_false_sources,max_canonical_rows");
 for e in [E{p:4099,a:1,b:12,r:2053,n:10},E{p:8191,a:1,b:12,r:4133,n:12},E{p:16381,a:5,b:14,r:8167,n:14}]{run(e)}
}
