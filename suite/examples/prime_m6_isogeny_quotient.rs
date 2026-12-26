//! Exact toy component gate for a rational degree-two isogeny six-sum filter.
//! Standalone: rustc -O suite/examples/prime_m6_isogeny_quotient.rs -o /tmp/m6iso
use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, Hash, Eq, PartialEq, Ord, PartialOrd)]
enum Pt { O, P(u64,u64) }
#[derive(Clone, Copy)]
struct Cv { p:u64, a:u64, b:u64, r:u64, n:usize }
#[derive(Default, Clone, Copy)]
struct Ops { m:u64,s:u64,a:u64,i:u64,leg:u64,sqrt:u64,reject:u64,ga:u64,probe:u64,mask:u64,full:u64 }
impl Ops { fn fp(self)->u64 {self.m+self.s+self.a} }
fn af(x:u64,y:u64,p:u64,o:&mut Ops)->u64{o.a+=1;(x+y)%p}
fn sf(x:u64,y:u64,p:u64,o:&mut Ops)->u64{o.a+=1;(x+p-y)%p}
fn mf(x:u64,y:u64,p:u64,o:&mut Ops)->u64{o.m+=1;x*y%p}
fn qf(x:u64,p:u64,o:&mut Ops)->u64{o.s+=1;x*x%p}
fn pow(mut x:u64,mut e:u64,p:u64,o:&mut Ops)->u64{let mut z=1;while e>0 {if e&1==1{z=mf(z,x,p,o)}e>>=1;if e>0{x=qf(x,p,o)}}z}
fn inv(x:u64,p:u64,o:&mut Ops)->u64{assert_ne!(x,0);o.i+=1;pow(x,p-2,p,o)}
fn neg(q:Pt,p:u64)->Pt{match q{Pt::O=>Pt::O,Pt::P(x,0)=>Pt::P(x,0),Pt::P(x,y)=>Pt::P(x,p-y)}}
fn ec(c:Cv,u:Pt,v:Pt,o:&mut Ops)->Pt{
 o.ga+=1;
 match (u,v){
  (Pt::O,z)|(z,Pt::O)=>z,
  (Pt::P(x,y),Pt::P(z,w))=>{
   if x==z && (y+w)%c.p==0{return Pt::O}
   let slope=if x==z{
    let x2=qf(x,c.p,o);let t=mf(3,x2,c.p,o);let t=mf(2*c.a,x,c.p,o).wrapping_add(t)%c.p;
    let num=af(t,c.b,c.p,o);let den=mf(2,y,c.p,o);mf(num,inv(den,c.p,o),c.p,o)
   }else{let num=sf(w,y,c.p,o);let den=sf(z,x,c.p,o);mf(num,inv(den,c.p,o),c.p,o)};
   let t=sf(qf(slope,c.p,o),c.a,c.p,o);let t=sf(t,x,c.p,o);let x3=sf(t,z,c.p,o);
   let d=sf(x,x3,c.p,o);let y3=sf(mf(slope,d,c.p,o),y,c.p,o);Pt::P(x3,y3)
  }
 }
}
fn scalar(c:Cv,mut k:u64,mut p:Pt,o:&mut Ops)->Pt{let mut z=Pt::O;while k>0{if k&1==1{z=ec(c,z,p,o)}k>>=1;if k>0{p=ec(c,p,p,o)}}z}
fn root(v:u64,p:u64,o:&mut Ops)->Option<u64>{
 if v==0{return Some(0)}o.leg+=1;if pow(v,(p-1)/2,p,o)!=1{return None}o.sqrt+=1;
 if p%4==3{return Some(pow(v,(p+1)/4,p,o))}
 let mut q=p-1;let mut s=0;while q%2==0{q/=2;s+=1}
 let mut z=2;while pow(z,(p-1)/2,p,o)!=p-1{z+=1}
 let mut m=s;let mut cc=pow(z,q,p,o);let mut t=pow(v,q,p,o);let mut x=pow(v,(q+1)/2,p,o);
 while t!=1{let mut i=1;let mut t2=qf(t,p,o);while t2!=1{t2=qf(t2,p,o);i+=1;assert!(i<m)}
  let b=pow(cc,1u64<<(m-i-1),p,o);x=mf(x,b,p,o);let b2=qf(b,p,o);t=mf(t,b2,p,o);cc=b2;m=i}
 Some(x)
}
fn point_x(c:Cv,x:u64,o:&mut Ops)->Option<Pt>{
 let x2=qf(x,c.p,o);let x3=mf(x2,x,c.p,o);let ax2=mf(c.a,x2,c.p,o);let bx=mf(c.b,x,c.p,o);
 let rhs=af(af(x3,ax2,c.p,o),bx,c.p,o);
 let mut y=match root(rhs,c.p,o){Some(y)=>y,None=>{o.reject+=1;return None}};
 assert_eq!(qf(y,c.p,o),rhs);if y>c.p-y{y=c.p-y}Some(Pt::P(x,y))
}
fn iso(c:Cv,p:Pt,o:&mut Ops)->Pt{
 match p{Pt::O|Pt::P(0,_)=>Pt::O,Pt::P(x,y)=>{
  let ix=inv(x,c.p,o);let b_ix=mf(c.b,ix,c.p,o);
  let xx=af(af(x,c.a,c.p,o),b_ix,c.p,o);
  let factor=sf(1,mf(b_ix,ix,c.p,o),c.p,o);
  Pt::P(xx,mf(y,factor,c.p,o))
 }}
}
fn codomain(c:Cv)->Cv{Cv{a:(c.p-(2*c.a)%c.p)%c.p,b:(c.a*c.a+c.p-(4*c.b)%c.p)%c.p,..c}}
fn on_curve(c:Cv,p:Pt)->bool{match p{Pt::O=>true,Pt::P(x,y)=>{
 let mut o=Ops::default();let lhs=qf(y,c.p,&mut o);let x2=qf(x,c.p,&mut o);let rhs=af(af(mf(x2,x,c.p,&mut o),mf(c.a,x2,c.p,&mut o),c.p,&mut o),mf(c.b,x,c.p,&mut o),c.p,&mut o);lhs==rhs
}}}
#[derive(Clone,Copy)]struct Triple {p:Pt,mask:u32}
fn triples(c:Cv,base:&[Pt],o:&mut Ops)->Vec<Triple>{let mut out=Vec::new();for i in 0..base.len(){for j in i+1..base.len(){for k in j+1..base.len(){let p=ec(c,ec(c,base[i],base[j],o),base[k],o);out.push(Triple{p,mask:(1<<i)|(1<<j)|(1<<k)})}}}out}
fn base(c:Cv,o:&mut Ops)->(Vec<Pt>,Vec<Pt>,Pt){
 let mut seeds=Vec::new();let mut seen=HashSet::new();
 for x in 1..c.p{if seeds.len()==c.n{break}if let Some(p)=point_x(c,x,o){let q=ec(c,p,p,o);if q!=Pt::O && seen.insert(q){assert_eq!(scalar(c,c.r,q,o),Pt::O);seeds.push(q)}}}
 assert_eq!(seeds.len(),c.n);let mut paired=seeds[..c.n/2].to_vec();let t=Pt::P(0,0);for &p in &seeds[..c.n/2]{paired.push(ec(c,p,t,o))}
 let g=seeds[0];(paired,seeds,g)
}
fn six_support(c:Cv,base:&[Pt],paired:bool,o:&mut Ops)->(HashMap<Pt,HashSet<Vec<u8>>>,u64){
 let mut out:HashMap<Pt,HashSet<Vec<u8>>>=HashMap::new();let mut words=0;
 for a in 0..base.len(){for b in a+1..base.len(){for d in b+1..base.len(){for e in d+1..base.len(){for f in e+1..base.len(){for g in f+1..base.len(){
  let ids=[a,b,d,e,f,g];let mut s=Pt::O;for &j in &ids{s=ec(c,s,base[j],o)}
  let mut sig=vec![0u8;if paired{base.len()/2}else{base.len()}];for &j in &ids{sig[if paired{j%(base.len()/2)}else{j}]+=1}
  out.entry(s).or_default().insert(sig);words+=1;
 }}}}}}
 (out,words)
}
fn scan(c:Cv,tab:&[Triple],source:Pt,o:&mut Ops)->u64{
 let mut buckets:HashMap<Pt,Vec<Triple>>=HashMap::new();for &x in tab{buckets.entry(x.p).or_default().push(x)}
 let mut found=0;for (&p,us) in &buckets{let want=ec(c,source,neg(p,c.p),o);o.probe+=1;if let Some(vs)=buckets.get(&want){for u in us{for v in vs{o.mask+=1;if u.mask&v.mask==0{found+=1}}}}}
 found
}
fn scan_image(c:Cv,dst:Cv,image:&[Triple],native:&[Triple],source:Pt,img_source:Pt,o:&mut Ops)->(u64,u64){
 let mut buckets:HashMap<Pt,Vec<usize>>=HashMap::new();for (j,t) in image.iter().enumerate(){buckets.entry(t.p).or_default().push(j)}
 let mut valid=0;let mut false_hits=0;
 for (&p,us) in &buckets{let want=ec(dst,img_source,neg(p,c.p),o);o.probe+=1;
  if let Some(vs)=buckets.get(&want){for &i in us{for &j in vs{o.mask+=1;if image[i].mask&image[j].mask==0{
   o.full+=1;if ec(c,native[i].p,native[j].p,o)==source{valid+=1}else{false_hits+=1}
  }}}}
 }
 (valid,false_hits)
}
fn run(c:Cv){
 let mut build=Ops::default();let (paired,flat,g)=base(c,&mut build);let dst=codomain(c);
 let mut setup_p=Ops::default();let mut setup_f=Ops::default();
 let tp=triples(c,&paired,&mut setup_p);let tf=triples(c,&flat,&mut setup_f);
 let mut image_ops=Ops::default();let ti:Vec<Triple>=tp.iter().map(|t|Triple{p:iso(c,t.p,&mut image_ops),mask:t.mask}).collect();
 let mut support_ops=Ops::default();let (sp,rawp)=six_support(c,&paired,true,&mut support_ops);let (sf,rawf)=six_support(c,&flat,false,&mut support_ops);
 let mut img_support=HashSet::new();for &p in sp.keys(){img_support.insert(iso(c,p,&mut image_ops));}
 let mut max_rows=0;for sig in sp.values(){max_rows=max_rows.max(sig.len())}
 let mut query_d=Ops::default();let mut query_i=Ops::default();let mut query_f=Ops::default();let mut source_ops=Ops::default();
 let mut rpoint=Pt::O;let mut matched=0;let mut image_found=0;let mut image_false=0;let mut false_hits=0;
 for _j in 0..c.r{if sp.contains_key(&rpoint){matched+=1}let ip=iso(c,rpoint,&mut query_i);
  if img_support.contains(&ip){image_found+=1;if !sp.contains_key(&rpoint){image_false+=1}}
  let d=scan(c,&tp,rpoint,&mut query_d);let (i,bad)=scan_image(c,dst,&ti,&tp,rpoint,ip,&mut query_i);let f=scan(c,&tf,rpoint,&mut query_f);false_hits+=bad;
  assert_eq!(d>0,sp.contains_key(&rpoint));assert_eq!(f>0,sf.contains_key(&rpoint));assert_eq!(i>0,sp.contains_key(&rpoint));
  rpoint=ec(c,rpoint,g,&mut source_ops);
 }
 assert_eq!(rpoint,Pt::O);assert_eq!(image_found,img_support.len() as u64);
 for &t in &tp{assert!(on_curve(dst,iso(c,t.p,&mut image_ops)))}
 println!("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",c.p,c.r,c.n,rawp,rawf,matched,sf.len(),img_support.len(),image_false,max_rows,tp.len(),ti.iter().map(|t|t.p).collect::<HashSet<_>>().len(),build.fp(),source_ops.fp()/c.r,setup_p.fp(),setup_f.fp(),image_ops.fp(),support_ops.fp(),query_d.fp()/c.r,query_i.fp()/c.r,query_f.fp()/c.r,query_d.probe/c.r,query_i.probe/c.r,query_i.mask/c.r,query_i.full/c.r,false_hits,build.leg,build.sqrt,build.reject,build.i,setup_p.i,query_d.i/c.r,query_i.i/c.r,query_f.i/c.r);
}
fn main(){println!("p,r,n,paired_raw,flat_raw,paired_support,flat_support,image_support,image_false_sources,max_canonical_rows,triple_words,image_triple_points,base_fp,source_step_fp,paired_setup_fp,flat_setup_fp,image_map_fp,support_census_fp,direct_trial_fp,image_trial_fp,flat_trial_fp,direct_probes,image_probes,image_mask_tests,image_full_checks,image_false_hits,base_legendre,base_sqrt,base_reject,base_inversions,paired_setup_inversions,direct_trial_inversions,image_trial_inversions,flat_trial_inversions");
 for c in [Cv{p:4099,a:1,b:12,r:2053,n:10},Cv{p:8191,a:1,b:12,r:4133,n:12},Cv{p:16381,a:5,b:14,r:8167,n:14}]{run(c)}
}
