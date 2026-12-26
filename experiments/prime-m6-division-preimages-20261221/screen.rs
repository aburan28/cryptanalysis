use std::cell::Cell;
use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Pt(u64, u64);
#[derive(Clone, Copy, Default)]
struct Counts { m: u64, s: u64, a: u64, inv: u64, leg: u64, sqrt: u64 }
impl Counts {
    fn ms(self) -> u64 { self.m+self.s }
}
#[derive(Default)]
struct Ops { m:u64, s:u64, a:Cell<u64>, inv:u64, leg:u64, sqrt:u64 }
struct Field { p:u64, a:u64, b:u64, ops:Ops }
impl Field {
    fn new(p:u64,a:u64,b:u64)->Self { Self {p,a,b,ops:Ops::default()} }
    fn counts(&self)->Counts {Counts {m:self.ops.m,s:self.ops.s,a:self.ops.a.get(),inv:self.ops.inv,leg:self.ops.leg,sqrt:self.ops.sqrt}}
    fn mul(&mut self,x:u64,y:u64)->u64 {self.ops.m+=1;((x as u128*y as u128)%self.p as u128) as u64}
    fn sq(&mut self,x:u64)->u64 {self.ops.s+=1;((x as u128*x as u128)%self.p as u128) as u64}
    fn add(&self,x:u64,y:u64)->u64 {self.ops.a.set(self.ops.a.get()+1);(x+y)%self.p}
    fn sub(&self,x:u64,y:u64)->u64 {self.ops.a.set(self.ops.a.get()+1);(x+self.p-y)%self.p}
    fn pow(&mut self,mut x:u64,mut e:u64)->u64 {let mut z=1;while e>0 {if e&1==1{z=self.mul(z,x)}e>>=1;if e>0{x=self.sq(x)}}z}
    fn inv(&mut self,x:u64)->u64 {assert_ne!(x,0);self.ops.inv+=1;self.pow(x,self.p-2)}
    fn roots(&mut self,x:u64)->Vec<Pt> {let xx=self.sq(x);let xxx=self.mul(xx,x);let ax=self.mul(self.a,x);
        let rhs=self.add(self.add(xxx,ax),self.b);if rhs==0{return vec![Pt(x,0)]}
        self.ops.leg+=1;if self.pow(rhs,(self.p-1)/2)!=1{return vec![]}
        assert_eq!(self.p%4,3);self.ops.sqrt+=1;let y=self.pow(rhs,(self.p+1)/4);assert_eq!(self.sq(y),rhs);
        vec![Pt(x,y),Pt(x,self.sub(0,y))] }
    fn neg(&self,q:Pt)->Pt {Pt(q.0,self.sub(0,q.1))}
    fn plus(&mut self,p:Option<Pt>,q:Option<Pt>)->Option<Pt> {
        let (Some(Pt(x1,y1)),Some(Pt(x2,y2)))=(p,q) else{return p.or(q)};
        if x1==x2 && self.add(y1,y2)==0{return None}
        let slope=if x1==x2 {let x2=self.sq(x1);let three=self.mul(3,x2);let num=self.add(three,self.a);
            let den=self.mul(2,y1);let di=self.inv(den);self.mul(num,di)}
            else {let num=self.sub(y2,y1);let den=self.sub(x2,x1);let di=self.inv(den);self.mul(num,di)};
        let sx=self.sq(slope);let x3=self.sub(self.sub(sx,x1),x2);let d=self.sub(x1,x3);
        let prod=self.mul(slope,d);Some(Pt(x3,self.sub(prod,y1))) }
    fn scalar(&mut self,mut k:u64,p:Option<Pt>)->Option<Pt> {let mut acc=None;let mut base=p;
        while k>0 {if k&1==1 {acc=self.plus(acc,base)}k>>=1;if k>0{base=self.plus(base,base)}}acc}
}
fn canonical(mut pts:Vec<Pt>)->Option<Pt>{pts.sort_by_key(|q|q.1);pts.into_iter().next()}
fn make_base(f:&mut Field,start:u64,b:usize)->Vec<Pt>{let mut out=Vec::new();for step in 0..f.p{
    if let Some(q)=canonical(f.roots((start+step)%f.p)){out.push(q);if out.len()==b{return out}}}panic!("incomplete base")}
fn targets(f:&mut Field,used:&HashSet<Pt>)->Vec<Pt>{let mut out=Vec::new();for x in (2*f.p+2)/3..f.p{
    if let Some(q)=canonical(f.roots(x)){if !used.contains(&q){out.push(q);if out.len()==32{return out}}}}
    panic!("incomplete target law")}
fn inv_mod(x:u64,r:u64)->(u64,u64){let(mut t,mut nt)=(0_i128,1_i128);let(mut rem,mut nr)=(r as i128,x as i128);
    let mut steps=0;while nr!=0{let q=rem/nr;(t,nt)=(nt,t-q*nt);(rem,nr)=(nr,rem-q*nr);steps+=1}
    assert_eq!(rem,1);((t.rem_euclid(r as i128)) as u64,steps)}
fn small_power(x:u64,e:u32)->u64{(0..e).fold(1,|acc,_|acc*x)}
fn support3(f:&mut Field,base:&[Pt])->HashSet<Option<Pt>>{let mut out=HashSet::new();for &a in base{for &b in base{
    let ab=f.plus(Some(a),Some(b));for &c in base{out.insert(f.plus(ab,Some(c)));}}}out}
fn query(f:&mut Field,verify:&mut Field,base:&[Pt],targets:&[Pt])->(u64,Vec<Vec<(usize,usize,usize)>>){
    let index:HashMap<Pt,usize>=base.iter().enumerate().map(|(i,&p)|(p,i)).collect();assert_eq!(index.len(),base.len());
    let negatives:Vec<Pt>=base.iter().map(|&p|f.neg(p)).collect();let mut rows=Vec::new();let mut hits=0;
    for &q in targets{let mut found=Vec::new();for i in 0..base.len(){let residual=f.plus(Some(q),Some(negatives[i]));
        for j in 0..base.len(){let rest=f.plus(residual,Some(negatives[j]));if let Some(k)=rest.and_then(|p|index.get(&p).copied()){
            let ab=verify.plus(Some(base[i]),Some(base[j]));let sum=verify.plus(ab,Some(base[k]));assert_eq!(sum,Some(q));
            found.push((i,j,k));hits+=1;}}}rows.push(found);} (hits,rows)}
fn census(p:u64,a:u64,b:u64,r:u64)->(Counts,Counts,usize,usize){let mut roots_f=Field::new(p,a,b);let mut points=vec![None];
    for x in 0..p {points.extend(roots_f.roots(x).into_iter().map(Some))}assert_eq!(points.len() as u64,r);
    let mut map_f=Field::new(p,a,b);let mut two:HashMap<Option<Pt>,u32>=HashMap::new();let mut three:HashMap<Option<Pt>,u32>=HashMap::new();
    for &q in &points{*two.entry(map_f.scalar(2,q)).or_default()+=1;*three.entry(map_f.scalar(3,q)).or_default()+=1;}
    assert_eq!(two.len() as u64,r);assert_eq!(three.len() as u64,r);
    assert!(two.values().all(|&n|n==1));assert!(three.values().all(|&n|n==1));
    (roots_f.counts(),map_f.counts(),two.len(),three.len())}
fn run_curve(p:u64,a:u64,b:u64,r:u64){let mut bsize=1_usize;while bsize*bsize*bsize<r as usize{bsize+=1}
    let (root_cost,census_cost,fiber2,fiber3)=census(p,a,b,r);
    let mut setup=Field::new(p,a,b);let base=make_base(&mut setup,0,bsize);let base_setup=setup.counts();
    let mut support_f=Field::new(p,a,b);let base_support=support3(&mut support_f,&base);let support_base_cost=support_f.counts();
    let mut prepared:Vec<(u64,u32,u64,u64,Vec<Pt>,Counts,Counts,Counts,u64)>=Vec::new();
    prepared.push((1,0,1,0,base.clone(),Counts::default(),Counts::default(),Counts::default(),0));
    let mut used:HashSet<Pt>=base.iter().copied().collect();
    for ell in [2_u64,3]{for depth in [1_u32,2,4]{let m=small_power(ell,depth);
        let (inverse,inv_steps)=inv_mod(m%r,r);assert_eq!((m*inverse)%r,1);
        let mut pre_f=Field::new(p,a,b);let lifted:Vec<Pt>=base.iter().map(|&q|pre_f.scalar(inverse,Some(q)).unwrap()).collect();
        assert_eq!(lifted.iter().copied().collect::<HashSet<_>>().len(),bsize);
        let mut verify_f=Field::new(p,a,b);for (&q,&lift) in base.iter().zip(&lifted){assert_eq!(verify_f.scalar(m,Some(lift)),Some(q));}
        let mut support_check_f=Field::new(p,a,b);let lifted_support=support3(&mut support_check_f,&lifted);
        let mapped:HashSet<_>=lifted_support.iter().map(|&q|support_check_f.scalar(m,q)).collect();
        assert_eq!(mapped,base_support);assert_eq!(lifted_support.len(),base_support.len());
        used.extend(lifted.iter().copied());prepared.push((ell,depth,m,inv_steps,lifted,pre_f.counts(),verify_f.counts(),support_check_f.counts(),lifted_support.len() as u64));}}
    let mut target_f=Field::new(p,a,b);let qs=targets(&mut target_f,&used);let target_cost=target_f.counts();
    println!("curve p={p} r={r} B={bsize} targets={} fiber2={fiber2} fiber3={fiber3} root_scan_ms={} root_scan_a={} root_scan_leg={} root_scan_sqrt={} census_ms={} census_a={} census_inv={} base_setup_ms={} base_setup_a={} base_setup_leg={} base_setup_sqrt={} target_setup_ms={} support3={} support3_ms={} diagnostic_fiber_table_lower_bytes={}",
        qs.len(),root_cost.ms(),root_cost.a,root_cost.leg,root_cost.sqrt,census_cost.ms(),census_cost.a,census_cost.inv,base_setup.ms(),base_setup.a,base_setup.leg,base_setup.sqrt,target_cost.ms(),base_support.len(),support_base_cost.ms(),r*24);
    for (ell,depth,m,inv_steps,arm,pre_cost,pre_verify,support_cost,support_size) in prepared {
        let repeated_x=bsize-arm.iter().map(|q|q.0).collect::<HashSet<_>>().len();
        let mut query_f=Field::new(p,a,b);let mut hit_verify_f=Field::new(p,a,b);let (hits,tuples)=query(&mut query_f,&mut hit_verify_f,&arm,&qs);
        let query_cost=query_f.counts();let hit_verify=hit_verify_f.counts();let mut map_f=Field::new(p,a,b);let mut mapped_query=Counts::default();let mut map_verify=Counts::default();
        if ell!=1 {let mapped_q:Vec<Pt>=qs.iter().map(|&q|map_f.scalar(m,Some(q)).unwrap()).collect();
            let mut control=Field::new(p,a,b);let mut verifier=Field::new(p,a,b);let (mh,mt)=query(&mut control,&mut verifier,&base,&mapped_q);
            assert_eq!(mh,hits);assert_eq!(mt,tuples);mapped_query=control.counts();map_verify=verifier.counts();}
        let setup_ms=base_setup.ms()+pre_cost.ms()+pre_verify.ms();let pair_tests=(32*bsize*bsize) as u64;
        let query_ms=query_cost.ms()+hit_verify.ms();let exact_p_rel=bsize as f64/r as f64;
        let optimistic_b_hits_ms=setup_ms as f64 + query_ms as f64/pair_tests as f64/exact_p_rel*bsize as f64;
        let mapped_ms=mapped_query.ms()+map_verify.ms()+map_f.counts().ms();
        let mapped_b_hits_ms=if ell==1{optimistic_b_hits_ms}else{base_setup.ms() as f64 + mapped_ms as f64/pair_tests as f64/exact_p_rel*bsize as f64};
        println!("arm p={p} r={r} B={bsize} ell={ell} depth={depth} geometric_degree={} rational_fiber=1 inverse_integer_steps={inv_steps} repeated_x={repeated_x} repeated_pairs={} base_setup_ms={} preimage_ms={} preimage_a={} preimage_inv={} preimage_verify_ms={} query_ms={} query_a={} query_inv={} hit_verify_ms={} pair_tests={pair_tests} signed_hits={hits} empirical_p_rel={:.9} exact_uniform_p_rel={exact_p_rel:.9} support3={} support3_ms={} map_target_ms={} mapped_query_ms={} mapped_hit_verify_ms={} optimistic_B_hits_ms={optimistic_b_hits_ms:.2} mapped_B_hits_ms={mapped_b_hits_ms:.2} base_table_lower_bytes={} diagnostic_support_lower_bytes={}",
            m*m,32*bsize,base_setup.ms(),pre_cost.ms(),pre_cost.a,pre_cost.inv,pre_verify.ms(),query_cost.ms(),query_cost.a,query_cost.inv,hit_verify.ms(),hits as f64/pair_tests as f64,
            if ell==1{base_support.len() as u64}else{support_size},support_cost.ms(),map_f.counts().ms(),mapped_query.ms(),map_verify.ms(),bsize*16,if ell==1{base_support.len()}else{support_size as usize}*16);
    }
}
fn main(){for (p,a,b,r) in [(2579,983,1748,2621),(33647,24268,14204,33547),(63211,54713,13500,63647)]{run_curve(p,a,b,r)}}

#[cfg(test)]
mod tests{use super::*;
    #[test] fn composite_order_torsion_branch(){let mut f=Field::new(127,2,3);let mut pts=vec![None];for x in 0..127{pts.extend(f.roots(x).into_iter().map(Some))}
        let torsion=pts.iter().flatten().find(|q|q.1==0).copied().unwrap();assert_eq!(f.scalar(2,Some(torsion)),None);
        let mut fibers:HashMap<Option<Pt>,Vec<Option<Pt>>>=HashMap::new();for &p in &pts{fibers.entry(f.scalar(2,p)).or_default().push(p)}
        assert!(fibers.values().any(|v|v.len()>1));assert!(fibers.get(&None).unwrap().contains(&Some(torsion)));
        let q=pts.iter().flatten().find(|q|q.1!=0).copied().unwrap();let nq=f.neg(q);assert_ne!(f.scalar(2,Some(q)),f.scalar(2,Some(nq)));
        assert_ne!(f.scalar(2,Some(q)),f.scalar(3,Some(q)));
    }
    #[test] fn scalar_inverse_is_unique(){for (p,a,b,r) in [(2579,983,1748,2621),(33647,24268,14204,33547),(63211,54713,13500,63647)]{
        let mut f=Field::new(p,a,b);let q=make_base(&mut f,0,1)[0];for ell in [2,3]{for depth in [1,2,4]{let m=small_power(ell,depth);
            let (inv,steps)=inv_mod(m%r,r);assert!(steps>0);let pre=f.scalar(inv,Some(q));assert_eq!(f.scalar(m,pre),Some(q));}}}}
    #[test] fn repeated_points_and_all_equal_triple(){let mut f=Field::new(127,2,3);
        let mut q=None;for x in 0..127 {if let Some(candidate)=canonical(f.roots(x)) {
            if f.scalar(3,Some(candidate)).is_some(){q=Some(candidate);break}}}let q=q.unwrap();
        let target=f.scalar(3,Some(q)).unwrap();let mut query_f=Field::new(127,2,3);let mut verify_f=Field::new(127,2,3);
        let (hits,tuples)=query(&mut query_f,&mut verify_f,&[q],&[target]);
        assert_eq!(hits,1);assert_eq!(tuples,vec![vec![(0,0,0)]]);
    }
}
