use std::cell::Cell;
use std::collections::HashSet;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Pt(u64, u64);
#[derive(Default)]
struct Ops { m:u64, s:u64, a:Cell<u64>, inv:u64, leg:u64, sqrt:u64 }
#[derive(Clone, Copy, Default)]
struct Counts { m:u64, s:u64, a:u64, inv:u64, leg:u64, sqrt:u64 }
impl Counts {
    fn minus(self,other:Self)->Self {Self{m:self.m-other.m,s:self.s-other.s,a:self.a-other.a,inv:self.inv-other.inv,leg:self.leg-other.leg,sqrt:self.sqrt-other.sqrt}}
    fn ms(self)->u64 {self.m+self.s}
}
struct F {p:u64,a:u64,b:u64,ops:Ops}
impl F {
    fn new(p:u64,a:u64,b:u64)->Self {Self{p,a,b,ops:Ops::default()}}
    fn counts(&self)->Counts {Counts{m:self.ops.m,s:self.ops.s,a:self.ops.a.get(),inv:self.ops.inv,leg:self.ops.leg,sqrt:self.ops.sqrt}}
    fn m(&mut self,x:u64,y:u64)->u64 {self.ops.m+=1;((x as u128*y as u128)%self.p as u128) as u64}
    fn s(&mut self,x:u64)->u64 {self.ops.s+=1;((x as u128*x as u128)%self.p as u128) as u64}
    fn add(&self,x:u64,y:u64)->u64 {self.ops.a.set(self.ops.a.get()+1);(x+y)%self.p}
    fn sub(&self,x:u64,y:u64)->u64 {self.ops.a.set(self.ops.a.get()+1);(x+self.p-y)%self.p}
    fn pow(&mut self,mut x:u64,mut e:u64)->u64 {let mut z=1;while e>0 {if e&1==1{z=self.m(z,x)}e>>=1;if e>0{x=self.s(x)}}z}
    fn inv(&mut self,x:u64)->u64 {assert_ne!(x,0);self.ops.inv+=1;self.pow(x,self.p-2)}
    fn roots(&mut self,x:u64)->Vec<Pt> {let x2=self.s(x);let x3=self.m(x2,x);let ax=self.m(self.a,x);
        let rhs=self.add(self.add(x3,ax),self.b);if rhs==0{return vec![Pt(x,0)]}
        self.ops.leg+=1;if self.pow(rhs,(self.p-1)/2)!=1{return vec![]}
        assert_eq!(self.p%4,3);self.ops.sqrt+=1;let y=self.pow(rhs,(self.p+1)/4);assert_eq!(self.s(y),rhs);
        vec![Pt(x,y),Pt(x,self.sub(0,y))]
    }
    fn neg(&self,q:Option<Pt>)->Option<Pt>{q.map(|Pt(x,y)|Pt(x,self.sub(0,y)))}
    fn plus(&mut self,p:Option<Pt>,q:Option<Pt>)->Option<Pt> {
        let (Some(Pt(x1,y1)),Some(Pt(x2,y2)))=(p,q) else{return p.or(q)};
        if x1==x2 && self.add(y1,y2)==0{return None}
        let slope=if x1==x2 {let x2=self.s(x1);let t=self.m(3,x2);let num=self.add(t,self.a);let den=self.m(2,y1);let di=self.inv(den);self.m(num,di)}
            else {let num=self.sub(y2,y1);let den=self.sub(x2,x1);let di=self.inv(den);self.m(num,di)};
        let sx=self.s(slope);let x3=self.sub(self.sub(sx,x1),x2);let d=self.sub(x1,x3);let prod=self.m(slope,d);let y3=self.sub(prod,y1);Some(Pt(x3,y3))
    }
}
fn canonical(mut v:Vec<Pt>)->Option<Pt>{v.sort_by_key(|q|q.1);v.into_iter().next()}
fn base(f:&mut F,start:u64,b:usize)->Vec<Pt>{let mut out=Vec::new();for step in 0..f.p {let x=(start+step)%f.p;
    if let Some(q)=canonical(f.roots(x)){out.push(q);if out.len()==b{break}}}assert_eq!(out.len(),b);out}
fn targets(f:&mut F,start:u64,used:&HashSet<Pt>)->Vec<Pt>{let mut out=Vec::new();for x in start..f.p {
    if let Some(q)=canonical(f.roots(x)){if !used.contains(&q){out.push(q);if out.len()==32{break}}}
    }assert_eq!(out.len(),32);out}
fn numerator(f:&mut F,r:Pt,p:Pt)->(u64,u64){let Pt(u,v)=r;let Pt(x,y)=p;
    let delta=f.sub(u,x);let d=f.s(delta);let ux=f.m(u,x);let ax=f.add(ux,f.a);let sx=f.add(u,x);
    let first=f.m(sx,ax);let b2=f.add(f.b,f.b);let vy=f.m(v,y);let two=f.add(vy,vy);
    let n=f.add(f.add(first,b2),two);(n,d)}
fn homog(f:&mut F,n:u64,d:u64,roots:&[u64])->u64 {let mut out=0;for (k,&x) in roots.iter().enumerate(){let xd=f.m(x,d);let factor=f.sub(n,xd);out=if k==0{factor}else{f.m(out,factor)}}out}
fn rank(f:&mut F,mut mat:Vec<u64>,n:usize)->usize {let mut r=0;for col in 0..n {let pivot=(r..n).find(|&i|mat[i*n+col]!=0);
    let Some(pivot)=pivot else{continue};for j in col..n {mat.swap(r*n+j,pivot*n+j)}
    let inverse=f.inv(mat[r*n+col]);for i in r+1..n {if mat[i*n+col]==0{continue}
        let factor=f.m(mat[i*n+col],inverse);for j in col+1..n {let product=f.m(factor,mat[r*n+j]);mat[i*n+j]=f.sub(mat[i*n+j],product)}mat[i*n+col]=0}
    r+=1;if r==n{break}}r}
fn displacements(f:&mut F,h:&[u64],rows:&[Option<Pt>],fb:&[Pt])->(Vec<u64>,Vec<u64>){let n=fb.len();assert_eq!(h.len(),n*n);assert_eq!(rows.len(),n);
    let mut c=vec![0;n*n];let mut t=vec![0;n*n];for i in 0..n {let u=rows[i].expect("out-of-base target cannot make an infinity row").0;
        for j in 0..n {let at=i*n+j;let delta=f.sub(u,fb[j].0);c[at]=f.m(delta,h[at]);
            t[at]=if i>0&&j>0 {f.sub(h[at],h[(i-1)*n+j-1])}else{h[at]};}}
    (c,t)}
fn run_arm(p:u64,a:u64,b:u64,order:u64,name:&str,start:u64,targs:&[Pt]) {
    let mut build=F::new(p,a,b);let mut n=1_usize;while n*n*n<order as usize{n+=1}
    let fb=base(&mut build,start,n);let xroots:Vec<u64>=fb.iter().map(|q|q.0).collect();
    assert_eq!(xroots.iter().copied().collect::<HashSet<_>>().len(),n);
    let fb_set:HashSet<Pt>=fb.iter().copied().collect();let x_set:HashSet<u64>=xroots.iter().copied().collect();
    let negs:Vec<Pt>=fb.iter().map(|&q|build.neg(Some(q)).unwrap()).collect();let build_ops=build.counts();
    let mut candidate=F::new(p,a,b);let mut direct=F::new(p,a,b);let mut ranks=F::new(p,a,b);let mut verify=F::new(p,a,b);
    let mut disp_build=F::new(p,a,b);let mut disp_ranks=F::new(p,a,b);
    let mut total_hits=0_u64;let mut zeros=0_u64;let mut wrong_sign=0_u64;let mut infinity=0_u64;let mut collision=0_u64;let mut collision_infty=0_u64;let mut collision_double=0_u64;let mut collision_hzero=0_u64;let mut collision_false=0_u64;
    let mut rn_min=n;let mut rn_max=0;let mut rh_min=n;let mut rh_max=0;let mut rh_sum=0_usize;let mut row_repeats=0_u64;
    let mut rc_min=n;let mut rc_max=0;let mut rc_sum=0_usize;let mut rt_min=n;let mut rt_max=0;let mut rt_sum=0_usize;
    for (ti,&q) in targs.iter().enumerate(){let cbefore=candidate.counts();let dbefore=direct.counts();let rbefore=ranks.counts();
        let crow:Vec<Option<Pt>>=negs.iter().map(|&v|candidate.plus(Some(q),Some(v))).collect();
        let drow:Vec<Option<Pt>>=negs.iter().map(|&v|direct.plus(Some(q),Some(v))).collect();assert_eq!(crow,drow);
        let mut nmat=vec![0_u64;n*n];let mut hmat=vec![0_u64;n*n];let mut true_hits=0_u64;let mut hzero=0_u64;
        for i in 0..n {for j in 0..n {if i==j {row_repeats+=1}
            let Some(rpt)=crow[i] else {let res=candidate.plus(None,Some(negs[j]));let dres=direct.plus(None,Some(negs[j]));assert_eq!(res,dres);
                // A row at infinity is handled by exact group arithmetic, outside the rational matrix.
                if res.is_some_and(|v|fb_set.contains(&v)){true_hits+=1;total_hits+=1}continue};
            let (num,den)=numerator(&mut candidate,rpt,fb[j]);let h=homog(&mut candidate,num,den,&xroots);
            nmat[i*n+j]=num;hmat[i*n+j]=h;if rpt.0==fb[j].0{collision+=1;if rpt==fb[j]{collision_infty+=1}else{collision_double+=1}}
            let direct_res=direct.plus(drow[i],Some(negs[j]));
            if den!=0 {assert_eq!(direct_res.map(|v|verify.m(den,v.0)),Some(num),"wrong addition or sign")}
            if h==0 {hzero+=1;zeros+=1;let cand_res=candidate.plus(crow[i],Some(negs[j]));assert_eq!(cand_res,direct_res);
                if let Some(v)=cand_res {if !fb_set.contains(&v) && x_set.contains(&v.0){wrong_sign+=1}}
                else {infinity+=1}
            }
            let hit=direct_res.is_some_and(|v|fb_set.contains(&v));if den==0 && h==0 {collision_hzero+=1;if !hit{collision_false+=1}}
            if hit {assert_eq!(h,0,"false negative");true_hits+=1;total_hits+=1;
                let k=*fb_set.get(&direct_res.unwrap()).unwrap();let z=verify.plus(Some(fb[i]),Some(fb[j]));assert_eq!(verify.plus(z,Some(k)),Some(q),"wrong full-point relation");}
        }}
        let (cmat,tmat)=displacements(&mut disp_build,&hmat,&crow,&fb);
        let rank_c=rank(&mut disp_ranks,cmat,n);let rank_t=rank(&mut disp_ranks,tmat,n);
        rc_min=rc_min.min(rank_c);rc_max=rc_max.max(rank_c);rc_sum+=rank_c;rt_min=rt_min.min(rank_t);rt_max=rt_max.max(rank_t);rt_sum+=rank_t;
        let rn=rank(&mut ranks,nmat,n);let rh=rank(&mut ranks,hmat,n);assert!(rn<=6,"numerator separable rank exceeded six");
        rn_min=rn_min.min(rn);rn_max=rn_max.max(rn);rh_min=rh_min.min(rh);rh_max=rh_max.max(rh);rh_sum+=rh;
        let cc=candidate.counts().minus(cbefore);let dd=direct.counts().minus(dbefore);let rank_counts=ranks.counts().minus(rbefore);
        println!("target arm={name} p={p} r={order} B={n} t={ti} qx={} qy={} rank_n={rn} rank_h={rh} hzeros={hzero} true_hits={true_hits} candidate_ms={} candidate_a={} candidate_inv={} direct_ms={} direct_a={} direct_inv={} rank_ms={} rank_a={} rank_inv={} rank_c={rank_c} rank_t={rank_t} generator_c_words={} generator_t_words={}",q.0,q.1,cc.ms(),cc.a,cc.inv,dd.ms(),dd.a,dd.inv,rank_counts.ms(),rank_counts.a,rank_counts.inv,2*n*rank_c,2*n*rank_t);
    }
    let cand=candidate.counts();let dir=direct.counts();let rankops=ranks.counts();let ver=verify.counts();let tests=(targs.len()*n*n) as u64;
    let dispops=disp_build.counts();let disprankops=disp_ranks.counts();
    assert_eq!(dispops.m,(targs.len()*n*n) as u64);assert_eq!(dispops.a,(targs.len()*(n*n+(n-1)*(n-1))) as u64);
    let cand_proxy=if total_hits>0{build_ops.ms() as f64+n as f64*(cand.ms()+ver.ms()) as f64/total_hits as f64}else{f64::INFINITY};
    let dir_proxy=if total_hits>0{build_ops.ms() as f64+n as f64*(dir.ms()+ver.ms()) as f64/total_hits as f64}else{f64::INFINITY};
    println!("summary arm={name} p={p} r={order} B={n} targets={} tests={tests} p_rel={:.9} base_setup_ms={} base_setup_a={} base_leg={} base_sqrt={} rank_n_min={rn_min} rank_n_max={rn_max} rank_h_min={rh_min} rank_h_max={rh_max} rank_h_mean={:.4} hzeros={zeros} true_hits={total_hits} wrong_sign={wrong_sign} infinity_zero={infinity} x_collision={collision} collision_infty={collision_infty} collision_double={collision_double} collision_hzero={collision_hzero} collision_false={collision_false} repeated_pairs={row_repeats} candidate_ms={} candidate_a={} candidate_inv={} direct_ms={} direct_a={} direct_inv={} rank_diagnostic_ms={} rank_diagnostic_a={} rank_diagnostic_inv={} verification_ms={} candidate_B_hits_proxy_ms={cand_proxy:.2} direct_B_hits_proxy_ms={dir_proxy:.2} matrix_payload_bytes={} point_payload_lower_bytes={} rank_c_min={rc_min} rank_c_max={rc_max} rank_c_mean={:.4} rank_t_min={rt_min} rank_t_max={rt_max} rank_t_mean={:.4} disp_build_ms={} disp_build_a={} disp_rank_ms={} disp_rank_a={} disp_rank_inv={} max_generator_c_words={} max_generator_t_words={} all_matrix_payload_bytes={}",targs.len(),total_hits as f64/tests as f64,build_ops.ms(),build_ops.a,build_ops.leg,build_ops.sqrt,rh_sum as f64/targs.len() as f64,cand.ms(),cand.a,cand.inv,dir.ms(),dir.a,dir.inv,rankops.ms(),rankops.a,rankops.inv,ver.ms(),2*n*n*8,(4*n+32)*16,rc_sum as f64/targs.len() as f64,rt_sum as f64/targs.len() as f64,dispops.ms(),dispops.a,disprankops.ms(),disprankops.a,disprankops.inv,2*n*rc_max,2*n*rt_max,4*n*n*8);
}
fn main(){for (p,a,b,r) in [(2579,983,1748,2621),(33647,24268,14204,33547),(63211,54713,13500,63647)]{
    let mut checker=F::new(p,a,b);let mut count=1_u64;for x in 0..p{count+=checker.roots(x).len() as u64}assert_eq!(count,r);
    let mut finder=F::new(p,a,b);let n=(1..).find(|&z: &usize|z*z*z>=r as usize).unwrap();
    let first=base(&mut finder,0,n);let second=base(&mut finder,p/3,n);let used:HashSet<Pt>=first.iter().chain(second.iter()).copied().collect();
    let qs=targets(&mut finder,(2*p+2)/3,&used);
    println!("curve p={p} r={r} order_check_ms={} target_generator_ms={} target_generator_a={} targets={} distinct_target_x={}",checker.counts().ms(),finder.counts().ms(),finder.counts().a,qs.len(),qs.iter().map(|q|q.0).collect::<HashSet<_>>().len());
    run_arm(p,a,b,r,"window0",0,&qs);run_arm(p,a,b,r,"windowp3",p/3,&qs);
}}

#[cfg(test)]
mod tests {use super::*;
    #[test] fn displacement_entries_and_counts(){let mut f=F::new(127,2,3);
        let h=[5,7,11,13];let rows=[Some(Pt(1,1)),Some(Pt(3,1))];let fb=[Pt(2,1),Pt(4,1)];
        let (c,t)=displacements(&mut f,&h,&rows,&fb);
        assert_eq!(c,vec![122,106,11,114]);assert_eq!(t,vec![5,7,11,8]);
        assert_eq!((f.counts().m,f.counts().a),(4,5));
    }
    #[test] fn homogeneous_exceptions_and_signs(){let mut f=F::new(127,2,3);let mut pts=Vec::new();for x in 0..127{pts.extend(f.roots(x))}
        let torsion=*pts.iter().find(|q|q.1==0).unwrap();assert_eq!(f.plus(Some(torsion),Some(torsion)),None);
        let mut roots:Vec<u64>=pts.iter().map(|q|q.0).collect();roots.sort_unstable();roots.dedup();roots.truncate(4);
        let mut saw_infty=false;let mut saw_tangent=false;for &r in pts.iter().take(20){for &p in pts.iter().take(20){
            let (num,den)=numerator(&mut f,r,p);let h=homog(&mut f,num,den,&roots);let res=f.plus(Some(r),f.neg(Some(p)));
            if den!=0 {assert_eq!(res.map(|z|f.m(den,z.0)),Some(num));assert_eq!(h==0,res.is_some_and(|z|roots.contains(&z.0)))}
            else if r==p {saw_infty=true;assert!(res.is_none())}
            else if r==Pt(p.0,f.sub(0,p.1)) {saw_tangent=true}
        }}assert!(saw_infty&&saw_tangent);
        let q=*pts.iter().find(|q|q.1!=0).unwrap();let (ni,di)=numerator(&mut f,q,q);assert_eq!(di,0);assert_ne!(ni,0);assert_ne!(homog(&mut f,ni,di,&roots),0);assert_eq!(f.plus(Some(q),f.neg(Some(q))),None);
        let nq=f.neg(Some(q)).unwrap();let (nd,dd)=numerator(&mut f,nq,q);assert_eq!((nd,dd),(0,0));assert_eq!(homog(&mut f,nd,dd,&roots),0);
        let (nt,dt)=numerator(&mut f,torsion,torsion);assert_eq!((nt,dt),(0,0));assert_eq!(homog(&mut f,nt,dt,&roots),0);
        let dbl=f.plus(Some(q),Some(q));let triple=f.plus(dbl,Some(q));let nqq=f.neg(Some(q));let once=f.plus(triple,nqq);let back=f.plus(once,nqq);assert_eq!(back,Some(q));
    }
}
