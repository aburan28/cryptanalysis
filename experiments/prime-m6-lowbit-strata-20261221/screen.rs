use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Pt(u64, u64);
#[derive(Default)]
struct Ops { mul: u64, sqr: u64, inv: u64, legendre: u64, sqrt: u64 }
struct F { p: u64, a: u64, b: u64, ops: Ops }
impl F {
    fn m(&mut self, a: u64, b: u64) -> u64 { self.ops.mul += 1; ((a as u128*b as u128)%self.p as u128) as u64 }
    fn s(&mut self, a: u64) -> u64 { self.ops.sqr += 1; ((a as u128*a as u128)%self.p as u128) as u64 }
    fn add(&self,a:u64,b:u64)->u64 {(a+b)%self.p}
    fn sub(&self,a:u64,b:u64)->u64 {(a+self.p-b)%self.p}
    fn pow(&mut self,mut a:u64,mut e:u64)->u64 {let mut z=1; while e>0 {if e&1==1 {z=self.m(z,a)} e>>=1; if e>0 {a=self.s(a)} } z}
    fn inv(&mut self,a:u64)->u64 {self.ops.inv+=1; self.pow(a,self.p-2)}
    fn roots(&mut self,x:u64)->Vec<Pt> {
        let x2=self.s(x); let x3=self.m(x2,x); let ax=self.m(self.a,x);
        let rhs=self.add(self.add(x3,ax),self.b);
        if rhs==0 {return vec![Pt(x,0)]}
        self.ops.legendre+=1;
        if self.pow(rhs,(self.p-1)/2)!=1 {return vec![]}
        self.ops.sqrt+=1;
        let y=self.pow(rhs,(self.p+1)/4);
        assert_eq!(self.s(y),rhs);
        vec![Pt(x,y),Pt(x,self.sub(0,y))]
    }
    fn neg(&self,q:Option<Pt>)->Option<Pt> {q.map(|Pt(x,y)|Pt(x,self.sub(0,y)))}
    fn plus(&mut self,p:Option<Pt>,q:Option<Pt>)->Option<Pt> {
        let (Some(Pt(x1,y1)),Some(Pt(x2,y2)))=(p,q) else {return p.or(q)};
        if x1==x2 && self.add(y1,y2)==0 {return None}
        let slope=if x1==x2 {let x2=self.s(x1); let three_x2=self.m(3,x2); let num=self.add(three_x2,self.a); let den=self.m(2,y1); {let inverse=self.inv(den); self.m(num,inverse)}}
        else {let num=self.sub(y2,y1); let den=self.sub(x2,x1); {let inverse=self.inv(den); self.m(num,inverse)}};
        let sx=self.s(slope); let x3=self.sub(self.sub(sx,x1),x2);
        let delta=self.sub(x1,x3); let prod=self.m(slope,delta); let y3=self.sub(prod,y1); Some(Pt(x3,y3))
    }
}
struct Rng(u64);
impl Rng {fn range(&mut self,bound:u64)->u64 {let t=bound.wrapping_neg()%bound; loop {let v=self.next(); if v>=t {return v%bound}}} fn next(&mut self)->u64 {self.0=self.0.wrapping_add(0x9e3779b97f4a7c15); let mut z=self.0; z=(z^(z>>30)).wrapping_mul(0xbf58476d1ce4e5b9); z=(z^(z>>27)).wrapping_mul(0x94d049bb133111eb); z^(z>>31)}}
fn bucket(q:Option<Pt>)->usize {q.map(|Pt(x,_)|(x&3) as usize).unwrap_or(4)}
fn sum3(f:&mut F,base:&[Pt],i:usize,j:usize,k:usize)->Option<Pt> {let x=f.plus(Some(base[i]),Some(base[j])); f.plus(x,Some(base[k]))}
fn screen_arm(p:u64,a:u64,b:u64,order:u64,base:&[Pt],targets:&[Pt],setup_ms:u64,shuffle_seed:u64,name:&str) {
    let mut f=F{p,a,b,ops:Ops::default()}; let n=base.len(); let trials=n*n*n;
    let mut map:HashMap<Option<Pt>,[usize;3]>=HashMap::new(); let mut tuple_buckets=[0_usize;5]; let mut duplicates=0_usize;
    for i in 0..n {for j in 0..n {for k in 0..n {let q=sum3(&mut f,base,i,j,k);tuple_buckets[bucket(q)]+=1; if map.insert(q,[i,j,k]).is_some(){duplicates+=1}}}}
    let build_ms=f.ops.mul+f.ops.sqr;
    let mut unique=[0_usize;5];for &q in map.keys(){unique[bucket(q)]+=1}
    let top=(0..5).max_by_key(|&i|(tuple_buckets[i],usize::MAX-i)).unwrap();
    let mut shuffle=Rng(shuffle_seed ^ p); let shuffled=shuffle.range(4) as usize;
    let mut hits_full=0_u64;let mut hits_top=0_u64;let mut hits_shuf=0_u64;let mut checked_top=0;let mut checked_shuf=0;
    let query_before=f.ops.mul+f.ops.sqr;
    for &target in targets {let mut first_top=None;let mut first_shuf=None;
        for i in 0..n {for j in 0..n {for k in 0..n {
            let r=sum3(&mut f,base,i,j,k);let need=f.plus(Some(target),f.neg(r));
            if let Some(&left)=map.get(&need) {hits_full+=1;let s=bucket(need);
                if s==top {hits_top+=1;if first_top.is_none(){first_top=Some((left,[i,j,k]))}}
                if s==shuffled {hits_shuf+=1;if first_shuf.is_none(){first_shuf=Some((left,[i,j,k]))}}
            }
        }}}
        for (w,tag) in [(first_top,0),(first_shuf,1)] {if let Some((l,r))=w {
            let mut total=None;for idx in l.iter().chain(r.iter()){total=f.plus(total,Some(base[*idx]))}
            assert_eq!(total,Some(target),"wrong map or sign");if tag==0 {checked_top+=1}else{checked_shuf+=1}
        }}
    }
    let query_ms=f.ops.mul+f.ops.sqr-query_before;let total_probes=(trials*targets.len()) as u64;
    let per_trial=query_ms as f64/total_probes as f64;let p_rel=hits_top as f64/total_probes as f64;
    let proxy=if hits_top>0 {setup_ms as f64+build_ms as f64+per_trial/p_rel*n as f64}else{f64::INFINITY};
    println!("arm={name} p={p} r={order} B={n} triple_tests={trials} build_ms={build_ms} query_ms={query_ms} full_entries={} top_stratum={top} top_tuples={} top_entries={} shuffled_stratum={shuffled} duplicate_tuples={duplicates} targets={} right_probes={total_probes} hits_full={hits_full} hits_top={hits_top} hits_shuffled={hits_shuf} verified_top={checked_top} verified_shuffled={checked_shuf} p_rel_top={p_rel:.8} cost_per_trial={per_trial:.3} proxy_B_rows_ms={proxy:.2}",map.len(),tuple_buckets[top],unique[top],targets.len());
}
fn main() {
    let fixtures=[
        (2579,983,1748,2621,2316723803877618689_u64,2316723803877618690_u64,2316723803877618691_u64),
        (33647,24268,14204,33547,2316723803877659757,2316723803877659758,2316723803877659759),
        (63211,54713,13500,63647,2316723803877689321,2316723803877689322,2316723803877689323)];
    for (p,a,b,order,base_seed,target_seed,shuffle_seed) in fixtures {
        assert_eq!(p%4,3);let mut f=F{p,a,b,ops:Ops::default()};let mut all=Vec::new();for x in 0..p {all.extend(f.roots(x))}
        assert_eq!(all.len() as u64+1,order,"curve order mismatch");
        let mut n=1_usize;while n*n*n<(order as usize){n+=1}
        let mut fb=F{p,a,b,ops:Ops::default()};let mut structured=Vec::new();
        for x in 0..p {if structured.len()>=n {break}for q in fb.roots(x){if structured.len()<n {structured.push(q)}}}
        let setup_ms=fb.ops.mul+fb.ops.sqr;
        let mut random=Vec::new();let mut seen=HashSet::new();let mut rng=Rng(base_seed);
        while random.len()<n {let idx=rng.range(all.len() as u64) as usize;if seen.insert(idx){random.push(all[idx])}}
        let union:HashSet<Pt>=structured.iter().chain(random.iter()).copied().collect();
        let mut targets=Vec::new();let mut seen_targets=HashSet::new();let mut trng=Rng(target_seed);
        while targets.len()<8 {let idx=trng.range(all.len() as u64) as usize;if !union.contains(&all[idx])&&seen_targets.insert(idx){targets.push(all[idx])}}
        screen_arm(p,a,b,order,&structured,&targets,setup_ms,shuffle_seed,"structured");
        screen_arm(p,a,b,order,&random,&targets,f.ops.mul+f.ops.sqr,shuffle_seed,"random_null");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn point_arithmetic_exceptional_branches() {
        let mut f=F{p:127,a:2,b:3,ops:Ops::default()};
        let mut points=Vec::new();for x in 0..127 {points.extend(f.roots(x))}
        let set:HashSet<Pt>=points.iter().copied().collect();
        let torsion=*points.iter().find(|q|q.1==0).unwrap();
        assert_eq!(f.plus(Some(torsion),Some(torsion)),None);
        let p=points[0];let q=points[2];
        assert_eq!(f.plus(Some(p),None),Some(p));
        assert_eq!(f.plus(None,Some(p)),Some(p));
        assert_eq!(f.plus(Some(p),f.neg(Some(p))),None);
        assert_eq!(f.plus(Some(p),Some(q)),f.plus(Some(q),Some(p)));
        let trip=sum3(&mut f,&[p,q,torsion],0,0,0);
        assert!(trip.is_none_or(|z|set.contains(&z)));
        let wrong=f.plus(Some(p),Some(q));
        assert_ne!(wrong,Some(points[3]));
    }
}
