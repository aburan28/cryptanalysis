use std::collections::HashSet;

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
impl Rng {fn next(&mut self)->u64 {self.0=self.0.wrapping_add(0x9e3779b97f4a7c15); let mut z=self.0; z=(z^(z>>30)).wrapping_mul(0xbf58476d1ce4e5b9); z=(z^(z>>27)).wrapping_mul(0x94d049bb133111eb); z^(z>>31)}}
fn main() {
    for (p,a,b) in [(127,2,3),(251,2,3),(499,2,3),(1019,2,3),(2039,2,3),(4099,2,3),(2579,983,1748),(2467,1762,180),(3079,551,876)] {
        assert_eq!(p%4,3);
        let mut f=F{p,a,b,ops:Ops::default()};
        let mut all=Vec::new(); for x in 0..p {all.extend(f.roots(x))}
        let order=all.len() as u64+1;
        assert_ne!(order,p,"anomalous curve");
        let h=(p as f64).powf(2.0/3.0).floor() as u64;
        let mut base=Vec::new();
        let before=f.ops.mul+f.ops.sqr;
        for d in 0..=h {for x in if d==0 {vec![0]} else {vec![d,p-d]} {for pt in f.roots(x) {
            let y=pt.1.min(p-pt.1); if y<=h {base.push(pt)}
        }}}
        let setup=f.ops.mul+f.ops.sqr-before;
        let set:HashSet<Pt>=base.iter().copied().collect();
        let target=*all.iter().find(|q|!set.contains(q)).unwrap();
        let mut rng=Rng(0x2026122100000000 ^ p);
        let trials=20000_u64;
        let before=f.ops.mul+f.ops.sqr;
        let mut hits=0_u64;
        for _ in 0..trials {let mut sum=None; for _ in 0..5 {let q=base[(rng.next() as usize)%base.len()]; sum=f.plus(sum,Some(q));}
            let residual=f.plus(Some(target),f.neg(sum)); if residual.is_some_and(|q|set.contains(&q)) {hits+=1}
        }
        let probe=f.ops.mul+f.ops.sqr-before;
        println!("p={p} a={a} b={b} order={order} H={h} B={} setup_ms={setup} trials={trials} hits={hits} probe_ms={probe} rel_yield={:.8} expected_trials={:.2} total_for_B_rel={:.2}",base.len(),hits as f64/trials as f64,if hits==0 {f64::INFINITY}else{trials as f64/hits as f64},if hits==0 {f64::INFINITY}else{setup as f64+probe as f64/hits as f64*base.len() as f64});
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn group_exceptional_branches_and_closure() {
        let mut f=F{p:127,a:2,b:3,ops:Ops::default()};
        let mut pts=Vec::new(); for x in 0..127 {pts.extend(f.roots(x))}
        let set:HashSet<Pt>=pts.iter().copied().collect();
        assert!(pts.iter().any(|q|q.1==0));
        for &p in &pts {
            assert_eq!(f.plus(Some(p),None),Some(p));
            assert_eq!(f.plus(None,Some(p)),Some(p));
            assert_eq!(f.plus(Some(p),f.neg(Some(p))),None);
            let doubled=f.plus(Some(p),Some(p));
            assert!(doubled.is_none_or(|q|set.contains(&q)));
        }
        for &p in &pts { for &q in &pts {
            let pq=f.plus(Some(p),Some(q));
            assert!(pq.is_none_or(|r|set.contains(&r)));
            assert_eq!(pq,f.plus(Some(q),Some(p)));
        }}
    }
}
